#include "Anharmonic.h"
#include "HermanWallis.h"
#include "WaterCoupling.h"
#include "CoupledRotation.h"
#include "VibrationalSolverPolicy.h"
#include "CISolver.h"
#include "CI.h"
#include "Constants.h"
#include <Eigen/Eigenvalues>
#include <Eigen/Geometry>
#include <Eigen/SparseCore>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <unordered_map>

namespace HartreeFock {
namespace {
    using Eigen::MatrixXd;
    using Eigen::VectorXd;
    using Eigen::Vector3d;
    using Sparse = Eigen::SparseMatrix<double>;
    using Stop = const std::atomic_bool*;
    using Spectral::wavenumberPerHartree;
    using Spectral::CISAlgorithm;

    void check(Stop cancel)
    {
        if (cancel && *cancel) throw std::runtime_error("Anharmonic calculation cancelled.");
    }

    void validate(const AnharmonicField& f,const AnharmonicOptions& o,double temperature)
    {
        const auto n=f.frequenciesCm.size();
        if (n<1 || n>maxAnharmonicModes || !f.frequenciesCm.allFinite() || f.frequenciesCm.minCoeff()<=0. ||
            (!f.modes.empty() && f.modes.size()!=size_t(n)))
            throw std::invalid_argument("Provide one to eight positive harmonic frequencies.");
        ValidateForceFieldOptions(ForceFieldOptions{f.modes});
        if ((o.method!=AnharmonicMethod::VPT2 && o.method!=AnharmonicMethod::VCI) ||
            !(o.resonanceCm>=0. && o.resonanceCm<=1000.) || !(temperature>=0. && std::isfinite(temperature)) ||
            o.populatedQuanta<0 || o.populatedQuanta>=o.maxQuanta || o.maxQuanta>o.basisQuanta || o.basisQuanta>16)
            throw std::invalid_argument("Check the anharmonic method, temperature and resonance window. "
                "Use 0 <= populated < final <= basis quanta <= 16.");
        const auto size=VibronicStateCount(int(n),o.basisQuanta,true);
        if (o.algorithm!=CISAlgorithm::Automatic && o.algorithm!=CISAlgorithm::Dense &&
            o.algorithm!=CISAlgorithm::Davidson)
            throw std::invalid_argument("Unknown vibrational eigensolver.");
        if (o.method==AnharmonicMethod::VPT2 && (o.maxStates || o.algorithm==CISAlgorithm::Davidson))
            throw std::invalid_argument("Partial levels and Davidson require VCI.");
        if (o.maxStates && (o.maxStates<2 || o.maxStates>maxAnharmonicStates))
            throw std::invalid_argument("Request 2 to 600 VCI levels including ground, or 0 for all levels.");
        if (size>maxAnharmonicStates) {
            if (o.method!=AnharmonicMethod::VCI || o.algorithm==CISAlgorithm::Dense || !o.maxStates)
                throw std::length_error("Dense or complete anharmonic basis exceeds 600 states. "
                    "Reduce the basis or use VCI with Davidson and a level limit.");
            if (size>maxVCIBasisStates)
                throw std::length_error("VCI basis exceeds 20000 states. Reduce the basis cutoff or active modes.");
        }
        auto valid=[](const MatrixXd& x,Eigen::Index rows,Eigen::Index cols) {
            return x.rows()==rows && x.cols()==cols && x.allFinite();
        };
        if (!valid(f.cubicCm,n,n*n) || !valid(f.quarticCm,n*n,n*n) ||
            !valid(f.dipole1,3,n) || !valid(f.dipole2,3,n*n) || !valid(f.dipole3,3,n*n*n) ||
            !f.rotationalCm.allFinite() || f.rotationalCm.minCoeff()<0.)
            throw std::invalid_argument("Invalid normal-coordinate force or dipole tensors.");
        for (int a=0;a<3;++a) {
            const auto& z=f.coriolis[a];
            if ((z.size() || f.rotationalCm[a]) && (!valid(z,n,n) || !z.isApprox(-z.transpose(),1.e-10)))
                throw std::invalid_argument("Invalid vibrational angular momentum coefficients.");
        }
    }

    // Product occupations fit in five bits each, including virtual shells.
    using Key=std::uint64_t;
    Key quantum(int i) { return Key(1)<<(5*i); }
    int number(Key key,int i) { return int((key>>(5*i))&31); }

    struct Term {
        std::array<int,6> modes{};
        int order=0;
        double coefficient=0.;
        bool derivative=false; // final factor is d/dq for angular momentum
    };
    using Polynomial=std::vector<Term>;

    void appendHigher(Polynomial& terms,const AnharmonicField& f)
    {
        for(const auto& [modes,value]:f.higherPotential) {
            if((modes.size()!=5 && modes.size()!=6) || !std::isfinite(value) ||
               !std::is_sorted(modes.begin(),modes.end()) || modes.front()<0 ||
               modes.back()>=int(f.modes.size()))
                throw std::invalid_argument("Invalid higher-order VCI potential term.");
            Term t;
            std::copy(modes.begin(),modes.end(),t.modes.begin());
            t.order=int(modes.size());
            t.coefficient=value;
            if(value) terms.push_back(t);
        }
    }

    // Collect each Taylor monomial once. Dividing by the multiplicity
    // factorials includes all permutations of the derivative indices.
    Polynomial polynomial(const MatrixXd& tensor,int n,int order,int axis=-1)
    {
        Polynomial terms;
        Term t;
        t.order=order;
        const int columns=int(tensor.cols());
        const auto entry=[&](int index) {
            return axis>=0 ? tensor(axis,index) : tensor(index/columns,index%columns);
        };
        auto add=[&](auto& self,int depth,int start,int index,int repeat,int divisor)->void {
            if (depth==order) {
                const double value=entry(index);
                // A caller can supply a field directly. Taking just the
                // sorted tuple of an asymmetric tensor would silently make
                // the spectrum depend on the numbering of the modes.
                auto indices=t.modes;
                while (std::next_permutation(indices.begin(),indices.begin()+order)) {
                    int permutation=0;
                    for (int i=0;i<order;++i) permutation=n*permutation+indices[i];
                    if (std::abs(entry(permutation)-value)>1.e-10*(1.+std::abs(value)))
                        throw std::invalid_argument("Force and dipole derivatives must be symmetric in their mode indices.");
                }
                t.coefficient=value/divisor;
                if (t.coefficient) terms.push_back(t);
                return;
            }
            for (int k=start;k<n;++k) {
                t.modes[depth]=k;
                const int count=(k==start ? repeat+1 : 1);
                self(self,depth+1,k,n*index+k,count,divisor*count);
            }
        };
        add(add,0,0,0,0,1);
        return terms;
    }

    struct Basis {
        std::vector<Key> keys{0};
        std::unordered_map<Key,int> indices;
        std::vector<int> sizes{1};
        VectorXd energies;
        Stop cancel;

        Basis(const VectorXd& frequencies,int shells,Stop stop) : cancel(stop)
        {
            const int n=int(frequencies.size());
            for (int q=1;q<=shells;++q) {
                const int begin=q==1 ? 0 : sizes[q-2];
                for (int i=begin;i<sizes[q-1];++i) {
                    int last=n-1;
                    while (last>0 && !number(keys[i],last)) --last;
                    for (int k=last;k<n;++k) keys.push_back(keys[i]+quantum(k));
                }
                sizes.push_back(int(keys.size()));
            }
            energies=VectorXd::Constant(keys.size(),.5*frequencies.sum());
            for (int i=0;i<energies.size();++i) {
                indices.emplace(keys[i],i);
                for (int k=0;k<n;++k) energies[i]+=number(keys[i],k)*frequencies[k];
            }
            if (!energies.allFinite()) throw std::invalid_argument("Harmonic energies out of range.");
        }

        // Project after the complete monomial acts. Multiplying individually
        // truncated q matrices would give incorrect moments at the boundary.
        Sparse matrix(const Polynomial& terms,int rows,int cols,bool upper=false,
                      std::size_t workspace=CIWorkspaceLimit({})) const
        {
            Sparse result(rows,cols);
            if (terms.empty()) return result;
            VectorXd column(rows);
            std::vector<int> seen(rows,-1), touched;
            int i=0;
            auto apply=[&](auto& self,Key key,const Term& term,int d,double value)->void {
                if (d==term.order) {
                    const auto pos=indices.find(key);
                    if (pos!=indices.end() && pos->second<rows && (!upper || pos->second<=i)) {
                        const int j=pos->second;
                        if(seen[j]!=i) {
                            seen[j]=i;
                            touched.push_back(j);
                            column[j]=0.;
                        }
                        column[j]+=value;
                    }
                    return;
                }
                const int mode=term.modes[d],v=number(key,mode);
                if (v) self(self,key-quantum(mode),term,d+1,value*std::sqrt(.5*v));
                const double raised=value*std::sqrt(.5*(v+1));
                self(self,key+quantum(mode),term,d+1,term.derivative && d+1==term.order ? -raised : raised);
            };
            for (;i<cols;++i) {
                check(cancel);
                touched.clear();
                for (const auto& t:terms) apply(apply,keys[i],t,0,t.coefficient);
                result.startVec(i);
                // Allow for geometric growth and copying the old storage.
                if (std::size_t(result.data().size())+touched.size()>workspace/(3*(sizeof(double)+sizeof(int))))
                    throw std::length_error("Vibrational operator exceeds workspace. Reduce the basis cutoff.");
                std::sort(touched.begin(),touched.end());
                for (int j:touched) {
                    if (!std::isfinite(column[j])) throw std::runtime_error("Nonfinite vibrational matrix element.");
                    if (column[j]) result.insertBack(j,i)=column[j];
                }
            }
            result.finalize();
            return result;
        }
    };

    Sparse angularMomentum(const AnharmonicField& f,const Basis& basis,int axis,int cols,
                           std::size_t workspace=CIWorkspaceLimit({}))
    {
        const int n=int(f.frequenciesCm.size());
        Polynomial terms;
        for (int i=0;i<n;++i) for (int j=0;j<n;++j) {
            const double z=f.coriolis[axis](i,j);
            if (z) terms.push_back({{i,j},2,z*std::sqrt(f.frequenciesCm[j]/f.frequenciesCm[i]),true});
        }
        return basis.matrix(terms,int(basis.keys.size()),cols,false,workspace);
    }

    MatrixXd secondOrder(const AnharmonicField& f,const Basis& basis,int rows,int cols)
    {
        const int n=int(f.frequenciesCm.size());
        MatrixXd result(basis.matrix(polynomial(f.quarticCm,n,4),rows,cols));
        // J=0 Watson Hamiltonian through second order. With p=-i d/dq,
        // pi=-i L and pi^2=L^T L. Keep the two extra intermediate shells.
        for (int axis=0;axis<3;++axis) {
            if (!f.rotationalCm[axis]) continue;
            const auto L=angularMomentum(f,basis,axis,rows);
            result+=f.rotationalCm[axis]*MatrixXd(L.transpose()*L.leftCols(cols));
        }
        if (f.rotationalCm.minCoeff()>0.) result.diagonal().array()-=.25*f.rotationalCm.sum();
        return result;
    }

    struct Operators {
        MatrixXd h;
        std::array<MatrixXd,3> mu;
    };

    Operators variational(const AnharmonicField& f,const Basis& basis,int size)
    {
        const int n=int(f.frequenciesCm.size());
        Operators op;
        op.h=secondOrder(f,basis,size,size);
        auto terms=polynomial(f.cubicCm,n,3);
        appendHigher(terms,f);
        op.h+=MatrixXd(basis.matrix(terms,size,size));
        for (int a=0;a<3;++a) {
            auto& m=op.mu[a];
            m=MatrixXd(basis.matrix(polynomial(f.dipole1,n,1,a),size,size));
            m+=MatrixXd(basis.matrix(polynomial(f.dipole2,n,2,a),size,size));
            m+=MatrixXd(basis.matrix(polynomial(f.dipole3,n,3,a),size,size));
        }
        return op;
    }

    // Include the complete multiplet at a level cutoff. Keep a guard root
    // beyond it to bound the omitted Boltzmann sum within this finite basis.
    int retained(const VectorXd& energies,int requested)
    {
        int keep=requested;
        while (keep<energies.size() && energies[keep]-energies[keep-1]<=1.e-6) ++keep;
        if (keep>maxAnharmonicStates)
            throw std::length_error("VCI multiplet crosses the 600-level limit. Request fewer levels.");
        return keep;
    }

    void append(Polynomial& terms,const Polynomial& extra)
    {
        terms.insert(terms.end(),extra.begin(),extra.end());
    }

    // Exactly degenerate states can rotate between solvers. Resolve different
    // total quanta before assigning lower and upper cutoffs, e.g. a fundamental
    // coincident with an overtone. Leave distinct physical energies alone.
    void resolveQuanta(AnharmonicSpectrum& out,const VectorXd& energies,Stop cancel)
    {
        const VectorXd quanta=out.basis.rowwise().sum().cast<double>();
        const VectorXd order=VectorXd::LinSpaced(out.basis.rows(),0.,double(out.basis.rows()-1));
        const int count=int(out.coefficients.cols());
        for (int first=0;first<count;) {
            int end=first+1;
            while (end<count && energies[end]-energies[first]<=1.e-8) ++end;
            if (end>first+1) {
                check(cancel);
                auto block=out.coefficients.middleCols(first,end-first);
                const MatrixXd projected=block.transpose()*(quanta.asDiagonal()*block);
                Eigen::SelfAdjointEigenSolver<MatrixXd> eigen(projected);
                if (eigen.info()!=Eigen::Success) throw std::runtime_error("VCI quanta assignment failed.");
                if (eigen.eigenvalues().maxCoeff()-eigen.eigenvalues().minCoeff()>1.e-8)
                    block=(block*eigen.eigenvectors()).eval();
                // Equal quanta still leave the individual mode labels and
                // dipoles arbitrary. Use the harmonic product order to orient
                // only these tied subspaces, preserving the total-quanta cuts.
                for (int j=0;j<block.cols();) {
                    int k=j+1;
                    while (k<block.cols() && eigen.eigenvalues()[k]-eigen.eigenvalues()[j]<=1.e-8) ++k;
                    if (k>j+1) {
                        check(cancel);
                        auto tied=block.middleCols(j,k-j);
                        const MatrixXd labels=tied.transpose()*(order.asDiagonal()*tied);
                        Eigen::SelfAdjointEigenSolver<MatrixXd> axes(labels);
                        if (axes.info()!=Eigen::Success) throw std::runtime_error("VCI mode assignment failed.");
                        tied=(tied*axes.eigenvectors()).eval();
                    }
                    j=k;
                }
            }
            first=end;
        }
    }

    // Cache only connected product states. Apply the Watson contribution
    // as two sparse products so its denser square is never assembled.
    std::optional<VectorXd> iterativeVCI(const AnharmonicField& f,const Basis& basis,int size,int requested,
                                         CISAlgorithm algorithm,AnharmonicSpectrum& out)
    {
        const int n=int(f.frequenciesCm.size());
        std::size_t budget=CIWorkspaceLimit({});
        auto charge=[&](const Sparse& op) {
            const auto bytes=std::size_t(op.data().allocatedSize())*(sizeof(double)+sizeof(int))
                +std::size_t(op.outerSize()+1)*sizeof(int);
            if (bytes>=budget) throw std::length_error("VCI sparse operators exceed workspace.");
            budget-=bytes;
        };
        auto terms=polynomial(f.cubicCm,n,3);
        append(terms,polynomial(f.quarticCm,n,4));
        appendHigher(terms,f);
        const Sparse potential=basis.matrix(terms,size,size,true,budget);
        charge(potential);
        VectorXd harmonic=basis.energies.head(size);
        if (f.rotationalCm.minCoeff()>0.) harmonic.array()-=.25*f.rotationalCm.sum();
        VectorXd diagonal=harmonic+potential.diagonal();
        std::array<Sparse,3> L;
        for (int a=0;a<3;++a) if (f.rotationalCm[a]) {
            L[a]=angularMomentum(f,basis,a,size,budget);
            charge(L[a]);
            for (int i=0;i<size;++i) diagonal[i]+=f.rotationalCm[a]*L[a].col(i).squaredNorm();
        }
        auto action=[&](const VectorXd& x) {
            check(basis.cancel);
            VectorXd y=harmonic.cwiseProduct(x);
            y+=potential.selfadjointView<Eigen::Upper>()*x;
            for (int a=0;a<3;++a) if (f.rotationalCm[a]) {
                const VectorXd tmp=L[a]*x;
                y+=f.rotationalCm[a]*(L[a].transpose()*tmp);
            }
            return y;
        };
        int roots=requested+1;
        for (;;) {
            auto states=CI::davidson(action,diagonal,roots,1.e-7,budget,0,300,{},1.e-7);
            out.products+=states.products;
            out.restarts+=states.restarts;
            const int count=retained(states.energies,requested);
            if (count<roots || roots==size) {
                out.coefficients=states.vectors.leftCols(count);
                return states.energies;
            }
            roots=(std::min)({size,maxAnharmonicStates+1,roots+(std::max)(4,roots/2)});
            // The crossover already includes a guard root. Reconsider the
            // wider search before trying to complete a degenerate multiplet.
            if (algorithm==CISAlgorithm::Automatic &&
                selectVCIAlgorithm(size,roots-1,algorithm)==CISAlgorithm::Dense)
                return std::nullopt;
        }
    }

    MatrixXd projectedOperator(const Basis& basis,const Polynomial& terms,const MatrixXd& c)
    {
        const int size=int(c.rows()), count=int(c.cols());
        const Sparse mu=basis.matrix(terms,size,size,true);
        MatrixXd result(count,count);
        for (int j=0;j<count;j+=16) {
            check(basis.cancel);
            const int width=(std::min)(16,count-j);
            const MatrixXd applied=mu.selfadjointView<Eigen::Upper>()*c.middleCols(j,width);
            result.middleCols(j,width).noalias()=c.transpose()*applied;
        }
        return result;
    }

    MatrixXd projectedDipole(const AnharmonicField& f,const Basis& basis,int axis,const MatrixXd& c)
    {
        const int n=int(f.frequenciesCm.size());
        auto terms=polynomial(f.dipole1,n,1,axis);
        append(terms,polynomial(f.dipole2,n,2,axis));
        append(terms,polynomial(f.dipole3,n,3,axis));
        return projectedOperator(basis,terms,c);
    }

    // The linear dipole needs one extra shell. A 3:1 resonance can
    // reach two shells past the basis even from a secondary partner.
    // A pure four-quantum excitation can only resonate for soft modes.
    int diagnosticShells(const VectorXd& frequencies,const AnharmonicOptions& o)
    {
        const double low=frequencies.minCoeff(), window=(std::max)(1.e-8,o.resonanceCm);
        if (4.*low<=window) return 4;
        if (3.*low<=frequencies.maxCoeff()+window || o.maxQuanta==o.basisQuanta) return 2;
        return 1;
    }

    // Canonical transformation exp(-S) H exp(S). Retain near-resonant
    // terms in the effective Hamiltonian for variational diagonalization.
    // The corresponding generator entries are zero, avoiding double counting.
    Operators perturbative(const AnharmonicField& f,const Basis& basis,const AnharmonicOptions& o,
                           AnharmonicSpectrum& out)
    {
        const int n=int(f.frequenciesCm.size()), size=basis.sizes[o.basisQuanta];
        const int one=basis.sizes[o.basisQuanta+1], all=basis.sizes[o.basisQuanta+3];
        const int target=basis.sizes[o.maxQuanta];
        const double window=(std::max)(1.e-8,o.resonanceCm);
        Operators op;
        op.h=MatrixXd::Zero(size,size);
        std::vector<int> omitted(size);
        std::vector<double> mixing(size);
        auto generator=[&](int i,int j,double coupling) {
            const double gap=basis.energies[j]-basis.energies[i];
            if (std::abs(gap)<=window) {
                if (i<size && j<size) {
                    op.h(i,j)+=coupling;
                    if (i>j && std::abs(coupling)>1.e-8) ++out.resonantPairs;
                } else if (j<size && std::abs(coupling)>1.e-8) ++omitted[j];
                return 0.;
            }
            const double ratio=coupling/gap;
            if (j<size) mixing[j]=(std::max)(mixing[j],std::abs(ratio));
            return ratio;
        };
        const int rows=basis.sizes[o.basisQuanta+diagnosticShells(f.frequenciesCm,o)];
        Sparse g=basis.matrix(polynomial(f.cubicCm,n,3),all,rows), s1=g;
        for (int j=0;j<rows;++j) {
            check(basis.cancel);
            Sparse::InnerIterator gi(g,j);
            for (Sparse::InnerIterator it(s1,j);it;++it,++gi) {
                const double value=it.value();
                it.valueRef()=generator(int(it.row()),j,value);
                if (it.value()==0.) gi.valueRef()=2.*value;
            }
        }
        // G=V3+V3_res. H2=V4+T2+[G,S1]/2. Both terms below use
        // S1^T=-S1, and include virtual states outside the output basis.
        const Sparse s=s1.leftCols(size);
        MatrixXd s2=secondOrder(f,basis,rows,size);
        s2+=.5*MatrixXd(g.transpose()*s);
        s2+=.5*MatrixXd(s1.transpose()*g.leftCols(size));
        for (int j=0;j<size;++j) {
            check(basis.cancel);
            for (int i=0;i<rows;++i)
                if (s2(i,j)) s2(i,j)=generator(i,j,s2(i,j));
        }
        // The requested states can borrow intensity through a chain of
        // resonances. Check the entire connected block for missing partners.
        std::vector<int> block;
        std::vector<bool> reached(size);
        for (int i=0;i<target;++i) {
            reached[i]=true;
            block.push_back(i);
        }
        for (size_t k=0;k<block.size();++k) {
            const int j=block[k];
            out.boundaryResonances+=omitted[j];
            out.maxMixingRatio=(std::max)(out.maxMixingRatio,mixing[j]);
            for (int i=target;i<size;++i)
                if (!reached[i] && std::abs(op.h(i,j))>1.e-8) {
                    reached[i]=true;
                    block.push_back(i);
                }
        }
        // Transform each dipole through the same order:
        // M1 + M2 + [M1,S1] + M3 + [M2,S1] + [M1,S2] + [[M1,S1],S1]/2.
        // S2 below includes S1^2/2 from expanding exp(S).
        s2.conservativeResize(one,Eigen::NoChange);
        s2-=.5*MatrixXd(s1.leftCols(one).transpose()*s);
        for (int a=0;a<3;++a) {
            check(basis.cancel);
            const auto m1=basis.matrix(polynomial(f.dipole1,n,1,a),all,all);
            Sparse m12=basis.matrix(polynomial(f.dipole2,n,2,a),all,size);
            m12+=m1.leftCols(size);
            MatrixXd cross(m12.transpose()*s);
            cross.noalias()+=m1.topLeftCorner(one,size).transpose()*s2;
            auto& mu=op.mu[a];
            mu=MatrixXd(m12.topRows(size));
            mu+=MatrixXd(basis.matrix(polynomial(f.dipole3,n,3,a),size,size));
            mu+=cross+cross.transpose();
            mu+=MatrixXd(s.transpose()*(m1*s));
        }
        return op;
    }
}

NormalModes VCIRotorBands(const NormalModes& m,const AnharmonicField& f,const AnharmonicSpectrum& s,
    const VectorXd& x,const std::optional<Vector3d>& permanentDipole,Stop cancel)
{
    check(cancel);
    if (bool(x.size())!=permanentDipole.has_value() || (permanentDipole && !permanentDipole->allFinite()))
        throw std::invalid_argument("Provide geometry and permanent dipole together for VCI rotation.");
    NormalModes bands=m;
    bands.hermanWallis.clear();
    bands.frequenciesCm.resize(s.lines.size());
    bands.intensities.resize(s.lines.size());
    bands.dipoleDerivatives.resize(3,s.lines.size());
    const int count=int(s.levels.size());
    for (size_t i=0;i<s.lines.size();++i) {
        const auto& t=s.lines[i];
        if (t.lower<0 || t.upper<=t.lower || t.upper>=count || !t.dipole.allFinite() ||
            !(t.dipole.norm()>0. && t.wavenumberCm>0. && t.weight>0. && std::isfinite(t.weight)))
            throw std::invalid_argument("Invalid VCI transition for the general rotor.");
        bands.frequenciesCm[i]=t.wavenumberCm;
        bands.intensities[i]=t.weight;
        bands.dipoleDerivatives.col(i)=std::sqrt(t.weight)*t.dipole.normalized();
    }
    bands.intensitiesKmPerMol=IRKmPerMolFactor*bands.intensities;
    if (!permanentDipole || s.lines.empty()) return bands;

    const int n=int(f.frequenciesCm.size()),size=int(s.basis.rows());
    if (!size || !n || n>maxAnharmonicModes || s.basis.cols()!=n || s.basis.minCoeff()<0 ||
        s.basis.maxCoeff()>16 || size>maxVCIBasisStates || count>size ||
        s.coefficients.rows()!=size || s.coefficients.cols()!=count || !s.coefficients.allFinite())
        throw std::invalid_argument("Check VCI basis and eigenvectors for Herman-Wallis intensities.");
    AnharmonicOptions o;
    o.method=AnharmonicMethod::VCI;
    o.maxStates=count;
    o.basisQuanta=s.basis.rowwise().sum().maxCoeff();
    o.maxQuanta=1;
    o.populatedQuanta=0;
    validate(f,o,0.);
    const Basis basis(f.frequenciesCm,o.basisQuanta,cancel);
    if (size!=int(basis.keys.size())) throw std::invalid_argument("Incomplete VCI basis for rotation.");
    for (int i=0;i<size;++i) for (int k=0;k<n;++k)
        if (s.basis(i,k)!=number(basis.keys[i],k))
            throw std::invalid_argument("Unexpected VCI product order for rotation.");

    const auto gradients=detail::rotationGradients(m,x);
    // Include diagonal vibrational averages and intermediate states that
    // were not bright or thermally populated in the IR line list.
    std::array<MatrixXd,3> dipole;
    for (int a=0;a<3;++a) {
        dipole[a]=projectedDipole(f,basis,a,s.coefficients);
        dipole[a].diagonal().array()+=(*permanentDipole)[a];
    }
    bands.hermanWallis.resize(s.lines.size());
    for (int k=0;k<n;++k) {
        const int mode=f.modes.empty() ? k : f.modes[k];
        if (mode<0 || mode>=int(gradients.size()) || std::abs(m.frequenciesCm[mode]-f.frequenciesCm[k])>1.e-6)
            throw std::invalid_argument("Normal modes do not match the VCI field.");
        // Q = q / sqrt(omega). The two response terms act on opposite
        // legs. Their denominators are vibrational energies in cm^-1.
        const Eigen::Matrix3d g=std::sqrt(wavenumberPerHartree/f.frequenciesCm[k])*gradients[mode];
        if (g.isZero(0.)) continue;
        MatrixXd response=projectedOperator(basis,Polynomial{Term{{k},1,1.}},s.coefficients);
        for (int i=0;i<count;++i) for (int j=0;j<count;++j) {
            const double gap=s.levels[i].energyCm-s.levels[j].energyCm;
            // Degenerate and closely spaced states require a coupled
            // treatment. Exclude within-block mixing over one B_max.
            if (!std::isfinite(gap)) throw std::invalid_argument("Nonfinite VCI energy.");
            response(i,j)=std::abs(gap)>m.rotationalCm.maxCoeff() ? response(i,j)/gap : 0.;
        }
        for (size_t i=0;i<s.lines.size();++i) {
            if (!(i%256)) check(cancel);
            const auto& t=s.lines[i];
            Vector3d upper,lower;
            for (int a=0;a<3;++a) {
                upper[a]=response.row(t.upper).dot(dipole[a].col(t.lower));
                lower[a]=response.row(t.lower).dot(dipole[a].col(t.upper));
            }
            const double scale=std::sqrt(t.weight)/t.dipole.norm();
            for (int a=0;a<3;++a) {
                bands.hermanWallis[i].upper[a]+=(scale*m.axes.col(a).dot(upper))*g;
                bands.hermanWallis[i].lower[a]+=(scale*m.axes.col(a).dot(lower))*g;
            }
        }
    }
    return bands;
}

static detail::RotationOperators projectOperators(const NormalModes& m,const AnharmonicField& f,
    const AnharmonicSpectrum& s,const std::vector<Eigen::Matrix3d>& u,int n,
    const CoupledRotation& options,Stop cancel)
{
    AnharmonicOptions o;
    o.method=AnharmonicMethod::VCI;
    o.basisQuanta=s.basis.rowwise().sum().maxCoeff();
    o.maxQuanta=1;
    o.populatedQuanta=0;
    o.maxStates=static_cast<int>(s.levels.size());
    validate(f,o,0.);
    if (!f.rotationalCm.isApprox(m.rotationalCm) || !options.permanentDipole.allFinite() ||
        options.jobs<0 || options.inertiaOrder<2 || options.inertiaOrder>8 || options.inertiaOrder%2)
        throw std::invalid_argument("Check VCI angular momentum, dipole and coupled rotor limits.");
    const int modes=int(u.size());
    const int shells=o.basisQuanta+1+options.inertiaOrder/2;
    double products=1.;
    for (int k=1;k<=modes;++k) products*=double(shells+k)/k;
    if (products*(240.*n+600.*modes)>double(CIWorkspaceLimit({})))
        throw std::length_error("Coupled rotation exceeds workspace. Reduce the basis, states or inertia order.");
    const Basis basis(f.frequenciesCm,o.basisQuanta+1+options.inertiaOrder/2,cancel);
    const int size=int(s.basis.rows()), rows=int(basis.keys.size());
    if (size!=basis.sizes[o.basisQuanta]) throw std::invalid_argument("Incomplete VCI basis.");
    for (int i=0;i<size;++i) for (int k=0;k<modes;++k)
        if (s.basis(i,k)!=number(basis.keys[i],k))
            throw std::invalid_argument("Unexpected VCI product order.");
    const MatrixXd v=s.coefficients.leftCols(n);
    detail::RotationOperators out;
    for (auto& mu:out.mu) mu.setZero(n,n);
    for (int a=0;a<3;++a) {
        MatrixXd mu=projectedDipole(f,basis,a,v);
        mu.diagonal().array()+=options.permanentDipole[a];
        for (int i=0;i<3;++i) out.mu[i]+=m.axes(a,i)*mu;
    }

    // Form the inverse Eckart tensor as (1+U)^-2, with U linear
    // in the coordinates. Apply powers before projection. A path from
    // the VCI space to i*pi V (up to two extra quanta) in eight steps
    // can reach at most five shells beyond the basis.
    std::vector<Eigen::Triplet<double>> entries;
    for (int k=0;k<modes;++k) {
        const auto q=basis.matrix({{{k},1,1.}},rows,rows);
        for (int j=0;j<rows;++j) for (Sparse::InnerIterator it(q,j);it;++it)
            for (int a=0;a<3;++a) for (int b=0;b<3;++b)
                if (u[k](a,b)!=0.) entries.emplace_back(a*rows+it.row(),b*rows+j,u[k](a,b)*it.value());
    }
    Sparse U(3*rows,3*rows);
    U.setFromTriplets(entries.begin(),entries.end());
    std::vector<Eigen::Triplet<double>>().swap(entries);
    MatrixXd power=MatrixXd::Zero(3*rows,3*n);
    for (int a=0;a<3;++a) power.block(a*rows,a*n,size,n)=v;
    MatrixXd inverse=power;
    for (int d=1;d<=options.inertiaOrder;++d) {
        check(cancel);
        power=U*power;
        inverse+=(d%2 ? -1.-d : 1.+d)*power;
    }
    power.resize(0,0);
    // Keep the full tensor in {B,L}, even for a planar molecule. L
    // connects levels up to two shells above the contracted basis.
    for (auto& c:out.coriolis) c.setZero(n,n);
    for (int b=0;b<3;++b) {
        check(cancel);
        MatrixXd lv;
        if (options.coriolis && m.rotationalCm[b]) lv=angularMomentum(f,basis,b,size)*v;
        for (int a=0;a<3;++a) {
            const double scale=std::sqrt(m.rotationalCm[a]*m.rotationalCm[b]);
            const auto part=inverse.block(b*rows,a*n,rows,n);
            const MatrixXd projected=scale*v.transpose()*part.topRows(size);
            out.B[a][b]=.5*(projected+projected.transpose());
            if (lv.size() && scale) {
                const MatrixXd cross=scale*part.transpose()*lv;
                out.coriolis[a]+=cross-cross.transpose();
            }
            if (!out.B[a][b].allFinite() || !out.coriolis[a].allFinite() || !out.mu[a].allFinite())
                throw std::domain_error("Nonfinite coupled rotor operator.");
        }
    }
    return out;
}

detail::RotationOperators detail::ProjectRotation(const NormalModes& m,const AnharmonicField& f,
    const AnharmonicSpectrum& s,const VectorXd& x,const CoupledRotation& options,Stop cancel)
{
    check(cancel);
    const int count=int(s.levels.size()),size=int(s.basis.rows()),d=int(f.frequenciesCm.size());
    if (count<2 || count>maxAnharmonicStates || size<count || size>maxVCIBasisStates ||
        d<1 || d>maxAnharmonicModes || s.basis.cols()!=d || s.basis.minCoeff()<0 ||
        s.basis.maxCoeff()>16 || s.coefficients.rows()!=size || s.coefficients.cols()!=count ||
        !s.coefficients.allFinite() || options.states<2 || options.states>maxAnharmonicStates ||
        m.modes.cols()!=d || d!=3*m.massesU.size()-(m.rotor==Rotor::Linear ? 5 : 6) ||
        (!f.modes.empty() && f.modes.size()!=size_t(d)) || !m.frequenciesCm.allFinite() ||
        !(m.modes.transpose()*m.modes).isIdentity(1.e-6))
        throw std::invalid_argument("Coupled rotation requires a complete set of normal modes and valid VCI states.");
    for (int i=0;i<count;++i)
        if (!std::isfinite(s.levels[i].energyCm) || (i && s.levels[i].energyCm<s.levels[i-1].energyCm) ||
            !(s.levels[i].population>=0. && s.levels[i].population<=1.))
            throw std::invalid_argument("Check VCI level energies, ordering and populations.");
    int n=(std::min)(count,options.states);
    while (n<count && s.levels[n].energyCm-s.levels[n-1].energyCm<=1.e-6) ++n;
    const auto v=s.coefficients.leftCols(n);
    if (!(v.transpose()*v).isIdentity(1.e-6))
        throw std::invalid_argument("Coupled rotation requires orthonormal VCI states.");
    // G = dB/dQ = -2 sqrt(B_e) U sqrt(B_e) sqrt(omega).
    // For linear molecules the axial row and column stay zero.
    const auto gradients=rotationGradients(m,x);
    const auto root=m.massesU.cwiseSqrt().eval();
    MatrixXd r=Eigen::Map<const MatrixXd>(x.data(),3,m.massesU.size());
    const Vector3d center=r*m.massesU/m.massesU.sum();
    r.colwise()-=center;
    r=r*root.asDiagonal();
    for (int i=0;i<d;++i) {
        const Eigen::Map<const MatrixXd> mode(m.modes.col(i).data(),3,root.size());
        const Eigen::Matrix3d cross=r*mode.transpose();
        if ((mode*root).norm()>1.e-6*root.norm() ||
            (cross-cross.transpose()).norm()>1.e-6*r.norm())
            throw std::invalid_argument("Coupled rotation requires mass-weighted Eckart displacements.");
    }
    std::vector<Eigen::Matrix3d> u(d,Eigen::Matrix3d::Zero());
    for (int k=0;k<d;++k) {
        const int mode=f.modes.empty() ? k : f.modes[k];
        if (mode<0 || mode>=d || !(std::abs(f.frequenciesCm[k]-m.frequenciesCm[mode])<1.e-6))
            throw std::invalid_argument("Coupled rotor and field modes do not match.");
        for (int a=0;a<3;++a) for (int b=0;b<3;++b) {
            const double scale=m.rotationalCm[a]*m.rotationalCm[b];
            if (scale) u[k](a,b)=-.5*gradients[mode](a,b)*std::sqrt(wavenumberPerHartree/(f.frequenciesCm[k]*scale));
        }
    }
    return projectOperators(m,f,s,u,n,options,cancel);
}

water::Operators water::project(const NormalModes& m,const AnharmonicField& f,
    const AnharmonicSpectrum& s,const std::array<Eigen::Matrix3d,3>& u,
    const WaterCoupling& options,const std::atomic_bool* cancel)
{
    if (m.exchangeAxis!=1 || options.states<5 || options.states>maxAnharmonicStates)
        throw std::invalid_argument("Check H2O axes and coupled rotor limits.");
    const int n=(std::min)(int(s.levels.size()),options.states);
    if (n*(2*options.maxJ+3)>5000)
        throw std::length_error("Reduce the number of coupled water states or the lower J limit.");
    CoupledRotation settings;
    settings.jobs=options.jobs;
    settings.inertiaOrder=options.inertiaOrder;
    settings.permanentDipole=options.permanentDipole;
    const auto op=projectOperators(m,f,s,{u.begin(),u.end()},n,settings,cancel);
    return {op.B[0][0],op.B[1][1],op.B[2][2],op.B[0][1],
            m.axes.determinant()*op.coriolis[2],op.mu[0],op.mu[1]};
}

void SetVibrationalAngularMomentum(AnharmonicField& f,const NormalModes& m)
{
    const int n=int(f.frequenciesCm.size());
    if (n<1 || n>maxAnharmonicModes || (!f.modes.empty() && f.modes.size()!=size_t(n)) ||
        !m.modes.rows() || m.modes.rows()%3 || !m.modes.allFinite() || !m.axes.allFinite())
        throw std::invalid_argument("Invalid mass-weighted modes for vibrational angular momentum.");
    f.rotationalCm=m.rotationalCm;
    for (auto& z:f.coriolis) z=MatrixXd::Zero(n,n);
    for (int i=0;i<n;++i) {
        const int a=f.modes.empty() ? i : f.modes[i];
        if (a<0 || a>=m.modes.cols()) throw std::invalid_argument("Invalid active mode for Coriolis coefficients.");
        for (int j=0;j<i;++j) {
            const int b=f.modes.empty() ? j : f.modes[j];
            Vector3d sum=Vector3d::Zero();
            for (int k=0;k<m.modes.rows();k+=3)
                sum+=m.modes.col(a).segment<3>(k).cross(m.modes.col(b).segment<3>(k));
            for (int axis=0;axis<3;++axis) {
                auto& z=f.coriolis[axis];
                z(i,j)=m.axes.col(axis).dot(sum);
                z(j,i)=-z(i,j);
            }
        }
    }
}

AnharmonicSpectrum AnharmonicInfrared(const AnharmonicField& f,const AnharmonicOptions& o,
                                      double temperature,Stop cancel)
{
    check(cancel);
    validate(f,o,temperature);
    const bool vpt=o.method==AnharmonicMethod::VPT2;
    const int extra=vpt ? (std::max)(3,diagnosticShells(f.frequenciesCm,o)) : 2;
    const Basis basis(f.frequenciesCm,o.basisQuanta+extra,cancel);
    const int size=basis.sizes[o.basisQuanta], n=int(f.frequenciesCm.size());
    AnharmonicSpectrum out;
    const int requested=o.maxStates ? (std::min)(o.maxStates,size) : size;
    Operators op;
    VectorXd energies;
    if (selectVCIAlgorithm(size,requested,o.algorithm)==CISAlgorithm::Davidson) {
        try {
            if (auto partial=iterativeVCI(f,basis,size,requested,o.algorithm,out)) {
                energies=std::move(*partial);
                out.algorithm=CISAlgorithm::Davidson;
            }
        } catch (const CI::DavidsonConvergenceError&) {
            if (o.algorithm!=CISAlgorithm::Automatic || size>maxAnharmonicStates) throw;
        }
    }
    const bool iterative=out.algorithm==CISAlgorithm::Davidson;
    if (!iterative) {
        check(cancel);
        out.products=out.restarts=0;
        op=vpt ? perturbative(f,basis,o,out) : variational(f,basis,size);
        check(cancel);
        op.h.diagonal()+=basis.energies.head(size);
        if (!op.h.allFinite()) throw std::runtime_error("Nonfinite anharmonic Hamiltonian.");
        Eigen::SelfAdjointEigenSolver<MatrixXd> eigen(.5*(op.h+op.h.transpose()));
        if (eigen.info()!=Eigen::Success || !eigen.eigenvalues().allFinite())
            throw std::runtime_error("Anharmonic diagonalization failed.");
        energies=eigen.eigenvalues();
        out.coefficients=eigen.eigenvectors().leftCols(retained(energies,requested));
    }
    const int count=int(out.coefficients.cols());
    if (count<size) out.firstExcludedCm=energies[count]-energies[0];
    out.basis.resize(size,n);
    for (int i=0;i<size;++i) for (int k=0;k<n;++k) out.basis(i,k)=number(basis.keys[i],k);
    if (!vpt) resolveQuanta(out,energies,cancel);

    // Apply cutoffs to the dominant product state, including in strongly
    // mixed blocks. Estimate the omitted fraction within this finite basis.
    const double kT=temperature*BoltzmannHartreePerK*wavenumberPerHartree;
    const int last=size-basis.sizes[o.basisQuanta-1];
    double included=0.,omitted=0.;
    std::vector<int> quanta;
    out.levels.resize(count);
    for (int i=0;i<count;++i) {
        const auto column=out.coefficients.col(i);
        Eigen::Index dominant;
        const double amplitude=column.cwiseAbs().maxCoeff(&dominant);
        auto& level=out.levels[i];
        level.character=amplitude*amplitude;
        level.energyCm=energies[i];
        for (int k=0;k<n;++k) level.quanta.push_back(out.basis(dominant,k));
        quanta.push_back(out.basis.row(dominant).sum());
        if (!i && quanta.back())
            throw std::runtime_error("Excited state below the vibrational ground state. Check the local potential, basis and resonances.");
        if (quanta.back()<=o.maxQuanta)
            out.maxBoundaryWeight=(std::max)(out.maxBoundaryWeight,column.tail(last).squaredNorm());
        const double p=kT>0. ? std::exp(-(level.energyCm-energies[0])/kT) : (i==0 ? 1. : 0.);
        if (quanta.back()<=o.populatedQuanta) {
            included+=p;
            level.population=p;
        } else omitted+=p;
    }
    if (count<size && kT>0.) omitted+=(size-count)*std::exp(-out.firstExcludedCm/kT);
    out.omittedPopulation=omitted/(included+omitted);
    for (auto& level:out.levels) level.population/=included;
    for (int a=0;a<3;++a) {
        check(cancel);
        auto& m=op.mu[a];
        if (iterative) m=projectedDipole(f,basis,a,out.coefficients);
        else m=out.coefficients.transpose()*m*out.coefficients;
        if (!m.allFinite()) throw std::runtime_error("Nonfinite anharmonic transition dipole.");
    }
    for (int i=0;i<count;++i) {
        check(cancel);
        const double p=out.levels[i].population;
        if (!p) continue;
        for (int j=i+1;j<count;++j) {
            if (quanta[j]>o.maxQuanta) continue;
            const double gap=out.levels[j].energyCm-out.levels[i].energyCm;
            if (gap<=1.e-8) continue;
            Vector3d mu;
            for (int a=0;a<3;++a) mu[a]=op.mu[a](j,i);
            const double net=kT>0. ? -std::expm1(-gap/kT) : 1.;
            const double weight=2.*(gap/wavenumberPerHartree)*mu.squaredNorm()*p*net;
            if (!std::isfinite(weight)) throw std::runtime_error("Nonfinite anharmonic line strength.");
            if (weight>0.) out.lines.push_back({i,j,gap,weight,mu});
        }
    }
    return out;
}
}
