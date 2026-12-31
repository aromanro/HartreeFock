#include "CoupledRotation.h"
#include "Constants.h"
#include "DipoleCoupling.h"
#include <Eigen/Eigenvalues>
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace HartreeFock {
Eigen::MatrixXd detail::columnFrame(Eigen::MatrixXd projections) {
    // The projected coordinate directions transform with the eigenvectors.
    // Choose the first well-resolved one at each step, avoiding a pivot
    // decision based on tiny differences between symmetry partners.
    const int n=int(projections.cols());
    Eigen::MatrixXd frame(n,n);
    for (int k=0;k<n;++k) {
        const Eigen::VectorXd norms=projections.rowwise().squaredNorm();
        const double cut=.25*norms.maxCoeff();
        Eigen::Index i=0;
        while (norms[i]<cut) ++i;
        frame.col(k)=projections.row(i).normalized().transpose();
        const Eigen::VectorXd projected=projections*frame.col(k);
        projections.noalias()-=projected*frame.col(k).transpose();
    }
    return frame;
}

namespace {
    using Eigen::MatrixXd;
    using Eigen::MatrixXcd;
    using Eigen::VectorXd;
    using Eigen::Vector3d;
    using Complex=std::complex<double>;
    using Stop=const std::atomic_bool*;
    constexpr Complex I(0.,1.);

    void check(Stop stop) {
        if (stop && *stop) throw std::runtime_error("Coupled rotation cancelled.");
    }

    // Combined nuclear exchange acts on both vibrations and rotation.
    // Find the equivalent pair geometrically and classify each whole
    // VCI eigenvector, including all quanta of the antisymmetric modes.
    std::vector<int> exchange(const NormalModes& m,const AnharmonicField& f,
                               const AnharmonicSpectrum& s,const VectorXd& x,int retained) {
        std::vector<int> parity(s.levels.size(),1);
        if (m.exchangeAxis<0) return parity;
        const auto axis=m.axes.col(m.exchangeAxis);
        const Eigen::Matrix3d turn=2.*axis*axis.transpose()-Eigen::Matrix3d::Identity();
        const int atoms=int(m.massesU.size());
        MatrixXd r=Eigen::Map<const MatrixXd>(x.data(),3,atoms);
        const Vector3d center=r*m.massesU/m.massesU.sum();
        r.colwise()-=center;
        const double tol=1.e-5*(std::max)(1.,r.colwise().norm().maxCoeff());
        std::vector<int> pair;
        for (int i=0;i<atoms;++i)
            if ((turn*r.col(i)-r.col(i)).norm()>tol) pair.push_back(i);
        if (pair.size()!=2 || (turn*r.col(pair[0])-r.col(pair[1])).norm()>tol ||
            m.massesU[pair[0]]!=m.massesU[pair[1]])
            throw std::invalid_argument("Check the geometry of the equivalent nuclear pair.");
        Eigen::VectorXi odd=Eigen::VectorXi::Zero(s.basis.rows());
        for (int k=0;k<s.basis.cols();++k) {
            const int mode=f.modes.empty() ? k : f.modes[k];
            const Eigen::Map<const MatrixXd> v(m.modes.col(mode).data(),3,atoms);
            MatrixXd image=turn*v;
            image.col(pair[0]).swap(image.col(pair[1]));
            const double p=(v.array()*image.array()).sum();
            if (std::abs(p)<.999)
                throw std::domain_error("Ambiguous exchange symmetry of a normal mode.");
            if (p<0.) odd+=s.basis.col(k);
        }
        std::vector<bool> used(parity.size());
        for (const auto& t:s.lines) if (t.lower>=0 && t.lower<int(used.size())) used[t.lower]=true;
        for (int v=0;v<int(parity.size());++v) {
            if (v>=retained && !used[v]) continue;
            double p=0.;
            for (int i=0;i<s.basis.rows();++i)
                if (odd[i]%2) p+=s.coefficients(i,v)*s.coefficients(i,v);
            if (p>1.e-3 && p<.999)
                throw std::domain_error("VCI state mixes opposite nuclear exchange symmetries.");
            if (p>.5) parity[v]=-1;
        }
        return parity;
    }

    // Real time-reversal basis. K and -K form cosine and sine columns.
    // i J_a is real antisymmetric in this basis for every principal axis.
    MatrixXcd wang(int j) {
        MatrixXcd w=MatrixXcd::Zero(2*j+1,2*j+1);
        w(j,j)=1.;
        for (int k=1;k<=j;++k) {
            const double a=std::sqrt(.5),b=k%2 ? -a : a;
            w(j+k,j+k)=a; w(j-k,j+k)=b;
            w(j+k,j-k)=I*a; w(j-k,j-k)=-I*b;
        }
        return w;
    }

    struct Shell {
        MatrixXcd w;
        MatrixXd parent,states;
        Eigen::VectorXcd phase;
        VectorXd energy;
        Eigen::VectorXi parity;
    };

    // Decompose by connectivity of the real Hamiltonian. For C2v this
    // reproduces four Wang sectors without assigning a water-specific
    // symmetry to any axis. A general molecule can have a single block.
    std::vector<std::vector<int>> components(const MatrixXd& h) {
        const int n=int(h.rows());
        std::vector<std::vector<int>> groups;
        std::vector<bool> seen(n);
        for (int i=0;i<n;++i) if (!seen[i]) {
            auto& g=groups.emplace_back();
            g.push_back(i);
            seen[i]=true;
            for (int k=0;k<int(g.size());++k)
                for (int l=0;l<n;++l) if (!seen[l] && std::abs(h(l,g[k]))>1.e-10) {
                    seen[l]=true;
                    g.push_back(l);
                }
        }
        return groups;
    }

    Shell solve(int j,int axis,const NormalModes& m,const AnharmonicSpectrum& s,
                const detail::RotationOperators& op,const std::vector<int>& symmetry,Stop stop) {
        check(stop);
        const int n=int(op.mu[0].rows()),r=2*j+1,size=n*r;
        Shell out;
        out.w=wang(j);
        const auto& w=out.w;
        std::array<MatrixXcd,3> angular;
        for (auto& a:angular) a.setZero(r,r);
        const int x=(axis+1)%3,y=(axis+2)%3;
        for (int k=-j;k<=j;++k) {
            angular[axis](j+k,j+k)=k;
            if (k==j) break;
            const double t=.5*std::sqrt((j-k)*(j+k+1.));
            angular[x](j+k+1,j+k)=angular[x](j+k,j+k+1)=t;
            // Body angular momentum has the reversed commutator.
            angular[y](j+k+1,j+k)=I*t;
            angular[y](j+k,j+k+1)=-I*t;
        }
        std::array<MatrixXd,3> g;
        std::array<std::array<MatrixXd,3>,3> quadratic;
        for (int a=0;a<3;++a) g[a]=(I*w.adjoint()*angular[a]*w).real();
        for (int a=0;a<3;++a) for (int b=0;b<=a;++b) {
            quadratic[a][b]=-g[a]*g[b];
            if (b!=a) quadratic[a][b]-=g[b]*g[a];
        }
        const double hand=m.axes.determinant();
        MatrixXd h=MatrixXd::Zero(size,size);
        Eigen::VectorXi parity(size);
        for (int v=0;v<n;++v) {
            check(stop);
            for (int k=-j;k<=j;++k) parity[v*r+j+k]=k%2 ? -symmetry[v] : symmetry[v];
            for (int u=0;u<=v;++u) {
                auto block=h.block(v*r,u*r,r,r);
                for (int a=0;a<3;++a) {
                    block+=hand*op.coriolis[a](v,u)*g[a];
                    for (int b=0;b<=a;++b) block+=op.B[a][b](v,u)*quadratic[a][b];
                }
                if (m.exchangeAxis>=0)
                    for (int i=0;i<r;++i) for (int l=0;l<r;++l)
                        if (parity[v*r+i]!=parity[u*r+l]) block(i,l)=0.;
                if (v!=u) h.block(u*r,v*r,r,r)=block.transpose();
                else block.diagonal().array()+=s.levels[v].energyCm-s.levels[0].energyCm;
            }
        }
        if (!h.allFinite()) throw std::domain_error("Nonfinite coupled top Hamiltonian.");
        MatrixXd eigen=MatrixXd::Zero(size,size);
        VectorXd energy(size);
        int start=0;
        for (const auto& group:components(h)) {
            check(stop);
            const int width=int(group.size());
            Eigen::SelfAdjointEigenSolver<MatrixXd> solver(h(group,group).eval());
            if (solver.info()!=Eigen::Success || !solver.eigenvalues().allFinite())
                throw std::runtime_error("Coupled top diagonalization failed.");
            for (int k=0;k<width;++k)
                eigen.row(group[k]).segment(start,width)=solver.eigenvectors().row(k);
            energy.segment(start,width)=solver.eigenvalues();
            // Unresolved partners can share one connectivity block (e.g.
            // E states in a symmetric top). Their signed amplitudes enter
            // individual coherence transfers. Align just the tied subspace
            // with the fixed Wang products before assigning parents.
            for (int first=start,last;first<start+width;first=last) {
                last=first+1;
                while (last<start+width && energy[last]-energy[first]<1.e-8) ++last;
                if (last>first+1) {
                    auto tied=eigen.middleCols(first,last-first);
                    tied=(tied*detail::columnFrame(tied)).eval();
                }
            }
            start+=width;
        }
        h.resize(0,0);
        // Label without altering the energies. Use each mixed state once,
        // starting with the largest parent overlaps. Keep the phase of
        // the overlap for collisions in the equilibrium rotor convention.
        out.parent=detail::RotorParents(Vector3d(m.rotationalCm[axis],m.rotationalCm[x],m.rotationalCm[y]),j,axis);
        const MatrixXcd ref=out.parent.transpose()*w;
        out.parity.resize(r);
        for (int i=0;i<r;++i) {
            Eigen::Index index;
            out.parent.col(i).cwiseAbs().maxCoeff(&index);
            out.parity[i]=m.exchangeAxis<0 ? 0 : (index-j)%2 ? -1 : 1;
        }
        MatrixXd overlap(size,size);
        for (int v=0;v<n;++v) {
            check(stop);
            const auto part=eigen.middleRows(v*r,r);
            overlap.middleRows(v*r,r)=(ref.real()*part).array().square()+(ref.imag()*part).array().square();
        }
        const VectorXd best=overlap.rowwise().maxCoeff();
        std::vector<int> order(size);
        std::iota(order.begin(),order.end(),0);
        // A degenerate vibration can have exactly equal shares of two
        // parents. Resolve numerical ties in parent and product order.
        std::sort(order.begin(),order.end(),[&](int a,int b){return best[a]>best[b];});
        constexpr double tie=1.e-8;
        for (int first=0,last;first<size;first=last) {
            last=first+1;
            while (last<size && best[order[first]]-best[order[last]]<=tie) ++last;
            std::sort(order.begin()+first,order.begin()+last);
        }
        out.energy.resize(size);
        out.phase.resize(size);
        out.states.resize(size,size);
        for (int i:order) {
            Eigen::Index col;
            const double score=overlap.row(i).maxCoeff(&col);
            if (!(score>0.)) throw std::runtime_error("Cannot assign coupled rotor parents.");
            for (int k=0;k<col;++k) if (overlap(i,k)>=score*(1.-tie)) {
                col=k;
                break;
            }
            const Complex a=(ref.row(i%r)*eigen.col(col).segment(i/r*r,r))(0);
            out.phase[i]=a/std::abs(a);
            out.energy[i]=energy[col];
            out.states.col(i)=eigen.col(col);
            overlap.col(col).setConstant(-1.);
        }
        return out;
    }

    // The W transformation makes all three direction cosines real
    // for P/R and purely imaginary for Q. Keep that common phase.
    void transitions(const Shell& lower,const Shell& upper,int j,int d,int axis,
        const detail::RotationOperators& op,const AnharmonicSpectrum& s,
        const std::vector<std::vector<int>>& bands,const std::vector<int>& symmetry,
        double kT,const VectorXd& population,double scale,double floor,
        std::vector<RotationalLine>& out,Stop stop) {
        const int n=int(op.mu[0].rows()),m=2*j+1,r=m+2*d;
        const Complex phase=d ? 1. : I;
        std::array<MatrixXcd,3> bare;
        for (auto& a:bare) a.setZero(r,m);
        for (int k=-j;k<=j;++k) for (int q=-1;q<=1;++q) {
            const double c=detail::dipoleCoupling(j,k,q,d);
            if (!c) continue;
            const int row=j+d+k+q,col=j+k;
            if (!q) bare[axis](row,col)=c;
            else {
                bare[(axis+1)%3](row,col)=-q*c*std::sqrt(.5);
                bare[(axis+2)%3](row,col)=-I*c*std::sqrt(.5);
            }
        }
        std::array<MatrixXd,3> dip;
        for (int a=0;a<3;++a) {
            dip[a]=(std::conj(phase)*upper.w.adjoint()*bare[a]*lower.w).real();
            bare[a]=upper.parent.transpose()*bare[a]*lower.parent;
        }
        MatrixXd applied(n*r,m);
        for (int v=0;v<n;++v) {
            if (bands[v].empty() || population.segment(v*m,m).maxCoeff()==0.) continue;
            check(stop);
            for (int i=0;i<m;++i) {
                Eigen::Map<const MatrixXd> state(lower.states.col(v*m+i).data(),m,n);
                Eigen::Map<MatrixXd> dest(applied.col(i).data(),r,n);
                dest.setZero();
                for (int a=0;a<3;++a) dest.noalias()+=(dip[a]*state)*op.mu[a].transpose();
            }
            for (int k:bands[v]) {
                const int u=s.lines[k].upper;
                const MatrixXd amplitude=upper.states.middleCols(u*r,r).transpose()*applied;
                for (int i=0;i<m;++i) {
                    const int lo=v*m+i;
                    if (!population[lo]) continue;
                    for (int l=0;l<r;++l) {
                        if (lower.parity[i]*symmetry[v]!=upper.parity[l]*symmetry[u]) continue;
                        const int hi=u*r+l;
                        const double nu=upper.energy[hi]-lower.energy[lo],p=amplitude(l,i);
                        if (!(nu>0. && std::abs(p)>1.e-15)) continue;
                        const double weight=scale*population[lo]*p*p*nu*(kT ? -std::expm1(-nu/kT) : 1.);
                        if (!(weight>floor)) continue;
                        RotationalLine line{k,j,j+d,i,l,nu,weight,lower.parity[i]};
                        line.opticalAmplitude=phase*p*upper.phase[hi]*std::conj(lower.phase[lo]);
                        Complex parent=0.;
                        for (int a=0;a<3;++a) parent+=op.mu[a](u,v)*bare[a](l,i);
                        line.parentPhase=std::abs(parent)<1.e-15 ? 0 :
                            (line.opticalAmplitude*std::conj(parent)).real()<0. ? -1 : 1;
                        out.push_back(line);
                    }
                }
            }
        }
    }
}

std::vector<RotationalLine> CoupledTopBands(const NormalModes& m,const AnharmonicField& f,
    const AnharmonicSpectrum& s,const VectorXd& coordinatesBohr,double temperatureK,
    const CoupledRotation& options,Stop cancel,double even,double odd,IRIntensityUnit unit,
    std::optional<int> maxLowerJ,VectorXd* groundCm) {
    check(cancel);
    const double kT=temperatureK*BoltzmannHartreePerK*Spectral::wavenumberPerHartree;
    if (m.rotor==Rotor::Linear || m.rotor==Rotor::Atom || m.exchangeAxis< -1 || m.exchangeAxis>2 ||
        !(m.rotationalCm.minCoeff()>0.) || !(kT>=0. && std::isfinite(kT)) ||
        (unit!=IRIntensityUnit::Relative && unit!=IRIntensityUnit::KmPerMol) ||
        !(even>=0. && odd>=0. && std::isfinite(even+odd) && even+odd>0.) ||
        (m.exchangeAxis<0 && even!=odd) || (maxLowerJ && (*maxLowerJ<(even ? 0 : 1) || *maxLowerJ>96)))
        throw std::invalid_argument("Check nonlinear rotor, temperature, spin weights and lower J limit.");
    const double limit=kT ? maxLowerJ ? *maxLowerJ : std::ceil(std::sqrt(24.*kT/m.rotationalCm.minCoeff()))
                          : even ? 0. : 1.;
    if (limit>96.) throw std::length_error("Coupled rotation exceeds J=96. Check temperature or specify a lower J cutoff.");
    const int end=int(limit),axis=detail::topAxis(m);
    if (options.progress) options.progress("Projecting rotational and Coriolis operators",0,0);
    const auto op=detail::ProjectRotation(m,f,s,coordinatesBohr,options,cancel);
    const int n=int(op.mu[0].rows());
    const auto symmetry=exchange(m,f,s,coordinatesBohr,n);
    const double dimension=double(n)*(2*end+3);
    const double storage=8.*n*n*(end+2.)*(4.*(end+2.)*(end+2.)-1.)/3.;
    if (dimension>5000 || storage>(sizeof(void*)==8 ? 1.5e9 : 1.8e8))
        throw std::length_error("Coupled top exceeds workspace. Reduce coupled states or the lower J limit.");
    std::vector<std::vector<int>> bands(n);
    std::array<std::vector<int>,2> beyond;
    double total=0.;
    for (int k=0;k<int(s.lines.size());++k) {
        const auto& t=s.lines[k];
        if (t.lower<0 || t.upper<=t.lower || t.upper>=int(s.levels.size()) ||
            !(t.weight>=0. && std::isfinite(t.weight)) || !(t.wavenumberCm>0.) || !t.dipole.allFinite())
            throw std::invalid_argument("Invalid VCI parent transition for coupled rotation.");
        if (t.upper<n) bands[t.lower].push_back(k);
        else if (t.weight) beyond[symmetry[t.lower]<0].push_back(k);
        total+=t.weight;
    }
    if (s.lines.empty() && !groundCm) return {};
    std::vector<Shell> shells(end+2);
    RunSurfaceJobs(options.jobs,shells.size(),48.*dimension*dimension,
        "Solving coupled rotation and vibration",options.progress,cancel,[&](std::size_t task,Stop stop) {
            const int j=end+1-int(task);
            shells[j]=solve(j,axis,m,s,op,symmetry,stop);
        });

    if (groundCm) {
        groundCm->resize((end+1)*(end+1));
        for (int j=0;j<=end;++j)
            groundCm->segment(j*j,2*j+1)=shells[j].energy.head(2*j+1).array()-shells[0].energy[0];
    }
    // A single thermal partition over the mixed levels of populated
    // parents. Subtract the lowest allowed energy for cold odd-only gas.
    std::vector<VectorXd> populations(end+1);
    double lowest=std::numeric_limits<double>::infinity(),fraction=0.;
    for (int v=0;v<n;++v) fraction+=s.levels[v].population;
    for (int j=0;j<=end;++j) {
        const auto& a=shells[j];
        const int r=2*j+1;
        auto& pop=populations[j];
        pop.setZero(n*r);
        for (int v=0;v<n;++v) if (s.levels[v].population)
            for (int i=0;i<r;++i) {
                const double spin=a.parity[i]*symmetry[v]<0 ? odd : even;
                if (!spin) continue;
                pop[v*r+i]=r*(spin/(std::max)(even,odd));
                lowest=(std::min)(lowest,a.energy[v*r+i]);
            }
    }
    double partition=0.;
    for (int j=0;j<=end;++j) {
        auto& pop=populations[j];
        for (int i=0;i<pop.size();++i) if (pop[i]) {
            const double gap=shells[j].energy[i]-lowest;
            pop[i]*=kT ? std::exp(-gap/kT) : double(gap<1.e-9);
        }
        partition+=pop.sum();
    }
    if (!(partition>0. && std::isfinite(partition)))
        throw std::domain_error("No populated coupled rotor levels.");
    const double units=unit==IRIntensityUnit::KmPerMol ? IRKmPerMolFactor : 1.;
    const double scale=2.*fraction*units/(partition*Spectral::wavenumberPerHartree);
    // Automatic plots discard only negligible individual components.
    const double floor=maxLowerJ ? 0. : 1.e-14*units*total;
    std::vector<RotationalLine> result;
    for (int j=0;j<=end;++j) {
        if (options.progress) options.progress("Coupled rotational transition moments",j,end+1);
        for (int d=-1;d<=1;++d) if (j+d>=0 && (j || d))
            transitions(shells[j],shells[j+d],j,d,axis,op,s,bands,symmetry,kT,populations[j],
                        scale,floor,result,cancel);
        if (j) shells[j-1]={};
    }
    if (options.progress) options.progress("Coupled rotational transition moments",end+1,end+1);
    // A transition outside the contraction uses two equilibrium parents,
    // never a product of wavefunctions belonging to different models.
    // Bound temporary contour lists in hot, many-band calculations.
    // These bands preserve their parent area, so an entire band below
    // the component floor cannot contribute any retained lines.
    const int batch=(std::max)(1,250000/((end+1)*(end+1)*(end+1)));
    for (int p=0;p<2;++p) {
        auto& indices=beyond[p];
        std::erase_if(indices,[&](int k){return s.lines[k].weight*units<=floor;});
        for (int start=0;start<int(indices.size());start+=batch) {
            check(cancel);
            NormalModes tail=m;
            tail.hermanWallis.clear();
            const int count=(std::min)(batch,int(indices.size())-start);
            tail.frequenciesCm.resize(count);
            tail.intensities.resize(count);
            tail.dipoleDerivatives.resize(3,count);
            for (int i=0;i<count;++i) {
                const auto& t=s.lines[indices[start+i]];
                tail.frequenciesCm[i]=t.wavenumberCm;
                tail.intensities[i]=t.weight;
                tail.dipoleDerivatives.col(i)=std::sqrt(t.weight)*t.dipole.normalized();
            }
            tail.intensitiesKmPerMol=IRKmPerMolFactor*tail.intensities;
            RotorModel rotor;
            rotor.maxLowerJ=maxLowerJ;
            const auto lines=RotationalBands(tail,temperatureK,cancel,p ? odd : even,p ? even : odd,
                unit,rotor,LinearPolarization::TransitionDipole);
            for (auto line:lines) if (line.weight>floor) {
                line.mode=indices[start+line.mode];
                result.push_back(line);
            }
        }
    }
    check(cancel);
    return result;
}
}
