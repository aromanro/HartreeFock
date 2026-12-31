#include "CoupledLinear.h"
#include "Constants.h"
#include "DipoleCoupling.h"
#include <Eigen/Eigenvalues>
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <stdexcept>

namespace HartreeFock {
namespace {
    using Eigen::MatrixXd;
    using Eigen::VectorXd;
    using Eigen::Vector3d;
    using Stop=const std::atomic_bool*;

    void check(Stop stop) {
        if (stop && *stop) throw std::runtime_error("Coupled linear rotation cancelled.");
    }

    // A bend doublet supplies one parent for each of the e and f
    // ladders. The vibrational population includes both partners.
    struct Parent {
        int level,l,inversion;
        double energy,population;
    };
    struct LinearModel {
        std::vector<Parent> parents;
        MatrixXd b,coriolis,mu;
        std::vector<std::vector<bool>> selected;
    };

    LinearModel radial(const VectorXd& energy,const MatrixXd& b,const MatrixXd& mu) {
        const int n=int(energy.size());
        if (n<2 || n>maxAnharmonicStates || !energy.allFinite() ||
            b.rows()!=n || b.cols()!=n || mu.rows()!=n || mu.cols()!=n ||
            !b.allFinite() || !mu.allFinite() || !b.isApprox(b.transpose(),1.e-9) ||
            !mu.isApprox(mu.transpose(),1.e-9) || b.diagonal().minCoeff()<=0.)
            throw std::invalid_argument("Check projected radial energies, rotation and dipole.");
        LinearModel rotor;
        for (int i=0;i<n;++i) {
            if (i && energy[i]<=energy[i-1]) throw std::invalid_argument("Unordered radial energies.");
            rotor.parents.push_back({i,0,1,energy[i]-energy[0],i==0 ? 1. : 0.});
        }
        rotor.b=b;
        rotor.coriolis=MatrixXd::Zero(n,n);
        rotor.mu=mu;
        rotor.selected.assign(n,std::vector<bool>(n));
        return rotor;
    }

    struct Sector {
        std::vector<int> parent;
        VectorXd energy,population;
        MatrixXd states;
    };

    Sector solve(const LinearModel& rotor,int j,int parity,bool equivalent) {
        Sector out;
        const int inversion=j%2 ? -parity : parity;
        for (int i=0;i<int(rotor.parents.size());++i) {
            const auto& v=rotor.parents[i];
            if (v.l<=j && (v.l || parity>0) && (!equivalent || v.inversion==inversion))
                out.parent.push_back(i);
        }
        const int n=int(out.parent.size());
        if (!n) return out;
        MatrixXd h(n,n);
        const double jj=j*(j+1.);
        for (int u=0;u<n;++u) {
            const int a=out.parent[u],l=rotor.parents[a].l;
            for (int v=0;v<=u;++v) {
                const int b=out.parent[v],k=rotor.parents[b].l;
                h(u,v)=l==k ? rotor.b(a,b)*(jj-k*k) :
                    rotor.coriolis(a,b)*std::sqrt(jj-k*l);
            }
            h(u,u)+=rotor.parents[a].energy;
        }
        Eigen::SelfAdjointEigenSolver<MatrixXd> eig(h);
        if (eig.info()!=Eigen::Success || !eig.eigenvalues().allFinite())
            throw std::runtime_error("Linear rotation-vibration solve failed.");
        // Label the eigenvectors with distinct parents and a common
        // phase convention for signed transfers along each branch.
        out.energy.resize(n);
        out.states.resize(n,n);
        out.population.resize(n);
        MatrixXd overlap=eig.eigenvectors().cwiseAbs();
        const VectorXd best=overlap.rowwise().maxCoeff();
        std::vector<int> order(n);
        std::iota(order.begin(),order.end(),0);
        std::stable_sort(order.begin(),order.end(),[&](int a,int b){return best[a]>best[b];});
        for (int row:order) {
            Eigen::Index col;
            overlap.row(row).maxCoeff(&col);
            out.energy[row]=eig.eigenvalues()[col];
            const double sign=std::copysign(1.,eig.eigenvectors()(row,col));
            out.states.col(row)=sign*eig.eigenvectors().col(col);
            overlap.col(col).setConstant(-1.);
        }
        return out;
    }

    using Lines=std::vector<LinearRovibrationalLine>;

    Lines split(const LinearModel& r,double temperature,bool equivalent,int maxLowerJ,
                const CoupledRotation& options,Stop stop,double even,double odd) {
        check(stop);
        const double kT=temperature*BoltzmannHartreePerK*Spectral::wavenumberPerHartree;
        if (!(temperature>=0. && std::isfinite(kT)) || maxLowerJ< -1 || maxLowerJ>10000 ||
            !(even>=0. && odd>=0. && even+odd>0. && std::isfinite(even+odd)))
            throw std::invalid_argument("Check coupled linear temperature, spin weights and J cutoff.");
        int maxL=0;
        for (const auto& v:r.parents) maxL=(std::max)(maxL,v.l);
        const double last=maxLowerJ>=0 ? maxLowerJ :
            (kT ? maxL+1.+std::ceil(std::sqrt(36.*kT/r.b(0,0))) : even ? 0. : 1.);
        const int n=int(r.parents.size());
        if (last>10000. || (last+2.)*n*n*16.>512.*1024*1024)
            throw std::length_error("Reduce the coupled linear state count, temperature or J cutoff.");
        const int end=int(last);
        std::vector<std::array<Sector,2>> shells(end+2);
        RunSurfaceJobs(options.jobs,shells.size(),64.*n*n,"Coupled linear rotation",options.progress,stop,
            [&](std::size_t j,Stop halt) {
                for (int f=0;f<2;++f) {
                    check(halt);
                    shells[j][f]=solve(r,int(j),f ? -1 : 1,equivalent);
                }
            });
        // A single thermal partition over permitted mixed levels of
        // populated parents. The uncontracted tail retains its VCI share.
        double base=std::numeric_limits<double>::infinity(),fraction=0.,partition=0.;
        for (const auto& parent:r.parents) fraction+=parent.population;
        for (int j=0;j<=end;++j) for (auto& a:shells[j]) for (int i=0;i<a.energy.size();++i) {
            const double spin=j%2 ? odd : even;
            a.population[i]=r.parents[a.parent[i]].population ? (2.*j+1.)*(spin/(std::max)(even,odd)) : 0.;
            if (a.population[i]) base=(std::min)(base,a.energy[i]);
        }
        for (int j=0;j<=end;++j) for (auto& a:shells[j]) for (int i=0;i<a.energy.size();++i) {
            if (!a.population[i]) continue;
            const double diff=a.energy[i]-base;
            a.population[i]*=kT ? std::exp(-diff/kT) : double(diff<1.e-9);
            partition+=a.population[i];
        }
        if (!(partition>0. && std::isfinite(partition)))
            throw std::invalid_argument("J cutoff excludes all populated coupled linear levels.");

        Lines lines;
        for (int j=0;j<=end;++j) for (int f=0;f<2;++f) {
            check(stop);
            const auto& lo=shells[j][f];
            if (lo.parent.empty()) continue;
            for (int d=-1;d<=1;++d) {
                if (j+d<0 || (!j && !d)) continue;
                // Electric dipole transitions flip total inversion.
                // P/R preserve e/f while Q exchanges the two ladders.
                const int g=d ? f : 1-f;
                const auto& hi=shells[j+d][g];
                if (hi.parent.empty()) continue;
                MatrixXd dipole(hi.energy.size(),lo.energy.size());
                for (int u=0;u<dipole.rows();++u) for (int v=0;v<dipole.cols();++v) {
                    const int a=hi.parent[u],b=lo.parent[v];
                    const int k=r.parents[b].l,q=r.parents[a].l-k;
                    dipole(u,v)=std::abs(q)>1 ? 0. : r.mu(a,b)*detail::dipoleCoupling(j,k,q,d);
                }
                for (int v=0;v<dipole.cols();++v) {
                    const int b=lo.parent[v];
                    const auto& initial=r.parents[b];
                    if (!(initial.population && lo.population[v])) continue;
                    const double pop=fraction*(lo.population[v]/partition);
                    const VectorXd amplitude=hi.states.transpose()*(dipole*lo.states.col(v));
                    for (int u=0;u<dipole.rows();++u) {
                        const int a=hi.parent[u];
                        if (!r.selected[b][a]) continue;
                        const double nu=hi.energy[u]-lo.energy[v];
                        if (nu<=0.) continue;
                        const double net=kT ? -std::expm1(-nu/kT) : 1.;
                        const double weight=2.*(nu/Spectral::wavenumberPerHartree)*pop*net*
                            amplitude[u]*amplitude[u];
                        if (!std::isfinite(weight)) throw std::runtime_error("Nonfinite coupled line strength.");
                        if (weight<=0.) continue;
                        const auto& final=r.parents[a];
                        lines.push_back({initial.level,final.level,j,j+d,initial.l,final.l,nu,weight,
                            f ? -1 : 1,g ? -1 : 1,amplitude[u]<0. ? -1 : 1});
                    }
                }
            }
        }
        return lines;
    }

    // Take the transverse x axis along the first bending displacement.
    // In this frame reflection in xz acts as (-1)^n_y. The real generator
    // L=i*pi_z exchanges one quantum between the two bends.
    struct Frame {
        int x=-1,y=-1;
        Vector3d ex,ey;
        std::array<int,4> inversion{};
    };

    Frame frame(const NormalModes& m,const AnharmonicField& f,bool equivalent) {
        Frame a;
        for (int k=0;k<4;++k) {
            const int idx=f.modes.empty() ? k : f.modes[k];
            const Eigen::Map<const Eigen::Matrix3d> d(m.modes.col(idx).data());
            const double axial=(m.axes.col(0).transpose()*d).squaredNorm();
            if (axial<1.e-10) {
                if (a.x<0) {
                    a.x=k;
                    Eigen::Index atom;
                    d.colwise().squaredNorm().maxCoeff(&atom);
                    a.ex=d.col(atom).normalized();
                    a.ey=m.axes.col(0).cross(a.ex);
                } else a.y=k;
            } else if (axial<1.-1.e-10)
                throw std::invalid_argument("Separate the linear stretches from the transverse modes.");
            if (equivalent) {
                // Invert the displacements and exchange the terminal atoms.
                const double overlap=-(d.array()*d.rowwise().reverse().array()).sum();
                if (std::abs(overlap)<1.-1.e-7)
                    throw std::invalid_argument("Check terminal exchange symmetry of the linear modes.");
                a.inversion[k]=overlap<0.;
            }
        }
        if (a.y<0 || f.coriolis[0].rows()!=4 || f.coriolis[0].cols()!=4 ||
            std::abs(f.frequenciesCm[a.x]-f.frequenciesCm[a.y])>1.e-6 ||
            std::abs(std::abs(f.coriolis[0](a.x,a.y))-1.)>1.e-7)
            throw std::invalid_argument("Coupled linear rotation requires one degenerate bending pair.");
        return a;
    }

    MatrixXd axialGenerator(const AnharmonicSpectrum& s,const Frame& a,int n,double sign) {
        using Key=std::array<int,4>;
        const auto key=[&](int i) {return Key{s.basis(i,0),s.basis(i,1),s.basis(i,2),s.basis(i,3)};};
        std::map<Key,int> row;
        for (int i=0;i<s.basis.rows();++i) row.emplace(key(i),i);
        const auto v=s.coefficients.leftCols(n);
        MatrixXd result=MatrixXd::Zero(v.rows(),n);
        for (int i=0;i<v.rows();++i) {
            auto k=key(i);
            if (!k[a.y]) continue;
            const double value=sign*std::sqrt((k[a.x]+1.)*k[a.y]);
            ++k[a.x];
            --k[a.y];
            const int j=row.at(k);
            result.row(j)+=value*v.row(i);
            result.row(i)-=value*v.row(j);
        }
        return result;
    }

    LinearModel triatomic(const NormalModes& m,const AnharmonicField& f,const AnharmonicSpectrum& s,
                    const detail::RotationOperators& op,bool equivalent,Stop stop) {
        const int n=int(op.mu[0].rows());
        const auto a=frame(m,f,equivalent);
        const MatrixXd lv=axialGenerator(s,a,n,f.coriolis[0](a.x,a.y));
        VectorXd odd(s.basis.rows());
        for (int i=0;i<s.basis.rows();++i) {
            int parity=0;
            for (int k=0;k<4;++k) parity+=s.basis(i,k)*a.inversion[k];
            odd[i]=.25*(parity%2)+.0625*(s.basis(i,a.y)%2);
        }

        // Resolve l^2, inversion (if present) and reflection together
        // within each degenerate VCI eigenspace. For l>0 construct the
        // positive K=l vector c = (r - i L r/l)/sqrt(2) from its real,
        // reflection-even partner. The negative K partner is conjugate.
        MatrixXd real=MatrixXd::Zero(n,n),imag=real;
        LinearModel rotor;
        std::vector<std::vector<int>> group(n);
        for (int i=0;i<n;) {
            check(stop);
            int end=i+1;
            while (end<n && s.levels[end].energyCm-s.levels[i].energyCm<=1.e-8) ++end;
            const int count=end-i;
            const auto v=s.coefficients.middleCols(i,count);
            const auto l=lv.middleCols(i,count);
            MatrixXd labels=l.transpose()*l;
            labels.noalias()+=v.transpose()*(odd.asDiagonal()*v);
            Eigen::SelfAdjointEigenSolver<MatrixXd> eig(labels);
            if (eig.info()!=Eigen::Success) throw std::runtime_error("Linear symmetry solve failed.");
            int assigned=0;
            for (int j=0;j<count;++j) {
                const double label=eig.eigenvalues()[j];
                const int ell=int(std::sqrt((std::max)(0.,std::round(label))));
                const int flags=int(std::round(16.*(label-ell*ell)));
                if (std::abs(label-ell*ell-flags/16.)>1.e-6 ||
                    (flags!=0 && flags!=1 && flags!=4 && flags!=5))
                    throw std::domain_error("Linear VCI levels lack axial or exchange symmetry.");
                if (flags%2) continue;
                const int dest=int(rotor.parents.size());
                const auto r=eig.eigenvectors().col(j);
                real.col(dest).segment(i,count)=r;
                if (ell) {
                    imag.col(dest).segment(i,count).noalias()=v.transpose()*(l*r);
                    imag.col(dest)/=-double(ell);
                    if (std::abs(imag.col(dest).squaredNorm()-1.)>1.e-6)
                        throw std::domain_error("Incomplete linear bending doublet.");
                    real.col(dest)*=std::sqrt(.5);
                    imag.col(dest)*=std::sqrt(.5);
                }
                for (int k=i;k<end;++k) group[k].push_back(dest);
                const auto& level=s.levels[i];
                rotor.parents.push_back({i+assigned,ell,flags>=4 ? -1 : 1,
                    level.energyCm-s.levels[0].energyCm,level.population*(ell ? 2 : 1)});
                assigned+=ell ? 2 : 1;
            }
            if (assigned!=count) throw std::domain_error("Incomplete linear VCI symmetry block.");
            i=end;
        }
        const int p=int(rotor.parents.size());
        real.conservativeResize(n,p);
        imag.conservativeResize(n,p);
        const auto re=[&](const MatrixXd& t)->MatrixXd {
            return real.transpose()*t*real+imag.transpose()*t*imag;
        };
        const auto im=[&](const MatrixXd& t)->MatrixXd {
            return real.transpose()*t*imag-imag.transpose()*t*real;
        };
        const auto component=[&](const auto& t,const Vector3d& axis)->MatrixXd {
            return m.axes.col(1).dot(axis)*t[1]+m.axes.col(2).dot(axis)*t[2];
        };
        rotor.b=re(.5*(op.B[1][1]+op.B[2][2]));
        rotor.mu=re(op.mu[0]);
        rotor.coriolis=MatrixXd::Zero(p,p);
        const MatrixXd mx=re(component(op.mu,a.ex)),my=im(component(op.mu,a.ey));
        const MatrixXd tx=im(component(op.coriolis,a.ex)),ty=re(component(op.coriolis,a.ey));
        // Body-fixed Jy(K+q,K) = i q Jx(K+q,K). Combine the two
        // transverse Coriolis components i J.T and the spherical dipole
        // -q(mu_x + i q mu_y)/sqrt(2). Folding +/-K into parity states
        // adds sqrt(2) between a Sigma state and a bending doublet.
        for (int u=0;u<p;++u) for (int v=0;v<p;++v) {
            const int k=rotor.parents[v].l,h=rotor.parents[u].l,q=h-k;
            if (!q) continue;
            rotor.b(u,v)=rotor.mu(u,v)=0.;
            if (std::abs(q)>1) continue;
            const double factor=k && h ? 1. : std::sqrt(2.);
            rotor.coriolis(u,v)=-.5*factor*(tx(u,v)+q*ty(u,v));
            rotor.mu(u,v)=-q*std::sqrt(.5)*factor*(mx(u,v)-q*my(u,v));
        }
        rotor.selected.assign(p,std::vector<bool>(p));
        for (const auto& t:s.lines) if (t.upper<n) {
            for (int i:group[t.lower]) for (int j:group[t.upper])
                if (i<j && std::abs(rotor.parents[i].l-rotor.parents[j].l)<=1)
                    rotor.selected[i][j]=true;
        }
        return rotor;
    }
}

IsotopicField SymmetrizeAxialTriatomic(const NormalModes& ref,const AnharmonicField& src) {
    using Eigen::Matrix3d;
    const auto valid=[](const MatrixXd& a,int rows,int cols) {
        return a.rows()==rows && a.cols()==cols && a.allFinite();
    };
    if (ref.rotor!=Rotor::Linear || ref.massesU.size()!=3 || !ref.massesU.allFinite() ||
        ref.massesU.minCoeff()<=0. || !valid(ref.modes,9,4) ||
        !(ref.modes.transpose()*ref.modes).isIdentity(1.e-7) ||
        !(ref.axes.transpose()*ref.axes).isIdentity(1.e-7) || !ref.axes.allFinite() ||
        ref.frequenciesCm.size()!=4 || !ref.frequenciesCm.allFinite() || ref.frequenciesCm.minCoeff()<=0. ||
        src.frequenciesCm.size()!=4 || (!src.modes.empty() && src.modes.size()!=4) ||
        !valid(src.cubicCm,4,16) || !valid(src.quarticCm,16,16) || !src.higherPotential.empty() ||
        !valid(src.dipole1,3,4) || !valid(src.dipole2,3,16) || !valid(src.dipole3,3,64))
        throw std::invalid_argument("Provide all four linear triatomic modes, quartic potential and cubic dipole.");
    ValidateForceFieldOptions(ForceFieldOptions{src.modes});
    const auto mode=[&](int i) {return src.modes.empty() ? i : src.modes[i];};
    const auto displacement=[&](int i) {return Eigen::Map<const Matrix3d>(ref.modes.col(mode(i)).data());};
    const Vector3d z=ref.axes.col(0);
    std::vector<int> bend,stretch;
    for (int i=0;i<4;++i) {
        if (mode(i)>=4 || !(std::abs(ref.frequenciesCm[mode(i)]-src.frequenciesCm[i])<1.e-6))
            throw std::invalid_argument("Axial field and normal modes do not match.");
        const double a=(displacement(i).transpose()*z).squaredNorm();
        if (a<1.e-4) bend.push_back(i);
        else if (a>1.-1.e-4) stretch.push_back(i);
    }
    if (bend.size()!=2 || stretch.size()!=2 ||
        std::abs(src.frequenciesCm[bend[0]]-src.frequenciesCm[bend[1]])>.01*src.frequenciesCm[bend[0]])
        throw std::invalid_argument("Expected two axial stretches and a nearly degenerate transverse pair.");

    // Both bends have the same mass-weighted atomic pattern along
    // perpendicular directions. Recover it without assuming atom order,
    // equal masses or equal bonds. The stretches span the plane normal
    // to the translation vector in the three axial coordinates.
    IsotopicField result{ref,src};
    auto& m=result.modes;
    auto& f=result.field;
    const Vector3d translation=ref.massesU.cwiseSqrt().normalized();
    const auto dx=displacement(bend[0]),dy=displacement(bend[1]);
    Eigen::Index atom;
    dx.colwise().squaredNorm().maxCoeff(&atom);
    const Vector3d x=(dx.col(atom)-z*z.dot(dx.col(atom))).normalized();
    Vector3d y=z.cross(x);
    Vector3d pattern=dx.transpose()*x;
    if (y.dot(dy*pattern)<0.) y=-y;
    pattern+=dy.transpose()*y;
    pattern-=translation*translation.dot(pattern);
    pattern.normalize();
    Vector3d axial=displacement(stretch[0]).transpose()*z;
    axial-=translation*translation.dot(axial);
    axial.normalize();
    Vector3d other=translation.cross(axial);
    if (z.dot(displacement(stretch[1])*other)<0.) other=-other;
    for (int i=0;i<3;++i) {
        m.modes.col(mode(bend[0])).segment<3>(3*i)=pattern[i]*x;
        m.modes.col(mode(bend[1])).segment<3>(3*i)=pattern[i]*y;
        m.modes.col(mode(stretch[0])).segment<3>(3*i)=axial[i]*z;
        m.modes.col(mode(stretch[1])).segment<3>(3*i)=other[i]*z;
    }
    MatrixXd change(4,4);
    for (int i=0;i<4;++i) for (int j=0;j<4;++j)
        change(i,j)=ref.modes.col(mode(i)).dot(m.modes.col(mode(j)));
    if (!(change.diagonal().array()>.9999).all())
        throw std::invalid_argument("Linear modes are not close to a common axial frame.");
    const MatrixXd h=change.transpose()*src.frequenciesCm.cwiseAbs2().asDiagonal()*change;
    f.frequenciesCm=h.diagonal().cwiseSqrt();
    f.frequenciesCm[bend[0]]=f.frequenciesCm[bend[1]]=
        std::sqrt(.5*(h(bend[0],bend[0])+h(bend[1],bend[1])));
    change=src.frequenciesCm.cwiseSqrt().asDiagonal()*change*
        f.frequenciesCm.cwiseSqrt().cwiseInverse().asDiagonal();
    f.cubicCm.setZero();
    f.quarticCm.setZero();
    f.dipole1.setZero();
    f.dipole2.setZero();
    f.dipole3.setZero();
    // Six azimuths integrate through angular degree four exactly. The
    // reflection removes pseudoscalars. Both axial stretches and
    // the axial dipole component remain invariant under every operation.
    const auto product=[](const MatrixXd& a,const MatrixXd& b) {
        MatrixXd t(a.rows()*b.rows(),a.cols()*b.cols());
        for (int i=0;i<a.rows();++i) for (int j=0;j<a.cols();++j)
            t.block(i*b.rows(),j*b.cols(),b.rows(),b.cols())=a(i,j)*b;
        return t;
    };
    Eigen::Matrix<double,3,2> plane;
    plane<<x,y;
    for (int i=0;i<6;++i) for (int sign:{-1,1}) {
        const double t=std::acos(-1.)*i/3.,c=std::cos(t),s=std::sin(t);
        Eigen::Matrix2d rot;
        rot<<c,-sign*s,s,sign*c;
        const Matrix3d cart=z*z.transpose()+plane*rot*plane.transpose();
        MatrixXd modal=MatrixXd::Identity(4,4);
        modal(bend,bend)=rot;
        const MatrixXd q=change*modal;
        const MatrixXd pair=product(q,q);
        f.cubicCm+=q.transpose()*src.cubicCm*pair/12.;
        f.quarticCm+=pair.transpose()*src.quarticCm*pair/12.;
        f.dipole1+=cart.transpose()*src.dipole1*q/12.;
        f.dipole2+=cart.transpose()*src.dipole2*pair/12.;
        f.dipole3+=cart.transpose()*src.dipole3*product(q,pair)/12.;
    }
    m.hermanWallis.clear();
    m.cartesianModes=m.modes;
    for (int i=0;i<3;++i) m.cartesianModes.middleRows(3*i,3)/=std::sqrt(m.massesU[i]*ElectronMassesPerU);
    m.dipoleDerivatives.resize(3,4);
    for (int k=0;k<4;++k) {
        m.frequenciesCm[mode(k)]=f.frequenciesCm[k];
        m.dipoleDerivatives.col(mode(k))=f.dipole1.col(k)*std::sqrt(f.frequenciesCm[k]/Spectral::wavenumberPerHartree);
    }
    m.intensities=m.dipoleDerivatives.colwise().squaredNorm().transpose();
    m.intensitiesKmPerMol=IRKmPerMolFactor*m.intensities;
    m.zpeHartree=.5*m.frequenciesCm.sum()/Spectral::wavenumberPerHartree;
    SetVibrationalAngularMomentum(f,m);
    return result;
}

Lines detail::CoupledDiatomicBands(const VectorXd& energy,const MatrixXd& b,const MatrixXd& mu,
                                    double temperature,int maxLowerJ,Stop stop) {
    auto r=radial(energy,b,mu);
    r.selected[0][1]=true;
    return split(r,temperature,false,maxLowerJ,{},stop,1.,1.);
}

Lines CoupledLinearBands(const NormalModes& m,const AnharmonicField& f,const AnharmonicSpectrum& s,
    const VectorXd& x,double temperature,bool equivalent,const CoupledRotation& options,
    int maxLowerJ,Stop stop,double even,double odd) {
    check(stop);
    const int atoms=int(m.massesU.size());
    if (m.rotor!=Rotor::Linear || (atoms!=2 && atoms!=3) || m.modes.rows()!=3*atoms ||
        (equivalent && std::abs(m.massesU[0]-m.massesU[atoms-1])>1.e-8) ||
        (atoms==3 && (even!=1. || odd!=1.)))
        throw std::invalid_argument("Check linear diatomic or triatomic masses and spin convention.");
    for (const auto& t:s.lines)
        if (t.lower<0 || t.upper<=t.lower || t.upper>=int(s.levels.size()) ||
            !(t.weight>0. && std::isfinite(t.weight)))
            throw std::invalid_argument("Check coupled linear VCI transition labels.");
    if (options.progress) options.progress("Projecting linear rotation and Coriolis operators",0,0);
    const auto op=detail::ProjectRotation(m,f,s,x,options,stop);
    const int n=int(op.mu[0].rows());
    if (atoms==2) {
        VectorXd energy(n);
        for (int i=0;i<n;++i) energy[i]=s.levels[i].energyCm;
        auto r=radial(energy,.5*(op.B[1][1]+op.B[2][2]),op.mu[0]);
        for (int i=0;i<n;++i) r.parents[i].population=s.levels[i].population;
        for (const auto& t:s.lines) {
            if (t.upper>=n) throw std::invalid_argument("Include every radial band in the coupled state count.");
            r.selected[t.lower][t.upper]=true;
        }
        return split(r,temperature,equivalent,maxLowerJ,options,stop,even,odd);
    }

    const auto r=triatomic(m,f,s,op,equivalent,stop);
    auto out=split(r,temperature,equivalent,maxLowerJ,options,stop,1.,1.);
    // Outside the contraction use the existing independent model for
    // the whole band. Never cross models in a transition matrix element.
    if (std::any_of(s.lines.begin(),s.lines.end(),[&](const auto& t){return t.upper>=n;})) {
        check(stop);
        const auto axis=m.axes.col(0);
        if (std::abs(axis.dot(x.head<3>()+x.tail<3>()-2.*x.segment<3>(3)))>1.e-6 ||
            (!f.modes.empty() && f.modes!=std::vector<int>{0,1,2,3}))
            throw std::invalid_argument("Include every band in the coupled state count for this triatomic.");
        auto tail=s;
        std::erase_if(tail.lines,[&](const auto& t){return t.upper<n;});
        auto weak=LinearRovibrationalBands(m,f,tail,temperature,equivalent,maxLowerJ);
        out.insert(out.end(),weak.begin(),weak.end());
    }
    return out;
}
}
