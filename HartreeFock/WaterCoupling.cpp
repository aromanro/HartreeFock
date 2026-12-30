#include "WaterCoupling.h"
#include "DipoleCoupling.h"
#include "SurfaceJobs.h"
#include <Eigen/Eigenvalues>
#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace HartreeFock::water {
namespace {
    using Eigen::MatrixXd;
    using Eigen::VectorXd;
    using Stop=const std::atomic_bool*;

    void check(Stop cancel) {
        if (cancel && *cancel) throw std::runtime_error("Coupled H2O rotation cancelled.");
    }

    struct Parent {
        VectorXd energy,referenceEnergy;
        MatrixXd reference; // uncoupled asymmetric rotor, K by sublevel
        MatrixXd states;    // coupled states, (v,K) by parent sublevel
    };
    using Shell=std::vector<Parent>;

    // Quantize along b, with x=a, y=-c. Body-fixed angular momentum
    // has the reversed commutator. Ja=X, Jb=Z, Jc=-i Y in this frame.
    // Total exchange and simultaneous K reversal with vibrational parity
    // are conserved. Each symmetry block contains just one of the four
    // real Wang bases below for each vibration.
    MatrixXd wang(int j,int parity,int reversal) {
        const int first=parity<0 ? 1 : reversal<0 ? 2 : 0;
        MatrixXd w=MatrixXd::Zero(2*j+1,(j-first+2)/2);
        for (int k=first;k<=j;k+=2) {
            const int col=(k-first)/2;
            if (!k) w(j,col)=1.;
            else {
                w(j+k,col)=std::sqrt(.5);
                w(j-k,col)=reversal*std::sqrt(.5);
            }
        }
        return w;
    }

    struct Block {
        MatrixXd w,xx,zz,yy,xz,y;
    };

    Shell solve(int j,const Operators& op,const AnharmonicSpectrum& s,
                const std::vector<bool>& odd,bool coupled,Stop cancel) {
        const int m=2*j+1, count=(std::min)(int(op.A.rows()),int(Contours{}.size()));
        const int n=coupled ? int(op.A.rows()) : count;
        Shell result(count);
        for (auto& level:result) {
            level.referenceEnergy=VectorXd::Zero(m);
            level.reference=MatrixXd::Zero(m,m);
            if (coupled) {
                level.energy=VectorXd::Zero(m);
                level.states=MatrixXd::Zero(n*m,m);
            }
        }
        MatrixXd X=MatrixXd::Zero(m,m),Y=X,Z=X;
        for (int k=-j;k<=j;++k) {
            Z(j+k,j+k)=k;
            if (k==j) break;
            const double a=.5*std::sqrt(double((j-k)*(j+k+1)));
            X(j+k+1,j+k)=X(j+k,j+k+1)=Y(j+k+1,j+k)=a;
            Y(j+k,j+k+1)=-a;
        }
        for (int spin:{1,-1}) for (int sign:{1,-1}) {
            check(cancel);
            Block b[2];
            for (int p=0;p<2;++p) b[p].w=wang(j,p ? -spin : spin,p ? -sign : sign);
            for (int p=0;p<2;++p) {
                auto& t=b[p];
                const auto& w=t.w;
                const auto& other=b[1-p].w;
                t.xx=w.transpose()*(X*X)*w;
                t.zz=w.transpose()*(Z*Z)*w;
                t.yy=-w.transpose()*(Y*Y)*w;
                t.xz=w.transpose()*(X*Z+Z*X)*other;
                t.y=w.transpose()*Y*other;
            }
            std::vector<int> start{0};
            for (int v=0;v<n;++v) start.push_back(start.back()+int(b[odd[v]].w.cols()));
            const int size=start.back();
            if (!size) continue;
            MatrixXd h=MatrixXd::Zero(size,size);
            MatrixXd ref=MatrixXd::Zero(size,start[count]);
            std::vector<std::pair<int,int>> labels;
            for (int v=0;v<n;++v) {
                const auto& t=b[odd[v]];
                const int width=int(t.w.cols());
                if (!width) continue;
                for (int u=coupled ? 0 : v;u<=v;++u) {
                    auto block=h.block(start[v],start[u],width,start[u+1]-start[u]);
                    if (odd[u]==odd[v])
                        block=op.A(v,u)*t.xx+op.B(v,u)*t.zz+op.C(v,u)*t.yy;
                    else
                        block=op.AB(v,u)*t.xz+op.coriolis(v,u)*t.y;
                }
                auto diagonal=h.block(start[v],start[v],width,width);
                diagonal.diagonal().array()+=s.levels[v].energyCm-s.levels[0].energyCm;
                if (v>=count) continue;
                Eigen::SelfAdjointEigenSolver<MatrixXd> rotor(diagonal);
                if (rotor.info()!=Eigen::Success) throw std::runtime_error("Water rotor parent solve failed.");
                ref.block(start[v],start[v],width,width)=rotor.eigenvectors();
                // For A>B>C the K-parity ladders interleave. Within
                // either ladder the tridiagonal off-diagonal is positive,
                // so K reversal starts at (-1)^K and alternates.
                const int parity=odd[v] ? -spin : spin;
                for (int r=0;r<width;++r) {
                    const int index=4*r+2*(spin!=sign)+((j%2 ? -1 : 1)!=parity);
                    labels.emplace_back(v,index);
                    auto& level=result[v];
                    level.referenceEnergy[index]=rotor.eigenvalues()[r];
                    level.reference.col(index)=t.w*rotor.eigenvectors().col(r);
                }
            }
            if (!coupled || labels.empty()) continue;
            Eigen::SelfAdjointEigenSolver<MatrixXd> eig(h);
            if (eig.info()!=Eigen::Success) throw std::runtime_error("Coupled water rotation solve failed.");
            // Label by maximum product-state overlap within the exact
            // symmetry sector. Assign the least ambiguous parents first.
            MatrixXd overlap=ref.transpose()*eig.eigenvectors();
            const VectorXd best=overlap.cwiseAbs().rowwise().maxCoeff();
            std::vector<int> order(labels.size());
            std::iota(order.begin(),order.end(),0);
            std::stable_sort(order.begin(),order.end(),[&](int a,int c){return best[a]>best[c];});
            for (int row:order) {
                Eigen::Index col;
                overlap.row(row).cwiseAbs().maxCoeff(&col);
                const auto [v,index]=labels[row];
                auto& level=result[v];
                level.energy[index]=eig.eigenvalues()[col];
                const double phase=std::copysign(1.,overlap(row,col));
                for (int u=0;u<n;++u) {
                    const auto& w=b[odd[u]].w;
                    level.states.col(index).segment(u*m,m).noalias()=
                        phase*w*eig.eigenvectors().col(col).segment(start[u],w.cols());
                }
                overlap.col(col).setZero();
            }
        }
        return result;
    }

    // Act on all lower eigenvectors with the same signed dipole vector.
    // The permanent dipole on the diagonal interferes with transition
    // dipoles through the J-dependent admixtures of other vibrations.
    MatrixXd applyDipole(const Operators& op,const Parent& ground,const MatrixXd& a,const MatrixXd& b) {
        const int m=int(a.cols()),r=int(a.rows()),n=int(op.A.rows());
        MatrixXd result(n*r,m);
        for (int i=0;i<m;++i) {
            Eigen::Map<const MatrixXd> state(ground.states.col(i).data(),m,n);
            Eigen::Map<MatrixXd> dest(result.col(i).data(),r,n);
            dest.noalias()=(a*state)*op.muA.transpose();
            dest.noalias()+=(b*state)*op.muB.transpose();
        }
        return result;
    }
}

Contours coupledBands(const Operators& op,const AnharmonicSpectrum& s,const std::vector<bool>& odd,
    double kT,std::optional<int> last,const WaterCoupling& options,Stop cancel) {
    // The asymmetric-rotor ordering is needed only for states with
    // parent labels. Higher VCI states enter solely as mixing partners.
    const int parents=(std::min)(int(op.A.rows()),int(Contours{}.size()));
    if (!(op.A.diagonal().head(parents).array()>op.B.diagonal().head(parents).array()).all() ||
        !(op.B.diagonal().head(parents).array()>op.C.diagonal().head(parents).array()).all() ||
        op.C.diagonal().head(parents).minCoeff()<=0.)
        throw std::domain_error("Coupled H2O rotation requires A > B > C > 0.");
    // Beyond the coupling limit retain independent rotors for the
    // thermal tail. All contributions use one ground rotational partition.
    const double limit=kT ? last ? *last : std::ceil(std::sqrt(36.*kT/op.C(0,0))) : 0.;
    if (limit>96.) throw std::length_error("Water population exceeds the J limit.");
    const int end=int(limit);
    std::vector<Shell> shells(end+2);
    const int lastCoupled=(std::min)(options.maxJ,end);
    const double space=double(op.A.rows())*(lastCoupled+3);
    RunSurfaceJobs(options.jobs,shells.size(),64.*space*space,"Coupled H2O rotation",options.progress,cancel,
        [&](std::size_t task,Stop stop) {
            // Start the largest dense solves first. The last coupled
            // lower shell needs one more upper shell for its R branch.
            const bool coupled=int(task)<=lastCoupled+1;
            const int j=coupled ? lastCoupled+1-int(task) : int(task);
            shells[j]=solve(j,op,s,odd,coupled,stop);
        });

    double partition=0.;
    Contours bands;
    for (int j=0;j<=end;++j) {
        check(cancel);
        const auto& g=shells[j][0];
        // Choose once per lower shell, including its population. Across
        // the cutoff a shell may serve as a coupled upper state and an
        // independent lower state. Never cross the two eigenbases in one
        // matrix element or subtract energies from different models.
        const bool coupled=j<=lastCoupled;
        const auto& lowerEnergy=coupled ? g.energy : g.referenceEnergy;
        const int m=2*j+1;
        VectorXd population(m);
        for (int i=0;i<m;++i) {
            const double spin=(j+i)%2 ? 3. : 1.;
            population[i]=m*spin*(kT ? std::exp(-lowerEnergy[i]/kT) : 1.);
        }
        partition+=population.sum();
        for (int d=-1;d<=1;++d) {
            if (j+d<0 || (!j && !d)) continue;
            const auto& upper=shells[j+d];
            const int r=m+2*d;
            MatrixXd a=MatrixXd::Zero(r,m),b=a;
            for (int k=-j;k<=j;++k) for (int q=-1;q<=1;++q) {
                const double c=detail::dipoleCoupling(j,k,q,d);
                if (!c) continue;
                if (q) a(j+d+k+q,j+k)=-q*c*std::sqrt(.5);
                else b(j+d+k,j+k)=c;
            }
            MatrixXd mu;
            if (coupled) mu=applyDipole(op,g,a,b);
            for (int v=1;v<int(upper.size());++v) {
                const auto& e=upper[v];
                const auto& upperEnergy=coupled ? e.energy : e.referenceEnergy;
                MatrixXd amplitude;
                if (coupled) amplitude.noalias()=e.states.transpose()*mu;
                const double moment=odd[v] ? op.muA(v,0) : op.muB(v,0);
                const MatrixXd parent=e.reference.transpose()*(odd[v] ? a : b)*g.reference;
                for (int i=0;i<m;++i) for (int l=0;l<r;++l) {
                    // The in-plane a and b components both reverse Kc
                    // parity. Only b reverses Ka parity.
                    if ((d+i/2+l/2)%2==0 || (((d+i+l)%2!=0)!=odd[v])) continue;
                    const double bare=moment*parent(l,i);
                    const double nu=upperEnergy[l]-lowerEnergy[i],p=coupled ? amplitude(l,i) : bare;
                    const double weight=population[i]*p*p;
                    if (!(nu>0. && weight>1.e-30)) continue;
                    RotationalLine line{0,j,j+d,i,l,nu,weight,(j+i)%2 ? -1 : 1};
                    line.parentPhase=std::abs(bare)<1.e-15 ? 0 : p*bare<0. ? -1 : 1;
                    line.opticalAmplitude=odd[v] ? std::complex<double>(0.,parent(l,i)) : parent(l,i);
                    bands[v].push_back(line);
                }
            }
        }
    }
    if (!(partition>0. && std::isfinite(partition)))
        throw std::domain_error("Invalid coupled water partition sum.");
    for (auto& band:bands) for (auto& l:band) l.weight/=partition;
    return bands;
}
}
