#include "HFDerivatives.h"
#include "MP2DipoleDetail.h"
#include <Eigen/Cholesky>
#include "GaussianDerivatives.h"
#include "RestrictedHartreeFock.h"
#include "UnrestrictedHartreeFock.h"
#include "CISGeometry.h"
#include <Eigen/Eigenvalues>
#include <Eigen/LU>
#include <algorithm>
#include <array>
#include <cmath>

namespace HartreeFock {
namespace {
    using M=Eigen::MatrixXd;
    using V=Eigen::VectorXd;
    using SpinPair=std::array<M,2>;
    using Matrices=std::vector<M>;

    double dot(const M& a,const M& b) { return (a.array()*b.array()).sum(); }
    void check(const HartreeFockAlgorithm& hf) {
        if (hf.terminate) throw std::runtime_error("Derivative calculation cancelled");
    }

    struct Spin {
        M occ, virt, P, W, F;
        V eo, ev;
        int offset=0;
        int size() const { return int(occ.cols()*virt.cols()); }
        void init(const M& C,const V& energies,const std::vector<bool>& mask,const M& density,
                  const M& metric,unsigned electrons) {
            const int n=int(metric.rows()), no=int(std::count(mask.begin(),mask.end(),true));
            if (C.rows()!=n || C.cols()!=n || energies.size()!=n || mask.size()>size_t(n) ||
                unsigned(no)!=electrons || density.rows()!=n || density.cols()!=n ||
                !C.allFinite() || !density.allFinite() || !energies.allFinite() ||
                !(C.transpose()*metric*C).isIdentity(1.e-7))
                throw std::invalid_argument("Invalid HF orbital data");
            occ.resize(n,no); virt.resize(n,n-no); eo.resize(no); ev.resize(n-no);
            for (int i=0,o=0,v=0;i<n;++i) {
                if (i<int(mask.size()) && mask[i]) { occ.col(o)=C.col(i); eo[o++]=energies[i]; }
                else { virt.col(v)=C.col(i); ev[v++]=energies[i]; }
            }
            P=occ*occ.transpose();
            W=occ*eo.asDiagonal()*occ.transpose();
            if (!((P-density).norm()<1.e-7*(1+P.norm())))
                throw std::runtime_error("HF density inconsistent with occupied orbitals");
        }
    };

    // Apply the physical AO Coulomb and same-spin exchange operators. A
    // response matrix may have either sign and need not be idempotent.
    SpinPair interaction(const HartreeFockAlgorithm& hf,const SpinPair& p)
    {
        const int n=hf.numberOfOrbitals;
        const auto eriTable=hf.integralsRepository.GetSpatialIntegrals();
        SpinPair G{M::Zero(n,n),M::Zero(n,n)};
        for(int i=0;i<n;++i) {
            check(hf);
            for(int j=0;j<n;++j) for(int k=0;k<n;++k) for(int l=0;l<n;++l) {
                const double eri=eriTable(i,j,k,l);
                const double J=eri*(p[0](k,l)+p[1](k,l));
                for (int s=0;s<2;++s) {
                    G[s](i,j)+=J;
                    G[s](i,l)-=eri*p[s](k,j);
                }
            }
        }
        return G;
    }

    // Work entirely in the original AO basis, including for Cholesky SCF.
    struct Reference {
        const HartreeFockAlgorithm& hf;
        const Systems::Molecule& mol;
        int n,d;
        bool restricted;
        Spin channel[2];
        M P,W;
        Reference(const HartreeFockAlgorithm& ref,bool response)
            : hf(ref),mol(*ref.integralsRepository.getMolecule()),n(hf.numberOfOrbitals),
              d(int(3*mol.atoms.size())),restricted(false)
        {
            if (mol.ElectricField.Length()!=0.) throw std::invalid_argument("Derivatives require zero field");
            const auto& S=hf.GetOverlapMatrix().matrix;
            if (n<=0 || mol.CountNumberOfContractedGaussians()!=unsigned(n) ||
                S.rows()!=n || S.cols()!=n || !S.allFinite() || !S.isApprox(S.transpose(),1.e-10) ||
                hf.h.rows()!=n || hf.h.cols()!=n || !hf.h.allFinite() ||
                !hf.h.isApprox(hf.h.transpose(),1.e-10))
                throw std::invalid_argument("Invalid AO matrices for HF derivatives");
            if (const auto* r=dynamic_cast<const RestrictedHartreeFock*>(&hf)) {
                restricted=true;
                if (mol.alphaElectrons!=mol.betaElectrons)
                    throw std::invalid_argument("RHF derivatives require a closed shell");
                channel[0].init(r->C,r->eigenvals,r->occupied,r->DensityMatrix*.5,S,mol.alphaElectrons);
                channel[1]=channel[0];
            } else if (const auto* u=dynamic_cast<const UnrestrictedHartreeFock*>(&hf)) {
                channel[0].init(u->Cplus,u->eigenvalsplus,u->occupiedPlus,u->DensityMatrixPlus,S,mol.alphaElectrons);
                channel[1].init(u->Cminus,u->eigenvalsminus,u->occupiedMinus,u->DensityMatrixMinus,S,mol.betaElectrons);
            } else throw std::invalid_argument("Unsupported HF reference");
            channel[1].offset=channel[0].size();
            // Refuse an oversized response problem before contracting any
            // quartets or building the full derivative Fock matrices.
            if (response && double(size())*size()*24>1024.*1024*1024)
                throw std::length_error("Dense CPHF workspace exceeds 1 GiB");
            P=channel[0].P+channel[1].P;
            W=channel[0].W+channel[1].W;
            const auto G=interaction(hf,{channel[0].P,channel[1].P});
            for(int s=0;s<2;++s) {
                auto& z=channel[s];
                z.F=hf.h+G[s];
                const double residual=(z.F*z.occ-S*z.occ*z.eo.asDiagonal()).norm();
                if (!(residual<1.e-7*(1+z.eo.norm())))
                    throw std::runtime_error("Physical HF Fock residual too large for derivatives");
                if (response && !((z.F*z.virt-S*z.virt*z.ev.asDiagonal()).norm()<1.e-7*(1+z.ev.norm())))
                    throw std::runtime_error("Virtual HF orbitals inconsistent with the physical Fock matrix");
            }
        }
        int spins() const { return restricted ? 1 : 2; }
        int size() const { return channel[0].size()+(restricted ? 0 : channel[1].size()); }
    };

    // Excitation functional omega = F:D + T:M(T), where X is the normalized
    // singlet CIS amplitude matrix and T = Co X Cv^T.
    struct Excitation {
        M X,T,D,MT;
        V explicitPart;
        explicit Excitation(const Reference& r,const M& x) : X(x) {
            const auto& s=r.channel[0];
            if (!r.restricted || x.rows()!=s.occ.cols() || x.cols()!=s.virt.cols() ||
                !(std::abs(x.squaredNorm()-1.)<1.e-8))
                throw std::invalid_argument("Expected a normalized RHF CIS root");
            T=s.occ*X*s.virt.transpose();
            D=s.virt*(X.transpose()*X)*s.virt.transpose()-s.occ*(X*X.transpose())*s.occ.transpose();
            explicitPart=V::Zero(r.d);
        }
    };

    void validateMoments(const Reference& r) {
        const int n=r.n;
        const auto& moments=r.hf.GetMomentMatrix();
        for (const M* m:{&moments.matrix,&moments.matrixY,&moments.matrixZ})
            if (m->rows()!=n || m->cols()!=n || !m->allFinite() || !m->isApprox(m->transpose(),1.e-10))
                throw std::invalid_argument("Invalid AO position matrix");
        // S and h alone cannot detect a common shift of all nuclei.
        // Every AO of definite parity, Cartesian or spherical, has its first
        // moment at its own center.
        int i=0;
        for (const auto& atom:r.mol.atoms) {
            const Eigen::Vector3d center(atom.position.X,atom.position.Y,atom.position.Z);
            const int end=i+atom.CountNumberOfContractedGaussians(r.mol.spherical);
            for (;i<end;++i) {
                const Eigen::Vector3d cached(moments.matrix(i,i),moments.matrixY(i,i),moments.matrixZ(i,i));
                if (!((cached-center*r.hf.GetOverlapMatrix().matrix(i,i)).norm()<1.e-9*(1.+cached.norm())))
                    throw std::invalid_argument("AO position matrices no longer match the nuclear frame");
            }
        }
    }

    struct Explicit {
        HFDerivatives out;
        Matrices S;
        std::array<Matrices,2> F;
        explicit Explicit(const Reference& r,bool second,bool dipole,Excitation* cis) {
            Deriv::BasisDerivatives kernel(r.mol);
            const int n=r.mol.CartesianCount(),d=r.d;
            const bool response=second || dipole || cis;
            const auto nn=kernel.repulsion(second);
            auto& parts=out.gradientParts;
            parts.core=V::Zero(d);
            parts.eri=V::Zero(d);
            parts.pulay=V::Zero(d);
            parts.nuclear=nn.first;
            out.hessian=nn.second;
            if(response) {
                if (8.*d*n*n*3>1024.*1024*1024)
                    throw std::length_error("HF derivative matrices exceed 1 GiB");
                S.assign(d,M::Zero(n,n));
                F[0]=F[1]=S;
            }
            if(dipole) {
                validateMoments(r);
                out.dipoleJacobian=M::Zero(3,d);
                for(int a=0;a<d/3;++a)
                    out.dipoleJacobian.block<3,3>(0,3*a).diagonal().setConstant(r.mol.atoms[a].Z);
            }
            // T maps working coefficients to Cartesian coefficients and is
            // independent of nuclear coordinates. Expand densities once so
            // that each derivative quartet is still evaluated only once.
            const bool spherical=r.mol.spherical;
            const M transform=spherical ? r.mol.CartesianTransform() : M{};
            const auto expand=[&](const M& p) -> M {
                if (!spherical) return p;
                return transform*p*transform.transpose();
            };
            const auto project=[&](M& a) {
                if (spherical) a=(transform.transpose()*a*transform).eval();
            };
            const M P=expand(r.P),W=expand(r.W);
            const SpinPair spinP{expand(r.channel[0].P),expand(r.channel[1].P)};
            const M transition=cis ? expand(cis->T) : M{};
            if (cis) cis->MT.setZero(n,n);
            M overlap(n,n),core(n,n);
            for(int i=0;i<n;++i) {
                check(r.hf);
                for(int j=0;j<=i;++j) {
                    const auto pair=kernel.pair(i,j,second);
                    overlap(i,j)=overlap(j,i)=pair.overlap.value;
                    core(i,j)=core(j,i)=pair.core.value;
                    const double scale=i==j ? 1. : 2.;
                    const double p=scale*P(i,j),w=scale*W(i,j);
                    parts.core+=p*pair.core.first;
                    parts.pulay-=w*pair.overlap.first;
                    if(second) out.hessian+=p*pair.core.second-w*pair.overlap.second;
                    if(dipole) out.dipoleJacobian-=p*pair.position;
                    if(response) for(int x=0;x<d;++x) {
                        S[x](i,j)=S[x](j,i)=pair.overlap.first[x];
                        for(int s=0;s<2;++s) F[s][x](i,j)=F[s][x](j,i)=pair.core.first[x];
                    }
                }
            }
            // A geometry change invalidates the cached integrals. Compare
            // against them in the same angular basis used for SCF.
            project(overlap);
            project(core);
            const auto matches=[](const M& a,const M& cached,double tolerance) {
                return ((a-cached).array().abs()<tolerance*(1.+cached.array().abs())).all();
            };
            if (!matches(overlap,r.hf.GetOverlapMatrix().matrix,1.e-9) ||
                !matches(core,r.hf.h,1.e-8))
                throw std::invalid_argument("Geometry or basis changed since the HF calculation");
            // Stream each unique quartet once, expanding only its distinct
            // permutations into the energy and derivative Fock contractions.
            for(int u=0;u<n;++u) for(int v=0;v<=u;++v) {
                check(r.hf);
                for(int w=0;w<=u;++w) for(int z=0;z<=(u==w?v:w);++z) {
                    const auto g=kernel.eri(u,v,w,z,second);
                    double coeff=0., xc=0.;
                    auto term=[&](int i,int j,int k,int l) {
                        coeff+=P(i,j)*P(k,l);
                        for(int s=0;s<2;++s) {
                            const auto& p=spinP[s];
                            coeff-=p(i,l)*p(k,j);
                            if(response) for(int x=0;x<d;++x) {
                                F[s][x](i,j)+=P(k,l)*g.first[x];
                                F[s][x](i,l)-=p(k,j)*g.first[x];
                            }
                        }
                        if(cis) {
                            const auto& t=transition;
                            xc+=2*t(i,j)*t(k,l)-t(i,k)*t(j,l);
                            cis->MT(i,j)+=2*g.value*t(k,l);
                            cis->MT(i,k)-=g.value*t(j,l);
                        }
                    };
                    auto pairs=[&](int i,int j,int k,int l) {
                        term(i,j,k,l);
                        if(i!=j) term(j,i,k,l);
                        if(k!=l) term(i,j,l,k);
                        if(i!=j && k!=l) term(j,i,l,k);
                    };
                    pairs(u,v,w,z);
                    if(u!=w || v!=z) pairs(w,z,u,v);
                    parts.eri+=.5*coeff*g.first;
                    if(second) out.hessian+=.5*coeff*g.second;
                    if(cis) cis->explicitPart+=xc*g.first;
                }
            }
            for (auto& s:S) project(s);
            for (auto& channel:F) for (auto& f:channel) project(f);
            if (cis) project(cis->MT);
            out.gradient=parts.core+parts.eri+parts.pulay+parts.nuclear;
        }
    };
    void validate(const HartreeFockAlgorithm& hf) {
        check(hf);
        if (!hf.integralsRepository.getMolecule() || !hf.converged || !std::isfinite(hf.GetTotalEnergy()))
            throw std::invalid_argument("Analytical derivatives require converged HF");
    }
    // Real occupied-virtual response. Columns are indexed by occupied
    // orbital first, then virtual orbital as in getSpatialExcitations().
    struct Change {
        SpinPair P,F;
        V residual;
        double excitation=0.;
    };

    Change differentiateOrbitals(const Reference& r,const V& k,const Excitation* cis,
                                 const Explicit* e=nullptr,int x=-1)
    {
        const M S=e ? e->S[x] : M::Zero(r.n,r.n).eval();
        Change result;
        result.residual=V::Zero(r.size());
        SpinPair rotation;
        for(int s=0;s<r.spins();++s) {
            const auto& a=r.channel[s];
            const auto& o=a.occ;
            const auto& v=a.virt;
            M& K=rotation[s];
            K=M::Zero(v.cols(),o.cols());
            if (a.size()) K=Eigen::Map<const M>(k.data()+a.offset,v.cols(),o.cols());
            // Gauge: symmetric occupied-occupied and virtual-virtual blocks.
            const M dO=v*K-.5*a.P*S*o;
            result.P[s]=dO*o.transpose()+o*dO.transpose();
            if(cis) {
                const M dV=-o*(K.transpose()+o.transpose()*S*v)-.5*v*(v.transpose()*S*v);
                const M dT=dO*cis->X*v.transpose()+o*cis->X*dV.transpose();
                const M halfD=dV*(cis->X.transpose()*cis->X)*v.transpose()
                    -dO*(cis->X*cis->X.transpose())*o.transpose();
                result.excitation=2.*(dot(halfD,a.F)+dot(dT,cis->MT));
            }
        }
        if(r.restricted) result.P[1]=result.P[0];
        result.F=interaction(r.hf,result.P);
        for(int s=0;s<2;++s) {
            if(e) result.F[s]+=e->F[s][x];
            const auto& a=r.channel[s];
            if (s>=r.spins() || !a.size()) continue;
            const auto& K=rotation[s];
            M df=a.virt.transpose()*(result.F[s]*a.occ-S*a.occ*a.eo.asDiagonal());
            df+=a.ev.asDiagonal()*K-K*a.eo.asDiagonal();
            result.residual.segment(a.offset,a.size())=Eigen::Map<const V>(df.data(),a.size());
        }
        if(cis) result.excitation+=dot(cis->D,result.F[0]);
        return result;
    }

    // Closed-shell A+B in the occupied-virtual ordering used by Spin::init.
    // The AO implementation builds a full Coulomb and exchange matrix for
    // every column. For a grid of MP2 dipoles, a single MO transform per
    // response matrix is substantially cheaper. Keep the low-memory path
    // for other references and for CIS excitation derivatives.
    M restrictedResponse(const RestrictedHartreeFock& hf,const Spin& channel)
    {
        std::vector<int> occ,virt;
        for (int p=0;p<hf.numberOfOrbitals;++p)
            (p<int(hf.occupied.size()) && hf.occupied[p] ? occ : virt).push_back(p);
        GaussianIntegrals::MolecularOrbitalsIntegralsRepository mo(hf.integralsRepository);
        const auto eri=[&](int p,int q,int r,int s) { return mo.getElectronElectron(p,q,r,s,hf.C); };
        M result(channel.size(),channel.size());
        int col=0;
        for (int j:occ) for (int b:virt) {
            check(hf);
            int row=0;
            for (int i:occ) for (int a:virt)
                result(row++,col)=4.*eri(a,i,b,j)-eri(a,b,i,j)-eri(a,j,b,i);
            result(col,col)+=hf.eigenvals[b]-hf.eigenvals[j];
            ++col;
        }
        return result;
    }

    void checkResponse(const M& A)
    {
        if(!A.allFinite() || (A-A.transpose()).norm()>1.e-7*(1.+A.norm()))
            throw std::runtime_error("Asymmetric orbital response matrix");
    }

    M responseMatrix(const Reference& r,const Excitation* cis,V& source)
    {
        const int size=r.size();
        M A;
        const double pairs=.5*r.n*(r.n+1.);
        source.setZero(size);
        if (r.restricted && !cis && sizeof(double)*(1.5*pairs*pairs+double(size)*size)<1024.*1024*1024) {
            A=restrictedResponse(static_cast<const RestrictedHartreeFock&>(r.hf),r.channel[0]);
        } else {
            A.resize(size,size);
            for(int i=0;i<size;++i) {
                const auto column=differentiateOrbitals(r,V::Unit(size,i),cis);
                A.col(i)=column.residual;
                source[i]=column.excitation;
            }
        }
        checkResponse(A);
        return A;
    }

    M solveResponse(const M& A,const M& rhs,double& residual,const Reference* structural=nullptr,
                    bool dipole=false)
    {
        if(!rhs.allFinite()) throw std::runtime_error("Nonfinite CPHF right hand side");
        const int size=int(A.rows());
        M solution=M::Zero(size,rhs.cols());
        if(size) {
            constexpr double threshold=1.e-11;
            Eigen::FullPivLU<M> solver(A);
            if(solver.isInvertible() && solver.rcond()>=threshold)
                solution=solver.solve(rhs);
            else {
                // In a degenerate open-shell state (e.g. OH) rotating the
                // occupied pi component about the bond costs no energy.
                // Use the minimum-norm structural response only if the
                // undetermined rotations leave the requested dipole fixed.
                // The unprojected residual below checks all nuclear sources.
                if (!structural || structural->restricted ||
                    structural->mol.alphaElectrons==structural->mol.betaElectrons)
                    throw std::runtime_error("Ill-conditioned HF response at this geometry");
                check(structural->hf);
                Eigen::SelfAdjointEigenSolver<M> eig(A);
                if (eig.info()!=Eigen::Success || !eig.eigenvalues().allFinite())
                    throw std::runtime_error("HF response diagonalization failed");
                const double cutoff=threshold*eig.eigenvalues().cwiseAbs().maxCoeff();
                if (eig.eigenvalues().cwiseAbs().minCoeff()>cutoff)
                    throw std::runtime_error("Ill-conditioned HF response at this geometry");
                M components=eig.eigenvectors().transpose()*rhs;
                for(int i=0;i<size;++i) {
                    if(std::abs(eig.eigenvalues()[i])>cutoff) {
                        components.row(i)/=eig.eigenvalues()[i];
                        continue;
                    }
                    components.row(i).setZero();
                    if (dipole) {
                        const auto change=differentiateOrbitals(*structural,eig.eigenvectors().col(i),nullptr);
                        const auto& moments=structural->hf.GetMomentMatrix();
                        const M density=change.P[0]+change.P[1];
                        for(const auto* axis:{&moments.matrix,&moments.matrixY,&moments.matrixZ})
                            if (!(std::abs(dot(density,*axis))<1.e-8))
                                throw std::runtime_error("Ambiguous dipole in a degenerate HF state. "
                                    "The dipole depends on orbital orientation. If using numerical dipole "
                                    "derivatives, check their dependence on orientation and step size.");
                    }
                }
                solution.noalias()=eig.eigenvectors()*components;
            }
            residual=(A*solution-rhs).norm()/(1.+rhs.norm());
            if (!(residual<1.e-8))
                throw std::runtime_error("CPHF residual too large");
        }
        return solution;
    }

    void response(const Reference& r,Explicit& e,const Excitation* cis)
    {
        const int size=r.size();
        V source;
        M A=responseMatrix(r,cis,source), rhs(size,r.d);
        for(int x=0;x<r.d;++x) {
            const auto trial=differentiateOrbitals(r,V::Zero(size),cis,&e,x);
            rhs.col(x)=-trial.residual;
            if(cis) e.out.gradient[x]+=cis->explicitPart[x]+trial.excitation;
        }
        // Z solves A^T Z = -d(omega)/dK. The fixed-coordinate residual
        // derivative is -rhs. No displaced SCF or finite differencing.
        if (cis) {
            if(!rhs.allFinite()) throw std::runtime_error("Nonfinite CPHF right hand side");
            A.transposeInPlace();
            const M z=solveResponse(A,-source,e.out.responseResidual);
            e.out.gradient-=rhs.transpose()*z.col(0);
            return;
        }
        const M solution=solveResponse(A,rhs,e.out.responseResidual,&r,e.out.dipoleJacobian.size()!=0);
        const auto& moments=r.hf.GetMomentMatrix();
        const M* axes[]={&moments.matrix,&moments.matrixY,&moments.matrixZ};
        for(int y=0;y<r.d;++y) {
            const auto dy=differentiateOrbitals(r,solution.col(y),nullptr,&e,y);
            // Verify the physical differentiated Fock equations independently
            // of the factorized response matrix, one perturbation at a time.
            const double residual=dy.residual.norm()/(1.+rhs.col(y).norm());
            if (!(residual<1.e-8)) throw std::runtime_error("Differentiated HF residual too large");
            e.out.responseResidual=(std::max)(e.out.responseResidual,residual);
            for(int s=0;s<2;++s) {
                if(e.out.dipoleJacobian.size()) for(int b=0;b<3;++b)
                    e.out.dipoleJacobian(b,y)-=dot(dy.P[s],*axes[b]);
                if (!e.out.hessian.size()) continue;
                const auto& a=r.channel[s];
                // W=PFP for a unit-occupation spin density in the AO basis.
                const M half=dy.P[s]*a.F*a.P;
                const M dW=half+half.transpose()+a.P*dy.F[s]*a.P;
                for(int x=0;x<r.d;++x)
                    e.out.hessian(x,y)+=dot(dy.P[s],e.F[s][x])-dot(dW,e.S[x]);
            }
        }
    }
}

Eigen::MatrixXd RHFResponseMatrix(const RestrictedHartreeFock& hf) {
    validate(hf);
    Reference r(hf,true);
    V source;
    return responseMatrix(r,nullptr,source);
}

Eigen::Vector3d RelaxedDipole(const HartreeFockAlgorithm& hf,
                             const SpinPair& densityAO,const SpinPair& gradientVO) {
    return MP2DipoleDetail::relax(hf,densityAO,gradientVO,{});
}

Eigen::Vector3d MP2DipoleDetail::relax(const HartreeFockAlgorithm& hf,
                             const SpinPair& densityAO,const SpinPair& gradientVO,M A,M* densityCorrection) {
    validate(hf);
    Reference r(hf,true);
    validateMoments(r);
    for (int s=0;s<2;++s) {
        const auto& d=densityAO[s];
        const auto& g=gradientVO[s];
        const auto& a=r.channel[s];
        if (d.rows()!=r.n || d.cols()!=r.n || !d.allFinite() ||
            g.rows()!=a.virt.cols() || g.cols()!=a.occ.cols() || !g.allFinite())
            throw std::invalid_argument("Invalid density or orbital gradient for relaxed dipole");
    }

    // dE_corr/dK includes the change in the Fock matrix induced by
    // rotating the HF density. RHF has one rotation shared by both spins.
    const auto potential=interaction(hf,densityAO);
    V source=V::Zero(r.size());
    for (int s=0;s<2;++s) {
        const auto& a=r.channel[s];
        if (!a.size()) continue;
        const M g=gradientVO[s]+2.*a.virt.transpose()*potential[s]*a.occ;
        source.segment(r.restricted ? 0 : a.offset,a.size())+=Eigen::Map<const V>(g.data(),a.size());
    }

    // One adjoint solve gives the density response for all three axes.
    // For a field perturbation the explicit HF residual is Cv^T r Co.
    M correction=densityAO[0]+densityAO[1];
    if (!source.isZero(0.)) {
        const bool prepared=A.size()!=0;
        if (prepared) {
            if (!r.restricted || A.rows()!=r.size() || A.cols()!=r.size())
                throw std::invalid_argument("Invalid restricted MP2 response matrix");
            checkResponse(A);
        } else {
            V unused;
            A=responseMatrix(r,nullptr,unused);
        }
        A.transposeInPlace();
        double residual=0.;
        M z;
        if (prepared) {
            // A stable restricted determinant has a positive definite real
            // orbital Hessian. Verify against the full, unsymmetrized matrix.
            Eigen::LLT<M> solver(A);
            if (solver.info()==Eigen::Success && solver.rcond()>=1.e-11) {
                z=solver.solve(-source);
                if (!((A*z+source).norm()<1.e-8*(1.+source.norm()))) z.resize(0,0);
            }
        }
        if (!z.size()) z=solveResponse(A,-source,residual);
        for (int s=0;s<r.spins();++s) {
            const auto& a=r.channel[s];
            if (!a.size()) continue;
            const Eigen::Map<const M> block(z.data()+a.offset,a.virt.cols(),a.occ.cols());
            const M half=a.virt*block*a.occ.transpose();
            correction+=.5*(half+half.transpose());
        }
    }
    check(hf);
    const auto mu=hf.GetMoment();
    const auto& m=hf.GetMomentMatrix();
    const Eigen::Vector3d result(mu.X-dot(correction,m.matrix),
                                 mu.Y-dot(correction,m.matrixY),
                                 mu.Z-dot(correction,m.matrixZ));
    if (!result.allFinite()) throw std::runtime_error("Nonfinite relaxed dipole");
    if (densityCorrection) *densityCorrection=std::move(correction);
    return result;
}

HFDerivatives AnalyticalHF(const HartreeFockAlgorithm& hf,bool second,bool dipole) {
    validate(hf);
    Reference r(hf,second || dipole);
    Explicit e(r,second,dipole,nullptr);
    if(second || dipole) response(r,e,nullptr);
    check(hf);
    if (!e.out.gradient.allFinite() || !e.out.hessian.allFinite() || !e.out.dipoleJacobian.allFinite())
        throw std::runtime_error("Nonfinite HF derivative");
    return std::move(e.out);
}

Eigen::VectorXd AnalyticalCIS(const RestrictedHartreeFock& hf,const CISGeometry& state) {
    validate(hf);
    const auto& mol=*hf.integralsRepository.getMolecule();
    if (state.molecule.atoms.size()!=mol.atoms.size() || state.molecule.spherical!=mol.spherical ||
        state.molecule.alphaElectrons!=mol.alphaElectrons || state.molecule.betaElectrons!=mol.betaElectrons)
        throw std::invalid_argument("CIS gradient needs the matching molecule");
    for (size_t i=0;i<mol.atoms.size();++i)
        if (state.molecule.atoms[i].Z!=mol.atoms[i].Z ||
            !(state.molecule.atoms[i].position==mol.atoms[i].position))
            throw std::invalid_argument("CIS state and derivative geometry disagree");
    if (state.orbitals.rows()!=hf.C.rows() || state.orbitals.cols()!=hf.C.cols() ||
        !state.orbitals.isApprox(hf.C,1.e-9))
        throw std::invalid_argument("CIS gradient needs the matching reference orbitals");
    Reference r(hf,true);
    Excitation cis(r,state.amplitudes);
    Explicit e(r,false,false,&cis);
    const double gap=dot(cis.D,r.channel[0].F)+dot(cis.T,cis.MT);
    if (!(std::abs(gap-state.gapHartree)<1.e-7))
        throw std::invalid_argument("CIS energy and amplitudes disagree");
    // A Rayleigh quotient alone also accepts a nonstationary linear
    // combination of eigenstates. The response assumes a true eigenvector.
    const auto& s=r.channel[0];
    const M residual=cis.X*(s.virt.transpose()*s.F*s.virt)
        -(s.occ.transpose()*s.F*s.occ)*cis.X+s.occ.transpose()*cis.MT*s.virt-gap*cis.X;
    if (!(gap>0. && residual.norm()<1.e-7*(1.+gap)))
        throw std::invalid_argument("CIS gradient requires a converged eigenstate");
    response(r,e,&cis);
    check(hf);
    if (!e.out.gradient.allFinite()) throw std::runtime_error("Nonfinite CIS gradient");
    return std::move(e.out.gradient);
}
}
