#include "CIDetail.h"
#include "CIDirect.h"
#include "CISelective.h"
#include "CISolver.h"
#include "HartreeFockAlgorithm.h"
#include <Eigen/Eigenvalues>
#include <algorithm>
#include <cmath>
#include <numeric>
#include <limits>

namespace HartreeFock {
    using namespace CI;

    std::vector<std::vector<int>> CIStrings(int k, int n)
    {
        const auto count=CIDimension(k,n,0);
        checkedBytes(double(count)*(48.+4.*n),CIWorkspaceLimit({}));
        std::vector<std::vector<int>> out;
        out.reserve(count);
        std::vector<int> s(n);
        std::iota(s.begin(),s.end(),0);
        // Increasing combinatorial rank, with no machine-word limit on k.
        for (;;) {
            out.push_back(s);
            int i=0;
            while (i<n && s[i]+1==(i+1<n?s[i+1]:k)) ++i;
            if (i==n) break;
            ++s[i];
            std::iota(s.begin(),s.begin()+i,0);
        }
        return out;
    }

    static Index rankOf(const std::vector<int>& s)
    {
        Index rank=0;
        for (int i=0; i<static_cast<int>(s.size()); ++i)
            rank+=choose(s[i],i+1);
        return rank;
    }

    CI::Strings::Strings(int k, int n, Stop stop)
        : occ(CIStrings(k,n)), links(occ.size())
    {
        for (std::size_t i=0; i<occ.size(); ++i) {
            check(stop);
            links[i].reserve(std::size_t(n)*(k-n+1));
            for (int q : occ[i]) {
                auto s=occ[i];
                const int sign=act(s,q,false);
                for (int p=0; p<k; ++p) {
                    const int phase=act(s,p,true);
                    if (!phase) continue;
                    links[i].push_back({p,q,sign*phase,rankOf(s)});
                    act(s,p,false);
                }
            }
        }
    }

    CI::Space::Space(const ActiveSpace& s, Stop cancel) : k(static_cast<int>(s.active.size())),
        alpha(k,s.nAlpha,cancel), beta(k,s.nBeta,cancel), rows(alpha.occ.size()),
        cols(beta.occ.size()), dim(rows*cols), stop(cancel) {}

    std::vector<int> CI::Space::determinant(Index d) const
    {
        auto occ=alpha.occ[d%rows];
        for (int p : beta.occ[d/rows]) occ.push_back(k+p);
        return occ;
    }

    namespace {
        struct SlaterCondon {
            const CIIntegrals& in;
            int k;
            double g(int p, int q, int r, int s) const {
                double x=0.;
                if (p/k==r/k && q/k==s/k)
                    x=in.eri((p%k)*k+r%k,(q%k)*k+s%k);
                if (p/k==s/k && q/k==r/k)
                    x-=in.eri((p%k)*k+s%k,(q%k)*k+r%k);
                return x;
            }
            double diagonal(const std::vector<int>& occ) const {
                double x=0.;
                for (int p : occ) {
                    x+=in.h(p%k,p%k);
                    for (int q : occ) if (p<q) x+=g(p,q,p,q);
                }
                return in.core+x;
            }
            // Independent pair evaluation for the small dense reference.
            double element(const std::vector<int>& bra, const std::vector<int>& ket) const {
                int add[2], del[2], n=0, m=0;
                for (int p : bra) if (!std::binary_search(ket.begin(),ket.end(),p)) {
                    if (n==2) return 0.;
                    add[n++]=p;
                }
                if (!n) return diagonal(ket);
                for (int r : ket)
                    if (!std::binary_search(bra.begin(),bra.end(),r)) del[m++]=r;
                auto tmp=ket;
                const int p=add[0], r=del[0];
                int sign=act(tmp,r,false);
                if (n==1) {
                    double x=in.h(p%k,r%k);
                    for (int t : tmp) x+=g(p,t,r,t);
                    return sign*act(tmp,p,true)*x;
                }
                sign*=act(tmp,del[1],false);
                sign*=act(tmp,add[1],true);
                sign*=act(tmp,p,true);
                return sign*g(p,add[1],r,del[1]);
            }
        };

        struct SolvePlan {
            std::size_t bytes, operatorBytes;
            int roots; // zero denotes the dense reference
        };

        SolvePlan preflight(const CIRequest& req, int retryRoots=0)
        {
            const auto& s=req.space;
            const int k=static_cast<int>(s.active.size());
            const auto dim=CIDimension(k,s.nAlpha,s.nBeta);
            const double n=static_cast<double>(dim);
            const auto limit=CIWorkspaceLimit(req);
            if (dim>static_cast<std::size_t>((std::numeric_limits<int>::max)()) || k>46340)
                throw std::length_error("CI index range exceeded");
            if (req.stateCount<0 || !(req.residualTolerance>0.) ||
                !std::isfinite(req.residualTolerance) || req.maxSubspace<0 || req.maxIterations<1)
                throw std::invalid_argument("Invalid CI root count or convergence controls");
            if (req.twiceSpin) {
                const int t=*req.twiceSpin;
                const int ne=s.nAlpha+s.nBeta;
                if (t<std::abs(s.nAlpha-s.nBeta) || t>(std::min)(ne,2*k-ne) || (ne-t)%2)
                    throw std::invalid_argument("Requested spin is incompatible with the active populations");
            }
            double bytes=double(densityWorkspace(s,false))+
                8.*(std::pow(double(k),4)+7.*k*k+12.*n+n*(s.nAlpha+s.nBeta));
            const int d=static_cast<int>(dim);
            const int wanted=req.stateCount ? (std::min)(d,req.stateCount) : d;
            const double denseBytes=bytes+8.*n*(9.*n+2.*k+8.);
            if (req.algorithm==CIAlgorithm::Dense ||
                (req.algorithm==CIAlgorithm::Automatic &&
                 (wanted>=d/3 || (d<=512 && denseBytes<=double(limit)))))
                return {checkedBytes(denseBytes,limit),0,0};

            // Ask for one extra root to detect an incomplete degenerate cluster.
            const int roots=retryRoots ? retryRoots : wanted+(wanted<d);
            bytes+=double(Direct::workspace(k,s.nAlpha,s.nBeta));
            const auto base=checkedBytes(bytes,limit);
            const auto preferred=davidsonWorkspace(d,roots,req.maxSubspace);
            const int minimum=roots+(std::min)(d-roots,roots);
            const auto needed=davidsonWorkspace(d,roots,minimum);
            checkedBytes(bytes+double(needed),limit);
            return {base+(std::min)(limit-base,preferred),base,roots};
        }
    }

    MatrixXd CI::dense(const CIIntegrals& in,const Space& space)
    {
        const SlaterCondon sc{in,space.k};
        std::vector<std::vector<int>> states;
        for (Index d=0; d<space.dim; ++d) states.push_back(space.determinant(d));
        MatrixXd h(space.dim,space.dim);
        for (Index d=0; d<space.dim; ++d) {
            check(space.stop);
            for (Index e=d; e<space.dim; ++e)
                h(d,e)=h(e,d)=sc.element(states[e],states[d]);
        }
        return h;
    }

    namespace {
        // Resolve S^2 before selecting roots, rotating nearby eigenspaces.
        // A truncated boundary cluster is retried by the iterative caller.
        template<class Product>
        bool selectStates(const Space& space, const CIRequest& req, const VectorXd& energies,
            const MatrixXd& vectors, Product product, CIResult& out)
        {
            std::vector<VectorXd> roots;
            std::vector<double> spins, totals, residuals;
            std::vector<int> ids;
            const Index wanted=req.stateCount?req.stateCount:space.dim;
            const double spinTolerance=(std::max)(1.e-7,50.*req.residualTolerance);
            for (Index first=0;first<energies.size() && static_cast<Index>(roots.size())<wanted;) {
                check(space.stop);
                Index end=first+1;
                // Eigenvector errors scale as roundoff / energy separation.
                // Even with a tiny H residual, different spins at stretched
                // bonds can mix above the spin tolerance. Re-diagonalize H
                // within each spin below and still check every H residual.
                const double roundoff=64.*std::numeric_limits<double>::epsilon()*
                    (std::max)(1.,std::abs(energies[first]));
                const double cluster=(std::max)(roundoff/spinTolerance,
                    (std::min)(1.e-9,req.residualTolerance*.5));
                // A close singlet/triplet pair can straddle the edge of a
                // window measured from the first root. Split only at a gap.
                while (end<energies.size() && energies[end]-energies[end-1]<=cluster) ++end;
                if (end==energies.size() && end<space.dim) return false;
                MatrixXd u=vectors.middleCols(first,end-first);
                MatrixXd su=spinAction(space,u);
                VectorXd relative=energies.segment(first,end-first).array()-energies[first];
                if (u.cols()>1) {
                    Eigen::SelfAdjointEigenSolver<MatrixXd> spin(u.transpose()*su);
                    if (spin.info()!=Eigen::Success) throw std::runtime_error("CI spin resolution failed");
                    // S^2 does not fix a basis within a repeated spin block.
                    // Diagonalize H there again so nearby distinct levels of
                    // that spin retain their own energies and transition moments.
                    const auto& ss=spin.eigenvalues();
                    if (ss.maxCoeff()-ss.minCoeff()>.5) {
                        MatrixXd rotation=spin.eigenvectors();
                        const VectorXd original=relative;
                        for (Index a=0,b=0;a<ss.size();a=b) {
                            while (b<ss.size() && ss[b]-ss[a]<.5) ++b;
                            auto block=rotation.middleCols(a,b-a);
                            Eigen::SelfAdjointEigenSolver<MatrixXd> rootsH(
                                block.transpose()*original.asDiagonal()*block);
                            if (rootsH.info()!=Eigen::Success)
                                throw std::runtime_error("CI degenerate block diagonalization failed");
                            block=(block*rootsH.eigenvectors()).eval();
                            relative.segment(a,b-a)=rootsH.eigenvalues();
                        }
                        u=(u*rotation).eval();
                        su=(su*rotation).eval();
                    }
                }
                // The spin eigensolver orders a cluster by S^2, which can
                // reverse physically distinct roots separated by a tiny gap.
                // Restore energy order before enforcing the caller's root cap.
                std::vector<std::pair<double,int>> order;
                for (int j=0;j<u.cols();++j)
                    order.emplace_back(relative[j],j);
                std::sort(order.begin(),order.end());
                for (Index rank=0;rank<u.cols() && static_cast<Index>(roots.size())<wanted;++rank) {
                    const int j=order[rank].second;
                    const auto x=u.col(j);
                    const double ss=x.dot(su.col(j));
                    const int t=static_cast<int>(std::round(std::sqrt(1.+4.*(std::max)(0.,ss))-1.));
                    if ((su.col(j)-.25*t*(t+2.)*x).norm()>spinTolerance) {
                        if (energies.size()<space.dim) return false;
                        throw std::runtime_error("CI spin eigenstate unresolved");
                    }
                    if (req.twiceSpin && *req.twiceSpin!=t) continue;
                    const VectorXd hx=product(x);
                    const double energy=hx.dot(x), residual=(hx-energy*x).norm();
                    if (!(residual<=req.residualTolerance))
                        throw std::runtime_error("CI eigenpair residual exceeded tolerance");
                    ids.push_back(static_cast<int>(first+rank));
                    spins.push_back(ss);
                    totals.push_back(energy);
                    residuals.push_back(residual);
                    roots.emplace_back(x);
                }
                first=end;
            }
            if (static_cast<Index>(roots.size())<wanted && energies.size()<space.dim) return false;
            if (roots.empty()) throw std::runtime_error("No CI states for the requested spin");
            const Index n=static_cast<Index>(roots.size());
            out.sectorRoot=std::move(ids);
            out.totalHartree=Eigen::Map<VectorXd>(totals.data(),n);
            out.residualNorm=Eigen::Map<VectorXd>(residuals.data(),n);
            out.spinSquared=Eigen::Map<VectorXd>(spins.data(),n);
            out.coefficients.resize(space.dim,n);
            out.naturalOccupations.resize(space.k,n);
            for (Index j=0;j<n;++j) {
                out.coefficients.col(j)=roots[j];
                const auto one=densities(space,roots[j],roots[j],false).one;
                Eigen::SelfAdjointEigenSolver<MatrixXd> occ(one,Eigen::EigenvaluesOnly);
                if (occ.info()!=Eigen::Success) throw std::runtime_error("CI natural occupations failed");
                out.naturalOccupations.col(j)=occ.eigenvalues().reverse();
            }
            out.objective=out.totalHartree[0];
            return true;
        }
    }

    CIResult SolveCI(const CIIntegrals& in,const CIRequest& req,Stop stop)
    {
        check(stop);
        const auto& s=req.space;
        const int k=static_cast<int>(s.active.size()), nc=static_cast<int>(s.inactive.size());
        const int m=k+nc+static_cast<int>(s.external.size());
        const auto plan=preflight(req);
        ValidateActiveSpace(s,m,s.nAlpha+nc,s.nBeta+nc);
        CIResult out;
        out.workspaceEstimate=plan.bytes;
        if (!std::isfinite(in.core) || in.h.rows()!=k || in.h.cols()!=k ||
            in.eri.rows()!=k*k || in.eri.cols()!=k*k || !in.h.allFinite() ||
            !in.eri.allFinite() || !in.h.isApprox(in.h.transpose(),1.e-10) ||
            !in.eri.isApprox(in.eri.transpose(),1.e-10))
            throw std::invalid_argument("Invalid CI Hamiltonian dimensions or symmetry");
        for (int p=0;p<k;++p) for (int q=0;q<p;++q)
            if (!in.eri.col(p*k+q).isApprox(in.eri.col(q*k+p),1.e-10))
                throw std::invalid_argument("CI needs spatial ERIs in chemists' order");
        out.space=s;
        const Space space(s,stop);
        if (plan.roots) {
            const Direct op(in,space);
            const auto diag=op.diagonal();
            const int d=static_cast<int>(space.dim);
            auto current=plan;
            auto apply=[&](const VectorXd& x) {++out.products; return op.apply(x);};
            for (;;) {
                const auto eig=davidson(apply,diag,current.roots,.1*req.residualTolerance,
                    CIWorkspaceLimit(req)-current.operatorBytes,req.maxSubspace,req.maxIterations);
                out.restarts+=eig.restarts;
                if (selectStates(space,req,eig.energies,eig.vectors,apply,out)) return out;

                // Spin selection can skip lower states of other multiplicities.
                // Recheck the larger subspace before increasing the root count.
                const int next=current.roots+(std::min)(d-current.roots,(std::max)(2,current.roots/2));
                if (next==current.roots) throw std::runtime_error("CI spin resolution failed");
                current=preflight(req,next);
                out.workspaceEstimate=(std::max)(out.workspaceEstimate,current.bytes);
            }
        }
        // A scalar shift leaves eigenvectors unchanged. Near dissociation the
        // spin splittings can be tiny compared with the common binding energy.
        // Center the diagonal so that the eigensolver's backward error scales
        // with the active spectrum. Check residuals against the original H.
        MatrixXd h=dense(in,space);
        const VectorXd diagonal=h.diagonal();
        const double center=diagonal.mean();
        h.diagonal().array()-=center;
        Eigen::SelfAdjointEigenSolver<MatrixXd> eig(h);
        h.diagonal()=diagonal;
        check(stop);
        if (eig.info()!=Eigen::Success || !eig.eigenvalues().allFinite())
            throw std::runtime_error("CI eigensolver failed");
        selectStates(space,req,eig.eigenvalues().array()+center,eig.eigenvectors(),
            [&](const auto& x) {return h*x;},out);
        return out;
    }

    CIResult CalculateFCI(const HartreeFockAlgorithm& hf,const CIRequest& request)
    {
        check(&hf.terminate);
        const auto* mol=hf.integralsRepository.getMolecule();
        if (!mol) throw std::invalid_argument("Missing FCI molecular reference");
        CIRequest req=request;
        req.space=allActive(hf.numberOfOrbitals,mol->alphaElectrons,mol->betaElectrons);
        return CalculateCASCI(hf,req);
    }

    CIResult CalculateCASCI(const HartreeFockAlgorithm& hf,const CIRequest& req,
        const MatrixXd& supplied)
    {
        check(&hf.terminate);
        auto ref=Spectral::ElectronicSpectrum::captureReference(hf);
        const auto* mol=hf.integralsRepository.getMolecule();
        ValidateActiveSpace(req.space,hf.numberOfOrbitals,mol->alphaElectrons,mol->betaElectrons);
        const auto limit=CIWorkspaceLimit(req);
        const int m=hf.numberOfOrbitals, k=static_cast<int>(req.space.active.size());
        const bool subset=req.selective && k<m;
        const auto scratch=subset ? selectiveWorkspace(m,k) : transformWorkspace(m,k);
        const auto frame=checkedBytes(8.*m*m,limit);
        auto solve=req;
        if (frame>=limit) throw std::length_error("CI orbital workspace exceeded");
        solve.workspaceBytes=limit-frame;
        preflight(solve);
        checkedBytes(double(scratch),solve.workspaceBytes);
        auto C=startingOrbitals(hf,supplied);
        auto in=subset ? selective(hf,C,req.space,solve.workspaceBytes)
                       : transform(hf,C,req.space,solve.workspaceBytes);
        auto out=SolveCI(in,solve,&hf.terminate);
        out.workspaceEstimate=frame+(std::max)(scratch,out.workspaceEstimate);
        out.orbitalsAO=std::move(C);
        out.spectrum.reference=std::move(ref);
        out.aoIntegrals=hf.integralsRepository.GetSpatialIntegrals().identity();
        out.aoSignature=aoSignature(hf);
        if (req.wantTransitionMoments) properties(hf,out);
        return out;
    }
}
