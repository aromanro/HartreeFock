#include "CISGeometry.h"
#include "RestrictedConfigurationIInteractionSingles.h"
#include "CISRoots.h"
#include "CITracking.h"
#include <Eigen/LU>
#include <algorithm>
#include <cmath>
#include <limits>

namespace HartreeFock {
namespace {
    using M=Eigen::MatrixXd;
    using V=Eigen::VectorXd;

    // Each singlet is the sum of an alpha and a beta replacement divided
    // by sqrt(2). Replacing a column in place incorporates the fermion sign.
    // The overlap is det(O)*det(O_row,col) + det(O_row)*det(O_col).
    V project(const CISGeometry& prev,const M& cross,const M& C,int no,
              const std::atomic_bool& stop)
    {
        const int nv=int(C.cols())-no;
        if(prev.orbitals.rows()!=cross.rows() || !prev.orbitals.allFinite() || C.rows()!=cross.cols() ||
           prev.amplitudes.rows()!=no || prev.orbitals.cols()!=no+prev.amplitudes.cols() ||
           !prev.amplitudes.allFinite() || std::abs(prev.amplitudes.squaredNorm()-1.)>1.e-7)
            throw std::invalid_argument("Incompatible tracked CIS state");
        const M S=prev.orbitals.transpose()*cross*C;
        const M O=S.topLeftCorner(no,no);
        if (!S.allFinite()) throw std::invalid_argument("Nonfinite CIS cross overlap");
        Eigen::FullPivLU<M> factor(O);
        const double det=factor.determinant();
        if(!factor.isInvertible() || !(std::abs(det)>1.e-8 && std::abs(det)<=1.+1.e-6))
            throw std::runtime_error("CIS reference lost occupied overlap");
        // For S = [O B; C D], the row/column replacement determinant
        // divided by det(O) is the product of the two single replacements
        // plus (O^-1)_ji (D - C O^-1 B)_ab. Contract with X first, so all
        // overlaps require just one factorization instead of one per pair.
        const auto vo=S.bottomLeftCorner(prev.amplitudes.cols(),no);
        const auto vv=S.bottomRightCorner(prev.amplitudes.cols(),nv);
        const M col=factor.solve(S.topRightCorner(no,nv));
        const M u=factor.solve(prev.amplitudes);
        if(stop) throw std::runtime_error("CIS tracking cancelled");
        const double row=(vo.transpose().array()*u.array()).sum();
        const M order=(det*det)*(u*(vv-vo*col)+2.*row*col).transpose();
        return Eigen::Map<const V>(order.data(),order.size());
    }
}

CISGeometry EvaluateCISGeometry(const RestrictedHartreeFock& hf,int root,const CISGeometry* accepted,
                                Spectral::CISAlgorithm algorithm)
{
    const auto mol=hf.integralsRepository.getMolecule();
    if(!mol || hf.terminate || !hf.converged || !std::isfinite(hf.GetTotalEnergy()) ||
       hf.numberOfOrbitals<=0 || hf.nrOccupiedLevels>=unsigned(hf.numberOfOrbitals) ||
       hf.nrOccupiedLevels!=mol->alphaElectrons || hf.nrOccupiedLevels!=mol->betaElectrons)
        throw std::invalid_argument("CIS surface needs a converged closed shell");
    const int n=hf.numberOfOrbitals, no=hf.nrOccupiedLevels, nv=n-no;
    if(root<1 || root>static_cast<Eigen::Index>(no)*nv)
        throw std::invalid_argument("CIS surface needs a converged closed shell and a valid positive root");
    const auto& metric=hf.GetOverlapMatrix().matrix;
    if(mol->CountNumberOfContractedGaussians()!=unsigned(n) || hf.occupied.size()>size_t(n) ||
       hf.C.rows()!=n || hf.C.cols()!=n || !hf.C.allFinite() ||
       hf.h.rows()!=n || hf.h.cols()!=n || !hf.h.allFinite() ||
       metric.rows()!=n || metric.cols()!=n || !metric.allFinite() ||
       !(hf.C.transpose()*metric*hf.C).isIdentity(1.e-7))
        throw std::invalid_argument("Invalid CIS reference matrices");
    if(accepted) {
        const auto& old=accepted->molecule;
        if(old.atoms.size()!=mol->atoms.size() || old.alphaElectrons!=mol->alphaElectrons ||
           old.betaElectrons!=mol->betaElectrons)
            throw std::invalid_argument("Incompatible tracked CIS molecule");
        for(size_t i=0;i<old.atoms.size();++i)
            if(old.atoms[i].Z!=mol->atoms[i].Z)
                throw std::invalid_argument("Atom order changed during CIS tracking");
    }
    for(int i=0;i<hf.numberOfOrbitals;++i)
        if((i<int(hf.occupied.size()) && hf.occupied[i])!=(i<no))
            throw std::invalid_argument("CIS surface requires canonical ground-state occupations");
    RestrictedConfigurationIInteractionSingles cis(&hf);
    if(!cis.Init()) throw std::runtime_error("CIS initialization failed");
    V projected;
    if(accepted) {
        const auto cross=CICrossOverlap(accepted->molecule,*mol,&hf.terminate);
        projected=project(*accepted,cross,hf.C,no,hf.terminate);
        if (!projected.allFinite()) throw std::runtime_error("Nonfinite CIS projection");
    }
    const Eigen::Index dimension=Eigen::Index(no)*nv;
    if(dimension>(std::numeric_limits<int>::max)()) throw std::length_error("CIS space too large");
    const int size=static_cast<int>(dimension);
    // Keep an upper neighbor for the derivative's nondegeneracy check.
    int count=root+(root<size);
    constexpr double gapTolerance=1.e-8, ambiguity=1.e-3;
    for(;;) {
        const auto roots=cis.singletRoots({count,0.,algorithm});
        const auto& X=roots.eigenvectors();
        const auto& E=roots.eigenvalues();
        CISGeometry state;
        state.cisAlgorithm=roots.algorithm;
        Eigen::Index index=root-1;
        double phase=1.;
        if(accepted) {
            const V scores=X.transpose()*projected;
            state.overlap=scores.cwiseAbs().maxCoeff(&index);
            if(E.size()<size) {
                // A crossing can move the tracked root outside the current
                // prefix. The projection left outside the complete clusters
                // bounds every unseen overlap, even in a split last cluster.
                Eigen::Index complete=E.size()-1;
                while(complete && E[complete]-E[complete-1]<gapTolerance) --complete;
                const double bound=(projected-X.leftCols(complete)*scores.head(complete)).norm();
                if(index>=complete || bound+1.e-9>=state.overlap-ambiguity) {
                    count+=(std::min)(count,size-count);
                    continue;
                }
            }
            if (!(state.overlap>=.5 && state.overlap<=1.+1.e-6))
                throw std::runtime_error("Lost CIS root. Reduce the step.");
            for(Eigen::Index j=0;j<scores.size();++j)
                if(j!=index && std::abs(scores[j])>=state.overlap-ambiguity)
                    throw std::runtime_error("Ambiguous CIS root assignment. Reduce the step.");
            phase=scores[index]<0. ? -1. : 1.;
        }
        if((index>0 && E[index]-E[index-1]<gapTolerance) ||
           (index+1<E.size() && E[index+1]-E[index]<gapTolerance))
            throw std::runtime_error("A degenerate CIS root has no unique single-state derivative");
        state.gapHartree=E[index];
        state.root=int(index+1);
        state.molecule=*mol;
        state.orbitals=hf.C;
        state.amplitudes=phase*Eigen::Map<const M>(X.col(index).data(),nv,no).transpose();
        state.transitionDipole=-std::sqrt(2.)*phase*cis.getOccupiedVirtualPositionMatrix().transpose()*X.col(index);
        if(!state.transitionDipole.allFinite()) throw std::runtime_error("Nonfinite CIS transition dipole");
        return state;
    }
}
}
