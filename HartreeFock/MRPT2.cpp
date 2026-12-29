#include "MRPT2Contract.h"
#include "HartreeFockAlgorithm.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

namespace HartreeFock::PT {
    static void validateOptions(const ActiveSpace& s, const MRPT2Options& o)
    {
        if (o.method!=MRPT2Method::StronglyContractedNEVPT2 &&
            o.method!=MRPT2Method::PartiallyContractedNEVPT2 &&
            o.method!=MRPT2Method::SingleStateCASPT2)
            throw std::invalid_argument("Select a PT2 correction");
        if (o.backend!=PTBackend::Automatic && o.backend!=PTBackend::Reference &&
            o.backend!=PTBackend::Streamed)
            throw std::invalid_argument("Unknown PT2 backend");
        if (o.ipeaHartree!=0.) throw std::invalid_argument("Only zero-IPEA CASPT2 is supported");
        if ((o.shift!=ShiftKind::None && o.shift!=ShiftKind::Real &&
             o.shift!=ShiftKind::SpectralImaginary) || !std::isfinite(o.shiftHartree) ||
            o.shiftHartree<0. || (o.shift==ShiftKind::None)!=(o.shiftHartree==0.) ||
            (o.shift!=ShiftKind::None && o.method!=MRPT2Method::SingleStateCASPT2))
            throw std::invalid_argument("Invalid PT2 shift");
        for (double t : {o.metricAbsolute,o.metricRelative,o.linearTolerance,o.sourceThreshold})
            if (t<0. || !std::isfinite(t)) throw std::invalid_argument("Invalid PT2 threshold");
        if (o.linearTolerance==0. || o.maxIterations<=0 || o.parentColumns.empty())
            throw std::invalid_argument("Invalid PT2 solver limits or root list");
        std::vector<int> seen;
        for (int i : o.frozenInactive) {
            if (std::find(s.inactive.begin(),s.inactive.end(),i)==s.inactive.end() ||
                std::find(seen.begin(),seen.end(),i)!=seen.end())
                throw std::invalid_argument("PT2 frozen indices must be distinct inactive MOs");
            seen.push_back(i);
        }
    }

    void validate(const HartreeFockAlgorithm& hf,const CIResult& p,ParentMethod origin,
                  const std::vector<double>& weights,const MRPT2Options& o)
    {
        CI::check(&hf.terminate);
        validateOptions(p.space,o);
        const auto now=Spectral::ElectronicSpectrum::captureReference(hf);
        const auto& ref=p.spectrum.reference;
        if (ref.type!=now.type || ref.energyHartree!=now.energyHartree ||
            ref.occupiedAlpha!=now.occupiedAlpha || ref.occupiedBeta!=now.occupiedBeta ||
            ref.geometry.size()!=now.geometry.size() || p.aoIntegrals.expired() ||
            p.aoIntegrals.lock()!=hf.integralsRepository.GetSpatialIntegrals().identity().lock() ||
            p.aoSignature!=CI::aoSignature(hf))
            throw std::invalid_argument("PT2 requires the original HF reference and integrals");
        for (std::size_t i=0;i<ref.geometry.size();++i) {
            const auto& a=ref.geometry[i];
            const auto& b=now.geometry[i];
            if (a.Z!=b.Z || a.positionBohr.X!=b.positionBohr.X || a.positionBohr.Y!=b.positionBohr.Y ||
                a.positionBohr.Z!=b.positionBohr.Z) throw std::invalid_argument("Stale PT2 geometry");
        }
        const auto* mol=hf.integralsRepository.getMolecule();
        ValidateActiveSpace(p.space,hf.numberOfOrbitals,mol->alphaElectrons,mol->betaElectrons);
        const auto n=p.coefficients.cols();
        const auto dim=CIDimension(static_cast<int>(p.space.active.size()),p.space.nAlpha,p.space.nBeta);
        if (n<1 || p.orbitalsAO.size()==0 || dim!=std::size_t(p.coefficients.rows()) ||
            n!=p.totalHartree.size() || n!=p.spinSquared.size() || n!=p.residualNorm.size() ||
            p.sectorRoot.size()!=std::size_t(n) || !p.totalHartree.allFinite() ||
            !p.coefficients.allFinite() || !p.spinSquared.allFinite() || !p.residualNorm.allFinite())
            throw std::invalid_argument("Inconsistent PT2 parent dimensions or values");
        CI::startingOrbitals(hf,p.orbitalsAO);
        for (Index j=0;j<n;++j) {
            CI::check(&hf.terminate);
            if (p.residualNorm[j]<0. || p.residualNorm[j]>1.e-7 ||
                p.sectorRoot[j]<0 || std::size_t(p.sectorRoot[j])>=dim ||
                (j && p.sectorRoot[j]<=p.sectorRoot[j-1]) ||
                std::abs(p.coefficients.col(j).squaredNorm()-1.)>1.e-9 ||
                (j && (p.coefficients.leftCols(j).transpose()*p.coefficients.col(j)).norm()>1.e-8))
                throw std::invalid_argument("Invalid PT2 parent eigenvectors or residuals");
        }
        std::vector<bool> used(n);
        for (int j : o.parentColumns) {
            if (j<0 || j>=n || used[j]) throw std::invalid_argument("Invalid or duplicate PT2 parent column");
            used[j]=true;
        }
        if (origin==ParentMethod::CASSCF) {
            if (weights.empty() || weights.size()!=p.optimizedWeights.size() ||
                weights.size()>std::size_t(n) || p.objectiveHistory.empty() ||
                !(p.gradientNorm>=0. && p.gradientNorm<p.orbitalTolerance) ||
                !std::isfinite(p.orbitalTolerance))
                throw std::invalid_argument("PT2 requires a converged CASSCF objective");
            const double sum=std::accumulate(weights.begin(),weights.end(),0.);
            double objective=0.;
            for (std::size_t j=0;j<weights.size();++j) {
                if (!(weights[j]>=0. && std::abs(weights[j]/sum-p.optimizedWeights[j])<1.e-12))
                    throw std::invalid_argument("CASSCF weights do not match the optimized parent");
                objective+=p.totalHartree[j]*(weights[j]/sum);
            }
            if (!(std::abs(objective-p.objective)<1.e-9))
                throw std::invalid_argument("Stale CASSCF objective");
        } else if (origin!=ParentMethod::CASCI || !p.optimizedWeights.empty() || !weights.empty())
            throw std::invalid_argument("Invalid PT2 parent type or CASCI weights");
    }

    void validateRoot(const CIResult& p,int j,const CI::Space& space,const CIIntegrals& in)
    {
        const VectorXd c=p.coefficients.col(j);
        const VectorXd hc=CI::Direct(in,space).apply(c);
        if (!(std::abs(c.dot(hc)-p.totalHartree[j])<1.e-9 &&
              (hc-p.totalHartree[j]*c).norm()<=1.e-9+2.*p.residualNorm[j]))
            throw std::invalid_argument("PT2 cannot reconstruct the CAS root");
        if (!((CI::spinAction(space,c)-p.spinSquared[j]*c).norm()<1.e-7))
            throw std::invalid_argument("PT2 parent spin mismatch");
    }
}

namespace HartreeFock {
    using namespace PT;

    static MRPT2Estimate estimateFor(const ActiveSpace& s,const MRPT2Options& o,PTBackend backend)
    {
        const int c=int(s.inactive.size()), k=int(s.active.size()), v=int(s.external.size()), m=c+k+v;
        const bool full=backend==PTBackend::Reference;
        const double n=double(CIDimension(k,s.nAlpha,s.nBeta));
        double base=integralBytes(m,c,k,!full)+double(CI::densityWorkspace(s,false))+
            CI::Direct::workspace(k,s.nAlpha,s.nBeta)+8.*(10.*n+6.*m*m)+
            o.parentColumns.size()*(double(sizeof(MRPT2State))+8.*m+256.)+8192.;
        if (full) {
            const auto all=CI::allActive(m,c+s.nAlpha,c+s.nBeta);
            base+=CI::densityWorkspace(all,false)+double(CI::Direct::workspace(m,all.nAlpha,all.nBeta))
                +8.*(std::pow(double(m),4)+6.*CIDimension(m,all.nAlpha,all.nBeta));
        }
        if (o.method!=MRPT2Method::StronglyContractedNEVPT2)
            base+=contractionBytes(s,o,backend);
        // Only a few possible changes per spin pair, irrespective of how
        // many external patterns share a charged active sector.
        double peak=0.;
        const int nc=c-int(o.frozenInactive.size());
        for (int na=(std::max)(0,s.nAlpha-(std::min)(v,2));na<=(std::min)(k,s.nAlpha+(std::min)(nc,2));++na)
            for (int nb=(std::max)(0,s.nBeta-(std::min)(v,2));nb<=(std::min)(k,s.nBeta+(std::min)(nc,2));++nb) {
                if (std::abs(na+nb-s.nAlpha-s.nBeta)>2) continue;
                const auto sub=CI::allActive(k,na,nb);
                peak=(std::max)(peak,CI::densityWorkspace(sub,false)+double(CI::Direct::workspace(k,na,nb))
                    +8.*(6.*CIDimension(k,na,nb)+20.*m));
            }
        const auto count=[](double z){return 1.+z+z*(z+1.)/2.;};
        const auto max=(std::numeric_limits<std::size_t>::max)();
        return {CI::checkedBytes(count(nc)*count(v)-1.,max),CI::checkedBytes(base+peak,max),backend};
    }

    MRPT2Estimate EstimateMRPT2(const ActiveSpace& s,const MRPT2Options& o)
    {
        validateOptions(s,o);
        CIDimension(int(s.active.size()),s.nAlpha,s.nBeta);
        const int c=int(s.inactive.size()),m=c+int(s.active.size())+int(s.external.size());
        ValidateActiveSpace(s,m,c+s.nAlpha,c+s.nBeta);
        if (o.backend!=PTBackend::Automatic) return estimateFor(s,o,o.backend);
        // The small dense CASPT2 path also supplies the complete pole spectrum.
        // Avoid counting the full CI sector at all for large basis sets.
        if (o.method==MRPT2Method::SingleStateCASPT2 && m<=12) {
            const auto limit=o.workspaceBytes ? o.workspaceBytes : CIWorkspaceLimit({});
            try {
                const auto ref=estimateFor(s,o,PTBackend::Reference);
                if (ref.workspaceBytes<=limit && ref.workspaceBytes<=32u*1024*1024) return ref;
            } catch (const std::length_error&) {
                // A reference dimension can overflow even when streaming fits.
            }
        }
        return estimateFor(s,o,PTBackend::Streamed);
    }

    std::vector<MRPT2State> CalculateMRPT2(const HartreeFockAlgorithm& hf,const CIResult& p,
        ParentMethod origin,const std::vector<double>& weights,const MRPT2Options& o)
    {
        CI::check(&hf.terminate);
        const auto estimate=EstimateMRPT2(p.space,o);
        const auto limit=o.workspaceBytes ? o.workspaceBytes : CIWorkspaceLimit({});
        if (estimate.workspaceBytes>limit)
            throw std::length_error("PT2 workspace exceeded. Reduce the active space or use the streamed backend.");
        validate(hf,p,origin,weights,o);
        const CI::Space parent(p.space,&hf.terminate);
        std::vector<MRPT2State> result;
        result.reserve(o.parentColumns.size());
        for (int j : o.parentColumns) {
            CI::check(parent.stop);
            MRPT2State out;
            out.parentColumn=j;
            out.sectorRoot=p.sectorRoot[j];
            out.parentHartree=p.totalHartree[j];
            out.spinSquared=p.spinSquared[j];
            out.parentWeights=p.optimizedWeights;
            out.origin=origin;
            out.method=o.method;
            out.shift=o.shift;
            out.shiftHartree=o.shiftHartree;
            out.backend=estimate.backend;
            out.sourceThreshold=o.sourceThreshold;
            out.metricAbsolute=o.metricAbsolute;
            out.metricRelative=o.metricRelative;
            out.linearTolerance=o.linearTolerance;
            out.frozenInactive=o.frozenInactive;
            out.peakEstimatedBytes=estimate.workspaceBytes;
            const auto start=Clock::now();
            const VectorXd root=p.coefficients.col(j);
            const auto gamma=CI::densities(parent,root,root,false).one;
            const bool full=out.backend==PTBackend::Reference;
            const auto a=integrals(hf,p,gamma,o.frozenInactive,!full,limit);
            validateRoot(p,j,parent,a.active);
            out.transformSeconds=seconds(start);
            Reference ref;
            if (full) {
                const auto t=Clock::now();
                ref=reference(a,parent,root,out.parentHartree,
                    hf.integralsRepository.getMolecule()->NuclearRepulsionEnergy());
                out.sourceSeconds=seconds(t);
            }
            const Problem job{a,parent,p.space,root,ref,o,out};
            if (o.method==MRPT2Method::StronglyContractedNEVPT2) stronglyContracted(job);
            else if (o.method==MRPT2Method::PartiallyContractedNEVPT2) partiallyContracted(job);
            else if (o.method==MRPT2Method::SingleStateCASPT2) caspt2(job);
            else throw std::invalid_argument("Unknown PT2 contraction");
            if (full && std::abs(ref.source.squaredNorm()-out.sourceNormSquared)>1.e-9)
                throw std::runtime_error("Incomplete PT2 source projection");
            out.referenceWeight=1./(1.+out.firstOrderNormSquared);
            out.totalHartree=out.parentHartree+out.correctionHartree;
            if (!std::isfinite(out.totalHartree) || !(out.referenceWeight>0.))
                throw std::runtime_error("Nonfinite PT2 energy or weight");
            CI::check(parent.stop);
            result.push_back(std::move(out));
        }
        return result;
    }
}
