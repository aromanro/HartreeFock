#include "EnergySurface.h"
#include "CCWorkspace.h"
#include "ChemUtils.h"
#include "CITracking.h"
#include "CISGeometry.h"
#include "Constants.h"
#include "HFDerivatives.h"
#include "MP2Dipole.h"
#include "RelativityDetail.h"
#include "SCFCancellation.h"
#include "RestrictedHartreeFock.h"
#include "UnrestrictedHartreeFock.h"

#include <Eigen/SVD>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <locale>
#include <mutex>
#include <sstream>
#include <stdexcept>
#include <type_traits>

namespace HartreeFock {
    using Eigen::MatrixXd;
    using Eigen::VectorXd;
    using Eigen::Vector3d;

    double SurfaceJobBytes(const SurfaceSpec& s,bool response)
    {
        const double n=s.molecule.CountNumberOfContractedGaussians();
        const double cart=s.molecule.CartesianCount(), pairs=n*(n+1.)/2.;
        const double electrons=s.molecule.ElectronsNumber();
        const double virtuals=(std::max)(0.,2*n-electrons);
        const double ov=electrons*virtuals;
        // Packed AO integrals, optional Cholesky transform or RHF cache,
        // plus SCF matrices, primitive intermediates, stacks and DIIS.
        const double packed=sizeof(double)*pairs*(pairs+1.)/2.;
        double bytes=64.*1024*1024+1024.*cart*cart+
            packed*(s.useOrthonormalBasis ? 4. : s.useLotsOfMemory ? 2. : 1.);
        if (response || s.method==PostHFMethod::CIS)
            bytes+=8.*(9.*s.molecule.atoms.size()*cart*cart+1.5*pairs*pairs+3.*ov*ov);
        if (s.method==PostHFMethod::CCSD || s.method==PostHFMethod::CCSD_T)
            bytes+=EOM::WorkspaceBytes(int(electrons),int(virtuals));
        else if (s.method && IsCI(*s.method))
            bytes+=s.ci.workspaceMiB>0 ? double(s.ci.workspaceMiB)*1024*1024 : double(CIWorkspaceLimit({}));
        else if (s.method==PostHFMethod::MP2) {
            // Restricted large systems transform only occupied slices, even
            // for relaxed dipoles. The spin-orbital route holds full blocks.
            if (s.restricted && n>=96 && !s.useOrthonormalBasis) {
                const double table=pairs*n*electrons/2.;
                bytes+=8.*(std::max)(2.*table,table+3.*ov*ov/16.);
            } else bytes+=8.*((s.restricted ? 1.5 : 3.)*pairs*pairs+ov*ov);
        }
        return bytes;
    }

    void FieldDiagnostics::include(const FieldDiagnostics& other)
    {
        evaluations+=other.evaluations;
        maximumChange=(std::max)(maximumChange,other.maximumChange);
        minimumOverlap=(std::min)(minimumOverlap,other.minimumOverlap);
        maxResidual=(std::max)(maxResidual,other.maxResidual);
    }

    struct SurfaceAnchor {
        SurfaceSpec spec;
        double energy = 0.;
        MatrixXd alpha, beta; // occupied columns in the original AO basis
        std::shared_ptr<const CIFrame> ci;
        std::optional<CISGeometry> cis;
    };

    namespace {
        using Stop = const std::atomic_bool*;
        void check(Stop cancel)
        {
            if (cancel && *cancel) throw std::runtime_error("Structure calculation cancelled.");
        }

        void validateDipole(const SurfaceSpec& s)
        {
            if (s.dipoleMethod==DipoleMethod::Default) return;
            if (s.scalarCorrection || s.quantity!=CIScanQuantity::GroundTotal ||
                (s.method!=PostHFMethod::MP2 && s.method!=PostHFMethod::CCSD && s.method!=PostHFMethod::CCSD_T))
                throw std::invalid_argument("Correlated dipoles require ground-state MP2, CCSD or CCSD(T).");
            if (s.dipoleMethod==DipoleMethod::FiniteField) {
                if (!(s.fieldStep>=1.e-6 && s.fieldStep<=.05))
                    throw std::invalid_argument("Use a field step from 1e-6 to 0.05 au.");
            } else if (s.dipoleMethod!=DipoleMethod::RelaxedMP2 || s.method!=PostHFMethod::MP2)
                throw std::invalid_argument("The relaxed MP2 dipole requires an MP2 surface.");
        }

        bool sameBasis(const Systems::AtomWithShells& a, const Systems::AtomWithShells& b)
        {
            if (a.Z != b.Z || a.shells.size() != b.shells.size()) return false;
            for (size_t s = 0; s < a.shells.size(); ++s) {
                const auto& left = a.shells[s].basisFunctions;
                const auto& right = b.shells[s].basisFunctions;
                if (left.size() != right.size()) return false;
                for (size_t i = 0; i < left.size(); ++i) {
                    const auto& p = left[i].gaussianOrbitals;
                    const auto& q = right[i].gaussianOrbitals;
                    if (p.size() != q.size() || left[i].angularMomentum.GetTotalCanonicalIndex() !=
                        right[i].angularMomentum.GetTotalCanonicalIndex()) return false;
                    for (size_t j = 0; j < p.size(); ++j)
                        if (p[j].alpha != q[j].alpha || p[j].coefficient != q[j].coefficient ||
                            p[j].normalizationFactor != q[j].normalizationFactor) return false;
                }
            }
            return true;
        }

        // A different dipole request can reuse the electronic state as a
        // trial anchor, but must not reuse moments from the previous model.
        bool sameDipole(const SurfaceSpec& s,const SurfaceSpec& old)
        {
            if (s.dipoleMethod!=old.dipoleMethod) return false;
            if (s.dipoleMethod==DipoleMethod::FiniteField) return s.fieldStep==old.fieldStep;
            if (s.dipoleMethod==DipoleMethod::RelaxedMP2) return true;
            return s.allowReferenceDipole==old.allowReferenceDipole;
        }

        void validateAnchor(const SurfacePoint& point, const SurfaceSpec& s, const Systems::Molecule& m)
        {
            if (!point.anchor) throw std::invalid_argument("The surface point has no state anchor.");
            const auto& old = point.anchor->spec;
            const auto& past = old.molecule;
            if (point.coordinates.size() != 3 * static_cast<Eigen::Index>(past.atoms.size()) ||
                point.coordinates != CoordinatesBohr(past) || point.totalHartree != point.anchor->energy ||
                point.method != old.method || s.method != old.method || s.restricted != old.restricted ||
                ((s.method==PostHFMethod::CIS || s.quantity==CIScanQuantity::ExcitedTotal) &&
                    s.root!=old.root) ||
                (s.method && IsCI(*s.method) && !SameCISurface(*s.method,old.ci,s.ci)) ||
                s.quantity != old.quantity || s.scalarCorrection != old.scalarCorrection ||
                m.atoms.size() != past.atoms.size() || m.alphaElectrons != past.alphaElectrons ||
                m.betaElectrons != past.betaElectrons || m.spherical != past.spherical ||
                !std::equal(m.atoms.begin(), m.atoms.end(), past.atoms.begin(), sameBasis))
                throw std::invalid_argument("The state anchor belongs to a different geometry or surface.");
        }

        // A projected occupied space is only an initial guess. Keep ordinary HF
        // occupation selection in the subsequent iterations, even for warm starts.
        template<class HF>
        class PointSolver final : public HF {
            MatrixXd projected(const MatrixXd& occ, const MatrixXd& cross) const
            {
                if (!occ.cols()) return MatrixXd(cross.cols(),0);
                const auto& S = this->GetOverlapMatrix().matrix;
                const Eigen::LLT<MatrixXd> metric(S);
                if (metric.info()!=Eigen::Success)
                    throw std::runtime_error("Could not factor the AO overlap for the initial guess.");
                MatrixXd c = metric.solve(cross.transpose()*occ);
                const Eigen::LLT<MatrixXd> gram(c.transpose()*S*c);
                if (gram.info()!=Eigen::Success || !c.allFinite())
                    throw std::runtime_error("Lost occupied subspace.");
                return gram.matrixL().solve(c.transpose()).transpose();
            }
        public:
            using HF::HF;
            void seed(const SurfaceAnchor& a, const MatrixXd& cross)
            {
                const auto c = projected(a.alpha, cross);
                if constexpr (std::is_same_v<HF, RestrictedHartreeFock>) {
                    this->DensityMatrix = 2.*c*c.transpose();
                    this->InitSCFDensity(this->DensityMatrix, this->orthogonalDensity);
                } else {
                    const auto b = projected(a.beta, cross);
                    this->DensityMatrixPlus = c*c.transpose();
                    this->DensityMatrixMinus = b*b.transpose();
                    this->InitSCFDensity(this->DensityMatrixPlus, this->orthogonalDensityPlus);
                    this->InitSCFDensity(this->DensityMatrixMinus, this->orthogonalDensityMinus);
                }
                this->startFromDensity = true;
            }
            double residual() const
            {
                MatrixXd f, b;
                if constexpr (std::is_same_v<HF, RestrictedHartreeFock>) {
                    this->BuildSCFFock(this->maxDIISiterations, this->SCFDensity(), f);
                    return this->SCFError(this->SCFDensity(), f).norm();
                } else {
                    this->BuildSCFFock(this->maxDIISiterations, this->SCFDensityPlus(), f,
                        &this->SCFDensityMinus(), &b);
                    return std::hypot(this->SCFError(this->SCFDensityPlus(), f).norm(),
                        this->SCFError(this->SCFDensityMinus(), b).norm());
                }
            }
        };

        double subspace(const MatrixXd& previous, const MatrixXd& now, const MatrixXd& cross)
        {
            if (!previous.cols()) return 1.;
            const Eigen::JacobiSVD<MatrixXd> svd(previous.transpose()*cross*now);
            if (svd.info() != Eigen::Success || !svd.singularValues().allFinite())
                throw std::runtime_error("Could not verify occupied-state continuity.");
            return svd.singularValues().minCoeff();
        }

        Vector3d vectorOf(const Vector3D<double>& v) { return {v.X,v.Y,v.Z}; }

        Vector3d permanent(const HartreeFockAlgorithm& hf, const CIResult& states, int index)
        {
            const auto density = ComputeCIDensity(states,index,index,false,&hf.terminate);
            MatrixXd orbitals(hf.numberOfOrbitals, states.space.active.size());
            for (Eigen::Index p=0; p<orbitals.cols(); ++p)
                orbitals.col(p)=states.orbitalsAO.col(states.space.active[p]);
            MatrixXd P=orbitals*density.one*orbitals.transpose();
            for (int i : states.space.inactive) {
                const auto c=states.orbitalsAO.col(i);
                P.noalias() += 2.*c*c.transpose();
            }
            const auto& r=hf.GetMomentMatrix();
            return vectorOf(hf.GetNuclearMoment()) - Vector3d(P.cwiseProduct(r.matrix).sum(),
                P.cwiseProduct(r.matrixY).sum(),P.cwiseProduct(r.matrixZ).sum());
        }

        void addScalar(SurfacePoint& point, const ScalarCorrection& delta)
        {
            point.massVelocity=delta.massVelocity;
            point.darwin=delta.darwin;
            point.totalHartree+=delta.correction();
        }

        void correlated(HartreeFockAlgorithm& hf, const SurfaceSpec& s, SurfacePoint& p,
            SurfaceAnchor& next, const SurfaceAnchor* old)
        {
            if (s.method && IsCI(*s.method)) {
                const int root=s.quantity==CIScanQuantity::GroundTotal ? 0 : s.root;
                const auto trial=EvaluateCITrial(hf,*s.method,root,s.ci,old ? old->ci : nullptr);
                const auto& info=trial.point;
                const auto& states=trial.states();
                next.ci=trial.anchor;
                p.totalHartree=trial.totalHartree;
                p.gapHartree=trial.gapHartree;
                p.root=info.upperIndex;
                p.lowerSpinSquared=info.lowerSpinSquared;
                p.upperSpinSquared=info.upperSpinSquared;
                p.transitionDipole=Eigen::Map<const Vector3d>(info.dipole.data());
                // A spin-free electric dipole conserves total spin. Exclude
                // CI roundoff from dark bands and their peak locations.
                if (std::abs(p.lowerSpinSquared-p.upperSpinSquared)>1.e-5)
                    p.transitionDipole.setZero();
                p.stateOverlap=(std::min)({p.stateOverlap,info.stateOverlap,info.activeOverlap,info.inactiveOverlap});
                p.residual=(std::max)({p.residual,info.maxResidual,info.lowerPT.residual,info.upperPT.residual});
                const bool approximate=CorrectCAS(*s.method,s.ci) || s.scalarCorrection;
                if (!approximate || s.allowReferenceDipole) {
                    p.dipole=permanent(hf,states,root ? 1 : 0);
                    p.dipoleSource=approximate ? DipoleSource::ParentCI : DipoleSource::CI;
                }
                if (s.scalarCorrection) {
                    const auto delta=CalculateScalarCorrection(hf,states,root ? 1 : 0);
                    addScalar(p,delta);
                    if (root) p.gapHartree+=delta.correction()-CalculateScalarCorrection(hf,states,0).correction();
                }
                return;
            }
            if (s.method==PostHFMethod::CIS) {
                next.cis=EvaluateCISGeometry(dynamic_cast<RestrictedHartreeFock&>(hf), s.root,
                    old ? &old->cis.value() : nullptr, s.cisAlgorithm);
                const auto& cis=*next.cis;
                p.cisAlgorithm=cis.cisAlgorithm;
                p.gapHartree=cis.gapHartree;
                p.totalHartree+=cis.gapHartree;
                p.root=cis.root;
                p.transitionDipole=cis.transitionDipole;
                p.stateOverlap=(std::min)(p.stateOverlap,cis.overlap);
                return;
            }
            if (s.dipoleMethod==DipoleMethod::RelaxedMP2) {
                p.dipole=AnalyticalMP2Dipole(hf);
                p.totalHartree+=hf.GetMP2Energy();
                p.dipoleSource=DipoleSource::RelaxedMP2;
                return;
            }
            if (s.method) p.totalHartree=PostHFScanEnergy(hf,*s.method);
            if (s.scalarCorrection) addScalar(p,CalculateScalarCorrection(hf));
            const bool approximate=s.method.has_value() || s.scalarCorrection;
            if (!approximate || (s.allowReferenceDipole && s.dipoleMethod==DipoleMethod::Default)) {
                p.dipole=vectorOf(hf.GetMoment());
                p.dipoleSource=approximate ? DipoleSource::ReferenceHF : DipoleSource::HF;
            }
        }

        struct PointRequest {
            HFDerivatives* output = nullptr;
            bool hessian = false, dipole = false;
            std::function<void(HartreeFockAlgorithm&, const CIResult&)> visitCI;
            const SurfaceAnchor* seedAtCenter = nullptr;
        };

        template<class HF>
        SurfacePoint solve(const SurfaceSpec& s, const VectorXd& x, const SurfacePoint* anchor,
            Stop cancel, const PointRequest& request, const Vector3d* field=nullptr)
        {
            check(cancel);
            auto next=std::make_shared<SurfaceAnchor>();
            next->spec=s;
            next->spec.progress={};
            auto& m=next->spec.molecule;
            m=MoleculeAt(s,x);
            if (anchor) validateAnchor(*anchor,s,m);
            if (field) m.ElectricField={field->x(),field->y(),field->z()};
            const auto* old=anchor ? anchor->anchor.get() : nullptr;
            PointSolver<HF> hf(s.maxIterations);
            SCFCancellation bridge(cancel,hf);
            hf.UseDIIS=s.useDIIS;
            hf.alpha=s.mixing;
            hf.initGuess=s.initialGuess;
            hf.maxDIISiterations=s.maxDIISiterations;
            hf.normalIterAfterDIIS=s.normalIterAfterDIIS;
            hf.useOrthonormalBasis=s.useOrthonormalBasis;
            hf.integralsRepository.SetUseLotsOfMemory(s.useLotsOfMemory);
            if constexpr (!std::is_same_v<HF,RestrictedHartreeFock>) {
                hf.addAsymmetry=s.addAsymmetry;
                hf.asymmetry=s.asymmetry;
            }
            hf.Init(&m);
            check(cancel);
            MatrixXd cross;
            if (old) {
                cross=field ? hf.GetOverlapMatrix().matrix : CICrossOverlap(old->spec.molecule,m,&hf.terminate);
                // Rebuilding derivatives at an accepted open-shell point
                // must retain the state recovered by the line search.
                const bool retained=request.output && !s.restricted && !s.method && !s.scalarCorrection &&
                    old->alpha.cols()!=old->beta.cols() && old->spec.seedFromAnchor && x==anchor->coordinates;
                if (field || s.seedFromAnchor || retained) {
                    hf.seed(*old,cross);
                    if (retained) next->spec.seedFromAnchor=true;
                }
            } else if (request.seedAtCenter)
                hf.seed(*request.seedAtCenter,hf.GetOverlapMatrix().matrix);
            SurfacePoint point;
            point.method=s.method;
            point.coordinates=x;
            point.totalHartree=point.referenceHartree=hf.CalculateStable();
            check(cancel);
            if (hf.terminate || !hf.converged || !std::isfinite(point.totalHartree))
                throw std::runtime_error("The SCF point did not converge.");
            point.residual=hf.residual();
            if (!(point.residual<1.e-6)) throw std::runtime_error("Large final SCF commutator residual.");
            if constexpr (std::is_same_v<HF,RestrictedHartreeFock>)
                next->alpha=hf.C.leftCols(m.alphaElectrons);
            else {
                next->alpha=hf.Cplus.leftCols(m.alphaElectrons);
                next->beta=hf.Cminus.leftCols(m.betaElectrons);
            }
            if (old) point.stateOverlap=(std::min)(subspace(old->alpha,next->alpha,cross),
                subspace(old->beta,next->beta,cross));
            if (!(point.stateOverlap>=s.minimumOverlap)) throw std::runtime_error("Lost occupied HF subspace.");
            correlated(hf,s,point,*next,old);
            // The core includes +F.r. SCF and post-HF totals omit -F.sum(Z R).
            if (field) point.totalHartree+=hf.GetNuclearElectricFieldEnergy();
            if (!(point.stateOverlap>=s.minimumOverlap) || !std::isfinite(point.totalHartree) ||
                !std::isfinite(point.gapHartree) || !point.dipole.allFinite() ||
                !point.transitionDipole.allFinite() || (point.root && !(point.gapHartree>0.)))
                throw std::runtime_error("Invalid surface result or loss of state character.");
            if (request.output) {
                if constexpr (std::is_same_v<HF, RestrictedHartreeFock>) {
                    if (next->cis) request.output->gradient=AnalyticalCIS(hf,*next->cis);
                    else *request.output=AnalyticalHF(hf,request.hessian,request.dipole);
                }
                else *request.output=AnalyticalHF(hf,request.hessian,request.dipole);
            }
            if (request.visitCI) request.visitCI(hf,CITrial{next->ci}.states());
            check(cancel);
            if (hf.terminate) throw std::runtime_error("Cancelled surface calculation.");
            next->energy=point.totalHartree;
            point.anchor=std::move(next);
            return point;
        }

        // Every probe starts from the same zero-field state. Never reuse a
        // perturbed anchor for another sign, axis or nuclear displacement.
        void finiteField(const SurfaceSpec& s, SurfacePoint& center, Stop cancel)
        {
            std::array<double,12> energy{};
            std::array<FieldDiagnostics,12> diagnostics{};
            // Worker anchors must never copy the caller's progress functor
            // while it is being invoked on the dispatch thread.
            auto probeSpec=s;
            probeSpec.progress={};
            probeSpec.jobs=1;
            RunSurfaceJobs(s.jobs,energy.size(),SurfaceJobBytes(s),"Electric field probes",s.progress,cancel,
                [&](std::size_t k,Stop stop) {
                const int axis=int(k/4);
                const double strength=probeSpec.fieldStep*(k%2 ? -1. : 1.)*(k%4<2 ? 1. : .5);
                const Vector3d field=strength*Vector3d::Unit(axis);
                try {
                    const auto p=probeSpec.restricted ?
                        solve<RestrictedHartreeFock>(probeSpec,center.coordinates,&center,stop,{},&field) :
                        solve<UnrestrictedHartreeFock>(probeSpec,center.coordinates,&center,stop,{},&field);
                    diagnostics[k]={1,0.,p.stateOverlap,p.residual};
                    energy[k]=p.totalHartree;
                } catch (const std::exception& e) {
                    std::ostringstream error;
                    error<<"Failed field probe along "<<"xyz"[axis]<<" at "<<strength<<" au. "<<e.what();
                    throw std::runtime_error(error.str());
                }
            });
            for (const auto& probe:diagnostics) center.field.include(probe);
            for (int i=0; i<3; ++i) {
                const double coarse=(energy[4*i+1]-energy[4*i])/(2.*s.fieldStep);
                const double fine=(energy[4*i+3]-energy[4*i+2])/s.fieldStep;
                center.dipole[i]=(4.*fine-coarse)/3.;
                center.field.maximumChange=(std::max)(center.field.maximumChange,std::abs(fine-coarse));
            }
            if (!center.dipole.allFinite()) throw std::runtime_error("Nonfinite finite-field dipole.");
            center.dipoleSource=DipoleSource::FiniteField;
        }

        SurfacePoint evaluate(const SurfaceSpec& s, const VectorXd& x, const SurfacePoint* old,
            Stop cancel, const PointRequest& request={})
        {
            validateDipole(s);
            if (s.jobs<0 || s.maxIterations<1 || s.maxDIISiterations<0 || s.normalIterAfterDIIS<0 ||
                !(s.minimumOverlap>0. && s.minimumOverlap<=1.) || !(s.mixing>0. && s.mixing<=1.) ||
                !std::isfinite(s.initialGuess) || !std::isfinite(s.asymmetry))
                throw std::invalid_argument("Invalid surface SCF or state-following settings.");
            const bool ci=s.method && IsCI(*s.method);
            if ((s.quantity!=CIScanQuantity::GroundTotal &&
                ((!ci && s.method!=PostHFMethod::CIS) || s.quantity!=CIScanQuantity::ExcitedTotal)) ||
                (s.method && !ValidPostHFMethod(static_cast<int>(*s.method))) ||
                (s.method && IsExcitation(*s.method) && (*s.method!=PostHFMethod::CIS || !s.restricted)) ||
                ((s.quantity==CIScanQuantity::ExcitedTotal || s.method==PostHFMethod::CIS) &&
                 (s.root<1 || s.root>maxPostHFRoot)))
                throw std::invalid_argument("A structure calculation requires a supported, tracked total energy.");
            if (s.scalarCorrection && s.method && (!ci || CorrectCAS(*s.method,s.ci)))
                throw std::invalid_argument("Scalar corrections require an HF or uncorrected CI parent.");
            auto point=s.restricted ? solve<RestrictedHartreeFock>(s,x,old,cancel,request)
                                    : solve<UnrestrictedHartreeFock>(s,x,old,cancel,request);
            if (s.dipoleMethod==DipoleMethod::FiniteField) finiteField(s,point,cancel);
            return point;
        }
    }

    VectorXd CoordinatesBohr(const Systems::Molecule& m)
    {
        VectorXd x(3*m.atoms.size());
        for (size_t i=0; i<m.atoms.size(); ++i) x.segment<3>(3*i)=vectorOf(m.atoms[i].position);
        return x;
    }

    Systems::Molecule MoleculeAt(const SurfaceSpec& surface, const VectorXd& x)
    {
        auto m=surface.molecule;
        if (m.atoms.empty() || x.size()!=3*static_cast<Eigen::Index>(m.atoms.size()) || !x.allFinite())
            throw std::invalid_argument("Supply one finite xyz triple in bohr per atom.");
        if (m.ElectricField.X!=0. || m.ElectricField.Y!=0. || m.ElectricField.Z!=0.)
            throw std::invalid_argument("Structural surfaces currently require zero electric field.");
        for (size_t i=0; i<m.atoms.size(); ++i) {
            auto& a=m.atoms[i];
            if (!a.Z || !a.CountNumberOfContractedGaussians())
                throw std::invalid_argument("Missing nucleus or basis for atom "+std::to_string(i+1));
            for (const auto& shell : a.shells) for (const auto& orbital : shell.basisFunctions) {
                if (orbital.gaussianOrbitals.empty())
                    throw std::invalid_argument("Empty basis function on atom "+std::to_string(i+1));
                for (const auto& p : orbital.gaussianOrbitals)
                    if (!(p.alpha>0.) || !std::isfinite(p.alpha) || !std::isfinite(p.coefficient) ||
                        !(p.normalizationFactor>0.) || !std::isfinite(p.normalizationFactor))
                        throw std::invalid_argument("Invalid basis primitive on atom "+std::to_string(i+1));
            }
            a.position={x[3*i],x[3*i+1],x[3*i+2]};
            for (size_t j=0; j<i; ++j) {
                const double r=(a.position-m.atoms[j].position).Length();
                if (!(r>1.e-8 && std::isfinite(r))) throw std::invalid_argument("Invalid nuclear separation.");
            }
        }
        m.Init();
        const auto count=m.CountNumberOfContractedGaussians();
        if (!(m.alphaElectrons || m.betaElectrons) || m.alphaElectrons>count || m.betaElectrons>count ||
            (surface.restricted && m.alphaElectrons!=m.betaElectrons))
            throw std::invalid_argument("Invalid spin populations for this basis or HF reference.");
        return m;
    }

    Systems::Molecule MoleculeAt(const SurfaceSpec& s, const SurfacePoint& point)
    {
        auto m=MoleculeAt(s,point.coordinates);
        validateAnchor(point,s,m);
        if (!sameDipole(s,point.anchor->spec))
            throw std::invalid_argument("Recalculate the retained dipole and its derivatives after changing the dipole model or field step.");
        if (s.dipoleMethod==DipoleMethod::FiniteField &&
            !(point.field.minimumOverlap>=s.minimumOverlap))
            throw std::invalid_argument("The retained field probes fail the requested occupied-space overlap threshold.");
        return m;
    }

    Systems::Molecule ReadXYZ(std::istream& xyz, const Chemistry::Basis& basis,
        GeometryUnit unit, unsigned na, unsigned nb)
    {
        if (unit!=GeometryUnit::Bohr && unit!=GeometryUnit::Angstrom)
            throw std::invalid_argument("Specify XYZ units.");
        std::string line, extra;
        int count;
        if (!std::getline(xyz,line)) throw std::invalid_argument("Missing XYZ atom count.");
        if (line.compare(0,3,"\xef\xbb\xbf")==0) line.erase(0,3);
        std::istringstream first(line);
        first.imbue(std::locale::classic());
        if (!(first>>count) || count<=0 || (first>>extra) || !std::getline(xyz,line))
            throw std::invalid_argument("Invalid XYZ header.");
        SurfaceSpec s;
        s.restricted=false;
        s.molecule.alphaElectrons=na;
        s.molecule.betaElectrons=nb;
        for (int i=0; i<count; ++i) {
            if (!std::getline(xyz,line)) throw std::invalid_argument("Truncated XYZ geometry.");
            std::istringstream row(line);
            row.imbue(std::locale::classic());
            std::string name;
            Vector3D<double> position;
            if (!(row>>name>>position.X>>position.Y>>position.Z) || (row>>extra))
                throw std::invalid_argument("Invalid XYZ coordinates for atom "+std::to_string(i+1));
            const auto* atom=basis.FindAtomByZ(Chemistry::ChemUtils::GetZForAtom(name));
            if (!atom) throw std::invalid_argument("Missing XYZ basis for "+name);
            s.molecule.atoms.push_back(*atom);
            s.molecule.atoms.back().position=unit==GeometryUnit::Angstrom ? position/Bohr : position;
        }
        if (xyz>>extra) throw std::invalid_argument("Expected a single XYZ geometry.");
        return MoleculeAt(s,CoordinatesBohr(s.molecule));
    }

    SurfacePoint EvaluateSurface(const SurfaceSpec& s, const VectorXd& x,
        const SurfacePoint* anchor, Stop cancel)
    {
        return evaluate(s,x,anchor,cancel);
    }

    double OccupiedSurfaceOverlap(const SurfacePoint& previous,const SurfacePoint& current,Stop cancel)
    {
        check(cancel);
        if (!current.anchor) throw std::invalid_argument("The surface point has no state anchor.");
        const auto& now=*current.anchor;
        validateAnchor(previous,now.spec,now.spec.molecule);
        const auto& old=*previous.anchor;
        const auto cross=CICrossOverlap(old.spec.molecule,now.spec.molecule,cancel);
        return (std::min)(subspace(old.alpha,now.alpha,cross),subspace(old.beta,now.beta,cross));
    }

    SurfacePoint RelativityDetail::singletAtTriplet(const SurfacePoint& triplet,
        const ParentVisitor& visitor, Stop cancel)
    {
        if (!triplet.anchor || !triplet.anchor->ci)
            throw std::invalid_argument("A retained triplet CI state is required.");
        auto s=triplet.anchor->spec;
        validateAnchor(triplet,s,s.molecule);
        if ((s.method!=PostHFMethod::FCI && s.method!=PostHFMethod::CASCI) ||
            s.ci.twiceSpin!=2 || s.quantity!=CIScanQuantity::GroundTotal ||
            s.scalarCorrection || CorrectCAS(*s.method,s.ci))
            throw std::invalid_argument("Expected the lowest uncorrected CASCI or FCI triplet.");
        s.ci.twiceSpin=0;
        PointRequest request;
        request.seedAtCenter=triplet.anchor.get();
        request.visitCI=[&](HartreeFockAlgorithm& hf,const CIResult& singlet) {
            visitor(hf,CITrial{triplet.anchor->ci}.states(),singlet);
        };
        return evaluate(s,triplet.coordinates,nullptr,cancel,request);
    }

    namespace {
        using Method = DerivativeMethod;
        bool numerical(Method m) { return m==Method::Numerical || m==Method::Compare; }
        bool analytic(Method m) { return m==Method::Analytical || m==Method::Compare; }

        void validate(const SurfaceSpec& s, const DerivativeRequest& r)
        {
            validateDipole(s);
            for (auto m : {r.gradient,r.hessian,r.dipoleJacobian})
                if (!numerical(m) && !analytic(m) && m!=Method::None && m!=Method::GradientDifference)
                    throw std::invalid_argument("Invalid derivative method.");
            if (r.gradient==Method::GradientDifference || r.dipoleJacobian==Method::GradientDifference)
                throw std::invalid_argument("Only Hessians support differencing analytical gradients.");
            const bool response=analytic(r.hessian) || analytic(r.dipoleJacobian);
            if ((response || analytic(r.gradient) || r.hessian==Method::GradientDifference) &&
                (s.scalarCorrection || (s.method && (*s.method!=PostHFMethod::CIS || response))))
                throw std::invalid_argument("No analytical derivative of this order for the selected total energy.");
            const bool parentDipole=s.scalarCorrection ||
                (s.method && (!IsCI(*s.method) || CorrectCAS(*s.method,s.ci)));
            if (r.dipoleJacobian!=Method::None &&
                (s.method==PostHFMethod::CIS || (parentDipole && !s.allowReferenceDipole &&
                    s.dipoleMethod==DipoleMethod::Default)))
                throw std::invalid_argument("This surface has no requested permanent dipole. Select a supported dipole model.");
            if (!(r.step>0. && std::isfinite(r.step) && r.maxHessianAsymmetry>0. &&
                std::isfinite(r.maxHessianAsymmetry)))
                throw std::invalid_argument("Invalid finite difference step or Hessian tolerance.");
            if (numerical(r.gradient) || numerical(r.hessian) || numerical(r.dipoleJacobian) ||
                r.hessian==Method::GradientDifference) {
                // Require a resolved energy or dipole variation in atomic
                // units, including the half step used for extrapolation.
                const double h=r.extrapolate ? r.step/2. : r.step;
                const double change=numerical(r.hessian) ? h*h : h;
                if (!std::isfinite(4.*change) || change<64.*std::numeric_limits<double>::epsilon())
                    throw std::invalid_argument("Finite difference step is outside the resolvable range.");
            }
        }

        struct Stencil {
            VectorXd gradient;
            MatrixXd hessian, dipole;
            void extrapolate(const Stencil& coarse, const Stencil& fine)
            {
                gradient=(4.*fine.gradient-coarse.gradient)/3.;
                hessian=(4.*fine.hessian-coarse.hessian)/3.;
                dipole=(4.*fine.dipole-coarse.dipole)/3.;
            }
        };

        // Each displacement is evaluated once per step size. No mixed pair
        // needs a gradient and no state is ever passed to the opposite sign.
        Stencil differences(const SurfaceSpec& s, const DerivativeRequest& r, double h,
            DerivativeResult& result, Stop cancel)
        {
            Stencil values;
            const auto& center=result.center;
            const auto& x=center.coordinates;
            const Eigen::Index n=x.size();
            const bool semi=r.hessian==Method::GradientDifference;
            if (numerical(r.gradient)) values.gradient.resize(n);
            if (numerical(r.hessian) || semi) values.hessian.resize(n,n);
            if (numerical(r.dipoleJacobian)) values.dipole.resize(3,n);
            // Independent open-shell guesses can select orthogonal components
            // of a degenerate state (e.g. OH). Start both sides from the same
            // occupied space and still require the usual overlap check.
            auto displaced=s;
            // The input can leave both populations at zero. The center
            // already contains the resolved occupied spaces in that case.
            if (!s.restricted && center.anchor->alpha.cols()!=center.anchor->beta.cols())
                displaced.seedFromAnchor=true;
            // The outer displacement grid owns the workers and progress.
            // In particular, do not launch another pool of field probes.
            displaced.jobs=1;
            displaced.progress={};
            auto energyOnly=displaced;
            energyOnly.dipoleMethod=DipoleMethod::Default;
            std::vector<std::pair<Eigen::Index,Eigen::Index>> pairs;
            if (numerical(r.hessian))
                for (Eigen::Index i=0;i<n;++i) for (Eigen::Index j=0;j<i;++j)
                    pairs.emplace_back(i,j);
            const std::size_t singles=2*std::size_t(n), count=singles+4*pairs.size();
            VectorXd energies(count);
            MatrixXd gradients,moments;
            if (semi) gradients.resize(n,2*n);
            if (values.dipole.size()) moments.resize(3,2*n);
            std::mutex diagnostics;
            const char* stage=h==r.step ? "Cartesian displacements" : "Half-step Cartesian displacements";
            RunSurfaceJobs(s.jobs,count,SurfaceJobBytes(s,semi),stage,s.progress,cancel,
                [&](std::size_t k,Stop stop) {
                // Store each signed sample separately. Reduce in a fixed order
                // below without keeping displaced electronic states in memory.
                const bool single=k<singles;
                const auto [i,j]=single ? std::pair<Eigen::Index,Eigen::Index>{k/2,-1}
                    : pairs[(k-singles)/4];
                const double di=(single ? k%2 : (k-singles)%4/2) ? -h : h;
                const double dj=k%2 ? -h : h;
                HFDerivatives exact;
                HFDerivatives* g=single && semi ? &exact : nullptr;
                VectorXd trial=x;
                trial[i]+=di;
                if (j>=0) trial[j]+=dj;
                try {
                    const auto unresolved=[&](Eigen::Index k,double d) {
                        return std::abs((trial[k]-x[k])-d)>1.e-6*std::abs(d);
                    };
                    if (unresolved(i,di) || (j>=0 && unresolved(j,dj)))
                        throw std::runtime_error("Unresolvable coordinate step.");
                    auto p=evaluate(single && moments.size() ? displaced : energyOnly,trial,&center,stop,{g});
                    if (g && (g->gradient.size()!=n || !g->gradient.allFinite()))
                        throw std::runtime_error("Invalid displaced gradient.");
                    energies[k]=p.totalHartree;
                    if (single && moments.size()) moments.col(k)=p.dipole;
                    if (g) gradients.col(k)=g->gradient;
                    std::lock_guard lock(diagnostics);
                    ++result.evaluations;
                    result.field.include(p.field);
                    result.maxResidual=(std::max)(result.maxResidual,p.residual);
                    result.minimumStateOverlap=(std::min)(result.minimumStateOverlap,p.stateOverlap);
                }
                catch (const std::exception& e) {
                    std::ostringstream error;
                    auto offset=[&](Eigen::Index k,double d) {
                        error<<"atom "<<(k/3+1)<<" "<<"xyz"[k%3]<<" "<<std::showpos<<d<<std::noshowpos<<" bohr";
                    };
                    error<<"Failed displacement at ";
                    offset(i,di);
                    if (j>=0) { error<<", "; offset(j,dj); }
                    error<<". "<<e.what();
                    throw std::runtime_error(error.str());
                }
            });
            for (Eigen::Index i=0; i<n; ++i) {
                const double plus=energies[2*i],minus=energies[2*i+1];
                if (values.gradient.size()) values.gradient[i]=(plus-minus)/(2.*h);
                if (values.dipole.size()) values.dipole.col(i)=(moments.col(2*i)-moments.col(2*i+1))/(2.*h);
                if (semi) values.hessian.col(i)=(gradients.col(2*i)-gradients.col(2*i+1))/(2.*h);
                else if (values.hessian.size()) values.hessian(i,i)=
                    ((plus-center.totalHartree)+(minus-center.totalHartree))/(h*h);
            }
            for (std::size_t p=0;p<pairs.size();++p) {
                const auto [i,j]=pairs[p];
                const auto* e=energies.data()+singles+4*p;
                values.hessian(i,j)=values.hessian(j,i)=((e[0]-e[1])-(e[2]-e[3]))/(4.*h*h);
            }
            return values;
        }

        template<class Values>
        std::optional<StepSensitivity> sensitivity(const Values& coarse, const Values& fine)
        {
            if (!fine.size()) return std::nullopt;
            const auto change=fine-coarse;
            return StepSensitivity{change.cwiseAbs().maxCoeff(),change.norm()/std::sqrt(double(change.size()))};
        }

        DerivativeComparison compare(const MatrixXd& a, const MatrixXd& n,
            const MatrixXd& coarse, const MatrixXd& fine)
        {
            DerivativeComparison report;
            report.analytical=a;
            report.numerical=n;
            report.difference=a-n;
            report.maximum=report.difference.cwiseAbs().maxCoeff(&report.row,&report.column);
            report.rms=report.difference.norm()/std::sqrt(double(a.size()));
            if (fine.size()) {
                report.coarse=coarse;
                report.fine=fine;
            }
            return report;
        }

        DerivativeResult differentiate(const SurfaceSpec& s, const VectorXd& x, const SurfacePoint* center,
            const DerivativeRequest& r, Stop cancel, const SurfacePoint* parent=nullptr)
        {
            check(cancel);
            validate(s,r);
            DerivativeResult out;
            HFDerivatives exact;
            const bool need=analytic(r.gradient) || analytic(r.hessian) || analytic(r.dipoleJacobian);
            const bool changed=center && center->anchor && !sameDipole(s,center->anchor->spec);
            if (!center || need || changed) {
                out.center=evaluate(s,x,center ? center : parent,cancel,{need ? &exact : nullptr,
                    analytic(r.hessian),analytic(r.dipoleJacobian)});
                ++out.evaluations;
                if (center && std::abs(out.center.totalHartree-center->totalHartree)>1.e-9)
                    throw std::runtime_error("Re-evaluation changed the accepted energy.");
                if (center) {
                    // Repeating the same geometry for analytical integrals has
                    // unit overlap. Preserve the step into the accepted state.
                    out.center.stateOverlap=(std::min)(out.center.stateOverlap,center->stateOverlap);
                    out.center.residual=(std::max)(out.center.residual,center->residual);
                }
            } else {
                MoleculeAt(s,*center);
                out.center=*center;
            }
            out.maxResidual=(std::max)(out.center.residual,exact.responseResidual);
            out.minimumStateOverlap=out.center.stateOverlap;
            out.field=out.center.field;
            if (r.dipoleJacobian!=Method::None && out.center.dipoleSource==DipoleSource::Unavailable)
                throw std::invalid_argument("This surface has no requested permanent dipole. Select a supported dipole model.");

            const auto n=x.size();
            auto verify=[](const auto& a, Eigen::Index rows, Eigen::Index cols) {
                if (a.rows()!=rows || a.cols()!=cols || !a.allFinite())
                    throw std::runtime_error("Invalid Cartesian derivative dimensions or values.");
            };
            if (analytic(r.gradient)) verify(exact.gradient,n,1);
            if (analytic(r.hessian)) verify(exact.hessian,n,n);
            if (analytic(r.dipoleJacobian)) verify(exact.dipoleJacobian,3,n);

            Stencil coarse,fine,extrapolated;
            if (numerical(r.gradient) || numerical(r.hessian) || numerical(r.dipoleJacobian) ||
                r.hessian==Method::GradientDifference) {
                out.step=r.step;
                coarse=differences(s,r,r.step,out,cancel);
                if (r.extrapolate) {
                    fine=differences(s,r,r.step/2.,out,cancel);
                    out.gradientSensitivity=sensitivity(coarse.gradient,fine.gradient);
                    out.hessianSensitivity=sensitivity(coarse.hessian,fine.hessian);
                    out.dipoleSensitivity=sensitivity(coarse.dipole,fine.dipole);
                    extrapolated.extrapolate(coarse,fine);
                }
            }
            const auto& fd=r.extrapolate ? extrapolated : coarse;
            if (numerical(r.gradient)) verify(fd.gradient,n,1);
            if (numerical(r.hessian) || r.hessian==Method::GradientDifference) verify(fd.hessian,n,n);
            if (numerical(r.dipoleJacobian)) verify(fd.dipole,3,n);
            if (r.gradient==Method::Compare)
                out.gradientComparison=compare(exact.gradient,fd.gradient,coarse.gradient,fine.gradient);
            if (r.hessian==Method::Compare)
                out.hessianComparison=compare(exact.hessian,fd.hessian,coarse.hessian,fine.hessian);
            if (r.dipoleJacobian==Method::Compare)
                out.dipoleComparison=compare(exact.dipoleJacobian,fd.dipole,coarse.dipole,fine.dipole);
            if (r.gradient!=Method::None)
                out.gradient=analytic(r.gradient) ? exact.gradient : fd.gradient;
            if (!s.method && analytic(r.gradient))
                out.gradientParts=std::move(exact.gradientParts);
            if (r.hessian!=Method::None) {
                const auto& raw=analytic(r.hessian) ? exact.hessian : fd.hessian;
                out.hessianAsymmetry=(raw-raw.transpose()).cwiseAbs().maxCoeff();
                if (out.hessianAsymmetry>r.maxHessianAsymmetry)
                    throw std::runtime_error("Excessive Hessian asymmetry. Check step size, convergence and state continuity.");
                out.hessian=.5*(raw+raw.transpose());
            }
            if (r.dipoleJacobian!=Method::None)
                out.dipoleJacobian=analytic(r.dipoleJacobian) ? exact.dipoleJacobian : fd.dipole;
            check(cancel);
            return out;
        }
    }

    void ValidateDerivativeRequest(const SurfaceSpec& s, const DerivativeRequest& request)
    {
        validate(s,request);
    }

    DerivativeResult Differentiate(const SurfaceSpec& s, const VectorXd& coordinates,
        const DerivativeRequest& request, Stop cancel)
    {
        return differentiate(s,coordinates,nullptr,request,cancel);
    }

    DerivativeResult Differentiate(const SurfaceSpec& s, const SurfacePoint& center,
        const DerivativeRequest& request, Stop cancel)
    {
        return differentiate(s,center.coordinates,&center,request,cancel);
    }

    DerivativeResult DifferentiateTrial(const SurfaceSpec& s, const VectorXd& coordinates,
        const SurfacePoint& parent, const DerivativeRequest& request, Stop cancel)
    {
        return differentiate(s,coordinates,nullptr,request,cancel,&parent);
    }
}
