#include "Relaxation.h"
#include <cmath>
#include <stdexcept>

namespace HartreeFock {
    namespace {
        SurfaceSpec lowerSurface(const SurfaceSpec& excited)
        {
            auto lower=excited;
            if (lower.method==PostHFMethod::CIS) lower.method.reset();
            lower.quantity=CIScanQuantity::GroundTotal;
            return lower;
        }

        Eigen::MatrixXd minimumHessian(const SurfaceSpec& s, const SurfacePoint& point,
            const OptimizationOptions& o, const std::atomic_bool* cancel)
        {
            DerivativeRequest r;
            r.gradient=DerivativeMethod::None;
            r.step=o.differenceStep;
            r.extrapolate=o.extrapolate;
            if (o.gradient==DerivativeMethod::Numerical) r.hessian=DerivativeMethod::Numerical;
            else if (s.method==PostHFMethod::CIS) r.hessian=DerivativeMethod::GradientDifference;
            else r.hessian=o.gradient;
            return Differentiate(s,point,r,cancel).hessian;
        }

        NormalModes minimumModes(const Systems::Molecule& m, const Eigen::MatrixXd& hessian,
            const Eigen::VectorXd& masses)
        {
            auto modes=AnalyzeVibrations(m,hessian,{},masses);
            if (!modes.frequenciesCm.size() || modes.imaginary || modes.marginal || modes.borderlineLinear)
                throw std::runtime_error("Emission requires two minima with resolved, positive internal frequencies.");
            return modes;
        }

        // Geometry work ends before this point. Both directions use the same
        // 0-0 energy, but the Condon moment belongs to the initial minimum.
        void spectrum(RelaxationSpectrum& out, const RelaxationResult& r, int cutoff,
            const std::atomic_bool* cancel)
        {
            if (cancel && *cancel) throw std::runtime_error("Calculation cancelled");
            VibronicStateCount(int(out.groundModes.frequenciesCm.size()),cutoff,r.mixModes);
            out.displacement=DisplacedOscillators(out.groundModes,r.verticalGradient,cutoff);
            const auto& relaxed=r.excited.point;
            out.gaps=EmissionGaps(r.ground.point.totalHartree,r.excitedAtGround.totalHartree,
                r.groundAtExcitedHartree,relaxed.totalHartree,
                out.groundModes.zpeHartree,out.excitedModes.zpeHartree);
            const double emission=relaxed.transitionDipole.squaredNorm();
            const double absorption=r.excitedAtGround.transitionDipole.squaredNorm();
            const double origin=*out.gaps.zeroZero;
            if (r.mixModes) {
                // Only v=0 -> v' and v'=0 -> v are populated. Materializing
                // the entire rectangular table instead would cost O(N^2).
                {
                    const auto row=FranckCondonFactors(out.transform.value(),0,cutoff,cancel);
                    out.absorptionFactors=row.factors.row(0).transpose();
                    out.absorptionProbability=out.absorptionFactors.sum();
                    out.absorptionLines=DuschinskyAbsorption(row,origin,absorption);
                }
                out.factors=FranckCondonFactors(out.transform.value(),cutoff,0,cancel);
                out.emissionProbability=out.factors->factors.col(0).sum();
                out.lines=DuschinskyEmission(*out.factors,origin,emission,r.radiantPower);
            } else {
                out.absorptionProbability=out.emissionProbability=out.displacement.retainedProbability;
                out.absorptionLines=HarmonicAbsorption(out.displacement,origin,absorption,1.e-12,cancel);
                out.lines=HarmonicEmission(out.displacement,origin,emission,r.radiantPower,1.e-12,cancel);
            }
        }
    }

    RelaxationSpectrum ReweightRelaxation(const SurfaceSpec& excited,
        const RelaxationResult& retained, const Eigen::VectorXd& massesU, const std::atomic_bool* cancel)
    {
        return ReweightRelaxation(excited,retained,massesU,cancel,std::nullopt);
    }

    RelaxationSpectrum ReweightRelaxation(const SurfaceSpec& excited,
        const RelaxationResult& retained, const Eigen::VectorXd& massesU, const std::atomic_bool* cancel,
        std::optional<int> maxQuanta)
    {
        if (cancel && *cancel) throw std::runtime_error("Calculation cancelled");
        const auto lower=MoleculeAt(lowerSurface(excited),retained.ground.point);
        const auto upper=MoleculeAt(excited,retained.excited.point);
        RelaxationSpectrum out;
        const int cutoff=maxQuanta.value_or(retained.maxQuanta);
        VibronicStateCount(int(retained.groundModes.frequenciesCm.size()),cutoff,retained.mixModes);
        if (!massesU.size() || (massesU.size()==retained.groundModes.massesU.size() &&
                massesU==retained.groundModes.massesU)) {
            out.groundModes=retained.groundModes;
            out.excitedModes=retained.excitedModes;
            out.transform=retained.transform;
        } else {
            out.groundModes=minimumModes(lower,retained.groundHessian,massesU);
            out.excitedModes=minimumModes(upper,retained.excitedHessian,massesU);
            if (retained.mixModes) out.transform=AlignVibrations(lower,out.groundModes,upper,out.excitedModes);
        }
        spectrum(out,retained,cutoff,cancel);
        return out;
    }

    RelaxationResult CalculateRelaxation(const SurfaceSpec& excited, const OptimizationOptions& o,
        const std::atomic_bool* cancel, const Eigen::VectorXd& massesU, const SurfacePoint* initialAnchor,
        int maxQuanta, bool radiantPower, bool mixModes)
    {
        const bool cis=excited.method==PostHFMethod::CIS;
        if (!cis && !(excited.method && IsCI(*excited.method) &&
            excited.quantity==CIScanQuantity::ExcitedTotal))
            throw std::invalid_argument("Select a tracked CIS or CI excited total for relaxation.");
        if (!cis && o.gradient!=DerivativeMethod::Numerical)
            throw std::invalid_argument("CI relaxation requires numerical derivatives.");
        const auto atoms=excited.molecule.atoms.size();
        if (atoms<2) throw std::invalid_argument("Relaxation requires at least two nuclei.");
        // A linear minimum has one more mode than a nonlinear minimum.
        // Reject impossible limits now and recheck when the rank is known.
        VibronicStateCount(atoms==2 ? 1 : int(3*atoms-6),maxQuanta,mixModes);
        const auto masses=massesU.size() ? massesU : IsotopeMasses(excited.molecule);
        if (masses.size()!=static_cast<Eigen::Index>(excited.molecule.atoms.size()) ||
            !(masses.minCoeff()>0.) || !masses.allFinite())
            throw std::invalid_argument("Specify one positive isotope mass per atom.");

        RelaxationResult result;
        result.maxQuanta=maxQuanta;
        result.radiantPower=radiantPower;
        result.mixModes=mixModes;
        const auto lower=lowerSurface(excited);
        result.ground=OptimizeGeometry(lower,o,cancel);
        if (!result.ground.converged)
            throw std::runtime_error("Ground relaxation failed. "+result.ground.diagnostic);
        const auto& ground=result.ground.point;
        const auto lowerMinimum=MoleculeAt(lower,ground.coordinates);
        result.groundHessian=minimumHessian(lower,ground,o,cancel);
        result.groundModes=minimumModes(lowerMinimum,result.groundHessian,masses);
        VibronicStateCount(int(result.groundModes.frequenciesCm.size()),maxQuanta,mixModes);

        // Follow a supplied parent through accepted steps only. Otherwise the
        // requested energy-ordered root is selected at the ground minimum.
        if (initialAnchor) {
            result.excitedAtGround=*initialAnchor;
            for (const auto& step : result.ground.history)
                result.excitedAtGround=EvaluateSurface(excited,step.coordinates,&result.excitedAtGround,cancel);
        } else result.excitedAtGround=EvaluateSurface(excited,ground.coordinates,nullptr,cancel);
        const auto& vertical=result.excitedAtGround;
        if (std::abs(vertical.totalHartree-vertical.gapHartree-ground.totalHartree)>1.e-7)
            throw std::runtime_error("Inconsistent lower state at the absorption geometry.");
        DerivativeRequest r;
        r.gradient=o.gradient;
        r.step=o.differenceStep;
        r.extrapolate=o.extrapolate;
        result.verticalGradient=Differentiate(excited,vertical,r,cancel).gradient;

        auto upper=excited;
        upper.molecule=lowerMinimum;
        result.excited=OptimizeGeometry(upper,o,cancel,&vertical);
        if (!result.excited.converged)
            throw std::runtime_error("Excited relaxation failed. "+result.excited.diagnostic);
        const auto& relaxed=result.excited.point;
        result.excitedHessian=minimumHessian(upper,relaxed,o,cancel);
        // Each tracked evaluation already solved both states at the same
        // geometry. A fresh energy-ordered solve could use a different parent.
        result.groundAtExcitedHartree=relaxed.totalHartree-relaxed.gapHartree;
        const auto upperMinimum=MoleculeAt(upper,relaxed.coordinates);
        result.excitedModes=minimumModes(upperMinimum,result.excitedHessian,masses);
        if (mixModes)
            result.transform=AlignVibrations(lowerMinimum,result.groundModes,upperMinimum,result.excitedModes);
        spectrum(result,result,maxQuanta,cancel);
        return result;
    }
}
