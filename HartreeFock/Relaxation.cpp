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

        void spectrum(RelaxationSpectrum& out, const RelaxationResult& r,
            const Systems::Molecule& ground, const Systems::Molecule& excited,
            const std::atomic_bool* cancel)
        {
            if (cancel && *cancel) throw std::runtime_error("Calculation cancelled");
            out.excitedModes=minimumModes(excited,r.excitedHessian,out.groundModes.massesU);
            out.displacement=DisplacedOscillators(out.groundModes,r.verticalGradient,r.maxQuanta);
            const auto& relaxed=r.excited.point;
            out.gaps=EmissionGaps(r.ground.point.totalHartree,r.excitedAtGround.totalHartree,
                r.groundAtExcitedHartree,relaxed.totalHartree,
                out.groundModes.zpeHartree,out.excitedModes.zpeHartree);
            const double strength=relaxed.transitionDipole.squaredNorm();
            if (r.mixModes) {
                out.transform=AlignVibrations(ground,out.groundModes,excited,out.excitedModes);
                out.factors=FranckCondonFactors(*out.transform,r.maxQuanta,0,cancel);
                out.lines=DuschinskyEmission(*out.factors,*out.gaps.zeroZero,strength,r.radiantPower);
            } else out.lines=HarmonicEmission(out.displacement,*out.gaps.zeroZero,
                strength,r.radiantPower,1.e-12,cancel);
        }
    }

    RelaxationSpectrum ReweightRelaxation(const SurfaceSpec& excited,
        const RelaxationResult& retained, const Eigen::VectorXd& massesU, const std::atomic_bool* cancel)
    {
        if (cancel && *cancel) throw std::runtime_error("Calculation cancelled");
        const auto lower=MoleculeAt(lowerSurface(excited),retained.ground.point);
        const auto upper=MoleculeAt(excited,retained.excited.point);
        RelaxationSpectrum out;
        out.groundModes=minimumModes(lower,retained.groundHessian,massesU);
        spectrum(out,retained,lower,upper,cancel);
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
        if (excited.molecule.atoms.size()<2 || maxQuanta<0 || maxQuanta>10000)
            throw std::invalid_argument("Invalid molecular geometry or emission quantum limit.");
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
        spectrum(result,result,lowerMinimum,MoleculeAt(upper,relaxed.coordinates),cancel);
        return result;
    }
}
