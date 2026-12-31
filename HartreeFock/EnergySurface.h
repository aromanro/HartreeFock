#pragma once

#include "HartreeFockEigenABI.h"
#include "ElectronicSpectrum.h"
#include "HFDerivatives.h"
#include "Molecule.h"
#include "PostHF.h"
#include "SurfaceJobs.h"
#include <Eigen/Core>
#include <atomic>
#include <functional>
#include <iosfwd>
#include <memory>
#include <optional>
#include <vector>

namespace HartreeFock {
    enum class GeometryUnit { Bohr, Angstrom };
    enum class DipoleMethod { Default, FiniteField, RelaxedMP2 };
    Systems::Molecule ReadXYZ(std::istream& xyz, const Chemistry::Basis&, GeometryUnit,
        unsigned alphaElectrons = 0, unsigned betaElectrons = 0);

    // Atom and AO order, spin populations, Hamiltonian and state are fixed over a surface.
    // Coordinates throughout the numerical API are atom-major xyz in bohr.
    struct SurfaceSpec {
        Systems::Molecule molecule;
        bool restricted = true;
        bool useOrthonormalBasis = false, useDIIS = true, useLotsOfMemory = true;
        bool addAsymmetry = true, seedFromAnchor = false;
        double asymmetry = .1, mixing = .75, initialGuess = .75, minimumOverlap = .5;
        int maxIterations = 3000, maxDIISiterations = 1000, normalIterAfterDIIS = 0;
        std::optional<PostHFMethod> method; // absent for uncorrelated HF
        CISettings ci;
        int root = 1; // positive excitation number, including dark states
        CIScanQuantity quantity = CIScanQuantity::GroundTotal; // only for CI
        bool scalarCorrection = false;
        bool allowReferenceDipole = false; // opt in to HF/parent dipoles on corrected surfaces
        DipoleMethod dipoleMethod = DipoleMethod::Default; // explicit correlated model takes precedence
        double fieldStep = .001; // atomic units, independent of the Cartesian step
        Spectral::CISAlgorithm cisAlgorithm = Spectral::CISAlgorithm::Automatic;
        int jobs = 1; // maximum independent electronic solves, 0 for automatic
        PropertyProgress progress; // synchronous, never retained in a state anchor
    };

    double SurfaceJobBytes(const SurfaceSpec&, bool response=false);

    enum class DipoleSource { Unavailable, HF, CI, ReferenceHF, ParentCI, FiniteField, RelaxedMP2 };
    struct FieldDiagnostics {
        std::size_t evaluations = 0; // additional field solves, separate from geometry evaluations
        double maximumChange = 0.; // largest |mu(F/2) - mu(F)| component in au
        double minimumOverlap = 1., maxResidual = 0.;
        void include(const FieldDiagnostics&);
    };
    struct SurfaceAnchor;
    struct SurfacePoint {
        Eigen::VectorXd coordinates;
        double totalHartree = 0., referenceHartree = 0., gapHartree = 0.;
        double massVelocity = 0., darwin = 0., residual = 0., stateOverlap = 1.;
        int root = 0;
        // Spin expectations for the two spin-free CI states. A one-state CI
        // calculation repeats the selected spin. RHF singlet CIS gives zero.
        double lowerSpinSquared = 0., upperSpinSquared = 0.;
        std::optional<PostHFMethod> method;
        Eigen::Vector3d dipole = Eigen::Vector3d::Zero();
        Eigen::Vector3d transitionDipole = Eigen::Vector3d::Zero();
        DipoleSource dipoleSource = DipoleSource::Unavailable;
        // A trial never mutates its parent. Commit by retaining the returned point.
        std::shared_ptr<const SurfaceAnchor> anchor;
        FieldDiagnostics field;
        Spectral::CISAlgorithm cisAlgorithm = Spectral::CISAlgorithm::Automatic; // actual solver at this point
    };

    Eigen::VectorXd CoordinatesBohr(const Systems::Molecule&);
    Systems::Molecule MoleculeAt(const SurfaceSpec&, const Eigen::VectorXd& coordinates);
    // Verify atom order, basis, spin populations, state and dipole settings
    // against a retained solution. Differentiate can refresh changed dipoles.
    Systems::Molecule MoleculeAt(const SurfaceSpec&, const SurfacePoint&);
    SurfacePoint EvaluateSurface(const SurfaceSpec&, const Eigen::VectorXd& coordinates,
        const SurfacePoint* anchor = nullptr, const std::atomic_bool* cancel = nullptr);
    // Minimum occupied-space overlap over spin channels, as used to check
    // continuity of neighboring ground states solved independently.
    double OccupiedSurfaceOverlap(const SurfacePoint& previous, const SurfacePoint& current,
        const std::atomic_bool* cancel = nullptr);

    enum class DerivativeMethod { None, Numerical, Analytical, GradientDifference, Compare };
    struct DerivativeRequest {
        DerivativeMethod gradient = DerivativeMethod::Analytical;
        DerivativeMethod hessian = DerivativeMethod::None;
        DerivativeMethod dipoleJacobian = DerivativeMethod::None;
        double step = .005; // bohr
        bool extrapolate = false; // central differences at step and step/2, then Richardson
        double maxHessianAsymmetry = 1.e-4;
    };

    // Check method and step compatibility before launching a geometry search.
    void ValidateDerivativeRequest(const SurfaceSpec&, const DerivativeRequest&);

    struct DerivativeComparison {
        // Raw Cartesian data precede symmetry averaging and mode projection.
        // The largest signed discrepancy is identified by zero-based indices.
        Eigen::MatrixXd analytical, numerical, difference; // analytical minus numerical
        Eigen::MatrixXd coarse, fine; // raw finite differences when extrapolating
        double maximum = 0., rms = 0.;
        Eigen::Index row = 0, column = 0;
    };
    struct StepSensitivity {
        // Absolute maximum and RMS of D(h/2) - D(h) in the derivative's
        // native units, before Richardson extrapolation or symmetrization.
        double maximum = 0., rms = 0.;
    };
    struct DerivativeResult {
        SurfacePoint center;
        Eigen::VectorXd gradient;
        Eigen::MatrixXd hessian, dipoleJacobian;
        std::optional<DerivativeComparison> gradientComparison, hessianComparison, dipoleComparison;
        std::optional<GradientContributions> gradientParts; // analytical HF only
        double step = 0., hessianAsymmetry = 0., maxResidual = 0.;
        double minimumStateOverlap = 1.; // includes all accepted stencil points
        std::size_t evaluations = 0; // includes any center solve done by this call
        // Present only for quantities evaluated numerically at both steps.
        std::optional<StepSensitivity> gradientSensitivity, hessianSensitivity, dipoleSensitivity;
        FieldDiagnostics field; // center and dipole stencil
    };
    DerivativeResult Differentiate(const SurfaceSpec&, const SurfacePoint& center,
        const DerivativeRequest&, const std::atomic_bool* cancel = nullptr);
    DerivativeResult Differentiate(const SurfaceSpec&, const Eigen::VectorXd& coordinates,
        const DerivativeRequest&, const std::atomic_bool* cancel = nullptr);
    // Follow the parent into a new geometry. All displacements refer to the
    // resulting center. Retain the returned center only if the trial succeeds.
    DerivativeResult DifferentiateTrial(const SurfaceSpec&, const Eigen::VectorXd& coordinates,
        const SurfacePoint& parent, const DerivativeRequest&, const std::atomic_bool* cancel = nullptr);

    struct OptimizationStep {
        Eigen::VectorXd coordinates;
        double totalHartree, energyChange, maxGradient, rmsGradient, maxDisplacement, stateOverlap;
    };
    struct OptimizationOptions {
        DerivativeMethod gradient = DerivativeMethod::Analytical;
        double differenceStep = .005;
        bool extrapolate = true;
        double gradientTolerance = 1.e-5, stepTolerance = 1.e-5, energyTolerance = 1.e-10;
        double stepLimit = .2;
        int maxIterations = 100, maxTrials = 16;
        std::function<void(const OptimizationStep&)> progress;
        // Optional small basis for one analytical RHF starting Hessian.
        // Borrowed only for the duration of the optimization. Null uses ordinary BFGS.
        const Chemistry::Basis* preconditionerBasis = nullptr;
    };
    struct OptimizationResult {
        SurfacePoint point;
        Eigen::VectorXd gradient;
        std::vector<OptimizationStep> history;
        std::size_t evaluations = 0, rejectedSteps = 0;
        bool converged = false;
        std::string diagnostic;
        // evaluations counts only the requested surface, excluding the auxiliary RHF solve.
        bool preconditioned = false;
        std::string preconditionerDiagnostic; // reason for falling back to ordinary BFGS
    };
    // initialAnchor identifies the state to follow into the initial geometry.
    OptimizationResult OptimizeGeometry(const SurfaceSpec&, const OptimizationOptions& = {},
        const std::atomic_bool* cancel = nullptr, const SurfacePoint* initialAnchor = nullptr);
}
