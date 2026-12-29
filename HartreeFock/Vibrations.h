#pragma once

#include "HartreeFockEigenABI.h"
#include "ElectronicSpectrum.h"
#include <optional>

namespace Systems { class Molecule; }

namespace HartreeFock {
    // One mass in unified atomic mass units per atom in molecule order.
    // Replace entries of this vector before analysis to model isotopologues.
    Eigen::VectorXd IsotopeMasses(const Systems::Molecule& molecule);

    enum class Rotor { Atom, Linear, Spherical, Prolate, Oblate, Asymmetric };

    struct NormalModes {
        Eigen::VectorXd massesU, frequenciesCm, intensities;
        // Columns are unit mass-weighted displacements L, M^(-1/2)L and d(mu)/dQ.
        // Negative wavenumbers denote imaginary modes. Intensities are relative.
        Eigen::MatrixXd modes, cartesianModes, dipoleDerivatives;
        int rigidRank = 0, imaginary = 0, marginal = 0;
        double zpeHartree = 0.; // sum over positive modes only
        bool borderlineLinear = false;
        Rotor rotor = Rotor::Atom;
        Eigen::Vector3d centerBohr = Eigen::Vector3d::Zero();
        Eigen::Vector3d moments = Eigen::Vector3d::Zero(); // electron mass times bohr squared
        Eigen::Matrix3d axes = Eigen::Matrix3d::Identity(); // ascending moment
        Eigen::Vector3d rotationalCm = Eigen::Vector3d::Zero(); // zero on a missing axis
    };

    // The Hessian and optional 3 x 3N dipole Jacobian must refer to the same
    // fixed frame and geometry, in atomic units. Check stationarity separately.
    NormalModes AnalyzeVibrations(const Systems::Molecule& molecule, const Eigen::MatrixXd& hessian,
        const Eigen::MatrixXd& dipoleJacobian = {}, const Eigen::VectorXd& massesU = {},
        double linearityTolerance = 1.e-7, double marginalCm = 1.);

    struct RotationalLine {
        int mode, lowerJ, upperJ, lowerSublevel, upperSublevel;
        double wavenumberCm, weight;
    };

    // The sublevel indices are energy ordered in each J block for tops.
    // A linear rotor has lower |l|=0 and upper |l|=0 or 1 as its indices.
    // The two spin weights refer to even/odd J of a linear lower state.
    std::vector<RotationalLine> RotationalBands(const NormalModes& modes, double temperatureK,
        const std::atomic_bool* cancel = nullptr, double evenSpinWeight = 1., double oddSpinWeight = 1.);

    // Negative temperature selects unresolved fundamentals. For resolved bands
    // use Kelvin, equal upper/lower rotational constants and equal spin weights.
    std::vector<Spectral::WeightedLine> InfraredLines(const NormalModes& modes,
        double temperatureK = -1., const std::atomic_bool* cancel = nullptr);

    struct SurfaceSpec;
    struct DiatomicCurve {
        Eigen::VectorXd radiiBohr, lowerHartree, upperHartree, stateOverlap;
        double reducedMass = 0.; // electron masses
        bool approximateDipole = false;
        // A ground scan retains the signed projection from atom 0 to atom 1
        // about the center of mass defined by the original isotope masses.
        // With a tracked excited total the transition vector is a row per R.
        Eigen::VectorXd permanentDipole;
        Eigen::MatrixXd transitionDipole;
        Eigen::VectorXi matchedRoots;
        Eigen::VectorXd lowerSpinSquared, upperSpinSquared;
    };
    DiatomicCurve ScanDiatomic(const SurfaceSpec&, const Eigen::VectorXd& radiiBohr,
        const std::atomic_bool* cancel = nullptr, const Eigen::VectorXd& massesU = {});

    struct RadialLevels {
        Eigen::VectorXd radiiBohr, energiesHartree, edgeProbability;
        Eigen::MatrixXd wavefunctions; // quadrature-normalized, one column per state
        double reducedMass = 0.; // electron masses
        int J = 0;
    };
    // Both endpoints are Dirichlet walls outside the turning points. The edge
    // check covers the outermost 3% on either side of the uniform grid.
    RadialLevels SolveRadial(const Eigen::VectorXd& radiiBohr, const Eigen::VectorXd& potentialHartree,
        double reducedMass, int count, int J = 0, const std::atomic_bool* cancel = nullptr,
        double maxEdgeProbability = 1.e-6);
    Eigen::MatrixXd RadialOverlaps(const RadialLevels& lower, const RadialLevels& upper);

    struct RadialTransition {
        int lowerV, upperV, lowerJ, upperJ;
        double energyHartree, dipoleStrength, weight;
    };
    // Lower levels through maxLowerJ and populatedLevels-1 form the thermal
    // ensemble. Increase both until the spectrum converges. Includes overtones.
    std::vector<RadialTransition> RadialInfrared(const DiatomicCurve&, double reducedMass,
        int levels, int populatedLevels, int maxLowerJ, double temperatureK,
        const std::atomic_bool* cancel = nullptr);
    // For J=0 on both electronic surfaces, return radial band origins without
    // rotational resolution. A one-row moment is the Condon approximation.
    // Upper populations are supplied per level, defaulting to pure v'=0.
    std::vector<RadialTransition> VibronicEmission(const RadialLevels& lower, const RadialLevels& upper,
        const Eigen::MatrixXd& transitionDipole, const Eigen::VectorXd& upperPopulations = {},
        bool radiantPower = false);
    // Oscillator strengths from v = 0, including the radial dependence of the dipole.
    std::vector<RadialTransition> VibronicAbsorption(const RadialLevels& lower, const RadialLevels& upper,
        const Eigen::MatrixXd& transitionDipole);

    struct RelaxationEnergies {
        double absorption, emission, adiabatic, relaxation; // hartree
        std::optional<double> zeroZero;
    };
    RelaxationEnergies EmissionGaps(double groundAtGround, double excitedAtGround,
        double groundAtExcited, double excitedAtExcited,
        std::optional<double> groundZPE = {}, std::optional<double> excitedZPE = {});

    struct DisplacementModel {
        Eigen::VectorXd frequenciesHartree, shifts, huangRhys;
        Eigen::MatrixXd poisson; // [quantum number, mode], no tail renormalization
        double retainedProbability = 0.;
    };
    DisplacementModel DisplacedOscillators(const NormalModes& ground,
        const Eigen::VectorXd& excitedGradientAtGround, int maxQuanta = 12);
    // Each cold direction needs one FC row or column of this length. Mixed modes
    // use a total cutoff and enforce the table limits. Independent modes use a
    // per-mode cutoff. Their count before pruning saturates at size_t max.
    std::size_t VibronicStateCount(int modes, int maxQuanta, bool mixModes);
    // Independent harmonic modes at zero temperature. Weights are photon
    // rates in 1/s or emitted powers in hartree/s per excited molecule.
    std::vector<Spectral::WeightedLine> HarmonicEmission(const DisplacementModel&, double zeroZeroHartree,
        double dipoleStrength, bool radiantPower = false, double minProbability = 1.e-12,
        const std::atomic_bool* cancel = nullptr);
    std::vector<Spectral::WeightedLine> HarmonicAbsorption(const DisplacementModel&, double zeroZeroHartree,
        double dipoleStrength, double minProbability = 1.e-12, const std::atomic_bool* cancel = nullptr);

    struct DuschinskyTransform {
        Eigen::Matrix3d rotation = Eigen::Matrix3d::Identity(); // excited Cartesian frame to ground
        Eigen::Vector3d translation = Eigen::Vector3d::Zero();
        Eigen::MatrixXd J;  // Q_excited = J Q_ground + K
        Eigen::VectorXd K, groundOmega, excitedOmega;
    };
    // Both molecules must use the same isotopes and atom order. Align the
    // centers of mass and fit a proper rotation, then rotate the modes too.
    DuschinskyTransform AlignVibrations(const Systems::Molecule& groundGeometry, const NormalModes& ground,
        const Systems::Molecule& excitedGeometry, const NormalModes& excited);

    struct FranckCondonTable {
        // Each row is an occupation vector with total excitation <= the requested cap.
        Eigen::MatrixXi groundQuanta, excitedQuanta;
        Eigen::VectorXd groundEnergies, excitedEnergies; // relative to each vibrational vacuum
        Eigen::MatrixXd amplitudes, factors; // lower (ground) by upper (excited)
    };
    FranckCondonTable FranckCondonFactors(const DuschinskyTransform&, int maxGroundQuanta,
        int maxExcitedQuanta = 0, const std::atomic_bool* cancel = nullptr);
    std::vector<Spectral::WeightedLine> DuschinskyEmission(const FranckCondonTable&, double zeroZeroHartree,
        double dipoleStrength, bool radiantPower = false, const Eigen::VectorXd& upperPopulations = {});
    std::vector<Spectral::WeightedLine> DuschinskyAbsorption(const FranckCondonTable&, double zeroZeroHartree,
        double dipoleStrength);
}
