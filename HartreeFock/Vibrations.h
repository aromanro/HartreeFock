#pragma once

#include "HartreeFockEigenABI.h"
#include "ElectronicSpectrum.h"
#include "EnergySurface.h"
#include <array>
#include <complex>
#include <map>
#include <optional>

namespace HartreeFock {
    // One mass in unified atomic mass units per atom in molecule order.
    // Replace entries of this vector before analysis to model isotopologues.
    Eigen::VectorXd IsotopeMasses(const Systems::Molecule& molecule);

    enum class Rotor { Atom, Linear, Spherical, Prolate, Oblate, Asymmetric };
    enum class IRIntensityUnit { Relative, KmPerMol };
    // VCI transitions need not correspond to a single harmonic displacement.
    enum class LinearPolarization { Displacement, TransitionDipole };
    enum class RotationalWeight { Absorption, Angular };

    // d(mu)/dQ is in e/sqrt(m_e). The integrated harmonic intensity is
    // pi N_A r_e / 3 times its squared norm in m/mol, with r_e the classical
    // electron radius (CODATA 2022). Convert metres to kilometres once here.
    inline constexpr double IRKmPerMolFactor =
        3.14159265358979323846 * 6.02214076e23 * 2.8179403205e-15 / 3000.;

    // First-order centrifugal response of a signed transition moment.
    // Each principal dipole component a,b,c has a symmetric tensor acting
    // on either the upper or lower rotor. Units match dipoleDerivatives.
    struct HermanWallis {
        using Tensor = std::array<Eigen::Matrix3d,3>;
        Tensor upper{Eigen::Matrix3d::Zero(),Eigen::Matrix3d::Zero(),Eigen::Matrix3d::Zero()};
        Tensor lower{Eigen::Matrix3d::Zero(),Eigen::Matrix3d::Zero(),Eigen::Matrix3d::Zero()};
    };

    struct NormalModes {
        Eigen::VectorXd massesU, frequenciesCm, intensities;
        // Columns are unit mass-weighted displacements L, M^(-1/2)L and d(mu)/dQ.
        // Negative wavenumbers denote imaginary modes. Relative intensities are |d(mu)/dQ|^2.
        Eigen::MatrixXd modes, cartesianModes, dipoleDerivatives;
        int rigidRank = 0, imaginary = 0, marginal = 0;
        double zpeHartree = 0.; // sum over positive modes only
        bool borderlineLinear = false;
        Rotor rotor = Rotor::Atom;
        Eigen::Vector3d centerBohr = Eigen::Vector3d::Zero();
        Eigen::Vector3d moments = Eigen::Vector3d::Zero(); // electron mass times bohr squared
        Eigen::Matrix3d axes = Eigen::Matrix3d::Identity(); // ascending moment
        Eigen::Vector3d rotationalCm = Eigen::Vector3d::Zero(); // zero on a missing axis
        // Principal axis a,b,c (0,1,2) of a unique C2 exchange of two equivalent
        // nuclei in an asymmetric top. -1 if unavailable or ambiguous.
        int exchangeAxis = -1;
        // Like intensities, empty when the dipole Jacobian was not supplied.
        Eigen::VectorXd intensitiesKmPerMol;
        // Empty selects fixed dipoles. Otherwise one response per band.
        std::vector<HermanWallis> hermanWallis;
    };

    // Input geometry in bohr, permanent dipole in au about the center
    // of mass, both Cartesian. Returns the leading harmonic response.
    std::vector<HermanWallis> HarmonicHermanWallis(const NormalModes&,
        const Eigen::VectorXd& coordinatesBohr, const Eigen::Vector3d& permanentDipole);

    // The Hessian and optional 3 x 3N dipole Jacobian must refer to the same
    // fixed frame and geometry, in atomic units. Check stationarity separately.
    // The rank tolerance compares the shortest and longest rotational norms.
    // Values within a factor of two of this threshold flag uncertain linearity.
    NormalModes AnalyzeVibrations(const Systems::Molecule& molecule, const Eigen::MatrixXd& hessian,
        const Eigen::MatrixXd& dipoleJacobian = {}, const Eigen::VectorXd& massesU = {},
        double linearityTolerance = 2.e-4, double marginalCm = 1.);

    struct RotationalLine {
        int mode, lowerJ, upperJ, lowerSublevel, upperSublevel;
        double wavenumberCm, weight;
        int exchangeParity = 0; // lower state +1 even/symmetric, -1 odd/antisymmetric, 0 unassigned
        int upperParity = 0; // linear |l|=1 only, +1 e (P/R), -1 f (Q)
        int lowerK = 0, upperK = 0; // signed axial projections for the Coriolis model
        // Unit transition dipole amplitude in the rotor eigenvector phases.
        // For linear bends a single complex component represents both signs of l.
        std::complex<double> opticalAmplitude{};
        // Sign of a coupled H2O amplitude relative to its uncoupled
        // parent in the same eigenvector phases. Zero means widths only.
        int parentPhase = 1;
    };

    struct MultipoleJump {
        int J, sublevel; // target state
        double gapCm, probability; // target minus source energy, |amplitude|^2
        std::complex<double> amplitude;
    };
    struct MultipoleLevel {
        int J, sublevel;
        double energyCm;
        std::vector<MultipoleJump> jumps;
        int exchangeParity = 0;
    };

    // Components are in the equilibrium a,b,c principal frame. Rank 1 uses
    // the dipole, rank 2 the traceless quadrupole Theta=(3rr'-r^2 I)/2.
    // Unit normalization uses |mu| or sqrt(2 Theta:Theta/3). Sources are
    // indexed by J (linear) or J*J+sublevel (tops) as in RotationalBands.
    // Sources stop at maxJ (up to 100000 linear, 99 tops). Targets
    // extend through maxJ+rank. The table includes elastic
    // jumps. There are no thermal populations or spin weights here.
    // A zero moment yields empty jump lists. Linear moments use their
    // axial components. linearL selects a bending ladder, with empty
    // entries for J < |l| to retain the same state indexing.
    std::vector<MultipoleLevel> MultipoleLadder(const NormalModes& m,
        const Eigen::Vector3d& dipolePrincipal, const Eigen::Matrix3d& quadrupolePrincipal,
        int rank, int maxJ, const std::atomic_bool* cancel = nullptr, int linearL = 0);
    // Same P/Q/R optical branch before and after transfer on both legs.
    double MultipoleRecoupling(int lowerJ, int upperJ, int step, int rank);

    struct RotorJump {
        int J, Ka, Kc; // target state
        double gapCm, probability; // target minus source energy, unit-dipole line strength
        double amplitude; // signed, probability = amplitude^2
    };
    struct RotorLevel {
        int J, Ka, Kc, exchangeParity;
        double energyCm;
        std::vector<RotorJump> jumps;
    };
    // Rigid asymmetric rotor with a unit permanent dipole on the H-exchange
    // axis (a=0 or b=1). Sources through maxJ (0..96) are indexed by
    // J*J + J + Ka - Kc. Targets include maxJ+1. Probabilities are summed
    // over lab polarizations and final M, averaged over initial M, and
    // sum to one per source. They contain no thermal or spin weights.
    // Both dipoles use the same b,c,a body frame and real rotor phases.
    // The b amplitude is real. For a, a common factor i has been removed.
    std::vector<RotorLevel> WaterDipoleLadder(const Eigen::Vector3d& abc, int exchangeAxis,
        int maxJ, const std::atomic_bool* cancel = nullptr);

    // Overlap of two unit-normalized rank-one optical tensors after
    // dipole transfer on each leg. Both optical J values change by the
    // same step (0 or +1). The collision normalization is symmetric.
    double DipoleRecoupling(int lowerJ, int upperJ, int step);

    struct RotorState {
        // Linear (0,B,B) or principal (A,B,C) in cm^-1. An absent lower
        // value uses equilibrium constants. An absent upper uses the lower.
        std::optional<Eigen::Vector3d> constantsCm;
        double distortionCm = 0.; // isotropic quartic D, independent for each state
    };
    struct RotorBand {
        RotorState upper;
        double doublingCm = 0.; // linear perpendicular band, f - e = q J(J+1)
        double zeta = 0.; // dimensionless axial Coriolis constant for symmetric tops
    };
    struct RotorModel {
        RotorState lower;
        RotorBand band; // default upper state
        std::map<int,RotorBand> bands; // full overrides indexed by zero-based mode
        std::optional<int> maxLowerJ; // absent selects a thermal cutoff
        bool custom() const {
            return lower.constantsCm || lower.distortionCm || band.upper.constantsCm ||
                band.upper.distortionCm || band.doublingCm || band.zeta || maxLowerJ || !bands.empty();
        }
        bool usesCoriolis(std::size_t modeCount) const {
            if (band.zeta && bands.size()<modeCount) return true;
            for (const auto& entry:bands) if (entry.second.zeta) return true;
            return false;
        }
    };

    // The sublevel indices are energy ordered in each J block for tops.
    // A linear rotor has lower |l|=0 and upper |l|=0 or 1 as its indices.
    // Relative nuclear spin weights for even/odd J of a linear lower state,
    // or symmetric/antisymmetric rotational states under a supported C2 exchange.
    // They exclude the magnetic degeneracy, which is already included here.
    // Absorption weights each populated angular component by its own positive
    // wavenumber times (1 - exp(-hc nu/kT)), with the latter factor 1 at T=0.
    // The fixed-dipole distribution is normalized to its input area before
    // applying any Herman-Wallis amplitude correction. Angular returns only
    // population times angular strength for callers applying line factors later.
    // At positive temperature automatic top spectra omit negligible fundamentals
    // totaling at most 1e-18 of the strongest band, and weak components totaling
    // under 4e-12 of each band before line factors. Supply maxLowerJ for a listing
    // through that J without either thermal weight cutoff.
    std::vector<RotationalLine> RotationalBands(const NormalModes& modes, double temperatureK,
        const std::atomic_bool* cancel = nullptr, double evenSpinWeight = 1., double oddSpinWeight = 1.,
        IRIntensityUnit unit = IRIntensityUnit::Relative, const RotorModel& model = {},
        LinearPolarization polarization = LinearPolarization::Displacement,
        RotationalWeight weighting = RotationalWeight::Absorption);

    // Negative temperature selects unresolved fundamentals. For resolved bands
    // use Kelvin and equal spin weights. The default rotor is rigid.
    std::vector<Spectral::WeightedLine> InfraredLines(const NormalModes& modes,
        double temperatureK = -1., const std::atomic_bool* cancel = nullptr,
        IRIntensityUnit unit = IRIntensityUnit::Relative, const RotorModel& model = {});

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
        FieldDiagnostics field;
        std::vector<Spectral::CISAlgorithm> cisAlgorithms; // actual solver per excited CIS point
    };
    DiatomicCurve ScanDiatomic(const SurfaceSpec&, const Eigen::VectorXd& radiiBohr,
        const std::atomic_bool* cancel = nullptr, const Eigen::VectorXd& massesU = {});

    inline constexpr int maxRadialGridPoints = 16386; // two Dirichlet walls included
    inline constexpr int maxDenseRadialPoints = 2048; // interior points
    inline constexpr int maxRadialLevels = 2048; // per electronic surface and J
    struct RadialLevels {
        Eigen::VectorXd radiiBohr, energiesHartree, edgeProbability;
        Eigen::MatrixXd wavefunctions; // quadrature-normalized, one column per state
        double reducedMass = 0.; // electron masses
        int J = 0;
        Spectral::CISAlgorithm algorithm = Spectral::CISAlgorithm::Dense;
        int products = 0, restarts = 0;
    };
    // Both endpoints are Dirichlet walls outside the turning points. The edge
    // check covers the outermost 3% on either side of the uniform grid.
    RadialLevels SolveRadial(const Eigen::VectorXd& radiiBohr, const Eigen::VectorXd& potentialHartree,
        double reducedMass, int count, int J = 0, const std::atomic_bool* cancel = nullptr,
        double maxEdgeProbability = 1.e-6, Spectral::CISAlgorithm algorithm = Spectral::CISAlgorithm::Automatic);
    Eigen::MatrixXd RadialOverlaps(const RadialLevels& lower, const RadialLevels& upper);

    struct RadialTransition {
        int lowerV, upperV, lowerJ, upperJ;
        double energyHartree, dipoleStrength, weight;
    };
    // Low-J expansion G(v)-G(0) + B_v X - D_v X^2, X = J(J+1).
    struct RadialFitLevel {
        double originCm = 0., bCm = 0., dCm = 0., rmsCm = 0., maxErrorCm = 0.;
        double termCm(int J) const;
    };
    struct RadialFit {
        int maxJ = 0; // highest included shell, including upper states
        std::vector<RadialFitLevel> levels;
        Spectral::CISAlgorithm algorithm = Spectral::CISAlgorithm::Dense;
        double transitionCm(int lowerV, int upperV, int lowerJ, int upperJ) const;
    };
    RadialFit FitRadialConstants(const DiatomicCurve&, double reducedMass, int levels, int maxJ,
        const std::atomic_bool* cancel = nullptr, Spectral::CISAlgorithm algorithm = Spectral::CISAlgorithm::Automatic);
    // Changes on extending a finite calculation, not bounds on the full tail.
    // Ratios use the included partition sum. Weight includes both branches.
    struct RadialDiagnostics {
        double nextJRatio = 0., nextVRatio = 0.; // next two J shells, next lower v
        double nextLevelWeight = 0., includedWeight = 0.; // first omitted final v, included lines
        bool jCheckComplete = true, levelCheckComplete = true;
        // The first omitted overtone can be dark. Check the following one
        // too when the DVR resolves it on every contributing branch.
        std::optional<double> secondLevelWeight;
        Spectral::CISAlgorithm algorithm = Spectral::CISAlgorithm::Dense;
        int products = 0, restarts = 0;
    };
    // Lower levels through maxLowerJ and populatedLevels-1 form the thermal
    // ensemble. Increase both until the spectrum converges. Includes overtones
    // and the net absorption factor 1 - exp(-gap/kT) at finite temperature.
    // An optional fit reuses the DVR solves from J=0 through maxLowerJ+1.
    std::vector<RadialTransition> RadialInfrared(const DiatomicCurve&, double reducedMass,
        int levels, int populatedLevels, int maxLowerJ, double temperatureK,
        const std::atomic_bool* cancel = nullptr, double evenSpinWeight = 1.,
        double oddSpinWeight = 1., RadialDiagnostics* diagnostics = nullptr, RadialFit* fit = nullptr,
        Spectral::CISAlgorithm algorithm = Spectral::CISAlgorithm::Automatic);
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
