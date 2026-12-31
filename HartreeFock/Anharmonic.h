#pragma once

#include "Vibrations.h"
#include <array>

namespace HartreeFock {
    inline constexpr int maxAnharmonicModes = 8;
    inline constexpr int maxAnharmonicStates = 600;
    inline constexpr int maxVCIBasisStates = 20000;

    struct ForceFieldOptions {
        std::vector<int> modes; // zero-based harmonic modes, empty selects all
        double step = .1; // dimensionless q = sqrt(omega) Q in atomic units
        bool extrapolate = false;
        bool numerical = false; // force energy and moment differences even on HF
    };

    // Derivatives at equilibrium, before Taylor factorials. Adjacent indices
    // are flattened in mode order, e.g. (i,j,k) -> (i*n+j)*n+k.
    struct AnharmonicField {
        std::vector<int> modes;
        Eigen::VectorXd frequenciesCm;
        Eigen::MatrixXd cubicCm, quarticCm; // (i,jk), (ij,kl) in cm^-1
        // Optional VCI terms. Each sorted monomial is stored once with
        // its Taylor factorials already included, in dimensionless q.
        struct PotentialTerm { std::vector<int> modes; double coefficientCm; };
        std::vector<PotentialTerm> higherPotential;
        Eigen::MatrixXd dipole1, dipole2, dipole3; // (xyz,i), (xyz,ij), (xyz,ijk) in au
        Eigen::Vector3d rotationalCm = Eigen::Vector3d::Zero();
        std::array<Eigen::MatrixXd,3> coriolis; // antisymmetric zeta in the principal frame
        std::size_t evaluations = 0;
        bool numerical = false;
        double minOverlap = 1., maxResidual = 0.;
        FieldDiagnostics field;
        double cubicChangeCm = 0., quarticChangeCm = 0., dipole2Change = 0., dipole3Change = 0.;
    };
    void SetVibrationalAngularMomentum(AnharmonicField&, const NormalModes&);
    void ValidateForceFieldOptions(const ForceFieldOptions&);
    AnharmonicField BuildAnharmonicField(const SurfaceSpec&, const DerivativeResult& equilibrium,
        const NormalModes&, const ForceFieldOptions& options = {}, const std::atomic_bool* cancel = nullptr);

    enum class AnharmonicMethod { VPT2, VCI };
    struct AnharmonicOptions {
        AnharmonicMethod method = AnharmonicMethod::VPT2;
        int basisQuanta = 4, maxQuanta = 2, populatedQuanta = 1; // total quanta
        double resonanceCm = 100.; // harmonic detuning for variational mixing
        Spectral::CISAlgorithm algorithm = Spectral::CISAlgorithm::Automatic;
        int maxStates = 0; // VCI only. Lowest levels including ground, 0 = full spectrum.
    };
    struct AnharmonicLevel {
        std::vector<int> quanta; // largest harmonic component, in active mode order
        double energyCm = 0., population = 0., character = 0.;
    };
    struct AnharmonicLine {
        int lower, upper; // indices into levels
        double wavenumberCm, weight; // relative integrated net absorption
        Eigen::Vector3d dipole; // signed transition vector in au
    };
    struct AnharmonicSpectrum {
        std::vector<AnharmonicLevel> levels;
        std::vector<AnharmonicLine> lines;
        Eigen::MatrixXi basis; // one product state per row
        Eigen::MatrixXd coefficients; // basis rows, returned eigenstates in increasing energy order
        int resonantPairs = 0, boundaryResonances = 0;
        double omittedPopulation = 0., maxMixingRatio = 0., maxBoundaryWeight = 0.;
        Spectral::CISAlgorithm algorithm = Spectral::CISAlgorithm::Dense;
        int products = 0, restarts = 0;
        // For a partial spectrum, the first excluded level supplies an upper
        // estimate of the missing Boltzmann weight in omittedPopulation.
        double firstExcludedCm = 0.; // above ground, zero for a complete solve
    };

    // Both use the cubic dipole. VPT2 uses the potential through fourth
    // order, VCI also includes any fifth and sixth degree terms.
    // Absolute line strengths use the harmonic IRKmPerMolFactor as well.
    AnharmonicSpectrum AnharmonicInfrared(const AnharmonicField&,
        const AnharmonicOptions& options = {}, double temperatureK = 0.,
        const std::atomic_bool* cancel = nullptr);

    // Convert signed VCI dipoles and thermal strengths to general-rotor
    // inputs. Supply geometry and permanent dipole together for centrifugal
    // intensity borrowing through the retained VCI levels.
    NormalModes VCIRotorBands(const NormalModes&, const AnharmonicField&, const AnharmonicSpectrum&,
        const Eigen::VectorXd& coordinatesBohr = {},
        const std::optional<Eigen::Vector3d>& permanentDipole = std::nullopt,
        const std::atomic_bool* cancel = nullptr);
}
