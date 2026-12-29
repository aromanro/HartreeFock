#pragma once

#include "CI.h"
#include "PostHF.h"
#include <array>
#include <complex>
#include <map>
#include <string>

namespace Systems { class Molecule; }

namespace HartreeFock {
    class RestrictedHartreeFock;

    // CODATA 2022. All operators, energies and moments here use atomic units.
    inline constexpr double fineStructureConstant = 7.2973525643e-3;
    enum class SpinOrbitCharge { Nuclear, Effective };

    struct SpinOrbitOptions {
        SpinOrbitCharge charge = SpinOrbitCharge::Nuclear;
        std::map<unsigned int, double> effectiveZ; // keyed by the atomic number
        std::string source;                       // required with effective charges
        std::size_t workspaceBytes = 0;           // zero selects the finite CI default
        double clusterHartree = 1.e-8;            // complete the parent root window
        double degeneracyHartree = 1.e-11;        // equal populations, no zero-energy lines
        int cisRootsPerSpin = 0;                  // zero retains all singlets and triplets
        Spectral::CISAlgorithm cisAlgorithm = Spectral::CISAlgorithm::Automatic;
    };

    struct SpinOrbitIntegrals {
        std::array<Eigen::MatrixXd,3> K; // L = -i K. No alpha or spin factors here.
        std::vector<double> charges;    // in geometry order
        std::string source;
        double skewResidual = 0.;
    };
    SpinOrbitIntegrals CalculateSpinOrbitIntegrals(const Systems::Molecule&,
        const SpinOrbitOptions& = {}, const std::atomic_bool* cancel = nullptr);

    struct SpinComponent {
        int parent, twiceSpin, twiceProjection;
        double totalHartree;
    };

    // Common orthonormal states, with one entry per magnetic component.
    struct SpinFreeManifold {
        std::vector<SpinComponent> components;
        Eigen::MatrixXcd spinOrbit; // full SOC, excluding spin-free totals
        std::array<Eigen::MatrixXcd,3> dipoles; // including permanent terms
    };

    struct SpinOrbitLine {
        int lowerState, upperState;
        double energy; // positive photon energy
        std::array<std::complex<double>,3> transitionDipole;
        double getDipoleStrength() const;
        double getOscillatorStrength() const;
        double getEinsteinA() const;
    };

    struct SpinOrbitResult {
        SpinFreeManifold parents;
        Spectral::SpectrumReference reference;
        std::vector<double> charges;
        std::string chargeSource;
        Eigen::VectorXd totalHartree;
        Eigen::MatrixXcd mixing;       // columns in rising mixed energy order
        Eigen::MatrixXd parentWeights; // sums over projections of each parent
        std::array<Eigen::MatrixXcd,3> dipoles;
        std::vector<SpinOrbitLine> lines; // all positive gaps, including dark lines
        std::vector<double> populations; // one per resolved mixed sublevel
        double hermiticityResidual = 0., eigenpairResidual = 0.;
        std::size_t workspaceEstimate = 0;
        // Keep the small gaps at eigensolver precision before restoring the
        // common electronic energy. Synthetic results may omit this vector.
        Eigen::VectorXd excitationHartree;
        double degeneracyHartree = 0.;
        // The two CIS parent windows may expand by different amounts.
        // Automatic indicates a non-CIS parent manifold.
        Spectral::CISAlgorithm singletAlgorithm = Spectral::CISAlgorithm::Automatic;
        Spectral::CISAlgorithm tripletAlgorithm = Spectral::CISAlgorithm::Automatic;
        double excitationEnergy(int index) const;
        void setBoltzmannPopulations(double temperatureK);
        double getAbsorptionWeight(const SpinOrbitLine&) const;
        double getPhotonRate(const SpinOrbitLine&) const;
        double getEmittedPowerHartreePerSecond(const SpinOrbitLine&) const;
    };

    SpinOrbitResult InteractSpinStates(SpinFreeManifold, const SpinOrbitOptions& = {},
        const std::atomic_bool* cancel = nullptr);
    // For an already selected, complete manifold of raw common-orbital CI roots.
    SpinOrbitResult CalculateSpinOrbit(const HartreeFockAlgorithm&, const CIResult&,
        const SpinOrbitOptions& = {});
    // Request all spins and extend the given parent count across degeneracies.
    // Count includes the ground state. Zero requests the entire space.
    SpinOrbitResult CalculateSpinOrbit(HartreeFockAlgorithm&, PostHFMethod, const CISettings&,
        int count, const SpinOrbitOptions& = {});
    SpinOrbitResult CalculateCISSpinOrbit(const RestrictedHartreeFock&,
        const SpinOrbitOptions& = {});

    struct ScalarCorrection {
        double parentHartree, massVelocity, darwin;
        double correction() const { return massVelocity + darwin; }
        double totalHartree() const { return parentHartree + correction(); }
    };
    ScalarCorrection CalculateScalarCorrection(const HartreeFockAlgorithm&);
    // A degenerate block is diagonalized together. Within the block, root
    // specifies the energy-ordered branch after adding the scalar operator.
    ScalarCorrection CalculateScalarCorrection(const HartreeFockAlgorithm&, const CIResult&, int root);
}
