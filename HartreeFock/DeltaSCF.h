#pragma once

#include "ElectronicSpectrum.h"
#include "OccupationTracking.h"
#include "SpinProjectedTransition.h"

#include <optional>
#include <vector>

namespace HartreeFock {

    // Both endpoints are relaxed independently to 1e-11 Eh. Use the same
    // resolution as CI lines for determinant gaps and projected NOCI gaps.
    inline constexpr double relaxedGapToleranceHartree = 1.e-10;

    struct DeltaSCFOptions {
        // Count occupied levels down from the selected spin's HOMO and
        // unoccupied levels up from its LUMO. Zero means the frontier pair.
        int holeOffset = 0;
        int particleOffset = 0;
        bool alpha = true;
        OccupationTracking tracking = OccupationTracking::IMOM;
        bool estimateSinglet = false;

        // Use the leading natural transition orbital pair of a positive
        // CIS/UCIS root (one-based, including dark states) instead of offsets.
        // Auto selects the strongest spin block, with alpha preferred on ties.
        bool cisGuided = false;
        int cisRoot = 1;
        bool autoSpin = true;

        // Project both states onto S = |M_S| for intensities only.
        bool spinAdaptDipole = false;
        Spectral::CISAlgorithm cisAlgorithm = Spectral::CISAlgorithm::Automatic;
    };

    struct DeltaSCFResult {
        // One spin-conserving transition at the relaxed determinant gap.
        Spectral::ElectronicSpectrum spectrum;
        // Zero-based parent MOs. For guided runs these are the largest
        // components of the two orbitals, which may be linear combinations.
        int hole = -1, particle = -1;
        double spinSquared = 0.; // primary relaxed determinant
        double overlap = 0.; // signed determinant overlap with the ground state
        double holeWeight = 0., particleWeight = 0.;
        Spectral::SpectrumReference excitedReference;

        // Only available for the optional matched RHF singlet estimate.
        // All three energies in the spectrum and below are excitation energies.
        std::optional<double> tripletEnergyHartree;
        std::optional<double> tripletSpinSquared;
        std::optional<double> singletEnergyHartree;

        bool alpha = true; // spin actually promoted
        double cisPairWeight = 0.; // fraction of the root represented by the pair
        double cisEnergyHartree = 0.; // unrelaxed CIS/UCIS gap, zero for manual

        std::optional<SpinProjectionInfo> spinProjection;
        Vector3D<double> determinantDipole; // original moment, also when spin projection is enabled
    };

    // One independently relaxed configuration in the common parent AO basis.
    // energyHartree is the determinant's total HF energy, before spin projection.
    struct RelaxedDeterminant {
        OccupiedDeterminant occupied;
        double energyHartree = 0.;
        double spinSquared = 0.;
        int cisRoot = 0; // zero for the ground state and manual promotions
        bool alpha = true;
        int hole = -1, particle = -1;
        double cisPairWeight = 0., cisEnergyHartree = 0.;
        Spectral::CISAlgorithm cisAlgorithm = Spectral::CISAlgorithm::Automatic;
    };

    // Returns the ground determinant followed by the requested targets in order.
    // Degenerate targets can be independent configurations after projection.
    // Only the initialization and tracking settings apply. A configuration
    // expansion needs one representative per target, without spin companions.
    std::vector<RelaxedDeterminant> RelaxDeltaSCFTargets(const HartreeFockAlgorithm& hf,
        const std::vector<DeltaSCFOptions>& targets);

    // The parent must remain converged and unchanged throughout the run.
    // Its terminate flag also cancels the promoted and companion calculations.
    DeltaSCFResult CalculateDeltaSCF(const HartreeFockAlgorithm& hf,
        const DeltaSCFOptions& options = {});

}
