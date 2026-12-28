#pragma once

#include "ElectronicSpectrum.h"
#include "OccupationTracking.h"

#include <optional>

namespace HartreeFock {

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
    };

    struct DeltaSCFResult {
        // One spin-conserving determinant transition at the parent geometry.
        Spectral::ElectronicSpectrum spectrum;
        // Zero-based parent MOs. For guided runs these are the largest
        // components of the two orbitals, which may be linear combinations.
        int hole = -1, particle = -1;
        double spinSquared = 0.;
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
    };

    // The parent must remain converged and unchanged throughout the run.
    // Its terminate flag also cancels the promoted and companion calculations.
    DeltaSCFResult CalculateDeltaSCF(const HartreeFockAlgorithm& hf,
        const DeltaSCFOptions& options = {});

}
