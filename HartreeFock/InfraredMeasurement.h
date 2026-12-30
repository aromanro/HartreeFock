#pragma once

#include "SurfaceJobs.h"
#include <atomic>
#include <vector>

namespace HartreeFock {
    // Include thermal and isotopic populations in the integrated strengths.
    struct InfraredLine {
        double wavenumberCm, strengthKmPerMol, massU;
        // Negative width selects the common value. The transfer is signed,
        // equal to -W(i,i-1)=-W(i-1,i) in symmetrized line space.
        double selfHwhmCmPerAtm=-1., transferFromPrevious=0.;
    };

    struct InfraredPole {
        double centerCm, massU, hwhmCm, absorption, dispersion;
    };

    struct InfraredMeasurement {
        double temperatureK = 296.; // translational temperature for Doppler widths
        double pressureAtm = 0.;
        double lorentzHwhmCmPerAtm = 0.; // common effective coefficient at this T
        double columnMolPerCm2 = 0.; // zero requests the optically thin density
        double instrumentFwhmCm = 0.; // Gaussian instrument response
        double gridStepCm = 0.; // optional upper bound on the integration mesh
        double triangularResolutionCm = 0.; // alternative to Gaussian, first zero of sinc²
        int jobs = 1; // 0 selects a worker count automatically
        PropertyProgress progress;
    };

    // Diagonalize connected relaxation blocks. Residues can be complex
    // although each physical input strength is real and nonnegative.
    std::vector<InfraredPole> InfraredPoles(const std::vector<InfraredLine>&,
        const InfraredMeasurement&,const std::atomic_bool* cancel=nullptr);

    // A unit-area Voigt per independent line or the full mixed response.
    // Zero column returns the broadened intensity
    // density in (km/mol)/(cm^-1). A positive column returns -log10(T), with
    // the instrument acting on transmitted intensity for a flat incident beam.
    // Input samples may be irregular or in descending order.
    std::vector<double> SampleInfrared(const std::vector<InfraredLine>& lines,
        const std::vector<double>& wavenumbersCm, const InfraredMeasurement& options = {},
        const std::atomic_bool* cancel = nullptr);
}
