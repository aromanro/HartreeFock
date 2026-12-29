#pragma once

#include "EnergySurface.h"
#include "Vibrations.h"

namespace HartreeFock {
    struct RelaxationSpectrum {
        RelaxationEnergies gaps{};
        NormalModes groundModes, excitedModes;
        DisplacementModel displacement;
        std::optional<DuschinskyTransform> transform;
        std::optional<FranckCondonTable> factors; // emission column, v'=0
        Eigen::VectorXd absorptionFactors; // v=0 row in the same occupation order
        std::vector<Spectral::WeightedLine> lines;
        std::vector<Spectral::WeightedLine> absorptionLines; // oscillator strengths from v = 0
        double absorptionProbability = 0., emissionProbability = 0.; // before photon-energy filtering
    };

    struct RelaxationResult : RelaxationSpectrum {
        OptimizationResult ground, excited;
        SurfacePoint excitedAtGround;
        double groundAtExcitedHartree = 0.;
        Eigen::MatrixXd groundHessian, excitedHessian; // Cartesian, hartree/bohr^2
        Eigen::VectorXd verticalGradient; // excited gradient at lower minimum, hartree/bohr
        int maxQuanta = 12;
        bool radiantPower = false, mixModes = false;
    };

    // A CIS surface uses RHF for the lower state. CI uses the lowest root in
    // the same sector, active space and orbital optimization as the upper state.
    // An optional anchor fixes the excited-state character before ground relaxation.
    RelaxationResult CalculateRelaxation(const SurfaceSpec& excited,
        const OptimizationOptions& options = {}, const std::atomic_bool* cancel = nullptr,
        const Eigen::VectorXd& massesU = {}, const SurfacePoint* initialAnchor = nullptr,
        int maxQuanta = 12, bool radiantPower = false, bool mixModes = false);

    // Reuse both potential surfaces and the original line model. No electronic
    // evaluations or geometry optimizations are performed.
    RelaxationSpectrum ReweightRelaxation(const SurfaceSpec& excited,
        const RelaxationResult& retained, const Eigen::VectorXd& massesU,
        const std::atomic_bool* cancel = nullptr);
    // Empty masses reuse both saved mode sets. A new cutoff requires only
    // line generation, even when both Hessians were obtained numerically.
    RelaxationSpectrum ReweightRelaxation(const SurfaceSpec& excited,
        const RelaxationResult& retained, const Eigen::VectorXd& massesU,
        const std::atomic_bool* cancel, std::optional<int> maxQuanta);
}
