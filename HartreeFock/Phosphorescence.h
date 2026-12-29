#pragma once

#include "EnergySurface.h"
#include "Relativity.h"
#include "Vibrations.h"

namespace HartreeFock {
    // Both optimizations use spin-free surfaces. The interaction and transition
    // dipoles are evaluated only at the validated triplet minimum.
    struct PhosphorescenceResult {
        OptimizationResult triplet;
        std::optional<OptimizationResult> singlet;
        Eigen::MatrixXd tripletHessian, singletHessian;
        Systems::Molecule tripletGeometry, singletGeometry;
        Eigen::VectorXd massesU;
        SpinOrbitResult soc;
        int tripletParent = -1, singletParent = -1;
        double tripletOverlap = 0., singletOverlap = 0.;
        double spinFreeVertical = 0.;
    };

    // Use CASCI or FCI in the M_S = 0 sector and numerical derivatives.
    // parents counts spin-free roots including S0. Zero selects all parents.
    PhosphorescenceResult CalculatePhosphorescence(const SurfaceSpec&, const OptimizationOptions&,
        int parents, const SpinOrbitOptions&, bool vibronic, const Eigen::VectorXd& massesU = {},
        const std::atomic_bool* cancel = nullptr);

    struct PhosphorescenceSpectrum {
        std::vector<Spectral::WeightedLine> lines;
        std::vector<double> populations; // normalized, in mixed level order
        std::string report;
        double retainedProbability = 1., total = 0.;
    };

    // Only the mapped T1 -> S0 channel is included. Default population is a
    // uniform mixture of the three T1-like sublevels. Explicit weights refer
    // to the full SOC spectrum and are normalized over all sublevels.
    PhosphorescenceSpectrum PhosphorescenceLines(const PhosphorescenceResult&, int maxQuanta,
        bool power, const std::vector<double>& populations = {}, const Eigen::VectorXd& massesU = {},
        const std::atomic_bool* cancel = nullptr);
}
