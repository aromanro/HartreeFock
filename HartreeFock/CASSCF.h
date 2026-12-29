#pragma once

#include "CI.h"
#include <functional>
#include <utility>

namespace HartreeFock {

    struct CASSCFOptions {
        // Relative weights of successive roots in energy order after spin
        // filtering. Weights are normalized and any extra output roots have
        // zero weight. Use equal weights for a degenerate multiplet.
        std::vector<double> weights{1.};
        Eigen::MatrixXd initialOrbitals; // optional complete common AO coefficient matrix
        double gradientTolerance = 1.e-6; // Euclidean norm in Hartree/radian
        double energyTolerance = 1.e-9;
        double initialStep = .05;         // maximum norm of the packed rotation
        // Guard each weighted subspace by its smallest principal overlap.
        // Zero disables both overlap tracking and the two spare trial roots.
        double minimumOverlap = .5;
        int maxIterations = 1500;
        int maxBacktracks = 16;
    };

    struct OrbitalGradient {
        // For each (t,p), a positive angle rotates column p toward column t.
        std::vector<std::pair<int, int>> planes;
        Eigen::VectorXd values;
    };

    // Undressed one- and two-electron integrals in the same full MO basis as
    // the given CI states. The integral callback returns ordinary (pq|rs).
    OrbitalGradient CASSCFGradient(const CIResult& states, const Eigen::MatrixXd& hMO,
        const std::function<double(int,int,int,int)>& eri,
        const std::vector<double>& weights = {1.}, const std::atomic_bool* cancel = nullptr);

    // Optimize shared orbitals while retaining the parent's HF data. The result
    // contains individual state energies as well as the weighted objective.
    CIResult CalculateCASSCF(const HartreeFockAlgorithm& hf,
        const CIRequest& request, const CASSCFOptions& options = {});
}
