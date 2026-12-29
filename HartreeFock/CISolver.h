#pragma once

#include "HartreeFockEigenABI.h"
#include <cstddef>
#include <functional>
#include <stdexcept>

namespace HartreeFock::CI {

    // Only nonconvergence permits a bounded retry with a different solver.
    // Cancellation, instability and failed physical checks must propagate.
    struct DavidsonConvergenceError : std::runtime_error {
        using std::runtime_error::runtime_error;
    };

    struct Eigenstates {
        Eigen::VectorXd energies;
        Eigen::MatrixXd vectors; // orthonormal columns, ascending energies
        int products = 0, restarts = 0;
    };

    // Conservative estimate for the solver alone, excluding the operator,
    // diagonal, and user-supplied guesses. Zero selects the default subspace.
    std::size_t davidsonWorkspace(Eigen::Index n, int roots, int maxSubspace = 0);

    // Return the lowest roots of a real symmetric operator. The caller checks
    // cancellation in apply and requests more roots for spin/cluster coverage.
    // A positive energyTolerance also requires stable successive Ritz values.
    // An optional fixed approximate inverse filters seeds and preconditions
    // residuals in place for operators with a poor diagonal approximation.
    Eigenstates davidson(const std::function<Eigen::VectorXd(const Eigen::VectorXd&)>& apply,
        const Eigen::VectorXd& diagonal, int roots, double tolerance, std::size_t workspaceBytes,
        int maxSubspace = 0, int maxIterations = 200, const Eigen::MatrixXd& guesses = {},
        double energyTolerance = 0., const std::function<void(Eigen::VectorXd&)>& inverse = {});
}
