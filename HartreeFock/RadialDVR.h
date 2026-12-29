#pragma once

#include "CISolver.h"
#include "Vibrations.h"
#include <atomic>

namespace HartreeFock::DVR {
    struct ResolutionError : std::runtime_error {
        using std::runtime_error::runtime_error;
    };

    constexpr bool canRetryDense(Eigen::Index interior, Spectral::CISAlgorithm requested)
    {
        return requested==Spectral::CISAlgorithm::Automatic && interior<=maxDenseRadialPoints;
    }

    // Keep recovery outside the loop over J. A failed band must discard
    // all partial terms, populations and diagnostics before retrying.
    template<class Calculation>
    auto withRecovery(Eigen::Index interior, Spectral::CISAlgorithm requested,
        const std::atomic_bool* cancel, Calculation&& calculate)
    {
        try {
            return calculate(requested);
        } catch (const CI::DavidsonConvergenceError&) {
            if (cancel && *cancel) throw std::runtime_error("Radial DVR calculation cancelled.");
            if (!canRetryDense(interior,requested)) throw;
            return calculate(Spectral::CISAlgorithm::Dense);
        }
    }

    // Both the extra vibrational levels and the last population shell
    // are optional. A stalled probe can still recover the complete band.
    // Missing box coverage or workspace can only give partial diagnostics.
    template<class Probe>
    bool tryProbe(Eigen::Index interior, Spectral::CISAlgorithm requested,
        const std::atomic_bool* cancel, Probe&& probe)
    {
        try {
            probe();
            return true;
        } catch (const CI::DavidsonConvergenceError&) {
            if (canRetryDense(interior,requested)) throw;
        } catch (const ResolutionError&) {
        } catch (const std::length_error&) {
        }
        if (cancel && *cancel) throw std::runtime_error("Radial DVR calculation cancelled.");
        return false;
    }

    // For a reflection-symmetric potential, keep a partner across the
    // requested cutoff so both solvers can identify tunnelling doublets.
    bool symmetric(const Eigen::VectorXd& potential);
    void resolveParity(CI::Eigenstates& states, double maxKinetic);

    // Both vectors are on the interior grid, in position and sine order
    // respectively. Return high-frequency weights for the resolution test.
    CI::Eigenstates davidson(const Eigen::VectorXd& potential, const Eigen::VectorXd& kinetic,
        double step, double mass, int roots, Eigen::VectorXd& tail, const std::atomic_bool* cancel,
        const Eigen::MatrixXd& guesses);
}
