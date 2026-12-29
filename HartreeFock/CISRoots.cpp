#include "CISRoots.h"
#include "CI.h"
#include <limits>

namespace HartreeFock {
    using Eigen::Index;
    using Eigen::MatrixXd;
    using Eigen::VectorXd;
    using Spectral::CISAlgorithm;

    CISRoots::CISRoots(const MatrixXd& matrix, Channel kind) : channel(kind)
    {
        diagonalize(matrix);
    }

    void CISRoots::diagonalize(const MatrixXd& matrix)
    {
        const bool restricted = channel != Channel::Unrestricted;
        if (!matrix.rows() || matrix.rows() != matrix.cols() || !matrix.allFinite() ||
            !matrix.isApprox(matrix.transpose()))
            throw std::runtime_error(restricted ? "Invalid restricted CIS matrix" : "Invalid UCIS matrix");

        solver.compute(matrix, Eigen::ComputeEigenvectors);
        const auto& energies = solver.eigenvalues();
        if (solver.info() != Eigen::Success || !energies.allFinite() || !solver.eigenvectors().allFinite())
            throw std::runtime_error(restricted ? "Restricted CIS diagonalization failed" : "UCIS diagonalization failed");

        if (channel == Channel::Singlet) {
            if (energies.minCoeff() <= 0.)
                throw std::runtime_error("Nonpositive CIS excitation energy");
        } else if (channel == Channel::Unrestricted) {
            first = FirstPositiveUnrestrictedRoot(energies, 1.e-12 * (std::max)(1., energies.cwiseAbs().maxCoeff()));
        }
        algorithm = CISAlgorithm::Dense;
    }

    CISRoots::CISRoots(Channel kind, Spectral::ExcitationLimits limits, Index n,
        const std::function<MatrixXd()>& dense, const std::function<VectorXd()>& diagonal,
        const std::function<VectorXd(const VectorXd&)>& apply) : channel(kind)
    {
        limits.validate();
        if (n <= 0 || n > (std::numeric_limits<int>::max)())
            throw std::length_error("Invalid CIS dimension");
        const int size = static_cast<int>(n);
        const int target = limits.maxStates ? (std::min)(limits.maxStates, size) : size;
        int k = limits.cutoffEV ? (std::min)(target, 8) : target;
        auto denseWindow = [&] { return useDense(size, k, limits.cisAlgorithm, limits.cutoffEV != 0., kind); };
        if (denseWindow()) {
            diagonalize(dense());
            return;
        }

        // Reject an impossible search before building even the diagonal.
        // Match the smallest subspace supported by CI::davidson.
        const auto budget = CIWorkspaceLimit({});
        if (CI::davidsonWorkspace(n, k, k + (std::min)(k, size-k)) > budget)
            throw std::length_error("Davidson workspace exceeded. Request fewer roots or reduce the basis.");
        const auto diag = diagonal();
        if (diag.size() != n || !diag.allFinite())
            throw std::runtime_error("Invalid CIS diagonal");
        constexpr double tolerance = 1.e-11, energyTolerance = 1.e-10; // hartree
        algorithm = CISAlgorithm::Davidson;
        // Keep both the low-root search and the UCIS scale check inside
        // the retry boundary. Release all Ritz vectors before a dense solve.
        auto search = [&]() {
            auto remainingBudget = [&] {
                const auto retained = static_cast<std::size_t>(selected.vectors.size()) * sizeof(double);
                return budget - (std::min)(retained, budget);
            };
            double zeroTol = 0.;
            for (;;) {
                // Reuse the last Ritz vectors when the energy window or excluded
                // UCIS zero modes require a larger prefix of the eigenspectrum.
                selected = CI::davidson(apply, diag, k, tolerance, remainingBudget(),
                    0, 200, selected.vectors, energyTolerance);
                const auto& energies = selected.energies;
                if (kind == Channel::Singlet) {
                    if (energies[0] <= 0.) throw std::runtime_error("Nonpositive CIS excitation energy");
                } else if (kind == Channel::Unrestricted) {
                    // Match the dense zero-mode threshold. For a stable reference
                    // the trace bounds the largest eigenvalue. Only a near-zero
                    // first root needs the other end of the spectrum explicitly.
                    if (k == size)
                        zeroTol = 1.e-12 * (std::max)(1., energies.cwiseAbs().maxCoeff());
                    else if (!zeroTol && energies[0] <= 1.e-12 * (std::max)(1., diag.sum())) {
                        const auto top = CI::davidson([&](const VectorXd& x) -> VectorXd { return -apply(x); },
                            -diag, 1, tolerance, remainingBudget());
                        zeroTol = 1.e-12 * (std::max)({1., -top.energies[0], std::abs(energies[0])});
                    }
                    first = FirstPositiveUnrestrictedRoot(energies, zeroTol);
                }
                if (k == size || k - first >= target ||
                    (limits.cutoffEV && energies[k-1] * Hartree > cutoff(limits)))
                    return true;
                const int remaining = (std::min)(size - k, target - int(k - first));
                k += (std::min)(k, remaining);
                if (limits.cisAlgorithm == CISAlgorithm::Automatic && denseWindow()) return false;
            }
        };
        try {
            if (search()) return;
        } catch (const CI::DavidsonConvergenceError&) {
            if (limits.cisAlgorithm != CISAlgorithm::Automatic || size >= denseCISLimit) throw;
        }
        selected = {};
        diagonalize(dense());
    }
}
