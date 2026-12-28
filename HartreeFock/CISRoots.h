#pragma once

#include <Eigen/Eigenvalues>
#include <algorithm>
#include <stdexcept>

namespace HartreeFock {
    // Both spectrum generation and orbital initialization must use the same
    // eigenvectors, stability checks and ordering, including dark states.
    inline Eigen::Index FirstPositiveUnrestrictedRoot(const Eigen::VectorXd& energies, double zeroTol)
    {
        if (!energies.allFinite())
            throw std::runtime_error("Non-finite transition data");
        if (energies.size() && energies.minCoeff() < -zeroTol)
            throw std::runtime_error("Negative excitation energy. Check the UHF reference.");
        Eigen::Index first = 0;
        while (first < energies.size() && energies[first] <= zeroTol)
            ++first;
        return first;
    }

    struct CISRoots {
        enum class Channel { Singlet, Unrestricted };
        const Channel channel;
        Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver;
        Eigen::Index first = 0;

        CISRoots(const Eigen::MatrixXd& matrix, Channel kind) : channel(kind)
        {
            const bool restricted = channel == Channel::Singlet;
            if (!matrix.rows() || matrix.rows() != matrix.cols() || !matrix.allFinite() ||
                !matrix.isApprox(matrix.transpose()))
                throw std::runtime_error(restricted ? "Invalid singlet CIS matrix" : "Invalid UCIS matrix");

            solver.compute(matrix, Eigen::ComputeEigenvectors);
            const auto& energies = solver.eigenvalues();
            if (solver.info() != Eigen::Success || !energies.allFinite() || !solver.eigenvectors().allFinite())
                throw std::runtime_error(restricted ? "Singlet CIS diagonalization failed" : "UCIS diagonalization failed");

            if (restricted) {
                if (energies.minCoeff() <= 0.)
                    throw std::runtime_error("Nonpositive CIS excitation energy");
            } else {
                const double zeroTol = 1e-12 * (std::max)(1., energies.cwiseAbs().maxCoeff());
                first = FirstPositiveUnrestrictedRoot(energies, zeroTol);
            }
        }
    };
}
