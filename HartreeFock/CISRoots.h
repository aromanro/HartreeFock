#pragma once

#include "CISolver.h"
#include "ElectronicSolverPolicy.h"
#include "ElectronicSpectrum.h"
#include <Eigen/Eigenvalues>
#include <algorithm>
#include <stdexcept>

namespace HartreeFock {
    // Keep positive-root numbering consistent with orbital initialization.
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
        // Triplet keeps signed stability eigenvalues. SOC independently
        // requires a positive gap for each retained parent.
        enum class Channel { Singlet, Unrestricted, Triplet };
        const Channel channel;
        Eigen::Index first = 0;
        Spectral::CISAlgorithm algorithm = Spectral::CISAlgorithm::Dense;

        CISRoots(const Eigen::MatrixXd& matrix, Channel kind);
        static bool useDense(int size, int roots, Spectral::CISAlgorithm algorithm, bool cutoffOnly = false,
                             Channel kind = Channel::Singlet) {
            const auto block = kind == Channel::Triplet ? ElectronicBlock::Triplet :
                kind == Channel::Unrestricted ? ElectronicBlock::UCIS : ElectronicBlock::Singlet;
            return algorithm == Spectral::CISAlgorithm::Dense || (roots == size && !cutoffOnly) ||
                (algorithm == Spectral::CISAlgorithm::Automatic && !automaticDavidson(block, size, roots));
        }
        CISRoots(Channel kind, Spectral::ExcitationLimits limits, Eigen::Index size,
            const std::function<Eigen::MatrixXd()>& dense,
            const std::function<Eigen::VectorXd()>& diagonal,
            const std::function<Eigen::VectorXd(const Eigen::VectorXd&)>& apply);

        const Eigen::VectorXd& eigenvalues() const {
            return algorithm == Spectral::CISAlgorithm::Dense ? solver.eigenvalues() : selected.energies;
        }
        const Eigen::MatrixXd& eigenvectors() const {
            return algorithm == Spectral::CISAlgorithm::Dense ? solver.eigenvectors() : selected.vectors;
        }
        // Keep an inclusive eV boundary when independent eigensolvers round
        // the same root in opposite directions. Do not shift the line itself.
        double cutoff(Spectral::ExcitationLimits limits) const {
            if (!limits.cutoffEV || algorithm != Spectral::CISAlgorithm::Davidson) return limits.cutoffEV;
            return limits.cutoffEV + 1.e-12 * (std::max)(1., limits.cutoffEV);
        }
    private:
        Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver;
        CI::Eigenstates selected;
        void diagonalize(const Eigen::MatrixXd& matrix);
    };

    // Derive the diagonal and sigma = A*x directly from the same spatial or
    // spin-resolved matrix elements as dense CIS. Only the dense path stores A.
    template<class Element>
    struct CISOperator {
        Eigen::Index size;
        const std::atomic_bool& cancel;
        Element element;

        void check() const {
            if (cancel) throw std::runtime_error("CIS calculation cancelled");
        }

        Eigen::MatrixXd matrix() const {
            check();
            Eigen::MatrixXd a(size, size);
            for (Eigen::Index i = 0; i < size; ++i) {
                check();
                for (Eigen::Index j = i; j < size; ++j)
                    a(i,j) = a(j,i) = element(i,j);
            }
            check(); // Cancellation in the last row must precede diagonalization.
            return a;
        }

        CISRoots solve(CISRoots::Channel kind, Spectral::ExcitationLimits limits) const {
            Eigen::VectorXd diag;
            auto diagonal = [&]() -> const Eigen::VectorXd& {
                diag.resize(size);
                for (Eigen::Index i = 0; i < size; ++i) {
                    check();
                    diag[i] = element(i,i);
                }
                return diag;
            };
            auto apply = [&](const Eigen::VectorXd& x) {
                Eigen::VectorXd y = diag.cwiseProduct(x);
                for (Eigen::Index i = 0; i < size; ++i) {
                    check();
                    for (Eigen::Index j = i+1; j < size; ++j) {
                        const double h = element(i,j);
                        y[i] += h*x[j];
                        y[j] += h*x[i];
                    }
                }
                return y;
            };
            CISRoots roots(kind, limits, size, [&] { return matrix(); }, diagonal, apply);
            check();
            return roots;
        }
    };
}
