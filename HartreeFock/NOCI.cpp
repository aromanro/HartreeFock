#include "NOCI.h"
#include "HartreeFockAlgorithm.h"
#include "NOCIKernel.h"

#include <Eigen/Eigenvalues>
#include <algorithm>
#include <cmath>
#include <set>
#include <stdexcept>

namespace HartreeFock {
    namespace {
        using Eigen::Index;
        using Eigen::MatrixXd;
        using Eigen::VectorXd;

        void checkCancelled(const HartreeFockAlgorithm& hf)
        {
            if (hf.terminate) throw std::runtime_error("NOCI calculation cancelled");
        }

        // Fill only the independent pairs. The AO operators and packed
        // spatial integrals are shared by all configurations, including UHF.
        void assemble(const HartreeFockAlgorithm& hf, NOCIResult& result)
        {
            const auto& S = hf.GetOverlapMatrix().matrix;
            const auto& r = hf.GetMomentMatrix();
            TransitionDetail::validateOperators(S, r.matrix, r.matrixY, r.matrixZ);
            if (S.rows() != hf.numberOfOrbitals || hf.h.rows() != S.rows() || hf.h.cols() != S.rows() ||
                !hf.h.allFinite() || !hf.h.isApprox(hf.h.transpose(), 1.e-10))
                throw std::invalid_argument("Invalid NOCI core Hamiltonian");

            const auto& ground = result.configurations.front().occupied;
            result.spin = .5 * std::abs(ground.alpha.cols() - ground.beta.cols());
            const auto eri = hf.integralsRepository.GetSpatialIntegrals();
            // The HF total energy includes nuclear repulsion. The common
            // shift makes a small excitation gap easier to resolve.
            const double constant = hf.integralsRepository.getMolecule()->NuclearRepulsionEnergy()
                - result.spectrum.reference.energyHartree;
            const Index n = static_cast<Index>(result.configurations.size());
            result.overlap.resize(n, n);
            result.shiftedHamiltonian.resize(n, n);
            for (auto& op : result.electronicDipoles) op.resize(n, n);
            for (Index i = 0; i < n; ++i) {
                for (Index j = 0; j <= i; ++j) {
                    checkCancelled(hf);
                    const auto pair = NOCIDetail::ComputePair(result.configurations[i].occupied,
                        result.configurations[j].occupied, S, hf.h, r.matrix, r.matrixY, r.matrixZ,
                        eri, constant, &hf.terminate);
                    result.overlap(i, j) = result.overlap(j, i) = pair.overlap;
                    result.shiftedHamiltonian(i, j) = result.shiftedHamiltonian(j, i) = pair.hamiltonian;
                    const double xyz[] = { pair.dipole.X, pair.dipole.Y, pair.dipole.Z };
                    for (int k = 0; k < 3; ++k)
                        result.electronicDipoles[k](i, j) = result.electronicDipoles[k](j, i) = xyz[k];
                }
            }
        }

        MatrixXd symmetric(const MatrixXd& m)
        {
            return .5 * (m + m.transpose());
        }

        // Canonical orthogonalization removes null directions before the
        // generalized eigenproblem. Different CIS roots can relax to the same
        // state, especially spin-reversed partners after singlet projection.
        void solve(NOCIResult& result, bool mixGround, double tolerance)
        {
            const auto& S = result.overlap;
            const auto& H = result.shiftedHamiltonian;
            const Index n = S.rows(), offset = mixGround ? 0 : 1;
            if (S.diagonal().minCoeff() <= 1.e-10 || S.diagonal().maxCoeff() > 1. + 1.e-8)
                throw std::runtime_error("Invalid NOCI spin projection weight");
            MatrixXd basis = S.diagonal().array().rsqrt().matrix().asDiagonal();
            if (!mixGround) {
                // Keep the normalized projected ground state fixed. Work in
                // its orthogonal complement, including the off-diagonal H
                // terms from removal of the ground component.
                for (Index i = 1; i < n; ++i)
                    basis(0, i) = -basis(i, i) * S(0, i) / S(0, 0);
            }
            const auto active = basis.rightCols(n - offset);
            const MatrixXd metric = symmetric(active.transpose() * S * active);
            Eigen::SelfAdjointEigenSolver<MatrixXd> gram(metric);
            if (gram.info() != Eigen::Success || !gram.eigenvalues().allFinite())
                throw std::runtime_error("NOCI overlap decomposition failed");
            const auto& weights = gram.eigenvalues();
            result.overlapEigenvalues = weights;
            if (weights[0] < -1.e-8 * (std::max)(1., weights.maxCoeff()))
                throw std::runtime_error("NOCI projected overlap is not positive semidefinite");
            const double threshold = tolerance * (std::max)(1., weights.maxCoeff());
            const Index rank = (weights.array() > threshold).count();
            result.discarded = static_cast<int>(n - offset - rank);
            if (rank + offset < 2)
                throw std::runtime_error("No independent NOCI excitation remains. Try different CIS roots.");

            const MatrixXd X = active * gram.eigenvectors().rightCols(rank) *
                weights.tail(rank).array().rsqrt().matrix().asDiagonal();
            Eigen::SelfAdjointEigenSolver<MatrixXd> eigen(symmetric(X.transpose() * H * X));
            if (eigen.info() != Eigen::Success || !eigen.eigenvalues().allFinite())
                throw std::runtime_error("NOCI Hamiltonian diagonalization failed");
            auto& C = result.coefficients;
            C.resize(n, rank + offset);
            C.rightCols(rank).noalias() = X * eigen.eigenvectors();
            VectorXd energies(rank + offset);
            energies.tail(rank) = eigen.eigenvalues();
            if (!mixGround) {
                C.col(0) = basis.col(0);
                energies[0] = H(0, 0) / S(0, 0);
            }
            const MatrixXd check = C.transpose() * S * C;
            if (!check.allFinite() || !check.isIdentity(1.e-6))
                throw std::runtime_error("Ill-conditioned NOCI states. Reduce the number of similar targets.");
            result.groundShiftHartree = energies[0];
            result.energiesHartree = energies.array() + result.spectrum.reference.energyHartree;

            // Contract signed amplitudes before squaring. A constant nuclear
            // dipole multiplies S and vanishes between orthogonal states.
            MatrixXd moments(3, C.cols());
            for (int k = 0; k < 3; ++k) {
                const auto& d = result.electronicDipoles[k];
                // Remove a common origin term before the contraction.
                moments.row(k) = C.col(0).transpose() * (d - (d(0, 0) / S(0, 0)) * S) * C;
            }
            for (Index k = 1; k < C.cols(); ++k) {
                Spectral::ElectronicTransition line;
                line.energy = energies[k] - energies[0];
                if (!std::isfinite(line.energy) || line.energy < -relaxedGapToleranceHartree)
                    throw std::runtime_error("Invalid or negative NOCI gap. Check the reference and selected roots.");
                // Keep degenerate states in C and the energy table. Only
                // resolved transitions contribute to the spectrum.
                if (line.energy <= relaxedGapToleranceHartree) continue;
                line.upperState = static_cast<unsigned int>(k);
                line.transitionDipole = { moments(0, k), moments(1, k), moments(2, k) };
                if (!std::isfinite(line.getOscillatorStrength()))
                    throw std::runtime_error("Non-finite NOCI oscillator strength");
                result.spectrum.transitions.push_back(line);
            }
        }
    }

    NOCIResult CalculateNOCIFromTargets(const HartreeFockAlgorithm& hf,
        const std::vector<DeltaSCFOptions>& targets, bool mixGround, double overlapTolerance)
    {
        checkCancelled(hf);
        if (targets.empty())
            throw std::invalid_argument("NOCI requires at least one excited configuration.");
        if (!(overlapTolerance > 0. && overlapTolerance < 1.))
            throw std::invalid_argument("NOCI overlap tolerance must be between zero and one.");
        NOCIResult result;
        result.spectrum.reference = Spectral::ElectronicSpectrum::captureReference(hf);
        result.configurations = RelaxDeltaSCFTargets(hf, targets);
        for (const auto& state : result.configurations)
            if (state.cisRoot) {
                result.spectrum.cisAlgorithm = state.cisAlgorithm;
                break;
            }
        checkCancelled(hf);
        assemble(hf, result);
        checkCancelled(hf);
        solve(result, mixGround, overlapTolerance);
        checkCancelled(hf);
        return result;
    }

    NOCIResult CalculateNOCI(const HartreeFockAlgorithm& hf, const NOCIOptions& options)
    {
        std::set<int> seen;
        std::vector<DeltaSCFOptions> targets;
        for (const int root : options.cisRoots) {
            if (root <= 0 || !seen.insert(root).second)
                throw std::invalid_argument("Specify distinct positive CIS or UCIS root numbers for NOCI.");
            DeltaSCFOptions target;
            target.cisGuided = true;
            target.cisRoot = root;
            target.cisAlgorithm = options.cisAlgorithm;
            target.autoSpin = options.autoSpin;
            target.alpha = options.alpha;
            target.tracking = options.tracking;
            targets.push_back(target);
        }
        return CalculateNOCIFromTargets(hf, targets, options.mixGround, options.overlapTolerance);
    }
}
