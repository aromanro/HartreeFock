#include "CISInitialGuess.h"
#include "CISAmplitudeMap.h"
#include "CISRoots.h"

#include <Eigen/SVD>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace HartreeFock {
    namespace {
        using Eigen::MatrixXd;
        using Eigen::VectorXd;

        void checkRoot(int root, Eigen::Index count)
        {
            if (count == 0)
                throw std::invalid_argument("No positive CIS roots are available for this reference and basis.");
            if (root < 1 || root > count)
                throw std::invalid_argument("CIS root " + std::to_string(root) +
                    " is out of range. Root numbers start at 1 and cannot exceed " + std::to_string(count) + ".");
        }

        // The packed spin-orbital ordering can interleave spins and need
        // not correspond to contiguous occupied or virtual MO numbers.
        CISInitialGuess leadingPair(const SpinOrbitalSpace& space, const MatrixXd& amplitudes, Spin spin)
        {
            std::vector<int> rows, cols;
            for (int i = 0; i < space.numberOfOccupied(); ++i)
                if (space.occupied(i).spin == spin) rows.push_back(i);
            for (int a = 0; a < space.numberOfVirtual(); ++a)
                if (space.virtualOrbital(a).spin == spin) cols.push_back(a);
            if (rows.empty() || cols.empty()) return {};

            const MatrixXd block = amplitudes(rows, cols);
            if (block.isZero(0.)) return {};
            Eigen::JacobiSVD<MatrixXd, Eigen::ComputeThinU | Eigen::ComputeThinV> svd(block);
            if (svd.info() != Eigen::Success || !svd.singularValues().allFinite())
                throw std::runtime_error("CIS natural transition orbital decomposition failed.");

            CISInitialGuess pair;
            pair.spin = spin;
            // Keep each UCIS block's original norm when comparing spins.
            const double s = svd.singularValues()[0];
            pair.weight = s * s;
            const auto n = static_cast<Eigen::Index>(rows.size() + cols.size());
            pair.hole = VectorXd::Zero(n);
            pair.particle = VectorXd::Zero(n);
            for (Eigen::Index i = 0; i < block.rows(); ++i)
                pair.hole[space.occupied(rows[i]).mo] = svd.matrixU()(i, 0);
            for (Eigen::Index a = 0; a < block.cols(); ++a)
                pair.particle[space.virtualOrbital(cols[a]).mo] = svd.matrixV()(a, 0);
            return pair;
        }

        // A degenerate atomic P manifold can come out of diagonalization in
        // any orientation. Choose x, y, z in root order so the initial
        // determinant respects the Cartesian reflections used during DIIS.
        VectorXd seedAmplitudes(const CISRoots& roots, Eigen::Index k, const MatrixXd& positions)
        {
            const auto& vectors = roots.solver.eigenvectors();
            if (!positions.size()) return vectors.col(k);

            const auto& energies = roots.solver.eigenvalues();
            constexpr double tolerance = 1.e-7; // Hartree
            Eigen::Index first = k, last = k;
            while (first > roots.first && energies[first] - energies[first - 1] <= tolerance) --first;
            while (last + 1 < energies.size() && energies[last + 1] - energies[last] <= tolerance) ++last;
            if (last - first != 2 || energies[last] - energies[first] > tolerance)
                return vectors.col(k);

            // Only align bright, isotropic triplets of spatial components.
            // For transition dipoles D = U S V^T, U V^T gives orthogonal
            // mixing coefficients even with small numerical splittings.
            const auto subspace = vectors.middleCols(first, 3);
            const MatrixXd dipoles = subspace.transpose() * positions;
            Eigen::JacobiSVD<MatrixXd, Eigen::ComputeThinU | Eigen::ComputeThinV> svd(dipoles);
            const auto& s = svd.singularValues();
            if (svd.info() != Eigen::Success || !s.allFinite() || s[0] <= 1.e-8 ||
                s[0] - s[2] > 5.e-6 * s[0])
                return vectors.col(k);

            return subspace * (svd.matrixU() * svd.matrixV().row(k - first).transpose());
        }

        CISInitialGuess selectPair(const SpinOrbitalSpace& space, const CISAmplitudeMap& map,
            const CISRoots& roots, int root, std::optional<Spin> spin, const MatrixXd& positions)
        {
            const auto& solver = roots.solver;
            checkRoot(root, solver.eigenvalues().size() - roots.first);
            const Eigen::Index k = roots.first + root - 1;
            const auto amplitudes = map.expand(seedAmplitudes(roots, k, positions));
            auto pair = leadingPair(space, amplitudes, spin.value_or(Spin::Alpha));
            if (roots.channel == CISRoots::Channel::Singlet) {
                // CISAmplitudeMap distributes the singlet equally between
                // alpha and beta. Report the full spatial pair weight.
                pair.weight *= 2.;
            } else if (!spin) {
                auto beta = leadingPair(space, amplitudes, Spin::Beta);
                if (beta.weight > pair.weight + 1.e-12)
                    pair = std::move(beta);
            }
            if (pair.weight < 1.e-12)
                throw std::invalid_argument("CIS root " + std::to_string(root) +
                    " has no significant amplitude for this spin. Try Auto or a different root.");
            pair.energyHartree = solver.eigenvalues()[k];
            return pair;
        }

        std::vector<CISInitialGuess> selectPairs(const HartreeFockAlgorithm& hf,
            const SpinOrbitalSpace& space, const CISAmplitudeMap& map, const CISRoots& roots,
            const std::vector<CISGuessRequest>& requests, const MatrixXd& positions)
        {
            std::vector<CISInitialGuess> result;
            result.reserve(requests.size());
            for (const auto& request : requests) {
                if (hf.terminate) throw std::runtime_error("CIS initialization cancelled.");
                try {
                    result.push_back(selectPair(space, map, roots, request.root, request.spin, positions));
                } catch (const std::runtime_error& error) {
                    throw std::runtime_error("CIS root " + std::to_string(request.root) + ": " + error.what());
                }
            }
            return result;
        }
    }

    std::vector<CISInitialGuess> MakeCISInitialGuesses(const RestrictedHartreeFock& hf,
        const std::vector<CISGuessRequest>& requests)
    {
        if (requests.empty()) return {};
        const SpinOrbitalSpace space(hf);
        const Eigen::Index n = hf.numberOfOrbitals, no = hf.nrOccupiedLevels;
        for (const auto& request : requests) checkRoot(request.root, no * (n - no));
        if (hf.C.rows() != n || hf.C.cols() != n || !hf.C.allFinite() ||
            hf.h.rows() != n || hf.h.cols() != n || !hf.h.allFinite())
            throw std::invalid_argument("Invalid RHF orbitals or core Hamiltonian for CIS.");
        RestrictedConfigurationIInteractionSingles cis(&hf);
        if (!cis.Init() || hf.terminate) throw std::runtime_error("CIS initialization cancelled.");
        const CISRoots roots(cis.getSpinAdaptedCISSinglet(), CISRoots::Channel::Singlet);
        if (hf.terminate) throw std::runtime_error("CIS initialization cancelled.");
        return selectPairs(hf, space, CISAmplitudeMap(space, cis), roots, requests,
            hf.AtomicSymmetryActive() ? cis.getOccupiedVirtualPositionMatrix() : MatrixXd{});
    }

    std::vector<CISInitialGuess> MakeCISInitialGuesses(const UnrestrictedHartreeFock& hf,
        const std::vector<CISGuessRequest>& requests)
    {
        if (requests.empty()) return {};
        const SpinOrbitalSpace space(hf);
        const Eigen::Index n = hf.numberOfOrbitals, na = hf.nrOccupiedLevelsPlus, nb = hf.nrOccupiedLevelsMinus;
        const auto up = na * (n - na), down = nb * (n - nb);
        for (const auto& request : requests) {
            checkRoot(request.root, up + down);
            if (request.spin && (*request.spin == Spin::Alpha ? up : down) == 0)
                throw std::invalid_argument("UCIS root " + std::to_string(request.root) +
                    " has no occupied-to-virtual promotion for the selected spin. Try Auto.");
        }
        const UnrestrictedConfigurationInteractionSingles cis(hf);
        const CISRoots roots(cis.getUCISMatrix(), CISRoots::Channel::Unrestricted);
        if (hf.terminate) throw std::runtime_error("UCIS initialization cancelled.");
        return selectPairs(hf, space, CISAmplitudeMap(space, cis), roots, requests,
            hf.AtomicSymmetryActive() ? cis.getOccupiedVirtualPositionMatrix() : MatrixXd{});
    }

    CISInitialGuess MakeCISInitialGuess(const RestrictedHartreeFock& hf, int root, std::optional<Spin> spin)
    {
        auto guesses = MakeCISInitialGuesses(hf, { { root, spin } });
        return std::move(guesses.front());
    }

    CISInitialGuess MakeCISInitialGuess(const UnrestrictedHartreeFock& hf, int root, std::optional<Spin> spin)
    {
        auto guesses = MakeCISInitialGuesses(hf, { { root, spin } });
        return std::move(guesses.front());
    }
}
