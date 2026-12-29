#include "CISolver.h"
#include <Eigen/Eigenvalues>
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <random>
#include <stdexcept>
#include <utility>
#include <vector>

namespace HartreeFock::CI {
    namespace {
        using Eigen::Index;
        using Eigen::MatrixXd;
        using Eigen::VectorXd;

        Index columns(Index n, int roots, int maxSubspace)
        {
            if (n <= 0 || roots <= 0 || roots > n || maxSubspace < 0)
                throw std::invalid_argument("Invalid CI Davidson dimensions");
            const auto requested = maxSubspace ? maxSubspace : (std::max)(32LL, 4LL * roots + 12);
            if (requested < (std::min<long long>)(n, 2LL * roots))
                throw std::invalid_argument("CI Davidson subspace must fit a block of corrections");
            return static_cast<Index>((std::min<long long>)(n, requested));
        }

        // Check before multiplying. The two large arrays are V and HV. The
        // other terms cover Ritz vectors, residuals, rotated products during
        // restart, seed indices, temporary vectors and projected eigensystems.
        bool fits(Index n, Index k, Index m, std::size_t bytes, std::size_t& needed)
        {
            const auto available = bytes / sizeof(double);
            if (static_cast<std::size_t>(m) > available / 12 / m) return false;
            const auto projected = 12ULL * m * m;
            const auto vectors = 2ULL * m + 4ULL * k + 10;
            if (static_cast<std::size_t>(n) > (available - projected) / vectors) return false;
            needed = static_cast<std::size_t>((n * vectors + projected) * sizeof(double));
            return true;
        }

        bool append(MatrixXd& basis, Index& dim, VectorXd v)
        {
            if (dim == basis.cols()) return false;
            const double norm = v.norm();
            if (!std::isfinite(norm)) throw std::runtime_error("Non-finite CI search direction");
            if (norm == 0.) return false;
            v /= norm;
            for (int pass = 0; pass < 2; ++pass)
                for (Index j = 0; j < dim; ++j)
                    v -= basis.col(j).dot(v) * basis.col(j);
            const double length = v.norm();
            if (length <= 1.e-10) return false;
            basis.col(dim++) = v / length;
            return true;
        }
    }

    std::size_t davidsonWorkspace(Index n, int roots, int maxSubspace)
    {
        std::size_t needed;
        if (!fits(n, roots, columns(n, roots, maxSubspace), (std::numeric_limits<std::size_t>::max)(), needed))
            throw std::length_error("CI Davidson dimensions overflow");
        return needed;
    }

    Eigenstates davidson(const std::function<VectorXd(const VectorXd&)>& apply,
        const VectorXd& diagonal, int roots, double tolerance, std::size_t workspaceBytes,
        int maxSubspace, int maxIterations, const MatrixXd& guesses, double energyTolerance,
        const std::function<void(VectorXd&)>& inverse)
    {
        const Index n = diagonal.size(), k = roots;
        if (!apply || !diagonal.allFinite() || !(tolerance > 0.) || !std::isfinite(tolerance) ||
            energyTolerance < 0. || !std::isfinite(energyTolerance) ||
            maxIterations < 1 || (guesses.cols() && (guesses.rows() != n || !guesses.allFinite())))
            throw std::invalid_argument("Invalid CI Davidson inputs");
        Index upper = columns(n, roots, maxSubspace);
        Index limit = (std::min)(n - k, k) + k;
        std::size_t needed;
        if (!fits(n, k, limit, workspaceBytes, needed))
            throw std::length_error("Davidson workspace exceeded. Request fewer roots or reduce the basis.");
        while (limit < upper) {
            const Index trial = limit + (upper - limit + 1) / 2;
            if (fits(n, k, trial, workspaceBytes, needed)) limit = trial;
            else upper = trial - 1;
        }

        Eigenstates result;
        auto action = [&](const VectorXd& v) {
            VectorXd y = apply(v);
            if (y.size() != n || !y.allFinite()) throw std::runtime_error("Invalid CI matrix-vector product");
            ++result.products;
            return y;
        };
        MatrixXd basis(n, limit), products(n, limit);
        Index dim = 0, computed = 0;
        std::vector<Index> order(static_cast<std::size_t>(n));
        std::iota(order.begin(), order.end(), Index(0));
        const Index seeds = (std::min)(limit, k + (std::min)(k, Index(4)) + 2);
        std::partial_sort(order.begin(), order.begin() + seeds, order.end(),
            [&](Index a, Index b) { return diagonal[a] < diagonal[b]; });

        // Low diagonal entries and previous solutions can all belong to a
        // single symmetry sector. Give independent, reproducible components
        // in every sector to the starting vectors, including repeated roots.
        std::minstd_rand random(139);
        auto precondition = [&](VectorXd& v) {
            inverse(v);
            if (v.size() != n || !v.allFinite()) throw std::runtime_error("Invalid Davidson preconditioner");
        };
        auto seed = [&](VectorXd v) {
            const double scale = 0.02 / std::sqrt(double(n));
            for (Index i = 0; i < n; ++i) v[i] += scale * (double(random()) / (random.max)() - .5);
            if (inverse) precondition(v);
            append(basis, dim, std::move(v));
        };
        for (Index j = 0; j < guesses.cols() && j < k; ++j)
            seed(guesses.col(j));
        for (Index j = 0; j < seeds && dim < limit; ++j)
            seed(VectorXd::Unit(n, order[j]));
        if (dim < k) throw std::runtime_error("CI Davidson initial subspace is rank deficient");

        for (int iteration = 0; iteration < maxIterations; ++iteration) {
            for (; computed < dim; ++computed)
                products.col(computed) = action(basis.col(computed));
            const auto V = basis.leftCols(dim);
            const auto HV = products.leftCols(dim);
            MatrixXd projected = V.transpose() * HV;
            if (!projected.allFinite() || (projected - projected.transpose()).norm() >
                1.e-10 * (std::max)(1., projected.norm()))
                throw std::runtime_error("Asymmetric CI Davidson projection");
            Eigen::SelfAdjointEigenSolver<MatrixXd> eigen(.5 * (projected + projected.transpose()));
            if (eigen.info() != Eigen::Success || !eigen.eigenvalues().allFinite())
                throw std::runtime_error("CI Davidson projection failed");
            const auto rootsNow = eigen.eigenvalues().head(k);
            const bool stable = !energyTolerance || (iteration &&
                (result.energies - rootsNow).cwiseAbs().maxCoeff() <= energyTolerance);
            result.energies = rootsNow;
            const auto Y = eigen.eigenvectors().leftCols(k);
            result.vectors.noalias() = V * Y;
            MatrixXd residual = HV * Y;
            residual.noalias() -= result.vectors * result.energies.asDiagonal();
            const VectorXd norms = residual.colwise().norm();
            if (!norms.allFinite()) throw std::runtime_error("Non-finite CI Davidson residual");
            const Index unconverged = (norms.array() > tolerance).count();
            if (!unconverged) {
                if (!stable) {
                    // No residual directions remain. Reproject in the Ritz
                    // space using fresh products to confirm the energy change.
                    basis.leftCols(k) = result.vectors;
                    dim = k;
                    computed = 0;
                    continue;
                }
                if (!(result.vectors.transpose() * result.vectors).isIdentity(1.e-9))
                    throw std::runtime_error("CI Davidson vectors lost orthogonality");
                for (Index j = 0; j < k; ++j) {
                    const auto x = result.vectors.col(j);
                    if (!((action(x) - result.energies[j] * x).norm() <= tolerance))
                        throw std::runtime_error("CI Davidson physical residual check failed");
                }
                return result;
            }

            if (dim + unconverged > limit && dim < n) {
                // Thick restart with extra nearby Ritz vectors. Rotate the
                // retained images as well, avoiding expensive new products.
                const Index keep = (std::min)({ dim, limit - unconverged, k + (std::max)(Index(2), k) });
                const auto rotation = eigen.eigenvectors().leftCols(keep);
                basis.leftCols(keep) = (V * rotation).eval();
                products.leftCols(keep) = (HV * rotation).eval();
                dim = computed = keep;
                ++result.restarts;
            }
            for (Index j = 0; j < k; ++j) {
                if (norms[j] <= tolerance) continue;
                VectorXd direction = residual.col(j);
                if (inverse) precondition(direction);
                else for (Index i = 0; i < n; ++i) {
                    const double den = result.energies[j] - diagonal[i];
                    direction[i] /= std::abs(den) < 1.e-5 ? std::copysign(1.e-5, den) : den;
                }
                // An exactly diagonal preconditioner can return a vector
                // already in the subspace. Fall back to independent seeds.
                if (!append(basis, dim, std::move(direction))) {
                    bool added = false;
                    for (Index i = 0; i < seeds && !added; ++i)
                        added = append(basis, dim, VectorXd::Unit(n, order[i]));
                    if (!added) append(basis, dim, residual.col(j));
                }
            }
            if (dim == computed) throw DavidsonConvergenceError("CI Davidson subspace stagnated");
        }
        throw DavidsonConvergenceError("CI Davidson roots failed to converge");
    }
}
