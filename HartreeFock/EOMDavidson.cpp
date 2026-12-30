#include "EOMDavidson.h"

#include <Eigen/Eigenvalues>
#include <Eigen/LU>
#include <Eigen/QR>
#include <algorithm>
#include <cmath>
#include <numeric>
#include <random>
#include <stdexcept>
#include <utility>
#include <vector>

namespace HartreeFock::EOM {
	namespace {
		using Eigen::Index;
		using Eigen::MatrixXd;
		using Eigen::VectorXd;

		constexpr Index denseLimit = 1024;
		constexpr double workspace = 512. * 1024 * 1024 / sizeof(double);
		constexpr double tolerance = 1.e-9;

		VectorXd product(const Action& apply, const VectorXd& x)
		{
			VectorXd y = apply(x);
			if (y.size() != x.size() || !y.allFinite())
				throw std::runtime_error("Invalid EOM matrix-vector product");
			return y;
		}

		double shifted(double d)
		{
			return std::abs(d) < 1.e-4 ? std::copysign(1.e-4, d) : d;
		}

		// Project twice to retain orthogonality when corrections nearly cancel.
		void append(MatrixXd& basis, Index& count, VectorXd v)
		{
			if (count == basis.cols()) return;
			const double norm = v.norm();
			if (!std::isfinite(norm)) throw std::runtime_error("Invalid Davidson basis vector");
			if (norm == 0.) return;
			v /= norm;
			for (int pass = 0; pass < 2; ++pass)
				for (Index i = 0; i < count; ++i)
					v -= basis.col(i).dot(v) * basis.col(i);
			const double length = v.norm();
			if (length > 1.e-11) basis.col(count++) = v / length;
		}

		struct Ritz
		{
			VectorXd values;
			MatrixXd vectors;
		};

		std::vector<Index> orderOf(const VectorXd& values)
		{
			std::vector<Index> order(values.size());
			std::iota(order.begin(), order.end(), Index(0));
			std::stable_sort(order.begin(), order.end(),
				[&](Index a, Index b) { return values[a] < values[b]; });
			return order;
		}

		Index capacity(Index n, Index k)
		{
			// Two Krylov arrays, Ritz vectors and residuals, previous solutions,
			// restart temporaries and the (small) projected eigensystem.
			Index limit = (std::min)({ n, denseLimit, (std::max)(Index(32), 4 * k + 16) });
			const Index minimum = (std::min)(n, 2 * k + 8);
			while (limit >= minimum && double(n) * (2 * limit + 7 * k + 32)
				+ 16. * limit * limit > workspace) --limit;
			if (limit < minimum)
				throw std::length_error("EOM Davidson workspace exceeded. Reduce the root count or basis size.");
			return limit;
		}

		Ritz davidson(const Action& apply, const VectorXd& diagonal, Index k, const MatrixXd& guesses,
			double maxEnergy)
		{
			const Index n = diagonal.size();
			const Index limit = capacity(n, k);
			MatrixXd basis(n, limit), products(n, limit);
			Index dim = 0, computed = 0;
			for (Index j = 0; j < guesses.cols() && dim < k; ++j)
				append(basis, dim, guesses.col(j));

			// Include low orbital gaps even with CIS guesses. A symmetry sector
			// absent from all starting vectors cannot be found by Krylov expansion.
			const auto seeds = orderOf(diagonal);
			const Index initial = (std::min)(n, 2 * k + 4);
			for (Index j : seeds)
			{
				if (dim >= initial) break;
				append(basis, dim, VectorXd::Unit(n, j));
			}

			// Low-gap and CIS vectors may all be orthogonal to a sector
			// containing low-lying dark or double excitations. Probe the
			// full space with a reproducible block to include multiplets.
			if (n > initial + 8)
			{
				std::minstd_rand random(139);
				for (int probe = 0; probe < 4; ++probe)
				{
					VectorXd v(n);
					for (Index i = 0; i < n; ++i)
						v[i] = double(random()) / (random.max)() - .5;
					append(basis, dim, std::move(v));
				}
			}

			for (int iteration = 0; iteration < 160; ++iteration)
			{
				for (; computed < dim; ++computed)
					products.col(computed) = product(apply, basis.col(computed));
				const auto V = basis.leftCols(dim);
				const auto AV = products.leftCols(dim);
				Eigen::EigenSolver<MatrixXd> solver(V.transpose() * AV);
				if (solver.info() != Eigen::Success || !solver.eigenvalues().allFinite())
					throw std::runtime_error("EOM Davidson projection failed");
				const auto& lambda = solver.eigenvalues();
				const auto order = orderOf(lambda.real());
				Index count = k;
				// Retain the whole boundary multiplet when available so left/right
				// bases can be matched even if k splits a degenerate block.
				while (count < dim && count < k + 4 &&
					std::abs(lambda[order[count]] - lambda[order[k - 1]]) < 1.e-8)
					++count;
				if (lambda[order[count - 1]].imag() > 0.) ++count;

				VectorXd values(count);
				MatrixXd coefficients(dim, count);
				for (Index j = 0; j < count; ++j)
				{
					values[j] = lambda[order[j]].real();
					coefficients.col(j) = solver.pseudoEigenvectors().col(order[j]);
				}
				MatrixXd vectors = V * coefficients;
				MatrixXd residual = AV * coefficients - vectors * values.asDiagonal();
				bool complex = false, done = true;
				for (Index j = 0; j < count; ++j)
				{
					const double b = lambda[order[j]].imag();
					if (b != 0.)
					{
						// Eigen stores a conjugate pair as [Re(x), Im(x)].
						// Expand both directions with the full complex residual.
						if (b < 0. || j + 1 == count || order[j + 1] != order[j] + 1)
							throw std::runtime_error("Inconsistent conjugate Davidson pair");
						residual.col(j) += b * vectors.col(j + 1);
						residual.col(j + 1) -= b * vectors.col(j);
						complex |= values[j] <= maxEnergy && std::abs(b) > 1.e-10;
					}
					auto r = residual.middleCols(j, b == 0. ? 1 : 2);
					if (r.norm() <= tolerance * vectors.middleCols(j, r.cols()).norm())
						r.setZero();
					else
					{
						done = false;
						for (Index i = 0; i < n; ++i)
						{
							const double d = shifted(values[j] - diagonal[i]);
							if (b == 0.) r(i, 0) /= d;
							else
							{
								const double u = r(i, 0), v = r(i, 1);
								r(i, 0) = (d * u + b * v) / (d * d + b * b);
								r(i, 1) = (d * v - b * u) / (d * d + b * b);
							}
						}
					}
					if (b != 0.) ++j;
				}
				if (done)
				{
					if (complex) throw std::runtime_error("Complex EOM root in the requested energy range");
					while (count && values[count - 1] > maxEnergy) --count;
					values.conservativeResize(count);
					vectors.conservativeResize(n, count);
					vectors.colwise().normalize();
					return { std::move(values), std::move(vectors) };
				}

				if (dim + count > limit)
				{
					// Thick restart. Orthonormalize in the projected coordinates
					// so the expensive operator products rotate with their vectors.
					// When the requested roots split a tight cluster, throwing
					// away its neighbours can stall convergence at every restart.
					// Keep up to four more Ritz directions without splitting a
					// conjugate pair or crowding out the residual corrections.
					const Index room = (std::min)(dim - count, limit - 2 * count);
					Index target = count + std::clamp(room, Index(0), Index(4));
					if (target > count && lambda[order[target - 1]].imag() > 0.) --target;
					MatrixXd rotation(dim, target);
					Index kept = 0;
					for (Index j = 0; j < target; ++j)
						append(rotation, kept, solver.pseudoEigenvectors().col(order[j]));
					basis.leftCols(kept) = (V * rotation.leftCols(kept)).eval();
					products.leftCols(kept) = (AV * rotation.leftCols(kept)).eval();
					dim = computed = kept;
				}
				for (Index j = 0; j < count; ++j)
					append(basis, dim, residual.col(j));
				if (dim == computed)
				{
					for (Index j : seeds)
					{
						append(basis, dim, VectorXd::Unit(n, j));
						if (dim != computed) break;
					}
					if (dim == computed) throw std::runtime_error("EOM Davidson subspace stagnated");
				}
			}
			throw std::runtime_error("EOM Davidson roots failed to converge");
		}

		Ritz dense(const MatrixXd& matrix, Index k, double maxEnergy)
		{
			Eigen::EigenSolver<MatrixXd> solver(matrix);
			if (solver.info() != Eigen::Success || !solver.eigenvalues().allFinite())
				throw std::runtime_error("Dense EOM eigensolver failed");
			const auto& lambda = solver.eigenvalues();
			const auto order = orderOf(lambda.real());
			while (k < matrix.rows() && std::abs(lambda[order[k]] - lambda[order[k - 1]]) < 1.e-10) ++k;
			while (k && lambda[order[k - 1]].real() > maxEnergy) --k;
			Ritz result{ VectorXd(k), MatrixXd(matrix.rows(), k) };
			for (Index j = 0; j < k; ++j)
			{
				const auto w = lambda[order[j]];
				if (std::abs(w.imag()) > 1.e-10)
					throw std::runtime_error("Complex EOM root in the requested energy range");
				result.values[j] = w.real();
				result.vectors.col(j) = solver.pseudoEigenvectors().col(order[j]).normalized();
			}
			return result;
		}
	}

	bool usesDenseSolver(Index dimension, Index roots)
	{
		return dimension <= 128 || (dimension <= denseLimit && 3 * roots >= dimension);
	}

	Eigenstates diagonalize(const Action& right, const Action& transpose,
		const VectorXd& diagonal, int roots, const MatrixXd& guesses, bool forceIterative, double maxEnergy)
	{
		const Index n = diagonal.size();
		if (!right || !transpose || !diagonal.allFinite() || roots < 0 || std::isnan(maxEnergy) ||
			(guesses.cols() && (guesses.rows() != n || !guesses.allFinite())))
			throw std::invalid_argument("Invalid EOM eigensolver inputs");
		if (!n) return {};
		Index k = roots == 0 || roots >= n ? n : roots;
		if (k > denseLimit)
			throw std::length_error("Too many EOM roots. Specify a smaller excited-state count.");

		// Choose the prefix on the right, then pair exactly that many
		// left roots even if rounding puts one across the boundary.
		constexpr double unlimited = (std::numeric_limits<double>::infinity)();
		Ritz r, l;
		if (!forceIterative && usesDenseSolver(n, k))
		{
			MatrixXd matrix(n, n);
			for (Index j = 0; j < n; ++j)
				matrix.col(j) = product(right, VectorXd::Unit(n, j));
			r = dense(matrix, k, maxEnergy);
			k = (std::min)(k, r.values.size());
			if (!k) return {};
			l = dense(matrix.transpose(), k, unlimited);
		}
		else
		{
			r = davidson(right, diagonal, k, guesses, maxEnergy);
			k = (std::min)(k, r.values.size());
			if (!k) return {};
			l = davidson(transpose, diagonal, k, r.vectors, unlimited);
		}

		if ((r.values.head(k) - l.values.head(k)).cwiseAbs().maxCoeff() > 1.e-7)
			throw std::runtime_error("EOM left and right excitation energies disagree");
		// Solve R^T L C = I. This also pairs independently rotated degenerate
		// blocks and permits surplus left columns at the selection boundary.
		r.vectors.conservativeResize(n, k);
		r.values.conservativeResize(k);
		Eigen::FullPivLU<MatrixXd> overlap(r.vectors.transpose() * l.vectors);
		overlap.setThreshold(1.e-11);
		// In a defective multiplet every overlap can be tiny, so a relative
		// rank test alone would accept numerically meaningless left vectors.
		if (overlap.maxPivot() <= 1.e-11 || overlap.rank() < k)
			throw std::runtime_error("Singular EOM left/right overlap");
		MatrixXd left = l.vectors * overlap.solve(MatrixXd::Identity(k, k));
		if (!left.allFinite() || (left.transpose() * r.vectors - MatrixXd::Identity(k, k)).norm() > 1.e-7)
			throw std::runtime_error("EOM biorthogonalization failed");
		for (Index j = 0; j < k; ++j)
		{
			const double w = r.values[j];
			if ((product(right, r.vectors.col(j)) - w * r.vectors.col(j)).norm() > 1.e-7 ||
				(product(transpose, left.col(j)) - w * left.col(j)).norm() > 1.e-7 * left.col(j).norm())
				throw std::runtime_error("EOM left/right residual check failed");
		}
		return { std::move(r.values), std::move(r.vectors), std::move(left) };
	}

	VectorXd solveLinear(const Action& apply, const VectorXd& diagonal, const VectorXd& rhs)
	{
		const Index n = rhs.size();
		if (!apply || diagonal.size() != n || !diagonal.allFinite() || !rhs.allFinite())
			throw std::invalid_argument("Invalid EOM linear system");
		VectorXd x = VectorXd::Zero(n);
		if (rhs.isZero(0.)) return x;
		const Index width = (std::min)({ n, Index(40), Index(workspace / n) - 8 });
		if (width < 1) throw std::length_error("EOM linear system exceeds workspace");
		const VectorXd d = diagonal.unaryExpr([](double value) { return 1. / shifted(value); });
		const double threshold = 1.e-10 * (std::max)(1., rhs.norm());
		MatrixXd V(n, width + 1), H(width + 1, width);
		VectorXd r = rhs;
		for (int pass = 0; pass < 16; ++pass)
		{
			const double norm = r.norm();
			V.col(0) = r / norm;
			H.setZero();
			for (Index j = 0; j < width; ++j)
			{
				VectorXd w = product(apply, V.col(j).cwiseProduct(d));
				for (int repeat = 0; repeat < 2; ++repeat)
					for (Index i = 0; i <= j; ++i)
					{
						const double h = V.col(i).dot(w);
						H(i, j) += h;
						w -= h * V.col(i);
					}
				H(j + 1, j) = w.norm();
				const auto block = H.topLeftCorner(j + 2, j + 1);
				const VectorXd b = norm * VectorXd::Unit(j + 2, 0);
				const VectorXd y = block.colPivHouseholderQr().solve(b);
				if (j + 1 == width || H(j + 1, j) < 1.e-14 || (b - block * y).norm() <= threshold)
				{
					x += d.cwiseProduct(V.leftCols(j + 1) * y);
					r = rhs - product(apply, x);
					if (r.norm() <= threshold) return x;
					break;
				}
				V.col(j + 1) = w / H(j + 1, j);
			}
		}
		throw std::runtime_error("EOM linear system failed to converge");
	}
}
