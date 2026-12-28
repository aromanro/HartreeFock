#include "OccupationTracking.h"

#include <algorithm>
#include <numeric>
#include <stdexcept>

namespace HartreeFock {

	OccupationTracker::OccupationTracker(const Eigen::MatrixXd& occupied,
		const Eigen::MatrixXd& overlap, unsigned int expectedCount, OccupationTracking tracking)
		: method(tracking)
	{
		const auto n = overlap.rows();
		if (!n || overlap.cols() != n || occupied.rows() != n ||
			occupied.cols() != expectedCount || occupied.cols() > n ||
			!occupied.allFinite() || !overlap.allFinite() ||
			(method != OccupationTracking::MOM && method != OccupationTracking::IMOM))
			throw std::invalid_argument("Invalid initial orbitals or occupation tracking mode");

		const Eigen::MatrixXd metric = occupied.transpose() * overlap * occupied;
		if (!metric.isIdentity(1.e-7))
			throw std::invalid_argument("Initial occupied orbitals must be orthonormal in the AO overlap metric");

		reference = occupied;
	}

	std::vector<bool> OccupationTracker::select(const Eigen::MatrixXd& candidates, const Eigen::MatrixXd& overlap)
	{
		const auto n = reference.rows(), count = reference.cols();
		if (!active() || candidates.rows() != n || candidates.cols() != n ||
			overlap.rows() != n || overlap.cols() != n || !candidates.allFinite())
			throw std::invalid_argument("Invalid orbitals for maximum-overlap selection");

		std::vector<bool> mask(n, false);
		if (!count) return mask;

		// Squared projection lengths give the same ranking as their square roots.
		const Eigen::MatrixXd projections = reference.transpose() * overlap * candidates;
		const Eigen::VectorXd scores = projections.colwise().squaredNorm().transpose();
		if (!scores.allFinite()) throw std::runtime_error("Non-finite orbital overlap scores");

		std::vector<Eigen::Index> indices(n);
		std::iota(indices.begin(), indices.end(), Eigen::Index(0));
		// Equal scores keep the eigensolver's orbital order.
		std::stable_sort(indices.begin(), indices.end(),
			[&](Eigen::Index i, Eigen::Index j) { return scores[i] > scores[j]; });
		for (Eigen::Index k = 0; k < count; ++k)
		{
			mask[indices[k]] = true;
			if (method == OccupationTracking::MOM) reference.col(k) = candidates.col(indices[k]);
		}
		return mask;
	}
}
