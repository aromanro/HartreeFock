#pragma once

#include "HartreeFockEigenABI.h"
#include <vector>

namespace HartreeFock {

	// MOM updates the reference each step. IMOM keeps the initial target fixed.
	enum class OccupationTracking { MOM, IMOM };

	// One occupied subspace per spin channel, in AO coordinates.
	class OccupationTracker
	{
	public:
		OccupationTracker() = default;
		OccupationTracker(const Eigen::MatrixXd& occupied, const Eigen::MatrixXd& overlap,
			unsigned int expectedCount, OccupationTracking method);

		bool active() const { return reference.rows() != 0; }
		std::vector<bool> select(const Eigen::MatrixXd& candidates, const Eigen::MatrixXd& overlap);

	private:
		Eigen::MatrixXd reference;
		OccupationTracking method = OccupationTracking::IMOM;
	};
}
