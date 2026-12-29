#pragma once

#include "HartreeFockEigenABI.h"
#include <functional>
#include <limits>

namespace HartreeFock::EOM {

	using Action = std::function<Eigen::VectorXd(const Eigen::VectorXd&)>;

	struct Eigenstates
	{
		Eigen::VectorXd energies;
		// Columns of the two matrices obey left.transpose() * right = I.
		Eigen::MatrixXd right, left;
	};

	// Dense solves do not use CIS starting vectors.
	bool usesDenseSolver(Eigen::Index dimension, Eigen::Index roots);

	// Lowest algebraic roots. Zero requests the whole spectrum on small problems.
	// diagonal is a preconditioner in the same packed, orthonormal coordinates.
	// A search window may extend beyond maxEnergy (Hartree). Discard that
	// tail only after convergence, before testing the requested roots for reality.
	Eigenstates diagonalize(const Action& right, const Action& transpose,
		const Eigen::VectorXd& diagonal, int roots,
		const Eigen::MatrixXd& guesses = {}, bool forceIterative = false,
		double maxEnergy = (std::numeric_limits<double>::infinity)());

	// Restarted, right-preconditioned GMRES, e.g. J^T lambda = -eta.
	Eigen::VectorXd solveLinear(const Action& apply, const Eigen::VectorXd& diagonal,
		const Eigen::VectorXd& rhs);
}
