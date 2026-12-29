#pragma once

#include "CIDetail.h"
#include "MRPT2.h"
#include <functional>

namespace HartreeFock::PT {
    // All vectors are expressed in the retained orthonormal basis. The
    // action applies the unshifted A, including its off-block couplings.
    using Action = std::function<Eigen::VectorXd(const Eigen::VectorXd&)>;
    std::size_t solverBytes(Eigen::Index rank, PTBackend backend);
    Eigen::VectorXd solve(const Action& action, const Eigen::VectorXd& b,
        const MRPT2Options&, MRPT2State& out, CI::Stop stop);
}
