#pragma once
#include "MRPT2.h"
#include "CIDirect.h"
#include "MRPT2Integrals.h"
#include <chrono>

namespace HartreeFock::PT {
    using Eigen::Index;
    using Eigen::MatrixXd;
    using Eigen::VectorXd;
    using Clock = std::chrono::steady_clock;
    inline double seconds(Clock::time_point start) {
        return std::chrono::duration<double>(Clock::now()-start).count();
    }
    void validate(const HartreeFockAlgorithm&, const CIResult&, ParentMethod,
        const std::vector<double>&, const MRPT2Options&);
    void validateRoot(const CIResult&, int column, const CI::Space&, const CIIntegrals&);
}
