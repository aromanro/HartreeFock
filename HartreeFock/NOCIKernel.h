#pragma once

#include "SpinProjectedTransition.h"
#include "IntegralsRepository.h"
#include "TransitionOverlap.h"

namespace HartreeFock::NOCIDetail {

    // The pair is evaluated in a common AO basis with one spin-conserving
    // projection. The scalar term contributes constant * <bra|P|ket>.
    // The caller supplies validated AO operators and the populated spatial
    // integral table of that same basis, shared across every determinant pair.
    TransitionDetail::ProjectedPair ComputePair(const OccupiedDeterminant& bra,
        const OccupiedDeterminant& ket, const Eigen::MatrixXd& S, const Eigen::MatrixXd& h,
        const Eigen::MatrixXd& x, const Eigen::MatrixXd& y, const Eigen::MatrixXd& z,
        const GaussianIntegrals::IntegralsRepository::SpatialIntegrals& eri, double constant,
        const std::atomic_bool* cancel = nullptr);

}
