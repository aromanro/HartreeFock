#pragma once

#include "HartreeFockEigenABI.h"
#include "Vector3D.h"

#include <atomic>
#include <optional>

namespace HartreeFock {

    struct OccupiedDeterminant {
        Eigen::MatrixXd alpha, beta;
    };

    struct SpinProjectionInfo {
        double spin = 0.;         // S = |M_S| for both states
        double groundWeight = 0.; // <g|P|g>
        double targetWeight = 0.; // <t|P|t> for the primary determinant alone
        double overlap = 0.;      // Normalized projected states before orthogonalization
        std::optional<double> partnerOverlap; // Signed, normalized <t|P|partner>
    };

    struct SpinProjectedTransition {
        SpinProjectionInfo info;
        Vector3D<double> dipole; // Electronic transition moment in atomic units
    };

    // Spin projection after relaxation. All inputs have the same populations,
    // with occupied columns orthonormal in the common AO metric S. If present,
    // the partner is combined with the target at equal amplitude, matching
    // phases by their projected overlap. The projected ground component is
    // removed from the combined target before computing the transition.
    SpinProjectedTransition ComputeSpinProjectedTransitionDipole(
        const OccupiedDeterminant& ground, const OccupiedDeterminant& target,
        const Eigen::MatrixXd& S, const Eigen::MatrixXd& x,
        const Eigen::MatrixXd& y, const Eigen::MatrixXd& z,
        const OccupiedDeterminant* partner = nullptr, const std::atomic_bool* cancel = nullptr);

}
