#pragma once
#include "HartreeFockEigenABI.h"
#include <array>

namespace HartreeFock {
    class HartreeFockAlgorithm;
    class RestrictedHartreeFock;

    namespace MP2DipoleDetail {
        // The small-system regression compares this contraction directly to
        // the general spin-orbital implementation on the same reference.
        Eigen::Vector3d selectiveDipole(RestrictedHartreeFock& hf);

        // Share the physical Fock checks, adjoint solve and AO moments. An
        // empty matrix requests the usual independent CPHF matrix build.
        Eigen::Vector3d relax(const HartreeFockAlgorithm& hf,
            const std::array<Eigen::MatrixXd,2>& densityAO,
            const std::array<Eigen::MatrixXd,2>& gradientVO, Eigen::MatrixXd response);
    }
}
