#pragma once
#include "HartreeFockEigenABI.h"
#include <array>

namespace HartreeFock {
    class HartreeFockAlgorithm;
    class RestrictedHartreeFock;

    namespace MP2DipoleDetail {
        void checkRestrictedWorkspace(double n,double occupied);
        // The small-system regression compares this contraction directly to
        // the general spin-orbital implementation on the same reference.
        // Optionally return the relaxed spin-summed correlation contribution
        // to the AO density for other field-independent one-body operators.
        Eigen::Vector3d selectiveDipole(RestrictedHartreeFock& hf,
            Eigen::MatrixXd* densityCorrection=nullptr);

        // Share the physical Fock checks, adjoint solve and AO moments. An
        // empty matrix requests the usual independent CPHF matrix build.
        Eigen::Vector3d relax(const HartreeFockAlgorithm& hf,
            const std::array<Eigen::MatrixXd,2>& densityAO,
            const std::array<Eigen::MatrixXd,2>& gradientVO, Eigen::MatrixXd response,
            Eigen::MatrixXd* densityCorrection=nullptr);
    }
}
