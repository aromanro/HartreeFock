#pragma once
#include "HartreeFockEigenABI.h"
#include <array>

namespace HartreeFock {
    class HartreeFockAlgorithm;
    class RestrictedHartreeFock;
    // Signed Cartesian contributions in hartree/bohr, each in atom-major order.
    struct GradientContributions {
        Eigen::VectorXd core, eri, pulay, nuclear;
    };
    struct HFDerivatives {
        Eigen::VectorXd gradient;
        Eigen::MatrixXd hessian, dipoleJacobian;
        double responseResidual = 0.;
        GradientContributions gradientParts;
    };
    HFDerivatives AnalyticalHF(const HartreeFockAlgorithm& hf, bool hessian=false, bool dipole=false);
    // Static RHF singlet response (A+B), occupied outer and virtual inner.
    Eigen::MatrixXd RHFResponseMatrix(const RestrictedHartreeFock& hf);

    // Total zero-field dipole (au), including the HF and nuclear terms.
    // Supply alpha and beta AO correlation densities dE_corr/dF and the
    // explicit orbital gradients at fixed Fock matrix. Each gradient is
    // virtual by occupied, in increasing MO order within each block.
    Eigen::Vector3d RelaxedDipole(const HartreeFockAlgorithm& hf,
        const std::array<Eigen::MatrixXd,2>& densityAO,
        const std::array<Eigen::MatrixXd,2>& gradientVO);
}
