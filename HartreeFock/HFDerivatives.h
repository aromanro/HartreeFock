#pragma once
#include "HartreeFockEigenABI.h"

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
}
