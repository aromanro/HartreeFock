#pragma once

#include "HartreeFockEigenABI.h"
#include "Vector3D.h"

namespace HartreeFock {

    struct BiorthogonalTransition {
        double overlap;           // Signed determinant overlap before projection.
        Vector3D<double> dipole;  // Ground to projected target, in atomic units.
    };

    // Both determinants use the same AO basis and geometry. Pass only occupied
    // columns, orthonormal in S, and the three unsigned AO position matrices.
    // Column order fixes the determinant phase. Empty spin channels are allowed.
    BiorthogonalTransition ComputeBiorthogonalTransitionDipole(
        const Eigen::MatrixXd& alpha0, const Eigen::MatrixXd& beta0,
        const Eigen::MatrixXd& alpha1, const Eigen::MatrixXd& beta1,
        const Eigen::MatrixXd& S, const Eigen::MatrixXd& x,
        const Eigen::MatrixXd& y, const Eigen::MatrixXd& z);

}
