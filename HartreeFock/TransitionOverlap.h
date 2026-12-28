#pragma once

#include "HartreeFockEigenABI.h"

// Internal helpers shared by collinear and spin-rotated determinants.
namespace HartreeFock::TransitionDetail {

    void validateOperators(const Eigen::MatrixXd& S, const Eigen::MatrixXd& x,
        const Eigen::MatrixXd& y, const Eigen::MatrixXd& z);

    Eigen::MatrixXd normalized(const Eigen::MatrixXd& c, const Eigen::MatrixXd& S);

    struct CorrespondingOrbitals {
        explicit CorrespondingOrbitals(const Eigen::MatrixXd& overlap);

        Eigen::MatrixXd u, v;
        Eigen::VectorXd sigma, cofactor;
        double determinant;
    };

}
