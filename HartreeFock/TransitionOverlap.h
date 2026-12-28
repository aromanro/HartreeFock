#pragma once

#include "HartreeFockEigenABI.h"
#include "Vector3D.h"
#include <atomic>

// Internal helpers shared by collinear and spin-rotated determinants.
namespace HartreeFock::TransitionDetail {

    void validateOperators(const Eigen::MatrixXd& S, const Eigen::MatrixXd& x,
        const Eigen::MatrixXd& y, const Eigen::MatrixXd& z);

    Eigen::MatrixXd normalized(const Eigen::MatrixXd& c, const Eigen::MatrixXd& S);

    struct CorrespondingOrbitals {
        explicit CorrespondingOrbitals(const Eigen::MatrixXd& overlap);

        Eigen::MatrixXd u, v;
        Eigen::VectorXd sigma, cofactor;
        double determinant, phase;
    };

    // Occupied-space operators before spin rotation. Empty core/repulsion
    // matrices omit the energy. Empty positions request the overlap alone.
    struct PairOperators {
        Eigen::MatrixXd metric, x, y, z, core, repulsion;
        double constant = 0.;
    };

    struct ProjectedPair {
        double overlap = 0., hamiltonian = 0.;
        Vector3D<double> dipole;
    };

    ProjectedPair projectPair(const PairOperators& op, Eigen::Index alpha,
        const std::atomic_bool* cancel);

}
