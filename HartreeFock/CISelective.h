#pragma once

#include "CI.h"

namespace HartreeFock::CI {
    // Includes returned active integrals and transformation scratch. The AO
    // data, coefficients and orbital partition are owned by the caller.
    std::size_t selectiveWorkspace(int orbitals, int active);
    CIIntegrals selective(const HartreeFockAlgorithm& hf, const Eigen::MatrixXd& C,
        const ActiveSpace& space, std::size_t workspaceBytes);

    // Generalized Fock G in the original MO order. The caller owns the density
    // and takes 2*(G - G^T) on the nonredundant orbital pairs.
    std::size_t selectiveFockWorkspace(int orbitals, int active);
    Eigen::MatrixXd selectiveFock(const HartreeFockAlgorithm& hf, const Eigen::MatrixXd& C,
        const ActiveSpace& space, const CIDensity& density, std::size_t workspaceBytes,
        Eigen::VectorXd* fockDiagonal = nullptr);
}
