#pragma once

#include "RestrictedConfigurationIInteractionSingles.h"
#include <atomic>
#include <functional>
#include <optional>

namespace HartreeFock::TDHF {
    // SCF roundoff splits degenerate open shells by several 1e-12 Eh.
    // Deflate only common, dipole-inactive null modes of A and B.
    inline constexpr double darkEnergyTolerance = 1.e-10; // Hartree
    inline constexpr double darkPositionTolerance = 1.e-10; // bohr

    // Both functions supply the upper triangle in the same excitation order.
    struct Operator {
        Eigen::Index size;
        const std::atomic_bool& cancel;
        using Element = std::function<double(Eigen::Index, Eigen::Index)>;
        Element a, b;
    };

    struct Selection {
        RestrictedConfigurationIInteractionSingles::TDHFModes modes;
        Eigen::Index skipped = 0;
        double cutoffEV = 0.;
    };

    // Number of basis vectors that fit alongside the projected response problem.
    Eigen::Index subspaceCapacity(Eigen::Index size, Eigen::Index skipped, Eigen::Index roots);

    // Supply occupied-virtual position integrals only for UTDHF. A null
    // result requests dense diagonalization, including the all-states case.
    std::optional<Selection> selected(const Operator&, Spectral::ExcitationLimits,
        const Eigen::MatrixXd* unrestrictedPositions = nullptr);
}
