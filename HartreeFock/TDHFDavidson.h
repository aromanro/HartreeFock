#pragma once

#include "RestrictedConfigurationIInteractionSingles.h"
#include <atomic>
#include <functional>
#include <optional>

namespace HartreeFock::TDHF {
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
