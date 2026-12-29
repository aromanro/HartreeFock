#pragma once

#include "CIDetail.h"
#include "IntegralsRepository.h"

namespace HartreeFock::PT {
    // Local order: frozen inactive, correlated inactive, active (CI order),
    // external. The active block and the CI coefficients are never rotated.
    struct Integrals {
        int m = 0, frozen = 0, inactive = 0, k = 0;
        Eigen::MatrixXd C, h, f;
        double f0 = 0.; // <root|F|root>, no nuclear or inactive energy constant
        CIIntegrals active; // includes nuclear and inactive energy in core

        // Chemists' notation. In selective mode each pair must contain at
        // least one reference orbital (inactive or active).
        double eri(int p, int q, int r, int s) const;

        GaussianIntegrals::IntegralsRepository::SpatialIntegrals full;
        std::vector<double> mixed;
    };

    std::size_t integralBytes(int m, int inactive, int k, bool selective);
    Integrals integrals(const HartreeFockAlgorithm&, const CIResult&,
        const Eigen::MatrixXd& gamma, const std::vector<int>& frozenInactive,
        bool selective, std::size_t limit);
}
