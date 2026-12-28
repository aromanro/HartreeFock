#pragma once

#include "SpinOrbital.h"
#include <Eigen/Core>
#include <optional>
#include <vector>

namespace HartreeFock {
    class RestrictedHartreeFock;
    class UnrestrictedHartreeFock;

    // Leading natural transition orbital pair of one CIS root, expressed
    // in the selected spin's parent MO basis (occupied and virtual support).
    struct CISInitialGuess {
        Eigen::VectorXd hole, particle;
        Spin spin = Spin::Alpha;
        double weight = 0.;
        double energyHartree = 0.;
    };

    struct CISGuessRequest {
        int root;
        std::optional<Spin> spin;
    };

    // One diagonalization per reference. Returned pairs follow request order.
    std::vector<CISInitialGuess> MakeCISInitialGuesses(const RestrictedHartreeFock& hf,
        const std::vector<CISGuessRequest>& requests);
    std::vector<CISInitialGuess> MakeCISInitialGuesses(const UnrestrictedHartreeFock& hf,
        const std::vector<CISGuessRequest>& requests);

    // One-based positive root number, including dark states. Omitting spin
    // selects the strongest single pair across the two spin channels.
    CISInitialGuess MakeCISInitialGuess(const RestrictedHartreeFock& hf, int root,
        std::optional<Spin> spin = {});
    CISInitialGuess MakeCISInitialGuess(const UnrestrictedHartreeFock& hf, int root,
        std::optional<Spin> spin = {});
}
