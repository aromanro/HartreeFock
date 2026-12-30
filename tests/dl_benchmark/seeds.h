#pragma once

#include "CCSpace.h"
#include "EOMCISGuess.h"
#include "EOMDavidson.h"
#include "RestrictedHartreeFock.h"
#include <stdexcept>
#include <string>

namespace bench {
    // Both EOM-CCSD and EOM-CCSD(T)(a)* use this same CIS starting block.
    // The full, non-Hermitian EOM solver makes its own algorithm choice.
    inline void seeds(const std::string& kind, int size, int roots, Spectral::CISAlgorithm algorithm)
    {
        if (kind != "eom") throw std::invalid_argument("Unknown EOM benchmark");
        auto molecule = water(size);
        HartreeFock::RestrictedHartreeFock hf;
        prepare(hf, molecule);
        const HartreeFock::EOM::Space space(hf);
        const int n = space.singles / 2;
        // RHF singlets contain one state per single and one per unordered
        // pair of singles. Skip cases where Sector::guesses bypasses CIS.
        const Eigen::Index sector = n + Eigen::Index(n) * (n + 1) / 2;
        if (roots < 1 || roots >= n || HartreeFock::EOM::usesDenseSolver(sector, roots) ||
            double(sector) * roots > 8.e6)
            throw std::invalid_argument("Choose a partial CIS block used by iterative EOM");

        const auto initial = measure([&] {
            return HartreeFock::EOM::cisGuesses(space, roots, algorithm);
        });
        if (initial.energies.size() != roots || initial.vectors.cols() != roots)
            throw std::runtime_error("EOM did not produce the requested CIS guesses");
        const auto actual = initial.products ? Spectral::CISAlgorithm::Davidson : Spectral::CISAlgorithm::Dense;
        result(n, actual, initial.energies);
    }
}
