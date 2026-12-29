#pragma once
#include "CISolver.h"
#include "ElectronicSpectrum.h"

namespace HartreeFock::EOM {
    class Space;

    // Unpadded initial vectors in the EOM singles sector. Negative or zero
    // eigenvalues are allowed here: these are guesses, not physical CIS lines.
    CI::Eigenstates cisGuesses(const Space&, int roots, Spectral::CISAlgorithm);
}
