#pragma once

#include "CCEquations.h"

namespace HartreeFock {

    // The reference must be converged and outlive the solver (cancellation).
    class SpinOrbitalCCSD {
    public:
        explicit SpinOrbitalCCSD(RestrictedHartreeFock& hf);
        // Explicit per-solve planning budget for high-memory x64 clients.
        // Other callers retain the original 2 GiB (0.4 GiB x86) guard.
        SpinOrbitalCCSD(RestrictedHartreeFock& hf, unsigned workspaceMiB);
        explicit SpinOrbitalCCSD(UnrestrictedHartreeFock& hf);
        SpinOrbitalCCSD(const SpinOrbitalCCSD&) = delete;
        SpinOrbitalCCSD& operator=(const SpinOrbitalCCSD&) = delete;

        // Correlation energies in Hartree. Call triplesCorrection only
        // after solve succeeds and add its result to the CCSD energy.
        double solve();
        double triplesCorrection() const;
        const EOM::Space& space() const { return basis; }
        const Eigen::VectorXd& amplitudes() const { return t; }
        double residualNorm() const { return norm; }
        int iterations() const { return iteration; }

    private:
        friend class EOMCCSD;
        EOM::Space basis;
        EOM::Equations equations;
        Eigen::VectorXd t;
        double norm = 0.;
        int iteration = 0;
        bool converged = false;
    };

}
