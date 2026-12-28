#pragma once

#include "CCEquations.h"

namespace HartreeFock {

    // The reference must be converged and outlive the solver (cancellation).
    class SpinOrbitalCCSD {
    public:
        explicit SpinOrbitalCCSD(RestrictedHartreeFock& hf);
        explicit SpinOrbitalCCSD(UnrestrictedHartreeFock& hf);
        SpinOrbitalCCSD(const SpinOrbitalCCSD&) = delete;
        SpinOrbitalCCSD& operator=(const SpinOrbitalCCSD&) = delete;

        double solve();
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
    };

}
