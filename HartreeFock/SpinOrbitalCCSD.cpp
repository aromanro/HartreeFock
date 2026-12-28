#include "SpinOrbitalCCSD.h"

#include <list>
#include "DIIS.h"
#include <cmath>
#include <stdexcept>

namespace HartreeFock {

    SpinOrbitalCCSD::SpinOrbitalCCSD(RestrictedHartreeFock& hf) : basis(hf), equations(basis) {}
    SpinOrbitalCCSD::SpinOrbitalCCSD(UnrestrictedHartreeFock& hf) : basis(hf), equations(basis) {}

    double SpinOrbitalCCSD::solve()
    {
        basis.check();
        t.setZero(basis.size());
        iteration = 0;
        norm = 0.;
        if (!basis.size()) return 0.;

        // Canonical MP2 starting amplitudes, in independent determinant coordinates.
        for (int k = basis.singles; k < basis.size(); ++k) {
            const auto [i, a, j, b] = basis.states[k];
            t[k] = -basis.g(i, j, basis.o + a, basis.o + b) / basis.gaps[k];
        }

        DIIS<Eigen::VectorXd, 8, 2> diis;
        double previous = 0.;
        while (iteration < 100) {
            ++iteration;
            const auto residual = equations.evaluate(t);
            const double energy = equations.energy();
            norm = residual.norm();
            if (!std::isfinite(energy) || !std::isfinite(norm) || norm > 1.e5)
                throw std::runtime_error("CCSD iterations diverged");
            if (norm < 1.e-9 && std::abs(energy - previous) < 1.e-10) return energy;
            previous = energy;
            t -= residual.cwiseQuotient(basis.gaps);
            // Common scale keeps tiny residual inner products above the QR
            // threshold relative to the unit constraint in the DIIS equations.
            if (diis.AddValueAndError(t, 1.e4 * residual)) diis.Estimate(t);
        }
        throw std::runtime_error("CCSD did not converge in 100 iterations");
    }

}
