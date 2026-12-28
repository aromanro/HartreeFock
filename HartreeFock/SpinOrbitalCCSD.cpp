#include "SpinOrbitalCCSD.h"
#include "CCTriples.h"

#include <list>
#include "DIIS.h"
#include <cmath>
#include <stdexcept>

namespace HartreeFock {

    SpinOrbitalCCSD::SpinOrbitalCCSD(RestrictedHartreeFock& hf) : basis(hf), equations(basis) {}
    SpinOrbitalCCSD::SpinOrbitalCCSD(UnrestrictedHartreeFock& hf) : basis(hf), equations(basis) {}

    double SpinOrbitalCCSD::solve()
    {
        converged = false;
        basis.check();
        t.setZero(basis.size());
        iteration = 0;
        norm = 0.;
        if (!basis.size()) {
            converged = true;
            return 0.;
        }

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
            if (norm < 1.e-9 && std::abs(energy - previous) < 1.e-10) {
                converged = true;
                return energy;
            }
            previous = energy;
            t -= residual.cwiseQuotient(basis.gaps);
            // Common scale keeps tiny residual inner products above the QR
            // threshold relative to the unit constraint in the DIIS equations.
            if (diis.AddValueAndError(t, 1.e4 * residual)) diis.Estimate(t);
        }
        throw std::runtime_error("CCSD did not converge in 100 iterations");
    }

    double SpinOrbitalCCSD::triplesCorrection() const
    {
        using namespace EOM::triples_detail;
        basis.check();
        if (!converged) throw std::logic_error("CCSD(T) requires converged CCSD amplitudes");
        if (basis.o < 3 || basis.v < 3) return 0.;

        // Canonical spin-orbital CCSD(T), as in RestrictedCCSD::TEnergy.
        // Each determinant occurs once, absorbing the 1/(3!)^2 factor.
        // The gap is virtual minus occupied, hence the minus sign.
        double correction = 0.;
        forTriples(basis, [&](const Splits& holes, const Splits& particles, double gap) {
            if (!std::isfinite(gap) || gap < 1.e-10)
                throw std::runtime_error("Invalid CCSD(T) triples denominator");
            const double connected = connectedMoment(basis, t, holes, particles);
            if (connected == 0.) return;
            double disconnected = 0.;
            for (const auto& h : holes)
                for (const auto& p : particles)
                    disconnected += singlesTerm(basis, t, h, p);
            correction -= connected * (connected + disconnected) / gap;
        });
        basis.check();
        if (!std::isfinite(correction)) throw std::runtime_error("Invalid CCSD(T) correction");
        return correction;
    }

}
