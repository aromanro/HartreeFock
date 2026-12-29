#pragma once

#include "ElectronicSpectrum.h"
#include <Eigen/Core>
#include <complex>
#include <iosfwd>

namespace Spectral {
    // Photon energies in hartree, electronic dipole polarizabilities in a0^3.
    struct DipoleResponse {
        double energyHartree = 0.;
        double dampingHartree = 0.; // imaginary frequency shift, not FWHM
        Eigen::Matrix3cd alpha = Eigen::Matrix3cd::Zero();
        std::complex<double> isotropic() const;
        double crossSectionMb() const; // isotropic, 1 megabarn = 10^-18 cm^2
        DipoleResponse(double energy = 0., double damping = 0.);
    };

    // Ground-state response of the supplied transitions, without a display
    // threshold or line grouping. State selection remains the caller's choice.
    class DipoleSum {
    public:
        explicit DipoleSum(const ElectronicSpectrum& spectrum);
        std::size_t negativeCount() const { return negative; }
        DipoleResponse evaluate(double energyHartree = 0., double dampingHartree = 0.,
            const std::atomic_bool* cancel = nullptr) const;
    private:
        struct Term {
            double gap;
            Eigen::Matrix3d residue;
        };
        std::vector<Term> terms;
        std::size_t negative = 0;
    };

    struct DipoleGrid {
        SpectrumUnit unit = SpectrumUnit::ElectronVolt;
        double first = 0., last = 20.;
        int count = 401;
        double dampingEV = .1;
        void validate() const;
        double axis(int index) const;
        double hartree(int index) const;
    };

    // The undamped static result is separate even when the grid starts at zero.
    struct DipoleScan {
        DipoleGrid grid;
        DipoleResponse staticResponse;
        std::vector<DipoleResponse> samples;
        // Optional provenance is included as the last column on each row.
        void writeCSV(std::ostream& out, const std::string& calculation = {}) const;

        template<class Solver>
        static DipoleScan calculate(const DipoleGrid& grid, const Solver& solver,
            const std::atomic_bool* cancel = nullptr)
        {
            grid.validate();
            DipoleScan scan;
            scan.grid = grid;
            scan.staticResponse = solver.evaluate(0.,0.,cancel);
            scan.samples.reserve(grid.count);
            for (int i=0; i<grid.count; ++i) {
                auto p = solver.evaluate(grid.hartree(i),grid.dampingEV/Hartree,cancel);
                p.crossSectionMb(); // reject overflow before publishing a partial scan
                scan.samples.push_back(p);
            }
            return scan;
        }
    };
}
