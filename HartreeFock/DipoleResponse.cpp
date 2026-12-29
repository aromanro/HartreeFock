#include "DipoleResponse.h"
#include "Relativity.h"
#include <limits>
#include <iomanip>
#include <locale>
#include <ostream>

namespace Spectral {
    DipoleResponse::DipoleResponse(double energy, double damping)
        : energyHartree(energy), dampingHartree(damping)
    {
        if (!std::isfinite(energy) || energy < 0. || !std::isfinite(damping) || damping < 0.)
            throw std::invalid_argument("Photon energy and damping must be finite and nonnegative.");
    }

    std::complex<double> DipoleResponse::isotropic() const
    {
        // Independent EOM moments can produce diagonal components of opposite
        // sign. Don't turn cancellation at zero trace into negative absorption.
        auto mean = alpha(0,0)/3. + alpha(1,1)/3. + alpha(2,2)/3.;
        if (mean.imag()<0. && -mean.imag() <= 8.*std::numeric_limits<double>::epsilon()*
            alpha.diagonal().imag().cwiseAbs().maxCoeff()) mean.imag(0.);
        return mean;
    }

    double DipoleResponse::crossSectionMb() const
    {
        // sigma = 4 pi omega Im(alpha_iso) / c in atomic units.
        constexpr double scale = 4. * M_PI * HartreeFock::fineStructureConstant * Bohr * Bohr * 100.;
        const double value = scale * energyHartree * isotropic().imag();
        if (!std::isfinite(value)) throw std::overflow_error("Nonfinite photoabsorption cross section.");
        return value;
    }

    DipoleSum::DipoleSum(const ElectronicSpectrum& spectrum)
    {
        terms.reserve(spectrum.transitions.size());
        for (const auto& t : spectrum.transitions) {
            const double strength = t.getSignedDipoleStrength();
            if (t.lowerState != 0 || !std::isfinite(t.energy) || t.energy <= 0. ||
                !std::isfinite(strength) || !std::isfinite(t.energy * strength))
                throw std::invalid_argument("Polarizability requires finite ground-state transitions with positive gaps.");
            // Match absorption's exclusion of negative EOM strengths, including
            // silent roundoff. Do not square one of the two EOM moments.
            if (strength < 0.) {
                if (t.hasNegativeEOMStrength()) ++negative;
                continue;
            }
            const auto& a = t.transitionDipole;
            const auto& b = t.reverseTransitionDipole ? *t.reverseTransitionDipole : a;
            const Eigen::Vector3d left(a.X,a.Y,a.Z), right(b.X,b.Y,b.Z);
            // Symmetric electric response for real transition moments.
            const Eigen::Matrix3d ab = left * right.transpose();
            if (!ab.allFinite()) throw std::invalid_argument("Invalid transition dipole product.");
            if (!ab.isZero(0.)) terms.push_back({t.energy, .5 * ab + .5 * ab.transpose()});
        }
    }

    DipoleResponse DipoleSum::evaluate(double energy, double damping, const std::atomic_bool* cancel) const
    {
        DipoleResponse result(energy,damping);
        if (cancel && *cancel) throw std::runtime_error("Polarizability calculation canceled.");
        for (const auto& t : terms) {
            if (cancel && *cancel) throw std::runtime_error("Polarizability calculation canceled.");
            if (damping == 0. && std::abs(t.gap - energy) <= 32. * std::numeric_limits<double>::epsilon() * t.gap)
                throw std::domain_error("Undamped polarizability at a resonance. Choose another energy or add damping.");
            // Keep both the resonant and antiresonant poles, factoring the
            // difference of squares for accuracy close to a narrow resonance.
            const std::complex<double> denominator((t.gap-energy)*(t.gap+energy)+damping*damping,
                -2.*energy*damping);
            if (!std::isfinite(denominator.real()) || !std::isfinite(denominator.imag()))
                throw std::overflow_error("Dipole response frequency is out of range.");
            const auto factor = 2.*t.gap/denominator;
            result.alpha += factor * t.residue;
        }
        if (!result.alpha.allFinite()) throw std::overflow_error("Nonfinite polarizability.");
        return result;
    }

    void DipoleGrid::validate() const
    {
        if (count < 1 || count > 100001)
            throw std::invalid_argument("Enter 1 to 100001 scan points.");
        if (!std::isfinite(first) || first < 0. || !std::isfinite(last) ||
            (count == 1 ? first != last : last <= first))
            throw std::invalid_argument("Use increasing nonnegative bounds, or equal bounds for a single point.");
        if (unit == SpectrumUnit::Nanometer && first == 0.)
            throw std::invalid_argument("Vacuum wavelengths must be positive.");
        if (!std::isfinite(dampingEV) || dampingEV < 0. || (dampingEV > 0. && dampingEV/Hartree == 0.))
            throw std::invalid_argument("Damping must be finite and nonnegative.");
        // Adjacent endpoints alone cannot detect rounding collisions inside
        // the interval. Check both the displayed and the actual solver grid.
        double previousX=0., previousEnergy=0.;
        for (int i=0; i<count; ++i) {
            const double x=axis(i), energy=hartree(i);
            if (!std::isfinite(energy*Hartree) || (x>0. && energy==0.) ||
                (i && (x<=previousX || (unit==SpectrumUnit::Nanometer ?
                    energy>=previousEnergy : energy<=previousEnergy))))
                throw std::invalid_argument("The requested scan exceeds numerical precision. Widen the range or use fewer points.");
            previousX=x;
            previousEnergy=energy;
        }
    }

    double DipoleGrid::axis(int index) const
    {
        if (index < 0 || index >= count) throw std::out_of_range("Invalid dipole scan point.");
        if (index == count-1) return last;
        return first + (last-first)*(double(index)/(count-1));
    }

    double DipoleGrid::hartree(int index) const
    {
        const double x=axis(index);
        if (unit==SpectrumUnit::HartreeEnergy) return x;
        // A response value is an observable at one frequency, not a density
        // per unit of the abscissa. No Jacobian in wavelength coordinates.
        return SpectrumRange{x,x}.toEV(unit).lower / Hartree;
    }

    void DipoleScan::writeCSV(std::ostream& out, const std::string& calculation) const
    {
        grid.validate();
        if (samples.size() != static_cast<std::size_t>(grid.count))
            throw std::invalid_argument("Incomplete dipole scan.");
        constexpr const char* units[]={"eV","nm","cm^-1","THz","Hartree"};
        out.imbue(std::locale::classic());
        out << std::defaultfloat << std::setprecision(17) << "kind,axis,unit,energy_eV,damping_eV,Re_iso_au,Im_iso_au,cross_section_Mb";
        for (char i : std::string("xyz")) for (char j : std::string("xyz"))
            out << ",Re_" << i << j << "_au,Im_" << i << j << "_au";
        if (!calculation.empty()) out << ",calculation";
        auto values=[&](const DipoleResponse& p) {
            out << ',' << p.energyHartree*Hartree << ',' << p.dampingHartree*Hartree
                << ',' << p.isotropic().real() << ',' << p.isotropic().imag() << ',' << p.crossSectionMb();
            for (int i=0; i<3; ++i) for (int j=0; j<3; ++j)
                out << ',' << p.alpha(i,j).real() << ',' << p.alpha(i,j).imag();
            if (!calculation.empty()) out << ',' << std::quoted(calculation,'"','"');
        };
        out << "\nstatic,0,eV";
        values(staticResponse);
        for (int i=0; i<grid.count; ++i) {
            out << "\nscan," << grid.axis(i) << ',' << units[static_cast<int>(grid.unit)];
            values(samples[i]);
        }
        out << '\n';
        if (!out) throw std::runtime_error("Unable to write the dipole response.");
    }
}
