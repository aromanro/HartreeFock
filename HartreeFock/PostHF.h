#pragma once

#include "CISettings.h"
#include <array>
#include <memory>

namespace Spectral {
    class ElectronicSpectrum;
    struct ExcitationLimits;
}

namespace HartreeFock {
    class HartreeFockAlgorithm;

    // Stored in the options profile. Keep the legacy MP2 value at zero.
    enum class PostHFMethod { MP2 = 0, CCSD, CCSD_T, CIS, CISD, TDHF, EOMCCSD, EOMCCSDTaStar, FCI, CASCI, CASSCF };
    enum class CIScanQuantity { GroundTotal, Gap, ExcitedTotal };
    inline constexpr int maxPostHFRoot = 1024;

    constexpr bool ValidPostHFMethod(int value)
    {
        return value >= 0 && value <= static_cast<int>(PostHFMethod::CASSCF);
    }

    constexpr bool IsCI(PostHFMethod method)
    {
        return method == PostHFMethod::FCI || method == PostHFMethod::CASCI || method == PostHFMethod::CASSCF;
    }

    constexpr bool IsExcitation(PostHFMethod method)
    {
        return method >= PostHFMethod::CIS && method <= PostHFMethod::EOMCCSDTaStar;
    }

    constexpr const wchar_t* PostHFName(PostHFMethod method)
    {
        switch (method) {
        case PostHFMethod::MP2: return L"MP2";
        case PostHFMethod::CCSD: return L"CCSD";
        case PostHFMethod::CCSD_T: return L"CCSD(T)";
        case PostHFMethod::CIS: return L"CIS";
        case PostHFMethod::CISD: return L"CIS(D)";
        case PostHFMethod::TDHF: return L"TDHF";
        case PostHFMethod::EOMCCSD: return L"EOM-CCSD";
        case PostHFMethod::EOMCCSDTaStar: return L"EOM-CCSD(T)(a)*";
        case PostHFMethod::FCI: return L"FCI";
        case PostHFMethod::CASCI: return L"CASCI";
        case PostHFMethod::CASSCF: return L"CASSCF";
        default: return L"Unknown";
        }
    }

    struct CISize {
        std::size_t determinants, spinStates, workspaceLimit;
        int activeElectrons, activeOrbitals;
        bool excludesClosedShell;
    };

    // Validate before allocating any CI workspace. This uses the same orbital
    // partition and spin sector as the numerical adapters.
    CISize PreviewCI(PostHFMethod method, const CISettings& settings,
        int orbitals, int nAlpha, int nBeta);

    struct CISummary {
        CISize size{};
        double lowestHartree = 0., spinSquared = 0.;
        std::size_t workspaceEstimate = 0;
    };

    // One sequence per ordered geometry grid. Keep the two matched vectors
    // only until the next accepted point, and retain compact physical data.
    struct CISequencePoint {
        double lowerHartree, upperHartree, lowerSpinSquared, upperSpinSquared;
        std::array<double,3> dipole;
        int upperIndex; // energy-ordered index including the lowest state at 0
        double stateOverlap, activeOverlap, inactiveOverlap, gradientNorm, maxResidual;
    };

    class CISequence {
    public:
        CISequence();
        ~CISequence();
        double Calculate(HartreeFockAlgorithm&, PostHFMethod, int root,
            const CISettings&, CIScanQuantity);
        const std::vector<CISequencePoint>& Points() const { return points; }
    private:
        struct Frame;
        std::unique_ptr<Frame> previous;
        std::vector<CISequencePoint> points;
    };

    // Shared by absorption spectra and bond scans. Requires a converged reference.
    Spectral::ElectronicSpectrum PostHFSpectrum(HartreeFockAlgorithm& hf, PostHFMethod method,
        Spectral::ExcitationLimits limits, const CISettings& ci = {}, CISummary* summary = nullptr);

    // In Hartree. Ground-state methods return total energy. Excitation methods
    // return a vertical energy gap. Roots are one-based and include dark states.
    // CI scans select a quantity independently of the method. The root is
    // ignored for GroundTotal. ExcitedTotal reports the selected state's total.
    double PostHFScanEnergy(HartreeFockAlgorithm& hf, PostHFMethod method, int root = 1,
        const CISettings& ci = {}, CIScanQuantity quantity = CIScanQuantity::GroundTotal);
}
