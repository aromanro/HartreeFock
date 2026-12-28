#pragma once

namespace Spectral {
    class ElectronicSpectrum;
    struct ExcitationLimits;
}

namespace HartreeFock {
    class HartreeFockAlgorithm;

    // Stored in the options profile. Keep the legacy MP2 value at zero.
    enum class PostHFMethod { MP2 = 0, CCSD, CCSD_T, CIS, CISD, TDHF, EOMCCSD, EOMCCSDTaStar };
    inline constexpr int maxPostHFRoot = 1024;

    constexpr bool ValidPostHFMethod(int value)
    {
        return value >= 0 && value <= static_cast<int>(PostHFMethod::EOMCCSDTaStar);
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
        default: return L"Unknown";
        }
    }

    // Shared by absorption spectra and bond scans. Requires a converged reference.
    Spectral::ElectronicSpectrum PostHFSpectrum(HartreeFockAlgorithm& hf,
        PostHFMethod method, Spectral::ExcitationLimits limits);

    // In Hartree. Ground-state methods return total energy. Excitation methods
    // return a vertical energy gap. Roots are one-based and include dark states.
    double PostHFScanEnergy(HartreeFockAlgorithm& hf, PostHFMethod method, int root = 1);
}
