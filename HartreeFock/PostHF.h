#pragma once

#include "CISettings.h"
#include "ElectronicTransition.h"
#include <array>
#include <memory>

namespace Spectral {
    class ElectronicSpectrum;
    struct ExcitationLimits;
}

namespace HartreeFock {
    class HartreeFockAlgorithm;
    struct CIResult;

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

    // The FCI choice leaves the user's CAS settings dormant.
    inline bool CorrectCAS(PostHFMethod method, const CISettings& ci)
    {
        return (method == PostHFMethod::CASCI || method == PostHFMethod::CASSCF) &&
            ci.correction != MRPT2Method::None;
    }

    // Compare the physical parent and correction. Workspace limits and inactive
    // CAS controls on an FCI calculation do not identify a different state.
    bool SameCISurface(PostHFMethod, const CISettings&, const CISettings&);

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
        std::size_t ptPatterns = 0, ptWorkspace = 0;
    };

    // Validate before allocating any CI workspace. This uses the same orbital
    // partition and spin sector as the numerical adapters.
    CISize PreviewCI(PostHFMethod method, const CISettings& settings,
        int orbitals, int nAlpha, int nBeta);

    // -1 means the entire spin sector, 0 means the lowest state only.
    // A positive count is padded before applying corrections. A degenerate
    // group at the edge may extend this window at run time.
    std::size_t CASParentCount(PostHFMethod method, const CISettings& settings,
        std::size_t spinStates, int excitations);

    struct CICorrection {
        int parentColumn = 0, sectorRoot = 0, correctedIndex = 0;
        double parentHartree = 0., correctionHartree = 0., totalHartree = 0.;
        double referenceWeight = 1., residual = 0.;
        std::size_t retainedRank = 0, rawColumns = 0;
        bool intruder = false;
        std::optional<double> closestDenominator;
    };

    struct CISummary {
        CISize size{};
        double lowestHartree = 0., spinSquared = 0.;
        std::size_t workspaceEstimate = 0;
        // The parent energies, signed moments and original state indices
        // survive sorting. If PT2 changes the lowest parent, the output
        // spectrum exchanges its label and population with state zero.
        std::vector<CICorrection> corrections;
        std::vector<Spectral::ElectronicTransition> parentTransitions;
        std::size_t parentCount = 0;
        bool limitedWindow = false;
    };

    Spectral::ElectronicSpectrum CorrectedCASLines(const Spectral::ElectronicSpectrum& parent,
        const std::vector<CICorrection>& corrections, Spectral::ExcitationLimits limits);

    // One sequence per ordered geometry grid. Keep the two matched vectors
    // only until the next accepted point, and retain compact physical data.
    struct CISequencePoint {
        double lowerHartree, upperHartree, lowerSpinSquared, upperSpinSquared;
        std::array<double,3> dipole;
        int upperIndex; // energy-ordered index including the lowest state at 0
        double stateOverlap, activeOverlap, inactiveOverlap, gradientNorm, maxResidual;
        // lowerHartree and upperHartree remain the original CAS totals.
        CICorrection lowerPT, upperPT;
        bool limitedWindow = false;
    };

    // Raw spin-free roots in energy order, before line selection or PT2.
    // count includes the lowest state. Zero requests the entire spin sector.
    CIResult CalculateCIParents(HartreeFockAlgorithm&, PostHFMethod, const CISettings&, int count);

    // A snapshot stores only the lowest state and (when requested) the matched
    // excited state. Displacements from one snapshot are independent.
    struct CIFrame;
    struct CITrial {
        std::shared_ptr<const CIFrame> anchor;
        CISequencePoint point{};
        double totalHartree = 0., gapHartree = 0.;
        const CIResult& states() const;
    };
    // Use root zero to follow the lowest state alone.
    CITrial EvaluateCITrial(HartreeFockAlgorithm&, PostHFMethod, int root, const CISettings&,
        const std::shared_ptr<const CIFrame>& accepted = {}, bool requireIsolated = true);

    class CISequence {
    public:
        CISequence();
        ~CISequence();
        double Calculate(HartreeFockAlgorithm&, PostHFMethod, int root,
            const CISettings&, CIScanQuantity);
        const std::vector<CISequencePoint>& Points() const { return points; }
    private:
        std::shared_ptr<const CIFrame> previous;
        std::vector<CISequencePoint> points;
    };

    // Shared by absorption spectra and bond scans. Requires a converged reference.
    Spectral::ElectronicSpectrum PostHFSpectrum(HartreeFockAlgorithm& hf, PostHFMethod method,
        Spectral::ExcitationLimits limits, const CISettings& ci = {}, CISummary* summary = nullptr);

    // Default nuclear mass in u from the neutral isotope table, subtracting
    // Z electrons and neglecting the electronic binding mass.
    double AtomicNuclearMassU(unsigned int Z);

    // Isolated field-free one-electron atom or ion. Apply nonrelativistic
    // Coulomb scaling to excitation energies and internal electric dipoles.
    // The energy cutoff and CI energies use the finite-mass frame. The
    // captured HF reference still describes the original clamped calculation.
    Spectral::ElectronicSpectrum OneElectronAtomicSpectrum(HartreeFockAlgorithm& hf, PostHFMethod method,
        Spectral::ExcitationLimits limits, double nuclearMassU, const CISettings& ci = {},
        CISummary* summary = nullptr);

    // In Hartree. Ground-state methods return total energy. Excitation methods
    // return a vertical energy gap. Roots are one-based and include dark states.
    // CI scans select a quantity independently of the method. The root is
    // ignored for GroundTotal. ExcitedTotal reports the selected state's total.
    double PostHFScanEnergy(HartreeFockAlgorithm& hf, PostHFMethod method, int root = 1,
        const CISettings& ci = {}, CIScanQuantity quantity = CIScanQuantity::GroundTotal,
        CISequencePoint* correctedPoint = nullptr);
}
