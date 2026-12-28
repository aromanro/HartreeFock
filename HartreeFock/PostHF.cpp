#include "PostHF.h"
#include "EOMCCSD.h"
#include "RestrictedConfigurationIInteractionSingles.h"
#include "UnrestrictedConfigurationInteractionSingles.h"

#include <cmath>
#include <stdexcept>
#include <type_traits>

namespace HartreeFock {
    namespace {
        template<class Compute>
        auto withReference(HartreeFockAlgorithm& hf, Compute compute)
        {
            if (hf.terminate) throw std::runtime_error("Post-HF calculation cancelled");
            if (!hf.converged || !std::isfinite(hf.GetTotalEnergy()))
                throw std::runtime_error("Post-HF requires a converged Hartree-Fock reference.");
            if (auto* rhf = dynamic_cast<RestrictedHartreeFock*>(&hf)) return compute(*rhf);
            if (auto* uhf = dynamic_cast<UnrestrictedHartreeFock*>(&hf)) return compute(*uhf);
            throw std::invalid_argument("Unsupported HF reference.");
        }

        template<class HF>
        Spectral::ElectronicSpectrum spectrum(HF& hf, PostHFMethod method, Spectral::ExcitationLimits limits)
        {
            if (method == PostHFMethod::EOMCCSD || method == PostHFMethod::EOMCCSDTaStar)
                return EOMCCSD(hf).spectrum(limits, method == PostHFMethod::EOMCCSDTaStar);

            if constexpr (std::is_same_v<HF, RestrictedHartreeFock>) {
                RestrictedConfigurationIInteractionSingles cis(&hf);
                if (!cis.Init()) throw std::runtime_error("RHF CIS setup failed.");
                if (method == PostHFMethod::CIS) return cis.getSingletCISSpectrum(limits);
                if (method == PostHFMethod::CISD) return cis.getSingletCISDSpectrum(limits);
                if (method == PostHFMethod::TDHF) return cis.getSingletTDHFSpectrum(limits);
            } else {
                UnrestrictedConfigurationInteractionSingles cis(hf);
                if (method == PostHFMethod::CIS) return cis.getUCISSpectrum(nullptr, limits);
                if (method == PostHFMethod::CISD) return cis.getUCISDSpectrum(nullptr, limits);
                if (method == PostHFMethod::TDHF) return cis.getUTDHFSpectrum(limits);
            }
            throw std::invalid_argument("Unsupported excitation method.");
        }

        template<class HF>
        double scanEnergy(HF& hf, PostHFMethod method, int root)
        {
            const double ground = hf.GetTotalEnergy();
            switch (method) {
            case PostHFMethod::MP2:
                return ground + hf.CalculateMp2Energy();
            case PostHFMethod::CCSD:
            case PostHFMethod::CCSD_T: {
                SpinOrbitalCCSD cc(hf);
                const double energy = ground + cc.solve();
                return method == PostHFMethod::CCSD_T ? energy + cc.triplesCorrection() : energy;
            }
            case PostHFMethod::CIS:
            case PostHFMethod::TDHF: {
                auto lines = spectrum(hf, method, {root, 0.}).transitions;
                if (lines.size() != static_cast<size_t>(root))
                    throw std::runtime_error("Requested excitation root is unavailable. Try a lower root.");
                return lines.back().energy;
            }
            case PostHFMethod::CISD:
                if constexpr (std::is_same_v<HF, RestrictedHartreeFock>) {
                    RestrictedConfigurationIInteractionSingles cis(&hf);
                    if (!cis.Init()) throw std::runtime_error("RHF CIS setup failed.");
                    return cis.getSingletCISDEnergy(root);
                } else {
                    return UnrestrictedConfigurationInteractionSingles(hf).getUCISDEnergy(root);
                }
            case PostHFMethod::EOMCCSD:
            case PostHFMethod::EOMCCSDTaStar:
                return EOMCCSD(hf).excitationEnergy(root, method == PostHFMethod::EOMCCSDTaStar);
            default:
                throw std::invalid_argument("Unsupported post-HF method.");
            }
        }
    }

    Spectral::ElectronicSpectrum PostHFSpectrum(HartreeFockAlgorithm& hf,
        PostHFMethod method, Spectral::ExcitationLimits limits)
    {
        if (!IsExcitation(method)) throw std::invalid_argument("Expected an excitation method.");
        limits.validate();
        return withReference(hf, [&](auto& ref) { return spectrum(ref, method, limits); });
    }

    double PostHFScanEnergy(HartreeFockAlgorithm& hf, PostHFMethod method, int root)
    {
        if (IsExcitation(method) && (root < 1 || root > maxPostHFRoot))
            throw std::invalid_argument("Choose an excitation root from 1 to 1024.");
        const double energy = withReference(hf, [&](auto& ref) { return scanEnergy(ref, method, root); });
        if (hf.terminate) throw std::runtime_error("Post-HF calculation cancelled");
        if (!std::isfinite(energy) || (IsExcitation(method) && energy <= 0.))
            throw std::runtime_error("Invalid post-HF energy. Check the HF reference and selected state.");
        return energy;
    }
}
