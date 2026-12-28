#pragma once

#include "PostHF.h"
#include "RestrictedConfigurationIInteractionSingles.h"
#include "UnrestrictedConfigurationInteractionSingles.h"
#include "EOMCCSD.h"

#include <cmath>
#include <stdexcept>

inline void checkPostHFScan(Systems::Molecule& h2)
{
    using namespace HartreeFock;
    using M = PostHFMethod;
    static_assert(static_cast<int>(M::MP2) == 0);
    static_assert(!ValidPostHFMethod(-1) && !ValidPostHFMethod(8));
    auto close = [](double a, double b) {
        if (!(std::abs(a - b) < 1.e-8)) throw std::runtime_error("Wrong energy in post-HF scan");
    };
    auto reject = [](auto action) {
        try { action(); }
        catch (const std::invalid_argument&) { return; }
        catch (const std::runtime_error&) { return; }
        throw std::runtime_error("Post-HF scan accepted an invalid state or reference");
    };

    RestrictedHartreeFock rhf;
    UnrestrictedHartreeFock uhf;
    uhf.addAsymmetry = false;
    auto reference = [&](HartreeFockAlgorithm& hf) {
        hf.normalIterAfterDIIS = 0;
        hf.Init(&h2);
        reject([&] { PostHFScanEnergy(hf, M::CCSD); });
        const double ground = hf.Calculate();
        close(PostHFScanEnergy(hf, M::MP2), ground + hf.CalculateMp2Energy());
        close(PostHFScanEnergy(hf, M::CCSD), -1.13727594);
        close(PostHFScanEnergy(hf, M::CCSD_T), -1.13727594);
        close(hf.GetTotalEnergy(), ground);
        reject([&] { PostHFScanEnergy(hf, M::TDHF, 0); });
        reject([&] { PostHFScanEnergy(hf, M::CIS, maxPostHFRoot + 1); });
        reject([&] { PostHFScanEnergy(hf, static_cast<M>(-1)); });
        reject([&] { PostHFSpectrum(hf, M::MP2, {}); });
        hf.terminate = true;
        reject([&] { PostHFScanEnergy(hf, M::MP2); });
        hf.terminate = false;
    };
    reference(rhf);
    reference(uhf);
    RestrictedConfigurationIInteractionSingles singlet(&rhf);
    if (!singlet.Init()) throw std::runtime_error("H2 CIS setup failed");
    UnrestrictedConfigurationInteractionSingles unrestricted(uhf);
    auto compare = [&](M method, const Spectral::ElectronicSpectrum& r, const Spectral::ElectronicSpectrum& u) {
        if (r.transitions.empty() || u.transitions.size() < 2)
            throw std::runtime_error("Missing H2 excitation levels");
        close(PostHFScanEnergy(rhf, method, 1), r.transitions.front().energy);
        reject([&] { PostHFScanEnergy(rhf, method, 20); });
        // The UHF scan must count the dark triplet as well as the singlet.
        for (const auto& line : u.transitions) {
            if (line.upperState > 2) continue;
            close(PostHFScanEnergy(uhf, method, line.upperState), line.energy);
        }
    };
    compare(M::CIS, singlet.getSingletCISSpectrum(), unrestricted.getUCISSpectrum());
    compare(M::CISD, singlet.getSingletCISDSpectrum(), unrestricted.getUCISDSpectrum());
    compare(M::TDHF, singlet.getSingletTDHFSpectrum(), unrestricted.getUTDHFSpectrum());
    compare(M::EOMCCSD, EOMCCSD(rhf).spectrum(), EOMCCSD(uhf).spectrum());
    compare(M::EOMCCSDTaStar, EOMCCSD(rhf).spectrum({}, true), EOMCCSD(uhf).spectrum({}, true));
}
