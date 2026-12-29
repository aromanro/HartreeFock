#pragma once

#include "PostHF.h"
#include "RestrictedConfigurationIInteractionSingles.h"
#include "UnrestrictedConfigurationInteractionSingles.h"
#include "EOMCCSD.h"

#include <cmath>
#include <stdexcept>

inline void checkCIAdapters(HartreeFock::HartreeFockAlgorithm& hf)
{
    using namespace HartreeFock;
    using M = PostHFMethod;
    using Q = CIScanQuantity;
    auto require = [](bool valid, const char* message) {
        if (!valid) throw std::runtime_error(message);
    };
    auto close = [&](double value, double expected) {
        require(std::abs(value - expected) < 1.e-8, "Unexpected CI scan or absorption result");
    };
    auto reject = [](auto action) {
        try { action(); }
        catch (const std::invalid_argument&) { return; }
        catch (const std::runtime_error&) { return; }
        throw std::runtime_error("CI adapter accepted an invalid request");
    };

    CISettings ci;
    ci.active = CIText::orbitals(L" 2, 1 ");
    ci.weights = CIText::weights(L"0.3, 0.7");
    ci.workspaceMiB = 16;
    require(ci.active == std::vector<int>{1,0} &&
        CIText::orbitals(CIText::format(ci.active, 1)) == ci.active &&
        CIText::weights(CIText::format(ci.weights, 0)) == ci.weights, "CI profile round trip changed the active space");
    for (int spin : {CISettings::minimumSpin, CISettings::allSpins, 0, 3})
        require(CIText::spin(CIText::spin(spin)) == spin, "CI profile changed the spin");
    for (const auto* bad : {L"0", L"1,1", L"-1", L"1.0", L"3,", L"1,,3", L"2147483648"})
        reject([&] { CIText::orbitals(bad); });
    for (const auto* bad : {L"", L"0,0", L"-0.2, 1", L"nan", L"inf", L"1.0, x"})
        reject([&] { CIText::weights(bad); });
    reject([] { CIText::spin(L"singlet"); });

    // Both profile sections and the setup dialog use these conversions.
    CISettings pt;
    pt.inactive = {0, 1};
    pt.active = {2, 3};
    pt.frozen = {3};
    CIText::readCorrection(pt, 0, L"", 0, L"0");
    require(pt.correction == MRPT2Method::None, "Legacy profile enabled a correction");
    CIText::readCorrection(pt, 1, L"1", 0, L"0");
    require(pt.correction == MRPT2Method::StronglyContractedNEVPT2 &&
        pt.frozen == std::vector<int>{3} && pt.frozenInactive == std::vector<int>{0},
        "Fixed orbitals incorrectly changed the correlated core");
    for (auto shift : {ShiftKind::Real, ShiftKind::SpectralImaginary}) {
        const double amount = .12784291503;
        CIText::readCorrection(pt, static_cast<int>(MRPT2Method::SingleStateCASPT2),
            CIText::format(pt.frozenInactive, 1), static_cast<int>(shift), CIText::format<double>({amount}, 0));
        require(pt.shift == shift && pt.shiftHartree == amount && pt.correction == MRPT2Method::SingleStateCASPT2,
            "CASPT2 shift profile round trip changed the Hamiltonian");
    }
    for (const auto* bad : {L"0", L"-1", L"nan", L"1.0x"})
        reject([&] { CIText::readCorrection(pt, 2, L"", 1, bad); });
    reject([&] { CIText::readCorrection(pt, 1, L"", 1, L".2"); });
    reject([&] { CIText::readCorrection(pt, 2, L"3", 0, L"0"); });
    reject([&] { CIText::readCorrection(pt, 2, L"1,1", 0, L"0"); });
    reject([&] { CIText::readCorrection(pt, 99, L"", 0, L"0"); });
    require(CASParentCount(M::CASCI, ci, 5, 1) == 5 && CASParentCount(M::CASCI, ci, 30, 2) == 5 &&
        CASParentCount(M::CASCI, ci, 30, -1) == 30, "Invalid PT2 parent window");

    Spectral::ElectronicSpectrum bare;
    bare.populations = {.8, .15, .05};
    bare.transitions.resize(2);
    bare.transitions[0].energy = .1;
    bare.transitions[0].transitionDipole = {};
    bare.transitions[1].energy = .11;
    bare.transitions[1].transitionDipole = {0., 0., -2.};
    bare.transitions[1].upperState = 2;
    std::vector<CICorrection> corrected(3);
    for (int j = 0; j < 3; ++j) corrected[j].parentColumn = j;
    corrected[0].totalHartree = -10.02;
    corrected[1].totalHartree = -9.91;
    corrected[2].totalHartree = -9.93;
    const auto first = CorrectedCASLines(bare, corrected, {1, .10 * Hartree});
    require(first.transitions.size() == 1 && first.transitions[0].upperState == 2 &&
        first.transitions[0].transitionDipole.Z == -2. && bare.transitions[0].energy == .1 &&
        bare.transitions[1].energy == .11, "PT2 sorted or filtered the parent before correcting");
    close(first.transitions[0].energy, .09);
    close(first.getAbsorptionWeight(first.transitions[0]), .8 * (2./3.) * .09 * 4.);
    close(first.getPopulation(first.transitions[0].upperState), .05);
    const auto both = CorrectedCASLines(bare, corrected, {});
    require(both.transitions.size() == 2 && both.transitions[1].upperState == 1 &&
        both.transitions[1].getOscillatorStrength() == 0., "PT2 discarded a dark line");
    corrected[1].totalHartree = -10.03;
    reject([&] { CorrectedCASLines(bare, corrected, {}); });

    const auto size = PreviewCI(M::CASCI, ci, 2, 1, 1);
    require(size.determinants == 4 && size.spinStates == 3 && size.activeElectrons == 2 && size.activeOrbitals == 2 &&
        size.workspaceLimit == 16 * 1024 * 1024 && !size.excludesClosedShell, "Wrong CI resource preview");
    auto core = ci;
    core.active = {1,3};
    core.inactive = {0};
    const auto cas = PreviewCI(M::CASCI, core, 5, 2, 2);
    require(cas.determinants == 4 && !cas.excludesClosedShell, "Wrong CAS inactive population");
    core.active = {2,3};
    require(PreviewCI(M::CASCI, core, 5, 2, 2).excludesClosedShell, "Missed excluded RHF determinant");
    core.frozen = {5};
    reject([&] { PreviewCI(M::CASSCF, core, 5, 2, 2); });
    core.active = {0,2};
    reject([&] { PreviewCI(M::CASCI, core, 5, 2, 2); });
    reject([&] { PreviewCI(M::CASCI, {}, 2, 1, 1); });

    const double parent = hf.GetTotalEnergy();
    const double ground = PostHFScanEnergy(hf, M::FCI);
    close(ground, -1.13727594);
    for (M method : {M::FCI, M::CASCI, M::CASSCF}) {
        close(PostHFScanEnergy(hf, method, 0, ci), ground);
        close(PostHFScanEnergy(hf, method, 1, ci, Q::Gap), .9679842027063);
        close(PostHFScanEnergy(hf, method, 2, ci, Q::ExcitedTotal), ground + 1.618414024389);
        CISummary info;
        const auto all = PostHFSpectrum(hf, method, {}, ci, &info);
        require(info.size.determinants == 4 && info.workspaceEstimate > 0 && all.transitions.size() == 2,
            "Missing CI roots or workspace information");
        close(info.lowestHartree, ground);
        close(info.spinSquared, 0.);
        close(all.transitions[0].getOscillatorStrength(), .868139037965);
        close(all.transitions[1].energy, 1.618414024389);
        require(all.transitions[1].getOscillatorStrength() < 1.e-12 &&
            all.transitions[1].upperState == 2 && all.getPopulation(0) == 1., "Lost a dark CI root");
        require(PostHFSpectrum(hf, method, {1, 0.}, ci).transitions.size() == 1 &&
            PostHFSpectrum(hf, method, {0, 30.}, ci).transitions.size() == 1 &&
            PostHFSpectrum(hf, method, {2, 10.}, ci).transitions.empty(), "CI spectrum limits failed");
        close(hf.GetTotalEnergy(), parent);
    }
    ci.twiceSpin = CISettings::allSpins;
    const auto triplet = PostHFSpectrum(hf, M::FCI, {1, 0.}, ci).transitions;
    require(triplet.size() == 1 && triplet[0].getOscillatorStrength() < 1.e-12 &&
        triplet[0].energy < .9679, "All-spin count skipped the H2 triplet");
    close(PostHFScanEnergy(hf, M::FCI, 1, ci, Q::Gap), triplet[0].energy);
    ci.twiceSpin = 2;
    close(PostHFScanEnergy(hf, M::FCI, 0, ci), ground + triplet[0].energy);
    reject([&] { PreviewCI(M::CASSCF, ci, 2, 1, 1); });
    ci.twiceSpin = 1;
    reject([&] { PostHFSpectrum(hf, M::FCI, {}, ci); });
    reject([&] { PostHFScanEnergy(hf, M::FCI, 0, {}, Q::Gap); });
    reject([&] { PostHFScanEnergy(hf, M::FCI, 3, {}, Q::ExcitedTotal); });
    reject([&] { PostHFScanEnergy(hf, M::FCI, maxPostHFRoot + 1, {}, Q::Gap); });
    reject([&] { PostHFSpectrum(hf, M::FCI, {-1, 0.}); });
    hf.terminate = true;
    reject([&] { PostHFScanEnergy(hf, M::FCI); });
    reject([&] { PostHFSpectrum(hf, M::FCI, {}); });
    hf.terminate = false;
    close(hf.GetTotalEnergy(), parent);
}

inline void checkPostHFScan(Systems::Molecule& h2)
{
    using namespace HartreeFock;
    using M = PostHFMethod;
    static_assert(static_cast<int>(M::MP2) == 0);
    static_assert(!ValidPostHFMethod(-1) && !ValidPostHFMethod(11));
    static_assert(static_cast<int>(M::EOMCCSDTaStar) == 7 && ValidPostHFMethod(8));
    static_assert(IsCI(M::FCI) && IsCI(M::CASCI) && IsCI(M::CASSCF) && !IsCI(M::CISD));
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
        checkCIAdapters(hf);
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
