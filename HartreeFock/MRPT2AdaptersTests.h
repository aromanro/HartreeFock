#pragma once

#include "CASSCFTests.h"
#include "MRPT2.h"
#include "PostHF.h"

inline void TestMRPT2Adapters(const Chemistry::Basis& basis)
{
    using namespace HartreeFock;
    using namespace CASSCFTests;
    using Q = CIScanQuantity;
    constexpr auto method = PostHFMethod::CASSCF;
    CISettings ci;
    ci.inactive = {0};
    ci.active = {1, 2};
    ci.weights = {1., 1.};
    ci.correction = MRPT2Method::StronglyContractedNEVPT2;

    const auto size = PreviewCI(method, ci, 6, 2, 2);
    check(size.ptPatterns == 29 && size.ptWorkspace > 0, "Invalid LiH PT2 preview");
    auto core = ci;
    core.frozenInactive = {0};
    check(PreviewCI(method, core, 6, 2, 2).ptPatterns == 9, "Frozen core left PT2 holes");

    // State-specific SC-NEVPT2 on independently optimized SA(2,2)
    // orbitals. Regenerate with tests/mrpt2_scan_reference.py.
    struct Point { double r, lower, upper, gap, strength; };
    const Point target[] = {
        {3.,   -.017124893969, -.014749185944, .131952020217, .078248523317},
        {3.05, -.017323626054, -.014857104642, .130404227182, .082307676539},
        {3.1,  -.017533130340, -.014972612341, .128805786671, .086518981076}
    };
    RestrictedHartreeFock hf;
    auto mol = LiH(basis);
    CISequence coarse, refined;
    for (int j = 0; j < 3; ++j) {
        const auto& t = target[j];
        mol = LiH(basis, t.r);
        runHF(hf, mol);
        const auto energy = hf.GetTotalEnergy();
        const auto gap = refined.Calculate(hf, method, 1, ci, Q::Gap);
        const auto& p = refined.Points().back();
        check(p.stateOverlap > .99 && p.upperIndex == 1 && p.lowerPT.parentColumn == 0 &&
            p.upperPT.parentColumn == 1 && p.upperPT.correctedIndex == 1 &&
            p.lowerHartree == p.lowerPT.parentHartree && p.upperHartree == p.upperPT.parentHartree &&
            std::abs(gap - t.gap) < 1.e-6 && std::abs(p.lowerPT.correctionHartree - t.lower) < 1.e-6 &&
            std::abs(p.upperPT.correctionHartree - t.upper) < 1.e-6 &&
            std::abs(2./3.*gap*p.dipole[2]*p.dipole[2] - t.strength) < 1.e-5 &&
            p.dipole[2] * refined.Points().front().dipole[2] > 0.,
            "Tracked LiH SC-NEVPT2 energies, identity or mixed dipole differ from PySCF");
        if (j != 1) {
            const auto upper = coarse.Calculate(hf, method, 1, ci, Q::ExcitedTotal);
            check(std::abs(upper - p.upperPT.totalHartree) < 1.e-6 &&
                std::abs(coarse.Points().back().lowerPT.totalHartree - p.lowerPT.totalHartree) < 1.e-6,
                "LiH PT2 scan changed on midpoint insertion");
        }
        if (!j) {
            bool cancelled = false, changed = false;
            hf.terminate = true;
            try { coarse.Calculate(hf, method, 1, ci, Q::Gap); }
            catch (const std::runtime_error&) { cancelled = true; }
            hf.terminate = false;
            try { coarse.Calculate(hf, method, 1, core, Q::Gap); }
            catch (const std::invalid_argument&) { changed = true; }
            check(cancelled && changed && coarse.Points().size() == 1,
                "Interrupted PT2 trial or changed core advanced the scan");
            CISequencePoint selected{};
            const auto untracked = PostHFScanEnergy(hf, method, 1, ci, Q::Gap, &selected);
            const auto ground = PostHFScanEnergy(hf, method, 0, ci);
            CISummary info;
            const auto spectrum = PostHFSpectrum(hf, method, {1, 0.}, ci, &info);
            check(info.parentCount == 3 && !info.limitedWindow && info.corrections.size() == 3 &&
                info.parentTransitions.size() == 2 && spectrum.reference.energyHartree == energy &&
                spectrum.transitions.size() == 1 && spectrum.transitions[0].upperState == 1 &&
                std::abs(spectrum.transitions[0].energy - t.gap) < 1.e-6 &&
                std::abs(spectrum.transitions[0].getOscillatorStrength() - t.strength) < 1.e-5 &&
                std::abs(info.parentTransitions[0].energy - .129576312192) < 1.e-6 &&
                std::abs(ground - p.lowerPT.totalHartree) < 1.e-6 &&
                std::abs(untracked - t.gap) < 1.e-6 &&
                std::abs(selected.upperPT.totalHartree - selected.lowerPT.totalHartree - untracked) < 1.e-12,
                "LiH energy-order scan, spectrum or correction metadata disagree");
        }
        check(hf.GetTotalEnergy() == energy, "PT2 scan changed the HF energy");
    }
    std::cout << "PT-8 LiH SA-CASSCF / SC-NEVPT2 scan, mixed dipoles and PySCF checks passed\n";

    mol = LiH(basis);
    runHF(hf, mol);
    const auto energy = hf.GetTotalEnergy();
    ci.weights = {1.};
    CIText::readCorrection(ci, 3, L"", 0, L"0");
    check(ci.correction == MRPT2Method::PartiallyContractedNEVPT2 &&
        std::abs(PostHFScanEnergy(hf, method, 0, ci, Q::GroundTotal) + 7.8819637901) < 1.e-7,
        "LiH PC-NEVPT2 settings or energy");
    ci.correction = MRPT2Method::SingleStateCASPT2;
    CISequencePoint pt{};
    const auto total = PostHFScanEnergy(hf, method, 0, ci, Q::GroundTotal, &pt);
    check(std::abs(total + 7.882311311738) < 1.e-6 &&
        std::abs(pt.lowerPT.correctionHartree + .001096968627) < 1.e-6 &&
        pt.lowerPT.retainedRank == 57 && pt.lowerPT.rawColumns >= pt.lowerPT.retainedRank,
        "LiH SS-CASPT2 scan lost the ground correction or metric rank");

    // Frozen-core and shift controls must reach the solver unchanged.
    const auto parent = CalculateCASCI(hf, valence());
    for (auto shift : {ShiftKind::Real, ShiftKind::SpectralImaginary}) {
        ci.frozenInactive = {0};
        ci.shift = shift;
        ci.shiftHartree = .2;
        MRPT2Options opts;
        opts.method = ci.correction;
        opts.frozenInactive = ci.frozenInactive;
        opts.shift = shift;
        opts.shiftHartree = .2;
        const auto expected = CalculateMRPT2(hf, parent, ParentMethod::CASCI, {}, opts).front();
        const auto scan = PostHFScanEnergy(hf, PostHFMethod::CASCI, 0, ci, Q::GroundTotal, &pt);
        check(expected.hylleraasHartree && std::abs(scan - expected.totalHartree) < 1.e-10 &&
            std::abs(*expected.hylleraasHartree - pt.lowerPT.correctionHartree) < 1.e-10 &&
            pt.lowerPT.intruder == expected.intruder && pt.lowerPT.retainedRank == expected.retainedRank &&
            std::abs(pt.lowerPT.referenceWeight - expected.referenceWeight) < 1.e-10,
            "CASPT2 adapters lost the frozen list, shift, estimator or diagnostics");
    }
    check(hf.GetTotalEnergy() == energy, "CASPT2 adapter changed the HF energy");
    std::cout << "PT-8 LiH CASPT2 scans and shifted energy checks passed\n";
}
