#pragma once

#include "Basis.h"
#include "PostHF.h"
#include "RestrictedHartreeFock.h"
#include "SpinOrbitalCCSD.h"
#include "UnrestrictedHartreeFock.h"

#include <cmath>
#include <stdexcept>

inline void checkGroundTriples(const Chemistry::Basis& basis)
{
    using namespace HartreeFock;
    if (!basis.Supports(1, 3)) throw std::runtime_error("Missing H or Li STO-3G functions");
    const auto h = *basis.FindAtomByZ(1);
    auto check = [](HartreeFockAlgorithm& hf, Systems::Molecule& molecule) {
        hf.normalIterAfterDIIS = 0;
        hf.alpha = .3;
        hf.initGuess = 0.;
        hf.Init(&molecule);
        hf.Calculate();
        if (!hf.converged) throw std::runtime_error("CCSD(T) test reference did not converge");
    };

    // Independent finite determinant calculation using the same STO-3G
    // integrals. Newton iteration solved the SD projection of exp(-T) H exp(T).
    // For each triple determinant I, accumulate -W * (W + V) / gap, where
    // W = <I|H T2|0> and V = <I|H T1|0>. Coordinates are in bohr.
    auto compare = [&](auto& hf, Systems::Molecule& mol, unsigned up, unsigned down,
                       double expectedCC, double expectedT) {
        mol.alphaElectrons = up;
        mol.betaElectrons = down;
        mol.Init();
        check(hf, mol);
        SpinOrbitalCCSD cc(hf);
        bool rejected = false;
        try { cc.triplesCorrection(); }
        catch (const std::logic_error&) { rejected = true; }
        if (!rejected) throw std::runtime_error("CCSD(T) accepted unsolved amplitudes");
        const double correlation = cc.solve();
        const double correction = cc.triplesCorrection();
        if (!(std::abs(correlation - expectedCC) < 1.e-8 &&
              std::abs(correction - expectedT) < 1.e-10))
            throw std::runtime_error("CCSD(T) disagrees with determinant reference");
        const double ground = hf.GetTotalEnergy();
        if (!(std::abs(PostHFScanEnergy(hf, PostHFMethod::CCSD) - ground - correlation) < 1.e-10 &&
              std::abs(PostHFScanEnergy(hf, PostHFMethod::CCSD_T) - ground - correlation - correction) < 1.e-10))
            throw std::runtime_error("CCSD scan total or (T) contribution is incorrect");
        hf.terminate = true;
        bool cancelled = false;
        try { cc.triplesCorrection(); }
        catch (const std::runtime_error&) { cancelled = true; }
        hf.terminate = false;
        if (!cancelled) throw std::runtime_error("CCSD(T) ignored cancellation");
    };

    Systems::Molecule lih;
    lih.atoms = { *basis.FindAtomByZ(3), h };
    lih.atoms[1].position = { 0., 0., 3. };
    RestrictedHartreeFock rhf;
    UnrestrictedHartreeFock uhf;
    uhf.addAsymmetry = false;
    compare(rhf, lih, 2, 2, -.02024761566853, -8.3184663127e-6);
    compare(uhf, lih, 2, 2, -.02024761566853, -8.3184663127e-6);

    // Unequally spaced H6+ includes mixed-spin and same-spin triples.
    // H6 with three alpha electrons isolates the single all-alpha triple.
    Systems::Molecule chain;
    chain.atoms.assign(6, h);
    for (int i = 0; i < 6; ++i)
        chain.atoms[i].position = { 1.5 * i + .05 * i * i, 0., 0. };
    compare(uhf, chain, 3, 2, -.05296590104004, -.00045600537547);
    compare(uhf, chain, 3, 0, -.00375282934424, -8.3420683202e-8);

    Systems::Molecule h2;
    h2.atoms = { h, h };
    h2.atoms[1].position = { 0., 0., 1.4 };
    h2.alphaElectrons = h2.betaElectrons = 1;
    h2.Init();
    check(rhf, h2);
    SpinOrbitalCCSD cc(rhf);
    cc.solve();
    if (cc.triplesCorrection() != 0.) throw std::runtime_error("Nonzero triples for H2");
}
