#pragma once

#include "Basis.h"
#include "CISInitialGuess.h"
#include "DeltaSCF.h"
#include "MOIntegrals.h"

#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

inline void checkOccupationTracking()
{
    using namespace HartreeFock;
    using Eigen::MatrixXd;
    const MatrixXd I = MatrixXd::Identity(2, 2);
    const std::vector<bool> first{ true, false }, last{ false, true };
    const double c = std::sqrt(.75);
    MatrixXd a(2, 2), b(2, 2);
    a << c, -.5, .5, c;
    b << .5, -c, c, .5;
    OccupationTracker mom(I.col(0), I, 1, OccupationTracking::MOM);
    OccupationTracker imom(I.col(0), I, 1, OccupationTracking::IMOM);
    if (mom.select(a, I) != first || imom.select(a, I) != first ||
        mom.select(b, I) != first || imom.select(b, I) != last)
        throw std::runtime_error("MOM must follow the rotating state while IMOM retains its initial reference");

    // In AO coordinates the Euclidean projection would select the wrong orbital.
    MatrixXd S = I, C = I;
    S(0, 0) = 9.;
    C(0, 0) = 1. / 3.;
    OccupationTracker metric(C * a.col(0), S, 1, OccupationTracking::IMOM);
    OccupationTracker tie((I.col(0) + I.col(1)) / std::sqrt(2.), I, 1, OccupationTracking::IMOM);
    if (metric.select(C, S) != first || tie.select(I, I) != first)
        throw std::runtime_error("Incorrect occupation metric or tie handling");
    for (int count : { 0, 1 }) {
        try {
            OccupationTracker invalid(I.col(0), S, count, OccupationTracking::IMOM);
        } catch (const std::invalid_argument&) { continue; }
        throw std::runtime_error("Invalid occupied dimensions or normalization accepted");
    }
}

inline void checkInvalidDeltaSCFRoot(const HartreeFock::HartreeFockAlgorithm& hf, int root)
{
    HartreeFock::DeltaSCFOptions opt;
    opt.cisGuided = true;
    opt.cisRoot = root;
    try { HartreeFock::CalculateDeltaSCF(hf, opt); }
    catch (const std::invalid_argument&) { return; }
    throw std::runtime_error("Invalid CIS/UCIS root accepted by Delta-SCF");
}

// A closed-shell ground state is already a singlet and the dipole commutes
// with spin. Projection can change the RHF transition only through the
// normalization after removal of the ground component.
inline void checkProjectedSinglet(const HartreeFock::DeltaSCFResult& raw,
    const HartreeFock::DeltaSCFResult& projected)
{
    const auto& line = raw.spectrum.transitions.at(0);
    const auto& adapted = projected.spectrum.transitions.at(0);
    const auto& info = projected.spinProjection.value();
    const double s2 = raw.overlap * raw.overlap;
    const double scale = std::sqrt((1. - s2) / (info.targetWeight - s2));
    if (!(!raw.spinProjection && info.spin == 0. && std::abs(info.groundWeight - 1.) < 1.e-8 &&
          std::abs(std::abs(info.partnerOverlap.value()) - 1.) < 1.e-8 &&
          std::abs(info.overlap - raw.overlap / std::sqrt(info.targetWeight)) < 1.e-7 &&
          std::abs(adapted.energy - line.energy) < 1.e-9 &&
          std::abs(projected.spinSquared - raw.spinSquared) < 1.e-8 &&
          std::abs(projected.overlap - raw.overlap) < 1.e-8 &&
          (projected.determinantDipole - line.transitionDipole).Length() < 1.e-8 &&
          (adapted.transitionDipole - line.transitionDipole * scale).Length() < 1.e-7))
        throw std::runtime_error("Incorrect spin-adapted singlet moment or determinant diagnostics");
}

inline void checkDeltaSCFHydrogen(const HartreeFock::RestrictedHartreeFock& hf, Systems::Molecule& molecule)
{
    using namespace HartreeFock;
    const auto C = hf.C;
    const auto mask = hf.occupied;
    const auto energy = hf.GetTotalEnergy(), mp2 = hf.GetMP2Energy();
    struct PairProbe : RestrictedHartreeFock {
        int checks = 0;
        bool retried = false;
        double Step(int iter) override
        {
            double change = RestrictedHartreeFock::Step(iter);
            if (TracksOccupations()) {
                // Simulate an excited state unstable under plain iteration.
                if (UseDIIS && checks == 1) retried = true;
                if (!UseDIIS && ++checks == 1) change = 1.e-6;
            }
            return change;
        }
    } pair;
    pair.normalIterAfterDIIS = 0;
    pair.Init(&molecule);
    pair.StartFromOccupied(C.col(1));
    if (!(pair.DensityMatrix.isApprox(2. * C.col(1) * C.col(1).transpose()) &&
          pair.Step(0) < 1.e-10 && pair.occupied == std::vector<bool>{false, true} &&
          pair.HOMOEnergy == pair.eigenvals[1]))
        throw std::runtime_error("RHF promoted-pair first Fock build or HOMO failed");
    pair.Calculate();
    if (!pair.converged || !pair.retried || pair.checks < 2 || pair.occupied != std::vector<bool>{false, true})
        throw std::runtime_error("RHF lost the selected pair or skipped physical verification after retrying DIIS");
    pair.Init(&molecule);
    if (!(std::abs(pair.Calculate() - energy) < 1.e-10 && pair.converged && pair.occupied[0]))
        throw std::runtime_error("RHF reinitialization retained the promoted pair");

    // Symmetry fixes g and u in this two-function basis. Direct configuration
    // energies are h_g + h_u + J + E_nuc, with +/-K for singlet/triplet.
    MOIntegrals eri(hf);
    const double J = eri.get(Spin::Alpha, 0, 0, Spin::Alpha, 1, 1);
    const double K = eri.get(Spin::Alpha, 0, 1, Spin::Alpha, 0, 1);
    const double gap = (C.transpose() * hf.h * C).trace() + J + molecule.NuclearRepulsionEnergy() - energy;
    const double mu = C.col(0).dot(hf.GetMomentMatrix().matrixZ * C.col(1));
    for (bool alpha : { true, false }) {
        DeltaSCFOptions opt;
        opt.alpha = alpha;
        opt.tracking = alpha ? OccupationTracking::IMOM : OccupationTracking::MOM;
        opt.estimateSinglet = true;
        const auto result = CalculateDeltaSCF(hf, opt);
        const auto& line = result.spectrum.transitions.at(0);
        if (!(result.spectrum.transitions.size() == 1 && result.spectrum.reference.energyHartree == energy &&
              std::abs(result.excitedReference.energyHartree - energy - gap) < 1.e-10 &&
              std::abs(line.energy - gap) < 1.e-10 && std::abs(line.getDipoleStrength() - mu * mu) < 1.e-10 &&
              std::abs(result.tripletEnergyHartree.value() - gap + K) < 1.e-10 &&
              std::abs(result.singletEnergyHartree.value() - gap - K) < 1.e-10 &&
              std::abs(result.spinSquared - 1.) < 1.e-10 && std::abs(result.tripletSpinSquared.value() - 2.) < 1.e-10 &&
              std::abs(result.overlap) < 1.e-10 && result.holeWeight > .99999 && result.particleWeight > .99999))
            throw std::runtime_error("H2 mixed determinant, matched triplet or singlet estimate failed");

        // The sole restricted CIS singlet has the exact g -> u pair.
        // Stale manual offsets must not influence the guided calculation.
        opt.cisGuided = true;
        opt.autoSpin = alpha;
        opt.holeOffset = opt.particleOffset = 2;
        const auto guided = CalculateDeltaSCF(hf, opt);
        const auto& promoted = guided.spectrum.transitions.at(0);
        if (!(guided.alpha == alpha && guided.hole == 0 && guided.particle == 1 &&
              std::abs(guided.cisPairWeight - 1.) < 1.e-10 &&
              std::abs(guided.cisEnergyHartree - gap - K) < 1.e-10 &&
              std::abs(promoted.energy - gap) < 1.e-10 &&
              std::abs(promoted.getOscillatorStrength() - line.getOscillatorStrength()) < 1.e-10 &&
              std::abs(guided.singletEnergyHartree.value() - gap - K) < 1.e-10 &&
              std::abs(guided.tripletEnergyHartree.value() - gap + K) < 1.e-10))
            throw std::runtime_error("CIS-guided H2 promotion or matched triplet failed");

        opt.spinAdaptDipole = true;
        const auto pure = CalculateDeltaSCF(hf, opt);
        checkProjectedSinglet(guided, pure);
        if (!(std::abs(pure.spinProjection->targetWeight - .5) < 1.e-10 &&
              std::abs(pure.spectrum.transitions.at(0).getDipoleStrength() - 2. * mu * mu) < 1.e-10 &&
              std::abs(pure.singletEnergyHartree.value() - gap - K) < 1.e-10))
            throw std::runtime_error("H2 singlet dipole or separate energy estimate failed");
    }
    for (int root : { -1, 0, 2 }) checkInvalidDeltaSCFRoot(hf, root);
    if (!hf.converged || hf.C != C || hf.occupied != mask || hf.GetTotalEnergy() != energy || hf.GetMP2Energy() != mp2)
        throw std::runtime_error("Delta-SCF modified its parent");
}

inline void checkGuidedDeltaSCFHydrogen(const HartreeFock::UnrestrictedHartreeFock& hf,
    const Spectral::ElectronicSpectrum& ucis)
{
    using namespace HartreeFock;
    // Both UCIS roots have equal spin weights. The dark triplet counts as
    // root 1. Both roots seed a mixed determinant with the same energy.
    const double gap = .5 * (ucis.transitions.at(0).energy + ucis.transitions.at(1).energy);
    for (int root : { 1, 2 }) {
        DeltaSCFOptions opt;
        opt.cisGuided = true;
        opt.cisRoot = root;
        opt.autoSpin = root == 1;
        opt.alpha = false;
        const auto guided = CalculateDeltaSCF(hf, opt);
        if (!(guided.alpha == opt.autoSpin && std::abs(guided.cisPairWeight - .5) < 1.e-8 &&
              std::abs(guided.cisEnergyHartree - ucis.transitions.at(root - 1).energy) < 1.e-8 &&
              std::abs(guided.spectrum.transitions.at(0).energy - gap) < 1.e-8 &&
              std::abs(guided.spinSquared - 1.) < 1.e-8))
            throw std::runtime_error("H2 UCIS root selection, spin tie or manual override failed");
        opt.spinAdaptDipole = true;
        const auto pure = CalculateDeltaSCF(hf, opt);
        checkProjectedSinglet(guided, pure);
        if (pure.singletEnergyHartree)
            throw std::runtime_error("Spin projection implicitly enabled a singlet energy estimate");
    }
}

inline void checkDeltaSCFIon(const HartreeFock::UnrestrictedHartreeFock& one, Systems::Molecule& ion,
    const Spectral::ElectronicTransition& exact)
{
    using namespace HartreeFock;
    const auto result = CalculateDeltaSCF(one);
    const auto& line = result.spectrum.transitions.at(0);
    if (!(one.HOMOEnergy == one.eigenvalsplus[0] && one.HOMOEnergy < 0. &&
          std::abs(line.energy - exact.energy) < 1.e-10 &&
          std::abs(line.getOscillatorStrength() - exact.getOscillatorStrength()) < 1.e-10 &&
          std::abs(result.spinSquared - .75) < 1.e-10 && !result.singletEnergyHartree &&
          !result.tripletEnergyHartree && result.excitedReference.occupiedBeta == std::vector<bool>{false, false}))
        throw std::runtime_error("H2+ one-electron Delta-SCF limit");

    UnrestrictedHartreeFock target;
    target.Init(&ion);
    target.StartFromOccupied(one.Cplus.col(1), Eigen::MatrixXd(2, 0));
    if (!(target.Step(0) < 1.e-10 && target.occupiedPlus == std::vector<bool>{false, true} &&
          target.HOMOEnergy == target.eigenvalsplus[1] && target.DensityMatrixMinus.isZero() &&
          std::abs(target.GetTotalEnergy() - one.GetTotalEnergy() - exact.energy) < 1.e-10))
        throw std::runtime_error("H2+ first Fock build must use the promoted density");

    auto other = ion;
    other.alphaElectrons = 0;
    other.betaElectrons = 1;
    other.Init();
    target.Init(&other);
    target.normalIterAfterDIIS = 0;
    target.Calculate();
    const auto beta = CalculateDeltaSCF(target, {0, 0, false});
    if (!(target.HOMOEnergy == target.eigenvalsminus[0] &&
          std::abs(beta.spectrum.transitions.at(0).energy - exact.energy) < 1.e-10 &&
          std::abs(beta.spectrum.transitions.at(0).getOscillatorStrength() - exact.getOscillatorStrength()) < 1.e-10))
        throw std::runtime_error("H2+ beta-only transition failed");

    auto checkGuidedIon = [&](const UnrestrictedHartreeFock& parent, bool alpha) {
        const auto ca = parent.Cplus, cb = parent.Cminus;
        const auto up = parent.occupiedPlus, down = parent.occupiedMinus;
        const double energy = parent.GetTotalEnergy();
        DeltaSCFOptions opt;
        opt.cisGuided = true;
        opt.alpha = !alpha; // Auto must select the only nonempty spin block.
        const auto guided = CalculateDeltaSCF(parent, opt);
        const auto& promoted = guided.spectrum.transitions.at(0);
        if (!(guided.alpha == alpha && guided.hole == 0 && guided.particle == 1 &&
              std::abs(guided.cisEnergyHartree - exact.energy) < 1.e-10 &&
              std::abs(guided.cisPairWeight - 1.) < 1.e-10 &&
              std::abs(promoted.energy - exact.energy) < 1.e-10 &&
              std::abs(promoted.getOscillatorStrength() - exact.getOscillatorStrength()) < 1.e-10 &&
              std::abs(guided.spinSquared - .75) < 1.e-10))
            throw std::runtime_error("UCIS-guided H2+ one-electron limit failed");
        opt.spinAdaptDipole = true;
        const auto pure = CalculateDeltaSCF(parent, opt);
        const auto& info = pure.spinProjection.value();
        if (!(info.spin == .5 && !info.partnerOverlap &&
              std::abs(info.groundWeight - 1.) < 1.e-10 && std::abs(info.targetWeight - 1.) < 1.e-10 &&
              std::abs(pure.spectrum.transitions.at(0).getOscillatorStrength() - exact.getOscillatorStrength()) < 1.e-10))
            throw std::runtime_error("H2+ spin projection changed a pure doublet");
        opt.autoSpin = false;
        bool rejected = false;
        try { CalculateDeltaSCF(parent, opt); }
        catch (const std::invalid_argument&) { rejected = true; }
        if (!rejected) throw std::runtime_error("Forced empty UCIS spin block accepted");
        if (!parent.converged || parent.Cplus != ca || parent.Cminus != cb ||
            parent.occupiedPlus != up || parent.occupiedMinus != down || parent.GetTotalEnergy() != energy)
            throw std::runtime_error("UCIS initialization modified its parent");
    };
    checkGuidedIon(one, true);
    checkGuidedIon(target, false);

    RestrictedHartreeFock wrongCount;
    bool rejected = false;
    try { wrongCount.Init(&ion); }
    catch (const std::invalid_argument&) { rejected = true; }
    if (wrongCount.converged || !rejected)
        throw std::runtime_error("RHF accepted a restricted pair for a one-electron molecule");

    for (const auto& invalid : { DeltaSCFOptions{0, 0, false}, DeltaSCFOptions{-1}, DeltaSCFOptions{1},
             DeltaSCFOptions{0, -1}, DeltaSCFOptions{0, 1}, DeltaSCFOptions{0, 0, true, OccupationTracking::IMOM, true} }) {
        try {
            CalculateDeltaSCF(one, invalid);
        } catch (const std::invalid_argument&) { continue; }
        throw std::runtime_error("Invalid Delta-SCF target or UHF singlet estimate accepted");
    }
}

inline void checkGuidedDeltaSCFChain(const HartreeFock::UnrestrictedHartreeFock& hf,
    const Spectral::ElectronicSpectrum& ucis)
{
    using namespace HartreeFock;
    // Both spin blocks contribute in the open-shell H5 chain. The reference
    // calculation used separate full SVDs of the 3x2 and 2x3 UCIS blocks,
    // followed by StartFromOccupied on the rotated occupied orbitals.
    auto check = [&](int root, bool alpha, int hole, int particle, double weight,
                     double gap, double f, double holeWeight, double particleWeight) {
        DeltaSCFOptions opt;
        opt.cisGuided = true;
        opt.cisRoot = root;
        opt.alpha = !alpha;
        const auto result = CalculateDeltaSCF(hf, opt);
        const auto& line = result.spectrum.transitions.at(0);
        if (!(result.alpha == alpha && result.hole == hole && result.particle == particle &&
              std::abs(result.cisEnergyHartree - ucis.transitions.at(root - 1).energy) < 1.e-9 &&
              std::abs(result.cisPairWeight - weight) < 1.e-8 &&
              std::abs(result.holeWeight - holeWeight) < 1.e-7 &&
              std::abs(result.particleWeight - particleWeight) < 1.e-7 &&
              std::abs(line.energy - gap) < 1.e-8 && std::abs(line.getOscillatorStrength() - f) < 1.e-8))
            throw std::runtime_error("UCIS-guided H5 regression at root " + std::to_string(root));

        opt.spinAdaptDipole = true;
        const auto pure = CalculateDeltaSCF(hf, opt);
        const auto& info = pure.spinProjection.value();
        const auto& adapted = pure.spectrum.transitions.at(0);
        if (!(info.spin == .5 && !info.partnerOverlap && info.groundWeight >= .5 && info.groundWeight < 1. &&
              info.targetWeight >= .5 && info.targetWeight < 1. && std::abs(adapted.energy - gap) < 1.e-8 &&
              adapted.getOscillatorStrength() > 0. && std::abs(adapted.getOscillatorStrength() - f) > 1.e-7))
            throw std::runtime_error("Open-shell H5 projection failed at root " + std::to_string(root));
    };
    check(3, true,  2, 3, .812973283084, .490180415205, .986520564969, .997889240, .999945261);
    check(9, false, 1, 4, .710232099085, 1.28302118009, .005957664571, .949002159, .998856182);
}

inline void checkDeltaSCFRelaxation(const Chemistry::Basis& basis)
{
    using namespace HartreeFock;
    auto run = [&](Vector3D<double> shift) {
        Systems::Molecule mol;
        if (!basis.Supports(3, 1)) throw std::runtime_error("Missing LiH basis");
        mol.atoms = { *basis.FindAtomByZ(3), *basis.FindAtomByZ(1) };
        mol.atoms[0].SetPosition(shift);
        mol.atoms[1].SetPosition(shift + Vector3D<double>(0., 0., 3.));
        mol.alphaElectrons = mol.betaElectrons = 2;
        mol.Init();
        RestrictedHartreeFock parent;
        parent.alpha = .3;
        parent.initGuess = 1.75;
        parent.normalIterAfterDIIS = 0;
        parent.Init(&mol);
        parent.Calculate();
        DeltaSCFOptions opt;
        opt.estimateSinglet = true;
        const auto result = CalculateDeltaSCF(parent, opt);
        const auto& line = result.spectrum.transitions.at(0);
        if (!(std::abs(line.energy - .113088574108) < 1.e-8 &&
              std::abs(std::abs(result.overlap) - .17887509256) < 1.e-7 &&
              std::abs(line.getOscillatorStrength() - .014194373743) < 1.e-8 &&
              std::abs(result.singletEnergyHartree.value() - .129699358656) < 1.e-8))
            throw std::runtime_error("LiH nonorthogonal Delta-SCF transition failed");
        opt.spinAdaptDipole = true;
        opt.estimateSinglet = false;
        const auto pure = CalculateDeltaSCF(parent, opt);
        checkProjectedSinglet(result, pure);
        if (pure.singletEnergyHartree || std::abs(pure.spectrum.transitions.at(0).getOscillatorStrength()
                - 2. * line.getOscillatorStrength()) < 1.e-6)
            throw std::runtime_error("LiH requires a relaxed spin projection and independent intensity option");
        opt.estimateSinglet = true;
        opt.spinAdaptDipole = false;
        const auto core = CalculateDeltaSCF(parent, {1, 0});
        const auto higher = CalculateDeltaSCF(parent, {0, 1});
        if (!(core.hole == 0 && core.particle == 2 && core.spectrum.transitions.at(0).energy > 2. &&
              higher.hole == 1 && higher.particle == 3 && higher.spectrum.transitions.at(0).energy > line.energy))
            throw std::runtime_error("Incorrect non-frontier Delta-SCF target");

        // A change of basis inside either RHF subspace leaves the physical
        // NTOs unchanged. Mix both spaces and separate the occupied columns
        // so neither a single canonical promotion nor prefix indexing works.
        const auto initial = MakeCISInitialGuess(parent, 1);
        const Eigen::VectorXd hole = parent.C * initial.hole, particle = parent.C * initial.particle;
        const Eigen::JacobiRotation<double> rotation(.8, .6);
        parent.C.applyOnTheRight(0, 1, rotation);
        parent.C.applyOnTheRight(2, 3, rotation);
        parent.C.col(1).swap(parent.C.col(4));
        std::swap(parent.eigenvals[1], parent.eigenvals[4]);
        parent.occupied = { true, false, false, false, true };
        const auto changed = MakeCISInitialGuess(parent, 1);
        const auto& S = parent.GetOverlapMatrix().matrix;
        if (!(std::abs(std::abs(hole.dot(S * (parent.C * changed.hole))) - 1.) < 1.e-9 &&
              std::abs(std::abs(particle.dot(S * (parent.C * changed.particle))) - 1.) < 1.e-9 &&
              std::abs(initial.weight - changed.weight) < 1.e-10 &&
              std::abs(initial.energyHartree - changed.energyHartree) < 1.e-10))
            throw std::runtime_error("CIS-guided LiH orbitals depend on parent subspace coordinates");
        opt.cisGuided = true;
        const auto guided = CalculateDeltaSCF(parent, opt);
        if (!(std::abs(guided.spectrum.transitions.at(0).energy - line.energy) < 1.e-8 &&
              std::abs(guided.singletEnergyHartree.value() - result.singletEnergyHartree.value()) < 1.e-8))
            throw std::runtime_error("CIS-guided LiH relaxation with non-contiguous occupations failed");
        return std::make_pair(line, pure.spectrum.transitions.at(0));
    };
    const auto a = run({0., 0., 0.});
    const auto b = run({10., -5., 3.});
    if (!(std::abs(a.first.energy - b.first.energy) < 1.e-9 &&
          std::abs(a.first.getOscillatorStrength() - b.first.getOscillatorStrength()) < 1.e-9 &&
          std::abs(a.second.getOscillatorStrength() - b.second.getOscillatorStrength()) < 1.e-9))
        throw std::runtime_error("Origin-dependent Delta-SCF energy or intensity");
}

// d-aug-cc-pVDZ, rOH = 0.95784 angstrom, angle = 104.508 degrees.
// Cartesian reference seeds came from symmetry-resolved CIS and an independent SVD.
// For both bright bands the largest canonical particle contribution is
// less than 25%, so a single canonical promotion cannot stand in for the NTO.
inline void checkGuidedDeltaSCFWater(Systems::Molecule& water, bool orthonormal)
{
    using namespace HartreeFock;
    RestrictedHartreeFock parent(180);
    parent.integralsRepository.SetUseLotsOfMemory(false);
    parent.alpha = .3;
    parent.initGuess = 1.75;
    parent.normalIterAfterDIIS = 0;
    parent.useOrthonormalBasis = orthonormal;
    parent.enforceAtomicSymmetry = true; // Must stay inactive for water.
    parent.Init(&water);
    parent.Calculate();
    if (!parent.converged || parent.numberOfOrbitals != (water.spherical ? 58 : 61))
        throw std::runtime_error("CIS-guided water RHF failed");
    const auto C = parent.C;
    const double energy = parent.GetTotalEnergy();
    auto check = [&](int root, int hole, int particle, double cisEV, double weight,
                     double mixedEV, double singletEV, double tripletEV, double f, double projectedF) {
        DeltaSCFOptions opt;
        opt.cisGuided = true;
        opt.cisRoot = root;
        opt.estimateSinglet = true;
        const auto result = CalculateDeltaSCF(parent, opt);
        const auto& line = result.spectrum.transitions.at(0);
        if (!(result.hole == hole && result.particle == particle &&
              std::abs(result.cisEnergyHartree * Hartree - cisEV) < 1.e-6 &&
              std::abs(result.cisPairWeight - weight) < 1.e-7 &&
              result.holeWeight > .95 && result.particleWeight > .95 &&
              std::abs(line.getEnergyEV() - mixedEV) < 1.e-6 &&
              std::abs(result.singletEnergyHartree.value() * Hartree - singletEV) < 1.e-6 &&
              std::abs(result.tripletEnergyHartree.value() * Hartree - tripletEV) < 1.e-6 &&
              std::abs(line.getOscillatorStrength() - f) < 1.e-8))
            throw std::runtime_error("CIS-guided water regression at root " + std::to_string(root));

        opt.spinAdaptDipole = true;
        const auto pure = CalculateDeltaSCF(parent, opt);
        checkProjectedSinglet(result, pure);
        const double strength = pure.spectrum.transitions.at(0).getOscillatorStrength();
        if (!(std::abs(pure.singletEnergyHartree.value() * Hartree - singletEV) < 1.e-6 &&
              std::abs(strength - projectedF) < (f > 0. ? 1.e-7 : 1.e-12)))
            throw std::runtime_error("Spin-adapted water regression at root " + std::to_string(root));
        std::cout << "Water " << (orthonormal ? "orthonormal" : "AO") << " root " << root;
        if (water.spherical)
            std::cout << "  determinant = " << line.getEnergyEV() << " eV  singlet = "
                      << result.singletEnergyHartree.value() * Hartree << " eV";
        std::cout << "  f = " << line.getOscillatorStrength() << "  spin-adapted f = " << strength
                  << "  singlet weight = " << pure.spinProjection->targetWeight << '\n';
    };
    // B1, dark A2, A1 in increasing CIS energy.
    if (water.spherical) {
        // Native spherical results, reproduced in both AO and orthonormal SCF.
        check(1, 4, 17, 8.66139675, .999470621, 6.18537373, 6.38451561, 5.98623184, .0155584968, .0311972762);
        check(2, 4, 10, 10.33710879, .999729948, 7.92612068, 8.00173467, 7.85050669, 0., 0.);
        check(3, 3, 9, 10.90094580, .736907976, 8.70830528, 9.04505812, 8.37155244, .0489256573, .0974353307);
    } else {
        check(1, 4, 16, 8.65074318, .999474325, 6.17373077, 6.37358938, 5.97387217, .0155946231, .0312700);
        check(2, 4, 10, 10.33126710, .999730754, 7.91622330, 7.99191757, 7.84052902, 0., 0.);
        check(3, 3, 16, 10.89207463, .739033541, 8.69359771, 9.02953002, 8.35766540, .0489099351, .0974097);
    }
    if (!parent.converged || parent.C != C || parent.GetTotalEnergy() != energy)
        throw std::runtime_error("CIS-guided water calculations modified the parent");
}
