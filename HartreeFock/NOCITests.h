#pragma once

#include "NOCI.h"
#include "RestrictedHartreeFock.h"
#include "UnrestrictedHartreeFock.h"

#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

namespace NOCITests {
    using namespace HartreeFock;

    inline void verify(const NOCIResult& r, int n, int discarded, double spin, bool mixed, int unresolved = 0)
    {
        const auto& C = r.coefficients;
        const auto& S = r.overlap;
        const auto& H = r.shiftedHamiltonian;
        const auto& spec = r.spectrum;
        const int rank = n - discarded;
        if (!(r.spin == spin && r.discarded == discarded && static_cast<int>(r.configurations.size()) == n &&
              C.rows() == n && C.cols() == rank && spec.transitions.size() == size_t(rank - 1 - unresolved) &&
              r.energiesHartree.size() == rank && S.isApprox(S.transpose()) && H.isApprox(H.transpose()) &&
              (C.transpose() * S * C).isIdentity(1.e-8)))
            throw std::runtime_error("NOCI rank or projected-state normalization failed");

        const Eigen::VectorXd shifts = r.energiesHartree.array() - spec.reference.energyHartree;
        const Eigen::MatrixXd residual = H * C - S * C * shifts.asDiagonal();
        if (!(std::abs(shifts[0] - r.groundShiftHartree) < 1.e-10 &&
              (mixed ? residual.norm() < 1.e-8 :
              (C.col(0).tail(n - 1).isZero(1.e-10) &&
               (C.rightCols(rank - 1).transpose() * residual.rightCols(rank - 1)).norm() < 1.e-8))))
            throw std::runtime_error("NOCI eigenpair residual or fixed reference failed");
        for (int k = 1; k < rank; ++k) {
            if (k <= unresolved) {
                if (!(std::abs(shifts[k] - shifts[0]) <= relaxedGapToleranceHartree))
                    throw std::runtime_error("NOCI suppressed a resolved state");
                continue;
            }
            const auto& line = spec.transitions.at(k - 1 - unresolved);
            double strength = 0.;
            for (const auto& d : r.electronicDipoles) {
                const double mu = C.col(0).dot(d * C.col(k));
                strength += mu * mu;
            }
            if (!(line.upperState == static_cast<unsigned int>(k) && line.lowerState == 0 &&
                  shifts[k] >= shifts[k - 1] && line.energy > relaxedGapToleranceHartree &&
                  std::abs(line.energy - (shifts[k] - shifts[0])) < 1.e-10 &&
                  std::abs(line.getDipoleStrength() - strength) < 1.e-8))
                throw std::runtime_error("NOCI mixed-state ordering, gap or moment failed");
        }
    }

    inline void checkLine(const Spectral::ElectronicTransition& actual,
        const Spectral::ElectronicTransition& reference)
    {
        if (!(std::abs(actual.energy - reference.energy) < 1.e-8 &&
              std::abs(actual.getOscillatorStrength() - reference.getOscillatorStrength()) < 1.e-8))
            throw std::runtime_error("NOCI transition disagrees with reference");
    }

    inline void hydrogen(RestrictedHartreeFock& hf, const Spectral::ElectronicTransition& singlet)
    {
        // With only g and u, the projected single substitution is exactly
        // the CIS singlet. Its reversed spin partner is linearly dependent.
        const auto C = hf.C;
        const double energy = hf.GetTotalEnergy();
        for (bool mix : { true, false }) {
            NOCIOptions o;
            o.mixGround = mix;
            o.autoSpin = false;
            o.alpha = false;
            o.tracking = OccupationTracking::MOM;
            const auto result = CalculateNOCI(hf, o);
            verify(result, 2, 0, 0., mix);
            checkLine(result.spectrum.transitions.at(0), singlet);
            if (!(std::abs(result.overlap(1, 1) - .5) < 1.e-10 &&
                  std::abs(result.groundShiftHartree) < 1.e-10 && !result.configurations[1].alpha))
                throw std::runtime_error("NOCI H2 spin selection or singlet weight failed");

            DeltaSCFOptions manual, guided;
            guided.cisGuided = true;
            guided.autoSpin = false;
            guided.alpha = false;
            const auto duplicate = CalculateNOCIFromTargets(hf, {manual, guided}, mix);
            verify(duplicate, 3, 1, 0., mix);
            checkLine(duplicate.spectrum.transitions.front(), singlet);
        }
        auto reject = [&](NOCIOptions o) {
            try { CalculateNOCI(hf, o); }
            catch (const std::invalid_argument&) { return; }
            throw std::runtime_error("Invalid NOCI root list or tolerance accepted");
        };
        reject(NOCIOptions{ {} });
        reject(NOCIOptions{ {0} });
        reject(NOCIOptions{ {1, 1} });
        reject(NOCIOptions{ {1, 2} });
        NOCIOptions bad;
        bad.overlapTolerance = 0.;
        reject(bad);
        hf.terminate = true;
        bool cancelled = false;
        try { CalculateNOCI(hf); }
        catch (const std::runtime_error&) { cancelled = true; }
        hf.terminate = false;
        if (!cancelled || !hf.converged || hf.C != C || hf.GetTotalEnergy() != energy)
            throw std::runtime_error("NOCI cancellation or parent preservation failed");
    }

    inline void unrestrictedHydrogen(const UnrestrictedHartreeFock& hf,
        const Spectral::ElectronicTransition& singlet)
    {
        // Both UCIS roots seed the same singlet after projection.
        const auto result = CalculateNOCI(hf, NOCIOptions{ {1, 2} });
        verify(result, 3, 1, 0., true);
        checkLine(result.spectrum.transitions.at(0), singlet);
    }

    inline void ion(const UnrestrictedHartreeFock& hf, const Spectral::ElectronicTransition& exact)
    {
        const auto result = CalculateNOCI(hf);
        verify(result, 2, 0, .5, true);
        checkLine(result.spectrum.transitions.at(0), exact);
        if (!result.overlap.isIdentity(1.e-10))
            throw std::runtime_error("NOCI one-electron limit failed");

        // The one-electron Hamiltonian controls the gap exactly. Keep g
        // occupied and tune u across zero in the orthonormal MO basis.
        const Eigen::VectorXd dual = hf.GetOverlapMatrix().matrix * hf.Cplus.col(1);
        for (double gap : { -1.e-6, -5.e-11, 5.e-11, 1.e-6 }) {
            UnrestrictedHartreeFock parent;
            parent.Init(hf.integralsRepository.getMolecule());
            parent.h = gap * dual * dual.transpose();
            parent.StartFromOccupied(hf.Cplus.col(0), Eigen::MatrixXd(2, 0));
            parent.Calculate();
            if (!parent.converged) throw std::runtime_error("Two-level UHF failed");
            const bool unresolved = std::abs(gap) < 1.e-10;
            if (!unresolved && gap > 0.) {
                const auto resolved = CalculateDeltaSCF(parent);
                if (!(std::abs(resolved.spectrum.transitions.at(0).energy - gap) < 1.e-13))
                    throw std::runtime_error("Delta-SCF lost a resolved gap");
            } else {
                std::string message;
                try { CalculateDeltaSCF(parent); }
                catch (const std::runtime_error& e) { message = e.what(); }
                if (message.find(unresolved ? "unresolved" : "negative") == std::string::npos)
                    throw std::runtime_error("Delta-SCF misclassified a small or negative gap");
                if (!unresolved) continue;
            }
            const auto fixed = CalculateNOCIFromTargets(parent, {{}}, false);
            verify(fixed, 2, 0, .5, false, unresolved ? 1 : 0);
            if (!(std::abs(fixed.energiesHartree[1] - fixed.energiesHartree[0] - gap) < 1.e-13))
                throw std::runtime_error("NOCI changed the signed gap");
        }
    }

    inline void degenerate(const UnrestrictedHartreeFock& boron)
    {
        // The p -> p promotion is degenerate with the ground determinant.
        // The independent 2s -> p transition must keep its original index.
        for (bool mix : { true, false }) {
            const auto result = CalculateNOCIFromTargets(boron, {{0, 0}, {1, 0}}, mix);
            verify(result, 3, 0, .5, mix, 1);
            if (!(std::abs(result.spectrum.transitions.front().energy - .4102837430321) < 1.e-8))
                throw std::runtime_error("Boron NOCI lost the 2s excitation");
        }
    }

    inline void chain(const UnrestrictedHartreeFock& hf)
    {
        // Open-shell H5. The strongest UCIS pair changes spin between roots
        // 3 and 9. The parent and targets all need doublet projection.
        const auto a = hf.Cplus, b = hf.Cminus;
        const auto mixed = CalculateNOCI(hf, NOCIOptions{ {3, 9} });
        verify(mixed, 3, 0, .5, true);
        if (!mixed.configurations[1].alpha || mixed.configurations[2].alpha ||
            !(mixed.overlap(0, 0) < 1. && mixed.overlap(0, 0) > .5))
            throw std::runtime_error("NOCI open-shell spin choices failed");
        NOCIOptions reverse{ {9, 3} };
        const auto other = CalculateNOCI(hf, reverse);
        for (int i = 0; i < 2; ++i)
            checkLine(other.spectrum.transitions.at(i), mixed.spectrum.transitions.at(i));
        reverse.mixGround = false;
        const auto fixed = CalculateNOCI(hf, reverse);
        verify(fixed, 3, 0, .5, false);
        if (!(mixed.groundShiftHartree <= fixed.groundShiftHartree + 1.e-10 &&
              hf.converged && hf.Cplus == a && hf.Cminus == b))
            throw std::runtime_error("NOCI ground-state variation or UHF parent preservation failed");
    }

    inline void water(Systems::Molecule& molecule)
    {
        RestrictedHartreeFock hf(180);
        hf.integralsRepository.SetUseLotsOfMemory(false);
        hf.alpha = .3;
        hf.initGuess = 1.75;
        hf.normalIterAfterDIIS = 0;
        hf.useOrthonormalBasis = true;
        hf.Init(&molecule);
        hf.Calculate();
        if (!hf.converged || hf.numberOfOrbitals != (molecule.spherical ? 58 : 61))
            throw std::runtime_error("NOCI d-aug-cc-pVDZ water reference failed");
        const auto mixed = CalculateNOCI(hf, NOCIOptions{ {1, 2, 3, 4, 5} });
        verify(mixed, 6, 0, 0., true);
        struct WaterReference
        {
            double gaps[5], f[5], fixedGaps[2], fixedF[2], shift;
        };
        // Cartesian values come from the independent NumPy pilot with packed
        // pair products and five-point quadrature. Spherical values are native
        // regression results, also checked by the residual and dipole tests above.
        constexpr WaterReference cartesian{
            {6.287897669, 7.925554313, 8.448407140, 8.512744527, 9.187321505},
            {.051947851, 0., .011158075, .031232507, .084722161},
            {8.469452280, 9.110928772}, {.027762295, .073546039}, -.03989499332
        };
        constexpr WaterReference spherical{
            {6.299296075, 7.935679376, 8.461333591, 8.525001192, 9.202020806},
            {.051910029, 0., .011208785, .030935418, .085142339},
            {8.481755492, 9.125751395}, {.027484481, .073867335}, -.03983837013
        };
        const auto& expected = molecule.spherical ? spherical : cartesian;
        auto compare = [](const Spectral::ElectronicTransition& line, double energy, double strength) {
            std::cout << "NOCI water " << line.getEnergyEV() << " eV, f = " << line.getOscillatorStrength() << '\n';
            if (!(std::abs(line.getEnergyEV() - energy) < 2.e-6 &&
                  std::abs(line.getOscillatorStrength() - strength) < (strength == 0. ? 1.e-12 : 2.e-7)))
                throw std::runtime_error("NOCI water regression in energy or oscillator strength");
        };
        if (molecule.spherical)
            std::cout << "Mixed ground, CIS roots 1-5, shift = " << mixed.groundShiftHartree * Hartree << " eV\n";
        for (int k = 0; k < 5; ++k)
            compare(mixed.spectrum.transitions.at(k), expected.gaps[k], expected.f[k]);

        NOCIOptions options{ {3, 5} };
        options.mixGround = false;
        const auto fixed = CalculateNOCI(hf, options);
        verify(fixed, 3, 0, 0., false);
        if (molecule.spherical) std::cout << "Fixed ground, CIS roots 3 and 5\n";
        for (int k = 0; k < 2; ++k)
            compare(fixed.spectrum.transitions.at(k), expected.fixedGaps[k], expected.fixedF[k]);
        if (!(std::abs(mixed.groundShiftHartree * Hartree - expected.shift) < 1.e-6 &&
              std::abs(fixed.groundShiftHartree * Hartree) < 1.e-6))
            throw std::runtime_error("Incorrect NOCI water ground energy");
    }
}
