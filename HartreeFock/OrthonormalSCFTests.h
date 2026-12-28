#pragma once

#include "Basis.h"
#include "DeltaSCF.h"
#include "RestrictedHartreeFock.h"
#include "UnrestrictedHartreeFock.h"

#include <Eigen/Cholesky>
#include <cmath>
#include <stdexcept>
#include <type_traits>

namespace OrthonormalSCFTests {
    using Eigen::MatrixXd;
    using HartreeFock::RestrictedHartreeFock;
    using HartreeFock::UnrestrictedHartreeFock;

    template<class HF> struct Probe : HF {
        static constexpr bool restricted = std::is_same_v<HF, RestrictedHartreeFock>;

        Probe()
        {
            this->normalIterAfterDIIS = 0;
            this->alpha = .3;
            this->initGuess = 0.;
            this->enforceAtomicSymmetry = true;
            if constexpr (!restricted) this->addAsymmetry = false;
        }

        int physicalSteps = 0;
        double Step(int iter) override
        {
            if (!this->UseDIIS) ++physicalSteps;
            return HF::Step(iter);
        }

        // Check the actual working basis before diagonalization. A solver
        // silently ignoring the option would also give the same final energy.
        void checkCore() const
        {
            const auto& S = this->GetOverlapMatrix().matrix;
            const MatrixXd X = S.llt().matrixU().solve(MatrixXd::Identity(S.rows(), S.cols()));
            const MatrixXd expected = X.transpose() * this->h * X;
            MatrixXd a, b;
            if constexpr (restricted) this->InitFockMatrix(0, a);
            else this->InitFockMatrices(0, a, b);
            if (!a.isApprox(expected, 1.e-11) || (!restricted && !b.isApprox(expected, 1.e-11)))
                throw std::runtime_error("SCF did not transform the core Hamiltonian before DIIS");
        }

        // Li and Be STO-3G have two s functions followed by three Cartesian p
        // functions. Inject parity violations to test both spins explicitly.
        void checkProjection(int iter, bool project)
        {
            MatrixXd a = MatrixXd::Ones(5, 5), b = -a;
            MatrixXd expected = a;
            if (project) {
                expected.setIdentity();
                expected(0, 1) = expected(1, 0) = 1.;
            }
            if constexpr (restricted) this->DIISStep(iter, a);
            else this->DIISStep(iter, a, b);
            if (a != expected || (!restricted && b != -expected))
                throw std::runtime_error("Incorrect atomic parity blocks or DIIS projection window");
        }
    };

    template<class HF> void checkAtom(const Chemistry::Basis& basis)
    {
        Probe<HF> hf;
        Systems::Molecule atom;
        atom.atoms = { *basis.FindAtomByZ(hf.restricted ? 4 : 3) };
        atom.alphaElectrons = 2;
        atom.betaElectrons = hf.restricted ? 2 : 1;
        atom.Init();
        for (bool orthonormal : { false, true }) {
            hf.useOrthonormalBasis = orthonormal;
            hf.Init(&atom);
            if (hf.numberOfOrbitals != 5 || !hf.AtomicSymmetryActive())
                throw std::runtime_error("Atomic symmetry unavailable for STO-3G Be/Li");
            hf.checkProjection(1, true);
            hf.checkProjection(hf.maxDIISiterations, false);
            hf.UseDIIS = false;
            if (hf.AtomicSymmetryActive()) throw std::runtime_error("Symmetry active on the physical SCF check");
            hf.checkProjection(1, false);
            hf.UseDIIS = true;
            const int limit = hf.maxDIISiterations;
            hf.maxDIISiterations = 0;
            if (hf.AtomicSymmetryActive()) throw std::runtime_error("Symmetry active with no DIIS iterations");
            hf.maxDIISiterations = limit;
        }

        hf.Init(&atom);
        hf.Calculate();
        if (!hf.converged || !hf.physicalSteps)
            throw std::runtime_error("Orthonormal atomic SCF failed the unprojected check");

        // Rotate the degenerate virtual subspace. Bright CIS and UCIS seeds
        // must still resolve to three different Cartesian components.
        const Eigen::JacobiRotation<double> rotation(.8, .6);
        if constexpr (hf.restricted) hf.C.applyOnTheRight(2, 3, rotation);
        else hf.Cplus.applyOnTheRight(2, 3, rotation);
        HartreeFock::DeltaSCFOptions opt;
        opt.cisGuided = true;
        double gap = 0.;
        for (int axis = 0; axis < 3; ++axis) {
            opt.cisRoot = axis + 1;
            const auto result = HartreeFock::CalculateDeltaSCF(hf, opt);
            const auto& line = result.spectrum.transitions.at(0);
            if (!axis) gap = line.energy;
            const auto& mu = line.transitionDipole;
            const double moment[] = { mu.X, mu.Y, mu.Z };
            if (!(std::abs(line.energy - gap) < 1.e-8 && std::abs(moment[axis]) > 1.e-4 &&
                  std::abs(moment[(axis + 1) % 3]) < 1.e-8 && std::abs(moment[(axis + 2) % 3]) < 1.e-8))
                throw std::runtime_error("CIS-guided atomic Delta-SCF lost a bright P component");
        }

        // Direct RHF and UHF starts take AO columns even in the unit metric.
        const auto energy = hf.GetTotalEnergy();
        if constexpr (hf.restricted)
            hf.StartFromOccupied(hf.C.leftCols(2), HartreeFock::OccupationTracking::MOM);
        else
            hf.StartFromOccupied(hf.Cplus.leftCols(2), hf.Cminus.leftCols(1), HartreeFock::OccupationTracking::MOM);
        hf.Calculate();
        if (!(hf.converged && std::abs(energy - hf.GetTotalEnergy()) < 1.e-9))
            throw std::runtime_error("Orthonormal SCF changed an occupied-space restart");

        atom.ElectricField.Y = .001;
        hf.Init(&atom);
        if (hf.AtomicSymmetryActive()) throw std::runtime_error("Atomic symmetry active in an electric field");
        hf.checkProjection(1, false);
        atom.ElectricField.Y = 0.;
        hf.enforceAtomicSymmetry = false;
        hf.Init(&atom);
        if (hf.AtomicSymmetryActive()) throw std::runtime_error("Atomic symmetry opt-out ignored");
        hf.checkProjection(1, false);
    }

    template<class HF> void checkScan(const Chemistry::Basis& basis)
    {
        Systems::Molecule mol;
        mol.atoms = { *basis.FindAtomByZ(3), *basis.FindAtomByZ(1) };
        mol.alphaElectrons = mol.betaElectrons = 2;
        mol.Init();
        Probe<HF> ao, work;
        ao.useOrthonormalBasis = false;
        work.useOrthonormalBasis = work.reuseDensity = true;
        for (double z : { 3., 3.1 }) {
            mol.atoms[1].SetPosition(Vector3D<double>(0., 0., z));
            ao.Init(&mol);
            work.Init(&mol);
            if (work.AtomicSymmetryActive()) throw std::runtime_error("Atomic symmetry applied to LiH");
            const auto& S = work.GetOverlapMatrix().matrix;
            if (z == 3.) work.checkCore();
            else {
                MatrixXd density;
                if constexpr (work.restricted) density = work.DensityMatrix;
                else density = work.DensityMatrixPlus + work.DensityMatrixMinus;
                if (!(std::abs((density * S).trace() - 4.) < 1.e-9))
                    throw std::runtime_error("Orthonormal SCF lost the previous density during a scan");
            }
            ao.Calculate();
            work.Calculate();
            if (!(ao.converged && work.converged && S.isApprox(ao.GetOverlapMatrix().matrix) &&
                  work.h.isApprox(ao.h) && std::abs(work.GetTotalEnergy() - ao.GetTotalEnergy()) < 1.e-9 &&
                  std::abs(work.CalculateAtomicCharge(0) - ao.CalculateAtomicCharge(0)) < 1.e-8 &&
                  (work.GetMoment() - ao.GetMoment()).Length() < 1.e-8 &&
                  std::abs(work.CalculateMp2Energy() - ao.CalculateMp2Energy()) < 1.e-9))
                throw std::runtime_error("Orthonormal SCF changed LiH energies, charge or dipole");
            auto checkAO = [&](const MatrixXd& c, const MatrixXd& density, const MatrixXd& expected) {
                if (!(c.transpose() * S * c).isIdentity(1.e-10) || !density.isApprox(expected, 1.e-8))
                    throw std::runtime_error("Public orbitals or densities are not in the original AO basis");
            };
            if constexpr (work.restricted) checkAO(work.C, work.DensityMatrix, ao.DensityMatrix);
            else {
                checkAO(work.Cplus, work.DensityMatrixPlus, ao.DensityMatrixPlus);
                checkAO(work.Cminus, work.DensityMatrixMinus, ao.DensityMatrixMinus);
            }
        }
    }

    inline void run(const Chemistry::Basis& basis)
    {
        if (!basis.Supports(3, 4) || !basis.FindAtomByZ(1))
            throw std::runtime_error("Missing H, Li or Be STO-3G functions");
        checkScan<RestrictedHartreeFock>(basis);
        checkScan<UnrestrictedHartreeFock>(basis);
        checkAtom<RestrictedHartreeFock>(basis);
        checkAtom<UnrestrictedHartreeFock>(basis);
    }
}
