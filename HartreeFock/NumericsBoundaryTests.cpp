// Regression for Eigen allocations crossing the numerical-library boundary.
#include "Basis.h"
#include "BasisSets.h"
#include "BondLengthScan.h"
#include "ChemUtils.h"
#include "Constants.h"
#include "SpinOrbital.h"
#include "SpinOrbitalSpace.h"
#include "RestrictedHartreeFock.h"
#include "UnrestrictedHartreeFock.h"
#include "RestrictedCCSD.h"
#include "RestrictedConfigurationIInteractionSingles.h"
#include "UnrestrictedConfigurationInteractionSingles.h"
#include "ElectronicSpectrum.h"
#include "PostHF.h"
#include "MOIntegrals.h"
#include "SpinOrbitalsElectronElectronIntegralsRepository.h"
#include "SpinOrbitalMP2.h"
#include "CISAmplitudeMap.h"
#include "CISDCorrection.h"
#include "TDHFDavidson.h"
#include "CISRoots.h"
#include "CCSpace.h"
#include "EOMCISGuess.h"
#include "EOMDavidson.h"
#include "EOMCCSD.h"
#include "EOMTriples.h"
#include "CCTriples.h"
#include "BiorthogonalTransitionTests.h"
#include "SpinProjectedTransitionTests.h"
#include "NOCIKernelTests.h"
#include "NOCITests.h"
#include "DeltaSCFTests.h"
#include "OrthonormalSCFTests.h"
#include "GroundTriplesTests.h"
#include "PostHFScanTests.h"

#include <cmath>
#include <iostream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <tuple>
#include <type_traits>
#include <Eigen/Eigenvalues>
#include <string>
#include <algorithm>
#include <vector>
#include <filesystem>
#include <limits>


namespace {
	// The molecular energy tolerances are too loose to detect a stale conversion.
	static_assert(Hartree == 27.211386245981 && Bohr == 0.529177210544, "CODATA 2022 energy and length");
	static_assert(DebyePerAtomicUnit > 2.54174647146 && DebyePerAtomicUnit < 2.54174647148, "Dipole conversion");

	static_assert(
		HartreeFock::SpinOrbital{
			HartreeFock::Spin::Alpha, 2
		}.interleavedIndex() == 5);

	static_assert(
		HartreeFock::SpinOrbital{
			HartreeFock::Spin::Beta, 2
		}.interleavedIndex() == 4);

	static_assert(
		HartreeFock::SpinOrbital{ HartreeFock::Spin::Alpha, 2 } !=
		HartreeFock::SpinOrbital{ HartreeFock::Spin::Beta, 2 });

	void checkCISDV(HartreeFock::SpinOrbitalMP2& mp2, const HartreeFock::CISDCorrection& correction)
	{
		const auto& space = mp2.space();
		const auto& t = mp2.amplitudes();

		auto& eri = mp2.integrals();

		const int no = space.numberOfOccupied();
		const int nv = space.numberOfVirtual();

		Eigen::MatrixXd x =
			Eigen::MatrixXd::Zero(no, nv);

		for (int i = 0; i < no; ++i)
			for (int a = 0; a < nv; ++a)
				if (space.occupied(i).spin == space.virtualOrbital(a).spin)
					x(i, a) = 1. + i * nv + a;

		if (x.squaredNorm() == 0.)
			return;

		x.normalize();

		Eigen::MatrixXd expected = Eigen::MatrixXd::Zero(no, nv);

		// Literal six-index expression for small regression cases.
		for (int j = 0; j < no; ++j)
			for (int k = 0; k < no; ++k)
				for (int b = 0; b < nv; ++b)
					for (int c = 0; c < nv; ++c)
					{
						const double g = eri.antisymmetrized(space.occupied(j), space.occupied(k), space.virtualOrbital(b), space.virtualOrbital(c));

						for (int i = 0; i < no; ++i)
							for (int a = 0; a < nv; ++a)
								expected(i, a) += 0.5 * g * (x(i, b) * t(j, k, c, a) + x(j, a) * t(i, k, c, b) + 2. * x(j, b) * t(i, k, a, c));
					}

		const auto V = correction.computeV(x);

		if (V.rows() != no || V.cols() != nv || !((V - expected).norm() < 1e-10))
			throw std::runtime_error("Incorrect CIS(D) intermediate V");
	}

	template<class HF> void checkSpinOrbitalMP2(HF& hf)
	{
		const double reference = hf.CalculateMp2Energy();

		HartreeFock::SpinOrbitalMP2 mp2(hf);

		const auto& space = mp2.space();
		const auto& t = mp2.amplitudes();

		auto& eri = mp2.integrals();

		const int no = space.numberOfOccupied();
		const int nv = space.numberOfVirtual();

		double energy = 0.;
		Eigen::MatrixXd expectedA = Eigen::MatrixXd::Zero(nv, nv);
		Eigen::MatrixXd expectedB = Eigen::MatrixXd::Zero(no, no);

		for (int i = 0; i < no; ++i)
			for (int j = 0; j < no; ++j)
				for (int a = 0; a < nv; ++a)
					for (int b = 0; b < nv; ++b)
					{
						const double g = eri.antisymmetrized(space.occupied(i), space.occupied(j), space.virtualOrbital(a), space.virtualOrbital(b));

						const double D = space.occupiedEnergy(i) + space.occupiedEnergy(j) - space.virtualEnergy(a) - space.virtualEnergy(b);

						const double x = t(i, j, a, b);

						if (!(std::abs(D * x - g) < 1e-10 &&
							std::abs(x + t(j, i, a, b)) < 1e-10 &&
							std::abs(x + t(i, j, b, a)) < 1e-10 &&
							(g != 0. || std::abs(x) < 1e-10)))
							throw std::runtime_error("Incorrect spin MP2 amplitude");

						energy += 0.25 * g * x;
						if (i < j)
							for (int c = 0; c < nv; ++c)
								expectedA(c, a) -= g * t(i, j, c, b);

						if (a < b)
							for (int k = 0; k < no; ++k)
								expectedB(k, i) -= g * t(k, j, a, b);
					}

		if (!(std::abs(energy - reference) < 1e-10))
			throw std::runtime_error("Incorrect spin MP2 energy");

		const HartreeFock::CISDCorrection correction(mp2);

		const auto& A = correction.intermediateA();
		const auto& B = correction.intermediateB();

		if (A.rows() != nv || A.cols() != nv || B.rows() != no || B.cols() != no ||
			!((A - expectedA).norm() < 1e-10 && (B - expectedB).norm() < 1e-10))
			throw std::runtime_error("Incorrect CIS(D) intermediates");

		if (!(std::abs(A.trace() + 2. * reference) < 1e-10 && std::abs(B.trace() + 2. * reference) < 1e-10))
			throw std::runtime_error("Incorrect CIS(D) intermediate traces");

		checkCISDV(mp2, correction);
	}

	void checkSpinOrbitalSpace()
	{
		using namespace HartreeFock;

		// Lithium-like occupation.
		SpinOrbitalSpace space(
			{ true, true, false, false },
			{ true, false, false, false });

		if (space.numberOfOccupied() != 3 || space.numberOfVirtual() != 5)
			throw std::runtime_error("Incorrect spin orbital space dimensions");

		if (space.occupied(2) != SpinOrbital{ Spin::Alpha, 1 })
			throw std::runtime_error("Incorrect occupied orbital");

		if (space.virtualOrbital(0) != SpinOrbital{ Spin::Beta, 1 })
			throw std::runtime_error("Incorrect virtual orbital");

		// Check both directions of the mapping.

		for (int i = 0; i < space.numberOfOccupied(); ++i)
		{
			const auto location = space.locate(space.occupied(i));

			if (!location.occupied || location.index != i)
				throw std::runtime_error("Incorrect occupied mapping");
		}

		for (int a = 0; a < space.numberOfVirtual(); ++a)
		{
			const auto location = space.locate(space.virtualOrbital(a));

			if (location.occupied || location.index != a)
				throw std::runtime_error("Incorrect virtual mapping");
		}
	}

	HartreeFock::SpinOrbital spinOrbitalFromIndex(int index)
	{
		using namespace HartreeFock;

		return {
			index % 2 ? Spin::Alpha : Spin::Beta,
			index / 2
		};
	}

	void checkRestrictedSpinOrbitalSpace(const HartreeFock::RestrictedHartreeFock& hf)
	{
		using namespace HartreeFock;

		const SpinOrbitalSpace space(hf);

		if (!space.hasEnergies())
			throw std::runtime_error("Missing restricted orbital energies");

		const int nocc = static_cast<int>(hf.nrOccupiedLevels);
		const int nvirt = hf.numberOfOrbitals - nocc;

		if (space.numberOfOccupied() != 2 * nocc || space.numberOfVirtual() != 2 * nvirt)
			throw std::runtime_error("Incorrect restricted spin orbital dimensions");

		for (int i = 0; i < space.numberOfOccupied(); ++i)
		{
			const auto& orbital = space.occupied(i);

			if (space.occupiedEnergy(i) != hf.eigenvals(orbital.mo))
				throw std::runtime_error("Incorrect occupied RHF energy");
		}

		for (int a = 0; a < space.numberOfVirtual(); ++a)
		{
			const auto& orbital = space.virtualOrbital(a);

			if (space.virtualEnergy(a) != hf.eigenvals(orbital.mo))
				throw std::runtime_error("Incorrect virtual RHF energy");
		}
	}

	void checkRestrictedMOIntegrals(HartreeFock::RestrictedHartreeFock& hf)
	{
		using namespace HartreeFock;

		MOIntegrals eri(hf);

		GaussianIntegrals::MolecularOrbitalsIntegralsRepository reference(hf.integralsRepository);

		// Independent AO contraction for the small H2 and water fixtures.
		auto direct = [&](int p, int q, int r, int s) {
			double value = 0.;
			const int n = hf.numberOfOrbitals;
			for (int i = 0; i < n; ++i)
				for (int j = 0; j < n; ++j)
					for (int k = 0; k < n; ++k)
						for (int l = 0; l < n; ++l)
							value += hf.C(i, p) * hf.C(j, q) * hf.C(k, r) * hf.C(l, s)
								* hf.integralsRepository.getElectronElectron(i, j, k, l);
			return value;
		};

		auto checkIntegral = [&](int p, int q, int r, int s)
			{
				const double expected = direct(p, q, r, s);
				const double value = reference.getElectronElectron(p, q, r, s, hf.C);
				if (!(std::abs(value - expected) < 1e-12))
					throw std::runtime_error("Restricted MO integral differs from direct AO contraction");

				for (int swap = 0; swap < 8; ++swap) {
					const int i = swap & 1 ? q : p, j = swap & 1 ? p : q;
					const int k = swap & 2 ? s : r, l = swap & 2 ? r : s;
					const double permuted = swap & 4 ? reference.getElectronElectron(k, l, i, j, hf.C)
						: reference.getElectronElectron(i, j, k, l, hf.C);
					if (permuted != value)
						throw std::runtime_error("Restricted MO permutations must agree exactly");
				}

				for (Spin left : { Spin::Alpha, Spin::Beta })
				{
					for (Spin right : { Spin::Alpha, Spin::Beta })
					{
						const double actual =
							eri.get(left, p, q, right, r, s);

						if (!(std::abs(actual - expected) < 1e-12))
							throw std::runtime_error("Incorrect restricted MO integral");
					}
				}
			};

		checkIntegral(0, 0, 0, 0);
		checkIntegral(0, 0, 1, 1);
		checkIntegral(0, 1, 0, 1);
		checkIntegral(1, 1, 1, 1);
		if (hf.numberOfOrbitals >= 6) checkIntegral(0, 1, 3, 5);

		// Repeat to exercise the cached result.
		checkIntegral(0, 0, 1, 1);

		GaussianIntegrals::SpinOrbitalsElectronElectronIntegralsRepository spinReference(hf.numberOfOrbitals);

		spinReference.Compute(reference, hf.C);

		const int n = 2 * hf.numberOfOrbitals;

		for (int p = 0; p < n; ++p)
		{
			for (int q = 0; q < n; ++q)
			{
				for (int r = 0; r < n; ++r)
				{
					for (int s = 0; s < n; ++s)
					{
						const double expected = spinReference(p, q, r, s);

						const double actual = eri.antisymmetrized(spinOrbitalFromIndex(p), spinOrbitalFromIndex(q), spinOrbitalFromIndex(r), spinOrbitalFromIndex(s));

						if (!(std::abs(actual - expected) < 1e-10))
							throw std::runtime_error("Incorrect antisymmetrized RHF integral");
					}
				}
			}
		}

		// Lazy mixed-spin transforms must retain their right-hand coefficients
		// and keep (alpha alpha | beta beta) distinct from its pair reversal.
		Eigen::MatrixXd right = hf.C;
		right.col(0).swap(right.col(1));
		GaussianIntegrals::MolecularOrbitalsIntegralsRepository mixed(hf.integralsRepository, right);
		right.setZero();
		if (!(std::abs(mixed.getElectronElectron(0, 0, 1, 1, hf.C) - direct(0, 0, 0, 0)) < 1e-12 &&
			std::abs(mixed.getElectronElectron(1, 1, 0, 0, hf.C) - direct(1, 1, 1, 1)) < 1e-12))
			throw std::runtime_error("Incorrect mixed-spin integral packing");

		GaussianIntegrals::MolecularOrbitalsIntegralsRepository invalid(hf.integralsRepository);
		const auto nWrong = hf.C.rows() + 1;
		try {
			invalid.getElectronElectron(0, 0, 0, 0, Eigen::MatrixXd::Identity(nWrong, nWrong));
			throw std::runtime_error("Accepted an MO transform larger than the stored AO data");
		}
		catch (const std::invalid_argument&) {}

		// The AO overload creates a temporary MO repository. Computing a second
		// basis must replace the first and survive destruction of the coefficients.
		{
			Eigen::MatrixXd swapped = hf.C;
			swapped.col(0).swap(swapped.col(1));
			spinReference.Compute(hf.integralsRepository, swapped);
		}
		if (!(std::abs(spinReference(0, 1, 0, 1) - direct(1, 1, 1, 1)) < 1e-12))
			throw std::runtime_error("Recomputed spin integral lost its transformed data");
	}

	Systems::Molecule neutralAtom(const Chemistry::Basis& basis, unsigned int z)
	{
		Systems::Molecule mol;
		for (const auto& atom : basis.atoms)
			if (atom.Z == z) { mol.atoms.push_back(atom); break; }
		if (mol.atoms.empty()) throw std::runtime_error("Atomic test basis missing");
		const auto [a, b] = Chemistry::ChemUtils::GetGroundStateElectronsForZ(z);
		mol.alphaElectrons = a;
		mol.betaElectrons = b;
		mol.Init();
		return mol;
	}

	// Evaluate the atomic determinant energy without using DIIS orbital energies.
	double directEnergy(const HartreeFock::HartreeFockAlgorithm& hf,
		const Eigen::MatrixXd& pa, const Eigen::MatrixXd& pb)
	{
		const Eigen::MatrixXd p = pa + pb;
		double e = (p * hf.h).trace();
		const auto& eri = hf.integralsRepository;
		const int n = hf.numberOfOrbitals;
		for (int i = 0; i < n; ++i)
			for (int j = 0; j < n; ++j)
				for (int k = 0; k < n; ++k)
					for (int l = 0; l < n; ++l)
						e += 0.5 * (p(i, j) * p(k, l) * eri.getElectronElectron(i, j, k, l)
							- (pa(i, j) * pa(k, l) + pb(i, j) * pb(k, l)) * eri.getElectronElectron(i, l, k, j));
		return e;
	}

	void checkAtomicScf(const Chemistry::Basis& basis)
	{
		HartreeFock::UnrestrictedHartreeFock u;
		u.addAsymmetry = false;
		u.alpha = 0.3;
		u.initGuess = 1.75;
		u.normalIterAfterDIIS = 0;
		// Reuse a solver across atoms with different orbital counts, as in a scan.
		for (unsigned int z : {6u, 1u, 8u}) {
			auto mol = neutralAtom(basis, z);
			u.Init(&mol);
			const double e = u.CalculateWithOptionalMp2(false);
			const double direct = directEnergy(u, u.DensityMatrixPlus, u.DensityMatrixMinus);
			if (!u.converged || !u.UseDIIS || !(std::abs(e - direct) < 1e-9))
				throw std::runtime_error("UHF DIIS energy differs from the final determinant");
			const double expected = z == 6 ? -37.198392564 : z == 8 ? -73.804150233 : -0.46658184956;
			if (!(std::abs(e - expected) < 1e-7))
				throw std::runtime_error("Incorrect atomic STO-3G ground-state energy");

			if (z == 1)
			{
				HartreeFock::UnrestrictedConfigurationInteractionSingles ucis(u);

				const auto uov = ucis.getOccupiedVirtualPositionMatrix();

				if (uov.rows() != 0 || uov.cols() != 3)
					throw std::runtime_error("Expected 0 x 3 positions for H/STO-3G");

				Eigen::VectorXd spinSquared = Eigen::VectorXd::Ones(1);

				const auto uSpec = ucis.getUCISSpectrum(&spinSquared);

				if (spinSquared.size() != 0)
					throw std::runtime_error("Expected empty H/STO-3G UCIS spin vector");

				if (!uSpec.transitions.empty() || uSpec.reference.type != Spectral::SpectrumReference::Type::UHF)
					throw std::runtime_error("Expected empty H/STO-3G UCIS spectrum");

				const auto td = ucis.getUTDHFSpectrum();

				if (!td.transitions.empty() || td.reference.type != Spectral::SpectrumReference::Type::UHF)
					throw std::runtime_error("Expected empty H/STO-3G UTDHF spectrum");
			}
		}

		auto closed = neutralAtom(basis, 10);
		HartreeFock::RestrictedHartreeFock r;
		r.alpha = 0.3;
		r.initGuess = 1.75;
		r.normalIterAfterDIIS = 0;
		r.Init(&closed);
		const double e = r.Calculate();
		const Eigen::MatrixXd spin = 0.5 * r.DensityMatrix;
		if (!r.converged || !(std::abs(e - directEnergy(r, spin, spin)) < 1e-9))
			throw std::runtime_error("RHF DIIS energy differs from the final determinant");
	}

	Systems::Molecule diatomic(const Chemistry::Basis& basis, unsigned int z1, unsigned int z2)
	{
		Systems::Molecule mol;
		for (unsigned int z : {z1, z2})
			for (const auto& atom : basis.atoms)
				if (atom.Z == z) { mol.atoms.push_back(atom); break; }
		if (mol.atoms.size() != 2) throw std::runtime_error("Diatomic test basis missing");
		mol.alphaElectrons = mol.betaElectrons = (z1 + z2) / 2;
		mol.Init();
		return mol;
	}

	struct UnrestrictedProbe : HartreeFock::UnrestrictedHartreeFock
	{
		using HartreeFock::UnrestrictedHartreeFock::startFromDensity;
	};

	// Carrying the converged density along a scan must reach stretched geometries where the initial guess fails.
	void checkDensityReuse(const Chemistry::Basis& basis)
	{
		auto place = [](Systems::Molecule& mol, double angstroms) {
			mol.atoms[1].SetPosition(Vector3D<double>(angstroms / Bohr, 0., 0.));
			};

		auto hydrogenFluoride = diatomic(basis, 1, 9);
		HartreeFock::RestrictedHartreeFock r;
		r.alpha = 0.3;
		r.initGuess = 1.75;
		r.normalIterAfterDIIS = 0;
		r.reuseDensity = true;
		double e = 0.;
		for (double distance : {0.9, 1.4, 1.9, 2.4, 2.9}) {
			place(hydrogenFluoride, distance);
			r.Init(&hydrogenFluoride);
			e = r.Calculate();
			const Eigen::MatrixXd spin = 0.5 * r.DensityMatrix;
			const double direct = directEnergy(r, spin, spin) + hydrogenFluoride.NuclearRepulsionEnergy();
			if (!r.converged || !(std::abs(e - direct) < 1e-8))
				throw std::runtime_error("Stretched HF molecule did not converge from the previous density");
		}
		// Reference from a fine scan which had 0.03 angstrom between the points.
		if (!(std::abs(e + 98.122949474) < 1e-7))
			throw std::runtime_error("Incorrect stretched HF molecule energy");

		// A different basis size must fall back to the initial guess.
		auto hydrogen = diatomic(basis, 1, 1);
		place(hydrogen, 0.7);
		r.Init(&hydrogen);
		if (!(std::abs(r.Calculate() + 1.117349035) < 1e-7) || !r.converged)
			throw std::runtime_error("A density for another molecule was reused");

		// Starting from the symmetric solution, the spin symmetry still has to break when the bond is stretched.
		// The steps are small on purpose, bigger ones might break it by accident.
		UnrestrictedProbe u;
		u.alpha = 0.3;
		u.initGuess = 1.75;
		u.normalIterAfterDIIS = 0;
		u.addAsymmetry = true;
		u.reuseDensity = true;
		for (double distance : {0.7, 0.9, 1.1, 1.3, 1.5, 1.7}) {
			place(hydrogen, distance);
			u.Init(&hydrogen);
			e = u.Calculate();
			if (!u.converged) throw std::runtime_error("UHF H2 scan did not converge");
		}
		if (!(std::abs(e + 0.945042229) < 1e-7))
			throw std::runtime_error("UHF H2 scan kept the spin symmetric solution");

		// The symmetry is broken now, so the density is used.
		place(hydrogen, 1.9);
		u.Init(&hydrogen);
		if (!u.startFromDensity || !(std::abs(u.Calculate() + 0.938948134) < 1e-7) || !u.converged)
			throw std::runtime_error("UHF H2 did not continue from the previous density");

		{
			HartreeFock::UnrestrictedConfigurationInteractionSingles ucis(u);

			const double s2 = ucis.getGroundStateSpinSquared();
			const auto& S = u.GetOverlapMatrix().matrix;

			const double expected = 1. - (u.DensityMatrixPlus * S * u.DensityMatrixMinus * S).trace();

			if (!(std::abs(s2 - expected) < 1e-8))
				throw std::runtime_error("UHF spin disagrees with density matrix result");

			if (!(std::abs(s2 - 0.9233427449) < 1e-7))
				throw std::runtime_error("Incorrect stretched H2 spin contamination");
		}

		// Same basis size, but one electron less.
		place(hydrogen, 0.7);
		hydrogen.betaElectrons = 0;
		u.Init(&hydrogen);
		if (u.startFromDensity)
			throw std::runtime_error("A density with another electron count was reused");
		if (!(std::abs(u.Calculate() + 0.521885562) < 1e-7) || !u.converged)
			throw std::runtime_error("Incorrect H2+ energy after a scan");
	}

	void checkDensityMetric(Systems::Molecule& hydrogen)
	{
		// For initially empty densities, the norm is the quadrature sum of
		// orbital occupations, even in the nonorthogonal H2 AO basis.
		HartreeFock::RestrictedHartreeFock r;
		HartreeFock::UnrestrictedHartreeFock u;
		r.Init(&hydrogen);
		u.Init(&hydrogen);
		if (!(std::abs(r.Step(0) - 2.) < 1e-12 && std::abs(u.Step(0) - std::sqrt(2.)) < 1e-12))
			throw std::runtime_error("Incorrect initial SCF density norm");

		// Break H2 symmetry to force a nonzero update, then independently
		// measure its undamped norm using Tr(dP S dP S) for each density.
		r.alpha = u.alpha = 0.25;
		r.h(0, 0) += 0.2;
		u.h(0, 0) += 0.2;
		const Eigen::MatrixXd old = r.DensityMatrix;
		const Eigen::MatrixXd plus = u.DensityMatrixPlus, minus = u.DensityMatrixMinus;
		const double rhf = r.Step(1), uhf = u.Step(1);
		auto squared = [&](const Eigen::MatrixXd& mixedChange) {
			const Eigen::MatrixXd ds = mixedChange * r.GetOverlapMatrix().matrix;
			return (ds * ds).trace();
		};
		const double expectedR = std::sqrt(squared(r.DensityMatrix - old)) / r.alpha;
		const double expectedU = std::sqrt(squared(u.DensityMatrixPlus - plus)
			+ squared(u.DensityMatrixMinus - minus)) / u.alpha;
		if (!(rhf > 1e-4 && uhf > 1e-4 && std::abs(rhf - expectedR) < 1e-12 && std::abs(uhf - expectedU) < 1e-12))
			throw std::runtime_error("SCF must check the unmixed orthonormal density change");
	}

	void checkCoreSymmetry(Systems::Molecule& hydrogen)
	{
		HartreeFock::RestrictedHartreeFock hf;
		hf.normalIterAfterDIIS = 0;
		hf.Init(&hydrogen);
		hf.Calculate();
		if (!hf.converged) throw std::runtime_error("H2 symmetry test failed to converge");

		HartreeFock::RestrictedConfigurationIInteractionSingles cis(&hf);
		hf.h(0, 1) += 1e-11;
		if (!cis.Init()) throw std::runtime_error("CIS rejected a roundoff-sized core asymmetry");

		hf.h(0, 1) += 0.1;
		try { cis.Init(); }
		catch (const std::runtime_error&) { return; }
		throw std::runtime_error("CIS silently symmetrized a corrupted core Hamiltonian");
	}

	void checkPostHF(Systems::Molecule& molecule)
	{
		struct Probe : HartreeFock::RestrictedHartreeFock {
			using RestrictedHartreeFock::RestrictedHartreeFock;
			bool cancel = false;
			bool stale = false;
			int physicalSteps = 0;
			int mp2Calls = 0;
			double Step(int iter) override {
				const double change = RestrictedHartreeFock::Step(iter);
				// Model a stale DIIS energy even when the occupied space is stable.
				if (stale && UseDIIS) totalEnergy -= 1.;
				if (!UseDIIS) ++physicalSteps;
				if (cancel) terminate = true;
				return change;
			}
			double CalculateMp2Energy() override {
				++mp2Calls;
				return RestrictedHartreeFock::CalculateMp2Energy();
			}
		};

		Probe probe;
		probe.Init(&molecule);
		probe.cancel = true;
		probe.CalculateWithOptionalMp2(true);
		if (probe.converged || probe.mp2Calls) throw std::runtime_error("MP2 ran after cancellation");

		Probe exhausted(1);
		exhausted.Init(&molecule);
		bool rejected = false;
		try { exhausted.CalculateWithOptionalMp2(true); }
		catch (const std::runtime_error&) { rejected = true; }
		if (!rejected || exhausted.mp2Calls) throw std::runtime_error("MP2 accepted an unconverged reference");

		for (int extra : {0, 1, 3}) {
			Probe stale;
			stale.Init(&molecule);
			stale.stale = true;
			stale.normalIterAfterDIIS = extra;
			const double e = stale.Calculate();
			if (!stale.converged || !stale.UseDIIS || stale.physicalSteps < 2 ||
				stale.physicalSteps < extra || !(std::abs(e + 1.11671432506) < 1e-7))
				throw std::runtime_error("SCF accepted a stale DIIS energy without reconverging");
		}

		probe.terminate = false;
		probe.cancel = false;
		probe.normalIterAfterDIIS = 0;
		probe.Init(&molecule);
		const double e = probe.CalculateWithOptionalMp2(true);
		if (!probe.converged || probe.mp2Calls != 1 || !(std::abs(e + 1.129872196) < 1e-7))
			throw std::runtime_error("HF plus MP2 energy incorrect after restart");

		probe.VisitMp2Amplitudes([&](int, int, int, int, double) { probe.terminate = true; });
		if (!probe.terminate || probe.GetMP2Energy() != 0.)
			throw std::runtime_error("RHF kept a cancelled MP2 correction");
		probe.terminate = false;
		probe.eigenvals(1) = probe.eigenvals(0);
		try { probe.CalculateMp2Energy(); }
		catch (const std::runtime_error&) { return; }
		throw std::runtime_error("RHF accepted a zero MP2 denominator");
	}


	void checkBondLengthScan()
	{
		auto check = [](const BondLengthScan& scan, int workers, int count, double first)
			{
				if (!scan.IsValid() || scan.Count() != count ||
					std::abs(scan.Distance(scan.FirstIndex()) - first) > 1e-14)
					throw std::runtime_error("Incorrect first bond length or point count");

				double previous = 0.;
				int seen = 0;
				for (int worker = 0; worker < workers; ++worker)
				{
					const int begin = scan.Boundary(worker, workers);
					const int end = scan.Boundary(worker + 1, workers);
					if (begin >= end) throw std::runtime_error("Empty scan partition");
					for (int i = begin; i < end; ++i)
					{
						const double r = scan.Distance(i);
						if (!(r > previous && r <= scan.maximum) ||
							std::abs(r - (first + seen * scan.Step())) > 1e-14)
							throw std::runtime_error("Missing or repeated scan point");
						previous = r;
						++seen;
					}
				}
				if (seen != count || previous != scan.maximum)
					throw std::runtime_error("Incorrect final bond length");
			};

		for (int workers : { 1, 3, 20 })
		{
			check({ 0., 2., 80 }, workers, 80, 0.025);
			check({ 0.3, 2., 80 }, workers, 81, 0.3);
		}

		const double inf = std::numeric_limits<double>::infinity();
		const double nan = std::numeric_limits<double>::quiet_NaN();
		for (BondLengthScan bad : { BondLengthScan{ -1., 2., 80 }, { 0., 0., 80 },
			{ 1., 1., 80 }, { 2., 1., 80 }, { 0., inf, 80 }, { nan, 2., 80 },
			{ 0., nan, 80 }, { 0., 2., 0 }, { 0., 2., -1 }, { 0., 2., 1001 },
			{ 1., std::nextafter(1., 2.), 80 } })
			if (bad.IsValid()) throw std::runtime_error("Invalid bond scan was accepted");
	}

	void checkSpectrum()
	{
		using namespace Spectral;
		using Shape = ElectronicSpectrum::LineShape;

		auto near = [](double actual, double expected,
			const char* name)
			{
				if (!(std::abs(actual - expected) <
					1e-10 * (1. + std::abs(expected))))
					throw std::runtime_error(name);
			};

		ElectronicTransition t;

		t.energy = 0.15;
		t.transitionDipole = Vector3D<double>(1., 0., 2.);

		ElectronicSpectrum s;

		s.transitions.push_back(t);
		s.populations = { 0.8, 0.2 };

		near(t.getEnergyEV(), 4.08170793689715, "eV");
		near(t.getWavelengthNm(), 303.75568352753, "Wavelength");
		near(t.getWavenumberCmInv(), 32921.194704471, "Wavenumber");

		near(t.getOscillatorStrength(), 0.5, "Oscillator strength");
		near(t.getEinsteinA(), 361462631.0625, "Einstein A");

		near(s.getAbsorptionWeight(t), 0.4, "Absorption weight");
		near(s.getPhotonRate(t), 72292526.2125, "Photon rate");
		near(s.getEmittedPowerHartreePerSecond(t),
			10843878.931875, "Power");

		s.fwhmHartree = 0.01;

		for (auto shape : { Shape::Gaussian, Shape::Lorentzian })
		{
			s.lineShape = shape;

			const double peak = shape == Shape::Gaussian
				? 37.577491147986 : 25.464790894703;

			near(s.getAbsorptionDensity(0.150), peak, "Peak");

			near(s.getAbsorptionDensity(0.145),
				peak / 2., "Left half height");

			near(s.getAbsorptionDensity(0.155),
				peak / 2., "Right half height");
		}
	}

	void checkSpectrumUnits()
	{
		using namespace Spectral;
		using Unit = SpectrumUnit;
		using Shape = ElectronicSpectrum::LineShape;
		ElectronicTransition t;
		t.energy = 0.15;
		t.transitionDipole = Vector3D<double>(1., 0., 2.);
		ElectronicSpectrum s;
		s.transitions = { t };
		s.populations = { 0.8, 0.2 };
		s.fwhmHartree = 0.01;
		const SpectrumRange window{ 0.05 * Hartree, 0.25 * Hartree };
		const auto close = [](double a, double b) { return std::abs(a - b) < 1e-10 * (1. + std::abs(b)); };

		for (auto [unit, center] : std::vector<std::pair<Unit, double>>{
			{ Unit::ElectronVolt, 4.08170793689715 },{ Unit::Nanometer, 303.75568352753 },
			{ Unit::InverseCentimeter, 32921.194704471 },{ Unit::Terahertz, 986.952588074995 },
			{ Unit::HartreeEnergy, 0.15 } })
		{
			const auto axis = window.fromEV(unit);
			const auto roundTrip = axis.toEV(unit);
			if (!(axis.lower > 0. && axis.lower < center && center < axis.upper &&
				close(roundTrip.lower, window.lower) && close(roundTrip.upper, window.upper)))
				throw std::runtime_error("Spectrum range conversion failed");

			s.lineShape = Shape::Stick;
			const auto sticks = s.absorptionPlot(unit, window);
			if (sticks.points.size() != 1 || !close(sticks.points[0].first, center) ||
				!close(sticks.points[0].second, 0.4))
				throw std::runtime_error("Incorrect stick conversion");

			for (auto shape : { Shape::Gaussian, Shape::Lorentzian })
			{
				s.lineShape = shape;
				const auto plot = s.absorptionPlot(unit, window);
				if (plot.points.empty() || !close(plot.points.front().first, axis.lower) ||
					!close(plot.points.back().first, axis.upper))
					throw std::runtime_error("Incorrect profile endpoints");

				double area = 0.;
				for (std::size_t i = 1; i < plot.points.size(); ++i)
				{
					const auto [x, y] = plot.points[i];
					const auto [x0, y0] = plot.points[i - 1];
					if (!(x > x0 && std::isfinite(x) && y >= 0. && std::isfinite(y)))
						throw std::runtime_error("Invalid spectral coordinate");
					area += (x - x0) * (y0 + y) / 2.;
				}
				const double expected = shape == Shape::Gaussian ? 0.4 : 0.4 * 2. * std::atan(20.) / M_PI;
				if (!(std::abs(area - expected) < 1e-6))
					throw std::runtime_error("Spectrum unit change altered the integrated strength");
			}
		}

		const auto nm = SpectrumRange{ 0., 10. }.fromEV(Unit::Nanometer);
		if (!close(nm.lower, 123.9841984332) || nm.upper != 0.)
			throw std::runtime_error("Automatic wavelength limit did not switch ends");
		const auto fit = s.absorptionPlot(Unit::Nanometer);
		if (!(fit.range.lower > 0. && fit.range.lower < t.getWavelengthNm() &&
			fit.range.upper > t.getWavelengthNm() && fit.range.upper <= 2. * t.getWavelengthNm()))
			throw std::runtime_error("Invalid automatic wavelength bounds");

		s.lineShape = Shape::Stick;
		s.transitions.push_back(t);
		t.energy *= 2.;
		s.transitions.push_back(t);
		const auto sticks = s.absorptionPlot(Unit::Nanometer);
		if (sticks.points.size() != 2 || !close(sticks.points.front().first, t.getWavelengthNm()) ||
			!close(sticks.points.back().second, 0.8))
			throw std::runtime_error("Wavelength stick order or degeneracy error");
		if (!s.absorptionPlot(Unit::Nanometer, { 200., 400. }).points.empty())
			throw std::runtime_error("Energy range did not filter sticks");

		s.transitions.clear();
		const auto empty = s.absorptionPlot(Unit::Nanometer);
		if (!empty.points.empty() || !(empty.range.upper > empty.range.lower && std::isfinite(empty.range.upper)))
			throw std::runtime_error("Invalid empty wavelength spectrum");
	}

	// The graph uses photon energy in eV, so its area is the populated strength.
	void checkAbsorptionCurves()
	{
		using namespace Spectral;
		using Shape = ElectronicSpectrum::LineShape;
		ElectronicSpectrum s;
		ElectronicTransition t;
		t.energy = 0.15;
		t.transitionDipole = Vector3D<double>(1., 0., 2.);
		s.populations = { 0.8, 0.2 };
		s.transitions.push_back(t);

		const double center = t.getEnergyEV();
		const double width = center / 10.;
		const double maxEV = 2. * center;
		s.fwhmHartree = width / Hartree;
		for (auto shape : { Shape::Gaussian, Shape::Lorentzian })
		{
			s.lineShape = shape;
			const auto curve = s.sampleAbsorptionEV(maxEV);
			if (curve.empty() || curve.front().first != 0. || curve.back().first != maxEV)
				throw std::runtime_error("Absorption window mismatch");

			double area = 0.;
			for (std::size_t i = 1; i < curve.size(); ++i)
			{
				const auto [x, y] = curve[i];
				const auto [prevX, prevY] = curve[i - 1];
				if (!(x > prevX && y >= 0. && std::isfinite(y)))
					throw std::runtime_error("Invalid absorption samples");
				area += (x - prevX) * (y + prevY) / 2.;
			}

			// Lorentzian wings outside +/- 10 widths are excluded from this integral.
			const double expected = shape == Shape::Gaussian ? 0.4 : 0.4 * 2. * std::atan(20.) / M_PI;
			if (!(std::abs(area - expected) < 1e-6))
				throw std::runtime_error("Incorrect absorption area in eV");

			// Resolve a narrow peak between ordinary grid points and sum degenerate roots.
			auto narrow = s;
			narrow.transitions.push_back(t);
			const double tiny = 1e-4;
			narrow.fwhmHartree = tiny / Hartree;
			const auto points = narrow.sampleAbsorptionEV(100.);
			const double peak = 0.8 / tiny * (shape == Shape::Gaussian
				? 2. * std::sqrt(std::log(2.) / M_PI) : 2. / M_PI);
			for (int k : { -1, 0, 1 })
			{
				const double x = center + k * tiny / 2.;
				const auto it = std::lower_bound(points.begin(), points.end(), x,
					[](const auto& p, double value) { return p.first < value; });
				if (it == points.end() || std::abs(it->first - x) > 1e-10 ||
					!(std::abs(it->second / peak - (k ? 0.5 : 1.)) < 1e-8))
					throw std::runtime_error("Narrow absorption line is under-resolved");
			}

			const auto clipped = s.sampleAbsorptionEV(center - width / 2.);
			if (clipped.empty() || !(std::abs(clipped.back().second -
				s.getAbsorptionDensity(t.energy) / (2. * Hartree)) < 1e-10))
				throw std::runtime_error("Lost tail from a line outside the plot");
			const auto full = s.sampleAbsorptionEV();
			if (full.empty() || full.back().first < center + 4. * width)
				throw std::runtime_error("Missing absorption tail in automatic range");
		}

		const std::atomic_bool cancel{ true };
		bool cancelled = false;
		try { s.sampleAbsorptionEV(maxEV, &cancel); }
		catch (const std::runtime_error&) { cancelled = true; }
		if (!cancelled) throw std::runtime_error("Absorption sampling did not cancel");

		s.populations = { 1e-13 };
		if (s.sampleAbsorptionEV().empty())
			throw std::runtime_error("Weak absorption was lost");
		s.populations.clear();
		if (!s.sampleAbsorptionEV().empty())
			throw std::runtime_error("Unpopulated states produced absorption");
		s.transitions.clear();
		if (!s.sampleAbsorptionEV().empty())
			throw std::runtime_error("Empty spectrum produced absorption");

		for (double bad : { -1., std::numeric_limits<double>::infinity(),
			std::numeric_limits<double>::quiet_NaN() })
		{
			try { s.sampleAbsorptionEV(bad); }
			catch (const std::invalid_argument&) { continue; }
			throw std::runtime_error("Invalid photon energy limit was accepted");
		}

		for (double bad : { 0., -1., std::numeric_limits<double>::infinity(),
			std::numeric_limits<double>::quiet_NaN() })
		{
			s.fwhmHartree = bad;
			try { s.sampleAbsorptionEV(); }
			catch (const std::invalid_argument&) { continue; }
			throw std::runtime_error("Invalid FWHM was accepted");
		}
	}

	Systems::Molecule waterSTO3G(
		const Chemistry::Basis& basis,
		Vector3D<double> shift = {})
	{
		const auto h = neutralAtom(basis, 1).atoms.front();
		const auto o = neutralAtom(basis, 8).atoms.front();

		Systems::Molecule water;

		water.atoms = { o, h, h };

		water.atoms[0].position =
			Vector3D<double>(0., -0.143225816552, 0.) + shift;

		water.atoms[1].position =
			Vector3D<double>(1.638036840407, 1.136548822547, 0.) + shift;

		water.atoms[2].position =
			Vector3D<double>(-1.638036840407, 1.136548822547, 0.) + shift;

		water.alphaElectrons = water.betaElectrons = 5;

		water.Init();

		return water;
	}

	Systems::Molecule diffuseWater(const std::filesystem::path& directory, int extraLayers, bool spherical = false)
	{
		Chemistry::Basis basis;
		basis.Load((directory / "d-aug-cc-pvdz.0.nw").string());
		const auto h = neutralAtom(basis, 1).atoms.front();
		Systems::Molecule water;
		water.spherical = spherical;
		water.atoms = { h, neutralAtom(basis, 8).atoms.front(), h };
		for (auto& atom : water.atoms)
			Chemistry::Basis::AddDiffuseLayers(atom, extraLayers);

		const double angle = 104.508 * std::acos(-1.) / 360.;
		const double x = 0.95784 * std::cos(angle) / Bohr;
		const double y = 0.95784 * std::sin(angle) / Bohr;
		water.atoms[0].SetPosition({ x, y, 0. });
		water.atoms[2].SetPosition({ x, -y, 0. });
		water.alphaElectrons = water.betaElectrons = 5;
		water.Init();
		return water;
	}

	void checkDavidsonLines(const Spectral::ElectronicSpectrum& dense,
		const Spectral::ElectronicSpectrum& iterative, std::size_t count);

	// Opt-in integration regression. The 97-function diffuse water case takes
	// much longer than the small boundary fixtures. Values are from the
	// independent dense, four-pass MO transformation used for the benchmark.
	void checkDiffuseWater(const std::filesystem::path& directory)
	{
		auto water = diffuseWater(directory, 2);
		HartreeFock::RestrictedHartreeFock hf(160);
		hf.integralsRepository.SetUseLotsOfMemory(false);
		hf.alpha = 0.3;
		hf.initGuess = 1.75;
		hf.normalIterAfterDIIS = 0;
		hf.Init(&water);
		const double E = hf.Calculate();
		if (!(hf.numberOfOrbitals == 97 && hf.converged && std::abs(E + 76.042373344119) < 1e-8))
			throw std::runtime_error("Diffuse water RHF failed");

		HartreeFock::RestrictedConfigurationIInteractionSingles cis(&hf);
		if (!cis.Init()) throw std::runtime_error("Diffuse water CIS initialization failed");
		using Algorithm = Spectral::CISAlgorithm;
		const Spectral::ExcitationLimits automatic{ 5, 0. }, iterative{ 5, 0., Algorithm::Davidson };
		auto check = [](const Spectral::ElectronicSpectrum& spectrum, double a, double b) {
			if (spectrum.transitions.size() != 5)
				throw std::runtime_error("Unexpected diffuse water state count");
			// The CIS(D) correction reorders the lines. Match by parent ID.
			for (unsigned id : { 1u, 3u }) {
				const auto& lines = spectrum.transitions;
				const auto it = std::find_if(lines.begin(), lines.end(),
					[id](const auto& t) { return t.upperState == id; });
				if (it == lines.end() || !(it->getOscillatorStrength() > 0.03 &&
					std::abs(it->getEnergyEV() - (id == 1 ? a : b)) < 1e-6))
					throw std::runtime_error("Incorrect diffuse water excitation");
			}
		};
		// Five of 460 excitations now fit the dense range. Keep a forced
		// Davidson run as a separate check of the matrix-free implementation.
		const auto selected = cis.getSingletCISSpectrum(automatic);
		checkDavidsonLines(selected, cis.getSingletCISSpectrum(iterative), 5);
		check(selected, 8.64927172, 10.89033854);
		const auto triplet = cis.tripletRoots(iterative);
		const auto allTriplets = cis.tripletRoots(automatic);
		if (allTriplets.algorithm != Algorithm::Dense || allTriplets.eigenvalues().size() != 460 ||
			triplet.algorithm != Algorithm::Davidson || triplet.eigenvalues().size() != 5 ||
			!triplet.eigenvalues().isApprox(allTriplets.eigenvalues().head(5), 1.e-10))
			throw std::runtime_error("Automatic dense and Davidson water triplets disagree");
		const auto td = cis.getSingletTDHFSpectrum(automatic);
		checkDavidsonLines(td, cis.getSingletTDHFSpectrum(iterative), 5);
		check(td, 8.60571777, 10.86956666);
		check(cis.getSingletCISDSpectrum(iterative), 6.94248337, 9.18727499);
	}

	// Compare the spatial B blocks with the original spin-orbital TDHF matrix.
	void checkSpinAdaptedB(HartreeFock::RestrictedConfigurationIInteractionSingles& cis,
		int nOcc, int nVirt)
	{
		const int m = nOcc * nVirt;
		const auto Bs = cis.getSpinAdaptedSingletB();
		const auto Bt = cis.getSpinAdaptedTripletB();

		if (Bs.rows() != m || Bs.cols() != m || Bt.rows() != m || Bt.cols() != m ||
			!Bs.allFinite() || !Bt.allFinite() ||
			!Bs.isApprox(Bs.transpose()) || !Bt.isApprox(Bt.transpose()))
			throw std::runtime_error("Invalid spin-adapted B blocks");

		const auto full = cis.getTDHFMatrix();
		if (full.rows() != 8 * m || full.cols() != 8 * m)
			throw std::runtime_error("Unexpected spin-orbital TDHF dimensions");

		const auto Bso = full.topRightCorner(4 * m, 4 * m);
		Eigen::MatrixXd S = Eigen::MatrixXd::Zero(4 * m, m);
		Eigen::MatrixXd T = Eigen::MatrixXd::Zero(4 * m, m);
		const double c = 1. / std::sqrt(2.);

		for (int i = 0; i < nOcc; ++i)
			for (int a = 0; a < nVirt; ++a)
			{
				const int p = i * nVirt + a;
				const int alpha = (2 * i) * (2 * nVirt) + 2 * a;
				const int beta = (2 * i + 1) * (2 * nVirt) + 2 * a + 1;

				S(alpha, p) = c;
				S(beta, p) = c;
				T(alpha, p) = c;
				T(beta, p) = -c;
			}

		if (!((Bs - S.transpose() * Bso * S).norm() < 1e-10))
			throw std::runtime_error("Singlet B disagrees with spin-orbital TDHF");

		if (!((Bt - T.transpose() * Bso * T).norm() < 1e-10))
			throw std::runtime_error("Triplet B disagrees with spin-orbital TDHF");

		if (!((S.transpose() * Bso * T).norm() < 1e-10))
			throw std::runtime_error("Unexpected singlet-triplet coupling");
	}


	// CH+ at 2.13713 bohr, 26 Cartesian functions, all electrons correlated.
	// Olsen basis, Chem. Phys. Lett. 154, 380 (1989). Numerical basis data and
	// independent EOM-CCSD(T)(a)* excitation energies from CCpy at 1acfa2c97:
	// https://github.com/piecuch-group/ccpy/blob/1acfa2c97/tests/data/chplus/olsen_chplus.gbs
	// https://github.com/piecuch-group/ccpy/blob/1acfa2c97/tests/chplus/test_eomccsdtastar_chplus.py
	void checkCHPlusEOM()
	{
		std::istringstream input(R"(BASIS "ao basis" CARTESIAN PRINT
C S
  4231.61  0.002029
   634.882 0.015535
   146.097 0.075411
    42.4974 0.257121
    14.1892 0.596555
     1.9666 0.242517
C S
  5.1477 1.0
C S
  0.4962 1.0
C S
  0.1533 1.0
C S
  0.0150 1.0
C P
  18.1557 0.018534
   3.9864 0.115442
   1.1429 0.386206
   0.3594 0.640089
C P
  0.1146 1.0
C P
  0.0110 1.0
C D
  0.75 1.0
H S
  19.2406 0.032828
   2.8992 0.231208
   0.6534 0.817240
H S
  0.1776 1.0
H S
  0.0250 1.0
H P
  1.0 1.0
END
)");
		Chemistry::Basis basis;
		basis.Load(input);
		if (!basis.Supports(6, 1)) throw std::runtime_error("Missing CH+ basis");
		Systems::Molecule mol;
		mol.atoms = { *basis.FindAtomByZ(6), *basis.FindAtomByZ(1) };
		mol.atoms[1].SetPosition(Vector3D<double>(0., 0., 2.13713));
		mol.alphaElectrons = mol.betaElectrons = 3;
		mol.Init();
		HartreeFock::RestrictedHartreeFock hf;
		hf.UseDIIS = true;
		hf.normalIterAfterDIIS = 0;
		hf.Init(&mol);
		const double energy = hf.Calculate();
		if (!(mol.CountNumberOfContractedGaussians() == 26 && hf.converged &&
			std::abs(energy + 37.90276818369041) < 1.e-7))
			throw std::runtime_error("CH+ RHF failed");

		// The dark 1Delta pair is predominantly double excitations. A search
		// seeded only from singles may return the higher 1Sigma+ state instead.
		const auto spectrum = HartreeFock::EOMCCSD(hf).spectrum({ 3 }, true);
		const auto& lines = spectrum.transitions;
		constexpr double piEnergy = 0.1205517602 - 0.0017407286;
		constexpr double deltaEnergy = 0.2907349366 - 0.0235589830;
		if (!(lines.size() == 3 &&
			std::abs(lines[0].energy - piEnergy) < 5.e-7 &&
			std::abs(lines[1].energy - piEnergy) < 5.e-7 &&
			std::abs(lines[2].energy - deltaEnergy) < 5.e-7 &&
			lines[0].getOscillatorStrength() > 0. && lines[1].getOscillatorStrength() > 0. &&
			std::abs(lines[2].getOscillatorStrength()) < 1.e-8))
			throw std::runtime_error("Incorrect CH+ EOM-CCSD(T)(a)* roots");
	}

	void checkEOMWarningEdges()
	{
		using namespace Spectral;
		auto makeLine = [](double energy, double product) {
			ElectronicTransition t;
			t.energy = energy;
			t.transitionDipole = Vector3D<double>(1., 0., 0.);
			t.reverseTransitionDipole.emplace(product, 0., 0.);
			return t;
		};
		ElectronicSpectrum spectrum;
		// Nonfinite products, including overflow of two finite moments, must
		// still reach the sampler's error check instead of becoming dark states.
		const double inf = std::numeric_limits<double>::infinity();
		auto overflow = makeLine(1., -2.);
		overflow.transitionDipole.X = (std::numeric_limits<double>::max)();
		for (const auto& invalid : {makeLine(1., -inf), makeLine(1., inf),
				makeLine(1., std::numeric_limits<double>::quiet_NaN()), overflow})
		{
			if (invalid.hasNegativeEOMStrength() || std::isfinite(invalid.getDipoleStrength()) ||
				std::isfinite(invalid.getOscillatorStrength()))
				throw std::runtime_error("Nonfinite EOM product was classified as a finite transition");
			spectrum.transitions = { invalid };
			try { spectrum.absorptionPlot(SpectrumUnit::ElectronVolt); }
			catch (const std::invalid_argument&) { continue; }
			throw std::runtime_error("Nonfinite EOM product reached the absorption plot");
		}

		// A nearly dark stick should not hide the excluded state from the
		// automatic bounds. Two coincident weak sticks are visible together.
		const auto negative = makeLine(3., -.001);
		const auto weak = makeLine(1.5, 7.5e-13);
		spectrum.transitions = { negative, weak };
		const auto dark = spectrum.absorptionPlot(SpectrumUnit::ElectronVolt);
		const auto fixed = spectrum.absorptionPlot(SpectrumUnit::ElectronVolt, {10., 20.});
		if (!dark.points.empty() || !(dark.range.upper > negative.getEnergyEV()) ||
			fixed.range.lower != 10. || fixed.range.upper != 20.)
			throw std::runtime_error("An invisible EOM stick distorted automatic or explicit bounds");
		spectrum.transitions.push_back(weak);
		const auto grouped = spectrum.absorptionPlot(SpectrumUnit::ElectronVolt);
		if (grouped.points.size() != 1 || !(grouped.range.upper < negative.getEnergyEV()) ||
			std::abs(grouped.points.front().second - 1.5e-12) > 1.e-24)
			throw std::runtime_error("EOM warning range ignored a visible grouped stick");
		spectrum.transitions[0].energy = weak.energy;
		if (spectrum.absorptionPlot(SpectrumUnit::ElectronVolt).points != grouped.points)
			throw std::runtime_error("A negative EOM strength cancelled a degenerate bright line");
	}

	void checkEOMStrengths(HartreeFock::RestrictedHartreeFock& rhf, HartreeFock::UnrestrictedHartreeFock& uhf)
	{
		using HartreeFock::EOMCCSD;
		using namespace Spectral;
		checkEOMWarningEdges();
		// Independent 441-determinant water calculation, projected onto the
		// reference plus singles and doubles. UHF root 43 is singlet 19.
		auto checkRoot = [](const ElectronicSpectrum& s, unsigned int root) {
			const auto& line = s.transitions.at(root - 1);
			if (!(line.upperState == root && line.eomParentRoot == root && line.hasNegativeEOMStrength() &&
				line.reverseTransitionDipole && std::abs(line.energy - 1.223107436703) < 2.e-8 &&
				std::abs(line.getSignedDipoleStrength() + .00046247287967) < 2.e-9 &&
				std::abs(line.getSignedOscillatorStrength() + .00037710267893) < 2.e-9 &&
				line.getDipoleStrength() == 0. && line.getOscillatorStrength() == 0. && line.getEinsteinA() == 0.))
				throw std::runtime_error("Negative EOM strength lost its signed moments or produced physical intensity");
		};
		// A wide cutoff finishes with dense EOM after three iterative windows.
		// Asking for 46 of 140 roots keeps the final solve iterative.
		auto dense = EOMCCSD(uhf).spectrum({ 47, 1000. });
		const auto iterative = EOMCCSD(uhf).spectrum({ 46 });
		if (dense.transitions.size() != 47 || iterative.transitions.size() != 46 ||
			dense.cisAlgorithm != CISAlgorithm::Dense)
			throw std::runtime_error("Negative EOM strength changed the requested window or seed report");
		checkRoot(dense, 43);
		checkRoot(iterative, 43);
		const auto singlets = EOMCCSD(rhf).spectrum();
		checkRoot(singlets, 19);
		std::vector<unsigned int> warned;
		for (const auto& line : singlets.transitions)
			if (line.hasNegativeEOMStrength()) warned.push_back(line.upperState);
		if (warned != std::vector<unsigned int>{19, 38, 40})
			throw std::runtime_error("Incorrect negative EOM strength warnings in full water spectrum");
		const auto below = EOMCCSD(rhf).spectrum({ 0, 33.25 });
		if (below.transitions.size() != 18 || std::any_of(below.transitions.begin(), below.transitions.end(),
			[](const auto& line) { return line.hasNegativeEOMStrength(); }))
			throw std::runtime_error("An excluded EOM root produced a warning below its energy cutoff");

		// The star correction can reorder the states. A scan uses the parent
		// index, while the signed oscillator strength uses the shifted energy.
		const auto star = EOMCCSD(rhf).spectrum({ 20 }, true);
		const auto& bright = star.transitions.at(18);
		const auto& bad = star.transitions.at(19);
		if (!(bright.upperState == 19 && bright.eomParentRoot == 20 && bright.getOscillatorStrength() > 0. &&
			bad.upperState == 20 && bad.eomParentRoot == 19 && bad.hasNegativeEOMStrength() &&
			bad.getOscillatorStrength() == 0. && std::abs(bad.getSignedOscillatorStrength() + .0004226446791) < 2.e-9 &&
			std::abs(bad.energy - EOMCCSD(rhf).excitationEnergy(19, true)) < 2.e-8))
			throw std::runtime_error("Incorrect parent root or shifted EOM-CCSD(T)(a)* strength");

		// The next bright root must survive. Compare the plotted spectrum
		// against removing just the affected line, including profile tails.
		const auto& next = dense.transitions[43];
		if (next.upperState != 44 || next.hasNegativeEOMStrength() ||
			!(std::abs(next.getOscillatorStrength() - .000078340177) < 2.e-9))
			throw std::runtime_error("Lost a valid EOM line after a negative strength");
		auto reference = dense;
		reference.transitions.erase(reference.transitions.begin() + 42);
		using Shape = ElectronicSpectrum::LineShape;
		for (auto shape : {Shape::Stick, Shape::Gaussian, Shape::Lorentzian}) {
			dense.lineShape = reference.lineShape = shape;
			dense.fwhmHartree = reference.fwhmHartree = .01;
			const auto plot = dense.absorptionPlot(SpectrumUnit::ElectronVolt, {33., 34.});
			if (plot.points.empty() || (shape == Shape::Stick && plot.points.size() != 1) ||
				plot.points != reference.absorptionPlot(SpectrumUnit::ElectronVolt, {33., 34.}).points)
				throw std::runtime_error("Negative EOM strength contaminated the absorption plot");
		}
		ElectronicSpectrum excluded;
		excluded.transitions = { dense.transitions[42] };
		excluded.populations.assign(44, 1.);
		excluded.lineShape = Shape::Gaussian;
		excluded.fwhmHartree = .01;
		const auto& line = excluded.transitions.front();
		const auto empty = excluded.absorptionPlot(SpectrumUnit::Nanometer);
		if (!empty.points.empty() || !(empty.range.lower < line.getWavelengthNm() &&
				empty.range.upper > line.getWavelengthNm()) || excluded.getAbsorptionDensity(line.energy) != 0. ||
			excluded.getPhotonRateDensity(line.energy) != 0. || excluded.getEmittedPowerDensity(line.energy) != 0.)
			throw std::runtime_error("Excluded EOM line affected an intensity or lost the automatic plot range");

		auto tiny = dense.transitions[42];
		tiny.transitionDipole = Vector3D<double>(1., 0., 0.);
		tiny.reverseTransitionDipole.emplace(-1.e-9, 0., 0.);
		if (tiny.hasNegativeEOMStrength() || tiny.getOscillatorStrength() != 0. ||
			tiny.getSignedDipoleStrength() != -1.e-9)
			throw std::runtime_error("Roundoff at the EOM dipole tolerance produced a warning or intensity");
	}

	void checkEOMWater(const Chemistry::Basis& basis)
	{
		using namespace HartreeFock;
		auto water = waterSTO3G(basis);
		RestrictedHartreeFock rhf;
		rhf.normalIterAfterDIIS = 0;
		rhf.Init(&water);
		rhf.Calculate();
		SpinOrbitalCCSD cc(rhf);
		// Independent finite determinant exp(-T) H exp(T), Newton CCSD,
		// singlet projection via the kernel of S+, all 441 Ms=0 determinants.
		if (!(std::abs(cc.solve() + .0706800883767) < 2.e-8 && cc.residualNorm() < 1.e-9))
			throw std::runtime_error("Water spin-orbital CCSD correlation energy");

		const auto& space = cc.space();
		EOM::Equations eq(space);
		const auto& t = cc.amplitudes();
		const Eigen::VectorXd x = Eigen::VectorXd::LinSpaced(t.size(), -.14, .21);
		const Eigen::VectorXd y = Eigen::VectorXd::LinSpaced(t.size(), .11, -.05);
		constexpr double h = 1.e-5;
		const auto plus = eq.evaluate(t + h * x);
		const double ep = eq.energy();
		const auto minus = eq.evaluate(t - h * x);
		const double em = eq.energy();
		eq.evaluate(t);
		const auto jx = eq.action(x);
		if (!(((plus - minus) / (2 * h) - jx).norm() < 1.e-8 &&
			std::abs(eq.gradient().dot(x) - (ep - em) / (2 * h)) < 1.e-9 &&
			std::abs(eq.action(y, true).dot(x) - jx.dot(y)) < 1.e-10))
			throw std::runtime_error("CCSD Jacobian, energy derivative or transpose mismatch");

		// The hole-particle block is unchanged between these two operators.
		// Reversing the particle-hole entry changes only the bare excitation.
		const auto& single = space.states.front();
		const int i = single.i, a = space.o + single.a;
		Eigen::MatrixXd op = Eigen::MatrixXd::Zero(space.o + space.v, space.o + space.v);
		op(i, a) = op(a, i) = 1.;
		const auto symmetric = EOM::Equations(space, &op).evaluate(t);
		op(a, i) = -1.;
		const auto skew = EOM::Equations(space, &op).evaluate(t);
		if (!((symmetric - skew - 2. * Eigen::VectorXd::Unit(t.size(), 0)).norm() < 1.e-12))
			throw std::runtime_error("Incorrect rotation-generator sign in the CCSD residual");

		const EOM::Triples triples(space, t);
		Eigen::VectorXd dr = Eigen::VectorXd::Zero(t.size()), dl = dr;
		triples.addAction(dr, x, false);
		triples.addAction(dl, y, true);
		if (!((triples.corrected - t).norm() > 1.e-6 && dr.norm() > 1.e-8 &&
			std::abs(dl.dot(x) - dr.dot(y)) < 1.e-12))
			throw std::runtime_error("Triples relaxation or transpose mismatch");

		EOMCCSD solver(rhf);
		const auto lines = solver.spectrum({ 5 });
		if (lines.cisAlgorithm != Spectral::CISAlgorithm::Automatic)
			throw std::runtime_error("Dense water EOM incorrectly reported a CIS seed solve");
		constexpr double omega[] = { .323244116088, .39485461267, .496863798542, .557280970745, .686585473834 };
		constexpr double strength[] = { .00185571320239, 0., .0651291081403, .0307404703536, 1.03127541448 };
		if (lines.transitions.size() != 5 || lines.reference.energyHartree != rhf.GetTotalEnergy())
			throw std::runtime_error("Water EOM root count or reference");
		for (int k = 0; k < 5; ++k) {
			const auto& line = lines.transitions[k];
			if (!(line.upperState == k + 1 && line.reverseTransitionDipole &&
				std::abs(line.energy - omega[k]) < 2.e-8 &&
				std::abs(line.getOscillatorStrength() - strength[k]) < 2.e-8))
				throw std::runtime_error("Water EOM singlet energies or biorthogonal dipoles");
		}
		const auto corrected = solver.spectrum({ 0, 14. }, true);
		if (corrected.transitions.size() != 3 ||
			!(std::abs(corrected.transitions[0].energy - .324032249999) < 2.e-8 &&
				std::abs(corrected.transitions[2].energy - .495286618597) < 2.e-8))
			throw std::runtime_error("Water EOM-CCSD(T)(a)* cutoff or shift");

		if (!(std::abs(PostHFScanEnergy(rhf, PostHFMethod::EOMCCSD, 2) - omega[1]) < 2.e-8 &&
			std::abs(PostHFScanEnergy(rhf, PostHFMethod::EOMCCSDTaStar, 3) - .495286618597) < 2.e-8))
			throw std::runtime_error("Water EOM excitation scan energy");

		// Moving the origin adds a multiple of the number operator to D.
		// The r0 and disconnected contributions must cancel that term.
		auto moved = waterSTO3G(basis, Vector3D<double>(.9, -.7, 2.8));
		RestrictedHartreeFock translated;
		translated.normalIterAfterDIIS = 0;
		translated.Init(&moved);
		translated.Calculate();
		const auto shifted = EOMCCSD(translated).spectrum({ 3 });
		for (int k = 0; k < 3; ++k)
			if (!(std::abs(shifted.transitions.at(k).getOscillatorStrength() - strength[k]) < 2.e-8))
				throw std::runtime_error("EOM oscillator strength depends on origin");

		UnrestrictedHartreeFock uhf;
		uhf.normalIterAfterDIIS = 0;
		uhf.addAsymmetry = false;
		uhf.Init(&water);
		uhf.Calculate();
		// 140 excitations, above the dense fallback. UHF also contains triplets.
		const auto unrestricted = EOMCCSD(uhf).spectrum({ 7 }, true);
		if (unrestricted.cisAlgorithm != Spectral::CISAlgorithm::Dense)
			throw std::runtime_error("Iterative water EOM should report dense CIS seeds");
		for (int k = 0; k < 3; ++k) {
			const int index[] = { 1, 4, 6 };
			const auto& a = corrected.transitions[k];
			const auto& b = unrestricted.transitions.at(index[k]);
			if (!(std::abs(a.energy - b.energy) < 2.e-7 &&
				std::abs(a.getOscillatorStrength() - b.getOscillatorStrength()) < 2.e-7))
				throw std::runtime_error("Closed-shell EOM-CCSD(T)(a)* RHF/UHF limit");
		}

		checkEOMStrengths(rhf, uhf);
		rhf.terminate = true;
		try { solver.spectrum({ 1 }); }
		catch (const std::runtime_error&) { return; }
		throw std::runtime_error("EOM ignored cancellation");
	}

	void checkEOMLithium(HartreeFock::UnrestrictedHartreeFock& hf)
	{
		using namespace HartreeFock;
		// 50 fixed-spin determinants. Compare the complete degenerate manifold.
		SpinOrbitalCCSD cc(hf);
		if (!(std::abs(cc.solve() + .000310571569555) < 1.e-9))
			throw std::runtime_error("Lithium UCCSD ground state");
		EOMCCSD solver(hf);
		for (bool star : { false, true }) {
			const auto lines = solver.spectrum({ 3 }, star);
			const double energy = star ? .0853550927631 : .0853495560784;
			double f = 0.;
			for (const auto& line : lines.transitions) {
				if (!(std::abs(line.energy - energy) < 2.e-8))
					throw std::runtime_error("Lithium EOM excited-state energy");
				f += line.getOscillatorStrength();
			}
			if (lines.transitions.size() != 3 ||
				!(std::abs(f - (star ? .56033526039 : .560298913412)) < 2.e-8))
				throw std::runtime_error("Lithium EOM oscillator strength");
		}
		// The parent just clears this threshold, the shifted root lies above it.
		const double cutoff = .085352 * Hartree;
		const auto shifted = solver.spectrum({ 1, cutoff }, true);
		if (shifted.transitions.size() != 1 || !(shifted.transitions[0].getEnergyEV() > cutoff))
			throw std::runtime_error("EOM cutoff must precede the final star shift");
	}

	void checkEOMLinearMolecules(const Chemistry::Basis& basis, const Chemistry::Basis& split)
	{
		// C2H2+ on the (1,2,3) axis at four decimal places in angstroms.
		// The truncated EOM Jacobian places the reference partner near
		// 1.62e-4 Eh. A resolved bend must keep its low-energy transition.
		const auto c = neutralAtom(basis, 6).atoms.front();
		const auto h = neutralAtom(basis, 1).atoms.front();
		const Vector3D<double> carbon(.1604, .3207, .4811), hydrogen(.4437, .8873, 1.3310);
		Systems::Molecule mol;
		mol.atoms = {c, c, h, h};
		mol.alphaElectrons = 7;
		mol.betaElectrons = 6;
		mol.atoms[0].SetPosition(-carbon / Bohr);
		mol.atoms[1].SetPosition(carbon / Bohr);
		mol.atoms[2].SetPosition(-hydrogen / Bohr);
		auto first = [&](bool triples = false) {
			mol.Init();
			HartreeFock::UnrestrictedHartreeFock hf;
			hf.addAsymmetry = false;
			hf.initGuess = 1.75;
			hf.alpha = .3;
			hf.normalIterAfterDIIS = 0;
			hf.Init(&mol);
			hf.CalculateStable();
			return HartreeFock::EOMCCSD(hf).excitationEnergy(1, triples);
		};
		mol.atoms[3].SetPosition(hydrogen / Bohr);
		if (!(std::abs(first() - .21612126396) < 1.e-8))
			throw std::runtime_error("Rounded linear geometry retained a spurious EOM reference rotation");
		mol.atoms[3].SetPosition(hydrogen / Bohr + Vector3D<double>(.01, 0., 0.));
		const double bent = first();
		if (!(bent > 1.e-4 && bent < 2.e-4))
			throw std::runtime_error("EOM discarded the first excitation of a bent molecule");

		// A translated, rounded axis can also stall the initial UHF solve.
		// Coordinates below are in units of 0.0001 angstrom.
		const Vector3D<double> rounded[] = {
			{-79, -3980, 1904}, {7064, -10625, 8891},
			{-6389, 1889, -4268}, {13374, -16494, 15064}
		};
		for (int i = 0; i < 4; ++i) mol.atoms[i].SetPosition(rounded[i] / (Bohr * 1.e4));
		if (!(std::abs(first() - .21612) < 1.e-4))
			throw std::runtime_error("Translated C2H2+ failed to recover its first physical EOM state");

		// In CO2+ the relaxed parent of the reference partner is above
		// .01 Eh even though the final star shift nearly cancels it.
		// In NCO even the plain CCSD partner exceeds .001 Eh.
		const auto oxygen = neutralAtom(basis, 8).atoms.front();
		const Vector3D<double> axis(1./3., 2./3., 2./3.);
		mol.atoms = {c, oxygen, oxygen};
		mol.alphaElectrons = 11;
		mol.betaElectrons = 10;
		mol.atoms[1].SetPosition(axis * 2.2);
		mol.atoms[2].SetPosition(axis * -2.2);
		if (!(std::abs(first(true) - .16168328218) < 1.e-8))
			throw std::runtime_error("EOM retained the triples-relaxed CO2+ reference partner");
		mol.atoms[1] = neutralAtom(basis, 7).atoms.front();
		mol.atoms[1].SetPosition(axis * 2.3);
		if (!(std::abs(first() - .1272074825) < 1.e-8))
			throw std::runtime_error("EOM retained the NCO reference partner");

		// On stretching CO2+ the bare UHF direction loses much of its
		// overlap. The triples-relaxed partner at 1.45 A exceeds .02 Eh.
		mol.atoms[1] = oxygen;
		mol.atoms[1].SetPosition({0., 0., 1.35 / Bohr});
		mol.atoms[2].SetPosition({0., 0., -1.35 / Bohr});
		if (!(std::abs(first() - .10180489694) < 1.e-8))
			throw std::runtime_error("Stretched CO2+ retained the reference rotation");
		mol.atoms[1].SetPosition({0., 0., 1.45 / Bohr});
		mol.atoms[2].SetPosition({0., 0., -1.45 / Bohr});
		if (!(std::abs(first(true) - .09770526331) < 1.e-8))
			throw std::runtime_error("Stretched CO2+ retained the relaxed reference rotation");

		// The old singles filter returned .000936 Eh for O2+ in 6-31G.
		mol = diatomic(split, 8, 8);
		mol.atoms[1].SetPosition({0., 0., 1.17 / Bohr});
		mol.alphaElectrons = 8;
		mol.betaElectrons = 7;
		if (!(std::abs(first() - .199590752) < 1.e-8))
			throw std::runtime_error("O2+ scan selected a spurious split-valence root");
	}

	void checkEOMPhosphorusMonoxide(const Chemistry::Basis& basis)
	{
		// Expanding the requested window after removing a reference
		// rotation must still converge for the z-aligned PO radical.
		auto po = diatomic(basis, 15, 8);
		po.atoms[1].SetPosition({0., 0., 2.8});
		po.alphaElectrons = 12;
		po.betaElectrons = 11;
		po.Init();
		HartreeFock::UnrestrictedHartreeFock hf;
		hf.addAsymmetry = false;
		hf.initGuess = 1.75;
		hf.alpha = .3;
		hf.normalIterAfterDIIS = 0;
		hf.Init(&po);
		hf.CalculateStable();
		HartreeFock::EOMCCSD solver(hf);
		const auto plain = solver.spectrum({6});
		if (plain.transitions.size() != 6 ||
			!(std::abs(plain.transitions.front().energy - .15648571263) < 1.e-8 &&
				std::abs(plain.transitions.back().energy - .23477332291) < 1.e-8))
			throw std::runtime_error("Incorrect PO excitation window");
		const auto lines = solver.spectrum({5}, true);
		if (lines.transitions.size() != 5 ||
			!(std::abs(lines.transitions.front().energy - .15649139275) < 1.e-8 &&
				std::abs(lines.transitions.back().energy - .19345765344) < 1.e-8))
			throw std::runtime_error("Incorrect triples-relaxed PO excitation window");
	}

	void checkCCSpinBlocks(const Chemistry::Basis& polarized)
	{
		using namespace HartreeFock;
		auto water = waterSTO3G(polarized);
		RestrictedHartreeFock hf;
		hf.normalIterAfterDIIS = 0;
		hf.Init(&water);
		hf.Calculate();
		bool declined = false;
		try { SpinOrbitalCCSD limited(hf, 1); }
		catch (const std::length_error&) { declined = true; }
		if (!declined) throw std::runtime_error("CCSD ignored its workspace allowance");
		SpinOrbitalCCSD cc(hf);
		cc.solve();
		const auto& space = cc.space();
		if (!space.useSpinBlocks()) throw std::runtime_error("Expected blocked CCSD for polarized water");

		// Compare the same integrals with all spin-orbital contractions
		// retained, including the intermediates used by EOM derivatives.
		auto full = space;
		full.restricted = false;
		EOM::Equations slow(full), fast(space);
		const Eigen::VectorXd x = Eigen::VectorXd::LinSpaced(space.size(), -.003, .002);
		const Eigen::VectorXd t = cc.amplitudes() + x;
		if ((fast.evaluate(t) - slow.evaluate(t)).norm() > 1.e-10 ||
			(fast.action(x) - slow.action(x)).norm() > 1.e-10 ||
			(fast.action(x,true) - slow.action(x,true)).norm() > 1.e-10)
			throw std::runtime_error("Blocked CCSD residual or derivatives differ from full contractions");

		using namespace EOM::triples_detail;
		double reference = 0.;
		forTriples(space,[&](const Splits& holes,const Splits& particles,double gap) {
			const double m = connectedMoment(space,cc.amplitudes(),holes,particles);
			double d = 0.;
			for (const auto& h : holes) for (const auto& p : particles)
				d += singlesTerm(space,cc.amplitudes(),h,p);
			reference -= m*(m+d)/gap;
		});
		if (!(std::abs(reference-cc.triplesCorrection()) < 1.e-11 && std::abs(reference)>1.e-6))
			throw std::runtime_error("Blocked triples differ from determinant sum");
	}

	void checkEOMOpenShell(const Chemistry::Basis& basis, const std::filesystem::path& directory)
	{
		// Regression values from the first non-rotational roots of the
		// unfiltered Jacobian. In 6-31G the two B partners lie at +5.29e-5
		// Eh, while the triples shift takes them below zero. In O, OH and
		// NO the reference rotations are null only in the sum A+B.
		Chemistry::Basis split, polarized;
		split.Load((directory / "6-31g.1.nw").string());
		polarized.Load((directory / "6-31g_st_.1.nw").string());
		checkCCSpinBlocks(polarized);
		checkEOMLinearMolecules(basis, split);
		checkEOMPhosphorusMonoxide(basis);
		struct Example {
			const Chemistry::Basis& basis;
			unsigned int z, partner;
			double distance, energy;
			bool star = false;
			unsigned int charge = 0;
		};
		const Example examples[] = {
			{basis, 5, 0, 0., .113656007255}, {basis, 6, 0, 0., .109700740534},
			{basis, 9, 0, 0., .972934940678}, {basis, 8, 1, 1.83, .224243623977},
			{basis, 13, 0, 0., .1856058498}, {basis, 7, 8, 2.174, .2562954649},
			{split, 5, 0, 0., .1147178849}, {split, 5, 0, 0., .1142808616, true},
			{split, 8, 0, 0., .6130848823}, {split, 8, 1, 1.83, .1589718108},
			{split, 6, 1, 2.12, .00716751579, true},
			// Triples-relaxed parents between .001 and .01 Eh can be
			// reference partners. CH/6-31G above has a real low excitation.
			{basis, 7, 8, 2.174, .24907632432, true}, {basis, 6, 9, 2.4, .11836166352, true},
			{polarized, 6, 1, 2.12, .02407799313, true},
			// Doubles reduce the total overlap in O2+ and NS below 90%.
			// The singles remain aligned with the verified rotation.
			{basis, 8, 8, 2.12, .24150511794, false, 1}, {basis, 7, 16, 2.83, .15757097537},
			// Check both a negative parent and a negative corrected partner,
			// plus a positive partner that used to consume the first state.
			{basis, 7, 8, 1.32 / Bohr, .14697211010},
			{basis, 7, 9, 1.54 / Bohr, .06736074826, true, 1},
			{basis, 8, 8, 1.28 / Bohr, .14144568734, true, 1},
			// A genuine low CH excitation lies inside the same window.
			{basis, 6, 1, 1.10 / Bohr, .00259640646}
		};
		for (const auto& test : examples) {
			auto mol = neutralAtom(test.basis, test.z);
			if (test.partner) {
				mol.atoms.push_back(neutralAtom(test.basis, test.partner).atoms.front());
				const double a = test.distance / 3.;
				mol.atoms.back().SetPosition({a, 2.*a, 2.*a});
				mol.betaElectrons = (test.z + test.partner - test.charge) / 2;
				mol.alphaElectrons = mol.betaElectrons + 1;
				mol.Init();
			}
			HartreeFock::UnrestrictedHartreeFock uhf;
			uhf.addAsymmetry = false;
			uhf.enforceAtomicSymmetry = true;
			uhf.initGuess = 1.75;
			uhf.alpha = .3;
			uhf.normalIterAfterDIIS = 0;
			uhf.Init(&mol);
			uhf.CalculateStable();
			HartreeFock::EOMCCSD solver(uhf);
			const auto lines = solver.spectrum({2}, test.star);
			if (lines.transitions.size() != 2)
				throw std::runtime_error("EOM reference rotation consumed a requested state");
			// A triples shift can reorder the two degenerate boron roots.
			const int first = lines.transitions[0].eomParentRoot == 1 ? 0 : 1;
			if (lines.transitions[first].eomParentRoot != 1 || lines.transitions[1-first].eomParentRoot != 2 ||
				!(std::abs(lines.transitions[first].energy - test.energy) < 1.e-8 &&
					std::abs(solver.excitationEnergy(1, test.star) - test.energy) < 1.e-8))
				throw std::runtime_error("EOM reference rotation counted as an excited state");
			if (test.z == 5 && !solver.spectrum({0,.05}, test.star).transitions.empty())
				throw std::runtime_error("Reference rotation leaked through EOM energy cutoff");
			if (test.z == 9) {
				try { solver.excitationEnergy(3); }
				catch (const std::runtime_error&) { continue; }
				throw std::runtime_error("EOM returned an unavailable fluorine root");
			}
		}

		// Stretched OH has two real low roots and one reference rotation.
		// A cutoff-only request must keep both physical lines.
		auto oh = diatomic(basis, 8, 1);
		oh.atoms[1].SetPosition({0., 0., 2.8 / Bohr});
		oh.alphaElectrons = 5;
		oh.betaElectrons = 4;
		oh.Init();
		HartreeFock::UnrestrictedHartreeFock radical;
		radical.addAsymmetry = false;
		radical.initGuess = 1.75;
		radical.alpha = .3;
		radical.normalIterAfterDIIS = 0;
		radical.Init(&oh);
		radical.CalculateStable();
		const auto low = HartreeFock::EOMCCSD(radical).spectrum({0, .05});
		if (low.transitions.size() != 2 ||
			!(std::abs(low.transitions.front().energy - .00076330611) < 1.e-8 &&
				std::abs(low.transitions.back().energy - .00090362078) < 1.e-8))
			throw std::runtime_error("EOM cutoff lost a physical OH state or retained a reference rotation");

		// H2+ has a genuine small bonding/antibonding splitting. Its
		// s-only basis has no spatial rotation connecting these states.
		auto ion = diatomic(basis,1,1);
		ion.atoms[1].SetPosition({0.,0.,10.});
		ion.betaElectrons = 0;
		ion.Init();
		HartreeFock::UnrestrictedHartreeFock hf;
		hf.addAsymmetry = false;
		hf.normalIterAfterDIIS = 0;
		hf.Init(&ion);
		hf.CalculateStable();
		const double gap = HartreeFock::EOMCCSD(hf).excitationEnergy(1);
		if (!(std::abs(gap - 8.949765968e-5) < 1.e-9))
			throw std::runtime_error("EOM dropped a real low-energy H2+ excitation");
		hf.StartFromOccupied(hf.Cplus.col(1), Eigen::MatrixXd(2,0));
		hf.Calculate();
		HartreeFock::EOMCCSD inverted(hf);
		try { inverted.excitationEnergy(1); }
		catch (const std::runtime_error& error) {
			if (std::string(error.what()).find("Nonpositive EOM excitation") != std::string::npos) return;
			throw;
		}
		throw std::runtime_error("EOM ignored a genuine low-energy instability");
	}

	void checkEOMLithiumSearch(const std::filesystem::path& directory)
	{
		// 155-dimensional SD space, independent 324-determinant Newton reference.
		// Splitting the dark manifold (roots 15-17) used to skip it entirely.
		Chemistry::Basis basis;
		basis.Load((directory / "6-31g.1.nw").string());
		auto atom = neutralAtom(basis, 3);
		HartreeFock::UnrestrictedHartreeFock hf;
		hf.Init(&atom);
		hf.Calculate();
		const auto spec = HartreeFock::EOMCCSD(hf).spectrum({ 16 });
		const auto& lines = spec.transitions;
		if (!(lines.size() == 16 && std::abs(lines.front().energy - .0712350670465) < 1.e-7 &&
			std::abs(lines[13].energy - 2.21551474595) < 1.e-7 &&
			std::abs(lines[14].energy - 2.31104088067) < 1.e-7 &&
			std::abs(lines[15].energy - 2.31104088067) < 1.e-7 &&
			lines[14].getOscillatorStrength() + lines[15].getOscillatorStrength() < 1.e-9))
			throw std::runtime_error("Davidson missed the low dark lithium multiplet");
		const auto iterative = HartreeFock::EOMCCSD(hf).spectrum({ 3, 0., Spectral::CISAlgorithm::Davidson });
		if (spec.cisAlgorithm != Spectral::CISAlgorithm::Dense ||
			iterative.cisAlgorithm != Spectral::CISAlgorithm::Davidson || iterative.transitions.size() != 3)
			throw std::runtime_error("EOM CIS seed solver selection");
		double difference = 0.;
		for (int i = 0; i < 3; ++i) {
			if (std::abs(iterative.transitions[i].energy - lines[i].energy) > 1.e-7)
				throw std::runtime_error("EOM excitation changed with the CIS seed solver");
			difference += iterative.transitions[i].getOscillatorStrength() - lines[i].getOscillatorStrength();
		}
		if (std::abs(difference) > 1.e-7)
			throw std::runtime_error("EOM multiplet strength changed with the CIS seed solver");

		// The larger dense-seeded solve and the smaller Davidson-seeded
		// solve should agree at the inclusive boundary of the lowest triplet.
		const double edge = lines[2].getEnergyEV();
		const auto atEdge = HartreeFock::EOMCCSD(hf).spectrum({ 3, edge, Spectral::CISAlgorithm::Davidson });
		if (atEdge.transitions.size() != 3)
			throw std::runtime_error("CIS seed solver split a multiplet at the EOM cutoff");
		// The energy window starts at 8, then visits 16 and 32. The final
		// 52-root pass uses dense EOM and must retain the earlier seed report.
		const auto expanded = HartreeFock::EOMCCSD(hf).spectrum({ 52, 1000. });
		if (expanded.transitions.size() != 52 || expanded.cisAlgorithm != Spectral::CISAlgorithm::Dense)
			throw std::runtime_error("A cutoff expansion lost the earlier EOM CIS seed solver");
	}

	void checkEOMDavidson()
	{
		using namespace HartreeFock::EOM;
		using Eigen::MatrixXd;
		using Eigen::VectorXd;
		MatrixXd a = 9. * MatrixXd::Identity(10, 10);
		auto right = [&](const VectorXd& x) -> VectorXd { return a * x; };
		auto transpose = [&](const VectorXd& x) -> VectorXd { return a.transpose() * x; };
		auto check = [&](const Eigenstates& s, const VectorXd& expected)
		{
			const Eigen::Index k = expected.size();
			if (s.energies.size() != k || !s.energies.isApprox(expected, 1.e-8) ||
				!s.left.allFinite() || !s.right.allFinite() ||
				(s.left.transpose() * s.right - MatrixXd::Identity(k, k)).norm() > 1.e-8 ||
				(a * s.right - s.right * expected.asDiagonal()).norm() > 1.e-7 ||
				(a.transpose() * s.left - s.left * expected.asDiagonal()).norm() > 1.e-7)
				throw std::runtime_error("Incorrect non-Hermitian EOM eigensystem");
		};

		// The initial subspace omits index 8. Its complex Ritz pair must
		// expand into two real roots once the missing direction is included.
		a(0, 0) = a(1, 1) = 1.;
		a(0, 1) = .1;
		a(1, 0) = -.1;
		a(8, 8) = 2.;
		a(1, 8) = a(8, 1) = .65;
		const VectorXd gaps = VectorXd::LinSpaced(10, 1., 17.);
		const auto full = diagonalize(right, transpose, gaps, 0);
		if (full.energies.size() != 10)
			throw std::runtime_error("Incomplete dense EOM spectrum");
		check(diagonalize(right, transpose, gaps, 2, {}, true), full.energies.head(2));
		const VectorXd b = VectorXd::Ones(10);
		if ((transpose(solveLinear(transpose, gaps, b)) - b).norm() > 1.e-8)
			throw std::runtime_error("Incorrect EOM linear solution");

		// Removing the coupling makes the complex pair genuine.
		a(1, 8) = a(8, 1) = 0.;
		for (bool iterative : { false, true })
		{
			try
			{
				diagonalize(right, transpose, gaps, 1, {}, iterative);
			}
			catch (const std::runtime_error&)
			{
				continue;
			}
			throw std::runtime_error("EOM solver silently discarded an imaginary part");
		}

		// An expanded search can encounter a complex pair beyond the
		// requested energy window, as for water/6-31G at 24 eV.
		a(2, 2) = .5;
		for (bool iterative : { false, true }) {
			check(diagonalize(right, transpose, gaps, 3, {}, iterative, .75), VectorXd::Constant(1, .5));
			if (diagonalize(right, transpose, gaps, 3, {}, iterative, .25).energies.size())
				throw std::runtime_error("EOM ignored an empty cutoff window");
			try { diagonalize(right, transpose, gaps, 3, {}, iterative, 1.1); }
			catch (const std::runtime_error&) { continue; }
			throw std::runtime_error("EOM accepted a complex pair below the cutoff");
		}

		// Truncate inside a triply degenerate block.
		a(0, 1) = a(1, 0) = 0.;
		a(2, 2) = 1.;
		a(2, 8) = .4;
		check(diagonalize(right, transpose, gaps, 2, {}, true), VectorXd::Ones(2));

		// This tridiagonal chain requires more directions than fit before
		// the first restart. Its exact roots follow by a diagonal similarity.
		a = 2. * MatrixXd::Identity(48, 48);
		a.diagonal(1).setConstant(-.26);
		a.diagonal(-1).setConstant(-.25);
		VectorXd expected(2);
		for (int j = 0; j < 2; ++j)
			expected[j] = 2. - 2. * std::sqrt(.25 * .26) * std::cos(std::acos(-1.) * (j + 1) / 49.);
		check(diagonalize(right, transpose, a.diagonal(), 2, {}, true), expected);

		// Split a cluster of five roots at the restart boundary. An
		// orthogonal cosine transform followed by a diagonal similarity
		// gives a nonsymmetric test matrix with a known spectrum.
		constexpr int n = 96;
		MatrixXd q(n, n);
		VectorXd scale(n), levels = VectorXd::LinSpaced(n, 1., 9.);
		levels.head(8) << .01, .15, .16, .19, .1901, .1902, .1903, .1904;
		for (int j = 0; j < n; ++j) {
			scale[j] = 1. + .5 * std::sin(17. * j);
			for (int i = 0; i < n; ++i)
				q(i, j) = std::sqrt((j ? 2. : 1.) / n) * std::cos(std::acos(-1.) * (i + .5) * j / n);
		}
		a = scale.asDiagonal() * q * levels.asDiagonal() * q.transpose() * scale.cwiseInverse().asDiagonal();
		check(diagonalize(right, transpose, a.diagonal(), 5, {}, true), levels.head(5));
	}


	void checkTDHFStability()
	{
		using CIS = HartreeFock::RestrictedConfigurationIInteractionSingles;
		const auto empty = CIS::solveSymmetricTDHF({}, {});
		if (empty.energies.size() || empty.xPlusY.size() || empty.xMinusY.size())
			throw std::runtime_error("Expected no TDHF modes for empty blocks");

		// B = +1 or +2 makes A - B zero or negative. Negative B tests A + B.
		const Eigen::MatrixXd A = Eigen::MatrixXd::Ones(1, 1);
		for (double b : { 1., 2., -1., -2. })
		{
			try
			{
				CIS::solveSymmetricTDHF(A, b * A);
			}
			catch (const std::runtime_error&)
			{
				continue;
			}
			throw std::runtime_error("TDHF accepted an unstable or zero mode");
		}
	}

	void checkPairedDavidson()
	{
		using namespace HartreeFock::TDHF;
		using Algorithm = Spectral::CISAlgorithm;
		const Spectral::ExcitationLimits first{ 1, 0., Algorithm::Davidson };
		constexpr int n = 64;
		std::atomic_bool cancel = false;
		Eigen::MatrixXd a = Eigen::VectorXd::LinSpaced(n, 1., 3.).asDiagonal();
		Eigen::MatrixXd b = Eigen::MatrixXd::Zero(n,n);
		a.diagonal(1).setConstant(.008);
		a.diagonal(-1).setConstant(.008);
		b.diagonal().setConstant(.07);
		b.diagonal(1).setConstant(-.02);
		b.diagonal(-1).setConstant(-.02);
		const Operator h{n,cancel,[&](auto i,auto j) { return a(i,j); },[&](auto i,auto j) { return b(i,j); }};
		const auto dense = HartreeFock::RestrictedConfigurationIInteractionSingles::solveSymmetricTDHF(a,b);
		const auto selectedPair = selected(h,{2,0.,Algorithm::Davidson});
		if (!selectedPair || selectedPair->modes.energies.size() != 2)
			throw std::runtime_error("TDHF Davidson missed requested roots");
		const auto& p = selectedPair->modes.xPlusY;
		const auto& q = selectedPair->modes.xMinusY;
		const auto& w = selectedPair->modes.energies;
		if (!(w.isApprox(dense.energies.head(2),1.e-9) && (p.transpose()*q).isIdentity(1.e-9) &&
			((a+b)*p-q*w.asDiagonal()).norm() < 1.e-9 && ((a-b)*q-p*w.asDiagonal()).norm() < 1.e-9))
			throw std::runtime_error("Incorrect Davidson TDHF residuals or metric");

		auto reject = [&](const Eigen::MatrixXd* ov = nullptr) {
			try { selected(h,first,ov); }
			catch (const std::runtime_error&) { return; }
			throw std::runtime_error("TDHF Davidson accepted an unstable, coupled or cancelled calculation");
		};
		cancel = true;
		reject();
		cancel = false;
		// The instability is outside the lowest diagonal guess space.
		b(n-1,n-1) = 4.;
		reject();
		b(n-1,n-1) = -4.;
		reject();
		b.setZero();
		// The largest orbital gap has the lowest TDHF frequency. With
		// orbital-gap seeds alone the residual can vanish at the wrong root.
		a = Eigen::VectorXd::LinSpaced(n, 1., 3.).asDiagonal();
		b(n-1,n-1) = 2.99;
		const auto soft = selected(h,first);
		if (!soft || !(std::abs(soft->modes.energies[0] - std::sqrt(9.-2.99*2.99)) < 1.e-9))
			throw std::runtime_error("TDHF Davidson missed a high-gap soft mode");
		b(n-1,n-1) = 3.;
		reject();
		b.setZero();
		// Nonpositive eigenvalues can also hide in the off-diagonal
		// couplings, even with entirely positive stability diagonals.
		b(n-1,n-2) = b(n-2,n-1) = 4.;
		reject();
		b.setZero();
		a.setIdentity();
		a(0,0) = 0.;
		Eigen::MatrixXd ov = Eigen::MatrixXd::Zero(n,3);
		ov(0,0) = 1.;
		reject(&ov);
		ov.setZero();
		b(0,1) = b(1,0) = .1;
		reject(&ov);
		// If all modes are dark, no subsequent positive-root solve checks
		// cancellation after the final zero-mode validation product.
		const Eigen::MatrixXd dark = Eigen::MatrixXd::Zero(2,3);
		int lastDiagonal = 0;
		const Operator zero{2,cancel,[](auto,auto) { return 0.; },[&](auto i,auto j) {
			if (i == 1 && j == 1 && ++lastDiagonal == 2) cancel = true;
			return 0.;
		}};
		try { selected(zero,first,&dark); }
		catch (const std::runtime_error&) { if (cancel) return; throw; }
		throw std::runtime_error("UTDHF ignored cancellation after deflating all modes");
	}


	void checkSpectrumPrefix(const Spectral::ElectronicSpectrum& full,
		const Spectral::ElectronicSpectrum& limited, std::size_t count)
	{
		if (limited.transitions.size() != count || count > full.transitions.size() ||
			limited.reference.type != full.reference.type ||
			limited.reference.energyHartree != full.reference.energyHartree)
			throw std::runtime_error("Incorrect limited spectrum size or reference");

		for (std::size_t k = 0; k < count; ++k)
		{
			const auto& a = full.transitions[k];
			const auto& b = limited.transitions[k];
			if (a.lowerState != b.lowerState || a.upperState != b.upperState ||
				!(std::abs(a.energy - b.energy) < 1e-10 &&
					std::abs(a.getOscillatorStrength() - b.getOscillatorStrength()) < 1e-10))
				throw std::runtime_error("Excitation limit changed a retained state");
		}
	}

	// Compare isolated roots in output order. CIS(D) sorts by corrected
	// energies while retaining the original CIS parent IDs and dipoles.
	void checkDavidsonLines(const Spectral::ElectronicSpectrum& dense,
		const Spectral::ElectronicSpectrum& iterative, std::size_t count)
	{
		if (dense.cisAlgorithm != Spectral::CISAlgorithm::Dense ||
			iterative.cisAlgorithm != Spectral::CISAlgorithm::Davidson ||
			iterative.reference.type != dense.reference.type ||
			iterative.reference.energyHartree != dense.reference.energyHartree ||
			iterative.transitions.size() != count || count > dense.transitions.size())
			throw std::runtime_error("Incorrect Davidson solver, reference or state count");

		for (std::size_t i = 0; i < count; ++i)
		{
			const auto& a = dense.transitions[i];
			const auto& b = iterative.transitions[i];
			if (a.lowerState != b.lowerState || a.upperState != b.upperState ||
				!(std::abs(a.energy - b.energy) < 1.e-9 &&
					std::abs(a.getOscillatorStrength() - b.getOscillatorStrength()) < 1.e-8 &&
					((a.transitionDipole - b.transitionDipole).Length() < 1.e-8 ||
					 (a.transitionDipole + b.transitionDipole).Length() < 1.e-8)))
				throw std::runtime_error("Davidson excitation disagrees with dense root " + std::to_string(i + 1));
		}
	}

	void checkSingletTDHF(HartreeFock::RestrictedConfigurationIInteractionSingles& cis,
		const Spectral::ElectronicSpectrum& cisSpectrum,
		double firstEnergy, double firstStrength)
	{
		using CIS = HartreeFock::RestrictedConfigurationIInteractionSingles;
		const auto B = cis.getSpinAdaptedSingletB();
		const auto A = cis.getSpinAdaptedCISSinglet();
		const auto modes = CIS::solveSymmetricTDHF(A, B);
		const auto& P = modes.xPlusY;
		const auto& Q = modes.xMinusY;
		const Eigen::Index m = A.rows();

		if (m == 0 || modes.energies.size() != m || P.rows() != m || P.cols() != m ||
			Q.rows() != m || Q.cols() != m || !modes.energies.allFinite() ||
			modes.energies.minCoeff() <= 0.)
			throw std::runtime_error("Invalid TDHF mode dimensions or energies");

		const auto omega = modes.energies.asDiagonal();
		if (!((P.transpose() * Q - Eigen::MatrixXd::Identity(m, m)).norm() < 1e-9 &&
			((A + B) * P - Q * omega).norm() < 1e-9 &&
			((A - B) * Q - P * omega).norm() < 1e-9))
			throw std::runtime_error("TDHF normalization or response equations failed");

		const auto spectrum = cis.getSingletTDHFSpectrum();
		if (spectrum.reference.type != Spectral::SpectrumReference::Type::RHF ||
			spectrum.transitions.size() != static_cast<std::size_t>(m) ||
			spectrum.transitions.size() != cisSpectrum.transitions.size())
			throw std::runtime_error("Incorrect singlet TDHF spectrum size or reference");

		const auto& first = spectrum.transitions.front();
		if (!(std::abs(first.energy - firstEnergy) < 1e-7 &&
			std::abs(first.getOscillatorStrength() - firstStrength) < 1e-7))
			throw std::runtime_error("Incorrect first singlet TDHF transition");

		checkSpectrumPrefix(spectrum, cis.getSingletTDHFSpectrum({ 1, 0. }), 1);
		checkSpectrumPrefix(spectrum, cis.getSingletTDHFSpectrum({ 0, first.getEnergyEV() }), 1);
		if (m > 3) {
			using Algorithm = Spectral::CISAlgorithm;
			const double cutoff = spectrum.transitions[1].getEnergyEV();
			checkDavidsonLines(spectrum, cis.getSingletTDHFSpectrum({2,0.,Algorithm::Davidson}), 2);
			checkDavidsonLines(spectrum, cis.getSingletTDHFSpectrum({0,cutoff,Algorithm::Davidson}), 2);
			checkDavidsonLines(spectrum, cis.getSingletTDHFSpectrum({1,cutoff,Algorithm::Davidson}), 1);
		}

		// B = 0 recovers CIS. These two fixtures have isolated singlet roots.
		const auto limit = CIS::solveSymmetricTDHF(A, Eigen::MatrixXd::Zero(m, m));
		if (!(limit.energies.size() == m && (limit.xPlusY - limit.xMinusY).norm() < 1e-9))
			throw std::runtime_error("Expected Y = 0 in the CIS limit");

		const auto ov = cis.getOccupiedVirtualPositionMatrix();
		for (Eigen::Index n = 0; n < m; ++n)
		{
			const auto& t = spectrum.transitions[n];
			const auto& ref = cisSpectrum.transitions[n];
			const double f = (4. / 3.) * limit.energies(n)
				* (ov.transpose() * limit.xPlusY.col(n)).squaredNorm();

			if (t.lowerState != 0 || t.upperState != static_cast<unsigned int>(n + 1) ||
				!(std::abs(t.energy - modes.energies(n)) < 1e-9 &&
					std::abs(t.getDipoleStrength() - 2. * (ov.transpose() * P.col(n)).squaredNorm()) < 1e-9))
				throw std::runtime_error("Incorrect TDHF line " + std::to_string(n + 1));

			if (!(std::abs(limit.energies(n) - ref.energy) < 1e-9 &&
				std::abs(f - ref.getOscillatorStrength()) < 1e-9))
				throw std::runtime_error("B = 0 failed to recover CIS line " + std::to_string(n + 1));
		}
	}

	// Paths A and B have four spin-orbital excitations per spatial pair.
	struct TDHFReferenceLine
	{
		double energy;
		double strength;
	};

	enum class TDHFPath { Full, Reduced };

	void checkSpinOrbitalTDHF(TDHFPath path, const Eigen::MatrixXd& matrix,
		const Eigen::MatrixXd& plus, const Eigen::MatrixXd& minus,
		const Eigen::MatrixXd& spinOV,
		const std::vector<TDHFReferenceLine>& expected)
	{
		const bool full = path == TDHFPath::Full;
		const std::string label = full ? "TDHF Path A " : "TDHF Path B ";
		const int M = static_cast<int>(expected.size());
		const int size = full ? 2 * M : M;
		if (matrix.rows() != size || matrix.cols() != size || !matrix.allFinite())
			throw std::runtime_error(label + "invalid matrix");

		// Neither spin-orbital matrix is generally symmetric.
		Eigen::EigenSolver<Eigen::MatrixXd> es(matrix, true);
		if (es.info() != Eigen::Success || !es.eigenvalues().allFinite() ||
			!es.pseudoEigenvectors().allFinite())
			throw std::runtime_error(label + "eigensolver failed");

		// Keep both real basis vectors when roundoff splits a repeated real root
		// into a conjugate pair. The response equations below check the real basis.
		const auto& V = es.pseudoEigenvectors();
		const auto& values = es.eigenvalues();
		std::vector<int> positive;
		std::vector<double> negative;
		for (int k = 0; k < size; ++k)
		{
			const double x = values(k).real();
			const double scale = 1. + std::abs(x);
			if (std::abs(values(k).imag()) > 1e-10 * scale ||
				std::abs(x) <= 1e-12 || (!full && x < 0.))
				throw std::runtime_error(label + "complex, zero or unstable mode");

			const double norm = V.col(k).norm();
			if (!(norm > 0. && (matrix * V.col(k) - x * V.col(k)).norm() < 1e-9 * scale * norm))
				throw std::runtime_error(label + "large eigenvector residual");
			if (x > 0.)
				positive.push_back(k);
			else
				negative.push_back(-x);
		}

		if (positive.size() != expected.size() || (full && negative.size() != expected.size()))
			throw std::runtime_error(label + "incorrect root count");

		std::sort(positive.begin(), positive.end(),
			[&](int i, int j) { return values(i).real() < values(j).real(); });
		std::sort(negative.begin(), negative.end());
		auto frequency = [&](int n)
			{
				const double x = values(positive[n]).real();
				return full ? x : std::sqrt(x);
			};

		for (int n = 0; n < M; ++n)
		{
			const double w = frequency(n);
			const double tol = 1e-9 * (1. + w);
			if (full && std::abs(negative[n] - w) > tol)
				throw std::runtime_error(label + "missing negative partner");
			if (!(std::abs(w - expected[n].energy) < tol))
				throw std::runtime_error(label + "energy mismatch at root " + std::to_string(n + 1));
		}

		// Work on an entire degenerate space before summing its oscillator strength.
		for (int first = 0; first < M; )
		{
			const double w = frequency(first);
			int end = first + 1;
			while (end < M && std::abs(frequency(end) - w) < 1e-9 * (1. + w))
				++end;

			const int count = end - first;
			const std::string where = label + "at root " + std::to_string(first + 1);
			Eigen::MatrixXd P(M, count), Q(M, count);
			double expectedF = 0.;
			for (int j = 0; j < count; ++j)
			{
				const Eigen::VectorXd v = V.col(positive[first + j]).normalized();
				if (full)
				{
					P.col(j) = v.head(M) + v.tail(M);  // X + Y
					Q.col(j) = v.head(M) - v.tail(M);  // X - Y
				}
				else
				{
					Q.col(j) = v;                     // (A+B)(A-B) acts on X - Y.
					P.col(j) = minus * v / w;
				}
				expectedF += expected[first + j].strength;
			}

			// G = X^T X - Y^T Y. Apply the same inverse square root to P and Q.
			const Eigen::MatrixXd G = 0.5 * (P.transpose() * Q + Q.transpose() * P);
			Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> metric(G);
			if (metric.info() != Eigen::Success || !metric.eigenvalues().allFinite() ||
				metric.eigenvalues().minCoeff() <= 1e-12)
				throw std::runtime_error("Invalid response metric " + where);

			const auto& U = metric.eigenvectors();
			const Eigen::MatrixXd W = U * metric.eigenvalues().cwiseSqrt().cwiseInverse().asDiagonal()
				* U.transpose();
			const Eigen::MatrixXd p = P * W;
			const Eigen::MatrixXd q = Q * W;
			const double tol = 1e-8 * (1. + w);
			if (!((p.transpose() * q - Eigen::MatrixXd::Identity(count, count)).norm() < 1e-8 &&
				(plus * p - w * q).norm() < tol && (minus * q - w * p).norm() < tol))
				throw std::runtime_error("Invalid normalized response " + where);

			// Both spin-conserving rows are already present in spinOV.
			const double f = (2. / 3.) * w * (spinOV.transpose() * p).squaredNorm();
			if (!(std::abs(f - expectedF) < (expectedF < 1e-12 ? 1e-12 : 1e-8)))
				throw std::runtime_error("Oscillator strength mismatch " + where);
			first = end;
		}
	}

	TDHFReferenceLine firstBrightP(const Spectral::ElectronicSpectrum& s)
	{
		const auto& lines = s.transitions;

		for (std::size_t i = 0; i < lines.size(); )
		{
			const double w = lines[i].energy;

			double f = 0.;
			std::size_t j = i;

			do
			{
				f += lines[j++].getOscillatorStrength();
			} while (j < lines.size() && std::abs(lines[j].energy - w) < 1e-8);

			if (f > 1e-8)
			{
				if (j - i != 3)
					throw std::runtime_error("Expected three bright P components");

				return { w, f };
			}

			i = j;
		}

		throw std::runtime_error("Missing atomic resonance");
	}


	void checkHydrogenLines(const HartreeFock::UnrestrictedHartreeFock& u, const Spectral::ElectronicSpectrum& ci, const Spectral::ElectronicSpectrum& td)
	{
		Eigen::GeneralizedSelfAdjointEigenSolver<Eigen::MatrixXd> core(u.h, u.GetOverlapMatrix().matrix);

		const int n = u.numberOfOrbitals;

		if (core.info() != Eigen::Success || ci.transitions.size() != static_cast<std::size_t>(n - 1) || td.transitions.size() != ci.transitions.size())
			throw std::runtime_error("Invalid hydrogen spectrum");

		const auto& e = core.eigenvalues();
		const auto& C = core.eigenvectors();
		const auto& r = u.GetMomentMatrix();

		for (int i = 1; i < n; )
		{
			const double w = e(i) - e(0);

			double exactF = 0.;
			double ciF = 0.;
			double tdF = 0.;

			do
			{
				const auto& a = ci.transitions[i - 1];
				const auto& b = td.transitions[i - 1];

				if (!(std::abs(a.energy - w) < 1e-8 && std::abs(b.energy - w) < 1e-8))
					throw std::runtime_error("Hydrogen excitation energy");

				for (const auto* R : { &r.matrix, &r.matrixY, &r.matrixZ })
				{
					const double d = C.col(0).dot((*R) * C.col(i));

					exactF += (2. / 3.) * (e(i) - e(0)) * d * d;
				}

				ciF += a.getOscillatorStrength();
				tdF += b.getOscillatorStrength();

				++i;
			} while (i < n && std::abs(e(i) - e(0) - w) < 1e-8);

			if (!(std::abs(ciF - exactF) < 1e-8 && std::abs(tdF - exactF) < 1e-8))
				throw std::runtime_error("Hydrogen oscillator strength");
		}
	}


	void checkGeneralContractions()
	{
		// In an S or P block each column is a contraction. In SP the two
		// columns instead describe different angular momenta.
		std::istringstream general(
			"BASIS \"ao basis\" SPHERICAL PRINT\n"
			"H S\n  4.0D+00  0.09 -0.16\n  0.7  0.45  0.0\n  0.18  0.55  0.96\n"
			"H P\n  1.0E+00 -0.12  0.0\n  0.3  0.72  0.0\n  0.09  0.33  1.0\n"
			"H SP\n  0.05  0.8  0.4\n  0.02  0.3  0.7\nEND\n");
		std::istringstream split(
			"H S\n  4.0  0.09\n  0.7  0.45\n  0.18  0.55\n"
			"H S\n  4.0 -0.16\n  0.18  0.96\n"
			"H P\n  1.0 -0.12\n  0.3  0.72\n  0.09  0.33\n"
			"H P\n  0.09  1.0\n"
			"H S\n  0.05  0.8\n  0.02  0.3\n"
			"H P\n  0.05  0.4\n  0.02  0.7\nEND\n");

		auto hydrogenLine = [](std::istream& input, Eigen::MatrixXd& overlap)
			{
				Chemistry::Basis basis;
				basis.Load(input);
				auto mol = neutralAtom(basis, 1);
				if (mol.CountNumberOfContractedGaussians() != 12)
					throw std::runtime_error("Expected three S and three P contractions");

				HartreeFock::UnrestrictedHartreeFock u;
				u.addAsymmetry = false;
				u.normalIterAfterDIIS = 0;
				u.Init(&mol);
				overlap = u.GetOverlapMatrix().matrix;
				// AO indices 5 through 7 are the second P contraction.
				for (int i : { 5, 6, 7 })
					if (!(std::abs(overlap(i, i) - 1.) < 1e-12))
						throw std::runtime_error("Unnormalized single-primitive contraction");

				u.Calculate();
				if (!u.converged) throw std::runtime_error("General contraction hydrogen SCF failed");
				HartreeFock::UnrestrictedConfigurationInteractionSingles cis(u);
				return firstBrightP(cis.getUTDHFSpectrum());
			};

		Eigen::MatrixXd sGeneral, sSplit;
		const auto a = hydrogenLine(general, sGeneral);
		const auto b = hydrogenLine(split, sSplit);
		if (!sGeneral.isApprox(sSplit, 1e-12) ||
			!(std::abs(a.energy - b.energy) < 1e-10 && std::abs(a.strength - b.strength) < 1e-10))
			throw std::runtime_error("General and split contractions disagree");

		// A zero on one side of SP must retain the shared exponent on both sides.
		Chemistry::Basis basis;
		std::istringstream paired("basis\n  h sp\n  1.0  +0.5  0\n  2.0d-1  0  1\nend\n");
		basis.Load(paired);
		const auto& sp = basis.atoms.at(0).shells.at(0).basisFunctions;
		if (sp.size() != 4 || sp[0].gaussianOrbitals.size() != 2 || sp[1].gaussianOrbitals.size() != 2 ||
			sp[0].gaussianOrbitals[1].coefficient != 0. || sp[1].gaussianOrbitals[0].coefficient != 0.)
			throw std::runtime_error("Misaligned SP primitives");

		for (const char* bad : {
			"H S\n  1.0  0.8  0.0\n  0.2  0.3\nEND\n", // inconsistent columns
			"H S\n  1.0  0.8  0.0\n",                    // all-zero contraction
			"H SP\n  1.0  0.8  0.3  0.2\n",             // extra SP coefficient
			"H P\n  1.0  0.7x\n",                       // invalid number
			"1.0 0.8\n"                                 // missing header
			})
		{
			std::istringstream invalid(bad);
			try { basis.Load(invalid); }
			catch (const std::runtime_error&) { continue; }
			throw std::runtime_error("Invalid basis data accepted");
		}
		if (basis.atoms.size() != 1 || basis.atoms[0].CountNumberOfContractedGaussians() != 4)
			throw std::runtime_error("Failed load replaced the previous basis");
	}

	void checkTwoCenterDIntegral()
	{
		// Two generally contracted D columns, with a unit-exponent primitive first.
		std::istringstream input("H D\n 1.0  1.0  0.0\n 0.4  0.0  1.0\nEND\n");
		Chemistry::Basis basis;
		basis.Load(input);
		auto mol = diatomic(basis, 1, 1);
		if (mol.CountNumberOfContractedGaussians() != 24)
			throw std::runtime_error("Expected two Cartesian D shells per hydrogen");
		mol.atoms[1].SetPosition(Vector3D<double>(0., 0., 1.));
		mol.Init();
		GaussianIntegrals::IntegralsRepository eri(&mol);
		const auto& a = mol.atoms[0].shells.at(0).basisFunctions.at(5);
		const auto& b = mol.atoms[1].shells.at(0).basisFunctions.at(5);
		// About the midpoint the product of the normalized dzz functions is
		// N^2 (z^2 - 1/4)^2 exp(-2 r^2 - 1/2). Its Coulomb self-integral
		// follows by integrating Gaussian moments in sum and difference coordinates.
		const double expected = 109. * std::exp(-1.) / (168. * std::sqrt(std::acos(-1.)));
		if (!(std::abs(eri.getElectronElectron(&a, &b, &a, &b) - expected) < 1e-12))
			throw std::runtime_error("Incorrect two-center (dzz dzz | dzz dzz) integral");
	}

	void checkBasisCounts(const Chemistry::Basis& basis, const std::string& name, const std::vector<unsigned>& expectedAOs)
	{
		// Indexed by Z - 1. Count six Cartesian components per D and ten per F.
		std::vector<unsigned> counts(expectedAOs.size(), 0);
		for (const auto& atom : basis.atoms)
		{
			if (atom.Z == 0 || atom.Z > counts.size() || counts[atom.Z - 1] != 0)
				throw std::runtime_error(name + " unexpected or duplicate element");
			counts[atom.Z - 1] = atom.CountNumberOfContractedGaussians();
		}
		if (counts != expectedAOs)
			throw std::runtime_error(name + " element coverage or AO counts changed");
	}

	void checkBasisSelection(const std::filesystem::path& directory)
	{
		BasisSets::Library loaded;
		for (size_t i = 0; i < loaded.size(); ++i)
		{
			const auto file = directory / BasisSets::catalog[i].file;
			loaded[i].Load(file.string());
			if (loaded[i].atoms.empty()) throw std::runtime_error("Missing basis data: " + file.string());
		}

		// Profile IDs stay fixed even when the list skips unsupported sets.
		checkBasisCounts(loaded[29], "aug-cc-pCVDZ",
			{ 0, 0, 29, 29, 29, 29, 29, 29, 29, 29, 39, 39, 39, 39, 39, 39, 39, 39 });
		checkBasisCounts(loaded[30], "aug-cc-pCVTZ",
			{ 0, 0, 69, 69, 69, 69, 69, 69, 69, 69, 89, 89, 89, 89, 89, 89, 89, 89 });

		const auto liNa = BasisSets::compatible(loaded, 3, 11);
		const auto water = BasisSets::compatible(loaded, 1, 8);
		constexpr int et = BasisSets::hydrogenETIndex;
		if (BasisSets::select(BasisSets::compatible(loaded, 1, 1), et) != et ||
			BasisSets::select(water, et) == et)
			throw std::runtime_error("Even-tempered hydrogen basis must require H at both molecular sites");
		for (int index : { 28, 29, 30 })
			if (BasisSets::select(liNa, index) != index)
				throw std::runtime_error("Compatible Li/Na basis changed");
		if (BasisSets::select(water, 29) != 23 || BasisSets::select(water, 30) != 28 ||
			BasisSets::select(liNa, 24) != 23 || BasisSets::select(liNa, 27) != 28 ||
			BasisSets::select(water, 27) != 27)
			throw std::runtime_error("Incorrect augmented basis selection after atom change");

		// Missing files, unsupported pairs and stale saved indices.
		loaded[28].atoms.clear();
		loaded[et].atoms.clear();
		const auto hydrogen = BasisSets::compatible(loaded, 1, 1);
		if (BasisSets::select(hydrogen, et) == et ||
			BasisSets::select(hydrogen, 30) != BasisSets::defaultIndex ||
			BasisSets::select(hydrogen, -1) != BasisSets::defaultIndex ||
			BasisSets::select({ 23 }, 30) != 23 ||
			BasisSets::select(BasisSets::compatible(loaded, 3, 0), 29) != -1)
			throw std::runtime_error("Incorrect fallback for unavailable basis data");
	}

	void checkAtomicRecoil(HartreeFock::UnrestrictedHartreeFock& hydrogen,
		const Spectral::ElectronicSpectrum& fixed, const Systems::AtomWithShells& basis)
	{
		using namespace HartreeFock;
		const double proton = AtomicNuclearMassU(1);
		if (!(std::abs(proton - (1.00782503223 - 1. / ElectronMassesPerU)) < 1.e-14))
			throw std::runtime_error("Expected a nuclear mass for hydrogen");
		const auto [energy, strength] = firstBrightP(fixed);
		for (double massU : {proton, 2.01355321}) {
			// A cutoff between the two energies must retain the full finite-mass
			// p triplet. Grouping avoids comparing arbitrary degenerate vectors.
			const double mu = 1. / (1. + 1. / (massU * ElectronMassesPerU));
			const double cutoff = energy * Hartree * (1. + mu) / 2.;
			const auto lines = OneElectronAtomicSpectrum(hydrogen, PostHFMethod::CIS,
				{0, cutoff, Spectral::CISAlgorithm::Dense}, massU);
			const auto [w, f] = firstBrightP(lines);
			if (!(std::abs(w / energy - mu) < 1.e-10 && std::abs(f / strength - 1. / mu) < 1.e-9 &&
				lines.transitions.back().getEnergyEV() <= cutoff &&
				lines.reference.energyHartree == fixed.reference.energyHartree))
				throw std::runtime_error("Incorrect hydrogen isotope line energy, strength or cutoff");
		}

		// A tiny 1s,1p basis is enough to check the COM charge factor for He+.
		Systems::Molecule ion;
		ion.atoms.emplace_back(2, 1);
		ion.atoms.front().shells = {basis.shells[13], basis.shells[25]};
		ion.alphaElectrons = 1;
		ion.Init();
		UnrestrictedHartreeFock u;
		u.addAsymmetry = false;
		u.Init(&ion);
		u.Calculate();
		const double nuclear = AtomicNuclearMassU(2), mass = nuclear * ElectronMassesPerU;
		const double mu = mass / (mass + 1.), charge = (mass + 2.) / (mass + 1.);
		CISummary a, b;
		const auto clamped = PostHFSpectrum(u, PostHFMethod::FCI, {}, {}, &a);
		const auto moving = OneElectronAtomicSpectrum(u, PostHFMethod::FCI, {}, nuclear, {}, &b);
		const auto [e0, f0] = firstBrightP(clamped);
		const auto [e1, f1] = firstBrightP(moving);
		auto rate = [](const Spectral::ElectronicSpectrum& s) {
			double sum = 0.;
			for (const auto& t : s.transitions) sum += t.getEinsteinA();
			return sum;
		};
		if (!(std::abs(e1 / e0 - mu) < 1.e-12 && std::abs(b.lowestHartree / a.lowestHartree - mu) < 1.e-12 &&
			std::abs(f1 / f0 - charge * charge / mu) < 1.e-11 &&
			std::abs(rate(moving) / rate(clamped) - mu * charge * charge) < 1.e-11))
			throw std::runtime_error("Incorrect one-electron ion recoil or internal dipole");

		auto reject = [&](double massU) {
			try { OneElectronAtomicSpectrum(u, PostHFMethod::CIS, {}, massU); }
			catch (const std::invalid_argument&) { return; }
			throw std::runtime_error("Accepted invalid atomic recoil inputs");
		};
		reject(0.);
		reject(std::numeric_limits<double>::quiet_NaN());
		ion.ElectricField.X = .001;
		reject(nuclear);
		ion.ElectricField.X = 0.;
		ion.betaElectrons = 1;
		reject(nuclear);
		ion.betaElectrons = 0;
		ion.atoms.emplace_back(1, 0);
		reject(nuclear);
	}

	void checkEvenTemperedHydrogen(const std::filesystem::path& directory)
	{
		const auto& entry = BasisSets::catalog[BasisSets::hydrogenETIndex];
		Chemistry::Basis basis;
		basis.Load((directory / entry.file).string());
		checkBasisCounts(basis, entry.file, { 79 });
		const auto& shells = basis.atoms.front().shells;
		if (shells.size() != 19 + 20)
			throw std::runtime_error("Expected 19s and 20p shells for even-tempered hydrogen");
		for (int i = 0; i < 39; ++i)
		{
			const auto& aos = shells[i].basisFunctions;
			const int exponent = i < 19 ? 14 - i : 5 - (i - 19);
			if (aos.size() != (i < 19 ? 1u : 3u))
				throw std::runtime_error("Incorrect even-tempered hydrogen shell");
			for (const auto& ao : aos)
				if (ao.gaussianOrbitals.size() != 1 || ao.gaussianOrbitals.front().alpha != std::ldexp(1., exponent))
					throw std::runtime_error("Incorrect even-tempered hydrogen primitive");
		}

		auto mol = neutralAtom(basis, 1);
		HartreeFock::UnrestrictedHartreeFock u;
		u.addAsymmetry = false;
		u.enforceAtomicSymmetry = true;
		u.alpha = .5;
		u.initGuess = 0.;
		u.UseDIIS = true;
		u.normalIterAfterDIIS = 0;
		u.integralsRepository.SetUseLotsOfMemory(true);
		u.Init(&mol);
		const double energy = u.Calculate();
		if (!u.converged || !(std::abs(energy + .49999968293101) < 1.e-8))
			throw std::runtime_error("Incorrect even-tempered hydrogen ground state");

		// The main chart groups each degenerate p triplet into one stick, in increasing
		// wavelength order. These are the computed values from the benchmark, not observations.
		const auto spectrum = HartreeFock::PostHFSpectrum(u, HartreeFock::PostHFMethod::CIS, {});
		// B = 0, so UTDHF and UCIS agree even across this wide energy range.
		// Degenerate p shells can have different dipole orientations.
		const auto td = HartreeFock::PostHFSpectrum(u, HartreeFock::PostHFMethod::TDHF,
			{12, 0., Spectral::CISAlgorithm::Davidson});
		if (td.cisAlgorithm != Spectral::CISAlgorithm::Davidson || td.transitions.size() != 12 ||
			spectrum.transitions.size() < 12)
			throw std::runtime_error("Incorrect hydrogen UTDHF Davidson root count");
		for (std::size_t k = 0; k < td.transitions.size(); ++k)
			if (!(std::abs(td.transitions[k].energy - spectrum.transitions[k].energy) < 1.e-9))
				throw std::runtime_error("Hydrogen UTDHF Davidson disagrees with UCIS");
		constexpr auto nm = Spectral::SpectrumUnit::Nanometer;
		const auto sticks = spectrum.absorptionPlot(nm, Spectral::SpectrumRange{ 93.5, 124. }.toEV(nm));
		constexpr std::pair<double, double> expected[] = {
			{ 93.7228207, .0081388540 }, { 94.9221693, .0141907995 }, { 97.2017260, .0294274384 },
			{ 102.5175983, .0803053390 }, { 121.5023722, .4144372625 }
		};
		if (sticks.points.size() != std::size(expected))
			throw std::runtime_error("Expected five even-tempered hydrogen Lyman sticks");
		for (size_t i = 0; i < sticks.points.size(); ++i)
		{
			const auto [wavelength, strength] = sticks.points[i];
			if (!(std::abs(wavelength - expected[i].first) < 1.e-5 && std::abs(strength - expected[i].second) < 1.e-7))
				throw std::runtime_error("Incorrect even-tempered hydrogen Lyman line near " + std::to_string(expected[i].first) + " nm");
		}
		checkAtomicRecoil(u, spectrum, basis.atoms.front());
	}

	void checkAugmentedBasis(const std::filesystem::path& file, const std::vector<unsigned>& expectedAOs,
		double expectedEV, double expectedStrength)
	{
		Chemistry::Basis basis;
		basis.Load(file.string());
		const auto name = file.filename().string();
		checkBasisCounts(basis, name, expectedAOs);

		auto mol = neutralAtom(basis, 1);
		HartreeFock::UnrestrictedHartreeFock u;
		u.addAsymmetry = false;
		u.normalIterAfterDIIS = 0;
		u.Init(&mol);
		u.Calculate();
		if (!u.converged) throw std::runtime_error(name + " hydrogen SCF failed");
		HartreeFock::UnrestrictedConfigurationInteractionSingles cis(u);
		const auto [energy, strength] = firstBrightP(cis.getUTDHFSpectrum());
		if (!(std::abs(energy * Hartree - expectedEV) < 1e-6 && std::abs(strength - expectedStrength) < 1e-7))
			throw std::runtime_error(name + " hydrogen UTDHF resonance mismatch");
	}

	void checkDiffuseLayers(const std::filesystem::path& directory)
	{
		// The NWChem exports group shells by angular momentum. Generated shells are appended.
		auto primitives = [](const Systems::AtomWithShells& atom)
			{
				std::vector<std::tuple<unsigned, double, double, double>> result;
				for (const auto& shell : atom.shells)
					for (const auto& ao : shell.basisFunctions)
						for (const auto& g : ao.gaussianOrbitals)
							result.emplace_back(g.angularMomentum.GetTotalCanonicalIndex(), g.alpha, g.coefficient, g.normalizationFactor);
				std::sort(result.begin(), result.end());
				return result;
			};

		Chemistry::Basis base, reference;
		base.Load((directory / "d-aug-cc-pvdz.0.nw").string());
		for (int layers : { 1, 2 })
		{
			const auto file = "d-aug-cc-pvdz-extra" + std::to_string(layers) + ".nw";
			reference.Load((directory / file).string());
			for (const auto& expected : reference.atoms)
			{
				auto atom = neutralAtom(base, expected.Z).atoms.front();
				const auto before = atom.CountNumberOfContractedGaussians();
				const auto added = Chemistry::Basis::AddDiffuseLayers(atom, layers);
				if (before + added != expected.CountNumberOfContractedGaussians() ||
					atom.CountNumberOfContractedGaussians() != before + added || primitives(atom) != primitives(expected))
					throw std::runtime_error(file + " diffuse layer mismatch for Z=" + std::to_string(atom.Z));
			}
		}

		// Both outer S primitives are contracted. The P exponents also occur in a
		// contraction but each is free in another column, including the padded SP.
		std::istringstream input(
			"H S\n 3 1\nH S\n 1 1\nH SP\n 0.4 0.7 0\n 0.1 0.3 1\n"
			"H P\n 1 0.2 0\n 0.4 0.5 1\n 0.1 0.3 0\nEND\n");
		base.Load(input);
		auto& h = base.atoms.at(0);
		h.SetPosition(Vector3D<double>(1., 2., 3.));
		const auto original = h.shells.size();
		for (int layers : { -1, 5 })
		{
			try { Chemistry::Basis::AddDiffuseLayers(h, layers); }
			catch (const std::invalid_argument&) { continue; }
			throw std::runtime_error("Invalid diffuse layer count accepted");
		}
		if (Chemistry::Basis::AddDiffuseLayers(h, 0) != 0 || h.shells.size() != original ||
			Chemistry::Basis::AddDiffuseLayers(h, 4) != 12 || h.shells.size() != original + 4)
			throw std::runtime_error("Expected four extra P shells only");
		for (const auto& ao : h.shells.at(original).basisFunctions)
		{
			const auto& g = ao.gaussianOrbitals.at(0);
			if (ao.AtomicOrbital() != 'p' || g.alpha != 0.025 || (ao.center - h.position).Length() != 0. ||
				(g.center - h.position).Length() != 0.)
				throw std::runtime_error("Incorrect extrapolated SP exponent or center");
		}

		// Duplicated functions must fail before attempting to invert the overlap.
		std::istringstream duplicate("H S\n 0.1 1\nH S\n 0.1 1\nEND\n");
		base.Load(duplicate);
		auto mol = neutralAtom(base, 1);
		HartreeFock::UnrestrictedHartreeFock hf;
		try { hf.Init(&mol); }
		catch (const std::runtime_error& e)
		{
			if (std::string(e.what()).find("linearly dependent") != std::string::npos) return;
			throw;
		}
		throw std::runtime_error("Singular overlap accepted");
	}

	void checkAtomicSpectra(const std::filesystem::path& file)
	{
		Chemistry::Basis basis;

		basis.Load(file.string());

		auto run = [&](unsigned z, bool diffuseH, double nistCm, TDHFReferenceLine ciRef, TDHFReferenceLine tdRef)
			{
				auto mol = neutralAtom(basis, z);

				if (diffuseH)
				{
					auto& h = mol.atoms.front();

					for (double a : { 0.25, 0.25 / 3., 0.25 / 9. })
					{
						h.AddShell("P");

						auto& shell = h.shells.back();

						shell.AddGaussians(a);
						shell.Normalize();
					}

					mol.Init();
				}

				HartreeFock::UnrestrictedHartreeFock u;

				u.addAsymmetry = false;
				u.normalIterAfterDIIS = 0;

				u.Init(&mol);
				u.Calculate();

				if (!u.converged)
					throw std::runtime_error("Atomic UHF failed");

				HartreeFock::UnrestrictedConfigurationInteractionSingles cis(u);

				const auto ci = cis.getUCISSpectrum();
				const auto td = cis.getUTDHFSpectrum();

				if (z == 1)
				{
					if (!cis.getUTDHFBlocks().B.isZero(1e-12))
						throw std::runtime_error("Hydrogen B must vanish");

					checkHydrogenLines(u, ci, td);
				}

				auto compare = [&](const char* method, const auto& spectrum, TDHFReferenceLine expected)
					{
						const auto [w, f] = firstBrightP(spectrum);

						const std::string label = "Z=" + std::to_string(z) + (diffuseH ? " +3P " : " ") + method;

						if (!(std::abs(w - expected.energy) < 1e-7 && std::abs(f - expected.strength) < 1e-6))
							throw std::runtime_error(label + " atomic resonance mismatch");

						std::cout << label << " E=" << w * Hartree << " eV, sum f=" << f;

						if (nistCm > 0.)
							std::cout << ", error vs NIST=" << (w - nistCm / 219474.63136314) * Hartree << " eV";

						std::cout << '\n';
					};

				compare("UCIS", ci, ciRef);
				compare("UTDHF", td, tdRef);
				if (z == 11)
				{
					// Automatic should solve the 280-dimensional problem densely
					// and still return only the requested six transition lines.
					using Algorithm = Spectral::CISAlgorithm;
					const Spectral::ExcitationLimits automatic{ 6, 0. }, iterative{ 6, 0., Algorithm::Davidson };
					const auto autoCI = cis.getUCISSpectrum(nullptr, automatic);
					const auto autoTD = cis.getUTDHFSpectrum(automatic);
					if (autoCI.cisAlgorithm != Algorithm::Dense || autoTD.cisAlgorithm != Algorithm::Dense)
						throw std::runtime_error("Expected automatic dense Na UCIS and UTDHF");
					checkSpectrumPrefix(ci, autoCI, 6);
					checkSpectrumPrefix(td, autoTD, 6);
					// Forced Davidson can rotate the degenerate P states.
					// firstBrightP compares the sum over the complete multiplet.
					const auto selected = cis.getUCISSpectrum(nullptr, iterative);
					if (selected.cisAlgorithm != Algorithm::Davidson || selected.transitions.size() != 6)
						throw std::runtime_error("Expected Davidson for selected Na UCIS roots");
					compare("UCIS Davidson", selected, ciRef);
					const auto response = cis.getUTDHFSpectrum(iterative);
					if (response.cisAlgorithm != Algorithm::Davidson || response.transitions.size() != 6)
						throw std::runtime_error("Expected Davidson for selected Na UTDHF modes");
					compare("UTDHF Davidson", response, tdRef);

					// The CIS guess solver uses the singles dimension, independently
					// of the much larger EOM singles-and-doubles problem.
					const HartreeFock::EOM::Space space(u);
					const auto seeds = HartreeFock::EOM::cisGuesses(space, 6, Algorithm::Automatic);
					const auto denseSeeds = HartreeFock::EOM::cisGuesses(space, 6, Algorithm::Dense);
					const auto one = HartreeFock::EOM::cisGuesses(space, 1, Algorithm::Automatic);
					if (space.singles != 280 || seeds.products || denseSeeds.products ||
						!one.products || !one.energies.isApprox(denseSeeds.energies.head(1), 1.e-10) ||
						seeds.energies.size() != 6 || denseSeeds.energies.size() != 6 ||
						!seeds.energies.isApprox(denseSeeds.energies, 1.e-10))
						throw std::runtime_error("Na EOM CIS seed choice or energies");
				}
			};

		// Hydrogen with the original basis
		run(1, false, 0.,
			{ 1.45350018, 1.24404588 },
			{ 1.45350018, 1.24404588 });

		// Hydrogen with three additional diffuse P shells
		run(1, true, 82259.16303,
			{ 0.37503402, 0.41765649 },
			{ 0.37503402, 0.41765649 });

		// Lithium
		run(3, false, 14903.84533,
			{ 0.06761950, 0.76429582 },
			{ 0.06749622, 0.76431053 });

		// Sodium
		run(11, false, 16967.636,
			{ 0.07242181, 0.98477506 },
			{ 0.07219941, 0.98249515 });
	}

	void checkTDHFPaths(HartreeFock::RestrictedConfigurationIInteractionSingles& cis, int nOcc, int nVirt)
	{
		const int m = nOcc * nVirt;
		const int M = 4 * m;

		// Path C. Include dark singlets and all three spin projections of each triplet.
		const auto singlets = cis.getSingletTDHFSpectrum();
		const auto Bt = cis.getSpinAdaptedTripletB();
		const auto At = cis.getSpinAdaptedCISTriplet();
		const auto triplets = cis.solveSymmetricTDHF(At, Bt);
		if (singlets.transitions.size() != static_cast<std::size_t>(m) || triplets.energies.size() != m)
			throw std::runtime_error("TDHF Path C root count");

		std::vector<TDHFReferenceLine> expected;
		for (const auto& t : singlets.transitions)
			expected.push_back({ t.energy, t.getOscillatorStrength() });
		for (int n = 0; n < m; ++n)
			for (int spin = 0; spin < 3; ++spin)
				expected.push_back({ triplets.energies(n), 0. });
		std::sort(expected.begin(), expected.end(),
			[](const auto& a, const auto& b) { return a.energy < b.energy; });

		// Spin-orbital rows are ordered by occupied spin orbital, then virtual spin orbital.
		const auto ov = cis.getOccupiedVirtualPositionMatrix();
		if (ov.rows() != m || ov.cols() != 3 || !ov.allFinite())
			throw std::runtime_error("Invalid spatial TDHF positions");

		Eigen::MatrixXd spinOV = Eigen::MatrixXd::Zero(M, 3);
		for (int i = 0; i < 2 * nOcc; ++i)
			for (int a = 0; a < 2 * nVirt; ++a)
				if (i % 2 == a % 2)
					spinOV.row(i * (2 * nVirt) + a) = ov.row((i / 2) * nVirt + a / 2);

		const auto full = cis.getTDHFMatrix();
		if (full.rows() != 2 * M || full.cols() != 2 * M || !full.allFinite())
			throw std::runtime_error("Invalid full TDHF matrix");

		const auto A = full.topLeftCorner(M, M);
		const auto B = full.topRightCorner(M, M);
		const Eigen::MatrixXd plus = A + B;
		const Eigen::MatrixXd minus = A - B;
		checkSpinOrbitalTDHF(TDHFPath::Full, full, plus, minus, spinOV, expected);
		checkSpinOrbitalTDHF(TDHFPath::Reduced, cis.getReducedTDHFMatrix(), plus, minus, spinOV, expected);
	}

	void checkClosedShellEquivalence(const Chemistry::Basis& basis)
	{
		using namespace HartreeFock;

		auto water = waterSTO3G(basis);

		RestrictedHartreeFock r;
		UnrestrictedHartreeFock u;

		r.normalIterAfterDIIS = u.normalIterAfterDIIS = 0;
		u.addAsymmetry = false;

		r.Init(&water);
		const double er = r.Calculate();

		u.Init(&water);
		const double eu = u.Calculate();

		if (!r.converged || !u.converged ||
			r.terminate || u.terminate ||
			!(std::abs(er - eu) < 1e-9))
			throw std::runtime_error("Water HF references disagree");

		const auto& S = r.GetOverlapMatrix().matrix;

		auto align = [&](Eigen::MatrixXd& C)
			{
				if (C.rows() != r.C.rows() || C.cols() != r.C.cols())
					throw std::runtime_error("Water MO dimensions disagree");

				for (Eigen::Index p = 0; p < C.cols(); ++p)
					if (r.C.col(p).dot(S * C.col(p)) < 0.)
						C.col(p) *= -1.;

				if (!((r.C - C).norm() < 1e-7))
					throw std::runtime_error("Water orbitals disagree");
			};

		align(u.Cplus);
		align(u.Cminus);

		SpinOrbitalMP2 rm(r), um(u);

		const auto& rs = rm.space();
		const auto& us = um.space();

		const int no = rs.numberOfOccupied();
		const int nv = rs.numberOfVirtual();

		if (no != 10 || nv != 4 ||
			us.numberOfOccupied() != no ||
			us.numberOfVirtual() != nv)
			throw std::runtime_error("Water orbital dimensions disagree");

		for (int i = 0; i < no; ++i)
			if (rs.occupied(i) != us.occupied(i) ||
				!(std::abs(rs.occupiedEnergy(i) -
					us.occupiedEnergy(i)) < 1e-7))
				throw std::runtime_error("Occupied orbitals disagree");

		for (int a = 0; a < nv; ++a)
			if (rs.virtualOrbital(a) != us.virtualOrbital(a) ||
				!(std::abs(rs.virtualEnergy(a) -
					us.virtualEnergy(a)) < 1e-7))
				throw std::runtime_error("Virtual orbitals disagree");

		const auto& tr = rm.amplitudes();
		const auto& tu = um.amplitudes();

		for (int i = 0; i < no; ++i)
			for (int j = 0; j < no; ++j)
				for (int a = 0; a < nv; ++a)
					for (int b = 0; b < nv; ++b)
						if (!(std::abs(tr(i, j, a, b) -
							tu(i, j, a, b)) < 1e-8))
							throw std::runtime_error("MP2 amplitudes disagree");

		if (!(std::abs(r.GetMP2Energy() - u.GetMP2Energy()) < 1e-9))
			throw std::runtime_error("MP2 energies disagree");

		RestrictedConfigurationIInteractionSingles cis(&r);

		if (!cis.Init())
			throw std::runtime_error("Restricted CIS initialization failed");

		UnrestrictedConfigurationInteractionSingles ucis(u);

		const auto Ar = cis.getSpinAdaptedCISSinglet();
		const auto Au = ucis.getUCISMatrix();

		const Eigen::Index m = Ar.rows();

		if (m != 10 || Ar.cols() != m ||
			Au.rows() != 2 * m || Au.cols() != 2 * m)
			throw std::runtime_error("Unexpected water CIS dimensions");

		Eigen::MatrixXd P(2 * m, m);

		P.topRows(m).setIdentity();
		P.bottomRows(m).setIdentity();

		P /= std::sqrt(2.);

		if (!((Au * P - P * Ar).norm() < 1e-7))
			throw std::runtime_error("CIS singlet blocks disagree");

		CISAmplitudeMap mapR(rs, cis), mapU(us, ucis);

		for (Eigen::Index k = 0; k < m; ++k)
		{
			const Eigen::VectorXd x =
				Eigen::VectorXd::Unit(m, k);

			if (!mapR.expand(x).isApprox(
				mapU.expand(P.col(k)), 1e-12))
				throw std::runtime_error("CIS amplitude maps disagree");
		}

		Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> esR(Ar), esU(Au);

		if (esR.info() != Eigen::Success || esU.info() != Eigen::Success)
			throw std::runtime_error("Water CIS diagonalization failed");

		const Eigen::MatrixXd overlaps = esU.eigenvectors().transpose() * P * esR.eigenvectors();

		const CISDCorrection cr(rm), cu(um);

		Eigen::VectorXd s2;

		auto rd = cis.getSingletCISDSpectrum();
		auto ud = ucis.getUCISDSpectrum(&s2);

		using Type = Spectral::SpectrumReference::Type;

		if (rd.reference.type != Type::RHF || ud.reference.type != Type::UHF || s2.size() != 2 * m)
			throw std::runtime_error("Incorrect closed-shell CIS(D) reference or spin count");

		auto orderByParent = [](auto& lines, std::size_t n)
			{
				if (lines.size() != n ||
					!std::is_sorted(lines.begin(), lines.end(),
						[](const auto& a, const auto& b)
						{
							return a.energy < b.energy;
						}))
					throw std::runtime_error("Incorrect CIS(D) line count or energy order");

				std::sort(lines.begin(), lines.end(),
					[](const auto& a, const auto& b)
					{
						return a.upperState < b.upperState;
					});

				for (std::size_t i = 0; i < n; ++i)
					if (lines[i].lowerState != 0 || lines[i].upperState != i + 1 || !std::isfinite(lines[i].energy) || lines[i].energy <= 0.)
						throw std::runtime_error("Invalid water CIS(D) transition");
			};

		orderByParent(rd.transitions, m);
		orderByParent(ud.transitions, 2 * m);

		std::vector<bool> matched(2 * m, false);

		for (Eigen::Index k = 0; k < m; ++k)
		{
			Eigen::Index j;

			const double overlap = overlaps.col(k).cwiseAbs().maxCoeff(&j);

			if (!(overlap > 1. - 1e-8))
				throw std::runtime_error("No matching water UCIS singlet");

			const auto rr = cr.compute(esR.eigenvalues()(k), mapR.expand(esR.eigenvectors().col(k)));

			const auto ru = cu.compute(esU.eigenvalues()(j), mapU.expand(esU.eigenvectors().col(j)));

			if (!(std::abs(rr.cisEnergy - ru.cisEnergy) < 1e-8 &&
				std::abs(rr.direct - ru.direct) < 1e-8 &&
				std::abs(rr.indirect - ru.indirect) < 1e-8 &&
				std::abs(rr.correctedEnergy() - ru.correctedEnergy()) < 1e-8))
				throw std::runtime_error("Restricted and unrestricted CIS(D) disagree");

			if (matched[j] || !(std::abs(s2(j)) < 1e-8))
				throw std::runtime_error("Invalid water UCIS(D) singlet match");

			matched[j] = true;

			const auto& a = rd.transitions[k];
			const auto& b = ud.transitions[j];

			const auto& muR = a.transitionDipole;
			const auto& muU = b.transitionDipole;

			if (!(std::abs(a.energy - rr.correctedEnergy()) < 1e-8 &&
				std::abs(b.energy - ru.correctedEnergy()) < 1e-8 &&
				std::abs(a.energy - b.energy) < 1e-8 &&
				((muR - muU).Length() < 1e-7 || (muR + muU).Length() < 1e-7) &&
				std::abs(a.getOscillatorStrength() - b.getOscillatorStrength()) < 1e-7))
				throw std::runtime_error("Closed-shell CIS(D) spectra disagree");
		}

		for (Eigen::Index j = 0; j < 2 * m; ++j)
		{
			if (matched[j])
				continue;

			const auto& line = ud.transitions[j];

			if (!(std::abs(s2(j) - 2.) < 1e-8 && line.getOscillatorStrength() < 1e-12))
				throw std::runtime_error("Expected a dark water UCIS(D) triplet");
		}

		const auto dr = cis.getOccupiedVirtualPositionMatrix();
		const auto du = ucis.getOccupiedVirtualPositionMatrix();

		if (dr.rows() != m || du.rows() != 2 * m ||
			dr.cols() != 3 || du.cols() != 3 ||
			!((du - std::sqrt(2.) * P * dr).norm() < 1e-7))
			throw std::runtime_error("CIS transition dipoles disagree");
	}


	void checkWaterU(const Eigen::Tensor<double, 4>& u, Eigen::Index root)
	{
		if (u.dimension(0) != 10 || u.dimension(1) != 10 ||
			u.dimension(2) != 4 || u.dimension(3) != 4)
			throw std::runtime_error("Unexpected water CIS(D) dimensions");

		double norm2 = 0.;

		for (int i = 0; i < 10; ++i)
			for (int j = 0; j < 10; ++j)
				for (int a = 0; a < 4; ++a)
					for (int b = 0; b < 4; ++b)
					{
						const double v = u(i, j, a, b);

						if (!(std::abs(v + u(j, i, a, b)) < 1e-12 &&
							std::abs(v + u(i, j, b, a)) < 1e-12))
							throw std::runtime_error("Incorrect CIS(D) antisymmetry");

						norm2 += v * v;
					}

		// Full ordered sum from an independent determinant calculation.
		constexpr double expected[] = {
			0.24753410723514,
			0.18530719034990,
			0.25114026099677
		};

		if (root < 3 && !(std::abs(norm2 - expected[root]) < 1e-8))
			throw std::runtime_error("Incorrect water CIS(D) coupling norm");
	}

	void checkDirectDenominator(const HartreeFock::CISDCorrection& correction, const HartreeFock::SpinOrbitalSpace& space)
	{
		const int no = space.numberOfOccupied();
		const int nv = space.numberOfVirtual();

		Eigen::Tensor<double, 4> u(no, no, nv, nv);
		u.setZero();

		const double gap = space.virtualEnergy(0) + space.virtualEnergy(1) - space.occupiedEnergy(0) - space.occupiedEnergy(1);

		if (correction.computeDirect(gap, u) != 0.)
			throw std::runtime_error("Nonzero correction for zero coupling");

		u(0, 1, 0, 1) = u(1, 0, 1, 0) = 1.;
		u(1, 0, 0, 1) = u(0, 1, 1, 0) = -1.;

		if (!(std::abs(correction.computeDirect(gap - 0.25, u) + 4.) < 1e-10 &&
			std::abs(correction.computeDirect(gap + 0.25, u) - 4.) < 1e-10))
			throw std::runtime_error("Incorrect CIS(D) sign or prefactor");

		for (double offset : { -5e-9, 0., 5e-9 })
		{
			try
			{
				correction.computeDirect(gap + offset, u);
			}
			catch (const std::domain_error&)
			{
				continue;
			}

			throw std::runtime_error("CIS(D) accepted a near-zero denominator");
		}
	}


	template<class Error, class F> void expectCISDError(F run)
	{
		try
		{
			run();
		}
		catch (const Error&)
		{
			return;
		}

		throw std::runtime_error("CIS(D) accepted an invalid input or result");
	}

	void checkWaterCISDGuards(const HartreeFock::CISDCorrection& correction, double omega, const Eigen::MatrixXd& b)
	{
		const double nan = std::numeric_limits<double>::quiet_NaN();

		auto invalid = [&](double w, const Eigen::MatrixXd& x,
			double gap = HartreeFock::CISDCorrection::defaultMinimumGap)
			{
				expectCISDError<std::invalid_argument>(
					[&] { correction.compute(w, x, gap); });
			};

		invalid(0., b);
		invalid(-1., b);
		invalid(nan, b);

		invalid(omega, b, -1.);
		invalid(omega, b, nan);

		invalid(omega, 2. * b);
		invalid(omega, b.transpose());
		invalid(omega, nan * b);

		// Every coupled double for this fixture lies
		// inside this large gap.
		expectCISDError<std::domain_error>([&] { correction.compute(omega, b, 100.); });

		// Synthetic energy with the first water singlet's
		// amplitudes. The corrected energy becomes negative.
		expectCISDError<std::domain_error>([&] { correction.compute(0.001, b); });
	}

	void checkSingletCISDSpectrum(const Spectral::ElectronicSpectrum& cis, const Spectral::ElectronicSpectrum& corrected, const Eigen::VectorXd& expected)
	{
		const auto n = cis.transitions.size();

		if (corrected.transitions.size() != n ||
			expected.size() != static_cast<Eigen::Index>(n) ||
			corrected.reference.type != Spectral::SpectrumReference::Type::RHF ||
			corrected.reference.energyHartree != cis.reference.energyHartree)
			throw std::runtime_error("Incorrect CIS(D) spectrum or reference");

		std::vector<bool> seen(n, false);
		double previous = 0.;

		for (const auto& tr : corrected.transitions)
		{
			if (tr.lowerState != 0 ||
				tr.upperState == 0 ||
				tr.upperState > n ||
				!(tr.energy > 0. && tr.energy >= previous))
				throw std::runtime_error("Incorrect CIS(D) state or energy order");

			const auto k = tr.upperState - 1;

			if (seen[k])
				throw std::runtime_error("Duplicate CIS(D) state");

			seen[k] = true;
			previous = tr.energy;

			const auto& base = cis.transitions[k];
			const auto& mu = base.transitionDipole;

			const double f =
				base.getOscillatorStrength() * expected(k) / base.energy;

			if (!(std::abs(tr.energy - expected(k)) < 1e-8 &&
				((tr.transitionDipole - mu).Length() < 1e-10 ||
					(tr.transitionDipole + mu).Length() < 1e-10) &&
				std::abs(tr.getOscillatorStrength() - f) < 1e-8))
				throw std::runtime_error("Incorrect CIS(D) transition");
		}
	}

	void checkWaterExcitationLimits(HartreeFock::RestrictedConfigurationIInteractionSingles& cis,
		const Spectral::ElectronicSpectrum& full, const Eigen::VectorXd& expectedCorrected)
	{
		// The dark second singlet counts as a state and lies exactly on this cutoff.
		const double cutoff = full.transitions[1].getEnergyEV();
		const auto firstTwo = cis.getSingletCISSpectrum({ 2, 0. });
		checkSpectrumPrefix(full, firstTwo, 2);
		checkSpectrumPrefix(full, cis.getSingletCISSpectrum({ 0, cutoff }), 2);
		checkSpectrumPrefix(full, cis.getSingletCISSpectrum({ 3, cutoff }), 2);
		checkSpectrumPrefix(full, cis.getSingletCISSpectrum({ 1, cutoff }), 1);
		checkSpectrumPrefix(full, cis.getSingletCISSpectrum({ 100, 0. }), full.transitions.size());

		// A cutoff between the first corrected and uncorrected energies must exclude it.
		const double belowFirst = 0.5 * (full.transitions.front().energy + expectedCorrected(0)) * Hartree;
		checkSpectrumPrefix(full, cis.getSingletCISDSpectrum({ 0, belowFirst }), 0);
		checkSingletCISDSpectrum(firstTwo, cis.getSingletCISDSpectrum({ 2, 0. }), expectedCorrected.head(2));
		checkSingletCISDSpectrum(firstTwo, cis.getSingletCISDSpectrum({ 0, cutoff }), expectedCorrected.head(2));

		using Algorithm = Spectral::CISAlgorithm;
		// On this small system automatic selection uses dense diagonalization.
		// A request for the entire spectrum also uses dense, even when forced.
		const auto all = cis.getSingletCISSpectrum({ 0, 0., Algorithm::Davidson });
		if (firstTwo.cisAlgorithm != Algorithm::Dense || all.cisAlgorithm != Algorithm::Dense)
			throw std::runtime_error("Unexpected solver for small or complete water CIS spectrum");
		checkSpectrumPrefix(full, all, full.transitions.size());
		checkDavidsonLines(full, cis.getSingletCISSpectrum({ 0, cutoff, Algorithm::Davidson }), 2);
		checkDavidsonLines(full, cis.getSingletCISSpectrum({ 1, cutoff, Algorithm::Davidson }), 1);
		checkDavidsonLines(cis.getSingletCISDSpectrum({ 2, 0., Algorithm::Dense }),
			cis.getSingletCISDSpectrum({ 3, cutoff, Algorithm::Davidson }), 2);
		checkDavidsonLines(full, cis.getSingletCISDSpectrum({ 0, belowFirst, Algorithm::Davidson }), 0);
		expectCISDError<std::invalid_argument>([&] { cis.getSingletCISSpectrum({ 2, 0., static_cast<Algorithm>(-1) }); });

		expectCISDError<std::invalid_argument>([&] { cis.getSingletCISDSpectrum({ -1, 0. }); });
		for (double bad : { -1., std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity() })
			expectCISDError<std::invalid_argument>([&] { cis.getSingletCISDSpectrum({ 1, bad }); });
	}

	void checkWaterCIS(const Chemistry::Basis& basis)
	{
		auto run = [&](Vector3D<double> shift)
			{
				auto water = waterSTO3G(basis, shift);
				HartreeFock::RestrictedHartreeFock hf;
				hf.normalIterAfterDIIS = 0;
				hf.Init(&water);
				const double energy = hf.Calculate();
				if (!hf.converged || hf.terminate || !std::isfinite(energy))
					throw std::runtime_error("Water RHF failed");

				checkRestrictedSpinOrbitalSpace(hf);

				HartreeFock::RestrictedConfigurationIInteractionSingles cis(&hf);
				if (!cis.Init())
					throw std::runtime_error("Water CIS initialization failed");

				const auto ov = cis.getOccupiedVirtualPositionMatrix();
				if (ov.rows() != 10 || ov.cols() != 3)
					throw std::runtime_error("Water OV dimensions");

				const auto r = cis.getMOPositionMatrices();
				for (int i = 0; i < 5; ++i)
					for (int a = 5; a < 7; ++a)
					{
						Eigen::RowVector3d expected(r.x(i, a), r.y(i, a), r.z(i, a));
						if (!((ov.row(2 * i + a - 5) - expected).norm() < 1e-10))
							throw std::runtime_error("Water OV row order");
					}

				checkSpinAdaptedB(cis, 5, 2);

				// The test diagonalizes the small singlet block separately to inspect X.
				const auto A = cis.getSpinAdaptedCISSinglet();
				Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(A);
				if (es.info() != Eigen::Success)
					throw std::runtime_error("Water CIS eigensolver failed");

				const auto& X = es.eigenvectors();
				if (X.rows() != 10 || X.cols() != 10 || !((X.transpose() * X - Eigen::MatrixXd::Identity(10, 10)).norm() < 1e-10))
					throw std::runtime_error("Water CIS eigenvector normalization");

				Eigen::VectorXd expectedCorrected(X.cols());

				{
					HartreeFock::SpinOrbitalMP2 mp2(hf);
					const HartreeFock::CISAmplitudeMap map(mp2.space(), cis);
					const HartreeFock::CISDCorrection correction(mp2);

					checkDirectDenominator(correction, mp2.space());

					// Independent determinant calculation, in Hartree.
					constexpr double expectedDirect[10] = {
						-0.03693075844919,
						-0.02750537715354,
						-0.03640369868009,
						-0.02817504280427,
						-0.01619157219783,
						-0.02600327504088,
						-0.05577598899757,
						-0.06559948895399,
						-0.14507209743327,
						-0.12047568928206
					};

					constexpr double expectedIndirect[10] = {
						0.02410633628062,
						0.02605659592686,
						0.03626137837734,
						0.04135731001816,
						0.04289484104881,
						0.01643666327290,
						0.01776133163321,
						0.03150724396531,
						0.02381207451189,
						0.02538537865441
					};

					const auto tdhf = cis.getTDHFMatrix();

					const Eigen::Index m = tdhf.rows() / 2;

					const auto full = tdhf.topLeftCorner(m, m);
					const auto tdhfB = tdhf.topRightCorner(m, m);

					for (Eigen::Index k = 0; k < X.cols(); ++k)
					{
						const auto b = map.expand(X.col(k));

						checkWaterU(correction.computeU(b), k);

						const double omega = es.eigenvalues()(k);

						const auto result = correction.compute(omega, b);

						if (!(std::abs(result.direct - expectedDirect[k]) < 1e-8))
							throw std::runtime_error("Incorrect direct CIS(D) energy");

						if (!(std::abs(result.indirect - expectedIndirect[k]) < 1e-8))
							throw std::runtime_error("Incorrect indirect CIS(D) energy");

						const double delta = expectedDirect[k] + expectedIndirect[k];

						expectedCorrected(k) = omega + delta;

						if (!(result.cisEnergy == omega &&
							std::abs(result.correction() - delta) < 1e-8 &&
							std::abs(result.correctedEnergy() - (omega + delta)) < 1e-8))
							throw std::runtime_error("Incorrect combined CIS(D) result");

						const auto flipped = correction.compute(omega, -b);

						if (!(std::abs(flipped.direct - result.direct) < 1e-12 &&
							std::abs(flipped.indirect - result.indirect) < 1e-12 &&
							std::abs(flipped.correctedEnergy() - result.correctedEnergy()) < 1e-12))
							throw std::runtime_error("CIS(D) depends on eigenvector sign");

						if (k == 0)
							checkWaterCISDGuards(correction, omega, b);

						Eigen::VectorXd v(b.size());

						for (int i = 0; i < b.rows(); ++i)
							for (int a = 0; a < b.cols(); ++a)
								v(i * b.cols() + a) = b(i, a);

						if (!(std::abs(v.squaredNorm() - 1.) < 1e-10 &&
							(full * v - es.eigenvalues()(k) * v).norm() < 1e-9))
							throw std::runtime_error("Incorrect RHF CIS expansion");

						const auto C = correction.computeC(b);

						const Eigen::VectorXd expectedC = tdhfB * v;

						if (C.rows() != b.rows() || C.cols() != b.cols())
							throw std::runtime_error("Incorrect CIS(D) C dimensions");

						for (Eigen::Index i = 0; i < b.rows(); ++i)
							for (Eigen::Index a = 0; a < b.cols(); ++a)
								if (!(std::abs(C(i, a) - expectedC(i * b.cols() + a)) < 1e-10))
									throw std::runtime_error("Incorrect CIS(D) intermediate C");
					}
				}

				const auto s = cis.getSingletCISSpectrum();
				if (s.transitions.size() != 10)
					throw std::runtime_error("Expected ten water singlets");

				checkSingletCISDSpectrum(s, cis.getSingletCISDSpectrum(), expectedCorrected);
				checkWaterExcitationLimits(cis, s, expectedCorrected);
				checkDavidsonLines(s, HartreeFock::PostHFSpectrum(hf, HartreeFock::PostHFMethod::CIS,
					{ 3, 0., Spectral::CISAlgorithm::Davidson }), 3);

				checkSingletTDHF(cis, s, 0.35477825, 0.00211400);
				checkTDHFPaths(cis, 5, 2);

				// Complete singlet space: sum of squared dipoles = 2 * ||ov||_F^2.
				double sumD = 0.;
				for (const auto& t : s.transitions)
					sumD += t.getDipoleStrength();

				if (!(std::abs(sumD - 2. * ov.squaredNorm()) < 1e-9))
					throw std::runtime_error("Water CIS dipole strength sum");

				checkRestrictedMOIntegrals(hf);
				checkSpinOrbitalMP2(hf);

				hf.terminate = true;
				expectCISDError<std::runtime_error>([&] {
					cis.getSingletCISDSpectrum({ 1, 0., Spectral::CISAlgorithm::Davidson });
				});
				return s;
			};

		const auto original = run({ 0., 0., 0. });
		const auto shifted = run({ 10., -5., 3. });

		// Internal CIS / STO-3G regression values, checked against spin-orbital CIS.
		// Columns are excitation energy in hartree and oscillator strength f.
		constexpr double expected[10][2] = {
			{ 0.3564617587, 0.0023412740 },
			{ 0.4160717386, 0.0000000000 },
			{ 0.5056282877, 0.0649262732 },
			{ 0.5551918860, 0.0154673554 },
			{ 0.6553184485, 1.2519369106 },
			{ 0.9101216891, 0.8488068062 },
			{ 1.3007851948, 0.0923718459 },
			{ 1.3257620652, 0.0009454595 },
			{ 20.0109794203, 0.0573552111 },
			{ 20.0505319444, 0.0829225923 }
		};

		for (unsigned int n = 0; n < 10; ++n)
		{
			const auto& a = original.transitions[n];
			const auto& b = shifted.transitions[n];
			const double f = a.getOscillatorStrength();

			if (a.lowerState != 0 || a.upperState != n + 1 ||
				b.lowerState != 0 || b.upperState != n + 1 ||
				!(std::abs(a.energy - expected[n][0]) < 1e-7 &&
					std::abs(f - expected[n][1]) < (n == 1 ? 1e-12 : 1e-7)))
				throw std::runtime_error("Water CIS root " + std::to_string(n + 1));

			// An isolated real eigenvector can change its overall sign.
			const auto& u = a.transitionDipole;
			const auto& v = b.transitionDipole;
			if (!(std::abs(a.energy - b.energy) < 1e-9 &&
				std::abs(f - b.getOscillatorStrength()) < 1e-9 &&
				((u - v).Length() < 1e-9 || (u + v).Length() < 1e-9)))
				throw std::runtime_error("Origin dependence at root " + std::to_string(n + 1));
		}
	}

}

void runGaussianTests(const std::filesystem::path&);
void runResponseTests(const std::filesystem::path&);
void runDipoleResponseTests(const std::filesystem::path&);
void runRelativityTests(const std::filesystem::path&);
void runVibrationTests(const std::filesystem::path&);
void runRotorSpinTests();
void runRotorModelTests();
void RunLinearRovibrationalTests();
void RunInfraredMeasurementTests();
void RunCO2CollisionTests();
void RunWaterRotationTests();
void RunWaterCollisionTests();
void RunCollisionParameterTests(const Chemistry::Basis&);
void RunMultipoleRotorTests();
void RunMolecularCollisionTests(const Chemistry::Basis&);
void RunSphericalTests(const std::filesystem::path& directory);
void RunSphericalDerivativeTests();
void RunSurfaceParallelTests();
void RunIsotopicFieldTests();
void runRadialFitTests();
void runAnharmonicTests();
void runAnharmonicFieldTests(const std::filesystem::path&);
void runEmissionTests(const std::filesystem::path&);
void runStructureTests(const std::filesystem::path&);
void runLargeBasisTests(const std::filesystem::path&);
void runMP2DipoleTests(const std::filesystem::path&);
void runPropertyTests(const std::filesystem::path&);
void runPhosphorescenceTests(const std::filesystem::path&);
void runCITests(const std::filesystem::path&, bool benchmark, bool fullDense);
void runMRPT2Tests(const std::filesystem::path&);
void benchmarkMRPT2(const std::filesystem::path&, bool streamed);

int main(int argc, char** argv)
{
	try {
		std::cout << std::unitbuf << "Eigen alignment=" << EIGEN_DEFAULT_ALIGN_BYTES << ", system allocator=" << EIGEN_MALLOC_ALREADY_ALIGNED << '\n';
		// Client allocates; library destructor frees. The old AVX2/SSE mix
		// crashed here with STATUS_HEAP_CORRUPTION in x64 Release.
		for (int n = 1; n <= 32; ++n) {
			auto hf = std::make_unique<HartreeFock::RestrictedHartreeFock>();
			hf->h = Eigen::MatrixXd::Ones(n, n);
		}

		const std::filesystem::path sto = argc > 1 ? argv[1] : "sto3g.txt";
		if (argc == 3 && std::string(argv[2]) == "--hydrogen-et") {
			checkEvenTemperedHydrogen(sto.parent_path());
			std::cout << "Even-tempered hydrogen UCIS Lyman spectrum passed\n";
			return 0;
		}
		if (argc == 3 && std::string(argv[2]) == "--large-basis") {
			runLargeBasisTests(sto);
			return 0;
		}
		if (argc == 3 && std::string(argv[2]) == "--structure") {
			runStructureTests(sto);
			RunSurfaceParallelTests();
			runMP2DipoleTests(sto);
			return 0;
		}
		if (argc == 3 && std::string(argv[2]) == "--properties") { runPropertyTests(sto); return 0; }
		if (argc == 3 && std::string(argv[2]) == "--phosphorescence") { runPhosphorescenceTests(sto); return 0; }
		if (argc == 3 && std::string(argv[2]) == "--soc") { runRelativityTests(sto); return 0; }
		if (argc == 3 && std::string(argv[2]) == "--vibrations") {
			runVibrationTests(sto);
			runRotorSpinTests();
			runRotorModelTests();
			RunLinearRovibrationalTests();
			RunInfraredMeasurementTests();
			RunCO2CollisionTests();
			RunWaterRotationTests();
			RunWaterCollisionTests();
			RunMultipoleRotorTests();
			Chemistry::Basis collisionBasis;
			collisionBasis.Load(sto.string());
			RunCollisionParameterTests(collisionBasis);
			RunMolecularCollisionTests(collisionBasis);
			RunIsotopicFieldTests();
			runRadialFitTests();
			return 0;
		}
		if (argc == 3 && std::string(argv[2]) == "--anharmonic") {
			runAnharmonicTests();
			runAnharmonicFieldTests(sto);
			return 0;
		}
		if (argc == 3 && std::string(argv[2]) == "--emission") { runEmissionTests(sto); return 0; }
		if (argc == 3 && std::string(argv[2]) == "--response") { runResponseTests(sto); return 0; }
		if (argc == 3 && std::string(argv[2]) == "--polarizability") { runDipoleResponseTests(sto); return 0; }
		if (argc == 3 && std::string(argv[2]) == "--gaussian") { runGaussianTests(sto); return 0; }
		if (argc == 3 && std::string(argv[2]) == "--spherical") {
			RunSphericalTests(sto.parent_path());
			RunSphericalDerivativeTests();
			return 0;
		}
		if (argc == 3 && (std::string(argv[2]) == "--mrpt2-reference" || std::string(argv[2]) == "--mrpt2-streamed")) {
			benchmarkMRPT2(sto, std::string(argv[2]) == "--mrpt2-streamed");
			return 0;
		}
		if (argc == 3 && std::string(argv[2]) == "--mrpt2") {
			runMRPT2Tests(sto);
			return 0;
		}
		if (argc == 3 && (std::string(argv[2]) == "--ci" || std::string(argv[2]) == "--ci-benchmark" ||
			std::string(argv[2]) == "--ci-benchmark-dense")) {
			runCITests(sto, std::string(argv[2]) != "--ci", std::string(argv[2]) == "--ci-benchmark-dense");
			return 0;
		}
		if (argc == 3 && std::string(argv[2]) == "--eom-chplus") {
			checkCHPlusEOM();
			std::cout << "CH+ EOM-CCSD(T)(a)* bright and dark states passed\n";
			return 0;
		}
		if (argc == 3 && std::string(argv[2]) == "--diffuse-water") {
			checkDiffuseWater(sto.parent_path());
			std::cout << "Diffuse water RHF, CIS, TDHF and CIS(D) passed\n";
			return 0;
		}
		if (argc >= 3 && (std::string(argv[2]) == "--noci-water" || std::string(argv[2]) == "--delta-cis-water")) {
			const std::string angular = argc >= 4 ? argv[3] : "--cartesian";
			if (argc > 4 || (angular != "--spherical" && angular != "--cartesian"))
				throw std::invalid_argument("Water examples accept --spherical or --cartesian.");
			auto water = diffuseWater(sto.parent_path(), 0, angular == "--spherical");
			if (water.spherical) {
				std::cout.precision(13);
				std::cout << "Spherical d-aug-cc-pVDZ water, " << water.CountNumberOfContractedGaussians() << " AOs\n";
			}
			if (std::string(argv[2]) == "--noci-water") {
				NOCITests::water(water);
				std::cout << "Water spin-projected NOCI, mixed and fixed ground tests passed\n";
			} else {
				checkGuidedDeltaSCFWater(water, false);
				checkGuidedDeltaSCFWater(water, true);
				std::cout << "Water Delta-SCF, spin-adapted dipoles and matched singlet estimates passed in both SCF bases\n";
			}
			return 0;
		}

		Chemistry::Basis basis;
		basis.Load(sto.string());

		Systems::Molecule molecule;
		for (const auto& atom : basis.atoms)
			if (atom.Z == 1) {
				molecule.atoms = { atom,atom };
				break;
			}
		if (molecule.atoms.size() != 2) throw std::runtime_error("Hydrogen basis not found");
		molecule.atoms[1].SetPosition(Vector3D<double>(0., 0., 1.4));
		molecule.alphaElectrons = molecule.betaElectrons = 1;
		molecule.Init();

		checkSpinOrbitalSpace();
		checkBondLengthScan();
		checkSpectrum();
		checkAbsorptionCurves();
		checkSpectrumUnits();
		checkTDHFStability();
		checkPairedDavidson();
		checkEOMDavidson();
		checkBiorthogonalTransitions();
		checkSpinProjectedTransitions();
		checkNOCIKernels(basis);
		checkOccupationTracking();
		checkDeltaSCFRelaxation(basis);
		checkEOMWater(basis);
		checkEOMOpenShell(basis, sto.parent_path());
		checkEOMLithiumSearch(sto.parent_path());
		checkWaterCIS(basis);
		checkClosedShellEquivalence(basis);
		checkAtomicScf(basis);
		OrthonormalSCFTests::run(basis);
		checkGeneralContractions();
		checkTwoCenterDIntegral();
		checkBasisSelection(sto.parent_path());
		checkAugmentedBasis(sto.parent_path() / "aug-cc-pvdz.1.nw",
			{ 9, 9, 25, 25, 25, 25, 25, 25, 25, 25, 29, 29, 29, 29, 29, 29, 29, 29,
			  0, 0, 69, 69, 69, 69, 69, 69, 69, 69, 69, 69, 39, 39, 39, 39, 39, 39 },
			12.28511602, 0.86469676);
		checkAugmentedBasis(sto.parent_path() / "d-aug-cc-pvdz.0.nw",
			{ 13, 13, 0, 0, 35, 35, 35, 35, 35, 35 }, 10.24009439, 0.39162350);
		checkAugmentedBasis(sto.parent_path() / "d-aug-cc-pvdz-extra1.nw",
			{ 17, 17, 0, 0, 45, 45, 45, 45, 45, 45 }, 10.23983162, 0.39020098);
		checkAugmentedBasis(sto.parent_path() / "d-aug-cc-pvdz-extra2.nw",
			{ 21, 21, 0, 0, 55, 55, 55, 55, 55, 55 }, 10.23982548, 0.39031826);
		checkAugmentedBasis(sto.parent_path() / "d-aug-cc-pvtz.0.nw",
			{ 35, 35, 0, 0, 75, 75, 75, 75, 75, 75 }, 10.21046155, 0.41552381);
		checkAugmentedBasis(sto.parent_path() / "aug-cc-pvtz.1.nw",
			{ 25, 25, 55, 55, 55, 55, 55, 55, 55, 55, 59, 59, 59, 59, 59, 59, 59, 59,
			  0, 0, 119, 119, 119, 119, 119, 119, 119, 119, 119, 119, 69, 69, 69, 69, 69, 69 },
			11.23611524, 0.71932856);
		checkDiffuseLayers(sto.parent_path());
		checkAtomicSpectra(sto.parent_path() / "6-311++g_st__st_.0.nw");
		checkDensityReuse(basis);
		checkDensityMetric(molecule);
		checkCoreSymmetry(molecule);
		checkPostHF(molecule);
		checkPostHFScan(molecule);
		checkGroundTriples(basis);

		auto run = [&](auto& hf) {
			hf.Init(&molecule);
			const double energy = hf.Calculate();
			const double mp2 = hf.CalculateMp2Energy();
			if (!hf.converged || std::abs(energy + 1.11671432506) > 1E-7 || !std::isfinite(mp2))
				throw std::runtime_error("H2 HF/MP2 calculation failed");
			std::cout << "HF=" << energy << ", MP2=" << mp2 << '\n';
			};

		HartreeFock::RestrictedHartreeFock rhf;
		rhf.normalIterAfterDIIS = 0;
		run(rhf);

		checkRestrictedSpinOrbitalSpace(rhf);
		checkRestrictedMOIntegrals(rhf);
		checkSpinOrbitalMP2(rhf);
		checkDeltaSCFHydrogen(rhf, molecule);
		{
			// H2 at 1.4 bohr. CCSD spans the full two-electron space.
			HartreeFock::EOMCCSD eom(rhf);
			for (bool star : { false, true }) {
				const auto lines = eom.spectrum({}, star);
				if (!(lines.transitions.size() == 2 &&
					std::abs(lines.transitions[0].energy - .9679842027063) < 1.e-8 &&
					std::abs(lines.transitions[0].getOscillatorStrength() - .868139037965) < 1.e-8 &&
					std::abs(lines.transitions[1].energy - 1.618414024389) < 1.e-8 &&
					lines.transitions[1].getOscillatorStrength() < 1.e-12))
					throw std::runtime_error("H2 EOM full CI singlets");
			}
		}

		Spectral::ElectronicSpectrum spectrum;

		spectrum.reference = Spectral::ElectronicSpectrum::captureReference(rhf);

		const auto& ref = spectrum.reference;

		if (ref.type != Spectral::SpectrumReference::Type::RHF ||
			ref.occupiedAlpha != std::vector<bool>{true, false} ||
			ref.occupiedBeta != ref.occupiedAlpha ||
			ref.geometry.size() != 2 ||
			ref.geometry[1].positionBohr.Z != 1.4 ||
			ref.energyHartree != rhf.GetTotalEnergy())
		{
			throw std::runtime_error("Incorrect H2 spectrum reference");
		}

		const double originalMP2 = rhf.GetMP2Energy();
		int amplitudes = 0;

		const double visitedMP2 = rhf.VisitMp2Amplitudes([&](int, int, int, int, double t) {
			if (!std::isfinite(t))throw std::runtime_error("Non-finite exposed MP2 amplitude"); ++amplitudes; });
		if (!amplitudes || std::abs(visitedMP2 - originalMP2) > 1e-12)
			throw std::runtime_error("Shared MP2 amplitude visitor changed the RHF energy");
		HartreeFock::RestrictedConfigurationIInteractionSingles cis(&rhf);
		static_assert(!std::is_copy_constructible_v<decltype(cis)>);
		static_assert(!std::is_copy_assignable_v<decltype(cis)>);
		if (!cis.Init() || !cis.getSpinOrbitalCISMatrix().allFinite())
			throw std::runtime_error("CIS boundary test failed");
		const Eigen::MatrixXd before = cis.getSpinOrbitalCISMatrix();
		if (!cis.Init() || !before.isApprox(cis.getSpinOrbitalCISMatrix()))
			throw std::runtime_error("CIS reinitialization changed the reference matrix");

		const auto r = cis.getMOPositionMatrices();

		if (!(r.x.norm() < 1e-10 &&
			r.y.norm() < 1e-10 &&
			r.z.isApprox(r.z.transpose(), 1e-10) &&
			std::abs(r.z(0, 0) - 0.7) < 1e-8 &&
			std::abs(r.z(1, 1) - 0.7) < 1e-8 &&
			std::abs(std::abs(r.z(0, 1)) - 0.93101942) < 1e-7))
			throw std::runtime_error("Incorrect H2 MO position matrices");

		const auto ov = cis.getOccupiedVirtualPositionMatrix();

		if (ov.rows() != 1 || ov.cols() != 3 ||
			!(std::abs(ov(0, 0) - r.x(0, 1)) < 1e-12 &&
				std::abs(ov(0, 1) - r.y(0, 1)) < 1e-12 &&
				std::abs(ov(0, 2) - r.z(0, 1)) < 1e-12))
			throw std::runtime_error("Incorrect H2 occupied-virtual positions");

		const auto cisSpectrum = cis.getSingletCISSpectrum();

		if (cisSpectrum.transitions.size() != 1)
			throw std::runtime_error("Expected one H2 CIS singlet");

		const auto& line = cisSpectrum.transitions.front();
		NOCITests::hydrogen(rhf, line);

		if (line.lowerState != 0 || line.upperState != 1 ||
			!(std::abs(line.energy - 0.94742258) < 1e-7 &&
				std::abs(line.getOscillatorStrength() -
					1.09496427) < 1e-7))
			throw std::runtime_error("Incorrect H2 CIS transition");

		const auto& mu = line.transitionDipole;

		if (!(std::abs(mu.X) < 1e-10 &&
			std::abs(mu.Y) < 1e-10 &&
			std::abs(std::abs(mu.Z) - 1.3166602852) < 1e-7 &&
			std::abs(line.getEinsteinA() / 3.1578994307e10 - 1.) < 1e-7))
			throw std::runtime_error("Incorrect H2 CIS dipole or Einstein A");

		// H2/STO-3G has one spatial excitation. In the spin-orbital basis
		// (alpha->alpha, alpha->beta, beta->alpha, beta->beta), only the
		// normalized sum of the two spin-conserving excitations is bright.
		Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> spin(cis.getSpinOrbitalCISMatrix());
		if (spin.info() != Eigen::Success || spin.eigenvalues().size() != 4)
			throw std::runtime_error("H2 spin-orbital CIS failed");

		int bright = 0;
		for (int k = 0; k < 4; ++k)
		{
			const auto v = spin.eigenvectors().col(k);
			const double amplitude = v(0) + v(3);
			const double f = (2. / 3.) * spin.eigenvalues()(k)
				* amplitude * amplitude * ov.squaredNorm();
			if (std::abs(f) < 1e-12)
				continue;

			++bright;
			if (!(std::abs(spin.eigenvalues()(k) - line.energy) < 1e-9 &&
				std::abs(f - line.getOscillatorStrength()) < 1e-9))
				throw std::runtime_error("H2 singlet and spin-orbital CIS disagree");
		}
		if (bright != 1)
			throw std::runtime_error("Expected one bright and three dark H2 spin states");

		checkSpinAdaptedB(cis, 1, 1);
		checkSingletTDHF(cis, cisSpectrum, 0.92992210, 0.88547914);
		checkTDHFPaths(cis, 1, 1);

		// Library allocates; client frees the matrix buffer.
		rhf.C.resize(0, 0);
		rhf.h.resize(0, 0);

		HartreeFock::UnrestrictedHartreeFock uhf;
		run(uhf);

		checkSpinOrbitalMP2(uhf);

		{
			HartreeFock::UnrestrictedConfigurationInteractionSingles ucis(uhf);

			const double s2 = ucis.getGroundStateSpinSquared();

			if (!(std::abs(s2) < 1e-9))
				throw std::runtime_error("Incorrect closed-shell H2 spin");

			const auto [A, B] = ucis.getUTDHFBlocks();

			if (A.rows() != 2 || A.cols() != 2 || !A.isApprox(A.transpose()))
				throw std::runtime_error("Invalid H2 UCIS matrix");

			Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd>
				roots(A, Eigen::EigenvaluesOnly);

			if (roots.info() != Eigen::Success ||
				!(std::abs(roots.eigenvalues()(0) - spin.eigenvalues()(0)) < 1e-8 &&
					std::abs(roots.eigenvalues()(1) - line.energy) < 1e-8))
				throw std::runtime_error("H2 UCIS disagrees with restricted CIS");

			if (!A.isApprox(ucis.getUCISMatrix()) ||
				B.rows() != 2 || B.cols() != 2 ||
				!B.isApprox(B.transpose()) ||
				!B.diagonal().isZero(1e-12) ||
				!(std::abs(B(0, 1) - A(0, 1)) < 1e-10))
				throw std::runtime_error("Incorrect H2 UTDHF blocks");

			using CIS = HartreeFock::RestrictedConfigurationIInteractionSingles;

			const auto modes = CIS::solveSymmetricTDHF(A, B);

			if (modes.energies.size() != 2 ||
				!(std::abs(modes.energies(0) - 0.55611283) < 1e-7 &&
					std::abs(modes.energies(1) - 0.92992210) < 1e-7))
				throw std::runtime_error("Incorrect H2 UTDHF energies");

			const auto uov = ucis.getOccupiedVirtualPositionMatrix();

			if (uov.rows() != 2 || uov.cols() != 3 ||
				!(std::abs(uov.squaredNorm() -
					2. * ov.squaredNorm()) < 1e-9))
				throw std::runtime_error("Incorrect H2 UHF position matrix");

			const Eigen::MatrixXd muU = -uov.transpose() * modes.xPlusY;

			const double fBright = (2. / 3.) * modes.energies(1) * muU.col(1).squaredNorm();

			if (!(muU.col(0).norm() < 1e-9 && std::abs(fBright - 0.88547914) < 1e-7))
				throw std::runtime_error("Incorrect H2 UTDHF transition strengths");

			Eigen::VectorXd spinSquared;
			const auto uSpec = ucis.getUCISSpectrum(&spinSquared);

			if (uSpec.reference.type != Spectral::SpectrumReference::Type::UHF || uSpec.transitions.size() != 2)
				throw std::runtime_error("Incorrect H2 UCIS spectrum");

			const auto& dark = uSpec.transitions[0];
			const auto& brightLine = uSpec.transitions[1];

			if (dark.lowerState != 0 || dark.upperState != 1 || brightLine.lowerState != 0 || brightLine.upperState != 2 ||
				!(std::abs(dark.energy - roots.eigenvalues()(0)) < 1e-8 &&
					dark.getOscillatorStrength() < 1e-12 &&
					std::abs(brightLine.energy - line.energy) < 1e-8 &&
					std::abs(brightLine.getOscillatorStrength() - line.getOscillatorStrength()) < 1e-8))
				throw std::runtime_error("Incorrect H2 UCIS transitions");

			if (spinSquared.size() != 2 ||
				!(std::abs(spinSquared(dark.upperState - 1) - 2.) < 1e-9 &&
					std::abs(spinSquared(brightLine.upperState - 1)) < 1e-9))
				throw std::runtime_error("Incorrect H2 UCIS spin");

			checkGuidedDeltaSCFHydrogen(uhf, uSpec);
			NOCITests::unrestrictedHydrogen(uhf, brightLine);
			const auto td = ucis.getUTDHFSpectrum();

			if (td.reference.type != Spectral::SpectrumReference::Type::UHF || td.transitions.size() != 2 ||
				!(std::abs(td.transitions[0].energy - modes.energies(0)) < 1e-9 &&
					std::abs(td.transitions[1].energy - modes.energies(1)) < 1e-9 &&
					td.transitions[0].getOscillatorStrength() < 1e-12 &&
					std::abs(td.transitions[1].getOscillatorStrength() - fBright) < 1e-9))
				throw std::runtime_error("Incorrect H2 UTDHF spectrum");
		}

		if (std::abs(uhf.GetMP2Energy() - originalMP2) > 1e-9)
			throw std::runtime_error("UMP2 does not recover the RHF MP2 limit");

		uhf.Cplus.resize(0, 0);
		uhf.Cminus.resize(0, 0);
		// Independent ordered spin-orbital MP2 sum, using direct AO contraction
		// rather than the cached transform and unique-pair production loops.
		auto checkOpenShell = [&](int z, int na, int nb) {
			Systems::Molecule open;
			for (const auto& atom : basis.atoms) if (atom.Z == z) { open.atoms = { atom }; break; }
			if (open.atoms.empty()) throw std::runtime_error("Open-shell basis missing");
			if (z == 1) {
				const auto hydrogen = open.atoms.front(); open.atoms.assign(5, hydrogen);
				for (int k = 0; k < 5; ++k) open.atoms[k].SetPosition(Vector3D<double>(.12 * k * k, .17 * (k % 2), 1.6 * k));
			}
			open.alphaElectrons = na; open.betaElectrons = nb; open.Init();
			HartreeFock::UnrestrictedHartreeFock u; u.UseDIIS = true; u.Init(&open); u.Calculate();
			if (!u.converged) throw std::runtime_error("Open-shell HF failed");
			if (z == 3) checkEOMLithium(u);
			const int n = u.numberOfOrbitals;
			std::vector<int> occ, vir;
			auto eps = [&](int p) {return p % 2 ? u.eigenvalsplus(p / 2) : u.eigenvalsminus(p / 2); };
			for (int p = 0; p < 2 * n; ++p) ((p / 2 < (p % 2 ? na : nb)) ? occ : vir).push_back(p);

			{
				const HartreeFock::SpinOrbitalSpace space(u);

				if (!space.hasEnergies())
					throw std::runtime_error("Missing UHF orbital energies");

				if (space.numberOfOccupied() != static_cast<int>(occ.size()) ||
					space.numberOfVirtual() != static_cast<int>(vir.size()))
					throw std::runtime_error("Incorrect UHF orbital dimensions");

				for (int i = 0; i < space.numberOfOccupied(); ++i)
				{
					if (space.occupied(i).interleavedIndex() != occ[i])
						throw std::runtime_error("Incorrect UHF occupied orbital");

					if (space.occupiedEnergy(i) != eps(occ[i]))
						throw std::runtime_error("Incorrect UHF occupied energy");
				}

				for (int a = 0; a < space.numberOfVirtual(); ++a)
				{
					if (space.virtualOrbital(a).interleavedIndex() != vir[a])
						throw std::runtime_error("Incorrect UHF virtual orbital");

					if (space.virtualEnergy(a) != eps(vir[a]))
						throw std::runtime_error("Incorrect UHF virtual energy");
				}
			}

			auto coulomb = [&](int p, int a, int q, int b) {
				if (p % 2 != a % 2 || q % 2 != b % 2) return 0.;
				const auto& c = p % 2 ? u.Cplus : u.Cminus;
				const auto& d = q % 2 ? u.Cplus : u.Cminus;
				double g = 0.;
				for (int mu = 0; mu < n; ++mu) for (int nu = 0; nu < n; ++nu)
					for (int la = 0; la < n; ++la) for (int si = 0; si < n; ++si)
						g += c(mu, p / 2) * c(nu, a / 2) * d(la, q / 2) * d(si, b / 2)
						* u.integralsRepository.getElectronElectron(mu, nu, la, si);
				return g;
				};

			{
				using UCIS = HartreeFock::UnrestrictedConfigurationInteractionSingles;
				using Spin = UCIS::Spin;

				UCIS::MOIntegrals eri(u);

				auto so = [](int p, Spin spin)
					{
						return 2 * p + (spin == Spin::Alpha ? 1 : 0);
					};

				for (Spin left : { Spin::Alpha, Spin::Beta })
				{
					for (Spin right : { Spin::Alpha, Spin::Beta })
					{
						auto checkIntegral = [&](int p, int q, int r, int s)
							{
								const double expected = coulomb(so(p, left), so(q, left), so(r, right), so(s, right));

								const double actual = eri.get(left, p, q, right, r, s);

								if (!(std::abs(actual - expected) < 1e-10))
									throw std::runtime_error("Incorrect unrestricted MO integral");
							};

						checkIntegral(0, 0, 1, 1);
						checkIntegral(0, 1, 2, 3);

						// Repeat to exercise the cached result.
						checkIntegral(0, 0, 1, 1);
					}
				}

				const UCIS ucis(u);

				const auto ex = ucis.getExcitations();
				const auto [A, B] = ucis.getUTDHFBlocks();

				const int m = na * (n - na) + nb * (n - nb);

				if (ex.size() != static_cast<std::size_t>(m) || A.rows() != m || A.cols() != m)
					throw std::runtime_error("Incorrect UCIS dimension");

				{
					const HartreeFock::SpinOrbitalSpace space(u);
					const HartreeFock::CISAmplitudeMap map(space, ucis);

					Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(A);

					if (es.info() != Eigen::Success)
						throw std::runtime_error("UCIS eigensolver failed");

					const auto& X = es.eigenvectors();

					for (int k = 0; k < m; ++k)
					{
						const auto b = map.expand(X.col(k));

						Eigen::MatrixXd expected =
							Eigen::MatrixXd::Zero(occ.size(), vir.size());

						int row = 0;

						// Alpha excitations first, then beta.
						for (int parity : { 1, 0 })
							for (int i = 0; i < expected.rows(); ++i)
								for (int a = 0; a < expected.cols(); ++a)
									if (occ[i] % 2 == parity &&
										vir[a] % 2 == parity)
										expected(i, a) = X(row++, k);

						if (row != m || !b.isApprox(expected, 1e-10))
							throw std::runtime_error("Incorrect UCIS expansion");
					}

					if (z == 3)
					{
						const double before = u.GetMP2Energy();

						const auto& reference = u;

						HartreeFock::SpinOrbitalMP2 mp2(reference, eri);

						if (u.GetMP2Energy() != before)
							throw std::runtime_error("UCIS(D) changed the stored UMP2 energy");

						const HartreeFock::CISDCorrection correction(mp2);

						constexpr double tol = 1e-9; // Hartree

						for (int k = 0; k < 3; ++k)
						{
							const auto b = map.expand(X.col(k));

							const auto result =
								correction.compute(es.eigenvalues()(k), b);

							if (!(std::abs(result.direct
								+ 0.000218309487751) < tol &&
								std::abs(result.indirect
									- 0.000217034903125) < tol &&
								std::abs(result.correctedEnergy()
									- 0.085277717326421) < tol))
								throw std::runtime_error(
									"Incorrect Li UCIS(D) correction");
						}
					}
				}

				if (B.rows() != m || B.cols() != m ||
					!B.isApprox(B.transpose()) ||
					!B.diagonal().isZero(1e-12))
					throw std::runtime_error("Invalid UTDHF B matrix");

				const auto uov = ucis.getOccupiedVirtualPositionMatrix();
				const auto& pos = u.GetMomentMatrix();

				if (uov.rows() != m || uov.cols() != 3)
					throw std::runtime_error("Invalid UHF position dimensions");

				for (int row = 0; row < m; ++row)
				{
					const auto [spin, i, a] = ex[row];

					const auto& C = spin == Spin::Alpha ? u.Cplus : u.Cminus;

					Eigen::RowVector3d expected;

					expected <<
						C.col(i).dot(pos.matrix * C.col(a)),
						C.col(i).dot(pos.matrixY * C.col(a)),
						C.col(i).dot(pos.matrixZ * C.col(a));

					if (!((uov.row(row) - expected).norm() < 1e-10))
						throw std::runtime_error("Incorrect UHF position row");
				}

				Eigen::VectorXd spinSquared;
				const auto uSpec = ucis.getUCISSpectrum(&spinSquared);

				if (spinSquared.size() != m || !spinSquared.allFinite() ||
					spinSquared.minCoeff() < 0.75 - 1e-9)
					throw std::runtime_error("Incorrect open-shell UCIS spin");

				const int skipped = z == 5 ? 2 : 0;

				if (uSpec.transitions.size() != static_cast<std::size_t>(m - skipped))
					throw std::runtime_error("Incorrect open-shell UCIS line count");

				if (z == 1) {
					checkGuidedDeltaSCFChain(u, uSpec);
					NOCITests::chain(u);
				}
				// Exclude boron's two zero modes from the selectable roots.
				if (skipped) {
					checkInvalidDeltaSCFRoot(u, m - skipped + 1);
					NOCITests::degenerate(u);
				}

				double sumD = 0.;
				unsigned int state = skipped + 1;

				for (const auto& tr : uSpec.transitions)
				{
					if (tr.lowerState != 0 || tr.upperState != state || !(tr.energy > 0.))
						throw std::runtime_error("Incorrect UCIS root numbering");

					++state;

					sumD += tr.getDipoleStrength();
				}

				if (!skipped && !(std::abs(sumD - uov.squaredNorm()) < 1e-9))
					throw std::runtime_error("Incorrect UCIS dipole strength sum");

				auto checkD = [&](Spectral::ExcitationLimits limits, std::size_t count)
					{
						const double before = u.GetMP2Energy();

						Eigen::VectorXd s2;

						auto d = ucis.getUCISDSpectrum(&s2, limits);

						if (count > uSpec.transitions.size() || d.transitions.size() != count || d.reference.type != uSpec.reference.type || d.reference.energyHartree != uSpec.reference.energyHartree || u.GetMP2Energy() != before || s2.size() != m || !s2.isApprox(spinSquared, 1e-10))
							throw std::runtime_error("Incorrect UCIS(D) spectrum or spin");

						const unsigned int first = skipped + 1;

						std::vector<bool> seen(count, false);

						double previous = 0.;

						for (const auto& tr : d.transitions)
						{
							if (tr.lowerState != 0 || tr.upperState < first || tr.upperState >= first + count)
								throw std::runtime_error("Unexpected UCIS(D) parent");

							const auto p = tr.upperState - first;

							if (seen[p] || !std::isfinite(tr.energy) || tr.energy <= 0. || tr.energy < previous)
								throw std::runtime_error("Duplicate or unordered UCIS(D) state");

							seen[p] = true;
							previous = tr.energy;

							const auto& mu = uSpec.transitions[p].transitionDipole;

							if (!((tr.transitionDipole - mu).Length() < 1e-10 || (tr.transitionDipole + mu).Length() < 1e-10))
								throw std::runtime_error("Changed UCIS(D) transition dipole");
						}

						return d;
					};

				using Algorithm = Spectral::CISAlgorithm;
				if (z == 3)
				{
					double f = 0.;

					for (int k = 0; k < 3; ++k)
					{
						const auto& tr = uSpec.transitions[k];

						if (!(std::abs(tr.energy - 0.0852789919) < 1e-7))
							throw std::runtime_error("Incorrect Li UCIS energy");

						f += tr.getOscillatorStrength();
					}

					if (!(std::abs(f - 0.56075261) < 1e-7))
						throw std::runtime_error("Incorrect Li UCIS strength");

					for (int k = 0; k < 3; ++k)
					{
						if (!(std::abs(spinSquared(k) - 0.750003097872) < 1e-7))
							throw std::runtime_error("Incorrect Li UCIS excited-state spin");
					}

					const auto d = checkD({ 3, 0. }, 3);

					for (const auto& tr : d.transitions)
					{
						if (!(std::abs(tr.energy - 0.085277717326421) < 1e-9))
							throw std::runtime_error("Incorrect Li UCIS(D) energy");
					}

					const double cutoff = 0.5 * (uSpec.transitions.front().getEnergyEV() + d.transitions.front().getEnergyEV());

					checkD({ 0, cutoff }, 0);

					expectCISDError<std::invalid_argument>(
						[&]
						{
							ucis.getUCISDSpectrum(nullptr, { -1, 0. });
						});

					for (double bad : { -1., std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity() })
					{
						expectCISDError<std::invalid_argument>(
							[&]
							{
								ucis.getUCISDSpectrum(nullptr, { 1, bad });
							});
					}
				}

				if (z == 1)
				{
					// The H5 chain has a crossing between UCIS parents 10 and 11.
					const auto full = checkD({}, 12);

					if (full.transitions[9].upperState != 11 || full.transitions[10].upperState != 10 || !(full.transitions[9].energy < full.transitions[10].energy))
						throw std::runtime_error("Incorrect H5 UCIS(D) state order");

					const auto ten = checkD({ 10, 0. }, 10);

					if (ten.transitions.back().upperState != 10 || !(std::abs(ten.transitions.back().energy - full.transitions[10].energy) < 1e-10))
						throw std::runtime_error("Incorrect H5 UCIS(D) state limit");

					const double cutoff = 0.5 * (uSpec.transitions[9].getEnergyEV() + uSpec.transitions[10].getEnergyEV());

					checkSpectrumPrefix(ten, checkD({ 0, cutoff }, 10), 10);
					checkDavidsonLines(uSpec, ucis.getUCISSpectrum(nullptr, { 2, 0., Algorithm::Davidson }), 2);
					checkDavidsonLines(ten, HartreeFock::PostHFSpectrum(u, HartreeFock::PostHFMethod::CISD,
						{ 0, cutoff, Algorithm::Davidson }), 10);
				}

				const auto td = ucis.getUTDHFSpectrum();

				if (td.transitions.size() != static_cast<std::size_t>(m - skipped))
					throw std::runtime_error("Incorrect UTDHF line count");

				if (z == 1) {
					checkDavidsonLines(td, HartreeFock::PostHFSpectrum(u, HartreeFock::PostHFMethod::TDHF,
						{ 2, 0., Algorithm::Davidson }), 2);
					const double cutoff = .5*(td.transitions[8].getEnergyEV()+td.transitions[9].getEnergyEV());
					checkDavidsonLines(td, ucis.getUTDHFSpectrum({ 0, cutoff, Algorithm::Davidson }), 9);
				}

				if (skipped)
				{
					// Boron has two zero modes. The first retained state still has ID 3.
					Eigen::VectorXd limitedSpin;
					const auto spins = ucis.getUCISSpectrum(&limitedSpin, { 1, 0., Algorithm::Davidson });
					checkSpectrumPrefix(uSpec, spins, 1);
					if (spins.cisAlgorithm != Algorithm::Dense || limitedSpin.size() != m || !limitedSpin.isApprox(spinSquared, 1e-10))
						throw std::runtime_error("UCIS limits changed spin indexing");

					const auto first = checkD({ 1, 0. }, 1);

					if (first.transitions.front().upperState != 3 || !(std::abs(first.transitions.front().energy - 0.14967185131) < 1e-8))
						throw std::runtime_error("Incorrect boron UCIS(D) parent");

					// Check the first positive parent after both zero modes.
					// Individual dipole directions can rotate within a multiplet.
					auto checkParent = [](const Spectral::ElectronicSpectrum& lines, double expected) {
						if (lines.cisAlgorithm != Algorithm::Davidson || lines.transitions.size() != 1 ||
							lines.transitions.front().upperState != 3 ||
							!(std::abs(lines.transitions.front().energy - expected) < 1.e-9))
							throw std::runtime_error("Davidson counted a zero mode as an excitation");
					};
					const Spectral::ExcitationLimits one{ 1, 0., Algorithm::Davidson };
					checkParent(ucis.getUCISSpectrum(nullptr, one), uSpec.transitions.front().energy);
					checkParent(ucis.getUCISDSpectrum(nullptr, one), first.transitions.front().energy);
					checkParent(ucis.getUTDHFSpectrum(one), td.transitions.front().energy);

					checkSpectrumPrefix(td, ucis.getUTDHFSpectrum({ 1, 0. }), 1);
					checkSpectrumPrefix(uSpec, ucis.getUCISSpectrum(nullptr, { 0, 0.5 * uSpec.transitions.front().getEnergyEV() }), 0);
					checkSpectrumPrefix(td, ucis.getUTDHFSpectrum({ 0, 0.5 * td.transitions.front().getEnergyEV() }), 0);
				}

				double sumF = 0.;
				unsigned int root = skipped + 1;

				std::vector<TDHFReferenceLine> lines;

				for (const auto& t : td.transitions)
				{
					if (t.lowerState != 0 || t.upperState != root || !(t.energy > 0.))
						throw std::runtime_error("Incorrect UTDHF root numbering");

					++root;

					sumF += t.getOscillatorStrength();

					lines.push_back({ t.energy, t.getOscillatorStrength() });
				}

				const double expectedF = (2. / 3.) * (uov.transpose() * (A - B) * uov).trace();

				if (!(std::abs(sumF - expectedF) < 1e-9))
					throw std::runtime_error("UTDHF oscillator strength sum failed");

				if (skipped == 0)
				{
					Eigen::MatrixXd full(2 * m, 2 * m);

					full << A, B, -B, -A;

					checkSpinOrbitalTDHF(TDHFPath::Full, full, A + B, A - B, uov, lines);
				}
				else if (!(std::abs(lines.front().energy - 0.08473607269) < 1e-7))
					throw std::runtime_error("Incorrect first positive boron UTDHF energy");

				for (int row = 0; row < m; ++row)
				{
					for (int col = 0; col < m; ++col)
					{
						const auto& x = ex[row];
						const auto& y = ex[col];

						const int i = so(x.i, x.spin);
						const int a = so(x.a, x.spin);

						const int j = so(y.i, y.spin);
						const int b = so(y.a, y.spin);

						double expected = coulomb(a, i, j, b) - coulomb(a, b, j, i);

						if (i == j && a == b)
							expected += eps(a) - eps(i);

						if (!(std::abs(A(row, col) - expected) < 1e-10))
							throw std::runtime_error("UCIS differs from direct AO contraction");

						const double expectedB = coulomb(a, i, b, j) - coulomb(a, j, b, i);

						if (!(std::abs(B(row, col) - expectedB) < 1e-10))
							throw std::runtime_error("UTDHF B differs from direct AO contraction");
					}
				}
			}

			checkSpinOrbitalMP2(u);

			HartreeFock::MOIntegrals spinERI(u);

			double reference = 0.;

			for (int i : occ)
				for (int j : occ)
					for (int a : vir)
						for (int b : vir)
						{
							const double g = coulomb(i, a, j, b) - coulomb(i, b, j, a);

							const double calculated =
								spinERI.antisymmetrized(spinOrbitalFromIndex(i), spinOrbitalFromIndex(j), spinOrbitalFromIndex(a), spinOrbitalFromIndex(b));

							if (!(std::abs(calculated - g) < 1e-10))
								throw std::runtime_error("Incorrect antisymmetrized UHF integral");

							reference += .25 * g * g / (eps(i) + eps(j) - eps(a) - eps(b));
						}

			const double actual = u.CalculateMp2Energy();
			if (std::abs(actual - reference) > 1e-10) throw std::runtime_error("UMP2 differs from direct AO spin-orbital reference");
			double emitted[3] = {};
			u.VisitMp2Amplitudes([&](bool up, bool tau, int i, int j, int a, int b, double t) {
				const double den = (up ? u.eigenvalsplus : u.eigenvalsminus)(i)
					+ (tau ? u.eigenvalsplus : u.eigenvalsminus)(j)
					- (up ? u.eigenvalsplus : u.eigenvalsminus)(a)
					- (tau ? u.eigenvalsplus : u.eigenvalsminus)(b);
				emitted[up == tau ? (up ? 0 : 1) : 2] += t * t * den;
				});
			if (std::abs(emitted[0] + emitted[1] + emitted[2] - reference) > 1e-10)
				throw std::runtime_error("UMP2 amplitude/energy inconsistency");
			if (z == 1 && !(emitted[0] < -1e-8 && emitted[1] < -1e-8 && emitted[2] < -1e-8))
				throw std::runtime_error("H5 fixture must exercise all UMP2 spin channels");
			std::swap(u.Cplus, u.Cminus); std::swap(u.eigenvalsplus, u.eigenvalsminus);
			std::swap(u.occupiedPlus, u.occupiedMinus);
			if (std::abs(u.CalculateMp2Energy() - reference) > 1e-10)
				throw std::runtime_error("UMP2 spin-swap invariance failed");
			int calls = 0;
			u.VisitMp2Amplitudes([&](bool, bool, int, int, int, int, double) { ++calls; u.terminate = true; });
			if (calls != 1 || u.GetMP2Energy() != 0.)
				throw std::runtime_error("UMP2 failed to stop after cancellation");
			std::cout << "UMP2 Z=" << z << " direct=" << reference << " aa=" << emitted[0]
				<< " bb=" << emitted[1] << " ab=" << emitted[2] << '\n';
			};
		checkOpenShell(3, 2, 1); checkOpenShell(5, 3, 2); checkOpenShell(1, 3, 2);
		molecule.alphaElectrons = 1; molecule.betaElectrons = 0; molecule.Init();
		HartreeFock::UnrestrictedHartreeFock one;
		one.Init(&molecule);
		one.Calculate();
		int emitted = 0;
		if (!one.converged || one.VisitMp2Amplitudes([&](bool, bool, int, int, int, int, double) {++emitted; }) != 0. || emitted)
			throw std::runtime_error("One-electron UMP2 must vanish");

		checkSpinOrbitalMP2(one);

		const auto ion = Spectral::ElectronicSpectrum::captureReference(one);

		if (ion.type != Spectral::SpectrumReference::Type::UHF ||
			ion.occupiedAlpha != std::vector<bool>{true, false} ||
			ion.occupiedBeta != std::vector<bool>{false, false})
			throw std::runtime_error("Incorrect H2+ spectrum reference");

		{
			using namespace HartreeFock;

			const SpinOrbitalSpace space(one);

			if (space.numberOfOccupied() != 1 || space.numberOfVirtual() != 3)
				throw std::runtime_error("Incorrect H2+ orbital dimensions");

			if (space.occupied(0) != SpinOrbital{ Spin::Alpha, 0 })
				throw std::runtime_error("Incorrect H2+ occupied orbital");

			if (space.virtualOrbital(0) != SpinOrbital{ Spin::Beta, 0 })
				throw std::runtime_error("Incorrect H2+ virtual orbital");

			if (space.occupiedEnergy(0) != one.eigenvalsplus(0) || space.virtualEnergy(0) != one.eigenvalsminus(0))
				throw std::runtime_error("Incorrect H2+ orbital energies");
		}

		{
			using UCIS = HartreeFock::UnrestrictedConfigurationInteractionSingles;

			UCIS ucis(one);

			const double s2 = ucis.getGroundStateSpinSquared();

			if (!(std::abs(s2 - 0.75) < 1e-10))
				throw std::runtime_error("Incorrect H2+ spin");

			const auto [A, B] = ucis.getUTDHFBlocks();

			Eigen::GeneralizedSelfAdjointEigenSolver<Eigen::MatrixXd> core(one.h, one.GetOverlapMatrix().matrix, Eigen::EigenvaluesOnly);

			if (core.info() != Eigen::Success || A.rows() != 1 || A.cols() != 1 ||
				!(std::abs(A(0, 0) - (core.eigenvalues()(1) - core.eigenvalues()(0))) < 1e-8))
				throw std::runtime_error("H2+ UCIS one-electron limit failed");

			if (B.rows() != 1 || B.cols() != 1 || !B.isZero(1e-12))
				throw std::runtime_error("H2+ UTDHF B must vanish");

			using CIS = HartreeFock::RestrictedConfigurationIInteractionSingles;

			const auto modes = CIS::solveSymmetricTDHF(A, B);

			if (modes.energies.size() != 1 ||
				!(std::abs(modes.energies(0) - A(0, 0)) < 1e-10 && (modes.xPlusY - modes.xMinusY).norm() < 1e-10))
				throw std::runtime_error("Incorrect H2+ UTDHF limit");

			const auto uov = ucis.getOccupiedVirtualPositionMatrix();

			if (uov.rows() != 1 || uov.cols() != 3 ||
				!(std::abs(uov(0, 2) - one.Cplus.col(0).dot(one.GetMomentMatrix().matrixZ * one.Cplus.col(1))) < 1e-10))
				throw std::runtime_error("Incorrect H2+ positions");

			Eigen::VectorXd spinSquared;
			const auto uSpec = ucis.getUCISSpectrum(&spinSquared);

			if (uSpec.transitions.size() != 1)
				throw std::runtime_error("Expected one H2+ UCIS transition");

			checkSpectrumPrefix(uSpec, ucis.getUCISDSpectrum(), 1);

			const auto& tr = uSpec.transitions.front();
			checkDeltaSCFIon(one, molecule, tr);
			NOCITests::ion(one, tr);
			for (bool star : { false, true }) {
				const auto lines = HartreeFock::EOMCCSD(one).spectrum({}, star);
				if (!(lines.transitions.size() == 1 &&
					std::abs(lines.transitions[0].energy - tr.energy) < 1.e-10 &&
					std::abs(lines.transitions[0].getOscillatorStrength() - tr.getOscillatorStrength()) < 1.e-10))
					throw std::runtime_error("H2+ one-electron EOM limit");
			}

			if (!(std::abs(tr.energy - A(0, 0)) < 1e-10 && std::abs(tr.getDipoleStrength() - uov.squaredNorm()) < 1e-10))
				throw std::runtime_error("Incorrect H2+ UCIS line");

			if (spinSquared.size() != 1 || !(std::abs(spinSquared(0) - 0.75) < 1e-10))
				throw std::runtime_error("Incorrect H2+ UCIS spin");

			const auto td = ucis.getUTDHFSpectrum();

			if (td.transitions.size() != 1 ||
				!(std::abs(td.transitions[0].energy - tr.energy) < 1e-10 &&
					std::abs(td.transitions[0].getOscillatorStrength() - tr.getOscillatorStrength()) < 1e-10))
				throw std::runtime_error("H2+ UTDHF must recover UCIS");

			const auto excitations = ucis.getExcitations();

			if (excitations.size() != 1)
				throw std::runtime_error("Incorrect H2+ excitation count");

			const auto& ex = excitations.front();

			if (ex.spin != UCIS::Spin::Alpha || ex.i != 0 || ex.a != 1)
				throw std::runtime_error("Incorrect H2+ excitation");

			{
				HartreeFock::SpinOrbitalMP2 mp2(one);

				const HartreeFock::CISAmplitudeMap map(mp2.space(), ucis);

				const auto b = map.expand(Eigen::VectorXd::Ones(1));

				if (b.rows() != 1 || b.cols() != 3 || b(0, 0) != 0. || b(0, 1) != 0. || b(0, 2) != 1.)
					throw std::runtime_error("Incorrect H2+ CIS expansion");

				const HartreeFock::CISDCorrection correction(mp2);

				const auto result = correction.compute(A(0, 0), b);

				if (result.direct != 0. || result.indirect != 0. || result.correctedEnergy() != A(0, 0))
					throw std::runtime_error("H2+ CIS(D) correction must vanish");
			}
		}

		molecule.alphaElectrons = molecule.betaElectrons = 1;
		molecule.Init();

		HartreeFock::RestrictedCCSD cc;
		run(cc);
		cc.InitCC();

		const double ccMP2 = cc.MP2EnergyFromt4();
		if (!std::isfinite(ccMP2) || std::abs(ccMP2 - cc.CalculateMp2Energy()) > 1E-8)
			throw std::runtime_error("CCSD initial-amplitude boundary test failed");
		const double generalized = HartreeFock::SpinOrbitalCCSD(cc).solve();
		for (int iter = 0; iter < 50; ++iter) {
			cc.StepCC(iter);
			if (std::abs(cc.GetCCEnergy() - generalized) < 1.e-9) break;
		}
		if (!(std::abs(generalized + .0205616185545) < 1.e-9 &&
			std::abs(cc.GetCCEnergy() - generalized) < 1.e-9))
			throw std::runtime_error("Restricted and spin-orbital H2 CCSD disagree");

		// Verify GaussianOrbital::getGradient and getLaplacian (including axial/nodal points where R components are 0)
		{
			const Vector3D<double> center(0.3, -0.5, 0.7);
			const std::vector<Vector3D<double>> testPts = {
				center,                                    // exact origin (R = 0)
				center + Vector3D<double>(0.8, 0.0, 0.0),  // Lebedev axial point (R.Y = R.Z = 0)
				center + Vector3D<double>(0.0, -0.6, 0.0), // Lebedev axial point (R.X = R.Z = 0)
				center + Vector3D<double>(0.0, 0.0, 1.1),  // Lebedev axial point (R.X = R.Y = 0)
				center + Vector3D<double>(0.4, -0.3, 0.0), // nodal plane (R.Z = 0)
				center + Vector3D<double>(0.4, -0.3, 0.5)  // general 3D point
			};
			const double h = 1e-5;
			for (unsigned int L = 0; L <= 3; ++L) {
				for (unsigned int l = 0; l <= L; ++l) {
					for (unsigned int m = 0; m <= L - l; ++m) {
						const unsigned int n = L - l - m;
						Orbitals::GaussianOrbital g;
						g.center = center;
						g.alpha = 1.35;
						g.coefficient = 0.75;
						g.angularMomentum = Orbitals::QuantumNumbers::QuantumNumbers(l, m, n);
						g.Normalize();

						for (const auto& pt : testPts) {
							const Vector3D<double> grad = g.getGradient(pt);
							const double lap = g.getLaplacian(pt);
							if (!std::isfinite(grad.X) || !std::isfinite(grad.Y) || !std::isfinite(grad.Z) || !std::isfinite(lap))
								throw std::runtime_error("Non-finite GaussianOrbital gradient or Laplacian");

							const double gx = (g(pt + Vector3D<double>(h, 0, 0)) - g(pt - Vector3D<double>(h, 0, 0))) / (2. * h);
							const double gy = (g(pt + Vector3D<double>(0, h, 0)) - g(pt - Vector3D<double>(0, h, 0))) / (2. * h);
							const double gz = (g(pt + Vector3D<double>(0, 0, h)) - g(pt - Vector3D<double>(0, 0, h))) / (2. * h);
							const double g0 = g(pt);
							const double lapFD = (
								g(pt + Vector3D<double>(h, 0, 0)) + g(pt - Vector3D<double>(h, 0, 0)) +
								g(pt + Vector3D<double>(0, h, 0)) + g(pt - Vector3D<double>(0, h, 0)) +
								g(pt + Vector3D<double>(0, 0, h)) + g(pt - Vector3D<double>(0, 0, h)) - 6. * g0) / (h * h);

							const double gradErr = std::max({ std::abs(grad.X - gx), std::abs(grad.Y - gy), std::abs(grad.Z - gz) });
							const double lapErr = std::abs(lap - lapFD);
							if (!std::isfinite(gx) || !std::isfinite(gy) || !std::isfinite(gz) ||
								!std::isfinite(lapFD) || gradErr > 1e-7 || lapErr > 1e-5)
								throw std::runtime_error("GaussianOrbital gradient/Laplacian FD mismatch");
						}
					}
				}
			}
		}

		// Verify Hund's-rule atomic ground-state (alpha, beta) electron counts in ChemUtils
		{
			for (unsigned int Z = 1; Z <= 57; ++Z) {
				const unsigned int unpaired = Chemistry::ChemUtils::GetUnpairedElectronsForZ(Z);
				const auto [a, b] = Chemistry::ChemUtils::GetGroundStateElectronsForZ(Z);
				if (a + b != Z || a < b || a - b != unpaired)
					throw std::runtime_error("ChemUtils ground-state electron parity/count mismatch");
			}
			auto expectAB = [](unsigned int Z, unsigned int expA, unsigned int expB) {
				const auto [a, b] = Chemistry::ChemUtils::GetGroundStateElectronsForZ(Z);
				if (a != expA || b != expB)
					throw std::runtime_error("ChemUtils Hund's-rule occupation mismatch for Z=" + std::to_string(Z));
				};
			expectAB(1, 1, 0);   // H
			expectAB(2, 1, 1);   // He
			expectAB(6, 4, 2);   // C (^3P)
			expectAB(7, 5, 2);   // N (^4S)
			expectAB(8, 5, 3);   // O (^3P)
			expectAB(10, 5, 5);  // Ne
			expectAB(24, 15, 9); // Cr (3d5 4s1, ^7S)
			expectAB(29, 15, 14);// Cu (3d10 4s1, ^2S)
			expectAB(46, 23, 23);// Pd (4d10, ^1S)
			for (unsigned int invalid : {0u, 58u, 64u}) {
				try {
					Chemistry::ChemUtils::GetGroundStateElectronsForZ(invalid);
					throw std::runtime_error("Unsupported atomic spin guessed from parity");
				}
				catch (const std::out_of_range&) {}
			}
		}

		std::cout << "Allocation, RHF/UHF, MP2, CIS/UCIS, CIS(D)/UCIS(D), CCSD, CCSD(T), post-HF scans, EOM-CCSD, EOM-CCSD(T)(a)*, TDHF/UTDHF, Delta-SCF, spin-projected NOCI, MOM/IMOM, ChemUtils, Spectral, and GaussianOrbital derivative tests passed\n";
		return 0;
	}
	catch (const std::exception& e) {
		std::cerr << e.what() << '\n'; return 1;
	}
}
