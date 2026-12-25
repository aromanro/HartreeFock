// Regression for Eigen allocations crossing the numerical-library boundary.
#include "Basis.h"
#include "ChemUtils.h"
#include "Constants.h"
#include "RestrictedHartreeFock.h"
#include "UnrestrictedHartreeFock.h"
#include "RestrictedCCSD.h"
#include "RestrictedConfigurationIInteractionSingles.h"
#include "ElectronicSpectrum.h"
#include <cmath>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <type_traits>
#include <Eigen/Eigenvalues>
#include <string>
#include <algorithm>
#include <vector>


namespace {
	// The molecular energy tolerances are too loose to detect a stale conversion.
	static_assert(Hartree == 27.211386245981 && Bohr == 0.529177210544, "CODATA 2022 energy and length");
	static_assert(DebyePerAtomicUnit > 2.54174647146 && DebyePerAtomicUnit < 2.54174647148, "Dipole conversion");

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

		// Same basis size, but one electron less.
		place(hydrogen, 0.7);
		hydrogen.betaElectrons = 0;
		u.Init(&hydrogen);
		if (u.startFromDensity)
			throw std::runtime_error("A density with another electron count was reused");
		if (!(std::abs(u.Calculate() + 0.521885562) < 1e-7) || !u.converged)
			throw std::runtime_error("Incorrect H2+ energy after a scan");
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


	void checkTDHFPaths(HartreeFock::RestrictedConfigurationIInteractionSingles& cis,
		int nOcc, int nVirt)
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
				if (X.rows() != 10 || X.cols() != 10 ||
					!((X.transpose() * X - Eigen::MatrixXd::Identity(10, 10)).norm() < 1e-10))
					throw std::runtime_error("Water CIS eigenvector normalization");

				const auto s = cis.getSingletCISSpectrum();
				if (s.transitions.size() != 10)
					throw std::runtime_error("Expected ten water singlets");

				checkSingletTDHF(cis, s, 0.35477825, 0.00211400);
				checkTDHFPaths(cis, 5, 2);

				// Complete singlet space: sum of squared dipoles = 2 * ||ov||_F^2.
				double sumD = 0.;
				for (const auto& t : s.transitions)
					sumD += t.getDipoleStrength();

				if (!(std::abs(sumD - 2. * ov.squaredNorm()) < 1e-9))
					throw std::runtime_error("Water CIS dipole strength sum");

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

int main(int argc, char** argv)
{
	try {
		std::cout << std::unitbuf << "Eigen alignment=" << EIGEN_DEFAULT_ALIGN_BYTES
			<< ", system allocator=" << EIGEN_MALLOC_ALREADY_ALIGNED << '\n';
		// Client allocates; library destructor frees. The old AVX2/SSE mix
		// crashed here with STATUS_HEAP_CORRUPTION in x64 Release.
		for (int n = 1; n <= 32; ++n) {
			auto hf = std::make_unique<HartreeFock::RestrictedHartreeFock>();
			hf->h = Eigen::MatrixXd::Ones(n, n);
		}
		Chemistry::Basis basis; basis.Load(argc > 1 ? argv[1] : "sto3g.txt");
		Systems::Molecule molecule;
		for (const auto& atom : basis.atoms) if (atom.Z == 1) {
			molecule.atoms = { atom,atom }; break;
		}
		if (molecule.atoms.size() != 2) throw std::runtime_error("Hydrogen basis not found");
		molecule.atoms[1].SetPosition(Vector3D<double>(0., 0., 1.4));
		molecule.alphaElectrons = molecule.betaElectrons = 1;
		molecule.Init();
		checkSpectrum();
		checkTDHFStability();
		checkWaterCIS(basis);
		checkAtomicScf(basis);
		checkDensityReuse(basis);
		checkPostHF(molecule);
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

		Spectral::ElectronicSpectrum spectrum;

		spectrum.reference =
			Spectral::ElectronicSpectrum::captureReference(rhf);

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
		{
			throw std::runtime_error(
				"Incorrect H2 MO position matrices");
		}

		const auto ov = cis.getOccupiedVirtualPositionMatrix();

		if (ov.rows() != 1 || ov.cols() != 3 ||
			!(std::abs(ov(0, 0) - r.x(0, 1)) < 1e-12 &&
				std::abs(ov(0, 1) - r.y(0, 1)) < 1e-12 &&
				std::abs(ov(0, 2) - r.z(0, 1)) < 1e-12))
		{
			throw std::runtime_error(
				"Incorrect H2 occupied-virtual positions");
		}

		const auto cisSpectrum = cis.getSingletCISSpectrum();

		if (cisSpectrum.transitions.size() != 1)
			throw std::runtime_error(
				"Expected one H2 CIS singlet");

		const auto& line = cisSpectrum.transitions.front();

		if (line.lowerState != 0 || line.upperState != 1 ||
			!(std::abs(line.energy - 0.94742258) < 1e-7 &&
				std::abs(line.getOscillatorStrength() -
					1.09496427) < 1e-7))
		{
			throw std::runtime_error(
				"Incorrect H2 CIS transition");
		}

		const auto& mu = line.transitionDipole;

		if (!(std::abs(mu.X) < 1e-10 &&
			std::abs(mu.Y) < 1e-10 &&
			std::abs(std::abs(mu.Z) - 1.3166602852) < 1e-7 &&
			std::abs(line.getEinsteinA() / 3.1578994307e10 - 1.) < 1e-7))
		{
			throw std::runtime_error(
				"Incorrect H2 CIS dipole or Einstein A");
		}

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

		if (std::abs(uhf.GetMP2Energy() - originalMP2) > 1e-9)
			throw std::runtime_error("UMP2 does not recover the RHF MP2 limit");
		uhf.Cplus.resize(0, 0); uhf.Cminus.resize(0, 0);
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
			const int n = u.numberOfOrbitals;
			std::vector<int> occ, vir;
			auto eps = [&](int p) {return p % 2 ? u.eigenvalsplus(p / 2) : u.eigenvalsminus(p / 2); };
			for (int p = 0; p < 2 * n; ++p) ((p / 2 < (p % 2 ? na : nb)) ? occ : vir).push_back(p);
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
			double reference = 0.;
			for (int i : occ) for (int j : occ) for (int a : vir) for (int b : vir) {
				const double g = coulomb(i, a, j, b) - coulomb(i, b, j, a);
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
		HartreeFock::UnrestrictedHartreeFock one; one.Init(&molecule); one.Calculate();
		int emitted = 0;
		if (!one.converged || one.VisitMp2Amplitudes([&](bool, bool, int, int, int, int, double) {++emitted; }) != 0. || emitted)
			throw std::runtime_error("One-electron UMP2 must vanish");

		const auto ion = Spectral::ElectronicSpectrum::captureReference(one);

		if (ion.type != Spectral::SpectrumReference::Type::UHF ||
			ion.occupiedAlpha != std::vector<bool>{true, false} ||
			ion.occupiedBeta != std::vector<bool>{false, false})
		{
			throw std::runtime_error("Incorrect H2+ spectrum reference");
		}

		molecule.alphaElectrons = molecule.betaElectrons = 1; molecule.Init();
		HartreeFock::RestrictedCCSD cc; run(cc); cc.InitCC();
		const double ccMP2 = cc.MP2EnergyFromt4();
		if (!std::isfinite(ccMP2) || std::abs(ccMP2 - cc.CalculateMp2Energy()) > 1E-8)
			throw std::runtime_error("CCSD initial-amplitude boundary test failed");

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

		std::cout << "Allocation, RHF/UHF, MP2, CIS, CCSD, ChemUtils, Spectral, and GaussianOrbital derivative tests passed\n";
		return 0;
	}
	catch (const std::exception& e) {
		std::cerr << e.what() << '\n'; return 1;
	}
}
