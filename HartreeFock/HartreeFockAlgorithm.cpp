#include "stdafx.h"
#include "HartreeFockAlgorithm.h"

#include "Constants.h"
#include <Eigen/Cholesky>
#include <cmath>
#include <limits>
#include <stdexcept>


namespace HartreeFock {
	namespace {
		struct DisableDIIS {
			bool& flag;
			bool saved;
			explicit DisableDIIS(bool& enabled) : flag(enabled), saved(enabled) { flag = false; }
			~DisableDIIS() { flag = saved; }
		};
	}

	// Reuse nonzero integral terms in long UHF solves. Store each Fock
	// element's contributions in the original k,l order, so a cache hit
	// preserves the accumulation order even for a nonsymmetric iterate.
	struct HartreeFockAlgorithm::FockRows
	{
		struct Term { double direct, sameSpin; };
		std::vector<Term> terms;
		std::vector<unsigned short> index;
		std::vector<size_t> rows;
		std::vector<double> dense;
		std::vector<double> restricted;

		static constexpr size_t budget = 32 * 1024 * 1024;

		// A tilt can turn almost all the zero terms into nonzeros. Store
		// (ij|kl) once per unordered first pair, with contiguous k,l rows.
		static int pair(int i, int j)
		{
			if (i < j) std::swap(i, j);
			return i * (i + 1) / 2 + j;
		}

		// In RHF, symmetric densities contract with the symmetric part of
		// exchange. Pack the resulting symmetric pair-pair operator once.
		// Each subsequent SCF or stability iteration is a sequential read.
		void prepareRestricted(const GaussianIntegrals::IntegralsRepository::SpatialIntegrals& eri,
			int n, const std::atomic_bool& stop)
		{
			const size_t m = size_t(n) * (n + 1) / 2;
			constexpr size_t maxBytes = size_t(1024) * 1024 * 1024;
			if (m > 2 * (maxBytes / sizeof(double)) / (m + 1)) return;
			std::vector<double> packed(m * (m + 1) / 2);
			size_t t = 0;
			for (int i = 0; i < n; ++i)
				for (int j = 0; j <= i; ++j) {
					if (stop) return;
					for (int k = 0; k <= i; ++k)
						for (int l = 0; l <= (k == i ? j : k); ++l)
							packed[t++] = eri(i,j,k,l) - .25 * (eri(i,k,j,l) + eri(i,l,j,k));
				}
			restricted.swap(packed);
		}

		void contractRestricted(const Eigen::MatrixXd& density, Eigen::MatrixXd& f) const
		{
			const int n = int(f.rows()), m = n * (n + 1) / 2;
			Eigen::VectorXd d(m), g = Eigen::VectorXd::Zero(m);
			int p = 0;
			for (int i = 0; i < n; ++i)
				for (int j = 0; j <= i; ++j)
					d[p++] = (i == j ? 1. : 2.) * density(i,j);
			auto row = restricted.data();
			for (int i = 0; i < m; ++i) {
				const Eigen::Map<const Eigen::VectorXd> a(row, i + 1);
				g[i] += a.dot(d.head(i + 1));
				g.head(i) += d[i] * a.head(i);
				row += i + 1;
			}
			p = 0;
			for (int i = 0; i < n; ++i)
				for (int j = 0; j <= i; ++j) {
					const double v = g[p++];
					f(i,j) += v;
					if (j != i) f(j,i) += v;
				}
		}

		bool prepareDense(const GaussianIntegrals::IntegralsRepository::SpatialIntegrals& eri,
			int n, const std::atomic_bool& stop)
		{
			*this = {};
			const size_t count = size_t(n) * n * n * (n + 1) / 2;
			if (count > budget / sizeof(double)) return false;
			dense.resize(count);
			size_t t = 0;
			for (int i = 0; i < n; ++i) {
				if (stop) return false;
				for (int j = 0; j <= i; ++j)
					for (int k = 0; k < n; ++k)
						for (int l = 0; l < n; ++l)
							dense[t++] = eri(i, j, k, l);
			}
			return true;
		}

		void contractDense(const Eigen::MatrixXd& up, const Eigen::MatrixXd& down, Eigen::MatrixXd& f, Eigen::MatrixXd& g) const
		{
			const int n = int(f.rows());
			// (ij|kl) = (kl|ji), (il|kj) = (kj|li). Accumulate a whole
			// column at once, keeping the original k,l order for each i.
			std::vector<double> alpha(n), beta(n);
			for (int j = 0; j < n; ++j) {
				std::fill(alpha.begin(), alpha.end(), 0.);
				std::fill(beta.begin(), beta.end(), 0.);
				for (int k = 0; k < n; ++k) {
					const auto* exchange = dense.data() + pair(k, j) * n * n;
					for (int l = 0; l < n; ++l) {
						const auto* direct = dense.data() + (pair(k, l) * n + j) * n;
						const double u = up(k, l), d = down(k, l);
						for (int i = 0; i < n; ++i) {
							const double sameSpin = direct[i] - exchange[i];
							alpha[i] += u * sameSpin + d * direct[i];
							beta[i] += d * sameSpin + u * direct[i];
						}
						exchange += n;
					}
				}
				for (int i = 0; i < n; ++i) {
					f(i, j) += alpha[i];
					g(i, j) += beta[i];
				}
			}
		}

		bool prepare(const GaussianIntegrals::IntegralsRepository::SpatialIntegrals& eri,
			int n, const std::atomic_bool& stop)
		{
			const size_t square = size_t(n) * n;
			const size_t limit = (budget - (square + 1) * sizeof(size_t)) / (sizeof(Term) + sizeof(unsigned short));
			const size_t capacity = (std::min)(limit, square * square);
			terms.reserve(capacity);
			index.reserve(capacity);
			rows.reserve(square + 1);
			rows.push_back(0);
			for (int i = 0; i < n; ++i) {
				if (stop) return false;
				for (int j = 0; j < n; ++j) {
					for (int k = 0; k < n; ++k)
						for (int l = 0; l < n; ++l) {
							const double a = eri(i, j, k, l), b = eri(i, l, k, j);
							if (a == 0. && b == 0.) continue;
							if (terms.size() == limit) return prepareDense(eri, n, stop);
							terms.push_back({a, a - b});
							index.push_back(static_cast<unsigned short>(Eigen::MatrixXd::IsRowMajor ? k * n + l : k + n * l));
						}
					rows.push_back(terms.size());
				}
			}
			return true;
		}

		void contract(const Eigen::MatrixXd& up, const Eigen::MatrixXd& down, Eigen::MatrixXd& f, Eigen::MatrixXd& g) const
		{
			size_t t = 0, row = 0;
			for (int i = 0; i < f.rows(); ++i)
				for (int j = 0; j < f.cols(); ++j) {
					double a = 0., b = 0.;
					const auto end = rows[++row];
					for (; t < end; ++t) {
						const auto& z = terms[t];
						const double u = up.data()[index[t]], d = down.data()[index[t]];
						a += u * z.sameSpin + d * z.direct;
						b += d * z.sameSpin + u * z.direct;
					}
					f(i, j) += a;
					g(i, j) += b;
				}
		}
	};

	HartreeFockAlgorithm::HartreeFockAlgorithm(int iterations)
		: totalEnergy(std::numeric_limits<double>::infinity()), mp2Energy(0), nuclearRepulsionEnergy(0), nuclearElectricFieldEnergy(0), numberOfOrbitals(0),  maxIterations(iterations), inited(false), alpha(0.75), initGuess(0.75), terminate(false), converged(false),
		HOMOEnergy(0), lastErrorEst(0), UseDIIS(true), maxDIISiterations(1000), normalIterAfterDIIS(500), reuseDensity(false)
	{
	}


	HartreeFockAlgorithm::~HartreeFockAlgorithm()
	{
	}


	void HartreeFockAlgorithm::Init(Systems::Molecule* molecule)
	{
		inited = false;
		converged = false;
		totalEnergy = std::numeric_limits<double>::infinity();
		HOMOEnergy = mp2Energy = lastErrorEst = 0.;
		scfBasis.reset();
		fockRows.reset();
		scfERI = {};
		atomicParity.clear();
		integralsRepository.Reset(molecule);

		overlapMatrix.SetRepository(&integralsRepository);
		momentMatrix.SetRepository(&integralsRepository);
		kineticMatrix.SetRepository(&integralsRepository);
		nuclearMatrix.SetRepository(&integralsRepository);

		overlapMatrix.Calculate();
		momentMatrix.Calculate();
		kineticMatrix.Calculate();
		nuclearMatrix.Calculate();

		integralsRepository.ClearMatricesMaps();

		h = kineticMatrix.matrix + nuclearMatrix.matrix + molecule->ElectricField.X * momentMatrix.matrix + molecule->ElectricField.Y * momentMatrix.matrixY + molecule->ElectricField.Z * momentMatrix.matrixZ;

		nuclearRepulsionEnergy = molecule->NuclearRepulsionEnergy();
		nuclearElectricFieldEnergy = molecule->NuclearElectricFieldEnergy();

		numberOfOrbitals = molecule->CountNumberOfContractedGaussians();
		if (!numberOfOrbitals) throw std::invalid_argument("The basis has no orbitals.");

		// Very diffuse functions on nearby atoms can become linearly dependent.
		// Check numerical rank before evaluating the two-electron integrals or S^-1/2.
		Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver(overlapMatrix.matrix);
		if (solver.info() != Eigen::Success || !solver.eigenvalues().allFinite() ||
			solver.eigenvalues().minCoeff() <= std::numeric_limits<double>::epsilon() *
				numberOfOrbitals * solver.eigenvalues().maxCoeff())
			throw std::runtime_error("The basis is numerically linearly dependent. Reduce diffuse layers or change the basis or geometry.");

		const auto& field = molecule->ElectricField;
		if (molecule->atoms.size() == 1 && field.X == 0. && field.Y == 0. && field.Z == 0.)
		{
			// Reflections through the atomic center classify a Cartesian
			// Gaussian by the parity of each exponent. Both S and its
			// Cholesky factor preserve these blocks in the original order.
			for (const auto& shell : molecule->atoms.front().shells)
				for (const auto& orbital : shell.basisFunctions)
				{
					const auto& q = orbital.angularMomentum;
					atomicParity.push_back((q.l & 1) | ((q.m & 1) << 1) | ((q.n & 1) << 2));
				}
			if (molecule->spherical) {
				// In a real tesseral harmonic all monomials have identical
				// reflection signs. Keep the atomic symmetry filters active.
				const auto t = molecule->CartesianTransform();
				const auto raw = atomicParity;
				atomicParity.resize(numberOfOrbitals);
				for (int j = 0; j < t.cols(); ++j) {
					Eigen::Index i;
					t.col(j).cwiseAbs().maxCoeff(&i);
					atomicParity[j] = raw[i];
				}
			}
		}

		if (useOrthonormalBasis)
		{
			// S = L L^T, X = L^-T. Keep every AO, including the diffuse
			// functions, and verify the actual metric before the ERI work.
			Eigen::LLT<Eigen::MatrixXd> factor(overlapMatrix.matrix);
			if (factor.info() != Eigen::Success)
				throw std::runtime_error("SCF overlap factorization failed. Reduce diffuse layers or change the basis.");
			auto basis = std::make_shared<OrthonormalBasis>();
			basis->identity = Eigen::MatrixXd::Identity(numberOfOrbitals, numberOfOrbitals);
			basis->inverseX = factor.matrixU();
			basis->X = factor.matrixU().solve(basis->identity);
			const double error = (basis->X.transpose() * overlapMatrix.matrix * basis->X - basis->identity).norm();
			if (!(error < 1.e-7))
				throw std::runtime_error("SCF orthonormalization lost precision. Reduce diffuse layers or change the basis.");
			const Eigen::MatrixXd core = basis->X.transpose() * h * basis->X;
			basis->core = (core + core.transpose()) * 0.5;
			scfBasis = std::move(basis);
		}

		if (terminate) return;
		integralsRepository.CalculateElectronElectronIntegrals(&terminate);
		integralsRepository.ClearAllMaps();
		if (terminate) return;
		scfERI = scfBasis ? integralsRepository.TransformSpatialIntegrals(scfBasis->X)
			: integralsRepository.GetSpatialIntegrals();

		U = solver.eigenvectors();
		// Cache S^1/2 for density changes and geometry scans. Form it directly
		// to avoid multiplying by large inverse roots for diffuse functions.
		sqrtOverlap = U * solver.eigenvalues().cwiseSqrt().asDiagonal() * U.transpose();
		s = solver.eigenvalues().cwiseInverse().cwiseSqrt().asDiagonal();

		//V = U * s;
		V = U * s * U.adjoint(); // This is S^-1/2 in the original basis

		Vt = V.adjoint(); // V is actually symmetric, so this is unnecessary, Vt = V would do (not in the case V = U * s, though)

		// now, a trick that might get rid of some numerical errors from the solver, for the symmetric case (comment it if using the other one)
		V = Vt = (V + Vt) * 0.5; // now it's really symmetrical

		// what will happen is that we'll work in a 'molecular orbitals' basis, not in the original 'atomic orbitals' one
		// the new basis is orthonormal, that is, the overlap is I, the identity matrix

		// the transformed S (overlap matrix) in the new 'molecular orbitals' basis is
		// S^-1/2 * S * S^-1/2 = I
		// so the generalized eigenvalue problem becomes the regular eigenvalue problem
		// see the RestrictedHartreeFock::Step for how it's done (with comments)
		// the Test class allows you to verify this

		// U is obviously unitary by construction 
		// it's the matrix with eigenvectors as columns, multiplying U * U^t just gets I
		// the matrix elements being the scalar product of the vectors, which makes it is obviously zero everywhere (different vectors are orthogonal) except the diagonal, which gets 1, that is, the norm, the scalar product of a vector with itself
		// due of the orthonormality
		
		// if you would do the transform with U^t * S * U, you would simply diagonalize S, obviously having the eigenvalues on the diagonal
		// we want more than that, we want to get I, so we multiply left and right with s (S^-1/2 in the diagonal basis)
		// we end up with a multiplication of three matrices, left and right having 1/sqrt(eigenvalue) on the diagonal and the middle one with eigenvalues on the diagonal
		// obviously that gets 1 on the diagonal and 0 elsewhere

		// I = s * U^t * S * U * s
		// we could simply call V = U * s and work like that 
		
		// a not so old version of the program worked with that, but in order to have intermediate results comparable with some results given here:
		// https://github.com/CrawfordGroup/ProgrammingProjects
		// I switched to the current variant, which also has some other nice property, see below:
		
		// since the identity is diagonal 1 in any basis, we can transform it back to original basis
		// I = U * I * U^t = U * s * U^t * S * U * s * U^t
		// and now we have I = Vt * S * V
		// where V = U * s * U^t and Vt = (U * s * U^t)^t = (U^t)^t * s^t * U^t = U * s * U^t = V
		// so now V should be actually symmetric (V = Vt), check it out with the Test class

		// for the case V = U * s though, things are not so nice (but can still work fine):
		// I = s * U^t * S * U * s = Vt * S * V
		// V = U * s and Vt = (U * s)^t = s * U^t which is not the same as V 

		// Note that obviously the 'molecular orbitals' basis would be different if using V = U * s
		// but still orthonormal and things should go fine in that one, too
		
		inited = true;
	}



	void HartreeFockAlgorithm::InitFromReference(const HartreeFockAlgorithm& reference)
	{
		if (inited || !reference.inited || !reference.converged || reference.terminate)
			throw std::logic_error("Fixed-geometry SCF needs a fresh solver and converged reference");

		// Reuse only geometry-dependent data. Densities, orbital occupations,
		// DIIS histories, convergence flags and energies belong to each state.
		integralsRepository.ShareElectronElectronIntegrals(reference.integralsRepository);
		auto copy = [this](auto& dst, const auto& src) {
			dst.SetRepository(&integralsRepository);
			dst.matrix = src.matrix;
		};
		copy(overlapMatrix, reference.overlapMatrix);
		copy(momentMatrix, reference.momentMatrix);
		momentMatrix.matrixY = reference.momentMatrix.matrixY;
		momentMatrix.matrixZ = reference.momentMatrix.matrixZ;
		copy(kineticMatrix, reference.kineticMatrix);
		copy(nuclearMatrix, reference.nuclearMatrix);
		numberOfOrbitals = reference.numberOfOrbitals;
		h = reference.h;
		nuclearRepulsionEnergy = reference.nuclearRepulsionEnergy;
		nuclearElectricFieldEnergy = reference.nuclearElectricFieldEnergy;
		U = reference.U;
		s = reference.s;
		V = reference.V;
		Vt = reference.Vt;
		sqrtOverlap = reference.sqrtOverlap;
		useOrthonormalBasis = reference.useOrthonormalBasis;
		enforceAtomicSymmetry = reference.enforceAtomicSymmetry;
		scfBasis = reference.scfBasis;
		fockRows.reset();
		scfERI = reference.scfERI;
		atomicParity = reference.atomicParity;
		alpha = reference.alpha;
		maxIterations = reference.maxIterations;
		UseDIIS = reference.UseDIIS;
		maxDIISiterations = reference.maxDIISiterations;
		normalIterAfterDIIS = reference.normalIterAfterDIIS;
		inited = true;
	}

	double HartreeFockAlgorithm::Calculate()
	{
		return CalculateReference();
	}

	double HartreeFockAlgorithm::CalculateReference(Stability* stability, bool alternativeGuess)
	{
		converged = false;
		mp2Energy = 0.;
		double curEnergy = std::numeric_limits<double>::infinity();
		double prevEnergy = std::numeric_limits<double>::infinity();

		if (!inited || terminate) return curEnergy;

		const bool screen = stability && !TracksOccupations()
			&& integralsRepository.getMolecule()->atoms.size() > 1;
		bool warm = screen && !alternativeGuess && reuseDensity && startFromDensity;
		int iter = 0;
		auto solve = [&]() {
			do {
				FirstIterations(iter, curEnergy, prevEnergy);
				// Even a zero commutator can leave DIIS using an old Fock matrix.
				// Only accept a solution after checking the physical Fock build.
				if (!UseDIIS || iter >= maxDIISiterations || !converged || terminate) break;
				SelfConsistentIterations(iter, curEnergy, prevEnergy);
				prevEnergy = curEnergy;
			} while (!converged && iter < maxIterations && !terminate);
		};
		// A density carried across a change of state can be a poor guess.
		// Retry it once from the configured guess without rebuilding integrals.
		// Step(0) clears the DIIS history and overwrites both spin densities.
		double warmSaddle = std::numeric_limits<double>::infinity();
		auto solveBelow = [&](double ceiling) {
			solve();
			converged = converged && curEnergy < ceiling;
			if (!warm || converged || terminate) return;
			// The cold solve can encounter a different, higher saddle first.
			// Compare its final stable solution with the best warm saddle.
			warmSaddle = ceiling;
			warm = startFromDensity = false;
			iter = 0;
			prevEnergy = std::numeric_limits<double>::infinity();
			solve();
		};
		solveBelow(std::numeric_limits<double>::infinity());
		// A slow cold solve can settle on a locally stable charge or
		// spin distribution that depends on the order of unlike centers.
		if (screen && !alternativeGuess && !startFromDensity && UseDIIS && iter >= 3 * slowSCF) {
			const auto& atoms = integralsRepository.getMolecule()->atoms;
			if (atoms.size() == 2 && atoms[0].Z != atoms[1].Z) stability->compareGuesses = true;
		}

		if (screen) {
			for (int retry = 0; converged && !terminate; ++retry) {
				converged = false;
				if (!RestartUnstableReference(*stability)) {
					converged = !terminate && curEnergy < warmSaddle;
					break;
				}
				stability->lowestSaddle = (std::min)(stability->lowestSaddle, curEnergy);
				if (terminate || retry >= 4) break;
				// The previous state may already have exhausted its DIIS window.
				// Step(0) uses the rotated density installed by the stability check.
				iter = 0;
				// Escape the saddle with physical steps before restarting
				// extrapolation. Slow, nearly flat modes still benefit from DIIS.
				const double saddle = curEnergy;
				{
					DisableDIIS plain(UseDIIS);
					// If the density is still moving appreciably after 180
					// steps, early DIIS can extrapolate straight back to the
					// saddle. Leave part of the window for final refinement.
					const int escapeLimit = plain.saved && maxDIISiterations > 0 ? RefinementStart() : 180;
					while (iter < escapeLimit && iter < maxIterations && !terminate) {
						const double change = Step(iter++);
						curEnergy = prevEnergy = GetTotalEnergy();
						if (change < 1.e-5 || (iter >= 180 && change < 1.e-3)) break;
					}
				}
				solveBelow(saddle);
			}
		}
		if (terminate) converged = false;
		return curEnergy;
	}

	double HartreeFockAlgorithm::CalculateWithOptionalMp2(bool includeMp2)
	{
		const double energy = Calculate();
		if (terminate || !includeMp2) return energy;
		if (!converged || !std::isfinite(energy))
			throw std::runtime_error("MP2 requires a converged Hartree-Fock reference");

		const double correction = CalculateMp2Energy();
		if (terminate) return energy;
		if (!std::isfinite(correction))
			throw std::runtime_error("Non-finite MP2 correction");
		return energy + correction;
	}

	void HartreeFockAlgorithm::FirstIterations(int& iter, double& curEnergy, double& prevEnergy)
	{
		for (; iter < maxIterations && !terminate; ++iter)
		{
			const double rmsD = Step(iter);

			curEnergy = GetTotalEnergy();

			if (abs(prevEnergy - curEnergy) <= (UseDIIS ? energyConvergenceDIIS : energyConvergence) && rmsD < rmsDConvergence && lastErrorEst < diisConvergence) {
				converged = true;
				break;
			}

			if (terminate) return;

			prevEnergy = curEnergy;
		}
	}


	void HartreeFockAlgorithm::SelfConsistentIterations(int& iter, double& curEnergy, double& prevEnergy)
	{
		DisableDIIS plain(UseDIIS);
		converged = false;

		// Honour the requested extra steps. The final one is also the first
		// convergence check, which is mandatory even when the setting is zero.
		++iter;
		for (int i = 1; i < normalIterAfterDIIS && !terminate; ++i)
		{
			Step(iter++);
			curEnergy = GetTotalEnergy();
		}
		NormalIterations(iter, curEnergy, prevEnergy);
	}

	void HartreeFockAlgorithm::NormalIterations(int& iter, double& curEnergy, double& prevEnergy)
	{
		// Do at least one physical step, even if the configured extra steps
		// have used the remaining SCF budget. Never keep a stale success flag.
		do
		{
			if (terminate) return;
			prevEnergy = curEnergy;
			const double rmsD = Step(iter++);
			curEnergy = GetTotalEnergy();
			converged = std::abs(prevEnergy - curEnergy) <= energyConvergenceDIIS
				&& rmsD < rmsDConvergence;
			// An excited SCF stationary point can be unstable under plain
			// iteration. If the physical check fails, refine with DIIS again
			// while budget remains. Each retry still needs a physical check.
			if (iter < maxDIISiterations && (TracksOccupations() || ExtendDIIS(iter))) break;
		} while (!converged && iter < maxIterations);
	}


	void HartreeFockAlgorithm::BuildSCFFock(int iter, const Eigen::MatrixXd& density, Eigen::MatrixXd& fock,
		const Eigen::MatrixXd* beta, Eigen::MatrixXd* betaFock) const
	{
		assert((beta != nullptr) == (betaFock != nullptr));
		const auto& core = SCFCore();
		const bool project = AtomicSymmetryActive() && iter < maxDIISiterations;
		const bool symmetric = scfBasis || project;
		fock = core;
		if (beta) *betaFock = core;

		// Including setup of the packed rows, 10-AO N2/STO-3G and H2/6-31+G**
		// took 4-7x less SCF time in native Release (AO and orthonormal).
		// Smaller systems save little and can spend more time on setup.
		constexpr int minPackedRHF = 10;
		if (!beta && !project && numberOfOrbitals >= minPackedRHF && integralsRepository.UsesLotsOfMemory()
			&& density == density.transpose()) {
			if (!fockRows) {
				try {
					fockRows = std::make_unique<FockRows>();
					fockRows->prepareRestricted(scfERI, numberOfOrbitals, terminate);
				} catch (const std::bad_alloc&) {
					// Fall back to the original direct contraction.
				}
			}
			if (terminate) return;
			if (fockRows && !fockRows->restricted.empty()) {
				fockRows->contractRestricted(density, fock);
				return;
			}
		}

		// Up to 52 AOs even a dense table fits within the 32 MiB budget
		// using pair symmetry. Prefer the sparse rows for aligned molecules.
		if (beta && !symmetric && !fockRows && iter == slowSCF && numberOfOrbitals <= 52 &&
			integralsRepository.getMolecule()->atoms.size() == 2) {
			try {
				fockRows = std::make_unique<FockRows>();
				if (!fockRows->prepare(scfERI, numberOfOrbitals, terminate)) *fockRows = {};
			} catch (const std::bad_alloc&) {
				fockRows.reset();
			}
		}
		if (beta && fockRows && (!fockRows->rows.empty() || !fockRows->dense.empty())) {
			if (fockRows->dense.empty()) fockRows->contract(density, *beta, fock, *betaFock);
			else fockRows->contractDense(density, *beta, fock, *betaFock);
			return;
		}
		for (int i = 0; i < numberOfOrbitals; ++i)
			for (int j = 0; j < (symmetric ? i + 1 : numberOfOrbitals); ++j)
			{
				if (project && atomicParity[i] != atomicParity[j]) continue;
				double g = 0., gb = 0.;
				for (int k = 0; k < numberOfOrbitals; ++k)
					for (int l = 0; l < numberOfOrbitals; ++l)
					{
						// Within a retained block both integrals vanish for
						// unlike k,l parity. The final physical build is full.
						if (project && atomicParity[k] != atomicParity[l]) continue;
						const double coulomb = scfERI(i, j, k, l);
						const double exchange = scfERI(i, l, k, j);
						if (beta)
						{
							g += density(k, l) * (coulomb - exchange) + (*beta)(k, l) * coulomb;
							gb += (*beta)(k, l) * (coulomb - exchange) + density(k, l) * coulomb;
						}
						else g += density(k, l) * (coulomb - 0.5 * exchange);
					}

				fock(i, j) += g;
				if (symmetric) fock(j, i) = fock(i, j);
				if (beta)
				{
					(*betaFock)(i, j) += gb;
					if (symmetric) (*betaFock)(j, i) = (*betaFock)(i, j);
				}
			}
	}

	void HartreeFockAlgorithm::ProjectAtomicFock(int iter, Eigen::MatrixXd& fock) const
	{
		// Project before inserting into DIIS. SelfConsistentIterations turns
		// DIIS off, so the final physical check always sees the full Fock.
		if (!AtomicSymmetryActive() || iter >= maxDIISiterations) return;
		for (int i = 0; i < numberOfOrbitals; ++i)
			for (int j = 0; j < i; ++j)
				if (atomicParity[i] != atomicParity[j]) fock(i, j) = fock(j, i) = 0.;
	}

	Eigen::MatrixXd HartreeFockAlgorithm::InitialSCFFock(double perturbation) const
	{
		// The Huckel guess and UHF perturbation refer to the original AOs.
		// Build them there before changing basis, just like the core.
		if (initGuess <= 0. && perturbation == 0.) return SCFCore();
		Eigen::MatrixXd ao = h;
		if (initGuess > 0.)
			for (int i = 0; i < numberOfOrbitals; ++i)
				for (int j = 0; j < numberOfOrbitals; ++j)
					ao(i, j) = initGuess * overlapMatrix.matrix(i, j) * (h(i, i) + h(j, j)) * 0.5;
		if (perturbation != 0. && numberOfOrbitals > 1)
			ao(1, 0) = ao(0, 1) = ao(0, 1) + perturbation;

		if (!scfBasis) return ao;
		const Eigen::MatrixXd op = scfBasis->X.transpose() * ao * scfBasis->X;
		return (op + op.transpose()) * 0.5;
	}

	Eigen::MatrixXd HartreeFockAlgorithm::SCFOccupied(const Eigen::MatrixXd& ao) const
	{
		if (ao.rows() != numberOfOrbitals)
			throw std::invalid_argument("Initial occupied orbitals must have one row per AO.");
		if (scfBasis) return scfBasis->inverseX * ao;
		return ao;
	}

	Eigen::MatrixXd HartreeFockAlgorithm::SCFError(const Eigen::MatrixXd& density, const Eigen::MatrixXd& fock) const
	{
		if (scfBasis) return density * fock - fock * density;
		return overlapMatrix.matrix * density * fock - fock * density * overlapMatrix.matrix;
	}

	Eigen::MatrixXd HartreeFockAlgorithm::DiagonalizeSCF(const Eigen::MatrixXd& fock,
		Eigen::VectorXd& energies, Eigen::MatrixXd& ao) const
	{
		// In the AO iteration only the eigenproblem is orthogonalized.
		// In the Cholesky iteration F already acts in the unit metric.
		Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver;
		if (scfBasis) solver.compute(fock);
		else solver.compute(Vt * fock * V);
		if (solver.info() != Eigen::Success) throw std::runtime_error("SCF Fock diagonalization failed");
		energies = solver.eigenvalues();
		ao.noalias() = (scfBasis ? scfBasis->X : V) * solver.eigenvectors();
		if (scfBasis) return solver.eigenvectors();
		return ao;
	}

	void HartreeFockAlgorithm::InitSCFDensity(const Eigen::MatrixXd& ao, Eigen::MatrixXd& orthogonal) const
	{
		if (scfBasis) orthogonal = scfBasis->inverseX * ao * scfBasis->inverseX.transpose();
		else orthogonal.resize(0, 0);
	}

	double HartreeFockAlgorithm::UpdateSCFDensity(const Eigen::MatrixXd& next, bool mix,
		Eigen::MatrixXd& ao, Eigen::MatrixXd& orthogonal) const
	{
		// Never round-trip the iterated density through a poorly conditioned
		// AO basis. The AO copy is for observables and other callers of Step.
		auto& current = scfBasis ? orthogonal : ao;
		const double change2 = scfBasis ? (next - current).squaredNorm()
			: OrthogonalizedDensity(next - current).squaredNorm();
		if (mix) current = alpha * next + (1. - alpha) * current;
		else current = next;
		if (scfBasis) ao = scfBasis->X * current * scfBasis->X.transpose();
		return change2;
	}

	Eigen::MatrixXd HartreeFockAlgorithm::OrthogonalizedDensity(const Eigen::MatrixXd& density) const
	{
		return sqrtOverlap * density * sqrtOverlap.transpose();
	}

	bool HartreeFockAlgorithm::RestoreDensity(const Eigen::MatrixXd& orthogonalized, double electrons, Eigen::MatrixXd& density) const
	{
		if (orthogonalized.rows() != V.rows() || !(std::abs(orthogonalized.trace() - electrons) < 1E-6)) return false;

		density = V * orthogonalized * Vt;

		return true;
	}


	double HartreeFockAlgorithm::DiffDensityMatrices(const Eigen::MatrixXd& oldP, const Eigen::MatrixXd& newP)
	{
		double res = 0.0;

		assert(oldP.cols() == newP.cols());
		assert(oldP.rows() == newP.rows());

		for (int i = 0; i < oldP.rows(); ++i)
			for (int j = 0; j < oldP.cols(); ++j)
			{
				const double val = oldP(i, j) - newP(i, j);
			
				res += val * val;
			}

		return sqrt(res);
	}


	void HartreeFockAlgorithm::NormalizeC(Eigen::MatrixXd& C, const std::vector<bool>& occupied)
	{
		assert(occupied.size() <= static_cast<size_t>(C.cols()));
		assert(C.rows() == overlapMatrix.matrix.rows());

		for(int vec = 0; vec < occupied.size(); ++vec) 
		{
			if (!occupied[vec]) continue;

			double factor = 0.0;

			for(int i = 0; i < overlapMatrix.matrix.rows(); ++i)
				for(int j = 0; j < overlapMatrix.matrix.cols(); ++j)
					factor += C(i, vec) * overlapMatrix.matrix(i, j) * C(j, vec);

			C.col(vec) /= sqrt(factor);
		}
	}


	Vector3D<double> HartreeFockAlgorithm::GetNuclearMoment() const
	{
		Vector3D<double> moment;

		for (const Systems::Atom& atom : integralsRepository.getMolecule()->atoms)
			moment += static_cast<double>(atom.Z) * atom.position;

		return moment;
	}


}








