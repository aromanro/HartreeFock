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

	double HartreeFockAlgorithm::CalculateReference(Stability* stability, bool spinRestart)
	{
		converged = false;
		mp2Energy = 0.;
		double curEnergy = std::numeric_limits<double>::infinity();
		double prevEnergy = std::numeric_limits<double>::infinity();

		if (!inited || terminate) return curEnergy;

		const bool screen = stability && !TracksOccupations()
			&& integralsRepository.getMolecule()->atoms.size() > 1;
		bool warm = screen && !spinRestart && reuseDensity && startFromDensity;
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








