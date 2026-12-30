#pragma once

#include "MathUtils.h"

#include "GaussianOrbital.h"
#include "Molecule.h"
#include "IntegralsRepository.h"
#include "QuantumMatrix.h"

#include "BoysFunction.h"


#include <algorithm>
#include <atomic>
#include <memory>
#include <vector>

namespace HartreeFock {

	class HartreeFockAlgorithm
	{
		friend class Test;
	protected:
		double totalEnergy;
		double mp2Energy;

		Matrices::OverlapMatrix overlapMatrix;
		Matrices::MomentMatrix momentMatrix;
		Matrices::KineticMatrix kineticMatrix;
		Matrices::NuclearMatrix nuclearMatrix;

		double nuclearRepulsionEnergy;
		// for external electric field
		// it's not added up to total energy (for now, at least) because the derivative of energy with respect to the electric field is used to obtain the dipole moment
		// there is a way to analytically compute the nuclear dipole moment instead of relying on numerical derivatives, so that's used instead
		// if this energy is added up (and the analytically computed nuclear dipole moment is not), basically the result with numerical derivative is the same, so I prefer the analytic result
		// see the Test class for details
		double nuclearElectricFieldEnergy; 

		Eigen::MatrixXd U;
		Eigen::MatrixXd s;
		Eigen::MatrixXd V;
		Eigen::MatrixXd Vt;
		Eigen::MatrixXd sqrtOverlap;

		// The public Hamiltonian, orbitals, densities and repository stay in AOs.
		// All fixed-geometry states share the optional Cholesky basis and ERIs.
		struct OrthonormalBasis
		{
			Eigen::MatrixXd X, inverseX, core, identity;
		};
		std::shared_ptr<const OrthonormalBasis> scfBasis;
		GaussianIntegrals::IntegralsRepository::SpatialIntegrals scfERI;
		std::vector<unsigned char> atomicParity;
		struct FockRows;
		mutable std::unique_ptr<FockRows> fockRows;

		int maxIterations;

		bool inited;
		bool startFromDensity = false;

	public:
		Eigen::MatrixXd h;

		int numberOfOrbitals;

		GaussianIntegrals::IntegralsRepository integralsRepository;

		double alpha;

		double initGuess;

		std::atomic_bool terminate;

		bool converged;

		double HOMOEnergy;

		double lastErrorEst;

		// Configure before Init. The traditional AO iteration remains available.
		bool useOrthonormalBasis = false;
		bool enforceAtomicSymmetry = false;
		bool AtomicSymmetryActive() const
		{
			return inited && enforceAtomicSymmetry && UseDIIS && maxDIISiterations > 0 && !atomicParity.empty();
		}

		bool UseDIIS;
		int maxDIISiterations;

		int normalIterAfterDIIS;

		// If set, Init starts from the last converged density instead of the initial guess.
		// Meant for scans over geometries. Ignored if the basis size or the electron count changed.
		bool reuseDensity;

		HartreeFockAlgorithm(int iterations = 3000);
		virtual ~HartreeFockAlgorithm();
		
		virtual void Init(Systems::Molecule* molecule);

		double Calculate();
		// Check real, spin-conserving occupied-virtual rotations on molecular
		// references. Each downhill restart gets its own iteration budget.
		// Tracked occupations keep their requested stationary state.
		double CalculateStable();
		// A cancelled calculation returns its last HF estimate, never a partial MP2 result.
		double CalculateWithOptionalMp2(bool includeMp2);
		
		// Return the Frobenius norm of the unmixed density change in the
		// orthonormal basis, combining spin channels in quadrature for UHF.
		virtual double Step(int iter) = 0;
		
		double GetTotalEnergy() const
		{
			return totalEnergy;
		};

		double GetNuclearElectricFieldEnergy() const
		{
			return nuclearElectricFieldEnergy;			
		}

		virtual double GetMP2Energy() const
		{
			return mp2Energy;
		}

		const Matrices::OverlapMatrix& GetOverlapMatrix() const
		{
			return overlapMatrix;
		}

		Matrices::OverlapMatrix& GetOverlapMatrix()
		{
			return overlapMatrix;
		}

		const Matrices::MomentMatrix& GetMomentMatrix() const
		{
			return momentMatrix;
		}

		Matrices::MomentMatrix& GetMomentMatrix()
		{
			return momentMatrix;
		}

		virtual double CalculateMp2Energy() = 0;

		virtual double CalculateAtomicCharge(int atom) const = 0;

		Vector3D<double> GetNuclearMoment() const;

		virtual Vector3D<double> GetMoment() const = 0;

	protected:
		virtual bool TracksOccupations() const { return false; }

		// After ten full DIIS histories, give slow molecular solves a
		// larger, scaled subspace. Tracked states have their own policy.
		static constexpr int slowSCF = 60;
		int RefinementStart() const
		{
			const int window = (std::min)(maxIterations, maxDIISiterations);
			return window - window / 10;
		}
		bool ExtendDIIS(int iter) const
		{
			return iter >= slowSCF && !TracksOccupations() && integralsRepository.getMolecule()->atoms.size() > 1;
		}

		// Initialize a fresh solver for another state of the same molecule.
		void InitFromReference(const HartreeFockAlgorithm& reference);

		const Eigen::MatrixXd& SCFCore() const { return scfBasis ? scfBasis->core : h; }
		const Eigen::MatrixXd& SCFMetric() const { return scfBasis ? scfBasis->identity : overlapMatrix.matrix; }
		void BuildSCFFock(int iter, const Eigen::MatrixXd& density, Eigen::MatrixXd& fock,
			const Eigen::MatrixXd* beta = nullptr, Eigen::MatrixXd* betaFock = nullptr) const;
		void ProjectAtomicFock(int iter, Eigen::MatrixXd& fock) const;
		Eigen::MatrixXd InitialSCFFock(double perturbation = 0.) const;
		Eigen::MatrixXd SCFOccupied(const Eigen::MatrixXd& ao) const;
		Eigen::MatrixXd SCFError(const Eigen::MatrixXd& density, const Eigen::MatrixXd& fock) const;
		Eigen::MatrixXd DiagonalizeSCF(const Eigen::MatrixXd& fock, Eigen::VectorXd& energies, Eigen::MatrixXd& ao) const;
		void InitSCFDensity(const Eigen::MatrixXd& ao, Eigen::MatrixXd& orthogonal) const;
		double UpdateSCFDensity(const Eigen::MatrixXd& next, bool mix,
			Eigen::MatrixXd& ao, Eigen::MatrixXd& orthogonal) const;

		// The density in the orthonormal basis, S^1/2 * P * S^1/2
		Eigen::MatrixXd OrthogonalizedDensity(const Eigen::MatrixXd& density) const;
		// Goes back to the AO basis using the current overlap, so the density stays idempotent
		// and keeps its electrons although the geometry changed
		bool RestoreDensity(const Eigen::MatrixXd& orthogonalized, double electrons, Eigen::MatrixXd& density) const;

		static double DiffDensityMatrices(const Eigen::MatrixXd& oldP, const Eigen::MatrixXd& newP);
		void NormalizeC(Eigen::MatrixXd& C, const std::vector<bool>& occupied);

		struct Stability {
			double lowestSaddle;
			bool compareGuesses = false;
		};
		double CalculateReference(Stability* stability = nullptr, bool alternativeGuess = false);
		bool RestartUnstableReference(Stability& stability);

		void FirstIterations(int& iter, double& curEnergy, double& prevEnergy);
		void SelfConsistentIterations(int& iter, double& curEnergy, double& prevEnergy);
		void NormalIterations(int& iter, double& curEnergy, double& prevEnergy);
	};


}
