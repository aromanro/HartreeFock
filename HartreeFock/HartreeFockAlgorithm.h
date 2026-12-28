#pragma once

#include "MathUtils.h"

#include "GaussianOrbital.h"
#include "Molecule.h"
#include "IntegralsRepository.h"
#include "QuantumMatrix.h"

#include "BoysFunction.h"


#include <atomic>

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

		int maxIterations;

		bool inited;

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
		// The density in the orthonormal basis, S^1/2 * P * S^1/2
		Eigen::MatrixXd OrthogonalizedDensity(const Eigen::MatrixXd& density) const;
		// Goes back to the AO basis using the current overlap, so the density stays idempotent
		// and keeps its electrons although the geometry changed
		bool RestoreDensity(const Eigen::MatrixXd& orthogonalized, double electrons, Eigen::MatrixXd& density) const;

		static double DiffDensityMatrices(const Eigen::MatrixXd& oldP, const Eigen::MatrixXd& newP);
		void NormalizeC(Eigen::MatrixXd& C, const std::vector<bool>& occupied);

		void FirstIterations(int& iter, double& curEnergy, double& prevEnergy);
		void SelfConsistentIterations(int& iter, double& curEnergy, double& prevEnergy);
		void NormalIterations(int& iter, double& curEnergy, double& prevEnergy);
	};


}