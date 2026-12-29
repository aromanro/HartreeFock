#pragma once
#include "HartreeFockAlgorithm.h"
#include "OccupationTracking.h"

#include "DIIS.h"
#include <functional>

namespace HartreeFock {

	class UnrestrictedHartreeFock :
		public HartreeFockAlgorithm
	{
		friend class Test;
		friend class HartreeFockAlgorithm;
	public:
		Eigen::MatrixXd DensityMatrixPlus;
		Eigen::MatrixXd DensityMatrixMinus;

		unsigned int nrOccupiedLevelsPlus;
		unsigned int nrOccupiedLevelsMinus;

		// After an overlap-tracked step the mask covers all orbitals, including holes.
		std::vector<bool> occupiedPlus;
		std::vector<bool> occupiedMinus;

		double asymmetry;
		bool addAsymmetry;

		// results that might be needed in the end, after the last step
		Eigen::VectorXd eigenvalsplus;
		Eigen::VectorXd eigenvalsminus;
		Eigen::MatrixXd Cplus;
		Eigen::MatrixXd Cminus;

		UnrestrictedHartreeFock(int iterations = 3000);
		virtual ~UnrestrictedHartreeFock();

		void Init(Systems::Molecule* molecule) override;

		// Call after Init with S-orthonormal occupied columns. Supply an nAO x 0 matrix for an empty spin channel.
		void StartFromOccupied(const Eigen::MatrixXd& alphaOcc, const Eigen::MatrixXd& betaOcc,
			OccupationTracking method = OccupationTracking::IMOM);

		bool DIISStep(int iter, Eigen::MatrixXd& FockMatrixPlus, Eigen::MatrixXd& FockMatrixMinus);
		double Step(int iter) override;

		double CalculateMp2Energy() override;
        // Unique doubles: i<j and a<b for equal spins, all alpha/beta pairs
        // otherwise. Emits the coefficient of a†_a,s a†_b,t a_j,t a_i,s.
        double VisitMp2Amplitudes(
            const std::function<void(bool,bool,int,int,int,int,double)>& emit,
            double minimumGap = 1e-8,
            const std::function<double(bool,int,int,bool,int,int)>& moIntegrals = {});
		double VisitMp2Amplitudes(
			const std::function<void(bool, bool, int, int, int, int, double)>& emit,
			double minimumGap = 1e-8,
			const std::function<double(bool, int, int, bool, int, int)>& moIntegrals = {}) const;

		double CalculateAtomicCharge(int atom) const override;
		Vector3D<double> GetMoment() const override;

	protected:
		bool TracksOccupations() const override { return trackerPlus.active(); }

		DIIS<Eigen::MatrixXd> diisPlus;
		DIIS<Eigen::MatrixXd> diisMinus;

		Eigen::MatrixXd convergedDensityPlus; // the last ones, in the orthonormal basis
		Eigen::MatrixXd convergedDensityMinus;
		Eigen::MatrixXd orthogonalDensityPlus, orthogonalDensityMinus;
		const Eigen::MatrixXd& SCFDensityPlus() const { return scfBasis ? orthogonalDensityPlus : DensityMatrixPlus; }
		const Eigen::MatrixXd& SCFDensityMinus() const { return scfBasis ? orthogonalDensityMinus : DensityMatrixMinus; }
		bool startFromDensity;
		OccupationTracker trackerPlus, trackerMinus;

		void CalculateEnergy(const Eigen::VectorXd& eigenvalsplus, const Eigen::VectorXd& eigenvalsminus, const Eigen::MatrixXd& calcDensityMatrixPlus, const Eigen::MatrixXd& calcDensityMatrixMinus/*, const Eigen::MatrixXd& Fplus, const Eigen::MatrixXd& Fminus*/);
		void InitFockMatrices(int iter, Eigen::MatrixXd& FockMatrixPlus, Eigen::MatrixXd& FockMatrixMinus) const;

	};

}
