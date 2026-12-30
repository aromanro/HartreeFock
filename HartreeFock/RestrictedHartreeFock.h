#pragma once
#include "HartreeFockAlgorithm.h"
#include "OccupationTracking.h"
#include "DIIS.h"

#include <list>
#include <functional>

namespace HartreeFock {


	class RestrictedHartreeFock :
		public HartreeFockAlgorithm
	{
		friend class Test;
		friend class HartreeFockAlgorithm;
	public:
		Eigen::MatrixXd DensityMatrix;

		//Eigen::MatrixXd LastMOFockMatrix;

		unsigned int nrOccupiedLevels;

		// After an overlap-tracked step the mask covers all orbitals, including holes.
		std::vector<bool> occupied;

		// results that might be needed in the end, after the last step
		Eigen::VectorXd eigenvals;
		Eigen::MatrixXd C; // eigenvectors in AO basis


		RestrictedHartreeFock(int iterations = 3000);
		virtual ~RestrictedHartreeFock();
		
		void Init(Systems::Molecule* molecule) override;

		// Call after Init with S-orthonormal occupied columns. Each selected spatial orbital is doubly occupied.
		void StartFromOccupied(const Eigen::MatrixXd& occ,
			OccupationTracking method = OccupationTracking::IMOM);

		bool DIISStep(int iter, Eigen::MatrixXd& FockMatrix);
		double Step(int iter) override;

        double CalculateMp2Energy() override;
        // Same RHF MP2 contraction as CalculateMp2Energy, optionally exposing
        // t(i,j,a,b)=(ia|jb)/(eps_i+eps_j-eps_a-eps_b) to correlated clients.
        // A supplied integral accessor can reuse an already transformed MO array.
        double VisitMp2Amplitudes(const std::function<void(int,int,int,int,double)>& emit,
            double minimumGap = 1e-8,
            const std::function<double(int,int,int,int)>& moIntegrals = {});
        double VisitMp2Amplitudes(const std::function<void(int,int,int,int,double)>& emit,
            double minimumGap = 1e-8,
            const std::function<double(int,int,int,int)>& moIntegrals = {}) const;
		double CalculateAtomicCharge(int atom) const override;
		Vector3D<double> GetMoment() const override;

	protected:
		bool TracksOccupations() const override { return tracker.active(); }

		double RetryMolecular(Stability& stability);
		DIIS<Eigen::MatrixXd> diis;

		Eigen::MatrixXd convergedDensity; // the last one, in the orthonormal basis
		Eigen::MatrixXd orthogonalDensity;
		const Eigen::MatrixXd& SCFDensity() const { return scfBasis ? orthogonalDensity : DensityMatrix; }
		OccupationTracker tracker;

		void CalculateEnergy(const Eigen::VectorXd& eigenvals, const Eigen::MatrixXd& calcDensityMatrix/*, Eigen::MatrixXd& F*/);
		void InitFockMatrix(int iter, Eigen::MatrixXd& FockMatrix) const;
	};

}
