#include "stdafx.h"
#include "RestrictedHartreeFock.h"
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace HartreeFock {


	RestrictedHartreeFock::RestrictedHartreeFock(int iterations)
		: HartreeFockAlgorithm(iterations), nrOccupiedLevels(0)
	{
	}


	RestrictedHartreeFock::~RestrictedHartreeFock()
	{
	}


	void RestrictedHartreeFock::Init(Systems::Molecule* molecule)
	{
		// must be done before the overlap changes
		if (inited && converged && !tracker.active()) convergedDensity = OrthogonalizedDensity(DensityMatrix);
		tracker = {};

		inited = converged = false;
		const auto electrons = molecule->ElectronsNumber();
		if (electrons % 2 || molecule->alphaElectrons != molecule->betaElectrons)
			throw std::invalid_argument("RHF requires equal alpha and beta electron counts. Use UHF for an open shell.");
		if (!electrons || electrons / 2 > molecule->CountNumberOfContractedGaussians())
			throw std::invalid_argument("Invalid RHF electron count for the selected basis.");

		HartreeFockAlgorithm::Init(molecule);
		if (!inited) return;
		diis.Clear();

		DensityMatrix = Eigen::MatrixXd::Zero(h.rows(), h.cols());

		occupied.resize(0); // just in case it was resized before
		nrOccupiedLevels = electrons / 2;

		occupied.resize(nrOccupiedLevels, true);

		startFromDensity = reuseDensity && RestoreDensity(convergedDensity, 2. * nrOccupiedLevels, DensityMatrix);
		InitSCFDensity(DensityMatrix, orthogonalDensity);
	}

	void RestrictedHartreeFock::StartFromOccupied(const Eigen::MatrixXd& occ, OccupationTracking method)
	{
		if (!inited) throw std::logic_error("Initialize RHF before installing a target occupation");
		const auto columns = SCFOccupied(occ);
		tracker = OccupationTracker(columns, SCFMetric(), nrOccupiedLevels, method);
		if (scfBasis) orthogonalDensity = 2. * columns * columns.transpose();
		DensityMatrix = 2. * occ * occ.transpose();
		startFromDensity = true;
		diis.Clear();
		converged = false;
		totalEnergy = std::numeric_limits<double>::infinity();
		HOMOEnergy = mp2Energy = lastErrorEst = 0.;
	}

	bool RestrictedHartreeFock::DIISStep(int iter, Eigen::MatrixXd& FockMatrix)
	{
		ProjectAtomicFock(iter, FockMatrix);
		bool UsedDIIS = false;

		if (UseDIIS && iter && iter < maxDIISiterations)
		{
			// the density matrix should commute with the Fock matrix. The difference is the error.
			// another variant could be to subtract from the current Fock matrix the previous one to get an error estimate
			const Eigen::MatrixXd errorMatrix = SCFError(SCFDensity(), FockMatrix);

			const bool extend = ExtendDIIS(iter);
			// A cold Huckel start can cycle between occupations. Try the
			// core guess once within this solve, preserving any supplied density.
			if (extend && iter == 2 * slowSCF && !startFromDensity && initGuess > 0. && lastErrorEst > 1.e-4)
			{
				diis.Clear();
				FockMatrix = SCFCore();
				return true;
			}

			if (diis.AddValueAndError(FockMatrix, errorMatrix, extend))
			{
				// Density restarts can begin very close to a flat stationary
				// point. Scale tiny DIIS residuals against the unit constraint.
				lastErrorEst = diis.Estimate(FockMatrix, startFromDensity || extend);
				
				UsedDIIS = true;
			}
		}
		else lastErrorEst = 0;

		return UsedDIIS;
	}


	double RestrictedHartreeFock::Step(int iter)
	{
		// *****************************************************************************************************************

		// the Fock matrix
		Eigen::MatrixXd FockMatrix;

		if (iter == 0) diis.Clear();
		InitFockMatrix(iter, FockMatrix);

		// will be used for DIIS

		const bool UsedDIIS = DIISStep(iter, FockMatrix);

		// ***************************************************************************************************************************

		// Solve the Roothaan-Hall equation F C = S C e. Write C = X C'
		// with X^T S X = I, so (X^T F X) C' = C' e.
		// In the AO iteration we use X = S^-1/2 at diagonalization.
		// In the Cholesky basis we already built X^T F X and can form
		// the next density directly from C'. C always remains in AOs.
		const auto columns = DiagonalizeSCF(FockMatrix, eigenvals, C);
		if (tracker.active()) occupied = tracker.select(columns, SCFMetric());

		// normalize it - in some rare cases it seems to help
		//NormalizeC(C, occupied);

		//***************************************************************************************************************

		// calculate the density matrix

		Eigen::MatrixXd newDensityMatrix = Eigen::MatrixXd::Zero(h.rows(), h.cols());

		for (int i = 0; i < h.rows(); ++i)
			for (int j = 0; j < h.cols(); ++j)
				for (unsigned int vec = 0; vec < occupied.size(); ++vec) // only eigenstates that are occupied 
					if (occupied[vec]) newDensityMatrix(i, j) += 2. * columns(i, vec) * columns(j, vec); // 2 is for the number of electrons in the eigenstate, it's the restricted Hartree-Fock


		//**************************************************************************************************************

		CalculateEnergy(eigenvals, newDensityMatrix/*, FockMatrix*/);

		TRACE("Step: %d Energy: %f\n", iter, totalEnergy);

		// Never damp the first step against an empty density.
		return std::sqrt(UpdateSCFDensity(newDensityMatrix, iter != 0 && !UsedDIIS,
			DensityMatrix, orthogonalDensity));
	}

	void RestrictedHartreeFock::InitFockMatrix(int iter, Eigen::MatrixXd& FockMatrix) const
	{
		if (iter == 0 && !startFromDensity) FockMatrix = InitialSCFFock();
		else BuildSCFFock(iter, SCFDensity(), FockMatrix);

		// let's be sure it's symmetric
		FockMatrix = ((FockMatrix + FockMatrix.transpose()) * 0.5).eval();
	}

	void RestrictedHartreeFock::CalculateEnergy(const Eigen::VectorXd& eigenvalues, const Eigen::MatrixXd& calcDensityMatrix/*, Eigen::MatrixXd& F*/)
	{
		const auto& core = SCFCore();

		totalEnergy = 0;

		// simply adding energy levels does not work, because of over counting interaction energy

		for (int i = 1; i < h.rows(); ++i)
			for (int j = 0; j < i; ++j)
				totalEnergy += calcDensityMatrix(i, j) * core(j, i);

		// only the values below the diagonal were added
		// *2 to have the sum of all elements except those on diagonal
		totalEnergy *= 2.;

		// now add the diagonal elements, too
		for (int i = 0; i < h.rows(); ++i) totalEnergy += calcDensityMatrix(i, i) * core(i, i);

		totalEnergy *= 0.5;

		HOMOEnergy = -std::numeric_limits<double>::infinity();
		for (unsigned int level = 0; level < occupied.size(); ++level)
			if (occupied[level])
			{
				totalEnergy += eigenvalues(level);
				HOMOEnergy = (std::max)(HOMOEnergy, eigenvalues(level));
			}

		// the above is equivalent with this commented code, but since we already have eigenvalues for F calculated, we can get rid of the matrix addition to obtain H
/*
		Eigen::MatrixXd H = h + F;

		for (int i = 0; i < H.rows(); ++i)
			for (int j = 0; j < H.cols(); ++j)
				totalEnergy += calcDensityMatrix(i, j) * H(j, i);

		totalEnergy /= 2.;
*/

		totalEnergy += nuclearRepulsionEnergy/* + nuclearElectricFieldEnergy*/;
	}

	double RestrictedHartreeFock::CalculateMp2Energy()
    {
        return VisitMp2Amplitudes({});
    }

    double RestrictedHartreeFock::VisitMp2Amplitudes(
        const std::function<void(int,int,int,int,double)>& emit, double minimumGap,
        const std::function<double(int,int,int,int)>& moIntegrals)
    {
        if (!std::isfinite(minimumGap) || minimumGap < 0.)
            throw std::invalid_argument("Invalid MP2 minimum denominator");
        mp2Energy = 0.;
        return mp2Energy = std::as_const(*this).VisitMp2Amplitudes(emit, minimumGap, moIntegrals);
    }

    double RestrictedHartreeFock::VisitMp2Amplitudes(
        const std::function<void(int,int,int,int,double)>& emit, double minimumGap,
        const std::function<double(int,int,int,int)>& moIntegrals) const
    {
        if (!std::isfinite(minimumGap) || minimumGap < 0.)
            throw std::invalid_argument("Invalid MP2 minimum denominator");
        double energy = 0.;

		GaussianIntegrals::MolecularOrbitalsIntegralsRepository MP2repo(integralsRepository);

		for (int i = 0; i < numberOfOrbitals; ++i)
		{
			if (i >= occupied.size() || !occupied[i]) continue; // only occupied

			for (int j = 0; j < numberOfOrbitals; ++j)
			{
				if (j >= occupied.size() || !occupied[j]) continue; // only occupied

				for (int a = 0; a < numberOfOrbitals; ++a)
				{
					if (a < occupied.size() && occupied[a]) continue; // only unoccupied

					for (int b = 0; b < numberOfOrbitals; ++b)
					{
						if (b < occupied.size() && occupied[b]) continue;  // only unoccupied

						if (terminate) return 0.;
						const double Esumdif = eigenvals(i) + eigenvals(j) - eigenvals(a) - eigenvals(b);
						if (!std::isfinite(Esumdif) || Esumdif >= -minimumGap)
							throw std::runtime_error("RHF MP2 occupied-virtual denominator is too small or inverted");
						const double eeiajb = moIntegrals ? moIntegrals(i,a,j,b) : MP2repo.getElectronElectron(i, a, j, b, C);
						const double eeibja = moIntegrals ? moIntegrals(i,b,j,a) : MP2repo.getElectronElectron(i, b, j, a, C);
						const double amplitude = eeiajb / Esumdif;
						if (!std::isfinite(amplitude)) throw std::runtime_error("Non-finite RHF MP2 amplitude");
						energy += amplitude * (2. * eeiajb - eeibja);
						if (emit) emit(i,j,a,b,amplitude);
					}
				}
			}
		}

		if (terminate) return 0.;
		if (!std::isfinite(energy)) throw std::runtime_error("Non-finite RHF MP2 energy");
		return energy;
	}


	double RestrictedHartreeFock::CalculateAtomicCharge(int atom) const
	{
		if (!integralsRepository.getMolecule() || integralsRepository.getMolecule()->atoms.size() <= atom) return 0;

		double result = integralsRepository.getMolecule()->atoms[atom].Z;

		int orbLowLimit = 0;
		int orbHighLimit = 0;
		for (int i = 0; i < integralsRepository.getMolecule()->atoms.size(); ++i)
		{
			const int numBasisFunctions = integralsRepository.getMolecule()->atoms[i].CountNumberOfContractedGaussians();
			if (i == atom) 
			{
				orbHighLimit = orbLowLimit + numBasisFunctions;
				break;
			}			
			orbLowLimit += numBasisFunctions;
		}

		// this is not so efficient, being done for each atom if needed instead of once for all atoms, but it's ok
		const Eigen::MatrixXd DS = DensityMatrix * overlapMatrix.matrix;

		for (int i = orbLowLimit; i < orbHighLimit; ++i)
			result -= DS(i, i);

		return result;
	}

	Vector3D<double> RestrictedHartreeFock::GetMoment() const
	{
		Vector3D<double> moment = GetNuclearMoment();
		
		const unsigned long long int sz = DensityMatrix.cols();

		for (unsigned int i = 0; i < sz; ++i)
			for (unsigned int j = 0; j < sz; ++j)
			{
				const double dval = DensityMatrix(i, j);
				moment.X -= dval * momentMatrix.matrix(i, j);
				moment.Y -= dval * momentMatrix.matrixY(i, j);
				moment.Z -= dval * momentMatrix.matrixZ(i, j);
			}
		
		return moment;
	}


}
