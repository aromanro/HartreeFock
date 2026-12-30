#include "stdafx.h"
#include "UnrestrictedHartreeFock.h"
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>


namespace HartreeFock {


	UnrestrictedHartreeFock::UnrestrictedHartreeFock(int iterations)
		: HartreeFockAlgorithm(iterations), nrOccupiedLevelsPlus(0), nrOccupiedLevelsMinus(0), addAsymmetry(true), asymmetry(0.1)
	{
	}


	UnrestrictedHartreeFock::~UnrestrictedHartreeFock()
	{
	}

	void UnrestrictedHartreeFock::Init(Systems::Molecule* molecule)
	{
		// must be done before the overlap changes
		if (inited && converged && !trackerPlus.active())
		{
			convergedDensityPlus = OrthogonalizedDensity(DensityMatrixPlus);
			convergedDensityMinus = OrthogonalizedDensity(DensityMatrixMinus);
		}

		trackerPlus = {};
		trackerMinus = {};
		inited = converged = false;
		const auto n = molecule->CountNumberOfContractedGaussians();
		const auto electrons = molecule->ElectronsNumber();
		if (!electrons || electrons > 2 * n || molecule->alphaElectrons > n || molecule->betaElectrons > n)
			throw std::invalid_argument("Invalid UHF electron count for the selected basis.");

		HartreeFockAlgorithm::Init(molecule);
		if (!inited) return;
		diisPlus.Clear();
		diisMinus.Clear();


		DensityMatrixPlus = Eigen::MatrixXd::Zero(h.rows(), h.cols());
		DensityMatrixMinus = Eigen::MatrixXd::Zero(h.rows(), h.cols());

		occupiedPlus.resize(0);
		occupiedMinus.resize(0);

		nrOccupiedLevelsMinus = electrons / 2;
		nrOccupiedLevelsPlus = electrons - nrOccupiedLevelsMinus;

		if (molecule->alphaElectrons > 0 || molecule->betaElectrons > 0)
		{
			nrOccupiedLevelsPlus = molecule->alphaElectrons;
			nrOccupiedLevelsMinus = molecule->betaElectrons;
		}


		occupiedPlus.resize(nrOccupiedLevelsPlus, true);
		occupiedMinus.resize(nrOccupiedLevelsMinus, true);

		Eigen::MatrixXd plus;
		Eigen::MatrixXd minus;
		startFromDensity = reuseDensity && RestoreDensity(convergedDensityPlus, nrOccupiedLevelsPlus, plus)
			&& RestoreDensity(convergedDensityMinus, nrOccupiedLevelsMinus, minus)
			// a spin symmetric density would never leave the symmetric solution,
			// so keep using the asymmetric guess until the symmetry breaks
			&& !(addAsymmetry && (plus - minus).norm() < 1E-3);

		if (startFromDensity)
		{
			DensityMatrixPlus = plus;
			DensityMatrixMinus = minus;
		}
		InitSCFDensity(DensityMatrixPlus, orthogonalDensityPlus);
		InitSCFDensity(DensityMatrixMinus, orthogonalDensityMinus);
	}


	void UnrestrictedHartreeFock::StartFromOccupied(const Eigen::MatrixXd& alphaOcc,
		const Eigen::MatrixXd& betaOcc, OccupationTracking method)
	{
		if (!inited) throw std::logic_error("Initialize UHF before installing a target occupation");
		// Validate both spin channels before committing either one.
		const auto up = SCFOccupied(alphaOcc);
		const auto down = SCFOccupied(betaOcc);
		OccupationTracker plus(up, SCFMetric(), nrOccupiedLevelsPlus, method);
		OccupationTracker minus(down, SCFMetric(), nrOccupiedLevelsMinus, method);
		if (scfBasis)
		{
			orthogonalDensityPlus = up * up.transpose();
			orthogonalDensityMinus = down * down.transpose();
		}
		trackerPlus = std::move(plus);
		trackerMinus = std::move(minus);
		DensityMatrixPlus = alphaOcc * alphaOcc.transpose();
		DensityMatrixMinus = betaOcc * betaOcc.transpose();
		startFromDensity = true;
		diisPlus.Clear();
		diisMinus.Clear();
		converged = false;
		totalEnergy = std::numeric_limits<double>::infinity();
		HOMOEnergy = mp2Energy = lastErrorEst = 0.;
	}

	bool UnrestrictedHartreeFock::DIISStep(int iter, Eigen::MatrixXd& FockMatrixPlus, Eigen::MatrixXd& FockMatrixMinus)
	{
		ProjectAtomicFock(iter, FockMatrixPlus);
		ProjectAtomicFock(iter, FockMatrixMinus);
		bool UsedDIIS = false;

		if (UseDIIS && iter && iter < maxDIISiterations)
		{
			const Eigen::MatrixXd errorMatrixPlus = SCFError(SCFDensityPlus(), FockMatrixPlus);
			const Eigen::MatrixXd errorMatrixMinus = SCFError(SCFDensityMinus(), FockMatrixMinus);

			// On a fresh UHF guess the two spin channels may still be
			// separating. Coupling them too early can lock in a higher
			// state. Reserve the last part of the window for a joint fit.
			const bool extend = ExtendDIIS(iter) && (startFromDensity || iter >= RefinementStart());
			const bool joint = trackerPlus.active() || extend;
			const auto n = h.rows();
			// Never combine separate-spin histories with stacked spin blocks.
			if (!diisPlus.values.empty() && diisPlus.values.back().rows() != (joint ? 2 * n : n))
			{
				diisPlus.Clear();
				diisMinus.Clear();
			}
			if (joint)
			{
				// Independent DIIS fits can pair incompatible spin densities,
				// particularly for tracked states and slowly relaxing open shells.
				Eigen::MatrixXd fock(2 * n, n), error(2 * n, n);
				fock << FockMatrixPlus, FockMatrixMinus;
				if (scfBasis) error << errorMatrixPlus, errorMatrixMinus;
				else error << Vt * errorMatrixPlus * V, Vt * errorMatrixMinus * V;
				if (!diisPlus.AddValueAndError(fock, error, extend)) return false;
				lastErrorEst = diisPlus.Estimate(fock, true);
				FockMatrixPlus = fock.topRows(n);
				FockMatrixMinus = fock.bottomRows(n);
				return true;
			}

			diisPlus.AddValueAndError(FockMatrixPlus, errorMatrixPlus);
			if (diisMinus.AddValueAndError(FockMatrixMinus, errorMatrixMinus))
			{
				// use DIIS

				lastErrorEst = diisMinus.Estimate(FockMatrixMinus) + diisPlus.Estimate(FockMatrixPlus);
				UsedDIIS = true;
			}
		}
		else lastErrorEst = 0;

		return UsedDIIS;
	}


	double UnrestrictedHartreeFock::Step(int iter)
	{
		// *****************************************************************************************************************

		// the Fock matrices
		Eigen::MatrixXd FockMatrixPlus;
		Eigen::MatrixXd FockMatrixMinus;

		if (iter == 0)
		{
			diisPlus.Clear();
			diisMinus.Clear();
		}
		InitFockMatrices(iter, FockMatrixPlus, FockMatrixMinus);

		// will be used for DIIS

		const bool UsedDIIS = DIISStep(iter, FockMatrixPlus, FockMatrixMinus);
		
		// ***************************************************************************************************************************

		// solve the Pople-Nesbet–Berthier equations

		const auto up = DiagonalizeSCF(FockMatrixPlus, eigenvalsplus, Cplus);
		const auto down = DiagonalizeSCF(FockMatrixMinus, eigenvalsminus, Cminus);
		if (trackerPlus.active())
		{
			occupiedPlus = trackerPlus.select(up, SCFMetric());
			occupiedMinus = trackerMinus.select(down, SCFMetric());
		}

		// normalize them - in some rare cases it seems to help
		//NormalizeC(Cplus, occupiedPlus);
		//NormalizeC(Cminus, occupiedMinus);

		//***************************************************************************************************************

		// calculate the density matrices

		Eigen::MatrixXd newDensityMatrixPlus = Eigen::MatrixXd::Zero(h.rows(), h.cols());
		Eigen::MatrixXd newDensityMatrixMinus = Eigen::MatrixXd::Zero(h.rows(), h.cols());

		for (int i = 0; i < h.rows(); ++i)
			for (int j = 0; j < h.cols(); ++j)
			{
				for (unsigned int vec = 0; vec < occupiedPlus.size(); ++vec) // only eigenstates that are occupied 
					if (occupiedPlus[vec]) newDensityMatrixPlus(i, j) += up(i, vec) * up(j, vec);

				for (unsigned int vec = 0; vec < occupiedMinus.size(); ++vec) // only eigenstates that are occupied 
					if (occupiedMinus[vec]) newDensityMatrixMinus(i, j) += down(i, vec) * down(j, vec);
			}

		//**************************************************************************************************************

		CalculateEnergy(eigenvalsplus, eigenvalsminus, newDensityMatrixPlus, newDensityMatrixMinus/*, Fplus, Fminus*/);

		TRACE("Step: %d Energy: %f\n", iter, totalEnergy);

		// Measure each spin separately so opposing changes cannot cancel.
		const bool mix = iter != 0 && !UsedDIIS;
		return std::sqrt(UpdateSCFDensity(newDensityMatrixPlus, mix, DensityMatrixPlus, orthogonalDensityPlus)
			+ UpdateSCFDensity(newDensityMatrixMinus, mix, DensityMatrixMinus, orthogonalDensityMinus));
	}

	void UnrestrictedHartreeFock::InitFockMatrices(int iter, Eigen::MatrixXd& FockMatrixPlus, Eigen::MatrixXd& FockMatrixMinus) const
	{
		if (iter == 0 && !startFromDensity)
		{
			FockMatrixMinus = InitialSCFFock();
			FockMatrixPlus = addAsymmetry ? InitialSCFFock(asymmetry) : FockMatrixMinus;
		}
		else
			BuildSCFFock(iter, SCFDensityPlus(), FockMatrixPlus, &SCFDensityMinus(), &FockMatrixMinus);
	}


	void UnrestrictedHartreeFock::CalculateEnergy(const Eigen::VectorXd& eigenvalsPlus, const Eigen::VectorXd& eigenvalsMinus, const Eigen::MatrixXd& calcDensityMatrixPlus, const Eigen::MatrixXd& calcDensityMatrixMinus/*, const Eigen::MatrixXd& Fplus, const Eigen::MatrixXd& Fminus*/)
	{
		const auto& core = SCFCore();
		totalEnergy = 0;

		// simply adding energy levels does not work, because of over counting interaction		

		// ************************************************************************************
		// this is simpler but gives the same results as the one below!!!!!!!!

		for (int i = 1; i < h.rows(); ++i)
			for (int j = 0; j < i; ++j)
				totalEnergy += (calcDensityMatrixPlus(i, j) + calcDensityMatrixMinus(i, j)) * core(j, i);

		// only the values below the diagonal were added
		// *2 to have the sum of all elements except those on diagonal
		totalEnergy *= 2.;

		// now add the diagonal elements, too
		for (int i = 0; i < h.rows(); ++i) totalEnergy += (calcDensityMatrixPlus(i, i) + calcDensityMatrixMinus(i, i)) * core(i, i);


		// Empty spin channels contribute neither energy nor a spurious zero HOMO.
		HOMOEnergy = -std::numeric_limits<double>::infinity();
		auto addOccupied = [&](const std::vector<bool>& mask, const Eigen::VectorXd& energies)
		{
			for (unsigned int level = 0; level < mask.size(); ++level)
				if (mask[level])
				{
					totalEnergy += energies(level);
					HOMOEnergy = (std::max)(HOMOEnergy, energies(level));
				}
		};
		addOccupied(occupiedPlus, eigenvalsPlus);
		addOccupied(occupiedMinus, eigenvalsMinus);

		// ***************************************************************************************

		/*
		for (int i = 0; i < h.rows(); ++i)
			for (int j = 0; j < h.cols(); ++j)
				totalEnergy += (calcDensityMatrixPlus(i, j) + calcDensityMatrixMinus(i, j)) * core(j, i);


		for (unsigned int i = 0; i < h.rows(); ++i)
			for (unsigned int j = 0; j < h.cols(); ++j)
				totalEnergy += calcDensityMatrixPlus(i, j) * Fplus(i, j) + calcDensityMatrixMinus(i, j) * Fminus(i, j);
				*/
				// *******************************************************************************************


		totalEnergy /= 2.;

		totalEnergy += nuclearRepulsionEnergy/* + nuclearElectricFieldEnergy*/;
	}

    double UnrestrictedHartreeFock::CalculateMp2Energy()
    {
        return VisitMp2Amplitudes({});
    }

	double UnrestrictedHartreeFock::VisitMp2Amplitudes(
		const std::function<void(bool, bool, int, int, int, int, double)>& emit,
		double minimumGap,
		const std::function<double(bool, int, int, bool, int, int)>& moIntegrals) const
    {
        if (!std::isfinite(minimumGap) || minimumGap < 0.)
            throw std::invalid_argument("Invalid MP2 minimum denominator");

        // Separate caches are essential: their keys contain orbital indices,
        // not coefficients. Reusing an alpha cache for beta integrals is wrong.
        GaussianIntegrals::MolecularOrbitalsIntegralsRepository aa(integralsRepository),
            bb(integralsRepository), ab(integralsRepository, Cminus);
        auto integral = [&](bool up, int p, int q, bool tau, int r, int s) {
            if (moIntegrals) return moIntegrals(up,p,q,tau,r,s);
            if (up && tau) return aa.getElectronElectron(p,q,r,s,Cplus);
            if (!up && !tau) return bb.getElectronElectron(p,q,r,s,Cminus);
            return ab.getElectronElectron(p,q,r,s,Cplus); // only alpha/beta is emitted
        };
        double energy = 0.;
        for (int block=0; block<3; ++block) {
            const bool up=block!=1, tau=block==0;
            const auto& occ1=up?occupiedPlus:occupiedMinus;
            const auto& occ2=tau?occupiedPlus:occupiedMinus;
            const auto& eps1=up?eigenvalsplus:eigenvalsminus;
            const auto& eps2=tau?eigenvalsplus:eigenvalsminus;
            const auto occupied=[](const auto& occ,int i) { return i<int(occ.size()) && occ[i]; };
            for (int i=0;i<numberOfOrbitals;++i) if (occupied(occ1,i))
                for (int j=0;j<numberOfOrbitals;++j) if (occupied(occ2,j) && (up!=tau || i<j))
                    for (int a=0;a<numberOfOrbitals;++a) if (!occupied(occ1,a))
                        for (int b=0;b<numberOfOrbitals;++b) if (!occupied(occ2,b) && (up!=tau || a<b)) {
                            if (terminate) return 0.;
                            const double denominator=eps1(i)+eps2(j)-eps1(a)-eps2(b);
                            if (!std::isfinite(denominator) || denominator>=-minimumGap)
                                throw std::runtime_error("UHF MP2 occupied-virtual denominator is too small or inverted");
                            double coupling=integral(up,i,a,tau,j,b);
                            if (up==tau) coupling-=integral(up,i,b,tau,j,a);
                            const double amplitude=coupling/denominator;
                            if (!std::isfinite(amplitude)) throw std::runtime_error("Non-finite UHF MP2 amplitude");
                            energy+=coupling*amplitude;
                            if (emit) emit(up,tau,i,j,a,b,amplitude);
                        }
        }
        if (terminate) return 0.;
        if (!std::isfinite(energy)) throw std::runtime_error("Non-finite UHF MP2 energy");
        return energy;
    }

	double UnrestrictedHartreeFock::VisitMp2Amplitudes(
		const std::function<void(bool, bool, int, int, int, int, double)>& emit,
		double minimumGap,
		const std::function<double(bool, int, int, bool, int, int)>& moIntegrals)
	{
		if (!std::isfinite(minimumGap) || minimumGap < 0.)
			throw std::invalid_argument("Invalid MP2 minimum denominator");

		mp2Energy = 0.;

		mp2Energy = std::as_const(*this).VisitMp2Amplitudes(
			emit, minimumGap, moIntegrals);

		return mp2Energy;
	}


	double UnrestrictedHartreeFock::CalculateAtomicCharge(int atom) const
	{
		if (!integralsRepository.getMolecule() || integralsRepository.getMolecule()->atoms.size() <= atom) return 0;

		double result = integralsRepository.getMolecule()->atoms[atom].Z;

		int orbLowLimit = 0;
		int orbHighLimit = 0;
		for (int i = 0; i < integralsRepository.getMolecule()->atoms.size(); ++i)
		{
			const int numBasisFunctions = integralsRepository.getMolecule()->atoms[i].CountNumberOfContractedGaussians(integralsRepository.getMolecule()->spherical);
			if (i == atom)
			{
				orbHighLimit = orbLowLimit + numBasisFunctions;
				break;
			}
			orbLowLimit += numBasisFunctions;
		}

		// this is not so efficient, being done for each atom if needed instead of once for all atoms, but it's ok
		const Eigen::MatrixXd DSPlus = DensityMatrixPlus * overlapMatrix.matrix;
		const Eigen::MatrixXd DSMinus = DensityMatrixMinus * overlapMatrix.matrix;

		for (int i = orbLowLimit; i < orbHighLimit; ++i)
			result -= DSPlus(i, i) + DSMinus(i, i);

		return result;
	}


	Vector3D<double> UnrestrictedHartreeFock::GetMoment() const
	{
		Vector3D moment(GetNuclearMoment());

		const unsigned long long int sz = DensityMatrixPlus.cols();

		for (unsigned int i = 0; i < sz; ++i)
			for (unsigned int j = 0; j < sz; ++j)
			{
				const double dval = DensityMatrixPlus(i, j) + DensityMatrixMinus(i, j);
				moment.X -= dval * momentMatrix.matrix(i, j);
				moment.Y -= dval * momentMatrix.matrixY(i, j);
				moment.Z -= dval * momentMatrix.matrixZ(i, j);
			}

		return moment;
	}

}