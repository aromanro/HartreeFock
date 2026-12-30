#include "stdafx.h"
#include "RestrictedHartreeFock.h"
#include "Constants.h"
#include <algorithm>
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

	double RestrictedHartreeFock::RetryMolecular(Stability& stability)
	{
		const auto& atoms = integralsRepository.getMolecule()->atoms;
		const bool diatomic = atoms.size() == 2;
		const int n = atoms.front().CountNumberOfContractedGaussians(integralsRepository.getMolecule()->spherical);
		const int m = numberOfOrbitals - n;
		constexpr double target = .1;
		const auto cross = overlapMatrix.matrix.topRightCorner(n, m);
		const double overlap = cross.norm();
		const bool weak = diatomic && overlap > 0. && overlap < target;
		const bool neutral = diatomic && atoms[0].Z != atoms[1].Z &&
			atoms[0].Z + atoms[1].Z == 2 * nrOccupiedLevels &&
			atoms[0].Z <= 2u * n && atoms[1].Z <= 2u * m && overlap > 0.;
		if (C.cols() < nrOccupiedLevels || nrOccupiedLevels == numberOfOrbitals) return totalEnergy;
		if (diatomic && !weak && !neutral) return totalEnergy;
		if (!diatomic && (!UseDIIS || maxDIISiterations <= 0)) return totalEnergy;

		// Recompute on the last determinant. Its reported energy can still
		// contain a DIIS extrapolation or use a damped input density.
		double residual = 0.;
		auto determinantEnergy = [&]() {
			const auto occ = SCFOccupied(C.leftCols(nrOccupiedLevels));
			const Eigen::MatrixXd d = 2. * occ * occ.transpose();
			Eigen::MatrixXd f;
			BuildSCFFock(maxDIISiterations, d, f);
			if (!diatomic) residual = SCFError(d, f).norm();
			return nuclearRepulsionEnergy + .5 * d.cwiseProduct(f + SCFCore()).sum();
		};
		double bound = determinantEnergy();
		if (!std::isfinite(bound) || terminate) return totalEnergy;

		auto retry = [&]() {
			InitSCFDensity(DensityMatrix, orthogonalDensity);
			startFromDensity = true;
			const double trial = CalculateReference(&stability, true);
			if (converged) {
				converged = false;
				const double physical = determinantEnergy();
				converged = !terminate && physical <= bound + energyConvergenceDIIS &&
					physical < stability.lowestSaddle && trial < stability.lowestSaddle &&
					std::abs(physical - trial) <= energyConvergenceDIIS;
			}
			return totalEnergy;
		};

		if (!diatomic) {
			// A nearly converged plain iteration can stall after its DIIS
			// window closes. Refine the last determinant with a fresh history.
			if (!(residual < 1.e-4)) return totalEnergy;
			const auto occ = C.leftCols(nrOccupiedLevels);
			DensityMatrix = 2. * occ * occ.transpose();
			return retry();
		}

		if (weak) {
			// At dissociation the interatomic overlap can be too small to
			// resolve bonding and antibonding combinations. Boost only the
			// interatomic block in the initial Huckel matrix.
			Eigen::MatrixXd guess = overlapMatrix.matrix;
			guess.topRightCorner(n, m) *= target / overlap;
			guess.bottomLeftCorner(m, n) = guess.topRightCorner(n, m).transpose();
			for (int i = 0; i < numberOfOrbitals; ++i)
				for (int j = 0; j < numberOfOrbitals; ++j)
					guess(i, j) *= .5 * (h(i, i) + h(j, j));
			if (scfBasis) guess = (scfBasis->X.transpose() * guess * scfBasis->X).eval();

			Eigen::MatrixXd ao;
			Eigen::VectorXd levels;
			DiagonalizeSCF(guess, levels, ao);
			DensityMatrix = 2. * ao.leftCols(nrOccupiedLevels) * ao.leftCols(nrOccupiedLevels).transpose();
			retry();
			if (converged || terminate || !neutral) return totalEnergy;
			const double last = determinantEnergy();
			if (!std::isfinite(last) || terminate) return totalEnergy;
			bound = (std::min)(bound, last);
		}

		// A heteronuclear guess can keep transferring charge between the
		// two centers. Start with neutral fragments in the Lowdin basis.
		// A small directional splitting selects complementary orbitals
		// along the bond when the atomic shells are nearly degenerate.
		const Eigen::MatrixXd core = Vt * h * V;
		const Eigen::MatrixXd coupling = cross / overlap;
		const double shift = atoms[0].Z < atoms[1].Z ? .01 : -.01;
		Eigen::MatrixXd d = Eigen::MatrixXd::Zero(numberOfOrbitals, numberOfOrbitals);
		const bool odd = atoms[0].Z % 2 != 0;
		auto fragment = [&](int i, int size, int pairs, const Eigen::MatrixXd& split) {
			const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(core.block(i, i, size, size) + split);
			if (es.info() != Eigen::Success) throw std::runtime_error("RHF fragment diagonalization failed");
			const auto occ = es.eigenvectors().leftCols(pairs);
			auto block = d.block(i, i, size, size);
			block = 2. * occ * occ.transpose();
			Eigen::VectorXd single;
			if (odd) {
				single = es.eigenvectors().col(pairs);
				block += single * single.transpose();
			}
			return single;
		};
		const auto a = fragment(0, n, atoms[0].Z / 2, -shift * coupling * coupling.transpose());
		const auto b = fragment(n, m, atoms[1].Z / 2, shift * coupling.transpose() * coupling);
		if (odd) {
			// Pair the two singly occupied orbitals into one doubly occupied
			// bonding combination. The guess remains an RHF determinant.
			d.topRightCorner(n, m) = (a.dot(coupling * b) > 0. ? 1. : -1.) * a * b.transpose();
			d.bottomLeftCorner(m, n) = d.topRightCorner(n, m).transpose();
		}
		DensityMatrix = V * d * Vt;
		return retry();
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
		// In the ordinary AO iteration scfERI identifies the packed table
		// validated at initialization. Keep the general transform for other
		// bases, tracked occupations and small calculations.
		const Eigen::Index n = numberOfOrbitals, o = nrOccupiedLevels, v = n - o;
		if (n < 96 || !inited || scfBasis || tracker.active() || !o || v <= 0 ||
			occupied.size() != nrOccupiedLevels || !std::all_of(occupied.begin(), occupied.end(), [](bool x) { return x; }) ||
			overlapMatrix.matrix.rows() != n || C.rows() != n || C.cols() != n || !C.allFinite() ||
			eigenvals.size() != n || !eigenvals.allFinite() || !std::is_sorted(eigenvals.data(), eigenvals.data() + n))
			return VisitMp2Amplitudes({});

		mp2Energy = 0.;
		if (terminate) return 0.;
		const auto ao = integralsRepository.GetSpatialIntegrals();
		if (ao.identity().lock() != scfERI.identity().lock()) return VisitMp2Amplitudes({});

		// Only (ia|jb) is needed. Transform the occupied index first in
		// each pair, then all virtual partners together. With p unordered
		// AO pairs and q = o*v < p/2 this stores p*q + q*q doubles instead
		// of p*p + p*(p+1)/2 in the full restricted transform.
		const Eigen::Index p = n * (n + 1) / 2, q = o * v;
		Eigen::MatrixXd half(q, p), input(n, n), work(n, o);
		auto transformPair = [&](double* column) {
			Eigen::Map<Eigen::MatrixXd> block(column, v, o);
			work.noalias() = input * C.leftCols(o);
			block.noalias() = C.rightCols(v).transpose() * work;
			if (!block.allFinite())
				throw std::runtime_error("Non-finite transformed electron repulsion integral");
		};

		Eigen::Index mn = 0;
		for (int mu = 0; mu < n; ++mu)
			for (int nu = 0; nu <= mu; ++nu, ++mn)
			{
				if (terminate) return 0.;
				for (int k = 0; k < n; ++k)
					for (int l = 0; l <= k; ++l)
						input(k, l) = input(l, k) = ao(mu, nu, k, l);
				transformPair(half.col(mn).data());
			}

		Eigen::MatrixXd eri(q, q);
		for (Eigen::Index jb = 0; jb < q; ++jb)
		{
			if (terminate) return 0.;
			mn = 0;
			for (int mu = 0; mu < n; ++mu)
				for (int nu = 0; nu <= mu; ++nu)
					input(mu, nu) = input(nu, mu) = half(jb, mn++);
			transformPair(eri.col(jb).data());
			// Average the two equivalent pair orderings as in the full transform.
			for (Eigen::Index ia = 0; ia < jb; ++ia)
				eri(ia, jb) = eri(jb, ia) = .5 * (eri(ia, jb) + eri(jb, ia));
		}

		return VisitMp2Amplitudes({}, 1.e-8, [&](int i, int a, int j, int b) {
			return eri(i * v + a - o, j * v + b - o);
		});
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
			const int numBasisFunctions = integralsRepository.getMolecule()->atoms[i].CountNumberOfContractedGaussians(integralsRepository.getMolecule()->spherical);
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
