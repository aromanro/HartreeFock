#include "stdafx.h"
#include "IntegralsRepository.h"
#include "QuantumNumbers.h"

#include "BoysFunctions.h"

#include <cmath>
#include <limits>
#include <string>
#include <sstream>
#include <psapi.h>

namespace GaussianIntegrals {


	IntegralsRepository::IntegralsRepository(Systems::Molecule *molecule)
		: m_Molecule(molecule), highAngularMomentum(molecule && molecule->GetMaxAngularMomentum() >= 3)
	{
	}

	void IntegralsRepository::Reset(Systems::Molecule* molecule)
	{
		ClearAllMaps();

		electronElectronIntegrals.reset();

		m_Molecule = molecule;
		highAngularMomentum = molecule && molecule->GetMaxAngularMomentum() >= 3;
	}


	//************************************************************************************************************************************************************
	// OVERLAP integrals
	//************************************************************************************************************************************************************

	double IntegralsRepository::getOverlap(const Orbitals::GaussianOrbital& gaussian1, const Orbitals::GaussianOrbital& gaussian2, bool extendForKinetic)
	{
		assert(m_Molecule);
		
		const std::tuple<unsigned int, unsigned int, double, double> params(gaussian1.shellID, gaussian2.shellID, gaussian1.alpha, gaussian2.alpha);

		//auto it = overlapIntegralsMap.find(params);
		//if (overlapIntegralsMap.end() != it) return it->second.getOverlap(gaussian1.angularMomentum, gaussian2.angularMomentum);

		auto it = momentIntegralsMap.find(params);
		if (momentIntegralsMap.end() != it) return it->second.getOverlap(gaussian1.angularMomentum, gaussian2.angularMomentum);

		// unfortunately it's not yet calculated
		//GaussianOverlap overlap;
		//auto result = overlapIntegralsMap.insert(std::make_pair(params, overlap));
		GaussianMoment moment;
		auto result = momentIntegralsMap.insert(std::make_pair(params, moment));



		Orbitals::QuantumNumbers::QuantumNumbers maxQN1(0, 0, 0), maxQN2(0, 0, 0);

		// now find out the maximum quantum numbers

		Systems::AtomWithShells *a1 = nullptr;
		Systems::AtomWithShells *a2 = nullptr;

		for (auto &atom : m_Molecule->atoms)
		{
			if (atom.position == gaussian1.center) a1 = &atom;
			if (atom.position == gaussian2.center) a2 = &atom;

			if (a1 && a2) break;
		}

		assert(a1);
		assert(a2);

		// now find the max quantum numbers

		if (a1) a1->GetMaxQN(gaussian1.alpha, maxQN1);
		if (a2) a2->GetMaxQN(gaussian2.alpha, maxQN2);

		if (extendForKinetic)
		{
			// calculating the kinetic integrals needs +1 quantum numbers for overlap integrals
			++maxQN1.l;
			++maxQN1.m;
			++maxQN1.n;

			++maxQN2.n;		
			++maxQN2.l;
			++maxQN2.m;
		}

		// calculate the integrals and that's about it

		result.first->second.Reset(gaussian1.alpha, gaussian2.alpha, gaussian1.center, gaussian2.center, maxQN1, maxQN2);

		return result.first->second.getOverlap(gaussian1.angularMomentum, gaussian2.angularMomentum);
	}


	double IntegralsRepository::getOverlap(const Orbitals::ContractedGaussianOrbital& orbital1, const Orbitals::ContractedGaussianOrbital& orbital2, bool extendForKinetic)
	{
		double res = 0;
		
		for (auto &gaussian1 : orbital1.gaussianOrbitals)
			for (auto &gaussian2 : orbital2.gaussianOrbitals)
				res += gaussian1.normalizationFactor * gaussian2.normalizationFactor * gaussian1.coefficient * gaussian2.coefficient * getOverlap(gaussian1, gaussian2, extendForKinetic);

		return res;
	}



	//************************************************************************************************************************************************************
	// MOMENT integrals
	//************************************************************************************************************************************************************


	double IntegralsRepository::getMoment(const Orbitals::GaussianOrbital& gaussian1, const Orbitals::GaussianOrbital& gaussian2, bool momentX, bool momentY, bool momentZ)
	{
		assert(m_Molecule);

		const std::tuple<unsigned int, unsigned int, double, double> params(gaussian1.shellID, gaussian2.shellID, gaussian1.alpha, gaussian2.alpha);

		auto it = momentIntegralsMap.find(params);
		if (momentIntegralsMap.end() != it) return it->second.getMoment(gaussian1.angularMomentum, gaussian2.angularMomentum, momentX, momentY, momentZ);


		// unfortunately it's not yet calculated
		GaussianMoment moment;
		auto result = momentIntegralsMap.insert(std::make_pair(params, moment));

		Orbitals::QuantumNumbers::QuantumNumbers maxQN1(0, 0, 0);
		Orbitals::QuantumNumbers::QuantumNumbers maxQN2(0, 0, 0);

		// now find out the maximum quantum numbers

		Systems::AtomWithShells* a1 = nullptr;
		Systems::AtomWithShells* a2 = nullptr;

		for (auto& atom : m_Molecule->atoms)
		{
			if (atom.position == gaussian1.center) a1 = &atom;
			if (atom.position == gaussian2.center) a2 = &atom;

			if (a1 && a2) break;
		}

		assert(a1);
		assert(a2);

		// now find the max quantum numbers

		if (a1) a1->GetMaxQN(gaussian1.alpha, maxQN1);
		if (a2) a2->GetMaxQN(gaussian2.alpha, maxQN2);

		// calculate the integrals and that's about it

		result.first->second.Reset(gaussian1.alpha, gaussian2.alpha, gaussian1.center, gaussian2.center, maxQN1, maxQN2);

		return result.first->second.getMoment(gaussian1.angularMomentum, gaussian2.angularMomentum, momentX, momentY, momentZ);
	}


	double IntegralsRepository::getMoment(const Orbitals::ContractedGaussianOrbital& orbital1, const Orbitals::ContractedGaussianOrbital& orbital2, bool momentX, bool momentY, bool momentZ)
	{
		double res = 0;

		for (auto& gaussian1 : orbital1.gaussianOrbitals)
			for (auto& gaussian2 : orbital2.gaussianOrbitals)
				res += gaussian1.normalizationFactor * gaussian2.normalizationFactor * gaussian1.coefficient * gaussian2.coefficient * getMoment(gaussian1, gaussian2, momentX, momentY, momentZ);

		return res;
	}


	//************************************************************************************************************************************************************
	// KINETIC integrals
	//************************************************************************************************************************************************************


	double IntegralsRepository::getKinetic(const Orbitals::ContractedGaussianOrbital& orbital1, const Orbitals::ContractedGaussianOrbital& orbital2)
	{
		double res = 0;

		for (auto &gaussian1 : orbital1.gaussianOrbitals)
			for (auto &gaussian2 : orbital2.gaussianOrbitals)
				res += gaussian1.normalizationFactor * gaussian2.normalizationFactor * gaussian1.coefficient * gaussian2.coefficient * getKinetic(gaussian1, gaussian2);

		return res;
	}

	double IntegralsRepository::getKinetic(const Orbitals::GaussianOrbital& gaussian1, const Orbitals::GaussianOrbital& gaussian2)
	{
		assert(m_Molecule);

		const std::tuple<unsigned int, unsigned int, double, double> params(gaussian1.shellID, gaussian2.shellID, gaussian1.alpha, gaussian2.alpha);

		auto it = kineticIntegralsMap.find(params);
		if (kineticIntegralsMap.end() != it) return it->second.getKinetic(gaussian1.angularMomentum, gaussian2.angularMomentum);

		Orbitals::QuantumNumbers::QuantumNumbers maxQN1(0, 0, 0), maxQN2(0, 0, 0);

		// now find out the maximum quantum numbers

		Systems::AtomWithShells *a1 = nullptr;
		Systems::AtomWithShells *a2 = nullptr;

		for (auto &atom : m_Molecule->atoms)
		{
			if (atom.position == gaussian1.center) a1 = &atom;
			if (atom.position == gaussian2.center) a2 = &atom;

			if (a1 && a2) break;
		}

		assert(a1);
		assert(a2);

		// now find the max quantum numbers

		if (a1) a1->GetMaxQN(gaussian1.alpha, maxQN1);
		if (a2) a2->GetMaxQN(gaussian2.alpha, maxQN2);

		// A standalone kinetic operator may precede the overlap, or follow
		// a dipole calculation which cached only unshifted powers.
		auto& moment = momentIntegralsMap[params];
		if (moment.matrixX.rows() < maxQN1.l+2 || moment.matrixX.cols() < maxQN2.l+2 ||
			moment.matrixY.rows() < maxQN1.m+2 || moment.matrixY.cols() < maxQN2.m+2 ||
			moment.matrixZ.rows() < maxQN1.n+2 || moment.matrixZ.cols() < maxQN2.n+2)
			moment.Reset(gaussian1.alpha,gaussian2.alpha,gaussian1.center,gaussian2.center,
				{maxQN1.l+1,maxQN1.m+1,maxQN1.n+1},{maxQN2.l+1,maxQN2.m+1,maxQN2.n+1});
		auto result = kineticIntegralsMap.try_emplace(params,&gaussian1,&gaussian2,&moment);
		result.first->second.Reset(gaussian1.alpha, gaussian2.alpha, maxQN1, maxQN2);

		return result.first->second.getKinetic(gaussian1.angularMomentum, gaussian2.angularMomentum);
	}


	//************************************************************************************************************************************************************
	// NUCLEAR integrals
	//************************************************************************************************************************************************************


	double IntegralsRepository::getNuclear(const Systems::Atom& nucleus, const Orbitals::ContractedGaussianOrbital* orbital1, const Orbitals::ContractedGaussianOrbital* orbital2)
	{
		if (orbital1->angularMomentum < orbital2->angularMomentum ||
			(orbital1->angularMomentum == orbital2->angularMomentum && orbital1->ID > orbital2->ID)) std::swap(orbital1, orbital2);

		
		const ThreeOrbitalIndicesTuple params(nucleus.ID, orbital1->ID, orbital2->ID);
		auto it = nuclearIntegralsContractedMap.find(params);
		if (nuclearIntegralsContractedMap.end() != it) return it->second.getNuclear(orbital1->angularMomentum, orbital2->angularMomentum);
		
		const auto& center1 = orbital1->getCenter();
		const auto& center2 = orbital2->getCenter();

		Orbitals::QuantumNumbers::QuantumNumbers maxQN(0, 0, orbital1->angularMomentum + orbital2->angularMomentum);
	
		GaussianNuclear horizNuclear;
		auto result = nuclearIntegralsContractedMap.insert(std::make_pair(params, horizNuclear));
		result.first->second.matrixCalc = Eigen::MatrixXd::Zero(maxQN.GetTotalCanonicalIndex() + 1ULL, 1);

		
		for (auto &gaussian1 : orbital1->gaussianOrbitals)
			for (auto &gaussian2 : orbital2->gaussianOrbitals)
			{
				const GaussianNuclear& nuclear = getNuclearVertical(nucleus, gaussian1, gaussian2);

				double factor = gaussian1.normalizationFactor * gaussian2.normalizationFactor * gaussian1.coefficient * gaussian2.coefficient;

				for (int row = 0; row < result.first->second.matrixCalc.rows(); ++row)
					result.first->second.matrixCalc(row, 0) += factor * nuclear.matrixCalc(row, 0);
			}			

		result.first->second.HorizontalRecursion(center1-center2, orbital1->angularMomentum, orbital2->angularMomentum);

		return result.first->second.getNuclear(orbital1->angularMomentum, orbital2->angularMomentum);
	}


	const GaussianNuclear& IntegralsRepository::getNuclearVertical(const Systems::Atom& nucleus, const Orbitals::GaussianOrbital& gaussian1, const Orbitals::GaussianOrbital& gaussian2)
	{
		assert(m_Molecule);

		const std::tuple<unsigned int, unsigned int, unsigned int, double, double> params(nucleus.ID, gaussian1.shellID, gaussian2.shellID, gaussian1.alpha, gaussian2.alpha);
		auto it = nuclearVerticalIntegralsMap.find(params);
		if (nuclearVerticalIntegralsMap.end() != it) return it->second;

		// unfortunately it's not yet calculated
		GaussianNuclear nuclear;
		auto result = nuclearVerticalIntegralsMap.insert(std::make_pair(params, nuclear));

		// now find out the maximum quantum numbers

		Systems::AtomWithShells *a1 = nullptr;
		Systems::AtomWithShells *a2 = nullptr;

		for (auto &atom : m_Molecule->atoms)
		{
			if (atom.position == gaussian1.center) a1 = &atom;
			if (atom.position == gaussian2.center) a2 = &atom;

			if (a1 && a2) break;
		}

		assert(a1);
		assert(a2);

		// now find the max quantum numbers

		const unsigned int maxL1 = a1 ? a1->GetMaxAngularMomentum(gaussian1.alpha) : 0;
		const unsigned int maxL2 = a2 ? a2->GetMaxAngularMomentum(gaussian2.alpha) : 0;

		// calculate the integrals and that's about it

		result.first->second.Reset(this, gaussian1.alpha, gaussian2.alpha, nucleus.position, gaussian1.center, gaussian2.center, maxL1, maxL2, false);

		return result.first->second;
	}


	// **************************************************************************************************************************************************************
	// ELECTRON - ELECTRON from here
	// **************************************************************************************************************************************************************

	
	const BoysFunctions& IntegralsRepository::getBoysFunctions(unsigned int L, double T)
	{
		// NaN breaks the strict ordering of a floating-point map key.
		if (!(T >= 0.) || !std::isfinite(T) || L >= unsigned((std::numeric_limits<int>::max)()))
			throw std::invalid_argument("Invalid Boys function order or argument");
		auto& table = boysFunctions[T];
		// Derivatives can need higher orders at an argument already visited.
		if (table.functions.size() <= L) {
			unsigned int maxL = L + 1;
			if (m_Molecule) maxL = (std::max)(maxL, 4 * m_Molecule->GetMaxAngularMomentum() + 1);
			table.GenerateBoysFunctions(maxL, T);
		}
		return table;
	}	

	template<class Orb> void IntegralsRepository::SwapOrbitals(Orb **orb1, Orb **orb2, Orb **orb3, Orb **orb4)
	{
		assert(orb1);
		assert(orb2);
		assert(orb3);
		assert(orb4);

		assert(*orb1);
		assert(*orb2);
		assert(*orb3);
		assert(*orb4);

		// the calculation algorithm requires a certain order of angular momenta
		// the L1 >= L2, L3 >= L4 and L1 + L2 >= L3 + L4 are needed by the algorithm
		// this also ensures that symmetry is used to speed it up
		
		if ((*orb1)->angularMomentum < (*orb2)->angularMomentum || ((*orb1)->angularMomentum == (*orb2)->angularMomentum && (*orb1)->ID < (*orb2)->ID)) std::swap(*orb1, *orb2);
		if ((*orb3)->angularMomentum < (*orb4)->angularMomentum || ((*orb3)->angularMomentum == (*orb4)->angularMomentum && (*orb3)->ID < (*orb4)->ID)) std::swap(*orb3, *orb4);

		if ((*orb1)->angularMomentum + (*orb2)->angularMomentum < (*orb3)->angularMomentum + (*orb4)->angularMomentum ||
			((*orb1)->angularMomentum + (*orb2)->angularMomentum == (*orb3)->angularMomentum + (*orb4)->angularMomentum &&
			((*orb1)->ID < (*orb3)->ID || ((*orb1)->ID == (*orb3)->ID && (*orb2)->ID < (*orb4)->ID))))
		{
			std::swap(*orb1, *orb3);
			std::swap(*orb2, *orb4);
		}
	}
	
	// Input is in the recurrence order established by SwapOrbitals. Both the
	// scalar API and the packed sweep use the same contraction and recurrences.
	static void contractQuartet(IntegralsRepository& repository, GaussianTwoElectrons& contracted,
		const Orbitals::ContractedGaussianOrbital* orbital1, const Orbitals::ContractedGaussianOrbital* orbital2,
		const Orbitals::ContractedGaussianOrbital* orbital3, const Orbitals::ContractedGaussianOrbital* orbital4)
	{
		assert(orbital1->angularMomentum >= orbital2->angularMomentum);
		assert(orbital3->angularMomentum >= orbital4->angularMomentum);
		assert(orbital1->angularMomentum + orbital2->angularMomentum >= orbital3->angularMomentum + orbital4->angularMomentum);
		
		const unsigned int L1 = orbital1->angularMomentum;
		const unsigned int L2 = orbital2->angularMomentum;
		const unsigned int L3 = orbital3->angularMomentum;
		const unsigned int L4 = orbital4->angularMomentum;

		const unsigned int maxL12 = L1 + L2;
		const unsigned int maxL34 = L3 + L4;

		// set up a zero filled matrix for the range L1 -> L1 + L2 on columns and L3 -> L3 + L4 on rows, the same range as the result from vertical and electron transfer relations
		contracted.matrixCalc = Eigen::MatrixXd::Zero(Orbitals::QuantumNumbers::QuantumNumbers(0, 0, maxL12).GetTotalCanonicalIndex() - Orbitals::QuantumNumbers::QuantumNumbers(L1, 0, 0).GetTotalCanonicalIndex() + 1ULL, Orbitals::QuantumNumbers::QuantumNumbers(0, 0, maxL34).GetTotalCanonicalIndex() - Orbitals::QuantumNumbers::QuantumNumbers(L3, 0, 0).GetTotalCanonicalIndex() + 1ULL);

		// now contract the results from the above mentioned two relations, the horizontal relations can be applied on the contracted results

		for (const auto &gaussian1 : orbital1->gaussianOrbitals)		
			for (const auto &gaussian2 : orbital2->gaussianOrbitals)
				for (const auto &gaussian3 : orbital3->gaussianOrbitals)
					for (const auto &gaussian4 : orbital4->gaussianOrbitals)
					{
						const double factor = gaussian1.normalizationFactor * gaussian2.normalizationFactor *  gaussian3.normalizationFactor * gaussian4.normalizationFactor * 
												gaussian1.coefficient * gaussian2.coefficient * gaussian3.coefficient * gaussian4.coefficient;

						bool swapped;
						const GaussianTwoElectrons& electronsVertical = repository.getElectronElectronVerticalAndTransfer(&gaussian1, &gaussian2, &gaussian3, &gaussian4, swapped);

						if (swapped)
						{
							for (int i = 0; i < contracted.matrixCalc.rows(); ++i)
								for (int j = 0; j < contracted.matrixCalc.cols(); ++j)
									contracted.matrixCalc(i, j) += factor * electronsVertical.matrixCalc(j, i);
						}
						else
						{
							for (int i = 0; i < contracted.matrixCalc.rows(); ++i)
								for (int j = 0; j < contracted.matrixCalc.cols(); ++j)
									contracted.matrixCalc(i, j) += factor * electronsVertical.matrixCalc(i, j);
						}
					}

		// contracted.matrixCalc now holds the contraction of the results of vertical and electron transfer relations

		// now apply the two horizontal recurrence relations on it

		contracted.HorizontalRecursion1(orbital1->center - orbital2->center, orbital1->angularMomentum, orbital2->angularMomentum, orbital3->angularMomentum, orbital4->angularMomentum);
		contracted.HorizontalRecursion2(orbital3->center - orbital4->center, orbital1->angularMomentum, orbital2->angularMomentum, orbital3->angularMomentum, orbital4->angularMomentum);
	}

	double IntegralsRepository::getElectronElectron(const Orbitals::ContractedGaussianOrbital* orbital1, const Orbitals::ContractedGaussianOrbital* orbital2, const Orbitals::ContractedGaussianOrbital* orbital3, const Orbitals::ContractedGaussianOrbital* orbital4)
	{
		SwapOrbitals(&orbital1, &orbital2, &orbital3, &orbital4);
		GaussianTwoElectrons contracted;
		contractQuartet(*this, contracted, orbital1, orbital2, orbital3, orbital4);
		return contracted.getValue(orbital1->angularMomentum, orbital2->angularMomentum, orbital3->angularMomentum, orbital4->angularMomentum);
	}


	const GaussianTwoElectrons& IntegralsRepository::getElectronElectronVerticalAndTransfer(const Orbitals::GaussianOrbital* orbital1, const Orbitals::GaussianOrbital* orbital2, const Orbitals::GaussianOrbital* orbital3, const Orbitals::GaussianOrbital* orbital4, bool& swapped)
	{
		// the contracted gaussians were already swapped to have the angular momentum in order
		assert(orbital1->angularMomentum >= orbital2->angularMomentum);
		assert(orbital3->angularMomentum >= orbital4->angularMomentum);
		assert(orbital1->angularMomentum + orbital2->angularMomentum >= orbital3->angularMomentum + orbital4->angularMomentum);

		if (orbital1->angularMomentum == orbital2->angularMomentum && orbital1->ID < orbital2->ID) std::swap(orbital1, orbital2);
		if (orbital3->angularMomentum == orbital4->angularMomentum && orbital3->ID < orbital4->ID) std::swap(orbital3, orbital4);

		// the 'swapped' flag is needed to transpose the results matrix
		// the range is (L1 -> L1 + L2, s | L3 -> L3 + L4, s)
		// if 'swapped', it needs to be turned - by transposing - into:
		// (L3 -> L3 + L4, s | L1 -> L1 + L2, s)
		// Each electron transfer multiplies previous errors by p/q. With
		// a tight core s paired with a distant f, p/q can exceed 100000,
		// losing all precision in three transfers. Reverse such recurrences
		// even when that requires more transfers. For equal angular momenta
		// choose the smaller ratio, then break ties with the primitive IDs.
		const double p = orbital1->alpha + orbital2->alpha;
		const double q = orbital3->alpha + orbital4->alpha;
		const auto lab = orbital1->angularMomentum + orbital2->angularMomentum;
		const auto lcd = orbital3->angularMomentum + orbital4->angularMomentum;
		const bool byId = orbital1->ID < orbital3->ID || (orbital1->ID == orbital3->ID && orbital2->ID < orbital4->ID);
		// Preserve the established rounding order for lower-shell bases,
		// where tiny changes can select different open-shell SCF minima.
		const bool stabilize = highAngularMomentum && lcd >= 2 && p != q;
		if (lab == lcd ? (stabilize ? p > q : byId) : (stabilize && p > 8. * q))
		{
			std::swap(orbital1, orbital3);
			std::swap(orbital2, orbital4);
			swapped = true;
		}
		else swapped = false;

		const std::tuple<unsigned int, unsigned int, unsigned int, unsigned int, unsigned int, unsigned int, unsigned int, unsigned int, double, double, double, double> params(orbital1->shellID, orbital2->shellID, orbital3->shellID, orbital4->shellID,
																																											orbital1->angularMomentum, orbital2->angularMomentum, orbital3->angularMomentum, orbital4->angularMomentum, 																																											 
																																											orbital1->alpha, orbital2->alpha, orbital3->alpha, orbital4->alpha);
		const auto it = electronElectronIntegralsVerticalAndTransferMap.find(params);
		if (electronElectronIntegralsVerticalAndTransferMap.end() != it) return it->second;
		
		// unfortunately it's not yet calculated
		auto result = electronElectronIntegralsVerticalAndTransferMap.insert(std::make_pair(params, GaussianTwoElectrons()));

		result.first->second.Reset(this, orbital1->alpha, orbital2->alpha, orbital3->alpha, orbital4->alpha, 
			                             orbital1->center, orbital2->center, orbital3->center, orbital4->center, 
			                             orbital1->angularMomentum, orbital2->angularMomentum, orbital3->angularMomentum, orbital4->angularMomentum);

		return result.first->second;
	}


	





	inline void IntegralsRepository::CalculateElectronElectronIntegrals4(int i, int j, int k, long long int ij, const Orbitals::ContractedGaussianOrbital& orb1, const Orbitals::ContractedGaussianOrbital& orb2, const Orbitals::ContractedGaussianOrbital& orb3)
	{
		int l = 0;
		for (const auto& atom4 : m_Molecule->atoms)
			for (const auto& shell4 : atom4.shells)
			{
				for (const auto& orb4 : shell4.basisFunctions)
				{
					const long long int kl = GetTwoIndex(k, l);
					
					if (ij <= kl)
						(*electronElectronIntegrals)[GetElectronElectronIndex(i, j, k, l)] = getElectronElectron(&orb1, &orb2, &orb3, &orb4);

					if (++l > k) 
					{
						if (!useLotsOfMemory) ClearElectronElectronIntermediaries(); // if this is cleared, it more than doubles the execution time, but it uses a lot less memory

						return;
					}
				}

				if (!useLotsOfMemory) ClearElectronElectronIntermediaries(); // if this is cleared, it more than doubles the execution time, but it uses a lot less memory
			}
	}



	inline bool IntegralsRepository::CalculateElectronElectronIntegrals23(int i, const Orbitals::ContractedGaussianOrbital& orb1, const std::atomic_bool* cancel)
	{
		int j = 0;
		for (const auto& atom2 : m_Molecule->atoms)
			for (const auto& shell2 : atom2.shells)
				for (const auto& orb2 : shell2.basisFunctions)
				{
					const long long int ij = GetTwoIndex(i, j);

					int k = 0;
					for (const auto& atom3 : m_Molecule->atoms)
						for (const auto& shell3 : atom3.shells)
							for (const auto& orb3 : shell3.basisFunctions)
							{
								if (cancel && *cancel) return false;
								CalculateElectronElectronIntegrals4(i, j, k++, ij, orb1, orb2, orb3);
							}

					if (++j > i) return true;
				}
		return true;
	}



	void PrintMemoryInfo()
	{
		DWORD processID = GetProcessId(GetCurrentProcess());

		HANDLE hProcess;
		PROCESS_MEMORY_COUNTERS pmc;

		// Print information about the memory usage of the process.

		hProcess = OpenProcess(PROCESS_QUERY_INFORMATION |
			PROCESS_VM_READ,
			FALSE, processID);
		if (nullptr == hProcess)
			return;

		if (GetProcessMemoryInfo(hProcess, &pmc, sizeof(pmc)))
		{
			const double MB = 1024. * 1024.;

			std::ostringstream strm;
			strm << "Process ID: " << processID << "\n\tPeakWorkingSetSize: " << pmc.PeakWorkingSetSize / MB << "WorkingSetSize: " << pmc.WorkingSetSize / MB << "\n\tPagefileUsage: " << pmc.PagefileUsage / MB << "PeakPagefileUsage: " << pmc.PeakPagefileUsage / MB << std::ends;
			const std::string str = strm.str();

			AfxMessageBox(CString(str.c_str()));
		}

		CloseHandle(hProcess);
	}

	// One scalar per unordered pair of unordered AO pairs.
	static size_t packedIntegralCount(unsigned int orbitals)
	{
		const auto pairs = orbitals * (orbitals + 1ULL) / 2;
		constexpr size_t maxElements = (std::numeric_limits<size_t>::max)() / sizeof(double);
		if (pairs > 2 * maxElements / (pairs + 1))
			throw std::length_error("AO integral dimensions overflow");
		return static_cast<size_t>(pairs * (pairs + 1) / 2);
	}

	void IntegralsRepository::ShareElectronElectronIntegrals(const IntegralsRepository& source)
	{
		if (!source.m_Molecule || !source.electronElectronIntegrals ||
			source.electronElectronIntegrals->size() != packedIntegralCount(source.m_Molecule->CountNumberOfContractedGaussians()))
			throw std::invalid_argument("A completed AO integral table is required");
		if (this == &source) return;
		Reset(source.m_Molecule);
		electronElectronIntegrals = source.electronElectronIntegrals;
	}

	namespace {
		using AO = Orbitals::ContractedGaussianOrbital;

		// One contracted radial function and one angular momentum. An SP shell
		// becomes two groups. Never assume that the Cartesian components are
		// stored in canonical order, or that all contractions are identical.
		struct CartesianShell {
			struct Component {
				unsigned int ao, cartesian;
				double scale;
			};
			struct Pure {
				unsigned int ao;
				std::vector<Component> terms;
			};
			const AO* first;
			unsigned int angularMomentum, ID;
			std::vector<Component> components;
			std::vector<Pure> projected;

			bool matches(const AO& candidate, double& scale) const
			{
				const auto& ref = first->gaussianOrbitals;
				const auto& prim = candidate.gaussianOrbitals;
				if (candidate.angularMomentum != angularMomentum || !(first->center == candidate.center) ||
					ref.empty() || ref.size() != prim.size()) return false;

				// For fixed L the Cartesian double-factorial normalization
				// ratio is independent of the primitive exponent. Check every
				// primitive before taking that ratio outside the contraction.
				for (size_t t = 0; t < ref.size(); ++t) {
					const auto& a = ref[t];
					const auto& b = prim[t];
					if (a.alpha != b.alpha || a.coefficient != b.coefficient || !(a.center == b.center) ||
						a.shellID != b.shellID || a.angularMomentum != angularMomentum ||
						b.angularMomentum != angularMomentum || !(a.normalizationFactor > 0.)) return false;
					const double ratio = b.normalizationFactor / a.normalizationFactor;
					if (!(ratio > 0.) || !std::isfinite(ratio)) return false;
					if (!t) scale = ratio;
					else if (std::abs(ratio - scale) > 8. * std::numeric_limits<double>::epsilon() * scale)
						return false;
				}
				return true;
			}
		};

		std::vector<CartesianShell> cartesianShells(const Systems::Molecule& molecule)
		{
			std::vector<CartesianShell> groups;
			unsigned int index = 0;
			for (const auto& atom : molecule.atoms)
				for (const auto& shell : atom.shells) {
					const size_t start = groups.size();
					for (const auto& orbital : shell.basisFunctions) {
						double scale = 1.;
						if (groups.size() == start || !groups.back().matches(orbital, scale)) {
							groups.push_back({ &orbital, orbital.angularMomentum.AngularMomentum(), orbital.ID, {}, {} });
							scale = 1.;
						}
						groups.back().components.push_back({ index++, orbital.angularMomentum.GetCanonicalIndex(), scale });
					}
				}
			if (molecule.spherical) {
				// Fold component normalization into the sparse shell transform.
				// No Cartesian four-index table is allocated in spherical mode.
				const auto t = molecule.CartesianTransform();
				unsigned int column = 0;
				for (auto& g : groups) {
					if (g.components.size() != g.first->angularMomentum.NumOrbitals())
						throw std::invalid_argument("Inconsistent spherical shell primitives.");
					for (unsigned m = 0; m <= 2*g.angularMomentum; ++m, ++column) {
						auto& target = g.projected.emplace_back(CartesianShell::Pure{column,{}});
						for (auto term : g.components) {
							term.scale *= t(term.ao,column);
							if (term.scale != 0.) target.terms.push_back(term);
						}
						if (target.terms.empty()) throw std::invalid_argument("Missing spherical component.");
					}
				}
			}
			return groups;
		}
	}

	void IntegralsRepository::CalculateElectronElectronIntegrals(const std::atomic_bool* cancel)
	{
		electronElectronIntegrals.reset();
		if (cancel && *cancel) return;
		const auto n = m_Molecule->CountNumberOfContractedGaussians();
		auto table = std::make_shared<std::valarray<double>>(packedIntegralCount(n));

		// For large bases with f or higher shells, one recurrence produces
		// thousands of Cartesian integrals. Visit unordered pairs of unordered
		// shells, then pack the components using their original AO indices.
		if (m_Molecule->spherical || (n >= 80 && m_Molecule->GetMaxAngularMomentum() >= 3)) {
			const auto shells = cartesianShells(*m_Molecule);
			for (size_t i = 0; i < shells.size(); ++i) {
				for (size_t j = 0; j <= i; ++j)
					for (size_t k = 0; k <= i; ++k)
						for (size_t l = 0; l <= (k == i ? j : k); ++l) {
							if (cancel && *cancel) {
								ClearElectronElectronIntermediaries();
								boysFunctions.clear();
								return;
							}
							const auto *a = &shells[i], *b = &shells[j], *c = &shells[k], *d = &shells[l];
							SwapOrbitals(&a, &b, &c, &d);
							GaussianTwoElectrons block;
							contractQuartet(*this, block, a->first, b->first, c->first, d->first);
							ClearElectronElectronIntermediaries();
							if (m_Molecule->spherical) {
								for (const auto& p : a->projected)
									for (const auto& q : b->projected) {
										if (a == b && p.ao < q.ao) continue;
										const auto pq = GetTwoIndex(p.ao, q.ao);
										for (const auto& r : c->projected)
											for (const auto& s : d->projected) {
												if (c == d && r.ao < s.ao) continue;
												const auto rs = GetTwoIndex(r.ao, s.ao);
												if (a == c && b == d && pq < rs) continue;
												double value = 0.;
												for (const auto& x : p.terms) for (const auto& y : q.terms)
													for (const auto& z : r.terms) for (const auto& w : s.terms)
														value += block.tensor4Calc(x.cartesian, y.cartesian, z.cartesian, w.cartesian)
															* (x.scale * y.scale * z.scale * w.scale);
												(*table)[GetTwoIndex(pq, rs)] = value;
											}
									}
								continue;
							}
							for (const auto& x : a->components)
								for (const auto& y : b->components) {
									if (a == b && x.ao < y.ao) continue;
									const auto xy = GetTwoIndex(x.ao, y.ao);
									for (const auto& z : c->components)
										for (const auto& w : d->components) {
											if (c == d && z.ao < w.ao) continue;
											const auto zw = GetTwoIndex(z.ao, w.ao);
											if (a == c && b == d && xy < zw) continue;
											const double value = block.tensor4Calc(x.cartesian, y.cartesian, z.cartesian, w.cartesian);
											(*table)[GetTwoIndex(xy, zw)] = value * (x.scale * y.scale * z.scale * w.scale);
										}
								}
						}
				boysFunctions.clear();
			}
			// Publish only a fully populated table, including on cancellation.
			if (!cancel || !*cancel) electronElectronIntegrals = std::move(table);
			return;
		}

		electronElectronIntegrals = std::move(table);

		int i = 0;
		for (const auto& atom1 : m_Molecule->atoms)
			for (const auto& shell1 : atom1.shells)
			{
				for (const auto& orb1 : shell1.basisFunctions)
					if (!CalculateElectronElectronIntegrals23(i++, orb1, cancel))
					{
						// A partial table must never be used or shared by another state.
						electronElectronIntegrals.reset();
						ClearElectronElectronIntermediaries();
						boysFunctions.clear();
						return;
					}

				// Reuse primitive intermediates across Cartesian components of
				// this shell, then retire them before starting the next shell.
				ClearElectronElectronIntermediaries();
				boysFunctions.clear();
			}
	}

	IntegralsRepository::SpatialIntegrals IntegralsRepository::GetSpatialIntegrals() const
	{
		if (!electronElectronIntegrals || !electronElectronIntegrals->size())
			throw std::logic_error("A completed AO integral table is required");
		return SpatialIntegrals({electronElectronIntegrals, &(*electronElectronIntegrals)[0]});
	}

	IntegralsRepository::SpatialIntegrals IntegralsRepository::TransformSpatialIntegrals(const Eigen::MatrixXd& transform) const
	{
		MolecularOrbitalsIntegralsRepository repo(*this);
		repo.prepare(transform);
		return SpatialIntegrals({repo.m_block, repo.m_block->values.data()});
	}

	void MolecularOrbitalsIntegralsRepository::prepare(const Eigen::MatrixXd& C)
	{
		const auto n = C.rows();
		// Validate against the stored AO data even if the caller has since
		// changed the molecule or its basis.
		if (n <= 0 || n > (std::numeric_limits<int>::max)() || C.cols() != n || !C.allFinite() ||
			!m_repo.electronElectronIntegrals || m_repo.electronElectronIntegrals->size() != packedIntegralCount(static_cast<unsigned int>(n)))
			throw std::invalid_argument("Invalid AO integrals or MO coefficient matrix");
		if (m_rightCoefficients && (m_rightCoefficients->rows() != n ||
			m_rightCoefficients->cols() != n || !m_rightCoefficients->allFinite()))
			throw std::invalid_argument("Invalid right MO coefficient matrix");

		m_block = std::make_shared<Block>(m_repo, C, m_rightCoefficients.get());
	}

	MolecularOrbitalsIntegralsRepository::Block::Block(const IntegralsRepository& ao,
		const Eigen::MatrixXd& left, const Eigen::MatrixXd* right)
		: coefficients(left), n(static_cast<unsigned int>(left.rows())),
		  pairs(size_t(n) * (n + 1) / 2), mixed(right != nullptr)
	{
		// Apply the four one-index contractions two at a time. Each column
		// of half holds (mu nu|rs) for one unordered AO pair (mu,nu).
		if (pairs > values.max_size() / pairs)
			throw std::length_error("MO integral dimensions overflow");
		Eigen::MatrixXd half(pairs, pairs);
		Eigen::MatrixXd input(n, n), work(n, n), result(n, n);
		auto transformPair = [&](const Eigen::MatrixXd& C) {
			work.noalias() = input * C;
			result.noalias() = C.transpose() * work;
			if (!result.allFinite())
				throw std::runtime_error("Non-finite transformed electron repulsion integral");
		};

		size_t mn = 0;
		for (unsigned int mu = 0; mu < n; ++mu)
			for (unsigned int nu = 0; nu <= mu; ++nu, ++mn)
			{
				for (unsigned int k = 0; k < n; ++k)
					for (unsigned int l = 0; l <= k; ++l)
						input(k, l) = input(l, k) = ao.getElectronElectron(mu, nu, k, l);

				transformPair(right ? *right : left);
				size_t rs = 0;
				for (unsigned int r = 0; r < n; ++r)
					for (unsigned int s = 0; s <= r; ++s)
						half(rs++, mn) = 0.5 * (result(r, s) + result(s, r));
			}

		// Average roundoff across equivalent permutations before storing
		// one value. Only a same-spin (or restricted) block has pair symmetry.
		values.resize(mixed ? pairs * pairs : pairs * (pairs + 1) / 2);
		for (size_t rs = 0; rs < pairs; ++rs)
		{
			mn = 0;
			for (unsigned int mu = 0; mu < n; ++mu)
				for (unsigned int nu = 0; nu <= mu; ++nu)
					input(mu, nu) = input(nu, mu) = half(rs, mn++);

			transformPair(left);
			size_t pq = 0;
			for (unsigned int p = 0; p < n; ++p)
				for (unsigned int q = 0; q <= p; ++q, ++pq)
				{
					const double value = 0.5 * (result(p, q) + result(q, p));
					if (mixed)
						values[pq * pairs + rs] = value;
					else
					{
						auto& stored = values[IntegralsRepository::GetTwoIndex(pq, rs)];
						stored = pq < rs ? 0.5 * (stored + value) : value;
					}
				}
		}
	}

}
