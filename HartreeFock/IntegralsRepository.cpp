#include "stdafx.h"
#include "IntegralsRepository.h"
#include "QuantumNumbers.h"

#include "BoysFunctions.h"

#include <limits>
#include <string>
#include <sstream>
#include <psapi.h>

namespace GaussianIntegrals {


	IntegralsRepository::IntegralsRepository(Systems::Molecule *molecule)
		: m_Molecule(molecule)
	{
	}

	void IntegralsRepository::Reset(Systems::Molecule* molecule)
	{
		ClearAllMaps();

		electronElectronIntegrals.reset();

		m_Molecule = molecule;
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

		//auto oit = overlapIntegralsMap.find(params);
		//assert(oit != overlapIntegralsMap.end());
		auto oit = momentIntegralsMap.find(params);
		assert(oit != momentIntegralsMap.end());

		// unfortunately it's not yet calculated
		GaussianKinetic kinetic(&gaussian1, &gaussian2, &oit->second);
		auto result = kineticIntegralsMap.insert(std::make_pair(params, kinetic));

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

		// calculate the integrals and that's about it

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
	
	double IntegralsRepository::getElectronElectron(const Orbitals::ContractedGaussianOrbital* orbital1, const Orbitals::ContractedGaussianOrbital* orbital2, const Orbitals::ContractedGaussianOrbital* orbital3, const Orbitals::ContractedGaussianOrbital* orbital4)
	{
		SwapOrbitals(&orbital1, &orbital2, &orbital3, &orbital4);

		assert(orbital1->angularMomentum >= orbital2->angularMomentum);
		assert(orbital3->angularMomentum >= orbital4->angularMomentum);
		assert(orbital1->angularMomentum + orbital2->angularMomentum >= orbital3->angularMomentum + orbital4->angularMomentum);
		
		const unsigned int L1 = orbital1->angularMomentum;
		const unsigned int L2 = orbital2->angularMomentum;
		const unsigned int L3 = orbital3->angularMomentum;
		const unsigned int L4 = orbital4->angularMomentum;

		const unsigned int maxL12 = L1 + L2;
		const unsigned int maxL34 = L3 + L4;

		// The packed AO sweep visits each unique quartet once. Release the
		// horizontal recurrence tensors as soon as its scalar value is stored.
		GaussianTwoElectrons contracted;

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
						const GaussianTwoElectrons& electronsVertical = getElectronElectronVerticalAndTransfer(&gaussian1, &gaussian2, &gaussian3, &gaussian4, swapped);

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
		// since we're swapping here only if L1 + L2 == L3 + L4,
		// the 'swapping' flag only takes care of the lower bounds
		if (orbital1->angularMomentum + orbital2->angularMomentum == orbital3->angularMomentum + orbital4->angularMomentum &&
		       (orbital1->ID < orbital3->ID || (orbital1->ID == orbital3->ID && orbital2->ID < orbital4->ID)))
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

	void IntegralsRepository::CalculateElectronElectronIntegrals(const std::atomic_bool* cancel)
	{
		electronElectronIntegrals.reset();
		if (cancel && *cancel) return;
		electronElectronIntegrals = std::make_shared<std::valarray<double>>(packedIntegralCount(m_Molecule->CountNumberOfContractedGaussians()));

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
