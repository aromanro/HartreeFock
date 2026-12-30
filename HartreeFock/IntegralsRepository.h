#pragma once

#include "MathUtils.h"
#include "GaussianOverlap.h"
#include "GaussianKinetic.h"
#include "GaussianNuclear.h"
#include "GaussianTwoElectrons.h"
#include "GaussianMoment.h"
#include "BoysFunctions.h"

#include <atomic>
#include <map>
#include <memory>
#include <stdexcept>
#include <vector>
#include <unordered_map>
#include <tuple>
#include <valarray>
#include <utility>

#include "Molecule.h"
#include "ContractedGaussianOrbital.h"

namespace GaussianIntegrals {

	// this one is here just to be able to use an unordered_map with a tuple of integers as a key
	template <typename... Tp> class TupleHash {
	public:
		size_t operator()(const std::tuple<Tp...>& t) const
		{
			size_t res = 1;
			std::apply([&res](auto&& ... args) {
				auto compute = [&res](const auto& x) {
					res = 31 * res + x;
				};

				(compute(std::forward<decltype(args)>(args)), ...);
				}, t);

			return res;
		}
	};

	using ThreeOrbitalIndicesTuple = std::tuple<unsigned int, unsigned int, unsigned int>;
	using ThreeOrbitalIndicesTupleHash = TupleHash<unsigned int, unsigned int, unsigned int>;

	class IntegralsRepository
	{
	public:
		IntegralsRepository(Systems::Molecule *molecule = nullptr);

		void Reset(Systems::Molecule* molecule = nullptr);

		const BoysFunctions& getBoysFunctions(unsigned int L, double T);


		double getOverlap(const Orbitals::ContractedGaussianOrbital& orbital1, const Orbitals::ContractedGaussianOrbital& orbital2, bool extendForKinetic = true);
		double getOverlap(const Orbitals::GaussianOrbital& gaussian1, const Orbitals::GaussianOrbital& gaussian2, bool extendForKinetic = true);

		double getMoment(const Orbitals::ContractedGaussianOrbital& orbital1, const Orbitals::ContractedGaussianOrbital& orbital2, bool momentX, bool momentY, bool momentZ);
		double getMoment(const Orbitals::GaussianOrbital& gaussian1, const Orbitals::GaussianOrbital& gaussian2, bool momentX, bool momentY, bool momentZ);

		double getMomentX(const Orbitals::GaussianOrbital& gaussian1, const Orbitals::GaussianOrbital& gaussian2)
		{
			return getMoment(gaussian1, gaussian2, true, false, false);
		}

		double getMomentY(const Orbitals::GaussianOrbital& gaussian1, const Orbitals::GaussianOrbital& gaussian2)
		{
			return getMoment(gaussian1, gaussian2, false, true, false);
		}

		double getMomentZ(const Orbitals::GaussianOrbital& gaussian1, const Orbitals::GaussianOrbital& gaussian2)
		{
			return getMoment(gaussian1, gaussian2, false, false, true);
		}

		double getMomentX(const Orbitals::ContractedGaussianOrbital& orbital1, const Orbitals::ContractedGaussianOrbital& orbital2)
		{
			return getMoment(orbital1, orbital2, true, false, false);
		}

		double getMomentY(const Orbitals::ContractedGaussianOrbital& orbital1, const Orbitals::ContractedGaussianOrbital& orbital2)
		{
			return getMoment(orbital1, orbital2, false, true, false);
		}

		double getMomentZ(const Orbitals::ContractedGaussianOrbital& orbital1, const Orbitals::ContractedGaussianOrbital& orbital2)
		{
			return getMoment(orbital1, orbital2, false, false, true);
		}


		double getKinetic(const Orbitals::ContractedGaussianOrbital& orbital1, const Orbitals::ContractedGaussianOrbital& orbital2);
		double getKinetic(const Orbitals::GaussianOrbital& gaussian1, const Orbitals::GaussianOrbital& gaussian2);


		double getNuclear(const Systems::Atom& atom, const Orbitals::ContractedGaussianOrbital* orbital1, const Orbitals::ContractedGaussianOrbital* orbital2);


		// Explicit orbital arguments refer to the raw Cartesian primitives
		// or contractions. Integer indices below refer to working AOs.
		double getElectronElectron(const Orbitals::ContractedGaussianOrbital* orbital1, const Orbitals::ContractedGaussianOrbital* orbital2, const Orbitals::ContractedGaussianOrbital* orbital3, const Orbitals::ContractedGaussianOrbital* orbital4);
		const GaussianTwoElectrons& getElectronElectronVerticalAndTransfer(const Orbitals::GaussianOrbital* orbital1, const Orbitals::GaussianOrbital* orbital2, const Orbitals::GaussianOrbital* orbital3, const Orbitals::GaussianOrbital* orbital4, bool& swapped);


		Systems::Molecule* getMolecule() const { return m_Molecule; }


		void ClearMatricesMaps() 
		{
			//overlapIntegralsMap.clear();
			momentIntegralsMap.clear();
			kineticIntegralsMap.clear();

			nuclearVerticalIntegralsMap.clear();
			nuclearIntegralsContractedMap.clear();
		}

		void ClearElectronElectronIntermediaries()
		{
			electronElectronIntegralsVerticalAndTransferMap.clear();
		}

		void ClearElectronElectronMaps()
		{
			ClearElectronElectronIntermediaries();
		}

		void ClearAllMaps()
		{
			ClearMatricesMaps();
			ClearElectronElectronMaps();
			boysFunctions.clear();
		}

		void CalculateElectronElectronIntegrals(const std::atomic_bool* cancel = nullptr);

		// Fixed-geometry SCF states can share the completed packed AO table.
		// Reset and recalculation detach this repository from the old table.
		void ShareElectronElectronIntegrals(const IntegralsRepository& source);

		inline double getElectronElectron(int orbital1, int orbital2, int orbital3, int orbital4) const
		{
			return (*electronElectronIntegrals)[GetElectronElectronIndex(orbital1, orbital2, orbital3, orbital4)];
		}

		// Read-only eightfold-packed spatial integrals. The aliasing pointer
		// keeps the original AO or transformed table alive without copying it.
		class SpatialIntegrals
		{
		public:
			SpatialIntegrals() = default;
			std::weak_ptr<const double> identity() const { return values; }
			double operator()(int i, int j, int k, int l) const
			{
				return values.get()[GetElectronElectronIndex(i, j, k, l)];
			}

		private:
			friend class IntegralsRepository;
			explicit SpatialIntegrals(std::shared_ptr<const double> data) : values(std::move(data)) {}
			std::shared_ptr<const double> values;
		};

		SpatialIntegrals GetSpatialIntegrals() const;
		SpatialIntegrals TransformSpatialIntegrals(const Eigen::MatrixXd& transform) const;

		void SetUseLotsOfMemory(bool useLots) { useLotsOfMemory = useLots; }
		bool UsesLotsOfMemory() const { return useLotsOfMemory; }

	private:
		friend class MolecularOrbitalsIntegralsRepository;
		const GaussianNuclear& getNuclearVertical(const Systems::Atom& atom, const Orbitals::GaussianOrbital& gaussian1, const Orbitals::GaussianOrbital& gaussian2);

		inline bool CalculateElectronElectronIntegrals23(int i, const Orbitals::ContractedGaussianOrbital& orb1, const std::atomic_bool* cancel);
		inline void CalculateElectronElectronIntegrals4(int i, int j, int k, long long int ij, const Orbitals::ContractedGaussianOrbital& orb1, const Orbitals::ContractedGaussianOrbital& orb2, const Orbitals::ContractedGaussianOrbital& orb3);

		inline static long long int GetTwoIndex(long long int i, long long int j)
		{
			return i < j ? j * (j + 1ULL) / 2 + i : i * (i + 1ULL) / 2 + j;
		}

		inline static long long int GetElectronElectronIndex(unsigned int ind1, unsigned int ind2, unsigned int ind3, unsigned int ind4)
		{
			long long int ind12 = GetTwoIndex(ind1, ind2);
			long long int ind34 = GetTwoIndex(ind3, ind4);

			return GetTwoIndex(ind12, ind34);
		}

		template<class Orb> static void SwapOrbitals(Orb** orb1, Orb** orb2, Orb** orb3, Orb** orb4);

		Systems::Molecule* m_Molecule;
		bool highAngularMomentum;

		std::map<double, BoysFunctions> boysFunctions;


		// the momentIntegralsMap replaces this, as it also computes overlap
		//std::map < std::tuple<unsigned int, unsigned int, double, double>, GaussianOverlap> overlapIntegralsMap;
		std::map<std::tuple<unsigned int, unsigned int, double, double>, GaussianMoment> momentIntegralsMap; // also contains the overlap, might replace the overlap map as well

		std::map<std::tuple<unsigned int, unsigned int, double, double>, GaussianKinetic> kineticIntegralsMap;

		std::map<std::tuple<unsigned int, unsigned int, unsigned int, double, double>, GaussianNuclear> nuclearVerticalIntegralsMap;
		std::unordered_map<ThreeOrbitalIndicesTuple, GaussianNuclear, ThreeOrbitalIndicesTupleHash> nuclearIntegralsContractedMap;

		std::map<std::tuple<unsigned int, unsigned int, unsigned int, unsigned int, unsigned int, unsigned int, unsigned int, unsigned int, double, double, double, double>, GaussianTwoElectrons> electronElectronIntegralsVerticalAndTransferMap;
		std::shared_ptr<std::valarray<double>> electronElectronIntegrals;

		bool useLotsOfMemory = true;
	};


	// Transform one fixed pair of coefficient sets on first use. Copies of
	// a prepared repository share the immutable spatial integrals.
	class MolecularOrbitalsIntegralsRepository
	{
	public:
		explicit MolecularOrbitalsIntegralsRepository(const IntegralsRepository& repository)
			: m_repo(repository) {}

		// In (pq|rs), the optional second matrix transforms r and s only.
		// Keep a snapshot since the transform is deferred until the first lookup.
		MolecularOrbitalsIntegralsRepository(const IntegralsRepository& repository,
			const Eigen::MatrixXd& rightCoefficients)
			: m_repo(repository), m_rightCoefficients(std::make_shared<const Eigen::MatrixXd>(rightCoefficients)) {}

		double getElectronElectron(unsigned int p, unsigned int q, unsigned int r, unsigned int s, const Eigen::MatrixXd& C)
		{
			if (!m_block) prepare(C);
			if (p >= m_block->n || q >= m_block->n || r >= m_block->n || s >= m_block->n)
				throw std::out_of_range("Invalid molecular orbital index");
			return (*m_block)(p, q, r, s);
		}

		bool matchesRestricted(const IntegralsRepository& repository, const Eigen::MatrixXd& C) const
		{
			return &m_repo == &repository && !m_rightCoefficients && m_block &&
				C.rows() == m_block->n && C.cols() == m_block->n && m_block->coefficients == C;
		}

	private:
		friend class SpinOrbitalsElectronElectronIntegralsRepository;
		friend class IntegralsRepository;
		struct Block
		{
			Block(const IntegralsRepository& ao, const Eigen::MatrixXd& left, const Eigen::MatrixXd* right);

			double operator()(unsigned int p, unsigned int q, unsigned int r, unsigned int s) const
			{
				const auto pq = IntegralsRepository::GetTwoIndex(p, q);
				const auto rs = IntegralsRepository::GetTwoIndex(r, s);
				// For alpha/beta integrals exchanging whole pairs changes the spin block.
				return values[mixed ? pq * pairs + rs : IntegralsRepository::GetTwoIndex(pq, rs)];
			}

			const Eigen::MatrixXd coefficients;
			const unsigned int n;
			const size_t pairs;
			const bool mixed;
			std::vector<double> values;
		};

		void prepare(const Eigen::MatrixXd& C);
		const IntegralsRepository& m_repo;
		std::shared_ptr<const Eigen::MatrixXd> m_rightCoefficients;
		std::shared_ptr<const Block> m_block;
	};

}
