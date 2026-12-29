#pragma once

#include "RestrictedHartreeFock.h"
#include "SpinOrbitalsElectronElectronIntegralsRepository.h"
#include "ElectronicSpectrum.h"

#include <memory>
#include <utility>
#include <vector>

namespace HartreeFock {

	struct CISRoots;

	class MOPositionMatrices
	{
	public:
		Eigen::MatrixXd x;
		Eigen::MatrixXd y;
		Eigen::MatrixXd z;
	};

	class RestrictedConfigurationIInteractionSingles
	{
	public:
		RestrictedConfigurationIInteractionSingles(const RestrictedHartreeFock* hf = nullptr);
		virtual ~RestrictedConfigurationIInteractionSingles() = default;

		bool Init();

		std::vector<std::pair<int, int>> getSpatialExcitations() const;
		MOPositionMatrices getMOPositionMatrices() const;

		Eigen::MatrixXd getOccupiedVirtualPositionMatrix() const;
		CISRoots singletRoots(Spectral::ExcitationLimits limits);
		CISRoots tripletRoots(Spectral::ExcitationLimits limits);

		Spectral::ElectronicSpectrum getSingletCISSpectrum(Spectral::ExcitationLimits limits = {});
		Spectral::ElectronicSpectrum getSingletCISDSpectrum(Spectral::ExcitationLimits limits = {}); // CIS(D) energies, CIS dipoles
		double getSingletCISDEnergy(int root); // one positive parent root, including dark states

		Eigen::MatrixXd getSpinAdaptedSingletB();
		Eigen::MatrixXd getSpinAdaptedTripletB();

		struct TDHFModes
		{
			Eigen::VectorXd energies;
			Eigen::MatrixXd xPlusY;
			Eigen::MatrixXd xMinusY;
		};

		static TDHFModes solveSymmetricTDHF(const Eigen::MatrixXd& A, const Eigen::MatrixXd& B);

		Spectral::ElectronicSpectrum getSingletTDHFSpectrum(Spectral::ExcitationLimits limits = {});

		inline Eigen::MatrixXd getSpinOrbitalCISMatrix() const
		{
			const int numberOfUnoccupiedSpinOrbitals = numberOfSpinOrbitals - numberOfOccupiedSpinOrbitals;
			const int matSize = numberOfOccupiedSpinOrbitals * numberOfUnoccupiedSpinOrbitals;

			Eigen::MatrixXd H;
			H.resize(matSize, matSize);

			// TODO: can be optimized, as the matrix is symmetric
			int indi = 0;
			for (int i = 0; i < numberOfSpinOrbitals; ++i)
			{
				const int hi = i / 2;
				if (hi >= m_HartreeFock->occupied.size() || !m_HartreeFock->occupied[hi]) continue; // only occupied

				const int indibase = indi * numberOfUnoccupiedSpinOrbitals;

				int indj = 0;
				for (int j = 0; j < numberOfSpinOrbitals; ++j)
				{
					const int hj = j / 2;
					if (hj >= m_HartreeFock->occupied.size() || !m_HartreeFock->occupied[hj]) continue; // only occupied

					const int indjbase = indj * numberOfUnoccupiedSpinOrbitals;

					int inda = 0;
					for (int a = 0; a < numberOfSpinOrbitals; ++a)
					{
						const int ha = a / 2;
						if (ha < m_HartreeFock->occupied.size() && m_HartreeFock->occupied[ha]) continue; // only unoccupied

						const int ind1 = indibase + inda;

						int indb = 0;
						for (int b = 0; b < numberOfSpinOrbitals; ++b)
						{
							const int hb = b / 2;
							if (hb < m_HartreeFock->occupied.size() && m_HartreeFock->occupied[hb]) continue; // only unoccupied

							const int ind2 = indjbase + indb;
							H(ind1, ind2) = (*m_spinOrbitalBasisIntegrals)(a, j, i, b);

							if (delta(i, j)) H(ind1, ind2) += f(a, b);
							if (delta(a, b)) H(ind1, ind2) -= f(i, j);

							++indb;
						}
						++inda;
					}
					++indj;
				}
				++indi;
			}

			return H;
		}



		Eigen::MatrixXd getSpinAdaptedCISSinglet();

		Eigen::MatrixXd getSpinAdaptedCISTriplet();



		inline Eigen::MatrixXd getTDHFMatrix() const
		{
			Eigen::MatrixXd A = getSpinOrbitalCISMatrix();
			Eigen::MatrixXd B = getB();

			Eigen::MatrixXd TDHFm;

			const unsigned int matSize = static_cast<unsigned int>(2 * A.cols());
			TDHFm.resize(matSize, matSize);

			TDHFm.block(0, 0, A.rows(), A.cols()) = A;
			TDHFm.block(A.rows(), A.cols(), A.rows(), A.cols()) = -A;
			TDHFm.block(0, A.cols(), A.rows(), A.cols()) = B;
			TDHFm.block(A.rows(), 0, A.rows(), A.cols()) = -B;

			return TDHFm;
		}


		// obtain E^2 with this
		inline Eigen::MatrixXd getReducedTDHFMatrix() const
		{
			Eigen::MatrixXd A = getSpinOrbitalCISMatrix();
			Eigen::MatrixXd B = getB();

			return (A + B) * (A - B);
		}

	private:		
		// there is some common functionality with coupled cluster - move it in a common base class or member?
		enum class SpinChannel { Singlet, Triplet };

		auto spinAdaptedHamiltonian(const std::vector<std::pair<int, int>>& pairs, SpinChannel channel) const;
		CISRoots spinAdaptedRoots(Spectral::ExcitationLimits limits, SpinChannel channel);
		auto coupling(const std::vector<std::pair<int, int>>& pairs, SpinChannel channel) const;
		Spectral::ElectronicSpectrum buildSingletCISSpectrum(bool withDoubles, Spectral::ExcitationLimits limits, bool lastParentOnly = false);
		Eigen::MatrixXd getSpinAdaptedB(SpinChannel channel);

		static inline int delta(int i, int j)
		{
			return i == j ? 1 : 0;
		}

		inline Eigen::MatrixXd getSpinOrbitalFockMatrix(const Eigen::MatrixXd& core,
			const GaussianIntegrals::SpinOrbitalsElectronElectronIntegralsRepository& integrals) const
		{
			const int size = 2 * m_HartreeFock->numberOfOrbitals;
			Eigen::MatrixXd spinOrbitalFockMatrix(size, size);

			for (int p = 0; p < size; ++p)
			{
				const int hp = p / 2;

				for (int q = 0; q < size; ++q)
				{
					spinOrbitalFockMatrix(p, q) = (p % 2 == q % 2 ? 1 : 0) * core(hp, q / 2);
					for (int m = 0; m < size; ++m)
					{
						const int hm = m / 2;
						if (hm >= m_HartreeFock->occupied.size() || !m_HartreeFock->occupied[hm]) continue; // only occupied

						spinOrbitalFockMatrix(p, q) += integrals(p, m, q, m);
					}
				}
			}

			return spinOrbitalFockMatrix;
		}


		inline Eigen::MatrixXd getB() const
		{
			const int numberOfUnoccupiedSpinOrbitals = numberOfSpinOrbitals - numberOfOccupiedSpinOrbitals;
			const int matSize = numberOfOccupiedSpinOrbitals * numberOfUnoccupiedSpinOrbitals;

			Eigen::MatrixXd B;
			B.resize(matSize, matSize);

			// TODO: can be optimized, as the matrix is symmetric
			int indi = 0;
			for (int i = 0; i < numberOfSpinOrbitals; ++i)
			{
				const int hi = i / 2;
				if (hi >= m_HartreeFock->occupied.size() || !m_HartreeFock->occupied[hi]) continue; // only occupied

				const int indibase = indi * numberOfUnoccupiedSpinOrbitals;

				int indj = 0;
				for (int j = 0; j < numberOfSpinOrbitals; ++j)
				{
					const int hj = j / 2;
					if (hj >= m_HartreeFock->occupied.size() || !m_HartreeFock->occupied[hj]) continue; // only occupied

					const int indjbase = indj * numberOfUnoccupiedSpinOrbitals;

					int inda = 0;
					for (int a = 0; a < numberOfSpinOrbitals; ++a)
					{
						const int ha = a / 2;
						if (ha < m_HartreeFock->occupied.size() && m_HartreeFock->occupied[ha]) continue; // only unoccupied

						const int ind1 = indibase + inda;

						int indb = 0;
						for (int b = 0; b < numberOfSpinOrbitals; ++b)
						{
							const int hb = b / 2;
							if (hb < m_HartreeFock->occupied.size() && m_HartreeFock->occupied[hb]) continue; // only unoccupied

							const int ind2 = indjbase + indb;
							B(ind1, ind2) = (*m_spinOrbitalBasisIntegrals)(a, b, i, j);

							++indb;
						}
						++inda;
					}
					++indj;
				}
				++indi;
			}

			return B;
		}

		const RestrictedHartreeFock* m_HartreeFock;

		int numberOfSpinOrbitals;
		int numberOfOccupiedSpinOrbitals;


		std::unique_ptr<GaussianIntegrals::MolecularOrbitalsIntegralsRepository> m_molecularEEintegrals;
		std::unique_ptr<GaussianIntegrals::SpinOrbitalsElectronElectronIntegralsRepository> m_spinOrbitalBasisIntegrals;

		Eigen::MatrixXd f;
	};


}


