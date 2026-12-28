#pragma once

#include "IntegralsRepository.h"

namespace GaussianIntegrals {

	// A spin-orbital view of a restricted spatial block. The shared block
	// stays alive even if Compute was called with a temporary MO repository.
	class SpinOrbitalsElectronElectronIntegralsRepository
	{
	public:
		explicit SpinOrbitalsElectronElectronIntegralsRepository(int numOrbitals);
		SpinOrbitalsElectronElectronIntegralsRepository(int numOrbitals, IntegralsRepository& repository, const Eigen::MatrixXd& C);

		void Compute(IntegralsRepository& repository, const Eigen::MatrixXd& C);
		void Compute(MolecularOrbitalsIntegralsRepository& repository, const Eigen::MatrixXd& C);

		double operator()(unsigned int p, unsigned int q, unsigned int r, unsigned int s) const
		{
			if (!m_block)
				throw std::logic_error("Spin integrals have not been computed");
			if (p / 2 >= m_n || q / 2 >= m_n || r / 2 >= m_n || s / 2 >= m_n)
				throw std::out_of_range("Invalid spin orbital index");

			// <pq||rs> = (pr|qs) - (ps|qr), with interleaved spins.
			double value = 0.;
			if (p % 2 == r % 2 && q % 2 == s % 2)
				value = (*m_block)(p / 2, r / 2, q / 2, s / 2);
			if (p % 2 == s % 2 && q % 2 == r % 2)
				value -= (*m_block)(p / 2, s / 2, q / 2, r / 2);
			return value;
		}

	private:
		unsigned int m_n;
		std::shared_ptr<const MolecularOrbitalsIntegralsRepository::Block> m_block;
	};

}
