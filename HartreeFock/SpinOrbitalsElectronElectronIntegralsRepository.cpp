#include "stdafx.h"
#include "SpinOrbitalsElectronElectronIntegralsRepository.h"

namespace GaussianIntegrals {

	SpinOrbitalsElectronElectronIntegralsRepository::SpinOrbitalsElectronElectronIntegralsRepository(int numOrbitals)
		: m_n(numOrbitals)
	{
		if (numOrbitals <= 0)
			throw std::invalid_argument("Invalid number of spatial orbitals");
	}

	SpinOrbitalsElectronElectronIntegralsRepository::SpinOrbitalsElectronElectronIntegralsRepository(int numOrbitals, IntegralsRepository& repository, const Eigen::MatrixXd& C)
		: SpinOrbitalsElectronElectronIntegralsRepository(numOrbitals)
	{
		Compute(repository, C);
	}

	void SpinOrbitalsElectronElectronIntegralsRepository::Compute(IntegralsRepository& repository, const Eigen::MatrixXd& C)
	{
		MolecularOrbitalsIntegralsRepository molecular(repository);
		Compute(molecular, C);
	}

	void SpinOrbitalsElectronElectronIntegralsRepository::Compute(MolecularOrbitalsIntegralsRepository& repository, const Eigen::MatrixXd& C)
	{
		if (repository.m_rightCoefficients || C.rows() != m_n || C.cols() != m_n)
			throw std::invalid_argument("Expected restricted orbital coefficients of the configured size");
		if (!repository.m_block || repository.m_block->coefficients != C)
			repository.prepare(C);
		m_block = repository.m_block;
	}

}
