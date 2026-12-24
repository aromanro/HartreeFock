#include "stdafx.h"
#include "RestrictedConfigurationIInteractionSingles.h"


namespace HartreeFock {

	RestrictedConfigurationIInteractionSingles::RestrictedConfigurationIInteractionSingles(RestrictedHartreeFock* hf)
		: m_HartreeFock(hf), numberOfSpinOrbitals(0), numberOfOccupiedSpinOrbitals(0)
	{		
	}

	bool RestrictedConfigurationIInteractionSingles::Init()
	{
		if (!m_HartreeFock) return false;

		// Build the entire replacement before releasing the previous state.
		auto molecular = std::make_unique<GaussianIntegrals::MolecularOrbitalsIntegralsRepository>(
			m_HartreeFock->integralsRepository);
		auto spin = std::make_unique<GaussianIntegrals::SpinOrbitalsElectronElectronIntegralsRepository>(
			m_HartreeFock->numberOfOrbitals);
		spin->Compute(*molecular, m_HartreeFock->C);
		const Eigen::MatrixXd core = m_HartreeFock->C.transpose() * m_HartreeFock->h * m_HartreeFock->C;
		auto fock = getSpinOrbitalFockMatrix(core, *spin);

		numberOfSpinOrbitals = 2 * m_HartreeFock->numberOfOrbitals;
		numberOfOccupiedSpinOrbitals = 2 * m_HartreeFock->nrOccupiedLevels;
		m_molecularEEintegrals = std::move(molecular);
		m_spinOrbitalBasisIntegrals = std::move(spin);
		f = std::move(fock);

		return true;
	}
}

