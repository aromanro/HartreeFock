#include "ElectronicSpectrum.h"
#include "RestrictedHartreeFock.h"
#include "UnrestrictedHartreeFock.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace Spectral {

	SpectrumReference ElectronicSpectrum::captureReference(const HartreeFock::HartreeFockAlgorithm& hf)
	{
		const auto* mol = hf.integralsRepository.getMolecule();

		if (!mol || !hf.converged || hf.terminate || !std::isfinite(hf.GetTotalEnergy()) || hf.numberOfOrbitals <= 0)
			throw std::invalid_argument("Invalid HF reference");

		SpectrumReference ref;

		ref.energyHartree = hf.GetTotalEnergy();

		for (const auto& atom : mol->atoms)
			ref.geometry.push_back({ atom.Z, atom.position });

		const auto n = static_cast<std::size_t>(hf.numberOfOrbitals);

		auto copyMask = [n](std::vector<bool> mask, unsigned int expected)
			{
				if (mask.size() > n || std::count(mask.begin(), mask.end(), true) != expected)
					throw std::invalid_argument("Invalid occupation mask");

				mask.resize(n, false);

				return mask;
			};

		if (auto* r = dynamic_cast<const HartreeFock::RestrictedHartreeFock*>(&hf))
		{
			ref.type = SpectrumReference::Type::RHF;

			ref.occupiedAlpha = copyMask(r->occupied, r->nrOccupiedLevels);
			ref.occupiedBeta = ref.occupiedAlpha;
		}
		else if (auto* u = dynamic_cast<const HartreeFock::UnrestrictedHartreeFock*>(&hf))
		{
			ref.type = SpectrumReference::Type::UHF;

			ref.occupiedAlpha = copyMask(u->occupiedPlus, u->nrOccupiedLevelsPlus);
			ref.occupiedBeta = copyMask(u->occupiedMinus, u->nrOccupiedLevelsMinus);
		}
		else
			throw std::invalid_argument("Unsupported HF solver");

		return ref;
	}

}
