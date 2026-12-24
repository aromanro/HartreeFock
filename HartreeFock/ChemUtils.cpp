#include "stdafx.h"
#include "ChemUtils.h"

#include <cassert>
#include <iterator>
#include <stdexcept>

namespace Chemistry {

	const char* ChemUtils::atoms[] = {
		"H", "He",
		"Li", "Be", "B", "C", "N", "O", "F", "Ne",
		"Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar",
		"K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "As", "Se", "Br", "Kr",
		"Rb", "Sr", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn", "Sb", "Te", "I", "Xe",
		"Cs", "Ba", "La"
	};

	// Ground-state number of unpaired electrons (2S = alpha - beta) following Hund's rule
	const unsigned int ChemUtils::unpairedElectrons[] = {
		1, 0,                                                       // H - He
		1, 0, 1, 2, 3, 2, 1, 0,                                     // Li - Ne
		1, 0, 1, 2, 3, 2, 1, 0,                                     // Na - Ar
		1, 0, 1, 2, 3, 6, 5, 4, 3, 2, 1, 0, 1, 2, 3, 2, 1, 0,       // K - Kr (Cr=6, Cu=1)
		1, 0, 1, 2, 5, 6, 5, 4, 3, 0, 1, 0, 1, 2, 3, 2, 1, 0,       // Rb - Xe (Nb=5, Mo=6, Ru=4, Rh=3, Pd=0, Ag=1)
		1, 0, 1                                                     // Cs - La
	};


	unsigned int ChemUtils::GetZForAtom(const std::string& name)
	{
		for (unsigned int i = 0; i < _countof(atoms); ++i)
			if (0 == name.compare(atoms[i])) return i + 1;

		return 0;
	}


	std::string ChemUtils::GetAtomNameForZ(unsigned int Z)
	{
		assert(Z > 0);

		if (Z > _countof(atoms)) return "Unknown";

		return atoms[Z - 1];
	}


	unsigned int ChemUtils::GetUnpairedElectronsForZ(unsigned int Z)
	{
		static_assert(std::size(atoms) == std::size(unpairedElectrons),
			"atoms and unpairedElectrons lookup tables must have the same length");

		if (Z == 0 || Z > std::size(unpairedElectrons))
			throw std::out_of_range("No ground-state spin data for atomic number " + std::to_string(Z));

		return unpairedElectrons[Z - 1];
	}


	std::pair<unsigned int, unsigned int> ChemUtils::GetGroundStateElectronsForZ(unsigned int Z)
	{
		const unsigned int unpaired = GetUnpairedElectronsForZ(Z);
		const unsigned int alpha = (Z + unpaired) / 2;
		const unsigned int beta = Z - alpha;

		return { alpha, beta };
	}

}