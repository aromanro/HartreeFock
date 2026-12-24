#pragma once

#include <string>
#include <utility>

namespace Chemistry {

	class ChemUtils
	{
	public:
		static unsigned int GetZForAtom(const std::string& name);
		static std::string GetAtomNameForZ(unsigned int Z);
		// Neutral atoms H through La. Unsupported atomic numbers throw std::out_of_range.
		static unsigned int GetUnpairedElectronsForZ(unsigned int Z);
		static std::pair<unsigned int, unsigned int> GetGroundStateElectronsForZ(unsigned int Z);

	private:
		static const char* atoms[];
		static const unsigned int unpairedElectrons[];
	};

}