#pragma once

#include <iosfwd>
#include <string>
#include <vector>

#include "Atom.h"

namespace Chemistry {

	class Basis
	{
	public:
		std::vector<Systems::AtomWithShells> atoms;
		bool spherical = false; // NWChem header preference, overridable on Molecule

		const Systems::AtomWithShells* FindAtomByZ(unsigned z) const;
		bool Supports(unsigned first, unsigned second) const { return FindAtomByZ(first) && FindAtomByZ(second); }

		void Load(const std::string& fileName);
		void Load(std::istream& input);
		void Save(const std::string& fileName);
		void Normalize();

		// Extend a calculation's copy before assigning molecular IDs. Returns added Cartesian functions.
		static constexpr int maxDiffuseLayers = 4;
		static unsigned AddDiffuseLayers(Systems::AtomWithShells& atom, int layers);

	private:
		void SaveAtom(std::ofstream& file, const Systems::AtomWithShells& atom);
		void SaveShell(std::ofstream& file, const Orbitals::ContractedGaussianShell& shell);
		void CountOrbitals(const Systems::AtomWithShells& atom, int& sNr, int& pNr, int& dNr, int& fNr, int& gNr, int& hNr);
		void CountContractedOrbitals(const Systems::AtomWithShells& atom, int& sNr, int& pNr, int& dNr, int& fNr, int& gNr, int& hNr);
		void GenerateOrbitalsString(std::stringstream& orbitalsStr, int sNr, int pNr, int dNr, int fNr, int gNr, int hNr);

	};

}
