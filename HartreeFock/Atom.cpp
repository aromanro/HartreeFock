#include "stdafx.h"
#include "Atom.h"
#include <stdexcept>

namespace Systems {

	Atom::Atom(unsigned int nrZ, int nrElectrons)
		: Z(nrZ), ID(0)
	{
		if (-1 == nrElectrons) electronsNumber = Z;
		else electronsNumber = nrElectrons;
	}

	unsigned int AtomWithShells::CountNumberOfContractedGaussians(bool spherical) const
	{
		unsigned int res = 0;

		for (auto const &shell : shells) {
			if (!spherical) {
				res += shell.CountNumberOfContractedGaussians();
				continue;
			}
			// A combined SP shell consists of two consecutive angular groups.
			for (size_t i = 0; i < shell.basisFunctions.size();) {
				const auto& q = shell.basisFunctions[i].angularMomentum;
				if (q.NumOrbitals() > shell.basisFunctions.size() - i)
					throw std::invalid_argument("Incomplete spherical shell.");
				res += 2 * q.AngularMomentum() + 1;
				i += q.NumOrbitals();
			}
		}

		return res;
	}

	unsigned int AtomWithShells::CountNumberOfGaussians() const
	{
		unsigned int res = 0;

		for (auto const &shell : shells)
			res += shell.CountNumberOfGaussians();

		return res;
	}


}
