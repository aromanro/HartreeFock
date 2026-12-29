#pragma once

#include "Basis.h"

class Tests
{
public:
	Tests();
	~Tests();

	double Test(const Chemistry::Basis& basis) const;
	void TestMatrices(Systems::Molecule& molecule, std::ofstream& file) const;
};

