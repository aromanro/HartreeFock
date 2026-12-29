#pragma once

#include "Basis.h"

class Tests
{
public:
	Tests();
	~Tests();

	void Test(Chemistry::Basis& basis) const;
	void TestMatrices(Systems::Molecule& molecule, std::ofstream& file) const;
};

