#include "stdafx.h"

#include "MathUtils.h"

#include "GaussianOrbital.h"
#include "Molecule.h"
#include "IntegralsRepository.h"
#include "QuantumMatrix.h"

#include "BoysFunction.h"

#include "Tests.h"

#include "RestrictedHartreeFock.h"
#include "UnrestrictedHartreeFock.h"

#include <sstream>
#include <stdexcept>

#include <fstream>
#include <iostream>
#include <iomanip>


Tests::Tests()
{
}


Tests::~Tests()
{
}


double Tests::Test(const Chemistry::Basis& basis) const
{
	/*
	Orbitals::GaussianOrbital orbital1, orbital2;

	// first, the overlapping integrals ******************************************************************************************************************

	// the easiest test, make them s orbitals with the same center

	orbital1.angularMomentum = orbital2.angularMomentum = Orbitals::QuantumNumbers::SQuantumNumbers();
	orbital1.alpha = orbital2.alpha = 0.3; // whatever	

	orbital1.Normalize();
	orbital2.Normalize();

	GaussianIntegrals::GaussianOverlap overlap;

	overlap.Reset(orbital1.alpha, orbital2.alpha, orbital1.center, orbital2.center, orbital1.angularMomentum, orbital2.angularMomentum);

	TRACE("Overlap integral for two s orbitals with the same center (and exponent) is: %f\n", orbital1.normalizationFactor * orbital2.normalizationFactor * overlap(orbital1.angularMomentum, orbital2.angularMomentum));

	// now two px orbitals

	orbital1.angularMomentum = orbital2.angularMomentum = Orbitals::QuantumNumbers::PxQuantumNumbers();

	// change exponents just for fun
	orbital1.alpha = orbital2.alpha = 0.7; // whatever	

	orbital1.Normalize();
	orbital2.Normalize();


	overlap.Reset(orbital1.alpha, orbital2.alpha, orbital1.center, orbital2.center, orbital1.angularMomentum, orbital2.angularMomentum);

	TRACE("Overlap integral for two px orbitals with the same center (and exponent) is: %f\n", orbital1.normalizationFactor * orbital2.normalizationFactor * overlap(orbital1.angularMomentum, orbital2.angularMomentum));
	*/


	// NOW A TOUGHER TEST

	// make up a H2O molecule in the configuration from the mathematica journal

	Systems::AtomWithShells H1, H2, O, N, C, He, Li, Ne, Ar;

	// Titanium has Z = 22, could be used to test up to d orbitals

	for (auto &atom : basis.atoms)
	{
		if (atom.Z == 1) H1 = H2 = atom;
		else if (atom.Z == 2) He = atom;
		else if (atom.Z == 3) Li = atom;
		else if (atom.Z == 8) O = atom;
		else if (atom.Z == 6) C = atom;
		else if (atom.Z == 7) N = atom;
		else if (atom.Z == 10) Ne = atom;
		else if (atom.Z == 18) Ar = atom;
	}

	// some single atoms

	Systems::Molecule Hatom;
	H1.SetCenterForShells();
	Hatom.atoms.push_back(H1);
	Hatom.SetIDs();

	Systems::Molecule Heatom;
	Heatom.atoms.push_back(He);
	Heatom.SetIDs();

	// **************************************************************************************************
	// H2O molecule
	// **************************************************************************************************

	H1.position.X = H2.position.X = O.position.X = 0;

	H1.position.Y = 1.43233673;
	H1.position.Z = -0.96104039;
	H2.position.Y = -1.43233673;
	H2.position.Z = -0.96104039;

	O.position.Y = 0;
	O.position.Z = 0.24026010;

	H1.SetCenterForShells();
	H2.SetCenterForShells();
	O.SetCenterForShells();

	Systems::Molecule H2O;

	H2O.atoms.push_back(H1);
	H2O.atoms.push_back(H2);
	H2O.atoms.push_back(O);

	H2O.Init();

	// The STO-3G reference energy is checked by the structure tests.
	// **************************************************************************************************
	
	
	Systems::Molecule H2molecule;

	H1.position.Y = -0.69228;
	H1.position.Z = 0;
	H1.SetCenterForShells();
	H2molecule.atoms.push_back(H1);

	H1.position.Y = 0.69228;
	H1.SetCenterForShells();
	H2molecule.atoms.push_back(H1);
	H2molecule.SetIDs();


	// **************************************************************************************************
	// N2 molecule


	Systems::Molecule N2Molecule;
	N2Molecule.atoms.push_back(N);

	N.position.X = 2.147932;

	// better position??
	//N.position.X = 2.0132;

	N.SetCenterForShells();
	N2Molecule.atoms.push_back(N);
	N2Molecule.SetIDs();
	
	// GAUSSIAN gives for the above configuration -107.50 Hartree


	// **************************************************************************************************

	Systems::Molecule COMolecule;
	COMolecule.atoms.push_back(C);
	O.position.X = 1;
	O.SetCenterForShells();
	COMolecule.atoms.push_back(O);
	COMolecule.SetIDs();

	// **************************************************************************************************
	// CO2 molecule

	Systems::Molecule CO2Molecule;
	CO2Molecule.atoms.push_back(C);
	O.position.X = -2.2;
	O.SetCenterForShells();
	CO2Molecule.atoms.push_back(O);
	O.position.X = 2.2;
	O.SetCenterForShells();
	CO2Molecule.atoms.push_back(O);
	CO2Molecule.SetIDs();

	// should have -187.634176090515 Hartree for 6-31G*
	// for a bond length of approx 2.2 Bohr

	//std::ofstream file("tests.txt");
	//TestMatrices(H2O, file);
	//TestMatrices(N2Molecule, file);
	

	HartreeFock::RestrictedHartreeFock HartreeFockAlgorithm;
	//HartreeFock::UnrestrictedHartreeFock HartreeFockAlgorithm;

	HartreeFockAlgorithm.alpha = 0.5;
	HartreeFockAlgorithm.initGuess = 0;

	// those are dummy
	//HartreeFockAlgorithm.Init(&COMolecule);
	//HartreeFockAlgorithm.Init(&H2molecule);

	// those are real configurations
	HartreeFockAlgorithm.Init(&H2O);

	//N2Molecule.alphaElectrons = 4;
	//N2Molecule.betaElectrons = 10;

	//HartreeFockAlgorithm.Init(&N2Molecule);
	//HartreeFockAlgorithm.Init(&CO2Molecule);

	//Hatom.alphaElectrons = 0;
	//Hatom.betaElectrons = 1;
	//HartreeFockAlgorithm.Init(&Hatom);

	//Heatom.alphaElectrons = 1;
	//Heatom.betaElectrons = 1;
	//HartreeFockAlgorithm.Init(&Heatom);

	//H2molecule.alphaElectrons = 1;
	//H2molecule.betaElectrons = 1;
	//HartreeFockAlgorithm.Init(&H2molecule);


	//Systems::Molecule LiAtom;
	//LiAtom.atoms.push_back(Li);
	//LiAtom.SetIDs();
	//LiAtom.alphaElectrons = 1;
	//LiAtom.betaElectrons = 2;
	//HartreeFockAlgorithm.Init(&LiAtom);

	//Systems::Molecule C2Molecule;
	//C.position.X = 0;
	//C.position.Y = 0;
	//C.position.Z = 1.165722;
	//C2Molecule.atoms.push_back(C);
	//C.position.Z = -1.165722;
	//C2Molecule.atoms.push_back(C);
	//C2Molecule.Init();
	//HartreeFockAlgorithm.Init(&C2Molecule);

	//Systems::Molecule NeAtom;
	//NeAtom.atoms.push_back(Ne);
	//NeAtom.SetIDs();
	//HartreeFockAlgorithm.Init(&NeAtom);


	//Systems::Molecule ArAtom;
	//ArAtom.atoms.push_back(Ar);
	//ArAtom.SetIDs();
	//HartreeFockAlgorithm.Init(&ArAtom);
	
	
	const double energy = HartreeFockAlgorithm.Calculate();
	if (!HartreeFockAlgorithm.converged) throw std::runtime_error("Water RHF test failed to converge.");
	return energy;
}

void Tests::TestMatrices(Systems::Molecule& molecule, std::ofstream& file) const
{
	// now we have the molecule
	GaussianIntegrals::IntegralsRepository integralsRepository(&molecule);

	// now check the overlap matrix
	Matrices::OverlapMatrix overlapMatrix(&integralsRepository);

	TRACE("Overlap Matrix:\n");
	file << "Overlap Matrix:\n";

	for (int i = 0; i < overlapMatrix.matrix.rows(); ++i)
	{
		std::stringstream line;
		line.precision(6);
		line.setf(std::ios_base::fixed);

		for (int j = 0; j < overlapMatrix.matrix.cols(); ++j)
			line << overlapMatrix.matrix(i, j) << "\t\t\t";

		line << std::endl;
		TRACE(line.str().c_str());

		file << line.str();
	}

	Matrices::KineticMatrix kineticMatrix(&integralsRepository);


	TRACE("\nKinetic Matrix:\n");
	file << "\nKinetic Matrix:\n";

	for (int i = 0; i < kineticMatrix.matrix.rows(); ++i)
	{
		std::stringstream line;
		line.precision(6);
		line.setf(std::ios_base::fixed);

		for (int j = 0; j < kineticMatrix.matrix.cols(); ++j)
			line << kineticMatrix.matrix(i, j) << "\t\t\t";

		line << std::endl;
		TRACE(line.str().c_str());

		file << line.str();
	}

	GaussianIntegrals::BoysFunction Boys;


	TRACE("Boys m=4, x=7: %e\n", Boys(4, 7));
	TRACE("Boys m=8.5, x = 3.6: %e\n", Boys(8.5, 3.6));
	TRACE("Boys m=0.5, x=6.8: %e\n", Boys(0.5, 6.8));
	TRACE("Boys m=0, x=0: %e\n", Boys(0., 0.));

	TRACE("\nNuclear Matrix:\n");

	file << "\nNuclear Matrix:\n";

	Matrices::NuclearMatrix nuclearMatrix(&integralsRepository);

	for (int i = 0; i < nuclearMatrix.matrix.rows(); ++i)
	{
		std::stringstream line;
		line.precision(6);
		line.setf(std::ios_base::fixed);

		for (int j = 0; j < nuclearMatrix.matrix.cols(); ++j)
			line << nuclearMatrix.matrix(i, j) << "\t\t\t";

		line << std::endl;
		TRACE(line.str().c_str());

		file << line.str();
	}

	TRACE("\n");
	file << std::endl;


	/*
	for (Orbitals::QuantumNumbers::QuantumNumbers QN(0, 0, 0); QN <= 8; ++QN)
	{
	TRACE("(%d, %d, %d), Canonical Index: %d, Total Index: %d\n", QN.l, QN.m, QN.n, QN.GetCanonicalIndex(), QN.GetTotalCanonicalIndex());
	}
	*/
	

	/*
	double res;

	res = integralsRepository.getElectronElectron(&molecule.atoms[0].shells[0].basisFunctions[0], &molecule.atoms[1].shells[0].basisFunctions[0], &molecule.atoms[0].shells[0].basisFunctions[0], &molecule.atoms[1].shells[0].basisFunctions[0]);
	TRACE("\nElectron electron value for s orbitals (this is the easiest and should work with no issue): * %f *\n", res);

	res = integralsRepository.getElectronElectron(&molecule.atoms[0].shells[0].basisFunctions[0], &molecule.atoms[2].shells[1].basisFunctions[2], &molecule.atoms[0].shells[0].basisFunctions[0], &molecule.atoms[0].shells[0].basisFunctions[0]);
	TRACE("\nElectron electron value (involves py orbital of oxygen and all other the s from hydrogen, this involves only the vertical recurrence): * %f *\n", res);

	res = integralsRepository.getElectronElectron(&molecule.atoms[0].shells[0].basisFunctions[0], &molecule.atoms[2].shells[1].basisFunctions[1], &molecule.atoms[0].shells[0].basisFunctions[0], &molecule.atoms[2].shells[1].basisFunctions[1]);
	TRACE("\nElectron electron value (involves two px orbital of oxygen, this involves vertical recurrence and electron transfer): * %f *\n", res);

	res = integralsRepository.getElectronElectron(&molecule.atoms[2].shells[1].basisFunctions[3], &molecule.atoms[2].shells[1].basisFunctions[3], &molecule.atoms[0].shells[0].basisFunctions[0], &molecule.atoms[0].shells[0].basisFunctions[0]);
	TRACE("\nElectron electron value (involves two pz orbital of oxygen, this involves vertical recurrence and horizontal recurrence): * %f *\n", res);


	res = integralsRepository.getElectronElectron(&molecule.atoms[2].shells[1].basisFunctions[2], &molecule.atoms[0].shells[0].basisFunctions[0], &molecule.atoms[2].shells[1].basisFunctions[2], &molecule.atoms[0].shells[0].basisFunctions[0]);
	TRACE("\nElectron electron value (involves two py orbital of oxygen, this involves vertical recurrence and electron transfer): %f\n", res);

	res = integralsRepository.getElectronElectron(&molecule.atoms[2].shells[1].basisFunctions[3], &molecule.atoms[0].shells[0].basisFunctions[0], &molecule.atoms[2].shells[1].basisFunctions[3], &molecule.atoms[0].shells[0].basisFunctions[0]);
	TRACE("\nElectron electron value (involves two pz orbital of oxygen, this involves vertical recurrence and electron transfer): %f\n", res);


	res = integralsRepository.getElectronElectron(&molecule.atoms[2].shells[1].basisFunctions[1], &molecule.atoms[2].shells[1].basisFunctions[1], &molecule.atoms[0].shells[0].basisFunctions[0], &molecule.atoms[0].shells[0].basisFunctions[0]);
	TRACE("\nElectron electron value (involves two px from O and two s from H - vertical and horizontal): * %f *\n", res);

	res = integralsRepository.getElectronElectron(&molecule.atoms[2].shells[1].basisFunctions[1], &molecule.atoms[0].shells[0].basisFunctions[0], &molecule.atoms[2].shells[1].basisFunctions[1], &molecule.atoms[2].shells[1].basisFunctions[1]);
	TRACE("\nElectron electron value (involves three px from O and one s from H): * %f *\n", res);
	*/

	/*
	res = integralsRepository.getElectronElectron(&molecule.atoms[2].shells[1].basisFunctions[1], &molecule.atoms[0].shells[0].basisFunctions[0], &molecule.atoms[0].shells[0].basisFunctions[0], &molecule.atoms[0].shells[0].basisFunctions[0]);
	TRACE("\nElectron electron value (one px, just vertical recurrence): * %f *\n", res);

	res = integralsRepository.getElectronElectron(&molecule.atoms[2].shells[1].basisFunctions[1], &molecule.atoms[0].shells[0].basisFunctions[0], &molecule.atoms[2].shells[1].basisFunctions[1], &molecule.atoms[0].shells[0].basisFunctions[0]);
	TRACE("\nElectron electron value (two px, vertical recurrence and electron transfer): * %f *\n", res);

	res = integralsRepository.getElectronElectron(&molecule.atoms[2].shells[1].basisFunctions[1], &molecule.atoms[2].shells[1].basisFunctions[1], &molecule.atoms[0].shells[0].basisFunctions[0], &molecule.atoms[0].shells[0].basisFunctions[0]);
	TRACE("\nElectron electron value (two px, vertical and horizontal recurrence): * %f *\n", res);

	res = integralsRepository.getElectronElectron(&molecule.atoms[2].shells[1].basisFunctions[1], &molecule.atoms[2].shells[1].basisFunctions[1], &molecule.atoms[2].shells[1].basisFunctions[1], &molecule.atoms[0].shells[0].basisFunctions[0]);
	TRACE("\nElectron electron value (three px, vertical, electron transfer and horizontal recurrence): * %f *\n", res);

	res = integralsRepository.getElectronElectron(&molecule.atoms[2].shells[1].basisFunctions[1], &molecule.atoms[2].shells[1].basisFunctions[1], &molecule.atoms[2].shells[1].basisFunctions[1], &molecule.atoms[2].shells[1].basisFunctions[1]);
	TRACE("\nElectron electron value (involves all the px orbital of oxygen, this involves vertical recurrence, electron transfer and horizontal recurrence): * %f *\n", res);


	res = integralsRepository.getElectronElectron(&molecule.atoms[2].shells[1].basisFunctions[2], &molecule.atoms[0].shells[0].basisFunctions[0], &molecule.atoms[0].shells[0].basisFunctions[0], &molecule.atoms[0].shells[0].basisFunctions[0]);
	TRACE("\nElectron electron value (one py, just vertical recurrence): * %f *\n", res);

	res = integralsRepository.getElectronElectron(&molecule.atoms[2].shells[1].basisFunctions[2], &molecule.atoms[0].shells[0].basisFunctions[0], &molecule.atoms[2].shells[1].basisFunctions[2], &molecule.atoms[0].shells[0].basisFunctions[0]);
	TRACE("\nElectron electron value (two py, vertical recurrence and electron transfer): * %f *\n", res);

	res = integralsRepository.getElectronElectron(&molecule.atoms[2].shells[1].basisFunctions[2], &molecule.atoms[2].shells[1].basisFunctions[2], &molecule.atoms[0].shells[0].basisFunctions[0], &molecule.atoms[0].shells[0].basisFunctions[0]);
	TRACE("\nElectron electron value (two py, vertical and horizontal recurrence): * %f *\n", res);

	res = integralsRepository.getElectronElectron(&molecule.atoms[2].shells[1].basisFunctions[2], &molecule.atoms[2].shells[1].basisFunctions[2], &molecule.atoms[2].shells[1].basisFunctions[2], &molecule.atoms[0].shells[0].basisFunctions[0]);
	TRACE("\nElectron electron value (three py, vertical, electron transfer and horizontal recurrence): * %f *\n", res);

	res = integralsRepository.getElectronElectron(&molecule.atoms[2].shells[1].basisFunctions[2], &molecule.atoms[2].shells[1].basisFunctions[2], &molecule.atoms[2].shells[1].basisFunctions[2], &molecule.atoms[2].shells[1].basisFunctions[2]);
	TRACE("\nElectron electron value (involves all the py orbital of oxygen, this involves vertical recurrence, electron transfer and horizontal recurrence): * %f *\n", res);


	res = integralsRepository.getElectronElectron(&molecule.atoms[2].shells[1].basisFunctions[3], &molecule.atoms[0].shells[0].basisFunctions[0], &molecule.atoms[0].shells[0].basisFunctions[0], &molecule.atoms[0].shells[0].basisFunctions[0]);
	TRACE("\nElectron electron value (one pz, just vertical recurrence): * %f *\n", res);

	res = integralsRepository.getElectronElectron(&molecule.atoms[2].shells[1].basisFunctions[3], &molecule.atoms[0].shells[0].basisFunctions[0], &molecule.atoms[2].shells[1].basisFunctions[3], &molecule.atoms[0].shells[0].basisFunctions[0]);
	TRACE("\nElectron electron value (two pz, vertical recurrence and electron transfer): * %f *\n", res);

	res = integralsRepository.getElectronElectron(&molecule.atoms[2].shells[1].basisFunctions[3], &molecule.atoms[2].shells[1].basisFunctions[3], &molecule.atoms[0].shells[0].basisFunctions[0], &molecule.atoms[0].shells[0].basisFunctions[0]);
	TRACE("\nElectron electron value (two pz, vertical and horizontal recurrence): * %f *\n", res);

	res = integralsRepository.getElectronElectron(&molecule.atoms[2].shells[1].basisFunctions[3], &molecule.atoms[2].shells[1].basisFunctions[3], &molecule.atoms[2].shells[1].basisFunctions[3], &molecule.atoms[0].shells[0].basisFunctions[0]);
	TRACE("\nElectron electron value (three pz, vertical, electron transfer and horizontal recurrence): * %f *\n", res);

	res = integralsRepository.getElectronElectron(&molecule.atoms[2].shells[1].basisFunctions[3], &molecule.atoms[2].shells[1].basisFunctions[3], &molecule.atoms[2].shells[1].basisFunctions[3], &molecule.atoms[2].shells[1].basisFunctions[3]);
	TRACE("\nElectron electron value (involves all the pz orbital of oxygen, this involves vertical recurrence, electron transfer and horizontal recurrence): * %f *\n", res);

	*/


	// now start a dumb restricted Hartree-Fock 

	integralsRepository.ClearElectronElectronIntermediaries();
	integralsRepository.ClearMatricesMaps();

	// initialize


	Eigen::MatrixXd h = kineticMatrix.matrix + nuclearMatrix.matrix;

	TRACE("\nh Matrix:\n");
	file << "\nh Matrix:\n";

	for (int i = 0; i < kineticMatrix.matrix.rows(); ++i)
	{
		std::stringstream line;
		line.precision(6);
		line.setf(std::ios_base::fixed);

		for (int j = 0; j < kineticMatrix.matrix.cols(); ++j)
			line << h(i, j) << "\t\t\t";

		line << std::endl;
		TRACE(line.str().c_str());

		file << line.str();
	}

	
	TRACE("\ne-e Matrix:\n");

	file << "\ne-e Matrix:\n";

	file.precision(5);
	file << std::setprecision(5);
	integralsRepository.CalculateElectronElectronIntegrals();

	unsigned int nrorbs = integralsRepository.getMolecule()->CountNumberOfContractedGaussians();

	for (unsigned int i = 0; i<nrorbs; i++) 
		for (unsigned int j = 0; j<nrorbs; j++) 
			for (unsigned int k = 0; k<nrorbs; k++) 
				for (unsigned int l = 0; l<nrorbs; l++) {
					double val = integralsRepository.getElectronElectron(i, j, k, l);

					TRACE("(%d, %d, %d, %d) = %f\n", i + 1, j + 1, k + 1, l + 1, val);

					file << "(" << i + 1 << "," << j + 1 << "," << k + 1 << "," << l + 1 << ") = " << std::setprecision(5) << std::setiosflags(std::ios::fixed) << std::setw(6) << val << std::endl;
				}

}
