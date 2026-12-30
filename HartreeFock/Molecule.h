#pragma once

#include <vector>
#include "HartreeFockEigenABI.h"
#include "Atom.h"

#include "Basis.h"

namespace Systems {


	class Molecule
	{
	public:
		std::vector<AtomWithShells> atoms;

		unsigned int alphaElectrons = 0;
		unsigned int betaElectrons = 0;

		Vector3D<double> ElectricField;

		// Primitive recurrences and shell IDs always index Cartesian functions.
		// All solver matrices index the selected working basis.
		bool spherical = false;
		unsigned int CartesianCount() const;
		Eigen::MatrixXd CartesianTransform() const; // chi_work = chi_cart T
		unsigned int CountNumberOfContractedGaussians() const;
		unsigned int CountNumberOfGaussians() const;
		void SetIDs();
		double NuclearRepulsionEnergy() const;
		double NuclearElectricFieldEnergy() const;
		unsigned int ElectronsNumber() const;
		unsigned int GetMaxAngularMomentum() const;
		void SetCenterForShells();
		void Normalize();
		void Init();

		bool LoadXYZ(const std::string& fileName, const Chemistry::Basis& basis);
	};

}

