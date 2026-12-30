#include "stdafx.h"
#include "Molecule.h"
#include "ChemUtils.h"

#include <algorithm>
#include <numeric>
#include <functional>
#include <cmath>
#include <stdexcept>


#include <sstream>

#include <fstream>
#include <iostream>
#include <iomanip>

namespace Systems {

	namespace {
		using Q = Orbitals::QuantumNumbers::QuantumNumbers;
		double binomial(int n, int k)
		{
			double value = 1.;
			for (int i = 1; i <= k; ++i) value *= double(n - i + 1) / i;
			return value;
		}

		// Moments of a unit-variance Gaussian. The common radial integral
		// cancels between solid harmonics and normalized Cartesian functions.
		double moment(int n)
		{
			if (n % 2) return 0.;
			double v = 1.;
			for (int i = 1; i < n; i += 2) v *= i;
			return v;
		}

		Eigen::MatrixXd realHarmonics(int l)
		{
			const int n = Q::NumOrbitals(l);
			if (l < 2) return Eigen::MatrixXd::Identity(n, n);
			Eigen::MatrixXd p = Eigen::MatrixXd::Zero(n, 2*l + 1);
			// m = -l,...,+l, sine for negative m, cosine for positive m.
			// Expand (x+iy)^m sum_k c_k z^(l-m-2k) (x^2+y^2)^k.
			// The zero-Laplacian condition fixes c_(k+1)/c_k.
			for (int m = 0; m <= l; ++m) {
				double c = 1.;
				for (int k = 0, z = l-m; z >= 0; ++k, z -= 2) {
					for (int i = 0; i <= m; ++i)
						for (int j = 0; j <= k; ++j) {
							const int y = i + 2*j;
							const Q q(l-y-z, y, z);
							p(q.GetCanonicalIndex(), (i % 2) ? l-m : l+m) +=
								((i & 2) ? -c : c) * binomial(m,i) * binomial(k,j);
						}
					c *= -double(z*(z-1)) / (4.*(k+1)*(m+k+1));
				}
			}
			Eigen::MatrixXd g(n,n);
			for (Q a(l); a == unsigned(l); ++a)
				for (Q b(l); b == unsigned(l); ++b)
					g(a.GetCanonicalIndex(),b.GetCanonicalIndex()) =
						moment(a.l+b.l) * moment(a.m+b.m) * moment(a.n+b.n);
			for (int j = 0; j < p.cols(); ++j)
				p.col(j) /= std::sqrt(p.col(j).dot(g * p.col(j)));
			return g.diagonal().cwiseSqrt().asDiagonal() * p;
		}
	}

	unsigned int Molecule::CartesianCount() const
	{
		unsigned int n = 0;
		for (const auto& atom : atoms) n += atom.CountNumberOfContractedGaussians();
		return n;
	}

	Eigen::MatrixXd Molecule::CartesianTransform() const
	{
		const auto n = CartesianCount();
		if (!spherical) return Eigen::MatrixXd::Identity(n,n);
		Eigen::MatrixXd t = Eigen::MatrixXd::Zero(n, CountNumberOfContractedGaussians());
		unsigned int row = 0, col = 0;
		for (const auto& atom : atoms) for (const auto& shell : atom.shells) {
			const auto& functions = shell.basisFunctions;
			for (size_t i = 0; i < functions.size();) {
				const auto& ref = functions[i];
				const unsigned l = ref.angularMomentum.AngularMomentum();
				if (l > 5) throw std::invalid_argument("Spherical shells above H are unsupported.");
				const auto block = realHarmonics(l);
				std::vector<bool> used(block.rows());
				for (int a = 0; a < block.rows(); ++a) {
					const auto& f = functions[i++];
					const auto index = f.angularMomentum.GetCanonicalIndex();
					if (f.angularMomentum != l || used[index] ||
						f.gaussianOrbitals.size() != ref.gaussianOrbitals.size())
						throw std::invalid_argument("Invalid angular group in spherical basis.");
					used[index] = true;
					for (size_t k = 0; k < f.gaussianOrbitals.size(); ++k)
						if (f.gaussianOrbitals[k].alpha != ref.gaussianOrbitals[k].alpha ||
							f.gaussianOrbitals[k].coefficient != ref.gaussianOrbitals[k].coefficient)
							throw std::invalid_argument("Spherical components need identical radial contractions.");
					t.block(row++,col,1,block.cols()) = block.row(index);
				}
				col += static_cast<unsigned>(block.cols());
			}
		}
		return t;
	}

	unsigned int Molecule::CountNumberOfContractedGaussians() const
	{
		unsigned int res = 0;

		for (const auto& atom : atoms)
			res += atom.CountNumberOfContractedGaussians(spherical);

		return res;
	}

	unsigned int Molecule::CountNumberOfGaussians() const
	{
		unsigned int res = 0;

		for (const auto& atom : atoms)
			res += atom.CountNumberOfGaussians();

		return res;
	}

}

void Systems::Molecule::SetIDs()
{
	unsigned int ID = 0;
	unsigned int contractedID = 0;
	unsigned int shellID = 0;
	unsigned int atomID = 0;

	for (auto& atom : atoms)
	{
		atom.ID = atomID++;
		
		for (auto& shell : atom.shells)
		{
			shell.ID = shellID++;
			shell.centerID = atom.ID;

			for (auto& orbital : shell.basisFunctions)
			{
				orbital.ID = contractedID++;
				orbital.centerID = atom.ID;
				orbital.shellID = shell.ID;

				for (auto& gaussian : orbital.gaussianOrbitals)
				{
					gaussian.ID = ID++;
					gaussian.centerID = atom.ID;
					gaussian.shellID = shell.ID;
				}
			}
		}
	}
}


double Systems::Molecule::NuclearRepulsionEnergy() const
{
	double energy = 0;

	for (unsigned int atom1 = 0; atom1 < atoms.size(); ++atom1)
		for (unsigned int atom2 = atom1 + 1; atom2 < atoms.size(); ++atom2)
			energy += static_cast<double>(atoms[atom1].Z) * atoms[atom2].Z / (atoms[atom1].position - atoms[atom2].position).Length();

	return energy;
}

double Systems::Molecule::NuclearElectricFieldEnergy() const
{
	double energy = 0;

	for (unsigned int atom = 0; atom < atoms.size(); ++atom)
		energy -= static_cast<double>(atoms[atom].Z) * atoms[atom].position * ElectricField;

	return energy;
}

unsigned int Systems::Molecule::ElectronsNumber() const
{
	if (alphaElectrons > 0 || betaElectrons > 0) return alphaElectrons + betaElectrons;

	return static_cast<unsigned int>(std::accumulate(atoms.begin(), atoms.end(), 0, [](unsigned int result, const AtomWithShells& atom) { return result + atom.electronsNumber; }));
}


unsigned int Systems::Molecule::GetMaxAngularMomentum() const
{
	unsigned int L = 0;

	for (const auto &atom : atoms)
			L = std::max(L, atom.GetMaxAngularMomentum());

	return L;
}


void Systems::Molecule::SetCenterForShells()
{
	for (auto &atom : atoms) atom.SetCenterForShells();
}


void Systems::Molecule::Normalize()
{
	for (auto &atom : atoms) atom.Normalize();
}


void Systems::Molecule::Init()
{
	SetCenterForShells();
	SetIDs();

	const unsigned int elNum = ElectronsNumber();

	// not set yet, set them
	if (0 == alphaElectrons && 0 == betaElectrons)
	{
		alphaElectrons = static_cast<unsigned int>(elNum / 2);
		betaElectrons = elNum - alphaElectrons;
	}
}


bool Systems::Molecule::LoadXYZ(const std::string& fileName, const Chemistry::Basis& basis)
{
	try
	{
		std::ifstream mfile(fileName);
		if (!mfile) return false;

		std::string line;

		if (!std::getline(mfile, line)) return false;

		unsigned int nrAtoms = std::stoi(line);

		// read comment
		if (!std::getline(mfile, line)) return false;
		for (unsigned int i = 0; i < nrAtoms; ++i)
		{
			if (!std::getline(mfile, line)) return false; // atom i
			std::istringstream lineStream(line);

			std::string atomName;
			double x, y, z;

			lineStream >> atomName >> x >> y >> z;

			unsigned int Z = Chemistry::ChemUtils::GetZForAtom(atomName);
			if (0 == Z) return false;

			bool found = false;
			for (const auto& atom : basis.atoms)
			{
				if (atom.Z == Z)
				{
					found = true;
					atoms.push_back(atom);

					atoms.back().position.X = x;
					atoms.back().position.Y = y;
					atoms.back().position.Z = z;

					break;
				}
			}

			if (!found) return false;
		}

		Init();

		return true;
	}
	catch (...)
	{
	}

	return false;
}
