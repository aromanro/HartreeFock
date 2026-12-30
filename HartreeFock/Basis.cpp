#include "stdafx.h"
#include "Basis.h"

#include "ChemUtils.h"

#include <algorithm>
#include <array>
#include <cctype>
#include <charconv>
#include <cmath>
#include <fstream>
#include <iterator>
#include <map>
#include <sstream>
#include <stdexcept>

namespace Chemistry {

	namespace {
		// A single-angular-momentum block has one contraction per column.
		// The two columns of SP instead form one shell with shared exponents.
		struct ShellBlock
		{
			std::string type;
			std::vector<std::vector<double>> rows;

			void appendTo(Systems::AtomWithShells& atom) const
			{
				if (rows.empty()) throw std::runtime_error("Missing primitive data for " + type);
				const bool sp = type == "SP";
				const size_t columns = rows.front().size() - 1;
				if (sp && columns != 2)
					throw std::runtime_error("An SP shell needs one S and one P coefficient");

				for (size_t col = 1; col <= columns; ++col)
				{
					if (std::none_of(rows.begin(), rows.end(), [col](const auto& row) { return row[col] != 0.; }))
						throw std::runtime_error("Empty contraction in " + type + " shell");
				}

				for (size_t col = 1; col <= (sp ? 1 : columns); ++col)
				{
					atom.AddShell(type);
					auto& shell = atom.shells.back();
					for (const auto& row : rows)
					{
						// Keep SP primitives aligned, even if one coefficient is zero.
						if (row[col] == 0. && (!sp || row[2] == 0.)) continue;
						shell.AddGaussians(row[0]);
						for (auto& orbital : shell.basisFunctions)
						{
							const size_t coefficient = sp && orbital.AtomicOrbital() == 'p' ? 2 : col;
							orbital.gaussianOrbitals.back().coefficient = row[coefficient];
						}
					}
					shell.Normalize();
				}
			}
		};

		double basisNumber(std::string token)
		{
			for (char& ch : token)
				if (ch == 'D' || ch == 'd') ch = 'E';

			// from_chars is locale independent and does not accept a leading plus.
			const char* begin = token.data();
			const char* end = begin + token.size();
			if (token.size() > 1 && *begin == '+' && token[1] != '-') ++begin;
			double value;
			const auto result = std::from_chars(begin, end, value);
			if (result.ec != std::errc{} || result.ptr != end || !std::isfinite(value))
				throw std::runtime_error("Invalid basis number '" + token + "'");
			return value;
		}
	}

	const Systems::AtomWithShells* Basis::FindAtomByZ(unsigned z) const
	{
		for (const auto& atom : atoms)
			if (atom.Z == z) return &atom;
		return nullptr;
	}

	unsigned Basis::AddDiffuseLayers(Systems::AtomWithShells& atom, int layers)
	{
		if (layers < 0 || layers > maxDiffuseLayers)
			throw std::invalid_argument("Invalid number of diffuse layers.");
		if (!layers) return 0;

		// Collect distinct exponents per angular momentum, including separate S and P
		// channels of an SP shell. A primitive is free if it occurs on its own in
		// at least one contraction, even if other contractions also use it.
		constexpr char types[] = "SPDFGH";
		std::array<std::map<double, bool>, sizeof(types) - 1> exponents;
		for (const auto& shell : atom.shells)
			for (const auto& orbital : shell.basisFunctions)
			{
				auto& channel = exponents.at(orbital.angularMomentum.AngularMomentum());
				const auto& primitives = orbital.gaussianOrbitals;
				const bool single = std::count_if(primitives.begin(), primitives.end(),
					[](const auto& g) { return g.coefficient != 0.; }) == 1;
				for (const auto& g : primitives)
				{
					if (g.coefficient == 0.) continue;
					if (!(g.alpha > 0.) || !std::isfinite(g.alpha))
						throw std::invalid_argument("Invalid exponent for diffuse extrapolation.");
					channel[g.alpha] |= single;
				}
			}

		// Match BSE geometric_augmentation. Extrapolate from the original pair,
		// rounding only the exported exponents to seven significant figures.
		Systems::AtomWithShells extra;
		for (size_t l = 0; l < exponents.size(); ++l)
		{
			const auto& channel = exponents[l];
			if (channel.size() < 2) continue;
			const auto outer = channel.begin(), next = std::next(outer);
			if (!outer->second || !next->second) continue;
			const double a = outer->first, ratio = a / next->first;
			double previous = a;
			for (int k = 1; k <= layers; ++k)
			{
				char buffer[32];
				const auto result = std::to_chars(buffer, buffer + sizeof(buffer),
					a * std::pow(ratio, k), std::chars_format::scientific, 6);
				if (result.ec != std::errc{})
					throw std::runtime_error("Cannot represent the diffuse exponent.");
				const double alpha = basisNumber(std::string(buffer, result.ptr));
				if (!(alpha > 0. && alpha < previous))
					throw std::runtime_error("Diffuse exponents must be positive and distinct.");
				previous = alpha;
				extra.AddShell(std::string(1, types[l]));
				auto& shell = extra.shells.back();
				shell.AddGaussians(alpha);
				shell.SetCenters(atom.position);
				shell.Normalize();
				for (const auto& orbital : shell.basisFunctions)
				{
					const double norm = orbital.gaussianOrbitals.front().normalizationFactor;
					if (!(norm > 0.) || !std::isfinite(norm))
						throw std::runtime_error("Cannot normalize the generated diffuse shell.");
				}
			}
		}
		const auto added = extra.CountNumberOfContractedGaussians();
		atom.shells.insert(atom.shells.end(), std::make_move_iterator(extra.shells.begin()),
			std::make_move_iterator(extra.shells.end()));
		return added;
	}

	void Basis::Load(const std::string& fileName)
	{
		std::ifstream file(fileName);
		if (!file) return;
		try
		{
			Load(file);
		}
		catch (const std::runtime_error& error)
		{
			throw std::runtime_error(fileName + ": " + error.what());
		}
	}

	void Basis::Load(std::istream& input)
	{
		std::vector<Systems::AtomWithShells> parsed;
		bool pure = false;
		ShellBlock block;
		auto finishBlock = [&]()
		{
			if (!block.type.empty()) block.appendTo(parsed.back());
			block = {};
		};

		size_t lineNumber = 0;
		try
		{
			std::string line;
			while (std::getline(input, line))
			{
				++lineNumber;
				std::istringstream fields(line.substr(0, line.find('#')));
				std::string token;
				if (!(fields >> token)) continue;
				if (std::isalpha(static_cast<unsigned char>(token.front())))
				{
					finishBlock();
					token.front() = static_cast<char>(std::toupper(static_cast<unsigned char>(token.front())));
					for (size_t i = 1; i < token.size(); ++i)
						token[i] = static_cast<char>(std::tolower(static_cast<unsigned char>(token[i])));
					if (token == "Basis") {
						while (fields >> token) {
							for (char& ch : token) ch = static_cast<char>(std::toupper(static_cast<unsigned char>(ch)));
							if (token == "SPHERICAL") pure = true;
							if (token == "CARTESIAN") pure = false;
						}
						continue;
					}
					if (token == "End") continue;
					const unsigned int z = ChemUtils::GetZForAtom(token);
					if (!z) throw std::runtime_error("Unknown element or unsupported directive '" + token + "'");

					std::string extra;
					if (!(fields >> block.type) || (fields >> extra))
						throw std::runtime_error("Expected an element and shell type");
					for (char& ch : block.type) ch = static_cast<char>(std::toupper(static_cast<unsigned char>(ch)));
					if (block.type == "L") block.type = "SP";
					if (block.type != "SP" && (block.type.size() != 1 ||
						block.type.find_first_not_of("SPDFGH") != std::string::npos))
						throw std::runtime_error("Unsupported shell type '" + block.type + "'");
					if (parsed.empty() || parsed.back().Z != z) parsed.emplace_back(z);
					continue;
				}

				if (block.type.empty()) throw std::runtime_error("Primitive without a shell header");
				std::vector<double> row{ basisNumber(token) };
				while (fields >> token) row.push_back(basisNumber(token));
				if (row.front() <= 0.) throw std::runtime_error("A Gaussian exponent must be positive");
				if (row.size() < 2 || (!block.rows.empty() && row.size() != block.rows.front().size()))
					throw std::runtime_error("Missing or inconsistent contraction coefficients");
				block.rows.push_back(std::move(row));
			}
			if (input.bad()) throw std::runtime_error("Failed to read basis data");
			finishBlock();
		}
		catch (const std::runtime_error& error)
		{
			throw std::runtime_error("Line " + std::to_string(lineNumber) + ": " + error.what());
		}
		atoms = std::move(parsed);
		spherical = pure;
	}


	// just for tests
	void Basis::Save(const std::string& fileName)
	{
		std::ofstream file(fileName);

		if (!file) return;

		file << "BASIS \"ao basis\" " << (spherical ? "SPHERICAL" : "CARTESIAN") << " PRINT" << std::endl;

		for (const Systems::AtomWithShells& atom : atoms)
			SaveAtom(file, atom);

		file << "END" << std::endl;
	}

	void Basis::SaveAtom(std::ofstream& file, const Systems::AtomWithShells& atom)
	{
		file << "#BASIS SET: (";

		int sNr = 0;
		int pNr = 0;
		int dNr = 0;
		int fNr = 0;
		int gNr = 0;
		int hNr = 0;

		CountOrbitals(atom, sNr, pNr, dNr, fNr, gNr, hNr);

		std::stringstream orbitalsStr;

		GenerateOrbitalsString(orbitalsStr, sNr, pNr, dNr, fNr, gNr, hNr);

		file << orbitalsStr.str() << ") -> [";

		sNr = 0;
		pNr = 0;
		dNr = 0;
		fNr = 0;
		gNr = 0;
		hNr = 0;

		CountContractedOrbitals(atom, sNr, pNr, dNr, fNr, gNr, hNr);

		orbitalsStr.seekp(0);

		GenerateOrbitalsString(orbitalsStr, sNr, pNr, dNr, fNr, gNr, hNr);

		file << orbitalsStr.str() << "]" << std::endl;

		for (const auto& shell : atom.shells)
		{
			file << ChemUtils::GetAtomNameForZ(atom.Z) << "    " << shell.GetShellString() << std::endl;

			SaveShell(file, shell);
		}
	}

	void Basis::CountOrbitals(const Systems::AtomWithShells& atom, int& sNr, int& pNr, int& dNr, int& fNr, int& gNr, int& hNr)
	{
		for (const auto& shell : atom.shells)
		{
			sNr += shell.CountOrbitals('s');
			pNr += shell.CountOrbitals('p');
			dNr += shell.CountOrbitals('d');
			fNr += shell.CountOrbitals('f');
			gNr += shell.CountOrbitals('g');
			hNr += shell.CountOrbitals('h');
		}
	}

	void Basis::CountContractedOrbitals(const Systems::AtomWithShells& atom, int& sNr, int& pNr, int& dNr, int& fNr, int& gNr, int& hNr)
	{
		for (const auto& shell : atom.shells)
		{
			sNr += shell.CountContractedOrbitals('s');
			pNr += shell.CountContractedOrbitals('p');
			dNr += shell.CountContractedOrbitals('d');
			fNr += shell.CountContractedOrbitals('f');
			gNr += shell.CountContractedOrbitals('g');
			hNr += shell.CountContractedOrbitals('h');
		}
	}

	void Basis::GenerateOrbitalsString(std::stringstream& orbitalsStr, int sNr, int pNr, int dNr, int fNr, int gNr, int hNr)
	{
		bool addComma = false;
		if (sNr > 0) {
			orbitalsStr << sNr << 's';
			addComma = true;
		}
		if (pNr > 0) {
			if (addComma) orbitalsStr << ',';
			orbitalsStr << pNr << 'p';
		}
		if (dNr > 0) {
			if (addComma) orbitalsStr << ',';
			orbitalsStr << dNr << 'd';
		}
		if (fNr > 0) {
			if (addComma) orbitalsStr << ',';
			orbitalsStr << fNr << 'f';
		}
		if (gNr > 0) {
			if (addComma) orbitalsStr << ',';
			orbitalsStr << gNr << 'g';
		}
		if (hNr > 0) {
			if (addComma) orbitalsStr << ',';
			orbitalsStr << hNr << 'h';
		}
	}

	void Basis::SaveShell(std::ofstream& file, const Orbitals::ContractedGaussianShell& shell)
	{
		for (int i = 0; i < static_cast<int>(shell.basisFunctions.front().gaussianOrbitals.size()); ++i)
		{
			bool first = true;
			for (int j = 0; j < static_cast<int>(shell.basisFunctions.size());)
			{
				auto& orbital = shell.basisFunctions[j];

				file << "      ";
				if (first)
				{
					first = false;
					file << orbital.gaussianOrbitals[i].alpha << "      ";
				}

				file << orbital.gaussianOrbitals[i].coefficient;

				switch (orbital.gaussianOrbitals[i].AtomicOrbital())
				{
				default:
				case 's':
					++j;
					break;
				case 'p':
					j += Orbitals::QuantumNumbers::QuantumNumbers::NumOrbitals(1);
					break;
				case 'd':
					j += Orbitals::QuantumNumbers::QuantumNumbers::NumOrbitals(2);
					break;
				case 'f':
					j += Orbitals::QuantumNumbers::QuantumNumbers::NumOrbitals(3);
					break;
				case 'g':
					j += Orbitals::QuantumNumbers::QuantumNumbers::NumOrbitals(4);
					break;
				case 'h':
					j += Orbitals::QuantumNumbers::QuantumNumbers::NumOrbitals(5);
					break;
				}
			}

			file << std::endl;
		}
	}
}

void Chemistry::Basis::Normalize()
{
	// here just in case, it should be normalized when loading!

	for (auto& atom : atoms) atom.Normalize();
}
