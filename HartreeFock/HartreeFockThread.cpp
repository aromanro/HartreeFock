#include "stdafx.h"

#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>

#include "RestrictedHartreeFock.h"
#include "UnrestrictedHartreeFock.h"

#include "HartreeFockThread.h"
#include "HartreeFockDoc.h"
#include "ChemUtils.h"

#include "Constants.h"

HartreeFockThread::HartreeFockThread(const Options& options, CHartreeFockDoc* doc, const double start, const double end, const double step)
	: terminate(false), m_Doc(doc), m_start(start), m_end(end), m_step(step), converged(true), opt(options),
	computeFirstAtom(false), computeSecondAtom(false), firstAtomEnergy(0), secondAtomEnergy(0)
{
	CT2CA psz1(options.m_atom1);
	std::string str1(psz1);
	const unsigned int Z1 = Chemistry::ChemUtils::GetZForAtom(str1);
	CT2CA psz2(options.m_atom2);
	std::string str2(psz2);
	const unsigned int Z2 = Chemistry::ChemUtils::GetZForAtom(str2);


	angle = options.bondAngle * M_PI / 180.;

	// construct the molecule

	Chemistry::Basis* basisPtr = m_Doc->GetBasis(options);
	if (basisPtr)
	{
		for (const auto& atom : basisPtr->atoms)
		{
			if (Z1 == atom.Z) atom1 = atom;
			if (Z2 == atom.Z) atom2 = atom;
		}

		molecule.atoms.push_back(atom1);
		molecule.atoms.push_back(atom2);
		molecule.atoms[1].SetCenterForShells();
		if (options.twoAtom1) molecule.atoms.push_back(atom1);
	}

	molecule.alphaElectrons = options.alphaElectrons;
	molecule.betaElectrons = options.betaElectrons;

	molecule.SetIDs();
}

HartreeFockThread::~HartreeFockThread()
{
	Terminate();
	join();
}

bool HartreeFockThread::SetAlgorithm(bool restricted)
{
	std::unique_ptr<HartreeFock::HartreeFockAlgorithm> next;
	if (opt.restricted && restricted)
		next = std::make_unique<HartreeFock::RestrictedHartreeFock>(opt.iterations);
	else {
		auto uhf = std::make_unique<HartreeFock::UnrestrictedHartreeFock>(opt.iterations);
		uhf->addAsymmetry = opt.addAsymmetry;
		uhf->asymmetry = opt.asymmetry;
		next = std::move(uhf);
	}

	next->alpha = opt.alpha;
	next->initGuess = opt.initialGuess;
	next->integralsRepository.SetUseLotsOfMemory(opt.useLotsOfMemory);
	next->maxDIISiterations = opt.maxDIISiterations;
	next->UseDIIS = opt.useDIIS;
	next->normalIterAfterDIIS = opt.normalIterAfterDIIS;

	// Only the worker replaces the solver. Terminate must signal the active
	// solver or prevent installing its successor, including between atoms.
	std::lock_guard<std::mutex> lock(algorithmMutex);
	if (terminate) return false;
	algorithm.swap(next);
	return true;
}

void HartreeFockThread::Calculate() noexcept
{
	try {
		Scan();
		if (!terminate && computeFirstAtom) firstAtomEnergy = ComputeAtom(atom1);
		if (!terminate && computeSecondAtom) secondAtomEnergy = ComputeAtom(atom2);
	}
	catch (const std::exception& e) {
		if (atomicNumber)
			std::snprintf(failure, sizeof(failure), "Atomic calculation failed for Z = %u. %s", atomicNumber, e.what());
		else
			std::snprintf(failure, sizeof(failure), "Calculation failed at bond length %.8g angstrom. %s", position, e.what());
	}
	catch (CException* e) {
		e->Delete();
		std::snprintf(failure, sizeof(failure), "An MFC error interrupted the calculation.");
	}
	catch (...) {
		std::snprintf(failure, sizeof(failure), "An unexpected error interrupted the calculation.");
	}

	if (failure[0]) m_Doc->computationFailed = true;
	--m_Doc->runningThreads;
}

void HartreeFockThread::SetBondLength(double length)
{
	const double dist = length / Bohr;

	// adjust the molecule coordinates
	if (molecule.atoms.size() <= 2)
	{
		molecule.atoms[0].position.X = -dist / 2.;
		molecule.atoms[0].SetCenterForShells();
		molecule.atoms[1].position.X = dist / 2.;
		molecule.atoms[1].SetCenterForShells();
	}
	else
	{
		molecule.atoms[0].position.X = dist * cos(angle / 2.);
		molecule.atoms[0].position.Y = dist * sin(angle / 2.);

		molecule.atoms[2].position.X = molecule.atoms[0].position.X;
		molecule.atoms[2].position.Y = -molecule.atoms[0].position.Y;

		molecule.atoms[0].SetCenterForShells();
		molecule.atoms[2].SetCenterForShells();
	}
}

// Starting from the initial guess is not reliable for a stretched molecule, it might not converge
// or it might reach a higher solution, which would then be followed for the whole interval.
// So walk from the shortest bond with big steps, carrying the density along. The results are not kept.
void HartreeFockThread::ApproachStart()
{
	const double bigStep = 0.5; // Angstroms

	for (position = opt.XMinBondLength; !terminate && position < m_start - bigStep / 2.; position += bigStep)
	{
		SetBondLength(position);
		algorithm->Init(&molecule);
		algorithm->Calculate();
	}
}

void HartreeFockThread::Scan()
{
	position = m_start;
	if (!atom1.Z || !atom2.Z)
		throw std::invalid_argument("The selected basis does not contain both requested elements.");
	if (!SetAlgorithm(opt.alphaElectrons == opt.betaElectrons)) return;

	algorithm->reuseDensity = true;
	ApproachStart();

	for (position = m_start; !terminate && position < m_end; position += m_step)
	{
		SetBondLength(position);
		algorithm->Init(&molecule);
		if (terminate) return;

		double result = 0;
		try {
			result = algorithm->CalculateWithOptionalMp2(opt.computePostHF);
			if (terminate) return;
			if (!std::isfinite(result) || !std::isfinite(algorithm->HOMOEnergy))
				throw std::runtime_error("The solver returned a non-finite energy.");
		}
		catch (const std::runtime_error& e) {
			// One bad geometry must not discard the others. Leave the point out and report a convergence problem.
			if (!skipped[0])
				std::snprintf(skipped, sizeof(skipped), "The first failure is at bond length %.8g angstrom. %s", position, e.what());
			converged = false;
			continue;
		}

		if (!algorithm->converged) converged = false;
		results.emplace_back(position, result * Hartree, algorithm->HOMOEnergy * Hartree);
	}
}

void HartreeFockThread::Terminate()
{
	std::lock_guard<std::mutex> lock(algorithmMutex);
	terminate = true;
	if (algorithm) algorithm->terminate = true;
}

bool HartreeFockThread::Converged() const
{
	return converged;
}

double HartreeFockThread::ComputeAtom(const Systems::AtomWithShells& atom)
{
	atomicNumber = atom.Z;
	const auto [alphaE, betaE] = Chemistry::ChemUtils::GetGroundStateElectronsForZ(atom.Z);
	if (!SetAlgorithm(alphaE == betaE)) return 0;

	// Keep the molecule alive as long as the solver's integral repository.
	molecule.atoms.assign(1, atom);
	molecule.alphaElectrons = alphaE;
	molecule.betaElectrons = betaE;
	molecule.Init();
	algorithm->Init(&molecule);
	if (terminate) return 0;

	double result = 0;
	try {
		result = algorithm->CalculateWithOptionalMp2(opt.computePostHF);
	}
	catch (const std::runtime_error&) {
		// Only the binding energy needs the atoms, the scan results are still good.
		result = std::numeric_limits<double>::quiet_NaN();
	}
	if (terminate) return 0;

	if (!algorithm->converged || !std::isfinite(result)) converged = false;
	return result * Hartree;
}
