#include "stdafx.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>

#include "RestrictedHartreeFock.h"
#include "UnrestrictedHartreeFock.h"
#include "RestrictedConfigurationIInteractionSingles.h"
#include "UnrestrictedConfigurationInteractionSingles.h"
#include "EOMCCSD.h"

#include "HartreeFockThread.h"
#include "HartreeFockDoc.h"
#include "ChemUtils.h"

#include "Constants.h"

HartreeFockThread::HartreeFockThread(const Options& options, CHartreeFockDoc* doc, int firstIndex, int endIndex)
	: terminate(false), m_Doc(doc), m_firstIndex(firstIndex), m_endIndex(endIndex), converged(true), opt(options),
	computeFirstAtom(false), computeSecondAtom(false), firstAtomEnergy(0), secondAtomEnergy(0)
{
	CT2CA psz1(options.m_atom1);
	std::string str1(psz1);
	const unsigned int Z1 = Chemistry::ChemUtils::GetZForAtom(str1);
	CT2CA psz2(options.m_atom2);
	std::string str2(psz2);
	const unsigned int Z2 = Chemistry::ChemUtils::GetZForAtom(str2);


	angle = options.bondAngle * M_PI / 180.;

	Chemistry::Basis* basisPtr = m_Doc->GetBasis(options);
	if (basisPtr)
	{
		if (const auto* atom = basisPtr->FindAtomByZ(Z1)) atom1 = *atom;
		if (const auto* atom = basisPtr->FindAtomByZ(Z2)) atom2 = *atom;
	}
}

void HartreeFockThread::PrepareMolecule()
{
	if (!atom1.Z || !atom2.Z)
		throw std::invalid_argument("The selected basis does not contain both requested elements.");

	// Generate once per worker. The isolated atoms used for binding energies
	// must have exactly the same basis as their copies in the molecule.
	if (opt.diffuseLayers)
	{
		const auto first = Chemistry::Basis::AddDiffuseLayers(atom1, opt.diffuseLayers);
		const auto second = Chemistry::Basis::AddDiffuseLayers(atom2, opt.diffuseLayers);
		if (!first && !second)
			throw std::invalid_argument("No eligible diffuse shells. Turn off Auto diffuse or change the basis.");
	}
	molecule.atoms = { atom1, atom2 };
	molecule.atoms[1].SetCenterForShells();
	if (opt.twoAtom1) molecule.atoms.push_back(atom1);
	molecule.alphaElectrons = opt.alphaElectrons;
	molecule.betaElectrons = opt.betaElectrons;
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
		if (spectrumRun)
		{
			auto& run = *spectrumRun;
			if (!run.HasReference()) CalculateSpectrum();

			if (!terminate)
			{
				using Shape = Spectral::ElectronicSpectrum::LineShape;
				run.spectrum.lineShape = static_cast<Shape>(opt.spectrumLineShape);
				run.spectrum.fwhmHartree = run.spectrum.lineShape == Shape::Stick
					? 0. : opt.spectrumFwhmEV / Hartree;
				run.plot = run.spectrum.absorptionPlot(static_cast<Spectral::SpectrumUnit>(opt.spectrumUnit),
					{ run.minEV, run.maxEV }, &terminate);

				// The GDI+ chart stores coordinates as floats.
				const auto& range = run.plot.range;
				if (!Options::ValidSpectrumLimit(range.lower) || !Options::ValidSpectrumLimit(range.upper) ||
					static_cast<float>(range.lower) >= static_cast<float>(range.upper))
					throw std::invalid_argument("The selected spectrum range cannot be displayed.");
				for (const auto& point : run.plot.points)
					if (!(point.second >= 0. && point.second <= FLT_MAX / 2.))
						throw std::invalid_argument("The spectral intensity is outside the chart's numeric range.");
			}
		}
		else {
			Scan();
			if (!terminate && computeFirstAtom) firstAtomEnergy = ComputeAtom(atom1);
			if (!terminate && computeSecondAtom) secondAtomEnergy = ComputeAtom(atom2);
		}
	}
	catch (const std::exception& e) {
		if (spectrumRun && spectrumRun->HasReference())
			std::snprintf(failure, sizeof(failure), "Could not plot the absorption spectrum. %s", e.what());
		else if (atomicNumber)
			std::snprintf(failure, sizeof(failure), "Atomic calculation failed for Z = %u. %s", atomicNumber, e.what());
		else if (spectrumRun && !(position > 0.))
			std::snprintf(failure, sizeof(failure), "Could not calculate the absorption spectrum. %s", e.what());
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
	if (!(length > 0.) || !std::isfinite(length))
		throw std::invalid_argument("A calculation requires a positive, finite bond length.");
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
void HartreeFockThread::ApproachStart(const BondLengthScan& scan)
{
	const double bigStep = (std::max)(0.5, scan.Step()); // Angstroms
	const double start = scan.Distance(m_firstIndex);

	for (position = scan.Distance(scan.FirstIndex()); !terminate && position < start - bigStep / 2.; position += bigStep)
	{
		SetBondLength(position);
		algorithm->Init(&molecule);
		algorithm->Calculate();
	}
}

void HartreeFockThread::Scan()
{
	const auto scan = opt.GetBondScan();
	position = scan.Distance(m_firstIndex);
	PrepareMolecule();
	if (!SetAlgorithm(opt.alphaElectrons == opt.betaElectrons)) return;

	algorithm->reuseDensity = true;
	ApproachStart(scan);

	for (int i = m_firstIndex; !terminate && i < m_endIndex; ++i)
	{
		position = scan.Distance(i);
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

void HartreeFockThread::CalculateSpectrum()
{
	auto& run = *spectrumRun;
	run.limits.validate();
	using Target = SpectrumRun::Target;

	if (run.target == Target::Molecule)
	{
		position = run.bondAngstrom;
		if (run.diffuseH)
			throw std::invalid_argument("Extra p shells require an isolated H atom.");
		PrepareMolecule();
		SetBondLength(position);
	}
	else
	{
		const auto& atom = run.target == Target::Atom1 ? atom1 : atom2;
		atomicNumber = atom.Z;
		if (!atomicNumber)
			throw std::invalid_argument("Missing atomic basis.");

		const auto [na, nb] =
			Chemistry::ChemUtils::GetGroundStateElectronsForZ(atomicNumber);
		molecule.atoms.assign(1, atom);
		molecule.alphaElectrons = na;
		molecule.betaElectrons = nb;

		if (opt.diffuseLayers)
		{
			if (run.diffuseH)
				throw std::invalid_argument("Turn off Auto diffuse to use the isolated hydrogen preset.");
			if (!Chemistry::Basis::AddDiffuseLayers(molecule.atoms.front(), opt.diffuseLayers))
				throw std::invalid_argument("No eligible diffuse shells on this atom. Turn off Auto diffuse or change the basis.");
		}
		else if (run.diffuseH)
		{
			if (atomicNumber != 1 || opt.basis != BasisSets::diffuseHIndex)
				throw std::invalid_argument("Select H and the 6-311++G** basis.");
			auto& h = molecule.atoms.front();
			for (double a : { 0.25, 0.25 / 3., 0.25 / 9. })
			{
				h.AddShell("P");
				auto& shell = h.shells.back();
				shell.AddGaussians(a);
				shell.Normalize();
			}
		}
	}

	molecule.Init();
	const auto n = molecule.CountNumberOfContractedGaussians();
	if (!n || molecule.alphaElectrons > n || molecule.betaElectrons > n)
		throw std::invalid_argument("Electron counts exceed the basis capacity.");

	if (!SetAlgorithm(molecule.alphaElectrons == molecule.betaElectrons)) return;
	algorithm->Init(&molecule);
	if (terminate) return;
	const double energy = algorithm->Calculate();
	if (terminate) return;
	if (!algorithm->converged || !std::isfinite(energy))
		throw std::runtime_error("Spectrum requires a converged HF solution.");

	auto* rhf = dynamic_cast<HartreeFock::RestrictedHartreeFock*>(algorithm.get());
	auto* uhf = dynamic_cast<HartreeFock::UnrestrictedHartreeFock*>(algorithm.get());
	if (!rhf && !uhf) throw std::logic_error("Unknown HF solver.");

	const bool triples = run.method == SpectrumMethod::EOMCCSDTaStar;
	if (run.method == SpectrumMethod::EOMCCSD || triples)
	{
		run.spectrum = rhf
			? HartreeFock::EOMCCSD(*rhf).spectrum(run.limits, triples)
			: HartreeFock::EOMCCSD(*uhf).spectrum(run.limits, triples);
	}
	else if (rhf)
	{
		HartreeFock::RestrictedConfigurationIInteractionSingles cis(rhf);
		if (!cis.Init()) throw std::runtime_error("RHF CIS setup failed.");
		if (terminate) return;
		switch (run.method)
		{
		case SpectrumMethod::CIS:
			run.spectrum = cis.getSingletCISSpectrum(run.limits);
			break;
		case SpectrumMethod::TDHF:
			run.spectrum = cis.getSingletTDHFSpectrum(run.limits);
			break;
		case SpectrumMethod::CISD:
			run.spectrum = cis.getSingletCISDSpectrum(run.limits);
			break;
		default:
			throw std::invalid_argument("Unknown spectrum method.");
		}
	}
	else
	{
		HartreeFock::UnrestrictedConfigurationInteractionSingles cis(*uhf);
		if (run.method == SpectrumMethod::CIS)
			run.spectrum = cis.getUCISSpectrum(nullptr, run.limits);
		else if (run.method == SpectrumMethod::TDHF)
			run.spectrum = cis.getUTDHFSpectrum(run.limits);
		else if (run.method == SpectrumMethod::CISD)
			run.spectrum = cis.getUCISDSpectrum(nullptr, run.limits);
		else
			throw std::invalid_argument("Unsupported unrestricted spectrum method.");
	}
}
