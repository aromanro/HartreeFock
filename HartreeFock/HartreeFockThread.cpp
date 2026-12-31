#include "stdafx.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>

#include "RestrictedHartreeFock.h"
#include "UnrestrictedHartreeFock.h"
#include "PostHF.h"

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
		molecule.spherical = options.Spherical(basisPtr->spherical);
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
	next->useOrthonormalBasis = opt.useOrthonormalBasis;
	next->UseDIIS = opt.useDIIS;
	next->enforceAtomicSymmetry = opt.enforceAtomicSymmetry;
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
				spectrumStage = L"Sampling absorption spectrum";
				using Shape = Spectral::ElectronicSpectrum::LineShape;
				run.spectrum.lineShape = static_cast<Shape>(opt.spectrumLineShape);
				run.spectrum.fwhmHartree = run.spectrum.lineShape == Shape::Stick
					? 0. : opt.spectrumFwhmEV / Hartree;
				const auto unit = static_cast<Spectral::SpectrumUnit>(opt.spectrumUnit);
				Spectral::SpectrumRange window{ run.minEV, run.maxEV };
				const auto& lines = run.spectrum.transitions;
				const auto dark = run.method == SpectrumMethod::NOCI || IsCISpectrum(run.method)
					? run.DarkStateCount() : 0;
				if (run.IsDarkDelta() || (dark && dark == lines.size()))
				{
					// The sampler cannot infer bounds from lines of zero weight.
					if (!window.upper)
						window.upper = 1.06 * (std::max)(window.lower, lines.back().getEnergyEV());
					if (dark && !window.lower && unit == Spectral::SpectrumUnit::Nanometer)
						window.lower = 0.94 * (std::min)(window.upper, lines.front().getEnergyEV());
				}

				if (dark)
				{
					// Keep the calculated moments for diagnostics and replotting. Omit
					// forbidden lines before broadening, even beside bright ones.
					auto visible = run.spectrum;
					auto& plotted = visible.transitions;
					plotted.erase(std::remove_if(plotted.begin(), plotted.end(),
						[&run](const auto& line) { return run.IsDarkLine(line); }), plotted.end());
					run.plot = visible.absorptionPlot(unit, window, &terminate);
				}
				else
				{
					run.plot = run.spectrum.absorptionPlot(unit, window, &terminate);
					if (run.IsDarkDelta()) run.plot.points.clear();
				}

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
			if (opt.CanComputeFragments())
			{
				if (!terminate && computeFirstAtom) firstAtomEnergy = ComputeAtom(atom1);
				if (!terminate && computeSecondAtom) secondAtomEnergy = ComputeAtom(atom2);
			}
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
		try {
			algorithm->Init(&molecule);
			if (!terminate) algorithm->CalculateStable();
		}
		catch (const std::runtime_error&) {
			// A failed warm-up point has no result. Keep the last usable density.
		}
	}
}

double HartreeFockThread::CalculatePoint(HartreeFock::CISequence* sequence, HartreeFock::CISequencePoint* corrected)
{
	const double energy = algorithm->CalculateStable();
	if (terminate) return energy;
	if (!algorithm->converged) throw std::runtime_error("SCF did not converge.");
	if (!opt.computePostHF) return energy;
	try {
		if (opt.CIScan()) {
			if (sequence)
				return sequence->Calculate(*algorithm, opt.postHFmethod, opt.postHFRoot, opt.scanCI, opt.ciQuantity);
			auto ci = opt.scanCI;
			// Separated neutral atoms have their own ground-state occupations.
			if (atomicNumber) ci.twiceSpin = HartreeFock::CISettings::minimumSpin;
			return HartreeFock::PostHFScanEnergy(*algorithm, opt.postHFmethod, opt.postHFRoot, ci, opt.ciQuantity, corrected);
		}
		return HartreeFock::PostHFScanEnergy(*algorithm, opt.postHFmethod, opt.postHFRoot);
	}
	catch (const std::domain_error& e) {
		// A singular denominator can be specific to one geometry. Structural
		// failures such as a CC workspace limit still stop the entire scan.
		throw std::runtime_error(e.what());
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

	std::optional<HartreeFock::CISequence> sequence;
	if (opt.FollowCIState()) sequence.emplace();
	const bool corrected = opt.CIScan() && CorrectCAS(opt.postHFmethod, opt.scanCI);
	for (int i = m_firstIndex; !terminate && i < m_endIndex; ++i)
	{
		position = scan.Distance(i);
		SetBondLength(position);
		double result = 0;
		HartreeFock::CISequencePoint point{};
		try {
			algorithm->Init(&molecule);
			if (terminate) return;
			result = CalculatePoint(sequence ? &*sequence : nullptr, corrected ? &point : nullptr);
			if (terminate) return;
			if (!std::isfinite(result) || !std::isfinite(algorithm->HOMOEnergy))
				throw std::runtime_error("The solver returned a non-finite energy.");
		}
		catch (const std::runtime_error& e) {
			// One bad geometry must not discard the others. Leave the point out and report a convergence problem.
			if (!skipped[0])
				std::snprintf(skipped, sizeof(skipped), "The first failure is at bond length %.8g angstrom. %s", position, e.what());
			converged = false;
			++pointsProcessed;
			continue;
		}

		results.emplace_back(position, result * Hartree, algorithm->HOMOEnergy * Hartree);
		if (sequence) trackedResults.push_back(sequence->Points().back());
		else if (corrected) trackedResults.push_back(point);
		++pointsProcessed;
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
	double result = 0;
	try {
		algorithm->Init(&molecule);
		if (terminate) return 0;
		result = CalculatePoint();
	}
	catch (const std::runtime_error&) {
		// Only the binding energy needs the atoms, the scan results are still good.
		result = std::numeric_limits<double>::quiet_NaN();
	}
	if (terminate) return 0;

	if (!algorithm->converged || !std::isfinite(result))
	{
		converged = false;
		return std::numeric_limits<double>::quiet_NaN();
	}
	return result * Hartree;
}

HartreeFock::HartreeFockAlgorithm* HartreeFockThread::PrepareSpectrumReference(const SpectrumRun& run)
{
	if (run.target == SpectrumTarget::Molecule)
	{
		position = run.bondAngstrom;
		if (run.diffuseH)
			throw std::invalid_argument("Extra p shells require an isolated H atom.");
		PrepareMolecule();
		SetBondLength(position);
	}
	else
	{
		const auto& atom = run.target == SpectrumTarget::Atom2 ? atom2 : atom1;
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

	if (!SetAlgorithm(molecule.alphaElectrons == molecule.betaElectrons)) return nullptr;
	algorithm->Init(&molecule);
	if (terminate) return nullptr;
	const double energy = algorithm->CalculateStable();
	if (terminate) return nullptr;
	if (!algorithm->converged || !std::isfinite(energy))
		throw std::runtime_error("Spectrum requires a converged HF solution.");
	return algorithm.get();
}

void HartreeFockThread::CalculateSpectrum()
{
	auto& run = *spectrumRun;
	if (run.method == SpectrumMethod::DeltaSCF || run.method == SpectrumMethod::NOCI) run.limits = {};
	else run.limits.validate();
	if (!PrepareSpectrumReference(run)) return;
	spectrumStage = L"Computing electronic transitions";
	// Apply the mass correction once, before the spectrum is cached for replotting.
	const auto absorption = [&](HartreeFock::PostHFMethod method) {
		auto* summary = IsCISpectrum(run.method) ? &run.ciSummary : nullptr;
		if (run.reducedMassH)
			return HartreeFock::OneElectronAtomicSpectrum(*algorithm, method, run.limits,
				HartreeFock::AtomicNuclearMassU(1), run.ci, summary);
		return HartreeFock::PostHFSpectrum(*algorithm, method, run.limits, run.ci, summary);
	};
	if (IsCISpectrum(run.method))
	{
		run.spectrum = absorption(CIMethod(run.method));
	}
	else if (run.method == SpectrumMethod::NOCI)
	{
		auto result = HartreeFock::CalculateNOCI(*algorithm, run.noci);
		if (terminate) return;
		run.nociSpin = result.spin;
		run.nociDiscarded = result.discarded;
		run.nociGroundShiftHartree = result.groundShiftHartree;
		run.spectrum = std::move(result.spectrum);
	}
	else if (run.method == SpectrumMethod::DeltaSCF)
	{
		auto result = HartreeFock::CalculateDeltaSCF(*algorithm, run.delta);
		if (terminate) return;
		run.delta.alpha = result.alpha;
		run.cisPairWeight = result.cisPairWeight;
		run.cisEnergyHartree = result.cisEnergyHartree;
		run.spinSquared = result.spinSquared;
		run.determinantOverlap = result.overlap;
		run.singletEnergyHartree = result.singletEnergyHartree;
		run.spinProjection = result.spinProjection;
		run.spectrum = std::move(result.spectrum);
	}
	else
	{
		// The absorption dialog keeps its own persisted numbering and limits.
		using HartreeFock::PostHFMethod;
		PostHFMethod method;
		switch (run.method)
		{
		case SpectrumMethod::CIS: method = PostHFMethod::CIS; break;
		case SpectrumMethod::TDHF: method = PostHFMethod::TDHF; break;
		case SpectrumMethod::CISD: method = PostHFMethod::CISD; break;
		case SpectrumMethod::EOMCCSD: method = PostHFMethod::EOMCCSD; break;
		case SpectrumMethod::EOMCCSDTaStar: method = PostHFMethod::EOMCCSDTaStar; break;
		default: throw std::invalid_argument("Unknown spectrum method.");
		}
		run.spectrum = absorption(method);
	}
}
