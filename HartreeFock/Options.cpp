#include "stdafx.h"
#include "Options.h"

#include "HartreeFock.h"
#include "BasisSets.h"
#include "Basis.h"
#include "ChemUtils.h"

#include <algorithm>
#include <cerrno>
#include <climits>
#include <cwchar>
#include <set>
#include <cmath>

namespace {
	HartreeFock::CISettings LoadCI(LPCTSTR key)
	{
		using namespace HartreeFock;
		CISettings ci;
		try {
			ci.inactive = CIText::orbitals(theApp.GetProfileString(key, L"Inactive").GetString());
			ci.active = CIText::orbitals(theApp.GetProfileString(key, L"Active").GetString());
			if (!ci.active.empty()) CIText::validateLists(ci);
			ci.frozen = CIText::orbitals(theApp.GetProfileString(key, L"Frozen").GetString());
			ci.weights = CIText::weights(theApp.GetProfileString(key, L"Weights", L"1").GetString());
			ci.twiceSpin = CIText::spin(theApp.GetProfileString(key, L"TwiceSpin", L"auto").GetString());
			CIText::readCorrection(ci, theApp.GetProfileInt(key, L"PTMethod", 0),
				theApp.GetProfileString(key, L"PTFrozenInactive").GetString(),
				theApp.GetProfileInt(key, L"PTShift", 0),
				theApp.GetProfileString(key, L"PTShiftHartree", L"0").GetString());
			const UINT budget = theApp.GetProfileInt(key, L"WorkspaceMiB", 0);
			if (budget <= INT_MAX) ci.workspaceMiB = static_cast<int>(budget);
		}
		catch (const std::invalid_argument&) {
			// A damaged CAS selection requires an explicit new active list.
			return {};
		}
		return ci;
	}

	void SaveCI(LPCTSTR key, const HartreeFock::CISettings& ci)
	{
		using namespace HartreeFock;
		theApp.WriteProfileString(key, L"Inactive", CIText::format(ci.inactive, 1).c_str());
		theApp.WriteProfileString(key, L"Active", CIText::format(ci.active, 1).c_str());
		theApp.WriteProfileString(key, L"Frozen", CIText::format(ci.frozen, 1).c_str());
		theApp.WriteProfileString(key, L"Weights", CIText::format(ci.weights, 0).c_str());
		theApp.WriteProfileString(key, L"TwiceSpin", CIText::spin(ci.twiceSpin).c_str());
		theApp.WriteProfileInt(key, L"PTMethod", static_cast<int>(ci.correction));
		theApp.WriteProfileString(key, L"PTFrozenInactive", CIText::format(ci.frozenInactive, 1).c_str());
		theApp.WriteProfileInt(key, L"PTShift", static_cast<int>(ci.shift));
		theApp.WriteProfileString(key, L"PTShiftHartree", CIText::format<double>({ci.shiftHartree}, 0).c_str());
		theApp.WriteProfileInt(key, L"WorkspaceMiB", ci.workspaceMiB);
	}
}

Options Options::ForSpectrum(SpectrumTarget target) const
{
	// Both CI preview and the worker need the same atom and basis. Keep the
	// molecule and its augmentation settings unchanged in the user's profile.
	Options result = *this;
	result.spectrumTarget = target;
	if (target == SpectrumTarget::HydrogenET)
	{
		result.m_atom1 = L"H";
		result.basis = BasisSets::hydrogenETIndex;
		result.diffuseLayers = 0;
		result.spectrumDiffuseH = false;
	}
	return result;
}

std::pair<int,int> Options::MolecularPopulations() const
{
	if (alphaElectrons || betaElectrons) return {alphaElectrons, betaElectrons};
	// Match Molecule::Init when both populations are left unspecified.
	using Chemistry::ChemUtils;
	const int n = (twoAtom1 ? 2 : 1) * ChemUtils::GetZForAtom(CStringA(m_atom1).GetString()) +
		ChemUtils::GetZForAtom(CStringA(m_atom2).GetString());
	return {n / 2, n - n / 2};
}

bool Options::CanComputeFragments() const
{
	if (ExcitationScan() || ExcitedTotalScan()) return false;
	if (!CIScan()) return true;
	if (postHFmethod != HartreeFock::PostHFMethod::FCI) return false;
	// ComputeAtom uses neutral ground-state atoms. Reject a different total
	// charge or a molecular spin unreachable from those fragment spins.
	using Chemistry::ChemUtils;
	const auto first = ChemUtils::GetZForAtom(CStringA(m_atom1).GetString());
	const auto second = ChemUtils::GetZForAtom(CStringA(m_atom2).GetString());
	if (!first || !second || alphaElectrons < 0 || betaElectrons < 0 ||
		static_cast<unsigned>(alphaElectrons) + betaElectrons != first * (twoAtom1 ? 2 : 1) + second)
		return false;
	const int a = ChemUtils::GetUnpairedElectronsForZ(first);
	const int b = ChemUtils::GetUnpairedElectronsForZ(second);
	if (scanCI.twiceSpin == HartreeFock::CISettings::allSpins) return false;
	const int spin = scanCI.twiceSpin == HartreeFock::CISettings::minimumSpin
		? std::abs(alphaElectrons - betaElectrons) : scanCI.twiceSpin;
	const int total = a * (twoAtom1 ? 2 : 1) + b;
	return spin >= 2 * (std::max)(a, b) - total && spin <= total && (total - spin) % 2 == 0;
}

Options::Options()
	:
	// Molecule
	m_atom1("H"),
	m_atom2("O"),
	twoAtom1(true),
	basis(BasisSets::defaultIndex),
	bondAngle(104.48),
	alphaElectrons(5),
	betaElectrons(5),
	// also used for charting
	XMaxBondLength(3), // Angstroms
	XMinBondLength(0.5), // not really for chart, but for calculations

	// Hartree-Fock
	restricted(true),
	alpha(0.5),
	initialGuess(0.),
	iterations(3000),
	addAsymmetry(false),
	asymmetry(0.1),


	// Computation
	nrThreads(4),
	useLotsOfMemory(true),
	numberOfPoints(80),

	// Charts
	YMaxEnergy(-1700), //eV
	YMinEnergy(-2400), //eV
	YBigTicksEnergy(8),
	YSmallTicksEnergy(2),
	XBigTicksBondLength(10),
	XSmallTicksBondLength(2),
	useSplines(false),
	displayHartrees(false),
	displayBohrs(false),
	DisplayHOMOEnergy(0),
	useOrthonormalBasis(false),
	useDIIS(true),
	enforceAtomicSymmetry(true),
	maxDIISiterations(1000),
	normalIterAfterDIIS(0),
	computePostHF(false)
{
}


Options::~Options()
{
}


bool Options::ParseNOCIRoots(const CString& text, std::vector<int>& roots)
{
	// Preserve input order. Reject missing entries, repeated roots and overflow.
	std::vector<int> parsed;
	std::set<int> seen;
	int first = 0;
	for (;;)
	{
		const int comma = text.Find(L',', first);
		CString token = comma < 0 ? text.Mid(first) : text.Mid(first, comma - first);
		token.Trim();
		if (token.IsEmpty() || token[0] < L'0' || token[0] > L'9') return false;
		wchar_t* end;
		errno = 0;
		const long root = std::wcstol(token, &end, 10);
		if (*end || errno == ERANGE || root <= 0 || !seen.insert(root).second) return false;
		parsed.push_back(root);
		if (comma < 0) break;
		first = comma + 1;
	}
	roots.swap(parsed);
	return true;
}

CString Options::FormatNOCIRoots(const std::vector<int>& roots)
{
	CString result;
	for (int root : roots)
		result.AppendFormat(result.IsEmpty() ? L"%d" : L", %d", root);
	return result;
}

void Options::Load()
{
	// Molecule
	m_atom1 = theApp.GetProfileString(L"options", L"Atom1", L"H");
	m_atom2 = theApp.GetProfileString(L"options", L"Atom2", L"O");
	twoAtom1 = 1 == theApp.GetProfileInt(L"options", L"TwoAtom1", 1);
	basis = theApp.GetProfileInt(L"options", L"Basis", BasisSets::defaultIndex);
	if (!BasisSets::valid(basis)) basis = BasisSets::defaultIndex;
	// Existing profiles predate spherical functions. Keep their calculations
	// Cartesian until the user chooses the basis file convention or overrides it.
	const bool previous = theApp.GetProfileInt(L"options", L"Basis", -1) != UINT_MAX;
	const auto angular = theApp.GetProfileInt(L"options", L"AngularBasis",
		static_cast<int>(previous ? AngularBasis::Cartesian : AngularBasis::FromFile));
	angularBasis = angular <= static_cast<UINT>(AngularBasis::Cartesian)
		? static_cast<AngularBasis>(angular) : AngularBasis::FromFile;
	const auto layers = theApp.GetProfileInt(L"options", L"DiffuseLayers", 0);
	diffuseLayers = layers <= Chemistry::Basis::maxDiffuseLayers ? static_cast<int>(layers) : 0;
	bondAngle = GetDouble(L"BondAngle", 104.474);
	alphaElectrons = theApp.GetProfileInt(L"options", L"AlphaElectrons", 5);
	betaElectrons = theApp.GetProfileInt(L"options", L"BetaElectrons", 5);

	XMaxBondLength = GetDouble(L"XMaxBondLength", 3);
	XMinBondLength = GetDouble(L"XMinBondLength", 0.3);

	// Hartree-Fock
	restricted = 1 == theApp.GetProfileInt(L"options", L"Restricted", 1);
	alpha = GetDouble(L"Alpha", 0.3);
	initialGuess = GetDouble(L"InitialGuess", 1.75);
	iterations = theApp.GetProfileInt(L"options", L"MaxIterations", 3000);
	asymmetry = GetDouble(L"Asymmetry", 0.1);
	addAsymmetry = 1 == theApp.GetProfileInt(L"options", L"AddAsymmetry", 0);

	// computations
	nrThreads = theApp.GetProfileInt(L"options", L"NrThreads", 4);
	useLotsOfMemory = 1 == theApp.GetProfileInt(L"options", L"UseLotsOfMemory", 1);
	numberOfPoints = theApp.GetProfileInt(L"options", L"NrPoints", 80);

	// charts
	YMaxEnergy = theApp.GetProfileInt(L"options", L"YMaxEnergy", -2000);
	YMinEnergy = theApp.GetProfileInt(L"options", L"YMinEnergy", -2070);
	YBigTicksEnergy = theApp.GetProfileInt(L"options", L"YBigTicksEnergy", 7);
	YSmallTicksEnergy = theApp.GetProfileInt(L"options", L"YSmallTicksEnergy", 2);
	XBigTicksBondLength = theApp.GetProfileInt(L"options", L"XBigTicksBondLengths", 6);
	XSmallTicksBondLength = theApp.GetProfileInt(L"options", L"XSmallTicksBondLength", 2);
	useSplines = 1 == theApp.GetProfileInt(L"options", L"UseSplines", 1);
	displayHartrees = 1 == theApp.GetProfileInt(L"options", L"DisplayHartrees", 0);
	displayBohrs = 1 == theApp.GetProfileInt(L"options", L"DisplayBohrs", 0);

	DisplayHOMOEnergy = theApp.GetProfileInt(L"options", L"DisplayHOMOEnergy", 0);

	useOrthonormalBasis = 1 == theApp.GetProfileInt(L"options", L"UseOrthonormalBasis", 0);
	useDIIS = 1 == theApp.GetProfileInt(L"options", L"UseDIIS", 1);
	enforceAtomicSymmetry = 1 == theApp.GetProfileInt(L"options", L"EnforceAtomicSymmetry", 1);
	maxDIISiterations = theApp.GetProfileInt(L"options", L"MaxDIISiterations", 1000);
	normalIterAfterDIIS = theApp.GetProfileInt(L"options", L"NormalIterAfterDIIS", 0);
	computePostHF = 1 == theApp.GetProfileInt(L"options", L"ComputePostHF", 0);
	const int scanMethod = static_cast<int>(theApp.GetProfileInt(L"options", L"PostHFmethod", 0));
	postHFmethod = HartreeFock::ValidPostHFMethod(scanMethod)
		? static_cast<HartreeFock::PostHFMethod>(scanMethod) : HartreeFock::PostHFMethod::MP2;
	const UINT scanRoot = theApp.GetProfileInt(L"options", L"PostHFRoot", 1);
	postHFRoot = scanRoot >= 1 && scanRoot <= HartreeFock::maxPostHFRoot ? static_cast<int>(scanRoot) : 1;
	const UINT quantity = theApp.GetProfileInt(L"options", L"CIQuantity", 0);
	ciQuantity = quantity <= static_cast<UINT>(HartreeFock::CIScanQuantity::ExcitedTotal)
		? static_cast<HartreeFock::CIScanQuantity>(quantity) : HartreeFock::CIScanQuantity::GroundTotal;
	scanCI = LoadCI(L"options\\ScanCI");
	scanCI.followState = theApp.GetProfileInt(L"options\\ScanCI", L"FollowState", 0) == 1;
	spectrumCI = LoadCI(L"options\\SpectrumCI");

	// Absorption spectrum
	const UINT target = theApp.GetProfileInt(L"options", L"SpectrumTarget", 0);
	spectrumTarget = target <= static_cast<UINT>(SpectrumTarget::HydrogenET)
		? static_cast<SpectrumTarget>(target) : SpectrumTarget::Molecule;
	const int legacy = theApp.GetProfileInt(L"options", L"SpectrumTDHF", 0) == 1 ? 1 : 0;
	const UINT method = theApp.GetProfileInt(L"options", L"SpectrumMethod", legacy);
	spectrumMethod = method <= static_cast<UINT>(SpectrumMethod::CASSCF)
		? static_cast<SpectrumMethod>(method) : SpectrumMethod::CIS;
	auto nonnegative = [](const wchar_t* key) {
		const UINT value = theApp.GetProfileInt(L"options", key, 0);
		return value <= INT_MAX ? static_cast<int>(value) : 0;
	};
	const auto cisAlgorithm = theApp.GetProfileInt(L"options", L"SpectrumCISAlgorithm", 0);
	spectrumCISAlgorithm = cisAlgorithm <= static_cast<UINT>(Spectral::CISAlgorithm::Davidson)
		? static_cast<Spectral::CISAlgorithm>(cisAlgorithm) : Spectral::CISAlgorithm::Automatic;
	spectrumMaxStates = nonnegative(L"SpectrumMaxStates");
	spectrumHoleOffset = nonnegative(L"SpectrumHoleOffset");
	spectrumParticleOffset = nonnegative(L"SpectrumParticleOffset");
	spectrumDeltaAlpha = theApp.GetProfileInt(L"options", L"SpectrumDeltaAlpha", 1) != 0;
	spectrumCISGuided = theApp.GetProfileInt(L"options", L"SpectrumCISGuided", 0) == 1;
	spectrumCISRoot = (std::max)(1, nonnegative(L"SpectrumCISRoot"));
	spectrumGuidedSpin = nonnegative(L"SpectrumGuidedSpin");
	if (spectrumGuidedSpin > 2) spectrumGuidedSpin = 0;
	spectrumUseMOM = theApp.GetProfileInt(L"options", L"SpectrumUseMOM", 0) == 1;
	spectrumEstimateSinglet = theApp.GetProfileInt(L"options", L"SpectrumEstimateSinglet", 0) == 1;
	spectrumSpinAdaptDipole = theApp.GetProfileInt(L"options", L"SpectrumSpinAdaptDipole", 0) == 1;
	if (!ParseNOCIRoots(theApp.GetProfileString(L"options", L"SpectrumNOCIRoots"), spectrumNOCIRoots))
		spectrumNOCIRoots = { 1, 2, 3 };
	spectrumNOCISpin = nonnegative(L"SpectrumNOCISpin");
	if (spectrumNOCISpin > 2) spectrumNOCISpin = 0;
	spectrumNOCIUseMOM = theApp.GetProfileInt(L"options", L"SpectrumNOCIUseMOM", 0) == 1;
	spectrumNOCIMixGround = theApp.GetProfileInt(L"options", L"SpectrumNOCIMixGround", 1) != 0;
	spectrumCutoffEV = GetDouble(L"SpectrumCutoffEV", 0.);
	if (!std::isfinite(spectrumCutoffEV) || spectrumCutoffEV < 0.)
		spectrumCutoffEV = 0.;
	spectrumReducedMassH = theApp.GetProfileInt(L"options", L"SpectrumReducedMassH", 1) == 1;
	spectrumDiffuseH = theApp.GetProfileInt(L"options", L"SpectrumDiffuseH", 0) == 1;
	spectrumBondAngstrom = GetDouble(L"SpectrumBondAngstrom", 0.);
	const UINT unit = theApp.GetProfileInt(L"options", L"SpectrumUnit", 0);
	spectrumUnit = unit < static_cast<UINT>(Spectral::SpectrumUnit::Count) ? static_cast<int>(unit) : 0;
	spectrumMinEV = GetDouble(L"SpectrumMinEV", 0.);
	spectrumMaxEV = GetDouble(L"SpectrumMaxEV", 0.);
	const UINT shape = theApp.GetProfileInt(L"options", L"SpectrumLineShape", 0);
	spectrumLineShape = shape <= 2 ? static_cast<int>(shape) : 0;
	spectrumFwhmEV = GetDouble(L"SpectrumFwhmEV", defaultFwhmEV);
	if (!ValidSpectrumWidth(spectrumFwhmEV))
		spectrumFwhmEV = defaultFwhmEV;

	if (!std::isfinite(spectrumBondAngstrom) || spectrumBondAngstrom < 0.)
		spectrumBondAngstrom = 0.;
	if (!ValidSpectrumLimit(spectrumMaxEV))
		spectrumMaxEV = 0.;
	if (!ValidSpectrumLimit(spectrumMinEV) || (spectrumMaxEV > 0. && spectrumMinEV >= spectrumMaxEV))
		spectrumMinEV = 0.;
}


void Options::Save()
{
	// Molecule
	theApp.WriteProfileString(L"options", L"Atom1", m_atom1);
	theApp.WriteProfileString(L"options", L"Atom2", m_atom2);
	theApp.WriteProfileInt(L"options", L"TwoAtom1", twoAtom1 ? 1 : 0);
	theApp.WriteProfileInt(L"options", L"Basis", basis);
	theApp.WriteProfileInt(L"options", L"AngularBasis", static_cast<int>(angularBasis));
	theApp.WriteProfileInt(L"options", L"DiffuseLayers", diffuseLayers);
	theApp.WriteProfileBinary(L"options", L"BondAngle", (LPBYTE)&bondAngle, sizeof(double));
	theApp.WriteProfileInt(L"options", L"AlphaElectrons", alphaElectrons);
	theApp.WriteProfileInt(L"options", L"BetaElectrons", betaElectrons);

	theApp.WriteProfileBinary(L"options", L"XMaxBondLength", (LPBYTE)&XMaxBondLength, sizeof(double));
	theApp.WriteProfileBinary(L"options", L"XMinBondLength", (LPBYTE)&XMinBondLength, sizeof(double));

	// Hartree-Fock
	theApp.WriteProfileInt(L"options", L"Restricted", restricted ? 1 : 0);
	theApp.WriteProfileBinary(L"options", L"Alpha", (LPBYTE)&alpha, sizeof(double));
	theApp.WriteProfileBinary(L"options", L"InitialGuess", (LPBYTE)&initialGuess, sizeof(double));
	theApp.WriteProfileInt(L"options", L"MaxIterations", iterations);
	theApp.WriteProfileBinary(L"options", L"Asymmetry", (LPBYTE)&asymmetry, sizeof(double));
	theApp.WriteProfileInt(L"options", L"AddAsymmetry", addAsymmetry ? 1 : 0);

	// computations
	theApp.WriteProfileInt(L"options", L"NrThreads", nrThreads);
	theApp.WriteProfileInt(L"options", L"UseLotsOfMemory", useLotsOfMemory ? 1 : 0);
	theApp.WriteProfileInt(L"options", L"NrPoints", numberOfPoints);

	// charts
	theApp.WriteProfileInt(L"options", L"YMaxEnergy", YMaxEnergy);
	theApp.WriteProfileInt(L"options", L"YMinEnergy", YMinEnergy);
	theApp.WriteProfileInt(L"options", L"YBigTicksEnergy", YBigTicksEnergy);
	theApp.WriteProfileInt(L"options", L"YSmallTicksEnergy", YSmallTicksEnergy);
	theApp.WriteProfileInt(L"options", L"XBigTicksBondLengths", XBigTicksBondLength);
	theApp.WriteProfileInt(L"options", L"XSmallTicksBondLength", XSmallTicksBondLength);
	theApp.WriteProfileInt(L"options", L"UseSplines", useSplines ? 1 : 0);
	theApp.WriteProfileInt(L"options", L"DisplayHartrees", displayHartrees ? 1 : 0);
	theApp.WriteProfileInt(L"options", L"DisplayBohrs", displayBohrs ? 1 : 0);

	theApp.WriteProfileInt(L"options", L"DisplayHOMOEnergy", DisplayHOMOEnergy);

	theApp.WriteProfileInt(L"options", L"UseOrthonormalBasis", useOrthonormalBasis ? 1 : 0);
	theApp.WriteProfileInt(L"options", L"UseDIIS", useDIIS ? 1 : 0);
	theApp.WriteProfileInt(L"options", L"EnforceAtomicSymmetry", enforceAtomicSymmetry ? 1 : 0);
	theApp.WriteProfileInt(L"options", L"MaxDIISiterations", maxDIISiterations);
	theApp.WriteProfileInt(L"options", L"NormalIterAfterDIIS", normalIterAfterDIIS);
	theApp.WriteProfileInt(L"options", L"ComputePostHF", computePostHF ? 1 : 0);
	theApp.WriteProfileInt(L"options", L"PostHFmethod", static_cast<int>(postHFmethod));
	theApp.WriteProfileInt(L"options", L"PostHFRoot", postHFRoot);
	theApp.WriteProfileInt(L"options", L"CIQuantity", static_cast<int>(ciQuantity));
	SaveCI(L"options\\ScanCI", scanCI);
	theApp.WriteProfileInt(L"options\\ScanCI", L"FollowState", scanCI.followState ? 1 : 0);
	SaveCI(L"options\\SpectrumCI", spectrumCI);

	// Absorption spectrum
	theApp.WriteProfileInt(L"options", L"SpectrumTarget", static_cast<int>(spectrumTarget));
	theApp.WriteProfileInt(L"options", L"SpectrumMethod", static_cast<int>(spectrumMethod));
	theApp.WriteProfileInt(L"options", L"SpectrumCISAlgorithm", static_cast<int>(spectrumCISAlgorithm));
	theApp.WriteProfileInt(L"options", L"SpectrumMaxStates", spectrumMaxStates);
	theApp.WriteProfileInt(L"options", L"SpectrumHoleOffset", spectrumHoleOffset);
	theApp.WriteProfileInt(L"options", L"SpectrumParticleOffset", spectrumParticleOffset);
	theApp.WriteProfileInt(L"options", L"SpectrumDeltaAlpha", spectrumDeltaAlpha);
	theApp.WriteProfileInt(L"options", L"SpectrumCISGuided", spectrumCISGuided);
	theApp.WriteProfileInt(L"options", L"SpectrumCISRoot", spectrumCISRoot);
	theApp.WriteProfileInt(L"options", L"SpectrumGuidedSpin", spectrumGuidedSpin);
	theApp.WriteProfileInt(L"options", L"SpectrumUseMOM", spectrumUseMOM);
	theApp.WriteProfileInt(L"options", L"SpectrumEstimateSinglet", spectrumEstimateSinglet);
	theApp.WriteProfileInt(L"options", L"SpectrumSpinAdaptDipole", spectrumSpinAdaptDipole);
	theApp.WriteProfileString(L"options", L"SpectrumNOCIRoots", FormatNOCIRoots(spectrumNOCIRoots));
	theApp.WriteProfileInt(L"options", L"SpectrumNOCISpin", spectrumNOCISpin);
	theApp.WriteProfileInt(L"options", L"SpectrumNOCIUseMOM", spectrumNOCIUseMOM);
	theApp.WriteProfileInt(L"options", L"SpectrumNOCIMixGround", spectrumNOCIMixGround);
	theApp.WriteProfileBinary(L"options", L"SpectrumCutoffEV",
		reinterpret_cast<LPBYTE>(&spectrumCutoffEV), sizeof(spectrumCutoffEV));
	theApp.WriteProfileInt(L"options", L"SpectrumDiffuseH", spectrumDiffuseH);
	theApp.WriteProfileInt(L"options", L"SpectrumReducedMassH", spectrumReducedMassH);
	theApp.WriteProfileBinary(L"options", L"SpectrumBondAngstrom",
		reinterpret_cast<LPBYTE>(&spectrumBondAngstrom), sizeof(spectrumBondAngstrom));
	theApp.WriteProfileInt(L"options", L"SpectrumUnit", spectrumUnit);
	theApp.WriteProfileBinary(L"options", L"SpectrumMinEV",
		reinterpret_cast<LPBYTE>(&spectrumMinEV), sizeof(spectrumMinEV));
	theApp.WriteProfileBinary(L"options", L"SpectrumMaxEV",
		reinterpret_cast<LPBYTE>(&spectrumMaxEV), sizeof(spectrumMaxEV));
	theApp.WriteProfileInt(L"options", L"SpectrumLineShape", spectrumLineShape);
	theApp.WriteProfileBinary(L"options", L"SpectrumFwhmEV",
		reinterpret_cast<LPBYTE>(&spectrumFwhmEV), sizeof(spectrumFwhmEV));
}

double Options::GetDouble(LPCTSTR param, double defval)
{
	double val = defval;

	UINT sz = 0;
	LPBYTE buf = nullptr;

	if (theApp.GetProfileBinary(L"options", param, &buf, &sz))
	{
		if (sizeof(double) == sz) val = *((double*)buf);
		delete[] buf;
	}

	return val;
}
