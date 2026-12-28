#include "stdafx.h"
#include "Options.h"

#include "HartreeFock.h"
#include "BasisSets.h"
#include "Basis.h"
#include "ElectronicSpectrum.h"

#include <climits>
#include <cmath>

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
	useDIIS(true),
	maxDIISiterations(1000),
	normalIterAfterDIIS(0),
	computePostHF(false),
	postHFmethod(0)
{
}


Options::~Options()
{
}


void Options::Load()
{
	// Molecule
	m_atom1 = theApp.GetProfileString(L"options", L"Atom1", L"H");
	m_atom2 = theApp.GetProfileString(L"options", L"Atom2", L"O");
	twoAtom1 = 1 == theApp.GetProfileInt(L"options", L"TwoAtom1", 1);
	basis = theApp.GetProfileInt(L"options", L"Basis", BasisSets::defaultIndex);
	if (!BasisSets::valid(basis)) basis = BasisSets::defaultIndex;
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

	useDIIS = 1 == theApp.GetProfileInt(L"options", L"UseDIIS", 1);
	maxDIISiterations = theApp.GetProfileInt(L"options", L"MaxDIISiterations", 1000);
	normalIterAfterDIIS = theApp.GetProfileInt(L"options", L"NormalIterAfterDIIS", 0);
	computePostHF = 1 == theApp.GetProfileInt(L"options", L"ComputePostHF", 0);
	postHFmethod = theApp.GetProfileInt(L"options", L"PostHFmethod", 0);

	// Absorption spectrum
	const UINT target = theApp.GetProfileInt(L"options", L"SpectrumTarget", 0);
	spectrumTarget = target <= 2 ? static_cast<int>(target) : 0;
	const int legacy = theApp.GetProfileInt(L"options", L"SpectrumTDHF", 0) == 1 ? 1 : 0;
	const UINT method = theApp.GetProfileInt(L"options", L"SpectrumMethod", legacy);
	spectrumMethod = method <= static_cast<UINT>(SpectrumMethod::EOMCCSDTaStar)
		? static_cast<SpectrumMethod>(method) : SpectrumMethod::CIS;
	const UINT states = theApp.GetProfileInt(L"options", L"SpectrumMaxStates", 0);
	spectrumMaxStates = states <= INT_MAX ? static_cast<int>(states) : 0;
	spectrumCutoffEV = GetDouble(L"SpectrumCutoffEV", 0.);
	if (!std::isfinite(spectrumCutoffEV) || spectrumCutoffEV < 0.)
		spectrumCutoffEV = 0.;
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

	theApp.WriteProfileInt(L"options", L"UseDIIS", useDIIS ? 1 : 0);
	theApp.WriteProfileInt(L"options", L"MaxDIISiterations", maxDIISiterations);
	theApp.WriteProfileInt(L"options", L"NormalIterAfterDIIS", normalIterAfterDIIS);
	theApp.WriteProfileInt(L"options", L"ComputePostHF", computePostHF ? 1 : 0);
	theApp.WriteProfileInt(L"options", L"PostHFmethod", postHFmethod);

	// Absorption spectrum
	theApp.WriteProfileInt(L"options", L"SpectrumTarget", spectrumTarget);
	theApp.WriteProfileInt(L"options", L"SpectrumMethod", static_cast<int>(spectrumMethod));
	theApp.WriteProfileInt(L"options", L"SpectrumMaxStates", spectrumMaxStates);
	theApp.WriteProfileBinary(L"options", L"SpectrumCutoffEV",
		reinterpret_cast<LPBYTE>(&spectrumCutoffEV), sizeof(spectrumCutoffEV));
	theApp.WriteProfileInt(L"options", L"SpectrumDiffuseH", spectrumDiffuseH);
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
