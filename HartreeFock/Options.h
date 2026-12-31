#pragma once

#include "BondLengthScan.h"
#include "PostHF.h"
#include "ElectronicSpectrum.h"

#include <cfloat>
#include <utility>
#include <vector>

// Append only. Values match the dialog's radio order and the saved profile settings.
enum class SpectrumTarget { Molecule = 0, Atom1, Atom2, HydrogenET };
enum class SpectrumMethod { CIS = 0, TDHF = 1, CISD = 2, EOMCCSD = 3, EOMCCSDTaStar = 4, DeltaSCF = 5, NOCI = 6, FCI, CASCI, CASSCF }; // CISD means CIS(D) here.

constexpr bool IsCISpectrum(SpectrumMethod method)
{
	return method == SpectrumMethod::FCI || method == SpectrumMethod::CASCI || method == SpectrumMethod::CASSCF;
}

constexpr HartreeFock::PostHFMethod CIMethod(SpectrumMethod method)
{
	switch (method) {
	case SpectrumMethod::FCI: return HartreeFock::PostHFMethod::FCI;
	case SpectrumMethod::CASCI: return HartreeFock::PostHFMethod::CASCI;
	case SpectrumMethod::CASSCF: return HartreeFock::PostHFMethod::CASSCF;
	default: throw std::invalid_argument("Expected an FCI, CASCI or CASSCF spectrum method.");
	}
}
static_assert(static_cast<int>(SpectrumMethod::NOCI) == 6 && static_cast<int>(SpectrumMethod::FCI) == 7 &&
	static_cast<int>(SpectrumMethod::CASCI) == 8 && static_cast<int>(SpectrumMethod::CASSCF) == 9);

class Options
{
public:
	Options();
	~Options();

	void Load();
	void Save();


	// Molecule

	CString m_atom1;
	CString m_atom2;
	bool twoAtom1;

	int basis; // Index in BasisSets::catalog
	// Persisted indices match both angular basis selectors.
	enum class AngularBasis { FromFile, Spherical, Cartesian };
	AngularBasis angularBasis = AngularBasis::FromFile;
	static bool Spherical(AngularBasis mode, bool fileDefault)
	{
		return mode == AngularBasis::FromFile ? fileDefault : mode == AngularBasis::Spherical;
	}
	bool Spherical(bool fileDefault) const { return Spherical(angularBasis, fileDefault); }
	int diffuseLayers = 0; // Additional layers beyond those in the selected file
	double bondAngle;

	int alphaElectrons;
	int betaElectrons;

	// also used for charting
	double XMaxBondLength;
	double XMinBondLength; // not really for chart, but for calculations

	// Hartree-Fock

	bool restricted;
	double alpha;
	double initialGuess;
	int iterations;
	bool addAsymmetry;
	double asymmetry;

	// Computation

	int nrThreads;
	bool useLotsOfMemory;
	int numberOfPoints; // Number of intervals in the saved scan range
	static constexpr int maxThreads = 256;

	BondLengthScan GetBondScan() const
	{
		return { XMinBondLength, XMaxBondLength, numberOfPoints };
	}

	// Charts

	int YMaxEnergy; // eV
	int YMinEnergy; // eV
	unsigned int YBigTicksEnergy;
	unsigned int YSmallTicksEnergy;

	unsigned int XBigTicksBondLength;
	unsigned int XSmallTicksBondLength;

	bool useSplines;

	bool displayHartrees;
	bool displayBohrs;

	int DisplayHOMOEnergy; // 0 - groundstate energy, 1 - HOMO energy, 2 - binding energy

	bool useOrthonormalBasis;
	bool useDIIS;
	bool enforceAtomicSymmetry;
	int maxDIISiterations;
	int normalIterAfterDIIS;

	bool computePostHF;
	HartreeFock::PostHFMethod postHFmethod = HartreeFock::PostHFMethod::MP2;
	int postHFRoot = 1; // One-based, including dark states

	HartreeFock::CISettings scanCI, spectrumCI;
	HartreeFock::CIScanQuantity ciQuantity = HartreeFock::CIScanQuantity::GroundTotal;

	bool CIScan() const { return computePostHF && HartreeFock::IsCI(postHFmethod); }
	bool ExcitationScan() const {
		return computePostHF && (HartreeFock::IsExcitation(postHFmethod) ||
			(CIScan() && ciQuantity == HartreeFock::CIScanQuantity::Gap));
	}
	bool ExcitedTotalScan() const {
		return CIScan() && ciQuantity == HartreeFock::CIScanQuantity::ExcitedTotal;
	}
	bool FollowCIState() const {
		return CIScan() && ciQuantity != HartreeFock::CIScanQuantity::GroundTotal && scanCI.followState;
	}
	std::pair<int,int> MolecularPopulations() const;
	// Fragment CAS spaces cannot be inferred from molecular indices.
	bool CanComputeFragments() const;
	bool PlotBinding() const { return DisplayHOMOEnergy == 2 && CanComputeFragments(); }
	bool PlotHOMO() const { return DisplayHOMOEnergy == 1 && !ExcitationScan() && !ExcitedTotalScan(); }

	// Absorption spectrum
	SpectrumTarget spectrumTarget = SpectrumTarget::Molecule;
	Options ForSpectrum(SpectrumTarget target) const;
	SpectrumMethod spectrumMethod = SpectrumMethod::CIS;
	Spectral::CISAlgorithm spectrumCISAlgorithm = Spectral::CISAlgorithm::Automatic;
	int spectrumMaxStates = 0;        // 0 selects all states
	double spectrumCutoffEV = 0.;    // 0 disables the excitation cutoff
	int spectrumHoleOffset = 0;      // HOMO minus this many occupied orbitals
	int spectrumParticleOffset = 0;  // LUMO plus this many virtual orbitals
	bool spectrumDeltaAlpha = true;
	bool spectrumCISGuided = false;
	int spectrumCISRoot = 1;         // one-based, including dark states
	int spectrumGuidedSpin = 0;      // 0 auto, 1 alpha, 2 beta
	bool spectrumUseMOM = false;     // false uses a fixed reference (IMOM)
	bool spectrumEstimateSinglet = false;
	bool spectrumSpinAdaptDipole = false;
	std::vector<int> spectrumNOCIRoots{ 1, 2, 3 };
	int spectrumNOCISpin = 0;        // 0 auto, 1 alpha, 2 beta
	bool spectrumNOCIUseMOM = false;
	bool spectrumNOCIMixGround = true;
	static bool ParseNOCIRoots(const CString& text, std::vector<int>& roots);
	static CString FormatNOCIRoots(const std::vector<int>& roots);
	bool spectrumDiffuseH = false;
	bool spectrumReducedMassH = true;
	double spectrumBondAngstrom = 0.; // 0 uses the scan minimum
	int spectrumUnit = 0;            // Spectral::SpectrumUnit, defaults to eV
	double spectrumMinEV = 0.;       // 0 selects an automatic bound
	double spectrumMaxEV = 0.;
	int spectrumLineShape = 0;        // 0 sticks, 1 Gaussian, 2 Lorentzian
	static constexpr double defaultFwhmEV = 0.2;
	double spectrumFwhmEV = defaultFwhmEV;

	// GDI+ stores chart coordinates as floats. Automatic bounds allow five widths.
	static bool ValidSpectrumWidth(double ev) { return ev >= FLT_MIN && 5. * ev <= FLT_MAX; }
	static bool ValidSpectrumLimit(double ev) { return ev == 0. || (ev >= FLT_MIN && ev <= FLT_MAX); }

protected:
	static double GetDouble(LPCTSTR param, double defval);
};

