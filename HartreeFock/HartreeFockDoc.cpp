
// HartreeFockDoc.cpp : implementation of the CHartreeFockDoc class
//

#include "stdafx.h"

#include "MathUtils.h"

#include "GaussianOrbital.h"
#include "Molecule.h"
#include "IntegralsRepository.h"
#include "QuantumMatrix.h"

#include "BoysFunction.h"

#include "RestrictedHartreeFock.h"
#include "UnrestrictedHartreeFock.h"

#include "Constants.h"
#include "ChemUtils.h"


// SHARED_HANDLERS can be defined in an ATL project implementing preview, thumbnail
// and search filter handlers and allows sharing of document code with that project.
#ifndef SHARED_HANDLERS
#include "HartreeFock.h"
#endif

#include "HartreeFockDoc.h"
#include "CalculationProgress.h"
#include "HartreeFockView.h"
#include "CISettingsDialog.h"
#include "ElectronicSolverPolicy.h"
#include "PropertyDialog.h"
#include "PolarizabilityDialog.h"

#include <algorithm>
#include <cerrno>
#include <cmath>
#include <cwchar>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <tuple>

#include <propkey.h>

//#include "Tests.h"
#include "Test.h"


#ifdef _DEBUG
#define new DEBUG_NEW
#endif

// CHartreeFockDoc

IMPLEMENT_DYNCREATE(CHartreeFockDoc, CDocument)

BEGIN_MESSAGE_MAP(CHartreeFockDoc, CDocument)
	ON_COMMAND(ID_COMPUTATION_START, &CHartreeFockDoc::OnComputationStart)
	ON_UPDATE_COMMAND_UI(ID_COMPUTATION_START, &CHartreeFockDoc::OnUpdateComputationStart)
	ON_COMMAND(ID_COMPUTATION_SPECTRUM, &CHartreeFockDoc::OnSpectrum)
	ON_COMMAND(ID_COMPUTATION_POLARIZABILITY, &CHartreeFockDoc::OnPolarizability)
	ON_UPDATE_COMMAND_UI(ID_COMPUTATION_POLARIZABILITY, &CHartreeFockDoc::OnUpdateSpectrum)
	ON_COMMAND(ID_COMPUTATION_PROPERTIES, &CHartreeFockDoc::OnProperties)
	ON_UPDATE_COMMAND_UI(ID_COMPUTATION_PROPERTIES, &CHartreeFockDoc::OnUpdateSpectrum)
	ON_COMMAND(ID_COMPUTATION_REPLOT_PROPERTIES, &CHartreeFockDoc::OnReplotProperties)
	ON_UPDATE_COMMAND_UI(ID_COMPUTATION_REPLOT_PROPERTIES, &CHartreeFockDoc::OnUpdateReplotProperties)
	ON_UPDATE_COMMAND_UI(ID_COMPUTATION_SPECTRUM, &CHartreeFockDoc::OnUpdateSpectrum)
END_MESSAGE_MAP()


// CHartreeFockDoc construction/destruction

CHartreeFockDoc::CHartreeFockDoc()
	: convergenceProblem(false), runningThreads(0), atomsEnergy(0)
{
}

CHartreeFockDoc::~CHartreeFockDoc()
{
	StopThreads(true);
}

BOOL CHartreeFockDoc::OnNewDocument()
{
	if (!CDocument::OnNewDocument())
		return FALSE;

	// SDI reuses the document. An old spectrum, its warnings and the
	// chart must not be available for replot in the new document.
	if (!threadsList.empty()) StopThreads(true);
	spectrumRun.reset();
	results.clear();
	trackedResults.clear();
	propertySession.reset();
	polarizabilitySession.reset();
	mainPropertySession.reset();
	previousChartTitle.Empty();
	options = theApp.options;

	m_Chart.clear();
	m_Chart.title = L"Molecule Energy";
	m_Chart.XAxisLabel = options.displayBohrs ? L"Bond Length (Bohrs)" : L"Bond Length (\u00c5ngstr\u00f6ms)";
	m_Chart.YAxisLabel = options.displayHartrees ? L"Energy (Hartree)" : L"Energy (eV)";
	SetChartBoundsAndTicks();

	// Visual Studio starts in the project directory. Standalone launches can
	// use the copies next to the executable from any working directory.
	wchar_t module[MAX_PATH];
	const DWORD length = GetModuleFileNameW(nullptr, module, _countof(module));
	const auto appDir = length && length < _countof(module)
		? std::filesystem::path(module).parent_path() : std::filesystem::path{};
	CString unavailable;
	for (size_t i = 0; i < bases.size(); ++i)
	{
		const auto file = BasisSets::catalog[i].file;
		std::ifstream input(file);
		if (!input && !appDir.empty()) input.open(appDir / file);
		bases[i].atoms.clear();
		if (!input) continue;
		try
		{
			bases[i].Load(input);
		}
		catch (const std::runtime_error& error)
		{
			unavailable += CString(file) + L"\n" + CString(error.what()) + L"\n";
		}
	}
	if (!unavailable.IsEmpty())
		AfxMessageBox(L"Skipped invalid basis files.\n" + unavailable, MB_ICONWARNING);

#ifdef _DEBUG
	//	Tests tests;
	//	tests.Test(bases[0]);
#endif

	//Test test("sto3g.txt");
	//Test test("6-31g_st_.1.nw");
	//Test test("6-311++g_st__st_.0.nw");
	//test.TestWaterDipoleMoment("c:\\temp\\water_dipole.txt");

	//Test::OutputMatricesForAtom("Ti", "sto3g.txt", "c:\\temp\\matrices.txt");

	//Test test;
	//test.TestWater("c:\\tests\\h2o.txt", "c:\\tests\\sh2o.dat", "c:\\tests\\th2o.dat", "c:\\tests\\vh2o.dat", "c:\\tests\\erih2o.dat", false);
	
	//test.TestMethane("c:\\tests\\ch4.txt", "c:\\tests\\sch4.dat", "c:\\tests\\tch4.dat", "c:\\tests\\vch4.dat", "c:\\tests\\erich4.dat", false);

	// Example for H2O and He (now with some other basis, too):

	/*
	Chemistry::Basis basisCustom;
	basisCustom.Load("6-31g_st_.1.nw");
	
	Systems::AtomWithShells H1, H2, O, N, C, He, Li, Li2, Be, B, Ne, Ar, Ti;

	for (auto &atom : basisCustom.atoms)
	{
		if (atom.Z == 1) H1 = H2 = atom;
		else if (atom.Z == 2) He = atom;
		else if (atom.Z == 3) Li = Li2 = atom;
		else if (atom.Z == 4) Be = atom;
		else if (atom.Z == 5) B = atom;
		else if (atom.Z == 8) O = atom;
		else if (atom.Z == 6) C = atom;
		else if (atom.Z == 7) N = atom;
		else if (atom.Z == 10) Ne = atom;
		else if (atom.Z == 18) Ar = atom;
		else if (atom.Z == 22) Ti = atom;
	}
	
	Systems::Molecule atom;
	atom.atoms.push_back(Ti);
	atom.Init();

	HartreeFock::RestrictedHartreeFock HartreeFockAlgorithm;
	HartreeFockAlgorithm.alpha = 0.5;
	HartreeFockAlgorithm.initGuess = 0;

	HartreeFockAlgorithm.Init(&atom);
	double result = HartreeFockAlgorithm.Calculate();

	CString str;
	str.Format(L"Ti energy: %f", result);
	AfxMessageBox(str);

	atom.atoms.clear();
	atom.atoms.push_back(Li);
	H1.position.Y = 4.516;
	atom.atoms.push_back(H1);
	atom.Init();

	HartreeFock::RestrictedHartreeFock HartreeFockAlgorithm;
	HartreeFockAlgorithm.alpha = 0.5;
	HartreeFockAlgorithm.initGuess = 0;

	HartreeFockAlgorithm.Init(&atom);
	double result = HartreeFockAlgorithm.Calculate();

	TRACE("H2 result: %f Hartree\n", result);
	

	H1.position.X = H2.position.X = O.position.X = 0;

	H1.position.Y = 1.43233673;
	H1.position.Z = -0.96104039;
	H2.position.Y = -1.43233673;
	H2.position.Z = -0.96104039;

	O.position.Y = 0;
	O.position.Z = 0.24026010;

	Systems::Molecule H2O;

	H2O.atoms.push_back(H1);
	H2O.atoms.push_back(H2);
	H2O.atoms.push_back(O);

	H2O.Init();


	HartreeFock::RestrictedHartreeFock HartreeFockAlgorithm;
	HartreeFockAlgorithm.alpha = 0.5;
	HartreeFockAlgorithm.initGuess = 0;

	HartreeFockAlgorithm.Init(&H2O);
	double result = HartreeFockAlgorithm.Calculate();

	wchar_t buf[512];
	_swprintf(buf, L"H2O result: %f Hartree\n", result);
	MessageBox(0, buf, L"Result", MB_ICONEXCLAMATION | MB_OK);

	Systems::Molecule Heatom;
	Heatom.atoms.push_back(He);
	Heatom.Init();
	
	HartreeFock::RestrictedHartreeFock HartreeFockAlgorithm;
	HartreeFockAlgorithm.alpha = 0.5;
	HartreeFockAlgorithm.initGuess = 0;

	HartreeFockAlgorithm.Init(&Heatom);
	double result = HartreeFockAlgorithm.Calculate();

	TRACE("He result: %f Hartree\n", result);

	Systems::Molecule Hatom;
	Hatom.atoms.push_back(H1);
	Hatom.Init();

	HartreeFock::UnrestrictedHartreeFock HartreeFockAlgorithm;
	HartreeFockAlgorithm.alpha = 0.5;
	HartreeFockAlgorithm.initGuess = 0;

	HartreeFockAlgorithm.Init(&Hatom);
	double result = HartreeFockAlgorithm.Calculate();

	CString str;
	str.Format(L"H energy: %f", result);
	AfxMessageBox(str);
	*/
	return TRUE;
}




// CHartreeFockDoc serialization

void CHartreeFockDoc::Serialize(CArchive& ar)
{
	if (ar.IsStoring())
	{
		// TODO: add storing code here
	}
	else
	{
		// TODO: add loading code here
	}
}

#ifdef SHARED_HANDLERS

// Support for thumbnails
void CHartreeFockDoc::OnDrawThumbnail(CDC& dc, LPRECT lprcBounds)
{
	// Modify this code to draw the document's data
	dc.FillSolidRect(lprcBounds, RGB(255, 255, 255));

	CString strText = _T("TODO: implement thumbnail drawing here");
	LOGFONT lf;

	CFont* pDefaultGUIFont = CFont::FromHandle((HFONT)GetStockObject(DEFAULT_GUI_FONT));
	pDefaultGUIFont->GetLogFont(&lf);
	lf.lfHeight = 36;

	CFont fontDraw;
	fontDraw.CreateFontIndirect(&lf);

	CFont* pOldFont = dc.SelectObject(&fontDraw);
	dc.DrawText(strText, lprcBounds, DT_CENTER | DT_WORDBREAK);
	dc.SelectObject(pOldFont);
}

// Support for Search Handlers
void CHartreeFockDoc::InitializeSearchContent()
{
	CString strSearchContent;
	// Set search contents from document's data. 
	// The content parts should be separated by ";"

	// For example:  strSearchContent = _T("point;rectangle;circle;ole object;");
	SetSearchContent(strSearchContent);
}

void CHartreeFockDoc::SetSearchContent(const CString& value)
{
	if (value.IsEmpty())
	{
		RemoveChunk(PKEY_Search_Contents.fmtid, PKEY_Search_Contents.pid);
	}
	else
	{
		CMFCFilterChunkValueImpl* pChunk = nullptr;
		ATLTRY(pChunk = new CMFCFilterChunkValueImpl);
		if (pChunk != nullptr)
		{
			pChunk->SetTextValue(PKEY_Search_Contents, value, CHUNK_TEXT);
			SetChunkValue(pChunk);
		}
	}
}

#endif // SHARED_HANDLERS

// CHartreeFockDoc diagnostics

#ifdef _DEBUG
void CHartreeFockDoc::AssertValid() const
{
	CDocument::AssertValid();
}

void CHartreeFockDoc::Dump(CDumpContext& dc) const
{
	CDocument::Dump(dc);
}
#endif //_DEBUG


// CHartreeFockDoc commands

namespace {
	struct PTDiagnostics {
		double minWeight = 1.;
		std::size_t rank = 0, raw = 0;
		bool intruder = false, rankChange = false;

		void Include(const HartreeFock::CICorrection& state)
		{
			minWeight = (std::min)(minWeight, state.referenceWeight);
			intruder |= state.intruder;
			if (raw && state.retainedRank != rank) rankChange = true;
			if (!raw || state.retainedRank < rank) {
				raw = state.rawColumns;
				rank = state.retainedRank;
			}
		}

		void Append(CString& title, const HartreeFock::CISettings& ci) const
		{
			using namespace HartreeFock;
			title.AppendFormat(L"\n%s", CIText::correctionName(ci.correction));
			if (!ci.frozenInactive.empty())
				title.AppendFormat(L"  Excluded MOs %s", CIText::format(ci.frozenInactive, 1).c_str());
			if (ci.shift != ShiftKind::None)
				title.AppendFormat(L"  %s shift %g Eh (Hylleraas)",
					ci.shift == ShiftKind::Real ? L"Real" : L"Spectral imaginary", ci.shiftHartree);
			if (raw) title.AppendFormat(L"  %s rank %zu/%zu", rankChange ? L"Min" : L"Retained", rank, raw);
			title.AppendFormat(L"  Min ref. weight %.4g", minWeight);
			if (intruder) title += L"  Possible intruder";
		}
	};

	struct SpectrumLabels
	{
		const wchar_t* axis;
		const wchar_t* density;
	};

	constexpr SpectrumLabels spectrumLabels[] = {
		{ L"Photon energy (eV)", L"Oscillator strength density (1/eV)" },
		{ L"Vacuum wavelength (nm)", L"Oscillator strength density (1/nm)" },
		{ L"Wavenumber (cm\u207b\u00b9)", L"Oscillator strength density (per cm\u207b\u00b9)" },
		{ L"Frequency (THz)", L"Oscillator strength density (1/THz)" },
		{ L"Photon energy (Hartree)", L"Oscillator strength density (1/Hartree)" }
	};
	static_assert(_countof(spectrumLabels) == static_cast<int>(Spectral::SpectrumUnit::Count));

	bool usesSpectrumSolver(SpectrumMethod method)
	{
		return method == SpectrumMethod::CIS || method == SpectrumMethod::CISD || method == SpectrumMethod::TDHF ||
			method == SpectrumMethod::EOMCCSD || method == SpectrumMethod::EOMCCSDTaStar;
	}

	CString EOMWarning(const SpectrumRun& run)
	{
		const Spectral::ElectronicTransition* first = nullptr;
		size_t count = 0;
		constexpr size_t maxListed = 4;
		CString states;
		for (const auto& line : run.spectrum.transitions)
		{
			if (!line.hasNegativeEOMStrength()) continue;
			if (!first) first = &line;
			if (++count <= maxListed)
				states.AppendFormat(count == 1 ? L"%u" : L", %u", line.upperState);
		}
		CString warning;
		if (count == 1)
			warning.Format(L"Warning - omitted negative oscillator strength for state %u (%.8g eV)",
				first->upperState, first->getEnergyEV());
		else if (count > maxListed)
			warning.Format(L"Warning - omitted %zu negative oscillator strengths (first at state %u)",
				count, first->upperState);
		else if (count)
			warning.Format(L"Warning - omitted negative oscillator strengths for states %s", states.GetString());
		return warning;
	}

	// A rejected or cancelled replot still displays the previous calculation.
	CString SpectrumTitle(const wchar_t* status, const SpectrumRun& run)
	{
		CString title = status;
		if (run.spectrum.cisAlgorithm != Spectral::CISAlgorithm::Automatic)
		{
			title += run.spectrum.cisAlgorithm == Spectral::CISAlgorithm::Davidson
				? L"  |  Davidson-Liu solver" : L"  |  Dense solver";
			if (run.method == SpectrumMethod::DeltaSCF || run.method == SpectrumMethod::NOCI)
				title += L" for CIS targets";
			if (run.method == SpectrumMethod::EOMCCSD || run.method == SpectrumMethod::EOMCCSDTaStar)
				title += L" for CIS seeds";
		}
		const auto warning = EOMWarning(run);
		if (!warning.IsEmpty()) title += L"  |  " + warning;
		return title;
	}

	class EOMWarningsDialog final : public CDialog
	{
	public:
		EOMWarningsDialog(const SpectrumRun& saved, CWnd* owner)
			: CDialog(IDD_EOM_WARNINGS, owner), result(saved) {}

	private:
		const SpectrumRun& result;

		BOOL OnInitDialog() override
		{
			const BOOL initialized = CDialog::OnInitDialog();
			const bool star = result.method == SpectrumMethod::EOMCCSDTaStar;
			CString details = star ? L"EOM-CCSD(T)(a)*" : L"EOM-CCSD";
			details += result.spectrum.reference.type == Spectral::SpectrumReference::Type::UHF ?
				L" (UHF)\r\n" : L" (RHF)\r\n";
			for (const auto& line : result.spectrum.transitions)
			{
				if (!line.hasNegativeEOMStrength()) continue;
				details.AppendFormat(L"\r\nState %u    %.8g eV    f = %.8g", line.upperState,
					line.getEnergyEV(), line.getSignedOscillatorStrength());
				if (star) details.AppendFormat(L"    (parent root %u)", line.eomParentRoot);
			}
			SendDlgItemMessage(IDC_EOM_WARNING_DETAILS, EM_SETLIMITTEXT, details.GetLength());
			SetDlgItemText(IDC_EOM_WARNING_DETAILS, details);
			return initialized;
		}
	};

	class SpectrumDialog final : public CDialog
	{
	public:
		SpectrumRun run;

		SpectrumDialog(const Options& o, const SpectrumRun* saved)
			: CDialog(IDD_SPECTRUM), previous(saved),
			  unit(o.spectrumUnit), shape(o.spectrumLineShape), fwhmEV(o.spectrumFwhmEV),
			  target(static_cast<int>(o.spectrumTarget)),
			  method(static_cast<int>(o.spectrumMethod)), guidedSpin(o.spectrumGuidedSpin),
			  extend(!o.diffuseLayers && o.spectrumDiffuseH ? BST_CHECKED : BST_UNCHECKED)
		{
			run.bondAngstrom = o.spectrumBondAngstrom > 0.
				? o.spectrumBondAngstrom : o.XMinBondLength;
			run.limits = { o.spectrumMaxStates, o.spectrumCutoffEV, o.spectrumCISAlgorithm };
			run.ci = o.spectrumCI;
			run.delta.holeOffset = o.spectrumHoleOffset;
			run.delta.particleOffset = o.spectrumParticleOffset;
			run.delta.alpha = o.spectrumDeltaAlpha;
			run.delta.cisGuided = o.spectrumCISGuided;
			run.delta.cisRoot = o.spectrumCISRoot;
			run.delta.tracking = o.spectrumUseMOM
				? HartreeFock::OccupationTracking::MOM : HartreeFock::OccupationTracking::IMOM;
			preferSinglet = o.spectrumEstimateSinglet;
			run.delta.spinAdaptDipole = o.spectrumSpinAdaptDipole;
			run.noci.cisRoots = o.spectrumNOCIRoots;
			run.noci.autoSpin = o.spectrumNOCISpin == 0;
			run.noci.alpha = o.spectrumNOCISpin != 2;
			run.noci.tracking = o.spectrumNOCIUseMOM
				? HartreeFock::OccupationTracking::MOM : HartreeFock::OccupationTracking::IMOM;
			run.noci.mixGround = o.spectrumNOCIMixGround;
			run.minEV = o.spectrumMinEV;
			run.maxEV = o.spectrumMaxEV;
		}

		void SaveSettings(Options& o) const
		{
			if (!replot)
			{
				o.spectrumTarget = run.target;
				o.spectrumMethod = run.method;
				if (run.method == SpectrumMethod::DeltaSCF)
				{
					o.spectrumCISGuided = run.delta.cisGuided;
					if (run.delta.cisGuided)
					{
						o.spectrumCISAlgorithm = run.delta.cisAlgorithm;
						o.spectrumCISRoot = run.delta.cisRoot;
						o.spectrumGuidedSpin = guidedSpin;
					}
					else
					{
						o.spectrumHoleOffset = run.delta.holeOffset;
						o.spectrumParticleOffset = run.delta.particleOffset;
						o.spectrumDeltaAlpha = run.delta.alpha;
					}
					o.spectrumUseMOM = run.delta.tracking == HartreeFock::OccupationTracking::MOM;
					if (singletAllowed) o.spectrumEstimateSinglet = run.delta.estimateSinglet;
					o.spectrumSpinAdaptDipole = run.delta.spinAdaptDipole;
				}
				else if (run.method == SpectrumMethod::NOCI)
				{
					o.spectrumCISAlgorithm = run.noci.cisAlgorithm;
					o.spectrumNOCIRoots = run.noci.cisRoots;
					o.spectrumNOCISpin = run.noci.autoSpin ? 0 : run.noci.alpha ? 1 : 2;
					o.spectrumNOCIUseMOM = run.noci.tracking == HartreeFock::OccupationTracking::MOM;
					o.spectrumNOCIMixGround = run.noci.mixGround;
				}
				else
				{
					if (IsCISpectrum(run.method)) o.spectrumCI = run.ci;
					if (usesSpectrumSolver(run.method))
						o.spectrumCISAlgorithm = run.limits.cisAlgorithm;
					o.spectrumMaxStates = run.limits.maxStates;
					o.spectrumCutoffEV = run.limits.cutoffEV;
				}
				if (!o.diffuseLayers) o.spectrumDiffuseH = extend == BST_CHECKED;
				if (massAvailable) o.spectrumReducedMassH = run.reducedMassH;
				if (target == 0)
					o.spectrumBondAngstrom = run.bondAngstrom;
			}
			o.spectrumUnit = unit;
			o.spectrumMinEV = run.minEV;
			o.spectrumMaxEV = run.maxEV;
			o.spectrumLineShape = shape;
			if (shape != 0) o.spectrumFwhmEV = fwhmEV;
			o.Save();
		}

	private:
		// The last result stays unchanged while this modal dialog is open.
		const SpectrumRun* const previous;
		bool replot = false;
		bool rangeOnly = false;
		int unit;
		int shape;
		double fwhmEV;
		int target, method, guidedSpin, extend;
		bool massAvailable = false;
		bool singletAllowed = false;
		bool preferSinglet;

		bool HasRestrictedParent(const Options& o)
		{
			if (!o.restricted || IsDlgButtonChecked(IDC_SPECTRUM_H_ET)) return false;
			if (IsDlgButtonChecked(IDC_RADIO1)) {
				const auto [na, nb] = o.MolecularPopulations();
				return na == nb;
			}

			const CStringA atom(IsDlgButtonChecked(IDC_RADIO2) ? o.m_atom1 : o.m_atom2);
			const auto z = Chemistry::ChemUtils::GetZForAtom(atom.GetString());
			return z && Chemistry::ChemUtils::GetUnpairedElectronsForZ(z) == 0;
		}

		SpectrumMethod SelectedCI()
		{
			if (IsDlgButtonChecked(IDC_SPECTRUM_FCI)) return SpectrumMethod::FCI;
			if (IsDlgButtonChecked(IDC_SPECTRUM_CASCI)) return SpectrumMethod::CASCI;
			if (IsDlgButtonChecked(IDC_SPECTRUM_CASSCF)) return SpectrumMethod::CASSCF;
			return SpectrumMethod::CIS;
		}

		CString SolverHint()
		{
			using Spectral::CISAlgorithm;
			using Block = HartreeFock::ElectronicBlock;
			const auto solver = static_cast<CISAlgorithm>(SendDlgItemMessage(IDC_SPECTRUM_CIS_SOLVER, CB_GETCURSEL));
			const bool eom = IsDlgButtonChecked(IDC_SPECTRUM_EOMCCSD) || IsDlgButtonChecked(IDC_SPECTRUM_EOMCCSD_TA_STAR);
			const bool noci = IsDlgButtonChecked(IDC_SPECTRUM_NOCI) == BST_CHECKED;
			const bool targets = noci || IsDlgButtonChecked(IDC_SPECTRUM_DELTA);
			// Preview the initial window. The actual dimension is unknown until
			// SCF, and cutoff searches and zero modes can widen the window.
			int k = 0;
			if (targets)
			{
				int last;
				if (noci)
				{
					CString text;
					GetDlgItemText(IDC_NOCI_ROOTS, text);
					std::vector<int> roots;
					if (!Options::ParseNOCIRoots(text, roots))
						return L"Enter distinct positive CIS roots.";
					last = *(std::max_element)(roots.begin(), roots.end());
				}
				else if (!TryReadInteger(IDC_DELTA_ROOT, last, 1))
					return L"Enter a positive CIS root.";
				const auto& o = theApp.options;
				const bool atomic = !IsDlgButtonChecked(IDC_RADIO1) &&
					o.enforceAtomicSymmetry && o.useDIIS && o.maxDIISiterations > 0;
				k = HartreeFock::cisGuessWindow(last, atomic);
			}
			else
			{
				double cutoff;
				if (!TryReadInteger(IDC_SPECTRUM_MAX_STATES, k) || !TryReadCutoff(cutoff))
					return L"Enter valid state and energy limits.";
				if (cutoff && (!k || k > 8)) k = 8;
			}
			if (!k && eom) return L"All states need no CIS seeds.";
			if (solver == CISAlgorithm::Dense) return L"Dense computes all roots before selection.";
			if (solver == CISAlgorithm::Davidson) return k ? L"Davidson-Liu searches for the lowest roots." :
				L"Davidson-Liu uses Dense for all states.";
			if (!k) return L"Automatic uses Dense for all states.";
			const bool restricted = HasRestrictedParent(theApp.options);
			const bool response = IsDlgButtonChecked(IDC_RADIO5);
			const Block block = eom ? (restricted ? Block::RestrictedSeed : Block::UnrestrictedSeed) :
				response ? (restricted ? Block::TDHF : Block::UTDHF) :
				(restricted ? Block::Singlet : Block::UCIS);
			const auto threshold = HartreeFock::automaticDavidsonThreshold(block, k);
			if (!threshold) return L"Automatic uses Dense for these CIS seeds.";
			if (threshold > INT_MAX) return L"Automatic uses Dense for this many states.";
			CString hint;
			hint.Format(eom ? L"Automatic seeds use Davidson-Liu at %d+ singles." :
				L"Automatic starts Davidson-Liu at %d+ excitations.", static_cast<int>(threshold));
			return hint;
		}

		void UpdateFields()
		{
			const auto& o = theApp.options;
			const bool hydrogen =
				(IsDlgButtonChecked(IDC_RADIO2) && o.m_atom1 == L"H") ||
				(IsDlgButtonChecked(IDC_RADIO3) && o.m_atom2 == L"H");

			const bool evenTempered = IsDlgButtonChecked(IDC_SPECTRUM_H_ET) == BST_CHECKED;
			const bool isolatedH = hydrogen || evenTempered;
			GetDlgItem(IDC_SPECTRUM_BOND_LABEL)->ShowWindow(isolatedH ? SW_HIDE : SW_SHOW);
			GetDlgItem(IDC_EDIT1)->ShowWindow(isolatedH ? SW_HIDE : SW_SHOW);
			GetDlgItem(IDC_SPECTRUM_H_BASIS)->ShowWindow(evenTempered ? SW_SHOW : SW_HIDE);
			GetDlgItem(IDC_SPECTRUM_H_MASS)->ShowWindow(isolatedH ? SW_SHOW : SW_HIDE);
			GetDlgItem(IDC_EDIT1)->EnableWindow(IsDlgButtonChecked(IDC_RADIO1));
			GetDlgItem(IDC_SPECTRUM_LYMAN)->ShowWindow(evenTempered ? SW_SHOW : SW_HIDE);
			GetDlgItem(IDC_DIFFUSE_H)->ShowWindow(evenTempered ? SW_HIDE : SW_SHOW);
			GetDlgItem(IDC_DIFFUSE_H)->EnableWindow(!o.diffuseLayers && o.basis == BasisSets::diffuseHIndex && hydrogen);
			GetDlgItem(IDC_SPECTRUM_FWHM)->EnableWindow(!IsDlgButtonChecked(IDC_SHAPE_STICK));
			GetDlgItem(IDC_SPECTRUM_REPLOT)->EnableWindow(previous != nullptr);

			const auto ci = SelectedCI();
			GetDlgItem(IDC_CI_SETUP)->ShowWindow(IsCISpectrum(ci) ? SW_SHOW : SW_HIDE);
			const bool delta = IsDlgButtonChecked(IDC_SPECTRUM_DELTA) == BST_CHECKED;
			const bool guided = delta && IsDlgButtonChecked(IDC_DELTA_GUIDED) == BST_CHECKED;
			const bool noci = IsDlgButtonChecked(IDC_SPECTRUM_NOCI) == BST_CHECKED;
			massAvailable = isolatedH && !delta && !noci;
			GetDlgItem(IDC_SPECTRUM_H_MASS)->EnableWindow(massAvailable);
			const bool spectrumSolver = IsDlgButtonChecked(IDC_RADIO4) || IsDlgButtonChecked(IDC_RADIO5) ||
				IsDlgButtonChecked(IDC_SPECTRUM_CISD);
			const bool eom = IsDlgButtonChecked(IDC_SPECTRUM_EOMCCSD) || IsDlgButtonChecked(IDC_SPECTRUM_EOMCCSD_TA_STAR);
			SetDlgItemText(IDC_SPECTRUM_CIS_SOLVER_LABEL, eom ? L"Seeds" : L"Sol&ver");
			SetDlgItemText(IDC_SPECTRUM_SOLVER_HINT, SolverHint());
			for (int id : { IDC_SPECTRUM_CIS_SOLVER_LABEL, IDC_SPECTRUM_CIS_SOLVER, IDC_SPECTRUM_SOLVER_HINT })
				GetDlgItem(id)->ShowWindow(spectrumSolver || eom || guided || noci ? SW_SHOW : SW_HIDE);
			const bool restricted = (delta || noci) && HasRestrictedParent(o);
			const wchar_t* title = L"Calculation limits (0 = no limit)";
			if (noci)
				title = restricted ? L"Singlet CIS targets (1 = lowest positive root)"
					: L"UCIS targets (1 = lowest positive root)";
			else if (guided)
				title = restricted ? L"Singlet CIS target (1 = lowest positive root)"
					: L"UCIS target (1 = lowest positive root)";
			else if (delta) title = L"Single promotion (0 = frontier orbital)";
			SetDlgItemText(IDC_SPECTRUM_LIMITS, title);
			for (int id : { IDC_SPECTRUM_STATES_LABEL, IDC_SPECTRUM_MAX_STATES, IDC_SPECTRUM_CUTOFF_LABEL,
				IDC_SPECTRUM_CUTOFF, IDC_SPECTRUM_LIMIT_HINT })
				GetDlgItem(id)->ShowWindow(delta || noci ? SW_HIDE : SW_SHOW);
			for (int id : { IDC_NOCI_ROOTS_LABEL, IDC_NOCI_ROOTS, IDC_NOCI_SPIN_LABEL, IDC_NOCI_SPIN,
				IDC_NOCI_TRACK_LABEL, IDC_NOCI_TRACK, IDC_NOCI_MIX_GROUND, IDC_NOCI_HINT })
				GetDlgItem(id)->ShowWindow(noci ? SW_SHOW : SW_HIDE);
			for (int id : { IDC_DELTA_GUIDED, IDC_DELTA_SPIN_LABEL, IDC_DELTA_TRACK_LABEL, IDC_DELTA_TRACK,
				IDC_DELTA_SINGLET, IDC_DELTA_SPIN_ADAPT })
				GetDlgItem(id)->ShowWindow(delta ? SW_SHOW : SW_HIDE);
			for (int id : { IDC_DELTA_SPIN, IDC_DELTA_HOLE_LABEL, IDC_DELTA_HOLE, IDC_DELTA_PARTICLE_LABEL, IDC_DELTA_PARTICLE })
				GetDlgItem(id)->ShowWindow(delta && !guided ? SW_SHOW : SW_HIDE);
			for (int id : { IDC_DELTA_GUIDED_SPIN, IDC_DELTA_ROOT_LABEL, IDC_DELTA_ROOT, IDC_DELTA_ROOT_HINT })
				GetDlgItem(id)->ShowWindow(guided ? SW_SHOW : SW_HIDE);

			// Remember the preference when switching temporarily to an open-shell target.
			if (singletAllowed) preferSinglet = IsDlgButtonChecked(IDC_DELTA_SINGLET) == BST_CHECKED;
			singletAllowed = delta && restricted;
			GetDlgItem(IDC_DELTA_SINGLET)->EnableWindow(singletAllowed);
			CheckDlgButton(IDC_DELTA_SINGLET, singletAllowed && preferSinglet ? BST_CHECKED : BST_UNCHECKED);
			if (delta || noci) return;

			CString hint = L"Dark states count toward the limit.";
			if (IsCISpectrum(ci))
			{
				if (ci == SpectrumMethod::FCI)
					hint = L"All orbitals active.";
				else if (run.ci.active.empty())
					hint = L"Choose active orbitals in CI setup.";
				else
					hint.Format(L"%zu inactive and %zu active orbitals.", run.ci.inactive.size(), run.ci.active.size());
				hint.AppendFormat(L"  2S = %s.\r\nDark states count. Use 0 only for small CI spaces.",
					HartreeFock::CIText::spin(run.ci.twiceSpin).c_str());
				if (CorrectCAS(CIMethod(ci), run.ci))
					hint.Format(L"%s energies with CAS dipoles. Dark states count.\r\nLimits apply within the corrected parent window.",
						HartreeFock::CIText::correctionName(run.ci.correction));
			}
			else if (IsDlgButtonChecked(IDC_SPECTRUM_CISD))
				hint = L"Dark states count. Limits apply before the doubles correction.";
			else if (IsDlgButtonChecked(IDC_SPECTRUM_EOMCCSD))
				hint = L"Dark states count. Try 5 states. Use 0 only for small systems.";
			else if (IsDlgButtonChecked(IDC_SPECTRUM_EOMCCSD_TA_STAR))
				hint = L"Dark states count. Try 5 states. Limits apply before the final shift.";
			if (eom)
				hint += L"\r\nThe Seeds menu controls CIS guesses for iterative EOM.";
			if (spectrumSolver)
				hint += L"\r\nAll states use Dense. Set a limit for Davidson-Liu.";
			SetDlgItemText(IDC_SPECTRUM_LIMIT_HINT, hint);
		}

		void SetLymanPreset()
		{
			// Only the calculation and display settings change. UCIS supplies all line data.
			GetDlgItem(IDC_RADIO4)->SendMessage(BM_CLICK);
			CheckDlgButton(IDC_SPECTRUM_H_MASS, BST_CHECKED);
			GetDlgItem(IDC_SHAPE_STICK)->SendMessage(BM_CLICK);
			SetDlgItemInt(IDC_SPECTRUM_MAX_STATES, 0);
			SetDlgItemInt(IDC_SPECTRUM_CUTOFF, 0);
			unit = static_cast<int>(Spectral::SpectrumUnit::Nanometer);
			SendDlgItemMessage(IDC_SPECTRUM_UNIT, CB_SETCURSEL, unit);
			SetDlgItemText(IDC_SPECTRUM_MIN, L"93.5");
			SetDlgItemText(IDC_EDIT2, L"124");
		}

		BOOL OnInitDialog() override
		{
			const BOOL result = CDialog::OnInitDialog();
			CheckDlgButton(IDC_SPECTRUM_H_MASS, theApp.options.spectrumReducedMassH ? BST_CHECKED : BST_UNCHECKED);
			if (theApp.options.diffuseLayers)
				SetDlgItemText(IDC_DIFFUSE_H, L"H preset off with Auto diffuse");
			for (const auto& labels : spectrumLabels)
				SendDlgItemMessage(IDC_SPECTRUM_UNIT, CB_ADDSTRING, 0, reinterpret_cast<LPARAM>(labels.axis));
			SendDlgItemMessage(IDC_SPECTRUM_UNIT, CB_SETCURSEL, unit);
			// The combo order also determines the saved profile values.
			using Spectral::CISAlgorithm;
			static_assert(static_cast<int>(CISAlgorithm::Automatic) == 0 &&
				static_cast<int>(CISAlgorithm::Dense) == 1 && static_cast<int>(CISAlgorithm::Davidson) == 2);
			for (const wchar_t* solver : { L"Automatic", L"Dense", L"Davidson-Liu" })
				SendDlgItemMessage(IDC_SPECTRUM_CIS_SOLVER, CB_ADDSTRING, 0, reinterpret_cast<LPARAM>(solver));
			SendDlgItemMessage(IDC_SPECTRUM_CIS_SOLVER, CB_SETCURSEL, static_cast<int>(run.limits.cisAlgorithm));
			CheckDlgButton(IDC_DELTA_GUIDED, run.delta.cisGuided ? BST_CHECKED : BST_UNCHECKED);
			CheckDlgButton(IDC_DELTA_SPIN_ADAPT, run.delta.spinAdaptDipole ? BST_CHECKED : BST_UNCHECKED);
			CheckDlgButton(IDC_NOCI_MIX_GROUND, run.noci.mixGround ? BST_CHECKED : BST_UNCHECKED);
			for (int id : { IDC_DELTA_GUIDED_SPIN, IDC_NOCI_SPIN })
				for (const wchar_t* spin : { L"Auto", L"Alpha", L"Beta" })
					SendDlgItemMessage(id, CB_ADDSTRING, 0, reinterpret_cast<LPARAM>(spin));
			SendDlgItemMessage(IDC_NOCI_SPIN, CB_SETCURSEL, run.noci.autoSpin ? 0 : run.noci.alpha ? 1 : 2);
			SendDlgItemMessage(IDC_DELTA_GUIDED_SPIN, CB_SETCURSEL, guidedSpin);
			for (const wchar_t* spin : { L"Alpha", L"Beta" })
				SendDlgItemMessage(IDC_DELTA_SPIN, CB_ADDSTRING, 0, reinterpret_cast<LPARAM>(spin));
			SendDlgItemMessage(IDC_DELTA_SPIN, CB_SETCURSEL, run.delta.alpha ? 0 : 1);
			for (int id : { IDC_DELTA_TRACK, IDC_NOCI_TRACK })
				for (const wchar_t* track : { L"IMOM", L"MOM" })
					SendDlgItemMessage(id, CB_ADDSTRING, 0, reinterpret_cast<LPARAM>(track));
			SendDlgItemMessage(IDC_NOCI_TRACK, CB_SETCURSEL, run.noci.tracking == HartreeFock::OccupationTracking::MOM);
			SendDlgItemMessage(IDC_DELTA_TRACK, CB_SETCURSEL, run.delta.tracking == HartreeFock::OccupationTracking::MOM);
			GetDlgItem(IDC_SPECTRUM_WARNINGS)->ShowWindow(
				previous && !EOMWarning(*previous).IsEmpty() ? SW_SHOW : SW_HIDE);

			UpdateFields();
			return result;
		}

		BOOL OnCommand(WPARAM w, LPARAM l) override
		{
			const auto id = LOWORD(w);
			if (HIWORD(w) == EN_CHANGE && (id == IDC_SPECTRUM_MAX_STATES || id == IDC_SPECTRUM_CUTOFF ||
				id == IDC_DELTA_ROOT || id == IDC_NOCI_ROOTS))
				SetDlgItemText(IDC_SPECTRUM_SOLVER_HINT, SolverHint());
			if (id == IDC_SPECTRUM_CIS_SOLVER && HIWORD(w) == CBN_SELCHANGE)
			{
				UpdateFields();
				return TRUE;
			}
			if (id == IDC_SPECTRUM_UNIT && HIWORD(w) == CBN_SELCHANGE)
			{
				// Parse the current bounds in the old unit. Only refresh the two range fields.
				rangeOnly = true;
				if (UpdateData(TRUE))
				{
					unit = static_cast<int>(SendDlgItemMessage(id, CB_GETCURSEL));
					UpdateData(FALSE);
				}
				else SendDlgItemMessage(id, CB_SETCURSEL, unit);
				rangeOnly = false;
				return TRUE;
			}
			if (HIWORD(w) == BN_CLICKED)
			{
				if (id == IDC_SPECTRUM_LYMAN)
				{
					SetLymanPreset();
					return TRUE;
				}
				if (id == IDC_RADIO1 || id == IDC_RADIO2 || id == IDC_RADIO3 || id == IDC_SPECTRUM_H_ET ||
					id == IDC_RADIO4 || id == IDC_RADIO5 || id == IDC_SPECTRUM_CISD ||
					id == IDC_SPECTRUM_EOMCCSD || id == IDC_SPECTRUM_EOMCCSD_TA_STAR || id == IDC_SPECTRUM_DELTA ||
					id == IDC_SPECTRUM_NOCI || id == IDC_DELTA_GUIDED ||
					id == IDC_SPECTRUM_FCI || id == IDC_SPECTRUM_CASCI || id == IDC_SPECTRUM_CASSCF ||
					id == IDC_SHAPE_STICK || id == IDC_SHAPE_GAUSSIAN || id == IDC_SHAPE_LORENTZIAN)
					UpdateFields();

				if (id == IDC_CI_SETUP && IsCISpectrum(SelectedCI()))
				{
					const int system = IsDlgButtonChecked(IDC_SPECTRUM_H_ET) ? static_cast<int>(SpectrumTarget::HydrogenET) :
						IsDlgButtonChecked(IDC_RADIO1) ? 0 : IsDlgButtonChecked(IDC_RADIO2) ? 1 : 2;
					const auto states = GetDlgItemInt(IDC_SPECTRUM_MAX_STATES);
					CISettingsDialog dialog(CIMethod(SelectedCI()), run.ci, system,
						IsDlgButtonChecked(IDC_DIFFUSE_H) && GetDlgItem(IDC_DIFFUSE_H)->IsWindowEnabled(),
						false, states && states <= INT_MAX ? static_cast<int>(states) : -1);
					if (dialog.DoModal() == IDOK)
					{
						run.ci = dialog.settings;
						UpdateFields();
					}
					return TRUE;
				}

				if (id == IDC_SPECTRUM_WARNINGS && previous)
				{
					EOMWarningsDialog(*previous, this).DoModal();
					return TRUE;
				}
				if (id == IDC_SPECTRUM_REPLOT && previous)
				{
					replot = true;
					if (UpdateData(TRUE)) EndDialog(IDC_SPECTRUM_REPLOT);
					else replot = false;
					return TRUE;
				}
			}

			return CDialog::OnCommand(w, l);
		}

		bool TryReadInteger(int id, int& result, int minimum = 0)
		{
			// Reject partial numbers and overflow. An accidental zero removes a limit.
			CString text;
			wchar_t* end;
			GetDlgItemText(id, text);
			text.Trim();
			errno = 0;
			const long value = std::wcstol(text, &end, 10);
			if (text.IsEmpty() || *end || errno == ERANGE || value < minimum) return false;
			result = static_cast<int>(value);
			return true;
		}

		int ReadInteger(CDataExchange* dx, int id, const wchar_t* message, int minimum = 0)
		{
			int value = 0;
			if (!TryReadInteger(id, value, minimum))
			{
				AfxMessageBox(message);
				dx->PrepareEditCtrl(id);
				dx->Fail();
			}
			return value;
		}

		bool TryReadCutoff(double& cutoff)
		{
			CString text;
			wchar_t* end;
			GetDlgItemText(IDC_SPECTRUM_CUTOFF, text);
			text.Trim();
			errno = 0;
			cutoff = std::wcstod(text, &end);
			return !text.IsEmpty() && !*end && errno != ERANGE && std::isfinite(cutoff) && cutoff >= 0.;
		}

		void ExchangeCalculation(CDataExchange* dx)
		{
			if (!dx->m_bSaveAndValidate)
			{
				DDX_Text(dx, IDC_SPECTRUM_MAX_STATES, run.limits.maxStates);
				DDX_Text(dx, IDC_SPECTRUM_CUTOFF, run.limits.cutoffEV);
				DDX_Text(dx, IDC_DELTA_HOLE, run.delta.holeOffset);
				DDX_Text(dx, IDC_DELTA_PARTICLE, run.delta.particleOffset);
				DDX_Text(dx, IDC_DELTA_ROOT, run.delta.cisRoot);
				SetDlgItemText(IDC_NOCI_ROOTS, Options::FormatNOCIRoots(run.noci.cisRoots));
				return;
			}

			const auto algorithm = static_cast<Spectral::CISAlgorithm>(
				SendDlgItemMessage(IDC_SPECTRUM_CIS_SOLVER, CB_GETCURSEL));
			if (method == static_cast<int>(SpectrumMethod::NOCI))
			{
				CString text;
				GetDlgItemText(IDC_NOCI_ROOTS, text);
				if (!Options::ParseNOCIRoots(text, run.noci.cisRoots))
				{
					AfxMessageBox(L"Enter distinct positive CIS or UCIS root numbers separated by commas, such as 1, 3, 5.");
					dx->PrepareEditCtrl(IDC_NOCI_ROOTS);
					dx->Fail();
				}
				run.noci.cisAlgorithm = algorithm;
				const auto spin = SendDlgItemMessage(IDC_NOCI_SPIN, CB_GETCURSEL);
				run.noci.autoSpin = spin == 0;
				run.noci.alpha = spin != 2;
				run.noci.tracking = SendDlgItemMessage(IDC_NOCI_TRACK, CB_GETCURSEL) == 0
					? HartreeFock::OccupationTracking::IMOM : HartreeFock::OccupationTracking::MOM;
				run.noci.mixGround = IsDlgButtonChecked(IDC_NOCI_MIX_GROUND) == BST_CHECKED;
				return;
			}

			if (method == static_cast<int>(SpectrumMethod::DeltaSCF))
			{
				run.delta.cisGuided = IsDlgButtonChecked(IDC_DELTA_GUIDED) == BST_CHECKED;
				if (run.delta.cisGuided)
				{
					run.delta.cisAlgorithm = algorithm;
					run.delta.cisRoot = ReadInteger(dx, IDC_DELTA_ROOT,
						L"Enter a positive whole number for the CIS or UCIS root.", 1);
					guidedSpin = static_cast<int>(SendDlgItemMessage(IDC_DELTA_GUIDED_SPIN, CB_GETCURSEL));
					run.delta.autoSpin = guidedSpin == 0;
					run.delta.alpha = guidedSpin != 2;
				}
				else
				{
					run.delta.holeOffset = ReadInteger(dx, IDC_DELTA_HOLE,
						L"Enter a whole number at or above 0 for the HOMO offset.");
					run.delta.particleOffset = ReadInteger(dx, IDC_DELTA_PARTICLE,
						L"Enter a whole number at or above 0 for the LUMO offset.");
					run.delta.alpha = SendDlgItemMessage(IDC_DELTA_SPIN, CB_GETCURSEL) == 0;
				}
				run.delta.tracking = SendDlgItemMessage(IDC_DELTA_TRACK, CB_GETCURSEL) == 0
					? HartreeFock::OccupationTracking::IMOM : HartreeFock::OccupationTracking::MOM;
				run.delta.estimateSinglet = singletAllowed && IsDlgButtonChecked(IDC_DELTA_SINGLET) == BST_CHECKED;
				run.delta.spinAdaptDipole = IsDlgButtonChecked(IDC_DELTA_SPIN_ADAPT) == BST_CHECKED;
				return;
			}

			const auto selected = static_cast<SpectrumMethod>(method);
			if (IsCISpectrum(selected))
			{
				try {
					CISettingsDialog::Preview(CIMethod(selected), run.ci, target,
						IsDlgButtonChecked(IDC_DIFFUSE_H) && GetDlgItem(IDC_DIFFUSE_H)->IsWindowEnabled());
				}
				catch (const std::exception& e) {
					AfxMessageBox(CString(e.what()), MB_ICONWARNING);
					dx->PrepareCtrl(IDC_CI_SETUP);
					dx->Fail();
				}
			}

			const int states = ReadInteger(dx, IDC_SPECTRUM_MAX_STATES,
				L"Enter a positive whole number of states or 0 for no limit.");
			double cutoff = 0.;
			if (!TryReadCutoff(cutoff))
			{
				AfxMessageBox(L"Enter a positive, finite energy cutoff in eV or 0 for no limit.");
				dx->PrepareEditCtrl(IDC_SPECTRUM_CUTOFF);
				dx->Fail();
			}
			run.limits = { states, cutoff };
			if (usesSpectrumSolver(selected)) run.limits.cisAlgorithm = algorithm;
		}

		void DoDataExchange(CDataExchange* dx) override
		{
			CDialog::DoDataExchange(dx);
			const auto axis = static_cast<Spectral::SpectrumUnit>(unit);
			const Spectral::SpectrumRange window{ run.minEV, run.maxEV };
			auto bounds = window.fromEV(axis);
			DDX_Text(dx, IDC_SPECTRUM_MIN, bounds.lower);
			DDX_Text(dx, IDC_EDIT2, bounds.upper);
			if (dx->m_bSaveAndValidate)
			{
				const auto ev = bounds.toEV(axis);
				if (!Options::ValidSpectrumLimit(bounds.lower) || !Options::ValidSpectrumLimit(bounds.upper) ||
					!Options::ValidSpectrumLimit(ev.lower) || !Options::ValidSpectrumLimit(ev.upper) ||
					(bounds.upper > 0. && bounds.lower >= bounds.upper))
				{
					AfxMessageBox(L"Enter positive, increasing axis limits or use 0 for an automatic limit.");
					dx->PrepareEditCtrl(!Options::ValidSpectrumLimit(bounds.lower) ? IDC_SPECTRUM_MIN : IDC_EDIT2);
					dx->Fail();
				}
				run.minEV = ev.lower;
				run.maxEV = ev.upper;
			}
			if (rangeOnly) return;

			DDX_Radio(dx, IDC_RADIO1, target);
			DDX_Radio(dx, IDC_RADIO4, method);
			if (!replot) ExchangeCalculation(dx);
			DDX_Check(dx, IDC_DIFFUSE_H, extend);
			DDX_Radio(dx, IDC_SHAPE_STICK, shape);
			if (!dx->m_bSaveAndValidate || shape != 0)
				DDX_Text(dx, IDC_SPECTRUM_FWHM, fwhmEV);

			if (!dx->m_bSaveAndValidate || (!replot && target == 0))
				DDX_Text(dx, IDC_EDIT1, run.bondAngstrom);

			if (!dx->m_bSaveAndValidate) return;
			if (shape != 0 && !Options::ValidSpectrumWidth(fwhmEV))
			{
				AfxMessageBox(L"Enter a positive, finite full width at half maximum in eV.");
				dx->PrepareEditCtrl(IDC_SPECTRUM_FWHM);
				dx->Fail();
			}
			if (!replot && target == 0 && (!(run.bondAngstrom > 0.) || !std::isfinite(run.bondAngstrom)))
			{
				AfxMessageBox(L"Enter a positive, finite molecular bond length.");
				dx->PrepareEditCtrl(IDC_EDIT1);
				dx->Fail();
			}
			run.target = static_cast<SpectrumTarget>(target);
			run.method = static_cast<SpectrumMethod>(method);
			run.reducedMassH = massAvailable && IsDlgButtonChecked(IDC_SPECTRUM_H_MASS) == BST_CHECKED;
			run.diffuseH = extend == BST_CHECKED &&
				GetDlgItem(IDC_DIFFUSE_H)->IsWindowEnabled();
		}
	};
}

void CHartreeFockDoc::OnSpectrum()
{
	if (!threadsList.empty()) return;

	SpectrumDialog dlg(theApp.options, spectrumRun ? &*spectrumRun : nullptr);
	const auto action = dlg.DoModal();
	if (action != IDOK && action != IDC_SPECTRUM_REPLOT) return;

	dlg.SaveSettings(theApp.options);
	if (action == IDC_SPECTRUM_REPLOT && spectrumRun)
		BeginCalculation(&*spectrumRun);
	else
		BeginCalculation(&dlg.run);
}

void CHartreeFockDoc::OnUpdateSpectrum(CCmdUI* ui)
{
	ui->Enable(threadsList.empty());
}

void CHartreeFockDoc::OnPolarizability()
{
	if (threadsList.empty()) ShowPolarizabilityDialog(*this, theApp.options);
}

void CHartreeFockDoc::OnProperties()
{
	if (threadsList.empty())
		ShowPropertyDialog(*this, theApp.options, propertySession);
}

void CHartreeFockDoc::OnReplotProperties()
{
	if (threadsList.empty() && mainPropertySession)
		ShowPropertyDialog(*this, theApp.options, mainPropertySession);
}

void CHartreeFockDoc::OnUpdateReplotProperties(CCmdUI* ui)
{
	ui->Enable(threadsList.empty() && mainPropertySession);
}

Chart& CHartreeFockDoc::DisplayedChart()
{
	// Both views draw the same chart on the UI thread. Axis holds a pointer
	// to its owning Chart, so copying a temporary dialog chart is unsafe.
	return mainPropertySession ? PropertyChart(*mainPropertySession) : m_Chart;
}

void CHartreeFockDoc::ShowPropertyChart(std::shared_ptr<PropertySession> result)
{
	if (!threadsList.empty() || mainPropertySession == result) return;
	if (!mainPropertySession) previousChartTitle = GetTitle();
	mainPropertySession = std::move(result);
	if (mainPropertySession)
		SetTitle(L"Structure and spectroscopy  |  " + DisplayedChart().title);
	else
		SetTitle(previousChartTitle);
	UpdateAllViews(nullptr);
}

void CHartreeFockDoc::OnComputationStart()
{
	if (!threadsList.empty()) {
		if (!isFinished() && !computationFailed && !cancelRequested) {
			cancelRequested = true;
			SetTitle(L"Canceling");
			for (auto& worker : threadsList) worker->Terminate();
		}
		PollCalculation();
		return;
	}
	BeginCalculation(nullptr);
}

void CHartreeFockDoc::BeginCalculation(const SpectrumRun* request)
{
	try {
		StartThreads(request);
	}
	catch (const std::exception& e) {
		StopThreads(true);
		if (spectrumRun && !mainPropertySession) SetTitle(SpectrumTitle(L"Replot failed", *spectrumRun));
		else SetTitle(L"Failed");
		AfxMessageBox(CString(e.what()), MB_ICONERROR);
	}
	catch (...) {
		StopThreads(true);
		throw;
	}
}

bool CHartreeFockDoc::isFinished()
{
	return runningThreads == 0;
}

void CHartreeFockDoc::PollCalculation()
{
	// Keep pumping window messages until every worker has left Calculate.
	// A failing worker also needs to stop its peers before collecting results.
	if (isFinished()) StopThreads(cancelRequested);
	else if (computationFailed && !cancelRequested)
		for (auto& worker : threadsList) worker->Terminate();
	else if (!threadsList.empty()) {
		CString title = cancelRequested ? L"Canceling" : L"Computing";
		if (scanPoints) {
			int done = 0;
			for (const auto& worker : threadsList) done += worker->pointsProcessed.load();
			title.AppendFormat(L"  |  Bond scan %d / %d   (%d%%)", done, scanPoints, int(100. * done / scanPoints));
			if (done == scanPoints && options.CanComputeFragments()) title += L"  |  Isolated atoms";
		} else {
			title += L"  |  ";
			title += threadsList.front()->spectrumStage.load();
		}
		title += L"  |  Elapsed " + CalculationUI::elapsed(calculationStarted);
		if (title != GetTitle()) SetTitle(title);
	}
}

void CHartreeFockDoc::StartThreads(const SpectrumRun* request)
{
	// Validate saved settings too, before replacing the current chart or starting a worker.
	if (request && !request->HasReference() && request->target == SpectrumTarget::HydrogenET)
	{
		const auto* basis = GetBasis(BasisSets::hydrogenETIndex);
		if (!basis || !basis->FindAtomByZ(1))
		{
			AfxMessageBox(L"Even-tempered hydrogen requires hydrogen-et.nw next to the application.", MB_ICONWARNING);
			return;
		}
	}
	else if (!request || !request->HasReference())
	{
		const auto& saved = theApp.options;
		const auto* basis = GetBasis(saved);
		if (!basis || !basis->Supports(Chemistry::ChemUtils::GetZForAtom(CStringA(saved.m_atom1).GetString()),
			Chemistry::ChemUtils::GetZForAtom(CStringA(saved.m_atom2).GetString())))
		{
			AfxMessageBox(L"Choose a basis set that covers both elements in Options > Molecule.", MB_ICONWARNING);
			return;
		}
	}
	if (!request)
	{
		const auto& saved = theApp.options;
		if (saved.CIScan())
		{
			try {
				CISettingsDialog::Preview(saved.postHFmethod, saved.scanCI);
			}
			catch (const std::exception& e) {
				AfxMessageBox(CString(e.what()), MB_ICONWARNING);
				return;
			}
		}
		if (!saved.GetBondScan().IsValid() || saved.nrThreads < 1 || saved.nrThreads > Options::maxThreads)
		{
			AfxMessageBox(L"Check the scan settings in Options. Use a nonnegative minimum, a larger maximum "
				L"and a valid number of intervals and threads.", MB_ICONWARNING);
			return;
		}
	}

	// Replot only changes the display. Keep the original geometry and method.
	if (request && request->HasReference())
	{
		options.spectrumLineShape = theApp.options.spectrumLineShape;
		options.spectrumFwhmEV = theApp.options.spectrumFwhmEV;
		options.spectrumUnit = theApp.options.spectrumUnit;
		options.spectrumMinEV = theApp.options.spectrumMinEV;
		options.spectrumMaxEV = theApp.options.spectrumMaxEV;
	}
	else
	{
		spectrumRun.reset();
		options = request ? theApp.options.ForSpectrum(request->target) : theApp.options;
		// Choose the reference only after resolving neutral spin populations.
		if (!request || request->target == SpectrumTarget::Molecule)
			std::tie(options.alphaElectrons, options.betaElectrons) = options.MolecularPopulations();
	}
	calculationStarted = CalculationUI::Clock::now();
	scanPoints = request ? 0 : options.GetBondScan().Count();
	SetTitle(L"Computing");
	cancelRequested = false;
	computationFailed = false;

	if (request)
	{
		runningThreads = 1;
		auto worker = std::make_unique<HartreeFockThread>(options, this);
		worker->spectrumRun = *request;
		if (request->HasReference())
		{
			worker->spectrumRun->minEV = options.spectrumMinEV;
			worker->spectrumRun->maxEV = options.spectrumMaxEV;
		}
		threadsList.push_back(std::move(worker));
		threadsList.back()->Start();
	}
	else
	{
		const auto scan = options.GetBondScan();
		scanSpacing = scan.Step();
		// Enforce a single CI workspace budget across the scan.
		const int nrThreads = options.CIScan() ? 1 : (std::min)(options.nrThreads, scan.Count());
		runningThreads = nrThreads;

		for (int i = 0; i < nrThreads; ++i)
		{
			auto worker = std::make_unique<HartreeFockThread>(options, this,
				scan.Boundary(i, nrThreads), scan.Boundary(i + 1, nrThreads));
			worker->computeFirstAtom = options.CanComputeFragments() && i == 0;
			worker->computeSecondAtom = options.CanComputeFragments() && i == nrThreads - 1;
			threadsList.push_back(std::move(worker));
			threadsList.back()->Start();
		}
	}

	auto* view = GetView();
	if (!view || !view->StartTimer())
		throw std::runtime_error("Could not start the calculation timer.");
}


void CHartreeFockDoc::StopThreads(bool cancel)
{
	CHartreeFockView* view = GetView();
	if (view) view->StopTimer();

	if (cancel || computationFailed)
		for (auto& thrd : threadsList) thrd->Terminate();

	// No worker data is read until all writers have stopped. Also reset the
	// count after a partial startup, when not every planned worker ran.
	for (auto& thrd : threadsList) thrd->join();
	runningThreads = 0;

	// During a replot, keep the previous chart available until its replacement succeeds.
	const bool keepPlot = spectrumRun && (cancel || computationFailed);
	if (!keepPlot) spectrumRun.reset();

	results.clear();
	trackedResults.clear();
	convergenceProblem = false;
	atomsEnergy = 0;
	CString failure;
	if (!cancel && computationFailed) {
		for (const auto& thrd : threadsList) {
			if (*thrd->FailureMessage()) {
				failure = CString(thrd->FailureMessage());
				break;
			}
		}
	}
	else if (!cancel && !threadsList.empty() && threadsList.front()->spectrumRun)
	{
		spectrumRun = std::move(threadsList.front()->spectrumRun);
	}
	else if (!cancel) {
		for (const auto& thrd : threadsList) {
			if (thrd->computeFirstAtom)
				atomsEnergy += thrd->firstAtomEnergy * (options.twoAtom1 ? 2 : 1);
			if (thrd->computeSecondAtom)
				atomsEnergy += thrd->secondAtomEnergy;
			results.insert(results.end(), thrd->results.begin(), thrd->results.end());
			trackedResults.insert(trackedResults.end(), thrd->trackedResults.begin(), thrd->trackedResults.end());
			if (!thrd->Converged()) convergenceProblem = true;
		}

		if (results.empty()) {
			for (const auto& thrd : threadsList) {
				if (*thrd->SkippedMessage()) {
					failure = L"The calculation failed for all bond lengths. " + CString(thrd->SkippedMessage());
					break;
				}
			}
		}
	}

	threadsList.clear();
	cancelRequested = false;
	// A failed or cancelled background job must not detach a published
	// spectrum. Only a new main-chart result takes its place.
	if (mainPropertySession && (cancel || computationFailed || !failure.IsEmpty() ||
		(!spectrumRun && results.empty()))) {
		SetTitle(L"Structure and spectroscopy  |  " + DisplayedChart().title);
	}
	else if (keepPlot) {
		SetTitle(SpectrumTitle(cancel ? L"Replot canceled" : L"Replot failed", *spectrumRun));
	}
	else if (!failure.IsEmpty()) {
		m_Chart.clear();
		m_Chart.title = L"Calculation failed";
		SetTitle(L"Failed");
	}
	else if (cancel) {
		m_Chart.clear();
		m_Chart.title = L"Calculation canceled";
		SetTitle(L"Canceled");
	}
	else {
		SetChartData();
		mainPropertySession.reset();
		if (spectrumRun) SetTitle(SpectrumTitle(L"Finished", *spectrumRun));
		else SetTitle(L"Finished");
	}

	if (view) view->Invalidate();
	if (!failure.IsEmpty()) AfxMessageBox(failure, MB_ICONERROR);
}

CHartreeFockView* CHartreeFockDoc::GetView()
{
	POSITION pos = GetFirstViewPosition();
	while (pos)
	{
		CView* pView = GetNextView(pos);
		if (pView->IsKindOf(RUNTIME_CLASS(CHartreeFockView)))
			return dynamic_cast<CHartreeFockView*>(pView);
	}

	return nullptr;
}

void CHartreeFockDoc::OnUpdateComputationStart(CCmdUI* pCmdUI)
{
	pCmdUI->SetCheck(threadsList.empty() ? FALSE : TRUE);
}


void CHartreeFockDoc::SetChartBoundsAndTicks()
{
	m_Chart.useSpline = options.useSplines;
	m_Chart.antialias = false;

	m_Chart.XAxisMin = 0;
	m_Chart.XAxisMax = options.displayBohrs ? options.XMaxBondLength / Bohr : options.XMaxBondLength;

	m_Chart.YAxisMin = options.YMinEnergy;
	m_Chart.YAxisMax = options.YMaxEnergy;

	m_Chart.SetNumBigTicksX(options.XBigTicksBondLength);
	m_Chart.SetNumTicksX(options.XBigTicksBondLength * options.XSmallTicksBondLength);

	m_Chart.SetNumBigTicksY(options.YBigTicksEnergy);
	m_Chart.SetNumTicksY(options.YBigTicksEnergy * options.YSmallTicksEnergy);
}


void CHartreeFockDoc::ApplyChartOptions()
{
	options.useSplines = theApp.options.useSplines;
	options.XMaxBondLength = theApp.options.XMaxBondLength;
	options.YMinEnergy = theApp.options.YMinEnergy;
	options.YMaxEnergy = theApp.options.YMaxEnergy;
	options.XBigTicksBondLength = theApp.options.XBigTicksBondLength;
	options.XSmallTicksBondLength = theApp.options.XSmallTicksBondLength;
	options.YBigTicksEnergy = theApp.options.YBigTicksEnergy;
	options.YSmallTicksEnergy = theApp.options.YSmallTicksEnergy;

	options.DisplayHOMOEnergy = theApp.options.DisplayHOMOEnergy;
	options.displayHartrees = theApp.options.displayHartrees;
	options.displayBohrs = theApp.options.displayBohrs;

	if (!threadsList.empty()) return;

	SetChartData();

	CHartreeFockView* view = GetView();
	if (view) view->Invalidate();
}

void CHartreeFockDoc::SetSpectrumChart()
{
	const auto& run = *spectrumRun;
	const auto& s = run.spectrum;
	const auto& lines = s.transitions;

	m_Chart.clear();
	m_Chart.useSpline = false;
	const auto& plot = run.plot;
	const auto& axisLabels = spectrumLabels[static_cast<int>(plot.unit)];
	m_Chart.XAxisLabel = axisLabels.axis;
	using Shape = Spectral::ElectronicSpectrum::LineShape;
	const bool sticks = s.lineShape == Shape::Stick;
	m_Chart.antialias = !sticks;
	m_Chart.YAxisLabel = sticks ? L"Absorption oscillator strength" : axisLabels.density;
	m_Chart.XAxisMin = plot.range.lower;
	m_Chart.XAxisMax = plot.range.upper;
	m_Chart.YAxisMin = 0.;
	const double span = plot.range.upper - plot.range.lower;
	// Use one format across the axis, including ticks that straddle 100000 cm^-1.
	const bool scientific = plot.range.upper >= 1e7 || plot.range.upper < 1e-3;
	const int precision = scientific
		? (std::max)(3, 1 + static_cast<int>(std::ceil(std::log10(plot.range.upper / span))))
		: (std::max)(0, 3 - static_cast<int>(std::floor(std::log10(span / 5.))));
	std::list<CString> xLabels;
	for (int i = 0; i <= 5; ++i)
	{
		CString label;
		label.Format(scientific ? L"%.*e" : L"%.*f", precision, plot.range.lower + span * (i / 5.));
		xLabels.push_back(label);
	}
	m_Chart.SetXLabels(xLabels);
	m_Chart.SetNumBigTicksX(5);
	m_Chart.SetNumTicksX(25);
	m_Chart.SetNumBigTicksY(5);
	m_Chart.SetNumTicksY(25);

	const bool uhf = s.reference.type == Spectral::SpectrumReference::Type::UHF;
	CString method;
	const wchar_t* cutoffMethod = L"";
	COLORREF color;
	switch (run.method)
	{
	case SpectrumMethod::TDHF:
		method = uhf ? L"UTDHF" : L"TDHF";
		color = RGB(175, 74, 24);
		break;
	case SpectrumMethod::CISD:
		method = uhf ? L"UCIS(D) (UCIS dipoles)" : L"CIS(D) (CIS dipoles)";
		cutoffMethod = uhf ? L"UCIS " : L"CIS ";
		color = RGB(0, 115, 93);
		break;
	case SpectrumMethod::EOMCCSD:
		method = uhf ? L"EOM-CCSD (UHF)" : L"EOM-CCSD (RHF)";
		color = RGB(95, 63, 160);
		break;
	case SpectrumMethod::EOMCCSDTaStar:
		method = uhf ? L"EOM-CCSD(T)(a)* (UHF, SD dipoles)" : L"EOM-CCSD(T)(a)* (RHF, SD dipoles)";
		cutoffMethod = L"parent energy ";
		color = RGB(157, 41, 98);
		break;
	case SpectrumMethod::FCI:
	case SpectrumMethod::CASCI:
	case SpectrumMethod::CASSCF:
		method = PostHFName(CIMethod(run.method));
		if (run.method != SpectrumMethod::FCI)
			method.AppendFormat(L"(%d,%d)", run.ciSummary.size.activeElectrons, run.ciSummary.size.activeOrbitals);
		if (run.method == SpectrumMethod::CASSCF && run.ci.weights.size() > 1)
			method.AppendFormat(L" (%zu weights)", run.ci.weights.size());
		if (CorrectCAS(CIMethod(run.method), run.ci))
			method += L" (PT2 energies with CAS transition dipoles)";
		color = RGB(33, 93, 128);
		break;
	case SpectrumMethod::NOCI:
	{
		method.Format(L"Spin-projected NOCI (%s, %s, %s)   %s ",
			uhf ? L"UHF" : L"RHF", run.noci.tracking == HartreeFock::OccupationTracking::MOM ? L"MOM" : L"IMOM",
			run.noci.autoSpin ? L"Auto" : run.noci.alpha ? L"\u03b1" : L"\u03b2", uhf ? L"UCIS" : L"CIS");
		const CString roots = Options::FormatNOCIRoots(run.noci.cisRoots);
		if (roots.GetLength() <= 22) method += roots;
		else method.AppendFormat(L"(%zu roots)", run.noci.cisRoots.size());
		color = RGB(13, 110, 67);
		break;
	}
	case SpectrumMethod::DeltaSCF:
		method.Format(L"\u0394SCF (%s, %s)   %s ",
			uhf ? L"UHF" : L"RHF", run.delta.tracking == HartreeFock::OccupationTracking::MOM ? L"MOM" : L"IMOM",
			run.delta.alpha ? L"\u03b1" : L"\u03b2");
		if (run.delta.cisGuided)
			method.AppendFormat(L"%s root %d (%.3f eV, NTO weight %.1f%%)", uhf ? L"UCIS" : L"CIS",
				run.delta.cisRoot, run.cisEnergyHartree * Hartree, run.cisPairWeight * 100.);
		else
			method.AppendFormat(L"HOMO\u2212%d \u2192 LUMO+%d", run.delta.holeOffset, run.delta.particleOffset);
		color = RGB(0, 105, 134);
		break;
	default:
		method = uhf ? L"UCIS" : L"CIS";
		color = RGB(26, 88, 161);
		break;
	}
	CString subject;
	if (run.target == SpectrumTarget::Molecule)
	{
		subject = options.m_atom1 + L"-" + options.m_atom2;
		if (options.twoAtom1) subject += L"-" + options.m_atom1;
		subject.AppendFormat(L"  R = %.6g \u00c5", run.bondAngstrom);
		if (options.twoAtom1) subject.AppendFormat(L"  %.5g\u00b0", options.bondAngle);
	}
	else
	{
		subject = run.target == SpectrumTarget::Atom2 ? options.m_atom2 : options.m_atom1;
		if (run.target == SpectrumTarget::HydrogenET) subject = BasisSets::catalog[BasisSets::hydrogenETIndex].name;
		if (run.diffuseH) subject += L" (+3 diffuse p shells)";
		if (run.reducedMassH) subject += L" (reduced mass)";
	}
	if (options.diffuseLayers)
		subject.AppendFormat(options.diffuseLayers == 1 ? L" (+%d diffuse layer)" : L" (+%d diffuse layers)",
			options.diffuseLayers);
	if (run.target != SpectrumTarget::HydrogenET) {
		subject += L"  |  ";
		subject += BasisSets::catalog[options.basis].name;
		if (const auto* selected = GetBasis(options))
			subject += options.Spherical(selected->spherical) ? L" (spherical)" : L" (Cartesian)";
	}
	m_Chart.title = subject + L"   " + method + L" absorption";
	if (run.limits.maxStates || run.limits.cutoffEV > 0.)
	{
		m_Chart.title.AppendFormat(L"  |  %zu %s", lines.size(), lines.size() == 1 ? L"state" : L"states");
		if (run.limits.cutoffEV > 0.)
			m_Chart.title.AppendFormat(L", %s\u2264 %.6g eV", cutoffMethod, run.limits.cutoffEV);
	}

	double peak = 0.;
	for (const auto& [position, value] : plot.points)
	{
		peak = (std::max)(peak, value);
		if (sticks)
		{
			const double x[] = { position, position };
			const double y[] = { 0., value };
			m_Chart.AddDataSet(x, y, 2, 2.5f, color);
		}
	}
	if (!sticks)
	{
		const auto* profile = s.lineShape == Shape::Gaussian ? L"Gaussian" : L"Lorentzian";
		m_Chart.title.AppendFormat(L"  |  %s, FWHM %.6g eV", profile, s.fwhmHartree * Hartree);
		if (peak >= FLT_MIN)
			m_Chart.AddDataSet(&plot.points, 2.f, color);
		else
			peak = 0.;
	}
	// Round upward, keeping space above the tallest line.
	m_Chart.YAxisMax = 1.;
	if (peak > 0.)
	{
		const double unit = std::pow(10., std::floor(std::log10(peak)) - 1.);
		m_Chart.YAxisMax = unit * 5. * std::ceil(1.08 * peak / (5. * unit));
		if (m_Chart.YAxisMax < 0.1)
		{
			std::list<CString> labels;
			for (int i = 0; i <= 5; ++i)
			{
				CString label;
				label.Format(m_Chart.YAxisMax < 0.001 ? L"%.1e" : L"%.2g", m_Chart.YAxisMax * i / 5.);
				labels.push_back(label);
			}
			m_Chart.SetYLabels(labels);
		}
	}
	if (IsCISpectrum(run.method))
	{
		const auto& info = run.ciSummary;
		m_Chart.title.AppendFormat(L"\nE\u2080 = %.9g Hartree   <S\u00b2> = %.4g   %zu determinants   Workspace %.3g MiB",
			info.lowestHartree, info.spinSquared, info.size.determinants, info.workspaceEstimate / 1048576.);
		if (!info.corrections.empty())
		{
			PTDiagnostics pt;
			for (const auto& state : info.corrections) pt.Include(state);
			pt.Append(m_Chart.title, run.ci);
			m_Chart.title.AppendFormat(L"  %zu/%zu parents%s", info.parentCount, info.size.spinStates,
				info.limitedWindow ? L" (limited window)" : L"");
		}
		const auto dark = run.DarkStateCount();
		if (dark) m_Chart.title.AppendFormat(L"   %zu dark", dark);
		if (lines.empty()) m_Chart.title += run.limits.cutoffEV > 0. ? L" (none below cutoff)" : L" (no excitations)";
		else if (dark < lines.size() && peak == 0.) m_Chart.title += L" (no bright lines in range)";
	}
	else if (run.method == SpectrumMethod::NOCI)
	{
		const double shiftEV = run.nociGroundShiftHartree * Hartree;
		const auto rank = run.noci.cisRoots.size() + 1 - run.nociDiscarded;
		m_Chart.title.AppendFormat(L"\nS = %g   %s ground   \u0394E\u2080 = %.5f eV   Rank %zu/%zu",
			run.nociSpin, run.noci.mixGround ? L"Mixed" : L"Fixed", std::abs(shiftEV) < 5.e-6 ? 0. : shiftEV,
			rank, run.noci.cisRoots.size() + 1);
		if (run.nociDiscarded)
			m_Chart.title.AppendFormat(L" (%d dependent)", run.nociDiscarded);
		if (rank > lines.size() + 1)
			m_Chart.title.AppendFormat(L" (%zu unresolved)", rank - lines.size() - 1);
		if (lines.size() == 1)
			m_Chart.title.AppendFormat(L"   %.5f eV   f = %.4g", lines.front().getEnergyEV(), lines.front().getOscillatorStrength());
		else
			m_Chart.title.AppendFormat(L"   %zu excited states", lines.size());
		const auto dark = run.DarkStateCount();
		if (dark) m_Chart.title.AppendFormat(L"   %zu dark", dark);
		if (dark < lines.size() && peak == 0.) m_Chart.title += L" (no bright lines in range)";
	}
	else if (run.method == SpectrumMethod::DeltaSCF && !lines.empty())
	{
		const auto& line = lines.front();
		m_Chart.title.AppendFormat(L"\nDeterminant %.5f eV   %sf = %.4g%s", line.getEnergyEV(),
			run.spinProjection ? L"Spin-adapted " : L"", line.getOscillatorStrength(),
			run.IsDarkDelta() ? L" (dark)" : peak == 0. ? L" (outside range)" : L"");
		if (run.spinProjection)
			m_Chart.title.AppendFormat(L"   S = %g   |projected overlap| = %.3g",
				run.spinProjection->spin, std::abs(run.spinProjection->overlap));
		else
			m_Chart.title.AppendFormat(L"   <S\u00b2> = %.3f   |overlap| = %.3g",
				run.spinSquared, std::abs(run.determinantOverlap));
		if (run.singletEnergyHartree)
			m_Chart.title.AppendFormat(L"   Singlet estimate %.5f eV", *run.singletEnergyHartree * Hartree);
	}
	else if (lines.empty()) m_Chart.title += run.limits.cutoffEV > 0. ? L" (none below cutoff)" : L" (no excitations)";
	else if (peak == 0.) m_Chart.title += L" (no bright lines in range)";

	const auto warning = EOMWarning(run);
	if (!warning.IsEmpty()) m_Chart.title += L"\n" + warning;
}

void CHartreeFockDoc::SetChartData()
{
	if (spectrumRun)
	{
		SetSpectrumChart();
		return;
	}

	if (results.size())
	{
		m_Chart.clear();

		SetChartBoundsAndTicks();

		const bool excitation = options.ExcitationScan();
		const bool binding = options.PlotBinding();
		const bool homo = options.PlotHOMO();
		const double unit = options.displayHartrees ? Hartree : 1.;
		std::vector<std::pair<double, double>> segment;
		double previous = 0., low = DBL_MAX, high = -DBL_MAX;
		for (const auto& [distance, energy, orbital] : results)
		{
			if (binding && !std::isfinite(atomsEnergy)) break;
			// Don't interpolate across points skipped by a failed solver.
			if (!segment.empty() && scanSpacing > 0. && distance - previous > 1.5 * scanSpacing)
			{
				m_Chart.AddDataSet(&segment, 2, RGB(255, 0, 0));
				segment.clear();
			}
			const double y = (binding ? atomsEnergy - energy : homo ? orbital : energy) / unit;
			segment.emplace_back(options.displayBohrs ? distance / Bohr : distance, y);
			previous = distance;
			low = (std::min)(low, y);
			high = (std::max)(high, y);
		}
		m_Chart.AddDataSet(&segment, 2, RGB(255, 0, 0));

		if (excitation)
		{
			m_Chart.YAxisLabel = options.displayHartrees ? L"Excitation energy (Hartree)" : L"Excitation energy (eV)";
			if (options.XMinBondLength < options.XMaxBondLength)
				m_Chart.XAxisMin = options.displayBohrs ? options.XMinBondLength / Bohr : options.XMinBondLength;
		}
		else m_Chart.YAxisLabel = options.displayHartrees ? L"Energy (Hartree)" : L"Energy (eV)";

		// Excitation gaps need a separate scale. For a corrected ground-state
		// scan keep the requested range unless the whole curve is outside it.
		const bool outside = high < m_Chart.YAxisMin || low > m_Chart.YAxisMax;
		if (low <= high && (excitation || options.ExcitedTotalScan() || (options.computePostHF && !homo && outside)))
		{
			const double scale = (std::max)(std::abs(high), std::abs(low));
			const double padding = (std::max)({0.08 * (high - low), (excitation ? .01 : 1.e-5) * scale, 1.e-8});
			const double bottom = excitation ? (std::max)(0., low - padding) : low - padding;
			const double top = high + padding;
			m_Chart.YAxisMin = bottom;
			m_Chart.YAxisMax = top;
			const int ticks = std::clamp(static_cast<int>(options.YBigTicksEnergy), 1, 100);
			m_Chart.SetNumBigTicksY(ticks);
			std::list<CString> labels;
			for (int i = 0; i <= ticks; ++i)
			{
				CString label;
				label.Format(top - bottom < .01 * scale ? L"%.8g" : L"%.6g", bottom + (top - bottom) * i / ticks);
				labels.push_back(label);
			}
			m_Chart.SetYLabels(labels);
		}

		if (options.displayBohrs)
			m_Chart.XAxisLabel = L"Bond Length (Bohrs)";
		else
			m_Chart.XAxisLabel = L"Bond Length (Ångströms)";


		SetChartTitle();
	}
}

void CHartreeFockDoc::SetChartTitle()
{
	CString title;
	if (options.twoAtom1)
	{
		if (options.m_atom1 == options.m_atom2)
		{
			title = options.m_atom1 + L"3";
		}
		else if (options.m_atom1 == L"O")
		{
			title = options.m_atom2 + options.m_atom1 + L"2";
		}
		else
		{
			title = options.m_atom1 + L"2" + options.m_atom2;
		}
	}
	else
	{
		if (options.m_atom1 == options.m_atom2)
			title = options.m_atom1 + L"2";
		else
			title = options.m_atom1 + options.m_atom2;
	}

	const bool excitation = options.ExcitationScan();
	const auto reference = options.restricted && options.alphaElectrons == options.betaElectrons ? L"RHF" : L"UHF";
	if (excitation)
		title.AppendFormat(L"  %s (%s)  Excitation energy, root %d",
			PostHFName(options.postHFmethod), reference, options.postHFRoot);
	else if (options.ExcitedTotalScan())
		title.AppendFormat(L"  %s (%s)  Excited total energy, root %d",
			PostHFName(options.postHFmethod), reference, options.postHFRoot);
	else if (options.PlotHOMO())
		title.AppendFormat(L"  %s HOMO Energy", reference);
	else
	{
		if (options.computePostHF) title.AppendFormat(L"  %s (%s)", PostHFName(options.postHFmethod), reference);
		title += options.PlotBinding() ? L" Binding Energy" : L" Molecule Energy";
	}

	if (options.CIScan() && !options.PlotHOMO())
	{
		if (options.postHFmethod != HartreeFock::PostHFMethod::FCI)
			title.AppendFormat(L"  CAS(%d,%zu)", options.alphaElectrons + options.betaElectrons -
				2 * static_cast<int>(options.scanCI.inactive.size()), options.scanCI.active.size());
		const int spin = options.scanCI.twiceSpin == HartreeFock::CISettings::minimumSpin
			? std::abs(options.alphaElectrons - options.betaElectrons) : options.scanCI.twiceSpin;
		const auto ordering = options.FollowCIState() ? L"overlap tracking" : L"energy order";
		if (spin < 0) title.AppendFormat(L"  (%s, all spins)", ordering);
		else title.AppendFormat(L"  (%s, S = %g)", ordering, .5 * spin);
		if (options.FollowCIState() && trackedResults.size() > 1)
		{
			const auto weakest = std::min_element(trackedResults.begin(), trackedResults.end(),
				[](const auto& a, const auto& b) { return a.stateOverlap < b.stateOverlap; });
			title.AppendFormat(L"  min overlap %.3g", weakest->stateOverlap);
		}
		if (CorrectCAS(options.postHFmethod, options.scanCI))
		{
			PTDiagnostics pt;
			bool limited = false;
			for (const auto& point : trackedResults)
			{
				pt.Include(point.lowerPT);
				pt.Include(point.upperPT);
				limited |= point.limitedWindow;
			}
			pt.Append(title, options.scanCI);
			if (options.FollowCIState()) title += L"  Matched pair";
			else if (excitation || options.ExcitedTotalScan())
				title += limited ? L"  Limited parent window" : L"  Corrected order";
			else title += L"  Lowest parent";
		}
		if (options.DisplayHOMOEnergy == 2 && !options.CanComputeFragments() && !excitation && !options.ExcitedTotalScan())
			title += L" (binding unavailable)";
	}
	if (options.PlotBinding() && !std::isfinite(atomsEnergy)) title += L" (atoms calculation failed)";
	else if (convergenceProblem) title += L" (convergence issues)";

	if (const auto* selected = GetBasis(options)) {
		title += L"  |  ";
		title += BasisSets::catalog[options.basis].name;
		title += options.Spherical(selected->spherical) ? L" (spherical)" : L" (Cartesian)";
	}
	m_Chart.title = title;
}

Chemistry::Basis* CHartreeFockDoc::GetBasis(int index)
{
	return BasisSets::valid(index) && !bases[index].atoms.empty() ? &bases[index] : nullptr;
}
