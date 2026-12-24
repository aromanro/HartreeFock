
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


// SHARED_HANDLERS can be defined in an ATL project implementing preview, thumbnail
// and search filter handlers and allows sharing of document code with that project.
#ifndef SHARED_HANDLERS
#include "HartreeFock.h"
#endif

#include "HartreeFockDoc.h"
#include "HartreeFockView.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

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
END_MESSAGE_MAP()


// CHartreeFockDoc construction/destruction

CHartreeFockDoc::CHartreeFockDoc()
	: convergenceProblem(false), runningThreads(0), atomsEnergy(0)
{
	m_Chart.title = L"Molecule Energy";

	if (theApp.options.displayBohrs)
		m_Chart.XAxisLabel = L"Bond Length (Bohrs)";
	else
		m_Chart.XAxisLabel = L"Bond Length (Ångströms)";
	
	if (theApp.options.displayHartrees)
		m_Chart.YAxisLabel = L"Energy (Hartree)";
	else
		m_Chart.YAxisLabel = L"Energy (eV)";

	m_Chart.useSpline = false;
}

CHartreeFockDoc::~CHartreeFockDoc()
{
	StopThreads(true);
}

BOOL CHartreeFockDoc::OnNewDocument()
{
	if (!CDocument::OnNewDocument())
		return FALSE;

	// TODO: add reinitialization code here
	// (SDI documents will reuse this document)
	options = theApp.options;

	SetChartBoundsAndTicks();

	basisSTO3G.Load("sto3g.txt");

	// a check for the canonical order example in HSERIlib paper:
	/*
	Orbitals::QuantumNumbers::QuantumNumbers qn(3, 0, 0);
	do
	{
		TRACE("Quantum numbers: %d %d %d\n", qn.l, qn.m, qn.n);
		++qn;
	} while (qn.AngularMomentum() == 3);
	*/

	// Save is not used, it's implemented just for tests and maybe for some future usage
	//basisSTO3G.Save("sto3g_test.txt");

	basisSTO6G.Load("sto6g.txt");

	basis3_21G.Load("3-21g.1.nw");
	basis6_21G.Load("6-21g.1.nw");
	basis6_31G.Load("6-31g.1.nw");

	basis6_31Gstar.Load("6-31g_st_.1.nw");
	basis6_31plusGstarstar.Load("6-31+g_st__st_.1.nw");

	basis6_31plusG.Load("6-31+g.1.nw");
	basis6_31plusGstar.Load("6-31+g_st_.1.nw");
	basis6_31plusplusG.Load("6-31++g.1.nw");
	basis6_31plusplusGstar.Load("6-31++g_st_.1.nw");
	basis6_31plusplusGstarstar.Load("6-31++g_st__st_.1.nw");

	basis6_311G.Load("6-311g.0.nw");
	basis6_311Gstar.Load("6-311g_st_.0.nw");
	basis6_311Gstarstar.Load("6-311g_st__st_.0.nw");
	basis6_311plusG.Load("6-311+g.0.nw");
	basis6_311plusGstar.Load("6-311+g_st_.0.nw");
	basis6_311plusGstarstar.Load("6-311+g_st__st_.0.nw");
	basis6_311plusplusG.Load("6-311++g.0.nw");
	basis6_311plusplusGstar.Load("6-311++g_st_.0.nw");
	basis6_311plusplusGstarstar.Load("6-311++g_st__st_.0.nw");

	dz.Load("dz (dunning-hay).0.nw");
	dzp.Load("dzp (dunning-hay).0.nw");

#ifdef _DEBUG
	//	Tests tests;
	//	tests.Test(basisSTO3G);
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


void CHartreeFockDoc::OnComputationStart()
{
	// A finished scan can still be waiting for its final timer tick.
	if (!threadsList.empty()) {
		StopThreads(!isFinished());
		return;
	}

	try {
		StartThreads();
	}
	catch (const std::exception& e) {
		// Thread creation can fail after some workers have already started.
		StopThreads(true);
		SetTitle(L"Failed");
		AfxMessageBox(CString(e.what()), MB_ICONERROR);
	}
	catch (...) {
		StopThreads(true);
		throw; // Let MFC report its own exceptions.
	}
}

bool CHartreeFockDoc::isFinished()
{
	return runningThreads == 0 || computationFailed;
}

void CHartreeFockDoc::StartThreads()
{
	options = theApp.options;

	SetTitle(L"Computing");


	unsigned int nrThreads = theApp.options.nrThreads;
	if (0 == nrThreads) options.nrThreads = nrThreads = 1;

	computationFailed = false;
	runningThreads = nrThreads;

	const double step = (options.XMaxBondLength - options.XMinBondLength) / options.numberOfPoints;
	const double interval = (options.XMaxBondLength - options.XMinBondLength) / nrThreads;

	double start = options.XMinBondLength;
	for (unsigned int i = 0; i < nrThreads; ++i)
	{
		threadsList.emplace_back(std::make_unique<HartreeFockThread>(options, this, start, start + interval + (i == nrThreads - 1 ? step : 0), step));

		if (0 == i)
			threadsList.back()->computeFirstAtom = true;

		if (nrThreads - 1 == i)
			threadsList.back()->computeSecondAtom = true;

		start += interval;

		threadsList.back()->Start();
	}

	CHartreeFockView* view = GetView();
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

	results.clear();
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
	else if (!cancel) {
		for (const auto& thrd : threadsList) {
			if (thrd->computeFirstAtom)
				atomsEnergy += thrd->firstAtomEnergy * (options.twoAtom1 ? 2 : 1);
			if (thrd->computeSecondAtom)
				atomsEnergy += thrd->secondAtomEnergy;
			results.insert(results.end(), thrd->results.begin(), thrd->results.end());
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
	if (!failure.IsEmpty()) {
		m_Chart.clear();
		m_Chart.title = L"Calculation failed";
		SetTitle(L"Failed");
	}
	else if (cancel) SetTitle(L"Canceled");
	else {
		SetChartData();
		SetTitle(L"Finished");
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

	SetChartData();

	CHartreeFockView* view = GetView();
	if (view) view->Invalidate();
}


void CHartreeFockDoc::SetChartData()
{
	if (results.size())
	{
		m_Chart.clear();

		SetChartBoundsAndTicks();

		std::vector<std::pair<double, double>> chartData;

		const double convAtomsEnergy = options.displayHartrees ? atomsEnergy / Hartree : atomsEnergy;

		for (auto val : results)
		{
			// without the atoms there is no binding energy
			if (2 == options.DisplayHOMOEnergy && !std::isfinite(convAtomsEnergy)) break;

			if (options.displayHartrees) 
			{
				std::get<1>(val) /= Hartree;
				std::get<2>(val) /= Hartree;
			}

			if (options.displayBohrs)
				std::get<0>(val) /= Bohr;

			if (2 == options.DisplayHOMOEnergy) chartData.emplace_back(std::make_pair(std::get<0>(val), convAtomsEnergy - std::get<1>(val)));
			else chartData.emplace_back(std::make_pair(std::get<0>(val), 0 == options.DisplayHOMOEnergy ? std::get<1>(val) : std::get<2>(val)));
		}

		if (options.displayHartrees)
			m_Chart.YAxisLabel = L"Energy (Hartree)";
		else
			m_Chart.YAxisLabel = L"Energy (eV)";

		if (options.displayBohrs)
			m_Chart.XAxisLabel = L"Bond Length (Bohrs)";
		else
			m_Chart.XAxisLabel = L"Bond Length (Ångströms)";


		m_Chart.AddDataSet(&chartData, 2, RGB(255, 0, 0));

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

	if (0 == options.DisplayHOMOEnergy)
		title += L" Molecule Energy";
	else if (1 == options.DisplayHOMOEnergy)
		title += L" HOMO Energy";
	else
		title += L" Binding Energy";

	if (2 == options.DisplayHOMOEnergy && !std::isfinite(atomsEnergy)) title += L" (atoms calculation failed)";
	else if (convergenceProblem) title += L" (convergence issues)";

	m_Chart.title = title;
}

Chemistry::Basis* CHartreeFockDoc::GetBasis(const Options& opt)
{
	Chemistry::Basis* basisPtr = nullptr;

	if (0 == opt.basis)
		basisPtr = &basisSTO3G;
	else if (1 == opt.basis)
		basisPtr = &basisSTO6G;
	else if (2 == opt.basis)
		basisPtr = &basis3_21G;
	else if (3 == opt.basis)
		basisPtr = &basis6_21G;
	else if (21 == opt.basis)
		basisPtr = &dz;
	else if (22 == opt.basis)
		basisPtr = &dzp;
	else basisPtr = GetBasis6_31(opt);

	return basisPtr;
}

Chemistry::Basis* CHartreeFockDoc::GetBasis6_31(const Options& opt)
{
	Chemistry::Basis* basisPtr = nullptr;

	if (4 == opt.basis)
		basisPtr = &basis6_31G;
	else if (5 == opt.basis)
		basisPtr = &basis6_31Gstar;
	else if (6 == opt.basis)
		basisPtr = &basis6_31plusGstarstar;
	else if (7 == opt.basis)
		basisPtr = &basis6_31plusG;
	else if (8 == opt.basis)
		basisPtr = &basis6_31plusGstar;
	else if (9 == opt.basis)
		basisPtr = &basis6_31plusplusG;
	else if (10 == opt.basis)
		basisPtr = &basis6_31plusplusGstar;
	else if (11 == opt.basis)
		basisPtr = &basis6_31plusplusGstarstar;
	else basisPtr = GetBasis6_311(opt);

	return basisPtr;
}

Chemistry::Basis* CHartreeFockDoc::GetBasis6_311(const Options& opt)
{
	Chemistry::Basis* basisPtr = nullptr;

	if (12 == opt.basis)
		basisPtr = &basis6_311G;
	else if (13 == opt.basis)
		basisPtr = &basis6_311Gstar;
	else if (14 == opt.basis)
		basisPtr = &basis6_311Gstarstar;
	else if (15 == opt.basis)
		basisPtr = &basis6_311plusG;
	else if (16 == opt.basis)
		basisPtr = &basis6_311plusGstar;
	else if (17 == opt.basis)
		basisPtr = &basis6_311plusGstarstar;
	else if (18 == opt.basis)
		basisPtr = &basis6_311plusplusG;
	else if (19 == opt.basis)
		basisPtr = &basis6_311plusplusGstar;
	else if (20 == opt.basis)
		basisPtr = &basis6_311plusplusGstarstar;

	return basisPtr;
}
