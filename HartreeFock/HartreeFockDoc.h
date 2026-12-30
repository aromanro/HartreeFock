
// HartreeFockDoc.h : interface of the CHartreeFockDoc class
//


#pragma once

#include "Basis.h"
#include "BasisSets.h"

#include "Chart.h"



#include <array>
#include <atomic>
#include <chrono>
#include <list>
#include <memory>

#include "HartreeFockThread.h"

class CHartreeFockView;
struct PropertySession;
struct PolarizabilitySession;

class CHartreeFockDoc : public CDocument
{
protected: // create from serialization only
	CHartreeFockDoc();
	DECLARE_DYNCREATE(CHartreeFockDoc)

private:
	BasisSets::Library bases;
	double scanSpacing = 0.; // Original grid, independent of later chart bounds.
	// Keep the full-size result available even when a different preview is saved.
	std::shared_ptr<PropertySession> mainPropertySession;
	CString previousChartTitle;
	bool cancelRequested = false; // UI thread only
	std::chrono::steady_clock::time_point calculationStarted;
	int scanPoints = 0;

// Attributes
public:
	Chart m_Chart;

	std::atomic_int runningThreads;
	std::atomic_bool computationFailed{ false };

	Options options; // to save options into, will let the options from the app to be changed while running threads

	std::list<std::unique_ptr<HartreeFockThread>> threadsList;

	std::vector<std::tuple<double, double, double>> results;
	// Parallel to results on an overlap-tracked scan. Keep both surfaces,
	// signed dipoles and diagnostics in atomic units after releasing the worker.
	std::vector<HartreeFock::CISequencePoint> trackedResults;
	bool convergenceProblem;

	double atomsEnergy;

// Operations
// Overrides
	BOOL OnNewDocument() override;
	void Serialize(CArchive& ar) override;
#ifdef SHARED_HANDLERS
	void InitializeSearchContent() override;
	void OnDrawThumbnail(CDC& dc, LPRECT lprcBounds) override;
#endif // SHARED_HANDLERS

// Implementation
	~CHartreeFockDoc() override;
#ifdef _DEBUG
	void AssertValid() const override;
	void Dump(CDumpContext& dc) const override;
#endif

protected:
// Generated message map functions
	DECLARE_MESSAGE_MAP()

#ifdef SHARED_HANDLERS
	// Helper function that sets search content for a Search Handler
	void SetSearchContent(const CString& value);
#endif // SHARED_HANDLERS

public:
	afx_msg void OnComputationStart();
	bool isFinished();
	void PollCalculation();
	
	std::optional<SpectrumRun> spectrumRun;

	afx_msg void OnSpectrum();
	afx_msg void OnPolarizability();
	std::shared_ptr<PolarizabilitySession> polarizabilitySession;
	afx_msg void OnProperties();
	afx_msg void OnReplotProperties();
	afx_msg void OnUpdateReplotProperties(CCmdUI* ui);
	Chart& DisplayedChart();
	void ShowPropertyChart(std::shared_ptr<PropertySession> result);
	bool ShowingPropertyChart(const std::shared_ptr<PropertySession>& result) const {
		return result && mainPropertySession == result;
	}
	std::shared_ptr<PropertySession> propertySession;
	afx_msg void OnUpdateSpectrum(CCmdUI* ui);
	void BeginCalculation(const SpectrumRun* request);
	void StartThreads(const SpectrumRun* request);
	void SetSpectrumChart();

	void StopThreads(bool cancel = false);
	CHartreeFockView* GetView();
	afx_msg void OnUpdateComputationStart(CCmdUI *pCmdUI);
	void SetChartBoundsAndTicks();
	void ApplyChartOptions();
	const BasisSets::Library& GetBases() const { return bases; }
	Chemistry::Basis* GetBasis(int index);
	Chemistry::Basis* GetBasis(const Options& settings) { return GetBasis(settings.basis); }

protected:
	void SetChartData();
	void SetChartTitle();
};
