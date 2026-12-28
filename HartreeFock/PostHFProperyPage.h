#pragma once


// PostHFProperyPage

class PostHFProperyPage : public CMFCPropertyPage
{
	DECLARE_DYNAMIC(PostHFProperyPage)

public:
	PostHFProperyPage();

	// Dialog Data
#ifdef AFX_DESIGN_TIME
	enum { IDD = IDD_POSTHFPROPERTYPAGE };
#endif
private:
	DECLARE_MESSAGE_MAP()

	BOOL OnApply() override;
	void UpdateControls();
	BOOL OnInitDialog() override;
	void DoDataExchange(CDataExchange* pDX) override;
	afx_msg void OnSelectionChanged();
	afx_msg void OnRootChanged();

	int computePostHF;
	int method;
	int root;
};


