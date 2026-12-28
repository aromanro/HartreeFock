#pragma once
#include "afxwin.h"

#include "NumberEdit.h"

namespace Chemistry { class Basis; }

// MoleculePropertyPage

class MoleculePropertyPage : public CMFCPropertyPage
{
	DECLARE_DYNAMIC(MoleculePropertyPage)

public:
	MoleculePropertyPage();

#ifdef AFX_DESIGN_TIME
	enum { IDD = IDD_MOLECULEPROPERTYPAGE };
#endif

private:
	DECLARE_MESSAGE_MAP()

	virtual BOOL OnApply();
	void ApplyValues();
	virtual BOOL OnInitDialog();
	virtual void DoDataExchange(CDataExchange* pDX);


	void FillAtomLists();
	void UpdateBasisInfo();

	afx_msg void OnBasisChanged();
	afx_msg void OnDiffuseLayersChanged();
	afx_msg void OnMoleculeChanged();
	afx_msg void OnFieldChanged();

	CString m_atom1;
	CString m_atom2;
	int twoAtom1;
	int basis;
	int diffuseLayers;
	bool validDiffuseLayers = true;
	const Chemistry::Basis* selectedBasis = nullptr;
	double bondAngle;

	int alphaElectrons;
	int betaElectrons;

	// also used for charting
	double XMaxBondLength;
	double XMinBondLength; // not really for chart, but for calculations

	CNumberEdit bondAngleEdit;
	CNumberEdit minBondEdit;
	CNumberEdit maxBondEdit;
	CComboBox basisCombo;
	CComboBox comboBox1;
	CComboBox comboBox2;
};


