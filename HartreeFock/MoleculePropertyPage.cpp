// MoleculePropertyPage.cpp : implementation file
//

#include "stdafx.h"

#include "HartreeFock.h"
#include "MoleculePropertyPage.h"
#include "MainFrm.h"
#include "Basis.h"
#include "ChemUtils.h"
#include "HartreeFockDoc.h"

#include <cmath>
#include <exception>


// MoleculePropertyPage

IMPLEMENT_DYNAMIC(MoleculePropertyPage, CMFCPropertyPage)

MoleculePropertyPage::MoleculePropertyPage()
	: CMFCPropertyPage(IDD_MOLECULEPROPERTYPAGE)
{
	m_atom1 = theApp.options.m_atom1;
	m_atom2 = theApp.options.m_atom2;
	twoAtom1 = (theApp.options.twoAtom1 ? BST_CHECKED : BST_UNCHECKED);

	basis = theApp.options.basis;
	diffuseLayers = theApp.options.diffuseLayers;
	bondAngle = theApp.options.bondAngle;

	alphaElectrons = theApp.options.alphaElectrons;
	betaElectrons = theApp.options.betaElectrons;

	// also used for charting
	XMaxBondLength = theApp.options.XMaxBondLength;
	XMinBondLength = theApp.options.XMinBondLength; // not really for chart, but for calculations
}

BEGIN_MESSAGE_MAP(MoleculePropertyPage, CMFCPropertyPage)
	ON_CBN_SELCHANGE(IDC_BASIS_SET, &MoleculePropertyPage::OnBasisChanged)
	ON_CBN_SELCHANGE(IDC_DIFFUSE_LAYERS, &MoleculePropertyPage::OnDiffuseLayersChanged)
	ON_CBN_SELCHANGE(IDC_COMBO1, &MoleculePropertyPage::OnMoleculeChanged)
	ON_CBN_SELCHANGE(IDC_COMBO2, &MoleculePropertyPage::OnMoleculeChanged)
	ON_BN_CLICKED(IDC_CHECK1, &MoleculePropertyPage::OnMoleculeChanged)
	ON_EN_CHANGE(IDC_EDIT1, &MoleculePropertyPage::OnFieldChanged)
	ON_EN_CHANGE(IDC_EDIT5, &MoleculePropertyPage::OnFieldChanged)
	ON_EN_CHANGE(IDC_EDIT6, &MoleculePropertyPage::OnFieldChanged)
	ON_EN_CHANGE(IDC_EDIT7, &MoleculePropertyPage::OnFieldChanged)
	ON_EN_CHANGE(IDC_EDIT8, &MoleculePropertyPage::OnFieldChanged)
END_MESSAGE_MAP()


BOOL MoleculePropertyPage::OnApply()
{
	if (!UpdateData(TRUE)) return FALSE;

	ApplyValues();

	return CMFCPropertyPage::OnApply();
}


void MoleculePropertyPage::ApplyValues()
{
	theApp.options.m_atom1 = m_atom1;
	theApp.options.m_atom2 = m_atom2;
	theApp.options.twoAtom1 = twoAtom1 == BST_CHECKED;

	theApp.options.basis = basis;
	theApp.options.diffuseLayers = diffuseLayers;
	theApp.options.bondAngle = bondAngle;

	theApp.options.alphaElectrons = alphaElectrons;
	theApp.options.betaElectrons = betaElectrons;

	// also used for charting
	theApp.options.XMaxBondLength = XMaxBondLength;
	theApp.options.XMinBondLength = XMinBondLength; // not really for chart, but for calculations

	theApp.options.Save();

	dynamic_cast<CMainFrame*>(theApp.m_pMainWnd)->GetDocument()->ApplyChartOptions();
}


BOOL MoleculePropertyPage::OnInitDialog()
{
	CMFCPropertyPage::OnInitDialog();

	bondAngleEdit.allowNegative = true;
	minBondEdit.allowNegative = false;
	maxBondEdit.allowNegative = false;

	for (const auto& entry : BasisSets::catalog) basisCombo.AddString(entry.name);
	basisCombo.SetCurSel(basis);
	for (int n = 0; n <= Chemistry::Basis::maxDiffuseLayers; ++n)
	{
		CString label = L"Off";
		if (n > 0) label.Format(n == 1 ? L"%d layer" : L"%d layers", n);
		SendDlgItemMessage(IDC_DIFFUSE_LAYERS, CB_ADDSTRING, 0, reinterpret_cast<LPARAM>(label.GetString()));
	}
	SendDlgItemMessage(IDC_DIFFUSE_LAYERS, CB_SETCURSEL, diffuseLayers);
	FillAtomLists();

	bondAngleEdit.EnableWindow(twoAtom1 == BST_CHECKED);

	return TRUE;  // return TRUE unless you set the focus to a control
				  // EXCEPTION: OCX Property Pages should return FALSE
}


void MoleculePropertyPage::DoDataExchange(CDataExchange* pDX)
{
	CMFCPropertyPage::DoDataExchange(pDX);

	DDX_Control(pDX, IDC_EDIT1, bondAngleEdit);
	DDX_Control(pDX, IDC_EDIT7, minBondEdit);
	DDX_Control(pDX, IDC_EDIT8, maxBondEdit);
	DDX_Control(pDX, IDC_BASIS_SET, basisCombo);
	DDX_Control(pDX, IDC_COMBO1, comboBox1);
	DDX_Control(pDX, IDC_COMBO2, comboBox2);

	DDX_Text(pDX, IDC_EDIT1, bondAngle);
	DDX_Text(pDX, IDC_EDIT5, alphaElectrons);
	DDX_Text(pDX, IDC_EDIT6, betaElectrons);
	DDX_Text(pDX, IDC_EDIT7, XMinBondLength);
	DDX_Text(pDX, IDC_EDIT8, XMaxBondLength);
	if (pDX->m_bSaveAndValidate && !BondLengthScan::ValidRange(XMinBondLength, XMaxBondLength))
	{
		AfxMessageBox(L"Enter finite bond lengths. The minimum must be zero or greater and the maximum must exceed it.");
		const bool badMinimum = !std::isfinite(XMinBondLength) || XMinBondLength < 0.;
		pDX->PrepareEditCtrl(badMinimum ? IDC_EDIT7 : IDC_EDIT8);
		pDX->Fail();
	}

	DDX_Check(pDX, IDC_CHECK1, twoAtom1);
	DDX_CBIndex(pDX, IDC_BASIS_SET, basis);
	DDX_CBIndex(pDX, IDC_DIFFUSE_LAYERS, diffuseLayers);
	if (pDX->m_bSaveAndValidate && (comboBox1.GetCurSel() == CB_ERR || comboBox2.GetCurSel() == CB_ERR))
	{
		CString message;
		GetDlgItemText(IDC_BASIS_INFO, message);
		AfxMessageBox(message, MB_ICONWARNING);
		pDX->PrepareCtrl(comboBox1.GetCount() == 0 ? IDC_BASIS_SET :
			(comboBox1.GetCurSel() == CB_ERR ? IDC_COMBO1 : IDC_COMBO2));
		pDX->Fail();
	}

	if (pDX->m_bSaveAndValidate && !validDiffuseLayers)
	{
		CString message;
		GetDlgItemText(IDC_DIFFUSE_INFO, message);
		AfxMessageBox(message, MB_ICONWARNING);
		pDX->PrepareCtrl(IDC_DIFFUSE_LAYERS);
		pDX->Fail();
	}
	DDX_CBStringExact(pDX, IDC_COMBO1, m_atom1);
	DDX_CBStringExact(pDX, IDC_COMBO2, m_atom2);
}


void MoleculePropertyPage::OnBasisChanged()
{
	basis = basisCombo.GetCurSel();
	FillAtomLists();
	SetModified();
}

void MoleculePropertyPage::OnDiffuseLayersChanged()
{
	diffuseLayers = static_cast<int>(SendDlgItemMessage(IDC_DIFFUSE_LAYERS, CB_GETCURSEL));
	UpdateBasisInfo();
	SetModified();
}


void MoleculePropertyPage::FillAtomLists()
{
	comboBox1.ResetContent();
	comboBox2.ResetContent();

	auto* doc = static_cast<CMainFrame*>(theApp.m_pMainWnd)->GetDocument();
	selectedBasis = doc->GetBasis(basis);
	CString elements;
	if (selectedBasis)
	{
		for (const auto& atom : selectedBasis->atoms)
		{
			const CString name(Chemistry::ChemUtils::GetAtomNameForZ(atom.Z).c_str());
			if (!elements.IsEmpty()) elements += L", ";
			elements += name;
			comboBox1.AddString(name);
			comboBox2.AddString(name);
		}
	}
	SetDlgItemText(IDC_BASIS_ELEMENTS, elements);

	// Keep an unsupported atom pending until the user picks a replacement or
	// switches back. Changing basis alone must preserve the charge and spin.
	comboBox1.SetCurSel(comboBox1.FindStringExact(-1, m_atom1));
	comboBox2.SetCurSel(comboBox2.FindStringExact(-1, m_atom2));
	UpdateBasisInfo();
}


void MoleculePropertyPage::UpdateBasisInfo()
{
	const int i = comboBox1.GetCurSel(), j = comboBox2.GetCurSel();
	CString info, diffuseInfo;
	validDiffuseLayers = true;
	if (!selectedBasis)
		info = L"Basis file unavailable. Choose a different basis set.";
	else if (i == CB_ERR || j == CB_ERR)
		info.Format(L"%s is unavailable. Choose another element for atom %d.",
			(i == CB_ERR ? m_atom1 : m_atom2).GetString(), i == CB_ERR ? 1 : 2);
	else
	{
		const auto& first = selectedBasis->atoms[i];
		const auto& second = selectedBasis->atoms[j];
		const unsigned copies = twoAtom1 == BST_CHECKED ? 2 : 1;
		unsigned count = copies * first.CountNumberOfContractedGaussians() +
			second.CountNumberOfContractedGaussians();
		if (!diffuseLayers)
			diffuseInfo = L"Add diffuse shells for spectra and bond scans.";
		else
		{
			try
			{
				// Preview the same extrapolation as the worker, without modifying the catalog.
				auto added = [this](Systems::AtomWithShells atom) {
					return Chemistry::Basis::AddDiffuseLayers(atom, diffuseLayers);
				};
				const auto a = added(first), b = i == j ? a : added(second);
				count += copies * a + b;
				if (a || b)
				{
					diffuseInfo.Format(L"%s +%u", m_atom1.GetString(), a);
					if (i != j) diffuseInfo.AppendFormat(L", %s +%u", m_atom2.GetString(), b);
					diffuseInfo += L" functions per atom.";
				}
				else
				{
					validDiffuseLayers = false;
					diffuseInfo = L"No eligible shells. Turn off Auto diffuse or choose a basis with two uncontracted outer exponents.";
				}
			}
			catch (const std::exception& e)
			{
				validDiffuseLayers = false;
				diffuseInfo = CString(e.what());
			}
		}
		info.Format(L"%u Cartesian basis functions", count);

		// The restricted response solver allocates a dense (2N)^4 tensor
		// before applying state limits. Integral caches require additional memory.
		const double tensorMiB = sizeof(double) * std::pow(2. * count, 4) / (1024. * 1024.);
		if (validDiffuseLayers && tensorMiB >= 1.)
		{
			const bool gib = tensorMiB >= 1024.;
			diffuseInfo.AppendFormat(L"\r\nMolecular RHF spectrum tensor alone ~%.1f %s.",
				gib ? tensorMiB / 1024. : tensorMiB, gib ? L"GiB" : L"MiB");
		}
	}
	SetDlgItemText(IDC_BASIS_INFO, info);
	SetDlgItemText(IDC_DIFFUSE_INFO, diffuseInfo);
}


void MoleculePropertyPage::OnMoleculeChanged()
{
	const int i = comboBox1.GetCurSel(), j = comboBox2.GetCurSel();
	if (i != CB_ERR) comboBox1.GetLBText(i, m_atom1);
	if (j != CB_ERR) comboBox2.GetLBText(j, m_atom2);
	twoAtom1 = IsDlgButtonChecked(IDC_CHECK1);
	bondAngleEdit.EnableWindow(twoAtom1 == BST_CHECKED);
	UpdateBasisInfo();

	// Either atom can still be pending while the user changes the other.
	const auto z1 = Chemistry::ChemUtils::GetZForAtom(CStringA(m_atom1).GetString());
	const auto z2 = Chemistry::ChemUtils::GetZForAtom(CStringA(m_atom2).GetString());
	if (z1 && z2)
	{
		const unsigned int total = (twoAtom1 == BST_CHECKED ? 2 : 1) * z1 + z2;
		SetDlgItemInt(IDC_EDIT5, total / 2);
		SetDlgItemInt(IDC_EDIT6, total - total / 2);
	}
	SetModified();
}


void MoleculePropertyPage::OnFieldChanged()
{
	SetModified();
}
