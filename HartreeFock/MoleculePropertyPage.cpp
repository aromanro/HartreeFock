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
#include <set>

namespace {
	unsigned selectedZ(const CComboBox& combo)
	{
		const int row = combo.GetCurSel();
		return row == CB_ERR ? 0 : static_cast<unsigned>(combo.GetItemData(row));
	}
}

// MoleculePropertyPage

IMPLEMENT_DYNAMIC(MoleculePropertyPage, CMFCPropertyPage)

MoleculePropertyPage::MoleculePropertyPage()
	: CMFCPropertyPage(IDD_MOLECULEPROPERTYPAGE)
{
	m_atom1 = theApp.options.m_atom1;
	m_atom2 = theApp.options.m_atom2;
	twoAtom1 = (theApp.options.twoAtom1 ? BST_CHECKED : BST_UNCHECKED);

	basis = theApp.options.basis;
	angularBasis = static_cast<int>(theApp.options.angularBasis);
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
	ON_CBN_SELCHANGE(IDC_ANGULAR_BASIS, &MoleculePropertyPage::OnBasisChanged)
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
	theApp.options.angularBasis = static_cast<Options::AngularBasis>(angularBasis);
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

	for (const auto label : { L"Basis file", L"Spherical", L"Cartesian" })
		SendDlgItemMessage(IDC_ANGULAR_BASIS, CB_ADDSTRING, 0, reinterpret_cast<LPARAM>(label));
	SendDlgItemMessage(IDC_ANGULAR_BASIS, CB_SETCURSEL, angularBasis);
	for (int n = 0; n <= Chemistry::Basis::maxDiffuseLayers; ++n)
	{
		CString label = L"Off";
		if (n > 0) label.Format(n == 1 ? L"%d layer" : L"%d layers", n);
		SendDlgItemMessage(IDC_DIFFUSE_LAYERS, CB_ADDSTRING, 0, reinterpret_cast<LPARAM>(label.GetString()));
	}
	SendDlgItemMessage(IDC_DIFFUSE_LAYERS, CB_SETCURSEL, diffuseLayers);
	FillAtomLists();
	FillBasisList();
	if (basis != theApp.options.basis) SetModified();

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
	DDX_CBIndex(pDX, IDC_DIFFUSE_LAYERS, diffuseLayers);
	DDX_CBIndex(pDX, IDC_ANGULAR_BASIS, angularBasis);
	if (pDX->m_bSaveAndValidate && !UpdateBasisInfo())
	{
		CString message;
		GetDlgItemText(IDC_BASIS_INFO, message);
		AfxMessageBox(message, MB_ICONWARNING);
		pDX->PrepareCtrl(comboBox2.GetCurSel() == CB_ERR ? IDC_COMBO2 : IDC_COMBO1);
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
	angularBasis = static_cast<int>(SendDlgItemMessage(IDC_ANGULAR_BASIS, CB_GETCURSEL));
	UpdateBasisInfo();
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

	// Either atom can change independently of the current basis.
	const auto* doc = static_cast<CMainFrame*>(theApp.m_pMainWnd)->GetDocument();
	std::set<unsigned> elements;
	for (const auto& loaded : doc->GetBases())
		for (const auto& atom : loaded.atoms) elements.insert(atom.Z);
	for (const unsigned z : elements)
	{
		const CString name(Chemistry::ChemUtils::GetAtomNameForZ(z).c_str());
		comboBox1.SetItemData(comboBox1.AddString(name), z);
		comboBox2.SetItemData(comboBox2.AddString(name), z);
	}

	comboBox1.SetCurSel(comboBox1.FindStringExact(-1, m_atom1));
	comboBox2.SetCurSel(comboBox2.FindStringExact(-1, m_atom2));
}


void MoleculePropertyPage::FillBasisList()
{
	const auto* doc = static_cast<CMainFrame*>(theApp.m_pMainWnd)->GetDocument();
	const auto choices = BasisSets::compatible(doc->GetBases(), selectedZ(comboBox1), selectedZ(comboBox2));
	const int preferred = BasisSets::select(choices, basis);
	basisCombo.ResetContent();
	for (int index : choices)
	{
		// Filtered row numbers must never be saved as catalog indices.
		const int row = basisCombo.AddString(BasisSets::catalog[index].name);
		basisCombo.SetItemData(row, index);
		if (index == preferred) basisCombo.SetCurSel(row);
	}
	basisCombo.EnableWindow(!choices.empty());
	UpdateBasisInfo();
}


bool MoleculePropertyPage::UpdateBasisInfo()
{
	const int row = basisCombo.GetCurSel();
	basis = row == CB_ERR ? -1 : static_cast<int>(basisCombo.GetItemData(row));
	auto* doc = static_cast<CMainFrame*>(theApp.m_pMainWnd)->GetDocument();
	const auto* selectedBasis = doc->GetBasis(basis);
	const auto z1 = selectedZ(comboBox1), z2 = selectedZ(comboBox2);
	const auto* atom1 = selectedBasis ? selectedBasis->FindAtomByZ(z1) : nullptr;
	const auto* atom2 = selectedBasis ? selectedBasis->FindAtomByZ(z2) : nullptr;
	CString elements, info, diffuseInfo;
	if (selectedBasis)
		for (const auto& atom : selectedBasis->atoms)
		{
			if (!elements.IsEmpty()) elements += L", ";
			elements += CString(Chemistry::ChemUtils::GetAtomNameForZ(atom.Z).c_str());
		}
	SetDlgItemText(IDC_BASIS_ELEMENTS, elements);

	validDiffuseLayers = true;
	if (!z1 || !z2)
		info = comboBox1.GetCount() ? L"Select both elements." : L"No basis files available.";
	else if (!atom1 || !atom2)
		info = L"No basis covers both elements. Change an atom.";
	else
	{
		const auto& first = *atom1;
		const auto& second = *atom2;
		const unsigned copies = twoAtom1 == BST_CHECKED ? 2 : 1;
		const bool spherical = Options::Spherical(static_cast<Options::AngularBasis>(angularBasis), selectedBasis->spherical);
		unsigned count = copies * first.CountNumberOfContractedGaussians(spherical) +
			second.CountNumberOfContractedGaussians(spherical);
		if (!diffuseLayers)
			diffuseInfo = L"Add diffuse shells for spectra and bond scans.";
		else
		{
			try
			{
				// Preview the same extrapolation as the worker, without modifying the catalog.
				auto added = [this, spherical](Systems::AtomWithShells atom) {
					const auto before = atom.CountNumberOfContractedGaussians(spherical);
					Chemistry::Basis::AddDiffuseLayers(atom, diffuseLayers);
					return atom.CountNumberOfContractedGaussians(spherical) - before;
				};
				const auto a = added(first), b = z1 == z2 ? a : added(second);
				count += copies * a + b;
				if (a || b)
				{
					diffuseInfo.Format(L"%s +%u", m_atom1.GetString(), a);
					if (z1 != z2) diffuseInfo.AppendFormat(L", %s +%u", m_atom2.GetString(), b);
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
		info.Format(L"%u %s functions", count, spherical ? L"spherical" : L"Cartesian");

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
	return atom1 && atom2;
}


void MoleculePropertyPage::OnMoleculeChanged()
{
	const int i = comboBox1.GetCurSel(), j = comboBox2.GetCurSel();
	if (i != CB_ERR) comboBox1.GetLBText(i, m_atom1);
	if (j != CB_ERR) comboBox2.GetLBText(j, m_atom2);
	twoAtom1 = IsDlgButtonChecked(IDC_CHECK1);
	bondAngleEdit.EnableWindow(twoAtom1 == BST_CHECKED);
	FillBasisList();

	const auto z1 = selectedZ(comboBox1), z2 = selectedZ(comboBox2);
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
