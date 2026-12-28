// HartreeFockPropertyPage.cpp : implementation file
//

#include "stdafx.h"
#include "HartreeFock.h"
#include "HartreeFockPropertyPage.h"



// HartreeFockPropertyPage

IMPLEMENT_DYNAMIC(HartreeFockPropertyPage, CMFCPropertyPage)

HartreeFockPropertyPage::HartreeFockPropertyPage()
	: CMFCPropertyPage(IDD_HARTREEFOCKPROPERTYPAGE)
{
	m_Method = (theApp.options.restricted ? 0 : 1);
	m_Alpha = theApp.options.alpha;
	m_Guess = theApp.options.initialGuess;
	iterations = theApp.options.iterations;
	asymmetry = theApp.options.asymmetry;
	addAsymmetry = (theApp.options.addAsymmetry ? BST_CHECKED : BST_UNCHECKED);

	useOrthonormalBasis = theApp.options.useOrthonormalBasis ? BST_CHECKED : BST_UNCHECKED;
	useDIIS = (theApp.options.useDIIS ? BST_CHECKED : BST_UNCHECKED);
	enforceAtomicSymmetry = theApp.options.enforceAtomicSymmetry ? BST_CHECKED : BST_UNCHECKED;
	maxDIISiterations = theApp.options.maxDIISiterations;
	normalIterAfterDIIS = theApp.options.normalIterAfterDIIS;
}

BEGIN_MESSAGE_MAP(HartreeFockPropertyPage, CMFCPropertyPage)
	ON_BN_CLICKED(IDC_RADIO1, &HartreeFockPropertyPage::OnBnClickedRadio1)
	ON_BN_CLICKED(IDC_RADIO2, &HartreeFockPropertyPage::OnBnClickedRadio2)
	ON_EN_CHANGE(IDC_EDIT1, &HartreeFockPropertyPage::OnEnChangeEdit1)
	ON_EN_CHANGE(IDC_EDIT2, &HartreeFockPropertyPage::OnEnChangeEdit2)
	ON_EN_CHANGE(IDC_EDIT3, &HartreeFockPropertyPage::OnEnChangeEdit3)
	ON_BN_CLICKED(IDC_CHECK2, &HartreeFockPropertyPage::OnBnClickedCheck2)
	ON_EN_CHANGE(IDC_EDIT4, &HartreeFockPropertyPage::OnEnChangeEdit4)
	ON_BN_CLICKED(IDC_ORTHONORMAL_BASIS, &HartreeFockPropertyPage::OnSCFOptionChanged)
	ON_BN_CLICKED(IDC_CHECK5, &HartreeFockPropertyPage::OnBnClickedCheck5)
	ON_BN_CLICKED(IDC_ATOMIC_SYMMETRY, &HartreeFockPropertyPage::OnSCFOptionChanged)
	ON_EN_CHANGE(IDC_EDIT5, &HartreeFockPropertyPage::OnEnChangeEdit5)
	ON_EN_CHANGE(IDC_EDIT6, &HartreeFockPropertyPage::OnEnChangeEdit6)
END_MESSAGE_MAP()

// HartreeFockPropertyPage message handlers

BOOL HartreeFockPropertyPage::OnApply()
{
	UpdateData();

	ApplyValues();

	return CMFCPropertyPage::OnApply();
}


void HartreeFockPropertyPage::ApplyValues()
{
	theApp.options.restricted = m_Method == 0;
	theApp.options.alpha = m_Alpha;
	theApp.options.initialGuess = m_Guess;
	theApp.options.iterations = iterations;
	theApp.options.asymmetry = asymmetry;
	theApp.options.addAsymmetry = addAsymmetry == BST_CHECKED;

	theApp.options.useOrthonormalBasis = useOrthonormalBasis == BST_CHECKED;
	theApp.options.useDIIS = useDIIS == BST_CHECKED;
	theApp.options.enforceAtomicSymmetry = enforceAtomicSymmetry == BST_CHECKED;
	theApp.options.maxDIISiterations = maxDIISiterations;
	theApp.options.normalIterAfterDIIS = normalIterAfterDIIS;

	theApp.options.Save();
}


BOOL HartreeFockPropertyPage::OnInitDialog()
{
	CMFCPropertyPage::OnInitDialog();

	// TODO:  Add extra initialization here
	m_AlphaEdit.allowNegative = false;
	m_GuessEdit.allowNegative = false;
	m_AsymmetryEdit.allowNegative = false;
	GetDlgItem(IDC_ATOMIC_SYMMETRY)->EnableWindow(useDIIS == BST_CHECKED);

	return TRUE;  // return TRUE unless you set the focus to a control
				  // EXCEPTION: OCX Property Pages should return FALSE
}


void HartreeFockPropertyPage::OnBnClickedRadio1()
{
	SetModified();
}


void HartreeFockPropertyPage::OnBnClickedRadio2()
{
	SetModified();
}


void HartreeFockPropertyPage::OnEnChangeEdit1()
{
	SetModified();
}


void HartreeFockPropertyPage::OnEnChangeEdit2()
{
	SetModified();
}


void HartreeFockPropertyPage::DoDataExchange(CDataExchange* pDX)
{
	// TODO: Add your specialized code here and/or call the base class

	CMFCPropertyPage::DoDataExchange(pDX);
	
	DDX_Control(pDX, IDC_EDIT1, m_AlphaEdit);
	DDX_Control(pDX, IDC_EDIT2, m_GuessEdit);
	DDX_Control(pDX, IDC_EDIT4, m_AsymmetryEdit);

	DDX_Radio(pDX, IDC_RADIO1, m_Method);
	DDX_Text(pDX, IDC_EDIT1, m_Alpha);
	DDX_Text(pDX, IDC_EDIT2, m_Guess);
	DDX_Text(pDX, IDC_EDIT3, iterations);
	DDX_Text(pDX, IDC_EDIT4, asymmetry);
	DDX_Check(pDX, IDC_CHECK2, addAsymmetry);

	DDX_Check(pDX, IDC_ORTHONORMAL_BASIS, useOrthonormalBasis);
	DDX_Check(pDX, IDC_CHECK5, useDIIS);
	DDX_Check(pDX, IDC_ATOMIC_SYMMETRY, enforceAtomicSymmetry);
	DDX_Text(pDX, IDC_EDIT5, maxDIISiterations);
	DDX_Text(pDX, IDC_EDIT6, normalIterAfterDIIS);

	DDV_MinMaxDouble(pDX, m_Alpha, 0.01, 1.);
	DDV_MinMaxDouble(pDX, m_Guess, 0., 10.);
	DDV_MinMaxUInt(pDX, iterations, 50, 500000);
	DDV_MinMaxDouble(pDX, asymmetry, 0.0, 1.);
	DDV_MinMaxUInt(pDX, maxDIISiterations, 50, 500000);
	DDV_MinMaxUInt(pDX, normalIterAfterDIIS, 0, 500000);
}


void HartreeFockPropertyPage::OnEnChangeEdit3()
{
	SetModified();
}


void HartreeFockPropertyPage::OnBnClickedCheck2()
{
	SetModified();
}


void HartreeFockPropertyPage::OnEnChangeEdit4()
{
	SetModified();
}


void HartreeFockPropertyPage::OnBnClickedCheck5()
{
	GetDlgItem(IDC_ATOMIC_SYMMETRY)->EnableWindow(IsDlgButtonChecked(IDC_CHECK5) == BST_CHECKED);
	SetModified();
}


void HartreeFockPropertyPage::OnSCFOptionChanged()
{
	SetModified();
}


void HartreeFockPropertyPage::OnEnChangeEdit5()
{
	SetModified();
}


void HartreeFockPropertyPage::OnEnChangeEdit6()
{
	SetModified();
}
