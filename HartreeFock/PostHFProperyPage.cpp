// PostHFProperyPage.cpp : implementation file
//

#include "stdafx.h"
#include "HartreeFock.h"
#include "PostHFProperyPage.h"

#include <cwchar>

using HartreeFock::PostHFMethod;

IMPLEMENT_DYNAMIC(PostHFProperyPage, CMFCPropertyPage)

PostHFProperyPage::PostHFProperyPage()
	: CMFCPropertyPage(IDD_POSTHFPROPERTYPAGE),
	computePostHF(theApp.options.computePostHF ? BST_CHECKED : BST_UNCHECKED),
	method(static_cast<int>(theApp.options.postHFmethod)), root(theApp.options.postHFRoot)
{
}

BEGIN_MESSAGE_MAP(PostHFProperyPage, CMFCPropertyPage)
	ON_BN_CLICKED(IDC_CHECK1, &PostHFProperyPage::OnSelectionChanged)
	ON_CBN_SELCHANGE(IDC_POSTHF_METHOD, &PostHFProperyPage::OnSelectionChanged)
	ON_EN_CHANGE(IDC_POSTHF_ROOT, &PostHFProperyPage::OnRootChanged)
END_MESSAGE_MAP()

BOOL PostHFProperyPage::OnApply()
{
	if (!UpdateData(TRUE)) return FALSE;

	theApp.options.computePostHF = computePostHF == BST_CHECKED;
	theApp.options.postHFmethod = static_cast<PostHFMethod>(method);
	theApp.options.postHFRoot = root;
	theApp.options.Save();
	return CMFCPropertyPage::OnApply();
}

BOOL PostHFProperyPage::OnInitDialog()
{
	CMFCPropertyPage::OnInitDialog();

	// The unsorted list uses the persisted method numbers as its indices.
	for (int i = 0; HartreeFock::ValidPostHFMethod(i); ++i)
	{
		const auto label = PostHFName(static_cast<PostHFMethod>(i));
		SendDlgItemMessage(IDC_POSTHF_METHOD, CB_ADDSTRING, 0, reinterpret_cast<LPARAM>(label));
	}
	SendDlgItemMessage(IDC_POSTHF_METHOD, CB_SETCURSEL, method);
	UpdateControls();
	return TRUE;
}

void PostHFProperyPage::DoDataExchange(CDataExchange* pDX)
{
	CMFCPropertyPage::DoDataExchange(pDX);
	DDX_Check(pDX, IDC_CHECK1, computePostHF);
	DDX_CBIndex(pDX, IDC_POSTHF_METHOD, method);
	if (!pDX->m_bSaveAndValidate)
	{
		SetDlgItemInt(IDC_POSTHF_ROOT, root);
		return;
	}

	if (!HartreeFock::ValidPostHFMethod(method))
	{
		AfxMessageBox(L"Choose a post-Hartree-Fock method.");
		pDX->PrepareCtrl(IDC_POSTHF_METHOD);
		pDX->Fail();
	}

	// Preserve a valid root across method changes. A disabled field must
	// never prevent saving the ground-state or plain HF options.
	CString text;
	GetDlgItemText(IDC_POSTHF_ROOT, text);
	wchar_t* end = nullptr;
	const auto value = std::wcstol(text.GetString(), &end, 10);
	if (*end == 0 && value >= 1 && value <= HartreeFock::maxPostHFRoot)
		root = static_cast<int>(value);
	else if (computePostHF == BST_CHECKED && IsExcitation(static_cast<PostHFMethod>(method)))
	{
		CString message;
		message.Format(L"Enter an excited-state root from 1 to %d.", HartreeFock::maxPostHFRoot);
		AfxMessageBox(message, MB_ICONWARNING);
		pDX->PrepareEditCtrl(IDC_POSTHF_ROOT);
		pDX->Fail();
	}
}

void PostHFProperyPage::UpdateControls()
{
	const bool enabled = IsDlgButtonChecked(IDC_CHECK1) == BST_CHECKED;
	const auto selected = static_cast<PostHFMethod>(SendDlgItemMessage(IDC_POSTHF_METHOD, CB_GETCURSEL));
	const bool excitation = IsExcitation(selected);
	GetDlgItem(IDC_POSTHF_METHOD_LABEL)->EnableWindow(enabled);
	GetDlgItem(IDC_POSTHF_METHOD)->EnableWindow(enabled);
	GetDlgItem(IDC_POSTHF_ROOT_LABEL)->EnableWindow(enabled && excitation);
	GetDlgItem(IDC_POSTHF_ROOT)->EnableWindow(enabled && excitation);

	CString hint;
	if (!enabled)
		hint = L"The scan uses Hartree-Fock energies. Enable post-Hartree-Fock to correct the ground-state energy or plot an excitation.";
	else if (!excitation)
		hint = L"The selected method corrects both molecular and atomic energies for the ground-state and binding energy charts. The HOMO energy stays at its Hartree-Fock value.";
	else
	{
		hint = L"The scan plots excitation energy, overriding the chart's energy selection.\r\n"
			L"RHF uses singlet states. UHF uses spin-conserving states.\r\n"
			L"Count positive roots from 1, including dark states.";
		if (selected == PostHFMethod::CISD)
			hint += L"\r\nUse the CIS root number before the doubles correction.";
		else if (selected == PostHFMethod::EOMCCSDTaStar)
			hint += L"\r\nCount roots before the final star correction.";
	}
	SetDlgItemText(IDC_POSTHF_HINT, hint);
}

void PostHFProperyPage::OnSelectionChanged()
{
	UpdateControls();
	SetModified();
}

void PostHFProperyPage::OnRootChanged()
{
	SetModified();
}
