#include "stdafx.h"
#include "HartreeFock.h"
#include "CISettingsDialog.h"
#include "MainFrm.h"
#include "ChemUtils.h"

using HartreeFock::PostHFMethod;

CISettingsDialog::CISettingsDialog(PostHFMethod selected, const HartreeFock::CISettings& saved,
	int spectrumTarget, bool extend, bool track, int count)
	: CDialog(IDD_CI_SETUP), settings(saved), method(selected), target(spectrumTarget), diffuseH(extend),
	allowTracking(track), excitations(count)
{
}

BOOL CISettingsDialog::OnInitDialog()
{
	CDialog::OnInitDialog();
	SetWindowText(CString(PostHFName(method)) + L" setup");
	GetDlgItem(IDC_CI_INACTIVE)->EnableWindow(method != PostHFMethod::FCI);
	GetDlgItem(IDC_CI_ACTIVE)->EnableWindow(method != PostHFMethod::FCI);
	GetDlgItem(IDC_CI_FROZEN)->EnableWindow(method == PostHFMethod::CASSCF);
	GetDlgItem(IDC_CI_WEIGHTS)->EnableWindow(method == PostHFMethod::CASSCF);
	GetDlgItem(IDC_CI_FOLLOW)->ShowWindow(allowTracking ? SW_SHOW : SW_HIDE);
	CheckDlgButton(IDC_CI_FOLLOW, settings.followState ? BST_CHECKED : BST_UNCHECKED);
	using namespace HartreeFock;
	if (spinOrbit) {
		settings.twiceSpin = CISettings::allSpins;
		settings.correction = MRPT2Method::None;
		GetDlgItem(IDC_CI_SPIN)->EnableWindow(FALSE);
	}
	for (const auto correction : { MRPT2Method::None, MRPT2Method::StronglyContractedNEVPT2,
		MRPT2Method::SingleStateCASPT2, MRPT2Method::PartiallyContractedNEVPT2 })
		SendDlgItemMessage(IDC_CI_PT_METHOD, CB_ADDSTRING, 0,
			reinterpret_cast<LPARAM>(CIText::correctionName(correction)));
	for (const auto label : { L"None", L"Real", L"Spectral imaginary" })
		SendDlgItemMessage(IDC_CI_PT_SHIFT, CB_ADDSTRING, 0, reinterpret_cast<LPARAM>(label));
	const bool cas = method != PostHFMethod::FCI;
	GetDlgItem(IDC_CI_PT_METHOD)->EnableWindow(cas && !spinOrbit);
	SendDlgItemMessage(IDC_CI_PT_METHOD, CB_SETCURSEL, cas ? static_cast<int>(settings.correction) : 0);
	SendDlgItemMessage(IDC_CI_PT_SHIFT, CB_SETCURSEL, cas ? static_cast<int>(settings.shift) : 0);
	if (cas)
	{
		SetDlgItemText(IDC_CI_PT_FROZEN, CIText::format(settings.frozenInactive, 1).c_str());
		SetDlgItemText(IDC_CI_PT_MAGNITUDE, CIText::format<double>({settings.shiftHartree}, 0).c_str());
	}
	if (method != PostHFMethod::FCI)
	{
		SetDlgItemText(IDC_CI_INACTIVE, CIText::format(settings.inactive, 1).c_str());
		SetDlgItemText(IDC_CI_ACTIVE, CIText::format(settings.active, 1).c_str());
	}
	if (method == PostHFMethod::CASSCF)
	{
		SetDlgItemText(IDC_CI_FROZEN, CIText::format(settings.frozen, 1).c_str());
		SetDlgItemText(IDC_CI_WEIGHTS, CIText::format(settings.weights, 0).c_str());
	}
	SetDlgItemText(IDC_CI_SPIN, CIText::spin(settings.twiceSpin).c_str());
	SetDlgItemInt(IDC_CI_WORKSPACE, settings.workspaceMiB);
	UpdatePreview();
	return TRUE;
}

HartreeFock::CISettings CISettingsDialog::ReadSettings()
{
	using namespace HartreeFock;
	auto read = [this](int id) {
		CString value;
		GetDlgItemText(id, value);
		return std::wstring(value.Trim().MakeLower().GetString());
	};
	auto ci = settings;
	if (method != PostHFMethod::FCI)
	{
		ci.inactive = CIText::orbitals(read(IDC_CI_INACTIVE));
		ci.active = CIText::orbitals(read(IDC_CI_ACTIVE));
		CIText::validateLists(ci);
		const int correction = static_cast<int>(SendDlgItemMessage(IDC_CI_PT_METHOD, CB_GETCURSEL));
		const int shift = correction == static_cast<int>(MRPT2Method::SingleStateCASPT2)
			? static_cast<int>(SendDlgItemMessage(IDC_CI_PT_SHIFT, CB_GETCURSEL)) : 0;
		CIText::readCorrection(ci, correction, correction ? read(IDC_CI_PT_FROZEN) : L"",
			shift, shift ? read(IDC_CI_PT_MAGNITUDE) : L"0");
	}
	if (method == PostHFMethod::CASSCF)
	{
		ci.frozen = CIText::orbitals(read(IDC_CI_FROZEN));
		ci.weights = CIText::weights(read(IDC_CI_WEIGHTS));
	}
	ci.twiceSpin = CIText::spin(read(IDC_CI_SPIN));
	if (allowTracking) ci.followState = IsDlgButtonChecked(IDC_CI_FOLLOW) == BST_CHECKED;
	if (!CIText::number(read(IDC_CI_WORKSPACE), ci.workspaceMiB) || ci.workspaceMiB < 0)
		throw std::invalid_argument("Enter a nonnegative CI workspace limit in MiB.");
	return ci;
}

HartreeFock::CISize CISettingsDialog::Preview(PostHFMethod method,
	const HartreeFock::CISettings& ci, int target, bool diffuseH)
{
	using Chemistry::ChemUtils;
	const auto o = theApp.options.ForSpectrum(static_cast<SpectrumTarget>(target));
	const auto* basis = static_cast<CMainFrame*>(theApp.m_pMainWnd)->GetDocument()->GetBasis(o);
	auto z = [](const CString& name) { return ChemUtils::GetZForAtom(CStringA(name).GetString()); };
	auto count = [&](unsigned int number) {
		const auto* source = basis ? basis->FindAtomByZ(number) : nullptr;
		if (!source) throw std::invalid_argument("Choose a basis containing the selected atoms.");
		auto atom = *source;
		if (o.diffuseLayers) Chemistry::Basis::AddDiffuseLayers(atom, o.diffuseLayers);
		return static_cast<int>(atom.CountNumberOfContractedGaussians(o.Spherical(basis->spherical)));
	};
	if (target)
	{
		const auto number = z(o.spectrumTarget == SpectrumTarget::Atom2 ? o.m_atom2 : o.m_atom1);
		const int orbitals = count(number) + (diffuseH ? 9 : 0);
		const auto [na, nb] = ChemUtils::GetGroundStateElectronsForZ(number);
		return PreviewCI(method, ci, orbitals, na, nb);
	}
	const int orbitals = count(z(o.m_atom1)) * (o.twoAtom1 ? 2 : 1) + count(z(o.m_atom2));
	const auto [na, nb] = o.MolecularPopulations();
	return PreviewCI(method, ci, orbitals, na, nb);
}

void CISettingsDialog::UpdatePreview()
{
	using namespace HartreeFock;
	const auto methodPT = static_cast<MRPT2Method>(SendDlgItemMessage(IDC_CI_PT_METHOD, CB_GETCURSEL));
	const bool caspt = methodPT == MRPT2Method::SingleStateCASPT2;
	GetDlgItem(IDC_CI_PT_FROZEN)->EnableWindow(methodPT != MRPT2Method::None);
	GetDlgItem(IDC_CI_PT_SHIFT)->EnableWindow(caspt);
	GetDlgItem(IDC_CI_PT_MAGNITUDE)->EnableWindow(caspt && SendDlgItemMessage(IDC_CI_PT_SHIFT, CB_GETCURSEL) > 0);
	CString preview;
	try {
		const auto ci = ReadSettings();
		const auto info = previewOrbitals ?
			PreviewCI(method, ci, previewOrbitals, previewAlpha, previewBeta) :
			Preview(method, ci, target, diffuseH);
		const double d = static_cast<double>(info.determinants);
		preview.Format(L"Applied system has %d %s in %d orbitals, %zu determinants.\r\n"
			L"%zu states. One dense matrix %.3g MiB. CI limit %zu MiB.",
			info.activeElectrons, info.activeElectrons == 1 ? L"electron" : L"electrons",
			info.activeOrbitals, info.determinants, info.spinStates,
			d * d * sizeof(double) / 1048576., info.workspaceLimit / 1048576);
		if (CorrectCAS(method, ci))
		{
			const bool tracked = allowTracking && ci.followState;
			const auto roots = tracked ? 2 : CASParentCount(method, ci, info.spinStates, excitations);
			preview.AppendFormat(L"\r\nPT2 %.3g MiB/root, %zu patterns, %zu parent state(s)%s.",
				info.ptWorkspace / 1048576., info.ptPatterns, roots,
				!tracked && roots < info.spinStates && excitations > 0 ? L"+" : L"");
		}
		if (info.excludesClosedShell && (previewOrbitals ? previewRestricted : theApp.options.restricted))
			preview += L"\r\nThe RHF determinant is outside the chosen active space.";
	}
	catch (const std::exception& e) {
		preview = CString(e.what());
	}
	SetDlgItemText(IDC_CI_PREVIEW, preview);
}

BOOL CISettingsDialog::OnCommand(WPARAM w, LPARAM l)
{
	if (HIWORD(w) == EN_CHANGE || HIWORD(w) == CBN_SELCHANGE || LOWORD(w) == IDC_CI_FOLLOW)
		UpdatePreview();
	return CDialog::OnCommand(w, l);
}

void CISettingsDialog::OnOK()
{
	try {
		// Geometry changes on another property page may still be pending.
		// Validate against the final system again before starting the worker.
		settings = ReadSettings();
		CDialog::OnOK();
	}
	catch (const std::exception& e) {
		AfxMessageBox(CString(e.what()), MB_ICONWARNING);
	}
}
