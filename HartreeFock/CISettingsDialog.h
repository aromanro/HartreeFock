#pragma once

#include "PostHF.h"

// Keep a private copy until OK. The containing options page or spectrum
// dialog can still discard all changes on Cancel.
class CISettingsDialog final : public CDialog
{
public:
	CISettingsDialog(HartreeFock::PostHFMethod method, const HartreeFock::CISettings& saved,
		int spectrumTarget = 0, bool diffuseH = false, bool allowTracking = false,
		int excitations = 0);
	HartreeFock::CISettings settings;

	// Target numbers follow the spectrum preferences. Zero selects the molecule.
	static HartreeFock::CISize Preview(HartreeFock::PostHFMethod method,
		const HartreeFock::CISettings& ci, int spectrumTarget = 0, bool diffuseH = false);
private:
	const HartreeFock::PostHFMethod method;
	const int target;
	const bool diffuseH;
	const bool allowTracking;
	const int excitations;
	BOOL OnInitDialog() override;
	BOOL OnCommand(WPARAM w, LPARAM l) override;
	void OnOK() override;
	HartreeFock::CISettings ReadSettings();
	void UpdatePreview();
};
