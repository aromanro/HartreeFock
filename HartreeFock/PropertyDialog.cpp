#include "stdafx.h"
#include "HartreeFock.h"
#include "HartreeFockDoc.h"
#include "PropertyDialog.h"
#include "PropertyJob.h"
#include "CISettingsDialog.h"
#include <chrono>
#include <filesystem>
#include <fstream>
#include <future>
#include <iomanip>
#include <limits>
#include <sstream>
#include <vector>

struct PropertyInputs
{
	std::vector<std::pair<int, CString>> edits;
	std::vector<std::pair<int, int>> selections;
	std::vector<std::pair<int, bool>> checks;
	HartreeFock::CISettings ci, socCI;
};

struct PropertySession
{
	PropertyInputs inputs;
	std::shared_ptr<const HartreeFock::PropertyResult> raw;
	HartreeFock::PropertyDisplay display;
	HartreeFock::PropertyOutput output;
	CString basis;
	// Built once on the UI thread after a successful calculation or replot.
	// The document may retain this session independently of the next preview.
	Chart chart;
	bool plotted = false, binnedSticks = false;
};

Chart& PropertyChart(PropertySession& result)
{
	return result.chart;
}

namespace {
	using Task = HartreeFock::PropertyTask;
	using Method = HartreeFock::PostHFMethod;
	using Derivative = HartreeFock::DerivativeMethod;
	using Shape = Spectral::ElectronicSpectrum::LineShape;
	using Unit = HartreeFock::GeometryUnit;
	namespace Parse = HartreeFock::CIText;
	const std::optional<Method> methods[] = { std::nullopt, Method::MP2, Method::CCSD,
		Method::CCSD_T, Method::CIS, Method::FCI, Method::CASCI, Method::CASSCF };
	const Derivative derivatives[] = { Derivative::None, Derivative::Numerical,
		Derivative::Analytical, Derivative::Compare, Derivative::GradientDifference };
	const wchar_t* axes[] = { L"eV", L"nm", L"cm^-1", L"THz", L"hartree" };

	bool phosphorescence(Task t)
	{
		return t == Task::Phosphorescence || t == Task::VibronicPhosphorescence;
	}

	bool usesSOC(Task t) { return t == Task::SpinOrbit || phosphorescence(t); }
	bool usesQuanta(Task t) { return t == Task::Relaxation || t == Task::VibronicPhosphorescence; }

	CString multiline(const std::string& text)
	{
		CString lines(text.c_str());
		lines.Replace(L"\r\n", L"\n");
		lines.Replace(L"\n", L"\r\n");
		return lines;
	}

	struct Progress
	{
		std::atomic_bool stop{ false };
		std::atomic_int steps{ 0 };
		std::atomic<double> gradient{ 0. };
	};

	class PropertyDialog final : public CDialog
	{
	public:
		PropertyDialog(CHartreeFockDoc& doc, const Options& opt, const std::shared_ptr<PropertySession>& result)
			: CDialog(IDD_PROPERTIES), document(doc), options(opt), saved(result), ci(opt.scanCI), socCI(opt.spectrumCI) {
			socCI.twiceSpin = HartreeFock::CISettings::allSpins;
			socCI.correction = HartreeFock::MRPT2Method::None;
		}

	private:
		CHartreeFockDoc& document;
		const Options& options;
		std::shared_ptr<PropertySession> saved;
		HartreeFock::CISettings ci, socCI;
		CRect originalReport;
		bool relaxationMix = false;
		CString basis, estimate;
		std::shared_ptr<Progress> progress;
		std::future<std::shared_ptr<PropertySession>> worker;

		void select(int id, int index) { SendDlgItemMessage(id, CB_SETCURSEL, index); }
		int index(int id) { return static_cast<int>(SendDlgItemMessage(id, CB_GETCURSEL)); }
		bool checked(int id) { return IsDlgButtonChecked(id) == BST_CHECKED; }
		CString value(int id) { CString v; GetDlgItemText(id, v); return v; }
		Unit unit() { return index(IDC_PROP_UNIT) ? Unit::Bohr : Unit::Angstrom; }
		Task task() { return static_cast<Task>(index(IDC_PROP_TASK)); }

		// Only the two relaxed SOC jobs use a restricted method list. Preserve
		// the original method indices for the other tasks and saved inputs.
		int methodIndex() {
			return static_cast<int>(SendDlgItemMessage(IDC_PROP_METHOD, CB_GETITEMDATA, index(IDC_PROP_METHOD)));
		}

		void fillMethods(Task t, int preferred)
		{
			SendDlgItemMessage(IDC_PROP_METHOD, CB_RESETCONTENT);
			const wchar_t* names[] = { L"HF", L"MP2", L"CCSD", L"CCSD(T)", L"CIS", L"FCI", L"CASCI", L"CASSCF" };
			if (phosphorescence(t) && methods[preferred] != Method::FCI) preferred = 6;
			static_assert(_countof(names) == _countof(methods));
			for (int i = 0; i < static_cast<int>(_countof(names)); ++i) {
				if (phosphorescence(t) && methods[i] != Method::FCI && methods[i] != Method::CASCI) continue;
				const int row = static_cast<int>(SendDlgItemMessage(IDC_PROP_METHOD, CB_ADDSTRING,
					0, reinterpret_cast<LPARAM>(names[i])));
				SendDlgItemMessage(IDC_PROP_METHOD, CB_SETITEMDATA, row, i);
				if (i == preferred) select(IDC_PROP_METHOD, row);
			}
		}

		template<class T> T number(int id, const char* message) {
			T v;
			if (!Parse::number(value(id).GetString(), v) || !std::isfinite(double(v)) || v < 0)
				throw std::invalid_argument(message);
			return v;
		}

		void fill(int id, std::initializer_list<const wchar_t*> items, int active = 0)
		{
			for (auto label : items) SendDlgItemMessage(id, CB_ADDSTRING, 0, reinterpret_cast<LPARAM>(label));
			select(id, active);
		}

		void fillObservables(HartreeFock::Observation selected)
		{
			using Obs = HartreeFock::Observation;
			SendDlgItemMessage(IDC_PROP_OBSERVABLE, CB_RESETCONTENT);
			if (phosphorescence(task()))
				fill(IDC_PROP_OBSERVABLE, { L"Photon rate", L"Radiated power" }, selected == Obs::Power ? 1 : 0);
			else
				fill(IDC_PROP_OBSERVABLE, { L"Absorption", L"Photon rate", L"Radiated power" },
					selected == Obs::Default ? 0 : int(selected));
		}

		void seed()
		{
			const auto& o = options;
			const double r = o.spectrumBondAngstrom > 0. ? o.spectrumBondAngstrom : 1.;
			const double angle = o.bondAngle * std::acos(-1.) / 360.;
			const std::string a = CStringA(o.m_atom1).GetString(), b = CStringA(o.m_atom2).GetString();
			std::ostringstream xyz;
			xyz.imbue(std::locale::classic());
			xyz << std::setprecision(15);
			if (o.twoAtom1)
				xyz << "3\nAngstrom\n" << a << ' ' << r*cos(angle) << ' ' << r*sin(angle)
					<< " 0\n" << b << " 0 0 0\n" << a << ' ' << r*cos(angle) << ' ' << -r*sin(angle) << " 0\n";
			else
				xyz << "2\nAngstrom\n" << a << ' ' << -r/2 << " 0 0\n" << b << ' ' << r/2 << " 0 0\n";
			SetDlgItemText(IDC_PROP_XYZ, multiline(xyz.str()));
			// Keep automatic populations automatic if a neutral XYZ is pasted.
			Options neutral = o;
			neutral.alphaElectrons = neutral.betaElectrons = 0;
			const bool automatic = o.MolecularPopulations() == neutral.MolecularPopulations();
			SetDlgItemInt(IDC_PROP_SPIN_A, automatic ? 0 : o.alphaElectrons);
			SetDlgItemInt(IDC_PROP_SPIN_B, automatic ? 0 : o.betaElectrons);
		}

		void updateBasis()
		{
			basis = BasisSets::catalog[index(IDC_PROP_BASIS)].name;
			if (options.diffuseLayers) basis.AppendFormat(L" + %d diffuse layer(s)", options.diffuseLayers);
			SetWindowText(L"Structure and spectroscopy   |   " + basis);
		}

		// The initial XYZ and active space belong to the successful calculation.
		// Replotting or cancelling an unrelated job must not replace them.
		PropertyInputs inputs()
		{
			PropertyInputs result;
			for (int id : { IDC_PROP_XYZ, IDC_PROP_SPIN_A, IDC_PROP_SPIN_B, IDC_PROP_ROOT,
					IDC_PROP_STEP, IDC_PROP_RANGE, IDC_PROP_LIMITS, IDC_PROP_ZEFF, IDC_PROP_SOURCE })
				result.edits.emplace_back(id, value(id));
			for (int id : { IDC_PROP_TASK, IDC_PROP_METHOD, IDC_PROP_UNIT, IDC_PROP_SCF, IDC_PROP_BASIS,
					IDC_PROP_GRAD, IDC_PROP_HESS, IDC_PROP_DIPOLE })
				result.selections.emplace_back(id, index(id));
			for (int id : { IDC_PROP_MIX, IDC_PROP_EXTRAP, IDC_PROP_SCALAR, IDC_PROP_APPROX })
				result.checks.emplace_back(id, checked(id));
			result.ci = ci;
			result.socCI = socCI;
			return result;
		}

		BOOL OnInitDialog() override
		{
			CDialog::OnInitDialog();
			for (const auto& entry : BasisSets::catalog)
				SendDlgItemMessage(IDC_PROP_BASIS, CB_ADDSTRING, 0, reinterpret_cast<LPARAM>(entry.name));
			select(IDC_PROP_BASIS, BasisSets::valid(options.basis) ? options.basis : BasisSets::defaultIndex);
			updateBasis();
			SendDlgItemMessage(IDC_PROP_XYZ, EM_SETLIMITTEXT, 1024*1024);
			SendDlgItemMessage(IDC_PROP_RESULT, EM_SETLIMITTEXT, 0);
			GetDlgItem(IDC_PROP_RESULT)->GetWindowRect(originalReport);
			ScreenToClient(originalReport);
			fill(IDC_PROP_UNIT, { L"Angstrom", L"Bohr" });
			fill(IDC_PROP_SCF, { L"Auto", L"RHF", L"UHF" }, options.restricted ? 0 : 2);
			fill(IDC_PROP_TASK, { L"Single-point energy", L"Derivatives at input geometry",
				L"Optimize geometry", L"Optimize and compute harmonic IR", L"Spin-orbit interaction",
				L"Relaxation and vibronic emission", L"Diatomic radial IR", L"Diatomic radial emission",
				L"Phosphorescence at relaxed T1", L"Vibronic phosphorescence (S0 / T1)" }, 1);
			fillMethods(saved ? saved->raw->job.task : task(), 0);
			for (int id : { IDC_PROP_GRAD, IDC_PROP_HESS, IDC_PROP_DIPOLE })
				fill(id, { L"Off", L"Numerical", L"Analytical", L"Compare both" });
			SendDlgItemMessage(IDC_PROP_HESS, CB_ADDSTRING, 0, reinterpret_cast<LPARAM>(L"Difference of gradients"));
			fill(IDC_PROP_AXIS, { axes[0], axes[1], axes[2], axes[3], axes[4] }, 2);
			fill(IDC_PROP_PROFILE, { L"Sticks", L"Gaussian", L"Lorentzian" });
			SetDlgItemText(IDC_PROP_RANGE, L"0.5, 6, 121");
			SetDlgItemText(IDC_PROP_LIMITS, L"3, 1, 10");
			SetDlgItemInt(IDC_PROP_LOWER, 3);
			SetDlgItemInt(IDC_PROP_UPPER, 1);
			SetDlgItemInt(IDC_PROP_QUANTA, 6);
			SetDlgItemText(IDC_PROP_TEMP, L"0");
			SetDlgItemText(IDC_PROP_WIDTH, L"5");
			SetDlgItemText(IDC_PROP_FLOOR, L"0");
			SetDlgItemText(IDC_PROP_STEP, L"0.005");
			CheckDlgButton(IDC_PROP_EXTRAP, BST_CHECKED);
			if (saved) {
				const auto& in = saved->inputs;
				ci = in.ci;
				socCI = in.socCI;
				for (const auto& [id, i] : in.selections) select(id, i);
				for (const auto& [id, v] : in.edits) SetDlgItemText(id, v);
				for (const auto& [id, on] : in.checks) CheckDlgButton(id, on);
				if (task() == Task::Relaxation) relaxationMix = checked(IDC_PROP_MIX);
				updateBasis();
				updateHint();
				const auto& d = saved->display;
				select(IDC_PROP_AXIS, int(d.unit));
				select(IDC_PROP_PROFILE, int(d.profile));
				fillObservables(d.observable);
				if (d.maxQuanta) SetDlgItemInt(IDC_PROP_QUANTA, *d.maxQuanta);
				if (d.levels) SetDlgItemInt(IDC_PROP_LOWER, *d.levels);
				if (d.upperLevels) SetDlgItemInt(IDC_PROP_UPPER, *d.upperLevels);
				CheckDlgButton(IDC_PROP_ROTATE, d.resolveRotation);
				if (d.rangeEV.lower || d.rangeEV.upper) {
					const auto cm = d.rangeEV.fromEV(Spectral::SpectrumUnit::InverseCentimeter);
					SetDlgItemText(IDC_PROP_WINDOW, Parse::format<double>({ cm.lower, cm.upper }, 0).c_str());
				}
				if (d.groupingCm) SetDlgItemText(IDC_PROP_MERGE, Parse::format<double>({ *d.groupingCm }, 0).c_str());
				SetDlgItemText(IDC_PROP_FLOOR, Parse::format<double>({ d.stickThreshold }, 0).c_str());
				SetDlgItemText(IDC_PROP_WIDTH, Parse::format<double>({ d.widthCm }, 0).c_str());
				SetDlgItemText(IDC_PROP_TEMP, Parse::format<double>({ d.temperatureK }, 0).c_str());
				SetDlgItemText(IDC_PROP_POPULATIONS, Parse::format(d.populations, 0).c_str());
				if (d.massesU.size())
					SetDlgItemText(IDC_PROP_MASSES, Parse::format<double>(
						{ d.massesU.data(), d.massesU.data() + d.massesU.size() }, 0).c_str());
				present();
			} else {
				seed();
				defaults(true);
				SetDlgItemText(IDC_PROP_STATUS, L"0 alpha and 0 beta use the neutral molecule. XYZ requires an atom count and a comment line.");
			}
			enable();
			return TRUE;
		}

		void defaults(bool changeTask)
		{
			const auto t = task();
			const bool soc = usesSOC(t);
			const bool emission = t == Task::Relaxation || t == Task::RadialEmission || phosphorescence(t);
			if (changeTask) {
				int method = methodIndex();
				if ((soc || emission) && method < 4)
					method = index(IDC_PROP_SCF) == 2 ? 6 : 4;
				if ((t == Task::Infrared || t == Task::RadialIR) && method == 4) method = 0;
				fillMethods(t, method);
				fillObservables(emission ? HartreeFock::Observation::Photons : HartreeFock::Observation::Absorption);
				if (soc) CheckDlgButton(IDC_PROP_SCALAR, BST_UNCHECKED);
				if (phosphorescence(t)) CheckDlgButton(IDC_PROP_EXTRAP, BST_UNCHECKED);
				if (usesQuanta(t)) CheckDlgButton(IDC_PROP_MIX, t == Task::VibronicPhosphorescence ||
					relaxationMix ? BST_CHECKED : BST_UNCHECKED);
			}
			updateHint();
			SetDlgItemInt(IDC_PROP_ROOT, phosphorescence(t) ? 8 :
				!soc && (emission || methods[methodIndex()] == Method::CIS) ? 1 : 0);
			derivativeDefaults();
			enable();
		}

		void updateHint()
		{
			const auto t = task();
			const auto method = methods[methodIndex()];
			SetDlgItemText(IDC_PROP_HINT, usesSOC(t) ? L"States" : L"Root");
			SetDlgItemText(IDC_PROP_HELP, phosphorescence(t) ? L"Blank SOC populations give equal T1 weights." :
				t == Task::SpinOrbit ? L"0 selects all states. CIS counts roots per spin." :
				method == Method::CIS ? L"CIS roots start at 1, including dark states." :
				L"For CI, root 0 selects the ground state.");
			SetDlgItemText(IDC_PROP_QUANTA_LABEL, checked(IDC_PROP_MIX) ? L"Total quanta" : L"Quanta per mode");
			SetDlgItemText(IDC_PROP_BAND_HELP, t == Task::RadialEmission ?
				L"J = 0, initial v = 0. Replot to change levels.\r\nBroaden the bands to compare their peaks." :
				L"Choose absorption, photon rate or power.\r\nBroaden the bands to compare their peaks.");
			CString help;
			if (t == Task::Relaxation)
				help = L"Initial v = 0. Replot to change the cutoff.\r\nCalculate again to change mode mixing.";
			else if (t == Task::VibronicPhosphorescence)
				help = L"Optimize S0 and T1. Apply SOC at T1.\r\nReplot to change masses or the total cutoff.";
			else if (t == Task::Phosphorescence)
				help = L"Optimize T1, then calculate SOC at its minimum.\r\nUse equal alpha and beta counts.";
			else if (t == Task::SpinOrbit)
				help = L"Choose absorption, photon rate or power.\r\nEmission needs populated upper levels.";
			else if (t == Task::Infrared)
				help = L"Replot with isotope masses in atom order.\r\nEnable rotation and set T for rotational bands.";
			else
				help = L"Enter an XYZ atom count and comment line.\r\nZero alpha and beta counts select a neutral system.";
			SetDlgItemText(IDC_PROP_MODEL_HELP, help);
		}

		void derivativeDefaults()
		{
			const bool hf = !methodIndex() && !checked(IDC_PROP_SCALAR);
			const bool cis = methods[methodIndex()] == Method::CIS && !checked(IDC_PROP_SCALAR);
			const bool ir = task() == Task::Infrared;
			select(IDC_PROP_GRAD, hf || cis ? 2 : 1);
			select(IDC_PROP_HESS, ir || task() == Task::Optimize || phosphorescence(task()) ? (hf ? 2 : cis ? 4 : 1) : 0);
			select(IDC_PROP_DIPOLE, ir ? (hf ? 2 : 1) : 0);
		}

		void enable()
		{
			const bool busy = worker.valid();
			for (int id = IDC_PROP_TASK; id <= IDC_PROP_SCF; ++id)
				if (id != IDC_PROP_PLOT && id != IDC_PROP_RESULT && id != IDC_PROP_STATUS)
					GetDlgItem(id)->EnableWindow(!busy);
			for (int id : { IDC_PROP_LOWER, IDC_PROP_UPPER, IDC_PROP_QUANTA })
				GetDlgItem(id)->EnableWindow(!busy);
			GetDlgItem(IDOK)->EnableWindow(!busy);
			CheckDlgButton(IDC_PROP_SHOW_MAIN, document.ShowingPropertyChart(saved) ? BST_CHECKED : BST_UNCHECKED);
			GetDlgItem(IDC_PROP_SHOW_MAIN)->EnableWindow(!busy && saved && !saved->output.ordinate.empty());
			GetDlgItem(IDC_PROP_BASIS)->EnableWindow(!busy);
			GetDlgItem(IDC_PROP_WINDOW)->EnableWindow(!busy);
			GetDlgItem(IDC_PROP_WIDTH)->EnableWindow(!busy && index(IDC_PROP_PROFILE) != 0);
			for (int id : { IDC_PROP_MERGE, IDC_PROP_FLOOR })
				GetDlgItem(id)->EnableWindow(!busy && !index(IDC_PROP_PROFILE));
			SetDlgItemText(IDCANCEL, busy ? L"Cancel" : L"Close");
			if (busy) return;
			const auto method = methods[methodIndex()];
			const auto t = task();
			const bool soc = usesSOC(t), radial = t == Task::RadialIR || t == Task::RadialEmission;
			const bool regular = t == Task::Derivatives || t == Task::Optimize || t == Task::Infrared;
			const bool ciMethod = method && IsCI(*method);
			GetDlgItem(IDC_PROP_SETUP)->EnableWindow(ciMethod);
			GetDlgItem(IDC_PROP_ROOT)->EnableWindow(ciMethod || method == Method::CIS);
			GetDlgItem(IDC_PROP_GRAD)->EnableWindow(regular || t == Task::Relaxation);
			for (int id : { IDC_PROP_HESS, IDC_PROP_DIPOLE }) GetDlgItem(id)->EnableWindow(regular);
			for (int id : { IDC_PROP_STEP, IDC_PROP_EXTRAP })
				GetDlgItem(id)->EnableWindow(regular || t == Task::Relaxation || phosphorescence(t));
			GetDlgItem(IDC_PROP_SCALAR)->EnableWindow(!soc);
			GetDlgItem(IDC_PROP_APPROX)->EnableWindow(!soc);
			const bool pair = t == Task::Relaxation || t == Task::RadialEmission;
			auto visible = [this](int id, bool show) { GetDlgItem(id)->ShowWindow(show ? SW_SHOW : SW_HIDE); };
			for (int id : { IDC_PROP_SOC_LABEL, IDC_PROP_ZEFF, IDC_PROP_SOURCE_LABEL, IDC_PROP_SOURCE }) {
				visible(id, !pair);
				GetDlgItem(id)->EnableWindow(soc);
			}
			visible(IDC_PROP_BAND_HELP, pair);
			for (int id : { IDC_PROP_GRID_LABEL, IDC_PROP_RANGE }) visible(id, radial);
			visible(IDC_PROP_MODEL_HELP, !radial);
			for (int id : { IDC_PROP_LIMITS_LABEL, IDC_PROP_LIMITS }) {
				visible(id, t == Task::RadialIR);
				GetDlgItem(id)->EnableWindow(t == Task::RadialIR);
			}
			for (int id : { IDC_PROP_LOWER_LABEL, IDC_PROP_LOWER, IDC_PROP_UPPER_LABEL, IDC_PROP_UPPER })
				visible(id, t == Task::RadialEmission);
			for (int id : { IDC_PROP_QUANTA_LABEL, IDC_PROP_QUANTA, IDC_PROP_MIX }) visible(id, usesQuanta(t));
			GetDlgItem(IDC_PROP_MIX)->EnableWindow(t == Task::Relaxation);
			// A total cutoff and a per-mode cutoff have different meanings.
			// Only replot the saved progression under its original label.
			const bool changedModel = saved && t == Task::Relaxation && saved->raw->job.task == t &&
				checked(IDC_PROP_MIX) != saved->raw->job.mixModes;
			GetDlgItem(IDC_PROP_REPLOT)->EnableWindow(saved && !changedModel);
			for (int id : { IDC_PROP_APPLY, IDC_PROP_EXPORT }) GetDlgItem(id)->EnableWindow(saved != nullptr);
		}

		Systems::Molecule molecule()
		{
			auto basisSet = document.GetBasis(index(IDC_PROP_BASIS));
			if (!basisSet) throw std::invalid_argument("Select an available basis in Computation options.");
			std::istringstream input(CStringA(value(IDC_PROP_XYZ)).GetString());
			auto m = HartreeFock::ReadXYZ(input, *basisSet, unit(),
				number<int>(IDC_PROP_SPIN_A, "Invalid alpha count."), number<int>(IDC_PROP_SPIN_B, "Invalid beta count."));
			if (options.diffuseLayers) {
				unsigned added = 0;
				for (auto& atom : m.atoms) added += Chemistry::Basis::AddDiffuseLayers(atom, options.diffuseLayers);
				if (!added) throw std::invalid_argument("No eligible diffuse shells. Change the basis options.");
				m.Init();
			}
			return m;
		}

		bool restricted(const Systems::Molecule& m)
		{
			return index(IDC_PROP_SCF) == 1 || (!index(IDC_PROP_SCF) && m.alphaElectrons == m.betaElectrons);
		}

		void setup()
		{
			const auto m = molecule();
			const bool soc = usesSOC(task());
			auto& selected = soc ? socCI : ci;
			CISettingsDialog dialog(*methods[methodIndex()], selected);
			dialog.spinOrbit = soc;
			dialog.previewOrbitals = static_cast<int>(m.CountNumberOfContractedGaussians());
			dialog.previewAlpha = m.alphaElectrons;
			dialog.previewBeta = m.betaElectrons;
			dialog.previewRestricted = restricted(m);
			if (dialog.DoModal() == IDOK) selected = dialog.settings;
		}

		HartreeFock::PropertyDisplay displaySettings(Task t, bool hessian, bool dipole)
		{
			HartreeFock::PropertyDisplay d;
			const bool harmonic = t == Task::Derivatives || t == Task::Optimize || t == Task::Infrared;
			if (t == Task::Energy || (harmonic && !hessian)) return d;
			if (usesSOC(t))
				d.populations = Parse::list<double>(value(IDC_PROP_POPULATIONS).GetString(), "Expected comma-separated populations.");
			if (t != Task::SpinOrbit) {
				const auto v = Parse::list<double>(value(IDC_PROP_MASSES).GetString(), "Expected comma-separated isotope masses.");
				if (!v.empty()) d.massesU = Eigen::Map<const Eigen::VectorXd>(v.data(), v.size());
			}
			// A replot can be requested while the left pane is set up for
			// another task. Never read cutoff fields that are hidden there.
			if (usesQuanta(t)) {
				if (t == task()) d.maxQuanta = number<int>(IDC_PROP_QUANTA, "Enter a nonnegative quantum cutoff.");
				else d.maxQuanta = saved->display.maxQuanta;
			}
			if (t == Task::RadialEmission) {
				if (t == task()) {
					d.levels = number<int>(IDC_PROP_LOWER, "Enter a positive lower level count.");
					d.upperLevels = number<int>(IDC_PROP_UPPER, "Enter a positive upper level count.");
					if (!*d.levels || !*d.upperLevels)
						throw std::invalid_argument("Supply at least one level on each surface.");
				} else {
					d.levels = saved->display.levels;
					d.upperLevels = saved->display.upperLevels;
				}
			}
			if (harmonic && !dipole) return d;
			d.unit = static_cast<Spectral::SpectrumUnit>(index(IDC_PROP_AXIS));
			d.profile = static_cast<Shape>(index(IDC_PROP_PROFILE));
			d.observable = static_cast<HartreeFock::Observation>(index(IDC_PROP_OBSERVABLE) +
				(phosphorescence(task()) ? 1 : 0));
			if (harmonic || t == Task::RadialIR) d.observable = HartreeFock::Observation::Absorption;
			if (phosphorescence(t) && d.observable == HartreeFock::Observation::Absorption)
				d.observable = HartreeFock::Observation::Photons;
			d.resolveRotation = harmonic && checked(IDC_PROP_ROTATE);
			const auto range = Parse::list<double>(value(IDC_PROP_WINDOW).GetString(), "Expected lower, upper in inverse cm.");
			if (!range.empty()) {
				if (range.size() != 2 || !(range[0] >= 0. && (range[1] == 0. || range[1] > range[0])))
					throw std::invalid_argument("Enter increasing plot limits separated by a comma. Zero is automatic.");
				d.rangeEV = Spectral::SpectrumRange{ range[0], range[1] }.toEV(Spectral::SpectrumUnit::InverseCentimeter);
			}
			if (d.profile == Shape::Stick) {
				if (!value(IDC_PROP_MERGE).Trim().IsEmpty())
					d.groupingCm = number<double>(IDC_PROP_MERGE, "Invalid stick grouping tolerance.");
				d.stickThreshold = number<double>(IDC_PROP_FLOOR, "Invalid stick threshold.");
			} else {
				d.widthCm = number<double>(IDC_PROP_WIDTH, "Invalid FWHM.");
				if (!d.widthCm) throw std::invalid_argument("Use a positive FWHM.");
			}
			if (d.resolveRotation || t == Task::RadialIR || (t == Task::SpinOrbit && d.populations.empty()))
				d.temperatureK = number<double>(IDC_PROP_TEMP, "Invalid temperature.");
			return d;
		}

		HartreeFock::PropertyJob settings(const HartreeFock::PropertyDisplay& display)
		{
			HartreeFock::PropertyJob j;
			j.task = task();
			j.massesU = display.massesU;
			j.enforceAtomicSymmetry = options.enforceAtomicSymmetry;
			auto& s = j.surface;
			s.molecule = molecule();
			s.restricted = restricted(s.molecule);
			s.useOrthonormalBasis = options.useOrthonormalBasis;
			s.useDIIS = options.useDIIS;
			s.useLotsOfMemory = options.useLotsOfMemory;
			s.maxIterations = options.iterations;
			s.maxDIISiterations = options.maxDIISiterations;
			s.normalIterAfterDIIS = options.normalIterAfterDIIS;
			s.initialGuess = options.initialGuess;
			s.mixing = options.alpha;
			s.addAsymmetry = options.addAsymmetry;
			s.asymmetry = options.asymmetry;
			s.scalarCorrection = checked(IDC_PROP_SCALAR);
			s.allowReferenceDipole = !usesSOC(j.task) && checked(IDC_PROP_APPROX);
			s.method = methods[methodIndex()];
			s.ci = usesSOC(j.task) ? socCI : ci;
			s.seedFromAnchor = phosphorescence(j.task);
			if (s.method && (IsCI(*s.method) || s.method == Method::CIS)) {
				const int root = number<int>(IDC_PROP_ROOT, "Enter a nonnegative state index or count.");
				if (usesSOC(j.task)) j.parents = root;
				else if (root) {
					s.root = root;
					if (IsCI(*s.method)) s.quantity = HartreeFock::CIScanQuantity::ExcitedTotal;
				} else if (s.method == Method::CIS) throw std::invalid_argument("CIS excitation numbers start at 1.");
			}
			auto& r = j.derivatives;
			if (j.task == Task::Derivatives || j.task == Task::Optimize || j.task == Task::Infrared ||
				j.task == Task::Relaxation || phosphorescence(j.task)) {
				r.step = number<double>(IDC_PROP_STEP, "Invalid step size.");
				r.extrapolate = checked(IDC_PROP_EXTRAP);
				r.gradient = derivatives[index(IDC_PROP_GRAD)];
				r.hessian = derivatives[index(IDC_PROP_HESS)];
				r.dipoleJacobian = derivatives[index(IDC_PROP_DIPOLE)];
				if (usesQuanta(j.task)) {
					j.maxQuanta = display.maxQuanta.value();
					j.mixModes = checked(IDC_PROP_MIX);
				}
			}
			if (usesSOC(j.task)) {
				const auto z = Parse::list<double>(value(IDC_PROP_ZEFF).GetString(), "Expected comma-separated effective charges.");
				if (!z.empty()) {
					j.soc.charge = HartreeFock::SpinOrbitCharge::Effective;
					j.soc.source = CStringA(value(IDC_PROP_SOURCE)).GetString();
					if (z.size() != s.molecule.atoms.size()) throw std::invalid_argument("Supply one effective Z per atom.");
					for (size_t i = 0; i < z.size(); ++i)
						if (j.soc.effectiveZ.emplace(s.molecule.atoms[i].Z, z[i]).first->second != z[i])
							throw std::invalid_argument("Use the same effective charge for each atom of an element.");
				}
			}
			if (j.task == Task::RadialIR || j.task == Task::RadialEmission) {
				const auto grid = Parse::list<double>(value(IDC_PROP_RANGE).GetString(), "Expected min R, max R, grid count.");
				if (grid.size() != 3 || !(grid[0] > 0. && grid[1] > grid[0] && grid[2] >= 5 && grid[2] <= 2050 &&
					grid[2] == std::floor(grid[2])))
					throw std::invalid_argument("Use a positive increasing grid with 5 to 2050 points.");
				j.radiiBohr = Eigen::VectorXd::LinSpaced(int(grid[2]), grid[0], grid[1]);
				if (j.task == Task::RadialIR) {
					const auto limits = Parse::list<int>(value(IDC_PROP_LIMITS).GetString(), "Expected levels, hot levels, maximum J.");
					if (limits.size() != 3) throw std::invalid_argument("Enter levels, hot levels and maximum J for radial IR.");
					j.levels = limits[0];
					j.populatedLevels = limits[1];
					j.maxJ = limits[2];
				} else {
					j.levels = display.levels.value();
					j.upperLevels = display.upperLevels.value();
				}
			}
			return j;
		}

		CString cost(const HartreeFock::PropertyJob& j)
		{
			CString msg;
			const auto d = 3 * j.surface.molecule.atoms.size();
			auto finite = [](Derivative v) { return v == Derivative::Numerical || v == Derivative::Compare; };
			const auto& r = j.derivatives;
			const size_t displaced = finite(r.hessian) ? 2*d*d : finite(r.gradient) || finite(r.dipoleJacobian) ||
				r.hessian == Derivative::GradientDifference ? 2*d : 0;
			if (j.radiiBohr.size()) msg.Format(L"Scanning %lld radii...", static_cast<long long>(j.radiiBohr.size()));
			else if (j.task == Task::Derivatives)
				msg.Format(L"Calculating derivatives at %zu geometries...", 1 + displaced*(r.extrapolate ? 2 : 1));
			else if (j.task == Task::Infrared || j.task == Task::Relaxation || j.task == Task::Optimize || phosphorescence(j.task))
				msg.Format(L"Optimizing, %zu geometries per full gradient...", 1 + (finite(r.gradient) ? 2*d*(r.extrapolate ? 2 : 1) : 0));
			else msg = L"Calculating at the input geometry...";
			if (usesQuanta(j.task)) {
				// For N > 2 the final structure may be linear. Use the smaller
				// 3N-6 count now and recheck with the actual modes in the library.
				const auto n = HartreeFock::VibronicStateCount((std::max)(1, int(d)-6), j.maxQuanta, j.mixModes);
				if (n != (std::numeric_limits<size_t>::max)())
					msg.AppendFormat(L"   At least %zu candidate states per band.", n);
				else msg += L"   Large progression before pruning.";
			}
			return msg;
		}

		void start(bool replot)
		{
			if (worker.valid() || (replot && !saved)) return;
			auto next = std::make_shared<PropertySession>();
			next->inputs = replot ? saved->inputs : inputs();
			next->display = displaySettings(replot ? saved->raw->job.task : task(),
				replot ? saved->raw->job.derivatives.hessian != Derivative::None : index(IDC_PROP_HESS) != 0,
				replot ? saved->raw->job.derivatives.dipoleJacobian != Derivative::None : index(IDC_PROP_DIPOLE) != 0);
			next->basis = replot ? saved->basis : basis;
			HartreeFock::PropertyJob job;
			if (replot) next->raw = saved->raw;
			else job = settings(next->display);
			estimate = replot ? CString(L"Replotting the saved result...") : cost(job);
			progress = std::make_shared<Progress>();
			if (!SetTimer(1, 150, nullptr)) throw std::runtime_error("Cannot monitor the calculation.");
			try {
				worker = std::async(std::launch::async, [next, job = std::move(job), p = progress] {
					if (!next->raw)
						next->raw = std::make_shared<HartreeFock::PropertyResult>(
							CalculateProperties(job, &p->stop, [p](const HartreeFock::OptimizationStep& step) {
								p->gradient = step.maxGradient;
								++p->steps;
							}));
					auto display = next->display;
					// Blank in the dialog always means the default isotopes. The
					// numerical API uses an empty vector to retain the original ones.
					if (!display.massesU.size() && next->raw->job.massesU.size())
						display.massesU = HartreeFock::IsotopeMasses(next->raw->geometry);
					next->output = PresentProperties(*next->raw, display, &p->stop);
					return next;
				});
			} catch (...) {
				KillTimer(1);
				throw;
			}
			SetDlgItemText(IDC_PROP_STATUS, estimate);
			enable();
		}

		void poll()
		{
			if (!worker.valid()) return;
			if (worker.wait_for(std::chrono::seconds(0)) != std::future_status::ready) {
				if (progress->steps && !progress->stop) {
					CString status;
					status.Format(L"%s   Accepted geometries %d, max gradient %.3g hartree/bohr",
						estimate.GetString(), progress->steps.load(), progress->gradient.load());
					SetDlgItemText(IDC_PROP_STATUS, status);
				}
				return;
			}
			KillTimer(1);
			try {
				auto next = worker.get();
				if (!progress->stop) {
					// Replots reuse the raw result. A new calculation always
					// starts as a preview, even if it is the same task.
					const bool linked = document.ShowingPropertyChart(saved) && next->raw == saved->raw;
					prepareChart(*next);
					saved = std::move(next);
					document.propertySession = saved;
					if (linked) document.ShowPropertyChart(saved);
					present();
				}
			} catch (const std::exception& e) {
				if (!progress->stop) {
					SetDlgItemText(IDC_PROP_STATUS, L"Calculation failed. Previous results preserved.");
					AfxMessageBox(CString(e.what()), MB_ICONWARNING);
				}
			}
			if (progress->stop) SetDlgItemText(IDC_PROP_STATUS, L"Cancelled. Previous results preserved.");
			enable();
		}

		static void prepareChart(PropertySession& result)
		{
			const auto& output = result.output;
			if (output.ordinate.empty()) return; // A report without any spectrum.
			const auto& display = result.display;
			const auto& plot = output.plot;
			auto& chart = result.chart;
			double peak = 0.;
			for (const auto& point : plot.points) peak = (std::max)(peak, point.second);
			const bool rangeValid = plot.range.upper < FLT_MAX && float(plot.range.lower) < float(plot.range.upper);
			result.plotted = peak >= FLT_MIN && peak < FLT_MAX/2. && rangeValid;
			chart.useSpline = false;
			chart.antialias = display.profile != Shape::Stick;
			chart.XAxisMin = rangeValid ? plot.range.lower : 0.;
			chart.XAxisMax = rangeValid ? plot.range.upper : 1.;
			chart.YAxisMin = 0.;
			chart.YAxisMax = result.plotted ? 1.1 * peak : 1.;
			chart.XAxisLabel = axes[int(display.unit)];
			chart.YAxisLabel = CString(output.ordinate.c_str());
			CString spectrum;
			switch (result.raw->job.task) {
			case Task::SpinOrbit: spectrum = L"Spin-orbit"; break;
			case Task::Relaxation: spectrum = result.raw->job.mixModes ? L"Duschinsky" : L"IMDHO"; break;
			case Task::RadialEmission: spectrum = L"Diatomic bands"; break;
			case Task::RadialIR: spectrum = L"Diatomic IR"; break;
			case Task::Phosphorescence: spectrum = L"Vertical phosphorescence"; break;
			case Task::VibronicPhosphorescence: spectrum = L"Vibronic phosphorescence"; break;
			default: spectrum = display.resolveRotation ? L"Rotational IR" : L"Harmonic IR"; break;
			}
			chart.title = spectrum + L"   |   " + result.basis + L"   |   " + chart.YAxisLabel;
			if (display.profile != Shape::Stick) {
				chart.YAxisLabel += L" / " + chart.XAxisLabel;
				chart.title.AppendFormat(L"   |   %s %.5g cm^-1",
					display.profile == Shape::Gaussian ? L"Gaussian" : L"Lorentzian", display.widthCm);
			}
			if (!result.plotted) chart.title += L"   |   No visible intensity";
			chart.SetNumBigTicksX(4);
			chart.SetNumBigTicksY(4);
			chart.SetNumTicksX(20);
			chart.SetNumTicksY(20);
			std::list<CString> x, y;
			for (int i = 0; i <= 4; ++i) {
				CString label;
				label.Format(L"%.6g", chart.XAxisMin + (chart.XAxisMax - chart.XAxisMin)*i/4);
				x.push_back(rangeValid ? label : CString());
				label.Format(L"%.2g", chart.YAxisMax*i/4);
				y.push_back(result.plotted ? label : CString());
			}
			chart.SetXLabels(x);
			chart.SetYLabels(y);
			const auto color = RGB(20, 84, 146);
			if (!result.plotted) return;
			constexpr int bins = 2048;
			auto bin = [&](double x) {
				const double f = (x - plot.range.lower)/(plot.range.upper - plot.range.lower);
				return std::clamp(int(bins*f), 0, bins - 1);
			};
			if (display.profile == Shape::Stick) {
				// Limit GDI objects to the visible resolution. The export retains every line.
				std::vector<std::pair<double,double>> visible;
				if (plot.points.size() > bins) {
					visible.resize(bins);
					for (const auto& point : plot.points) {
						auto& best = visible[bin(point.first)];
						if (best.second < point.second) best = point;
					}
					result.binnedSticks = true;
				}
				for (const auto& [pos, intensity] : (visible.empty() ? plot.points : visible)) if (intensity > 0.) {
					const double xs[] = { pos, pos }, ys[] = { 0., intensity };
					chart.AddDataSet(xs, ys, 2, 1.5f, color);
				}
			} else {
				if (plot.points.size() <= 4*bins) chart.AddDataSet(&plot.points, 1.5f, color);
				else {
					// Keep the first, last and both extrema in each bin in
					// x order. CSV and all peak calculations use the full grid.
					std::vector<std::pair<double,double>> visible;
					visible.reserve(4*bins);
					for (auto first = plot.points.begin(); first != plot.points.end();) {
						const auto column = bin(first->first);
						auto low = first, high = first, next = first+1;
						for (; next != plot.points.end() && bin(next->first) == column; ++next) {
							if (next->second < low->second) low = next;
							if (next->second > high->second) high = next;
						}
						if (low > high) std::swap(low, high);
						visible.push_back(*first);
						if (low != first) visible.push_back(*low);
						if (high != low) visible.push_back(*high);
						if (next-1 != high) visible.push_back(*(next-1));
						first = next;
					}
					chart.AddDataSet(&visible, 1.5f, color);
				}
			}
		}

		void present()
		{
			const auto& output = saved->output;
			if (task() == saved->raw->job.task && !output.ordinate.empty() &&
				saved->display.observable != HartreeFock::Observation::Default)
				fillObservables(saved->display.observable);
			CString status;
			status.Format(L"Saved result   |   %s   |   %zu lines", saved->basis.GetString(), output.lines.size());
			if (output.bands) {
				const auto& b = *output.bands;
				status.AppendFormat(L"   |   Retained probability   %.2f%% absorption, %.2f%% emission",
					100. * b.absorptionProbability, 100. * b.emissionProbability);
				if (b.maxima && b.maxima->shiftCm)
					status.AppendFormat(L"   |   Stokes shift %.5g cm^-1", *b.maxima->shiftCm);
			}
			constexpr size_t maxCharacters = 128000;
			auto preview = multiline(output.report.substr(0, maxCharacters));
			if (output.report.size() > maxCharacters)
				preview += L"\r\n[Preview shortened. Export the report for the full listing.]";
			SetDlgItemText(IDC_PROP_RESULT, preview);
			const bool plotted = saved->plotted;
			if (saved->binnedSticks) status += L"   |   Peak per display bin";
			if (!plotted && !output.ordinate.empty()) status += L"   |   No visible intensity";
			SetDlgItemText(IDC_PROP_STATUS, status);
			// Give numeric results the full pane when there is no chart.
			auto plotWindow = GetDlgItem(IDC_PROP_PLOT);
			CRect report = originalReport;
			if (!plotted) {
				CRect plotArea;
				plotWindow->GetWindowRect(plotArea);
				ScreenToClient(plotArea);
				report.top = plotArea.top;
			}
			plotWindow->ShowWindow(plotted ? SW_SHOW : SW_HIDE);
			GetDlgItem(IDC_PROP_RESULT)->MoveWindow(report);
			plotWindow->Invalidate();
		}

		void loadXYZ()
		{
			CFileDialog file(TRUE, L"xyz", nullptr, OFN_FILEMUSTEXIST | OFN_NOCHANGEDIR,
				L"XYZ geometry (*.xyz)|*.xyz|All files (*.*)|*.*||", this);
			if (file.DoModal() != IDOK) return;
			const std::filesystem::path path(file.GetPathName().GetString());
			if (std::filesystem::file_size(path) > 1024*1024) throw std::length_error("XYZ file exceeds 1 MiB.");
			std::ifstream in(path);
			std::ostringstream buffer;
			if (!in || !(buffer << in.rdbuf())) throw std::runtime_error("Cannot read XYZ geometry.");
			auto xyz = buffer.str();
			if (xyz.compare(0, 3, "\xef\xbb\xbf") == 0) xyz.erase(0, 3);
			SetDlgItemText(IDC_PROP_XYZ, multiline(xyz));
			for (int id : { IDC_PROP_MASSES, IDC_PROP_ZEFF, IDC_PROP_SOURCE, IDC_PROP_POPULATIONS })
				SetDlgItemText(id, L"");
			SetDlgItemInt(IDC_PROP_SPIN_A, 0);
			SetDlgItemInt(IDC_PROP_SPIN_B, 0);
			SetDlgItemText(IDC_PROP_STATUS, L"Loaded XYZ. Check units, isotope masses and electron populations before calculating.");
		}

		void exportResult()
		{
			CFileDialog file(FALSE, L"txt", nullptr, OFN_OVERWRITEPROMPT | OFN_NOCHANGEDIR,
				L"Full report (*.txt)|*.txt|Final XYZ (*.xyz)|*.xyz|Plot samples (*.csv)|*.csv||", this);
			file.GetOFN().lpstrTitle = L"Export spectroscopy results";
			if (file.DoModal() != IDOK) return;
			const auto type = file.GetOFN().nFilterIndex;
			if (type == 3 && saved->output.plot.points.empty()) throw std::invalid_argument("There is no spectrum to export.");
			std::ofstream out(std::filesystem::path(file.GetPathName().GetString()));
			out.imbue(std::locale::classic());
			if (type == 2) out << GeometryXYZ(saved->raw->geometry, unit());
			else if (type == 3) {
				const auto& plot = saved->output.plot;
				out << CStringA(axes[int(plot.unit)]).GetString() << ',' << saved->output.ordinate;
				if (saved->display.profile != Shape::Stick) out << " per " << CStringA(axes[int(plot.unit)]).GetString();
				out << '\n' << std::setprecision(16);
				for (const auto& [x, y] : plot.points) out << x << ',' << y << '\n';
			} else out << CStringA(saved->basis).GetString() << '\n' << saved->output.report;
			out.close();
			if (!out) throw std::runtime_error("Failed to save results.");
		}

		void OnOK() override
		{
			try { start(false); }
			catch (const std::exception& e) { AfxMessageBox(CString(e.what()), MB_ICONWARNING); }
		}

		void OnCancel() override
		{
			if (worker.valid()) {
				progress->stop = true;
				SetDlgItemText(IDC_PROP_STATUS, L"Cancelling...");
			} else CDialog::OnCancel();
		}

		BOOL OnCommand(WPARAM w, LPARAM l) override
		{
			const int id = LOWORD(w);
			if (HIWORD(w) == CBN_SELCHANGE && id == IDC_PROP_BASIS) updateBasis();
			if (HIWORD(w) == CBN_SELCHANGE && id == IDC_PROP_PROFILE) enable();
			if (HIWORD(w) == CBN_SELCHANGE && (id == IDC_PROP_TASK || id == IDC_PROP_METHOD))
				defaults(id == IDC_PROP_TASK);
			if (HIWORD(w) == BN_CLICKED && !worker.valid()) {
				try {
					switch (id) {
					case IDC_PROP_SCALAR: derivativeDefaults(); return TRUE;
					case IDC_PROP_MIX: relaxationMix = checked(IDC_PROP_MIX); updateHint(); enable(); return TRUE;
					case IDC_PROP_SETUP: setup(); return TRUE;
					case IDC_PROP_OPEN: loadXYZ(); return TRUE;
					case IDC_PROP_SHOW_MAIN:
						if (saved && !saved->output.ordinate.empty())
							document.ShowPropertyChart(checked(id) ? saved : nullptr);
						return TRUE;
					case IDC_PROP_REPLOT: start(true); return TRUE;
					case IDC_PROP_EXPORT: exportResult(); return TRUE;
					case IDC_PROP_APPLY: {
						const auto& m = saved->raw->geometry;
						SetDlgItemText(IDC_PROP_XYZ, multiline(GeometryXYZ(m, unit())));
						SetDlgItemInt(IDC_PROP_SPIN_A, m.alphaElectrons);
						SetDlgItemInt(IDC_PROP_SPIN_B, m.betaElectrons);
						return TRUE;
					}
					}
				} catch (const std::exception& e) {
					AfxMessageBox(CString(e.what()), MB_ICONWARNING);
					return TRUE;
				}
			}
			return CDialog::OnCommand(w, l);
		}

		LRESULT WindowProc(UINT message, WPARAM w, LPARAM l) override
		{
			if (message == WM_TIMER && w == 1) {
				poll();
				return 0;
			}
			if (message == WM_DRAWITEM && w == IDC_PROP_PLOT) {
				const auto item = reinterpret_cast<DRAWITEMSTRUCT*>(l);
				auto dc = CDC::FromHandle(item->hDC);
				CRect rect(item->rcItem);
				if (saved && saved->plotted) saved->chart.Draw(dc, rect);
				else {
					dc->FillSolidRect(rect, RGB(255,255,255));
					dc->DrawText(L"Calculate a spectrum to see the plot", rect, DT_CENTER | DT_VCENTER | DT_SINGLELINE);
				}
				return TRUE;
			}
			return CDialog::WindowProc(message, w, l);
		}
	};
}

void ShowPropertyDialog(CHartreeFockDoc& document, const Options& options, const std::shared_ptr<PropertySession>& result)
{
	PropertyDialog dialog(document, options, result);
	if (dialog.DoModal() == -1) AfxMessageBox(L"Unable to open the structure dialog.", MB_ICONERROR);
}
