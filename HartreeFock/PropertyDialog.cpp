#include "stdafx.h"
#include "HartreeFock.h"
#include "HartreeFockDoc.h"
#include "PropertyDialog.h"
#include "PropertyJob.h"
#include "WaterRotation.h"
#include "InfraredOptionsDialog.h"
#include "CalculationProgress.h"
#include "ChemUtils.h"
#include "VibrationalSolverPolicy.h"
#include "CISettingsDialog.h"
#include <algorithm>
#include <charconv>
#include <chrono>
#include <cwchar>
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
	int diffuseLayers = 0;
	bool presetBasis = false;
};

// Gas measurements override the ordinary plotting controls. Keep the text
// separately so a gas-cell run never parses or replaces hidden preferences.
struct PlotControls
{
	int axis, profile, irUnits;
	CString grouping, floor, width, temperature;
};

struct PropertySession
{
	PropertyInputs inputs;
	PlotControls plotControls{};
	std::shared_ptr<const HartreeFock::PropertyResult> raw;
	HartreeFock::PropertyDisplay display;
	HartreeFock::PropertyOutput output;
	CString basis;
	// Built once on the UI thread after a successful calculation or replot.
	// The document may retain this session independently of the next preview.
	Chart chart;
	bool plotted = false, binnedSticks = false;
	bool needsReplot = false;
};

Chart& PropertyChart(PropertySession& result)
{
	return result.chart;
}

namespace {
	using Task = HartreeFock::PropertyTask;
	using ForceFieldOptions = HartreeFock::ForceFieldOptions;
	using AnharmonicOptions = HartreeFock::AnharmonicOptions;
	using AnharmonicMethod = HartreeFock::AnharmonicMethod;
	using Spectral::CISAlgorithm;
	using Method = HartreeFock::PostHFMethod;
	using Derivative = HartreeFock::DerivativeMethod;
	using Dipole = HartreeFock::DipoleMethod;
	using RotorModel = HartreeFock::RotorModel;
	using RotorBand = HartreeFock::RotorBand;
	using RotorState = HartreeFock::RotorState;
	using RadialModel = HartreeFock::RadialModel;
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
	bool harmonicTask(Task t) { return t == Task::Derivatives || t == Task::Optimize || t == Task::Infrared; }
	bool vibrationalTask(Task t) { return harmonicTask(t) || t == Task::AnharmonicIR; }
	bool infraredTask(Task t) { return t == Task::Infrared || t == Task::RadialIR || t == Task::AnharmonicIR; }

	bool chooseDipole(Task t, std::optional<Method> method)
	{
		return (t == Task::Energy || vibrationalTask(t) || t == Task::RadialIR) &&
			(method == Method::MP2 || method == Method::CCSD || method == Method::CCSD_T);
	}

	// Choosing a parent and computing a correlated dipole are mutually exclusive.
	enum class DipoleChoice { Off, Parent, Field, Relaxed };

	DipoleChoice savedDipole(const HartreeFock::SurfaceSpec& s)
	{
		if (s.dipoleMethod == Dipole::FiniteField) return DipoleChoice::Field;
		if (s.dipoleMethod == Dipole::RelaxedMP2) return DipoleChoice::Relaxed;
		return s.allowReferenceDipole ? DipoleChoice::Parent : DipoleChoice::Off;
	}

	CString multiline(const std::string& text)
	{
		CString lines(text.c_str());
		lines.Replace(L"\r\n", L"\n");
		lines.Replace(L"\n", L"\r\n");
		return lines;
	}

	struct Progress : CalculationUI::Progress
	{
		using CalculationUI::Progress::Progress;
		std::atomic_int steps{ 0 };
		std::atomic<double> gradient{ 0. };
	};

	class RotorDialog final : public CDialog
	{
	public:
		explicit RotorDialog(const RotorModel& current) : CDialog(IDD_ROTOR_MODEL), model(current) {}
		RotorModel model;

	private:
		std::wstring value(int id)
		{
			CString text;
			GetDlgItemText(id, text);
			return text.Trim().GetString();
		}

		static std::wstring constants(const RotorState& state)
		{
			if (!state.constantsCm) return {};
			const auto& abc = *state.constantsCm;
			if (!abc[0]) return Parse::format<double>({ abc[1] }, 0);
			return Parse::format<double>({ abc[0], abc[1], abc[2] }, 0);
		}

		void show(const RotorModel& r)
		{
			auto showScalar = [this](int id, double x) {
				SetDlgItemText(id, x ? Parse::format<double>({ x }, 0).c_str() : L"");
			};
			SetDlgItemText(IDC_ROTOR_LOWER, constants(r.lower).c_str());
			SetDlgItemText(IDC_ROTOR_UPPER, constants(r.band.upper).c_str());
			showScalar(IDC_ROTOR_LOWER_D, r.lower.distortionCm);
			showScalar(IDC_ROTOR_UPPER_D, r.band.upper.distortionCm);
			showScalar(IDC_ROTOR_Q, r.band.doublingCm);
			showScalar(IDC_ROTOR_ZETA, r.band.zeta);
			if (r.maxLowerJ) SetDlgItemInt(IDC_ROTOR_MAX_J, *r.maxLowerJ);
			else SetDlgItemText(IDC_ROTOR_MAX_J, L"");
			std::wostringstream rows;
			rows.imbue(std::locale::classic());
			rows << std::setprecision(std::numeric_limits<double>::max_digits10);
			for (const auto& [mode, band] : r.bands)
				rows << mode + 1 << L" | " << constants(band.upper) << L" | " << band.upper.distortionCm
					<< L" | " << band.doublingCm << L" | " << band.zeta << L"\r\n";
			SetDlgItemText(IDC_ROTOR_MODES, rows.str().c_str());
		}

		static double scalar(const std::wstring& text, const char* message)
		{
			if (text.find_first_not_of(L" \t\r\n") == std::wstring::npos) return 0.;
			double x;
			if (!Parse::number(text, x) || !std::isfinite(x)) throw std::invalid_argument(message);
			return x;
		}

		static RotorState state(const std::wstring& text, const std::wstring& d)
		{
			RotorState result;
			const char* message = "Enter one positive B or three positive constants A, B, C in cm^-1.";
			const auto values = Parse::list<double>(text, message);
			for (double v : values)
				if (!(v > 0. && std::isfinite(v))) throw std::invalid_argument(message);
			if (values.size() == 1) result.constantsCm = Eigen::Vector3d(0., values[0], values[0]);
			else if (values.size() == 3) {
				if (values[0] < values[1] || values[1] < values[2])
					throw std::invalid_argument("Provide top constants in the order A >= B >= C.");
				result.constantsCm = Eigen::Vector3d(values[0], values[1], values[2]);
			}
			else if (!values.empty()) throw std::invalid_argument(message);
			result.distortionCm = scalar(d, "Enter a finite distortion constant D.");
			if (result.distortionCm < 0.) throw std::invalid_argument("D must be nonnegative.");
			return result;
		}

		static RotorBand band(const std::wstring& abc, const std::wstring& d,
			const std::wstring& q, const std::wstring& zeta)
		{
			return { state(abc, d), scalar(q, "Enter a finite doubling constant q."),
				scalar(zeta, "Enter a finite Coriolis zeta.") };
		}

		RotorModel read()
		{
			RotorModel r;
			r.lower = state(value(IDC_ROTOR_LOWER), value(IDC_ROTOR_LOWER_D));
			r.band = band(value(IDC_ROTOR_UPPER), value(IDC_ROTOR_UPPER_D), value(IDC_ROTOR_Q), value(IDC_ROTOR_ZETA));
			const auto limit = value(IDC_ROTOR_MAX_J);
			if (!limit.empty()) {
				int j;
				if (!Parse::number(limit, j) || j < 0 || j > 100000)
					throw std::invalid_argument("Use a maximum lower J from 0 to 100000 for a linear rotor or 0 to 96 for a top.");
				r.maxLowerJ = j;
			}
			std::wistringstream rows(value(IDC_ROTOR_MODES));
			std::wstring row;
			for (int line = 1; std::getline(rows, row); ++line) {
				if (row.find_first_not_of(L" \t\r") == std::wstring::npos) continue;
				try {
					// Preserve empty fields. Each row replaces the complete upper band.
					std::wstring fields[5];
					size_t start = 0;
					for (int i = 0; i < 5; ++i) {
						const auto end = row.find(L'|', start);
						if ((i == 4) != (end == std::wstring::npos))
							throw std::invalid_argument("Enter mode | constants | D | q | zeta.");
						fields[i] = row.substr(start, end - start);
						start = end + 1;
					}
					int mode;
					if (!Parse::number(fields[0], mode) || mode <= 0 || r.bands.count(mode - 1))
						throw std::invalid_argument("Mode numbers start at 1 and must be distinct.");
					r.bands.emplace(mode - 1, band(fields[1], fields[2], fields[3], fields[4]));
				} catch (const std::invalid_argument& e) {
					throw std::invalid_argument("Override row " + std::to_string(line) + ". " + e.what());
				}
			}
			return r;
		}

		BOOL OnInitDialog() override
		{
			CDialog::OnInitDialog();
			SendDlgItemMessage(IDC_ROTOR_MODES, EM_SETLIMITTEXT, 1024 * 1024);
			show(model);
			return TRUE;
		}

		BOOL OnCommand(WPARAM w, LPARAM l) override
		{
			if (LOWORD(w) == IDC_ROTOR_RESET && HIWORD(w) == BN_CLICKED) {
				show({});
				return TRUE;
			}
			return CDialog::OnCommand(w, l);
		}

		void OnOK() override
		{
			try {
				model = read();
				CDialog::OnOK();
			} catch (const std::exception& e) {
				AfxMessageBox(CString(e.what()), MB_ICONWARNING);
			}
		}
	};

	const wchar_t* solverName(CISAlgorithm solver)
	{
		return solver == CISAlgorithm::Davidson ? L"Davidson-Liu" : L"Dense";
	}

	CString radialSolvers(CISAlgorithm lower, CISAlgorithm upper)
	{
		if (lower == upper) return solverName(lower);
		CString summary;
		summary.Format(L"lower %s, upper %s", solverName(lower), solverName(upper));
		return summary;
	}

	CString vciPreview(int modes, int quanta, int levels, CISAlgorithm solver)
	{
		CString text;
		// With automatic mode selection the dimension isn't known until
		// the rigid translations and rotations have been projected out.
		if (!modes) {
			if (!levels) return L"All levels use Dense.";
			if (solver == CISAlgorithm::Automatic)
				text.Format(L"Automatic uses Davidson-Liu from %d basis states.",
					HartreeFock::automaticVCIThreshold(levels));
			else
				text.Format(L"Partial spectra use %s. All levels use Dense.", solverName(solver));
			return text;
		}
		// Very large, syntactically valid edits can exceed the occupation
		// counter's own limit before it returns the product-space dimension.
		constexpr auto oversized = L"Over 20,000 basis states. Reduce the basis quanta or mode count.";
		std::size_t size;
		try { size = HartreeFock::VibronicStateCount(modes, quanta, true); }
		catch (const std::length_error&) { return oversized; }
		if (size > HartreeFock::maxVCIBasisStates) return oversized;
		if (size > HartreeFock::maxAnharmonicStates && (!levels || solver == CISAlgorithm::Dense))
			text.Format(L"%zu basis states. Choose Automatic or Davidson-Liu and limit the levels.", size);
		else {
			text.Format(L"%zu basis states. %s for %s.", size,
				solverName(HartreeFock::selectVCIAlgorithm(int(size), levels, solver)),
				!levels || size_t(levels) >= size ? L"all levels" : L"selected levels");
			if (solver == CISAlgorithm::Automatic && levels > 0 && size_t(levels) < size)
				text.AppendFormat(L" Automatic switches at %d states.", HartreeFock::automaticVCIThreshold(levels));
		}
		return text;
	}

	class AnharmonicDialog final : public CDialog
	{
	public:
		AnharmonicDialog(const ForceFieldOptions& current, const AnharmonicOptions& spectrum,
			bool requireNumerical, int gridModes)
			: CDialog(IDD_ANHARMONIC_MODEL), field(current), options(spectrum),
			  numericalRequired(requireNumerical), fixedModes(gridModes) {}
		ForceFieldOptions field;
		AnharmonicOptions options;
		HartreeFock::CoupledRotorSettings coupling;

	private:
		const bool numericalRequired;
		const int fixedModes;

		void showNumber(int id, double x)
		{
			// A short decimal that round-trips exactly for the replot check.
			char text[48]{};
			const auto end = std::to_chars(text, text + sizeof(text), x).ptr;
			SetDlgItemText(id, CString(text, int(end - text)));
		}

		std::wstring value(int id)
		{
			CString text;
			GetDlgItemText(id, text);
			return text.GetString();
		}

		std::vector<int> modes()
		{
			auto result = Parse::list<int>(value(IDC_ANH_MODES), "Separate harmonic mode numbers with commas.");
			for (int& mode : result) {
				if (mode < 1) throw std::invalid_argument("Mode numbers start at 1.");
				--mode;
			}
			return result;
		}

		void readInputs(ForceFieldOptions& input, AnharmonicOptions& spectrum)
		{
			input.modes = modes();
			if (!Parse::number(value(IDC_ANH_STEP), input.step))
				throw std::invalid_argument("Enter a dimensionless normal-coordinate step.");
			input.extrapolate = IsDlgButtonChecked(IDC_ANH_EXTRAP) == BST_CHECKED;
			if (!numericalRequired) input.numerical = IsDlgButtonChecked(IDC_ANH_NUMERICAL) == BST_CHECKED;
			ValidateForceFieldOptions(input);
			if (!Parse::number(value(IDC_ANH_BASIS), spectrum.basisQuanta) ||
				!Parse::number(value(IDC_ANH_FINAL), spectrum.maxQuanta) ||
				!Parse::number(value(IDC_ANH_POPULATED), spectrum.populatedQuanta) ||
				spectrum.populatedQuanta < 0 || spectrum.populatedQuanta >= spectrum.maxQuanta ||
				spectrum.maxQuanta > spectrum.basisQuanta || spectrum.basisQuanta > 16)
				throw std::invalid_argument("Enter total quanta with 0 <= populated < final <= basis <= 16.");
			if (spectrum.method == AnharmonicMethod::VPT2) {
				double window;
				if (!Parse::number(value(IDC_ANH_RESONANCE), window) || !(window >= 0. && window <= 1000.))
					throw std::invalid_argument("Enter a VPT2 resonance threshold from 0 to 1000 cm^-1.");
				spectrum.resonanceCm = window;
				spectrum.algorithm = CISAlgorithm::Automatic;
				spectrum.maxStates = 0;
			} else {
				spectrum.algorithm = static_cast<CISAlgorithm>(SendDlgItemMessage(IDC_ANH_ALGORITHM, CB_GETCURSEL));
				if (!Parse::number(value(IDC_ANH_MAX_STATES), spectrum.maxStates) ||
					(spectrum.maxStates && (spectrum.maxStates < 2 || spectrum.maxStates > HartreeFock::maxAnharmonicStates)))
					throw std::invalid_argument("Enter 2 to 600 VCI levels including ground, or 0 for all levels.");
			}
		}

		CString preview()
		{
			try {
				ForceFieldOptions input;
				auto spectrum = options;
				readInputs(input, spectrum);
				return vciPreview(fixedModes ? fixedModes : int(input.modes.size()), spectrum.basisQuanta, spectrum.maxStates, spectrum.algorithm);
			} catch (const std::exception& e) {
				return CString(e.what());
			}
		}

		void selectSolver()
		{
			const auto selection = SendDlgItemMessage(IDC_ANH_SOLVER, CB_GETCURSEL);
			// Restoring the mode list sends EN_CHANGE before the model is selected.
			if (selection == CB_ERR) return;
			const bool vci = selection == 1;
			options.method = vci ? AnharmonicMethod::VCI : AnharmonicMethod::VPT2;
			GetDlgItem(IDC_ANH_RESONANCE)->EnableWindow(!vci);
			GetDlgItem(IDC_ANH_ALGORITHM)->EnableWindow(vci);
			GetDlgItem(IDC_ANH_MAX_STATES)->EnableWindow(vci);
			GetDlgItem(IDC_ANH_COUPLED)->EnableWindow(vci);
			for (int id : { IDC_ANH_CORIOLIS, IDC_ANH_COUPLED_STATES, IDC_ANH_COUPLED_J })
				GetDlgItem(id)->EnableWindow(vci && IsDlgButtonChecked(IDC_ANH_COUPLED) == BST_CHECKED);
			CString hint = vci ?
				L"0 selects all levels. Enter 2 to 600 for the lowest levels.\r\n"
				L"Above 600 basis states, limit the levels and use Automatic or Davidson-Liu.\r\n"
				L"VCI supports up to 20,000 basis states.\r\n" :
				L"VPT2 uses the full basis and supports up to 600 states. For a larger basis, "
				L"choose VCI and set a level limit.";
			if (vci) hint += preview();
			SetDlgItemText(IDC_ANH_SOLVER_HINT, hint);
		}

		BOOL OnInitDialog() override
		{
			CDialog::OnInitDialog();
			SetDlgItemText(IDC_ANH_MODES, Parse::format(field.modes, 1).c_str());
			showNumber(IDC_ANH_STEP, field.step);
			CheckDlgButton(IDC_ANH_EXTRAP, field.extrapolate);
			CheckDlgButton(IDC_ANH_NUMERICAL, numericalRequired || field.numerical);
			GetDlgItem(IDC_ANH_NUMERICAL)->EnableWindow(!numericalRequired);
			if (fixedModes) {
				SetWindowText(fixedModes == 3 ? L"Anharmonic spectrum   |   Fixed H2O grid, all three modes" :
					L"Anharmonic spectrum   |   Fixed CO2 grid, all four modes");
				SetDlgItemText(IDC_ANH_FIELD_HINT, L"The symmetric grid uses fixed steps. The general step settings below do not apply.");
				for (int id : { IDC_ANH_MODES, IDC_ANH_STEP, IDC_ANH_EXTRAP })
					GetDlgItem(id)->EnableWindow(FALSE);
			}
			for (const auto* label : { L"VPT2", L"VCI" })
				SendDlgItemMessage(IDC_ANH_SOLVER, CB_ADDSTRING, 0, reinterpret_cast<LPARAM>(label));
			SendDlgItemMessage(IDC_ANH_SOLVER, CB_SETCURSEL, options.method == AnharmonicMethod::VCI);
			for (const auto* label : { L"Automatic", L"Dense", L"Davidson-Liu" })
				SendDlgItemMessage(IDC_ANH_ALGORITHM, CB_ADDSTRING, 0, reinterpret_cast<LPARAM>(label));
			SendDlgItemMessage(IDC_ANH_ALGORITHM, CB_SETCURSEL, static_cast<int>(options.algorithm));
			CheckDlgButton(IDC_ANH_COUPLED, coupling.enabled);
			CheckDlgButton(IDC_ANH_CORIOLIS, coupling.coriolis);
			SetDlgItemInt(IDC_ANH_COUPLED_STATES, coupling.states);
			if (coupling.maxLowerJ) SetDlgItemInt(IDC_ANH_COUPLED_J, *coupling.maxLowerJ);
			SetDlgItemInt(IDC_ANH_MAX_STATES, options.maxStates);
			showNumber(IDC_ANH_RESONANCE, options.resonanceCm);
			SetDlgItemInt(IDC_ANH_BASIS, options.basisQuanta);
			SetDlgItemInt(IDC_ANH_FINAL, options.maxQuanta);
			SetDlgItemInt(IDC_ANH_POPULATED, options.populatedQuanta);
			selectSolver();
			return TRUE;
		}

		BOOL OnCommand(WPARAM w, LPARAM l) override
		{
			const int id = LOWORD(w);
			if ((id == IDC_ANH_COUPLED && HIWORD(w) == BN_CLICKED) ||
				(HIWORD(w) == CBN_SELCHANGE && (id == IDC_ANH_SOLVER || id == IDC_ANH_ALGORITHM)) ||
				(HIWORD(w) == EN_CHANGE && (id == IDC_ANH_MODES || id == IDC_ANH_STEP || id == IDC_ANH_BASIS ||
					id == IDC_ANH_FINAL || id == IDC_ANH_POPULATED || id == IDC_ANH_MAX_STATES)))
				selectSolver();
			return CDialog::OnCommand(w, l);
		}

		void OnOK() override
		{
			try {
				readInputs(field, options);
				coupling.enabled = options.method == AnharmonicMethod::VCI && IsDlgButtonChecked(IDC_ANH_COUPLED) == BST_CHECKED;
				if (coupling.enabled) {
					coupling.coriolis = IsDlgButtonChecked(IDC_ANH_CORIOLIS) == BST_CHECKED;
					if (!Parse::number(value(IDC_ANH_COUPLED_STATES), coupling.states) ||
						(coupling.states && (coupling.states < 2 || coupling.states > HartreeFock::maxAnharmonicStates)))
						throw std::invalid_argument("Enter 2 to 600 coupled levels including ground, or 0 for automatic.");
					coupling.maxLowerJ.reset();
					if (!value(IDC_ANH_COUPLED_J).empty()) {
						int limit;
						if (!Parse::number(value(IDC_ANH_COUPLED_J), limit) || limit < 0 || limit > 10000)
							throw std::invalid_argument("Choose a maximum lower J up to 96 for a top or 10000 for a linear molecule.");
						coupling.maxLowerJ = limit;
					}
				}
				CDialog::OnOK();
			} catch (const std::exception& e) {
				AfxMessageBox(CString(e.what()), MB_ICONWARNING);
			}
		}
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
		HartreeFock::InfraredOptions irOptions;
		bool presetBasis = false;
		RotorModel rotor;
		ForceFieldOptions forceField;
		AnharmonicOptions anharmonic;
		HartreeFock::CoupledRotorSettings coupling;
		CRect originalReport;
		bool relaxationMix = false;
		CString basis;
		std::shared_ptr<Progress> progress;
		std::future<std::shared_ptr<PropertySession>> worker;

		void select(int id, int index) { SendDlgItemMessage(id, CB_SETCURSEL, index); }
		int index(int id) { return static_cast<int>(SendDlgItemMessage(id, CB_GETCURSEL)); }
		bool checked(int id) { return IsDlgButtonChecked(id) == BST_CHECKED; }
		CString value(int id) { CString v; GetDlgItemText(id, v); return v; }
		Unit unit() { return index(IDC_PROP_UNIT) ? Unit::Bohr : Unit::Angstrom; }
		Task task() { return static_cast<Task>(index(IDC_PROP_TASK)); }

		// Restricted method lists use the original method index as item data.
		int methodIndex() {
			return static_cast<int>(SendDlgItemMessage(IDC_PROP_METHOD, CB_GETITEMDATA, index(IDC_PROP_METHOD)));
		}

		void fillMethods(Task t, int preferred)
		{
			SendDlgItemMessage(IDC_PROP_METHOD, CB_RESETCONTENT);
			const wchar_t* names[] = { L"HF", L"MP2", L"CCSD", L"CCSD(T)", L"CIS", L"FCI", L"CASCI", L"CASSCF" };
			if (phosphorescence(t) && methods[preferred] != Method::FCI) preferred = 6;
			// CIS only provides electronic transition dipoles.
			if (infraredTask(t) && methods[preferred] == Method::CIS) preferred = 0;
			static_assert(_countof(names) == _countof(methods));
			for (int i = 0; i < static_cast<int>(_countof(names)); ++i) {
				if (infraredTask(t) && methods[i] == Method::CIS) continue;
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

		DipoleChoice dipoleChoice() {
			return static_cast<DipoleChoice>(index(IDC_PROP_DIPOLE_MODEL));
		}

		void fillDipoles(DipoleChoice selected)
		{
			const auto method = methods[methodIndex()];
			const bool available = chooseDipole(task(), method);
			SendDlgItemMessage(IDC_PROP_DIPOLE_MODEL, CB_RESETCONTENT);
			fill(IDC_PROP_DIPOLE_MODEL, { L"No permanent dipole", L"Parent HF dipole (approx.)" });
			if (available && !checked(IDC_PROP_SCALAR)) {
				SendDlgItemMessage(IDC_PROP_DIPOLE_MODEL, CB_ADDSTRING, 0, reinterpret_cast<LPARAM>(L"Finite-field dipole"));
				if (method == Method::MP2)
					SendDlgItemMessage(IDC_PROP_DIPOLE_MODEL, CB_ADDSTRING, 0, reinterpret_cast<LPARAM>(L"Relaxed MP2 dipole"));
			}
			// Never silently substitute the parent or an expensive alternative.
			if (available && int(selected) > 0 &&
				int(selected) < SendDlgItemMessage(IDC_PROP_DIPOLE_MODEL, CB_GETCOUNT))
				select(IDC_PROP_DIPOLE_MODEL, int(selected));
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

		bool spherical(const Chemistry::Basis& selected)
		{
			return Options::Spherical(static_cast<Options::AngularBasis>(index(IDC_PROP_ANGULAR_BASIS)), selected.spherical);
		}

		std::filesystem::path presetDirectory() const
		{
			wchar_t file[32768];
			const DWORD length = GetModuleFileNameW(nullptr, file, _countof(file));
			if (!length || length >= _countof(file)) return {};
			return std::filesystem::path(file).parent_path() /
				(irOptions.waterGrid ? L"examples/h2o" : L"examples/co2/spherical");
		}

		int gridModes() const { return irOptions.waterGrid ? 3 : irOptions.co2Grid ? 4 : 0; }
		bool savedFields() const { return gridModes() && !irOptions.fieldPath.empty(); }

		void clearGrid()
		{
			irOptions.waterGrid = irOptions.co2Grid = presetBasis = false;
			irOptions.waterCoupling = irOptions.waterStateWidths = irOptions.waterLineMixing = false;
			irOptions.fieldPath.clear();
			irOptions.correctionPath.clear();
			irOptions.correctionBasis = -1;
		}

		int diffuseLayers() const
		{
			// Presets specify their own basis and imported fields are already fixed.
			return savedFields() || (presetBasis && gridModes()) ? 0 : options.diffuseLayers;
		}

		void updateBasis()
		{
			basis = BasisSets::catalog[index(IDC_PROP_BASIS)].name;
			if (const auto* selected = document.GetBasis(index(IDC_PROP_BASIS)))
				basis += spherical(*selected) ? L" (spherical)" : L" (Cartesian)";
			if (diffuseLayers()) basis.AppendFormat(L" + %d diffuse layer(s)", diffuseLayers());
			if (savedFields()) {
				const auto directory = presetDirectory();
				const auto collisionBasis = basis;
				// Imported grids carry their own electronic basis. Never label them
				// with the unrelated selector that supplies the molecule template.
				basis = !directory.empty() && std::filesystem::u8path(irOptions.fieldPath) == directory / L"mp2.field"
					? L"Saved MP2 / aug-cc-pVTZ (spherical)" : L"Saved MP2 field";
				if (!irOptions.correctionPath.empty())
					basis += !directory.empty() && std::filesystem::u8path(irOptions.correctionPath) == directory / L"delta.field"
						? L" + CCSD(T) / aug-cc-pVDZ" : L" + correction field";
				if (irOptions.enabled && irOptions.molecularWidths) basis += L"   |   Collisions " + collisionBasis;
			}
			SetWindowText(L"Structure and spectroscopy   |   " + basis);
		}

		// The initial XYZ and active space belong to the successful calculation.
		// Replotting or cancelling an unrelated job must not replace them.
		PropertyInputs inputs()
		{
			PropertyInputs result;
			for (int id : { IDC_PROP_XYZ, IDC_PROP_SPIN_A, IDC_PROP_SPIN_B, IDC_PROP_ROOT,
					IDC_PROP_STEP, IDC_PROP_FIELD_STEP, IDC_PROP_RANGE, IDC_PROP_LIMITS, IDC_PROP_ZEFF, IDC_PROP_SOURCE })
				result.edits.emplace_back(id, value(id));
			for (int id : { IDC_PROP_TASK, IDC_PROP_METHOD, IDC_PROP_UNIT, IDC_PROP_SCF, IDC_PROP_BASIS, IDC_PROP_ANGULAR_BASIS,
					IDC_PROP_GRAD, IDC_PROP_HESS, IDC_PROP_DIPOLE, IDC_PROP_CIS_SOLVER })
				result.selections.emplace_back(id, index(id));
			for (int id : { IDC_PROP_MIX, IDC_PROP_EXTRAP, IDC_PROP_SCALAR, IDC_PROP_APPROX, IDC_PROP_PRECONDITION })
				result.checks.emplace_back(id, checked(id));
			result.ci = ci;
			result.socCI = socCI;
			result.diffuseLayers = diffuseLayers();
			result.presetBasis = presetBasis;
			return result;
		}

		PlotControls plotControls()
		{
			return { index(IDC_PROP_AXIS), index(IDC_PROP_PROFILE), index(IDC_PROP_IR_UNITS),
				value(IDC_PROP_MERGE), value(IDC_PROP_FLOOR), value(IDC_PROP_WIDTH), value(IDC_PROP_TEMP) };
		}

		BOOL OnInitDialog() override
		{
			CDialog::OnInitDialog();
			for (const auto& entry : BasisSets::catalog)
				SendDlgItemMessage(IDC_PROP_BASIS, CB_ADDSTRING, 0, reinterpret_cast<LPARAM>(entry.name));
			select(IDC_PROP_BASIS, BasisSets::valid(options.basis) ? options.basis : BasisSets::defaultIndex);
			fill(IDC_PROP_ANGULAR_BASIS, { L"Basis file", L"Spherical", L"Cartesian" }, int(options.angularBasis));
			updateBasis();
			SendDlgItemMessage(IDC_PROP_XYZ, EM_SETLIMITTEXT, 1024*1024);
			SendDlgItemMessage(IDC_PROP_RESULT, EM_SETLIMITTEXT, 0);
			GetDlgItem(IDC_PROP_RESULT)->GetWindowRect(originalReport);
			ScreenToClient(originalReport);
			fill(IDC_PROP_UNIT, { L"Angstrom", L"Bohr" });
			fill(IDC_PROP_SCF, { L"Auto", L"RHF", L"UHF" }, options.restricted ? 0 : 2);
			CalculationUI::fillJobs(*this, IDC_PROP_JOBS);
			fill(IDC_PROP_CIS_SOLVER, { L"Automatic", L"Dense", L"Davidson-Liu" });
			fill(IDC_PROP_TASK, { L"Single-point energy", L"Derivatives at input geometry",
				L"Optimize geometry", L"Optimize and compute harmonic IR", L"Spin-orbit interaction",
				L"Relaxation and vibronic emission", L"Diatomic radial IR", L"Diatomic radial emission",
				L"Phosphorescence at relaxed T1", L"Vibronic phosphorescence (S0 / T1)",
				L"Optimize and compute anharmonic IR" }, 1);
			fillMethods(saved ? saved->raw->job.task : task(), 0);
			for (int id : { IDC_PROP_GRAD, IDC_PROP_HESS, IDC_PROP_DIPOLE })
				fill(id, { L"Off", L"Numerical", L"Analytical", L"Compare both" });
			SendDlgItemMessage(IDC_PROP_HESS, CB_ADDSTRING, 0, reinterpret_cast<LPARAM>(L"Difference of gradients"));
			fill(IDC_PROP_AXIS, { axes[0], axes[1], axes[2], axes[3], axes[4] }, 2);
			fill(IDC_PROP_PROFILE, { L"Sticks", L"Gaussian", L"Lorentzian" });
			fill(IDC_PROP_IR_UNITS, { L"IR (relative)", L"IR (km/mol)" });
			fill(IDC_PROP_RADIAL_SOLVER, { L"Automatic", L"Dense", L"Davidson-Liu" });
			fill(IDC_PROP_RADIAL_MODEL, { L"Exact DVR", L"Fit + compare", L"Fitted positions" });
			SetDlgItemText(IDC_PROP_RANGE, L"0.5, 6, 121");
			SetDlgItemText(IDC_PROP_LIMITS, L"3, 1, 10");
			SetDlgItemText(IDC_PROP_SPIN_WEIGHTS, L"1, 1");
			SetDlgItemInt(IDC_PROP_LOWER, 3);
			SetDlgItemInt(IDC_PROP_UPPER, 1);
			SetDlgItemInt(IDC_PROP_QUANTA, 6);
			SetDlgItemText(IDC_PROP_TEMP, L"0");
			SetDlgItemText(IDC_PROP_WIDTH, L"5");
			SetDlgItemText(IDC_PROP_FLOOR, L"0");
			SetDlgItemText(IDC_PROP_STEP, L"0.005");
			SetDlgItemText(IDC_PROP_FIELD_STEP, L"0.001");
			CheckDlgButton(IDC_PROP_EXTRAP, BST_CHECKED);
			CheckDlgButton(IDC_PROP_PRECONDITION, BST_CHECKED);
			CheckDlgButton(IDC_PROP_HERMAN_WALLIS, BST_CHECKED);
			if (saved) {
				const auto& in = saved->inputs;
				ci = in.ci;
				socCI = in.socCI;
				for (const auto& [id, i] : in.selections) select(id, i);
				for (const auto& [id, v] : in.edits) SetDlgItemText(id, v);
				for (const auto& [id, on] : in.checks) CheckDlgButton(id, on);
				fillDipoles(savedDipole(saved->raw->job.surface));
				if (task() == Task::Relaxation) relaxationMix = checked(IDC_PROP_MIX);
				const auto& d = saved->display;
				irOptions = d.infrared;
				select(IDC_PROP_JOBS, d.jobs);
				presetBasis = in.presetBasis;
				updateBasis();
				const auto& plot = saved->plotControls;
				select(IDC_PROP_AXIS, plot.axis);
				select(IDC_PROP_PROFILE, plot.profile);
				select(IDC_PROP_IR_UNITS, plot.irUnits);
				select(IDC_PROP_RADIAL_SOLVER, int(d.radialAlgorithm));
				select(IDC_PROP_RADIAL_MODEL, int(d.radialModel));
				updateHint();
				rotor = d.rotor;
				anharmonic = d.anharmonic;
				coupling = d.coupled;
				forceField = saved->raw->job.forceField;
				fillObservables(d.observable);
				if (d.maxQuanta) SetDlgItemInt(IDC_PROP_QUANTA, *d.maxQuanta);
				if (task() == Task::RadialIR) {
					const auto& j = saved->raw->job;
					SetDlgItemText(IDC_PROP_LIMITS, Parse::format<int>({ d.levels.value_or(j.levels),
						d.populatedLevels.value_or(j.populatedLevels), d.maxJ.value_or(j.maxJ) }, 0).c_str());
				} else if (d.levels) SetDlgItemInt(IDC_PROP_LOWER, *d.levels);
				SetDlgItemText(IDC_PROP_SPIN_WEIGHTS, Parse::format<double>(
					{ d.evenSpinWeight, d.oddSpinWeight }, 0).c_str());
				if (d.upperLevels) SetDlgItemInt(IDC_PROP_UPPER, *d.upperLevels);
				CheckDlgButton(IDC_PROP_ROTATE, d.resolveRotation);
				CheckDlgButton(IDC_PROP_HERMAN_WALLIS, d.hermanWallis);
				if (d.rangeEV.lower || d.rangeEV.upper) {
					const auto cm = d.rangeEV.fromEV(Spectral::SpectrumUnit::InverseCentimeter);
					SetDlgItemText(IDC_PROP_WINDOW, Parse::format<double>({ cm.lower, cm.upper }, 0).c_str());
				}
				SetDlgItemText(IDC_PROP_MERGE, plot.grouping);
				SetDlgItemText(IDC_PROP_FLOOR, plot.floor);
				SetDlgItemText(IDC_PROP_WIDTH, plot.width);
				SetDlgItemText(IDC_PROP_TEMP, plot.temperature);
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
				fillMethods(t, method);
				fillObservables(emission ? HartreeFock::Observation::Photons : HartreeFock::Observation::Absorption);
				if (soc) CheckDlgButton(IDC_PROP_SCALAR, BST_UNCHECKED);
				if (phosphorescence(t)) CheckDlgButton(IDC_PROP_EXTRAP, BST_UNCHECKED);
				if (usesQuanta(t)) CheckDlgButton(IDC_PROP_MIX, t == Task::VibronicPhosphorescence ||
					relaxationMix ? BST_CHECKED : BST_UNCHECKED);
			}
			// Changing electronic models must never silently re-enable a costly correction.
			if (t != Task::AnharmonicIR || methods[methodIndex()] != Method::MP2) clearGrid();
			if (t != Task::AnharmonicIR)
				irOptions.naturalCO2 = irOptions.co2StateWidths = irOptions.co2LineMixing = irOptions.co2InNitrogen = false;
			if (t == Task::RadialIR) irOptions.co2SelfWidth = irOptions.waterSelfWidth = false;
			if (!infraredTask(t))
				irOptions.molecularWidths = irOptions.molecularStateWidths = irOptions.molecularLineMixing = false;
			if (changeTask) selectCollisionRotor();
			updateBasis();
			fillDipoles(dipoleChoice());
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
				t == Task::SpinOrbit && method == Method::CIS ? L"CIS roots per spin. 0 solves all roots (dense)." :
				t == Task::SpinOrbit ? L"0 selects all states." :
				chooseDipole(t, method) ? (dipoleChoice() == DipoleChoice::Field ?
					L"12 field probes per dipole at h and h/2." :
					L"Choose a dipole for IR, then use Calculate.") :
				method == Method::CIS ? L"CIS roots start at 1, including dark states." :
				L"For CI, root 0 selects the ground state.");
			SetDlgItemText(IDC_PROP_QUANTA_LABEL, checked(IDC_PROP_MIX) ? L"Total quanta" : L"Quanta per mode");
			if (t == Task::RadialIR || t == Task::RadialEmission) {
				CString grid;
				grid.Format(L"Grid in bohr (min, max, count 5 to %d)",
					static_cast<CISAlgorithm>(index(IDC_PROP_RADIAL_SOLVER)) == CISAlgorithm::Dense ?
					HartreeFock::maxDenseRadialPoints + 2 : HartreeFock::maxRadialGridPoints);
				SetDlgItemText(IDC_PROP_GRID_LABEL, grid);
			}
			CString bandHelp = t == Task::AnharmonicIR ?
				L"Replot for VPT2, VCI or hot bands at T > 0 K.\r\nUse all modes and VCI to resolve rotation." :
				harmonicTask(t) ?
				L"Spin weights for even, odd J or C2 symmetric,\r\nantisymmetric states. Use 1, 1 for equal weights." :
				t == Task::RadialEmission ?
				L"J = 0, initial v = 0. Replot to change levels\r\nor the DVR solver on the saved curves." :
				L"Choose absorption, photon rate or power.\r\nBroaden the bands to compare their peaks.";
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
				help = L"Enable Resolve rotation to set the rotor model.\r\nUse Replot to change masses or band settings.";
			else if (t == Task::AnharmonicIR)
				help = L"Use Calculate after changing isotope masses,\r\nactive modes or the normal-coordinate step.";
			else
				help = L"Enter an XYZ atom count and comment line.\r\nZero alpha and beta counts select a neutral system.";
			if (gridModes()) {
				bandHelp = L"Use Anharmonic for the VCI cutoff and levels.\r\nUse IR options for the gas cell and correction.";
				help = savedFields() && irOptions.enabled && irOptions.molecularWidths ?
					L"Saved fields supply the optical lines.\r\nBasis selectors apply to both collision gases." : savedFields() ?
					L"Calculate uses saved fields. To recompute,\r\nclear Use saved fields in IR options." :
					L"Calculate runs the full electronic grid.\r\nLarge bases can take hours and several GB.";
			} else if (infraredTask(t) && irOptions.enabled && irOptions.molecularWidths) {
				help = L"Calculate includes the collision response.\r\nUse Calculate after changing either geometry.";
				if (t == Task::AnharmonicIR)
					bandHelp = L"For resolved molecular collisions, choose VCI,\r\nall modes and Resolve rotation.";
			}
			if (method == Method::CIS && static_cast<CISAlgorithm>(index(IDC_PROP_CIS_SOLVER)) == CISAlgorithm::Automatic) {
				// For radial emission the grid controls replace the model help.
				auto& visibleHelp = t == Task::RadialEmission ? bandHelp : help;
				visibleHelp += t == Task::SpinOrbit ?
					L"\r\nAutomatic checks space size and roots per spin." :
					L"\r\nAutomatic uses CIS space size and the target root.";
			}
			SetDlgItemText(IDC_PROP_BAND_HELP, bandHelp);
			SetDlgItemText(IDC_PROP_MODEL_HELP, help);
		}

		void derivativeDefaults()
		{
			const bool hf = !methodIndex() && !checked(IDC_PROP_SCALAR);
			const bool cis = methods[methodIndex()] == Method::CIS && !checked(IDC_PROP_SCALAR);
			const bool ir = task() == Task::Infrared || task() == Task::AnharmonicIR;
			select(IDC_PROP_GRAD, hf || cis ? 2 : 1);
			select(IDC_PROP_HESS, ir || task() == Task::Optimize || phosphorescence(task()) ? (hf ? 2 : cis ? 4 : 1) : 0);
			select(IDC_PROP_DIPOLE, ir ? (hf ? 2 : 1) : 0);
		}

		Eigen::VectorXd masses()
		{
			const auto v = Parse::list<double>(value(IDC_PROP_MASSES).GetString(), "Expected comma-separated isotope masses.");
			return Eigen::Map<const Eigen::VectorXd>(v.data(), v.size());
		}

		bool canReplot()
		{
			if (!saved) return false;
			const auto& job = saved->raw->job;
			if (diffuseLayers() != saved->inputs.diffuseLayers) return false;
			for (const auto& [id, original] : saved->inputs.selections)
				if ((id == IDC_PROP_BASIS || id == IDC_PROP_ANGULAR_BASIS) && index(id) != original)
					return false;
			if (job.task == Task::AnharmonicIR) {
				// Changing masses changes the coordinates of the saved tensors.
				const auto& original = job.forceField;
				if (forceField.modes != original.modes || forceField.step != original.step ||
					forceField.extrapolate != original.extrapolate || forceField.numerical != original.numerical)
					return false;
				try {
					const auto m = masses();
					if (m.size() != job.massesU.size() || m != job.massesU) return false;
				} catch (const std::invalid_argument&) {
					return false;
				}
			}
			if (job.task != task()) return true;
			if (infraredTask(job.task) && irOptions.enabled && irOptions.molecularWidths) {
				if (!job.molecularCollisions || job.partnerXYZ != irOptions.partnerXYZ ||
					!(job.moments == irOptions.moments)) return false;
				for (const auto& [id, original] : saved->inputs.edits)
					if ((id == IDC_PROP_XYZ || id == IDC_PROP_SPIN_A || id == IDC_PROP_SPIN_B ||
						(id == IDC_PROP_RANGE && job.task == Task::RadialIR)) && value(id) != original)
						return false;
				for (const auto& [id, original] : saved->inputs.selections)
					if (id == IDC_PROP_UNIT && index(id) != original) return false;
			}
			if (job.task == Task::AnharmonicIR) {
				const auto& previous = saved->display.infrared;
				if (irOptions.co2Grid != previous.co2Grid || irOptions.waterGrid != previous.waterGrid ||
					(gridModes() && (irOptions.fieldPath != previous.fieldPath ||
						irOptions.correctionPath != previous.correctionPath ||
						(!savedFields() && irOptions.correctionBasis != previous.correctionBasis))))
					return false;
			}
			// Effective charges enter the spin-orbit matrix. Its provenance
			// also has to match the source printed with the saved result.
			if (usesSOC(job.task)) {
				const bool effective = job.soc.charge == HartreeFock::SpinOrbitCharge::Effective;
				for (const auto& [id, original] : saved->inputs.edits)
					if ((id == IDC_PROP_ZEFF || (effective && id == IDC_PROP_SOURCE)) && value(id) != original)
						return false;
			}
			// The CIS solve belongs to the stored surface or spin-free parents.
			// The radial solver works on the saved curves and may change on Replot.
			const auto method = methods[methodIndex()];
			const auto& s = job.surface;
			if (s.method == Method::CIS || method == Method::CIS) {
				const bool soc = usesSOC(job.task);
				const auto algorithm = soc ? job.soc.cisAlgorithm : s.cisAlgorithm;
				int root;
				if (method != s.method || checked(IDC_PROP_SCALAR) != s.scalarCorrection ||
					restricted(s.molecule) != s.restricted ||
					static_cast<CISAlgorithm>(index(IDC_PROP_CIS_SOLVER)) != algorithm ||
					!Parse::number(value(IDC_PROP_ROOT).GetString(), root) || root != (soc ? job.parents : s.root))
					return false;
			}
			// A total cutoff and a per-mode cutoff have different meanings.
			if (job.task == Task::Relaxation && checked(IDC_PROP_MIX) != job.mixModes) return false;
			// The dipole model and field step belong to the expensive surface.
			// Replot cannot apply either change to the saved derivatives or scan.
			if (job.task == Task::Relaxation || infraredTask(job.task) ||
				(harmonicTask(job.task) && job.derivatives.dipoleJacobian != Derivative::None)) {
				if (method != s.method || checked(IDC_PROP_SCALAR) != s.scalarCorrection ||
					restricted(s.molecule) != s.restricted) return false;
				if (method && IsCI(*method)) {
					int root;
					if (!SameCISurface(*method, ci, s.ci) || !Parse::number(value(IDC_PROP_ROOT).GetString(), root) ||
						root != (s.quantity == HartreeFock::CIScanQuantity::ExcitedTotal ? s.root : 0)) return false;
				}
				if (!chooseDipole(job.task, method) && (s.scalarCorrection || (method && CorrectCAS(*method, s.ci))) &&
					checked(IDC_PROP_APPROX) != s.allowReferenceDipole) return false;
			}
			if (chooseDipole(job.task, method) || chooseDipole(job.task, s.method)) {
				if (method != s.method || checked(IDC_PROP_SCALAR) != s.scalarCorrection ||
					dipoleChoice() != savedDipole(s)) return false;
				if (s.dipoleMethod == Dipole::FiniteField) {
					double h;
					return Parse::number(value(IDC_PROP_FIELD_STEP).GetString(), h) && h == s.fieldStep;
				}
			}
			return true;
		}

		// Incomplete geometry and isotope fields are normal while typing.
		// Calculate checks the complete input before launching the job.
		bool waterInput()
		{
			if (std::wcstol(value(IDC_PROP_XYZ).GetString(), nullptr, 10) != 3) return false;
			try {
				const auto m = molecule();
				int hydrogen = 0, oxygen = 0;
				for (const auto& a : m.atoms) {
					if (a.Z == 1) ++hydrogen;
					if (a.Z == 8) ++oxygen;
				}
				return hydrogen == 2 && oxygen == 1;
			} catch (const std::exception&) { return false; }
		}

		void checkGridMolecule()
		{
			if (!gridModes() && !irOptions.waterSelfWidth) return;
			const auto count = std::wcstol(value(IDC_PROP_XYZ).GetString(), nullptr, 10);
			if (count <= 0) return;
			if (count == 3) {
				try {
					const auto m = molecule();
					const auto& a = m.atoms;
					if (!gridModes() && HartreeFock::SupportsWaterRotation(m)) return;
					if (a.size() == 3 && a[0].Z == 8 && (irOptions.waterGrid ?
						(a[1].Z == 1 && a[2].Z == 1) : (irOptions.co2Grid && a[1].Z == 6 && a[2].Z == 8))) return;
				} catch (const std::exception&) { return; }
			}
			clearGrid();
			if (irOptions.waterSelfWidth) {
				irOptions.waterSelfWidth = false;
				irOptions.hwhmCmPerAtm = 0.;
			}
			updateBasis();
			updateHint();
			enable();
			SetDlgItemText(IDC_PROP_STATUS, L"Molecule changed. Check the grid and widths in IR options before calculating.");
		}

		bool allModesSelected()
		{
			if (forceField.modes.empty()) return true;
			// A complete list may have 3N-5 or 3N-6 entries. The optimized
			// geometry determines which dimension applies in the solver.
			const auto atoms = std::wcstol(value(IDC_PROP_XYZ).GetString(), nullptr, 10);
			const auto rigid = 3LL * atoms - static_cast<long long>(forceField.modes.size());
			if (atoms < 2 || (rigid != 5 && rigid != 6)) return false;
			auto selected = forceField.modes;
			std::sort(selected.begin(), selected.end());
			for (size_t i = 0; i < selected.size(); ++i)
				if (selected[i] != int(i)) return false;
			return true;
		}

		void visible(int id, bool show) { GetDlgItem(id)->ShowWindow(show ? SW_SHOW : SW_HIDE); }

		void rotationControl()
		{
			const bool anh = task() == Task::AnharmonicIR;
			const bool harmonic = harmonicTask(task());
			bool available = harmonic || (anh && anharmonic.method == AnharmonicMethod::VCI && allModesSelected());
			bool generalVCI = anh && available && !gridModes();
			if (anh && available && irOptions.waterGrid && coupling.enabled) {
				try {
					const auto u = masses();
					generalVCI = u.size() && !HartreeFock::SupportsWaterRotation(molecule(), u);
				} catch (const std::exception&) {
					// Masses may be incomplete while typing.
				}
			}
			if (generalVCI && (coupling.enabled || !(irOptions.enabled && irOptions.molecularWidths))) {
				// Don't expand a large pasted geometry on every edit. The
				// calculation checks the optimized geometry independently.
				try {
					if (std::wcstol(value(IDC_PROP_XYZ).GetString(), nullptr, 10) == 3) {
						const auto m = molecule();
						const auto u = masses();
						const bool co2 = HartreeFock::SupportsCO2Rotation(m, u);
						generalVCI = !co2 && !HartreeFock::SupportsWaterRotation(m, u);
						if (!generalVCI && !forceField.modes.empty())
							available = co2 ? forceField.modes == std::vector<int>{ 0, 1, 2, 3 } :
								forceField.modes.size() == 3;
					}
				} catch (const std::exception&) {
					// Incomplete XYZ or isotope fields are normal while typing.
					// Calculate will report any remaining input errors.
				}
			}
			auto box = GetDlgItem(IDC_PROP_ROTATE);
			const bool radial = task() == Task::RadialIR || task() == Task::RadialEmission;
			box->ShowWindow(!radial && (!anh || available) ? SW_SHOW : SW_HIDE);
			box->EnableWindow(available);
			const bool general = (harmonic || generalVCI) && checked(IDC_PROP_ROTATE);
			const bool hw = general && !(anh && coupling.enabled);
			visible(IDC_PROP_HELP, !hw);
			visible(IDC_PROP_HERMAN_WALLIS, hw);
			GetDlgItem(IDC_PROP_HERMAN_WALLIS)->EnableWindow(hw);
			for (int id : { IDC_PROP_WEIGHTS_LABEL, IDC_PROP_SPIN_WEIGHTS })
				visible(id, harmonic || generalVCI || task() == Task::RadialIR);
			GetDlgItem(IDC_PROP_SPIN_WEIGHTS)->EnableWindow(task() == Task::RadialIR || general);
		}

		void infraredPreset(bool water)
		{
			// This fills the form only. Never start the electronic calculation
			// simply because the optional precomputed fields are unavailable.
			clearGrid();
			select(IDC_PROP_TASK, int(Task::AnharmonicIR));
			fillMethods(task(), 1);
			fillObservables(HartreeFock::Observation::Absorption);
			select(IDC_PROP_BASIS, BasisSets::augVTZIndex);
			select(IDC_PROP_ANGULAR_BASIS, int(Options::AngularBasis::Spherical));
			presetBasis = true;
			select(IDC_PROP_UNIT, water ? 1 : 0);
			SetDlgItemInt(IDC_PROP_SPIN_A, 0);
			SetDlgItemInt(IDC_PROP_SPIN_B, 0);
			SetDlgItemText(IDC_PROP_MASSES, L"");
			SetDlgItemText(IDC_PROP_XYZ, water ? L"3\r\nH2O\r\nO 0 0 0\r\nH 1.4 1.1 0\r\nH -1.4 1.1 0" :
				L"3\r\nCO2\r\nO 0 0 -1.16\r\nC 0 0 0\r\nO 0 0 1.16");
			SetDlgItemText(IDC_PROP_WINDOW, water ? L"1200, 2000" : L"1900, 6600");
			coupling = {};
			irOptions = water ? HartreeFock::WaterCellPreset() : HartreeFock::CO2CellPreset();
			irOptions.waterGrid = water;
			irOptions.co2Grid = !water;
			irOptions.correctionBasis = BasisSets::augVDZIndex;
			const auto directory = presetDirectory();
			std::error_code ec;
			if (!directory.empty() && std::filesystem::is_regular_file(directory / L"mp2.field", ec) &&
				std::filesystem::is_regular_file(directory / L"delta.field", ec)) {
				irOptions.fieldPath = (directory / L"mp2.field").u8string();
				irOptions.correctionPath = (directory / L"delta.field").u8string();
			}
			applyInfrared(true);
			SetDlgItemText(IDC_PROP_STATUS, water ? L"H2O preset loaded. Use Calculate to update the results." :
				L"CO2 preset loaded. Use Calculate to update the results.");
		}

		void selectCollisionRotor()
		{
			if (!irOptions.enabled || !irOptions.molecularStateWidths || task() == Task::RadialIR) return;
			if (task() == Task::AnharmonicIR) anharmonic.method = AnharmonicMethod::VCI;
			CheckDlgButton(IDC_PROP_ROTATE, BST_CHECKED);
		}

		void editInfrared()
		{
			const bool anh = task() == Task::AnharmonicIR;
			const int previousGrid = gridModes();
			const bool newMixture = !irOptions.enabled || !irOptions.naturalCO2;
			if (!EditInfraredOptions(this, irOptions, anh && methods[methodIndex()] == Method::MP2, task(),
				irOptions.waterGrid || waterInput())) return;
			if (!gridModes()) presetBasis = false;
			selectCollisionRotor();
			const bool needVCI = anh && irOptions.enabled &&
				(irOptions.naturalCO2 || irOptions.co2StateWidths || irOptions.waterStateWidths);
			if (needVCI) CheckDlgButton(IDC_PROP_ROTATE, BST_CHECKED);
			applyInfrared((gridModes() && previousGrid != gridModes()) ||
				(needVCI && ((newMixture && irOptions.naturalCO2) || anharmonic.method != AnharmonicMethod::VCI)));
		}

		void applyInfrared(bool useDefaults)
		{
			updateBasis();
			if (gridModes()) {
				CheckDlgButton(IDC_PROP_SCALAR, BST_UNCHECKED);
				select(IDC_PROP_SCF, 1);
				fillDipoles(DipoleChoice::Relaxed);
				derivativeDefaults();
			}
			if (useDefaults) {
				forceField.modes.clear();
				anharmonic.method = AnharmonicMethod::VCI;
				anharmonic.basisQuanta = irOptions.waterGrid ? 10 : 8;
				anharmonic.maxQuanta = irOptions.waterGrid ? 5 : 6;
				anharmonic.populatedQuanta = irOptions.waterGrid ? 2 : 3;
				anharmonic.maxStates = 0;
				anharmonic.algorithm = CISAlgorithm::Automatic;
				CheckDlgButton(IDC_PROP_ROTATE, BST_CHECKED);
			}
			updateHint();
			enable();
		}

		bool pairedInput()
		{
			int alpha, beta;
			if (!Parse::number(value(IDC_PROP_SPIN_A).GetString(), alpha) ||
				!Parse::number(value(IDC_PROP_SPIN_B).GetString(), beta)) return false;
			if (alpha || beta) return alpha == beta;

			// With automatic populations, Molecule::Init pairs an even number
			// of electrons. Read just the symbols, without expanding shells on each edit.
			std::istringstream input(CStringA(value(IDC_PROP_XYZ)).GetString());
			std::string line, symbol;
			int count;
			if (!(input >> count) || count <= 0 || !std::getline(input, line) || !std::getline(input, line))
				return false;
			unsigned electrons = 0;
			for (int i = 0; i < count; ++i) {
				if (!std::getline(input, line) || !(std::istringstream(line) >> symbol)) return false;
				const auto z = Chemistry::ChemUtils::GetZForAtom(symbol);
				if (!z) return false;
				electrons += z;
			}
			return electrons % 2 == 0;
		}

		const Chemistry::Basis* preconditionerBasis()
		{
			const auto t = task();
			if ((t != Task::Optimize && t != Task::Infrared && t != Task::AnharmonicIR) ||
				gridModes() || index(IDC_PROP_SCF) == 2) return nullptr;
			const auto method = methods[methodIndex()];
			if (method == Method::CIS || (method && IsCI(*method) &&
				(GetDlgItemInt(IDC_PROP_ROOT) || ci.twiceSpin > 0))) return nullptr;
			return document.GetBasis(BasisSets::sto3gIndex);
		}

		void updatePreconditioner()
		{
			GetDlgItem(IDC_PROP_PRECONDITION)->EnableWindow(!worker.valid() && preconditionerBasis() &&
				(index(IDC_PROP_SCF) != 0 || pairedInput()));
		}

		void enable()
		{
			const bool busy = worker.valid();
			for (int id = IDC_PROP_TASK; id <= IDC_PROP_SCF; ++id)
				if (id != IDC_PROP_PLOT && id != IDC_PROP_RESULT && id != IDC_PROP_STATUS)
					GetDlgItem(id)->EnableWindow(!busy);
			for (int id : { IDC_PROP_LOWER, IDC_PROP_UPPER, IDC_PROP_QUANTA, IDC_PROP_SPIN_WEIGHTS,
					IDC_PROP_DIPOLE_MODEL, IDC_PROP_FIELD_STEP, IDC_PROP_IR_UNITS,
					IDC_PROP_ROTOR_MODEL, IDC_PROP_RADIAL_MODEL, IDC_PROP_ANH_MODEL, IDC_PROP_CIS_SOLVER,
					IDC_PROP_RADIAL_SOLVER, IDC_PROP_ANGULAR_BASIS, IDC_PROP_IR_OPTIONS, IDC_PROP_CO2_PRESET,
					IDC_PROP_H2O_PRESET, IDC_PROP_HERMAN_WALLIS })
				GetDlgItem(id)->EnableWindow(!busy);
			GetDlgItem(IDOK)->EnableWindow(!busy);
			CheckDlgButton(IDC_PROP_SHOW_MAIN, document.ShowingPropertyChart(saved) ? BST_CHECKED : BST_UNCHECKED);
			GetDlgItem(IDC_PROP_SHOW_MAIN)->EnableWindow(!busy && saved && !saved->output.ordinate.empty());
			GetDlgItem(IDC_PROP_BASIS)->EnableWindow(!busy);
			GetDlgItem(IDC_PROP_WINDOW)->EnableWindow(!busy);
			GetDlgItem(IDC_PROP_WIDTH)->EnableWindow(!busy && index(IDC_PROP_PROFILE) != 0);
			for (int id : { IDC_PROP_MERGE, IDC_PROP_FLOOR })
				GetDlgItem(id)->EnableWindow(!busy && !index(IDC_PROP_PROFILE));
			GetDlgItem(IDC_PROP_JOBS)->EnableWindow(!busy);
			updatePreconditioner();
			for (int id : { IDC_PROP_IR_OPTIONS, IDC_PROP_SHOW_MAIN, IDOK })
				GetDlgItem(id)->ShowWindow(busy ? SW_HIDE : SW_SHOW);
			CalculationUI::showProgress(*this, IDC_PROP_PROGRESS, IDC_PROP_PROGRESS_DETAILS, busy);
			if (!saved) GetDlgItem(IDC_PROP_PLOT)->Invalidate(FALSE);
			if (busy) return;
			const auto method = methods[methodIndex()];
			const auto t = task();
			const bool soc = usesSOC(t), radial = t == Task::RadialIR || t == Task::RadialEmission;
			const bool regular = harmonicTask(t);
			const bool anh = t == Task::AnharmonicIR;
			const bool ciMethod = method && IsCI(*method);
			GetDlgItem(IDC_PROP_SETUP)->EnableWindow(ciMethod);
			GetDlgItem(IDC_PROP_ROOT)->EnableWindow(!anh && t != Task::RadialIR && (ciMethod || method == Method::CIS));
			GetDlgItem(IDC_PROP_GRAD)->EnableWindow(vibrationalTask(t) || t == Task::Relaxation);
			for (int id : { IDC_PROP_HESS, IDC_PROP_DIPOLE }) GetDlgItem(id)->EnableWindow(vibrationalTask(t));
			for (int id : { IDC_PROP_STEP, IDC_PROP_EXTRAP })
				GetDlgItem(id)->EnableWindow(vibrationalTask(t) || t == Task::Relaxation || phosphorescence(t));
			GetDlgItem(IDC_PROP_SCALAR)->EnableWindow(!soc);
			const bool pair = t == Task::Relaxation || t == Task::RadialEmission;
			const bool ir = vibrationalTask(t) || t == Task::RadialIR;
			const bool model = chooseDipole(t, method);
			visible(IDC_PROP_DIPOLE_MODEL, model);
			GetDlgItem(IDC_PROP_DIPOLE_MODEL)->EnableWindow(model);
			for (int id : { IDC_PROP_HINT, IDC_PROP_ROOT, IDC_PROP_SETUP }) visible(id, !model);
			const bool cis = method == Method::CIS;
			visible(IDC_PROP_CIS_SOLVER_LABEL, cis);
			visible(IDC_PROP_CIS_SOLVER, cis);
			GetDlgItem(IDC_PROP_CIS_SOLVER)->EnableWindow(cis);
			visible(IDC_PROP_APPROX, !model && !cis);
			GetDlgItem(IDC_PROP_APPROX)->EnableWindow(!model && !soc && !cis);
			const bool field = model && dipoleChoice() == DipoleChoice::Field;
			for (int id : { IDC_PROP_FIELD_LABEL, IDC_PROP_FIELD_STEP }) visible(id, field);
			GetDlgItem(IDC_PROP_FIELD_STEP)->EnableWindow(field);
			visible(IDC_PROP_OBSERVABLE, !ir);
			GetDlgItem(IDC_PROP_IR_UNITS)->EnableWindow(ir);
			for (int id : { IDC_PROP_RADIAL_MODEL, IDC_PROP_RADIAL_POSITIONS, IDC_PROP_RADIAL_HELP })
				visible(id, t == Task::RadialIR);
			GetDlgItem(IDC_PROP_RADIAL_MODEL)->EnableWindow(t == Task::RadialIR);
			visible(IDC_PROP_RADIAL_SOLVER_LABEL, radial);
			visible(IDC_PROP_RADIAL_SOLVER, radial);
			GetDlgItem(IDC_PROP_RADIAL_SOLVER)->EnableWindow(radial);
			visible(IDC_PROP_ROTOR_MODEL, regular);
			visible(IDC_PROP_ROTOR_STATUS, regular);
			visible(IDC_PROP_ANH_MODEL, anh);
			visible(IDC_PROP_ANH_STATUS, anh);
			GetDlgItem(IDC_PROP_ANH_MODEL)->EnableWindow(anh);
			CString status = anharmonic.method == AnharmonicMethod::VPT2 ? L"VPT2" : L"VCI";
			if (anharmonic.method == AnharmonicMethod::VCI && anharmonic.maxStates)
				status.AppendFormat(L", %d levels", anharmonic.maxStates);
			status += forceField.modes.empty() ? L", all modes" : L", selected modes";
			if (coupling.enabled && anharmonic.method == AnharmonicMethod::VCI && checked(IDC_PROP_ROTATE))
				status = coupling.coriolis ? L"Coupled VCI + Coriolis" : L"Coupled VCI, no Coriolis";
			SetDlgItemText(IDC_PROP_ANH_STATUS, status);
			const bool resolved = regular && checked(IDC_PROP_ROTATE);
			GetDlgItem(IDC_PROP_ROTOR_MODEL)->EnableWindow(resolved);
			SetDlgItemText(IDC_PROP_ROTOR_STATUS, !resolved ? L"Rotation off" :
				rotor.custom() ? L"Custom parameters" : L"Rigid rotor");
			for (int id : { IDC_PROP_SOC_LABEL, IDC_PROP_ZEFF, IDC_PROP_SOURCE_LABEL, IDC_PROP_SOURCE }) {
				visible(id, !pair && !ir);
				GetDlgItem(id)->EnableWindow(soc);
			}
			visible(IDC_PROP_BAND_HELP, (pair || ir) && t != Task::RadialIR);
			for (int id : { IDC_PROP_POP_LABEL, IDC_PROP_POPULATIONS }) visible(id, soc);
			GetDlgItem(IDC_PROP_POPULATIONS)->EnableWindow(soc);
			rotationControl();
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
			const bool gasTask = infraredTask(t), gas = gasTask && irOptions.enabled;
			GetDlgItem(IDC_PROP_IR_OPTIONS)->EnableWindow(gasTask);
			SetDlgItemText(IDC_PROP_IR_OPTIONS, gas || gridModes() ? L"&IR options (on)..." : L"&IR options...");
			for (int id : { IDC_PROP_PROFILE, IDC_PROP_FWHM_LABEL, IDC_PROP_WIDTH, IDC_PROP_AXIS,
				IDC_PROP_T_LABEL, IDC_PROP_TEMP }) visible(id, !gas);
			visible(IDC_PROP_IR_UNITS, ir && !gas);
			visible(IDC_PROP_GAS_SUMMARY, gas);
			visible(IDC_PROP_GAS_WIDTH, gas);
			if (gas) {
				for (int id : { IDC_PROP_MERGE, IDC_PROP_FLOOR }) GetDlgItem(id)->EnableWindow(FALSE);
				CString summary;
				summary.Format(L"%s (cm^-1)   %.6g K   %.5g bar   %.5g mm",
					irOptions.signal == HartreeFock::InfraredSignal::Transmission ? L"Transmission" :
					irOptions.signal == HartreeFock::InfraredSignal::Absorbance ? L"Absorbance" : L"Absorbed fraction",
					irOptions.temperatureK, irOptions.pressureBar, irOptions.lengthMm);
				SetDlgItemText(IDC_PROP_GAS_SUMMARY, summary);
				if (irOptions.molecularWidths) {
					summary = irOptions.molecularStateWidths ? L"Molecular state widths" : L"Molecular capture width";
					if (irOptions.molecularLineMixing) summary += L" + line mixing";
				} else if (irOptions.waterStateWidths)
					summary = irOptions.waterLineMixing ? L"H2O state widths + line mixing" : L"H2O state widths";
				else if (irOptions.co2StateWidths)
					summary = irOptions.co2LineMixing ? L"J-dependent widths + line mixing" : L"J-dependent widths";
				else summary.Format(L"Gas cell   |   HWHM %.5g cm^-1/atm", irOptions.hwhmCmPerAtm);
				if (irOptions.co2InNitrogen) summary += L" (N2)";
				SetDlgItemText(IDC_PROP_GAS_WIDTH, summary);
			}
			if (anh && coupling.enabled && checked(IDC_PROP_ROTATE))
				SetDlgItemText(IDC_PROP_HELP, L"Change coupled levels and J in Anharmonic.");
			if (gridModes()) {
				for (int id : { IDC_PROP_GRAD, IDC_PROP_HESS, IDC_PROP_DIPOLE, IDC_PROP_DIPOLE_MODEL,
					IDC_PROP_STEP, IDC_PROP_EXTRAP, IDC_PROP_SCALAR, IDC_PROP_SCF })
					GetDlgItem(id)->EnableWindow(FALSE);
				CString grid = irOptions.waterGrid ? L"H2O grid   |   MP2" : L"CO2 grid   |   MP2";
				if (savedFields()) {
					const bool collisions = gas && irOptions.molecularWidths;
					GetDlgItem(IDC_PROP_BASIS)->EnableWindow(collisions);
					GetDlgItem(IDC_PROP_ANGULAR_BASIS)->EnableWindow(collisions);
					grid = collisions ? L"Saved optics. Basis applies to collisions." :
						irOptions.correctionPath.empty() ? L"Saved MP2 field" : L"Saved MP2 + CCSD(T) correction fields";
				} else if (BasisSets::valid(irOptions.correctionBasis)) {
					grid += L" + CCSD(T) / ";
					grid += BasisSets::catalog[irOptions.correctionBasis].name;
				}
				SetDlgItemText(IDC_PROP_HELP, grid);
			}
			GetDlgItem(IDC_PROP_REPLOT)->EnableWindow(canReplot());
			updateSolverPreview();
			for (int id : { IDC_PROP_APPLY, IDC_PROP_EXPORT }) GetDlgItem(id)->EnableWindow(saved != nullptr);
		}

		Systems::Molecule molecule()
		{
			auto basisSet = document.GetBasis(index(IDC_PROP_BASIS));
			if (!basisSet) throw std::invalid_argument("Select an available basis in Computation options.");
			std::istringstream input(CStringA(value(IDC_PROP_XYZ)).GetString());
			auto m = HartreeFock::ReadXYZ(input, *basisSet, unit(),
				number<int>(IDC_PROP_SPIN_A, "Invalid alpha count."), number<int>(IDC_PROP_SPIN_B, "Invalid beta count."));
			m.spherical = spherical(*basisSet);
			if (const int layers = diffuseLayers()) {
				unsigned added = 0;
				for (auto& atom : m.atoms) added += Chemistry::Basis::AddDiffuseLayers(atom, layers);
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

		std::vector<double> radialGrid()
		{
			auto grid = Parse::list<double>(value(IDC_PROP_RANGE).GetString(), "Expected min R, max R, grid count.");
			if (grid.size() != 3 || !(grid[0] > 0. && grid[1] > grid[0] && std::isfinite(grid[1]) && grid[2] >= 5 &&
				grid[2] <= HartreeFock::maxRadialGridPoints && grid[2] == std::floor(grid[2])))
				throw std::invalid_argument("Use a positive increasing grid with 5 to 16386 points.");
			return grid;
		}

		void readSpinWeights(HartreeFock::PropertyDisplay& d)
		{
			const char* message = "Enter two nonnegative nuclear spin weights, at least one positive.";
			const auto weights = Parse::list<double>(value(IDC_PROP_SPIN_WEIGHTS).GetString(), message);
			if (!weights.empty()) {
				if (weights.size() != 2 || !std::isfinite(weights[0]) || !std::isfinite(weights[1]) ||
					weights[0] < 0. || weights[1] < 0. || (weights[0] == 0. && weights[1] == 0.))
					throw std::invalid_argument(message);
				d.evenSpinWeight = weights[0];
				d.oddSpinWeight = weights[1];
			}
		}

		void readRadialSettings(HartreeFock::PropertyDisplay& d)
		{
			d.radialAlgorithm = static_cast<CISAlgorithm>(index(IDC_PROP_RADIAL_SOLVER));
			if (task() == Task::RadialEmission) {
				const char* message = "Check the DVR level counts. Supply at least one level on each surface.";
				d.levels = number<int>(IDC_PROP_LOWER, message);
				d.upperLevels = number<int>(IDC_PROP_UPPER, message);
				if (!*d.levels || !*d.upperLevels) throw std::invalid_argument(message);
			} else {
				d.radialModel = static_cast<RadialModel>(index(IDC_PROP_RADIAL_MODEL));
				readSpinWeights(d);
				const char* message = "Check the DVR level counts. Use 1 <= populated < total and 0 <= J <= 10000.";
				const auto limits = Parse::list<int>(value(IDC_PROP_LIMITS).GetString(), message);
				if (limits.size() != 3 || limits[1] < 1 || limits[1] >= limits[0] ||
					limits[2] < 0 || limits[2] > 10000) throw std::invalid_argument(message);
				d.levels = limits[0];
				d.populatedLevels = limits[1];
				d.maxJ = limits[2];
				if (!*d.maxJ && !d.evenSpinWeight)
					throw std::invalid_argument("Odd-only populations require maximum J of at least 1.");
				if (!*d.maxJ && d.radialModel != RadialModel::DVR)
					throw std::invalid_argument("Fitting B and D requires a maximum lower J of at least 1.");
			}
			if (*d.levels > HartreeFock::maxRadialLevels || d.upperLevels.value_or(0) > HartreeFock::maxRadialLevels)
				throw std::invalid_argument("Request at most 2048 DVR levels per surface.");
		}

		static void checkRadialSize(const HartreeFock::PropertyDisplay& d, int points, bool preview = false)
		{
			// The Hamiltonian excludes both endpoints. Replot uses the saved grid.
			if (d.levels.value_or(0) > points - 2 || d.upperLevels.value_or(0) > points - 2)
				throw std::invalid_argument(preview ? "Too many levels for the grid" :
					"Too many levels for the grid. Allow two points for the fixed endpoints.");
			if (d.radialAlgorithm == CISAlgorithm::Dense && points - 2 > HartreeFock::maxDenseRadialPoints)
				throw std::invalid_argument(preview ? "Grid exceeds Dense limit" :
					"Dense DVR allows up to 2050 grid points. Choose Automatic or Davidson-Liu.");
		}

		CString radialPreview()
		{
			HartreeFock::PropertyDisplay d;
			try { readRadialSettings(d); }
			catch (const std::invalid_argument& e) { return CString(e.what()); }
			const auto solver = d.radialAlgorithm;
			const bool ir = task() == Task::RadialIR;
			const int lower = *d.levels, upper = d.upperLevels.value_or(lower);
			// IR probes two additional levels. Emission solves each surface independently.
			auto describe = [&](int points) -> CString {
				try { checkRadialSize(d, points, true); }
				catch (const std::invalid_argument& e) { return CString(e.what()); }
				const int n = points - 2;
				const auto first = HartreeFock::selectRadialAlgorithm(n, lower, solver, ir);
				const auto second = ir ? first : HartreeFock::selectRadialAlgorithm(n, upper, solver, false);
				CString info;
				info.Format(L"%d points, %s", points, radialSolvers(first, second).GetString());
				return info;
			};
			// Replot keeps the original electronic scan even during a grid edit.
			int points = 0;
			try { points = int(radialGrid()[2]); }
			catch (const std::invalid_argument&) {}
			const int cached = saved && saved->raw->job.task == task() && saved->raw->curve && canReplot() ?
				int(saved->raw->curve->radiiBohr.size()) : 0;
			CString text = points ? describe(points) : CString(L"Enter a valid grid");
			if (cached && points != cached)
				return L"Calculate  " + text + L"  |  Replot  " + describe(cached);
			if (solver == CISAlgorithm::Automatic && lower == upper && points > lower + 2)
				text.AppendFormat(L". Automatic uses Davidson-Liu at %d+ points.",
					HartreeFock::automaticRadialThreshold(lower, ir) + 2);
			return L"DVR preview    " + text;
		}

		void updateSolverPreview()
		{
			CString text;
			if (task() == Task::RadialIR || task() == Task::RadialEmission)
				text = radialPreview();
			else if (task() == Task::AnharmonicIR && anharmonic.method == AnharmonicMethod::VCI) {
				int modes = gridModes() ? gridModes() : int(forceField.modes.size());
				text = L"VCI preview    ";
				// For automatic mode selection the new equilibrium can change
				// dimensionality. Only the saved field has a known mode count.
				if (!modes && saved && saved->raw->forceField && canReplot()) {
					modes = int(saved->raw->forceField->frequenciesCm.size());
					text = L"Replot VCI    ";
				}
				text += vciPreview(modes, anharmonic.basisQuanta, anharmonic.maxStates, anharmonic.algorithm);
			}
			SetDlgItemText(IDC_PROP_SOLVER_PREVIEW, text);
			GetDlgItem(IDC_PROP_SOLVER_PREVIEW)->ShowWindow(text.IsEmpty() ? SW_HIDE : SW_SHOW);
		}

		HartreeFock::PropertyDisplay displaySettings(Task t, bool hessian, bool dipole)
		{
			HartreeFock::PropertyDisplay d;
			d.jobs = index(IDC_PROP_JOBS);
			const bool harmonic = harmonicTask(t);
			const bool anh = t == Task::AnharmonicIR;
			if (t == Task::Energy || (harmonic && !hessian)) return d;
			if (usesSOC(t))
				d.populations = t == task() ? Parse::list<double>(value(IDC_PROP_POPULATIONS).GetString(),
					"Expected comma-separated populations.") : saved->display.populations;
			if (t != Task::SpinOrbit) d.massesU = masses();
			// A replot can be requested while the left pane is set up for
			// another task. Never read cutoff fields that are hidden there.
			if (usesQuanta(t)) {
				if (t == task()) d.maxQuanta = number<int>(IDC_PROP_QUANTA, "Enter a nonnegative quantum cutoff.");
				else d.maxQuanta = saved->display.maxQuanta;
			}
			if (t == Task::RadialIR || t == Task::RadialEmission) {
				if (t == task()) readRadialSettings(d);
				else {
					d.radialAlgorithm = saved->display.radialAlgorithm;
					d.radialModel = saved->display.radialModel;
					d.levels = saved->display.levels;
					d.upperLevels = saved->display.upperLevels;
					d.populatedLevels = saved->display.populatedLevels;
					d.maxJ = saved->display.maxJ;
					d.evenSpinWeight = saved->display.evenSpinWeight;
					d.oddSpinWeight = saved->display.oddSpinWeight;
				}
			}
			if (harmonic && !dipole) return d;
			if (anh) {
				d.anharmonic = t == task() ? anharmonic : saved->display.anharmonic;
				d.coupled = t == task() ? coupling : saved->display.coupled;
			}
			if (harmonic || anh || t == Task::RadialIR) d.absoluteIR = t == task() ? index(IDC_PROP_IR_UNITS) == 1 : saved->display.absoluteIR;
			d.unit = static_cast<Spectral::SpectrumUnit>(index(IDC_PROP_AXIS));
			d.profile = static_cast<Shape>(index(IDC_PROP_PROFILE));
			// Switching tasks rebuilds this combo and IR tasks hide it completely.
			// Use the original observable when replotting another task's result.
			d.observable = t == task() ? static_cast<HartreeFock::Observation>(index(IDC_PROP_OBSERVABLE) +
				(phosphorescence(t) ? 1 : 0)) : saved->display.observable;
			if (harmonic || anh || t == Task::RadialIR) d.observable = HartreeFock::Observation::Absorption;
			if (phosphorescence(t) && d.observable == HartreeFock::Observation::Absorption)
				d.observable = HartreeFock::Observation::Photons;
			d.resolveRotation = (harmonic || anh) && (t == task() ?
				GetDlgItem(IDC_PROP_ROTATE)->IsWindowEnabled() && checked(IDC_PROP_ROTATE) : saved->display.resolveRotation);
			d.hermanWallis = t == task() ? checked(IDC_PROP_HERMAN_WALLIS) : saved->display.hermanWallis;
			if (harmonic) d.rotor = t == task() ? rotor : saved->display.rotor;
			if (infraredTask(t)) d.infrared = t == task() ? irOptions : saved->display.infrared;
			if (d.resolveRotation && (harmonic || t != task() || GetDlgItem(IDC_PROP_SPIN_WEIGHTS)->IsWindowEnabled())) {
				if (t == task()) readSpinWeights(d);
				else {
					d.evenSpinWeight = saved->display.evenSpinWeight;
					d.oddSpinWeight = saved->display.oddSpinWeight;
				}
			}
			const auto range = Parse::list<double>(value(IDC_PROP_WINDOW).GetString(), "Expected lower, upper in inverse cm.");
			if (!range.empty()) {
				if (range.size() != 2 || !(range[0] >= 0. && (range[1] == 0. || range[1] > range[0])))
					throw std::invalid_argument("Enter increasing plot limits separated by a comma. Zero is automatic.");
				d.rangeEV = Spectral::SpectrumRange{ range[0], range[1] }.toEV(Spectral::SpectrumUnit::InverseCentimeter);
			}
			if (infraredTask(t)) {
				if (d.infrared.enabled) {
					if (d.infrared.molecularStateWidths && t != Task::RadialIR) {
						if (!d.resolveRotation || (anh && (d.anharmonic.method != AnharmonicMethod::VCI ||
							(t == task() && !allModesSelected()))))
							throw std::invalid_argument("Molecular state widths require Resolve rotation. "
								"For anharmonic IR, select VCI and all modes.");
						auto model = d.rotor;
						model.maxLowerJ.reset();
						if (model.custom())
							throw std::invalid_argument("Molecular state widths require the calculated rigid rotor. "
								"Clear the custom rotor settings. The maximum lower J can be retained.");
					}
					if (d.infrared.waterStateWidths &&
						(!anh || !d.infrared.waterGrid || !d.resolveRotation ||
						 d.anharmonic.method != AnharmonicMethod::VCI ||
						 (t == task() && !forceField.modes.empty() && forceField.modes != std::vector<int>{ 0, 1, 2 })))
						throw std::invalid_argument("State-dependent H2O widths require the symmetric water grid, "
							"all three modes, VCI and Resolve rotation.");
					if ((d.infrared.naturalCO2 || d.infrared.co2StateWidths) &&
						(!anh || !d.resolveRotation || d.anharmonic.method != AnharmonicMethod::VCI))
						throw std::invalid_argument("Natural CO2 or J-dependent widths require VCI and Resolve rotation.");
					d.unit = Spectral::SpectrumUnit::InverseCentimeter;
					d.absoluteIR = true;
					d.profile = Shape::Gaussian;
					d.temperatureK = d.infrared.temperatureK;
					return d;
				}
			}
			if (d.profile == Shape::Stick) {
				if (!value(IDC_PROP_MERGE).Trim().IsEmpty())
					d.groupingCm = number<double>(IDC_PROP_MERGE, "Invalid stick grouping tolerance.");
				d.stickThreshold = number<double>(IDC_PROP_FLOOR, "Invalid stick threshold.");
			} else {
				d.widthCm = number<double>(IDC_PROP_WIDTH, "Invalid FWHM.");
				if (!d.widthCm) throw std::invalid_argument("Use a positive FWHM.");
			}
			if (d.resolveRotation || anh || t == Task::RadialIR || (t == Task::SpinOrbit && d.populations.empty()))
				d.temperatureK = number<double>(IDC_PROP_TEMP, "Invalid temperature.");
			return d;
		}

		HartreeFock::PropertyJob settings(const HartreeFock::PropertyDisplay& display)
		{
			HartreeFock::PropertyJob j;
			j.task = task();
			j.jobs = display.jobs;
			if (j.task == Task::AnharmonicIR) j.forceField = forceField;
			j.massesU = display.massesU;
			j.enforceAtomicSymmetry = options.enforceAtomicSymmetry;
			auto& s = j.surface;
			s.molecule = molecule();
			s.restricted = restricted(s.molecule);
			if (s.restricted && checked(IDC_PROP_PRECONDITION)) {
				if (const auto* auxiliary = preconditionerBasis()) j.preconditionerBasis = *auxiliary;
			}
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
			s.method = methods[methodIndex()];
			if (chooseDipole(j.task, s.method)) {
				switch (dipoleChoice()) {
				case DipoleChoice::Off:
					if (j.task == Task::RadialIR || j.task == Task::AnharmonicIR ||
						(harmonicTask(j.task) && index(IDC_PROP_DIPOLE)))
						throw std::invalid_argument("Choose a permanent dipole model next to the electronic method.");
					break;
				case DipoleChoice::Parent: s.allowReferenceDipole = true; break;
				case DipoleChoice::Field:
					s.dipoleMethod = Dipole::FiniteField;
					s.fieldStep = number<double>(IDC_PROP_FIELD_STEP, "Enter a finite field step in atomic units.");
					break;
				case DipoleChoice::Relaxed: s.dipoleMethod = Dipole::RelaxedMP2; break;
				}
			} else if (s.method == Method::CIS) {
				const auto algorithm = static_cast<CISAlgorithm>(index(IDC_PROP_CIS_SOLVER));
				if (usesSOC(j.task)) j.soc.cisAlgorithm = algorithm;
				else s.cisAlgorithm = algorithm;
			} else s.allowReferenceDipole = !usesSOC(j.task) && checked(IDC_PROP_APPROX);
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
			if (vibrationalTask(j.task) || j.task == Task::Relaxation || phosphorescence(j.task)) {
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
				const auto grid = radialGrid();
				checkRadialSize(display, int(grid[2]));
				j.radiiBohr = Eigen::VectorXd::LinSpaced(int(grid[2]), grid[0], grid[1]);
				if (j.task == Task::RadialIR) {
					j.levels = display.levels.value();
					j.populatedLevels = display.populatedLevels.value();
					j.maxJ = display.maxJ.value();
				} else {
					j.levels = display.levels.value();
					j.upperLevels = display.upperLevels.value();
				}
			}
			ConfigureInfraredJob(j, display.infrared, document, index(IDC_PROP_BASIS), diffuseLayers());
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
			else if (j.co2Grid && !j.co2Grid->fieldPath.empty())
				msg = L"Reading saved CO2 fields and computing the spectrum...";
			else if (j.waterGrid && !j.waterGrid->fieldPath.empty())
				msg = L"Reading saved H2O fields and computing the spectrum...";
			else if (j.task == Task::AnharmonicIR)
				msg = L"Optimizing and sampling the anharmonic force field...";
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
			if (worker.valid() || (replot && !canReplot())) return;
			auto next = std::make_shared<PropertySession>();
			next->inputs = replot ? saved->inputs : inputs();
			next->plotControls = replot && saved->raw->job.task != task() && saved->display.infrared.enabled
				? saved->plotControls : plotControls();
			next->display = displaySettings(replot ? saved->raw->job.task : task(),
				replot ? saved->raw->job.derivatives.hessian != Derivative::None : index(IDC_PROP_HESS) != 0,
				replot ? saved->raw->job.derivatives.dipoleJacobian != Derivative::None : index(IDC_PROP_DIPOLE) != 0);
			next->basis = replot ? saved->basis : basis;
			HartreeFock::PropertyJob job;
			if (replot) {
				next->raw = saved->raw;
				if (next->raw->curve) checkRadialSize(next->display, int(next->raw->curve->radiiBohr.size()));
			} else job = settings(next->display);
			progress = std::make_shared<Progress>(replot ? CString(L"Replotting the saved result...") : cost(job));
			if (!SetTimer(1, 150, nullptr)) throw std::runtime_error("Cannot monitor the calculation.");
			try {
				worker = std::async(std::launch::async, [next, job = std::move(job), p = progress] {
					const auto update = [p](const std::string& stage, size_t done, size_t count) {
						p->report(stage, done, count);
					};
					const bool fresh = !next->raw;
					if (fresh)
						next->raw = std::make_shared<HartreeFock::PropertyResult>(
							CalculateProperties(job, &p->stop, [p](const HartreeFock::OptimizationStep& step) {
								p->gradient = step.maxGradient;
								++p->steps;
							}, update));
					auto display = next->display;
					// Blank in the dialog always means the default isotopes. The
					// numerical API uses an empty vector to retain the original ones.
					if (!display.massesU.size() && next->raw->job.massesU.size())
						display.massesU = HartreeFock::IsotopeMasses(next->raw->geometry);
					try {
						next->output = PresentProperties(*next->raw, display, &p->stop, update);
					} catch (const std::exception& e) {
						// Keep expensive raw data even if the first spectrum fails.
						// A failed replot keeps the last good preview.
						const bool radial = next->raw->curve.has_value();
						const bool soc = next->raw->soc.has_value();
						const bool anh = next->raw->job.task == Task::AnharmonicIR;
						const auto& request = next->raw->job.derivatives;
						const bool harmonic = harmonicTask(next->raw->job.task) &&
							request.hessian != Derivative::None && request.dipoleJacobian != Derivative::None;
						if (!fresh || p->stop || (!radial && !soc && !anh && !harmonic)) throw;
						next->needsReplot = true;
						next->output.report = std::string(anh ? "Saved anharmonic force field. " :
							soc ? "Saved spin-orbit calculation. " :
							radial ? "Saved diatomic scan. " : "Saved Cartesian derivatives. ")
							+ "Spectrum unavailable.\n" + e.what() + "\n"
							+ (display.infrared.enabled && display.resolveRotation ?
								"To inspect vibrational bands, clear Measure a gas spectrum in IR options, "
								"keep the electronic grid unchanged, then turn off Resolve rotation and choose Replot."
								: display.infrared.enabled ? "Check IR options and the plot range, then choose Replot. "
									"Clear Measure a gas spectrum in IR options to inspect the underlying bands."
								: anh && display.resolveRotation ? "Turn off Resolve rotation and choose Replot to inspect the vibrational bands."
								: anh ? "Adjust the solver or quanta in Anharmonic settings and choose Replot."
								: soc ? "Check the SOC populations, temperature and plot settings and choose Replot."
								: next->raw->job.task == Task::RadialEmission ? "Adjust the DVR solver or level counts and choose Replot."
								: radial ? "Check the DVR solver, levels, J and spin weights and choose Replot. Changing the grid requires Calculate."
								: display.resolveRotation ? "Check the rotor model and spin weights or turn off Resolve rotation and choose Replot."
								: "Check the plot range or width and choose Replot.");
					}
					return next;
				});
			} catch (...) {
				KillTimer(1);
				throw;
			}
			enable();
			drawProgress();
		}

		void drawProgress()
		{
			CString extra;
			if (progress->steps && !progress->stop)
				extra.Format(L"%d accepted geometries, max gradient %.3g hartree/bohr",
					progress->steps.load(), progress->gradient.load());
			progress->draw(*this, IDC_PROP_PROGRESS, IDC_PROP_STATUS, IDC_PROP_PROGRESS_DETAILS, saved != nullptr, extra);
		}

		void poll()
		{
			if (!worker.valid()) return;
			if (worker.wait_for(std::chrono::seconds(0)) != std::future_status::ready) {
				drawProgress();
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
			case Task::AnharmonicIR:
				spectrum = display.anharmonic.method == AnharmonicMethod::VCI ?
					L"Anharmonic IR (VCI)" : L"Anharmonic IR (VPT2)";
				if (display.resolveRotation) {
					if (display.coupled.enabled) spectrum += display.coupled.coriolis ? L"  |  Coupled + Coriolis" : L"  |  Coupled, no Coriolis";
					else if (output.generalRotor) spectrum += L"  |  Rotation";
					else spectrum += HartreeFock::SupportsWaterRotation(result.raw->geometry, result.raw->job.massesU) ?
						L"  |  H2O rotation" : L"  |  CO2 rotation";
				}
				if (output.anharmonic && output.anharmonic->levels.size() < size_t(output.anharmonic->basis.rows()))
					spectrum.AppendFormat(L"  |  Lowest %zu levels", output.anharmonic->levels.size());
				break;
			case Task::RadialIR: spectrum = display.radialModel == RadialModel::Fitted ?
				L"Diatomic IR (fitted positions)" : L"Diatomic IR"; break;
			case Task::Phosphorescence: spectrum = L"Vertical phosphorescence"; break;
			case Task::VibronicPhosphorescence: spectrum = L"Vibronic phosphorescence"; break;
			default: spectrum = !display.resolveRotation ? L"Harmonic IR" :
				display.rotor.custom() ? L"Rotational IR (effective)" : L"Rotational IR"; break;
			}
			if (output.generalRotor && !display.coupled.enabled && display.hermanWallis && result.raw->derivatives &&
				result.raw->derivatives->center.dipoleSource != HartreeFock::DipoleSource::Unavailable)
				spectrum += L"  |  Herman-Wallis";
			chart.title = spectrum + L"   |   " + result.basis + L"   |   " + chart.YAxisLabel;
			if (display.infrared.enabled) {
				// The preview is only a few hundred pixels wide. Keep the basis
				// and field sources in the status and report, with cell conditions here.
				const auto& cell = display.infrared;
				chart.title = cell.naturalCO2 && !display.coupled.enabled ? CString(L"Natural CO2 (VCI)") : spectrum;
				chart.title.AppendFormat(L"  |  %s  |  %.6g K   %.5g bar   %.5g mm",
					chart.YAxisLabel.GetString(), cell.temperatureK, cell.pressureBar, cell.lengthMm);
			} else if (display.profile != Shape::Stick) {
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
			status = saved->needsReplot ? L"Saved result   |   Adjust settings and replot" : L"Saved result";
			if (saved->display.infrared.enabled && saved->display.infrared.naturalCO2)
				status += L"   |   Natural CO2";
			else if (!saved->needsReplot) status.AppendFormat(L"   |   %zu lines", output.lines.size());
			if (output.anharmonic && saved->display.anharmonic.method == AnharmonicMethod::VCI) {
				const auto& s = *output.anharmonic;
				status.AppendFormat(L"   |   %s", solverName(s.algorithm));
				const auto basisSize = size_t(s.basis.rows());
				if (s.levels.size() < basisSize) {
					status.AppendFormat(L"   |   Partial VCI, %zu/%zu levels", s.levels.size(), basisSize);
					if (saved->display.temperatureK > 0.)
						status.AppendFormat(L"   |   Estimated omitted population up to %.3g%%", 100. * s.omittedPopulation);
				}
			}
			if (output.radialIR)
				status.AppendFormat(L"   |   DVR %s", solverName(output.radialIR->algorithm));
			if (output.radialEmissionAlgorithms) {
				const auto& [lower, upper] = *output.radialEmissionAlgorithms;
				status += L"   |   DVR " + radialSolvers(lower, upper);
			}
			if (output.radialCutoffWarning) status += L"   |   Check radial cutoffs in the report";
			if (output.bands) {
				const auto& b = *output.bands;
				status.AppendFormat(L"   |   Retained probability   %.2f%% absorption, %.2f%% emission",
					100. * b.absorptionProbability, 100. * b.emissionProbability);
				if (b.maxima && b.maxima->shiftCm)
					status.AppendFormat(L"   |   Stokes shift %.5g cm^-1", *b.maxima->shiftCm);
			}
			// Retain the gas-cell summary, isotope weights and final geometry
			// after a long VCI line list. The export always has the entire report.
			constexpr size_t maxCharacters = 128000, tail = 16000;
			const auto& report = output.report;
			auto preview = multiline(report.substr(0, report.size() > maxCharacters ? maxCharacters - tail : maxCharacters));
			if (report.size() > maxCharacters) {
				preview += L"\r\n[Preview shortened. Export the report for the full listing.]";
				const auto last = report.find('\n', report.size() - tail);
				if (last != std::string::npos) preview += multiline(report.substr(last));
			}
			SetDlgItemText(IDC_PROP_RESULT, preview);
			const bool plotted = saved->plotted;
			if (saved->binnedSticks) status += L"   |   Peak per display bin";
			if (!plotted && !output.ordinate.empty()) status += L"   |   No visible intensity";
			SetDlgItemText(IDC_PROP_STATUS, status + L"   |   " + saved->basis);
			// Give numeric results the full pane when there is no chart.
			auto plotWindow = GetDlgItem(IDC_PROP_PLOT);
			CRect reportBounds = originalReport;
			if (!plotted) {
				CRect plotArea;
				plotWindow->GetWindowRect(plotArea);
				ScreenToClient(plotArea);
				reportBounds.top = plotArea.top;
			}
			plotWindow->ShowWindow(plotted ? SW_SHOW : SW_HIDE);
			GetDlgItem(IDC_PROP_RESULT)->MoveWindow(reportBounds);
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
			checkGridMolecule();
			rotor = {};
			coupling = {};
			forceField.modes.clear();
			for (int id : { IDC_PROP_MASSES, IDC_PROP_ZEFF, IDC_PROP_SOURCE, IDC_PROP_POPULATIONS })
				SetDlgItemText(id, L"");
			SetDlgItemText(IDC_PROP_SPIN_WEIGHTS, L"1, 1");
			SetDlgItemInt(IDC_PROP_SPIN_A, 0);
			SetDlgItemInt(IDC_PROP_SPIN_B, 0);
			enable();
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
				if (saved->display.profile != Shape::Stick && !saved->display.infrared.enabled) out << " per " << CStringA(axes[int(plot.unit)]).GetString();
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
				GetDlgItem(IDCANCEL)->EnableWindow(FALSE);
				drawProgress();
			} else CDialog::OnCancel();
		}

		BOOL OnCommand(WPARAM w, LPARAM l) override
		{
			const int id = LOWORD(w);
			if (HIWORD(w) == CBN_SELCHANGE && (id == IDC_PROP_BASIS || id == IDC_PROP_ANGULAR_BASIS)) {
				// An explicit basis choice ends the preset's Auto diffuse override.
				presetBasis = false;
				updateBasis();
				enable();
			}
			if (!worker.valid() && id == IDC_PROP_XYZ && HIWORD(w) == EN_CHANGE) checkGridMolecule();
			if (!worker.valid() && saved && irOptions.molecularWidths &&
				((HIWORD(w) == EN_CHANGE && (id == IDC_PROP_XYZ || id == IDC_PROP_SPIN_A ||
					id == IDC_PROP_SPIN_B || id == IDC_PROP_RANGE)) || (HIWORD(w) == CBN_SELCHANGE && id == IDC_PROP_UNIT)))
				GetDlgItem(IDC_PROP_REPLOT)->EnableWindow(canReplot());
			if (!worker.valid() && task() == Task::AnharmonicIR &&
				((HIWORD(w) == CBN_SELCHANGE && (id == IDC_PROP_BASIS || id == IDC_PROP_ANGULAR_BASIS || id == IDC_PROP_UNIT)) ||
				(HIWORD(w) == EN_CHANGE && (id == IDC_PROP_XYZ || id == IDC_PROP_MASSES ||
					id == IDC_PROP_SPIN_A || id == IDC_PROP_SPIN_B))))
				rotationControl();
			if (HIWORD(w) == CBN_SELCHANGE && id == IDC_PROP_RADIAL_SOLVER) {
				updateHint();
				updateSolverPreview();
			}
			if ((HIWORD(w) == CBN_SELCHANGE && id == IDC_PROP_RADIAL_MODEL) ||
				(HIWORD(w) == EN_CHANGE && (id == IDC_PROP_RANGE || id == IDC_PROP_LIMITS ||
				id == IDC_PROP_LOWER || id == IDC_PROP_UPPER || id == IDC_PROP_ROOT || id == IDC_PROP_FIELD_STEP ||
				id == IDC_PROP_SPIN_WEIGHTS || id == IDC_PROP_MASSES)))
				updateSolverPreview();
			if (HIWORD(w) == CBN_SELCHANGE && (id == IDC_PROP_PROFILE || id == IDC_PROP_SCF)) enable();
			if (HIWORD(w) == EN_CHANGE && (id == IDC_PROP_ROOT || id == IDC_PROP_XYZ ||
				id == IDC_PROP_SPIN_A || id == IDC_PROP_SPIN_B)) updatePreconditioner();
			if (HIWORD(w) == CBN_SELCHANGE && (id == IDC_PROP_DIPOLE_MODEL || id == IDC_PROP_CIS_SOLVER)) {
				updateHint();
				enable();
			}
			if (HIWORD(w) == EN_CHANGE && (id == IDC_PROP_FIELD_STEP || id == IDC_PROP_MASSES ||
				id == IDC_PROP_ROOT || id == IDC_PROP_ZEFF || id == IDC_PROP_SOURCE) && !worker.valid() && saved)
				GetDlgItem(IDC_PROP_REPLOT)->EnableWindow(canReplot());
			if (HIWORD(w) == CBN_SELCHANGE && (id == IDC_PROP_TASK || id == IDC_PROP_METHOD))
				defaults(id == IDC_PROP_TASK);
			if (HIWORD(w) == BN_CLICKED && !worker.valid()) {
				try {
					switch (id) {
					case IDC_PROP_CO2_PRESET: infraredPreset(false); return TRUE;
					case IDC_PROP_H2O_PRESET: infraredPreset(true); return TRUE;
					case IDC_PROP_IR_OPTIONS: editInfrared(); return TRUE;
					case IDC_PROP_ROTATE: enable(); return TRUE;
					case IDC_PROP_APPROX: enable(); return TRUE;
					case IDC_PROP_ANH_MODEL: {
						AnharmonicDialog editor(forceField, anharmonic, methodIndex() != 0 || checked(IDC_PROP_SCALAR),
							gridModes());
						editor.coupling = coupling;
						if (editor.DoModal() == IDOK) {
							forceField = std::move(editor.field);
							anharmonic = editor.options;
							coupling = editor.coupling;
							if (coupling.enabled) {
								if (!allModesSelected()) {
									coupling.enabled = false;
									AfxMessageBox(L"Coupled rotation requires all modes. The partial field remains at J=0.", MB_ICONINFORMATION);
								} else CheckDlgButton(IDC_PROP_ROTATE, BST_CHECKED);
							}
							enable();
						}
						return TRUE;
					}
					case IDC_PROP_ROTOR_MODEL: {
						RotorDialog editor(rotor);
						if (editor.DoModal() == IDOK) {
							rotor = std::move(editor.model);
							enable();
						}
						return TRUE;
					}
					case IDC_PROP_SCALAR: derivativeDefaults(); fillDipoles(dipoleChoice()); updateHint(); enable(); return TRUE;
					case IDC_PROP_MIX: relaxationMix = checked(IDC_PROP_MIX); updateHint(); enable(); return TRUE;
					case IDC_PROP_SETUP: setup(); enable(); return TRUE;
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
						checkGridMolecule();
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
					dc->DrawText(worker.valid() ? L"Calculation in progress..." :
						L"Calculate a spectrum to see the plot", rect, DT_CENTER | DT_VCENTER | DT_SINGLELINE);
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
