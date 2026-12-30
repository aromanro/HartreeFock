"""Exercise solver selection, EOM strength warnings and replot in the MFC application."""
import ctypes as c
import os
import re
import struct
import winreg

from gui_support import (CLICK, CLOSE, COMMAND, GETCHECK, SELECT, ids, main_frame, read,
                         run_gui, send, ui, view_pixels, wait, windows)


PROFILE = r"Software\Free App\GUI tests\Hartree Fock\options"
AUTOMATIC, DENSE, DAVIDSON = range(3)


def check(process, fixture="water"):
    frame = main_frame(process)

    def open_spectrum():
        ui.PostMessageW(frame, COMMAND, ids["ID_COMPUTATION_SPECTRUM"], 0)
        return wait(lambda: next((h for h in windows(process) if ui.IsWindowVisible(h)
                                  and ui.GetDlgItem(h, ids["IDC_SPECTRUM_CIS_SOLVER"])), None),
                    "absorption spectrum dialog", 10)

    def field(name):
        return ui.GetDlgItem(dialog, ids["IDC_" + name])

    def set_text(name, text):
        buf = c.create_unicode_buffer(text)
        send(field(name), 12, 0, c.addressof(buf))

    def select(index):
        combo = field("SPECTRUM_CIS_SOLVER")
        assert send(combo, SELECT, index) == index
        send(dialog, COMMAND, ids["IDC_SPECTRUM_CIS_SOLVER"] | (1 << 16), combo)
        assert read(field("SPECTRUM_SOLVER_HINT")).startswith(("Automatic", "Dense", "Davidson-Liu")[index])

    def selection():
        return send(field("SPECTRUM_CIS_SOLVER"), 0x147)  # CB_GETCURSEL

    def hint_contains(text):
        hint = read(field("SPECTRUM_SOLVER_HINT"))
        assert hint.startswith("Automatic") and text in hint, (text, hint)

    def finish(expected=None, replot=False):
        button = field("SPECTRUM_REPLOT") if replot else ui.GetDlgItem(dialog, 1)
        assert ui.IsWindowEnabled(button)
        ui.PostMessageW(button, CLICK, 0, 0)
        wait(lambda: dialog not in windows(process), "closing spectrum dialog", 8)

        def result():
            title = read(frame)
            if "Failed" in title or "failed" in title:
                raise RuntimeError(title)
            return title if "Finished" in title else None

        title = wait(result, (expected or "EOM") + " calculation", 120)
        if expected:
            assert expected + " solver" in title, title
        return title

    def warning_details(reference="RHF"):
        button = field("SPECTRUM_WARNINGS")
        assert ui.IsWindowVisible(button) and ui.IsWindowEnabled(button)
        ui.PostMessageW(button, CLICK, 0, 0)
        details_id = ids["IDC_EOM_WARNING_DETAILS"]
        popup = wait(lambda: next((h for h in windows(process) if ui.IsWindowVisible(h)
                                   and ui.GetDlgItem(h, details_id)), None),
                     "EOM warning details", 8)
        details = read(ui.GetDlgItem(popup, details_id))
        send(ui.GetDlgItem(popup, 1), CLICK)
        wait(lambda: popup not in windows(process), "closing EOM warning details", 5)
        assert "EOM-CCSD" in details and f"({reference})" in details, details
        return details

    def check_warning(details, state, energy, strength):
        rows = re.findall(r"State (\d+)\s+(\S+) eV\s+f = (-\S+)", details)
        assert len(rows) == 1 and int(rows[0][0]) == state, details
        assert abs(float(rows[0][1]) - energy) < 1.e-4, details
        assert abs(float(rows[0][2]) - strength) < 1.e-6, details

    def failed_replot():
        # Distinct doubles collapse to one GDI+ float. The worker must reject
        # the display range while keeping the previous spectrum and warnings.
        set_text("SPECTRUM_MIN", "33")
        set_text("EDIT2", "33.0000001")
        ui.PostMessageW(field("SPECTRUM_REPLOT"), CLICK, 0, 0)
        wait(lambda: dialog not in windows(process), "submitting narrow replot", 8)
        error = wait(lambda: next((h for h in windows(process) if h != frame and ui.IsWindowVisible(h)
                                   and ui.GetDlgItem(h, 65535)
                                   and "range cannot be displayed" in read(ui.GetDlgItem(h, 65535))),
                                  None), "replot range error", 10)
        ui.PostMessageW(error, CLOSE, 0, 0)
        wait(lambda: error not in windows(process) and ui.IsWindowEnabled(frame), "closing replot error", 5)
        title = read(frame).lower()
        assert "replot failed" in title and "warning" in title and "state 19" in title, title

    dialog = open_spectrum()
    if fixture == "eom_unrestricted":
        # Iterative searches use CIS seeds before the final dense pass.
        send(field("SPECTRUM_EOMCCSD"), CLICK)
        set_text("SPECTRUM_MAX_STATES", "47")
        set_text("SPECTRUM_CUTOFF", "1000")
        title = finish("Dense")
        assert "for CIS seeds" in title and "state 43" in title.lower(), title
        dialog = open_spectrum()
        details = warning_details("UHF")
        check_warning(details, 43, 33.28245, -.0003771)
        send(field("SHAPE_GAUSSIAN"), CLICK)
        set_text("SPECTRUM_FWHM", "0.2")
        title = finish("Dense", replot=True)
        assert "for CIS seeds" in title and "state 43" in title.lower(), title
        dialog = open_spectrum()
        assert warning_details("UHF") == details
        send(ui.GetDlgItem(dialog, 2), CLICK)
        # MFC reuses the SDI document when the user requests a new one.
        send(frame, COMMAND, 0xE100)  # ID_FILE_NEW
        dialog = open_spectrum()
        assert not ui.IsWindowVisible(field("SPECTRUM_WARNINGS")), "New document kept old EOM warnings"
        assert not ui.IsWindowEnabled(field("SPECTRUM_REPLOT")), "New document kept the old spectrum"
        send(ui.GetDlgItem(dialog, 2), CLICK)
        ui.PostMessageW(frame, CLOSE, 0, 0)
        assert process.wait(timeout=10) == 0
        print("Unrestricted EOM water warning, seed solver and Gaussian replot passed")
        return
    if fixture == "eom_water":
        # Two singlets lie in this window. Only state 20, on the right, has physical intensity.
        assert not ui.IsWindowVisible(field("SPECTRUM_WARNINGS"))
        send(field("SPECTRUM_EOMCCSD"), CLICK)
        set_text("SPECTRUM_MAX_STATES", "20")
        set_text("SPECTRUM_MIN", "33.25")
        set_text("EDIT2", "33.36")
        title = finish()
        assert "warning" in title.lower() and "negative" in title.lower() and "state 19" in title.lower(), title
        width, _, pixels = view_pixels(frame)
        purple = bytes((160, 63, 95))  # BGRA, EOM-CCSD sticks.
        xs = {m.start() // 4 % width for m in re.finditer(re.escape(purple), pixels) if m.start() % 4 == 0}
        assert xs and min(xs) > width // 2 and max(xs) - min(xs) < 6, xs

        dialog = open_spectrum()
        details = warning_details()
        check_warning(details, 19, 33.28245, -.0003771)
        failed_replot()
        dialog = open_spectrum()
        assert warning_details() == details
        # Edited limits and a different method must not replace the saved diagnostics.
        send(field("RADIO4"), CLICK)
        set_text("SPECTRUM_MAX_STATES", "5")
        set_text("SPECTRUM_MIN", "0")
        set_text("EDIT2", "15")
        assert "state 19" in finish(replot=True).lower()
        dialog = open_spectrum()
        assert warning_details() == details
        assert send(field("SPECTRUM_EOMCCSD"), GETCHECK)
        set_text("EDIT2", "0")
        set_text("SPECTRUM_MAX_STATES", "0")
        title = finish().lower()
        assert "warning" in title and "states 19, 38, 40" in title, title
        dialog = open_spectrum()
        details = warning_details()
        assert re.findall(r"\bState (\d+)\b", details) == ["19", "38", "40"], details
        assert details.count("f = -") == 3, details
        # The triples shift moves parent root 19 to the 20th position.
        send(field("SPECTRUM_EOMCCSD_TA_STAR"), CLICK)
        set_text("SPECTRUM_MAX_STATES", "20")
        assert "state 20" in finish().lower()
        dialog = open_spectrum()
        details = warning_details()
        assert "EOM-CCSD(T)(a)*" in details and "parent root 19" in details, details
        check_warning(details, 20, 33.09491, -.0004226)
        send(field("SPECTRUM_EOMCCSD"), CLICK)
        set_text("SPECTRUM_MAX_STATES", "5")
        assert "warning" not in finish().lower()
        dialog = open_spectrum()
        assert not ui.IsWindowVisible(field("SPECTRUM_WARNINGS"))
        send(ui.GetDlgItem(dialog, 2), CLICK)
        ui.PostMessageW(frame, CLOSE, 0, 0)
        assert process.wait(timeout=10) == 0
        print("Water EOM-CCSD and EOM-CCSD(T)(a)* negative strengths, retained stick and replot passed")
        return
    if fixture == "large_water":
        # 6-31++G** water has 130 spatial excitations. The old common
        # threshold selected Davidson for five states in both methods.
        assert selection() == AUTOMATIC and read(field("SPECTRUM_MAX_STATES")) == "5"
        assert send(field("RADIO4"), GETCHECK)
        hint_contains("5120+ excitations")
        # With the atomic projection disabled, H only needs one guard.
        send(field("SPECTRUM_NOCI"), CLICK)
        set_text("NOCI_ROOTS", "1")
        send(field("RADIO2"), CLICK)
        hint_contains("1408+ excitations")
        send(field("RADIO1"), CLICK)
        send(field("RADIO4"), CLICK)
        hint_contains("5120+ excitations")
        finish("Dense")
        dialog = open_spectrum()
        assert selection() == AUTOMATIC
        send(field("RADIO5"), CLICK)
        hint_contains("4480+ excitations")
        finish("Dense")
        dialog = open_spectrum()
        assert selection() == AUTOMATIC
        select(DAVIDSON)
        finish("Davidson-Liu")
        ui.PostMessageW(frame, CLOSE, 0, 0)
        assert process.wait(timeout=10) == 0
        return
    if fixture == "lithium":
        # A fresh instance must restore the solver, including on an open-shell
        # atom with nonzero doubles corrections. Keep all three 2p components.
        assert selection() == DAVIDSON
        assert send(field("RADIO2"), GETCHECK) and send(field("SPECTRUM_CISD"), GETCHECK)
        assert ui.IsWindowVisible(field("SPECTRUM_CIS_SOLVER"))
        finish("Davidson-Liu")
        # 6-31G Li has a 155-dimensional EOM space and uses CIS seeds.
        dialog = open_spectrum()
        send(field("SPECTRUM_EOMCCSD"), CLICK)
        assert "for CIS seeds" in finish("Davidson-Liu")
        dialog = open_spectrum()
        select(DENSE)
        assert "for CIS seeds" in finish("Dense")
        # The cutoff search reaches a dense EOM pass after using CIS
        # seeds in the smaller windows. Keep the actual seed solver.
        dialog = open_spectrum()
        select(AUTOMATIC)
        set_text("SPECTRUM_MAX_STATES", "52")
        set_text("SPECTRUM_CUTOFF", "1000")
        hint_contains("Dense for these CIS seeds")
        assert "for CIS seeds" in finish("Dense")
        ui.PostMessageW(frame, CLOSE, 0, 0)
        assert process.wait(timeout=10) == 0
        return
    assert selection() == AUTOMATIC  # Invalid profile value was discarded.
    for name in ("RADIO5", "SPECTRUM_EOMCCSD", "SPECTRUM_EOMCCSD_TA_STAR",
                 "SPECTRUM_DELTA", "SPECTRUM_NOCI", "SPECTRUM_FCI", "SPECTRUM_CASCI",
                 "SPECTRUM_CASSCF", "SPECTRUM_CISD", "RADIO4"):
        send(field(name), CLICK)
        eom = name in ("SPECTRUM_EOMCCSD", "SPECTRUM_EOMCCSD_TA_STAR")
        enabled = eom or name in ("SPECTRUM_CISD", "RADIO4", "RADIO5", "SPECTRUM_NOCI")
        if eom:
            assert "CIS guesses" in read(field("SPECTRUM_LIMIT_HINT"))
        for control in ("SPECTRUM_CIS_SOLVER", "SPECTRUM_CIS_SOLVER_LABEL", "SPECTRUM_SOLVER_HINT"):
            assert bool(ui.IsWindowVisible(field(control))) == enabled, name
        if enabled:
            assert selection() == AUTOMATIC
            if eom:
                hint_contains("Dense for these CIS seeds")
            elif name == "SPECTRUM_NOCI":
                set_text("NOCI_ROOTS", "4, 1, 2")  # Highest root plus one guard.
                hint_contains("5120+ excitations")
                set_text("NOCI_ROOTS", "1, 1")
                assert "distinct" in read(field("SPECTRUM_SOLVER_HINT"))
                set_text("NOCI_ROOTS", "1, 2")
                hint_contains("2688+ excitations")
                send(field("SPECTRUM_H_ET"), CLICK)
                hint_contains("2176+ excitations")  # UCIS and three atomic guards.
                send(field("RADIO1"), CLICK)
                hint_contains("2688+ excitations")
            else:
                hint_contains("excitations")
        if name == "SPECTRUM_DELTA":
            send(field("DELTA_GUIDED"), CLICK)
            assert ui.IsWindowVisible(field("SPECTRUM_CIS_SOLVER")) and selection() == AUTOMATIC
            assert ui.IsWindowVisible(field("SPECTRUM_SOLVER_HINT"))
            set_text("DELTA_ROOT", "0")
            assert "positive" in read(field("SPECTRUM_SOLVER_HINT"))
            set_text("DELTA_ROOT", "1")
            hint_contains("1984+ excitations")
            send(field("RADIO2"), CLICK)
            hint_contains("1728+ excitations")
            send(field("RADIO1"), CLICK)
            set_text("DELTA_ROOT", "2")
            hint_contains("2688+ excitations")
            send(field("DELTA_GUIDED"), CLICK)
            assert not ui.IsWindowVisible(field("SPECTRUM_SOLVER_HINT"))
        if name in ("SPECTRUM_CISD", "RADIO4", "RADIO5"):
            assert "Davidson-Liu" in read(field("SPECTRUM_LIMIT_HINT"))
    # Changing the limit or reference updates the preview before any SCF run.
    hint_contains("1984+ excitations")
    for bad in ("2x", "2.5", "2147483648", ""):
        set_text("SPECTRUM_MAX_STATES", bad)
        assert "valid" in read(field("SPECTRUM_SOLVER_HINT")), bad
    set_text("SPECTRUM_MAX_STATES", "4")
    hint_contains("3456+ excitations")
    send(field("RADIO5"), CLICK)
    hint_contains("2688+ excitations")
    send(field("RADIO4"), CLICK)
    set_text("SPECTRUM_MAX_STATES", "1")
    hint_contains("1024+ excitations")
    set_text("SPECTRUM_MAX_STATES", "0")
    hint_contains("Dense for all states")
    for bad in ("12e", "1e-9999", "-1", "nan"):
        set_text("SPECTRUM_CUTOFF", bad)
        assert "valid" in read(field("SPECTRUM_SOLVER_HINT")), bad
    set_text("SPECTRUM_CUTOFF", "12")
    hint_contains("8192+ excitations")
    set_text("SPECTRUM_CUTOFF", "0")
    set_text("SPECTRUM_MAX_STATES", "1")
    send(field("RADIO2"), CLICK)
    hint_contains("1152+ excitations")
    send(field("RADIO5"), CLICK)
    hint_contains("1728+ excitations")
    send(field("SPECTRUM_EOMCCSD"), CLICK)
    hint_contains("112+ singles")
    set_text("SPECTRUM_MAX_STATES", "6")
    hint_contains("Dense for these CIS seeds")
    set_text("SPECTRUM_MAX_STATES", "0")
    assert "no CIS seeds" in read(field("SPECTRUM_SOLVER_HINT"))
    send(field("RADIO1"), CLICK)
    send(field("RADIO4"), CLICK)
    set_text("SPECTRUM_MAX_STATES", "2")
    select(DAVIDSON)
    finish("Davidson-Liu")  # First two singlets of STO-3G water.

    # A replot must keep both the original solver and the saved preference.
    dialog = open_spectrum()
    select(DENSE)
    set_text("SPECTRUM_MAX_STATES", "0")
    finish("Davidson-Liu", replot=True)
    dialog = open_spectrum()
    assert selection() == DAVIDSON and read(field("SPECTRUM_MAX_STATES")) == "2"
    send(field("SPECTRUM_CISD"), CLICK)
    assert "before the doubles correction" in read(field("SPECTRUM_LIMIT_HINT"))
    finish("Davidson-Liu")
    dialog = open_spectrum()
    select(DENSE)
    finish("Dense")

    dialog = open_spectrum()
    send(field("RADIO5"), CLICK)  # TDHF
    assert selection() == DENSE
    select(DAVIDSON)
    finish("Davidson-Liu")
    dialog = open_spectrum()
    send(field("SPECTRUM_DELTA"), CLICK)
    send(field("DELTA_GUIDED"), CLICK)
    set_text("DELTA_ROOT", "1")
    assert "for CIS targets" in finish("Davidson-Liu")
    dialog = open_spectrum()
    send(field("SPECTRUM_NOCI"), CLICK)
    set_text("NOCI_ROOTS", "1, 2")
    assert "for CIS targets" in finish("Davidson-Liu")

    # Asking for all states uses dense diagonalization even on explicit Davidson.
    dialog = open_spectrum()
    assert selection() == DAVIDSON
    send(field("RADIO4"), CLICK)
    select(DAVIDSON)
    set_text("SPECTRUM_MAX_STATES", "0")
    assert "Dense for all states" in read(field("SPECTRUM_SOLVER_HINT"))
    finish("Dense")

    # Hydrogen selects UCIS. Limit by energy alone, keeping the full n=2 shell.
    dialog = open_spectrum()
    assert selection() == DAVIDSON
    send(field("SPECTRUM_H_ET"), CLICK)
    send(field("SPECTRUM_LYMAN"), CLICK)
    set_text("SPECTRUM_CUTOFF", "11")
    finish("Davidson-Liu")
    dialog = open_spectrum()
    send(field("RADIO5"), CLICK)  # UTDHF
    finish("Davidson-Liu")
    ui.PostMessageW(frame, CLOSE, 0, 0)
    assert process.wait(timeout=10) == 0
    with winreg.OpenKey(winreg.HKEY_CURRENT_USER, PROFILE) as key:
        assert winreg.QueryValueEx(key, "SpectrumCISAlgorithm")[0] == DAVIDSON


def configure_water(angle, bond, restricted=True):
    # Use the same isolated registry tree as the other GUI smoke tests.
    with winreg.CreateKey(winreg.HKEY_CURRENT_USER, PROFILE) as key:
        for name, value in {"Atom1": "H", "Atom2": "O", "TwoAtom1": 1, "Basis": 0,
                            "AngularBasis": 0,  # Follow the basis file, even in an existing test profile.
                            "AlphaElectrons": 5, "BetaElectrons": 5, "Restricted": int(restricted),
                            "AddAsymmetry": 0, "NormalIterAfterDIIS": 0,
                            "EnforceAtomicSymmetry": 1, "UseDIIS": 1, "MaxDIISiterations": 1000,
                            "DiffuseLayers": 0, "SpectrumTarget": 0, "SpectrumMethod": 0,
                            "SpectrumCISGuided": 0, "SpectrumGuidedSpin": 0, "SpectrumUseMOM": 0,
                            "SpectrumEstimateSinglet": 0, "SpectrumSpinAdaptDipole": 0,
                            "SpectrumNOCISpin": 0, "SpectrumNOCIUseMOM": 0, "SpectrumNOCIMixGround": 1,
                            "SpectrumCISAlgorithm": 99, "SpectrumMaxStates": 2,
                            "SpectrumUnit": 0, "SpectrumLineShape": 0}.items():
            kind = winreg.REG_SZ if isinstance(value, str) else winreg.REG_DWORD
            winreg.SetValueEx(key, name, 0, kind, value)
        for name, value in {"BondAngle": angle, "SpectrumBondAngstrom": bond,
                            "SpectrumMinEV": 0., "SpectrumMaxEV": 0., "SpectrumCutoffEV": 0.}.items():
            winreg.SetValueEx(key, name, 0, winreg.REG_BINARY, struct.pack("d", value))


if __name__ == "__main__":
    env = {**os.environ, "HARTREEFOCK_TEST_PROFILE": "1"}
    configure_water(104., 1.1)
    run_gui(lambda process: check(process, "eom_water"), env=env)
    configure_water(104., 1.1, restricted=False)
    run_gui(lambda process: check(process, "eom_unrestricted"), env=env)
    configure_water(104.5, .96)
    run_gui(check, env=env)
    with winreg.CreateKey(winreg.HKEY_CURRENT_USER, PROFILE) as key:
        for name, value in {"Basis": 11, "SpectrumTarget": 0, "SpectrumMethod": 0, "SpectrumUnit": 0,
                            "EnforceAtomicSymmetry": 0,
                            "SpectrumCISAlgorithm": AUTOMATIC, "SpectrumMaxStates": 5}.items():
            winreg.SetValueEx(key, name, 0, winreg.REG_DWORD, value)
        for name in ("SpectrumMinEV", "SpectrumMaxEV", "SpectrumCutoffEV"):
            winreg.SetValueEx(key, name, 0, winreg.REG_BINARY, struct.pack("d", 0.))
    run_gui(lambda process: check(process, "large_water"), env=env)
    with winreg.CreateKey(winreg.HKEY_CURRENT_USER, PROFILE) as key:
        for name, value in {"Atom1": "Li", "Atom2": "H", "TwoAtom1": 0, "Basis": 4,
                            "EnforceAtomicSymmetry": 1,
                            "AlphaElectrons": 2, "BetaElectrons": 2, "SpectrumTarget": 1,
                            "SpectrumMethod": 2, "SpectrumMaxStates": 3, "SpectrumUnit": 0}.items():
            kind = winreg.REG_SZ if isinstance(value, str) else winreg.REG_DWORD
            winreg.SetValueEx(key, name, 0, kind, value)
        for name in ("SpectrumMinEV", "SpectrumMaxEV", "SpectrumCutoffEV"):
            winreg.SetValueEx(key, name, 0, winreg.REG_BINARY, struct.pack("d", 0.))
    run_gui(lambda process: check(process, "lithium"), env=env)
    print("CIS, CIS(D), UCIS, UCIS(D), TDHF, UTDHF, Delta-SCF, NOCI and EOM seed solver checks passed")
