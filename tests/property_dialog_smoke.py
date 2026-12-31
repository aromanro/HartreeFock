"""Windows integration check for the Structure and spectroscopy dialog.

Run with a Release build and default SCF options (no extra diffuse layers).
Only drives the new process. No changes are made to global calculation options.
"""
import ctypes as c
from ctypes import wintypes as w
import math
import os
from pathlib import Path
import re
import tempfile
import winreg

from gui_support import (CLICK, CLOSE, COMMAND, GETCHECK, SELECT, callback, ids, main_frame,
                         read, run_gui, send, ui, view_pixels, wait, windows)


def has_spectrum_pixels(frame):
    # Look for the blue data series, independent of title text or tick labels.
    return bytes((146, 84, 20)) in view_pixels(frame)[2]


def check(process):
    frame = main_frame(process)

    def open_dialog(command="ID_COMPUTATION_PROPERTIES"):
        ui.PostMessageW(frame, COMMAND, ids[command], 0)
        handle = wait(lambda: next((h for h in windows(process) if ui.GetDlgItem(h, ids["IDC_PROP_XYZ"])), None),
                      "property dialog", 6)
        wait(lambda: ui.GetDlgItem(handle, ids["IDC_PROP_STATUS"]) and
             read(ui.GetDlgItem(handle, ids["IDC_PROP_STATUS"])), "dialog initialization", 6)
        return handle

    dialog = open_dialog()

    def control(name):
        h = ui.GetDlgItem(dialog, ids["IDC_PROP_" + name])
        if not h:
            code = process.poll()
            if code is not None:
                raise RuntimeError(f"Application exited with {code:#x} while looking for {name}")
            raise RuntimeError(f"Missing control {name}")
        return h

    def set_text(name, value):
        buf = c.create_unicode_buffer(value)
        send(control(name), 12, 0, c.addressof(buf))

    def select(name, index):
        h = control(name)
        assert send(h, SELECT, index) == index
        send(dialog, COMMAND, ids["IDC_PROP_" + name] | 1 << 16, h)

    def main_spectrum(ordinate):
        # Inspect the document frame independently of the dialog preview.
        def matches():
            title = read(frame)
            return title if "Structure and spectroscopy" in title and ordinate in title else None
        title = wait(matches, f"{ordinate} on the main chart", 5)
        assert send(control("SHOW_MAIN"), GETCHECK) == 1
        return title

    def show_main(ordinate):
        assert ui.IsWindowEnabled(control("SHOW_MAIN"))
        assert send(control("SHOW_MAIN"), GETCHECK) == 0
        send(control("SHOW_MAIN"), CLICK)
        title = main_spectrum(ordinate)
        assert dialog in windows(process)
        return title

    def calculate(replot=False, timeout=30):
        button = control("REPLOT") if replot else ui.GetDlgItem(dialog, 1)
        assert ui.IsWindowEnabled(button)
        send(button, CLICK)
        def finished():
            status = read(control("STATUS"))
            if status.startswith("Calculation failed"):
                raise RuntimeError(status)
            return status.startswith("Saved result")
        wait(finished, "result", timeout)
        return read(control("RESULT"))

    def rejected_request(validation=None, replot=False):
        """Check input validation on either button, or an asynchronous Replot failure."""
        button = control("REPLOT") if replot or not validation else ui.GetDlgItem(dialog, 1)
        previous = read(control("RESULT")), read(frame), send(control("SHOW_MAIN"), GETCHECK)
        assert ui.IsWindowEnabled(button)
        ui.PostMessageW(button, CLICK, 0, 0)
        if not validation:
            wait(lambda: read(control("STATUS")).startswith("Calculation failed"), "rejected replot", 10)

        def warning_window():
            name = c.create_unicode_buffer(256)
            for h in windows(process):
                ui.GetClassNameW(h, name, len(name))
                if h not in (frame, dialog) and name.value == "#32770" and ui.IsWindowVisible(h):
                    return h

        error = wait(warning_window, "calculation warning", 5)
        if validation:
            messages = []

            @callback
            def collect(child, _):
                messages.append(read(child))
                return True

            ui.EnumChildWindows(error, collect, 0)
            assert validation in " ".join(messages), messages
        ui.PostMessageW(error, CLOSE, 0, 0)
        wait(lambda: error not in windows(process) and ui.IsWindowEnabled(button), "restored controls", 5)
        assert (read(control("RESULT")), read(frame), send(control("SHOW_MAIN"), GETCHECK)) == previous

    def assert_export(report):
        # Restrict the search to this process's named Save As window. Only
        # submit a unique absolute path after reading it back from File name.
        def find_export():
            buf = c.create_unicode_buffer(256)
            for h in windows(process):
                ui.GetWindowTextW(h, buf, len(buf))
                if buf.value == "Export spectroscopy results" and ui.GetDlgItem(h, 1):
                    return h

        def filename_edit(h):
            edits = []

            @callback
            def collect(child, _):
                name = c.create_unicode_buffer(64)
                ui.GetClassNameW(child, name, len(name))
                if name.value == "Edit" and ui.IsWindowVisible(child):
                    edits.append(child)
                return True

            ui.EnumChildWindows(h, collect, 0)
            for edit in edits:
                # Common-dialog cmb13 or edt1, depending on Windows version.
                if ui.GetDlgCtrlID(ui.GetParent(edit)) == 0x47c or ui.GetDlgCtrlID(edit) == 0x480:
                    return edit
            return edits[0] if len(edits) == 1 else None

        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder).resolve() / "spectrum.txt"
            ui.PostMessageW(control("EXPORT"), CLICK, 0, 0)
            save = wait(find_export, "report export dialog", 10)
            edit = wait(lambda: filename_edit(save), "File name control", 10)
            name = c.create_unicode_buffer(str(path))
            send(edit, 12, 0, c.addressof(name))
            assert read(edit) == str(path) and not path.exists()
            ui.PostMessageW(ui.GetDlgItem(save, 1), CLICK, 0, 0)
            wait(lambda: not find_export() and path.is_file(), "report export", 10)
            send(control("EXPORT"), 0)  # Wait for the save handler to close the file.
            assert path.read_text().split("\n", 1)[1].strip() == report.replace("\r\n", "\n").strip()

    def setup_ci(inactive, active):
        ui.PostMessageW(control("SETUP"), CLICK, 0, 0)
        setup = wait(lambda: next((h for h in windows(process) if ui.GetDlgItem(h, ids["IDC_CI_ACTIVE"])), None),
                     "CI setup", 5)
        wait(lambda: read(ui.GetDlgItem(setup, ids["IDC_CI_SPIN"])) == "all", "all-spin preview")
        for field, text in [("INACTIVE", inactive), ("ACTIVE", active)]:
            buf = c.create_unicode_buffer(text)
            send(ui.GetDlgItem(setup, ids["IDC_CI_" + field]), 12, 0, c.addressof(buf))
        send(ui.GetDlgItem(setup, 1), CLICK)
        wait(lambda: setup not in windows(process), "accepting CI setup", 5)

    def edit_rotor(fields=None, reset=False, cancel=False):
        assert ui.IsWindowEnabled(control("ROTOR_MODEL"))
        ui.PostMessageW(control("ROTOR_MODEL"), CLICK, 0, 0)
        editor = wait(lambda: next((h for h in windows(process) if ui.GetDlgItem(h, ids["IDC_ROTOR_MODES"])), None),
                      "harmonic rotor model", 5)
        def item(key):
            return ui.GetDlgItem(editor, ids["IDC_ROTOR_" + key])
        wait(lambda: ui.IsWindowVisible(editor), "rotor settings", 5)
        before = {key: read(item(key)) for key in ("LOWER", "UPPER", "LOWER_D", "UPPER_D",
                                                   "Q", "ZETA", "MAX_J", "MODES")}
        if reset:
            send(item("RESET"), CLICK)
            assert all(not read(item(key)) for key in before)
        for key, text in (fields or {}).items():
            buf = c.create_unicode_buffer(text)
            send(item(key), 12, 0, c.addressof(buf))
        ui.PostMessageW(ui.GetDlgItem(editor, 2 if cancel else 1), CLICK, 0, 0)
        wait(lambda: editor not in windows(process), "closing rotor model", 5)
        return before

    def edit_anharmonic(fields=None, solver=None, toggle=None, cancel=False, algorithm=None, hint=None):
        assert ui.IsWindowEnabled(control("ANH_MODEL"))
        ui.PostMessageW(control("ANH_MODEL"), CLICK, 0, 0)
        editor = wait(lambda: next((h for h in windows(process) if ui.GetDlgItem(h, ids["IDC_ANH_MODES"])), None),
                      "anharmonic IR settings", 5)

        def item(key):
            return ui.GetDlgItem(editor, ids["IDC_ANH_" + key])

        wait(lambda: ui.IsWindowVisible(editor), "anharmonic IR controls", 5)
        before = {key: read(item(key)) for key in ("MODES", "STEP", "RESONANCE", "BASIS", "FINAL", "POPULATED", "MAX_STATES")}
        before["SOLVER"] = send(item("SOLVER"), 0x147)
        before["ALGORITHM"] = send(item("ALGORITHM"), 0x147)
        for key in ("EXTRAP", "NUMERICAL"):
            before[key] = send(item(key), GETCHECK)
        if solver is not None:
            assert send(item("SOLVER"), SELECT, solver) == solver
            send(editor, COMMAND, ids["IDC_ANH_SOLVER"] | 1 << 16, item("SOLVER"))
        vci = send(item("SOLVER"), 0x147) == 1
        assert bool(ui.IsWindowEnabled(item("RESONANCE"))) != vci
        assert "600" in read(item("SOLVER_HINT"))
        for key in ("ALGORITHM", "MAX_STATES"):
            assert bool(ui.IsWindowEnabled(item(key))) == vci
        if algorithm is not None:
            assert vci and send(item("ALGORITHM"), SELECT, algorithm) == algorithm
            send(editor, COMMAND, ids["IDC_ANH_ALGORITHM"] | 1 << 16, item("ALGORITHM"))
        if toggle:
            send(item(toggle), CLICK)
        for key, text in (fields or {}).items():
            buf = c.create_unicode_buffer(text)
            send(item(key), 12, 0, c.addressof(buf))
        if hint:
            assert hint in read(item("SOLVER_HINT")), read(item("SOLVER_HINT"))
        ui.PostMessageW(ui.GetDlgItem(editor, 2 if cancel else 1), CLICK, 0, 0)
        wait(lambda: editor not in windows(process), "closing anharmonic IR settings", 5)
        return before

    original_title = read(frame)
    assert not ui.IsWindowEnabled(control("SHOW_MAIN"))
    select("BASIS", 0)
    select("SCF", 1)
    select("UNIT", 1)
    set_text("SPIN_A", "0")
    set_text("SPIN_B", "0")
    set_text("XYZ", "2\r\nH2\r\nH 0 0 0\r\nH 0 0 1.4")
    select("TASK", 2)  # Optimize geometry
    precondition = control("PRECONDITION")
    assert ui.IsWindowEnabled(precondition) and send(precondition, GETCHECK) == 1
    # Auto resolves neutral OH to UHF, but the closed-shell OH- ion to RHF.
    set_text("XYZ", "2\r\nOH\r\nO 0 0 0\r\nH 0 0 1.8")
    select("SCF", 0)
    assert not ui.IsWindowEnabled(precondition)
    set_text("SPIN_A", "5")
    set_text("SPIN_B", "5")
    assert ui.IsWindowEnabled(precondition)
    set_text("SPIN_B", "4")
    assert not ui.IsWindowEnabled(precondition)
    set_text("SPIN_A", "0")
    set_text("SPIN_B", "0")
    # Replace the multiline selection to send the same EN_CHANGE as a paste.
    h2 = c.create_unicode_buffer("2\r\nH2\r\nH 0 0 0\r\nH 0 0 1.4")
    send(control("XYZ"), 0xB1, 0, -1)  # EM_SETSEL
    send(control("XYZ"), 0xC2, 1, c.addressof(h2))  # EM_REPLACESEL
    assert ui.IsWindowEnabled(precondition) and send(precondition, GETCHECK) == 1
    select("SCF", 1)
    send(precondition, CLICK)
    select("TASK", 1)  # Derivatives at input geometry
    assert not ui.IsWindowEnabled(precondition) and send(precondition, GETCHECK) == 0
    select("TASK", 2)
    assert ui.IsWindowEnabled(precondition) and send(precondition, GETCHECK) == 0
    ordinary = calculate()
    assert "Accepted steps" in ordinary and "Preconditioned BFGS" not in ordinary
    send(ui.GetDlgItem(dialog, 2), CLICK)
    wait(lambda: dialog not in windows(process), "closing the optimization result", 5)
    dialog = open_dialog()
    precondition = control("PRECONDITION")
    assert ui.IsWindowEnabled(precondition) and send(precondition, GETCHECK) == 0
    send(precondition, CLICK)
    assert "Preconditioned BFGS" in calculate()
    print("Ordinary and preconditioned BFGS and saved optimizer choice passed")
    select("TASK", 1)
    for item in ("GRAD", "HESS", "DIPOLE"):
        select(item, 3)
    report = calculate()
    assert report.count("max |error|") == 3 and "evaluations 145" in report
    assert report.count("step sensitivity") == 3
    assert "0.028454" in report and "Pulay" in report
    print("H2 gradient, Hessian and dipole comparisons passed")

    set_text("XYZ", "2\r\nLiH\r\nLi 0 0 0\r\nH 0 0 3")
    select("TASK", 0)
    # Unused plotting options must not prevent a single-point calculation.
    set_text("TEMP", "")
    set_text("MASSES", "invalid for spectra")
    set_text("WINDOW", "invalid for spectra")
    send(control("SCALAR"), CLICK)
    scalar = calculate()
    assert "mass-velocity -0.002442" in scalar and "Darwin 0.002062" in scalar
    assert not ui.IsWindowEnabled(control("SHOW_MAIN"))
    send(control("SCALAR"), CLICK)
    set_text("MASSES", "")
    set_text("WINDOW", "")
    print("LiH first-order scalar correction passed")

    select("METHOD", 4)  # CIS on the LiH excited surface
    assert ui.IsWindowVisible(control("CIS_SOLVER")) and not ui.IsWindowVisible(control("APPROX"))
    assert send(control("CIS_SOLVER"), 0x147) == 0
    assert "CIS space size and the target root" in read(control("MODEL_HELP"))
    assert "CIS eigensolver Dense" in calculate()
    select("CIS_SOLVER", 2)
    assert "Automatic" not in read(control("MODEL_HELP"))
    assert not ui.IsWindowEnabled(control("REPLOT"))
    assert "CIS eigensolver Davidson-Liu" in calculate()
    send(ui.GetDlgItem(dialog, 2), CLICK)
    wait(lambda: dialog not in windows(process), "closing the CIS result", 5)
    dialog = open_dialog()
    assert send(control("CIS_SOLVER"), 0x147) == 2
    select("CIS_SOLVER", 1)
    assert not ui.IsWindowEnabled(control("REPLOT"))
    assert "CIS eigensolver Dense" in calculate()
    select("CIS_SOLVER", 0)
    select("METHOD", 0)
    assert not ui.IsWindowVisible(control("CIS_SOLVER"))
    print("CIS surface solver selection and persistence passed")

    assert not ui.IsWindowEnabled(control("DIPOLE_MODEL"))
    for method in (2, 3):  # CCSD, CCSD(T)
        select("METHOD", method)
        assert send(control("DIPOLE_MODEL"), 0x146) == 3  # off, parent and finite field
    select("METHOD", 1)  # MP2
    assert send(control("DIPOLE_MODEL"), 0x146) == 4
    assert send(control("DIPOLE_MODEL"), 0x147) == 0
    assert not ui.IsWindowEnabled(control("APPROX"))
    select("DIPOLE_MODEL", 2)
    assert read(control("FIELD_STEP")) == "0.001"
    send(control("SCALAR"), CLICK)
    assert send(control("DIPOLE_MODEL"), 0x146) == 2
    assert send(control("DIPOLE_MODEL"), 0x147) == 0
    assert not ui.IsWindowEnabled(control("FIELD_STEP"))
    send(control("SCALAR"), CLICK)
    select("DIPOLE_MODEL", 2)
    assert ui.IsWindowEnabled(control("FIELD_STEP")) and "h/2" in read(control("HELP"))
    set_text("FIELD_STEP", "0.002")
    field = calculate()
    assert "Finite-field steps 0.002 and 0.001 au" in field
    assert "Field evaluations 12" in field and "Field sensitivity" in field
    send(ui.GetDlgItem(dialog, 2), CLICK)
    wait(lambda: dialog not in windows(process), "closing the finite-field result", 5)
    dialog = open_dialog()
    assert send(control("DIPOLE_MODEL"), 0x147) == 2 and read(control("FIELD_STEP")) == "0.002"
    set_text("FIELD_STEP", "0.001")
    assert not ui.IsWindowEnabled(control("REPLOT"))
    set_text("FIELD_STEP", "2e-3")
    assert calculate(True) == field
    select("DIPOLE_MODEL", 1)
    assert not ui.IsWindowEnabled(control("REPLOT"))
    assert not ui.IsWindowEnabled(control("FIELD_STEP"))
    set_text("FIELD_STEP", "unused")
    assert "HF approximation" in calculate()
    select("DIPOLE_MODEL", 3)
    relaxed_mp2 = calculate()
    assert "Relaxed MP2" in relaxed_mp2 and "Field evaluations" not in relaxed_mp2
    def dipole_z(report):
        return float(next(line for line in report.splitlines() if line.startswith("Permanent dipole")).split()[-1])
    assert math.isclose(dipole_z(field), dipole_z(relaxed_mp2), abs_tol=1.e-4)
    print("LiH field step, saved model, parent HF and relaxed MP2 dipoles passed")

    # Exercise actual correlated IR jobs on a two-electron polar molecule.
    lih_xyz = read(control("XYZ"))
    set_text("XYZ", "2\r\nHeH+\r\nHe 0 0 0\r\nH 0 0 1.5")
    set_text("SPIN_A", "1")
    set_text("SPIN_B", "1")
    set_text("TEMP", "0")
    select("TASK", 3)
    select("METHOD", 3)
    select("DIPOLE_MODEL", 2)
    set_text("FIELD_STEP", "0.001")
    select("IR_UNITS", 1)
    assert send(control("DIPOLE"), 0x147) == 1
    correlated = calculate()
    assert "CCSD(T)" in correlated and "Minimum verified" in correlated
    assert "Preconditioned BFGS" in correlated
    assert "IR intensity (km/mol)" in correlated and "Field evaluations 300" in correlated
    select("IR_UNITS", 0)
    assert "IR intensity (relative)" in calculate(True)
    select("TASK", 6)
    assert ui.IsWindowEnabled(control("DIPOLE_MODEL"))
    assert ui.IsWindowEnabled(control("IR_UNITS")) and ui.IsWindowVisible(control("IR_UNITS"))
    assert not ui.IsWindowEnabled(control("ROTOR_MODEL"))
    assert ui.IsWindowEnabled(control("RADIAL_MODEL")) and send(control("RADIAL_MODEL"), 0x147) == 0
    assert ui.IsWindowVisible(control("RADIAL_SOLVER")) and send(control("RADIAL_SOLVER"), 0x147) == 0
    assert ui.IsWindowVisible(control("SOLVER_PREVIEW"))
    # Counts in the dialog include both walls. The old 128-point rule
    # incorrectly preferred the iterative solver on this small grid.
    set_text("LIMITS", "5, 1, 1")
    set_text("RANGE", "0.5, 4, 132")
    assert "132 points, Dense" in read(control("SOLVER_PREVIEW"))
    # Two extra levels are probed for IR and the two end walls are excluded.
    set_text("RANGE", "0.5, 4, 225")
    assert "225 points, Dense" in read(control("SOLVER_PREVIEW"))
    assert "226+ points" in read(control("SOLVER_PREVIEW"))
    set_text("RANGE", "0.5, 4, 226")
    assert "226 points, Davidson-Liu" in read(control("SOLVER_PREVIEW"))
    set_text("RANGE", "0.5, 4, 514")
    assert "514 points, Davidson-Liu" in read(control("SOLVER_PREVIEW"))
    set_text("LIMITS", "512, 1, 1")
    assert "514 points, Dense" in read(control("SOLVER_PREVIEW"))
    set_text("LIMITS", "2147483647, 1, 1")
    assert "at most 2048 DVR levels" in read(control("SOLVER_PREVIEW"))
    rejected_request("at most 2048 DVR levels")
    set_text("LIMITS", "513, 1, 1")
    assert "Too many levels for the grid" in read(control("SOLVER_PREVIEW"))
    rejected_request("Too many levels for the grid")
    assert not ui.IsWindowVisible(control("ROTATE")) and not ui.IsWindowVisible(control("CIS_SOLVER"))
    select("METHOD", 1)
    select("DIPOLE_MODEL", 3)
    set_text("RANGE", "0.5, 4, 51")
    set_text("LIMITS", "2, 1, 0")
    set_text("SPIN_WEIGHTS", "0, 1")
    assert "Odd-only" in read(control("SOLVER_PREVIEW"))
    set_text("SPIN_WEIGHTS", "0, 0")
    assert "nuclear spin weights" in read(control("SOLVER_PREVIEW"))
    set_text("SPIN_WEIGHTS", "1, 1")
    select("RADIAL_MODEL", 1)
    assert "Fitting B and D" in read(control("SOLVER_PREVIEW"))
    select("RADIAL_MODEL", 0)
    assert "51 points, Dense" in read(control("SOLVER_PREVIEW"))
    radial_mp2 = calculate()
    assert "Relaxed MP2" in radial_mp2 and "Radial DVR" in radial_mp2
    assert "km/mol" not in radial_mp2 and "Parent dipole approximation" not in radial_mp2
    set_text("XYZ", lih_xyz)
    set_text("SPIN_A", "0")
    set_text("SPIN_B", "0")
    print("HeH+ CCSD(T) finite-field harmonic IR and relaxed MP2 radial IR passed")
    select("METHOD", 0)
    # Reject an unsupported solver/grid combination before scanning the curve.
    select("RADIAL_SOLVER", 1)
    assert "2050" in read(control("GRID_LABEL"))
    set_text("RANGE", "1.5, 6, 2051")
    assert "exceeds Dense limit" in read(control("SOLVER_PREVIEW"))
    rejected_request("Dense DVR allows up to 2050")
    select("RADIAL_SOLVER", 0)
    assert "16386" in read(control("GRID_LABEL"))
    assert "2051 points, Davidson-Liu" in read(control("SOLVER_PREVIEW"))
    set_text("RANGE", "1.5, 6, 51")
    assert ui.IsWindowEnabled(control("SPIN_WEIGHTS"))
    assert not ui.IsWindowEnabled(control("ROTATE"))
    set_text("LIMITS", "35, 1, 1")
    set_text("TEMP", "100")
    # The potential is usable even though this grid cannot hold 35 levels.
    assert "Saved diatomic scan" in calculate()
    assert not ui.IsWindowEnabled(control("SHOW_MAIN"))
    set_text("RANGE", "1.5, 6, 514")
    set_text("LIMITS", "50, 1, 1")
    preview = read(control("SOLVER_PREVIEW"))
    assert "514 points, Dense" in preview and "Replot  Too many levels for the grid" in preview
    rejected_request("Too many levels for the grid", replot=True)
    set_text("LIMITS", "2, 1, 1")
    preview = read(control("SOLVER_PREVIEW"))
    assert "514 points, Davidson-Liu" in preview and "Replot" in preview and "51 points, Dense" in preview
    set_text("RANGE", "unused on replot")
    assert "51 points, Dense" in read(control("SOLVER_PREVIEW"))
    radial = calculate(True)
    assert "Radial DVR" in radial and "Lower v,J" in radial
    assert "Radial eigensolver Dense" in radial
    select("RADIAL_SOLVER", 2)
    assert ui.IsWindowEnabled(control("REPLOT"))
    assert "51 points, Davidson-Liu" in read(control("SOLVER_PREVIEW"))
    iterative = calculate(True)
    assert "Radial eigensolver Davidson-Liu" in iterative and "DVR Davidson-Liu" in read(control("STATUS"))
    # Changing the algorithm and asking for unbound levels must leave the
    # last successful display, solver and level count available on reopen.
    select("RADIAL_SOLVER", 1)
    set_text("LIMITS", "35, 1, 1")
    rejected_request()
    send(ui.GetDlgItem(dialog, 2), CLICK)
    wait(lambda: dialog not in windows(process), "closing the partial radial solve", 5)
    dialog = open_dialog()
    assert send(control("RADIAL_SOLVER"), 0x147) == 2 and read(control("RESULT")) == iterative
    assert read(control("LIMITS")) == "2, 1, 1" and "16386" in read(control("GRID_LABEL"))
    select("RADIAL_SOLVER", 0)
    assert calculate(True) == radial
    assert send(control("METHOD"), 0x146) == 7  # No permanent dipole for CIS
    select("METHOD", 4)  # FCI. Radial IR uses the ground state.
    assert not ui.IsWindowEnabled(control("ROOT")) and not ui.IsWindowEnabled(control("REPLOT"))
    select("METHOD", 0)
    select("SCF", 2)
    assert not ui.IsWindowEnabled(control("REPLOT"))
    select("SCF", 1)
    assert ui.IsWindowEnabled(control("REPLOT"))
    assert "Warning: population cutoff" in radial and "Check radial cutoffs" in read(control("STATUS"))
    assert "Spin-free Sigma" in radial and "next two J shells" in radial
    assert "second omitted final v" in radial.lower()
    set_text("SPIN_WEIGHTS", "0, 3")
    set_text("LIMITS", "2, 1, 3")
    odd = calculate(True)
    assert "maximum lower J 3" in odd and "(even J, odd J) 0, 3" in odd
    assert "0,3   1,4" in odd and "0,0   1,1" not in odd
    select("RADIAL_MODEL", 1)
    comparison = calculate(True)
    assert "DVR effective constants" in comparison and "DVR line positions" in comparison
    select("RADIAL_MODEL", 2)
    fitted = calculate(True)
    assert "DVR effective constants" in fitted and "Fitted line positions" in fitted
    assert "0,3   1,4" in fitted and "0,0   1,1" not in fitted
    send(ui.GetDlgItem(dialog, 2), CLICK)
    wait(lambda: dialog not in windows(process), "closing the saved scan", 5)
    dialog = open_dialog()
    assert read(control("LIMITS")) == "2, 1, 3" and read(control("SPIN_WEIGHTS")) == "0, 3"
    assert send(control("RADIAL_MODEL"), 0x147) == 2 and calculate(True) == fitted
    select("RADIAL_MODEL", 0)
    assert calculate(True) == odd
    print("Radial DVR fit, comparison, fitted positions and restored exact lines passed")
    set_text("TEMP", "0")
    cold = calculate(True)
    assert "0,1   1,0" in cold and "0,3   1,4" not in cold
    set_text("SPIN_WEIGHTS", "1, 1")
    set_text("TEMP", "100")
    set_text("LIMITS", "2, 1, 1")
    assert calculate(True) == radial
    print("Radial scan recovery, population warnings, spin weights and saved cutoffs passed")
    set_text("MASSES", "7.016, 2.014")
    assert calculate() != radial
    set_text("MASSES", "")
    natural = calculate(True)
    # The two scans hold different centers of mass fixed. Compare physical
    # observables, allowing for SCF roundoff and different tracking overlaps.
    assert natural.split("T = ")[0] == radial.split("T = ")[0]
    def radial_lines(report):
        table = report.split("Lower v,J", 1)[1].split("R (bohr)", 1)[0].splitlines()[1:]
        return {tuple(row.split()[:2]): list(map(float, row.split()[2:])) for row in table if row.strip()}
    before = radial_lines(radial)
    for after in (radial_lines(natural), radial_lines(iterative)):
        assert before and before.keys() == after.keys()
        for key in before:
            for expected, actual in zip(before[key], after[key]):
                assert math.isclose(expected, actual, rel_tol=1.e-7, abs_tol=1.e-10), (key, expected, actual)
    assert read(frame) == original_title
    assert not has_spectrum_pixels(frame)
    show_main("Radial IR")
    assert has_spectrum_pixels(frame)
    send(control("SHOW_MAIN"), CLICK)
    assert send(control("SHOW_MAIN"), GETCHECK) == 0
    wait(lambda: read(frame) == original_title, "ordinary chart title restored", 5)
    assert not has_spectrum_pixels(frame)
    assert calculate(True) == natural
    assert read(frame) == original_title
    radial_title = show_main("Radial IR")
    print("LiH radial IR, main chart display, detach and restore passed")

    select("TASK", 7)
    assert ui.IsWindowVisible(control("RADIAL_SOLVER")) and ui.IsWindowVisible(control("CIS_SOLVER"))
    assert "CIS space size and the target root" in read(control("BAND_HELP"))
    assert not ui.IsWindowVisible(control("POPULATIONS"))
    for key in ("RADIAL_SOLVER", "CIS_SOLVER"):
        assert ui.IsWindowVisible(control(key + "_LABEL")) and ui.IsWindowEnabled(control(key))
        assert send(control(key), 0x146) == 3
    assert not ui.IsWindowEnabled(control("RADIAL_MODEL"))
    assert not ui.IsWindowEnabled(control("LIMITS"))
    assert read(control("LOWER")) == "3" and read(control("UPPER")) == "1"
    # Emission has no population probes and the two surfaces can differ.
    set_text("RANGE", "1.5, 6, 130")
    set_text("LOWER", "2")
    assert "lower Dense, upper Davidson-Liu" in read(control("SOLVER_PREVIEW"))
    set_text("RANGE", "1.5, 6, 514")
    set_text("UPPER", "512")
    assert "lower Davidson-Liu, upper Dense" in read(control("SOLVER_PREVIEW"))
    set_text("UPPER", "")
    assert "Check the DVR level counts" in read(control("SOLVER_PREVIEW"))
    set_text("UPPER", "9999999999999")
    assert "Check the DVR level counts" in read(control("SOLVER_PREVIEW"))
    set_text("UPPER", "2049")
    assert "at most 2048 DVR levels" in read(control("SOLVER_PREVIEW"))
    rejected_request("at most 2048 DVR levels")
    set_text("UPPER", "1")
    set_text("LIMITS", "unused IR settings")
    set_text("LOWER", "35")
    set_text("RANGE", "1.5, 6, 81")
    assert "Saved diatomic scan" in calculate()
    assert not ui.IsWindowEnabled(control("SHOW_MAIN")) and read(frame) == radial_title
    set_text("LOWER", "2")
    emitted = calculate(True)
    assert send(control("OBSERVABLE"), 0x147) == 1
    assert "J = 0 radial overlaps" in emitted
    assert "Lower levels 2   upper levels 1" in emitted
    origin = next(line for line in emitted.splitlines() if line.startswith("0,0   0,0"))
    assert abs(float(origin.split()[-1]) - 19252548.) < 2.
    assert "Radial eigensolver Dense" in emitted and "DVR Dense" in read(control("STATUS"))
    # The electronic solver affects the expensive scan. Changing the DVR
    # solver only recomputes the radial levels from the saved curves.
    select("CIS_SOLVER", 1)
    assert "Automatic" not in read(control("BAND_HELP"))
    assert not ui.IsWindowEnabled(control("REPLOT"))
    select("CIS_SOLVER", 0)
    set_text("ROOT", "2")
    assert not ui.IsWindowEnabled(control("REPLOT"))
    set_text("ROOT", "1")
    select("RADIAL_SOLVER", 2)
    assert ui.IsWindowEnabled(control("REPLOT"))
    alternate = calculate(True)
    assert "Radial eigensolver Davidson-Liu" in alternate and "DVR Davidson-Liu" in read(control("STATUS"))
    alternate_origin = next(line for line in alternate.splitlines() if line.startswith("0,0   0,0"))
    assert math.isclose(float(alternate_origin.split()[-1]), float(origin.split()[-1]), rel_tol=1.e-7)
    select("RADIAL_SOLVER", 0)
    assert calculate(True) == emitted
    # A new calculation is a preview until explicitly shown in the document.
    assert read(frame) == radial_title
    assert send(control("SHOW_MAIN"), GETCHECK) == 0
    send(ui.GetDlgItem(dialog, 2), CLICK)
    wait(lambda: dialog not in windows(process), "closing the new preview", 5)
    assert has_spectrum_pixels(frame)
    dialog = open_dialog("ID_COMPUTATION_REPLOT_PROPERTIES")
    assert read(control("RESULT")) == natural
    assert send(control("TASK"), 0x147) == 6
    main_spectrum("Radial IR")
    # Inspecting the linked result must not discard the newer cached preview.
    send(ui.GetDlgItem(dialog, 2), CLICK)
    wait(lambda: dialog not in windows(process), "closing the main spectrum", 5)
    dialog = open_dialog()
    assert read(control("RESULT")) == emitted
    assert send(control("TASK"), 0x147) == 7
    show_main("Photons/s")
    select("RADIAL_SOLVER", 1)
    set_text("LOWER", "35")
    rejected_request()
    set_text("LOWER", "2")
    select("RADIAL_SOLVER", 0)
    assert calculate(True) == emitted
    # A different task hides the observable and level controls. Replotting
    # the linked emission result must keep its photon-rate convention.
    select("TASK", 6)
    assert not ui.IsWindowVisible(control("OBSERVABLE"))
    select("RADIAL_SOLVER", 2)  # Settings from another task must not replace the saved ones.
    assert calculate(True) == emitted
    assert "DVR Dense" in read(control("STATUS"))
    main_spectrum("Photons/s")
    select("TASK", 7)
    set_text("UPPER", "2")
    select("OBSERVABLE", 0)
    absorbed = calculate(True)
    assert "Lower levels 2   upper levels 2" in absorbed and "Oscillator strength" in absorbed
    main_spectrum("Oscillator strength")
    select("RADIAL_SOLVER", 0)
    set_text("UPPER", "1")
    set_text("RANGE", "1.5, 6, 130")
    assert "lower Dense, upper Davidson-Liu" in read(control("SOLVER_PREVIEW"))
    split = calculate()
    assert "Lower radial eigensolver Dense" in split and "Upper radial eigensolver Davidson-Liu" in split
    assert "DVR lower Dense, upper Davidson-Liu" in read(control("STATUS"))
    # Editing the next request must leave the solved status untouched.
    select("RADIAL_SOLVER", 1)
    assert "130 points, Dense" in read(control("SOLVER_PREVIEW"))
    assert "DVR lower Dense, upper Davidson-Liu" in read(control("STATUS"))
    assert "Radial eigensolver Dense" in calculate(True)
    assert "DVR Dense" in read(control("STATUS"))
    print("LiH radial emission and linked main chart absorption replot passed")

    select("TASK", 10)
    assert not ui.IsWindowVisible(control("RADIAL_SOLVER"))
    assert not ui.IsWindowVisible(control("SOLVER_PREVIEW"))
    saved_xyz = read(control("XYZ"))
    set_text("XYZ", "3\r\nH2O\r\nO 0 0 0\r\nH 1.4 1.1 0\r\nH -1.4 1.1 0")
    assert not any(ui.IsWindowVisible(control(item)) for item in ("ROTOR_MODEL", "SPIN_WEIGHTS", "ROTATE"))
    assert ui.IsWindowEnabled(control("IR_UNITS"))
    select("METHOD", 1)
    assert ui.IsWindowEnabled(control("DIPOLE_MODEL")) and send(control("DIPOLE_MODEL"), 0x146) == 4
    assert edit_anharmonic(cancel=True)["NUMERICAL"] == 1
    select("METHOD", 0)
    assert all(send(control(item), 0x147) == 2 for item in ("GRAD", "HESS", "DIPOLE"))
    set_text("TEMP", "0")
    # Three modes and 16 total quanta exceed the VPT2 limit of 600 basis states.
    # The field should survive, allowing a smaller basis without repeating SCF.
    defaults = edit_anharmonic({"MODES": "1, 2, 3", "BASIS": "16", "RESONANCE": "90"})
    assert defaults["SOLVER"] == 0 and not defaults["MODES"] and float(defaults["STEP"]) == .1
    assert defaults["ALGORITHM"] == 0 and defaults["MAX_STATES"] == "0"
    assert (defaults["BASIS"], defaults["FINAL"], defaults["POPULATED"]) == ("4", "2", "1")
    assert not defaults["EXTRAP"] and not defaults["NUMERICAL"]
    assert "Saved anharmonic force field" in calculate(timeout=120)
    assert not ui.IsWindowEnabled(control("SHOW_MAIN"))
    edit_anharmonic({"BASIS": "4"})
    anh = calculate(True)
    for label in ("Anharmonic IR", "VPT2", "Fundamental", "Overtone", "Combination", "IR intensity (relative)"):
        assert label in anh, (label, anh)
    assert "Hot band" not in anh
    show_main("Anharmonic IR (VPT2)")
    set_text("TEMP", "1500")
    assert "Hot band" in calculate(True)
    select("IR_UNITS", 1)
    edit_anharmonic({"FINAL": "3", "POPULATED": "2"}, solver=1, hint="35 basis states. Dense for all levels")
    assert "35 basis states. Dense for all levels" in read(control("SOLVER_PREVIEW"))
    vci = calculate(True)
    assert "VCI" in vci and "Hot band" in vci and "IR intensity (km/mol)" in vci
    assert "VCI eigensolver Dense" in vci and "Partial VCI spectrum" not in vci
    main_spectrum("Anharmonic IR (VCI)")
    for key, invalid, warning in (("POPULATED", "3", "populated < final"),
                                  ("FINAL", "5", "final <= basis"),
                                  ("STEP", "0", "between 0.01 and 0.5"),
                                  ("MAX_STATES", "601", "Enter 2 to 600"),
                                  ("MODES", "1, 1", "distinct")):
        edit_anharmonic({key: invalid}, cancel=True, hint=warning)
    edit_anharmonic({"MODES": "", "MAX_STATES": "10"}, cancel=True, hint="Automatic uses Davidson-Liu from 128")
    edit_anharmonic({"MODES": "1,2,3,4,5,6,7,8", "BASIS": "16", "MAX_STATES": "10"},
                    hint="Over 20,000 basis states")
    assert "Over 20,000 basis states" in read(control("SOLVER_PREVIEW"))
    edit_anharmonic({"MODES": "1,2,3", "BASIS": "4", "MAX_STATES": "0"}, hint="Dense for all levels")
    edit_anharmonic({"BASIS": "10", "MAX_STATES": "10"}, cancel=True, hint="286 basis states. Davidson-Liu")
    edit_anharmonic({"BASIS": "14", "MAX_STATES": "10"}, algorithm=1, cancel=True,
                    hint="680 basis states. Choose Automatic or Davidson-Liu")
    edit_anharmonic(algorithm=2, cancel=True, hint="35 basis states. Dense for all levels")
    edit_anharmonic({"MAX_STATES": "8"}, algorithm=2, hint="35 basis states. Davidson-Liu")
    partial = calculate(True)
    assert "VCI eigensolver Davidson-Liu" in partial and "Partial VCI spectrum" in partial
    assert "Partial VCI, 8/35 levels" in read(control("STATUS"))
    assert "Estimated omitted population" in read(control("STATUS"))
    status = control("STATUS")
    assert send(status, 0xBA) >= 2  # EM_GETLINECOUNT, wrapped status text
    if send(status, 0xBA) > 2:
        send(status, 0xB6, 0, 1)  # EM_LINESCROLL
        assert send(status, 0xCE) > 0  # EM_GETFIRSTVISIBLELINE
    main_spectrum("Lowest 8 levels")
    send(ui.GetDlgItem(dialog, 2), CLICK)
    wait(lambda: dialog not in windows(process), "closing anharmonic IR", 5)
    dialog = open_dialog()
    assert send(control("TASK"), 0x147) == 10 and send(control("IR_UNITS"), 0x147) == 1
    assert "35 basis states. Davidson-Liu" in read(control("SOLVER_PREVIEW"))
    assert float(read(control("TEMP"))) == 1500
    restored = edit_anharmonic({"MODES": "2"}, solver=0, cancel=True)
    assert restored["SOLVER"] == 1 and restored["MODES"] == "1, 2, 3" and float(restored["RESONANCE"]) == 90
    assert restored["ALGORITHM"] == 2 and restored["MAX_STATES"] == "8"
    assert restored["FINAL"] == "3" and restored["POPULATED"] == "2"
    assert "Partial VCI spectrum" in calculate(True)
    # For 20 of 165 states, the former one-eighth rule chose Davidson-Liu.
    edit_anharmonic({"BASIS": "8", "MAX_STATES": "20"}, algorithm=0, hint="165 basis states. Dense")
    assert "Automatic switches at 240 states" in read(control("SOLVER_PREVIEW"))
    medium = calculate(True)
    assert "VCI eigensolver Dense" in medium and "levels returned 20 of 165" in medium
    edit_anharmonic({"BASIS": "14", "MAX_STATES": "8"}, algorithm=0, hint="680 basis states. Davidson-Liu")
    extended = calculate(True)
    assert "VCI eigensolver Davidson-Liu" in extended and "levels returned 8 of 680" in extended
    edit_anharmonic({"BASIS": "4", "MAX_STATES": "0"}, algorithm=1)
    assert calculate(True) == vci
    select("METHOD", 4)  # FCI, ground state only
    assert not ui.IsWindowEnabled(control("ROOT")) and not ui.IsWindowEnabled(control("REPLOT"))
    select("METHOD", 0)
    assert ui.IsWindowEnabled(control("REPLOT"))
    set_text("MASSES", "15.994915, 1.007825, 2.014102")
    assert not ui.IsWindowEnabled(control("REPLOT"))
    set_text("MASSES", "")
    assert ui.IsWindowEnabled(control("REPLOT"))
    for key, changed in (("MODES", "1, 3"), ("STEP", "0.2")):
        edit_anharmonic({key: changed})
        assert not ui.IsWindowEnabled(control("REPLOT"))
        edit_anharmonic({key: restored[key]})
        assert ui.IsWindowEnabled(control("REPLOT"))
    for key in ("EXTRAP", "NUMERICAL"):
        edit_anharmonic(toggle=key)
        assert not ui.IsWindowEnabled(control("REPLOT"))
        assert edit_anharmonic(toggle=key)[key] == 1
    select("IR_UNITS", 0)
    set_text("TEMP", "0")
    edit_anharmonic({"FINAL": "2", "POPULATED": "1"}, solver=0)
    assert calculate(True) == anh
    # Calculation must project out translations and rotations before
    # the number of automatically selected modes is known for Replot.
    edit_anharmonic({"MODES": "", "BASIS": "8", "MAX_STATES": "20"}, solver=1,
                    algorithm=0, hint="Automatic uses Davidson-Liu from 240")
    assert "Automatic uses Davidson-Liu from 240" in read(control("SOLVER_PREVIEW"))
    assert "VCI eigensolver Dense" in calculate(timeout=120)
    preview = read(control("SOLVER_PREVIEW"))
    assert "Replot VCI" in preview and "165 basis states. Dense" in preview
    set_text("MASSES", "15.994915, 1.007825, 2.014102")
    assert "Replot" not in read(control("SOLVER_PREVIEW"))
    set_text("MASSES", "")
    assert read(control("SOLVER_PREVIEW")) == preview
    print("Water anharmonic IR, force field recovery, VPT2, hot bands, VCI and persistence passed")

    select("TASK", 3)
    assert not ui.IsWindowVisible(control("ANH_MODEL"))
    assert send(control("METHOD"), 0x146) == 7
    send(control("ROTATE"), CLICK)
    set_text("TEMP", "0")
    set_text("SPIN_WEIGHTS", "0, 1")
    water = calculate()
    assert "C2 exchange about axis b" in water and "   R   1," in water and "   R   0," not in water
    select("METHOD", 4)  # CI roots, including excited states, are valid for harmonic IR.
    assert ui.IsWindowEnabled(control("ROOT")) and not ui.IsWindowEnabled(control("REPLOT"))
    select("METHOD", 0)
    send(control("SCALAR"), CLICK)
    assert not ui.IsWindowEnabled(control("REPLOT"))
    send(control("SCALAR"), CLICK)
    assert ui.IsWindowEnabled(control("REPLOT"))
    set_text("SPIN_WEIGHTS", "1, 3")
    water = calculate(True)
    assert "(symmetric, antisymmetric) 1, 3" in water and "   R   0," in water
    edit_rotor({"UPPER": "27, 14, 9", "UPPER_D": "0.0004", "MAX_J": "2"})
    top = calculate(True)
    assert "Effective rotor" in top and "C2 exchange about axis b" in top
    assert "Maximum lower J 2" in top and "D 0.0004" in top
    # Check round-trip editing of the signed bend and Coriolis parameters
    # without applying either to this asymmetric top.
    edit_rotor({"Q": "-0.012"}, reset=True)
    assert float(edit_rotor({"ZETA": "0.15"}, reset=True)["Q"]) == -0.012
    assert float(edit_rotor(reset=True)["ZETA"]) == 0.15
    assert calculate(True) == water
    set_text("SPIN_WEIGHTS", "1, 1")
    set_text("MASSES", "15.994915, 1.007825, 2.014102")
    assert "No unique supported C2 exchange" in calculate(True)
    send(control("ROTATE"), CLICK)
    set_text("XYZ", saved_xyz)
    set_text("MASSES", "")
    print("Water exchange weights, lowest allowed state and HDO mass replot passed")
    report = calculate()
    assert "Minimum verified" in report and "Line centers" in report
    show_main("IR intensity (relative)")
    assert ui.IsWindowEnabled(control("IR_UNITS")) and send(control("IR_UNITS"), 0x147) == 0
    select("IR_UNITS", 1)
    absolute = calculate(True)
    assert "IR intensity (km/mol)" in absolute
    main_spectrum("IR intensity (km/mol)")
    select("IR_UNITS", 0)
    assert calculate(True) == report
    assert not ui.IsWindowEnabled(control("SPIN_WEIGHTS"))
    assert not ui.IsWindowEnabled(control("ROTOR_MODEL"))
    send(control("ROTATE"), CLICK)
    assert ui.IsWindowEnabled(control("SPIN_WEIGHTS"))
    set_text("TEMP", "295")
    select("PROFILE", 1)
    rotated = calculate(True)
    assert "Rigid rotor" in rotated and "   P   1," in rotated and "   R   0," in rotated
    set_text("SPIN_WEIGHTS", "1, 0")
    even = calculate(True)
    assert "   P   1," not in even and "   R   0," in even and "   R   2," in even
    set_text("SPIN_WEIGHTS", "1, 1")
    assert calculate(True) == rotated
    select("IR_UNITS", 1)
    absolute_rotor = calculate(True)
    assert "IR intensity (km/mol)" in absolute_rotor
    # The same R(0) component must have the same frequency and carry its
    # share of the integrated intensity after switching units.
    def r0(text):
        line = next(row for row in text.splitlines() if "   R   0," in row)
        return tuple(map(float, line.split()[4:6]))
    pos, weight = r0(rotated)
    pos_km, weight_km = r0(absolute_rotor)
    assert pos_km == pos and weight > 0
    assert math.isclose(weight_km / weight, math.pi * 6.02214076e23 * 2.8179403205e-15 / 3000, rel_tol=1.e-9)
    main_spectrum("IR intensity (km/mol)")
    send(ui.GetDlgItem(dialog, 2), CLICK)
    wait(lambda: dialog not in windows(process), "closing the absolute IR result", 5)
    dialog = open_dialog()
    assert send(control("IR_UNITS"), 0x147) == 1
    assert calculate(True) == absolute_rotor
    assert "Rigid rotor" in read(control("ROTOR_STATUS"))
    edits = {"LOWER": "7", "LOWER_D": "0.0001", "UPPER": "6.5", "UPPER_D": "0.0004",
             "MAX_J": "3", "MODES": "1 | 6 | 0.0002 | 0 | 0"}
    assert not any(edit_rotor(edits).values())
    assert "Custom" in read(control("ROTOR_STATUS"))
    custom = calculate(True)
    assert "Effective rotor" in custom and "   R   3," in custom and "   R   4," not in custom
    # R(0) - P(1) = 2(B' + B'') - 4(D' + D''). The override for
    # mode 1 takes precedence over the shared upper constants.
    p1 = next(row for row in custom.splitlines() if "   P   1," in row)
    assert math.isclose(r0(custom)[0] - float(p1.split()[4]), 26 - 0.0012, abs_tol=1.e-6)
    assert r0(custom)[0] != pos_km
    send(ui.GetDlgItem(dialog, 2), CLICK)
    wait(lambda: dialog not in windows(process), "closing the custom rotor result", 5)
    dialog = open_dialog()
    restored = edit_rotor(reset=True, cancel=True)
    assert restored["MAX_J"] == "3" and float(restored["LOWER"]) == 7 and "1 | 6 |" in restored["MODES"]
    assert calculate(True) == custom
    edit_rotor(reset=True)
    assert calculate(True) == absolute_rotor
    print("State-dependent rotational constants, distortion, mode overrides, persistence and rigid reset passed")
    select("IR_UNITS", 0)
    assert calculate(True) == rotated
    main_spectrum("IR intensity (relative)")
    assert has_spectrum_pixels(frame)
    send(control("APPLY"), CLICK)
    assert "Bohr" in read(control("XYZ"))
    print("LiH optimization, relative and km/mol IR, chart, rotor replot and final XYZ passed")

    select("TASK", 5)
    assert read(control("QUANTA_LABEL")) == "Quanta per mode"
    assert read(control("QUANTA")) == "6"
    set_text("WIDTH", "100")
    send(control("MIX"), CLICK)
    assert read(control("QUANTA_LABEL")) == "Total quanta"
    relaxed = calculate()
    assert "Franck-Condon factors" in relaxed and "0-0 " in relaxed
    assert "Quantum cutoff 6 total" in relaxed and "Retained probability" in relaxed
    assert "Vertical relaxation estimate" in relaxed and "Band comparison" in relaxed
    assert "Peak-to-peak Stokes shift" in relaxed
    show_main("Photons/s")
    send(control("MIX"), CLICK)
    assert read(control("QUANTA_LABEL")) == "Quanta per mode"
    assert not ui.IsWindowEnabled(control("REPLOT"))
    send(control("MIX"), CLICK)
    assert ui.IsWindowEnabled(control("REPLOT"))
    set_text("QUANTA", "12")
    select("OBSERVABLE", 0)
    absorption = calculate(True)
    assert "Quantum cutoff 12 total" in absorption and "Oscillator strength" in absorption
    assert "Franck-Condon factors for absorption from v=0" in absorption
    absorption_title = main_spectrum("Oscillator strength")
    assert_export(absorption)
    # Over the mixed-mode state limit, replot must keep the previous full result.
    set_text("QUANTA", "513")
    rejected_request()
    assert read(control("RESULT")) == absorption
    assert read(frame) == absorption_title
    assert send(control("SHOW_MAIN"), GETCHECK) == 1
    set_text("QUANTA", "12")
    select("OBSERVABLE", 1)
    set_text("MASSES", "7.016, 2.014")
    isotope = calculate(True)
    assert "Franck-Condon factors" in isotope and isotope != relaxed
    main_spectrum("Photons/s")
    set_text("MASSES", "")
    print("LiH paired bands, Stokes shift, export, cutoff rejection and isotope replot passed")

    select("TASK", 4)
    assert ui.IsWindowVisible(control("CIS_SOLVER"))
    assert ui.IsWindowVisible(control("POPULATIONS")) and ui.IsWindowEnabled(control("POPULATIONS"))
    assert "per spin" in read(control("HELP")) and "dense" in read(control("HELP"))
    assert "space size and roots per spin" in read(control("MODEL_HELP"))
    mixed = calculate()
    assert "Breit-Pauli" in mixed and "Parent weights" in mixed
    for spin in ("singlet", "triplet"):
        assert f"CIS {spin} eigensolver Dense" in mixed
    mixed_title = show_main("Oscillator strength")
    set_text("ZEFF", "2, 1")
    assert not ui.IsWindowEnabled(control("REPLOT"))
    set_text("ZEFF", "")
    assert ui.IsWindowEnabled(control("REPLOT"))
    set_text("POPULATIONS", "1")
    rejected_request()
    set_text("POPULATIONS", "")
    assert calculate(True) == mixed
    source_xyz = read(control("XYZ"))
    select("TASK", 3)
    assert not ui.IsWindowVisible(control("POPULATIONS"))
    set_text("POPULATIONS", "hidden")
    assert calculate(True) == mixed and read(frame) == mixed_title
    set_text("POPULATIONS", "")
    print("LiH CIS spin-orbit interaction passed")
    select("TASK", 1)
    select("METHOD", 0)
    select("HESS", 3)
    send(ui.GetDlgItem(dialog, 1), CLICK)
    send(ui.GetDlgItem(dialog, 2), CLICK)
    wait(lambda: read(control("STATUS")).startswith("Cancelled"), "cancellation")
    assert read(control("RESULT")) == mixed
    assert read(frame) == mixed_title
    send(ui.GetDlgItem(dialog, 2), CLICK)
    wait(lambda: dialog not in windows(process), "dialog closing", 5)
    assert read(frame) == mixed_title
    dialog = open_dialog()
    assert read(control("RESULT")) == mixed
    assert read(control("XYZ")) == source_xyz
    assert send(control("SHOW_MAIN"), GETCHECK) == 1
    for field, selected in [("TASK", 4), ("METHOD", 4), ("BASIS", 0), ("SCF", 1), ("UNIT", 1)]:
        assert send(control(field), 0x147) == selected, field  # CB_GETCURSEL
    print("Cancellation and reopening preserve the previous result and inputs")

    # Compute only the lowest two singlets and triplets, using the same CIS
    # solver selection for both spin blocks.
    set_text("XYZ", "3\r\nH2O\r\nO 0 0 0\r\nH 1.4 1.1 0\r\nH -1.4 1.1 0")
    set_text("SPIN_A", "5")
    set_text("SPIN_B", "5")
    set_text("ROOT", "2")
    assert not ui.IsWindowEnabled(control("REPLOT"))
    select("CIS_SOLVER", 2)
    assert not ui.IsWindowEnabled(control("REPLOT"))
    # A bad population list invalidates only the spectrum. Recover the
    # computed singlet and triplet parents without repeating the solve.
    set_text("ZEFF", "7, 1, 1")
    set_text("SOURCE", "GUI regression")
    set_text("POPULATIONS", "1")
    assert "Saved spin-orbit calculation" in calculate()
    assert not ui.IsWindowEnabled(control("SHOW_MAIN"))
    set_text("POPULATIONS", "")
    water_soc = calculate(True)
    assert "GUI regression" in water_soc
    set_text("SOURCE", "changed provenance")
    assert not ui.IsWindowEnabled(control("REPLOT"))
    set_text("SOURCE", "GUI regression")
    assert ui.IsWindowEnabled(control("REPLOT"))
    for spin in ("singlet", "triplet"):
        assert f"CIS {spin} eigensolver Davidson-Liu" in water_soc
    select("METHOD", 6)
    assert not ui.IsWindowVisible(control("CIS_SOLVER")) and not ui.IsWindowEnabled(control("REPLOT"))
    send(ui.GetDlgItem(dialog, 2), CLICK)
    wait(lambda: dialog not in windows(process), "closing the CIS SOC result", 5)
    dialog = open_dialog()
    assert send(control("CIS_SOLVER"), 0x147) == 2 and read(control("ROOT")) == "2"
    assert read(control("RESULT")) == water_soc
    select("CIS_SOLVER", 1)
    assert not ui.IsWindowEnabled(control("REPLOT"))
    select("CIS_SOLVER", 2)
    assert calculate(True) == water_soc
    set_text("ZEFF", "")
    set_text("SOURCE", "")
    print("CIS singlet and triplet Davidson-Liu SOC calculations passed")

    select("BASIS", 0)
    select("SCF", 2)
    set_text("XYZ", "1\r\nNa\r\nNa 0 0 0")
    set_text("SPIN_A", "6")
    set_text("SPIN_B", "5")
    select("TASK", 4)
    select("METHOD", 6)
    assert not ui.IsWindowVisible(control("CIS_SOLVER"))
    set_text("ROOT", "4")
    setup_ci("1,2,3,4,5", "6,7,8,9")
    sodium = calculate()
    levels = sodium.split("population\r\n", 1)[1].split("Spin-free parent", 1)[0].splitlines()
    assert len(levels) == 8
    interval = float(levels[4].split()[2]) - float(levels[2].split()[2])
    assert abs(interval - 447.294) < 0.001
    print("Na CASCI spin-orbit splitting and active space passed")
    send(ui.GetDlgItem(dialog, 2), CLICK)
    wait(lambda: dialog not in windows(process), "dialog closing", 5)
    dialog = open_dialog()
    assert read(control("ROOT")) == "4"
    assert calculate() == sodium
    print("Reopened Na calculation reproduces the saved CASCI spectrum")

    # Reuse the converged triplet geometry so this also exercises the numerical
    # minimum check with few optimization steps in an interactive session.
    select("SCF", 1)
    select("PROFILE", 0)
    set_text("XYZ", "3\r\nBH2+\r\nB 0 0 0.41660957103\r\nH 0 1.61258903838 -1.5083047855\r\n"
             "H 0 -1.61258903838 -1.5083047855")
    set_text("SPIN_A", "3")
    set_text("SPIN_B", "3")
    select("TASK", 8)
    assert not ui.IsWindowVisible(control("CIS_SOLVER"))
    assert read(control("ROOT")) == "8"
    assert send(control("METHOD"), 0x146) == 2  # CB_GETCOUNT, FCI or CASCI
    assert send(control("METHOD"), 0x147) == 1
    assert send(control("OBSERVABLE"), 0x146) == 2  # photon rate or radiant power
    assert send(control("OBSERVABLE"), 0x147) == 0
    assert not ui.IsWindowEnabled(control("GRAD")) and send(control("GRAD"), 0x147) == 1
    setup_ci("1", "2,3,4,5,6,7")
    vertical = calculate(timeout=120)
    assert "Vertical phosphorescence" in vertical and "Relaxed T1 geometry" in vertical
    show_main("Photons/s")
    rate = r"totals after energy filtering\s+photons/s\s+([0-9.eE+-]+)"
    assert math.isclose(float(re.search(rate, vertical)[1]), .139476, rel_tol=1.e-3)
    mixed_levels = vertical.split("population  emitter", 1)[1].split("Upper ->", 1)[0].strip().splitlines()
    assert len([line for line in mixed_levels if line.strip().endswith("yes")]) == 3
    set_text("POPULATIONS", ",".join(["1"] + ["0"] * (len(mixed_levels)-1)))
    assert float(re.search(rate, calculate(True))[1]) == 0.
    main_spectrum("No visible intensity")
    assert not has_spectrum_pixels(frame)
    set_text("POPULATIONS", "")
    select("OBSERVABLE", 1)
    assert "Radiated power" in calculate(True)
    main_spectrum("Radiated power")
    assert has_spectrum_pixels(frame)
    send(control("APPLY"), CLICK)
    assert read(control("XYZ")).startswith("3\r\nBohr")
    assert read(control("SPIN_A")) == read(control("SPIN_B")) == "3"
    select("TASK", 9)
    assert not ui.IsWindowEnabled(control("MIX")) and send(control("MIX"), GETCHECK) == 1
    assert read(control("QUANTA_LABEL")) == "Total quanta"
    print("BH2+ relaxed triplet SOC and power replot passed")
    set_text("XYZ", "3\r\nSiH2\r\nSi 0 0 0\r\nH 0 2.45 -1.42\r\nH 0 -2.45 -1.42")
    set_text("SPIN_A", "8")
    set_text("SPIN_B", "8")
    set_text("QUANTA", "6")
    setup_ci("1,2,3,4,5,6", "7,8,9,10,11")
    vibronic = calculate(timeout=180)
    assert "Vibronic phosphorescence" in vibronic and "S0 geometry" in vibronic
    assert "low Franck-Condon coverage" in vibronic
    show_main("Photons/s")
    set_text("QUANTA", "12")
    resolved = calculate(True)
    assert "low Franck-Condon coverage" not in resolved
    assert math.isclose(float(re.search(rate, resolved)[1]), 19.1669, rel_tol=1.e-3)
    send(ui.GetDlgItem(dialog, 2), CLICK)
    wait(lambda: dialog not in windows(process), "dialog closing", 5)
    dialog = open_dialog("ID_COMPUTATION_REPLOT_PROPERTIES")
    assert send(control("TASK"), 0x147) == 9 and send(control("METHOD"), 0x147) == 1
    assert read(control("QUANTA")) == "12" and send(control("OBSERVABLE"), 0x147) == 0
    main_spectrum("Photons/s")
    assert calculate(True) == resolved
    # The saved link survives closing the dialog and follows a later replot.
    select("OBSERVABLE", 1)
    assert "Radiated power" in calculate(True)
    main_spectrum("Radiated power")
    send(control("SHOW_MAIN"), CLICK)
    wait(lambda: read(frame) == original_title, "ordinary chart after multiple spectra", 5)
    print("SiH2 vibronic phosphorescence, cutoff and reopened main chart replot passed")
    send(ui.GetDlgItem(dialog, 2), CLICK)
    ui.PostMessageW(frame, CLOSE, 0, 0)
    assert process.wait(timeout=10) == 0


if __name__ == "__main__":
    # The hydrogen smoke test uses four extra layers in this separate test profile.
    with winreg.CreateKey(winreg.HKEY_CURRENT_USER, r"Software\Free App\GUI tests\Hartree Fock\options") as key:
        winreg.SetValueEx(key, "DiffuseLayers", 0, winreg.REG_DWORD, 0)
        winreg.SetValueEx(key, "AngularBasis", 0, winreg.REG_DWORD, 0)
    run_gui(check, env={**os.environ, "HARTREEFOCK_TEST_PROFILE": "1"})
