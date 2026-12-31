"""Exercise the MFC angular basis, gas-cell replot and CO2 preset in a private test instance."""
import ctypes as c
import os
import re
import winreg

from gui_support import (CLICK, CLOSE, COMMAND, GETCHECK, SELECT, exe, ids, main_frame,
                         read, root, run_gui, send, ui, wait, windows)

resources = (root / "HartreeFock/InfraredOptionsResource.h").read_text()
ids.update({k: int(v) for k, v in re.findall(r"#define\s+(\w+)\s+(\d+)", resources)})


def check(process):
    frame = main_frame(process)

    def item(parent, name):
        h = ui.GetDlgItem(parent, ids[name])
        assert h, name
        return h

    def dialog_with(name):
        return wait(lambda: next((h for h in windows(process)
                                  if ui.IsWindowVisible(h) and ui.GetDlgItem(h, ids[name])), None), name)

    def select(parent, name, index):
        h = item(parent, name)
        assert send(h, SELECT, index) == index
        send(parent, COMMAND, ids[name] | 1 << 16, h)

    def put(parent, name, value):
        buf = c.create_unicode_buffer(value)
        send(item(parent, name), 12, 0, c.addressof(buf))

    def options():
        ui.PostMessageW(item(dialog, "IDC_PROP_IR_OPTIONS"), CLICK, 0, 0)
        return dialog_with("IDC_IR_MEASURE")

    def close(h, button):
        send(ui.GetDlgItem(h, button), CLICK)
        wait(lambda: h not in windows(process), "dialog closing")

    def calculate(replot=False):
        button = item(dialog, "IDC_PROP_REPLOT") if replot else ui.GetDlgItem(dialog, 1)
        assert ui.IsWindowEnabled(button)
        send(button, CLICK)
        def finished():
            if process.poll() is not None or not ui.GetDlgItem(dialog, ids["IDC_PROP_STATUS"]):
                process.wait(timeout=5)
                raise RuntimeError(f"Application exited with {process.returncode:#x} during calculation")
            return ui.IsWindowEnabled(button) or read(item(dialog, "IDC_PROP_STATUS")).startswith("Calculation failed")
        wait(finished, "property calculation", 120)
        status = read(item(dialog, "IDC_PROP_STATUS"))
        result = read(item(dialog, "IDC_PROP_RESULT"))
        assert status.startswith("Saved result"), status
        return result

    def computation_options():
        ui.PostMessageW(frame, COMMAND, ids["ID_COMPUTATION_OPTIONS"], 0)
        return wait(lambda: next((h for h in windows(process) if ui.IsWindowVisible(h)
                                  and read(h) == "Options"), None), "options sheet")

    def properties():
        ui.PostMessageW(frame, COMMAND, ids["ID_COMPUTATION_PROPERTIES"], 0)
        h = dialog_with("IDC_PROP_XYZ")
        wait(lambda: read(item(h, "IDC_PROP_STATUS")), "initialization")
        return h

    sheet = computation_options()
    molecule = send(sheet, 0x476)  # PSM_GETCURRENTPAGEHWND
    for mode, label in [(1, "spherical"), (2, "Cartesian")]:
        select(molecule, "IDC_ANGULAR_BASIS", mode)
        assert label in read(item(molecule, "IDC_BASIS_INFO"))
    send(sheet, 0x465, 3)  # PSM_SETCURSEL, Post Hartree-Fock
    assert send(item(send(sheet, 0x476), "IDC_POSTHF_METHOD"), 0x146) == 11
    close(sheet, 2)

    dialog = properties()
    jobs = item(dialog, "IDC_PROP_JOBS")
    assert send(jobs, 0x147) == 0  # default Auto
    requested = min(2, send(jobs, 0x146) - 1)
    select(dialog, "IDC_PROP_JOBS", requested)
    select(dialog, "IDC_PROP_TASK", 0)
    assert send(item(dialog, "IDC_PROP_METHOD"), 0x146) == 8  # supported surface methods
    select(dialog, "IDC_PROP_BASIS", 23)  # aug-cc-pVDZ
    select(dialog, "IDC_PROP_SCF", 1)
    select(dialog, "IDC_PROP_UNIT", 0)
    put(dialog, "IDC_PROP_SPIN_A", "0")
    put(dialog, "IDC_PROP_SPIN_B", "0")
    put(dialog, "IDC_PROP_XYZ", "2\r\nHF\r\nH 0 0 0\r\nF 0 0 0.92")
    for mode, count, label in [(0, 32, "spherical"), (2, 34, "Cartesian"), (1, 32, "spherical")]:
        select(dialog, "IDC_PROP_ANGULAR_BASIS", mode)
        assert label in read(dialog)
        assert f"{count} AOs" in calculate()
    print("Basis file, Cartesian and spherical orbital counts passed")

    # Each new calculation must use the current Auto diffuse option, even
    # though reopening Properties also brings back the previous result.
    for layers, count in [(1, 45), (0, 32)]:
        close(dialog, 2)
        sheet = computation_options()
        send(sheet, 0x465, 0)
        select(send(sheet, 0x476), "IDC_DIFFUSE_LAYERS", layers)
        close(sheet, 1)
        dialog = properties()
        assert read(item(dialog, "IDC_PROP_STATUS")).startswith("Saved result")
        assert ("+ 1 diffuse layer" in read(dialog)) == bool(layers), read(dialog)
        assert not ui.IsWindowEnabled(item(dialog, "IDC_PROP_REPLOT"))
        report = calculate()
        assert f"{count} AOs" in report, report[:250]
        if layers:
            # Unchecking the archive alone should reproduce the preset. An
            # explicit change to either basis selector restores Auto diffuse.
            for name, mode in [("IDC_PROP_BASIS", 23), ("IDC_PROP_ANGULAR_BASIS", 2)]:
                send(item(dialog, "IDC_PROP_CO2_PRESET"), CLICK)
                assert not ui.IsWindowEnabled(item(dialog, name))
                cell = options()
                assert send(item(cell, "IDC_IR_USE_ARCHIVE"), GETCHECK)
                send(item(cell, "IDC_IR_USE_ARCHIVE"), CLICK)
                close(cell, 1)
                # The parent applies the settings after the modal window closes.
                wait(lambda: ui.IsWindowEnabled(item(dialog, name)),
                     f"{name} enabled for a fresh CO2 calculation", 5)
                assert "diffuse layer" not in read(dialog), read(dialog)
                select(dialog, name, mode)
                assert "+ 1 diffuse layer" in read(dialog), read(dialog)
            print("Changing the CO2 preset basis restores Auto diffuse")
    print("Auto diffuse changes after a saved result passed")

    select(dialog, "IDC_PROP_BASIS", 0)
    select(dialog, "IDC_PROP_TASK", 3)  # harmonic IR
    assert "Gas cell" not in calculate()
    print("Harmonic calculation passed")
    select(dialog, "IDC_PROP_PROFILE", 2)  # Lorentzian
    select(dialog, "IDC_PROP_AXIS", 1)
    normal = {"TEMP": "246.75", "WIDTH": "3.25", "FLOOR": "0.001", "MERGE": "0.003"}
    for name, value in normal.items():
        put(dialog, "IDC_PROP_" + name, value)
    cell = options()
    assert not ui.IsWindowEnabled(item(cell, "IDC_IR_CO2_GRID"))
    send(item(cell, "IDC_IR_MEASURE"), CLICK)
    put(cell, "IDC_IR_PRESSURE", "0.7")
    put(cell, "IDC_IR_TEMPERATURE", "309")
    send(item(cell, "IDC_IR_CAPTURE"), CLICK)
    close(cell, 1)
    # A CO2-only width on H-F must be rejected before starting a worker.
    previous = read(item(dialog, "IDC_PROP_RESULT"))
    ui.PostMessageW(ui.GetDlgItem(dialog, 1), CLICK, 0, 0)
    error = wait(lambda: next((h for h in windows(process) if ui.IsWindowVisible(h)
                               and (label := ui.GetDlgItem(h, 65535))
                               and "Calculated CO2 widths" in read(label)), None),
                 "CO2 width validation")
    assert not ui.IsWindowVisible(item(dialog, "IDC_PROP_PROGRESS"))
    assert read(item(dialog, "IDC_PROP_RESULT")) == previous
    ui.PostMessageW(error, CLOSE, 0, 0)
    wait(lambda: error not in windows(process), "closing CO2 width warning")
    cell = options()
    send(item(cell, "IDC_IR_CAPTURE"), CLICK)
    close(cell, 1)
    first = calculate(True)
    assert "309 K" in first and "0.7 bar" in first and "Gas cell, Absorbed fraction" in first
    cell = options()
    put(cell, "IDC_IR_PRESSURE", "1.5")
    select(cell, "IDC_IR_OUTPUT", 1)
    close(cell, 1)
    updated = calculate(True)
    assert "1.5 bar" in updated and "Gas cell, Transmission" in updated
    for fresh in (False, True):
        if fresh:
            assert "Gas cell, Transmission" in calculate()
        close(dialog, 2)
        dialog = properties()
        assert send(item(dialog, "IDC_PROP_PROFILE"), 0x147) == 2
        assert send(item(dialog, "IDC_PROP_AXIS"), 0x147) == 1
        for name, value in normal.items():
            assert read(item(dialog, "IDC_PROP_" + name)) == value, name
    print("Early CO2 width validation and preservation of ordinary plot controls passed")
    select(dialog, "IDC_PROP_ANGULAR_BASIS", 2)
    assert not ui.IsWindowEnabled(item(dialog, "IDC_PROP_REPLOT"))
    print("Pressure, temperature, signal and display-only replot passed")

    # Keep the electronic scan on the bound part of the H-F potential.
    select(dialog, "IDC_PROP_TASK", 6)
    put(dialog, "IDC_PROP_RANGE", "1.1, 3.2, 71")
    assert "Gas cell, Transmission" in calculate()
    cell = options()
    send(item(cell, "IDC_IR_MEASURE"), CLICK)
    close(cell, 1)
    wait(lambda: ui.IsWindowVisible(item(dialog, "IDC_PROP_IR_UNITS")),
         "IR units visible after turning off gas measurement", 5)
    select(dialog, "IDC_PROP_IR_UNITS", 1)
    assert "Line intensities use km/mol" in calculate(True)
    print("Radial gas-cell and absolute intensity replot passed")

    # Exercise the shipped preset. Never start the reference electronic grid.
    send(item(dialog, "IDC_PROP_CO2_PRESET"), CLICK)
    assert not ui.IsWindowEnabled(item(dialog, "IDC_PROP_PRECONDITION"))
    for name, expected in [("TASK", 10), ("METHOD", 1), ("BASIS", 28),
                           ("ANGULAR_BASIS", 1), ("DIPOLE_MODEL", 3)]:
        assert send(item(dialog, "IDC_PROP_" + name), 0x147) == expected
    assert send(item(dialog, "IDC_PROP_ROTATE"), GETCHECK)
    assert "VCI" in read(item(dialog, "IDC_PROP_ANH_STATUS"))
    cell = options()
    for name in ("MEASURE", "CO2_GRID", "NATURAL", "CAPTURE"):
        assert send(item(cell, "IDC_IR_" + name), GETCHECK)
    widths = item(cell, "IDC_IR_STATE_WIDTHS")
    mixing = item(cell, "IDC_IR_LINE_MIXING")
    nitrogen = item(cell, "IDC_IR_NITROGEN")
    assert not send(widths, GETCHECK)
    assert not ui.IsWindowEnabled(mixing) and not ui.IsWindowEnabled(nitrogen)
    send(widths, CLICK)
    assert ui.IsWindowEnabled(mixing) and ui.IsWindowEnabled(nitrogen)
    send(mixing, CLICK)
    send(nitrogen, CLICK)
    send(widths, CLICK)
    assert not send(mixing, GETCHECK) and not ui.IsWindowEnabled(mixing)
    assert not send(nitrogen, GETCHECK) and not ui.IsWindowEnabled(nitrogen)
    assert send(item(cell, "IDC_IR_CORRECTION"), 0x147) == 24  # MP2 only, then catalog entries
    assert float(read(item(cell, "IDC_IR_PATH"))) == 30.28
    assert float(read(item(cell, "IDC_IR_SPACING"))) == .24
    saved = bool(send(item(cell, "IDC_IR_USE_ARCHIVE"), GETCHECK))
    folder = exe.parent / "examples/co2/spherical"
    assert all((folder / f).is_file() for f in ["mp2.field", "delta.field"]), f"Missing CO2 fields in {folder}"
    assert saved, "CO2 preset did not select the packaged fields"
    close(cell, 1)
    result = calculate()
    assert "Natural CO2" in result and "Gas cell" in result
    assert "spherical aug-cc-pvtz" in result and "spherical aug-cc-pvdz" in result
    assert "Doppler + Lorentz HWHM" in result and "Line mixing on" not in result
    cell = options()
    send(item(cell, "IDC_IR_STATE_WIDTHS"), CLICK)
    close(cell, 1)
    widths_only = calculate(True)
    assert "J-dependent CO2 HWHM" in widths_only and "Line mixing off" in widths_only
    cell = options()
    send(item(cell, "IDC_IR_LINE_MIXING"), CLICK)
    close(cell, 1)
    mixed = calculate(True)
    assert "Line mixing on" in mixed and "J-dependent CO2 HWHM" in mixed
    print("CO2 width and line mixing replots passed")
    for enable in (True, False):
        ui.PostMessageW(item(dialog, "IDC_PROP_ANH_MODEL"), CLICK, 0, 0)
        model = dialog_with("IDC_ANH_COUPLED")
        send(item(model, "IDC_ANH_COUPLED"), CLICK)
        close(model, 1)
        wait(lambda: ("Coupled" in read(item(dialog, "IDC_PROP_ANH_STATUS"))) == enable,
             "coupling selection restored")
        if enable:
            coupled = calculate(True)
            assert "Coupled VCI rotation, 495 states" in coupled and "rotational Coriolis on" in coupled, coupled[:1100]
            assert "Natural CO2" in coupled and "Line mixing on" in coupled
    print("Natural CO2 coupled rotor with line mixing passed")
    put(dialog, "IDC_PROP_WINDOW", "580, 770")
    cell = options()
    send(item(cell, "IDC_IR_NITROGEN"), CLICK)
    put(cell, "IDC_IR_FRACTION", "0.01")
    put(cell, "IDC_IR_TEMPERATURE", "213")
    put(cell, "IDC_IR_PRESSURE", "0.2002182")
    put(cell, "IDC_IR_PATH", "4970")
    select(cell, "IDC_IR_INSTRUMENT", 0)
    put(cell, "IDC_IR_RESOLUTION", "2.67")
    close(cell, 1)
    diluted = calculate(True)
    assert "N2 balance gas, mole fraction 0.99" in diluted and "Line mixing on" in diluted
    assert "213 K" in diluted and "4970 mm" in diluted and "Gaussian, FWHM 2.67" in diluted
    print("CO2 in nitrogen replot passed")
    send(item(dialog, "IDC_PROP_SHOW_MAIN"), CLICK)
    assert "Natural CO2" in read(frame)
    close(dialog, 2)
    ui.PostMessageW(frame, COMMAND, ids["ID_COMPUTATION_REPLOT_PROPERTIES"], 0)
    dialog = dialog_with("IDC_PROP_XYZ")
    wait(lambda: ui.IsWindowEnabled(item(dialog, "IDC_PROP_REPLOT")), "available saved result")
    assert send(item(dialog, "IDC_PROP_JOBS"), 0x147) == requested
    cell = options()
    assert float(read(item(cell, "IDC_IR_PRESSURE"))) == .2002182
    assert float(read(item(cell, "IDC_IR_FRACTION"))) == .01
    assert send(item(cell, "IDC_IR_NITROGEN"), GETCHECK)
    assert send(item(cell, "IDC_IR_USE_ARCHIVE"), GETCHECK)
    assert send(item(cell, "IDC_IR_STATE_WIDTHS"), GETCHECK)
    assert send(item(cell, "IDC_IR_LINE_MIXING"), GETCHECK)
    send(item(cell, "IDC_IR_USE_ARCHIVE"), CLICK)
    select(cell, "IDC_IR_CORRECTION", 0)  # MP2 only
    close(cell, 1)
    wait(lambda: not ui.IsWindowEnabled(item(dialog, "IDC_PROP_REPLOT")),
         "Replot disabled after switching from saved fields to a fresh grid", 5)
    # A small fresh grid exercises the worker without recomputing the reference study.
    select(dialog, "IDC_PROP_BASIS", 0)
    previous = read(item(dialog, "IDC_PROP_RESULT"))
    send(ui.GetDlgItem(dialog, 1), CLICK)
    assert ui.IsWindowVisible(item(dialog, "IDC_PROP_PROGRESS"))
    assert not ui.IsWindowEnabled(item(dialog, "IDC_PROP_JOBS"))
    details = read(item(dialog, "IDC_PROP_PROGRESS_DETAILS"))
    assert "Elapsed" in details and "previous results" in details
    status = item(dialog, "IDC_PROP_STATUS")
    stage = wait(lambda: read(status) if re.search(r"[1-9]\d* / \d+ +\(\d+%\)", read(status))
                 else None, "nonzero completed CO2 points", 20)
    print("Observed progress", stage, details)
    send(ui.GetDlgItem(dialog, 2), CLICK)
    wait(lambda: read(status).startswith("Cancelled"), "fresh grid cancellation")
    assert read(item(dialog, "IDC_PROP_RESULT")) == previous
    assert not ui.IsWindowVisible(item(dialog, "IDC_PROP_PROGRESS"))
    print("Progress, cancellation, and preserving the previous result passed")
    print("CO2 preset passed with packaged fields")
    close(dialog, 2)
    ui.PostMessageW(frame, CLOSE, 0, 0)
    assert process.wait(timeout=10) == 0


if __name__ == "__main__":
    with winreg.CreateKey(winreg.HKEY_CURRENT_USER, r"Software\Free App\GUI tests\Hartree Fock\options") as key:
        # Use a basis with eligible diffuse shells on the Molecule page too.
        for name, value in {"Atom1": "H", "Atom2": "F", "TwoAtom1": 0, "Basis": 23,
                            "AlphaElectrons": 5, "BetaElectrons": 5,
                            "DiffuseLayers": 0, "AngularBasis": 0}.items():
            winreg.SetValueEx(key, name, 0, winreg.REG_SZ if isinstance(value, str) else winreg.REG_DWORD, value)
    run_gui(check, env={**os.environ, "HARTREEFOCK_TEST_PROFILE": "1"})
