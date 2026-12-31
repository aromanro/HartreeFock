"""Exercise general IR collision settings in a private MFC instance."""
import ctypes as c
import os
import re

from gui_support import (CLICK, CLOSE, COMMAND, GETCHECK, SELECT, ids, main_frame,
                         read, root, run_gui, send, ui, wait, windows)

resources = (root / "HartreeFock/InfraredOptionsResource.h").read_text()
ids.update({k: int(v) for k, v in re.findall(r"#define\s+(\w+)\s+(\d+)", resources)})


def check(process):
    frame = main_frame(process)

    def item(parent, name):
        h = ui.GetDlgItem(parent, ids[name])
        assert h, name
        return h

    def opened(control):
        return wait(lambda: next((h for h in windows(process) if ui.IsWindowVisible(h)
                                  and ui.GetDlgItem(h, ids[control])), None), control)

    def close(h, button):
        send(ui.GetDlgItem(h, button), CLICK)
        wait(lambda: h not in windows(process), "dialog closing")

    def put(handle, value):
        buf = c.create_unicode_buffer(value)
        send(handle, 12, 0, c.addressof(buf))

    ui.PostMessageW(frame, COMMAND, ids["ID_COMPUTATION_PROPERTIES"], 0)
    dialog = opened("IDC_PROP_XYZ")

    def control(name):
        return item(dialog, "IDC_PROP_" + name)

    def select(name, index):
        h = control(name)
        assert send(h, SELECT, index) == index
        send(dialog, COMMAND, ids["IDC_PROP_" + name] | 1 << 16, h)

    def options():
        ui.PostMessageW(control("IR_OPTIONS"), CLICK, 0, 0)
        return opened("IDC_IR_MEASURE")

    def ir(name):
        return item(cell, "IDC_IR_" + name)

    def toggle(name):
        assert ui.IsWindowEnabled(ir(name)), name
        send(ir(name), CLICK)

    def choose(name, index):
        h = ir(name)
        assert ui.IsWindowEnabled(h), name
        assert send(h, SELECT, index) == index
        send(cell, COMMAND, ids["IDC_IR_" + name] | 1 << 16, h)

    def calculate(replot=False):
        button = control("REPLOT") if replot else ui.GetDlgItem(dialog, 1)
        wait(lambda: ui.IsWindowEnabled(button), "calculation available", 5)
        send(button, CLICK)
        wait(lambda: ui.IsWindowEnabled(button) or read(status).startswith("Calculation failed"),
             "molecular IR calculation", 120)
        assert read(status).startswith("Saved result"), read(status)
        report = read(control("RESULT"))
        assert "Adjust settings" not in read(status), report[:600]
        return report

    status = control("STATUS")
    wait(lambda: read(status), "property initialization")
    select("TASK", 3)  # Optimize and compute harmonic IR
    select("METHOD", 0)  # HF
    select("BASIS", 0)  # STO-3G
    select("ANGULAR_BASIS", 1)
    select("SCF", 1)
    select("UNIT", 0)
    put(control("SPIN_A"), "0")
    put(control("SPIN_B"), "0")
    put(control("XYZ"), "2\r\nHF\r\nH 0 0 0\r\nF 0 0 0.92")
    put(control("WINDOW"), "3000, 5500")
    assert "Molecular collisions" not in calculate()

    # A previous ordinary IR calculation lacks the electronic response.
    cell = options()
    toggle("MEASURE")
    toggle("MOLECULAR")
    assert "neutral closed shells" in read(ir("CELL_HINT"))
    assert send(ir("MOMENT_METHOD"), 0x147) == 0
    assert "Auto uses MP2" in read(ir("MOLECULAR_HINT"))
    assert not ui.IsWindowEnabled(ir("MOMENT_BASIS"))
    assert not ui.IsWindowEnabled(ir("WIDTH")) and not ui.IsWindowEnabled(ir("CAPTURE"))
    assert not ui.IsWindowEnabled(ir("MOLECULAR_MIXING"))
    toggle("MOLECULAR_STATE")
    toggle("MOLECULAR_MIXING")
    put(ir("SPACING"), "1")
    put(ir("RESOLUTION"), "3")
    put(ir("TEMPERATURE"), "296")
    put(ir("PRESSURE"), "0.5")
    put(ir("PATH"), "2")
    assert ui.IsWindowEnabled(ir("PARTNER_XYZ")) and not read(ir("PARTNER_XYZ"))
    close(cell, 1)
    wait(lambda: not ui.IsWindowEnabled(control("REPLOT")), "missing collision data blocks Replot")
    assert send(control("ROTATE"), GETCHECK)
    pure = calculate()
    hw = control("HERMAN_WALLIS")
    assert ui.IsWindowVisible(hw) and send(hw, GETCHECK) and "Herman-Wallis on" in pure
    send(hw, CLICK)
    assert "Herman-Wallis off" in calculate(True)
    send(hw, CLICK)
    assert "Herman-Wallis on" in calculate(True)
    for label in ("Molecular collisions", "Auto selected MP2 permanent moments", "TDHF", "C6",
                  "Traceless quadrupole", "State-dependent molecular HWHM", "Line mixing on"):
        assert label in pure, (label, pure[:600])

    cell = options()
    toggle("MOLECULAR_MIXING")
    put(ir("TEMPERATURE"), "310")
    put(ir("PRESSURE"), "0.25")
    close(cell, 1)
    separate = calculate(True)
    assert "Line mixing off" in separate and "310 K" in separate and "0.25 bar" in separate
    cell = options()
    toggle("MOLECULAR_STATE")
    assert not ui.IsWindowEnabled(ir("MOLECULAR_MIXING"))
    close(cell, 1)
    common = calculate(True)
    assert "Molecular collisions" in common and "State-dependent molecular HWHM" not in common
    print("Molecular capture, state widths, mixing and gas-cell replots passed")

    cell = options()
    choose("MOMENT_METHOD", 1)  # RHF
    close(cell, 1)
    wait(lambda: not ui.IsWindowEnabled(control("REPLOT")), "changed moment method blocks Replot")
    assert "RHF permanent moments" in calculate()
    cell = options()
    choose("MOMENT_METHOD", 3)
    choose("MOMENT_BASIS", 0)  # STO-3G
    close(cell, 1)
    composite = calculate()
    assert "MP2 + [CCSD(T) - MP2]" in composite and "moment correction basis   sto3g.txt" in composite
    cell = options()
    assert send(ir("MOMENT_METHOD"), 0x147) == 3 and send(ir("MOMENT_BASIS"), 0x147) == 0
    choose("MOMENT_BASIS", 1)
    close(cell, 1)
    wait(lambda: not ui.IsWindowEnabled(control("REPLOT")), "changed CC basis blocks Replot")
    cell = options()
    choose("MOMENT_BASIS", 0)
    close(cell, 1)
    wait(lambda: ui.IsWindowEnabled(control("REPLOT")), "restored CC basis permits Replot")
    print("RHF and composite moments, correction basis and saved response checks passed")

    # Adding another electronic system needs a new response. Changing
    # partial pressures alone must reuse both responses.
    bath = "2\r\nHydrogen bath\r\nH 0 0 0\r\nH 0 0 0.74"
    cell = options()
    choose("MOMENT_METHOD", 2)  # explicit MP2
    assert not ui.IsWindowEnabled(ir("MOMENT_BASIS"))
    toggle("MOLECULAR_STATE")
    toggle("MOLECULAR_MIXING")
    put(ir("FRACTION"), "0.2")
    put(ir("PARTNER_XYZ"), bath)
    close(cell, 1)
    wait(lambda: not ui.IsWindowEnabled(control("REPLOT")), "new partner blocks Replot")
    mixture = calculate()
    assert "Partner" in mixture and "Line mixing on" in mixture and "MP2 permanent moments" in mixture
    cell = options()
    assert read(ir("PARTNER_XYZ")) == bath
    put(ir("PARTNER_ODD"), "3")
    close(cell, 1)
    spin = calculate(True)
    assert "partner spin weights 1, 3" in spin and spin != mixture
    cell = options()
    put(ir("FRACTION"), "0.4")
    close(cell, 1)
    changed = calculate(True)
    assert "partner spin weights 1, 3" in changed and changed != spin
    cell = options()
    put(ir("PARTNER_XYZ"), bath.replace("0.74", "0.76"))
    close(cell, 1)
    wait(lambda: not ui.IsWindowEnabled(control("REPLOT")), "changed partner blocks Replot")
    cell = options()
    put(ir("PARTNER_XYZ"), bath)
    close(cell, 1)
    wait(lambda: ui.IsWindowEnabled(control("REPLOT")), "restored partner permits Replot")
    print("Hydrogen fluoride with a hydrogen buffer and collision data reuse passed")

    select("TASK", 10)  # all-mode anharmonic IR
    wait(lambda: ui.IsWindowEnabled(control("ROTATE")) and send(control("ROTATE"), GETCHECK),
         "all-mode VCI rotation enabled")
    assert "VCI" in read(control("ANH_STATUS"))
    vci = calculate()
    assert "State-dependent molecular HWHM" in vci and "VCI" in vci
    assert ui.IsWindowVisible(hw) and "Herman-Wallis on" in vci
    for step in (0, 1, 2):
        ui.PostMessageW(control("ANH_MODEL"), CLICK, 0, 0)
        model = opened("IDC_ANH_COUPLED")
        coupled = item(model, "IDC_ANH_COUPLED")
        coriolis = item(model, "IDC_ANH_CORIOLIS")
        assert bool(send(coupled, GETCHECK)) == (step != 0)
        assert bool(ui.IsWindowEnabled(coriolis)) == (step != 0)
        send(coriolis if step == 1 else coupled, CLICK)
        if step == 0:
            put(item(model, "IDC_ANH_COUPLED_J"), "7")
        else:
            assert read(item(model, "IDC_ANH_COUPLED_J")) == "7"
        close(model, 1)
        wait(lambda: bool(ui.IsWindowVisible(hw)) == (step == 2), "rotor controls updated")
        updated = calculate(True)
        assert "State-dependent molecular HWHM" in updated
        if step < 2:
            assert ("rotational Coriolis " + ("off" if step else "on")) in updated
            assert "lower J through 7" in updated and "Herman-Wallis on" not in updated
        else:
            assert "Herman-Wallis on" in updated
    print("Coupled rotation, Coriolis control and fixed-field replot passed")
    send(hw, CLICK)
    assert "Herman-Wallis off" in calculate(True)
    send(hw, CLICK)
    cell = options()
    toggle("MEASURE")
    close(cell, 1)
    wait(lambda: ui.IsWindowVisible(control("IR_UNITS")), "ordinary VCI spectrum")
    ordinary = calculate(True)
    assert "Herman-Wallis on" in ordinary and "VCI rigid-rotor lines" in ordinary
    assert "State-dependent molecular HWHM" not in ordinary
    cell = options()
    toggle("MEASURE")
    close(cell, 1)
    wait(lambda: not ui.IsWindowVisible(control("IR_UNITS")), "gas cell restored")
    select("TASK", 6)  # radial IR
    assert not ui.IsWindowVisible(hw)
    put(control("RANGE"), "0.7, 4.0, 121")
    put(control("LIMITS"), "3, 1, 12")
    radial = calculate()
    assert "State-dependent molecular HWHM" in radial and "Radial DVR" in radial
    for name in ("CO2_PRESET", "H2O_PRESET"):
        send(control(name), CLICK)
        assert not ui.IsWindowVisible(hw)
        cell = options()
        assert send(ir("CO2_GRID"), GETCHECK) and send(ir("CAPTURE"), GETCHECK)
        assert send(ir("USE_ARCHIVE"), GETCHECK) and not send(ir("MOLECULAR"), GETCHECK)
        toggle("MOLECULAR")
        assert not send(ir("CAPTURE"), GETCHECK) and not ui.IsWindowEnabled(ir("CAPTURE"))
        assert send(ir("MOMENT_METHOD"), 0x147) == 0 and send(ir("MOMENT_BASIS"), 0x147) == 23
        assert "Auto uses MP2 + CC correction" in read(ir("MOLECULAR_HINT"))
        # The saved header must take precedence over a stale optical selection.
        toggle("USE_ARCHIVE")
        choose("CORRECTION", 1)  # first basis after MP2 only
        assert send(ir("MOMENT_BASIS"), 0x147) == 0
        toggle("USE_ARCHIVE")
        assert send(ir("MOMENT_BASIS"), 0x147) == 23
        if name == "CO2_PRESET":
            assert send(ir("NATURAL"), GETCHECK)
            close(cell, 2)
            continue
        # Exercise archived H2O optical lines with a small independent
        # collision calculation. Never launch either large electronic grid.
        assert ui.IsWindowEnabled(ir("WATER_COUPLING")) and send(ir("WATER_COUPLING"), GETCHECK)
        choose("MOMENT_METHOD", 1)
        toggle("MOLECULAR_STATE")
        toggle("MOLECULAR_MIXING")
        assert send(ir("USE_ARCHIVE"), GETCHECK)
        close(cell, 1)
        wait(lambda: ui.IsWindowEnabled(control("BASIS")), "collision basis on archived grid")
        assert ui.IsWindowEnabled(control("ANGULAR_BASIS"))
        select("BASIS", 0)
        grid = calculate()
        for label in ("Saved spherical MP2", "aug-cc-pvtz.1.nw", "RHF permanent moments",
                      "Collision basis   spherical sto3g.txt   7 absorber AOs",
                      "Coupled H2O rotation", "State-dependent molecular HWHM", "Line mixing on"):
            assert label in grid, (label, grid[:1000])
        select("BASIS", 1)
        wait(lambda: not ui.IsWindowEnabled(control("REPLOT")), "changed main collision basis blocks Replot")
    close(dialog, 2)
    ui.PostMessageW(frame, CLOSE, 0, 0)
    assert process.wait(timeout=10) == 0
    print("All-mode VCI, radial IR and archived optical grids with independent collision bases passed")


if __name__ == "__main__":
    run_gui(check, env={**os.environ, "HARTREEFOCK_TEST_PROFILE": "1"})
