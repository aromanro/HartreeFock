"""Check water and CO2 preset switching in a private MFC instance."""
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

    ui.PostMessageW(frame, COMMAND, ids["ID_COMPUTATION_PROPERTIES"], 0)
    dialog = opened("IDC_PROP_XYZ")
    status = item(dialog, "IDC_PROP_STATUS")
    wait(lambda: read(status), "property initialization")

    def control(name):
        return item(dialog, "IDC_PROP_" + name)

    def options():
        ui.PostMessageW(control("IR_OPTIONS"), CLICK, 0, 0)
        return opened("IDC_IR_MEASURE")

    def put(handle, value):
        buf = c.create_unicode_buffer(value)
        send(handle, 12, 0, c.addressof(buf))

    def reject(button, message):
        ui.PostMessageW(button, CLICK, 0, 0)
        error = wait(lambda: next((h for h in windows(process) if ui.IsWindowVisible(h)
                                   and (label := ui.GetDlgItem(h, 65535))
                                   and message in read(label)), None), message)
        assert not ui.IsWindowVisible(control("PROGRESS"))
        ui.PostMessageW(error, CLOSE, 0, 0)
        wait(lambda: error not in windows(process), "closing validation message")

    def calculate(button):
        assert ui.IsWindowEnabled(button)
        send(button, CLICK)
        wait(lambda: ui.IsWindowEnabled(button) or read(status).startswith("Calculation failed"),
             "water spectrum", 120)
        assert read(status).startswith("Saved result"), read(status)
        result = read(control("RESULT"))
        assert "H2O" in result and "VCI" in result and "Natural CO2" not in result, result[:500]
        return result

    send(control("CO2_PRESET"), CLICK)
    send(control("H2O_PRESET"), CLICK)
    assert read(control("XYZ")).splitlines()[2:] == ["O 0 0 0", "H 1.4 1.1 0", "H -1.4 1.1 0"]
    assert read(control("WINDOW")) == "1200, 2000"
    for name, index in [("TASK", 10), ("UNIT", 1), ("METHOD", 1), ("BASIS", 28),
                        ("ANGULAR_BASIS", 1), ("DIPOLE_MODEL", 3)]:
        assert send(control(name), 0x147) == index, name
    assert ui.IsWindowEnabled(control("ROTATE")) and send(control("ROTATE"), GETCHECK)
    ui.PostMessageW(control("ANH_MODEL"), CLICK, 0, 0)
    model = opened("IDC_ANH_BASIS")
    assert "H2O" in read(model) and not ui.IsWindowEnabled(item(model, "IDC_ANH_MODES"))
    assert [int(read(item(model, "IDC_ANH_" + key))) for key in ("BASIS", "FINAL", "POPULATED")] == [10, 5, 2]
    close(model, 2)

    cell = options()
    assert "H2O" in read(item(cell, "IDC_IR_CO2_GRID"))
    for key in ("NATURAL", "NITROGEN"):
        assert not send(item(cell, "IDC_IR_" + key), GETCHECK)
        assert not ui.IsWindowVisible(item(cell, "IDC_IR_" + key))
    for key in ("MEASURE", "CO2_GRID", "WATER_COUPLING", "USE_ARCHIVE", "CAPTURE", "STATE_WIDTHS", "LINE_MIXING"):
        h = item(cell, "IDC_IR_" + key)
        assert ui.IsWindowVisible(h) and ui.IsWindowEnabled(h) and send(h, GETCHECK), key
    width = item(cell, "IDC_IR_WIDTH")
    coupling = item(cell, "IDC_IR_WATER_COUPLING")
    state = item(cell, "IDC_IR_STATE_WIDTHS")
    mix = item(cell, "IDC_IR_LINE_MIXING")
    assert "H2O" in read(item(cell, "IDC_IR_CAPTURE"))
    assert "State-dependent" in read(state)
    assert not read(width) and not ui.IsWindowEnabled(width)
    send(item(cell, "IDC_IR_CO2_GRID"), CLICK)
    assert not ui.IsWindowEnabled(coupling)
    for h in (state, mix):
        assert not send(h, GETCHECK) and not ui.IsWindowEnabled(h)
    assert abs(float(read(width)) - .0780713) < 1.e-6 and not ui.IsWindowEnabled(width)
    send(item(cell, "IDC_IR_CO2_GRID"), CLICK)
    send(item(cell, "IDC_IR_CELL_PRESET"), CLICK)
    assert ui.IsWindowEnabled(coupling) and send(coupling, GETCHECK)
    assert send(state, GETCHECK) and send(mix, GETCHECK)
    put(item(cell, "IDC_IR_FRACTION"), "0.5")
    reject(ui.GetDlgItem(cell, 1), "pure H2O")
    put(item(cell, "IDC_IR_FRACTION"), "1")
    for key, name in [("MP2", "mp2"), ("DELTA", "delta")]:
        path = read(item(cell, "IDC_IR_" + key + "_PATH")).replace("\\", "/").lower()
        assert path.endswith(f"examples/h2o/{name}.field"), path
    close(cell, 1)
    # Never start the high-cost reference grid from the smoke test.
    wait(lambda: not ui.IsWindowEnabled(control("BASIS")), "saved grid")
    send(control("ROTATE"), CLICK)
    reject(ui.GetDlgItem(dialog, 1), "State-dependent H2O widths")
    send(control("ROTATE"), CLICK)
    mixed = calculate(ui.GetDlgItem(dialog, 1))
    assert "Gas cell" in mixed and "State-dependent H2O HWHM" in mixed and "Line mixing on" in mixed
    assert "Coupled H2O rotation" in mixed
    assert "40 VCI states" in mixed and "lower J through 20." in mixed

    cell = options()
    send(item(cell, "IDC_IR_LINE_MIXING"), CLICK)
    close(cell, 1)
    widths = calculate(control("REPLOT"))
    assert "State-dependent H2O HWHM" in widths and "Line mixing off" in widths
    assert "Coupled H2O rotation" in widths
    cell = options()
    send(item(cell, "IDC_IR_STATE_WIDTHS"), CLICK)
    assert not ui.IsWindowEnabled(item(cell, "IDC_IR_LINE_MIXING"))
    assert abs(float(read(item(cell, "IDC_IR_WIDTH"))) - .0780713) < 1.e-6
    close(cell, 1)
    common = calculate(control("REPLOT"))
    assert "H2O capture estimate" in common and "State-dependent H2O HWHM" not in common
    assert "Coupled H2O rotation" in common
    for value in ("0.125", "0"):
        cell = options()
        coupling = item(cell, "IDC_IR_WATER_COUPLING")
        if value == "0.125":
            assert send(coupling, GETCHECK)
            send(coupling, CLICK)
        assert not send(coupling, GETCHECK)
        if send(item(cell, "IDC_IR_CAPTURE"), GETCHECK):
            send(item(cell, "IDC_IR_CAPTURE"), CLICK)
        assert ui.IsWindowEnabled(item(cell, "IDC_IR_WIDTH"))
        assert not ui.IsWindowEnabled(item(cell, "IDC_IR_STATE_WIDTHS"))
        put(item(cell, "IDC_IR_WIDTH"), value)
        close(cell, 1)
        manual = calculate(control("REPLOT"))
        assert f"Lorentz HWHM {value} cm^-1/atm" in manual and "Line mixing" not in manual
        assert "No centrifugal distortion" in manual and "Coupled H2O rotation" not in manual
    print("Water preflight, state widths, mixing, common, manual and Doppler replots passed")
    cell = options()
    send(item(cell, "IDC_IR_MEASURE"), CLICK)
    coupling = item(cell, "IDC_IR_WATER_COUPLING")
    assert ui.IsWindowEnabled(coupling) and not send(coupling, GETCHECK)
    send(coupling, CLICK)
    close(cell, 1)
    wait(lambda: ui.IsWindowVisible(control("IR_UNITS")), "ordinary IR controls")
    sticks = calculate(control("REPLOT"))
    assert "Gas cell" not in sticks and "Coupled H2O rotation" in sticks
    original_temperature = read(control("TEMP"))
    put(control("TEMP"), "1000")
    hot = calculate(control("REPLOT"))
    assert "40 VCI states" in hot and "lower J through 35." in hot
    put(control("TEMP"), original_temperature)
    print("Coupled H2O rotation toggled on Replot, independently of collisions and gas measurement")
    ui.PostMessageW(control("ANH_MODEL"), CLICK, 0, 0)
    model = opened("IDC_ANH_COUPLED")
    send(item(model, "IDC_ANH_COUPLED"), CLICK)
    put(item(model, "IDC_ANH_COUPLED_J"), "6")
    close(model, 1)
    wait(lambda: "Coupled" in read(control("ANH_STATUS")), "coupled VCI settings")
    assert "Coupled VCI rotation, 40 states" in calculate(control("REPLOT"))
    put(control("MASSES"), "15.99491461957, 1.00782503223, 2.01410177812")
    wait(lambda: not ui.IsWindowEnabled(control("REPLOT")), "isotope change invalidates normal modes")
    hdo = calculate(ui.GetDlgItem(dialog, 1))
    assert "rotational Coriolis on" in hdo and "H2O rovibrational lines" not in hdo
    print("Water field recalculated with HDO masses using coupled rotation")
    put(control("MASSES"), "")
    ui.PostMessageW(control("ANH_MODEL"), CLICK, 0, 0)
    model = opened("IDC_ANH_COUPLED")
    send(item(model, "IDC_ANH_COUPLED"), CLICK)
    close(model, 1)
    wait(lambda: "Coupled" not in read(control("ANH_STATUS")), "preset rotor restored")
    calculate(ui.GetDlgItem(dialog, 1))

    cell = options()
    assert send(item(cell, "IDC_IR_WATER_COUPLING"), GETCHECK)
    send(item(cell, "IDC_IR_CLEAR_DELTA"), CLICK)
    close(cell, 1)
    wait(lambda: not ui.IsWindowEnabled(control("REPLOT")), "correction change")
    assert "CCSD(T)" not in read(dialog)
    cell = options()
    send(item(cell, "IDC_IR_USE_ARCHIVE"), CLICK)
    correction = item(cell, "IDC_IR_CORRECTION")
    assert ui.IsWindowEnabled(correction) and send(correction, 0x147) == 24
    send(correction, SELECT, 0)  # MP2 only
    close(cell, 1)
    wait(lambda: ui.IsWindowEnabled(control("BASIS")), "fresh grid")
    assert "H2O grid" in read(control("HELP")) and "CCSD" not in read(control("HELP"))

    # Exercise optimization and the full electronic grid in a minimal basis.
    basis = control("BASIS")
    assert send(basis, SELECT, 0) == 0
    send(dialog, COMMAND, ids["IDC_PROP_BASIS"] | 1 << 16, basis)
    assert "STO-3G" in read(dialog)
    fresh = calculate(ui.GetDlgItem(dialog, 1))
    assert "7 AOs" in fresh and "H2O symmetric grid" in fresh, fresh[:500]
    assert "Equilibrium O-H" in fresh and "H2O rovibrational lines" in fresh
    assert "CCSD(T)" not in fresh and "archived fields" not in fresh
    print("From-scratch STO-3G MP2 water grid and VCI rotation passed")

    send(control("H2O_PRESET"), CLICK)
    assert send(control("TASK"), SELECT, 3) == 3  # harmonic IR
    send(dialog, COMMAND, ids["IDC_PROP_TASK"] | 1 << 16, control("TASK"))
    cell = options()
    for key in ("CO2_GRID", "WATER_COUPLING", "STATE_WIDTHS", "LINE_MIXING"):
        h = item(cell, "IDC_IR_" + key)
        assert not ui.IsWindowEnabled(h) and not send(h, GETCHECK)
    close(cell, 2)

    send(control("H2O_PRESET"), CLICK)
    text = c.create_unicode_buffer("2\r\nHF\r\nH 0 0 0\r\nF 0 0 1.8")
    # Replace the selection as a user would. WM_SETTEXT on a multiline
    # edit box does not send its parent an EN_CHANGE notification.
    send(control("XYZ"), 0xB1, 0, -1)  # EM_SETSEL
    send(control("XYZ"), 0xC2, 1, c.addressof(text))  # EM_REPLACESEL
    wait(lambda: ui.IsWindowEnabled(control("BASIS")), "new atom list clears saved fields", 5)
    assert not ui.IsWindowEnabled(control("REPLOT"))
    cell = options()
    for key in ("CO2_GRID", "WATER_COUPLING", "USE_ARCHIVE", "CAPTURE", "STATE_WIDTHS", "LINE_MIXING"):
        assert not send(item(cell, "IDC_IR_" + key), GETCHECK)
    close(cell, 2)
    send(control("CO2_PRESET"), CLICK)
    cell = options()
    assert "O-C-O" in read(item(cell, "IDC_IR_CO2_GRID"))
    assert not ui.IsWindowVisible(item(cell, "IDC_IR_WATER_COUPLING"))
    assert send(item(cell, "IDC_IR_NATURAL"), GETCHECK)
    assert send(item(cell, "IDC_IR_CAPTURE"), GETCHECK)
    assert not send(item(cell, "IDC_IR_STATE_WIDTHS"), GETCHECK)
    assert not send(item(cell, "IDC_IR_LINE_MIXING"), GETCHECK)
    close(cell, 2)
    close(dialog, 2)
    ui.PostMessageW(frame, CLOSE, 0, 0)
    assert process.wait(timeout=10) == 0
    print("Water preset, archived fields, rotation, replot and grid switching passed")


if __name__ == "__main__":
    run_gui(check, env={**os.environ, "HARTREEFOCK_TEST_PROFILE": "1"})
