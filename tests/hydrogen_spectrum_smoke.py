"""Exercise hydrogen UCIS and Replot last in a separate MFC test profile."""
import ctypes as c
import os
import re
import winreg

from gui_support import (CLICK, CLOSE, COMMAND, GETCHECK, exe, ids, main_frame, read,
                         root, run_gui, send, ui, view_pixels, wait, windows)

PROFILE = r"Software\Free App\GUI tests\Hartree Fock\options"
MOLECULE = {"Atom1": "O", "Atom2": "F", "Basis": 20, "AngularBasis": 1, "DiffuseLayers": 4}


def stick_columns(frame):
    # A stick is a contiguous band of UCIS-blue pixels. Only count pixel-aligned
    # matches and allow for overlaps with the baseline and tick marks.
    width, _, pixels = view_pixels(frame)
    blue = bytes((161, 88, 26))  # BGRA
    xs = sorted({m.start() // 4 % width for m in re.finditer(blue, pixels) if m.start() % 4 == 0})
    return [x for i, x in enumerate(xs) if not i or x > xs[i-1] + 1]


def check(process):
    frame = main_frame(process)

    def dialog_with(name):
        return next((h for h in windows(process) if ui.GetDlgItem(h, ids["IDC_" + name])), None)

    def open_spectrum():
        ui.PostMessageW(frame, COMMAND, ids["ID_COMPUTATION_SPECTRUM"], 0)
        handle = wait(lambda: dialog_with("SPECTRUM_H_ET"), "hydrogen spectrum dialog", 10)
        wait(lambda: ui.IsWindowVisible(handle), "spectrum dialog initialization", 5)
        return handle

    def field(name):
        return ui.GetDlgItem(dialog, ids["IDC_" + name])

    def wavelength_range(low, high):
        for name, value in [("SPECTRUM_MIN", low), ("EDIT2", high)]:
            buf = c.create_unicode_buffer(value)
            send(field(name), 12, 0, c.addressof(buf))

    def finish(button, count):
        ui.PostMessageW(button, CLICK, 0, 0)
        wait(lambda: dialog not in windows(process), "closing spectrum dialog", 8)

        def finished():
            if process.poll() is not None or "Failed" in read(frame):
                raise RuntimeError("Calculation failed")
            return "Finished" in read(frame)

        wait(finished, "UCIS calculation or replot", 120)
        xs = stick_columns(frame)
        assert len(xs) == count, (count, xs)
        return xs

    dialog = open_spectrum()
    send(field("RADIO1"), CLICK)
    assert not ui.IsWindowVisible(field("SPECTRUM_LYMAN"))
    assert not ui.IsWindowVisible(field("SPECTRUM_H_MASS"))
    send(field("SPECTRUM_H_ET"), CLICK)
    assert ui.IsWindowVisible(field("SPECTRUM_LYMAN"))
    assert not ui.IsWindowEnabled(field("DIFFUSE_H"))
    assert not ui.IsWindowVisible(field("EDIT1"))
    assert ui.IsWindowVisible(field("SPECTRUM_H_BASIS"))
    assert "79 functions" in read(field("SPECTRUM_H_BASIS"))
    assert ui.IsWindowVisible(field("SPECTRUM_H_MASS"))
    send(field("SPECTRUM_DELTA"), CLICK)
    assert not ui.IsWindowEnabled(field("SPECTRUM_H_MASS"))

    # Both the CI preview and the UCIS worker must use the dedicated H basis.
    send(field("SPECTRUM_FCI"), CLICK)
    ui.PostMessageW(field("CI_SETUP"), CLICK, 0, 0)
    ci = wait(lambda: dialog_with("CI_PREVIEW"), "CI preview", 6)
    preview = ui.GetDlgItem(ci, ids["IDC_CI_PREVIEW"])
    wait(lambda: read(preview), "CI orbital count", 5)
    assert "1 electron in 79 orbitals" in read(preview), read(preview)
    send(ui.GetDlgItem(ci, 2), CLICK)
    wait(lambda: ci not in windows(process), "closing CI preview", 5)

    send(field("SHAPE_GAUSSIAN"), CLICK)
    send(field("SPECTRUM_LYMAN"), CLICK)
    assert ui.IsWindowEnabled(field("SPECTRUM_H_MASS"))
    for name in ("SPECTRUM_H_ET", "RADIO4", "SHAPE_STICK", "SPECTRUM_H_MASS"):
        assert send(field(name), GETCHECK), name
    assert send(field("SPECTRUM_UNIT"), 0x147) == 1  # CB_GETCURSEL, wavelength
    for name, value in [("SPECTRUM_MAX_STATES", 0), ("SPECTRUM_CUTOFF", 0),
                        ("SPECTRUM_MIN", 93.5), ("EDIT2", 124)]:
        assert float(read(field(name))) == value, name

    xs = finish(ui.GetDlgItem(dialog, 1), 5)
    # Compare relative pixel spacings so this works with different DPI settings.
    nm = [93.77386, 94.97387, 97.25466, 102.57343, 121.56854]
    scale = (xs[-1] - xs[0]) / (nm[-1] - nm[0])
    assert all(abs((x - xs[0]) - (w - nm[0]) * scale) < 3 for x, w in zip(xs, nm)), xs

    dialog = open_spectrum()
    assert send(field("SPECTRUM_H_ET"), GETCHECK)
    assert ui.IsWindowEnabled(field("SPECTRUM_REPLOT"))
    assert send(field("SPECTRUM_H_MASS"), GETCHECK)
    # A narrow window selects only the finite-mass result. A replot must
    # neither remove the correction nor apply it again.
    send(field("SPECTRUM_H_MASS"), CLICK)
    wavelength_range("121.55", "121.59")
    finish(field("SPECTRUM_REPLOT"), 1)

    dialog = open_spectrum()
    assert send(field("SPECTRUM_H_MASS"), GETCHECK)
    send(field("SPECTRUM_H_MASS"), CLICK)
    wavelength_range("121.49", "121.52")
    finish(ui.GetDlgItem(dialog, 1), 1)

    dialog = open_spectrum()
    assert not send(field("SPECTRUM_H_MASS"), GETCHECK)
    send(field("RADIO1"), CLICK)
    assert ui.IsWindowVisible(field("EDIT1"))
    assert not ui.IsWindowVisible(field("SPECTRUM_LYMAN"))
    wavelength_range("96", "104")
    finish(field("SPECTRUM_REPLOT"), 2)
    ui.PostMessageW(frame, CLOSE, 0, 0)
    assert process.wait(timeout=10) == 0

    with winreg.OpenKey(winreg.HKEY_CURRENT_USER, PROFILE) as key:
        for name, value in {**MOLECULE, "SpectrumTarget": 3, "SpectrumMethod": 0, "SpectrumReducedMassH": 0}.items():
            assert winreg.QueryValueEx(key, name)[0] == value, name
    print("Hydrogen preset, CI preview, reduced and fixed mass Lyman sticks, and replot passed")


if __name__ == "__main__":
    assert (exe.parent / "hydrogen-et.nw").read_bytes() == (root / "HartreeFock/hydrogen-et.nw").read_bytes()
    with winreg.CreateKey(winreg.HKEY_CURRENT_USER, PROFILE) as key:
        for name, value in {**MOLECULE, "SpectrumReducedMassH": 0}.items():
            kind = winreg.REG_SZ if isinstance(value, str) else winreg.REG_DWORD
            winreg.SetValueEx(key, name, 0, kind, value)
    run_gui(check, env={**os.environ, "HARTREEFOCK_TEST_PROFILE": "1"})
