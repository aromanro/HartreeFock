"""Windows regression for direct and sum-over-states dipole response."""
import csv
import ctypes as c
from ctypes import wintypes as w
import math
import os
from pathlib import Path
import tempfile

from cis_spectrum_smoke import configure_water
from gui_support import (CLICK, CLOSE, COMMAND, SELECT, callback, ids, main_frame, read,
                         run_gui, send, ui, view_pixels, wait, windows)


def write(edit, value):
    buf = c.create_unicode_buffer(str(value))
    send(edit, 12, 0, c.addressof(buf))  # WM_SETTEXT


def export_rows(process, button):
    def save_window():
        name = c.create_unicode_buffer(256)
        for handle in windows(process):
            ui.GetWindowTextW(handle, name, len(name))
            if name.value == "Export dipole response" and ui.GetDlgItem(handle, 1):
                return handle

    def filename_edit():
        edits = []

        @callback
        def collect(child, _):
            name = c.create_unicode_buffer(64)
            ui.GetClassNameW(child, name, len(name))
            if name.value == "Edit" and ui.IsWindowVisible(child):
                edits.append(child)
            return True

        ui.EnumChildWindows(save, collect, 0)
        for edit in edits:
            if ui.GetDlgCtrlID(ui.GetParent(edit)) == 0x47c or ui.GetDlgCtrlID(edit) == 0x480:
                return edit
        return edits[0] if len(edits) == 1 else None

    # Only submit a new, absolute filename inside this test's private directory.
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder).resolve() / "response.csv"
        ui.PostMessageW(button, CLICK, 0, 0)
        save = wait(save_window, "dipole response export dialog", 10)
        edit = wait(filename_edit, "File name control", 10)
        write(edit, path)
        assert read(edit) == str(path) and not path.exists()
        ui.PostMessageW(ui.GetDlgItem(save, 1), CLICK, 0, 0)
        wait(lambda: not save_window() and path.is_file(), "CSV export", 10)
        # A synchronous message waits for the application's save handler to return.
        send(button, 0)
        with path.open(newline="", encoding="utf-8-sig") as file:
            return list(csv.DictReader(file))


def close(actual, expected):
    assert math.isclose(actual, expected, rel_tol=1.e-8, abs_tol=1.e-9), (actual, expected)


def check_scan(rows):
    # Static, undamped response followed by the damped 6 to 35 eV grid.
    assert len(rows) == 118, len(rows)
    assert rows[0]["kind"].lower() == "static"
    assert float(rows[0]["Re_iso_au"]) > 0.
    assert min(float(row["Re_iso_au"]) for row in rows) < 0.
    assert max(float(row["cross_section_Mb"]) for row in rows) > 0.
    for i, row in enumerate(rows):
        ev = 6. + .25 * (i - 1) if i else 0.
        close(float(row["energy_eV"]), ev)
        close(float(row["damping_eV"]), .2 if i else 0.)
        if i:
            assert row["unit"] == "eV"
            close(float(row["axis"]), ev)
        for part in ("Re", "Im"):
            def value(component):
                return float(row[f"{part}_{component}_au"])
            close(value("iso"), sum(value(k+k) for k in "xyz") / 3)
            for k in ("xy", "xz", "yz"):
                close(value(k), value(k[::-1]))
        # 4 pi alpha_fs omega Im(alpha_iso) a0^2, converted to megabarns.
        sigma = 4 * math.pi * 7.2973525643e-3 * ev / 27.211386245981 * float(row["Im_iso_au"])
        close(float(row["cross_section_Mb"]), sigma * .529177210544**2 * 100)


def check(process):
    frame = main_frame(process)

    def open_dialog(command="POLARIZABILITY", control="DP_SOURCE"):
        ui.PostMessageW(frame, COMMAND, ids["ID_COMPUTATION_" + command], 0)
        return wait(lambda: next((h for h in windows(process) if ui.IsWindowVisible(h)
                                  and ui.GetDlgItem(h, ids["IDC_" + control])), None), command, 10)

    def field(name):
        h = ui.GetDlgItem(dialog, ids["IDC_DP_" + name])
        assert h, name
        return h

    def select(name, index):
        h = field(name)
        assert ui.IsWindowEnabled(h) and send(h, SELECT, index) == index, name
        send(dialog, COMMAND, ids["IDC_DP_" + name] | (1 << 16), h)
        assert send(h, 0x147) == index  # CB_GETCURSEL

    def calculate():
        button = ui.GetDlgItem(dialog, 1)
        assert ui.IsWindowEnabled(button)
        send(button, CLICK)
        wait(lambda: ui.IsWindowEnabled(button), "response calculation", 30)
        status = read(field("STATUS"))
        report = read(field("REPORT"))
        assert status.startswith("Finished") and report, (status, report)
        assert ui.IsWindowEnabled(field("EXPORT"))
        return report

    def chart_pixels():
        plot = field("PLOT")
        ui.MapWindowPoints.argtypes = [w.HWND, w.HWND, c.POINTER(w.RECT), w.UINT]
        width, height, image = view_pixels(dialog, None)
        rect = w.RECT()
        assert ui.GetClientRect(plot, c.byref(rect))
        ui.MapWindowPoints(plot, dialog, c.byref(rect), 2)
        assert 0 <= rect.left < rect.right <= width and 0 <= rect.top < rect.bottom <= height
        pixels = b"".join(image[4*(y*width+rect.left):4*(y*width+rect.right)]
                          for y in range(rect.top, rect.bottom))
        assert pixels.count(bytes((146, 84, 20))) > 20, "Missing blue curve"
        return pixels

    def close_dialog():
        send(ui.GetDlgItem(dialog, 2), CLICK)
        wait(lambda: dialog not in windows(process), "closing response dialog", 5)

    dialog = open_dialog()
    assert send(field("SOURCE"), 0x146) == 2  # CB_GETCOUNT, no saved states
    assert not ui.IsWindowEnabled(field("EXPORT"))
    select("SOURCE", 0)
    select("TARGET", 0)
    write(field("BOND"), 1.1)
    select("UNIT", 0)
    for name, value in (("MIN", 6), ("MAX", 35), ("COUNT", 117), ("DAMPING", .2)):
        write(field(name), value)
    assert send(field("JOBS"), 0x147) == 0
    select("JOBS", 1)
    initial = calculate()
    select("JOBS", min(2, send(field("JOBS"), 0x146) - 1))
    assert initial == calculate()
    assert not ui.IsWindowVisible(field("PROGRESS"))
    assert ui.IsWindowEnabled(field("NEXT"))
    send(field("NEXT"), CLICK)
    assert read(field("REPORT")) != initial
    send(field("PREVIOUS"), CLICK)
    assert read(field("REPORT")) == initial
    write(field("SAMPLE"), 117)
    send(field("GO"), CLICK)
    assert "117 of 117" in read(field("REPORT")) and not ui.IsWindowEnabled(field("NEXT"))
    assert ui.IsWindowVisible(field("PLOT"))
    select("QUANTITY", 0)
    select("COMPONENT", 0)
    real_plot = chart_pixels()
    select("QUANTITY", 1)
    imag_plot = chart_pixels()
    select("COMPONENT", 1)
    xx_plot = chart_pixels()
    select("QUANTITY", 2)
    cross_plot = chart_pixels()
    assert len({real_plot, imag_plot, xx_plot, cross_plot}) == 4, "Chart did not update"
    direct = export_rows(process, field("EXPORT"))
    check_scan(direct)
    select("SOURCE", 1)
    report = calculate()
    summed = export_rows(process, field("EXPORT"))
    check_scan(summed)
    for a, b in zip(direct, summed):
        for key in a:
            if key.startswith(("Re_", "Im_", "cross_section")):
                close(float(a[key]), float(b[key]))
    print("Water direct and full TDHF sum, signed plots, tensor and cross section CSV passed")

    write(field("DAMPING"), "-0.1")
    ui.PostMessageW(ui.GetDlgItem(dialog, 1), CLICK, 0, 0)
    error = wait(lambda: next((h for h in windows(process) if h not in (frame, dialog)
                               and ui.IsWindowVisible(h) and ui.GetDlgItem(h, 65535)), None),
                 "invalid damping message", 8)
    assert "damping" in read(ui.GetDlgItem(error, 65535)).lower()
    ui.PostMessageW(error, CLOSE, 0, 0)
    wait(lambda: error not in windows(process) and ui.IsWindowEnabled(dialog), "validation recovery", 5)
    assert read(field("REPORT")) == report
    write(field("DAMPING"), ".2")
    select("SOURCE", 0)
    send(ui.GetDlgItem(dialog, 1), CLICK)
    assert ui.IsWindowVisible(field("PROGRESS"))
    assert "Elapsed" in read(field("PROGRESS_DETAILS"))
    send(ui.GetDlgItem(dialog, 2), CLICK)
    wait(lambda: read(field("STATUS")).startswith("Cancelled"), "cancellation")
    assert read(field("REPORT")) == report
    assert export_rows(process, field("EXPORT")) == summed
    close_dialog()
    dialog = open_dialog()
    assert read(field("REPORT")) == report
    close_dialog()

    spectrum = open_dialog("SPECTRUM", "SPECTRUM_CIS_SOLVER")
    send(ui.GetDlgItem(spectrum, ids["IDC_RADIO5"]), CLICK)  # TDHF
    write(ui.GetDlgItem(spectrum, ids["IDC_SPECTRUM_MAX_STATES"]), 0)
    ui.PostMessageW(ui.GetDlgItem(spectrum, 1), CLICK, 0, 0)
    wait(lambda: spectrum not in windows(process), "TDHF calculation startup", 10)
    wait(lambda: "Finished" in read(frame), "full TDHF spectrum", 30)
    dialog = open_dialog()
    select("SOURCE", 2)
    assert "Saved TDHF" in calculate()
    reused = export_rows(process, field("EXPORT"))
    check_scan(reused)
    for a, b in zip(summed, reused):
        assert "Saved TDHF" in b["calculation"] and "R = 1.1 A" in b["calculation"]
        for key in a:
            if key.startswith(("Re_", "Im_", "cross_section")):
                close(float(a[key]), float(b[key]))
    select("QUANTITY", 0)
    select("COMPONENT", 0)
    write(field("MIN"), 1)
    write(field("MAX"), "1.0000000000000004")
    write(field("COUNT"), 2)
    calculate()
    chart_pixels()
    send(field("NEXT"), CLICK)
    assert "1.0000000000000004 eV" in read(field("REPORT"))
    close_dialog()
    dialog = open_dialog()
    assert float(read(field("MAX"))) == 1.0000000000000004
    select("UNIT", 1)
    write(field("MIN"), 90)
    write(field("MAX"), 110)
    assert "90 nm" in calculate()
    send(field("NEXT"), CLICK)
    assert "110 nm" in read(field("REPORT"))
    close_dialog()
    print("Reused TDHF states, narrow scan precision and wavelength reporting passed")

    spectrum = open_dialog("SPECTRUM", "SPECTRUM_EOMCCSD")
    send(ui.GetDlgItem(spectrum, ids["IDC_SPECTRUM_EOMCCSD"]), CLICK)
    write(ui.GetDlgItem(spectrum, ids["IDC_SPECTRUM_MAX_STATES"]), 20)
    ui.PostMessageW(ui.GetDlgItem(spectrum, 1), CLICK, 0, 0)
    wait(lambda: spectrum not in windows(process), "EOM calculation startup", 10)
    wait(lambda: "state 19" in read(frame).lower(), "water EOM warning", 120)
    title = read(frame)
    dialog = open_dialog()
    select("SOURCE", 0)
    write(field("BOND"), .85)
    select("TARGET", 3)
    select("SOURCE", 2)
    assert not ui.IsWindowEnabled(field("TARGET")) and not ui.IsWindowEnabled(field("BOND"))
    assert send(field("TARGET"), 0x147) == 0 and float(read(field("BOND"))) == 1.1
    select("SOURCE", 0)
    assert send(field("TARGET"), 0x147) == 3 and float(read(field("BOND"))) == .85
    select("SOURCE", 2)
    select("UNIT", 1)  # The static preset must exit the singular wavelength representation.
    send(field("STATIC"), CLICK)
    assert send(field("UNIT"), 0x147) == 0
    for name, expected in (("MIN", 0), ("MAX", 0), ("COUNT", 1), ("DAMPING", 0)):
        assert float(read(field(name))) == expected
    report = calculate()
    assert "negative eom" in (report + read(field("STATUS"))).lower(), report
    for row in export_rows(process, field("EXPORT")):
        assert "limited state set" in row["calculation"] and "negative EOM" in row["calculation"]
    assert read(frame) == title
    close_dialog()
    send(frame, COMMAND, 0xE100)  # ID_FILE_NEW must clear both sessions.
    dialog = open_dialog()
    assert send(field("SOURCE"), 0x146) == 2 and not ui.IsWindowEnabled(field("EXPORT"))
    assert "negative eom" not in read(field("REPORT")).lower()
    select("TARGET", 3)  # Even-tempered hydrogen, one electron, UTDHF
    send(field("STATIC"), CLICK)
    assert "UHF" in calculate()
    hydrogen = export_rows(process, field("EXPORT"))
    assert len(hydrogen) == 2
    for row in hydrogen:
        # This finite 19s,20p basis gives 4.4976053 vs the complete-basis 4.5.
        # Check all directions and the small off-diagonal terms independently.
        for component in ("iso", "xx", "yy", "zz"):
            close(float(row[f"Re_{component}_au"]), 4.497605303)
        for component in ("xy", "xz", "yz"):
            close(float(row[f"Re_{component}_au"]), 0.)
        close(float(row["cross_section_Mb"]), 0.)
    print("Even-tempered H static polarizability", hydrogen[0]["Re_iso_au"])
    close_dialog()
    ui.PostMessageW(frame, CLOSE, 0, 0)
    assert process.wait(timeout=10) == 0
    print("Validation, cancellation, reopening, saved EOM warning, static preset and New passed")


if __name__ == "__main__":
    configure_water(104., 1.1)
    run_gui(check, env={**os.environ, "HARTREEFOCK_TEST_PROFILE": "1"})
