"""Windows regression for per-point scan failures and asynchronous cancellation."""
import os
import struct
import time
import winreg

from gui_support import (CLICK, CLOSE, COMMAND, SELECT, ids, main_frame, read,
                         run_gui, send, ui, view_pixels, wait, windows)

profile = r"Software\Free App\GUI tests\Hartree Fock\options"


def scan(process):
    frame = main_frame(process)
    send(frame, COMMAND, ids["ID_COMPUTATION_START"])
    wait(lambda: "Finished" in read(frame), "scan with singular first geometry", 10)
    print("Scan recovered after a rank-deficient first geometry")


def odd_electrons():
    # Compare the red energy curve with explicit neutral and ionic controls.
    # Use one worker so that all three scans carry the same initial guesses.
    curves = []

    def collect(process):
        frame = main_frame(process)
        send(frame, COMMAND, ids["ID_COMPUTATION_START"])
        wait(lambda: "Finished" in read(frame), "NO scan", 15)
        width, height, pixels = view_pixels(frame)
        red = {i for i in range(0, len(pixels), 4) if pixels[i:i+3] == b"\x00\x00\xff"}
        assert red, "No visible NO energy curve"
        curves.append((width, height, red))

    for alpha, beta in [(0, 0), (7, 8), (7, 7)]:
        exercise(collect, Atom1="N", Atom2="O", TwoAtom1=0, Basis=0, NrThreads=1,
                 AlphaElectrons=alpha, BetaElectrons=beta, Restricted=1,
                 DiffuseLayers=0, ComputePostHF=0, DisplayHOMOEnergy=0, DisplayHartrees=0, NrPoints=6,
                 XMinBondLength=1.05, XMaxBondLength=1.35,
                 YMinEnergy=(-3520 & 0xffffffff), YMaxEnergy=(-3420 & 0xffffffff))
    assert curves[0] == curves[1] and curves[0] != curves[2]
    print("Automatic NO matches neutral UHF and differs from the cation")


def cancel(process):
    frame = main_frame(process)

    def properties(command):
        ui.PostMessageW(frame, COMMAND, ids[command], 0)
        return wait(lambda: next((h for h in windows(process)
                                 if ui.GetDlgItem(h, ids["IDC_PROP_STATUS"])), None),
                    "structure dialog", 5)

    dialog = properties("ID_COMPUTATION_PROPERTIES")

    def field(name):
        return ui.GetDlgItem(dialog, ids["IDC_PROP_" + name])

    # Publish a small STO-3G result, leaving the ordinary scan at aug-cc-pVTZ.
    for name, value in (("BASIS", 0), ("TASK", 3)):
        handle = field(name)
        assert send(handle, SELECT, value) == value
        send(dialog, COMMAND, ids["IDC_PROP_" + name] | 1 << 16, handle)
    send(ui.GetDlgItem(dialog, 1), CLICK)
    wait(lambda: read(field("STATUS")).startswith("Saved result"), "water IR")
    send(field("SHOW_MAIN"), CLICK)
    title = read(frame)
    assert "Structure and spectroscopy" in title
    send(ui.GetDlgItem(dialog, 2), CLICK)
    wait(lambda: dialog not in windows(process), "closing structure dialog")

    send(frame, COMMAND, ids["ID_COMPUTATION_START"])
    def progress():
        caption = read(frame)
        return all(s in caption for s in ("Computing", "Bond scan", "Elapsed"))
    wait(progress, "bond scan progress", 10)
    start = time.monotonic()
    send(frame, COMMAND, ids["ID_COMPUTATION_START"])
    wait(lambda: read(frame) == title, "cancel and restore main chart", 5)
    print(f"Cancelled water/aug-cc-pVTZ and restored the chart in {time.monotonic()-start:.3f} s")
    dialog = properties("ID_COMPUTATION_REPLOT_PROPERTIES")
    assert ui.IsWindowEnabled(field("REPLOT"))
    send(field("REPLOT"), CLICK)
    wait(lambda: read(field("STATUS")).startswith("Saved result"), "replot after cancellation")
    send(ui.GetDlgItem(dialog, 2), CLICK)
    wait(lambda: dialog not in windows(process), "closing replot dialog")


def exercise(check, **settings):
    settings["AngularBasis"] = 0  # Follow the basis file, including spherical aug-cc-pVTZ.
    def run(process):
        check(process)
        ui.PostMessageW(main_frame(process), CLOSE, 0, 0)
        assert process.wait(timeout=10) == 0

    with winreg.CreateKey(winreg.HKEY_CURRENT_USER, profile) as key:
        original = {}
        try:
            for name, value in settings.items():
                try:
                    original[name] = winreg.QueryValueEx(key, name)
                except FileNotFoundError:
                    original[name] = None
                kind = winreg.REG_SZ if isinstance(value, str) else winreg.REG_DWORD
                if isinstance(value, float):
                    kind, value = winreg.REG_BINARY, struct.pack("d", value)
                winreg.SetValueEx(key, name, 0, kind, value)
            run_gui(run, env={**os.environ, "HARTREEFOCK_TEST_PROFILE": "1"})
        finally:
            for name, saved in original.items():
                if saved is None:
                    winreg.DeleteValue(key, name)
                else:
                    winreg.SetValueEx(key, name, 0, saved[1], saved[0])


if __name__ == "__main__":
    common = dict(Atom1="H", AlphaElectrons=0, BetaElectrons=0, Restricted=1,
                  DiffuseLayers=0, ComputePostHF=0, NrPoints=6, XMaxBondLength=1.5)
    exercise(scan, **common, Atom2="H", TwoAtom1=0, Basis=0, NrThreads=2, XMinBondLength=1.e-10)
    odd_electrons()
    exercise(cancel, **common, Atom2="O", TwoAtom1=1, Basis=28, NrThreads=1,
             XMinBondLength=.95, SpectrumBondAngstrom=.96)
