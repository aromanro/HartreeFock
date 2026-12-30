"""Win32 helpers for driving a private instance of the MFC application."""
import ctypes as c
from ctypes import wintypes as w
from pathlib import Path
import re
import struct
import subprocess
import sys
import time

if not __debug__:
    raise RuntimeError("The GUI tests require assertions. Run Python without -O or PYTHONOPTIMIZE.")

root = Path(__file__).resolve().parents[1]
exe = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else root / "x64/Release/HartreeFock.exe"
resources = (root / "HartreeFock/resource.h").read_text()
ids = {k: int(v) for k, v in re.findall(r"#define\s+(\w+)\s+(\d+)", resources)}
ui = c.WinDLL("user32", use_last_error=True)
callback = c.WINFUNCTYPE(w.BOOL, w.HWND, w.LPARAM)
ui.EnumWindows.argtypes = [callback, w.LPARAM]
ui.EnumChildWindows.argtypes = [w.HWND, callback, w.LPARAM]
ui.GetWindowThreadProcessId.argtypes = [w.HWND, c.POINTER(w.DWORD)]
ui.GetDlgItem.argtypes = [w.HWND, c.c_int]
ui.GetDlgItem.restype = w.HWND
ui.GetDlgCtrlID.argtypes = [w.HWND]
ui.GetParent.argtypes = [w.HWND]
ui.GetParent.restype = w.HWND
ui.GetClassNameW.argtypes = [w.HWND, w.LPWSTR, c.c_int]
ui.IsWindowEnabled.argtypes = [w.HWND]
ui.IsWindowVisible.argtypes = [w.HWND]
ui.PostMessageW.argtypes = [w.HWND, w.UINT, w.WPARAM, w.LPARAM]
ui.SendMessageTimeoutW.argtypes = [w.HWND, w.UINT, w.WPARAM, w.LPARAM,
                                    w.UINT, w.UINT, c.POINTER(c.c_size_t)]
ui.WaitForInputIdle.argtypes = [w.HANDLE, w.DWORD]
ui.GetWindowTextW.argtypes = [w.HWND, w.LPWSTR, c.c_int]
COMMAND, CLOSE, CLICK, SELECT, GETCHECK = 0x111, 0x10, 0xF5, 0x14E, 0xF0


def send(handle, message, wp=0, lp=0):
    result = c.c_size_t()
    if not handle or not ui.SendMessageTimeoutW(handle, message, wp, lp, 2, 5000, c.byref(result)):
        raise RuntimeError(f"No response to {message} from {handle}")
    return result.value


def read(handle):
    # The 128,000-character preview can grow when the dialog inserts CRLFs.
    buf = c.create_unicode_buffer(262144)
    send(handle, 13, len(buf), c.addressof(buf))
    return buf.value


def windows(process):
    found = []

    @callback
    def collect(handle, _):
        pid = w.DWORD()
        ui.GetWindowThreadProcessId(handle, c.byref(pid))
        if pid.value == process.pid:
            found.append(handle)
        return True

    ui.EnumWindows(collect, 0)
    return found


def wait(condition, why, timeout=30):
    end = time.monotonic() + timeout
    while time.monotonic() < end:
        result = condition()
        if result:
            return result
        time.sleep(.05)
    raise RuntimeError("Timed out waiting for " + why)


def view_pixels(frame, control_id=0xE900):  # AFX_IDW_PANE_FIRST
    """Render the test instance's document view or a chart inside its dialog."""
    # Print the owning dialog for owner-drawn Static children.
    view = frame if control_id is None else ui.GetDlgItem(frame, control_id)
    ui.GetClientRect.argtypes = [w.HWND, c.POINTER(w.RECT)]
    ui.PrintWindow.argtypes = [w.HWND, w.HDC, w.UINT]
    rect = w.RECT()
    assert ui.GetClientRect(view, c.byref(rect))
    width, height = rect.right, rect.bottom
    assert width > 0 and height > 0
    gdi = c.WinDLL("gdi32", use_last_error=True)
    gdi.CreateCompatibleDC.argtypes = [w.HDC]
    gdi.CreateCompatibleDC.restype = w.HDC
    gdi.CreateDIBSection.argtypes = [w.HDC, c.c_void_p, w.UINT, c.POINTER(c.c_void_p), w.HANDLE, w.DWORD]
    gdi.CreateDIBSection.restype = w.HANDLE
    gdi.SelectObject.argtypes = [w.HDC, w.HANDLE]
    gdi.SelectObject.restype = w.HANDLE
    gdi.DeleteDC.argtypes = [w.HDC]
    gdi.DeleteObject.argtypes = [w.HANDLE]
    dc = gdi.CreateCompatibleDC(None)
    assert dc
    bitmap = old = None
    try:
        bits = c.c_void_p()
        header = struct.pack("<IiiHH24x", 40, width, -height, 1, 32)  # BITMAPINFOHEADER
        bitmap = gdi.CreateDIBSection(dc, header, 0, c.byref(bits), None, 0)
        assert bitmap and bits.value
        old = gdi.SelectObject(dc, bitmap)
        assert old and ui.PrintWindow(view, dc, 1)  # PW_CLIENTONLY
        gdi.GdiFlush()
        return width, height, c.string_at(bits.value, width * height * 4)
    finally:
        if old:
            gdi.SelectObject(dc, old)
        if bitmap:
            gdi.DeleteObject(bitmap)
        gdi.DeleteDC(dc)


def main_frame(process):
    ui.WaitForInputIdle(int(process._handle), 10000)
    def main_window():
        name = c.create_unicode_buffer(256)
        for handle in windows(process):
            ui.GetWindowTextW(handle, name, len(name))
            if "Hartree Fock" in name.value and ui.GetDlgItem(handle, 0xE900):  # AFX_IDW_PANE_FIRST
                return handle
    return wait(main_window, "main window", 10)


def run_gui(check, env=None):
    startup = subprocess.STARTUPINFO()
    startup.dwFlags |= subprocess.STARTF_USESHOWWINDOW
    startup.wShowWindow = subprocess.SW_HIDE
    app = subprocess.Popen([str(exe)], cwd=exe.parent, startupinfo=startup, env=env)
    try:
        check(app)
    finally:
        if app.poll() is None:
            # Close only windows owned by this test's instance, including any error box.
            for wnd in windows(app):
                title = c.create_unicode_buffer(256)
                ui.GetWindowTextW(wnd, title, len(title))
                name = c.create_unicode_buffer(256)
                ui.GetClassNameW(wnd, name, len(name))
                print(title.value, name.value, bool(ui.IsWindowVisible(wnd)))
                try:
                    for control in (ids["IDC_PROP_STATUS"], 65535):
                        child = ui.GetDlgItem(wnd, control)
                        if child:
                            print(read(child))
                except RuntimeError as err:
                    print("Could not read the test window during cleanup:", err)
                ui.PostMessageW(wnd, CLOSE, 0, 0)
            try:
                app.wait(timeout=5)
            except subprocess.TimeoutExpired:
                app.terminate()
                app.wait()
