# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""Common parts of the GUI tests (test_gui_*.FCMacro): checks, screenshots, runs of a task panel, report.

A test adds this folder to sys.path, imports the module and calls start(name) and at the end finish(parts). The module
adds RotorDyn/ of the source tree or package to sys.path (RDSTUDIO_ROOT: another tree).

Environment: RD_TEST_OUT, folder of the results (default out/<name> beside the tests); RD_SHOTS_DIR, folder of the
screenshots (default <results>/img); RD_GUI_PARTS, names of the parts to run, separated by commas (default all);
RD_GUI_NOQUIT=1 leaves FreeCAD open.
"""
import ctypes
import json
import os
import subprocess
import sys
import time
import traceback

import FreeCAD as App
import FreeCADGui as Gui
import numpy as np
from PySide import QtCore, QtGui, QtWidgets

HERE = os.path.dirname(os.path.abspath(__file__)).replace("\\", "/")
NO_WINDOW = getattr(subprocess, "CREATE_NO_WINDOW", 0)
REP = dict(ok=False, checks={}, screenshots={}, timings={}, notes=[])
OUT = SHOTS = NAME = ""
T0 = time.time()


def _root():
    env = os.environ.get("RDSTUDIO_ROOT")
    if env:
        return os.path.abspath(env).replace("\\", "/")
    d = HERE
    while not os.path.isfile(os.path.join(d, "RotorDyn", "rdgui", "locations.py")):
        if os.path.dirname(d) == d:
            raise RuntimeError("RotorDyn Studio root not found above %s: set RDSTUDIO_ROOT" % HERE)
        d = os.path.dirname(d)
    return d.replace("\\", "/")


ROOT = _root()
sys.path.insert(0, ROOT + "/RotorDyn")
sys.dont_write_bytecode = True


def start(name):
    """Folders of the test, workbench, window."""
    global OUT, SHOTS, NAME
    NAME = name
    OUT = (os.environ.get("RD_TEST_OUT") or HERE + "/out/" + name).replace("\\", "/")
    SHOTS = (os.environ.get("RD_SHOTS_DIR") or OUT + "/img").replace("\\", "/")
    os.makedirs(OUT, exist_ok=True)
    os.makedirs(SHOTS, exist_ok=True)
    os.environ["RD_NO_DIALOGS"] = "1"
    mw = Gui.getMainWindow()
    mw.showNormal()
    mw.resize(1700, 1050)
    mw.move(20, 20)
    Gui.activateWorkbench("RotorDynWorkbench")
    pump(0.8)


def note(text):
    REP["notes"].append(text)
    App.Console.PrintMessage("RDTEST note: %s\n" % text)


def check(name, ok, **kw):
    REP["checks"][name] = dict(ok=bool(ok), **kw)
    App.Console.PrintMessage("RDTEST %-70s %s %s\n" % (name, "OK" if ok else "FAIL", json.dumps(kw, default=str)[:300]))
    return bool(ok)


def pump(sec=0.3):
    app = QtWidgets.QApplication.instance()
    t = time.time()
    while time.time() - t < sec:
        app.processEvents(QtCore.QEventLoop.AllEvents, 30)
        time.sleep(0.01)


# ---------------------------------------------------------------------------------------------- screenshots
def _shot(name, what, w, h, path, **extra):
    REP["screenshots"][name] = dict(what=what, w=w, h=h, bytes=os.path.getsize(path), **extra)


def grab(widget, name, what):
    pump(0.6)
    path = os.path.join(SHOTS, name)
    pm = widget.grab()
    pm.save(path)
    _shot(name, what, pm.width(), pm.height(), path)


def _set_view(view):
    if view:
        getattr(Gui.activeDocument().activeView(), view)()
        Gui.SendMsgToActiveView("ViewFit")


def view_shot(name, what, w=1600, h=1000, view="viewIsometric"):
    """3-D view; view: method of the view that sets its direction, None leaves the camera as it is."""
    _set_view(view)
    pump(0.6)
    path = os.path.join(SHOTS, name)
    Gui.ActiveDocument.ActiveView.saveImage(path, w, h, "White")
    _shot(name, what, w, h, path)


def _gl_widget():
    v = Gui.ActiveDocument.ActiveView
    try:
        return v.graphicsView().viewport()
    except Exception:
        pass
    for w in Gui.getMainWindow().findChildren(QtWidgets.QWidget):
        n = w.metaObject().className()
        if ("OpenGL" in n or "Quarter" in n) and w.isVisible() and w.width() > 300:
            return w
    return None


def window_shot(name, what, view="viewIsometric"):
    """Main window (view as in view_shot). QWidget.grab() gives no picture of the OpenGL widget: the 3-D view is
    rendered by saveImage and placed into the picture, and docks that lie over it are drawn again on top of it."""
    pump(0.5)
    _set_view(view)
    pump(0.8)
    mw = Gui.getMainWindow()
    pm = mw.grab()
    gl = _gl_widget()
    if gl is not None:
        dpr = pm.devicePixelRatio()
        rect = QtCore.QRect(gl.mapTo(mw, QtCore.QPoint(0, 0)), gl.size())
        tmp = os.path.join(OUT, "_view_tmp.png")
        Gui.ActiveDocument.ActiveView.saveImage(tmp, int(gl.width() * dpr), int(gl.height() * dpr), "Current")
        p = QtGui.QPainter(pm)
        p.drawImage(rect, QtGui.QImage(tmp))
        for d in mw.findChildren(QtWidgets.QDockWidget):
            at = d.mapTo(mw, QtCore.QPoint(0, 0))
            if d.isVisible() and QtCore.QRect(at, d.size()).intersects(rect):
                p.drawPixmap(at, d.grab())
        p.end()
    path = os.path.join(SHOTS, name)
    pm.save(path)
    _shot(name, what, pm.width(), pm.height(), path)


def expand_tree(depth=1):
    for t in Gui.getMainWindow().findChildren(QtWidgets.QTreeWidget):
        try:
            t.expandToDepth(depth)
        except Exception:
            pass


# ---------------------------------------------------------------------------------------------- task panels
def run_panel(p, label, shot=None, limit=900.0, after=2.0):
    """Runs the analysis of a panel. Returns the result, the largest gap of the event loop [s] (20-ms timer) and the
    values of the progress bar in their order. shot: file name of a picture of the panel during the run."""
    gaps, last, bar = [], [time.time()], []

    def tick():
        now = time.time()
        gaps.append(now - last[0])
        last[0] = now
        if not bar or p.bar.value() != bar[-1]:
            bar.append(p.bar.value())
    timer = QtCore.QTimer()
    timer.timeout.connect(tick)
    t = time.time()
    p.run()
    last[0] = time.time()
    timer.start(20)
    app = QtWidgets.QApplication.instance()
    while not p.done:
        app.processEvents(QtCore.QEventLoop.AllEvents, 50)
        time.sleep(0.01)
        if shot and time.time() - t > after:
            grab(p.form, shot, "panel during a run")
            shot = None
        if time.time() - t > limit:
            raise TimeoutError("%s did not finish in %.0f s" % (label, limit))
    timer.stop()
    REP["timings"][label] = time.time() - t
    if p.error:
        raise RuntimeError("%s failed: %s" % (label, p.error))
    return p.result, max(gaps, default=0.0), bar


class ProcessEntry(ctypes.Structure):
    """PROCESSENTRY32W of Windows."""
    _fields_ = [("size", ctypes.c_uint32), ("usage", ctypes.c_uint32), ("number", ctypes.c_uint32),
                ("heap", ctypes.c_size_t), ("module", ctypes.c_uint32), ("threads", ctypes.c_uint32),
                ("parent", ctypes.c_uint32), ("priority", ctypes.c_int32), ("flags", ctypes.c_uint32),
                ("name", ctypes.c_wchar * 260)]


def processes():
    """The processes of the computer: {number: (number of the process that started it, name of the program)}."""
    k = ctypes.WinDLL("kernel32", use_last_error=True)
    k.CreateToolhelp32Snapshot.restype = ctypes.c_void_p
    snapshot = ctypes.c_void_p(k.CreateToolhelp32Snapshot(2, 0))                                 # TH32CS_SNAPPROCESS
    entry = ProcessEntry(size=ctypes.sizeof(ProcessEntry))
    found, more = {}, k.Process32FirstW(snapshot, ctypes.byref(entry))
    while more:
        found[entry.number] = (entry.parent, entry.name.lower())
        more = k.Process32NextW(snapshot, ctypes.byref(entry))
    k.CloseHandle(snapshot)
    return found


def programs(exe):
    """Process numbers of the copies of a program that this process has started, itself or through other programs."""
    found, own, size = processes(), {os.getpid()}, 0
    while len(own) > size:
        size = len(own)
        own |= {n for n, (parent, _) in found.items() if parent in own}
    return {n for n in own if n in found and found[n][1] == os.path.basename(exe).lower()}


def still_run(exe, numbers):
    """Those of some processes of a program that still run, also without the process that started them."""
    found = processes()
    return {n for n in numbers if n in found and found[n][1] == os.path.basename(exe).lower()}


def check_cancel(p, name, after=1.5):
    """Starts the run of a panel, cancels it after some time and checks that its program has ended."""
    from rdgui import solver
    exe = solver.executable()
    other = programs(exe)
    p.run()
    t = time.time()
    while time.time() - t < after and not p.done:
        pump(0.1)
    own = programs(exe) - other
    p.cancel()
    t = time.time()
    while not p.done and time.time() - t < 30.0:
        pump(0.1)
    left = still_run(exe, own)
    return check(name, p.done and p.error == "cancelled" and len(own) == 1 and not left, processes=sorted(own),
                 left=sorted(left), seconds=time.time() - t, error=p.error)


def command_panel(command, kind):
    """The task panel that a command opens."""
    from rdgui import panels
    Gui.runCommand(command)
    pump(0.8)
    p = panels.active()
    if type(p).__name__ != kind:
        raise RuntimeError("%s opened %s, not %s" % (command, type(p).__name__, kind))
    return p


def program_accepts(deck):
    """(True, "") if the program reads the deck without an error, otherwise (False, message)."""
    from rdgui import solver
    q = subprocess.run([solver.executable(), deck, "--check"], capture_output=True, encoding="utf-8",
                       creationflags=NO_WINDOW)
    return q.returncode == 0, (q.stderr or "")[-200:]


def dock_of(p, w=900, h=640):
    p.dock.setFloating(True)
    p.dock.resize(w, h)
    pump(0.3)
    return p.dock


def export_all(dock, stem):
    """Sizes of the files that a dock writes as JSON, CSV and MAT, and the lines of the CSV file without comments."""
    sizes = {}
    for ext in ("json", "csv", "mat"):
        f = "%s/%s.%s" % (OUT, stem, ext)
        dock.export(f)
        sizes[ext] = os.path.getsize(f)
    with open("%s/%s.csv" % (OUT, stem), encoding="utf-8") as fh:
        lines = [a for a in fh.read().splitlines() if a and not a.startswith("#")]
    return sizes, lines


# ---------------------------------------------------------------------------------------------- documents
def save_as(doc, name):
    path = OUT + "/" + name
    if os.path.exists(path):
        os.remove(path)
    doc.saveAs(path)
    return path


def close(doc):
    if Gui.Control.activeDialog():
        Gui.Control.closeDialog()
    App.closeDocument(doc.Name)
    pump(0.4)


def hide_docks():
    """Hides the result docks of earlier parts, so that the picture of a panel shows the panel."""
    from rdgui import docks
    for d in docks._DOCKS.values():
        if docks._alive(d):
            d.hide()
    pump(0.3)


def set_visible(objects, on):
    for o in objects:
        try:
            o.ViewObject.Visibility = on
        except Exception:
            pass


# ---------------------------------------------------------------------------------------------- report
def finish(parts):
    """Runs the parts of a test (functions), writes <results>/gui_<name>_report.json and closes FreeCAD."""
    chosen = [s for s in os.environ.get("RD_GUI_PARTS", "").split(",") if s]
    try:
        for part in parts:
            if chosen and part.__name__ not in chosen:
                note("part %s left out (RD_GUI_PARTS)" % part.__name__)
                continue
            t = time.time()
            part()
            REP["timings"]["part_" + part.__name__] = time.time() - t
        REP["ok"] = bool(REP["checks"]) and all(c["ok"] for c in REP["checks"].values())
    except Exception as e:
        REP["error"] = repr(e)
        REP["traceback"] = traceback.format_exc()
        App.Console.PrintError(REP["traceback"])
    REP["runtime_s"] = time.time() - T0
    with open("%s/gui_%s_report.json" % (OUT, NAME), "w") as fh:
        json.dump(REP, fh, indent=1, default=lambda v: v.tolist() if isinstance(v, np.ndarray) else str(v))
    App.Console.PrintMessage("RDTEST %s (%d checks, %.0f s)\n" % ("ALL OK" if REP["ok"] else "FAILED",
                                                                  len(REP["checks"]), REP["runtime_s"]))
    if os.environ.get("RD_GUI_NOQUIT") == "1":
        return
    try:
        Gui.Control.closeDialog()
    except Exception:
        pass
    for nm in list(App.listDocuments()):
        App.closeDocument(nm)
    QtCore.QTimer.singleShot(300, Gui.getMainWindow().close)
