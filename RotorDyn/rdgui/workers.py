# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""Worker threads: analyses run in a QThread so that the FreeCAD GUI stays responsive.

    th = JobThread(jobs.campbell_job, model, rpm0=0, ...)
    th.progress.connect(lambda f, txt: ...); th.finished_ok.connect(on_result); th.failed.connect(on_error)
    th.start();  th.cancel()

The job function receives progress= and cancel= keyword arguments (see jobs.py).  Only runs of the program rotordyn
and work on their results happen in the thread; no FreeCAD document object is touched there.

ProcessThread runs an external command (FreeCADCmd for the FEM conversion) and reports its stdout lines.
"""
from __future__ import annotations

import os
import signal
import subprocess
import threading
import time
import traceback

from PySide import QtCore


class _Relay(QtCore.QObject):
    """Lives in the GUI thread; queued connections deliver the worker signals to it there."""

    def __init__(self, fn):
        super().__init__()
        self.fn = fn

    @QtCore.Slot(float, str)
    def on_progress(self, f, t):
        self.fn(f, t)

    @QtCore.Slot(object)
    def on_object(self, o):
        self.fn(o)

    @QtCore.Slot(str)
    def on_str(self, s):
        self.fn(s)


def connect_main(thread, on_progress=None, on_ok=None, on_fail=None):
    """Connect the signals of a JobThread / ProcessThread to GUI-thread callables (queued)."""
    q = QtCore.Qt.QueuedConnection
    thread._relays = []
    if on_progress is not None:
        r = _Relay(on_progress)
        thread.progress.connect(r.on_progress, q)
        thread._relays.append(r)
    if on_ok is not None:
        r = _Relay(on_ok)
        thread.finished_ok.connect(r.on_object, q)
        thread._relays.append(r)
    if on_fail is not None:
        r = _Relay(on_fail)
        thread.failed.connect(r.on_str, q)
        thread._relays.append(r)


class JobThread(QtCore.QThread):
    progress = QtCore.Signal(float, str)
    finished_ok = QtCore.Signal(object)
    failed = QtCore.Signal(str)

    def __init__(self, fn, *args, **kwargs):
        super().__init__()
        self.fn, self.args, self.kwargs = fn, args, kwargs
        self._cancel = threading.Event()
        self.result = None
        self.error = None
        self.elapsed = 0.0

    def cancel(self):
        self._cancel.set()

    def run(self):
        t0 = time.time()
        try:
            self.result = self.fn(*self.args, progress=lambda f, t="": self.progress.emit(float(f), str(t)),
                                  cancel=self._cancel.is_set, **self.kwargs)
            self.elapsed = time.time() - t0
            self.finished_ok.emit(self.result)
        except Exception as e:
            from .jobs import Cancelled
            self.elapsed = time.time() - t0
            self.error = "cancelled" if isinstance(e, Cancelled) else "%s\n%s" % (e, traceback.format_exc())
            self.failed.emit(self.error)


class ProcessThread(QtCore.QThread):
    """Runs a command; every stdout line 'PROGRESS <fraction> <text>' becomes a progress signal."""
    progress = QtCore.Signal(float, str)
    line = QtCore.Signal(str)
    finished_ok = QtCore.Signal(object)
    failed = QtCore.Signal(str)

    def __init__(self, cmd, cwd=None, env=None, result_file=None):
        super().__init__()
        self.cmd, self.cwd, self.env, self.result_file = cmd, cwd, env, result_file
        self.proc = None
        self._cancel = threading.Event()
        self.result = None
        self.error = None
        self.log = []

    def cancel(self):
        """Ends the process and the programs that it has started (gmsh, CalculiX)."""
        self._cancel.set()
        if self.proc is None or self.proc.poll() is not None:
            return
        try:
            if os.name == "nt":
                subprocess.run(["taskkill", "/PID", str(self.proc.pid), "/T", "/F"], capture_output=True,
                               creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
            else:
                os.killpg(self.proc.pid, signal.SIGKILL)
        except Exception:
            pass
        if self.proc.poll() is None:
            self.proc.kill()

    def run(self):
        try:
            flags = getattr(subprocess, "CREATE_NO_WINDOW", 0)
            self.proc = subprocess.Popen(self.cmd, cwd=self.cwd, env=self.env, stdout=subprocess.PIPE,
                                         stderr=subprocess.STDOUT, text=True, bufsize=1, creationflags=flags,
                                         encoding="utf-8", errors="replace", start_new_session=os.name != "nt")
            for ln in self.proc.stdout:
                ln = ln.rstrip()
                self.log.append(ln)
                if ln.startswith("PROGRESS "):
                    p = ln.split(" ", 2)
                    try:
                        self.progress.emit(float(p[1]), p[2] if len(p) > 2 else "")
                    except ValueError:
                        pass
                else:
                    self.line.emit(ln)
            rc = self.proc.wait()
            if self._cancel.is_set():
                raise RuntimeError("cancelled")
            if rc != 0:
                raise RuntimeError(self.failure_message(rc))
            if self.result_file:
                import json
                if not os.path.exists(self.result_file):
                    raise RuntimeError("the process ended (exit code 0) without writing its result %s:\n%s"
                                       % (self.result_file, "\n".join(self.log[-20:])))
                with open(self.result_file, encoding="utf-8") as fh:
                    self.result = json.load(fh)
            self.finished_ok.emit(self.result)
        except Exception as e:
            self.error = str(e)
            self.failed.emit(self.error)

    def failure_message(self, rc):
        """First line = the runner's own message (error.json in the working folder, else an 'RDERROR' line), else a
        statement that the process ended without one; then the exit code and the end of its output."""
        import json
        msg = None
        ej = os.path.join(self.cwd or "", "error.json")
        if self.cwd and os.path.exists(ej):
            try:
                with open(ej, encoding="utf-8") as fh:
                    msg = json.load(fh).get("error")
            except Exception:
                msg = None
        if msg is None:
            msg = next((ln[8:] for ln in reversed(self.log) if ln.startswith("RDERROR ")), None)
        if msg is None:
            msg = ("the FEM process ended without an error message (killed, out of memory, or a crash of a program it "
                   "ran)")
        return "%s\n(exit code %d (0x%08X); last output lines:)\n%s" % (msg, rc, rc & 0xFFFFFFFF,
                                                                      "\n".join(self.log[-25:]))


def freecadcmd():
    import FreeCAD as App
    home = App.getHomePath()
    for p in (os.path.join(home, "bin", "FreeCADCmd.exe"), os.path.join(home, "bin", "freecadcmd.exe"),
              os.path.join(home, "bin", "FreeCADCmd"), os.path.join(home, "bin", "freecadcmd")):
        if os.path.exists(p):
            return p
    raise RuntimeError("FreeCADCmd not found under %s" % home)
