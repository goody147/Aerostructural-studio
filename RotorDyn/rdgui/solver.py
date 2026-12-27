# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""Runs the program rotordyn and reads its result files (no FreeCAD, no Qt).

    r = run(text, progress=..., cancel=...)      runs a deck in a folder of its own and returns its Results
    t = r.table("WHIRL_campbell")                a result file as columns: t["speed"], t.names, len(t)
    complete(model)                              adds the segments, nodes, masses and found disks to a model

The program writes its results into files, so a run needs no other coupling than the deck. A cancelled run ends the
process. The folder of a run is removed when its Results are closed, unless a folder is given or the run failed, in
which case the message names it.
"""
from __future__ import annotations

import csv
import io
import os
import queue
import re
import shutil
import subprocess
import tempfile
import threading
import time
from typing import Callable, Dict, List, Optional

import numpy as np

from . import deckmodel as D
from . import locations

RPM = np.pi / 30.0
_ANALYSIS = re.compile(r"analysis (\S+) \(")          # line of the log at the start of an analysis
# progress of an analysis: a share of it, the runs of a study, or the steps of a time analysis
_SHARE = re.compile(r"\s+(?:(\d+) %|run (\d+) of (\d+)|t = \S+ s \((\d+) of (\d+) steps\))$")
# keywords in the warnings of the program and the words for them in the panels
_WORDS = (("use @REFINE_PEAKS {YES}", 'use the option "refine peaks"'), (" (@PROMINENCE)", ""),
          ("give the model a @DAMPING", "give the supports a damping"))


class Cancelled(Exception):
    pass


class SolverError(RuntimeError):
    pass


class Table:
    """Columns of a result file by name; a column of numbers is an array, any other a list of texts."""

    def __init__(self, path):
        with open(path, encoding="utf-8", newline="") as fh:
            head = fh.readline()
            body = fh.read()
        self.names: List[str] = next(csv.reader([head])) if head.strip() else []
        self._col: Dict[str, object] = {}
        try:
            a = np.zeros((0, len(self.names)))
            if body.strip():
                a = np.loadtxt(io.StringIO(body), delimiter=",", ndmin=2)
            self.n = a.shape[0]
            for k, c in enumerate(self.names):
                self._col[c] = a[:, k]
        except ValueError:
            rows = [r for r in csv.reader(io.StringIO(body)) if r]
            self.n = len(rows)
            for k, c in enumerate(self.names):
                v = [r[k] for r in rows]
                try:
                    self._col[c] = np.array([float(x) for x in v])
                except ValueError:
                    self._col[c] = v

    def __len__(self):
        return self.n

    def __getitem__(self, name):
        return self._col[name]

    def __contains__(self, name):
        return name in self._col

    def rows(self):
        return [dict(zip(self.names, r)) for r in zip(*(self._col[c] for c in self.names))]


class Results:
    """Result folder of a run. seconds: time of each analysis; notes: the notes of the log."""

    def __init__(self, folder, out, output, elapsed, seconds, temporary):
        self.folder, self.out, self.output, self.elapsed, self.temporary = folder, out, output, elapsed, temporary
        self.seconds = seconds

    def path(self, name):
        return os.path.join(self.out, name if os.path.splitext(name)[1] in (".csv", ".rdk", ".txt") else name + ".csv")

    def has(self, name):
        return os.path.isfile(self.path(name))

    def table(self, name) -> Table:
        return Table(self.path(name))

    @property
    def notes(self) -> List[str]:
        return [ln.strip()[6:] for ln in self.output if ln.strip().startswith("note: ")]

    def _lines_of(self, analysis, start):
        """Rest of the lines of one analysis with this start; None: those before the first analysis."""
        out, cur = [], None
        for ln in self.output:
            m = _ANALYSIS.match(ln)
            if m:
                cur = m.group(1)
            elif cur == analysis and ln.strip().startswith(start):
                out.append(ln.strip()[len(start):])
        return out

    def notes_of(self, analysis: Optional[str]) -> List[str]:
        """Notes of one analysis; None: the notes on the model, which come before the first analysis."""
        return self._lines_of(analysis, "note: ")

    def warnings_of(self, *analyses: Optional[str], names: Optional[Dict[str, str]] = None) -> List[str]:
        """Warnings on the analyses, each once and without the name of the analysis; None: on the model. names: the
        label of every deck name, for the text."""
        out = []
        for a in analyses:
            for w in self._lines_of(a, "warning: "):
                w = w[len(a) + 2:] if a and w.startswith(a + ": ") else w
                w = re.sub(r"\w+", lambda m: (names or {}).get(m.group(), m.group()), w)
                for deck, text in _WORDS:
                    w = w.replace(deck, text)
                if w not in out:
                    out.append(w)
        return out

    def close(self):
        if self.temporary:
            shutil.rmtree(self.folder, ignore_errors=True)

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()


def executable():
    exe = locations.rotordyn_exe()
    if not exe:
        raise SolverError("the program rotordyn was not found: give its path in the solver settings of the RotorDyn "
                          "menu or in the environment variable RD_ROTORDYN_EXE")
    return exe


def default_threads() -> int:
    """Threads for the speeds of a linear analysis: half of those of the computer, at most 8."""
    return min(8, max(1, (os.cpu_count() or 2) // 2))


def run(text: str, folder: Optional[str] = None, name: str = "model", threads: int = 1,
        progress: Optional[Callable] = None, cancel: Optional[Callable] = None,
        weights: Optional[Dict[str, float]] = None, exe: Optional[str] = None, repeats: int = 1) -> Results:
    """Runs a deck. folder: folder of the deck and of its results (default: a temporary one). threads: option -j of the
    program (the results do not depend on it). weights: share of each analysis in the progress (default: equal). exe:
    the program (default: the one of the settings). repeats: number of values of a parameter study, which runs the
    analyses once for each."""
    exe = exe or executable()
    temporary = folder is None
    if temporary:
        folder = tempfile.mkdtemp(prefix="rotordyn_")
    os.makedirs(folder, exist_ok=True)
    deck, out = os.path.join(folder, name + ".rdk"), os.path.join(folder, name + "_results")
    with open(deck, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)
    t0 = time.time()
    analyses = re.findall(r"@ANALYSIS_NAME\s*\{\s*([^}\s]+)\s*\}", text)
    w = {a: float((weights or {}).get(a, 1.0)) for a in analyses}
    total, before, cur = (sum(w.values()) or 1.0) * repeats, 0.0, None
    flags = getattr(subprocess, "CREATE_NO_WINDOW", 0)
    proc = subprocess.Popen([exe, deck, "-o", out, "--no-report", "-j", str(max(1, int(threads)))],
                            stdout=subprocess.PIPE, stderr=subprocess.PIPE, stdin=subprocess.DEVNULL, text=True,
                            encoding="utf-8", errors="replace", creationflags=flags)
    lines: "queue.Queue" = queue.Queue()

    def read(stream, key):
        for ln in stream:
            lines.put((key, ln.rstrip("\r\n")))
        lines.put((key, None))
    readers = [threading.Thread(target=read, args=a, daemon=True) for a in ((proc.stdout, "out"), (proc.stderr, "err"))]
    for r in readers:
        r.start()
    output, errors, still_open = [], [], 2
    seconds: Dict[str, float] = {}
    started = t0
    try:
        while still_open:
            if cancel is not None and cancel():
                raise Cancelled()
            try:
                key, ln = lines.get(timeout=0.1)
            except queue.Empty:
                continue
            if ln is None:
                still_open -= 1
                continue
            (output if key == "out" else errors).append(ln)
            if key == "err":
                continue
            m = _ANALYSIS.match(ln)
            if m:
                if cur:
                    before += w.get(cur, 0.0)
                    seconds[cur] = time.time() - started
                cur, started = m.group(1), time.time()
                if progress is not None:
                    progress(before / total, cur)
                continue
            m = _SHARE.match(ln)
            if m and cur and progress is not None:
                share, run, runs, step, steps = m.groups()
                f = float(share) / 100.0 if share else float(run or step) / float(runs or steps)
                progress((before + w.get(cur, 0.0) * f) / total, "%s: %.0f %%" % (cur, 100.0 * f))
        code = proc.wait()
    except BaseException:
        proc.kill()
        proc.wait()
        if temporary:
            shutil.rmtree(folder, ignore_errors=True)
        raise
    if code != 0:
        msg = next((e[7:] for e in errors if e.startswith("error: ")), "") or "\n".join(errors[-10:])
        if not msg:
            msg = "the program ended without a message (exit code %d); last lines:\n%s" % (
                code, "\n".join(output[-10:]))
        raise SolverError("%s\n(deck: %s)" % (msg, deck.replace("\\", "/")))
    if cur:
        seconds[cur] = time.time() - started
    if progress is not None:
        progress(1.0, "done")
    return Results(folder, out, output, time.time() - t0, seconds, temporary)


def self_test(exe: Optional[str] = None) -> str:
    """Natural frequency of a mass of 2 kg on a spring of 8 MN/m with the program; a text with the result."""
    text = """@POINT_BODY_DEFINITION { @POINT_BODY_NAME {MASS} { @MASS {2.0} @TRANSVERSE_INERTIA {0.1} } }
@LINK_DEFINITION {
    @LINK_NAME {SPRING} { @POINT_A {MASS} @POINT_B {GROUND} @STIFFNESS {8.0E6} @TILT_STIFFNESS {1.0E7} }
}
@ANALYSIS_DEFINITION { @ANALYSIS_NAME {TEST} { @ANALYSIS_TYPE {CAMPBELL} @SPEEDS {0.0} @NUMBER_OF_MODES {2} } }
"""
    with run(text, exe=exe or executable()) as r:
        f = float(r.table("TEST_campbell")["frequency_hz"][0])
        exact = 2000.0 / (2.0 * np.pi)
        if not abs(f / exact - 1.0) < 1e-9:
            raise SolverError("natural frequency of the test model %.9g Hz, exact value %.9g Hz" % (f, exact))
        return "natural frequency of the test model %.6f Hz, equal to the exact value (%.2f s)" % (f, r.elapsed)


# ================================================================================================ model tables
def complete(model: D.Model, cancel=None) -> List[str]:
    """Adds to the shafts of a model their segments, nodes and masses, and to its disks those that the program found
    in the profiles. Returns the notes of the program on the profiles."""
    model.disks = [d for d in model.disks if not d.found]
    with run(model.deck([D.model_data("DATA")]), cancel=cancel) as r:
        label = {v: k for k, v in model.names().items()}
        mats = {v: k for k, v in D._deck_names(list(model.materials)).items()}
        nodes, segs, bodies, disks = (r.table("DATA_" + k) for k in ("nodes", "segments", "bodies", "disks"))
        notes = [n for n in r.notes if n.startswith(("shaft ", "disk ", "web ", "profile "))]
    by = {s.name: s for s in model.shafts}
    for s in model.shafts:
        s.nodes, s.segments = [], []
    for b, x in zip(nodes["body"], nodes["x"]):
        if label[b] in by:
            by[label[b]].nodes.append(float(x))
    for q in segs.rows():
        by[label[q["body"]]].segments.append(D.Segment(
            q["x0"], q["x1"], mats[q["material"]], q["area"], q["inertia"], q["polar_inertia"], q["stiffness_area"],
            q["stiffness_inertia"], q["shear_coefficient"], q["mass"], q["outer_radius"], q["inner_radius"]))
    for q in bodies.rows():
        if label[q["body"]] in by:
            by[label[q["body"]]].mass_segments = q["segment_mass"]
            by[label[q["body"]]].mass_disks = 0.0
    found = []
    for q in disks.rows():
        if np.isfinite(q["core_radius"]):
            d = D.Disk(label.get(q["disk"], q["disk"]), D.Ref(label[q["body"]], q["x"]), q["mass"],
                       q["transverse_inertia"], q["polar_inertia"], True, q["x0"], q["x1"], q["core_radius"],
                       q["largest_radius"])
            by[d.at.body].mass_disks += d.m
            found.append(d)
    model.disks = found + model.disks
    return notes
