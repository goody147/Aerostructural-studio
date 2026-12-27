# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""Dockable matplotlib result panels: Campbell diagram, unbalance response, frequency response, nonlinear run-up,
multibody analysis."""
from __future__ import annotations

import math
import os

import numpy as np
import FreeCAD as App
import FreeCADGui as Gui
from PySide import QtCore, QtGui

try:
    from PySide import QtWidgets
except ImportError:                 # FreeCAD's PySide module has the widgets in QtGui
    QtWidgets = QtGui

from matplotlib.figure import Figure
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg, NavigationToolbar2QT

from . import jobs

_DOCKS = {}
FW_COLOR, BW_COLOR = "#1f5fa8", "#7a7a7a"
COLORS = ["#1f5fa8", "#c0392b", "#2e8b57", "#e08a1e", "#7a3fa0", "#555555", "#17a2b8", "#a0522d"]
STYLES = ["-", "--", "-.", ":"]


def get_dock(cls):
    """The single dock of a class (created and added to the main window on first use)."""
    d = _DOCKS.get(cls.__name__)
    if d is None or not _alive(d):
        mw = Gui.getMainWindow()
        d = cls(mw)
        mw.addDockWidget(QtCore.Qt.RightDockWidgetArea, d)
        others = [o for o in _DOCKS.values() if _alive(o) and o is not d]
        if others:
            mw.tabifyDockWidget(others[0], d)
        _DOCKS[cls.__name__] = d
        try:
            mw.resizeDocks([d], [700], QtCore.Qt.Horizontal)
        except Exception:
            pass
    d.show()
    d.raise_()
    return d


def _alive(w):
    try:
        w.objectName()
        return True
    except RuntimeError:
        return False


def _full_values(ax):
    """Tick labels with the full values, without an offset at the end of the axis."""
    for f in (ax.xaxis.get_major_formatter(), ax.yaxis.get_major_formatter()):
        if hasattr(f, "set_useOffset"):
            f.set_useOffset(False)


def _unit(u):
    return "µm" if u == "um" else u


def _with_unit(v, u):
    return "%.6g %s" % (v, _unit(u)) if u not in ("", "-") else "%.6g" % v


def _group_text(n):
    """How a history was shortened (jobs.thin)."""
    return "The curves give the smallest and the largest of each %d stored samples." % n if n and n > 1 else ""


def _look(k):
    """Color and line style of curve k: 32 different pairs."""
    return dict(color=COLORS[k % len(COLORS)], ls=STYLES[(k + k // len(COLORS)) % len(STYLES)])


def _legend(ax):
    """Legend above the axes, in as many columns as its longest label allows."""
    labels = ax.get_legend_handles_labels()[1]
    if labels:
        ncol = max(1, min(len(labels), 6, 95 // (max(map(len, labels)) + 8)))
        ax.legend(loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=ncol, fontsize=8, frameon=False,
                  borderaxespad=0.2, handlelength=2.6)


class ResultDock(QtWidgets.QDockWidget):
    TITLE = "Result"
    EXPORT_STEM = "result"

    def __init__(self, parent=None):
        super().__init__(self.TITLE, parent)
        self.setObjectName("RotorDyn_" + type(self).__name__)
        self.result = None
        w = QtWidgets.QWidget()
        lay = QtWidgets.QVBoxLayout(w)
        lay.setContentsMargins(2, 2, 2, 2)
        self.controls = QtWidgets.QHBoxLayout()
        lay.addLayout(self.controls)
        self.fig = Figure(figsize=(6.4, 4.6), dpi=100, constrained_layout=True)
        self.canvas = FigureCanvasQTAgg(self.fig)
        self.canvas.setMinimumSize(600, 420)
        lay.addWidget(self.canvas, 1)
        bar = QtWidgets.QHBoxLayout()
        self.toolbar = NavigationToolbar2QT(self.canvas, w)
        bar.addWidget(self.toolbar)
        bar.addStretch(1)
        for ext in ("json", "csv", "mat"):
            b = QtWidgets.QPushButton("Export ." + ext)
            b.clicked.connect(lambda checked=False, e=ext: self.export_dialog(e))
            bar.addWidget(b)
        lay.addLayout(bar)
        self.info = QtWidgets.QLabel("")
        self.info.setWordWrap(True)
        lay.addWidget(self.info)
        self.setWidget(w)
        self.build_controls()

    def build_controls(self):
        pass

    def set_result(self, result):
        self.result = result
        self.update_controls()
        self.redraw()

    def update_controls(self):
        pass

    def redraw(self):
        pass

    def export(self, path):
        return jobs.export_result(self.result, path)

    def export_dialog(self, ext):
        if self.result is None:
            return
        start = os.path.join(os.path.expanduser("~"), "%s.%s" % (self.EXPORT_STEM, ext))
        path, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Export result", start, "*.%s" % ext)
        if path:
            self.export(path)
            App.Console.PrintMessage("RotorDyn: result written to %s\n" % path)

    def save_png(self, path, dpi=120):
        self.fig.savefig(path, dpi=dpi)
        return path


# ============================================================================================ Campbell
class CampbellDock(ResultDock):
    TITLE = "RotorDyn: Campbell diagram"
    EXPORT_STEM = "campbell"
    mode_requested = QtCore.Signal(float, float)

    def build_controls(self):
        self.cb_bw = QtWidgets.QCheckBox("backward branches")
        self.cb_bw.setChecked(True)
        self.cb_crit = QtWidgets.QCheckBox("response-peak critical speeds")
        self.cb_crit.setChecked(True)
        for c in (self.cb_bw, self.cb_crit):
            c.stateChanged.connect(lambda *_: self.redraw())
            self.controls.addWidget(c)
        self.controls.addStretch(1)
        self.controls.addWidget(QtWidgets.QLabel("click a root: mode shape"))
        self.canvas.mpl_connect("button_press_event", self._click)

    def _click(self, ev):
        if self.result is None or ev.inaxes is None or ev.button != 1 or self.toolbar.mode:
            return
        rows = self.result["rows"]
        x0, x1 = ev.inaxes.get_xlim()
        y0, y1 = ev.inaxes.get_ylim()
        d = [((r["rpm"] - ev.xdata) / (x1 - x0)) ** 2 + ((r["hz"] - ev.ydata) / (y1 - y0)) ** 2 for r in rows]
        k = int(np.argmin(d))
        if d[k] < 0.03 ** 2:
            self.mode_requested.emit(float(rows[k]["rpm"]), float(rows[k]["hz"]))

    def redraw(self):
        self.fig.clear()
        ax = self.fig.add_subplot(111)
        r = self.result
        if r is None:
            self.canvas.draw_idle()
            return
        fmax = r["fmax_hz"] if math.isfinite(r["fmax_hz"]) else max(row["hz"] for row in r["rows"])
        rpm_max = max(r["rpm"])
        lab_fw = lab_bw = True
        for br in r["branches"]:
            if len(br["rpm"]) < 1:
                continue
            fw = float(np.mean(br["fwd_frac"])) > 0.5
            if not fw and not self.cb_bw.isChecked():
                continue
            ax.plot(br["rpm"], br["hz"], "-" if fw else "--", color=FW_COLOR if fw else BW_COLOR,
                    lw=1.6 if fw else 1.1, marker="." if len(br["rpm"]) < 30 else None, ms=3,
                    label=("forward whirl" if fw and lab_fw else "backward whirl" if not fw and lab_bw else None))
            if fw:
                lab_fw = False
            else:
                lab_bw = False
        x1 = min(rpm_max, 60.0 * fmax)
        ax.plot([0, x1], [0, x1 / 60.0], "-", color="#c0392b", lw=1.2, label="1x")
        if r.get("crossings"):
            xs = [c["rpm"] for c in r["crossings"]]
            ax.plot(xs, [c["hz"] for c in r["crossings"]], "o", mfc="none", mec="#c0392b", ms=7,
                    label="forward crossings")
            left = False                                   # side of the 1x line on which the last label is
            for k, c in enumerate(r["crossings"]):
                near = k > 0 and c["rpm"] - xs[k - 1] < 0.08 * rpm_max
                left = near and not left or c["rpm"] > 0.945 * rpm_max
                ax.annotate("%.0f" % c["rpm"], (c["rpm"], c["hz"]), textcoords="offset points",
                            xytext=(-5, 4) if left else (5, -11), ha="right" if left else "left",
                            fontsize=8, color="#c0392b")
        cr = r.get("critical")
        if cr and self.cb_crit.isChecked():
            last = -rpm_max
            for k, c in enumerate(cr["critical_rpm"]):
                ax.axvline(c, color="#2e8b57", ls=":", lw=1.2,
                           label="response-peak critical speeds" if k == 0 else None)
                if c - last > 0.02 * rpm_max:              # the text below the diagram lists all of them
                    top = c / 60.0 < 0.5 * fmax            # away from the 1x line and the labels of its crossings
                    ax.annotate("%.0f" % c, (c, fmax if top else 0.0), textcoords="offset points",
                                xytext=(-3, -4 if top else 4), fontsize=8, color="#2e8b57", rotation=90,
                                va="top" if top else "bottom", ha="right")
                    last = c
        ax.set_xlim(0, rpm_max)
        ax.set_ylim(0, fmax)
        ax.set_xlabel("Speed [rpm]")
        ax.set_ylabel("Whirl frequency [Hz]")
        ax.grid(True, alpha=0.3)
        _legend(ax)
        self.fig.suptitle("Campbell diagram: %s" % r.get("model", ""), fontsize=10)
        self.canvas.draw_idle()
        txt = "%d speeds, %d roots, %.1f s." % (len(r["rpm"]), len(r["rows"]), r.get("runtime_s", 0))
        if r.get("crossings"):
            txt += "  Forward crossings of 1x [rpm]: " + ", ".join("%.1f" % c["rpm"] for c in r["crossings"])
        if cr:
            txt += "  Critical speeds by response peaks [rpm]: " + ", ".join("%.0f" % c for c in cr["critical_rpm"])
        self.info.setText(txt)


# ============================================================================================ unbalance
GROUPS = [("Bearing loads", lambda k, kind: k.startswith("F:") and kind == "bearing"),
          ("Frame loads", lambda k, kind: k.startswith("F:") and kind == "frame"),
          ("Mount loads", lambda k, kind: k.startswith("F:") and kind == "mount"),
          ("All link forces", lambda k, kind: k.startswith("F:")),
          ("Link moments", lambda k, kind: k.startswith("M:")),
          ("Sensors", lambda k, kind: k.startswith("S:")),
          ("Disk orbits", lambda k, kind: k.startswith("D:"))]


class UnbalanceDock(ResultDock):
    TITLE = "RotorDyn: unbalance response"
    EXPORT_STEM = "unbalance"

    def build_controls(self):
        self.case = QtWidgets.QComboBox()
        self.group = QtWidgets.QComboBox()
        self.group.addItems([g[0] for g in GROUPS])
        self.logy = QtWidgets.QCheckBox("log scale")
        self.controls.addWidget(QtWidgets.QLabel("case"))
        self.controls.addWidget(self.case)
        self.controls.addWidget(QtWidgets.QLabel("outputs"))
        self.controls.addWidget(self.group)
        self.controls.addWidget(self.logy)
        self.controls.addStretch(1)
        self.case.currentIndexChanged.connect(lambda *_: self.redraw())
        self.group.currentIndexChanged.connect(lambda *_: self.redraw())
        self.logy.stateChanged.connect(lambda *_: self.redraw())

    def update_controls(self):
        self.case.blockSignals(True)
        self.case.clear()
        self.case.addItems(list(self.result["cases"]))
        self.case.blockSignals(False)

    def select(self, case=None, group=None):
        if case is not None:
            self.case.setCurrentText(case)
        if group is not None:
            self.group.setCurrentText(group)
        self.redraw()

    def redraw(self):
        self.fig.clear()
        ax = self.fig.add_subplot(111)
        r = self.result
        if r is None or not r["cases"]:
            self.canvas.draw_idle()
            return
        cn = self.case.currentText() or next(iter(r["cases"]))
        gname = self.group.currentText()
        test = dict(GROUPS)[gname]
        rpm = np.asarray(r["rpm"])
        units = set()
        lines = []
        for on, v in r["cases"][cn].items():
            if not test(on, r["kinds"].get(on, "")):
                continue
            a = np.asarray(v["amp"])
            u = r["units"].get(on, "")
            if u == "m":
                a = a * 1e6
                u = "µm"
            units.add(u)
            ax.plot(rpm, a, lw=1.3, label=on.split(":", 1)[1], **_look(len(lines)))
            lines.append(on)
        ax.set_xlabel("Speed [rpm]")
        ax.set_ylabel("%s amplitude%s [%s]" % (gname, " (%s)" % r["comp"] if r["comp"] != "y" else "",
                                               ", ".join(sorted(units)) or "-"))
        if self.logy.isChecked():
            ax.set_yscale("log")
        ax.set_xlim(rpm[0], rpm[-1])
        ax.grid(True, alpha=0.3)
        _legend(ax)
        self.fig.suptitle("Unbalance response, case %s (%s)" % (cn, ", ".join(r["case_def"].get(cn, []))), fontsize=10)
        self.canvas.draw_idle()
        mx = ["%s %.4g" % (on.split(":", 1)[1], r["max"][cn][on]) for on in lines]
        self.info.setText("Maxima over speed [%s]: %s.  %d speeds, %.1f s." % (
            ", ".join(sorted(set(r["units"].get(o, "") for o in lines))), "; ".join(mx), len(rpm),
            r.get("runtime_s", 0)))


# ============================================================================================ FRF
class FrfDock(ResultDock):
    TITLE = "RotorDyn: frequency response"
    EXPORT_STEM = "frf"

    def build_controls(self):
        self.group = QtWidgets.QComboBox()
        self.group.addItems(["Stations", "Sensors", "Link forces", "All"])
        self.controls.addWidget(QtWidgets.QLabel("outputs"))
        self.controls.addWidget(self.group)
        self.controls.addStretch(1)
        self.group.currentIndexChanged.connect(lambda *_: self.redraw())

    def update_controls(self):
        r = self.result
        if any(k.startswith("X:") for k in r["outputs"]):
            self.group.setCurrentText("Stations")
        elif any(k.startswith("S:") for k in r["outputs"]):
            self.group.setCurrentText("Sensors")

    def redraw(self):
        self.fig.clear()
        r = self.result
        if r is None:
            self.canvas.draw_idle()
            return
        ax1 = self.fig.add_subplot(211)
        ax2 = self.fig.add_subplot(212, sharex=ax1)
        pre = {"Stations": ("X:",), "Sensors": ("S:",), "Link forces": ("F:",), "All": ("X:", "S:", "F:")}[
            self.group.currentText()]
        f = np.asarray(r["freq_hz"])
        n = 0
        for on, v in r["outputs"].items():
            if not on.startswith(pre):
                continue
            ax1.semilogy(f, np.maximum(v["amp"], 1e-300), lw=1.2, label="%s [%s]" % (on.split(":", 1)[1],
                                                                                  r["units"].get(on, "")), **_look(n))
            ph = np.asarray(v["phase_deg"], float).copy()
            jump = np.where(np.abs(np.diff(ph)) > 180.0)[0]
            ax2.plot(np.insert(f, jump + 1, np.nan), np.insert(ph, jump + 1, np.nan), lw=1.0, **_look(n))
            n += 1
        ax1.set_ylabel("Magnitude")
        ax2.set_ylabel("Phase [deg]")
        ax2.set_xlabel("Frequency [Hz]")
        ax2.set_ylim(-180, 180)
        ax2.set_yticks([-180, -90, 0, 90, 180])
        for a in (ax1, ax2):
            a.grid(True, alpha=0.3, which="both")
        ax1.set_xlim(f[0], f[-1])
        _legend(ax1)
        at = r["at"]
        self.fig.suptitle("Response to a unit %s at %s%s, rotor %.0f rpm, component %s" % (
            "force" if r["direction"] in ("y", "z", "fwd", "bwd") else "moment", at["body"],
            "" if at["x"] is None else " x = %.4g m" % at["x"], r["rpm"], r["comp"]), fontsize=10)
        self.canvas.draw_idle()
        pk = []
        for on, v in r["outputs"].items():
            if on.startswith(pre) and v["peaks"]:
                pk.append("%s: %s" % (on.split(":", 1)[1], ", ".join("%.2f" % p[0] for p in v["peaks"][:6])))
        self.info.setText("Peaks [Hz]  " + ";  ".join(pk[:6]) + ("  (%.1f s)" % r.get("runtime_s", 0)))


# ============================================================================================ nonlinear run-up
NL_VIEWS = ["eccentricity range", "journal orbit", "1x tracking", "peak value", "run-up vs run-down",
            "time history"]


class NonlinearDock(ResultDock):
    """Nonlinear run-up result: eccentricity range of the nonlinear links over speed, journal orbits at
    chosen speeds, 1x tracking and peak values of the link forces / sensors / disks, run-up against run-down,
    decimated time histories."""
    TITLE = "RotorDyn: nonlinear run-up"
    EXPORT_STEM = "nonlinear_runup"

    def build_controls(self):
        self.view = QtWidgets.QComboBox()
        self.view.addItems(NL_VIEWS)
        self.chan = QtWidgets.QComboBox()
        self.run = QtWidgets.QComboBox()
        self.logy = QtWidgets.QCheckBox("log")
        for lab, w in (("view", self.view), ("channel", self.chan), ("run", self.run)):
            self.controls.addWidget(QtWidgets.QLabel(lab))
            self.controls.addWidget(w)
        self.controls.addWidget(self.logy)
        self.controls.addStretch(1)
        self.view.currentIndexChanged.connect(lambda *_: (self.update_channels(), self.redraw()))
        self.chan.currentIndexChanged.connect(lambda *_: self.redraw())
        self.run.currentIndexChanged.connect(lambda *_: self.redraw())
        self.logy.stateChanged.connect(lambda *_: self.redraw())

    def update_controls(self):
        self.run.blockSignals(True)
        self.run.clear()
        self.run.addItems(list(self.result.get("runs", {})))
        self.run.blockSignals(False)
        self.update_channels()

    def _channels(self):
        r = self.result
        if not r or not r.get("runs"):
            return []
        cur = next(iter(r["runs"].values()))["curves"]
        v = self.view.currentText()
        if v == "eccentricity range":
            return ["all"] + sorted({k.split("|")[0] for k in cur if k.startswith("eps:")})
        if v == "journal orbit":
            out = []
            for rn, rr in r["runs"].items():
                for ln, d in rr.get("orbits", {}).items():
                    out += ["%s @ %s rpm" % (ln, s) for s in d]
            return sorted(set(out), key=lambda s: (s.split(" @ ")[0], float(s.split(" @ ")[1].split()[0])))
        if v == "time history":
            h = next(iter(r["runs"].values())).get("history", {})
            return [k for k in h if k not in ("t", "rpm") and not k.endswith("|z")]
        groups = ["bearing links", "frames", "mounts", "nonlinear forces", "sensors", "disks"]
        names = sorted({k.split("|")[0] for k in cur if k.endswith("|1x") or k.endswith("|max")})
        return groups + [n for n in names if not n.startswith(("eps:", "fn:"))]

    def update_channels(self):
        shown = self.chan.currentText()
        self.chan.blockSignals(True)
        self.chan.clear()
        self.chan.addItems(self._channels())
        if shown:
            self.chan.setCurrentText(shown)
        self.chan.blockSignals(False)

    def select(self, view=None, channel=None, run=None):
        if view is not None:
            self.view.setCurrentText(view)
            self.update_channels()
        if channel is not None:
            self.chan.setCurrentText(channel)
        if run is not None:
            self.run.setCurrentText(run)
        self.redraw()

    def _group(self, sel, cur):
        kinds = self.result.get("kinds", {})
        test = {"bearing links": lambda n: n.startswith("link:") and kinds.get(n) == "bearing",
                "frames": lambda n: n.startswith("link:") and kinds.get(n) == "frame",
                "mounts": lambda n: n.startswith("link:") and kinds.get(n) == "mount",
                "nonlinear forces": lambda n: n.startswith("nl:"),
                "sensors": lambda n: n.startswith("sensor:"), "disks": lambda n: n.startswith("disk:")}.get(sel)
        names = sorted({k.split("|")[0] for k in cur})
        return [n for n in names if test(n)] if test else [sel]

    @staticmethod
    def _scale(unit):
        return (1e6, "µm") if unit == "m" else (1.0, unit)

    def redraw(self):
        self.fig.clear()
        ax = self.fig.add_subplot(111)
        r = self.result
        if not r or not r.get("runs"):
            self.canvas.draw_idle()
            return
        v, sel = self.view.currentText(), self.chan.currentText()
        rn = self.run.currentText() or next(iter(r["runs"]))
        runs = r["runs"]
        cur = runs[rn]["curves"]
        rpm = np.asarray(cur["rpm_mid"], float)
        arr = lambda x: np.array([np.nan if a is None else a for a in x], float)   # noqa: E731
        info = []
        if v == "eccentricity range":
            names = sorted({k.split("|")[0] for k in cur if k.startswith("eps:")}) if sel in ("all", "") else [sel]
            for rk, rr in runs.items():
                c = rr["curves"]
                for n in names:
                    lo, hi = arr(c[n + "|min"]), arr(c[n + "|max"])
                    col = FW_COLOR if rk == "up" else "#c0392b"
                    ax.fill_between(rpm, lo, hi, color=col, alpha=0.25, lw=0)
                    ax.plot(rpm, hi, color=col, lw=1.0, label="%s %s max" % (n[4:], rk))
                    ax.plot(rpm, lo, color=col, lw=1.0, ls="--", label="%s %s min" % (n[4:], rk))
                    info.append("%s %s: %.3f - %.3f" % (n[4:], rk, np.nanmin(lo), np.nanmax(hi)))
            ax.axhline(1.0, color="k", lw=0.8, ls=":")
            ax.set_ylabel("Journal eccentricity ratio [-]")
            ax.set_xlabel("Speed [rpm]")
            self.fig.suptitle("Eccentricity range per %.0f-rpm bin (1 = bore)" % r.get("bin_rpm", 100.0), fontsize=10)
        elif v == "journal orbit" and " @ " in sel:
            ln, sp = sel.split(" @ ")
            sp = sp.split()[0]
            law = next((l for l, n in zip(r["info"]["laws"], r["info"]["nonlinear_links"]) if n == ln), {})
            c = float(law.get("c", 0.0))
            off = law.get("offset", [0.0, 0.0])
            for rk, rr in runs.items():
                ob = rr.get("orbits", {}).get(ln, {}).get(sp)
                if ob is None:
                    continue
                ax.plot(1e6 * np.asarray(ob[0]), 1e6 * np.asarray(ob[1]), lw=1.2,
                        color=FW_COLOR if rk == "up" else "#c0392b", label=rk)
            if c > 0:
                th = np.linspace(0, 2 * np.pi, 361)
                ax.plot(1e6 * (off[0] + c * np.cos(th)), 1e6 * (off[1] + c * np.sin(th)), "k-", lw=0.8,
                        label="clearance")
            ax.set_aspect("equal", adjustable="datalim")
            ax.set_xlabel("y [µm]")
            ax.set_ylabel("z [µm]")
            self.fig.suptitle("Journal orbit relative to the hub, %s at %s rpm" % (ln, sp), fontsize=10)
        elif v == "time history":
            h = runs[rn].get("history", {})
            if sel in h:
                t = np.asarray(h["t"], float)
                if sel.endswith("|y") and sel[:-2] + "|z" in h:
                    y = np.abs(arr(h[sel]) + 1j * arr(h[sel[:-2] + "|z"]))
                    lab = "|%s|" % sel[:-2]
                else:
                    y = arr(h[sel])
                    lab = sel
                sc, u = self._scale(r.get("units", {}).get(sel.split("|")[0], ""))
                ax.plot(t, sc * y, lw=0.6, color=FW_COLOR)
                ax.set_xlabel("Time [s]")
                ax.set_ylabel("%s [%s]" % (lab, u))
                ax2 = ax.twinx()
                ax2.plot(t, h["rpm"], color="#7a7a7a", lw=0.8)
                ax2.set_ylabel("Speed [rpm]")
                self.fig.suptitle("Time history, run-%s" % rn if r.get("rundown") else "Time history", fontsize=10)
                info.append(_group_text(runs[rn].get("history_group")).rstrip("."))
        else:
            metric = "1x" if v in ("1x tracking", "run-up vs run-down") else "max"
            names = self._group(sel, cur)
            units = set()
            plot_runs = list(runs) if v == "run-up vs run-down" else [rn]
            for rk in plot_runs:
                c = runs[rk]["curves"]
                for j, n in enumerate(names):
                    key = "%s|%s" % (n, metric)
                    if key not in c:
                        continue
                    sc, u = self._scale(r.get("units", {}).get(n, ""))
                    units.add(u)
                    y = sc * arr(c[key])
                    look = _look(j) if len(plot_runs) == 1 else dict(color=COLORS[j % len(COLORS)],
                                                                     ls="-" if rk == "up" else "--")
                    ax.plot(rpm, y, lw=1.3, label="%s %s" % (n.split(":", 1)[1], rk) if len(plot_runs) > 1 else
                            n.split(":", 1)[1], **look)
                    if np.any(np.isfinite(y)):
                        k = int(np.nanargmax(y))
                        info.append("%s %s %.4g @ %.0f rpm" % (n.split(":", 1)[1], rk, y[k], rpm[k]))
            ax.set_xlabel("Speed [rpm]")
            ax.set_ylabel("%s %s [%s]" % (sel, "1x amplitude" if metric == "1x" else "peak |value| per bin",
                                          ", ".join(sorted(units)) or "-"))
            what = "1x tracking" if metric == "1x" else "Peak value per %.0f-rpm bin" % r.get("bin_rpm", 100)
            self.fig.suptitle(what + (" (run-up solid, run-down dashed)" if len(plot_runs) > 1 else ""), fontsize=10)
            if self.logy.isChecked():
                ax.set_yscale("log")
        _full_values(ax)
        ax.grid(True, alpha=0.3)
        _legend(ax)
        self.canvas.draw_idle()
        sc = runs[rn]["scalars"]
        self.info.setText("Case %s, model %s.  %s.  Run %s: %.1f s wall, Newton max %d iterations, %d failed steps, "
                          "energy residual %.1e.  %s" % (r.get("case_name", ""), r.get("model", ""),
                                                         "; ".join(info[:6]) or "-", rn, sc["wall_s"], sc["nit_max"],
                                                         sc["nfail"], sc["energy_residual_rel"],
                                                         " ".join(r.get("warnings", []))))


# ============================================================================================ multibody analysis
MB_VIEWS = ["Campbell diagram", "time history", "curves over the speed", "mean values at the end"]
MB_KINDS = {"max": "largest value", "min": "smallest value", "1x": "synchronous part", "0x": "mean"}


class MultibodyDock(ResultDock):
    """Result of the multibody analysis: its modes over the speed with those of the lateral model; time histories of a
    group of quantities or of one; the curves of a run-up over the speed; mean values at the end of a time run."""
    TITLE = "RotorDyn: multibody analysis"
    EXPORT_STEM = "multibody_result"

    def build_controls(self):
        self.view = QtWidgets.QComboBox()
        self.view.addItems(MB_VIEWS)
        self.chan = QtWidgets.QComboBox()
        self.chan.setMinimumWidth(290)
        self.cb_lat = QtWidgets.QCheckBox("only modes with a lateral mode")
        self.cb_rel = QtWidgets.QCheckBox("% of the first value")
        for lab, w in (("view", self.view), ("quantity", self.chan)):
            self.controls.addWidget(QtWidgets.QLabel(lab))
            self.controls.addWidget(w)
        self.controls.addWidget(self.cb_lat)
        self.controls.addWidget(self.cb_rel)
        self.controls.addStretch(1)
        self.view.currentIndexChanged.connect(lambda *_: (self.update_channels(), self.redraw()))
        self.chan.currentIndexChanged.connect(lambda *_: self.redraw())
        self.cb_lat.stateChanged.connect(lambda *_: self.redraw())
        self.cb_rel.stateChanged.connect(lambda *_: self.redraw())

    def update_controls(self):
        r = self.result or {}
        self.view.blockSignals(True)
        self.view.setCurrentIndex(0 if r.get("analysis") == "campbell" else 1)
        self.view.blockSignals(False)
        self.update_channels()

    def _channels(self):
        r, v = self.result or {}, self.view.currentText()
        if v == "time history":
            return list(r.get("groups", {})) + [k for k in r.get("history", {}) if k != "t"]
        return list(r.get("curve_units", {})) if v == "curves over the speed" else []

    def update_channels(self):
        now = self.chan.currentText()
        self.chan.blockSignals(True)
        self.chan.clear()
        self.chan.addItems(self._channels())
        if now:
            self.chan.setCurrentText(now)
        self.chan.blockSignals(False)
        v = self.view.currentText()
        self.chan.setEnabled(self.chan.count() > 0)
        self.cb_lat.setVisible(v == "Campbell diagram")
        self.cb_rel.setVisible(v == "time history")

    def select(self, view=None, channel=None, relative=None):
        if view is not None:
            self.view.setCurrentText(view)
            self.update_channels()
        if channel is not None:
            self.chan.setCurrentText(channel)
        if relative is not None:
            self.cb_rel.blockSignals(True)
            self.cb_rel.setChecked(bool(relative))
            self.cb_rel.blockSignals(False)
        self.redraw()

    def export(self, path):
        from .mbjobs import table
        curves = self.view.currentText() == "curves over the speed" and self.result.get("curves")
        return jobs.export_result(self.result, path, table(self.result, True) if curves else None)

    def redraw(self):
        self.fig.clear()
        r = self.result
        if not r:
            self.canvas.draw_idle()
            return
        ax = self.fig.add_subplot(111)
        draw = dict(zip(MB_VIEWS, (self._draw_modes, self._draw_history, self._draw_curves, self._draw_end)))
        info = draw[self.view.currentText()](ax, r)
        if ax.axison:
            _full_values(ax)
            ax.grid(True, alpha=0.3)
            _legend(ax)
        self.canvas.draw_idle()
        self.info.setText("%s %s" % (info or "-", " ".join(r.get("warnings", []))))

    @staticmethod
    def _empty(ax, text):
        ax.axis("off")
        ax.text(0.5, 0.5, text, ha="center", transform=ax.transAxes)
        return text

    def _draw_modes(self, ax, r):
        if r.get("analysis") != "campbell":
            return self._empty(ax, "the result is a time run and has no modes")
        lat = r["lateral_rows"]
        for name, color, mark, rows in (("forward", FW_COLOR, "o", [q for q in lat if q["fwd_frac"] >= 0.5]),
                                        ("backward", BW_COLOR, "s", [q for q in lat if q["fwd_frac"] < 0.5])):
            if rows:
                ax.plot([q["rpm"] for q in rows], [q["hz"] for q in rows], mark, mfc="none", mec=color, ms=8,
                        label="lateral model, " + name)
        rows = [q for q in r["rows"] if q.get("lateral")] if self.cb_lat.isChecked() else r["rows"]
        ax.plot([q["rpm"] for q in rows], [q["hz"] for q in rows], "x", color="#c0392b", ms=6, mew=1.4,
                label="multibody model")
        rmax, fmax = max(r["rpm"]) or 1.0, r["fmax_hz"]
        x1 = min(rmax, 60.0 * fmax)
        ax.plot([0, x1], [0, x1 / 60.0], "-", color="#888888", lw=1.0, label="1x")
        ax.set_xlim(-0.02 * rmax, 1.02 * rmax)
        hz = [q["hz"] for q in rows + lat]
        ax.set_ylim(0, min(fmax, 1.08 * max(hz)) if hz else fmax)
        ax.set_xlabel("Speed [rpm]")
        ax.set_ylabel("Frequency [Hz]")
        self.fig.suptitle("Modes over the speed: %s" % r.get("name", ""), fontsize=10)
        info = "%d modes at %d speeds." % (len(r["rows"]), len(r["rpm"]))
        c = r.get("compare")
        if c and c["paired"]:
            info += " %d of the %d lateral modes have a mode of the multibody model beside them; largest difference " \
                    "of the frequencies %.3g Hz (%.2g %%)." % (c["paired"], c["paired"] + c["unpaired"],
                                                              c["max_abs_df_hz"], 100.0 * c["max_rel_df"])
        return info

    def _draw_history(self, ax, r):
        h, sel = r.get("history", {}), self.chan.currentText()
        names = r.get("groups", {}).get(sel, [sel] if sel in h else [])
        if not names:
            return self._empty(ax, "the result has no time history")
        units, end = r.get("units", {}), r.get("end_state", {})
        rel, u0 = self.cb_rel.isChecked(), units.get(names[0], "")
        other = [n for n in names if units.get(n, "") != u0 and not rel]
        t = np.asarray(h["t"], float)
        for k, n in enumerate(n for n in names if n not in other):
            y = np.asarray(h[n], float)
            if rel:
                y = 100.0 * y / y[0] if y[0] != 0 else y * np.nan
            ax.plot(t, y, lw=1.0, label=n, **_look(k))
        ax.set_xlabel("Time [s]")
        ax.set_ylabel("%s [%s]" % (sel, "% of the first value" if rel else _unit(u0)))
        self.fig.suptitle("%s, %s" % (r.get("name", ""), r.get("profile", "")), fontsize=10)
        info = "Mean values of the last %.3g s: " % r.get("end_window_s", 1.0) + "; ".join(
            "%s %s" % (n, _with_unit(end[n], units.get(n, ""))) for n in names if n in end)[:600] + ". " + _group_text(
            r.get("history_group"))
        if other:
            info += " Select one of the quantities with other units to draw it: %s." % ", ".join(other)
        return info

    def _draw_curves(self, ax, r):
        c, sel = r.get("curves"), self.chan.currentText()
        if not c or sel not in r.get("curve_units", {}):
            return self._empty(ax, "curves over the speed: the result of a run-up of a rotor has them")
        unit = r["curve_units"][sel]
        for k, kind in enumerate(q for q in MB_KINDS if "%s|%s" % (sel, q) in c):
            ax.plot(c["rpm"], np.asarray(c["%s|%s" % (sel, kind)], float), lw=1.3, label=MB_KINDS[kind], **_look(k))
        ax.set_xlabel("Speed [rpm]")
        ax.set_ylabel("%s [%s]" % (sel, _unit(unit)))
        self.fig.suptitle("%s, run-up" % r.get("name", ""), fontsize=10)
        y = np.asarray(c.get(sel + "|max", []), float)
        if not np.isfinite(y).any():
            return ""
        k = int(np.nanargmax(y))
        info = "Largest value %s near %.6g rpm." % (_with_unit(y[k], unit), c["rpm"][k])
        touch = [w for w, q in zip(c["rpm"], c.get(sel + "|contact", [])) if q > 0]
        return info + (" Contact between %.6g and %.6g rpm." % (min(touch), max(touch)) if touch else "")

    def _draw_end(self, ax, r):
        from .mbjobs import start_lines
        ax.axis("off")
        if r.get("analysis") == "campbell":
            rows = ["%9.1f rpm %12.6f Hz   damping ratio %+.3e" % (q["rpm"], q["hz"], q["zeta"]) for q in r["rows"]]
            title = "Modes of the multibody model"
        else:
            end, units = r.get("end_state", {}), r.get("units", {})
            rows = start_lines(r) + ["%-40s %14.6g %s" % (k, end[k], units.get(k, "")) for k in sorted(end)
                                     if "|" not in k]
            title = "Mean values of the last %.3g s" % r.get("end_window_s", 0.0)
        more = "\n(%d more rows in the exported table)" % (len(rows) - 60) if len(rows) > 60 else ""
        ax.text(0.0, 1.0, "\n".join(rows[:60]) + more, family="monospace", fontsize=7, va="top", transform=ax.transAxes)
        self.fig.suptitle(title, fontsize=10)
        run = r.get("run")
        return "%d steps, wall time %.1f s." % (run["steps"], run["wall_s"]) if run else ""
