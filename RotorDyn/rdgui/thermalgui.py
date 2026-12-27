# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""GUI of the thermal-bow study: view providers, task panel, result dock, 3-D overlay, commands.

    ThermalBowPanel   inputs above (study object, shutdown temperatures, clearances, level, duration, runs, restart
                      time, run-up range), warnings and result text below; the program rotordyn runs the study
                      (thermalcase.thermal_job) and the ThermalBowDock shows its result
    ThermalBowDock    range of the bow against time (both flow forms, ranges of the inputs), sensitivity chart, bow
                      shape with the clearances, run-up of the bowed rotor, temperatures; the warning for a rotor
                      inside a casing stays visible above the figure
    BowOverlay        bowed rotor (scaled) in the 3-D view, colored by the top-bottom temperature difference

The result of a rotor inside a casing is a range: the cellular form agrees with the three-dimensional flow solution,
and the stagnant-cap form is the upper estimate that includes the measured excess of the sealed rig and the one to
design against.
"""
from __future__ import annotations

import html
import json
import os
import time

import numpy as np
import FreeCAD as App
import FreeCADGui as Gui
from PySide import QtCore, QtGui, QtWidgets

from . import factory as F
from . import icon
from . import objects as O
from . import locations
from . import thermal as TH
from . import thermalcase as TC
from .docks import ResultDock, get_dock
from .panels import _Panel, _ispin, _spin, show
from .viewproviders import _VP

VIEWS = ["bow against time (range)", "sensitivity of the largest bow", "bow shape and clearances",
         "run-up of the bowed rotor", "temperatures"]
# runs of the study: value stored in the document, text of the panel
RUNS = [("oat+corners", "every input at its two ends, and all together"), ("oat", "every input at its two ends"),
        ("centre", "recommended values only")]
STYLE = {"stagnant_cap": "-", "cellular": "--", "still_air": "-", "gas_node": "-"}
WARN_CSS = "QLabel { color: #7a1408; background: #fbeeea; border: 1px solid #c8553d; padding: 4px; }"


# ============================================================================================ view providers
class _VPThermal(_VP):
    def doubleClicked(self, vobj):
        show(ThermalBowPanel(self.Object.Document))
        return True


class VPThermalFilm(_VPThermal):
    ICON = "ThermalFilm"
    COLOR = (0.85, 0.45, 0.25)
    TRANSPARENCY = 80


class VPThermalCavity(_VPThermal):
    ICON = "ThermalCavity"


class VPThermalBow(_VPThermal):
    ICON = "ThermalBow"


# ============================================================================================ 3-D overlay
def show_bow_overlay(res, which="upper", scale=None):
    """Bowed rotor in the 3-D view: rings at the beam nodes displaced by scale x bow (along z), colored by the
    top-bottom temperature difference at that time. scale None: largest displacement = 0.4 of the largest radius.
    Returns (overlay, scale)."""
    from . import overlay as OV

    class BowOverlay(OV.Overlay):
        NAME = "thermal_bow"

    d = res["upper"] if which == "upper" else res["centre"][which]
    xs = np.asarray(res["x"]) * OV.MM
    w = np.asarray(d["shape_peak_um"]) * 1e-3                      # mm
    rr = np.maximum(np.asarray(res["r_out"]) * OV.MM, 1.0)
    wmax = float(np.abs(w).max()) or 1.0
    if scale is None:
        scale = 0.4 * float(rr.max()) / wmax
    dT = np.abs(np.asarray(d.get("dT_peak_K") or np.zeros(len(xs) - 1)))
    dTn = np.interp(xs, 0.5 * (xs[:-1] + xs[1:]), dT)
    col = OV.jet(dTn / (float(dTn.max()) or 1.0))
    ov = BowOverlay()
    sep, _, _ = OV._lineset([(xs[0], 0, 0), (xs[-1], 0, 0)], [2], width=1.0, color=(0.5, 0.5, 0.5))
    ov.root.addChild(sep)
    # outline of the straight rotor (top and bottom generators), grey
    z0 = np.zeros(len(xs))
    und = np.vstack([np.stack([xs, z0, rr], -1), np.stack([xs, z0, -rr], -1)])
    sep, _, _ = OV._lineset(und, [len(xs), len(xs)], width=1.0, color=(0.45, 0.45, 0.45))
    ov.root.addChild(sep)
    pts = [np.stack([xs, np.zeros(len(xs)), scale * w], -1)]
    cnt = [len(xs)]
    colors = col.tolist()
    for k in range(len(xs)):
        pts.append(OV._ring_pts(xs[k], 0.0, scale * w[k], rr[k]))
        cnt.append(OV.NRING + 1)
        colors += [col[k].tolist()] * (OV.NRING + 1)
    sep, _, _ = OV._lineset(np.vstack(pts), cnt, colors=colors, width=2.5)
    ov.root.addChild(sep)
    k = int(np.argmax(np.abs(w)))
    ov.root.addChild(OV._text((xs[k], 0.0, scale * w[k] + 1.3 * rr[k]),
                              "bow %.3g µm x %.0f; top-bottom up to %.3g K" % (1e3 * wmax, scale, float(dT.max())),
                              size=12))
    ov.attach()
    return ov, scale


# ============================================================================================ result dock
class ThermalBowDock(ResultDock):
    """Thermal-bow result: range of the bow against time, sensitivity chart, bow shape with clearances, run-up of
    the bowed rotor, temperatures."""
    TITLE = "RotorDyn: thermal bow"
    EXPORT_STEM = "thermal_bow"

    def build_controls(self):
        self.view = QtWidgets.QComboBox()
        self.view.addItems(VIEWS)
        self.logy = QtWidgets.QCheckBox("log")
        self.controls.addWidget(QtWidgets.QLabel("view"))
        self.controls.addWidget(self.view)
        self.controls.addWidget(self.logy)
        self.controls.addStretch(1)
        self.view.currentIndexChanged.connect(lambda *_: self.redraw())
        self.logy.stateChanged.connect(lambda *_: self.redraw())
        self.warn = QtWidgets.QLabel("")
        self.warn.setWordWrap(True)
        self.warn.setStyleSheet(WARN_CSS)
        self.warn.hide()
        self.widget().layout().insertWidget(1, self.warn)

    def select(self, view=None, log=None):
        if view is not None:
            self.view.setCurrentText(view)
        if log is not None:
            self.logy.setChecked(bool(log))
        self.redraw()

    def update_controls(self):
        w = (self.result or {}).get("warnings") or []
        main = [x for x in w if x.startswith(("Rotor inside a casing", "Open gas path"))]
        rest = [x for x in w if x not in main]
        if w:
            esc = lambda xs: "<br>".join(html.escape(x) for x in xs)          # noqa: E731
            self.warn.setText("<b>%s</b>%s" % (esc(main), ("<br>" if main and rest else "") + esc(rest)))
            self.warn.show()
        else:
            self.warn.hide()

    def export(self, path):
        from . import jobs
        return jobs.export_result(self.result, path)

    @staticmethod
    def _legend(ax, ncol=2):
        ax.legend(loc="lower left", bbox_to_anchor=(0.0, 1.01), ncol=ncol, fontsize=8, frameon=False,
                  borderaxespad=0.0)

    def redraw(self):
        fmt = TC.fmt
        self.fig.clear()
        r = self.result
        if not r:
            self.canvas.draw_idle()
            return
        v = self.view.currentText()
        ax = self.fig.add_subplot(111)
        forms = r["forms"]
        tm = np.asarray(r["t"]) / 60.0
        b = r["band"]
        info = ["largest bow %s to %s µm (%d runs), %.0f to %.0f min after shutdown; equivalent unbalance %s to %s "
                "g mm. Model values." % (fmt(b["peak_um"][0]), fmt(b["peak_um"][1]), b["runs"], b["t_peak"][0] / 60.0,
                                         b["t_peak"][1] / 60.0, fmt(r["unbalance_gmm"][0]), fmt(r["unbalance_gmm"][1]))]
        if v == VIEWS[0]:
            ax.fill_between(tm, b["lo_um"], b["hi_um"], color="0.85", lw=0, label="range of all runs")
            for f in forms:
                fb, c = r["form_band"][f], r["centre"][f]
                if b["runs"] > len(forms):
                    ax.plot(tm, fb["hi_um"], color="0.45", lw=0.9, ls=STYLE[f])
                    ax.plot(tm, fb["lo_um"], color="0.45", lw=0.9, ls=STYLE[f])
                ax.plot(tm, c["peak_um"], color="k", lw=1.8, ls=STYLE[f],
                        label="%s: recommended values" % r["form_label"][f])
                info.append("%s: %s µm at %.0f min (range %s to %s µm)" % (
                    r["form_label"][f], fmt(c["peak"]), c["t_peak"] / 60.0, fmt(fb["peak_um"][0]), fmt(fb["peak_um"][1])))
            if b["runs"] > len(forms):
                ax.plot([], [], color="0.45", lw=0.9, label="range of each flow form")
            ax.set_xlabel("Time after shutdown [min]")
            ax.set_ylabel("Largest bow along the rotor [µm]")
            ax.set_xlim(0, tm[-1])
            if self.logy.isChecked():
                ax.set_yscale("log")
            else:
                ax.set_ylim(bottom=0)
            self._legend(ax, 2)
        elif v == VIEWS[1]:
            knobs = r.get("knobs") or []
            if not knobs:
                ax.text(0.5, 0.5, "only the recommended values were run", ha="center", transform=ax.transAxes)
            else:
                des = r["design_form"]
                order = sorted(knobs, key=lambda k: abs(r["sensitivity"][des][k]["peak_um"][1]
                                                        - r["sensitivity"][des][k]["peak_um"][0]))
                hgt = 0.8 / len(forms)
                for j, f in enumerate(forms):
                    c0 = r["centre"][f]["peak"]
                    for i, k in enumerate(order):
                        lo, hi = r["sensitivity"][f][k]["peak_um"]
                        y = i + (j - 0.5 * (len(forms) - 1)) * hgt
                        ax.barh(y, hi - lo, left=lo, height=0.9 * hgt, color="0.25" if f == des else "0.7",
                                edgecolor="k", lw=0.6,
                                label=(r["form_label"][f] if i == 0 else None))
                        ax.plot([lo], [y], marker="|", color="k", ms=7)
                    ax.axvline(c0, color="k", lw=0.8, ls=STYLE[f])
                ax.set_yticks(range(len(order)))
                ax.set_yticklabels([r["knob_label"][k] for k in order], fontsize=8)
                ax.set_xlabel("Largest bow [µm] with one input at the ends of its range (tick: low end)")
                ends = [v for f in forms for k in order for v in r["sensitivity"][f][k]["peak_um"]]
                pad = 0.05 * (max(ends) - min(ends)) or 1.0
                ax.set_xlim(min(ends) - pad, max(ends) + pad)
                self._legend(ax, 1)
                k = order[-1]
                info.append("widest range: %s (%s to %s µm on the %s run)" % (
                    r["knob_label"][k], fmt(r["sensitivity"][des][k]["peak_um"][0]),
                    fmt(r["sensitivity"][des][k]["peak_um"][1]), r["form_label"][des]))
        elif v == VIEWS[2]:
            x = np.asarray(r["x"]) * 1e3
            ax.plot(x, np.abs(r["upper"]["shape_peak_um"]), color="k", lw=1.8,
                    label="upper end of the range (%.0f min)" % (r["upper"]["t_peak"] / 60.0))
            for f in forms:
                c = r["centre"][f]
                ax.plot(x, np.abs(c["shape_peak_um"]), color="0.45", lw=1.2, ls=STYLE[f],
                        label="%s, recommended (%.0f min)" % (r["form_label"][f], c["t_peak"] / 60.0))
            cl = r.get("clearances") or []
            if cl:
                ax.plot([1e3 * c[0] for c in cl], [1e6 * c[1] for c in cl], ls="none", marker="v", mfc="w", mec="k",
                        ms=8, label="radial clearance (input)")
                for m in r["upper"]["margins"]:
                    info.append("%s: clearance %.0f µm, bow up to %s µm, margin %.0f µm" % (
                        m["name"], 1e6 * m["clearance"], fmt(1e6 * m["bow"]), 1e6 * m["margin"]))
            else:
                info.append("no clearance table in the study object")
            ax.set_xlabel("Axial position [mm]")
            ax.set_ylabel("Bow, radial clearance [µm]")
            if self.logy.isChecked():
                ax.set_yscale("log")
            else:
                ax.set_ylim(bottom=0)
            self._legend(ax, 2)
        elif v == VIEWS[3]:
            ru = r.get("runup")
            if not ru:
                ax.text(0.5, 0.5, "the run-up was not requested", ha="center", transform=ax.transAxes)
            else:
                for i, (lab, d) in enumerate(ru["runs"].items()):
                    ax.plot(ru["rpm"], d["amp_max_um"], color="k" if i == 0 else "0.45", lw=1.8 if i == 0 else 1.2,
                            ls="-" if i == 0 else ("--" if "cellular" in lab else "-."), label=lab)
                    info.append("%s: bow %s µm, amplitude up to %s µm at %.0f rpm" % (
                        lab, fmt(d["bow_um"]), fmt(d["peak_um"]), d["rpm_peak"]))
                cl = r.get("clearances") or []
                if cl:
                    ax.axhline(1e6 * min(c[1] for c in cl), color="k", lw=0.8, ls=":",
                               label="smallest radial clearance (input)")
                ax.set_xlabel("Rotor speed [rpm]")
                ax.set_ylabel("Largest whirl amplitude along the rotor [µm]")
                ax.set_yscale("log" if self.logy.isChecked() else "linear")
                self._legend(ax, 1)
                info.insert(1, "restart %.0f min after shutdown; bow frozen during the run-up; linear supports" % (
                    ru["t"] / 60.0))
        else:
            ax2 = ax.twinx()
            for f in forms:
                c = r["centre"][f]
                ax.plot(tm, c["T_mean"], color="k", lw=1.6, ls=STYLE[f], label="rotor mean, %s" % r["form_label"][f])
                for nm, T in c.get("casing", {}).items():
                    ax.plot(tm, T, color="0.55", lw=1.0, ls=STYLE[f])
                ax2.plot(tm, c["dT_hist_K"], color="0.3", lw=1.0, ls=STYLE[f], marker="o", ms=2.5, markevery=8)
                info.append("%s: top-bottom difference up to %s K" % (r["form_label"][f], fmt(c["dT_max_K"])))
            ax.plot([], [], color="0.55", lw=1.0, label="casing of each region")
            ax.plot([], [], color="0.3", lw=1.0, marker="o", ms=2.5, label="largest top-bottom difference (right)")
            ax.set_xlabel("Time after shutdown [min]")
            ax.set_ylabel("Temperature [deg C]")
            ax2.set_ylabel("Top-bottom difference [K]")
            ax2.set_ylim(bottom=0)
            ax.set_xlim(0, tm[-1])
            self._legend(ax, 2)
        ax.grid(True, color="0.9", lw=0.5)
        self.info.setText("<br>".join(html.escape(s) for s in info))
        self.canvas.draw_idle()


# ============================================================================================ task panel
class ThermalBowPanel(_Panel):
    """Thermal bow after shutdown (thermalcase.thermal_job): the study object with its tables, the film regions and
    cavities of the document, level, duration, runs for the range, restart time and run-up. The deck and the result
    files stay in the run folder that the panel names; the result is stored in the document (ThermalBow.Result)."""
    TITLE = "RotorDyn: thermal bow"
    ICON = "ThermalBow"
    RUN_TEXT = "Run thermal bow"

    def build_ui(self):
        self.bow = TH.first_of(self.doc, "ThermalBow")
        lab = QtWidgets.QLabel(
            "Bow of a rotor at rest after shutdown: harmonic thermal network (mean and top-bottom temperature) over "
            "the cooling, bow on the beam model, run-up of the bowed rotor. The result is a <b>range</b>: both flow "
            "forms of a cased annulus and the recommended ranges of the uncertain inputs.")
        lab.setWordWrap(True)
        self.lay.addWidget(lab)
        row = QtWidgets.QHBoxLayout()
        for txt, cmd in (("Add study", "RD_AddThermalBow"), ("Add film region", "RD_AddThermalFilm"),
                         ("Add cavity", "RD_AddThermalCavity")):
            b = QtWidgets.QPushButton(txt)
            b.clicked.connect(lambda checked=False, c=cmd: (Gui.runCommand(c), self.refresh()))
            row.addWidget(b)
        self.lay.addLayout(row)
        self.objects = QtWidgets.QLabel("")
        self.objects.setWordWrap(True)
        self.lay.addWidget(self.objects)
        self.warn = QtWidgets.QLabel("")
        self.warn.setWordWrap(True)
        self.warn.setStyleSheet(WARN_CSS)
        self.lay.addWidget(self.warn)
        s = TC.default_settings()
        s["workers"] = 4
        try:
            if self.bow is not None and self.bow.SettingsJSON:
                s.update(json.loads(self.bow.SettingsJSON))
        except Exception:
            pass
        cont = O.first_of(self.doc, "RotorDynModel")
        rmax = cont.RpmMax if cont else 10000.0
        f = QtWidgets.QFormLayout()
        mono = QtGui.QFont("Consolas")
        mono.setPointSize(8)
        self.temps = QtWidgets.QPlainTextEdit()
        self.clear_tab = QtWidgets.QPlainTextEdit()
        for w, hgt in ((self.temps, 90), (self.clear_tab, 60)):
            w.setFont(mono)
            w.setFixedHeight(hgt)
        self.ambient = _spin(20.0, -60.0, 200.0, 5.0, 1, "deg C")
        self.level = QtWidgets.QComboBox()
        self.level.addItems(["1: stations (mean + top-bottom per station)", "2: axisymmetric elements"])
        self.level.setCurrentIndex(int(s["level"]) - 1)
        self.h = _spin(1e3 * s["h"], 0.2, 100.0, 1.0, 2, "mm")
        self.t_end = _spin(s["t_end"] / 60.0, 1.0, 6000.0, 30.0, 0, "min")
        self.dt = _spin(s["dt"], 0.1, 600.0, 5.0, 1, "s")
        self.runs = QtWidgets.QComboBox()
        for key, txt in RUNS:
            self.runs.addItem(txt, key)
        self.runs.setCurrentIndex(max(0, self.runs.findData(s["band_runs"])))
        self.runs.setToolTip("Every flow form is run with the recommended values. The range is that of the runs with "
                             "one uncertain input at a time at the two ends of its range, and of two more runs with "
                             "all inputs at the ends that lower and that raise the bow.")
        self.lhs = _ispin(int(s.get("lhs") or 0), 0, 5000)
        self.lhs.setToolTip("further runs with the inputs spread at random over their ranges (0: none, else 16 or "
                            "more): percentiles of the bow and rank correlations")
        self.workers = _ispin(int(s.get("workers") or 1), 1, 8)
        self.cb_restart = QtWidgets.QCheckBox("at the largest bow of the upper run")
        self.cb_restart.setChecked(s.get("restart_time") is None)
        self.restart = _spin((s.get("restart_time") or 1800.0) / 60.0, 0.0, 6000.0, 5.0, 1, "min")
        self.cb_runup = QtWidgets.QCheckBox("run-up of the bowed rotor (bow frozen, linear supports)")
        self.cb_runup.setChecked(bool(s.get("runup", True)))
        self.rpm0 = _spin(s.get("rpm0") or 0.0, 0, 1e6, 100, 0, "rpm")
        self.rpm1 = _spin(s.get("rpm1") or rmax, 0, 1e6, 500, 0, "rpm")
        self.rpm_step = _spin(s.get("rpm_step") or 100.0, 1, 1e5, 50, 0, "rpm")
        for labt, w in (("shutdown temperature\nx [mm]  T [deg C]", self.temps), ("ambient", self.ambient),
                        ("clearances\nx [mm]  c [mm]  name", self.clear_tab), ("level", self.level),
                        ("station / mesh size", self.h), ("cooling time", self.t_end), ("time step", self.dt),
                        ("runs for the range", self.runs), ("samples (Latin hypercube)", self.lhs),
                        ("runs at the same time", self.workers), ("restart", self.cb_restart),
                        ("restart time", self.restart),
                        ("", self.cb_runup), ("run-up from", self.rpm0), ("run-up to", self.rpm1),
                        ("speed step", self.rpm_step)):
            f.addRow(labt, w)
        self.lay.addLayout(f)
        self.cb_restart.stateChanged.connect(lambda *_: self.restart.setEnabled(not self.cb_restart.isChecked()))
        self.restart.setEnabled(not self.cb_restart.isChecked())
        row = QtWidgets.QHBoxLayout()
        b = QtWidgets.QPushButton("Show stored result")
        b.clicked.connect(self.show_stored)
        row.addWidget(b)
        b = QtWidgets.QPushButton("Bow in 3-D")
        b.clicked.connect(lambda: self.show_3d())
        row.addWidget(b)
        self.scale3d = _spin(0.0, 0.0, 1e7, 100.0, 0, "x")
        self.scale3d.setToolTip("scale of the bow in the 3-D view (0: automatic)")
        row.addWidget(self.scale3d)
        b = QtWidgets.QPushButton("Clear 3-D")
        b.clicked.connect(self.clear_3d)
        row.addWidget(b)
        self.lay.addLayout(row)
        self.text = QtWidgets.QPlainTextEdit()
        self.text.setReadOnly(True)
        self.text.setMinimumHeight(150)
        self.text.setFont(mono)
        self.lay.addWidget(self.text)
        self.refresh()

    # ------------------------------------------------------------------ document <-> panel
    def refresh(self):
        """Read the thermal objects of the document into the panel."""
        self.bow = TH.first_of(self.doc, "ThermalBow")
        films = TH.th_objects(self.doc, "ThermalFilm")
        cavs = TH.th_objects(self.doc, "ThermalCavity")
        if self.bow is None:
            self.objects.setText("<b>No thermal-bow study in this document.</b> 'Add study' creates one for the "
                                 "selected (or first) rotor; 'Add film region' describes how a rotor span cools.")
        else:
            rows = ["study <b>%s</b> on rotor <b>%s</b>" % (self.bow.Label, self.bow.Rotor.Label if self.bow.Rotor
                                                           else "?")]
            for fo in films:
                d = " casing %.1f mm, flow form: %s" % (O.length_mm(fo.CasingDiameter), fo.FlowForm.lower()) \
                    if fo.Situation != "Still air" else ""
                rows.append("film <b>%s</b>: %.1f to %.1f mm, %s%s" % (fo.Label, O.length_mm(fo.X0),
                                                                       O.length_mm(fo.X1), fo.Situation.lower(), d))
            for c in cavs:
                rows.append("cavity <b>%s</b>: %.1f to %.1f mm, emissivity %.2f" % (
                    c.Label, O.length_mm(c.X0), O.length_mm(c.X1), c.Emissivity))
            if not films:
                rows.append("<b>no film region</b>: the rotor would not cool")
            self.objects.setText("<br>".join(rows))
            self.temps.setPlainText("\n".join(self.bow.Temperatures))
            self.clear_tab.setPlainText("\n".join(self.bow.Clearances))
            self.ambient.setValue(float(self.bow.Ambient))
        w = []
        if any(fo.Situation != "Still air" for fo in films):
            w.append(TC.WARN_CASED)
        if any(fo.Situation == "Open gas path" for fo in films):
            w.append(TC.WARN_OPEN)
        self.warn.setText("<b>%s</b>" % "<br>".join(w))
        self.warn.setVisible(bool(w))

    def settings(self):
        s = TC.default_settings()
        s.update(level=self.level.currentIndex() + 1, h=1e-3 * self.h.value(), t_end=60.0 * self.t_end.value(),
                 dt=self.dt.value(), band_runs=self.runs.currentData(), lhs=self.lhs.value(),
                 workers=self.workers.value(),
                 restart_time=None if self.cb_restart.isChecked() else 60.0 * self.restart.value(),
                 runup=self.cb_runup.isChecked(), rpm0=self.rpm0.value(), rpm1=self.rpm1.value(),
                 rpm_step=self.rpm_step.value())
        s["out_every"] = max(1, int(round(60.0 / s["dt"])))            # one stored state per minute
        if s["t_end"] / (s["dt"] * s["out_every"]) < 60:
            s["out_every"] = max(1, int(s["t_end"] / s["dt"] / 120.0))
        return s

    def store(self):
        """Write the tables and settings of the panel to the study object."""
        if self.bow is None:
            raise ValueError("no thermal-bow study in this document: use 'Add study' first")
        self.bow.Temperatures = [ln for ln in self.temps.toPlainText().splitlines() if ln.strip()]
        self.bow.Clearances = [ln for ln in self.clear_tab.toPlainText().splitlines() if ln.strip()]
        self.bow.Ambient = self.ambient.value()
        s = self.settings()
        self.bow.SettingsJSON = json.dumps(s)
        return s

    # ------------------------------------------------------------------ running
    def job(self):
        self.bow = TH.first_of(self.doc, "ThermalBow")
        self.case_doc = TH.case_from_doc(self.doc, self.rep, self.bow, self.store())
        base = getattr(self, "workdir_base", None) or locations.runs_dir("thermal")
        self.workdir = os.path.join(base, "%s_%s_%s" % (self.doc.Name, "".join(
            c if c.isalnum() or c in "-_." else "_" for c in self.case_doc["body"]), time.strftime("%Y%m%d_%H%M%S")))
        return TC.thermal_job, dict(case=self.case_doc, folder=self.workdir)

    def _ok(self, res):
        super()._ok(res)
        try:
            TH.store_result(self.doc, self.bow, res)
        except Exception as e:
            App.Console.PrintWarning("RotorDyn: thermal result not stored in the document: %s\n" % e)

    def show_result(self, res):
        d = get_dock(ThermalBowDock)
        d.set_result(res)
        self.dock = d
        self.result = res
        self.text.setPlainText("\n".join(TC.summary_lines(res)) +
                               ("\nrun folder: %s" % self.workdir if getattr(self, "workdir", None) else ""))

    def show_stored(self):
        res = TH.stored_result(self.doc, self.bow)
        if res is None:
            self.status.setText("no stored thermal-bow result in this document")
            return None
        self.workdir = None
        self.show_result(res)
        self.status.setText("stored result shown")
        return res

    def show_3d(self, which="upper"):
        res = self.result or TH.stored_result(self.doc, self.bow)
        if res is None:
            self.status.setText("no result to show")
            return None
        from . import overlay
        overlay.clear("model")
        self.ov, sc = show_bow_overlay(res, which, self.scale3d.value() or None)
        self.status.setText("bow of the upper run, displacement x %.0f; color: top-bottom temperature difference" % sc)
        return self.ov

    def clear_3d(self):
        from . import overlay
        overlay.clear("thermal_bow")


# ============================================================================================ commands
LAST_ERROR = {}


def _doc(create=True):
    d = App.ActiveDocument
    if d is None and create:
        d = App.newDocument("RotorDyn")
    return d


def _sel_of(typ):
    for s in Gui.Selection.getSelectionEx():
        if O.rd_type(s.Object) == typ:
            return s.Object
    return None


class _Cmd:
    """As commands._Cmd (defined here so that this module does not import commands, which imports this one)."""
    ICON = "RotorDynWorkbench"
    MENU = ""
    TIP = ""
    NEEDS_DOC = True

    def GetResources(self):
        return {"Pixmap": icon(self.ICON), "MenuText": self.MENU, "ToolTip": self.TIP or self.MENU}

    def IsActive(self):
        return (App.ActiveDocument is not None) if self.NEEDS_DOC else True

    def Activated(self):
        try:
            self.run()
        except Exception as e:
            import traceback
            App.Console.PrintError("RotorDyn %s: %s\n%s" % (self.MENU, e, traceback.format_exc()))
            LAST_ERROR["error"] = "%s: %s" % (self.MENU, e)
            if os.environ.get("RD_NO_DIALOGS") != "1":
                QtWidgets.QMessageBox.warning(Gui.getMainWindow(), "RotorDyn", str(e))

    def run(self):
        pass


def _rotor(doc):
    r = _sel_of("Rotor") or O.first_of(doc, "Rotor")
    if r is None:
        raise ValueError("the document has no Rotor object")
    return r


def _select(doc, o):
    doc.recompute()
    Gui.Selection.clearSelection()
    Gui.Selection.addSelection(o)


class CmdThermalBow(_Cmd):
    ICON, MENU = "ThermalBow", "Thermal bow after shutdown"
    TIP = ("Thermal bow of a rotor at rest after shutdown: bow against time as a range (both flow forms of an annulus "
           "inside a casing, recommended ranges of the uncertain inputs), equivalent unbalance, clearance margin, "
           "sensitivity chart and the run-up of the bowed rotor. The result is stored in the document.")

    def run(self):
        show(ThermalBowPanel(_doc()))


class CmdAddThermalBow(_Cmd):
    ICON, MENU = "ThermalBow", "Add thermal-bow study"
    TIP = ("Study object of the selected (or first) rotor: shutdown temperature table, ambient, clearance table, "
           "thermal material classes. Created with a uniform 300 deg C table to be replaced.")

    def run(self):
        doc = _doc()
        r = _rotor(doc)
        x0, x1 = TH.rotor_span_mm(r)
        o = TH.make_bow(doc, r, "ThermalBow", Temperatures=["%.6g 300" % x0, "%.6g 300" % x1])
        _select(doc, o)


class CmdAddThermalFilm(_Cmd):
    ICON, MENU = "ThermalFilm", "Add film region (cooling of a rotor span)"
    TIP = ("How a span of the selected (or first) rotor cools: still air, sealed annulus inside a casing (flow form "
           "'Both' by default) or open gas path. Created over the whole rotor as a sealed annulus with a casing at "
           "1.3 times the largest rotor diameter.")

    def run(self):
        doc = _doc()
        r = _rotor(doc)
        x0, x1 = TH.rotor_span_mm(r)
        rr = TH._rotor_radius_mm(r, x0, x1) or 20.0
        n = len(TH.th_objects(doc, "ThermalFilm")) + 1
        o = TH.make_film(doc, r, x0, x1, "Film%d" % n, CasingDiameter=2.6 * rr)
        _select(doc, o)


class CmdAddThermalCavity(_Cmd):
    ICON, MENU = "ThermalCavity", "Add internal cavity (radiation inside a drum)"
    TIP = "Bore span of the selected (or first) rotor whose surface exchanges radiation with itself."

    def run(self):
        doc = _doc()
        r = _rotor(doc)
        x0, x1 = TH.rotor_span_mm(r)
        n = len(TH.th_objects(doc, "ThermalCavity")) + 1
        o = TH.make_cavity(doc, r, x0, x1, "Cavity%d" % n)
        _select(doc, o)


class _CmdExampleThermal(_Cmd):
    NEEDS_DOC = False
    WHICH = ""

    def run(self):
        TH.build_example(self.WHICH)
        Gui.SendMsgToActiveView("ViewFit")
        Gui.activeDocument().activeView().viewIsometric()


class CmdExampleT700Thermal(_CmdExampleThermal):
    ICON, MENU, WHICH = "Example", "Load example: T700-class gas generator, thermal bow", "t700"
    TIP = ("The T700-class structural example with a thermal-bow study of the gas-generator rotor: three film "
           "regions, drum cavity, ASSUMED shutdown temperatures and clearances (examples/t700, model values).")


class CmdExampleP400Thermal(_CmdExampleThermal):
    ICON, MENU, WHICH = "Example", "Load example: P400-class micro turbojet, thermal bow", "p400"
    TIP = ("The P400-class structural example with a thermal-bow study of the shaft inside its tunnel (INFERRED "
           "geometry, ASSUMED temperatures; examples/p400, model values).")


THERMAL_COMMANDS = [("RD_ThermalBow", CmdThermalBow), ("RD_AddThermalBow", CmdAddThermalBow),
                    ("RD_AddThermalFilm", CmdAddThermalFilm), ("RD_AddThermalCavity", CmdAddThermalCavity),
                    ("RD_ExampleT700Thermal", CmdExampleT700Thermal), ("RD_ExampleP400Thermal", CmdExampleP400Thermal)]
THERMAL_TOOLBAR = ("RotorDyn thermal bow", ["RD_AddThermalBow", "RD_AddThermalFilm", "RD_AddThermalCavity",
                                            "RD_ThermalBow"])
THERMAL_MENU = ["RD_AddThermalBow", "RD_AddThermalFilm", "RD_AddThermalCavity", "RD_ThermalBow"]
THERMAL_EXAMPLES = ["RD_ExampleT700Thermal", "RD_ExampleP400Thermal"]
