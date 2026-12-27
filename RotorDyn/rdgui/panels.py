# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""Task panels of the RotorDyn workbench.

BuildPanel       document -> lateral model; summary of the model; nodes, disks and links in the 3-D view; input deck
ConvertPanel     equivalent model of a BearingSupport / StrutFrame: template analytic (worker thread) and FEM
                 (gmsh + CalculiX in a FreeCADCmd process); comparison table; choice of the stiffness used
CampbellPanel    Campbell diagram + forward crossings + critical speeds by response peaks -> CampbellDock
UnbalancePanel   unbalance response (cases, outputs) -> UnbalanceDock
FrfPanel         frequency response (excitation station / direction, response stations) -> FrfDock
ModeShapePanel   complex modes at a speed; animated mode shape in the 3-D view
NonlinearPanel   nonlinear run-up, run-down and their checks -> NonlinearDock
MultibodyPanel   modes and time runs of the rotors and the drive train as a multibody model -> MultibodyDock
SettingsDialog   solver settings: path of the program rotordyn

Every analysis runs the program rotordyn from a QThread (workers.JobThread), so the GUI stays responsive. The panels
have run() and wait(), so that the GUI test takes the same code path as the buttons.
"""
from __future__ import annotations

import html
import json
import math
import os
import re
import time

import numpy as np
import FreeCAD as App
import FreeCADGui as Gui
from PySide import QtCore, QtGui, QtWidgets

from . import docmodel, icon, jobs, locations
from .results import store_result, stored_result  # results stored in the document
from . import objects as O
from .workers import JobThread, ProcessThread, connect_main

_ACTIVE = {}
_FEM_RUNNING = {"busy": False}


def show(panel):
    try:
        Gui.Control.closeDialog()
    except Exception:
        pass
    Gui.Control.showDialog(panel)
    _ACTIVE["panel"] = panel
    return panel


def active():
    return _ACTIVE.get("panel")


def _spin(v, lo, hi, step=1.0, dec=0, suffix=""):
    s = QtWidgets.QDoubleSpinBox()
    s.setRange(lo, hi)
    s.setDecimals(dec)
    s.setSingleStep(step)
    s.setValue(v)
    if suffix:
        s.setSuffix(" " + suffix)
    return s


def _ispin(v, lo, hi):
    s = QtWidgets.QSpinBox()
    s.setRange(lo, hi)
    s.setValue(v)
    return s


def hub_radii(doc, rep):
    out = {}
    for bs_name, hn in rep.get("hubs", {}).items():
        bs = doc.getObject(bs_name)
        if bs is not None:
            out[hn] = O.hub_radius(bs)
    return out


class _Panel:
    TITLE = "RotorDyn"
    ICON = "RotorDynWorkbench"
    RESULT_PROP = None
    LINEAR = True                           # the analysis uses the linear coefficients of a nonlinear damper

    def __init__(self, doc):
        self.doc = doc
        self.form = QtWidgets.QWidget()
        self.form.setWindowTitle(self.TITLE)
        self.form.setWindowIcon(QtGui.QIcon(icon(self.ICON)))
        self.lay = QtWidgets.QVBoxLayout(self.form)
        self.thread = None
        self.result = None
        self.error = None
        self.done = True
        self.model = None
        self.rep = None
        self.build_ui()
        self.status = QtWidgets.QLabel("")
        self.status.setWordWrap(True)
        self.bar = QtWidgets.QProgressBar()
        self.bar.setRange(0, 1000)
        row = QtWidgets.QHBoxLayout()
        self.btn_run = QtWidgets.QPushButton(self.RUN_TEXT if hasattr(self, "RUN_TEXT") else "Run")
        self.btn_run.setIcon(QtGui.QIcon(icon(self.ICON)))
        self.btn_cancel = QtWidgets.QPushButton("Cancel")
        self.btn_cancel.setEnabled(False)
        self.btn_run.clicked.connect(self.run)
        self.btn_cancel.clicked.connect(self.cancel)
        row.addWidget(self.btn_run)
        row.addWidget(self.btn_cancel)
        self.lay.addLayout(row)
        self.lay.addWidget(self.bar)
        self.lay.addWidget(self.status)
        self.lay.addStretch(1)

    # ------------------------------------------------------------------ task dialog protocol
    def getStandardButtons(self):
        return QtGui.QDialogButtonBox.Close

    def reject(self):
        self.cancel()
        Gui.Control.closeDialog()
        return True

    def accept(self):
        return self.reject()

    # ------------------------------------------------------------------ running
    def build_ui(self):
        pass

    def job(self):
        """(function, kwargs) of the analysis."""
        raise NotImplementedError

    def build_model(self):
        self.model, self.rep = docmodel.build_model(self.doc)
        docmodel.store_model(self.doc, self.model, self.rep)
        return self.model

    def run(self):
        if self.thread is not None and self.thread.isRunning():
            return
        try:
            self.build_model()
            fn, kw = self.job()
        except Exception as e:
            self.error = str(e)
            self.status.setText("<b>Model error:</b> %s" % e)
            App.Console.PrintError("RotorDyn: %s\n" % e)
            self.done = True
            return
        # linear analyses of a model with a nonlinear SFD: say what they use in its place
        self.sfd_warning = docmodel.nonlinear_sfd_warning(self.doc, self.rep) if self.RESULT_PROP and self.LINEAR \
            else None
        if self.sfd_warning:
            App.Console.PrintWarning("RotorDyn: %s\n" % self.sfd_warning)
        self.done = False
        self.error = None
        self.result = None
        self.t0 = time.time()
        self.thread = JobThread(fn, self.model, **kw)
        connect_main(self.thread, self._progress, self._ok, self._fail)
        self.btn_run.setEnabled(False)
        self.btn_cancel.setEnabled(True)
        self.bar.setValue(0)
        self.status.setText("running ..." + ("<br><b>Warning:</b> %s" % self.sfd_warning if self.sfd_warning else ""))
        self.thread.start()

    def cancel(self):
        if self.thread is not None and self.thread.isRunning():
            self.thread.cancel()

    def _progress(self, f, txt):
        self.bar.setValue(int(1000 * f))
        self.status.setText("%s  (%.0f s)" % (txt, time.time() - self.t0))

    def _ok(self, res):
        self.result = res
        self.btn_run.setEnabled(True)
        self.btn_cancel.setEnabled(False)
        self.bar.setValue(1000)
        w = getattr(self, "sfd_warning", None)
        notes = res.get("notes") or [] if isinstance(res, dict) else []
        said = ([w] if w else []) + (res.get("warnings") or [] if isinstance(res, dict) else [])
        for q in said[1 if w else 0:]:
            App.Console.PrintWarning("RotorDyn: %s\n" % q)
        self.status.setText("<br>".join(["done in %.1f s" % (time.time() - self.t0)]
                                        + ["<b>Warning:</b> %s" % html.escape(q) for q in said]
                                        + ["note: " + n for n in notes]))
        if w and isinstance(res, dict):
            res.setdefault("warnings", []).append(w)
        try:
            self.show_result(res)
        except Exception as e:
            App.Console.PrintError("RotorDyn: showing the result failed: %s\n" % e)
            import traceback
            App.Console.PrintError(traceback.format_exc())
        try:
            store_result(self.doc, self.RESULT_PROP, res)
        except Exception as e:
            App.Console.PrintWarning("RotorDyn: result not stored in the document: %s\n" % e)
        self.done = True

    def _fail(self, msg):
        self.error = msg
        self.btn_run.setEnabled(True)
        self.btn_cancel.setEnabled(False)
        self.status.setText("<b>failed:</b> %s" % msg.splitlines()[0])
        if msg != "cancelled":
            App.Console.PrintError("RotorDyn: %s\n" % msg)
        self.done = True

    def show_result(self, res):
        pass

    def wait(self, timeout=3600.0):
        """Process GUI events until the running job has finished (used by the GUI test)."""
        t0 = time.time()
        app = QtWidgets.QApplication.instance()
        while not self.done:
            app.processEvents(QtCore.QEventLoop.AllEvents, 50)
            time.sleep(0.01)
            if time.time() - t0 > timeout:
                raise TimeoutError("job did not finish in %.0f s" % timeout)
        return self.result


# ============================================================================================ build
class BuildPanel(_Panel):
    TITLE = "RotorDyn: build analysis model"
    ICON = "BuildModel"
    RUN_TEXT = "Build model"

    def build_ui(self):
        lab = QtWidgets.QLabel("Converts the document (rotor / casing sketches or solids, supports, links) to the "
                               "lateral beam model and shows its nodes, disks and links in the 3-D view.")
        lab.setWordWrap(True)
        self.lay.addWidget(lab)
        self.cb_labels = QtWidgets.QCheckBox("labels in the 3-D view")
        self.cb_labels.setChecked(True)
        self.lay.addWidget(self.cb_labels)
        self.text = QtWidgets.QPlainTextEdit()
        self.text.setReadOnly(True)
        self.text.setMinimumHeight(260)
        f = QtGui.QFont("Consolas")
        f.setPointSize(8)
        self.text.setFont(f)
        self.lay.addWidget(self.text)
        row = QtWidgets.QHBoxLayout()
        b1 = QtWidgets.QPushButton("Save input deck...")
        b1.setToolTip("Input deck (.rdk) of the program rotordyn: the model with a whirl analysis and the unbalance "
                      "response of every load case, for a run from the command line")
        b1.clicked.connect(lambda: self.save_deck_dialog())
        b2 = QtWidgets.QPushButton("Clear overlay")
        b2.clicked.connect(lambda: __import__("rdgui.overlay", fromlist=["clear"]).clear())
        row.addWidget(b1)
        row.addWidget(b2)
        self.lay.addLayout(row)

    def run(self):
        """Fast: done in the GUI thread."""
        self.t0 = time.time()
        try:
            self.build_model()
            from . import overlay
            self.text.setPlainText(docmodel.summary_text(self.model, self.rep))
            overlay.ModelOverlay(self.model, hub_radii(self.doc, self.rep), labels=self.cb_labels.isChecked()).attach()
            self.status.setText("model built in %.2f s: %d unknowns" % (time.time() - self.t0, self.model.unknowns))
            self.result = self.model
            self.error = None
        except Exception as e:
            self.error = str(e)
            self.status.setText("<b>Model error:</b> %s" % e)
            App.Console.PrintError("RotorDyn: %s\n" % e)
        self.done = True

    def save_deck_dialog(self, path=None):
        if self.model is None:
            self.run()
        return save_deck(self.form, self.model, self.rep, path) if self.model is not None else None


def save_deck(parent, model, rep, path=None):
    """Input deck of a model; path: without the file dialog."""
    if path is None:
        path, _ = QtWidgets.QFileDialog.getSaveFileName(parent, "Save input deck", os.path.join(
            os.path.expanduser("~"), model.name + ".rdk"), "input deck (*.rdk)")
    if path:
        with open(path, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(docmodel.input_deck(model, rep))
    return path


# ============================================================================================ convert
class _SelectorBox(QtWidgets.QGroupBox):
    """Interface selector of a user solid: picked faces, cylinder (radius, axial range) or plane at x (mm)."""

    def __init__(self, obj, side, title):
        super().__init__(title)
        self.obj, self.side = obj, side
        f = QtWidgets.QFormLayout(self)
        self.mode = QtWidgets.QComboBox()
        self.mode.addItems(O.SELECTOR_MODES)
        self.r = _spin(O.length_mm(getattr(obj, side + "Radius")), 0.0, 1e5, 0.5, 3, "mm")
        self.x0 = _spin(O.length_mm(getattr(obj, side + "X0")), -1e5, 1e5, 1.0, 3, "mm")
        self.x1 = _spin(O.length_mm(getattr(obj, side + "X1")), -1e5, 1e5, 1.0, 3, "mm")
        self.px = _spin(O.length_mm(getattr(obj, side + "PlaneX")), -1e5, 1e5, 1.0, 3, "mm")
        self.mode.setCurrentText(getattr(obj, side + "Selector"))
        f.addRow("selector", self.mode)
        f.addRow("cylinder radius", self.r)
        f.addRow("cylinder x from", self.x0)
        f.addRow("cylinder x to", self.x1)
        f.addRow("plane at x", self.px)
        self.mode.currentTextChanged.connect(self._enable)
        self._enable()

    def _enable(self, *a):
        m = self.mode.currentText()
        for w in (self.r, self.x0, self.x1):
            w.setEnabled(m == "Cylinder")
        self.px.setEnabled(m == "Plane at x")

    def store(self):
        o, s = self.obj, self.side
        setattr(o, s + "Selector", self.mode.currentText())
        setattr(o, s + "Radius", self.r.value())
        setattr(o, s + "X0", self.x0.value())
        setattr(o, s + "X1", self.x1.value())
        setattr(o, s + "PlaneX", self.px.value())


class ConvertPanel(_Panel):
    TITLE = "RotorDyn: convert to equivalent model"
    ICON = "Convert"
    RUN_TEXT = "Analytic (template)"

    def __init__(self, obj):
        self.obj = obj
        super().__init__(obj.Document)
        self.refresh_table()

    def build_ui(self):
        o = self.obj
        lab = QtWidgets.QLabel("<b>%s</b> (%s), %s" % (o.Label, O.rd_type(o), o.SupportType))
        lab.setWordWrap(True)
        self.lay.addWidget(lab)
        form = QtWidgets.QFormLayout()
        self.cb_type = QtWidgets.QComboBox()
        types = list(o.getEnumerationsOfProperty("SupportType"))
        self.cb_type.addItems(types)
        self.cb_type.setCurrentText(o.SupportType)
        self.cb_type.currentTextChanged.connect(self._set_type)
        form.addRow("support type", self.cb_type)
        self.lay.addLayout(form)
        # ---------------------------------------------------------------- interfaces of a user solid
        self.gb_user = QtWidgets.QGroupBox("Interfaces (user solid, global mm)")
        gl = QtWidgets.QVBoxLayout(self.gb_user)
        row = QtWidgets.QHBoxLayout()
        self.sel_in = _SelectorBox(o, "Inner", "bearing side (inner)")
        self.sel_out = _SelectorBox(o, "Outer", "casing side (outer, fixed)")
        row.addWidget(self.sel_in)
        row.addWidget(self.sel_out)
        gl.addLayout(row)
        rf = QtWidgets.QFormLayout()
        self.cb_region = QtWidgets.QComboBox()
        self.cb_region.addItems(["None", "Slab x"])
        self.cb_region.setCurrentText(o.RegionSelector)
        self.rx0 = _spin(O.length_mm(o.RegionX0), -1e5, 1e5, 1.0, 3, "mm")
        self.rx1 = _spin(O.length_mm(o.RegionX1), -1e5, 1e5, 1.0, 3, "mm")
        rh = QtWidgets.QHBoxLayout()
        rh.addWidget(self.cb_region)
        rh.addWidget(self.rx0)
        rh.addWidget(self.rx1)
        rf.addRow("refinement region", rh)
        gl.addLayout(rf)
        prow = QtWidgets.QHBoxLayout()
        self.btn_in = QtWidgets.QPushButton("Pick inner faces")
        self.btn_out = QtWidgets.QPushButton("Pick outer faces")
        self.btn_in.clicked.connect(lambda: self._pick("InnerFaces"))
        self.btn_out.clicked.connect(lambda: self._pick("OuterFaces"))
        prow.addWidget(self.btn_in)
        prow.addWidget(self.btn_out)
        gl.addLayout(prow)
        self.lay.addWidget(self.gb_user)
        self.btn_prev = QtWidgets.QPushButton("Preview interfaces in the 3-D view")
        self.btn_prev.clicked.connect(self.preview)
        self.lay.addWidget(self.btn_prev)
        self.faces = QtWidgets.QLabel("")
        self.faces.setWordWrap(True)
        self.lay.addWidget(self.faces)
        # ---------------------------------------------------------------- FEM options
        gb = QtWidgets.QGroupBox("FEM (gmsh + CalculiX, separate process)")
        ff = QtWidgets.QFormLayout(gb)
        self.h_max = _spin(O.length_mm(o.FemMeshSize), 0.2, 50.0, 0.5, 2, "mm")
        self.h_reg = _spin(O.length_mm(o.FemRegionSize), 0.1, 20.0, 0.1, 3, "mm")
        self.cb_dist = QtWidgets.QCheckBox("also distributing (flexible ring) coupling")
        self.cb_dist.setChecked(bool(o.FemDistributing))
        self.cb_mass = QtWidgets.QCheckBox("condensed (Guyan) mass of the inner interface")
        self.cb_mass.setChecked(bool(o.FemCondensedMass))
        self.cb_study = QtWidgets.QCheckBox("mesh convergence: 3 meshes (region h, h/r, h/r^2) + Richardson estimate")
        self.cb_study.setChecked(bool(o.FemMeshStudy))
        ff.addRow("h_max", self.h_max)
        ff.addRow("h in refinement region", self.h_reg)
        # node-count guard: the bundled CalculiX (SPOOLES) crashed (0xC0000005) on a 376k-node mesh; meshes above the
        # limit are not solved, and in a mesh study they are replaced by coarser ones (runner, 'capped')
        self.max_nodes = _ispin(int(os.environ.get("RD_FEM_MAX_NODES", "300000") or 0), 0, 50000000)
        self.max_nodes.setSingleStep(10000)
        self.max_nodes.setToolTip("meshes with more nodes are not sent to CalculiX (0: no limit); the bundled "
                                  "CalculiX 2.22 (SPOOLES) crashed on a 376k-node mesh, 302k nodes were solved")
        ff.addRow("", self.cb_dist)
        ff.addRow("", self.cb_mass)
        ff.addRow("", self.cb_study)
        ff.addRow("max nodes (guard)", self.max_nodes)
        self.lay.addWidget(gb)
        self.btn_fem = QtWidgets.QPushButton("FEM (gmsh + CalculiX)")
        self.btn_fem.setIcon(QtGui.QIcon(icon("Convert")))
        self.btn_fem.clicked.connect(self.run_fem)
        self.lay.addWidget(self.btn_fem)
        # ---------------------------------------------------------------- results
        self.table = QtWidgets.QTableWidget(0, 8)
        self.table.setHorizontalHeaderLabels(["method", "k_yy [MN/m]", "k_zz [MN/m]", "kt [kN m/rad]",
                                              "x_c [mm]", "mass [kg]", "m_inner [kg]", "/ K direct"])
        self.table.setMinimumHeight(130)
        self.table.horizontalHeader().setStretchLastSection(True)
        self.lay.addWidget(self.table)
        self.study_lab = QtWidgets.QLabel("")
        self.study_lab.setWordWrap(True)
        self.lay.addWidget(self.study_lab)
        self.study = QtWidgets.QTableWidget(0, 7)
        self.study.setHorizontalHeaderLabels(["mesh", "nodes", "h_reg [mm]", "k_yy [MN/m]", "change",
                                              "kt [kN m/rad]", "x_c [mm]"])
        self.study.setMinimumHeight(120)
        self.study.horizontalHeader().setStretchLastSection(True)
        self.lay.addWidget(self.study)
        form2 = QtWidgets.QFormLayout()
        self.cb_src = QtWidgets.QComboBox()
        self.cb_src.addItems(O.STIFFNESS_SOURCES)
        self.cb_src.setCurrentText(o.StiffnessSource)
        self.cb_src.currentTextChanged.connect(self._set_source)
        self.cb_link = QtWidgets.QComboBox()
        self.cb_link.addItems(O.LINK_MODES)
        self.cb_link.setCurrentText(o.ConvertedLinkModel)
        self.cb_link.currentTextChanged.connect(lambda t: self._set("ConvertedLinkModel", t))
        self.cb_smass = QtWidgets.QComboBox()
        self.cb_smass.addItems(O.MASS_MODES)
        self.cb_smass.setCurrentText(o.SupportMass)
        self.cb_smass.currentTextChanged.connect(lambda t: self._set("SupportMass", t))
        form2.addRow("stiffness used in the analysis", self.cb_src)
        form2.addRow("converted support as", self.cb_link)
        form2.addRow("support mass", self.cb_smass)
        self.lay.addLayout(form2)
        self.log = QtWidgets.QPlainTextEdit()
        self.log.setReadOnly(True)
        self.log.setMaximumHeight(80)
        self.lay.addWidget(self.log)

    def _set(self, prop, val):
        setattr(self.obj, prop, val)
        self.doc.recompute()

    def _set_type(self, t):
        self.obj.SupportType = t
        self.doc.recompute()
        self.refresh_table()

    def _set_source(self, s):
        self.obj.StiffnessSource = s
        self.doc.recompute()

    def store_selectors(self):
        self.sel_in.store()
        self.sel_out.store()
        o = self.obj
        o.RegionSelector = self.cb_region.currentText()
        o.RegionX0 = self.rx0.value()
        o.RegionX1 = self.rx1.value()

    def _pick(self, prop):
        sel = Gui.Selection.getSelectionEx()
        names = []
        src = None
        for s in sel:
            for sub in s.SubElementNames:
                if sub.startswith("Face"):
                    names.append(sub)
                    src = s.Object
        if not names:
            self.status.setText("select faces of the support solid in the 3-D view first")
            return
        if self.obj.SolidSource is None and src is not None:
            self.obj.SolidSource = src
        setattr(self.obj, prop, names)
        box = self.sel_in if prop == "InnerFaces" else self.sel_out
        box.mode.setCurrentText("Picked faces")
        self.refresh_table()

    def preview(self):
        """Resolve the interface selectors and draw the selected faces (inner red, outer blue, region yellow)."""
        from .convertjobs import interface_faces
        from . import overlay
        try:
            if self.obj.SupportType == "User solid":
                self.store_selectors()
            sh, fi, fo, fr = interface_faces(self.obj)
        except Exception as e:
            self.status.setText("<b>preview:</b> %s" % e)
            self.error = str(e)
            return None
        groups = [(sh, fi, (0.95, 0.15, 0.10), "inner"), (sh, fo, (0.10, 0.35, 0.95), "outer")]
        if fr:
            groups.append((sh, [f for f in fr if f not in fi and f not in fo], (0.95, 0.80, 0.10), "region"))
        self.preview_overlay = overlay.FaceHighlightOverlay(groups).attach()
        self.preview_faces = dict(inner=fi, outer=fo, region=fr)
        self.faces.setText("inner: %d faces (%s)   outer: %d faces (%s)   region: %d faces" % (
            len(fi), ", ".join(fi[:6]) + (" ..." if len(fi) > 6 else ""), len(fo),
            ", ".join(fo[:6]) + (" ..." if len(fo) > 6 else ""), len(fr)))
        self.status.setText("interfaces shown in the 3-D view (inner red, outer blue, refinement yellow)")
        return self.preview_faces

    def refresh_table(self):
        o = self.obj
        user = o.SupportType == "User solid"
        self.gb_user.setEnabled(user)
        if not getattr(self, "preview_faces", None):
            self.faces.setText("inner: %s   outer: %s" % (", ".join(o.InnerFaces) or "-",
                                                         ", ".join(o.OuterFaces) or "-") if user else "")
        from .convertjobs import summarize
        rows = [dict(method="direct", kyy=o.K, kzz=o.K, kt=o.Kt, x_c=None, mass=None)]
        for lab, js in (("analytic", o.AnalyticJSON), ("FEM", o.FemJSON)):
            if js:
                d = json.loads(js)
                for r in summarize(d):
                    r["method"] = "%s: %s" % (lab, r["key"])
                    r["m_inner"] = (d.get("mass_condensed") or {}).get("m_inner")
                    rows.append(r)
        self.table.setRowCount(len(rows))
        for i, r in enumerate(rows):
            vals = [r["method"], "%.5g" % (r["kyy"] / 1e6), "%.5g" % (r["kzz"] / 1e6), "%.4g" % (r["kt"] / 1e3),
                    "" if r.get("x_c") is None else "%.2f" % (1e3 * r["x_c"]),
                    "" if r.get("mass") is None else "%.4g" % r["mass"],
                    "" if r.get("m_inner") is None else "%.4g" % r["m_inner"],
                    "%.4f" % (r["kyy"] / o.K) if o.K else ""]
            for j, v in enumerate(vals):
                self.table.setItem(i, j, QtWidgets.QTableWidgetItem(v))
        self.table.resizeColumnsToContents()
        self.rows = rows
        self.fill_study()

    def fill_study(self):
        js = self.obj.MeshStudyJSON
        if not js:
            self.study.setRowCount(0)
            self.study_lab.setText("")
            return
        st = json.loads(js)
        rows = st["rows"]
        self.study.setRowCount(len(rows))
        for i, r in enumerate(rows):
            ch = "" if i == 0 else "%+.3f %%" % (100.0 * (r["kyy"] / rows[i - 1]["kyy"] - 1.0))
            vals = ["%d" % r["mesh"], "%d" % r["nodes"], "" if r.get("h_region") is None else "%.3g" % r["h_region"],
                    "%.5g" % (r["kyy"] / 1e6), ch, "%.4g" % (r["kt"] / 1e3), "%.2f" % (1e3 * r["x_c"])]
            for j, v in enumerate(vals):
                self.study.setItem(i, j, QtWidgets.QTableWidgetItem(v))
        self.study.resizeColumnsToContents()
        rk = st.get("richardson", {}).get("kyy")
        if rk:
            if rk.get("ok"):
                txt = ("Richardson-type estimate of k_yy: %.5g MN/m (apparent order %.2f, fine-mesh GCI %.2f %%, "
                       "extrapolated - finest %+.2f %%)" % (rk["f_ext"] / 1e6, rk["p"], 100 * rk["gci"],
                                                            100 * rk["ext_minus_fine_rel"]))
            else:
                txt = "Richardson-type estimate of k_yy: none (%s)" % rk.get("note")
            for c in st.get("capped") or []:
                txt += (" <b>Node limit:</b> mesh %d planned at %.4g mm had %d nodes > %d; used %.4g mm (%d nodes)."
                        % (c["mesh"], c["planned_size_mm"], c["planned_nodes"], c["limit"], c["used_size_mm"],
                           c["used_nodes"]))
            self.study_lab.setText("<b>Mesh convergence</b> (%s). %s" % (self.obj.Label, txt))

    # analytic: worker thread
    def build_model(self):
        return None

    def job(self):
        from .convertjobs import analytic_job, material, support_kind
        kind, params = support_kind(self.obj)
        return analytic_job, dict(kind=kind, params=params, mat=material(self.obj), name=self.obj.Label)

    def run(self):
        if self.thread is not None and self.thread.isRunning():
            return
        try:
            fn, kw = self.job()
            if kw["kind"] not in ("cage", "strut"):
                raise ValueError("the analytic route needs a template support type")
        except Exception as e:
            self.status.setText("<b>error:</b> %s" % e)
            self.error = str(e)
            self.done = True
            return
        self.done = False
        self.t0 = time.time()
        kind, params, mat, name = kw["kind"], kw["params"], kw["mat"], kw["name"]
        self.thread = JobThread(lambda progress=None, cancel=None: fn(kind, params, mat, name, progress, cancel))
        connect_main(self.thread, self._progress, self._ok_analytic, self._fail)
        self.btn_run.setEnabled(False)
        self.thread.start()

    def _ok_analytic(self, d):
        self.obj.AnalyticJSON = json.dumps(d)
        self._after(d, "analytic")

    def _after(self, d, what):
        self.result = d
        from .convertjobs import summarize
        s = summarize(d)
        txt = "; ".join("%s k %.4g MN/m kt %.4g kN m/rad x_c %.1f mm" % (r["key"], r["kyy"] / 1e6, r["kt"] / 1e3,
                                                                       1e3 * r["x_c"]) for r in s)
        mc = d.get("mass_condensed")
        self.obj.ConversionSummary = ("%s: %s; mass %.4g kg%s" % (
            what, txt, d["mass"]["m_kg"], "; condensed inner %.4g kg" % mc["m_inner"] if mc else ""))[:2000]
        if d.get("mesh_study"):
            self.obj.MeshStudyJSON = json.dumps(d["mesh_study"])
        self.btn_run.setEnabled(True)
        self.btn_fem.setEnabled(True)
        self.btn_cancel.setEnabled(False)
        self.bar.setValue(1000)
        self.status.setText("%s conversion done in %.1f s" % (what, time.time() - self.t0))
        self.refresh_table()
        self.done = True

    # FEM: separate FreeCADCmd process (gmsh + CalculiX), one at a time
    def run_fem(self):
        if _FEM_RUNNING["busy"]:
            self.status.setText("another FEM conversion is running (one CalculiX job at a time)")
            return
        from .convertjobs import fem_command
        base = getattr(self, "workdir_base", None) or (os.path.dirname(self.doc.FileName) if self.doc.FileName
                                                       else App.getUserAppDataDir())
        wd = os.path.join(base, "rotordyn_convert",
                          "%s_%s" % (self.obj.Label, time.strftime("%Y%m%d_%H%M%S"))).replace("\\", "/")
        try:
            self.obj.FemMeshSize = self.h_max.value()
            self.obj.FemRegionSize = self.h_reg.value()
            self.obj.FemDistributing = self.cb_dist.isChecked()
            self.obj.FemCondensedMass = self.cb_mass.isChecked()
            self.obj.FemMeshStudy = self.cb_study.isChecked()
            if self.obj.SupportType == "User solid":
                self.store_selectors()
            cmd, env, res, job = fem_command(self.obj, wd, self.h_max.value(), self.h_reg.value(),
                                             self.cb_dist.isChecked(), self.cb_study.isChecked(),
                                             self.cb_mass.isChecked(), max_nodes=self.max_nodes.value())
        except Exception as e:
            self.status.setText("<b>error:</b> %s" % e)
            self.error = str(e)
            self.done = True
            return
        self.done = False
        self.error = None
        self.t0 = time.time()
        self.fem_workdir = wd
        _FEM_RUNNING["busy"] = True
        self.thread = ProcessThread(cmd, cwd=wd, env=env, result_file=res)
        self.thread.line.connect(lambda ln: None)
        connect_main(self.thread, self._progress, self._ok_fem, self._fail_fem)
        self.btn_fem.setEnabled(False)
        self.btn_run.setEnabled(False)
        self.btn_cancel.setEnabled(True)
        self.log.appendPlainText("FEM job in %s" % wd)
        self.thread.start()

    def _ok_fem(self, d):
        _FEM_RUNNING["busy"] = False
        self.obj.FemJSON = json.dumps(d)
        mesh, total = d.get("mesh", {}), (d.get("timings_s") or {}).get("total_s")
        self.log.appendPlainText("%s nodes, %s tetrahedra%s" % (mesh.get("nodes"), mesh.get("tets"),
                                                                "" if total is None else ", %.1f s" % total))
        self._after(d, "FEM")

    def _fail_fem(self, msg):
        _FEM_RUNNING["busy"] = False
        self.btn_fem.setEnabled(True)
        self._fail(msg)
        self.log.appendPlainText(msg[-1500:])

    def reject(self):
        from . import overlay
        overlay.clear("faces")
        return super().reject()


# ============================================================================================ Campbell
def _refine_box():
    box = QtWidgets.QCheckBox("refine peaks")
    box.setChecked(True)
    box.setToolTip("Adds speeds at the peaks of the response, also at those between two speeds of the grid. The "
                   "peak of a mode with small damping is narrow, so that a grid alone shows a too small largest value.")
    return box


class CampbellPanel(_Panel):
    RESULT_PROP = "CampbellResult"
    TITLE = "RotorDyn: critical speeds"
    ICON = "Campbell"
    RUN_TEXT = "Run Campbell / critical speeds"

    def build_ui(self):
        cont = O.first_of(self.doc, "RotorDynModel")
        rmax = cont.RpmMax if cont else 10000.0
        f = QtWidgets.QFormLayout()
        self.rpm0 = _spin(0, 0, 1e6, 100, 0, "rpm")
        self.rpm1 = _spin(rmax, 0, 1e6, 100, 0, "rpm")
        self.step = _spin(500, 1, 1e5, 50, 1, "rpm")
        self.nmodes = _ispin(24, 1, 200)
        self.fmax = _spin(300, 1, 1e5, 10, 1, "Hz")
        self.cb_cross = QtWidgets.QCheckBox("forward crossings of 1x")
        self.cb_cross.setChecked(True)
        self.cb_refine = QtWidgets.QCheckBox("refine crossings")
        self.cb_refine.setChecked(True)
        self.min_fwd = _spin(0.5, 0.0, 0.99, 0.05, 2)
        self.min_fwd.setToolTip("Crossings are given for the modes with a forward fraction above this value. The modes "
                                "of a casing on anisotropic mounts are nearly planar, with a fraction close to 0.5: "
                                "0.45 includes them.")
        self.cb_peaks = QtWidgets.QCheckBox("response-peak critical speeds")
        self.cb_peaks.setChecked(True)
        self.pstep = _spin(10, 0.1, 1e4, 5, 1, "rpm")
        self.pstart = _spin(200, 0, 1e6, 50, 0, "rpm")
        self.cb_prefine = _refine_box()
        self.comp = QtWidgets.QComboBox()
        self.comp.addItems(["major", "y", "z", "fwd", "bwd"])
        self.cb_sens = QtWidgets.QCheckBox("sensors in the peak search")
        for lab, w in (("speed from", self.rpm0), ("speed to", self.rpm1), ("speed step", self.step),
                       ("modes per speed", self.nmodes), ("f max", self.fmax), ("", self.cb_cross),
                       ("", self.cb_refine), ("forward fraction above", self.min_fwd),
                       ("", self.cb_peaks), ("peak grid from", self.pstart),
                       ("peak grid step", self.pstep), ("", self.cb_prefine), ("peak component", self.comp),
                       ("", self.cb_sens)):
            f.addRow(lab, w)
        self.lay.addLayout(f)

    def job(self):
        peaks = None
        if self.cb_peaks.isChecked():
            peaks = dict(rpm0=self.pstart.value(), rpm1=self.rpm1.value(), step=self.pstep.value(),
                         comp=self.comp.currentText(), sensors=self.cb_sens.isChecked(),
                         refine=self.cb_prefine.isChecked())
        return jobs.campbell_job, dict(rpm0=self.rpm0.value(), rpm1=self.rpm1.value(), step=self.step.value(),
                                       nmodes=self.nmodes.value(), fmax_hz=self.fmax.value(),
                                       crossings=self.cb_cross.isChecked(), refine=self.cb_refine.isChecked(),
                                       min_fwd=self.min_fwd.value(), peaks=peaks)

    def show_result(self, res):
        from . import docks
        d = docks.get_dock(docks.CampbellDock)
        d.set_result(res)
        d.mode_doc = self.doc
        if not getattr(d, "_mode_connected", False):
            d.mode_requested.connect(lambda rpm, hz: show(ModeShapePanel(d.mode_doc, rpm, hz)))
            d._mode_connected = True
        self.dock = d


# ============================================================================================ unbalance
class UnbalancePanel(_Panel):
    RESULT_PROP = "UnbalanceResult"
    TITLE = "RotorDyn: unbalance response"
    ICON = "Unbalance_resp"
    RUN_TEXT = "Run unbalance response"

    def build_ui(self):
        cont = O.first_of(self.doc, "RotorDynModel")
        rmax = cont.RpmMax if cont else 10000.0
        f = QtWidgets.QFormLayout()
        self.rpm0 = _spin(200, 0, 1e6, 100, 0, "rpm")
        self.rpm1 = _spin(rmax, 0, 1e6, 100, 0, "rpm")
        self.step = _spin(10, 0.1, 1e5, 5, 1, "rpm")
        self.cb_refine = _refine_box()
        self.comp = QtWidgets.QComboBox()
        self.comp.addItems(["major", "y", "z", "fwd", "bwd"])
        for lab, w in (("speed from", self.rpm0), ("speed to", self.rpm1), ("speed step", self.step),
                       ("", self.cb_refine), ("component", self.comp)):
            f.addRow(lab, w)
        self.lay.addLayout(f)
        lab = QtWidgets.QLabel("Load cases (unbalances grouped by their Case property):")
        lab.setWordWrap(True)
        self.lay.addWidget(lab)
        self.cases = QtWidgets.QListWidget()
        self.cases.setMaximumHeight(110)
        self.lay.addWidget(self.cases)
        self.cb_together = QtWidgets.QCheckBox("run the checked cases together as one case")
        self.lay.addWidget(self.cb_together)
        g = QtWidgets.QGridLayout()
        self.cb_links = QtWidgets.QCheckBox("link forces (bearing, frame, mount)")
        self.cb_mom = QtWidgets.QCheckBox("link tilt moments")
        self.cb_disks = QtWidgets.QCheckBox("disk orbits")
        self.cb_sens = QtWidgets.QCheckBox("sensors")
        for k, c in enumerate((self.cb_links, self.cb_mom, self.cb_disks, self.cb_sens)):
            c.setChecked(c is not self.cb_mom)
            g.addWidget(c, k // 2, k % 2)
        self.lay.addLayout(g)
        self.fill_cases()

    def fill_cases(self):
        self.cases.clear()
        cs = {}
        for u in O.rd_objects(self.doc, "Unbalance"):
            cs.setdefault(u.Case.strip() or u.Label, []).append(u.Label)
        for cn, names in cs.items():
            it = QtWidgets.QListWidgetItem("%s  (%s)" % (cn, ", ".join(names)))
            it.setData(QtCore.Qt.UserRole, cn)
            it.setFlags(it.flags() | QtCore.Qt.ItemIsUserCheckable)
            it.setCheckState(QtCore.Qt.Checked)
            self.cases.addItem(it)

    def job(self):
        cases = self.rep["cases"]
        chosen = [self.cases.item(i).data(QtCore.Qt.UserRole) for i in range(self.cases.count())
                  if self.cases.item(i).checkState() == QtCore.Qt.Checked]
        sel = {c: cases[c] for c in chosen if c in cases}
        if not sel:
            raise ValueError("no load case selected")
        if self.cb_together.isChecked():
            sel = {"+".join(sel): [u for v in sel.values() for u in v]}
        return jobs.unbalance_job, dict(rpm0=self.rpm0.value(), rpm1=self.rpm1.value(), step=self.step.value(),
                                        cases=sel, comp=self.comp.currentText(), links=self.cb_links.isChecked(),
                                        disks=self.cb_disks.isChecked(), sensors=self.cb_sens.isChecked(),
                                        moments=self.cb_mom.isChecked(), refine=self.cb_refine.isChecked())

    def show_result(self, res):
        from . import docks
        d = docks.get_dock(docks.UnbalanceDock)
        d.set_result(res)
        self.dock = d


# ============================================================================================ FRF
class FrfPanel(_Panel):
    RESULT_PROP = "FrfResult"
    TITLE = "RotorDyn: frequency response"
    ICON = "FRF"
    RUN_TEXT = "Run frequency response"

    def build_ui(self):
        f = QtWidgets.QFormLayout()
        self.body = QtWidgets.QComboBox()
        self.x = _spin(0, -1e6, 1e6, 1, 3, "mm")
        self.dir = QtWidgets.QComboBox()
        self.dir.addItems(["y", "z", "fwd", "bwd", "my", "mz"])
        self.rpm = _spin(0, 0, 1e6, 100, 0, "rpm")
        self.f0 = _spin(1, 0.001, 1e6, 1, 3, "Hz")
        self.f1 = _spin(300, 0.01, 1e6, 10, 2, "Hz")
        self.n = _ispin(600, 2, 200000)
        self.spacing = QtWidgets.QComboBox()
        self.spacing.addItems(["lin", "log"])
        self.comp = QtWidgets.QComboBox()
        self.comp.addItems(["y", "z", "fwd", "bwd", "major"])
        self.stations = QtWidgets.QLineEdit()
        self.stations.setPlaceholderText("e.g. ROT@110; ROT@820; CAS@300; H2")
        self.cb_sens = QtWidgets.QCheckBox("sensors")
        self.cb_sens.setChecked(True)
        self.cb_links = QtWidgets.QCheckBox("link forces")
        for lab, w in (("excitation body", self.body), ("excitation x", self.x), ("direction", self.dir),
                       ("rotor speed", self.rpm), ("f from", self.f0), ("f to", self.f1), ("points", self.n),
                       ("spacing", self.spacing), ("component", self.comp), ("response stations", self.stations),
                       ("", self.cb_sens), ("", self.cb_links)):
            f.addRow(lab, w)
        self.lay.addLayout(f)
        self.fill_bodies()

    def fill_bodies(self):
        self.body.clear()
        for o in O.rd_objects(self.doc, ("Rotor", "Casing")):
            self.body.addItem(o.Label)
        for k, bs in enumerate(O.rd_objects(self.doc, "BearingSupport"), 1):
            if bs.HubMass > 0:
                self.body.addItem(docmodel.hub_name(bs, k))

    @staticmethod
    def parse_stations(txt):
        out = []
        for part in txt.replace(",", ";").split(";"):
            part = part.strip()
            if not part:
                continue
            if "@" in part:
                b, x = part.split("@", 1)
                out.append(dict(body=b.strip(), x=float(x) / 1000.0, name="%s@%s" % (b.strip(), x.strip())))
            else:
                out.append(dict(body=part, x=None, name=part))
        return out

    def job(self):
        b = self.body.currentText()
        at = dict(body=b, x=self.x.value() / 1000.0 if self.model.shaft(b) is not None else None)
        return jobs.frf_job, dict(f0=self.f0.value(), f1=self.f1.value(), n=self.n.value(),
                                  spacing=self.spacing.currentText(), at=at, direction=self.dir.currentText(),
                                  rpm=self.rpm.value(), stations=self.parse_stations(self.stations.text()),
                                  sensors=self.cb_sens.isChecked(), links=self.cb_links.isChecked(),
                                  comp=self.comp.currentText())

    def show_result(self, res):
        from . import docks
        d = docks.get_dock(docks.FrfDock)
        d.set_result(res)
        self.dock = d


# ============================================================================================ mode shape
class ModeShapePanel(_Panel):
    RESULT_PROP = "ModesResult"
    TITLE = "RotorDyn: mode shape"
    ICON = "ModeShape"
    RUN_TEXT = "Compute modes"

    def __init__(self, doc, rpm=None, hz=None):
        self._rpm0, self._hz0 = rpm, hz
        super().__init__(doc)
        self.timer = QtCore.QTimer()
        self.timer.timeout.connect(self._tick)
        self.phase = 0.0
        self.ov = None

    def build_ui(self):
        f = QtWidgets.QFormLayout()
        self.rpm = _spin(self._rpm0 or 0.0, 0, 1e6, 100, 1, "rpm")
        self.nmodes = _ispin(12, 1, 400)
        f.addRow("speed", self.rpm)
        f.addRow("modes", self.nmodes)
        self.lay.addLayout(f)
        self.table = QtWidgets.QTableWidget(0, 5)
        self.table.setHorizontalHeaderLabels(["mode", "f [Hz]", "zeta", "whirl", "rotor KE"])
        self.table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectRows)
        self.table.setMinimumHeight(170)
        self.table.itemSelectionChanged.connect(self._select)
        self.lay.addWidget(self.table)
        g = QtWidgets.QFormLayout()
        self.scale = QtWidgets.QSlider(QtCore.Qt.Horizontal)
        self.scale.setRange(1, 200)
        self.scale.setValue(40)
        self.scale.valueChanged.connect(self._rescale)
        self.phase_sl = QtWidgets.QSlider(QtCore.Qt.Horizontal)
        self.phase_sl.setRange(0, 359)
        self.phase_sl.valueChanged.connect(self._set_phase)
        g.addRow("amplitude [mm]", self.scale)
        g.addRow("phase [deg]", self.phase_sl)
        self.lay.addLayout(g)
        row = QtWidgets.QHBoxLayout()
        self.btn_play = QtWidgets.QPushButton("Play")
        self.btn_play.setCheckable(True)
        self.btn_play.toggled.connect(self._play)
        b2 = QtWidgets.QPushButton("Clear")
        b2.clicked.connect(self._clear)
        row.addWidget(self.btn_play)
        row.addWidget(b2)
        self.lay.addLayout(row)

    def job(self):
        return jobs.modes_job, dict(rpm=self.rpm.value(), nmodes=self.nmodes.value(), hz=self._hz0)

    def show_result(self, res):
        ms = res["modes"]
        if len(ms) > self.nmodes.value():               # more modes, up to the frequency asked for
            self.nmodes.setValue(len(ms))
        self.table.setRowCount(len(ms))
        for i, m in enumerate(ms):
            vals = ["%d" % (i + 1), "%.3f" % m["hz"], "%.4f" % m["zeta"], "FW" if m["whirl"] > 0 else "BW",
                    "%.2f" % m["kin_role"].get("rotor", 0.0)]
            for j, v in enumerate(vals):
                self.table.setItem(i, j, QtWidgets.QTableWidgetItem(v))
        self.table.resizeColumnsToContents()
        k = 0
        if self._hz0 is not None and ms:
            k = int(np.argmin([abs(m["hz"] - self._hz0) for m in ms]))
        if ms:
            self.table.selectRow(k)
            self.select_mode(k)
            self.btn_play.setChecked(True)

    def select_mode(self, k):
        from . import overlay
        m = self.result["modes"][k]
        overlay.clear("model")
        self.ov = overlay.ModeShapeOverlay(self.model, m, self.scale.value(), hub_radii(self.doc, self.rep)).attach()
        self.ov.set_phase(math.radians(self.phase_sl.value()))
        self.status.setText("mode %d: %.3f Hz, zeta %.4f, %s whirl (forward fraction %.3f) at %.0f rpm" % (
            k + 1, m["hz"], m["zeta"], "forward" if m["whirl"] > 0 else "backward", m["fwd_frac"],
            self.result["rpm"]))

    def _select(self):
        rows = self.table.selectionModel().selectedRows()
        if rows and self.result:
            self.select_mode(rows[0].row())

    def _rescale(self, v):
        if self.ov:
            self.ov.set_scale(v)
            self.ov.set_phase(self.phase)

    def _set_phase(self, deg):
        self.phase = math.radians(deg)
        if self.ov:
            self.ov.set_phase(self.phase)

    def _play(self, on):
        if on:
            self.timer.start(40)
            self.btn_play.setText("Pause")
        else:
            self.timer.stop()
            self.btn_play.setText("Play")

    def _tick(self):
        self.phase_sl.setValue((self.phase_sl.value() + 8) % 360)

    def _clear(self):
        from . import overlay
        self.btn_play.setChecked(False)
        overlay.clear("mode")
        self.ov = None

    def reject(self):
        self.timer.stop()
        self._clear()
        return super().reject()


# ============================================================================================ nonlinear run-up
class NonlinearPanel(_Panel):
    """Nonlinear run-up: speed profile, unbalance case, time step, reduction, run-down for the hysteresis, checks of
    the time step and of the cut-off frequency. The result is shown in the NonlinearDock and stored in the document
    (RotorDynModel.NonlinearResult)."""
    RESULT_PROP = "NonlinearResult"
    LINEAR = False
    TITLE = "RotorDyn: nonlinear run-up"
    ICON = "NonlinearRunup"
    RUN_TEXT = "Run nonlinear run-up"

    def build_ui(self):
        from . import nljobs
        cont = O.first_of(self.doc, "RotorDynModel")
        self.cont = cont
        rmax = cont.RpmMax if cont else 10000.0
        s = nljobs.default_settings(rmax)
        try:
            if cont is not None and cont.NonlinearCase:
                s.update(json.loads(cont.NonlinearCase))
        except Exception:
            pass
        self.settings0 = s
        try:
            self.model, self.rep = docmodel.build_model(self.doc)
        except Exception as e:
            self.model, self.rep = None, dict(cases={}, links={})
            self.lay.addWidget(QtWidgets.QLabel("<b>Model error:</b> %s" % e))
        lab = QtWidgets.QLabel("Time integration of the rotor-stator model with its nonlinear supports (pi-film SFD "
                               "with bore contact, rub contact): reduced linear part, Newmark with Newton iteration "
                               "on the nonlinear link coordinates, prescribed speed, gravity and unbalance.")
        self.workdir = None
        lab.setWordWrap(True)
        self.lay.addWidget(lab)
        nll = nljobs.nonlinear_links(self.model) if self.model is not None else []
        txt = "<br>".join("<b>%s</b>: %s" % (n, nljobs.describe_law(l)) for n, l in nll) or \
            "<b>No nonlinear support</b> (set SFD + SFD_Nonlinear or Rub on a bearing support): the run is linear."
        self.links_info = QtWidgets.QLabel(txt)
        self.links_info.setWordWrap(True)
        self.lay.addWidget(self.links_info)
        f = QtWidgets.QFormLayout()
        self.case = QtWidgets.QComboBox()
        self.case.addItems(list(self.rep.get("cases", {})) or ["(none)"])
        if s.get("case") and s["case"] in self.rep.get("cases", {}):
            self.case.setCurrentText(s["case"])
        self.scale = _spin(s["scale"], 0.0, 1e6, 0.5, 3, "x")
        self.kind = QtWidgets.QComboBox()
        self.kind.addItems(["run-up", "constant speed"])
        self.kind.setCurrentText(s["profile"])
        self.rpm0 = _spin(s["rpm0"], 0, 1e6, 100, 0, "rpm")
        self.rpm1 = _spin(s["rpm1"], 0, 1e6, 500, 0, "rpm")
        self.t_hold = _spin(s["T_hold"], 0.0, 100.0, 0.1, 3, "s")
        self.t_ramp = _spin(s["T_ramp"], 0.001, 1000.0, 0.5, 3, "s")
        self.rate = QtWidgets.QLabel("")
        self.rpm_c = _spin(s["rpm_const"], 0, 1e6, 500, 0, "rpm")
        self.t_c = _spin(s["T_const"], 0.001, 1000.0, 0.5, 3, "s")
        self.cb_down = QtWidgets.QCheckBox("also run down at the same rate (run-up vs run-down hysteresis)")
        self.cb_down.setChecked(bool(s["rundown"]))
        self.settle = _spin(s["settle_s"], 0.0, 100.0, 0.5, 2, "s")
        self.dt = _spin(s["dt"], 1e-7, 1e-2, 1e-5, 7, "s")
        self.every = _ispin(int(s["every"]), 1, 1000)
        self.fcut = _spin(s["fcut"], 1.0, 1e6, 500, 0, "Hz")
        self.red = QtWidgets.QComboBox()
        self.red.addItems(["free", "fixed"])
        self.red.setCurrentText(s.get("reduction", "free"))
        self.cb_grav = QtWidgets.QCheckBox("gravity 9.81 m/s^2 along -z")
        self.cb_grav.setChecked(bool(s["gravity"]))
        self.orbits = QtWidgets.QLineEdit(" ".join("%g" % x for x in s.get("orbit_rpm", [])))
        self.bin = _spin(s["bin_rpm"], 1.0, 1e5, 50, 0, "rpm")
        self.cb_dt2 = QtWidgets.QCheckBox("check: rerun with dt / 2")
        self.cb_dt2.setChecked(bool(s.get("dt_half")))
        self.cb_fc2 = QtWidgets.QCheckBox("check: rerun with 2 x modal cut-off")
        self.cb_fc2.setChecked(bool(s.get("fcut_double")))
        self.cb_files = QtWidgets.QCheckBox("store the input deck and the result files of the run")
        self.cb_files.setToolTip("folder %s; the history of every output at every sample takes about 5 MB per second "
                                 "of the run" % locations.runs_dir("nonlinear"))
        for labt, w in (("unbalance case", self.case), ("unbalance scale", self.scale), ("speed profile", self.kind),
                        ("run-up from", self.rpm0), ("run-up to", self.rpm1), ("hold before the ramp", self.t_hold),
                        ("ramp time", self.t_ramp), ("", self.rate), ("constant speed", self.rpm_c),
                        ("duration (constant)", self.t_c), ("", self.cb_down), ("time at the top speed", self.settle),
                        ("time step", self.dt), ("store every n-th step", self.every), ("modal cut-off", self.fcut),
                        ("reduction (modes)", self.red), ("", self.cb_grav), ("orbits at [rpm]", self.orbits),
                        ("speed bin", self.bin), ("", self.cb_dt2), ("", self.cb_fc2),
                        ("", self.cb_files)):
            f.addRow(labt, w)
        self.lay.addLayout(f)
        for w in (self.rpm0, self.rpm1, self.t_ramp):
            w.valueChanged.connect(self._rate)
        self.kind.currentIndexChanged.connect(self._kind)
        self._rate()
        self._kind()
        row = QtWidgets.QHBoxLayout()
        b = QtWidgets.QPushButton("Show stored result")
        b.clicked.connect(self.show_stored)
        row.addWidget(b)
        self.lay.addLayout(row)
        self.text = QtWidgets.QPlainTextEdit()
        self.text.setReadOnly(True)
        self.text.setMinimumHeight(140)
        fnt = QtGui.QFont("Consolas")
        fnt.setPointSize(8)
        self.text.setFont(fnt)
        self.lay.addWidget(self.text)

    def _rate(self, *a):
        self.rate.setText("rate %.0f rpm/s" % ((self.rpm1.value() - self.rpm0.value()) / max(self.t_ramp.value(),
                                                                                              1e-9)))

    def _kind(self, *a):
        c = self.kind.currentText() == "constant speed"
        for w in (self.rpm0, self.rpm1, self.t_hold, self.t_ramp, self.cb_down, self.settle):
            w.setEnabled(not c)
        for w in (self.rpm_c, self.t_c):
            w.setEnabled(c)

    def settings(self):
        from . import nljobs
        s = nljobs.default_settings()
        try:
            orb = [float(x) for x in self.orbits.text().replace(",", " ").split()]
        except ValueError:
            raise ValueError("orbit speeds: numbers separated by blanks")
        s.update(case=self.case.currentText(), scale=self.scale.value(), profile=self.kind.currentText(),
                 rpm0=self.rpm0.value(), rpm1=self.rpm1.value(), T_hold=self.t_hold.value(),
                 T_ramp=self.t_ramp.value(), rpm_const=self.rpm_c.value(), T_const=self.t_c.value(),
                 rundown=self.cb_down.isChecked(), settle_s=self.settle.value(), dt=self.dt.value(),
                 every=self.every.value(), fcut=self.fcut.value(), reduction=self.red.currentText(),
                 gravity=self.cb_grav.isChecked(), orbit_rpm=orb, bin_rpm=self.bin.value(),
                 dt_half=self.cb_dt2.isChecked(), fcut_double=self.cb_fc2.isChecked())
        return s

    def job(self):
        from . import nljobs
        s = self.settings()
        if self.cont is not None:
            self.cont.NonlinearCase = json.dumps(s)
        self.workdir = None
        if self.cb_files.isChecked():
            self.workdir = os.path.join(locations.runs_dir("nonlinear"), "%s_%s_%s" % (
                self.doc.Name, re.sub(r"[^A-Za-z0-9_.-]", "_", s["case"]), time.strftime("%Y%m%d_%H%M%S")))
        return nljobs.nonlinear_job, dict(cases=self.rep["cases"], case_name=s["case"], s=s, folder=self.workdir)

    def show_result(self, res):
        from . import docks, nljobs
        d = docks.get_dock(docks.NonlinearDock)
        d.set_result(res)
        self.dock = d
        self.text.setPlainText("\n".join(nljobs.summary_lines(res)) +
                               ("\nfiles of the run: %s" % self.workdir if self.workdir else ""))

    def show_stored(self):
        res = stored_result(self.doc, self.RESULT_PROP)
        if res is None:
            self.status.setText("no stored nonlinear result in this document")
            return None
        self.workdir = None
        self.show_result(res)
        self.status.setText("stored result shown (%s)" % res.get("case_name", ""))
        return res


# ============================================================================================ multibody analysis
class MultibodyPanel(_Panel):
    """Multibody analysis of the whole document: its rotors and casings as flexible parts and its drive train (shafts,
    gears, engines, propellers, governors). Modes over the speed with those of the lateral model beside them, or a time
    run (as modeled, fuel cut, steps of the fuel flow or of the reference speed, run-up, constant speed) from a trimmed
    state on request. The result is shown in the MultibodyDock and stored in the document
    (RotorDynModel.MultibodyResult)."""
    RESULT_PROP = "MultibodyResult"
    TITLE = "RotorDyn: multibody analysis"
    ICON = "Multibody"
    RUN_TEXT = "Run multibody analysis"

    def __init__(self, doc, analysis=None):
        self.analysis0 = analysis
        super().__init__(doc)

    def build_ui(self):
        from . import mbjobs
        self.cont = cont = O.first_of(self.doc, "RotorDynModel")
        self.workdir = None
        rmax = cont.RpmMax if cont else 10000.0
        stored = getattr(cont, "MultibodyCase", "") or getattr(cont, "MBDynCase", "")   # MBDynCase: earlier versions
        try:
            s = mbjobs.load_settings(stored, rmax)
        except ValueError:
            s = mbjobs.default_settings(rmax)
        if self.analysis0:
            s["analysis"] = self.analysis0
        self.settings0 = s
        self.model_info = QtWidgets.QLabel("")
        self.model_info.setWordWrap(True)
        self.lay.addWidget(self.model_info)
        try:
            self._build()
        except Exception as e:
            self.drive = None
            self.model_info.setText("<b>Model error:</b> %s" % e)
        rotor = self.model is not None
        shafts = [q.name for q in self.drive.shafts] if self.drive else []
        f = QtWidgets.QFormLayout()
        self.analysis = QtWidgets.QComboBox()
        self.analysis.addItems(["modes over the speed", "time run"])
        self.analysis.setCurrentIndex(0 if s["analysis"] == "campbell" else 1)
        f.addRow("analysis", self.analysis)
        self.threads = _ispin(int(s["threads"]), 1, os.cpu_count() or 1)
        f.addRow("threads", self.threads)
        self.lay.addLayout(f)
        # ---------------------------------------------------------------- modes
        self.g_modes = QtWidgets.QGroupBox("Modes over the speed")
        fm = QtWidgets.QFormLayout(self.g_modes)
        self.rpm0 = _spin(s["rpm0"], 0, 1e6, 100, 1, "rpm")
        self.rpm1 = _spin(s["rpm1"], 0, 1e6, 500, 1, "rpm")
        self.step = _spin(s["step"], 0.001, 1e6, 100, 3, "rpm")
        self.fmin = _spin(s["fmin_hz"], 0.0, 1e6, 0.5, 2, "Hz")
        self.fmax = _spin(s["fmax_hz"], 0.1, 1e6, 10, 1, "Hz")
        self.nsub = _ispin(int(s["nsub"]), 1, 16)
        self.cb_cmp = QtWidgets.QCheckBox("compare with the modes of the lateral model")
        self.cb_cmp.setChecked(bool(s["compare_lateral"]))
        self.nmodes = _ispin(int(s["nmodes"]), 1, 400)
        self.ref_shaft = QtWidgets.QComboBox()
        self.ref_shaft.addItems(shafts or ["-"])
        ref = s["ref_shaft"] or (self.drive.reference[0] if self.drive and self.drive.reference else "")
        if ref in shafts:
            self.ref_shaft.setCurrentText(ref)
        for text, w in (("speed from", self.rpm0), ("speed to", self.rpm1), ("speed step", self.step),
                        ("lowest frequency", self.fmin), ("highest frequency", self.fmax),
                        ("beams per segment of the lateral model", self.nsub), ("", self.cb_cmp),
                        ("modes of the lateral model per speed", self.nmodes),
                        ("speed is that of the shaft", self.ref_shaft)):
            fm.addRow(text, w)
        for w in (self.nsub, self.cb_cmp, self.nmodes):
            w.setEnabled(rotor)
        self.ref_shaft.setEnabled(not rotor and len(shafts) > 1)
        self.lay.addWidget(self.g_modes)
        # ---------------------------------------------------------------- time run
        self.g_time = QtWidgets.QGroupBox("Time run")
        ft = QtWidgets.QFormLayout(self.g_time)
        self.profile = QtWidgets.QComboBox()
        self.profile.addItems(mbjobs.PROFILES)
        self.profile.setCurrentText(s["profile"])
        self.t_final = _spin(s["t_final"], 1e-4, 1e5, 1.0, 4, "s")
        self.rpm = _spin(s["rpm"], 0, 1e6, 100, 3, "rpm")
        self.rpm_start = _spin(s["rpm_start"], 0, 1e6, 100, 1, "rpm")
        self.rpm_end = _spin(s["rpm_end"], 0, 1e6, 100, 1, "rpm")
        self.t_sweep = _spin(s["T_sweep"], 1e-3, 1e5, 0.5, 3, "s")
        self.bin = _spin(s["bin_rpm"], 1.0, 1e5, 50, 1, "rpm")
        self.method = QtWidgets.QComboBox()
        self.method.addItems(mbjobs.CURVE_METHODS)
        self.method.setCurrentText(s["curve_method"])
        self.method.setToolTip("demodulation: a filter of 6 Hz, for a slow run-up, without values within 0.15 s of "
                               "its ends and below 900 rpm; fit: least squares in each speed bin, for a fast run-up")
        self.t_event = _spin(s["t_event"], 0, 1e5, 0.1, 4, "s")
        self.ramp = _spin(s["ramp"], 1e-6, 1e4, 0.001, 6, "s")
        self.step_pct = _spin(s["step_pct"], -100, 1000, 1, 3, "%")
        self.after = QtWidgets.QComboBox()
        self.after.addItems(mbjobs.AFTER_CUT)
        self.after.setCurrentText(s["pitch_after_cut"])
        self.feather = _spin(s["feather_deg"], -90, 120, 1, 2, "deg")
        self.feather_t = _spin(s["feather_time"], 1e-3, 1e4, 0.5, 2, "s")
        self.cb_trim_pitch = QtWidgets.QCheckBox("find the pitch for a thrust of")
        self.cb_trim_pitch.setChecked(bool(s["trim_pitch"]))
        self.thrust = _spin(s["thrust_target"], -1e7, 1e7, 10, 2, "N")
        self.cb_trim_fuel = QtWidgets.QCheckBox("find the fuel flow for the torque of the propeller")
        self.cb_trim_fuel.setChecked(bool(s["trim_fuel"]))
        self.unb = QtWidgets.QLineEdit(", ".join(s["unbalance"] or []))
        names = [u.name for u in self.model.unbalances] if rotor else []
        self.unb.setPlaceholderText("(none)")
        self.unb.setToolTip("names of the unbalances that act, separated by commas; the model has: %s"
                            % (", ".join(names) or "none"))
        self.cb_nonlinear = QtWidgets.QCheckBox("nonlinear laws of the supports (squeeze film, rub)")
        self.cb_nonlinear.setChecked(bool(s["nonlinear"]))
        self.cb_gravity = QtWidgets.QCheckBox("gravity 9.81 m/s^2 along -z")
        self.cb_gravity.setChecked(bool(s["gravity"]))
        self.nsub_time = _ispin(int(s["nsub_time"]), 1, 16)
        self.step_mode = QtWidgets.QComboBox()
        self.step_mode.addItems(mbjobs.STEP_MODES)
        self.step_mode.setCurrentText(s["step_mode"])
        self.deg_step = _spin(s["deg_per_step"], 0.01, 90.0, 0.5, 3, "deg")
        self.dt = _spin(s["dt"], 1e-8, 1.0, 1e-5, 8, "s")
        self.maxit = _ispin(int(s["max_iterations"]), 1, 500)
        self.every = _ispin(int(s["output_every"]), 0, 100000)
        self.maxout = _ispin(int(s["max_output_steps"]), 100, 10000000)
        self.end_win = _spin(s["end_window"], 1e-4, 1e4, 0.1, 3, "s")
        for text, w in (("profile", self.profile), ("duration", self.t_final),
                        ("speed of the rotors" if rotor else "speed", self.rpm), ("run-up from", self.rpm_start),
                        ("run-up to", self.rpm_end), ("run-up time", self.t_sweep),
                        ("speed bin of the curves", self.bin), ("synchronous part by", self.method),
                        ("time of the event", self.t_event), ("duration of the event", self.ramp),
                        ("size of the step", self.step_pct), ("pitch after the fuel cut", self.after),
                        ("feather to", self.feather), ("feather time", self.feather_t),
                        ("start: propeller", self.cb_trim_pitch), ("", self.thrust),
                        ("start: engine", self.cb_trim_fuel), ("unbalances", self.unb), ("", self.cb_nonlinear),
                        ("", self.cb_gravity),
                        ("beams per segment of the lateral model", self.nsub_time), ("time step in", self.step_mode),
                        ("rotation per step", self.deg_step), ("time step", self.dt),
                        ("largest number of iterations", self.maxit),
                        ("output every n-th step (0: automatic)", self.every),
                        ("output points (automatic)", self.maxout), ("window of the mean values", self.end_win)):
            ft.addRow(text, w)
        for w in (self.unb, self.cb_nonlinear, self.nsub_time):
            w.setEnabled(rotor)
        self.lay.addWidget(self.g_time)
        self.cb_files = QtWidgets.QCheckBox("store the input deck and the result files of the run")
        self.cb_files.setToolTip("folder %s" % locations.runs_dir("multibody"))
        self.lay.addWidget(self.cb_files)
        for w in (self.analysis, self.profile, self.after, self.step_mode):
            w.currentIndexChanged.connect(self._enable)
        self.cb_trim_pitch.stateChanged.connect(self._enable)
        self._enable()
        row = QtWidgets.QHBoxLayout()
        for text, fn in (("Show stored result", self.show_stored), ("Save input deck...", self.save_deck_dialog)):
            b = QtWidgets.QPushButton(text)
            b.clicked.connect(lambda checked=False, f=fn: f())
            row.addWidget(b)
        self.lay.addLayout(row)
        self.text = QtWidgets.QPlainTextEdit()
        self.text.setReadOnly(True)
        self.text.setMinimumHeight(140)
        fnt = QtGui.QFont("Consolas")
        fnt.setPointSize(8)
        self.text.setFont(fnt)
        self.lay.addWidget(self.text)

    def _enable(self, *a):
        """Fields that the analysis and the profile use."""
        modes = self.analysis.currentIndex() == 0
        self.g_modes.setVisible(modes)
        self.g_time.setVisible(not modes)
        p, d = self.profile.currentText(), self.drive
        up, cut, step = p == "run-up", p == "fuel cut", p in ("fuel step", "reference speed step")
        prop, engine = bool(d and d.propellers), bool(d and d.engines)
        degrees = self.step_mode.currentText() == "deg per step"
        for w, on in ((self.t_final, not up), (self.rpm, not up and (self.model is not None or p == "constant speed")),
                      (self.rpm_start, up), (self.rpm_end, up), (self.t_sweep, up),
                      (self.bin, up and self.model is not None), (self.method, up and self.model is not None),
                      (self.t_event, cut or step), (self.ramp, cut or step),
                      (self.step_pct, step), (self.after, cut and prop),
                      (self.feather, cut and prop and self.after.currentText() == "feathered"),
                      (self.feather_t, cut and prop and self.after.currentText() == "feathered"),
                      (self.cb_trim_pitch, prop), (self.thrust, prop and self.cb_trim_pitch.isChecked()),
                      (self.cb_trim_fuel, prop and engine), (self.deg_step, degrees), (self.dt, not degrees)):
            w.setEnabled(on)

    def settings(self):
        from . import mbjobs
        d = self.drive
        s = dict(mbjobs.default_settings(), **self.settings0)
        s.update(analysis="campbell" if self.analysis.currentIndex() == 0 else "time", threads=self.threads.value(),
                 rpm0=self.rpm0.value(), rpm1=self.rpm1.value(), step=self.step.value(), fmin_hz=self.fmin.value(),
                 fmax_hz=self.fmax.value(), nsub=self.nsub.value(), compare_lateral=self.cb_cmp.isChecked(),
                 nmodes=self.nmodes.value(), ref_shaft=self.ref_shaft.currentText() if d and d.shafts else "",
                 profile=self.profile.currentText(), t_final=self.t_final.value(), rpm=self.rpm.value(),
                 rpm_start=self.rpm_start.value(), rpm_end=self.rpm_end.value(), T_sweep=self.t_sweep.value(),
                 bin_rpm=self.bin.value(), t_event=self.t_event.value(), ramp=self.ramp.value(),
                 step_pct=self.step_pct.value(), pitch_after_cut=self.after.currentText(),
                 feather_deg=self.feather.value(), feather_time=self.feather_t.value(),
                 trim_pitch=bool(d and d.propellers) and self.cb_trim_pitch.isChecked(),
                 thrust_target=self.thrust.value(),
                 trim_fuel=bool(d and d.propellers and d.engines) and self.cb_trim_fuel.isChecked(),
                 unbalance=[n.strip() for n in self.unb.text().split(",") if n.strip()] if self.model else [],
                 nonlinear=self.cb_nonlinear.isChecked(), gravity=self.cb_gravity.isChecked(),
                 curve_method=self.method.currentText(), nsub_time=self.nsub_time.value(),
                 step_mode=self.step_mode.currentText(), deg_per_step=self.deg_step.value(), dt=self.dt.value(),
                 max_iterations=self.maxit.value(), output_every=self.every.value(),
                 max_output_steps=self.maxout.value(), end_window=self.end_win.value())
        return s

    def _build(self):
        from . import dtmodel
        self.build = b = dtmodel.build(self.doc)
        self.model, self.rep, self.drive = b["model"], b["rep"], b["drive"]
        self.model_info.setText("<br>".join(dtmodel.summary_lines(b)))

    def build_model(self):
        self._build()
        if self.model is not None:
            docmodel.store_model(self.doc, self.model, self.rep)

    def job(self):
        from . import mbjobs
        s = self.settings()
        self.LINEAR = self.model is not None and not (s["analysis"] == "time" and s["nonlinear"])
        if self.cont is not None:
            self.cont.MultibodyCase = json.dumps(s)
        self.workdir = None
        if self.cb_files.isChecked():
            self.workdir = os.path.join(locations.runs_dir("multibody"), "%s_%s_%s" % (
                self.doc.Name, "modes" if s["analysis"] == "campbell" else s["profile"].replace(" ", "_"),
                time.strftime("%Y%m%d_%H%M%S")))
        return mbjobs.multibody_job, dict(drive=self.drive, s=s, folder=self.workdir, name=self.doc.Name)

    def show_result(self, res):
        from . import docks, mbjobs
        d = docks.get_dock(docks.MultibodyDock)
        d.set_result(res)
        self.dock = d
        self.text.setPlainText("\n".join(["note: " + n for n in self.build["notes"]] + mbjobs.summary_lines(res)) +
                               ("\nfiles of the run: %s" % self.workdir if self.workdir else ""))

    def show_stored(self):
        from . import mbjobs
        res = stored_result(self.doc, self.RESULT_PROP) or mbjobs.convert_result(stored_result(self.doc, "MBDynResult"))
        if res is None:
            self.status.setText("no stored result of the multibody analysis in this document")
            return None
        self.workdir = None
        self.show_result(res)
        self.status.setText("stored result shown (%s)" % res.get("time", ""))
        return res

    def save_deck_dialog(self, path=None):
        """Input deck of the run for the program rotordyn; path: without the file dialog."""
        from . import mbjobs
        try:
            self._build()
            text, notes = mbjobs.input_deck(self.model, self.drive, self.settings(), self.doc.Name)
        except Exception as e:
            self.error = str(e)
            self.status.setText("<b>Model error:</b> %s" % e)
            return None
        if path is None:
            path, _ = QtWidgets.QFileDialog.getSaveFileName(self.form, "Save input deck", os.path.join(
                os.path.expanduser("~"), self.doc.Name + "_multibody.rdk"), "input deck (*.rdk)")
        if path:
            with open(path, "w", encoding="utf-8", newline="\n") as fh:
                fh.write(text)
            self.status.setText("<br>".join(["input deck: %s" % path] + mbjobs.remark_lines(notes)))
        return path


class SettingsDialog(QtWidgets.QDialog):
    """Solver settings: path of the program rotordyn; shows the copy in use and runs a test model with it."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("RotorDyn: solver settings")
        self.setWindowIcon(QtGui.QIcon(icon("Settings")))
        lay = QtWidgets.QVBoxLayout(self)
        intro = QtWidgets.QLabel("Every analysis of the workbench runs the program rotordyn. Without a path the "
                                 "program of the package is used, then the one on the search path of the system. The "
                                 "environment variable RD_ROTORDYN_EXE has priority over the path given here.")
        intro.setWordWrap(True)
        lay.addWidget(intro)
        f = QtWidgets.QFormLayout()
        self.exe = QtWidgets.QLineEdit(locations.preference("RotordynExe"))
        self.exe.setPlaceholderText("(automatic)")
        row = QtWidgets.QHBoxLayout()
        row.addWidget(self.exe, 1)
        b = QtWidgets.QPushButton("...")
        b.clicked.connect(self._browse)
        row.addWidget(b)
        f.addRow("program rotordyn", row)
        lay.addLayout(f)
        self.info = QtWidgets.QLabel("")
        self.info.setWordWrap(True)
        self.info.setTextInteractionFlags(QtCore.Qt.TextSelectableByMouse)
        lay.addWidget(self.info)
        row = QtWidgets.QHBoxLayout()
        bt = QtWidgets.QPushButton("Test the program")
        bt.clicked.connect(self.test)
        row.addWidget(bt)
        row.addStretch(1)
        bb = QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.Save | QtWidgets.QDialogButtonBox.Cancel)
        bb.accepted.connect(self.save)
        bb.rejected.connect(self.reject)
        row.addWidget(bb)
        lay.addLayout(row)
        self.exe.textChanged.connect(lambda *_: self.refresh())
        self.refresh()
        self.resize(640, 240)

    def _browse(self):
        p, _ = QtWidgets.QFileDialog.getOpenFileName(
            self, "Program rotordyn", self.exe.text() or os.path.expanduser("~"),
            "rotordyn (rotordyn.exe rotordyn);;all (*)")
        if p:
            self.exe.setText(p)

    def path(self):
        """The program that the text of the dialog gives."""
        return locations.rotordyn_exe(self.exe.text().strip())

    def refresh(self, extra=""):
        p = self.path()
        self.info.setText("<b>in use:</b> %s%s" % (p or "not found", "<br>" + extra if extra else ""))
        return p

    def test(self):
        from . import solver
        try:
            txt = "<b>test:</b> " + solver.self_test(self.path())
        except Exception as e:
            txt = "<b>test failed:</b> %s" % e
        self.refresh(txt)
        return txt

    def _store(self):
        locations.set_preference("RotordynExe", self.exe.text().strip())

    def save(self):
        self._store()
        self.accept()
