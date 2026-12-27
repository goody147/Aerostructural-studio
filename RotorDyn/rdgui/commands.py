# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""GUI commands of the RotorDyn workbench (toolbar / menu "RotorDyn")."""
from __future__ import annotations

import os

import FreeCAD as App
import FreeCADGui as Gui
from PySide import QtWidgets

from . import factory as F
from . import icon
from . import objects as O


def _doc(create=True):
    d = App.ActiveDocument
    if d is None and create:
        d = App.newDocument("RotorDyn")
    return d


def _sel_objects():
    return [s.Object for s in Gui.Selection.getSelectionEx()]


def _sel_of(typ):
    for o in _sel_objects():
        if O.rd_type(o) == typ or (isinstance(typ, tuple) and O.rd_type(o) in typ):
            return o
    return None


def rotor_span(doc):
    return O.body_span(O.first_of(doc, "Rotor")) or (0.0, 400.0)


LAST_ERROR = {}


class _Cmd:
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


# ============================================================================================ geometry
STARTER_ROTOR = dict(outer=[(0.0, 15.0), (190.0, 15.0), (190.0, 60.0), (210.0, 60.0), (210.0, 15.0), (400.0, 15.0)],
                     r_in=8.0, x0=0.0, x1=400.0)
STARTER_CASING = dict(outer=[(0.0, 86.0), (400.0, 86.0)], r_in=80.0, x0=0.0, x1=400.0)


def new_body_from_sketch(doc, kind):
    from .sketchprofile import make_revolved_body, tube_with_steps
    s = STARTER_ROTOR if kind == "Rotor" else STARTER_CASING
    pts = tube_with_steps(s["outer"], s["r_in"], s["x0"], s["x1"])
    body, sk, rev = make_revolved_body(doc, "%sBody" % kind, pts, "%s (sketch)" % kind)
    return body, sk


class CmdNewRotor(_Cmd):
    ICON, MENU = "Rotor", "New rotor from sketch"
    TIP = ("Creates a PartDesign body with a starter half-profile sketch (XY plane: x = axis, y = radius), revolved "
           "about the X axis, and a Rotor object linked to it; the sketch opens for editing. With a solid selected, "
           "the Rotor is linked to that solid instead.")
    KIND = "Rotor"
    NEEDS_DOC = False

    def run(self):
        doc = _doc()
        used = {getattr(b.Source, "Name", None) for b in O.rd_objects(doc, ("Rotor", "Casing"))}
        sel = [o for o in _sel_objects() if hasattr(o, "Shape") and not O.rd_type(o) and o.Name not in used
               and o.TypeId not in ("Sketcher::SketchObject",) and not o.Shape.isNull() and o.Shape.Solids]
        Gui.Selection.clearSelection()
        if sel:
            src, sk = sel[0], None
        else:
            src, sk = new_body_from_sketch(doc, self.KIND)
        mk = F.make_rotor if self.KIND == "Rotor" else F.make_casing
        obj = mk(doc, src, self.KIND if not O.rd_objects(doc, self.KIND) else self.KIND + "%d"
                 % (len(O.rd_objects(doc, self.KIND)) + 1))
        if self.KIND == "Casing":
            try:
                src.ViewObject.Transparency = 70
            except Exception:
                pass
        doc.recompute()
        if sk is not None:
            Gui.ActiveDocument.setEdit(sk.Name)


class CmdNewCasing(CmdNewRotor):
    ICON, MENU = "Casing", "New casing from sketch"
    TIP = "As 'New rotor from sketch', for a stator (casing) body (speed ratio 0, shown transparent)."
    KIND = "Casing"


class CmdAddDisk(_Cmd):
    ICON, MENU = "Disk", "Add lumped disk"
    TIP = "Explicit lumped mass / inertia on the selected Rotor or Casing (default: first rotor) at mid-span."

    def run(self):
        doc = _doc()
        body = _sel_of(("Rotor", "Casing")) or O.first_of(doc, "Rotor")
        x0, x1 = rotor_span(doc)
        o = F.make_disk(doc, body, 0.5 * (x0 + x1), "Disk", Mass=1.0, Ip=1e-3, It=5e-4)
        doc.recompute()
        Gui.Selection.clearSelection()
        Gui.Selection.addSelection(o)


class CmdAddBearing(_Cmd):
    ICON, MENU = "BearingSupport", "Add bearing support"
    TIP = ("Bearing support on the first (or selected) rotor: squirrel-cage template, direct "
           "stiffness K = 1 MN/m until converted, no hub (connects to the casing at x or to ground). Add a strut "
           "frame to give it a hub.")

    def run(self):
        doc = _doc()
        rot = _sel_of("Rotor") or O.first_of(doc, "Rotor")
        if rot is None:
            raise ValueError("create a rotor first")
        x0, x1 = rotor_span(doc)
        n = len(O.rd_objects(doc, "BearingSupport"))
        x = x0 + (0.1, 0.9, 0.5)[min(n, 2)] * (x1 - x0)
        o = F.make_bearing_support(doc, rot, x, "B%d" % (n + 1), HubMass=0.0, K=1.0e6, C=500.0)
        doc.recompute()
        Gui.Selection.clearSelection()
        Gui.Selection.addSelection(o)


class CmdAddStrut(_Cmd):
    ICON, MENU = "StrutFrame", "Add strut frame"
    TIP = ("Strut frame under the selected bearing support (hub -> casing or ground); gives the support a hub "
           "mass of 1 kg if it has none. Direct stiffness 10 MN/m until converted.")

    def run(self):
        doc = _doc()
        bs = _sel_of("BearingSupport") or (O.rd_objects(doc, "BearingSupport") or [None])[-1]
        if bs is None:
            raise ValueError("select a bearing support first")
        if bs.HubMass <= 0:
            bs.HubMass = 1.0
        n = len(O.rd_objects(doc, "StrutFrame"))
        o = F.make_strut_frame(doc, bs, "S%d" % (n + 1), K=1.0e7, Kt=2.0e4)
        doc.recompute()
        Gui.Selection.clearSelection()
        Gui.Selection.addSelection(o)


class CmdAddMount(_Cmd):
    ICON, MENU = "MountLink", "Add mount link"
    TIP = "Spring-damper from the casing to ground at mid-span (direct stiffness)."

    def run(self):
        doc = _doc()
        cas = _sel_of("Casing") or O.first_of(doc, "Casing")
        if cas is None:
            raise ValueError("create a casing first")
        x0, x1 = rotor_span(doc)
        n = len(O.rd_objects(doc, "MountLink"))
        o = F.make_mount(doc, cas, 0.5 * (x0 + x1), "M%d" % (n + 1), K=5.0e6, C=100.0)
        doc.recompute()
        Gui.Selection.addSelection(o)


class CmdAddUnbalance(_Cmd):
    ICON, MENU = "Unbalance", "Add unbalance"
    TIP = "Unbalance on the rotor (10 g mm at mid-span; set X, U_gmm, Phase and Case in the property editor)."

    def run(self):
        doc = _doc()
        rot = _sel_of("Rotor") or O.first_of(doc, "Rotor")
        x0, x1 = rotor_span(doc)
        n = len(O.rd_objects(doc, "Unbalance"))
        o = F.make_unbalance(doc, rot, 0.5 * (x0 + x1), "U%d" % (n + 1), U_gmm=10.0)
        doc.recompute()
        Gui.Selection.addSelection(o)


class CmdAddSensor(_Cmd):
    ICON, MENU = "Sensor", "Add sensor"
    TIP = "Output point on the selected rotor, casing or bearing-support hub (displacement by default)."

    def run(self):
        doc = _doc()
        t = _sel_of(("Rotor", "Casing", "BearingSupport")) or O.first_of(doc, "Rotor")
        x0, x1 = rotor_span(doc)
        n = len(O.rd_objects(doc, "Sensor"))
        o = F.make_sensor(doc, t, 0.5 * (x0 + x1), "P%d" % (n + 1))
        doc.recompute()
        Gui.Selection.addSelection(o)


class CmdImportStep(_Cmd):
    ICON, MENU = "ImportStep", "Import support from STEP"
    TIP = ("Reads a STEP file (mm, rotor axis = global X) as a Part solid and creates a bearing support or strut "
           "frame of type 'User solid' for it (or gives it to the selected support); define the interfaces in the "
           "conversion panel.")
    NEEDS_DOC = False

    def run(self):
        doc = _doc()
        path, _ = QtWidgets.QFileDialog.getOpenFileName(Gui.getMainWindow(), "Support STEP file", "",
                                                        "STEP (*.step *.stp *.STEP *.STP)")
        if not path:
            return
        target = _sel_of(("BearingSupport", "StrutFrame"))
        if target is not None:
            import_support_step(doc, path, target=target)
            return
        kind, ok = QtWidgets.QInputDialog.getItem(Gui.getMainWindow(), "RotorDyn", "Use the solid as",
                                                  ["Bearing support (squirrel cage, housing)", "Strut frame"], 0,
                                                  False)
        if not ok:
            return
        import_support_step(doc, path, "Strut" if kind.startswith("Strut") else "Bearing")


def import_support_step(doc, path, kind="Bearing", target=None):
    """STEP file -> Part solid (document coordinates, mm) and a support of type 'User solid' for it: a new bearing
    support / strut frame, or the existing support `target` (a selected support takes the solid)."""
    from fc import stepio
    shape, rep = stepio.import_step(path)
    part = doc.addObject("Part::Feature", "SupportSolid")
    part.Label = os.path.splitext(os.path.basename(path))[0]
    part.Shape = shape
    bb = shape.BoundBox
    xc = 0.5 * (bb.XMin + bb.XMax)
    if target is not None:
        target.SupportType = "User solid"
        target.SolidSource = part
        o = target
    elif kind == "Strut":
        bs = (O.rd_objects(doc, "BearingSupport") or [None])[-1]
        o = F.make_strut_frame(doc, bs, "S%d" % (len(O.rd_objects(doc, "StrutFrame")) + 1),
                               SupportType="User solid", SolidSource=part)
        if bs is None:
            o.X = xc
    else:
        o = F.make_bearing_support(doc, O.first_of(doc, "Rotor"), xc,
                                   "B%d" % (len(O.rd_objects(doc, "BearingSupport")) + 1),
                                   SupportType="User solid", SolidSource=part, HubMass=0.0)
    try:
        part.ViewObject.Visibility = False
    except Exception:
        pass
    doc.recompute()
    if App.GuiUp:
        from . import panels
        panels.show(panels.ConvertPanel(o))
    return o, rep


# ============================================================================================ analysis
class CmdConvert(_Cmd):
    ICON, MENU = "Convert", "Convert to equivalent model"
    TIP = ("Equivalent stiffness of the selected bearing support / strut frame: template beam theory (instant) and "
           "FEM (gmsh + CalculiX, background process); comparison table; choice of the value used.")

    def run(self):
        o = _sel_of(("BearingSupport", "StrutFrame"))
        if o is None:
            sup = O.rd_objects(_doc(), ("BearingSupport", "StrutFrame"))
            if not sup:
                raise ValueError("add a bearing support or strut frame first")
            o = sup[0]
        from . import panels
        panels.show(panels.ConvertPanel(o))


class CmdBuild(_Cmd):
    ICON, MENU = "BuildModel", "Build analysis model"
    TIP = "Document -> lateral beam model; shows its nodes, disks and links in the 3-D view and saves its input deck."

    def run(self):
        from . import panels
        p = panels.show(panels.BuildPanel(_doc()))
        p.run()


class _CmdPanel(_Cmd):
    PANEL = ""

    def run(self):
        from . import panels
        panels.show(getattr(panels, self.PANEL)(_doc()))


class CmdCampbell(_CmdPanel):
    ICON, MENU, PANEL = "Campbell", "Critical speeds", "CampbellPanel"
    TIP = "Campbell diagram with the 1x line, forward crossings and critical speeds from the response peaks."


class CmdUnbalance(_CmdPanel):
    ICON, MENU, PANEL = "Unbalance_resp", "Unbalance response", "UnbalancePanel"
    TIP = "Steady unbalance response: bearing / frame / mount loads, sensor and disk responses over speed."


class CmdFRF(_CmdPanel):
    ICON, MENU, PANEL = "FRF", "Frequency response", "FrfPanel"
    TIP = "Frequency response to a unit force or moment at a station, rotor at a chosen speed."


class CmdModeShape(_CmdPanel):
    ICON, MENU, PANEL = "ModeShape", "Show mode shape", "ModeShapePanel"
    TIP = "Complex modes at a speed; animated deformed beam overlay coloured by amplitude."


class CmdExportModel(_Cmd):
    ICON, MENU = "Export", "Save input deck..."
    TIP = ("Input deck (.rdk) of the program rotordyn: the lateral model of the document with a whirl analysis and the "
           "unbalance response of every load case, for a run from the command line.")

    def run(self):
        from . import docmodel, panels
        panels.save_deck(Gui.getMainWindow(), *docmodel.build_model(_doc()))


class CmdNonlinear(_CmdPanel):
    ICON, MENU, PANEL = "NonlinearRunup", "Nonlinear run-up", "NonlinearPanel"
    TIP = ("Nonlinear time integration: run-up / run-down / constant speed with the nonlinear supports (pi-film SFD "
           "with bore contact, rub contact), gravity and unbalance; journal eccentricity and orbits, link forces, 1x "
           "tracking, run-up vs run-down. The result is stored in the document.")


class CmdClearOverlay(_Cmd):
    ICON, MENU = "ClearOverlay", "Clear overlays"

    def run(self):
        from . import overlay
        overlay.clear()


# ============================================================================================ drive train
def _sel_body():
    """selected ShaftBody / Rotor (and the selected x for a rotor: its mid-span)"""
    return _sel_of(("ShaftBody", "Rotor"))


def _next_label(doc, typ, prefix):
    return "%s%d" % (prefix, len(O.rd_objects(doc, typ)) + 1)


def _focus(doc, o):
    doc.recompute()
    Gui.Selection.clearSelection()
    Gui.Selection.addSelection(o)


class CmdAddShaft(_Cmd):
    ICON, MENU = "Shaft", "Add shaft body"
    TIP = ("Shaft or gear body of the drive train: rigid inertia on an axis along x, on a rigid bearing (hinge), an "
           "elastic bearing or at an imposed speed, with a torque and a load that grows with the speed.")
    NEEDS_DOC = False

    def run(self):
        doc = _doc()
        x0, x1 = rotor_span(doc) if O.rd_objects(doc, "Rotor") else (0.0, 0.0)
        n = len(O.rd_objects(doc, "ShaftBody"))
        o = F.make_shaft(doc, x1 + 100.0 * (n + 1) if O.rd_objects(doc, "Rotor") else 0.0, 0.0, 0.0,
                         _next_label(doc, "ShaftBody", "SHAFT"), Mass=1.0, Ip=1e-3, It=5e-4)
        _focus(doc, o)


class CmdAddGearPair(_Cmd):
    ICON, MENU = "GearPair", "Add gear pair"
    TIP = ("Gear mesh between two selected bodies (a station of a Rotor or a ShaftBody). With one selected body a new "
           "shaft body becomes gear 2 at the center distance; with none, two new shaft bodies.")
    NEEDS_DOC = False

    def run(self):
        doc = _doc()
        sel = [o for o in _sel_objects() if O.rd_type(o) in ("ShaftBody", "Rotor")]
        x1 = 0.0
        if sel and O.rd_type(sel[0]) == "Rotor":
            a, b = rotor_span(doc)
            x1 = 0.5 * (a + b)
        g1 = sel[0] if sel else F.make_shaft(doc, 0.0, 0.0, 0.0, _next_label(doc, "ShaftBody", "PINION"),
                                              Mass=1.0, Ip=2e-3, It=1e-3, InitialSpeed="value")
        g2 = sel[1] if len(sel) > 1 else F.make_shaft(doc, x1, 0.0, 0.0, _next_label(doc, "ShaftBody", "WHEEL"),
                                                       Mass=1.0, Ip=8e-3, It=4e-3)
        o = F.make_gear_pair(doc, g1, g2, _next_label(doc, "GearPair", "MESH"), X1=x1, X2=x1,
                             PlaceGear2=O.rd_type(g2) == "ShaftBody")
        doc.recompute()
        _focus(doc, o)


class CmdAddEngine(_Cmd):
    ICON, MENU = "Engine", "Add engine"
    TIP = ("Gas-turbine engine that drives the selected body: geared (rigid ratio) to a shaft body, or a spool of its "
           "own with a quill shaft to a station of a rotor. The engine file is that of a TPE331-class turboprop with "
           "inferred data (gaspath/data).")
    NEEDS_DOC = False

    def run(self):
        doc = _doc()
        t = _sel_body() or O.first_of(doc, "ShaftBody") or O.first_of(doc, "Rotor")
        if t is None:
            t = F.make_shaft(doc, 0.0, 0.0, 0.0, _next_label(doc, "ShaftBody", "SHAFT"), Mass=10.0, Ip=1.0, It=1.0,
                             InitialSpeed="value", InitialRpm=1591.0)
        kw = dict(SpoolMode="geared", Ratio=26.2287) if O.rd_type(t) == "ShaftBody" else \
            dict(SpoolMode="internal", Ratio=3.5, InitialSpoolRpm=0.0)
        if O.rd_type(t) == "Rotor":
            a, b = rotor_span(doc)
            kw.update(TargetX=b, DrawX=b, DrawZ=-250.0, DrawLength=300.0, DrawDiameter=140.0)
        else:
            kw.update(DrawX=float(t.X.Value) - 700.0)
        kw["Flight"] = O.first_of(doc, "FlightCondition")
        o = F.make_engine(doc, t, _next_label(doc, "Engine", "ENG"), **kw)
        _focus(doc, o)


class CmdAddPropeller(_Cmd):
    ICON, MENU = "Propeller", "Add propeller"
    TIP = ("Propeller with flexible blades, C81 tables and an inflow model on the selected shaft body (hub). The model "
           "file is that of an MQ-9A-class propeller with inferred data and public NACA tables.")
    NEEDS_DOC = False

    def run(self):
        doc = _doc()
        hub = _sel_of("ShaftBody") or O.first_of(doc, "ShaftBody")
        if hub is None:
            hub = F.make_shaft(doc, 0.0, 0.0, 0.0, "HUB", Mass=25.0, Ip=2.0, It=2.0, InitialSpeed="value",
                               InitialRpm=1591.0, DrawRadius=180.0, DrawLength=250.0)
        o = F.make_propeller(doc, hub, _next_label(doc, "Propeller", "PROP"),
                             Flight=O.first_of(doc, "FlightCondition"))
        _focus(doc, o)


class CmdAddGovernor(_Cmd):
    ICON, MENU = "Governor", "Add governor"
    TIP = ("Governor: PI(D) on the speed of the selected body with lag, limits, rate limit and anti-windup; output "
           "pitch (connected to a propeller on that hub) or fuel flow (connected to the engine).")
    NEEDS_DOC = False

    def run(self):
        doc = _doc()
        g = _sel_body() or O.first_of(doc, "ShaftBody")
        if g is None:
            raise ValueError("add a shaft body (or select a rotor) first")
        props = [p for p in O.rd_objects(doc, "Propeller") if p.Hub == g and p.Governor is None]
        out = "pitch" if props else "fuel"
        rpm = float(g.InitialRpm) if O.rd_type(g) == "ShaftBody" and float(g.InitialRpm) > 0 else 1000.0
        kw = dict(Output=out, ReferenceRpm=rpm)
        if out == "fuel":
            kw.update(Kp=1e-4, Ki=1e-3, Offset=0.03, LimitMode="absolute", LimitLow=0.0, LimitHigh=0.1,
                      LimitAt="command", InitialOutputMode="offset", AntiWindup=True)
        o = F.make_governor(doc, g, _next_label(doc, "Governor", "GOV"), **kw)
        for p in props[:1]:
            p.Governor, p.PitchMode = o, "governor"
            o.Offset = float(p.Pitch)
            o.InitialOutput = float(p.Pitch)
        if out == "fuel":
            for e in O.rd_objects(doc, "Engine"):
                if e.Governor is None:
                    e.Governor, e.FuelMode = o, "governor"
                    break
        _focus(doc, o)


class CmdAddFlight(_Cmd):
    ICON, MENU = "Flight", "Add flight condition"
    TIP = ("Altitude (ISA), flight speed (KEAS, true airspeed or Mach); linked to every engine and propeller without "
           "one.")
    NEEDS_DOC = False

    def run(self):
        doc = _doc()
        o = F.make_flight(doc, _next_label(doc, "FlightCondition", "FLIGHT"))
        for x in O.rd_objects(doc, ("Engine", "Propeller")):
            if x.Flight is None:
                x.Flight = o
        _focus(doc, o)


class CmdMultibody(_CmdPanel):
    ICON, MENU, PANEL = "Multibody", "Multibody analysis", "MultibodyPanel"
    TIP = ("Multibody analysis of the rotors, casings and the drive train (gears, engines, propellers, governors): "
           "modes over the speed beside those of the lateral model, and time runs (fuel cut, steps of the fuel flow "
           "or of the reference speed, run-up) from a trimmed state.")


class CmdSettings(_Cmd):
    ICON, MENU = "Settings", "Solver settings..."
    TIP = "Path of the program rotordyn, which runs every analysis of the workbench, and a test of it."
    NEEDS_DOC = False

    def run(self):
        from . import panels
        d = panels.SettingsDialog(Gui.getMainWindow())
        d.exec_() if hasattr(d, "exec_") else d.exec()


class _CmdExampleDT(_Cmd):
    NEEDS_DOC = False
    FN = ""

    def run(self):
        from . import example_drivetrain as EX
        getattr(EX, self.FN)(None)
        Gui.SendMsgToActiveView("ViewFit")
        Gui.activeDocument().activeView().viewIsometric()


class CmdExampleTurboprop(_CmdExampleDT):
    ICON, MENU, FN = "ExampleTurboprop", "Load example: turboprop (TPE331QP5 + MQ-9 propeller)", "build_turboprop"
    TIP = ("TPE331QP5 engine (inferred data) -> 26.2287 gearbox -> MQ-9A-class propeller v2 (public NACA tables) -> "
           "pitch governor; 25,000 ft, 160 KEAS.")


class _CmdExampleEngine(_Cmd):
    """Engine examples with a 3-D structural model (example_engines)."""
    NEEDS_DOC = False
    FN = ""

    def run(self):
        from . import example_engines as EX
        getattr(EX, self.FN)(None)
        Gui.SendMsgToActiveView("ViewFit")
        Gui.activeDocument().activeView().viewIsometric()


class CmdExampleP400(_CmdExampleEngine):
    ICON, MENU, FN = "Example", "Load example: P400-class micro turbojet (3-D structure)", "build_p400"
    TIP = ("JetCat P400-PRO-class stator-rotor model (INFERRED internals scaled from the P100RX cross-section): rotor "
           "on two bearings in a shaft tunnel, sheet casing, clamp-band mount, G2.5 unbalance (examples/p400).")


class CmdExampleP400Engine(_CmdExampleEngine):
    ICON, MENU = "ExampleF404Engine", "Load example: P400 + gas path on the flexible rotor"
    FN = "build_p400_engine"
    TIP = "The P400 structural model with the inferred P400 gas path at the turbine, for the multibody analysis."


class CmdExampleT700(_CmdExampleEngine):
    ICON, MENU, FN = "Example", "Load example: T700-class turboshaft (3-D structure)", "build_t700"
    TIP = ("T700-GE-700-class engine: GG and PT rotors on bearings No. 1-6 with four squeeze-film dampers, casing with "
           "static masses, six mount links (public data and assumptions, examples/t700).")


class CmdExampleT700Drivetrain(_CmdExampleEngine):
    ICON, MENU, FN = "ExampleF404Engine", "Load example: T700 gas path + dynamometer", "build_t700_drivetrain"
    TIP = ("Ballin T700 gas path (gas generator + free power turbine) driving a dynamometer through the PT shaft "
           "torsion, fuel governor on the dynamometer speed (examples/t700).")


COMMANDS = [("RD_NewRotor", CmdNewRotor), ("RD_NewCasing", CmdNewCasing), ("RD_AddDisk", CmdAddDisk),
            ("RD_AddBearing", CmdAddBearing), ("RD_AddStrut", CmdAddStrut), ("RD_AddMount", CmdAddMount),
            ("RD_AddUnbalance", CmdAddUnbalance), ("RD_AddSensor", CmdAddSensor),
            ("RD_ImportStep", CmdImportStep), ("RD_Convert", CmdConvert), ("RD_Build", CmdBuild),
            ("RD_Campbell", CmdCampbell), ("RD_Unbalance", CmdUnbalance), ("RD_FRF", CmdFRF),
            ("RD_ModeShape", CmdModeShape), ("RD_Nonlinear", CmdNonlinear), ("RD_ExportModel", CmdExportModel),
            ("RD_ClearOverlay", CmdClearOverlay),
            ("RD_AddShaft", CmdAddShaft), ("RD_AddGearPair", CmdAddGearPair), ("RD_AddEngine", CmdAddEngine),
            ("RD_AddPropeller", CmdAddPropeller), ("RD_AddGovernor", CmdAddGovernor), ("RD_AddFlight", CmdAddFlight),
            ("RD_Multibody", CmdMultibody), ("RD_Settings", CmdSettings),
            ("RD_ExampleTurboprop", CmdExampleTurboprop),
            ("RD_ExampleP400", CmdExampleP400), ("RD_ExampleP400Engine", CmdExampleP400Engine),
            ("RD_ExampleT700", CmdExampleT700), ("RD_ExampleT700Drivetrain", CmdExampleT700Drivetrain)]

DRIVETRAIN = ["RD_AddShaft", "RD_AddGearPair", "RD_AddEngine", "RD_AddPropeller", "RD_AddGovernor", "RD_AddFlight"]
TOOLBARS = [("RotorDyn geometry", ["RD_NewRotor", "RD_NewCasing", "RD_AddDisk"]),
            ("RotorDyn supports", ["RD_AddBearing", "RD_AddStrut", "RD_AddMount", "RD_ImportStep", "RD_Convert"]),
            ("RotorDyn loads", ["RD_AddUnbalance", "RD_AddSensor"]),
            ("RotorDyn drive train", DRIVETRAIN),
            ("RotorDyn analysis", ["RD_Build", "RD_Campbell", "RD_Unbalance", "RD_FRF", "RD_ModeShape",
                                   "RD_Nonlinear", "RD_Multibody", "RD_ClearOverlay"])]
# menu sections (InitGui): objects, supports / conversion, drive train, analyses and input deck, settings, examples
MENU_GROUPS = [["RD_NewRotor", "RD_NewCasing", "RD_AddDisk", "RD_AddBearing", "RD_AddStrut", "RD_AddMount",
                "RD_AddUnbalance", "RD_AddSensor"], ["RD_ImportStep", "RD_Convert"], DRIVETRAIN,
               ["RD_Build", "RD_Campbell", "RD_Unbalance", "RD_FRF", "RD_ModeShape", "RD_Nonlinear", "RD_Multibody",
                "RD_ExportModel", "RD_ClearOverlay"], ["RD_Settings"],
               ["RD_ExampleTurboprop", "RD_ExampleP400", "RD_ExampleP400Engine", "RD_ExampleT700",
                "RD_ExampleT700Drivetrain"]]

# Thermal bow after shutdown (rdgui/thermalgui.py): own toolbar and menu section, examples at the end of the examples.
from .thermalgui import THERMAL_COMMANDS, THERMAL_EXAMPLES, THERMAL_MENU, THERMAL_TOOLBAR  # noqa: E402

COMMANDS += THERMAL_COMMANDS
TOOLBARS.append(THERMAL_TOOLBAR)
MENU_GROUPS.insert(4, THERMAL_MENU)
MENU_GROUPS[-1] += THERMAL_EXAMPLES


def register():
    for name, cls in COMMANDS:
        Gui.addCommand(name, cls())
