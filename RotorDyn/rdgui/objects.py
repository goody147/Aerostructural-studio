# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""Document objects of the RotorDyn workbench (FeaturePython; stored in the .FCStd file).

Units: positions and lengths as FreeCAD lengths (mm in the property editor); stiffness, damping, masses and
inertias as plain floats in SI (N/m, N s/m, N m/rad, N m s/rad, kg, kg m^2); unbalance in g mm.

    RotorDynModel   group holding the RotorDyn objects; speed range and model notes
    Rotor           turning shaft from a revolved sketch (its outline) or any solid (cuts normal to the axis)
    Casing          part that does not turn, from the same sources
    Disk            explicit lumped mass / inertia on a rotor or casing at x
    BearingSupport  bearing + squirrel cage (+ SFD) between the rotor and its hub; the hub is a point mass
    StrutFrame      frame between a bearing support's hub and the casing (or ground)
    MountLink       casing to ground
    Unbalance       on a rotor at x (g mm, phase); unbalances with the same Case act together
    Sensor          output point on a rotor / casing at x or on a bearing-support hub (disp / vel / acc)

Every object builds its 3-D geometry in execute(): templates give Part solids, direct-stiffness items symbols.
"""
from __future__ import annotations

import json
import math

import FreeCAD as App
import Part

from . import symbols

MM = 1000.0

TYPES = ("RotorDynModel", "Rotor", "Casing", "Disk", "BearingSupport", "StrutFrame", "MountLink", "Unbalance",
         "Sensor",
         # drive train (classes in dtobjects.py)
         "ShaftBody", "GearPair", "Engine", "Propeller", "Governor", "FlightCondition")

STEEL = dict(name="steel", E=2.06e11, nu=0.30, rho=7850.0)
ALU = dict(name="aluminium", E=7.0e10, nu=0.33, rho=2700.0)

STIFFNESS_SOURCES = ["Direct", "Template analytic", "FEM"]


def rd_type(obj):
    p = getattr(obj, "Proxy", None)
    return getattr(p, "Type", None) if p is not None else None


def rd_objects(doc, typ=None):
    out = []
    for o in doc.Objects:
        t = rd_type(o)
        if t in TYPES and (typ is None or t == typ or (isinstance(typ, (list, tuple)) and t in typ)):
            out.append(o)
    return out


def length_mm(q):
    return float(q.Value) if hasattr(q, "Value") else float(q)


def x_m(obj, prop="X"):
    return length_mm(getattr(obj, prop)) / MM


class _Base:
    Type = ""
    PROPS = []          # (type, name, group, tooltip, default)
    DROPPED = ()        # properties of earlier versions without a use; hidden in their documents

    def __init__(self, obj):
        obj.Proxy = self
        self.setup(obj, init=True)

    def setup(self, obj, init=False):
        for typ, name, group, tip, default in self.PROPS:
            if name not in obj.PropertiesList:
                obj.addProperty(typ, name, group, tip)
                if typ == "App::PropertyEnumeration":
                    obj.__setattr__(name, list(default))
                    obj.__setattr__(name, default[0])
                elif default is not None:
                    try:
                        setattr(obj, name, default)
                    except Exception:
                        pass
        for name in self.DROPPED:
            if name in obj.PropertiesList:
                obj.setEditorMode(name, 2)
        if "RDType" not in obj.PropertiesList:
            obj.addProperty("App::PropertyString", "RDType", "Base", "RotorDyn object type")
            obj.RDType = self.Type
            obj.setEditorMode("RDType", 1)

    def onDocumentRestored(self, obj):
        obj.Proxy = self
        self.setup(obj)
        if App.GuiUp:                      # documents written headless have no view provider proxy yet
            try:
                vo = obj.ViewObject
                if vo is not None and getattr(vo, "Proxy", None) is None:
                    from . import viewproviders as VP
                    getattr(VP, "VPModel" if self.Type == "RotorDynModel" else "VP" + self.Type)(vo)
            except Exception:
                pass

    def dumps(self):
        return {"Type": self.Type}

    def loads(self, state):
        return None

    __getstate__ = dumps

    def __setstate__(self, state):
        return None

    def execute(self, obj):
        pass

    def onChanged(self, obj, prop):
        pass


def _mat_props(group, mat):
    return [("App::PropertyString", "MaterialName", group, "material name", mat["name"]),
            ("App::PropertyFloat", "YoungsModulus", group, "E [Pa]", mat["E"]),
            ("App::PropertyFloat", "PoissonRatio", group, "nu [-]", mat["nu"]),
            ("App::PropertyFloat", "Density", group, "rho [kg/m^3]", mat["rho"])]


# ============================================================================================ container
class RotorDynModel(_Base):
    Type = "RotorDynModel"
    PROPS = [("App::PropertyString", "ModelName", "Model", "name of the model", "rotordyn_model"),
             ("App::PropertyFloat", "RpmMax", "Model", "maximum speed of the reference rotor [rpm]", 10000.0),
             ("App::PropertyString", "Notes", "Model", "free text", ""),
             ("App::PropertyString", "BuiltDeck", "Results", "input deck of the last built model", ""),
             ("App::PropertyString", "BuildReport", "Results", "summary of the last build", ""),
             # analysis results stored in the document (JSON files embedded in the .FCStd)
             ("App::PropertyFileIncluded", "CampbellResult", "Results", "last Campbell / critical-speed result (JSON)",
              None),
             ("App::PropertyFileIncluded", "UnbalanceResult", "Results", "last unbalance-response result (JSON)", None),
             ("App::PropertyFileIncluded", "FrfResult", "Results", "last frequency-response result (JSON)", None),
             ("App::PropertyFileIncluded", "ModesResult", "Results", "last mode-shape result (JSON)", None),
             ("App::PropertyStringList", "ResultLog", "Results", "time, kind and summary of the stored results", []),
             # nonlinear run-up; result stored in the document
             ("App::PropertyFileIncluded", "NonlinearResult", "Results", "last nonlinear run-up result (JSON)", None),
             ("App::PropertyString", "NonlinearCase", "Nonlinear run-up", "settings of the last nonlinear run-up "
              "(JSON, written by the panel)", ""),
             # multibody analysis (modes over the speed, time runs)
             ("App::PropertyFileIncluded", "MultibodyResult", "Results", "last result of the multibody analysis (JSON)",
              None),
             ("App::PropertyString", "MultibodyCase", "Multibody analysis", "settings of the last multibody analysis "
              "(JSON, written by the panel)", "")]

    def setup(self, obj, init=False):
        super().setup(obj, init)
        for p in ("BuiltDeck", "BuildReport", "ResultLog"):
            obj.setEditorMode(p, 1)


# ============================================================================================ beams
class _BeamObject(_Base):
    ROLE = "rotor"

    @classmethod
    def beam_props(cls, speed_ratio, h_mm, lump, mat):
        return [("App::PropertyLink", "Source", "Geometry",
                 "revolved sketch / PartDesign body / any solid with the axis on global X", None),
                ("App::PropertyFloat", "SpeedRatio", "Model", "spin speed / reference speed (0 = stator)",
                 speed_ratio),
                ("App::PropertyLength", "ElementLength", "Model", "target beam element length", h_mm),
                ("App::PropertyLength", "TaperLength", "Model", "max length of a tapered piece", 5.0),
                ("App::PropertyFloat", "StiffnessAngle", "Model", "angle to the axis at which the load spreads from a "
                 "thin length into a thicker one [deg] (90: the full section is stiff at once)", 30.0),
                ("App::PropertyLength", "StiffnessMesh", "Model", "element size of a finite-element mesh of the solid "
                 "whose bending gives the stiffness in place of the angle (0: off; for thin webs and end walls)", 0.0),
                ("App::PropertyFloat", "ShearCoefficient", "Model", "Timoshenko shear coefficient kappa", 0.9),
                ("App::PropertyBool", "CowperShear", "Model", "use Cowper's hollow-circle kappa instead", False),
                ("App::PropertyEnumeration", "LumpMode", "Lumping",
                 "auto: short thick features become lumped disks", lump),
                ("App::PropertyFloat", "RadiusRatio", "Lumping", "feature: r_peak >= ratio x r_core", 1.5),
                ("App::PropertyFloat", "MaxAspect", "Lumping", "feature: length <= aspect x 2 r_peak", 0.5),
                ("App::PropertyStringList", "ManualFeatures", "Lumping",
                 "manual lumping: 'x0 x1 r_core [name]' in mm per line", []),
                ("App::PropertyStringList", "FeatureNames", "Lumping",
                 "names of the lumped features in axial order (default prefix + number)", []),
                ("App::PropertyString", "FeaturePrefix", "Lumping", "prefix of automatic feature names", "D"),
                ("App::PropertyStringList", "AutoFeatures", "Info", "lumped features of the last conversion", []),
                ("App::PropertyString", "Route", "Info", "sketch profile or solid sections", ""),
                ("App::PropertyInteger", "BeamSegments", "Info", "segments of the last conversion", 0),
                ("App::PropertyFloat", "BeamMass", "Info", "mass in the beam [kg]", 0.0),
                ("App::PropertyFloat", "LumpedMass", "Info", "mass in lumped features [kg]", 0.0),
                ("App::PropertyString", "ProfileJSON", "Info", "(x, r) profile [m] for drawing", ""),
                ("App::PropertyString", "ConversionNotes", "Info", "notes of the conversion", ""),
                # axial zones of another material (empty: one material)
                ("App::PropertyStringList", "MaterialZones", "Material",
                 "zones of another material: 'x0 x1 E nu rho [name]' per line (x in mm, E in Pa, rho in kg/m^3); "
                 "beam segments and lumped features whose centre lies in a zone take its E, nu and rho (a zone "
                 "with a reduced rho gives a section with stiffness but little mass)", [])] + \
            _mat_props("Material", mat)

    def setup(self, obj, init=False):
        old = not init and "StiffnessAngle" not in obj.PropertiesList
        super().setup(obj, init)
        if old:                 # a document written without this property has the full sections in its results
            obj.StiffnessAngle = 90.0
        for p in ("AutoFeatures", "Route", "BeamSegments", "BeamMass", "LumpedMass", "ProfileJSON",
                  "ConversionNotes"):
            obj.setEditorMode(p, 1)

    def execute(self, obj):
        """Convert the geometry (informative: the analysis model is built by docmodel with all stations)."""
        if obj.Source is None:
            return
        try:
            from . import docmodel
            profile, route, notes = docmodel.profile_of(obj)
            obj.ProfileJSON = docmodel.profile_json(profile)
            obj.Route = route
            info = docmodel.beam_info(obj, profile, route, notes)
            obj.AutoFeatures = info["features"]
            obj.BeamSegments = info["segments"]
            obj.BeamMass = info["mass_beam"]
            obj.LumpedMass = info["mass_lumped"]
            obj.ConversionNotes = "; ".join(info["notes"])
        except Exception as e:                          # the document stays usable
            obj.ConversionNotes = "conversion failed: %s" % e
            App.Console.PrintWarning("RotorDyn: %s: %s\n" % (obj.Label, e))


class Rotor(_BeamObject):
    Type = "Rotor"
    ROLE = "rotor"
    PROPS = _BeamObject.beam_props(1.0, 10.0, ["auto", "none", "manual"], STEEL)


class Casing(_BeamObject):
    Type = "Casing"
    ROLE = "casing"
    PROPS = _BeamObject.beam_props(0.0, 25.0, ["none", "auto", "manual"], ALU)


# ============================================================================================ helpers for drawing
def body_radius(body_obj, x_mm, which="outer", default=20.0):
    """Outer (or inner) radius [mm] of a Rotor / Casing object at x (from its stored profile or its shape)."""
    if body_obj is None:
        return default
    try:
        js = getattr(body_obj, "ProfileJSON", "")
        if js:
            from .outline import Outline
            r = Outline.from_dict(json.loads(js)).radii(x_mm / MM)[1 if which == "outer" else 0] * MM
            if r > 0:
                return r
        src = getattr(body_obj, "Source", None)
        if src is not None and hasattr(src, "Shape") and not src.Shape.isNull():
            from .fcsections import radii_at
            r = radii_at(src.Shape, x_mm)[1 if which == "outer" else 0]
            if r > 0:
                return r
    except Exception:
        pass
    return default


def body_span(body_obj):
    """Ends [mm] of a Rotor / Casing object on the axis (from its stored profile or its solid), or None."""
    if body_obj is None:
        return None
    if body_obj.ProfileJSON:
        from .outline import Outline
        a, b = Outline.from_dict(json.loads(body_obj.ProfileJSON)).x_range
        return MM * a, MM * b
    src = getattr(body_obj, "Source", None)
    if src is not None and hasattr(src, "Shape") and not src.Shape.isNull():
        bb = src.Shape.BoundBox
        return bb.XMin, bb.XMax
    return None


def largest_radius(body_obj, x0_mm, x1_mm):
    """Largest outer radius [mm] of a Rotor / Casing object on x0..x1 [mm], or None."""
    if body_obj is None or body_span(body_obj) is None:
        return None
    if body_obj.ProfileJSON:
        from .outline import Outline
        p = Outline.from_dict(json.loads(body_obj.ProfileJSON))
        a, b = x0_mm / MM + 1e-6, x1_mm / MM - 1e-6
        xs = [a + (b - a) * k / 100.0 for k in range(101)] + [e.p0[0] for e in p.edges if a < e.p0[0] < b]
        r = MM * max(p.radii(x)[1] for x in xs)
    else:                                   # faces that reach into the span
        r = max((max(abs(b.YMin), abs(b.YMax), abs(b.ZMin), abs(b.ZMax)) for b in
                 (f.BoundBox for f in body_obj.Source.Shape.Faces) if b.XMax > x0_mm and b.XMin < x1_mm), default=0.0)
    return r if r > 0 else None


def first_of(doc, typ):
    objs = rd_objects(doc, typ)
    return objs[0] if objs else None


def casing_at(doc, x_mm, preferred=None):
    """Casing object covering x (preferred one first)."""
    cands = ([preferred] if preferred is not None else []) + rd_objects(doc, "Casing")
    for c in cands:
        try:
            span = body_span(c)
        except Exception:
            continue
        if span is not None and span[0] - 1e-6 <= x_mm <= span[1] + 1e-6:
            return c
    return None


# ============================================================================================ point items
class Disk(_Base):
    Type = "Disk"
    PROPS = [("App::PropertyLink", "Body", "Location", "Rotor or Casing object", None),
             ("App::PropertyDistance", "X", "Location", "axial position", 0.0),
             ("App::PropertyFloat", "Mass", "Inertia", "m [kg]", 1.0),
             ("App::PropertyFloat", "It", "Inertia", "transverse inertia [kg m^2]", 0.0),
             ("App::PropertyFloat", "Ip", "Inertia", "polar inertia [kg m^2]", 0.0),
             ("App::PropertyLength", "DrawRadius", "Display", "radius of the drawn disk (0: from the inertia)", 0.0),
             ("App::PropertyLength", "DrawWidth", "Display", "width of the drawn disk", 6.0),
             # disk on a flexible attachment (0: rigidly on the beam node)
             ("App::PropertyFloat", "AttachK", "Attachment", "lateral stiffness of the disk attachment [N/m] (0: "
              "rigid; > 0: the disk is its own body, spinning with the beam, joined to the beam node by k, kt)", 0.0),
             ("App::PropertyFloat", "AttachKt", "Attachment", "tilt stiffness of the attachment [N m/rad]", 0.0),
             ("App::PropertyFloat", "AttachC", "Attachment", "lateral damping of the attachment [N s/m]", 0.0),
             ("App::PropertyFloat", "AttachCt", "Attachment", "tilt damping of the attachment [N m s/rad]", 0.0)]

    def execute(self, obj):
        x = length_mm(obj.X)
        r = length_mm(obj.DrawRadius)
        r_body = body_radius(obj.Body, x)
        if r <= 0:
            r = math.sqrt(2.0 * obj.Ip / obj.Mass) * MM if obj.Mass > 0 and obj.Ip > 0 else 1.5 * r_body
        r_in = r_body if rd_type(obj.Body) == "Rotor" else 0.0
        if rd_type(obj.Body) == "Casing":
            r_in = body_radius(obj.Body, x)
            r = max(r, r_in + 4.0)
        w = max(length_mm(obj.DrawWidth), 0.5)
        obj.Shape = symbols.disk_solid(x, r, w, min(r_in, 0.9 * r))


class Unbalance(_Base):
    Type = "Unbalance"
    PROPS = [("App::PropertyLink", "Body", "Location", "Rotor object", None),
             ("App::PropertyDistance", "X", "Location", "axial position", 0.0),
             ("App::PropertyFloat", "U_gmm", "Unbalance", "unbalance [g mm] (1 g mm = 1e-6 kg m)", 10.0),
             ("App::PropertyAngle", "Phase", "Unbalance", "angular position", 0.0),
             ("App::PropertyString", "Case", "Unbalance", "load case (unbalances of one case act together)", "")]

    def execute(self, obj):
        x = length_mm(obj.X)
        r = body_radius(obj.Body, x)
        obj.Shape = symbols.unbalance_mark(x, r, float(obj.Phase.Value if hasattr(obj.Phase, "Value") else obj.Phase))


class Sensor(_Base):
    Type = "Sensor"
    PROPS = [("App::PropertyLink", "Target", "Location", "Rotor, Casing or BearingSupport (its hub)", None),
             ("App::PropertyDistance", "X", "Location", "axial position (beam targets)", 0.0),
             ("App::PropertyEnumeration", "Quantity", "Output", "measured quantity", ["disp", "vel", "acc"]),
             ("App::PropertyAngle", "DrawAngle", "Display", "angular position of the drawn probe", 45.0)]

    def execute(self, obj):
        t = rd_type(obj.Target)
        if t == "BearingSupport":
            x = length_mm(obj.Target.X)
            r = hub_radius(obj.Target)
        else:
            x = length_mm(obj.X)
            r = body_radius(obj.Target, x)
        ang = float(obj.DrawAngle.Value if hasattr(obj.DrawAngle, "Value") else obj.DrawAngle)
        obj.Shape = symbols.sensor_probe(x, r, ang)


# ============================================================================================ supports
CAGE_PROPS = [  # property, template kwarg, default (cage of the rig study, mm), tooltip
    ("Cage_NRibs", "n_ribs", 12, "number of ribs"),
    ("Cage_RibWidth", "rib_b", 1.9, "tangential rib width [mm]"),
    ("Cage_RibThickness", "rib_h", 1.9, "radial rib thickness [mm]"),
    ("Cage_RibLength", "rib_L", 32.0, "free rib length [mm]"),
    ("Cage_PitchRadius", "r_rib", 24.5, "rib pitch radius [mm]"),
    ("Cage_RingInnerR", "ring_ri", 21.0, "bearing ring bore radius [mm]"),
    ("Cage_RingOuterR", "ring_ro", 28.0, "bearing ring outer radius [mm]"),
    ("Cage_RingWidth", "ring_w", 12.0, "bearing ring width [mm]"),
    ("Cage_FlangeInnerR", "flange_ri", 21.0, "flange inner radius [mm]"),
    ("Cage_FlangeOuterR", "flange_ro", 35.0, "flange outer radius [mm]"),
    ("Cage_FlangeWidth", "flange_w", 6.0, "flange width [mm]"),
]

STRUT_PROPS = [
    ("Strut_N", "n_struts", 6, "number of struts"),
    ("Strut_HubInnerR", "hub_ri", 40.0, "hub bore radius [mm]"),
    ("Strut_HubOuterR", "hub_ro", 59.0, "hub outer radius [mm]"),
    ("Strut_HubWidth", "hub_w", 20.0, "hub width [mm]"),
    ("Strut_RingInnerR", "ring_ri", 134.0, "outer ring inner radius [mm]"),
    ("Strut_RingOuterR", "ring_ro", 144.0, "outer ring outer radius [mm]"),
    ("Strut_RingWidth", "ring_w", 25.0, "outer ring width [mm]"),
    ("Strut_Width", "strut_w", 15.0, "strut axial width [mm]"),
    ("Strut_Thickness", "strut_t", 6.0, "strut tangential thickness [mm]"),
    ("Strut_NeckLength", "neck_L", 20.0, "gauge neck length [mm] (0: none)"),
    ("Strut_NeckWidth", "neck_w", 8.0, "neck axial width [mm]"),
    ("Strut_NeckThickness", "neck_t", 3.0, "neck tangential thickness [mm]"),
    ("Strut_CasingT", "casing_t", 0.0, "casing tube wall [mm] (0: rigid outer ring)"),
    ("Strut_CasingHalf", "casing_half", 0.0, "casing tube half length [mm] (0: rigid outer ring)"),
]


def _tmpl_props(table, group):
    out = []
    for name, _, default, tip in table:
        typ = "App::PropertyInteger" if isinstance(default, int) else "App::PropertyFloat"
        out.append((typ, name, group, tip, default))
    return out


def template_kwargs(obj, table):
    return {kw: getattr(obj, name) for name, kw, _, _ in table}


SELECTOR_MODES = ["Picked faces", "Cylinder", "Plane at x"]
LINK_MODES = ["4x4 at reference point", "centre of stiffness", "lateral at station"]
MASS_MODES = ["none", "lumped on hub", "condensed"]


def _selector_props(side, tip):
    g = "User solid"
    return [("App::PropertyEnumeration", side + "Selector", g, tip + " interface: picked faces or a geometric "
             "selector (global coordinates)", SELECTOR_MODES),
            ("App::PropertyLength", side + "Radius", g, tip + " cylinder radius", 21.0 if side == "Inner" else 35.0),
            ("App::PropertyDistance", side + "X0", g, tip + " cylinder: axial range start", 0.0),
            ("App::PropertyDistance", side + "X1", g, tip + " cylinder: axial range end", 12.0),
            ("App::PropertyDistance", side + "PlaneX", g, tip + " plane: x of the planar faces", 50.0)]


def _support_common(stype_list, mat):
    return [("App::PropertyDistance", "X", "Location", "axial position of the bearing / frame plane", 0.0),
            ("App::PropertyEnumeration", "SupportType", "Support", "how the support is defined", stype_list),
            ("App::PropertyEnumeration", "StiffnessSource", "Stiffness",
             "Direct: K, Kt below; Template analytic / FEM: the stored conversion result", STIFFNESS_SOURCES),
            ("App::PropertyFloat", "K", "Stiffness", "lateral stiffness [N/m] (Direct)", 1.0e6),
            ("App::PropertyFloat", "Kt", "Stiffness", "tilt stiffness [N m/rad] (Direct)", 0.0),
            ("App::PropertyFloat", "C", "Damping", "lateral damping [N s/m]", 0.0),
            ("App::PropertyFloat", "Ct", "Damping", "tilt damping [N m s/rad]", 0.0),
            ("App::PropertyEnumeration", "ConvertedCoupling", "Stiffness",
             "interface idealisation of the converted result", ["rigid", "distributing"]),
            ("App::PropertyBool", "UseConvertedTilt", "Stiffness", "take the tilt stiffness from the conversion too",
             False),
            ("App::PropertyLink", "SolidSource", "User solid", "Part object (user model or STEP import)", None),
            ("App::PropertyStringList", "InnerFaces", "User solid", "bearing-side interface faces (FaceN)", []),
            ("App::PropertyStringList", "OuterFaces", "User solid", "casing-side interface faces (FaceN), fixed", []),
            ("App::PropertyLength", "FemMeshSize", "FEM", "gmsh maximum element size", 3.0),
            ("App::PropertyLength", "FemRegionSize", "FEM", "element size in the refinement region (template)", 0.95),
            ("App::PropertyBool", "FemDistributing", "FEM", "also run the distributing (flexible-ring) coupling",
             False),
            ("App::PropertyBool", "Flip", "Display", "mirror the template about its reference plane", False),
            ("App::PropertyString", "AnalyticJSON", "Results", "template analytic result (rdstudio-support/1)", ""),
            ("App::PropertyString", "FemJSON", "Results", "FEM result (rdstudio-support/1)", ""),
            ("App::PropertyString", "ConversionSummary", "Results", "k / kt / mass of the conversions", ""),
            ("App::PropertyEnumeration", "ConvertedLinkModel", "Stiffness",
             "converted support in the analysis: coupled 4x4 at the reference point (exact for rigid seat and hub), "
             "diagonal k, kt at the centre of stiffness, or k, kt at the station (approximation)", LINK_MODES),
            ("App::PropertyEnumeration", "SupportMass", "Stiffness",
             "support mass in the analysis: none, all on the outer side (hub), or condensed (Guyan mass of the "
             "inner interface on the inner side, the rest on the outer side)", MASS_MODES),
            ("App::PropertyBool", "FemCondensedMass", "FEM", "compute the condensed (Guyan) mass in the FEM run", True),
            ("App::PropertyBool", "FemMeshStudy", "FEM", "run three meshes (refinement-region size h, h/r, h/r^2; "
             "h_max when there is no region) with a convergence table and a Richardson-type estimate", False),
            ("App::PropertyFloat", "FemStudyRatio", "FEM", "refinement ratio r of the mesh study", 1.4),
            ("App::PropertyString", "MeshStudyJSON", "Results", "last mesh-convergence study", "")] + \
        _selector_props("Inner", "bearing-side") + _selector_props("Outer", "casing-side") + [
            ("App::PropertyEnumeration", "RegionSelector", "User solid", "mesh refinement region", ["None", "Slab x"]),
            ("App::PropertyDistance", "RegionX0", "User solid", "refinement slab start", 12.0),
            ("App::PropertyDistance", "RegionX1", "User solid", "refinement slab end", 44.0)] + \
        _mat_props("Support material", mat)


class _Support(_Base):
    def setup(self, obj, init=False):
        super().setup(obj, init)
        for p in ("AnalyticJSON", "FemJSON", "ConversionSummary", "MeshStudyJSON"):
            obj.setEditorMode(p, 1)

    def material(self, obj):
        return dict(E=obj.YoungsModulus, nu=obj.PoissonRatio, rho=obj.Density)

    def converted(self, obj):
        """The stored conversion selected by StiffnessSource (dict) or None."""
        js = {"Template analytic": obj.AnalyticJSON, "FEM": obj.FemJSON}.get(obj.StiffnessSource, "")
        return json.loads(js) if js else None

    def stiffness(self, obj):
        """(k, kt, info): lateral and tilt coefficients of the link (2 x 2 blocks for a full matrix)."""
        kw, info = self.link_stiffness(obj)
        if "k4" in kw:
            K4 = kw["k4"]
            return [r[:2] for r in K4[:2]], [r[2:] for r in K4[2:]], info
        return kw["k"], kw["kt"], info

    def ref_offset_m(self, obj, d):
        """Axial distance [m] from the link station to the reference point of the stored result (0 for templates,
        which are placed with their reference point at X)."""
        if d.get("kind") in ("user_solid",) or str(d.get("source", "")).startswith("user solid"):
            return float(d["reference_point_m"][0]) - length_mm(obj.X) / MM
        return 0.0

    def link_stiffness(self, obj):
        """(Link keyword arguments for the stiffness, info): Direct -> k, kt; converted -> per ConvertedLinkModel
        the coupled 4x4 at the reference point, the diagonal at the centre of stiffness (as a 4x4 at the station)
        or the diagonal at the station."""
        if obj.StiffnessSource == "Direct":
            return dict(k=obj.K, kt=obj.Kt), dict(source="direct")
        d = self.converted(obj)
        if d is None:
            raise ValueError("%s: StiffnessSource is %r but no conversion is stored (run 'Convert to equivalent "
                             "model' first)" % (obj.Label, obj.StiffnessSource))
        from convert import support_format as sf
        from .convertjobs import preferred_key
        key = preferred_key(d, obj.ConvertedCoupling)
        le = d["link"][key]
        mode = getattr(obj, "ConvertedLinkModel", "lateral at station")
        flip = bool(getattr(obj, "Flip", False)) and d.get("kind") != "user_solid"
        kt_over = None if (obj.UseConvertedTilt or mode.startswith("4x4")) else obj.Kt
        kw = sf.link_arguments(d, key, mode, self.ref_offset_m(obj, d), flip, kt_over)
        return kw, dict(source=obj.StiffnessSource, coupling=key, link_model=mode, x_centre_m=le["x_centre_m"],
                        coupling_residual=le["coupling_residual"], offset_m=kw.get("offset", 0.0))

    def support_masses(self, obj):
        """split_masses of the stored result (None for Direct or SupportMass = none)."""
        mode = getattr(obj, "SupportMass", "none")
        if mode == "none" or obj.StiffnessSource == "Direct":
            return None
        d = self.converted(obj)
        if d is None:
            return None
        from convert import support_format as sf
        x_ref = float(d["reference_point_m"][0])
        xo = d.get("interfaces", {}).get("outer", {}).get("x_m")
        x_out = float(sum(xo) / len(xo)) if isinstance(xo, list) and xo else x_ref
        res = sf.split_masses(d, "lumped" if mode.startswith("lumped") else "condensed", x_ref, x_ref)
        if res is not None:
            res["x_outer_interface_m"] = x_out
        return res

    def selector(self, obj, side):
        """fem.select_faces selector of the Inner / Outer interface (global mm)."""
        mode = getattr(obj, side + "Selector", "Picked faces")
        if mode == "Cylinder":
            return {"cylinder": {"radius": length_mm(getattr(obj, side + "Radius")),
                                 "x_range": [length_mm(getattr(obj, side + "X0")),
                                             length_mm(getattr(obj, side + "X1"))]}}
        if mode == "Plane at x":
            return {"plane_x": {"x": length_mm(getattr(obj, side + "PlaneX"))}}
        return {"faces": list(getattr(obj, side + "Faces"))}

    def regions(self, obj):
        if getattr(obj, "RegionSelector", "None") == "Slab x":
            return [[{"slab_x": [length_mm(obj.RegionX0), length_mm(obj.RegionX1)]}, length_mm(obj.FemRegionSize)]]
        return []


class BearingSupport(_Support):
    Type = "BearingSupport"
    PROPS = [("App::PropertyLink", "Rotor", "Location", "Rotor object on this support", None)] + \
        _support_common(["Squirrel cage template", "Direct stiffness", "User solid"], STEEL) + \
        _tmpl_props(CAGE_PROPS, "Squirrel cage") + [
            ("App::PropertyString", "HubName", "Hub", "name of the hub point body (default H<n>)", ""),
            ("App::PropertyFloat", "HubMass", "Hub", "hub + outer race + cage end ring [kg] (0: no hub)", 1.0),
            ("App::PropertyFloat", "HubIt", "Hub", "hub transverse inertia [kg m^2]", 0.0),
            ("App::PropertyFloat", "HubIp", "Hub", "hub polar inertia [kg m^2]", 0.0),
            ("App::PropertyLength", "HubDrawRadius", "Display", "hub radius for drawing (0: auto)", 0.0),
            ("App::PropertyLink", "Stator", "Location", "Casing the support connects to when it has no hub "
             "(empty: casing at x, else ground)", None),
            ("App::PropertyBool", "SFD", "SFD", "squeeze-film damper in parallel with the cage", False),
            ("App::PropertyLength", "SFD_R", "SFD", "journal radius", 28.0),
            ("App::PropertyLength", "SFD_L", "SFD", "land length", 10.0),
            ("App::PropertyLength", "SFD_c", "SFD", "radial clearance", 0.15),
            ("App::PropertyFloat", "SFD_mu", "SFD", "oil viscosity [Pa s]", 0.01),
            ("App::PropertyFloat", "SFD_eps", "SFD", "orbit eccentricity ratio for the linear coefficients "
             "(0: pure damper)", 0.0),
            ("App::PropertyEnumeration", "SFD_Mode", "SFD", "how the SFD damping combines with C",
             ["add to C", "replace C"]),
            ("App::PropertyString", "SFD_Coefficients", "SFD", "pi-film coefficients (read only)", ""),
            ("App::PropertyBool", "SFD_Nonlinear", "SFD", "nonlinear run-up: nonlinear pi-film SFD with bore "
             "contact instead of the linear coefficients", False),
            ("App::PropertyFloat", "SFD_ContactK", "SFD", "nonlinear SFD: bore contact stiffness [N/m]", 1.0e7),
            ("App::PropertyFloat", "SFD_ContactDamping", "SFD", "nonlinear SFD: Hunt-Crossley damping factor of "
             "the bore contact [s/m] (contact force k a (1 + factor da/dt))", 25.0),
            ("App::PropertyFloat", "SFD_EpsCap", "SFD", "nonlinear SFD: eccentricity ratio at which the film is "
             "limited smoothly (short-bearing theory is not valid closer to the wall)", 0.98),
            ("App::PropertyLength", "SFD_BoreOffsetY", "SFD", "nonlinear SFD: bore centre offset along y relative "
             "to the hub", 0.0),
            ("App::PropertyLength", "SFD_BoreOffsetZ", "SFD", "nonlinear SFD: bore centre offset along z relative "
             "to the hub (negative = lowered)", 0.0),
            ("App::PropertyBool", "Rub", "Rub contact", "nonlinear run-up: radial contact between rotor and hub "
             "(or casing) beyond a clearance, in parallel with the linear support (ignored when SFD_Nonlinear "
             "is on: the SFD law has its own bore contact)", False),
            ("App::PropertyLength", "Rub_c", "Rub contact", "radial clearance", 0.2),
            ("App::PropertyFloat", "Rub_K", "Rub contact", "contact stiffness [N/m]", 1.0e7),
            ("App::PropertyFloat", "Rub_Damping", "Rub contact", "Hunt-Crossley damping factor [s/m]", 0.0),
            ("App::PropertyFloat", "Rub_Friction", "Rub contact", "Coulomb friction coefficient (0: none)", 0.0),
            ("App::PropertyLength", "Rub_SurfaceR", "Rub contact", "radius of the rubbing surface on the rotor "
             "(friction only; 0: rotor radius at x)", 0.0),
            # speed-dependent bearing coefficients
            ("App::PropertyBool", "UseCoefTable", "Bearing table", "use the speed table below for the lateral "
             "coefficients (replaces K / C or the lateral block of the converted stiffness)", False),
            ("App::PropertyStringList", "CoefTable", "Bearing table",
             "one line per speed: 'rpm k c' (isotropic) or 'rpm kyy kzz kyz kzy cyy czz cyz czy' [N/m, N s/m]", [])]

    def setup(self, obj, init=False):
        super().setup(obj, init)
        obj.setEditorMode("SFD_Coefficients", 1)

    def execute(self, obj):
        x = length_mm(obj.X)
        r_rot = body_radius(obj.Rotor, x)
        if obj.SFD:
            from . import sfd
            c0 = sfd.cco_coefficients(obj.SFD_mu, length_mm(obj.SFD_R) / MM, length_mm(obj.SFD_L) / MM,
                                      length_mm(obj.SFD_c) / MM, obj.SFD_eps, 0.0)[1]
            k1 = sfd.cco_coefficients(obj.SFD_mu, length_mm(obj.SFD_R) / MM, length_mm(obj.SFD_L) / MM,
                                      length_mm(obj.SFD_c) / MM, obj.SFD_eps, 1000.0 * math.pi / 30.0)[0]
            txt = "C = %.4g N s/m, K = %.4g N/m per 1000 rpm (pi film, CCO, eps %.2f)" % (c0, k1, obj.SFD_eps)
            if obj.SFD_Coefficients != txt:
                obj.SFD_Coefficients = txt
        shape = None
        try:
            if obj.SupportType == "Squirrel cage template":
                from convert import templates
                t = templates.squirrel_cage(mat=self.material(obj), **template_kwargs(obj, CAGE_PROPS))
                shape = symbols.placed(t["shape"], t["ref_mm"][0], x, obj.Flip)
            elif obj.SupportType == "User solid" and obj.SolidSource is not None:
                shape = symbols.baked(obj.SolidSource.Shape)
        except Exception as e:
            App.Console.PrintWarning("RotorDyn: %s geometry: %s\n" % (obj.Label, e))
        if shape is None:
            r_hub = hub_radius(obj)
            shape = symbols.radial_springs(x, 1.15 * r_rot, max(r_hub, 1.5 * r_rot), 4, 45.0)
        obj.Shape = shape


def hub_radius(bs):
    r = length_mm(bs.HubDrawRadius)
    if r > 0:
        return r
    if bs.SupportType == "Squirrel cage template":
        return bs.Cage_FlangeOuterR
    return 2.0 * body_radius(bs.Rotor, length_mm(bs.X))


class StrutFrame(_Support):
    Type = "StrutFrame"
    PROPS = [("App::PropertyLink", "Support", "Location", "BearingSupport whose hub is held by the frame", None)] + \
        _support_common(["Direct stiffness", "Strut frame template", "User solid"], ALU) + \
        _tmpl_props(STRUT_PROPS, "Strut frame") + [
            ("App::PropertyEnumeration", "DampingMode", "Damping", "C directly or from a loss factor at a frequency",
             ["Direct C", "Loss factor"]),
            ("App::PropertyFloat", "LossFactor", "Damping", "eta: C = eta K / (2 pi f_ref)", 0.02),
            ("App::PropertyFloat", "RefFrequency", "Damping", "f_ref [Hz]", 150.0),
            ("App::PropertyLink", "Stator", "Location", "Casing (empty: casing at x, else ground)", None),
            ("App::PropertyBool", "ToGround", "Location", "connect to ground instead of the casing", False)]

    def frame_x(self, obj):
        return length_mm(obj.Support.X) if obj.Support is not None else length_mm(obj.X)

    def execute(self, obj):
        x = self.frame_x(obj)
        if obj.Support is not None and abs(length_mm(obj.X) - x) > 1e-9:
            obj.X = x
        shape = None
        try:
            if obj.SupportType == "Strut frame template":
                from convert import templates
                t = templates.strut_frame(mat=self.material(obj), **template_kwargs(obj, STRUT_PROPS))
                shape = symbols.placed(t["shape"], t["ref_mm"][0], x, obj.Flip)
            elif obj.SupportType == "User solid" and obj.SolidSource is not None:
                shape = symbols.baked(obj.SolidSource.Shape)
        except Exception as e:
            App.Console.PrintWarning("RotorDyn: %s geometry: %s\n" % (obj.Label, e))
        if shape is None:
            r0 = hub_radius(obj.Support) if obj.Support is not None else 40.0
            cas = None if obj.ToGround else (obj.Stator or casing_at(obj.Document, x))
            r1 = body_radius(cas, x, "inner", default=3.0 * r0) if cas is not None else 3.0 * r0
            shape = symbols.radial_springs(x, r0, max(r1, 1.2 * r0), max(3, min(int(obj.Strut_N), 12)), 90.0)
        obj.Shape = shape


class MountLink(_Base):
    Type = "MountLink"
    PROPS = [("App::PropertyLink", "Casing", "Location", "Casing object (empty: first casing)", None),
             ("App::PropertyDistance", "X", "Location", "axial position", 0.0),
             ("App::PropertyFloat", "K", "Stiffness", "lateral stiffness [N/m]", 1.0e6),
             ("App::PropertyFloat", "C", "Damping", "lateral damping [N s/m]", 0.0),
             ("App::PropertyFloat", "Kt", "Stiffness", "tilt stiffness [N m/rad]", 0.0),
             ("App::PropertyFloat", "Ct", "Damping", "tilt damping [N m s/rad]", 0.0),
             # direction-dependent mounts (single links), drawing direction
             ("App::PropertyFloat", "Kz", "Stiffness", "vertical (z) stiffness [N/m]; negative: equal to K "
              "(isotropic). K is then the lateral (y) stiffness: a vertical link has K = 0, Kz > 0", -1.0),
             ("App::PropertyFloat", "Cz", "Damping", "vertical (z) damping [N s/m]; negative: equal to C", -1.0),
             ("App::PropertyAngle", "DrawAngle", "Display", "direction of the drawn link about x, from +y towards "
              "+z (-90: down)", -90.0)]

    def execute(self, obj):
        x = length_mm(obj.X)
        cas = obj.Casing or first_of(obj.Document, "Casing")
        r = body_radius(cas, x, default=50.0)
        ang = math.radians(float(obj.DrawAngle.Value if hasattr(obj.DrawAngle, "Value") else obj.DrawAngle))
        obj.Shape = symbols.ground_spring(x, r, down=App.Vector(0.0, math.cos(ang), math.sin(ang)))

    def lateral(self, obj):
        """(k, c) of the link: scalars when isotropic, [y, z] pairs otherwise."""
        kz = float(getattr(obj, "Kz", -1.0))
        cz = float(getattr(obj, "Cz", -1.0))
        k = float(obj.K) if kz < 0 else [float(obj.K), kz]
        c = float(obj.C) if cz < 0 else [float(obj.C), cz]
        return k, c
