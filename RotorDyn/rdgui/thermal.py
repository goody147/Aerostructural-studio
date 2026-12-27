# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""Thermal-bow objects of the RotorDyn workbench (FreeCAD App only, runs headless).

    ThermalFilm     film region on a rotor span: rotor in still air, sealed annulus inside a casing, open gas path
                    (draft); flow form of the annulus 'Both' (default), 'Cellular', 'Stagnant cap'; deposit o1;
                    uneven outer loss of a casing in still air
    ThermalCavity   internal cavity of the rotor (drum bore) that exchanges radiation with itself
    ThermalBow      the study: shutdown temperature table, ambient temperature, clearance table, thermal material
                    classes, core radii, settings and the stored result (JSON embedded in the .FCStd)

The objects are separate from the rotordynamic model: a document without them is not changed in any way (no
property is added to existing objects), and the lateral model built from a document does not depend on them.

    model, rep = docmodel.build_model(doc)
    case = case_from_doc(doc, rep)          thermal case (thermalcase, schema 'rdstudio-thermal/1')
    res = thermalcase.thermal_job(model, case)       the study by the program rotordyn
    store_result(doc, bow, res)             the result stored in the document
    apply_case(doc, case)                   thermal objects from a case (examples)
"""
from __future__ import annotations

import json
import os
import time

import FreeCAD as App
import Part

from . import objects as O
from . import thermalcase as TC
from .results import embed

MM = 1000.0
TH_TYPES = ("ThermalFilm", "ThermalCavity", "ThermalBow")
SITUATIONS = ["Sealed annulus", "Open gas path", "Still air"]
SIT_KEY = {"Sealed annulus": "sealed_annulus", "Open gas path": "open_gas_path", "Still air": "still_air"}
FLOW_FORMS = ["Both", "Cellular", "Stagnant cap"]
FORM_KEY = {"Both": "both", "Cellular": "cellular", "Stagnant cap": "stagnant_cap"}


def th_objects(doc, typ=None):
    out = []
    for o in doc.Objects:
        t = O.rd_type(o)
        if t in TH_TYPES and (typ is None or t == typ):
            out.append(o)
    return out


def first_of(doc, typ):
    objs = th_objects(doc, typ)
    return objs[0] if objs else None


class _ThBase(O._Base):
    """As objects._Base; the view providers are those of thermalgui."""

    def onDocumentRestored(self, obj):
        obj.Proxy = self
        self.setup(obj)
        if App.GuiUp:
            try:
                vo = obj.ViewObject
                if vo is not None and getattr(vo, "Proxy", None) is None:
                    from . import thermalgui as TG
                    getattr(TG, "VP" + self.Type)(vo)
            except Exception:
                pass


def _rotor_radius_mm(rotor, x0, x1):
    """Largest outer radius [mm] of the rotor on x0..x1 [mm] (None when unknown)."""
    return O.largest_radius(rotor, x0, x1)


class ThermalFilm(_ThBase):
    Type = "ThermalFilm"
    PROPS = [
        ("App::PropertyLink", "Rotor", "Region", "rotor the region belongs to", None),
        ("App::PropertyLength", "X0", "Region", "start of the span on the rotor axis", 0.0),
        ("App::PropertyLength", "X1", "Region", "end of the span on the rotor axis", 100.0),
        ("App::PropertyEnumeration", "Situation", "Region",
         "Sealed annulus: rotor inside a closed casing. Open gas path: annulus with an axial draft (large "
         "uncertainty). Still air: rotor without a casing.", SITUATIONS),
        ("App::PropertyLength", "RotorDiameter", "Region",
         "rotor diameter of the film correlation (0: largest outer diameter of the span)", 0.0),
        ("App::PropertyLength", "CasingDiameter", "Region", "inner diameter of the casing", 0.0),
        ("App::PropertyEnumeration", "FlowForm", "Annulus",
         "distribution in the top sector of the annulus: cells (h1/h0 -0.20, confirmed by the 3-D flow solution) or "
         "the stagnant-cap distribution (-0.60), an upper estimate that covers the measured excess of the one "
         "sealed rig test. 'Both' runs both and gives the range.", FLOW_FORMS),
        ("App::PropertyFloat", "H1H0", "Annulus",
         "first harmonic of the film coefficient h1/h0 (0: recommended value and range for the situation)", 0.0),
        ("App::PropertyFloat", "DepositO1", "Annulus",
         "deposit of the convective heat on the casing, first harmonic o1 (1.0; range 0.85 to 1.05 for a narrow "
         "gap, to 1.3 at Do/Di 2.6)", 1.0),
        ("App::PropertyFloat", "ConvectionScale", "Annulus", "scale of the mean convection (range 0.75 to 1.30)", 1.0),
        ("App::PropertyFloat", "RotorEmissivity", "Radiation", "emissivity of the rotor surface (0: material class)", 0.0),
        ("App::PropertyFloat", "CasingEmissivity", "Radiation", "emissivity of the casing inner surface", 0.8),
        ("App::PropertyLength", "CasingWall", "Casing", "wall thickness of the casing", 3.0),
        ("App::PropertyFloat", "CasingConductivity", "Casing", "k of the casing wall [W/m K]", 15.0),
        ("App::PropertyFloat", "CasingRhoC", "Casing", "rho c of the casing wall [J/m^3 K]", 4.0e6),
        ("App::PropertyFloat", "CasingCapacityFactor", "Casing",
         "heat capacity of the casing / that of the plain wall (flanges, vanes, attached masses)", 1.0),
        ("App::PropertyBool", "UseCasingTemperature", "Casing",
         "true: CasingTemperature is the casing temperature at shutdown; false: CasingRatio", False),
        ("App::PropertyFloat", "CasingTemperature", "Casing", "casing temperature at shutdown [deg C]", 20.0),
        ("App::PropertyFloat", "CasingRatio", "Casing",
         "casing excess temperature / rotor excess temperature at shutdown (range +- 0.2)", 0.8),
        ("App::PropertyFloat", "AmbientH", "Casing", "loss coefficient of the casing to the surroundings [W/m^2 K]", 10.0),
        ("App::PropertyBool", "CasingStillAir", "Casing",
         "the casing stands in still air: its loss is uneven around the circumference (ExtH1H0)", True),
        ("App::PropertyFloat", "ExtH1H0", "Casing",
         "first harmonic of the outer loss of a casing in still air (-0.37; range -0.30 to -0.40)", -0.37),
        ("App::PropertyFloat", "EndFaceEmissivity", "End faces",
         "sealed annulus: emissivity of the end faces that close it; 0 = no end faces (radiation only to the "
         "casing). Acrylic or painted plates about 0.9, bare metal 0.1 to 0.3", 0.0),
        ("App::PropertyFloat", "EndFaceU", "End faces",
         "loss coefficient of the end faces to the surroundings [W/m^2 K]", 5.0),
        ("App::PropertyLength", "EndFaceSpacing", "End faces",
         "distance between the two end faces (0: the length of this region)", 0.0),
        ("App::PropertyFloat", "DraftShare", "Open gas path",
         "share of the convective exchange that goes to ambient air drawn through the annulus (0.93: one open end)", 0.93),
        ("App::PropertyFloat", "DraftGain", "Open gas path",
         "coefficient of the draft-fed sector / sealed coefficient (1.5; range 1 to 2)", 1.5),
        ("App::PropertyStringList", "Ranges", "Uncertainty",
         "ranges in place of the recommended ones, one per line: input low high (inputs: h1h0 o1 ext_h1h0 eps "
         "conv_scale h_amb casing_ratio draft draft_gain)", []),
    ]

    def execute(self, obj):
        x0, x1 = O.length_mm(obj.X0), O.length_mm(obj.X1)
        if x1 <= x0:
            x1 = x0 + 1.0
        rr = _rotor_radius_mm(obj.Rotor, x0, x1) or 10.0
        if obj.Situation == "Still air" or O.length_mm(obj.CasingDiameter) <= 0.0:
            ri, t = 1.6 * rr, max(0.02 * rr, 0.1)             # marker of the region only
        else:
            ri, t = 0.5 * O.length_mm(obj.CasingDiameter), max(O.length_mm(obj.CasingWall), 0.05)
        ax = App.Vector(1, 0, 0)
        outer = Part.makeCylinder(ri + t, x1 - x0, App.Vector(x0, 0, 0), ax)
        inner = Part.makeCylinder(ri, x1 - x0, App.Vector(x0, 0, 0), ax)
        obj.Shape = outer.cut(inner)

    def onChanged(self, obj, prop):
        pass


class ThermalCavity(_ThBase):
    Type = "ThermalCavity"
    PROPS = [
        ("App::PropertyLink", "Rotor", "Cavity", "rotor the cavity belongs to", None),
        ("App::PropertyLength", "X0", "Cavity", "start of the cavity on the rotor axis", 0.0),
        ("App::PropertyLength", "X1", "Cavity", "end of the cavity on the rotor axis", 100.0),
        ("App::PropertyFloat", "Emissivity", "Cavity", "emissivity of the bore surface (range +- 0.15)", 0.5),
    ]


class ThermalBow(_ThBase):
    Type = "ThermalBow"
    PROPS = [
        ("App::PropertyLink", "Rotor", "Thermal bow", "rotor of the study", None),
        ("App::PropertyStringList", "Temperatures", "Shutdown state",
         "metal temperature of the rotor at shutdown, one station per line: x [mm]  T [deg C] (linear between "
         "stations, constant outside)", []),
        ("App::PropertyFloat", "Ambient", "Shutdown state", "ambient temperature [deg C]", 20.0),
        ("App::PropertyStringList", "Clearances", "Clearances",
         "radial clearances, one per line: x [mm]  clearance [mm]  name", []),
        ("App::PropertyStringList", "Materials", "Materials",
         "thermal material of a structural material, one per line: name class [k=.. rho=.. cp=.. alpha=.. E=.. "
         "eps=..]; classes steel, in718, ti64, aluminium. Materials not listed take the class found from their "
         "name, E and density.", []),
        ("App::PropertyStringList", "CoreRadius", "Materials",
         "disk-like blocks whose rim does not bend the shaft, one per line: x0 [mm]  x1 [mm]  core radius [mm] "
         "(empty: the disks found in the profile of the rotor)", []),
        ("App::PropertyString", "SettingsJSON", "Thermal bow", "settings of the last run (JSON)", ""),
        ("App::PropertyFileIncluded", "Result", "Results", "last thermal-bow result (JSON)", None),
        ("App::PropertyString", "ResultSummary", "Results", "summary of the stored result", ""),
    ]


# ============================================================================================ creation
def _vp(obj):
    if App.GuiUp and obj.ViewObject is not None:
        from . import thermalgui as TG
        getattr(TG, "VP" + obj.Proxy.Type)(obj.ViewObject)


def _add(doc, cls, label, part=False):
    from . import factory as F
    obj = doc.addObject("Part::FeaturePython" if part else "App::FeaturePython", cls.Type)
    cls(obj)
    obj.Label = label or cls.Type
    _vp(obj)
    F.container(doc).addObject(obj)
    return obj


def _set(o, kw):
    for k, v in kw.items():
        setattr(o, k, v)


def make_film(doc, rotor=None, x0_mm=0.0, x1_mm=100.0, label="Film", **kw):
    o = _add(doc, ThermalFilm, label, part=True)
    o.Rotor = rotor or O.first_of(doc, "Rotor")
    o.X0, o.X1 = x0_mm, x1_mm
    _set(o, kw)
    return o


def make_cavity(doc, rotor=None, x0_mm=0.0, x1_mm=100.0, label="Cavity", **kw):
    o = _add(doc, ThermalCavity, label)
    o.Rotor = rotor or O.first_of(doc, "Rotor")
    o.X0, o.X1 = x0_mm, x1_mm
    _set(o, kw)
    return o


def make_bow(doc, rotor=None, label="ThermalBow", **kw):
    o = _add(doc, ThermalBow, label)
    o.Rotor = rotor or O.first_of(doc, "Rotor")
    _set(o, kw)
    return o


def rotor_span_mm(rotor):
    """Ends of the rotor [mm]."""
    return O.body_span(rotor) or (0.0, 100.0)


# ============================================================================================ tables
def parse_rows(lines, ncol, what, names=False):
    """Numbers of the lines of a table property ('#' starts a comment); the last column may be a name."""
    out = []
    for ln in lines:
        ln = ln.split("#")[0].replace(",", " ").strip()
        if not ln:
            continue
        p = ln.split()
        if len(p) < ncol:
            raise ValueError("%s: %d numbers per line expected in %r" % (what, ncol, ln))
        try:
            row = [float(v) for v in p[:ncol]]
        except ValueError:
            raise ValueError("%s: not a number in %r" % (what, ln))
        if names:
            row.append(" ".join(p[ncol:]) or "clearance %d" % (len(out) + 1))
        out.append(row)
    return out


def parse_ranges(lines, label=""):
    """{input: [low, high]} of the lines `input low high`."""
    out = {}
    for ln in lines:
        p = ln.split("#")[0].replace(",", " ").split()
        if not p:
            continue
        try:
            out[p[0]] = [float(p[1]), float(p[2])]
        except (IndexError, ValueError):
            raise ValueError("ranges of the film region %s: `input low high` expected in %r" % (label, ln))
    return out


def parse_materials(lines):
    out = {}
    for ln in lines:
        ln = ln.split("#")[0].strip()
        if not ln:
            continue
        p = ln.split()
        d = {}
        for tok in p[1:]:
            if "=" in tok:
                k, v = tok.split("=", 1)
                if k not in ("k", "rho", "cp", "alpha", "E", "eps"):
                    raise ValueError("thermal materials: unknown property %r in %r" % (k, ln))
                d[k] = float(v)
            else:
                d["class"] = tok
        out[p[0]] = d["class"] if list(d) == ["class"] else d
    return out


def body_name(rep, rotor):
    """Name of the shaft of the model built from a Rotor object (rep: report of docmodel.build_model)."""
    for name, b in rep["beams"].items():
        if b["object"] == rotor.Name:
            return name
    raise ValueError("rotor %s is not part of the built model" % rotor.Label)


def case_from_doc(doc, rep, bow=None, settings=None):
    """Thermal case of the document for the ThermalBow object ``bow`` (default: the first one); rep: report of
    docmodel.build_model."""
    bow = bow or first_of(doc, "ThermalBow")
    if bow is None:
        raise ValueError("the document has no ThermalBow object (RotorDyn > Thermal bow > Add thermal-bow study)")
    rotor = bow.Rotor or O.first_of(doc, "Rotor")
    if rotor is None:
        raise ValueError("the thermal-bow study has no rotor")
    case = TC.default_case(body_name(rep, rotor))
    for f in th_objects(doc, "ThermalFilm"):
        if (f.Rotor or rotor) != rotor:
            continue
        sit = SIT_KEY[f.Situation]
        r = TC.default_region(
            sit, name=f.Label, x0=O.length_mm(f.X0) / MM, x1=O.length_mm(f.X1) / MM,
            rotor_d=(O.length_mm(f.RotorDiameter) / MM) or None,
            casing_d=(O.length_mm(f.CasingDiameter) / MM) or None, flow_form=FORM_KEY[f.FlowForm],
            h1h0=(float(f.H1H0) or None), o1=float(f.DepositO1), conv_scale=float(f.ConvectionScale),
            eps_rotor=(float(f.RotorEmissivity) or None), eps_casing=float(f.CasingEmissivity),
            casing_wall=O.length_mm(f.CasingWall) / MM, casing_k=float(f.CasingConductivity),
            casing_rho_c=float(f.CasingRhoC), casing_capacity_factor=float(f.CasingCapacityFactor),
            T_casing=(float(f.CasingTemperature) if f.UseCasingTemperature else None),
            casing_ratio=float(f.CasingRatio), h_amb=float(f.AmbientH), casing_still_air=bool(f.CasingStillAir),
            ext_h1h0=float(f.ExtH1H0), draft=(float(f.DraftShare) if sit == "open_gas_path" else 0.0),
            draft_gain=float(f.DraftGain), bands=parse_ranges(f.Ranges, f.Label),
            end_faces=(dict(eps=float(f.EndFaceEmissivity), U=float(getattr(f, "EndFaceU", 5.0)),
                            length=(O.length_mm(f.EndFaceSpacing) / MM) or None)
                       if float(getattr(f, "EndFaceEmissivity", 0.0)) > 0.0 else None))
        case["regions"].append(r)
    case["regions"].sort(key=lambda r: r["x0"])
    for c in th_objects(doc, "ThermalCavity"):
        if (c.Rotor or rotor) != rotor:
            continue
        case["cavities"].append(TC.default_cavity(name=c.Label, x0=O.length_mm(c.X0) / MM,
                                                  x1=O.length_mm(c.X1) / MM, eps=float(c.Emissivity)))
    tab = parse_rows(bow.Temperatures, 2, "shutdown temperatures")
    case["state"] = dict(table=[[x / MM, T] for x, T in tab], T_amb=float(bow.Ambient))
    case["clearances"] = [[x / MM, c / MM, n] for x, c, n in parse_rows(bow.Clearances, 2, "clearances", names=True)]
    case["materials"] = parse_materials(bow.Materials)
    cr = parse_rows(bow.CoreRadius, 3, "core radius")
    case["core_radius"] = [[a / MM, b / MM, r / MM] for a, b, r in cr] if cr else None
    st = {}
    try:
        st = json.loads(bow.SettingsJSON) if bow.SettingsJSON else {}
    except Exception:
        st = {}
    case["settings"].update(st)
    if settings:
        case["settings"].update(settings)
    return case


def apply_case(doc, case, rotor=None, label="ThermalBow"):
    """Thermal objects of a case (thermalcase) in the document. Returns the ThermalBow."""
    case = TC.normalise(case)
    rotor = rotor or next((r for r in O.rd_objects(doc, "Rotor") if r.Label == case.get("body")), None) \
        or O.first_of(doc, "Rotor")
    xa, xb = rotor_span_mm(rotor)
    inv_sit = {v: k for k, v in SIT_KEY.items()}
    inv_form = {v: k for k, v in FORM_KEY.items()}
    for r in case["regions"]:
        f = make_film(doc, rotor, xa if r["x0"] is None else MM * r["x0"], xb if r["x1"] is None else MM * r["x1"],
                      r["name"])
        f.Situation = inv_sit[r["situation"]]
        f.FlowForm = inv_form[r["flow_form"]]
        f.RotorDiameter = MM * (r["rotor_d"] or 0.0)
        f.CasingDiameter = MM * (r["casing_d"] or 0.0)
        f.H1H0 = r["h1h0"] or 0.0
        f.DepositO1, f.ConvectionScale = r["o1"], r["conv_scale"]
        f.RotorEmissivity, f.CasingEmissivity = r["eps_rotor"] or 0.0, r["eps_casing"]
        f.CasingWall, f.CasingConductivity, f.CasingRhoC = MM * r["casing_wall"], r["casing_k"], r["casing_rho_c"]
        f.CasingCapacityFactor = r["casing_capacity_factor"]
        f.UseCasingTemperature = r["T_casing"] is not None
        if r["T_casing"] is not None:
            f.CasingTemperature = r["T_casing"]
        f.CasingRatio, f.AmbientH = r["casing_ratio"], r["h_amb"]
        f.CasingStillAir, f.ExtH1H0 = bool(r["casing_still_air"]), r["ext_h1h0"]
        if r["situation"] == "open_gas_path":
            f.DraftShare = r["draft"]
        f.DraftGain = r["draft_gain"]
        ef = r.get("end_faces")
        if ef:
            f.EndFaceEmissivity, f.EndFaceU = float(ef.get("eps", 0.9)), float(ef.get("U", 5.0))
            f.EndFaceSpacing = MM * (ef.get("length") or 0.0)
        f.Ranges = ["%s %.6g %.6g" % (k, v[0], v[1]) for k, v in (r.get("bands") or {}).items()]
    for c in case["cavities"]:
        make_cavity(doc, rotor, xa if c["x0"] is None else MM * c["x0"], xb if c["x1"] is None else MM * c["x1"],
                    c["name"], Emissivity=c["eps"])
    bow = make_bow(doc, rotor, label)
    bow.Temperatures = ["%.6g %.6g" % (MM * x, T) for x, T in case["state"]["table"]]
    bow.Ambient = case["state"]["T_amb"]
    bow.Clearances = ["%.6g %.6g %s" % (MM * x, MM * c, n) for x, c, n in case["clearances"]]
    mats = []
    for k, v in (case.get("materials") or {}).items():
        mats.append("%s %s" % (k, v) if isinstance(v, str) else
                    "%s %s" % (k, " ".join(("%s" % x) if n == "class" else "%s=%.6g" % (n, x) for n, x in v.items())))
    bow.Materials = mats
    bow.CoreRadius = ["%.6g %.6g %.6g" % (MM * a, MM * b, MM * r) for a, b, r in (case.get("core_radius") or [])]
    bow.SettingsJSON = json.dumps({k: v for k, v in case["settings"].items()
                                   if TC.default_settings().get(k, "__") != v})
    return bow


# ================================================================================================= examples
def build_example(which, path=None, name=None):
    """Thermal-bow example document: the structural example of the engine (rdgui.example_engines) with the thermal
    objects of ``example_thermal`` ('t700': gas-generator rotor GG; 'p400': shaft ROT). All thermal inputs are
    assumptions (model values)."""
    from . import example_engines as EX
    from . import example_thermal as cases
    from . import factory as F
    if which == "t700":
        doc = EX.build_t700(None, name or "t700_thermal")
        case, what = cases.t700_case(), "gas-generator rotor GG"
    elif which == "p400":
        doc = EX.build_p400(None, name or "p400_thermal")
        case, what = cases.p400_case(), "shaft ROT inside its tunnel"
    else:
        raise ValueError("thermal example: 't700' or 'p400'")
    apply_case(doc, case)
    cont = F.container(doc)
    cont.Notes = (cont.Notes + " | Thermal-bow study of the %s: film regions, shutdown temperatures and "
                  "clearances are ASSUMED (rdgui/example_thermal.py); results are model values." % what)
    doc.recompute()
    if App.GuiUp:
        for f in th_objects(doc, "ThermalFilm"):
            try:
                f.ViewObject.Transparency = 85
                f.ViewObject.ShapeColor = (0.85, 0.45, 0.25)
            except Exception:
                pass
    if path:
        doc.saveAs(path)
    return doc


# ============================================================================================ result
def store_result(doc, bow, res):
    """Store the result in the document: JSON file embedded in the .FCStd (ThermalBow.Result), a summary on the
    object and a line in the result log of the RotorDynModel container."""
    def write(path):
        with open(path, "w", encoding="utf-8") as fh:
            json.dump(res, fh)
    size = embed(bow, "Result", "ThermalResult.json", write)
    summ = TC.band_text(res)
    bow.ResultSummary = summ
    cont = O.first_of(doc, "RotorDynModel")
    if cont is not None and "ResultLog" in cont.PropertiesList:
        log = list(cont.ResultLog) + ["%s  ThermalResult  thermal_bow %s  (%d bytes)" % (
            time.strftime("%Y-%m-%d %H:%M:%S"), summ, size)]
        cont.ResultLog = log[-50:]
    return bow.Result


def stored_result(doc, bow=None):
    bow = bow or first_of(doc, "ThermalBow")
    if bow is None:
        return None
    path = bow.Result
    if not path or not os.path.exists(path):
        return None
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)
