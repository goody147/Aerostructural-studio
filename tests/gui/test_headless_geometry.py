# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""Headless test (freecadcmd) of the geometry of rotors and casings: sketches, solids and names of a document.

    <FC>/bin/freecadcmd.exe test_headless_geometry.py     -> out/geometry/headless_geometry_report.json

(1) one rotor as a sketch, as the solid of this sketch and as a STEP file of the solid: the same sections, the same
    disk and the same whirl frequencies; radii and ends that the symbols of the 3-D view use;
(2) a drum with a closed cavity and a shaft with a ball, as sketches and as solids, against the mass in closed form;
(3) solids that are not symmetric about the axis, and wrong solids;
(4) disks given by hand, zones of a second material, a mesh in place of the angle of the load path;
(5) a document whose objects have Korean names.
"""
import json
import math
import os
import sys
import time

sys.dont_write_bytecode = True


def _rdstudio_root():
    f = globals().get("__file__") or next((a for a in sys.argv if a.lower().endswith(".py")), "")
    here = os.path.dirname(os.path.abspath(f)) if f else os.getcwd()
    env = os.environ.get("RDSTUDIO_ROOT")
    if env:
        return os.path.abspath(env), here
    d = here
    while not os.path.isfile(os.path.join(d, "RotorDyn", "rdgui", "locations.py")):
        if os.path.dirname(d) == d:
            raise RuntimeError("RotorDyn Studio root not found above %s: set RDSTUDIO_ROOT" % here)
        d = os.path.dirname(d)
    return d, here


ROOT, HERE = _rdstudio_root()
sys.path.insert(0, os.path.join(ROOT, "RotorDyn"))
OUT = os.path.join(os.environ.get("RD_TEST_OUT") or os.path.join(HERE, "out"), "geometry")
os.makedirs(OUT, exist_ok=True)

import FreeCAD as App  # noqa: E402
import Part  # noqa: E402
import numpy as np  # noqa: E402

from fc import stepio  # noqa: E402
from rdgui import docmodel, factory as F, jobs, objects as O  # noqa: E402

REP = dict(ok=False, checks={})
T0 = time.time()
STEEL = (2.0e11, 0.3, 7850.0)
BEARING = dict(HubMass=0.0, StiffnessSource="Direct", K=2.0e7, C=200.0)
X = App.Vector(1, 0, 0)


def check(name, ok, **extra):
    REP["checks"][name] = dict(ok=bool(ok), **extra)
    text = json.dumps(extra, default=str, ensure_ascii=False)
    print("RDTEST %-88s %s %s" % (name, "OK" if ok else "FAIL", text[:300]))
    return ok


def error_of(f, *a, **k):
    try:
        f(*a, **k)
    except Exception as e:  # noqa: BLE001
        return "%s: %s" % (type(e).__name__, e)
    return ""


# ================================================================================================ geometry
def curves(points, arcs=None):
    """Closed contour through points [(x, r)] in mm; arcs {k: (x, r)}: the side after point k is an arc through it."""
    p = [App.Vector(float(x), float(r), 0.0) for x, r in points]
    out = []
    for k, a in enumerate(p):
        b, m = p[(k + 1) % len(p)], (arcs or {}).get(k)
        out.append(Part.Arc(a, App.Vector(float(m[0]), float(m[1]), 0.0), b) if m else Part.LineSegment(a, b))
    return out


def sketch(doc, name, *contours):
    """Sketch in the plane of the axis with closed contours."""
    s = doc.addObject("Sketcher::SketchObject", name)
    for c in contours:
        for g in c:
            s.addGeometry(g, False)
    doc.recompute()
    return s


def solid(doc, name, *contours):
    """Solid of revolution of the first contour without the other ones."""
    wires = [Part.Wire([g.toShape() for g in c]) for c in contours]
    shape = Part.Face(wires[0]).revolve(App.Vector(), X, 360)
    for w in wires[1:]:
        shape = shape.cut(Part.Face(w).revolve(App.Vector(), X, 360))
    return feature(doc, name, shape)


def feature(doc, name, shape):
    f = doc.addObject("Part::Feature", name)
    f.Shape = shape.Solids[0] if len(shape.Solids) == 1 else shape
    return f


def rotor(source, label="R", bearings=(40.0, 260.0), **properties):
    """Rotor on two bearings and its model."""
    doc = source.Document
    r = F.make_rotor(doc, source, label)
    r.MaterialName = "steel"
    r.YoungsModulus, r.PoissonRatio, r.Density = STEEL
    for k, v in properties.items():
        setattr(r, k, v)
    for k, x in enumerate(bearings):
        F.make_bearing_support(doc, r, x, "%s_B%d" % (label, k + 1), **BEARING)
    doc.recompute()
    return r


def model_of(doc):
    m, rep = docmodel.build_model(doc)
    return m, rep


def sections(shaft, n=3001):
    """Mass per length and stiffness of a shaft at n stations."""
    x = np.linspace(shaft.x0, shaft.x1, n + 1)
    x = 0.5 * (x[1:] + x[:-1])
    seg = [next(g for g in shaft.segments if g.x0 <= v <= g.x1) for v in x]
    return {a: np.array([getattr(g, a) for g in seg]) for a in ("A", "I", "Ip")}


def difference(a, b):
    p, q = sections(a), sections(b)
    return {k: float(np.abs(p[k] / q[k] - 1.0).max()) for k in p}


def whirl(model, rpm=20000.0, n=8):
    return np.array([m["hz"] for m in jobs.modes_job(model, rpm, n)["modes"]])


def largest(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    return float(np.abs(a / b - 1.0).max()) if a.shape == b.shape else float("inf")


# ================================================================================================ (1)
SHAFT = [(0, 5), (0, 12), (80, 12), (80, 16), (120, 16), (120, 60), (140, 60), (140, 16), (180, 16), (240, 10),
         (300, 10), (300, 5)]


def one_rotor():
    got = {}
    for name in ("sketch", "solid", "step"):
        doc = App.newDocument("rotor_" + name)
        if name == "sketch":
            src = sketch(doc, "Profile", curves(SHAFT))
        elif name == "solid":
            src = solid(doc, "Solid", curves(SHAFT))
        else:
            path = os.path.join(OUT, "rotor.step")
            stepio.export_step(App.getDocument("rotor_solid").getObject("Solid").Shape, path)
            src = feature(doc, "Imported", stepio.import_step(path)[0])
        r = rotor(src)
        m, rep = model_of(doc)
        got[name] = dict(doc=doc, rotor=r, model=m, rep=rep, hz=whirl(m), route=r.Route)
    a = got["sketch"]
    for name in ("solid", "step"):
        b = got[name]
        d = difference(b["model"].shaft("R"), a["model"].shaft("R"))
        p, q = b["model"].disks, a["model"].disks
        disks = max((largest([u.m, u.It, u.Ip, u.at.x], [v.m, v.It, v.Ip, v.at.x]) for u, v in zip(p, q)), default=9.0)
        check("rotor as a %s: sections, disk and whirl frequencies of the sketch" % (
              "solid" if name == "solid" else "STEP file"), max(d.values()) < 1e-8 and len(p) == len(q) == 1
              and disks < 1e-8 and largest(b["hz"], a["hz"]) < 1e-8, disk=disks, hz=largest(b["hz"], a["hz"]), **d)
    v = [math.pi / 3 * 60.0 * (16.0 ** 2 + 16.0 * 10.0 + 10.0 ** 2), math.pi * (12.0 ** 2 * 80 + 16.0 ** 2 * 80
         + 10.0 ** 2 * 60 + 60.0 ** 2 * 20 - 5.0 ** 2 * 300)]
    mass = 7850.0e-9 * sum(v)
    s = a["model"].shaft("R")
    check("mass of the rotor in closed form", abs((s.mass_segments + s.mass_disks) / mass - 1.0) < 1e-9, mass_kg=mass,
          difference=(s.mass_segments + s.mass_disks) / mass - 1.0)
    r, t = a["rotor"], got["solid"]["rotor"]
    t.ProfileJSON = ""                              # the radii then come from the shape
    q = {k: (f(r), f(t)) for k, f in dict(
        ends=lambda o: O.body_span(o), disk=lambda o: O.largest_radius(o, 100.0, 160.0),
        shaft=lambda o: O.largest_radius(o, 0.0, 70.0), at_disk=lambda o: O.body_radius(o, 130.0),
        cone=lambda o: O.body_radius(o, 210.0), bore=lambda o: O.body_radius(o, 210.0, "inner")).items()}
    check("ends and radii for the symbols: sketch and solid", all(
        np.allclose(u, w, rtol=1e-6) for u, w in q.values()) and np.allclose(
        [q["ends"][0][1], q["disk"][0], q["shaft"][0], q["at_disk"][0], q["cone"][0], q["bore"][0]],
        [300.0, 60.0, 12.0, 60.0, 13.0, 5.0], rtol=1e-6), **q)
    for g in got.values():
        App.closeDocument(g["doc"].Name)


# ================================================================================================ (2)
def closed_forms():
    drum, cavity = [(0, 0), (0, 50), (200, 50), (200, 0)], [(40, 20), (40, 40), (160, 40), (160, 20)]
    h = math.sqrt(25.0 ** 2 - 10.0 ** 2)
    ball = [(0, 0), (0, 10), (100 - h, 10), (100 + h, 10), (200, 10), (200, 0)]
    cases = dict(
        drum=([curves(drum), curves(cavity)], math.pi * (50.0 ** 2 * 200 - (40.0 ** 2 - 20.0 ** 2) * 120)),
        ball=([curves(ball, {2: (100.0, 25.0)})],
              2.0 * math.pi * (25.0 ** 2 * h - h ** 3 / 3.0) + math.pi * 10.0 ** 2 * (200.0 - 2.0 * h)))
    for name, (contours, volume) in cases.items():
        hz, mass, route = {}, {}, {}
        for kind, make in (("sketch", sketch), ("solid", solid)):
            doc = App.newDocument("%s_%s" % (name, kind))
            r = rotor(make(doc, "Source", *contours), bearings=(10.0, 190.0), LumpMode="none")
            m, _ = model_of(doc)
            s = m.shaft("R")
            hz[kind], mass[kind], route[kind] = whirl(m), s.mass_segments + s.mass_disks, r.Route
            App.closeDocument(doc.Name)
        d = {k: v / (7850.0e-9 * volume) - 1.0 for k, v in mass.items()}
        what = "drum with a closed cavity" if name == "drum" else "shaft with a ball"
        check("%s: mass in closed form, sketch and solid" % what, max(abs(v) for v in d.values()) < 1e-6, **d,
              routes=route)
        e = largest(hz["solid"], hz["sketch"])
        check("%s: whirl frequencies of the solid = those of the sketch" % what, e < 1e-6, difference=e,
              hz=list(hz["sketch"]))


# ================================================================================================ (3)
def other_solids():
    doc = App.newDocument("bar")
    r = rotor(feature(doc, "Bar", Part.makeBox(200.0, 20.0, 30.0, App.Vector(0.0, -10.0, -15.0))),
              bearings=(10.0, 190.0))
    m, _ = model_of(doc)
    g = m.shaft("R").segments[0]
    I = 0.5 * (20.0 * 30.0 ** 3 + 30.0 * 20.0 ** 3) / 12.0 * 1e-12
    check("rectangular bar: area, mean second moment of area and a note", abs(g.A / 600.0e-6 - 1.0) < 1e-9
          and abs(g.I / I - 1.0) < 1e-9 and "Iy/Iz" in r.ConversionNotes, note=r.ConversionNotes[:120],
          area=g.A / 600.0e-6 - 1.0, moment=g.I / I - 1.0)
    App.closeDocument(doc.Name)
    doc = App.newDocument("two_parts")
    two = Part.makeCompound([Part.makeCylinder(10.0, 50.0, App.Vector(x, 0, 0), X) for x in (0.0, 80.0)])
    r = rotor(feature(doc, "Two", two), bearings=(10.0, 120.0))
    e = error_of(model_of, doc)
    check("solid with a gap: message with the station", "no metal at x = 65 mm" in e
          and "no metal" in r.ConversionNotes, message=e)
    App.closeDocument(doc.Name)


# ================================================================================================ (4)
def options():
    doc = App.newDocument("options")
    r = rotor(sketch(doc, "Profile", curves(SHAFT)))
    m0, _ = model_of(doc)
    d0, hz0 = m0.disks[0], whirl(m0)
    r.LumpMode, r.ManualFeatures = "manual", ["120 140 16 WHEEL"]
    doc.recompute()
    m, _ = model_of(doc)
    d = m.disks[0]
    e = largest(whirl(m), hz0)
    check("disk given by hand = disk found by the program", len(m.disks) == 1 and d.name == "WHEEL" and e < 1e-9
          and largest([d.m, d.It, d.Ip, d.at.x], [d0.m, d0.It, d0.Ip, d0.at.x]) < 1e-12, found=d0.name, given=d.name,
          hz=e)
    r.LumpMode, r.ManualFeatures = "auto", []
    r.MaterialZones = ["180 240 1.1e11 0.32 4430 titanium"]
    doc.recompute()
    m, _ = model_of(doc)
    v = math.pi / 3 * 60.0 * (16.0 ** 2 + 16.0 * 10.0 + 10.0 ** 2) - math.pi * 5.0 ** 2 * 60.0
    change = m.shaft("R").mass_segments - m0.shaft("R").mass_segments
    check("zone of a second material: mass of the cone", abs(change / (v * 1e-9 * (4430.0 - 7850.0)) - 1.0) < 1e-9
          and sorted(m.materials) == ["steel", "titanium"], difference=change / (v * 1e-9 * (4430.0 - 7850.0)) - 1.0)
    r.MaterialZones, r.LumpMode = [], "none"
    hz = {}
    for name, angle, mesh in (("full sections", 90.0, 0.0), ("angle of 30 deg", 30.0, 0.0),
                              ("mesh of 2 mm", 30.0, 2.0)):
        r.StiffnessAngle, r.StiffnessMesh = angle, mesh
        doc.recompute()
        hz[name] = whirl(model_of(doc)[0], 0.0, 8)
    a, b, c = (hz[k] for k in ("full sections", "angle of 30 deg", "mesh of 2 mm"))
    check("disk as a part of the beam: angle and mesh agree, the full sections are stiffer", largest(b, c) < 0.01
          and float((a / c - 1.0).min()) > 0.0 and largest(a, c) > 2.0 * largest(b, c),
          angle_and_mesh=largest(b, c), full_and_mesh=largest(a, c),
          hz={k: [round(x, 2) for x in v[::2]] for k, v in hz.items()})
    App.closeDocument(doc.Name)


# ================================================================================================ (5)
def korean():
    path = os.path.join(OUT, "names.FCStd")
    hz, peak = {}, {}
    for kind, n in (("ascii", dict(rotor="R", b="R_B%d", disk="WHEEL", u="U1", s="P1")),
                    ("korean", dict(rotor="회전자", b="베어링 %d", disk="원판", u="불평형", s="변위 센서"))):
        doc = App.newDocument("names_" + kind)
        r = rotor(sketch(doc, "Profile", curves(SHAFT)), n["rotor"], bearings=(), FeatureNames=[n["disk"]])
        for k, x in enumerate((40.0, 260.0)):
            F.make_bearing_support(doc, r, x, n["b"] % (k + 1), **BEARING)
        F.make_unbalance(doc, r, 130.0, n["u"], U_gmm=10.0)
        F.make_sensor(doc, r, 130.0, n["s"], Quantity="disp")
        doc.recompute()
        if kind == "korean":
            doc.saveAs(path)
            App.closeDocument(doc.Name)
            doc = App.openDocument(path)
        m, rep = model_of(doc)
        hz[kind] = whirl(m)
        res = jobs.unbalance_job(m, 1000.0, 40000.0, 500.0, rep["cases"])
        case = res["cases"][n["u"]]
        peak[kind] = {k: max(v["amp"]) for k, v in case.items()}
        text = m.deck()
        ascii_only = all(ord(c) < 128 for c in text)
        App.closeDocument(doc.Name)
    keys = sorted(peak["korean"])
    e = largest(sorted(peak["korean"].values()), sorted(peak["ascii"].values()))
    check("objects with Korean names: input file in ASCII, results under the names of the document", ascii_only
          and any("베어링 1" in k for k in keys) and any("변위 센서" in k for k in keys)
          and largest(hz["korean"], hz["ascii"]) < 1e-9 and e < 1e-9, outputs=keys, response=e)


def main():
    one_rotor()
    closed_forms()
    other_solids()
    options()
    korean()
    REP["ok"] = all(v["ok"] for v in REP["checks"].values())


try:
    main()
except Exception:
    import traceback
    REP["traceback"] = traceback.format_exc()
    print(REP["traceback"])
REP["runtime_s"] = time.time() - T0
with open(os.path.join(OUT, "headless_geometry_report.json"), "w", encoding="utf-8") as fh:
    json.dump(REP, fh, indent=1, default=str, ensure_ascii=False)
print("RDTEST %s (%d checks, %.0f s)" % ("ALL OK" if REP["ok"] else "FAILED", len(REP["checks"]), REP["runtime_s"]))
sys.stdout.flush()
os._exit(0 if REP["ok"] else 1)
