# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""FreeCAD document -> lateral model of the program rotordyn (FreeCAD App only; runs headless in freecadcmd).

    model, report = build_model(doc)

Mapping (names = object labels):
  Rotor / Casing  -> shaft with the outline of its sketch (revolved sketch) or with the sections of the solid (any
                     other source); the program divides it into segments, finds its disks and places the nodes
  Disk            -> disk on the shaft at x
  BearingSupport  -> point body hub (if HubMass > 0) + link of kind 'bearing' rotor@x -> hub (or -> casing at x /
                     ground when there is no hub); k, kt from StiffnessSource; c + optional SFD (pi film)
  StrutFrame      -> link of kind 'frame' hub -> casing at x (or ground)
  MountLink       -> link of kind 'mount' casing@x -> ground
  Unbalance       -> unbalance (U in g mm -> kg m); report['cases'] groups them by their Case
  Sensor          -> sensor at a station of a shaft or on a hub
"""
from __future__ import annotations

import json
import math
from collections import OrderedDict
from typing import Dict, List

from . import deckmodel as D
from . import objects as O
from . import sfd as SFD
from . import solver
from .deckmodel import (Disk, Link, Material, Model, PointBody, Ref, Sensor, Shaft, Unbalance, as_mat2, interpolate)
from .sketchprofile import find_profile_sketch, sketch_to_outline

MM = 1000.0


def _xm(obj, prop="X"):
    return O.length_mm(getattr(obj, prop)) / MM


# ================================================================================================ rotors and casings
def profile_of(obj):
    """(profile, route, notes) of a Rotor / Casing object: the outline of its sketch, or the sections of its solid."""
    sk = find_profile_sketch(obj.Source)
    if sk is not None:
        out, rep = sketch_to_outline(sk)
        return out, "sketch profile (%s: %d loops, %d edges)" % (sk.Label, rep["loops"], rep["edges"]), []
    if obj.Source is None or not hasattr(obj.Source, "Shape") or obj.Source.Shape.isNull():
        raise ValueError("%s has no source geometry" % obj.Label)
    from .fcsections import section_spans
    try:
        spans, notes = section_spans(obj.Source.Shape)
    except ValueError as e:
        raise ValueError("%s: %s" % (obj.Label, e))
    return spans, "solid sections (%s, %d sections)" % (obj.Source.Label, sum(len(s.A) for s in spans)), notes


def material_zones(obj):
    """MaterialZones of a Rotor / Casing object -> [(x0 [m], x1 [m], Material)] (empty list: one material)."""
    out = []
    for k, line in enumerate(getattr(obj, "MaterialZones", None) or []):
        p = line.replace(",", " ").split()
        if not p or p[0].startswith("#"):
            continue
        if len(p) < 5:
            raise ValueError("%s: material zone %r needs 'x0 x1 E nu rho [name]'" % (obj.Label, line))
        x0, x1 = float(p[0]) / MM, float(p[1]) / MM
        name = p[5] if len(p) > 5 else "%s_zone%d" % (obj.MaterialName or obj.Label, k + 1)
        out.append((min(x0, x1), max(x0, x1), Material(name, float(p[2]), float(p[3]), float(p[4]))))
    return out


def _add_material(materials: Dict[str, Material], m: Material, label: str) -> str:
    """Name of the material in the model. Two objects with materials of one name and different values get two
    materials, the second one with the label of its object in its name."""
    name, k = m.name, 1
    while name in materials and materials[name] != Material(name, m.E, m.nu, m.rho):
        name = "%s_%s" % (m.name, label) if k == 1 else "%s_%s_%d" % (m.name, label, k)
        k += 1
    materials[name] = Material(name, m.E, m.nu, m.rho)
    return name


def _manual_disks(obj, used):
    out = []
    for line in obj.ManualFeatures:
        p = line.split()
        if not p or p[0].startswith("#"):
            continue
        if len(p) < 3:
            raise ValueError("%s: manual feature %r needs 'x0 x1 r_core [name]'" % (obj.Label, line))
        out.append((float(p[0]) / MM, float(p[1]) / MM, float(p[2]) / MM, _unique(p[3], used) if len(p) > 3 else None))
    return out


def shaft_of(obj, name, materials, used, profile):
    """Shaft of a Rotor / Casing object; its materials are added to materials and the names of its disks to used."""
    base = _add_material(materials, Material(obj.MaterialName or obj.Label + "_mat", obj.YoungsModulus,
                                             obj.PoissonRatio, obj.Density), obj.Label)
    s = Shaft(name, profile, base, speed_ratio=float(obj.SpeedRatio), h=O.length_mm(obj.ElementLength) / MM,
              role="rotor" if O.rd_type(obj) == "Rotor" else "casing",
              kappa=None if obj.CowperShear else float(obj.ShearCoefficient), taper=O.length_mm(obj.TaperLength) / MM,
              angle_deg=float(getattr(obj, "StiffnessAngle", 90.0)),
              mesh=O.length_mm(getattr(obj, "StiffnessMesh", 0.0)) / MM, disk_prefix=obj.FeaturePrefix or "D")
    s.zones = [(x0, x1, _add_material(materials, m, obj.Label)) for x0, x1, m in material_zones(obj)]
    names = [n.strip() for n in obj.FeatureNames]
    if obj.LumpMode == "auto":
        s.disks, s.detection = "auto", (float(obj.RadiusRatio), float(obj.MaxAspect))
        s.disk_names = [_unique(n, used) if n else "" for n in names]
    elif obj.LumpMode == "manual":
        d = sorted(_manual_disks(obj, used), key=lambda d: d[0])
        s.disks = [t[:3] + (t[3] or (_unique(names[k], used) if k < len(names) and names[k] else None),)
                   for k, t in enumerate(d)] or None
    return s


def _free_prefixes(model):
    """Prefixes of the disks without a name, so that no name of the program equals another name of the model."""
    labels = [o.name for o in model.shafts + model.points + model.disks + model.links + model.unbalances +
              model.sensors]
    labels += [n for s in model.shafts for n in s.disk_names if n]
    labels += [d[3] for s in model.shafts if isinstance(s.disks, list) for d in s.disks if d[3]]
    taken = []

    def numbered(a, b):
        return a.startswith(b) and (a == b or a[len(b):].isdigit())
    for k, s in enumerate([s for s in model.shafts if s.disks], 1):
        p, i = s.disk_prefix, 0
        while any(numbered(p, q) or numbered(q, p) for q in taken) or any(numbered(n, p) and n != p for n in labels):
            i += 1
            p = "%s_%s" % (s.name, s.disk_prefix) if i == 1 else "%s%d_%d_" % (s.disk_prefix, k, i)
        s.disk_prefix = p
        taken.append(p)


_INFO: "OrderedDict[str, dict]" = OrderedDict()          # tables of the last shafts, by their decks


def beam_info(obj, profile=None, route="", notes=()) -> dict:
    """Segments, masses and disks of one object (for its Info properties and the tree)."""
    if profile is None:
        profile, route, notes = profile_of(obj)
    m = Model("shaft")
    m.shafts.append(shaft_of(obj, "SHAFT", m.materials, set(), profile))
    m.shafts[0].mesh = 0.0                    # the mesh gives the stiffness and does not change the masses
    key = m.deck()
    info = _INFO.pop(key, None)
    if info is None:
        n = solver.complete(m)
        s = m.shafts[0]
        info = dict(features=["%s  x %.2f mm  m %.4g kg  Ip %.4g  It %.4g kg m^2" % (
            d.name, d.at.x * MM, d.m, d.Ip, d.It) for d in sorted(m.disks, key=lambda d: d.at.x)],
            segments=len(s.segments), mass_beam=s.mass_segments, mass_lumped=s.mass_disks, notes=n)
    _INFO[key] = info
    while len(_INFO) > 64:
        _INFO.popitem(last=False)
    return dict(info, route=route, notes=list(notes) + [n.replace("SHAFT", obj.Label) for n in info["notes"]])


# ================================================================================================ bearing coefficients
COEF_KEYS = ("kyy", "kzz", "kyz", "kzy", "cyy", "czz", "cyz", "czy")


def parse_coef_table(lines):
    """Bearing coefficient table lines -> table of a link (rpm ascending).
    'rpm k c' (isotropic: kyy = kzz = k, cyy = czz = c) or 'rpm kyy kzz kyz kzy cyy czz cyz czy'."""
    rows = []
    for ln in lines:
        p = ln.replace(",", " ").split()
        if not p or p[0].startswith("#"):
            continue
        v = [float(a) for a in p]
        if len(v) == 3:
            r, k, c = v
            rows.append((r, k, k, 0.0, 0.0, c, c, 0.0, 0.0))
        elif len(v) == 9:
            rows.append(tuple(v))
        else:
            raise ValueError("coefficient table line %r: need 3 (rpm k c) or 9 values" % ln)
    if not rows:
        return None
    rows.sort()
    t = {"rpm": [r[0] for r in rows]}
    for i, kname in enumerate(COEF_KEYS):
        t[kname] = [r[i + 1] for r in rows]
    return t


def _film(bs):
    """Journal radius, land length and clearance of the squeeze-film damper [m]."""
    return tuple(O.length_mm(getattr(bs, p)) / MM for p in ("SFD_R", "SFD_L", "SFD_c"))


def bearing_table(bs, kw, cc, rpm_max):
    """Speed table of a bearing support: the user's coefficient table (UseCoefTable) and / or the SFD with
    eccentricity > 0 (stiffness K = 2 K0 eps w / (1 - eps^2)^2 grows linearly with the speed). Both are piecewise
    linear in rpm, so their sum on the union of the breakpoints is exact.  Returns (table or None, info)."""
    info = {}
    user = parse_coef_table(bs.CoefTable) if getattr(bs, "UseCoefTable", False) else None
    sfd_on = bool(bs.SFD)
    sfd_t, c0 = None, 0.0
    if sfd_on:
        _, c0 = SFD.cco_coefficients(bs.SFD_mu, *_film(bs), bs.SFD_eps, 0.0)
        info["sfd_C"] = c0
        if bs.SFD_eps > 0:
            sfd_t = SFD.link_table(bs.SFD_mu, *_film(bs), bs.SFD_eps, rpm_max)
            info["sfd_K_table"] = sfd_t
    if user is None and sfd_t is None:
        return None, info
    K2 = [row[:2] for row in kw["k4"][:2]] if "k4" in kw else as_mat2(kw["k"])
    C2 = as_mat2(cc)
    rpms = sorted(set((user or {}).get("rpm", [])) | set((sfd_t or {}).get("rpm", [])))
    idx = {"yy": (0, 0), "zz": (1, 1), "yz": (0, 1), "zy": (1, 0)}
    t = {"rpm": rpms}
    for kname in COEF_KEYS:
        vals = []
        for r in rpms:
            i, j = idx[kname[1:]]
            if kname[0] == "k":
                v = interpolate(r, user["rpm"], user[kname]) if user is not None else K2[i][j]
                if sfd_t is not None and kname in ("kyy", "kzz"):
                    v += interpolate(r, sfd_t["rpm"], sfd_t[kname])
            else:
                v = interpolate(r, user["rpm"], user[kname]) if user is not None else C2[i][j]
                if sfd_on and kname in ("cyy", "czz"):
                    v = c0 + (v if bs.SFD_Mode == "add to C" else 0.0)
            vals.append(v)
        t[kname] = vals
    if user is not None:
        info["coef_table_rows"] = len(user["rpm"])
    return t, info


def _add_support_mass(model, obj, link_name, rep, inner, outer, used):
    """Support mass of a converted support (SupportMass = lumped / condensed): inner share as a non-spinning lump
    (Ip = 0) on the inner point (rotor station or hub), outer share on the hub / casing station; dropped (and
    reported) when the outer side is ground."""
    try:
        sm = obj.Proxy.support_masses(obj)
    except Exception as e:
        rep["notes"].append("%s: support mass not added (%s)" % (obj.Label, e))
        return
    if not sm:
        return
    added = {}
    for side, ref in (("inner", inner), ("outer", outer)):
        mm = sm[side]
        if mm["m"] <= 0:
            continue
        if ref is None:
            rep["notes"].append("%s: %s support mass %.4g kg not added (ground)" % (obj.Label, side, mm["m"]))
            continue
        pt = next((p for p in model.points if p.name == ref.body), None)
        if pt is not None and ref.x is None:
            pt.m += mm["m"]
            pt.It += mm["It"]
            pt.Ip += mm["Ip"]
            added[side] = dict(to=pt.name, **mm)
        else:
            nm = _unique("%s_m%s" % (link_name, side[0]), used)
            model.disks.append(Disk(nm, Ref(ref.body, ref.x), mm["m"], It=mm["It"], Ip=0.0))
            added[side] = dict(to="%s@%.4g" % (ref.body, ref.x), disk=nm, **mm)
    rep.setdefault("support_mass", {})[link_name] = dict(method=sm["method"], **added)


def _unique(name, used):
    base = name or "obj"
    n, k = base, 1
    while n in used:
        k += 1
        n = "%s_%d" % (base, k)
    used.add(n)
    return n


def hub_name(bs, k):
    return bs.HubName.strip() if bs.HubName.strip() else "H%d" % k


# ================================================================================================ model
def build_model(doc, complete=True) -> (Model, dict):
    """Lateral model of all RotorDyn objects of a document, and a report (cases, mapping, notes). complete: run the
    program for the segments, nodes, masses and found disks of the shafts."""
    cont = O.first_of(doc, "RotorDynModel")
    model = Model(name=(cont.ModelName if cont else doc.Name), rpm_max=(cont.RpmMax if cont else 10000.0),
                  notes=(cont.Notes if cont else ""))
    rep = dict(beams={}, hubs={}, links={}, notes=[], cases={}, objects={})
    rotors = O.rd_objects(doc, "Rotor")
    casings = O.rd_objects(doc, "Casing")
    beams = rotors + casings
    if not rotors:
        raise ValueError("the document has no Rotor object")
    used = set()
    bname = {o.Name: _unique(o.Label, used) for o in beams}
    supports = O.rd_objects(doc, "BearingSupport")
    frames = O.rd_objects(doc, "StrutFrame")
    mounts = O.rd_objects(doc, "MountLink")
    disks = O.rd_objects(doc, "Disk")
    unbs = O.rd_objects(doc, "Unbalance")
    sensors = O.rd_objects(doc, "Sensor")

    def rotor_of(o, prop):
        r = getattr(o, prop)
        if r is None:
            r = rotors[0]
        if O.rd_type(r) not in ("Rotor", "Casing"):
            raise ValueError("%s.%s must be a Rotor or Casing" % (o.Label, prop))
        return r

    def casing_for(o, x_mm, preferred=None):
        if getattr(o, "ToGround", False):
            return None
        return O.casing_at(doc, x_mm, preferred) if casings else None

    hubs = {}
    for k, bs in enumerate(supports, 1):
        if bs.HubMass > 0:
            hubs[bs.Name] = _unique(hub_name(bs, k), used)

    # ---------------------------------------------------------------- rotors and casings
    routes = {}
    for o in beams:
        profile, route, notes = profile_of(o)
        s = shaft_of(o, bname[o.Name], model.materials, used, profile)
        # items of the drive train on a station of a rotor or casing need a node there
        s.stations = [x / MM for b, x in drivetrain_stations(doc) if b.Name == o.Name]
        model.shafts.append(s)
        routes[s.name] = (o.Name, route, notes)

    # ---------------------------------------------------------------- explicit disks
    for d in disks:
        b = rotor_of(d, "Body")
        ka = float(getattr(d, "AttachK", 0.0) or 0.0)
        if ka > 0.0:            # disk on a flexible attachment: own (spinning) point body + link to the shaft
            pn = _unique(d.Label, used)
            model.points.append(PointBody(pn, m=float(d.Mass), It=float(d.It), Ip=float(d.Ip), x=_xm(d),
                                          speed_ratio=float(b.SpeedRatio), role="disk"))
            ln = _unique(d.Label + "_att", used)
            model.links.append(Link(ln, Ref(bname[b.Name], _xm(d)), Ref(pn), kind="link", k=ka,
                                    kt=float(d.AttachKt), c=float(d.AttachC), ct=float(d.AttachCt)))
            rep["links"][ln] = dict(object=d.Name, source="disk attachment")
            continue
        model.disks.append(Disk(_unique(d.Label, used), Ref(bname[b.Name], _xm(d)), float(d.Mass), It=float(d.It),
                                Ip=float(d.Ip)))

    # ---------------------------------------------------------------- bearing supports
    for bs in supports:
        rot = rotor_of(bs, "Rotor")
        x = _xm(bs)
        a = Ref(bname[rot.Name], x)
        if bs.Name in hubs:
            hn = hubs[bs.Name]
            model.points.append(PointBody(hn, m=float(bs.HubMass), It=float(bs.HubIt), Ip=float(bs.HubIp), x=x))
            b = Ref(hn)
            rep["hubs"][bs.Name] = hn
        else:
            c = casing_for(bs, x * MM, bs.Stator)
            b = Ref(bname[c.Name], x) if c is not None else None
        kw, info = bs.Proxy.link_stiffness(bs)
        cc = float(bs.C)
        table, tinfo = bearing_table(bs, kw, cc, model.rpm_max)
        info.update(tinfo)
        if bs.SFD and table is None:          # linear SFD at the center: damping without stiffness
            cc = tinfo["sfd_C"] + (cc if bs.SFD_Mode == "add to C" else 0.0)
        ln = _unique(bs.Label, used)
        model.links.append(Link(ln, a, b, kind="bearing", c=cc, ct=float(bs.Ct), table=table, **kw))
        law = nonlinear_law(bs, kw, rot, x, rep, ln)
        if law is not None:
            model.links[-1].nonlinear = law
        _add_support_mass(model, bs, ln, rep, inner=a, outer=b, used=used)
        rep["links"][ln] = dict(object=bs.Name, **info)

    # ---------------------------------------------------------------- strut frames
    for fr in frames:
        bs = fr.Support
        if bs is None or bs.Name not in hubs:
            raise ValueError("%s: needs a Support (BearingSupport with HubMass > 0)" % fr.Label)
        x_mm = O.length_mm(bs.X)
        c = casing_for(fr, x_mm, fr.Stator)
        b = Ref(bname[c.Name], x_mm / MM) if c is not None else None
        kw, info = fr.Proxy.link_stiffness(fr)
        if fr.DampingMode == "Loss factor":
            f = fr.LossFactor / (2 * math.pi * fr.RefFrequency)
            if "k4" in kw:
                cc = 0.0
                kw["c4"] = [[f * v for v in row] for row in kw["k4"]]
            elif isinstance(kw["k"], (int, float)):
                cc = f * kw["k"]
            else:
                cc = [[f * v for v in row] for row in as_mat2(kw["k"])]
        else:
            cc = float(fr.C)
        ln = _unique(fr.Label, used)
        model.links.append(Link(ln, Ref(hubs[bs.Name]), b, kind="frame", c=cc, ct=float(fr.Ct), **kw))
        _add_support_mass(model, fr, ln, rep, inner=Ref(hubs[bs.Name]), outer=b, used=used)
        rep["links"][ln] = dict(object=fr.Name, **info)
    for bs in supports:
        if bs.Name in hubs and not any(f.Support == bs for f in frames):
            raise ValueError("%s has a hub (HubMass > 0) but no StrutFrame: add one or set HubMass = 0" % bs.Label)

    # ---------------------------------------------------------------- mounts
    for mo in mounts:
        c = mo.Casing or (casings[0] if casings else None)
        if c is None:
            raise ValueError("%s: no casing to mount" % mo.Label)
        ln = _unique(mo.Label, used)
        kk, cc = mo.Proxy.lateral(mo) if hasattr(mo.Proxy, "lateral") else (float(mo.K), float(mo.C))
        model.links.append(Link(ln, Ref(bname[c.Name], _xm(mo)), None, kind="mount", k=kk, c=cc,
                                kt=float(mo.Kt), ct=float(mo.Ct)))
        rep["links"][ln] = dict(object=mo.Name, source="direct")

    # ---------------------------------------------------------------- unbalances, sensors
    for u in unbs:
        b = rotor_of(u, "Body")
        un = _unique(u.Label, used)
        ph = float(u.Phase.Value if hasattr(u.Phase, "Value") else u.Phase)
        model.unbalances.append(Unbalance(un, Ref(bname[b.Name], _xm(u)), float(u.U_gmm) / 1.0e6, ph))
        rep["cases"].setdefault(u.Case.strip() or un, []).append(un)
    for s in sensors:
        t = O.rd_type(s.Target)
        if t == "BearingSupport":
            if s.Target.Name not in hubs:
                raise ValueError("%s: the bearing support %s has no hub" % (s.Label, s.Target.Label))
            ref = Ref(hubs[s.Target.Name])
        elif t in ("Rotor", "Casing"):
            ref = Ref(bname[s.Target.Name], _xm(s))
        else:
            raise ValueError("%s: Target must be a Rotor, Casing or BearingSupport" % s.Label)
        model.sensors.append(Sensor(_unique(s.Label, used), ref, s.Quantity))
    rep["objects"] = {o.Name: o.Label for o in O.rd_objects(doc)}

    _free_prefixes(model)
    found = solver.complete(model) if complete else []
    for s in model.shafts:
        name, route, notes = routes[s.name]
        rep["beams"][s.name] = dict(
            object=name, route=route, segments=len(s.segments), mass_beam=s.mass_segments, mass_lumped=s.mass_disks,
            features=[dict(name=d.name, x=d.at.x, m=d.m, Ip=d.Ip, It=d.It) for d in model.disks
                      if d.found and d.at.body == s.name], notes=notes)
    rep["profile_notes"] = found
    return model, rep


def drivetrain_stations(doc):
    """[(Rotor / Casing object, x [mm])] of the drive-train objects at a station of a shaft: gear pairs,
    engine targets / casings, governor speed inputs."""
    out = []

    def add(o, x):
        if O.rd_type(o) in ("Rotor", "Casing"):
            out.append((o, O.length_mm(x)))
    for g in O.rd_objects(doc, "GearPair"):
        add(g.Gear1, g.X1)
        add(g.Gear2, g.X2)
    for e in O.rd_objects(doc, "Engine"):
        add(e.Target, e.TargetX)
        add(e.Casing, e.CasingX)
    for g in O.rd_objects(doc, "Governor"):
        add(g.SpeedGear, g.SpeedX)
    return out


def nonlinear_law(bs, kw, rot, x, rep, ln):
    """Law of a bearing support in the nonlinear run-up: the pi-film SFD with bore contact when SFD and SFD_Nonlinear
    are on, else a rub contact when Rub is on, else None. The SFD law has its own linear part in the run-up: the
    stiffness of the cage (k / kt or the converted 4x4), the damping C only with SFD_Mode 'add to C' (the film takes
    the place of its linear coefficients), and Ct. Speed tables are not used there."""
    if getattr(bs, "SFD", False) and getattr(bs, "SFD_Nonlinear", False):
        R, L, cl = _film(bs)
        lin = {k: v for k, v in kw.items() if k in ("k", "kt", "k4")}
        lin["c"] = float(bs.C) if bs.SFD_Mode == "add to C" else 0.0
        lin["ct"] = float(bs.Ct)
        if getattr(bs, "UseCoefTable", False) or float(bs.SFD_eps) > 0:
            rep["notes"].append("%s: the nonlinear run-up uses the cage stiffness without the speed table (the "
                                "nonlinear film replaces the linear SFD coefficients)" % ln)
        return dict(type="sfd", R=R, L=L, c=cl, mu=float(bs.SFD_mu), k_contact=float(bs.SFD_ContactK or 1.0e7),
                    c_contact=float(getattr(bs, "SFD_ContactDamping", 25.0)),
                    eps_cap=float(getattr(bs, "SFD_EpsCap", 0.98) or 0.98),
                    offset=[O.length_mm(getattr(bs, "SFD_BoreOffsetY", 0.0)) / MM,
                            O.length_mm(getattr(bs, "SFD_BoreOffsetZ", 0.0)) / MM], linear_part=lin)
    if getattr(bs, "Rub", False):
        rs = O.length_mm(bs.Rub_SurfaceR)
        if rs <= 0:
            rs = O.body_radius(rot, x * MM)
        return dict(type="contact", c=O.length_mm(bs.Rub_c) / MM, k_contact=float(bs.Rub_K),
                    c_contact=float(bs.Rub_Damping), friction=float(bs.Rub_Friction), r_surface=rs / MM,
                    spin_ratio=float(getattr(rot, "SpeedRatio", 1.0)), linear_part="full")
    return None


NONLINEAR_SFD_NOTE = (
    "{links}: SFD_Nonlinear is on, but this is a linear analysis. It uses the linear pi-film coefficients of a "
    "circular orbit about the center of the damper (damping pi mu R L^3 / (2 c^3 (1 - eps^2)^1.5), stiffness only "
    "with SFD_eps > 0), not the nonlinear film and bore contact of the nonlinear run-up. These coefficients describe "
    "the film only where the journal whirls about the center of the damper. In a damper without a centering spring, or "
    "with a soft one, the journal rests on the bore under its weight, and the linear analysis can give a support load "
    "several times too small and a resonance at a wrong speed. Use the nonlinear run-up for such a support.")


def nonlinear_sfd_warning(doc, rep):
    """Warning text when bearing supports with SFD_Nonlinear enter a linear analysis (None otherwise)."""
    names = []
    for ln, info in (rep or {}).get("links", {}).items():
        obj = doc.getObject(info.get("object", ""))
        if obj is not None and O.rd_type(obj) == "BearingSupport" and getattr(obj, "SFD", False) and \
                getattr(obj, "SFD_Nonlinear", False):
            names.append(ln)
    return NONLINEAR_SFD_NOTE.format(links=", ".join(names)) if names else None


def store_model(doc, model, rep):
    """Input deck and summary of the built model on the RotorDynModel container."""
    cont = O.first_of(doc, "RotorDynModel")
    if cont is None:
        return
    cont.BuiltDeck = model.deck()
    cont.BuildReport = summary_text(model, rep)


def input_deck(model, rep):
    """Input deck of the model with a whirl analysis up to the highest speed and the unbalance response of every load
    case, for a run of the program from the command line. A case with unbalances on rotors of different speeds has one
    analysis for each of these speeds."""
    top = model.rpm_max
    todo = [D.model_data("MODEL"), D.campbell(model, "WHIRL", [top * k / 24.0 for k in range(25)], orders=[1.0])]
    speeds = [top * k / 200.0 for k in range(2, 201)]
    ratio = {u.name: abs(model.body(u.at.body).speed_ratio) for u in model.unbalances}
    for names in rep["cases"].values():
        for q in sorted({ratio[n] for n in names}):
            todo.append(D.unbalance_response(model, "UNBALANCE_%d" % (len(todo) - 1), speeds,
                                             [n for n in names if ratio[n] == q], refine=True))
    return model.deck(todo)


def _refs(r):
    return r.body if r.x is None else "%s@%.4g" % (r.body, r.x)


def _direct_k(l):
    """Direct lateral stiffness in y at the lowest speed."""
    if l.table and "kyy" in l.table:
        return l.table["kyy"][0]
    return l.k4[0][0] if l.k4 is not None else as_mat2(l.k)[0][0]


def summary_text(model, rep) -> str:
    n = sum(len(s.nodes) for s in model.shafts) + len(model.points)
    lines = ["model %s: %d unknowns, %d nodes" % (model.name, model.unknowns, n)]
    for s in model.shafts:
        r = rep["beams"][s.name]
        lines.append("  shaft %-8s %-6s %3d nodes, %2d segments, speed ratio %g, mass %.3f kg in segments + %.3f kg in "
                     "disks  [%s]" % (s.name, s.role, len(s.nodes), len(s.segments), s.speed_ratio, s.mass_segments,
                                      s.mass_disks, r["route"]))
        for f in r["features"]:
            lines.append("      disk %-6s x %.4f m  m %.4f kg  Ip %.3e  It %.3e" % (f["name"], f["x"], f["m"], f["Ip"],
                                                                               f["It"]))
        for d in model.disks:
            if not d.found and d.at.body == s.name:
                lines.append("      disk %-6s x %.4f m  m %.4f kg  Ip %.3e  It %.3e (given)" % (
                    d.name, d.at.x, d.m, d.Ip, d.It))
        lines += ["      note: %s" % t for t in r["notes"]]
    for p in model.points:
        lines.append("  %-4s %-8s x %.4f m  m %.3f kg" % (p.role, p.name, p.x, p.m))
    for l in model.links:
        kt = "4x4" if l.k4 is not None else l.kt if isinstance(l.kt, (int, float)) else "2x2"
        ri = rep["links"].get(l.name, {})
        lines.append("  link %-8s %-7s %s -> %s  k %.4g N/m  kt %s  %s%s%s" % (
            l.name, l.kind, _refs(l.a), "ground" if l.b is None else _refs(l.b), _direct_k(l), kt, ri.get("source", ""),
            (" [%s]" % ri["link_model"]) if ri.get("link_model") else "", " (speed table)" if l.table else ""))
    for ln, sm in rep.get("support_mass", {}).items():
        lines.append("  support mass of %s (%s): %s" % (ln, sm["method"], ", ".join(
            "%s %.4g kg -> %s" % (side, sm[side]["m"], sm[side]["to"]) for side in ("inner", "outer") if side in sm)))
    for t in rep.get("profile_notes", []) + rep.get("notes", []):
        lines.append("  note: %s" % t)
    lines.append("  disks %d, unbalances %d (cases %s), sensors %d" % (
        len(model.disks), len(model.unbalances), ", ".join(rep["cases"]), len(model.sensors)))
    return "\n".join(lines)


def profile_json(profile) -> str:
    """Stored form of an outline for the drawing symbols ('' for the sections of a solid)."""
    return json.dumps(profile.to_dict()) if hasattr(profile, "to_dict") else ""


def links_of(doc, model, rep) -> List[tuple]:
    """[(link, its document object or None)]"""
    return [(l, doc.getObject(rep["links"].get(l.name, {}).get("object", ""))) for l in model.links]
