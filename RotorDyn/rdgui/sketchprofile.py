# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""Sketch of a rotor or casing as an outline (FreeCAD App only, no GUI).

Convention of the workbench: the rotor axis is the global X axis; lengths are mm in FreeCAD and m in an outline.
A rotor or casing is a closed half-profile in a sketch whose plane contains the X axis (the starter sketches lie
in the XY plane of a PartDesign body: sketch x = axial position, sketch y = radius), revolved 360 deg about the
sketch H axis.  ``sketch_to_outline`` maps every non-construction line and arc of the sketch, placed globally,
to the (x, r) half-plane: x = global X, r = sqrt(Y^2 + Z^2). The loop with the largest area is the contour of the
body, and any other closed loop a cavity inside it.
"""
from __future__ import annotations

import math
from typing import Sequence, Tuple

import FreeCAD as App
import Part
import Sketcher

from .outline import Arc, Line, Outline

PER_M = 1000.0          # mm per m (the division gives 110 mm -> 0.11 m as the nearest double)


def _xr(placement, v, per_m):
    p = placement.multVec(v)
    return (p.x / per_m, math.hypot(p.y, p.z) / per_m)


def _side(placement, v):
    p = placement.multVec(v)
    return p.y if abs(p.y) >= abs(p.z) else p.z


def sketch_edges(sk, per_m: float = PER_M):
    """Non-construction lines and arcs of a sketch as Line and Arc in the (x, r) half-plane [m]."""
    pl = sk.getGlobalPlacement()
    out = []
    for i, g in enumerate(sk.Geometry):
        try:
            if sk.getConstruction(i):
                continue
        except Exception:
            if getattr(g, "Construction", False):
                continue
        tn = type(g).__name__
        if tn == "LineSegment":
            a, b = _xr(pl, g.StartPoint, per_m), _xr(pl, g.EndPoint, per_m)
            if math.hypot(a[0] - b[0], a[1] - b[1]) > 1e-15:
                out.append(Line(a, b))
        elif tn == "ArcOfCircle":
            a, b = _xr(pl, g.StartPoint, per_m), _xr(pl, g.EndPoint, per_m)
            c = _xr(pl, g.Center, per_m)
            # the centre may lie below the axis only if the whole arc does; its r then has a sign
            if _side(pl, g.Center) < 0 and abs(_side(pl, g.Center)) > 1e-9:
                c = (c[0], -c[1])
            m = _xr(pl, g.value(0.5 * (g.FirstParameter + g.LastParameter)), per_m)
            cross = (a[0] - c[0]) * (m[1] - c[1]) - (a[1] - c[1]) * (m[0] - c[0])
            out.append(Arc(a, b, c, cross > 0))
        elif tn in ("Point",):
            continue
        else:
            raise ValueError("sketch %s: geometry %d of type %s is not supported (use lines and arcs)"
                             % (sk.Label, i, tn))
    return out


def sketch_to_outline(sk, per_m: float = PER_M) -> Tuple[Outline, dict]:
    """Outline of a sketch (all closed loops: the contour of the body and its closed cavities) and a small report."""
    edges = sketch_edges(sk, per_m)
    if not edges:
        raise ValueError("sketch %s has no lines or arcs" % sk.Label)
    try:
        out = Outline(edges)
    except ValueError as e:
        raise ValueError("sketch %s: %s" % (sk.Label, e))
    return out, dict(loops=len(out.loops), edges=len(edges), x_range_m=list(out.x_range),
                     arcs=sum(isinstance(e, Arc) for e in edges))


# ============================================================================================ building sketches
def xy_plane(body):
    for f in body.Origin.OriginFeatures:
        role = getattr(f, "Role", "") or f.Name
        if role.startswith("XY_Plane"):
            return f
    raise RuntimeError("body %s has no XY plane" % body.Name)


def add_rectilinear_profile(sk, pts_mm: Sequence[Tuple[float, float]], dimensions: bool = True):
    """Closed polygon of horizontal / vertical lines through pts (mm, sketch coordinates), coincident and H/V
    constraints and, with dimensions=True, enough DistanceX / DistanceY constraints to fix it completely: the
    position of the first point and the length of every segment except the last horizontal and the last vertical
    one (closure gives those two)."""
    P = [App.Vector(float(x), float(y), 0) for x, y in pts_mm]
    n = len(P)
    g0 = len(sk.Geometry)
    for i in range(n):
        sk.addGeometry(Part.LineSegment(P[i], P[(i + 1) % n]), False)
    cons = []
    for i in range(n):
        cons.append(Sketcher.Constraint("Coincident", g0 + i, 2, g0 + (i + 1) % n, 1))
    horiz = []
    for i in range(n):
        a, b = P[i], P[(i + 1) % n]
        if abs(a.y - b.y) < 1e-9:
            cons.append(Sketcher.Constraint("Horizontal", g0 + i))
            horiz.append(True)
        elif abs(a.x - b.x) < 1e-9:
            cons.append(Sketcher.Constraint("Vertical", g0 + i))
            horiz.append(False)
        else:
            raise ValueError("add_rectilinear_profile: segment %d is not horizontal or vertical" % i)
    sk.addConstraint(cons)
    if not dimensions:
        return list(range(g0, g0 + n))
    dims = []
    # first point from the sketch origin (root point = geometry -1, vertex 1)
    if abs(P[0].x) > 1e-12:
        dims.append(Sketcher.Constraint("DistanceX", -1, 1, g0, 1, P[0].x))
    else:
        dims.append(Sketcher.Constraint("PointOnObject", g0, 1, -2))      # on the V axis
    if abs(P[0].y) > 1e-12:
        dims.append(Sketcher.Constraint("DistanceY", -1, 1, g0, 1, P[0].y))
    else:
        dims.append(Sketcher.Constraint("PointOnObject", g0, 1, -1))      # on the H axis
    last_h = max(i for i in range(n) if horiz[i])
    last_v = max(i for i in range(n) if not horiz[i])
    for i in range(n):
        if i in (last_h, last_v):
            continue
        a, b = P[i], P[(i + 1) % n]
        if horiz[i]:
            # DistanceX from the left point to the right point (positive value)
            if b.x >= a.x:
                dims.append(Sketcher.Constraint("DistanceX", g0 + i, 1, g0 + i, 2, b.x - a.x))
            else:
                dims.append(Sketcher.Constraint("DistanceX", g0 + i, 2, g0 + i, 1, a.x - b.x))
        else:
            if b.y >= a.y:
                dims.append(Sketcher.Constraint("DistanceY", g0 + i, 1, g0 + i, 2, b.y - a.y))
            else:
                dims.append(Sketcher.Constraint("DistanceY", g0 + i, 2, g0 + i, 1, a.y - b.y))
    sk.addConstraint(dims)
    return list(range(g0, g0 + n))


def tube_with_steps(outer: Sequence[Tuple[float, float]], r_in: float, x0: float, x1: float):
    """Closed rectilinear half-profile (mm): outer radius line as [(x, r), ...] left to right with vertical steps
    as two points of equal x, constant inner radius r_in (0: solid, the profile closes on the axis)."""
    pts = [(x0, r_in)] + [tuple(p) for p in outer] + [(x1, r_in)]
    # remove consecutive duplicates
    out = []
    for p in pts:
        if not out or abs(p[0] - out[-1][0]) > 1e-12 or abs(p[1] - out[-1][1]) > 1e-12:
            out.append(p)
    return out


def make_revolved_body(doc, name: str, pts_mm, label: str = None, dimensions: bool = True):
    """PartDesign Body + sketch (XY plane) with a rectilinear closed half-profile + 360 deg revolution about the
    sketch H axis (= global X).  Returns (body, sketch, revolution)."""
    body = doc.addObject("PartDesign::Body", name)
    body.Label = label or name
    sk = body.newObject("Sketcher::SketchObject", name + "_Sketch")
    sk.AttachmentSupport = [(xy_plane(body), "")]
    sk.MapMode = "FlatFace"
    add_rectilinear_profile(sk, pts_mm, dimensions)
    doc.recompute()
    rev = body.newObject("PartDesign::Revolution", name + "_Revolution")
    rev.Profile = sk
    rev.ReferenceAxis = (sk, ["H_Axis"])
    rev.Angle = 360.0
    sk.Visibility = False
    doc.recompute()
    return body, sk, rev


def find_profile_sketch(src):
    """The sketch a rotor / casing source is made from: a sketch itself, the profile of a PartDesign Revolution,
    or the profile of the (last) revolution inside a PartDesign Body. None if the source is a plain solid."""
    if src is None:
        return None
    tid = src.TypeId
    if tid.startswith("Sketcher::SketchObject"):
        return src
    if tid in ("PartDesign::Revolution", "Part::Revolution"):
        prof = src.Profile[0] if tid == "PartDesign::Revolution" and src.Profile else getattr(src, "Source", None)
        if prof is not None and prof.TypeId.startswith("Sketcher::SketchObject"):
            return prof
        return None
    if tid == "PartDesign::Body":
        revs = [o for o in src.Group if o.TypeId == "PartDesign::Revolution"]
        if len(revs) == 1:
            return find_profile_sketch(revs[0])
        return None           # several features: use the solid route
    return None
