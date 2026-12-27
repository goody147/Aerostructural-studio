# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""Parametric support-structure templates: FreeCAD Part geometry (mm) + interface selectors + analytic stiffness.

Each template function returns a dict
    shape      Part.Solid (mm), rotor axis = global x
    inner      face selector of the bearing-side interface (see fem.select_faces)
    outer      face selector of the casing-side interface
    regions    local mesh refinement [(selector, size_mm)]
    ref_mm     reference point (on the axis, centre of the inner interface)
    analytic   dict of analytic 6x6 stiffness matrices about ref (SI) and scalar checks
    params     the parameters used (mm, Pa, kg/m^3)
Geometry needs FreeCAD (Part); the analytic part is in analytic.py (numpy only).
"""
from __future__ import annotations

import math

import numpy as np

import FreeCAD as App
import Part

from . import analytic as an

STEEL = dict(E=2.06e11, nu=0.30, rho=7850.0)
ALU = dict(E=7.0e10, nu=0.33, rho=2700.0)


def _ring(r_i, r_o, x0, w):
    return Part.makeCylinder(r_o, w, App.Vector(x0, 0, 0), App.Vector(1, 0, 0)).cut(
        Part.makeCylinder(r_i, w, App.Vector(x0, 0, 0), App.Vector(1, 0, 0)))


def _solid(sh):
    sh = sh.removeSplitter()
    if sh.ShapeType != "Solid":
        sols = sh.Solids
        if len(sols) == 1:
            sh = sols[0]
    return sh


def _rotx(sh, deg):
    sh = sh.copy()
    sh.rotate(App.Vector(0, 0, 0), App.Vector(1, 0, 0), deg)
    return sh


# ============================================================================================ squirrel cage
def squirrel_cage(n_ribs=12, rib_b=1.9, rib_h=1.9, rib_L=32.0, r_rib=24.5,
                  ring_ri=21.0, ring_ro=28.0, ring_w=12.0,
                  flange_ri=21.0, flange_ro=35.0, flange_w=6.0,
                  mat=STEEL, overlap=0.5, rib_mesh=None, phi0=0.0):
    """Squirrel cage: inner (bearing) ring x in [0, ring_w], N rectangular ribs (tangential width rib_b, radial
    thickness rib_h, free length rib_L) at pitch radius r_rib, outer flange x in [ring_w + rib_L, + flange_w].
    Inner interface: bore of the inner ring (radius ring_ri).  Outer interface: back face of the flange (bolted),
    fixed.  Defaults: the cage of the rig study (12 ribs, 1.9 mm square, 32 mm, pitch radius 24.5 mm; bearing 6004
    D = 42 mm in the inner ring, SFD journal radius 28 mm); the flange size is a template assumption."""
    x1 = ring_w
    x2 = ring_w + rib_L
    x3 = x2 + flange_w
    sh = _ring(ring_ri, ring_ro, 0.0, ring_w).fuse(_ring(flange_ri, flange_ro, x2, flange_w))
    ribs = []
    for i in range(n_ribs):
        box = Part.makeBox(rib_L + 2 * overlap, rib_h, rib_b,
                           App.Vector(x1 - overlap, r_rib - rib_h / 2, -rib_b / 2))
        ribs.append(_rotx(box, phi0 + 360.0 * i / n_ribs))
    sh = _solid(sh.multiFuse(ribs))
    ref = (ring_w / 2, 0.0, 0.0)
    E, nu = mat["E"], mat["nu"]
    m = 1e-3
    out = {}
    for tim in (False, True):
        fr, r = an.cage_frame(n_ribs, rib_b * m, rib_h * m, rib_L * m, r_rib * m, E, nu,
                              x_rib0=x1 * m, x_ref=ref[0] * m, phi0=math.radians(phi0))
        out["rigid_rings_" + ("timoshenko" if tim else "euler_bernoulli")] = fr.condense(r, tim)
    h = rib_mesh or min(rib_b, rib_h) / 3
    return dict(
        kind="squirrel_cage", shape=sh,
        inner={"cylinder": {"radius": ring_ri, "x_range": [0.0, ring_w]}},
        outer={"plane_x": {"x": x3}},
        regions=[({"box_x": [x1, x2]}, h)],
        ref_mm=ref,
        analytic=dict(K6=out,
                      k_closed_form_eb=an.cage_closed_form(n_ribs, rib_b * m, rib_h * m, rib_L * m, E, nu, False),
                      k_closed_form_timoshenko=an.cage_closed_form(n_ribs, rib_b * m, rib_h * m, rib_L * m, E, nu,
                                                                   True)),
        params=dict(n_ribs=n_ribs, rib_b=rib_b, rib_h=rib_h, rib_L=rib_L, r_rib=r_rib, ring_ri=ring_ri,
                    ring_ro=ring_ro, ring_w=ring_w, flange_ri=flange_ri, flange_ro=flange_ro, flange_w=flange_w,
                    overlap=overlap, phi0=phi0, **mat),
    )


def cage_ribs_only(n_ribs=12, rib_b=1.9, rib_h=1.9, rib_L=32.0, r_rib=24.5, mat=STEEL, phi0=0.0):
    """Diagnostic: the ribs alone (separate boxes, no rings).  Inner interface = rib end faces at x = 0 (rigid
    coupling = rigid ring with guided rib ends), outer = rib end faces at x = rib_L (fixed).  Isolates the solid-vs-
    beam difference of the ribs from the ring / root flexibility of the full cage."""
    ribs = []
    for i in range(n_ribs):
        box = Part.makeBox(rib_L, rib_h, rib_b, App.Vector(0.0, r_rib - rib_h / 2, -rib_b / 2))
        ribs.append(_rotx(box, phi0 + 360.0 * i / n_ribs))
    sh = Part.makeCompound(ribs)
    E, nu = mat["E"], mat["nu"]
    m = 1e-3
    out = {}
    for tim in (False, True):
        fr, r = an.cage_frame(n_ribs, rib_b * m, rib_h * m, rib_L * m, r_rib * m, E, nu, x_rib0=0.0, x_ref=0.0,
                              phi0=math.radians(phi0))
        out["rigid_rings_" + ("timoshenko" if tim else "euler_bernoulli")] = fr.condense(r, tim)
    return dict(kind="cage_ribs_only", shape=sh, inner={"plane_x": {"x": 0.0}}, outer={"plane_x": {"x": rib_L}},
                regions=[], ref_mm=(0.0, 0.0, 0.0), analytic=dict(K6=out),
                params=dict(n_ribs=n_ribs, rib_b=rib_b, rib_h=rib_h, rib_L=rib_L, r_rib=r_rib, **mat))


# ============================================================================================ strut frame
def strut_frame(n_struts=6, hub_ri=40.0, hub_ro=59.0, hub_w=20.0,
                ring_ri=134.0, ring_ro=144.0, ring_w=25.0,
                strut_w=15.0, strut_t=6.0, neck_L=20.0, neck_w=8.0, neck_t=3.0,
                casing_t=0.0, casing_half=0.0, mat=ALU, overlap=1.0, phi0=0.0):
    """Radial strut frame in the plane x = 0: hub ring (bore hub_ri = bearing-side interface), N straight struts
    (axial width strut_w, tangential thickness strut_t, optional centred neck neck_L x neck_w x neck_t), outer ring.
    casing_half = 0: outer interface = outer cylindrical face of the ring, fixed (rigid outer ring);
    casing_half > 0: a casing tube (inner radius ring_ro - casing_t... i.e. wall from ring_ro - casing_t to ring_ro)
    extends +-casing_half from the frame plane and its two end faces are the fixed outer interface (flexible ring
    supported by the casing).  Defaults: the f404_3pt frame of the README hand estimate (six 15 x 6 mm aluminium
    struts, 75 mm long, 8 x 3 mm gauge neck; neck length 20 mm assumed), casing 300 mm x 6 mm."""
    Ls = ring_ri - hub_ro
    sh = _ring(hub_ri, hub_ro, -hub_w / 2, hub_w).fuse(_ring(ring_ri, ring_ro, -ring_w / 2, ring_w))
    if casing_half > 0:
        sh = sh.fuse(_ring(ring_ro - casing_t, ring_ro, -casing_half, 2 * casing_half))
    segs = [(Ls / 2 - neck_L / 2, strut_w, strut_t), (neck_L, neck_w, neck_t), (Ls / 2 - neck_L / 2, strut_w, strut_t)] \
        if neck_L > 0 else [(Ls, strut_w, strut_t)]
    struts = []
    for i in range(n_struts):
        r = hub_ro
        parts = []
        for k, (ln, w, t) in enumerate(segs):
            r0 = r - (overlap if k == 0 else 0.0)
            r1 = r + ln + (overlap if k == len(segs) - 1 else 0.0)
            # box: radial along +y, axial width along x, tangential along z
            parts.append(Part.makeBox(w, r1 - r0, t, App.Vector(-w / 2, r0, -t / 2)))
            r += ln
        st = parts[0].multiFuse(parts[1:]) if len(parts) > 1 else parts[0]
        struts.append(_rotx(st, phi0 + 360.0 * i / n_struts))
    sh = _solid(sh.multiFuse(struts))
    E, nu = mat["E"], mat["nu"]
    m = 1e-3
    segs_si = [(ln * m, w * m, t * m) for ln, w, t in segs]
    fr, r = an.strut_frame_rigid(n_struts, hub_ro * m, ring_ri * m, E, nu, segs_si, phi0=math.radians(phi0))
    K_rigid = fr.condense(r, True)
    ka = an.strut_axial_stiffness(hub_ro * m, ring_ri * m, E, segs_si)
    r_c = 0.5 * (ring_ri + ring_ro) * m
    segs_flex = [(ln * m, w * m, t * m) for ln, w, t in segs]
    segs_flex[-1] = (segs_flex[-1][0] + (r_c - ring_ri * m), segs_flex[-1][1], segs_flex[-1][2])
    flex = an.strut_frame_flexring(n_struts, hub_ro * m, r_c, E, nu, segs_flex, ring_w * m, (ring_ro - ring_ri) * m,
                                   phi0=math.radians(phi0))
    ana = dict(K6=dict(rigid_outer_ring_timoshenko=K_rigid), strut_EA_over_L=ka, three_ka=n_struts / 2 * ka,
               k_flexring_shearflow=flex["k_eff"])
    if casing_half > 0:
        k_tube = an.tube_clamped_lateral((ring_ro - casing_t / 2) * m, casing_t * m, E, nu, casing_half * m)
        ana["k_casing_tube"] = k_tube
        ana["k_flexring_plus_tube"] = 1.0 / (1.0 / flex["k_eff"] + 1.0 / k_tube)
        outer = [{"plane_x": {"x": -casing_half}}, {"plane_x": {"x": casing_half}}]
    else:
        outer = {"cylinder": {"radius": ring_ro, "x_range": [-ring_w / 2, ring_w / 2]}}
    h_s = min(strut_t, neck_t if neck_L > 0 else strut_t) / 2
    return dict(
        kind="strut_frame", shape=sh,
        inner={"cylinder": {"radius": hub_ri, "x_range": [-hub_w / 2, hub_w / 2]}},
        outer=outer,
        regions=[({"radial_box": [hub_ro, ring_ri]}, h_s)],
        ref_mm=(0.0, 0.0, 0.0),
        analytic=ana,
        params=dict(n_struts=n_struts, hub_ri=hub_ri, hub_ro=hub_ro, hub_w=hub_w, ring_ri=ring_ri, ring_ro=ring_ro,
                    ring_w=ring_w, strut_w=strut_w, strut_t=strut_t, neck_L=neck_L, neck_w=neck_w, neck_t=neck_t,
                    casing_t=casing_t, casing_half=casing_half, overlap=overlap, phi0=phi0, **mat),
    )


# ============================================================================================ bearing housing
def bearing_housing(bore_r=21.0, seat_L=12.0, shoulder_r=18.0, sleeve_ro=30.0, sleeve_L=30.0,
                    flange_ro=55.0, flange_t=8.0, mat=STEEL):
    """Simple bearing housing: sleeve with a bearing seat (bore radius bore_r over x in [0, seat_L]) and a shoulder
    bore (shoulder_r) behind it, outer radius sleeve_ro, length sleeve_L; end flange (to flange_ro, thickness
    flange_t) at x in [sleeve_L - flange_t, sleeve_L] whose whole back face (x = sleeve_L) is fixed.
    Inner interface = seat bore; reference point = seat centre.  Analytic (rough): the free sleeve as a Timoshenko
    tube cantilever from the flange (flange rigid), loaded at the seat centre."""
    sh = _ring(bore_r, sleeve_ro, 0.0, seat_L).fuse(_ring(shoulder_r, sleeve_ro, seat_L, sleeve_L - seat_L))
    sh = _solid(sh.fuse(_ring(shoulder_r, flange_ro, sleeve_L - flange_t, flange_t)))
    E, nu = mat["E"], mat["nu"]
    m = 1e-3
    G = E / (2 * (1 + nu))
    ref = (0.5 * seat_L, 0.0, 0.0)
    ro, ri = sleeve_ro * m, bore_r * m
    A = math.pi * (ro * ro - ri * ri)
    I = math.pi * (ro ** 4 - ri ** 4) / 4
    kap = 0.53                                   # thick tube, approximate
    a = (sleeve_L - flange_t - ref[0]) * m      # load arm from the flange face
    k_lat = 1.0 / (a ** 3 / (3 * E * I) + a / (kap * G * A))
    return dict(kind="bearing_housing", shape=sh,
                inner={"cylinder": {"radius": bore_r, "x_range": [0.0, seat_L]}},
                outer={"plane_x": {"x": sleeve_L}},
                regions=[], ref_mm=ref,
                analytic=dict(k_lateral_sleeve_cantilever=k_lat,
                              note="flange rigid, shoulder bore ignored; arm/thickness < 2, so beam theory is a rough order-of-magnitude estimate only"),
                params=dict(bore_r=bore_r, seat_L=seat_L, shoulder_r=shoulder_r, sleeve_ro=sleeve_ro,
                            sleeve_L=sleeve_L, flange_ro=flange_ro, flange_t=flange_t, **mat))
