# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""Engine example documents with a 3-D structural model: JetCat P400-PRO-class micro turbojet and
T700-GE-700-class turboshaft, built from sketches as RotorDyn documents (FreeCAD App only; headless or GUI).

    build_p400(path)            P400-class stator-rotor model: solid rotor on two ball bearings in a shaft tunnel,
                                tunnel tied to the sheet casing through the diffuser plate and the NGV ring, clamp-band
                                mount, G2.5 unbalance cases (static / couple), probes
    build_t700(path, ...)       T700-class engine: gas-generator (GG) and power-turbine (PT) rotors on bearings No. 1-6
                                with four squeeze-film dampers, stages on attachment joints, casing (Ti cold section,
                                Inconel hot / exhaust sections) with seven static masses, six mount links, unbalance
                                cases, probes; variants for the tests (rotors alone on ground, clamped casing,
                                the two-segment PT shaft of CR-159586)

DATA NOTICE. Every number below comes from the author's studies with public data:
  P400: layout of the JetCat P100RX cross-section of Wattenbarger and Rouser (AIAA 2025-98963, Fig. 1) scaled to the
        public P400-PRO envelope (JetCat dimension and specification sheets). ALL internal dimensions, masses and
        stiffnesses are INFERRED.
  T700: GG rotor digitized from NASA/TM-2010-216094 Fig. 2 (supports and front-stub mass fitted to its critical
        speeds), PT rotor of NASA CR-159586 Fig. 2 (shaft with a diameter fitted on its first two critical speeds),
        bearing positions of CR-159586; casing sections, static masses, mount layout and stiffness ASSUMED.
Neither engine is manufacturer data.  See examples/p400/README.md and examples/t700/README.md.

Sketch convention: x = engine axis (mm), y = radius; a stepped section list becomes one closed rectilinear
half-profile.  Where two neighbouring sections do not overlap radially (a staircase cone, a flange step of a thin
casing) the profile would touch itself; a 0.5-mm connector ring is inserted there and given a near-zero density
(material zone 'connector'), so that it closes the solid without adding mass.
"""
from __future__ import annotations

import math

import FreeCAD as App

from . import factory as F
from . import objects as O
from .sketchprofile import make_revolved_body

CONNECTOR_MM = 0.5
RHO_CONNECTOR = 1.0             # kg/m^3: connector rings have some stiffness but no mass


# ============================================================================================ profile helpers
def stepped_profile(sections, connector=CONNECTOR_MM):
    """sections [(x0, x1, ro, ri)] in mm, contiguous, left to right -> (closed rectilinear points, connectors
    [(xa, xb, ro, ri)], sections after the insertion of connectors)."""
    out = [list(sections[0])]
    conns = []
    for s in sections[1:]:
        s = list(s)
        p = out[-1]
        if abs(s[0] - p[1]) > 1e-9:
            raise ValueError("sections must be contiguous (%.4f vs %.4f)" % (p[1], s[0]))
        if max(p[3], s[3]) >= min(p[2], s[2]) - 1e-9:       # the two steps at the junction would overlap
            h, x = 0.5 * connector, s[0]
            p[1] = x - h
            c = [x - h, x + h, max(p[2], s[2]), min(p[3], s[3])]
            s[0] = x + h
            out.append(c)
            conns.append(tuple(c))
        out.append(s)
    pts = [(out[0][0], out[0][3]), (out[0][0], out[0][2])]
    for i, s in enumerate(out):
        if i > 0:
            pts.append((s[0], s[2]))
        pts.append((s[1], s[2]))
    pts.append((out[-1][1], out[-1][3]))
    for i in range(len(out) - 1, -1, -1):
        s = out[i]
        pts.append((s[0], s[3]))
        if i > 0:
            pts.append((s[0], out[i - 1][3]))
    return _simplify(pts), conns, out


def _simplify(pts):
    """drop repeated points and middle points of collinear horizontal / vertical runs (closed polygon)"""
    p = [tuple(round(v, 9) for v in q) for q in pts]
    changed = True
    while changed:
        changed = False
        q = []
        for a in p:
            if not q or abs(a[0] - q[-1][0]) > 1e-9 or abs(a[1] - q[-1][1]) > 1e-9:
                q.append(a)
        while len(q) > 1 and abs(q[0][0] - q[-1][0]) < 1e-9 and abs(q[0][1] - q[-1][1]) < 1e-9:
            q.pop()
        r = []
        n = len(q)
        for i in range(n):
            a, b, c = q[i - 1], q[i], q[(i + 1) % n]
            if (abs(a[0] - b[0]) < 1e-9 and abs(b[0] - c[0]) < 1e-9) or \
                    (abs(a[1] - b[1]) < 1e-9 and abs(b[1] - c[1]) < 1e-9):
                changed = True
                continue
            r.append(b)
        p = r
    return p


def zone(x0, x1, E, nu, rho, name):
    return "%.6f %.6f %.9g %.6g %.9g %s" % (x0, x1, E, nu, rho, name)


def connector_zones(conns, E, nu, name="connector"):
    return [zone(c[0], c[1], E, nu, RHO_CONNECTOR, name) for c in conns]


def _body(doc, name, sections, label):
    pts, conns, secs = stepped_profile(sections)
    body, sk, rev = make_revolved_body(doc, name, pts, label)
    return body, conns


def _style(doc, colours):
    if not App.GuiUp:
        return
    for o in doc.Objects:
        vo = getattr(o, "ViewObject", None)
        if vo is None:
            continue
        for prefix, (col, tr) in colours.items():
            if o.Name.startswith(prefix):
                try:
                    vo.ShapeColor = col
                    vo.Transparency = tr
                except Exception:
                    pass


def _style_labels(doc, labels, col, tr):
    if not App.GuiUp:
        return
    for o in doc.Objects:
        if o.Label in labels and getattr(o, "ViewObject", None) is not None:
            try:
                o.ViewObject.ShapeColor = col
                o.ViewObject.Transparency = tr
            except Exception:
                pass


# ============================================================================================ P400
# --- public envelope (JetCat P400-PRO-LN dimension sheet, spec sheet)
P400_RPM_IDLE, P400_RPM_MAX = 30000.0, 98000.0
P400_MASS = 4.010
# --- layout 'design' of mk_p400.py (axial scale 1.70, radial 1.5258; stations rounded to 0.1 mm as there) [m]
P4 = dict(shaft_front=0.0752, comp=0.1016, brg_front=0.1477, bulge_start=0.1608, bulge_end=0.2431, brg_rear=0.2547,
          turb=0.2744, shaft_rear=0.2968, inlet_front=0.030, casing_front=0.070, nozzle_flange=0.297, end=0.389,
          mount=0.146)
# The supports of the examples were fitted, and their reference results computed, with the full sections at the steps of
# the profiles; a new rotor or casing has an angle of 30 deg.
FULL_SECTIONS = 90.0                              # StiffnessAngle [deg]
P4_D_BRG, P4_D_BULGE = 0.0118, 0.0192            # solid shaft at the bearings / between them [m]
P4_STEEL = (2.10e11, 0.30, 7850.0)
P4_STAINLESS = (1.93e11, 0.30, 7900.0)
P4_ALU = (7.0e10, 0.33, 2800.0)                   # inlet housing
P4_CASING = (0.148, 0.0006)                       # Do, wall
P4_NOZZLE = (0.092, 0.0005)
P4_INLET = (0.100, 0.0015)
P4_TUNNEL = (0.034, 0.030)
P4_COMP = dict(m=0.23, Ip=1.9e-4, It=1.2e-4, r_tip=0.0508, width=0.030)     # Al impeller (r_tip: exducer)
P4_TURB = dict(m=0.30, Ip=1.9e-4, It=1.0e-4, r_tip=0.044, width=0.010)      # Inconel 713C wheel
P4_STATOR = [("STARTER", 0.030, 0.55), ("HOOD", 0.080, 0.44), ("DIFF", 0.140, 0.45), ("BAND", 0.146, 0.10),
             ("COMB", 0.220, 0.40), ("FLANGE", 0.297, 0.15)]               # kg; Ip 0.5 m 0.05^2, It 0.25 m 0.05^2
P4_NGV = 0.20                                     # kg on the tunnel rear; Ip 0.5 m 0.04^2, It 0.25 m 0.04^2
P4_KB, P4_CB = 7.5e6, 50.0                        # bearing (in series with its housing), N/m, N s/m
P4_DIFF = dict(k=5.0e7, kt=2.0e4, c=20.0)         # tunnel front <-> casing (diffuser plate)
P4_NGVL = dict(k=1.0e7, kt=2.0e3, c=20.0)         # tunnel rear <-> casing (NGV ring)
P4_MOUNT = dict(k=2.0e7, kt=1.0e5, c=50.0)        # clamp band to a rigid support
P4_GRADE = 2.5                                    # ISO 1940 G2.5 at 98,000 rpm, split over the two wheels


def p400_rotor_mass():
    d1, d2 = P4_D_BRG, P4_D_BULGE
    L1 = P4["bulge_start"] - P4["shaft_front"]
    L2 = P4["bulge_end"] - P4["bulge_start"]
    L3 = P4["shaft_rear"] - P4["bulge_end"]
    m = P4_STEEL[2] * math.pi / 4 * (d1 * d1 * (L1 + L3) + d2 * d2 * L2)
    return m + P4_COMP["m"] + P4_TURB["m"]


def p400_unbalance_gmm():
    """ISO 1940 G2.5 at 98,000 rpm: U = m e, e = G / Omega [g mm], total of the rotor."""
    e = P4_GRADE * 1e-3 / (P400_RPM_MAX * math.pi / 30.0)
    return p400_rotor_mass() * e * 1e6


def build_p400(path=None, name="p400"):
    mm = lambda v: 1000.0 * v                                       # noqa: E731
    doc = F.example_document(name)
    cont = F.container(doc)
    cont.ModelName = "p400_design"
    cont.RpmMax = 100000.0
    cont.Notes = ("JetCat P400-PRO-class micro turbojet, rotor and stator (axial scale 1.70, supports "
                  "7.5e6 N/m). INFERRED internals: P100RX cross-section "
                  "(Wattenbarger & Rouser, AIAA 2025-98963) scaled to the public P400 envelope; not manufacturer data. "
                  "Idle 30,000 rpm, maximum 98,000 rpm (spec sheet).")
    # ---------------------------------------------------------- rotor: solid steel shaft + impeller + turbine
    rs = [(mm(P4["shaft_front"]), mm(P4["bulge_start"]), mm(P4_D_BRG / 2), 0.0),
          (mm(P4["bulge_start"]), mm(P4["bulge_end"]), mm(P4_D_BULGE / 2), 0.0),
          (mm(P4["bulge_end"]), mm(P4["shaft_rear"]), mm(P4_D_BRG / 2), 0.0)]
    body_r, _ = _body(doc, "ShaftBody", rs, "P400 shaft (sketch)")
    rot = F.make_rotor(doc, body_r, "ROT")
    rot.ElementLength, rot.CowperShear, rot.LumpMode, rot.StiffnessAngle = 5.0, True, "none", FULL_SECTIONS
    rot.MaterialName, rot.YoungsModulus, rot.PoissonRatio, rot.Density = "steel_p400", *P4_STEEL
    # ---------------------------------------------------------- shaft tunnel (bearing housing tube): stator beam
    ts = [(mm(P4["brg_front"]), mm(P4["brg_rear"]), mm(P4_TUNNEL[0] / 2), mm(P4_TUNNEL[1] / 2))]
    body_t, _ = _body(doc, "TunnelBody", ts, "P400 shaft tunnel (sketch)")
    tun = F.make_casing(doc, body_t, "TUN")
    tun.ElementLength, tun.ShearCoefficient, tun.LumpMode, tun.StiffnessAngle = 5.0, 0.9, "none", FULL_SECTIONS
    tun.MaterialName, tun.YoungsModulus, tun.PoissonRatio, tun.Density = "steel_p400", *P4_STEEL
    # ---------------------------------------------------------- casing: Al inlet housing, stainless casing, nozzle
    cs = [(mm(P4["inlet_front"]), mm(P4["casing_front"]), mm(P4_INLET[0] / 2), mm(P4_INLET[0] / 2 - P4_INLET[1])),
          (mm(P4["casing_front"]), mm(P4["nozzle_flange"]), mm(P4_CASING[0] / 2),
           mm(P4_CASING[0] / 2 - P4_CASING[1])),
          (mm(P4["nozzle_flange"]), mm(P4["end"]), mm(P4_NOZZLE[0] / 2), mm(P4_NOZZLE[0] / 2 - P4_NOZZLE[1]))]
    body_c, conns = _body(doc, "CasingBody", cs, "P400 casing and nozzle (sketch)")
    cas = F.make_casing(doc, body_c, "CAS")
    cas.ElementLength, cas.ShearCoefficient, cas.LumpMode, cas.StiffnessAngle = 10.0, 0.9, "none", FULL_SECTIONS
    cas.MaterialName, cas.YoungsModulus, cas.PoissonRatio, cas.Density = "stainless_p400", *P4_STAINLESS
    cas.MaterialZones = connector_zones(conns, P4_STAINLESS[0], P4_STAINLESS[1]) + [
        zone(mm(P4["inlet_front"]), mm(P4["casing_front"]), P4_ALU[0], P4_ALU[1], P4_ALU[2], "aluminium_inlet")]
    doc.recompute()
    # ---------------------------------------------------------- lumped masses
    F.make_disk(doc, rot, mm(P4["comp"]), "COMP", Mass=P4_COMP["m"], Ip=P4_COMP["Ip"], It=P4_COMP["It"],
                DrawRadius=mm(P4_COMP["r_tip"]), DrawWidth=mm(P4_COMP["width"]))
    F.make_disk(doc, rot, mm(P4["turb"]), "TURB", Mass=P4_TURB["m"], Ip=P4_TURB["Ip"], It=P4_TURB["It"],
                DrawRadius=mm(P4_TURB["r_tip"]), DrawWidth=mm(P4_TURB["width"]))
    F.make_disk(doc, tun, mm(P4["brg_rear"]), "NGV", Mass=P4_NGV, Ip=0.5 * P4_NGV * 0.04 ** 2,
                It=0.25 * P4_NGV * 0.04 ** 2, DrawRadius=60.0, DrawWidth=6.0)
    for n, x, m in P4_STATOR:
        F.make_disk(doc, cas, mm(x), n, Mass=m, Ip=0.5 * m * 0.05 ** 2, It=0.25 * m * 0.05 ** 2, DrawWidth=4.0,
                    DrawRadius=(mm(P4_INLET[0] / 2) if x < P4["casing_front"] else
                                mm(P4_NOZZLE[0] / 2) if x > P4["nozzle_flange"] else mm(P4_CASING[0] / 2)) + 4.0)
    # ---------------------------------------------------------- bearings (rotor -> tunnel), tunnel -> casing links
    for lab, x in (("B1", P4["brg_front"]), ("B2", P4["brg_rear"])):
        F.make_bearing_support(doc, rot, mm(x), lab, SupportType="Direct stiffness", StiffnessSource="Direct",
                               K=P4_KB, C=P4_CB, Kt=0.0, HubMass=0.0, Stator=tun)
    for lab, x, d in (("LDIF", P4["brg_front"], P4_DIFF), ("LNGV", P4["brg_rear"], P4_NGVL)):
        F.make_bearing_support(doc, tun, mm(x), lab, SupportType="Direct stiffness", StiffnessSource="Direct",
                               K=d["k"], Kt=d["kt"], C=d["c"], HubMass=0.0, Stator=cas)
    F.make_mount(doc, cas, mm(P4["mount"]), "MNT", K=P4_MOUNT["k"], Kt=P4_MOUNT["kt"], C=P4_MOUNT["c"])
    # ---------------------------------------------------------- unbalance (G2.5, half on each wheel), sensors
    u = 0.5 * p400_unbalance_gmm()
    F.make_unbalance(doc, rot, mm(P4["comp"]), "static_comp", U_gmm=u, Phase=0.0, Case="static")
    F.make_unbalance(doc, rot, mm(P4["turb"]), "static_turb", U_gmm=u, Phase=0.0, Case="static")
    F.make_unbalance(doc, rot, mm(P4["comp"]), "couple_comp", U_gmm=u, Phase=0.0, Case="couple")
    F.make_unbalance(doc, rot, mm(P4["turb"]), "couple_turb", U_gmm=u, Phase=180.0, Case="couple")
    F.make_sensor(doc, rot, mm(P4["comp"]), "PROX_COMP", Quantity="disp", DrawAngle=30.0)
    F.make_sensor(doc, rot, mm(P4["turb"]), "PROX_TURB", Quantity="disp", DrawAngle=30.0)
    F.make_sensor(doc, cas, mm(P4["mount"]), "ACC_BAND", Quantity="acc", DrawAngle=60.0)
    F.make_sensor(doc, cas, mm(0.080), "ACC_FRONT", Quantity="acc", DrawAngle=60.0)
    doc.recompute()
    _style(doc, {"CasingBody": ((0.75, 0.75, 0.78), 70), "TunnelBody": ((0.65, 0.55, 0.45), 40),
                 "ShaftBody": ((0.45, 0.62, 0.85), 0)})
    _style_labels(doc, [n for n, *_ in P4_STATOR], (0.55, 0.60, 0.70), 60)        # stator masses on the casing
    if path:
        doc.saveAs(path)
    return doc


# ============================================================================================ T700
IN = 0.0254
NG_DES, NP_DES = 44700.0, 20900.0                  # Ballin NASA TM-100991 Table A.1
PT_RATIO = NP_DES / NG_DES                         # PT speed per GG (reference) speed
T7_STEEL_PT = (2.07e11, 0.30, 7850.0)              # steel of the PT shaft
T7_STEEL = (2.00e11, 0.29, 7850.0)                 # steel of the GG front shaft
T7_TI = (1.10e11, 0.32, 4430.0)                    # Ti-6Al-4V
T7_IN = (1.85e11, 0.29, 8190.0)                    # Inconel 718 (hot E)
GG_DISK_MASS_FRACTION = 0.02                       # share of the mass of a disk block that stays in the shaft
# --- PT rotor, one shaft: outer diameter fitted on the first critical speed with a 5.0-mm wall
PT_L = 0.965
PT_OD, PT_WALL = 0.030296971935971632, 0.005
PT_KJ, PT_KTJ = 48361197.890270986, 1.0e8          # stage attachment joints (lateral fitted on N2; tilt stiff)
# --- PT rotor, shaft of two segments, stages on the shaft
PT2_OD, PT2_WALL = 0.029959516656795394, 0.003
PT2_END = (0.84, 0.013404907058732523, 0.002)      # x from, OD, wall of the end section
PT_DISK_SCALE = 0.1129848                          # stage inertias printed in in lbf s^2
PT_STAGES = [("T1", 34.6 * IN, 3.75, 0.31 * PT_DISK_SCALE, 0.16 * PT_DISK_SCALE, 0.150),
             ("T2", 36.0 * IN, 4.48, 0.42 * PT_DISK_SCALE, 0.27 * PT_DISK_SCALE, 0.160)]   # name, x, m, Ip, It, r_draw
PT_DISKS = [("OUT", 0.0, 0.245, 1e-4, 1e-4), ("TT1", 0.5 * IN, 0.1, 1e-6, 1e-6), ("TT2", 6 * IN, 0.05, 1e-6, 1e-6),
            ("TT3", 15 * IN, 0.05, 1e-6, 1e-6), ("TT4", 24 * IN, 0.05, 1e-6, 1e-6),
            ("TT5", 32 * IN, 0.05, 1e-6, 1e-6), ("TT6", PT_L, 0.1, 1e-6, 1e-6)]
# PT bearings (CR-159586 Fig. 2): No. 1 series K1 / K1', No. 2 and No. 5 squeeze-film bearings, No. 6
PT_BRG = [("P1 (No. 1)", 1.3 * IN, 1.0 / (1.0 / 7.26e7 + 1.0 / 8.75e7), None),
          ("P2 (No. 2, SFD)", 4.2 * IN, 4.4e6, "PT_B2"),
          ("P5 (No. 5, SFD)", 33.7 * IN, 7.88e6, "PT_B3"),
          ("P6 (No. 6)", 36.7 * IN, 1.42e7, None)]
# --- GG rotor (TM-2010-216094 Fig. 2, digitized): (x0, x1, ro, ri) [mm], material
GG_SECTIONS = [
    (136.016, 152.968, 20.538, 17.604, "st"), (152.968, 187.198, 21.516, 19.071, "st"),
    (187.198, 210.018, 22.82, 19.56, "st"), (210.018, 221.428, 25.428, 17.278, "st"),
    (221.428, 245.878, 29.34, 26.732, "ti"), (245.878, 270.328, 36.186, 33.578, "ti"),
    (270.328, 293.8, 47.596, 44.988, "ti"), (293.8, 335.528, 54.442, 51.834, "ti"),
    (335.528, 389.318, 55.42, 52.16, "ti"), (389.318, 420.288, 52.16, 49.226, "ti"),
    (420.288, 454.518, 47.27, 44.01, "ti"), (454.518, 473.426, 47.596, 44.988, "ti"),
    (473.426, 482.88, 62.592, 21.19, "ti_disk"), (482.88, 500.158, 48.9, 22.82, "ti_disk"),
    (500.158, 527.216, 29.34, 24.124, "in"), (527.216, 541.56, 29.34, 18.908, "in"),
    (541.56, 575.464, 29.34, 24.124, "in"), (575.464, 581.658, 29.34, 17.93, "in"),
    (581.658, 625.668, 24.124, 17.604, "in"), (625.668, 661.528, 25.102, 17.604, "in"),
    (661.528, 668.048, 34.556, 24.776, "in"), (668.048, 695.758, 36.512, 30.97, "in"),
    (695.758, 715.318, 62.592, 18.256, "in_disk"), (715.318, 750.2, 34.882, 30.644, "in"),
    (750.2, 769.76, 67.156, 18.256, "in_disk"), (769.76, 780.844, 51.182, 48.9, "in")]
# GG lumped masses (gg_fit.json lumps: front stub fitted, impeller assumed, stages solved from 21.9 kg and the
# 170-N rear-bearing load, radii of gyration scaled to J_GT): name, x [mm], m [kg], Ip, It [kg m^2], draw r [mm]
GG_LUMPS = [("FRONT", 166.008, 2.0682177008536593, 0.0007751371444351824, 0.0003875685722175912, 30.0),
            ("C1", 224.688, 0.5826716624427077, 0.0013648540491612716, 0.0006824270245806358, 62.0),
            ("C2", 265.438, 0.5826716624427077, 0.0016514733994851384, 0.0008257366997425692, 66.0),
            ("C3", 306.188, 0.5826716624427077, 0.0019653898307922307, 0.0009826949153961153, 72.0),
            ("C4", 346.938, 0.5826716624427077, 0.0019653898307922307, 0.0009826949153961153, 72.0),
            ("C5", 387.688, 0.5826716624427077, 0.0019653898307922307, 0.0009826949153961153, 72.0),
            ("IMP", 478.968, 5.0, 0.016865328773265003, 0.008432664386632501, 95.0),
            ("T1", 705.538, 4.188680943430389, 0.014128696247452667, 0.007064348123726334, 110.0),
            ("T2", 759.98, 4.188680943430389, 0.015086307882002237, 0.0075431539410011185, 115.0),
            ("REAR", 775.628, 0.2, 0.0003794698973984625, 0.00018973494869923126, 52.0)]
GG_BRG = [("G3 (No. 3, SFD)", 187.198, 11915308.991012054, "GG_B3"),
          ("G4 (No. 4, SFD)", 621.43, 8827235.544161217, "GG_B4")]
# squeeze-film dampers (sfd_coeffs.json): R, c [m]; land L 12.7 mm, MIL-PRF-23699 at 100 C (4.65e-3 Pa s)
SFD_L, SFD_MU = 0.0127, 4.65e-3
SFD = {"PT_B2": (0.030, 7.029614570231377e-05), "PT_B3": (0.040, 7.586845261832648e-05),
       "GG_B3": (0.035, 7.419853301353421e-05), "GG_B4": (0.040, 8.47983234440391e-05)}
# --- casing (engine_model.py): (x0 [in], x1 [in], Do [m], wall [m], material)
CAS_SECTIONS = [(-5.4, 20.0, 0.26, 0.0030, "ti"), (20.0, 40.6, 0.36, 0.0025, "in")]
CAS_LUMPS = [("CFF", 0.0, 45.0, 1.1520000000000001, 0.672), ("CAGB", 50.8, 35.0, 0.7875, 0.5104166666666666),
             ("CCC", 304.8, 12.0, 0.17279999999999998, 0.1264), ("CMF", 558.8, 22.0, 0.6358, 0.36483333333333334),
             ("CGT", 723.9, 12.0, 0.26999999999999996, 0.145),
             ("CPT", 863.6, 8.0, 0.23120000000000004, 0.12226666666666669),
             ("CEF", 977.9, 11.479677789575078, 0.3317626881187198, 0.17965695740684998)]   # remainder of 198.2 kg
# six pin-ended mount links (engine_model.py LINKS): name, plane x [in], attachment (y, z) [m], direction
X_MF, X_MA = 1.5 * IN, 38.5 * IN
K_LINK = {"v": 2.0e6, "l": 2.0e6, "a": 5.0e6}
C_LINK = 1000.0       # damping of a link [N s/m], assumed: 3 to 5 % of critical for the engine on its mounts
MOUNT_LINKS = [("F1 vertical", X_MF, (0.20, 0.0), "v", -60.0), ("F2 vertical", X_MF, (-0.20, 0.0), "v", -120.0),
               ("F3 lateral", X_MF, (0.20, 0.0), "l", 0.0), ("F4 axial", X_MF, (0.0, 0.20), "a", 90.0),
               ("A1 vertical", X_MA, (0.0, 0.18), "v", 90.0), ("A2 lateral", X_MA, (0.18, 0.0), "l", 0.0)]
# (the last entry is the direction of the drawn symbol only)
T7_GRADE = 2.5                                     # ISO 1940 G2.5 at the design speed of each spool


def gg_zones(conns):
    """material zones of the GG rotor (base material steel): connector rings, the 2 %-mass disk blocks, Ti, Inconel"""
    mats = {"st": T7_STEEL, "ti": T7_TI, "in": T7_IN}
    z = connector_zones(conns, T7_TI[0], T7_TI[1], "gg_connector")
    for x0, x1, ro, ri, kind in GG_SECTIONS:
        if kind.endswith("_disk"):
            E, nu, rho = mats[kind[:2]]
            z.append(zone(x0, x1, E, nu, GG_DISK_MASS_FRACTION * rho, "gg_%s_disk_block" % kind[:2]))
    ti = [s for s in GG_SECTIONS if s[4].startswith("ti")]
    inc = [s for s in GG_SECTIONS if s[4].startswith("in")]
    z.append(zone(ti[0][0], ti[-1][1], *T7_TI, "gg_titanium"))
    z.append(zone(inc[0][0], inc[-1][1], *T7_IN, "gg_inconel"))
    return z


def build_t700(path=None, name="t700", pt="phys", mounts="links", rotors="both"):
    """pt: 'phys' (shaft with one fitted diameter, stages on attachment joints) or 'twoseg'
    (shaft of two segments, stages on the shaft); mounts: 'links' (six mount links), 'clamped' (casing
    clamped at the two mount planes), 'ground' (rotors on ground bearings, no casing); rotors: 'both', 'gg', 'pt'."""
    mm = lambda v: 1000.0 * v                                       # noqa: E731
    doc = F.example_document(name)
    cont = F.container(doc)
    cont.ModelName = "t700_%s_%s" % (pt, mounts)
    cont.RpmMax = 1.1 * NG_DES
    cont.Notes = ("T700-GE-700-class turboshaft from public data with stated assumptions. "
                  "Reference speed = GG speed; the PT turns at NP/NG = %.6f (design NG 44,700, NP 20,900 rpm, Ballin "
                  "TM-100991). GG: TM-2010-216094 Fig. 2 digitized, supports fitted to its criticals. PT: CR-159586 "
                  "Fig. 2. Casing sections, static masses, mounts ASSUMED. Not manufacturer data." % PT_RATIO)
    with_cas = mounts != "ground"
    pt_rot = gg_rot = cas = None
    # ---------------------------------------------------------- PT rotor
    if rotors in ("both", "pt"):
        if pt == "phys":
            ps = [(0.0, mm(PT_L), mm(PT_OD / 2), mm(PT_OD / 2 - PT_WALL))]
        else:
            ps = [(0.0, mm(PT2_END[0]), mm(PT2_OD / 2), mm(PT2_OD / 2 - PT2_WALL)),
                  (mm(PT2_END[0]), mm(PT_L), mm(PT2_END[1] / 2), mm(PT2_END[1] / 2 - PT2_END[2]))]
        body_p, _ = _body(doc, "PTShaftBody", ps, "PT shaft (sketch)")
        pt_rot = F.make_rotor(doc, body_p, "PT")
        pt_rot.SpeedRatio = PT_RATIO
        pt_rot.ElementLength, pt_rot.CowperShear, pt_rot.LumpMode = 10.0, True, "none"
        pt_rot.StiffnessAngle = FULL_SECTIONS
        pt_rot.MaterialName, pt_rot.YoungsModulus, pt_rot.PoissonRatio, pt_rot.Density = "steel_pt", *T7_STEEL_PT
    # ---------------------------------------------------------- GG rotor
    if rotors in ("both", "gg"):
        body_g, conns = _body(doc, "GGRotorBody", [s[:4] for s in GG_SECTIONS], "GG rotor (sketch)")
        gg_rot = F.make_rotor(doc, body_g, "GG")
        gg_rot.SpeedRatio = 1.0
        gg_rot.ElementLength, gg_rot.CowperShear, gg_rot.LumpMode = 5.0, True, "none"
        gg_rot.StiffnessAngle = FULL_SECTIONS
        gg_rot.MaterialName, gg_rot.YoungsModulus, gg_rot.PoissonRatio, gg_rot.Density = "steel_gg", *T7_STEEL
        gg_rot.MaterialZones = gg_zones(conns)
    # ---------------------------------------------------------- casing
    if with_cas:
        cs = [(mm(a * IN), mm(b * IN), mm(Do / 2), mm(Do / 2 - t)) for a, b, Do, t, _ in CAS_SECTIONS]
        body_c, conns = _body(doc, "CasingBody", cs, "T700 casing (sketch)")
        cas = F.make_casing(doc, body_c, "CAS")
        cas.ElementLength, cas.ShearCoefficient, cas.LumpMode, cas.StiffnessAngle = 20.0, 0.5, "none", FULL_SECTIONS
        cas.MaterialName, cas.YoungsModulus, cas.PoissonRatio, cas.Density = "titanium_casing", *T7_TI
        cas.MaterialZones = connector_zones(conns, T7_IN[0], T7_IN[1], "casing_connector") + [
            zone(mm(CAS_SECTIONS[1][0] * IN), mm(CAS_SECTIONS[1][1] * IN), *T7_IN, "inconel_casing")]
    doc.recompute()
    # ---------------------------------------------------------- lumped masses
    if pt_rot is not None:
        for n, x, m, ip, it in PT_DISKS:
            F.make_disk(doc, pt_rot, mm(x), "PT_" + n, Mass=m, Ip=ip, It=it, DrawRadius=(22.0 if n == "OUT" else 0.0),
                        DrawWidth=(12.0 if n == "OUT" else 3.0))
        for n, x, m, ip, it, rd in PT_STAGES:
            kw = dict(AttachK=PT_KJ, AttachKt=PT_KTJ) if pt == "phys" else {}
            F.make_disk(doc, pt_rot, mm(x), "PT_" + n, Mass=m, Ip=ip, It=it, DrawRadius=mm(rd), DrawWidth=14.0, **kw)
    if gg_rot is not None:
        for n, x, m, ip, it, rd in GG_LUMPS:
            F.make_disk(doc, gg_rot, x, "GG_" + n, Mass=m, Ip=ip, It=it, DrawRadius=rd,
                        DrawWidth=(30.0 if n == "IMP" else 8.0))
    if cas is not None:
        for n, x, m, ip, it in CAS_LUMPS:
            ro = 130.0 if x < 508.0 else 180.0
            F.make_disk(doc, cas, x, n, Mass=m, Ip=ip, It=it, DrawRadius=ro + 6.0, DrawWidth=8.0)
    # ---------------------------------------------------------- bearings with squeeze-film dampers
    def bearing(rot, lab, x_mm, k, sfd):
        kw = dict(SupportType="Direct stiffness", StiffnessSource="Direct", K=k, Kt=0.0, C=0.0, HubMass=0.0,
                  Stator=cas)
        if sfd:
            R, c = SFD[sfd]
            kw.update(SFD=True, SFD_R=mm(R), SFD_L=mm(SFD_L), SFD_c=mm(c), SFD_mu=SFD_MU, SFD_eps=0.0,
                      SFD_Mode="replace C")
        b = F.make_bearing_support(doc, rot, x_mm, lab, **kw)
        if not with_cas:
            b.Stator = None
        return b
    if pt_rot is not None:
        for lab, x, k, sfd in PT_BRG:
            bearing(pt_rot, lab, mm(x), k, sfd)
    if gg_rot is not None:
        for lab, x, k, sfd in GG_BRG:
            bearing(gg_rot, lab, x, k, sfd)
    # ---------------------------------------------------------- mounts
    if mounts == "links":
        for lab, x, (y, z), kind, ang in MOUNT_LINKS:
            k = K_LINK[kind]
            y, z = kind == "l", kind == "v"
            F.make_mount(doc, cas, mm(x), lab, K=k * y, Kz=k * z, C=C_LINK * y, Cz=C_LINK * z, Kt=0.0, DrawAngle=ang)
    elif mounts == "clamped":
        for lab, x in (("MF clamp", X_MF), ("MA clamp", X_MA)):
            F.make_mount(doc, cas, mm(x), lab, K=1e11, Kt=1e9, C=0.0)
    # ---------------------------------------------------------- unbalance cases, sensors
    if gg_rot is not None:
        e = T7_GRADE * 1e-3 / (NG_DES * math.pi / 30.0)
        m_gg = 21.9                                                  # TM-2010-216094 Table 1
        F.make_unbalance(doc, gg_rot, GG_LUMPS[6][1], "gg_imp", U_gmm=0.5 * m_gg * e * 1e6, Phase=0.0, Case="gg")
        F.make_unbalance(doc, gg_rot, GG_LUMPS[8][1], "gg_turb", U_gmm=0.5 * m_gg * e * 1e6, Phase=0.0, Case="gg")
        F.make_sensor(doc, gg_rot, GG_LUMPS[6][1], "PROX_GG_IMP", Quantity="disp", DrawAngle=30.0)
        F.make_sensor(doc, gg_rot, GG_LUMPS[8][1], "PROX_GG_TURB", Quantity="disp", DrawAngle=30.0)
    if pt_rot is not None:
        e = T7_GRADE * 1e-3 / (NP_DES * math.pi / 30.0)
        m_pt = 11.89
        F.make_unbalance(doc, pt_rot, mm(PT_STAGES[0][1]), "pt_stage1", U_gmm=m_pt * e * 1e6, Phase=0.0, Case="pt")
        F.make_sensor(doc, pt_rot, mm(PT_STAGES[0][1]), "PROX_PT_T1", Quantity="disp", DrawAngle=150.0)
        F.make_sensor(doc, pt_rot, mm(0.010), "PROX_PT_OUT", Quantity="disp", DrawAngle=150.0)
    if cas is not None:
        for x in (X_MF, 0.5588, X_MA):
            F.make_sensor(doc, cas, mm(x), "ACC_C%03d" % round(1000 * x), Quantity="acc", DrawAngle=60.0)
    doc.recompute()
    _style(doc, {"CasingBody": ((0.75, 0.75, 0.78), 75), "GGRotorBody": ((0.85, 0.62, 0.35), 0),
                 "PTShaftBody": ((0.45, 0.62, 0.85), 0)})
    _style_labels(doc, [n for n, *_ in CAS_LUMPS], (0.55, 0.60, 0.70), 60)        # casing static masses
    if path:
        doc.saveAs(path)
    return doc


# ============================================================================================ drive trains
P4_ENGINE_FILE = "p400_inferred.gpe"                 # gaspath/data (INFERRED rows and maps, gaspath README section 12)
P4_WF_MAX = 1392.0 * 0.80e-3 / 60.0                  # kg/s, spec sheet full-load consumption at 0.80 kg/l
T7_ENGINE_FILE = "t700_ballin.gpe"                   # gaspath/data (Ballin NASA TM-100991 data, gaspath README section 11)
LBM_HR = 0.45359237 / 3600.0
T7_WF0 = 400.0 * LBM_HR                              # Ballin Fig. 9: 400 lb/hr before the step
T7_J_PT = 0.062 * 1.3558179483314004                 # Table A.1 J_PT [kg m^2]
T7_J_LOAD = 60.0 / (2.0 * math.pi * 0.534753) * 1.3558179483314004   # Duyar TM-105805 C1: rotor referred to the PT
PT_GJ = 7.96e10 * math.pi / 32.0 * (PT_OD ** 4 - (PT_OD - 2 * PT_WALL) ** 4)   # physical PT shaft (G of steel)
PT_TORSION_K = PT_GJ / (PT_STAGES[0][1] - 0.0)       # stage 1 (34.6 in) to the output spline (x = 0)


def _gaspath_file(name):
    """Engine file of an example, relative to the root folder of the package (locations.engine_file finds it)."""
    return "gaspath/data/" + name


def build_p400_engine(path=None, name="p400_engine"):
    """The P400 structural model with its gas path on the rotor: engine file p400_inferred.gpe at the turbine station
    (the flexible rotor is the spool), reaction torques into the casing at the clamp band, fuel 1,392 ml/min (full
    load). Analysis: RotorDyn > Multibody analysis, time run with the profile 'fuel cut'."""
    doc = build_p400(None, name)
    cont = O.first_of(doc, "RotorDynModel")
    cont.Notes = cont.Notes + (" Gas path: gaspath/data/p400_inferred.gpe (rows and maps INFERRED at the public design "
                               "point) at the turbine station; the flexible rotor is the spool, and the reaction "
                               "torques act on the casing at the band.")
    rot = O.first_of(doc, "Rotor")
    cas = next(o for o in O.rd_objects(doc, "Casing") if o.Label == "CAS")
    F.make_engine(doc, rot, "ENG", EngineFile=_gaspath_file(P4_ENGINE_FILE), TargetX=1000.0 * P4["turb"],
                  SpoolMode="node", SpoolInertia=3.8e-4, Casing=cas, CasingX=1000.0 * P4["mount"],
                  FuelMode="constant", Fuel=P4_WF_MAX, DrawX=180.0, DrawZ=-170.0, DrawLength=240.0, DrawDiameter=90.0)
    doc.recompute()
    if path:
        doc.saveAs(path)
    return doc


def build_t700_drivetrain(path=None, name="t700_drivetrain", fuel_mode="governor"):
    """T700 gas path (Ballin data, gas generator + free power turbine) driving a dynamometer through the PT shaft:
    GG spool internal (J_GT of the engine file, initial speed in balance at the start fuel), PT spool internal and
    coupled to the dynamometer by the torsional stiffness of the physical PT shaft (stage 1 to the output spline,
    PT_TORSION_K; the PT torsional mode about 42 Hz, as the source study), dynamometer inertia = Duyar's rotor inertia
    referred to the PT (TM-105805, C1 = 0.534753) and a quadratic load C w|w| that balances the start torque, fuel
    governor on the dynamometer speed (reference 20,900 rpm). fuel_mode 'constant': 400 lb/hr without the governor."""
    doc = F.example_document(name)
    cont = F.container(doc)
    cont.ModelName = "t700_drivetrain"
    cont.RpmMax = NP_DES
    cont.Notes = ("T700-GE-700 gas path (gaspath/data/t700_ballin.gpe: Ballin NASA TM-100991 component data, public; "
                  "two spools) driving a dynamometer through the PT shaft: PT spool internal with the torsional "
                  "stiffness of the physical PT shaft (%.0f N m/rad), dynamometer %.2f kg m^2 (Duyar TM-105805 C1), "
                  "quadratic load balancing the start torque; fuel governor on the dynamometer speed." %
                  (PT_TORSION_K, T7_J_LOAD))
    dyno = F.make_shaft(doc, 0.0, 0.0, 0.0, "DYNO", Mass=50.0, Ip=T7_J_LOAD, It=0.5 * T7_J_LOAD + 1.0,
                        Support="hinge", InitialSpeed="value", InitialRpm=NP_DES, DrawRadius=180.0, DrawLength=200.0)
    # PI on the dynamometer speed: plant ~ 7,350 N m per kg/s / (J_load s), crossover about 0.5 rad/s; anti-windup
    gov = F.make_governor(doc, dyno, "FUEL_GOV", Output="fuel", ReferenceRpm=NP_DES, Kp=1.6e-3, Ki=4.0e-4, Lag=0.05,
                          Offset=T7_WF0, Limits=True, LimitMode="absolute", LimitLow=125.0 * LBM_HR,
                          LimitHigh=900.0 * LBM_HR, LimitAt="output", AntiWindup=True, InitialOutputMode="value",
                          InitialOutput=T7_WF0, OffsetFromTrim=False)
    F.make_engine(doc, dyno, "ENG", EngineFile=_gaspath_file(T7_ENGINE_FILE), SpoolMode="internal", Ratio=1.0,
                  SpoolInertia=T7_J_PT, Coupling=True, QuillStiffness=PT_TORSION_K, QuillDamping=0.5,
                  QuillTwist="equilibrium at the start", InitialSpoolRpm=NP_DES, PowerSpool=2, OtherSpoolsRpm=[],
                  FuelMode=fuel_mode, Fuel=T7_WF0, Governor=gov, Dynamometer=True, DrawX=-700.0,
                  DrawLength=1000.0, DrawDiameter=400.0)
    doc.recompute()
    if path:
        doc.saveAs(path)
    return doc
