# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""Test model of the package: a scaled rig with the three-point support of an F404-type low-pressure rotor, built
from sketches as a RotorDyn document.

The values are the constants of the author's rig study.  The bearing supports
have squirrel-cage templates whose rib length is chosen so that the closed-form guided-rib stiffness
N E b h (b^2 + h^2) / (2 L^3) equals the rig value K_B (12 ribs 1.9 x 1.9 mm, pitch radius 24.5 mm, steel); the
analysis uses the rig value directly (StiffnessSource = Direct) so that the example reproduces the study.
The strut frames are direct stiffness with the rig values K_S = 8 / 12 / 8 MN/m.  Plausible strut geometries of this
frame give 57-129 MN/m, far above the assumed 8 MN/m; the model uses the rig value to reproduce the study, not because
a geometry supports it.

    from rdgui import example_f404
    doc = example_f404.build_document("f404_3pt.FCStd")
"""
from __future__ import annotations

import math

import FreeCAD as App

from . import factory as F
from . import objects as O
from .sketchprofile import make_revolved_body, tube_with_steps

# ------------------------------------------------------------------ constants of the rig (SI)
E_ST, RHO_ST, NU_ST = 2.06e11, 7850.0, 0.30
E_AL, RHO_AL, NU_AL = 7.0e10, 2700.0, 0.33
L_SH = 1.00
D_SH, DI_SH = 0.036, 0.026
X_B = (0.04, 0.30, 0.92)
DISKS = (("FAN1", 0.11, 0.085, 0.022), ("FAN2", 0.20, 0.080, 0.022), ("LPT", 0.82, 0.080, 0.026))
K_B = (1.0e6, 2.0e6, 1.0e6)
C_B = (600.0, 600.0, 600.0)
K_S = (8.0e6, 1.2e7, 8.0e6)
ETA_S, F_REF_S = 0.02, 150.0
KT_S = (2.0e4, 4.0e4, 2.0e4)
M_HUB = (1.2, 2.0, 1.6)
R_HUB = 0.05
L_CAS = 1.00
DO_CAS, T_CAS = 0.300, 0.006
X_M = (0.30, 0.92)
M_RING = (1.5, 2.0, 1.8)
M_FITTING = 0.6
K_M, C_M = 4.5e6, 150.0
RPM_MAX = 12000.0
U_FAN = U_LPT = 2.0e-5
ACC_CAS_X = (0.04, 0.17, 0.30, 0.61, 0.92)
M_ACC = 0.03
KAPPA = 0.9

# squirrel-cage template (cage of the rig) and the rib length that gives K_B in the closed form
CAGE_N, CAGE_B, CAGE_H, CAGE_R = 12, 1.9, 1.9, 24.5          # mm


def cage_rib_length_mm(k):
    """Free rib length [mm] of the guided-rib closed form N E b h (b^2 + h^2) / (2 L^3) = k."""
    b, h = CAGE_B * 1e-3, CAGE_H * 1e-3
    return 1e3 * (CAGE_N * E_ST * b * h * (b * b + h * h) / (2.0 * k)) ** (1.0 / 3.0)


def mm(v):
    return 1000.0 * v


def shaft_points_mm():
    ro, ri = mm(D_SH / 2), mm(DI_SH / 2)
    outer = [(0.0, ro)]
    for _, x, rd, h in DISKS:
        outer += [(mm(x - h / 2), ro), (mm(x - h / 2), mm(rd)), (mm(x + h / 2), mm(rd)), (mm(x + h / 2), ro)]
    outer.append((mm(L_SH), ro))
    return tube_with_steps(outer, ri, 0.0, mm(L_SH))


def casing_points_mm():
    ro = mm(DO_CAS / 2)
    return tube_with_steps([(0.0, ro), (mm(L_CAS), ro)], ro - mm(T_CAS), 0.0, mm(L_CAS))


def build_document(path=None, name="f404_3pt"):
    doc = F.example_document(name)
    cont = F.container(doc)
    cont.ModelName = "f404_3pt_rig"
    cont.RpmMax = RPM_MAX
    cont.Notes = ("Scaled rig with the three-point support of an F404-type low-pressure rotor (author's rig study). "
                  "Strut frames: rig value K_S; plausible strut geometries give 57-129 MN/m (converter study).")
    # ---------------------------------------------------------- rotor and casing from sketches
    body_r, sk_r, rev_r = make_revolved_body(doc, "ShaftBody", shaft_points_mm(), "Shaft (sketch)")
    body_c, sk_c, rev_c = make_revolved_body(doc, "CasingBody", casing_points_mm(), "Casing (sketch)")
    rot = F.make_rotor(doc, body_r, "ROT")
    rot.ElementLength = 12.5
    rot.ShearCoefficient = KAPPA
    rot.LumpMode = "auto"
    rot.StiffnessAngle = 90.0                       # full sections at the steps, as in the reference model
    rot.FeatureNames = [d[0] for d in DISKS]
    rot.MaterialName, rot.YoungsModulus, rot.PoissonRatio, rot.Density = "steel", E_ST, NU_ST, RHO_ST
    cas = F.make_casing(doc, body_c, "CAS")
    cas.ElementLength = 25.0
    cas.StiffnessAngle = 90.0
    cas.ShearCoefficient = KAPPA
    cas.LumpMode = "none"
    cas.MaterialName, cas.YoungsModulus, cas.PoissonRatio, cas.Density = "aluminium", E_AL, NU_AL, RHO_AL
    doc.recompute()
    # ---------------------------------------------------------- bearing supports (cage templates) + strut frames
    sups = []
    for i, x in enumerate(X_B):
        ip = 0.5 * M_HUB[i] * R_HUB ** 2
        bs = F.make_bearing_support(doc, rot, mm(x), "B%d" % (i + 1), SupportType="Squirrel cage template",
                                    StiffnessSource="Direct", K=K_B[i], C=C_B[i], Kt=0.0, HubName="H%d" % (i + 1),
                                    HubMass=M_HUB[i], HubIp=ip, HubIt=0.5 * ip, HubDrawRadius=mm(R_HUB),
                                    Flip=(i == 2))
        bs.Cage_NRibs, bs.Cage_RibWidth, bs.Cage_RibThickness, bs.Cage_PitchRadius = CAGE_N, CAGE_B, CAGE_H, CAGE_R
        bs.Cage_RibLength = round(cage_rib_length_mm(K_B[i]), 3)
        sups.append(bs)
    for i, bs in enumerate(sups):
        F.make_strut_frame(doc, bs, "S%d" % (i + 1), SupportType="Direct stiffness", StiffnessSource="Direct",
                           K=K_S[i], Kt=KT_S[i], DampingMode="Loss factor", LossFactor=ETA_S, RefFrequency=F_REF_S)
    # ---------------------------------------------------------- mounts
    for k, x in enumerate(X_M):
        F.make_mount(doc, cas, mm(x), "M%d" % (k + 1), K=K_M, C=C_M)
    # ---------------------------------------------------------- casing rings, mount fittings, accelerometer masses
    for i, x in enumerate(X_B):
        ip = M_RING[i] * (DO_CAS / 2) ** 2
        F.make_disk(doc, cas, mm(x), "R%d" % (i + 1), Mass=M_RING[i], It=0.5 * ip, Ip=ip, DrawWidth=10.0)
    for k, x in enumerate(X_M):
        ip = M_FITTING * (DO_CAS / 2) ** 2
        F.make_disk(doc, cas, mm(x), "K%d" % (k + 1), Mass=M_FITTING, It=0.5 * ip, Ip=ip, DrawWidth=16.0,
                    DrawRadius=mm(DO_CAS / 2) + 12.0)
    for x in ACC_CAS_X:
        F.make_disk(doc, cas, mm(x), "A%02d" % round(100 * x), Mass=M_ACC, It=1e-6, Ip=1e-6, DrawWidth=4.0,
                    DrawRadius=mm(DO_CAS / 2) + 5.0)
    # ---------------------------------------------------------- unbalances and sensors
    F.make_unbalance(doc, rot, mm(DISKS[0][1]), "fan", U_gmm=U_FAN * 1e6, Phase=0.0, Case="fan")
    F.make_unbalance(doc, rot, mm(DISKS[2][1]), "lpt", U_gmm=U_LPT * 1e6, Phase=0.0, Case="lpt")
    for x in ACC_CAS_X:
        F.make_sensor(doc, cas, mm(x), "ACC_C%02d" % round(100 * x), Quantity="acc", DrawAngle=60.0)
    for i, bs in enumerate(sups):
        F.make_sensor(doc, bs, 0.0, "ACC_H%d" % (i + 1), Quantity="acc", DrawAngle=120.0)
    F.make_sensor(doc, rot, mm(DISKS[0][1]), "PROX_FAN1", Quantity="disp", DrawAngle=30.0)
    F.make_sensor(doc, rot, mm(DISKS[2][1]), "PROX_LPT", Quantity="disp", DrawAngle=30.0)
    doc.recompute()
    if App.GuiUp:
        style_view(doc)
    if path:
        doc.saveAs(path)
    return doc



# ------------------------------------------------------------------ variant: support #3 = cage-less nonlinear SFD
# Case C of the rig study: no centering cage at
# #3, SFD alone (R 28 mm, L 12 mm, c 0.15 mm, mu 0.025 Pa s, short bearing, pi film) with a bore contact of
# 1e7 N/m.  Linear analyses use the centered-orbit damping
# pi mu R L^3 / (2 c^3) = 563 N s/m (SFD_Mode 'replace C'), which the study found inadequate for a damper whose
# journal rests on the bore; the panels warn about it.
SFD3_R, SFD3_L, SFD3_C, SFD3_MU = 28.0, 12.0, 0.15, 0.025      # mm, mm, mm, Pa s
SFD3_KC = 1.0e7
U_LPT3 = 3 * U_LPT                                                # 60 g mm: case C_lpt3_kc7 of the study


def build_sfd_variant(path=None, name="f404_3pt_sfd"):
    """The f404 example with support #3 replaced by the cage-less nonlinear SFD (case C), an unbalance case 'lpt3'
    (60 g mm on the LPT disk) and a displacement probe P3 on the rotor at #3."""
    doc = build_document(None, name)
    b3 = doc.getObject("BearingSupport002")
    if b3 is None or b3.Label != "B3":
        b3 = next(o for o in doc.Objects if O.rd_type(o) == "BearingSupport" and o.Label == "B3")
    b3.SupportType = "Direct stiffness"
    b3.StiffnessSource = "Direct"
    b3.K, b3.Kt, b3.C, b3.Ct = 0.0, 0.0, 0.0, 0.0
    b3.SFD = True
    b3.SFD_R, b3.SFD_L, b3.SFD_c, b3.SFD_mu, b3.SFD_eps = SFD3_R, SFD3_L, SFD3_C, SFD3_MU, 0.0
    b3.SFD_Mode = "replace C"
    b3.SFD_Nonlinear = True
    b3.SFD_ContactK = SFD3_KC
    rot = O.first_of(doc, "Rotor")
    F.make_unbalance(doc, rot, mm(DISKS[2][1]), "lpt3", U_gmm=U_LPT3 * 1e6, Phase=0.0, Case="lpt3")
    F.make_sensor(doc, rot, mm(X_B[2]), "P3", Quantity="disp", DrawAngle=30.0)
    cont = F.container(doc)
    cont.ModelName = "f404_3pt_rig_sfd3C"
    cont.Notes = cont.Notes + (" Variant: support #3 without a centring cage, nonlinear SFD in the run-up "
                               "(case C of the rig study, contact 1e7 N/m); unbalance case lpt3 = 60 g mm on LPT.")
    doc.recompute()
    if path:
        doc.saveAs(path)
    return doc


def style_view(doc):
    """Casing transparent, sketches hidden."""
    for o in doc.Objects:
        vo = getattr(o, "ViewObject", None)
        if vo is None:
            continue
        if o.Name.startswith("CasingBody"):
            try:
                vo.Transparency = 75
                vo.ShapeColor = (0.75, 0.75, 0.78)
            except Exception:
                pass
        if o.Name.startswith("ShaftBody"):
            try:
                vo.ShapeColor = (0.45, 0.62, 0.85)
            except Exception:
                pass
