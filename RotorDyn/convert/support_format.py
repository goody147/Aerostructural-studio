# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""Support-element format ("rdstudio-support/1") written by the converter and read by the workbench.
numpy only.  See FORMAT.md for the field list.

Derived blocks added by `finish()`:
  K4_rdcore   4x4 in the order [v, w, tz, b] of the lateral model (v = uy, w = uz, tz = rz, b = dw/dx = -ry) at the
              reference point;
  link        values of an equivalent link without coupling terms: lateral 2x2 k and tilt 2x2 kt at the axial position
              x_c where the lateral-tilt coupling vanishes, the residual coupling there, and the lateral stiffness with
              the tilt left free.
"""
from __future__ import annotations

import json
from typing import Dict, Optional

import numpy as np

from .analytic import shift_reference, stiffness_centre_x, free_tilt_lateral

SCHEMA = "rdstudio-support/1"

# q6_sub = [uy, uz, ry, rz] = Q q_rd with q_rd = [v, w, tz, b]
_Q = np.array([[1.0, 0, 0, 0],
               [0, 1.0, 0, 0],
               [0, 0, 0, -1.0],
               [0, 0, 1.0, 0]])
_IX = [1, 2, 4, 5]


def lateral_block(K6) -> np.ndarray:
    """4x4 lateral-tilt block of a 6x6 in the order [v, w, tz, b]."""
    K6 = np.asarray(K6, float)
    return _Q.T @ K6[np.ix_(_IX, _IX)] @ _Q


def link_equivalent(K6) -> dict:
    """Equivalent link of a 6x6 about point O (x_O): moved to the center of stiffness x_c."""
    K6 = np.asarray(K6, float)
    a_y = K6[1, 5] / K6[1, 1]                  # y / rz coupling
    a_z = -K6[2, 4] / K6[2, 2]                 # z / ry coupling (rotation ry moves a point at +a by -a ry in z)
    a = 0.5 * (a_y + a_z)
    Kc = shift_reference(K6, [a, 0.0, 0.0])
    k = Kc[np.ix_([1, 2], [1, 2])]
    K4c = lateral_block(Kc)
    kt = K4c[2:4, 2:4]
    resid = max(abs(Kc[1, 5]), abs(Kc[2, 4])) / np.sqrt(Kc[1, 1] * Kc[5, 5])
    return dict(dx_centre_m=float(a), dx_centre_y_m=float(a_y), dx_centre_z_m=float(a_z),
                k=k.tolist(), kt=kt.tolist(), coupling_residual=float(resid),
                k_free_tilt=float(free_tilt_lateral(K6)), k_axial=float(K6[0, 0]), k_torsion=float(K6[3, 3]))


def finish(d: dict, default: Optional[str] = None) -> dict:
    """Add derived blocks to a converter result (in place) and return it."""
    d.setdefault("schema", SCHEMA)
    Ks = d["K"]
    default = default or ("rigid" if "rigid" in Ks else next(iter(Ks)))
    d["K_default"] = default
    x0 = d["reference_point_m"][0]
    d["K4_rdcore"] = {cp: lateral_block(K).tolist() for cp, K in Ks.items()}
    d["link"] = {}
    for cp, K in Ks.items():
        le = link_equivalent(K)
        le["x_centre_m"] = x0 + le["dx_centre_m"]
        d["link"][cp] = le
    d.setdefault("C", None)
    d.setdefault("loss_factor", None)
    return d


def validate(d: dict) -> list:
    """List of problems (empty if fine)."""
    p = []
    for key in ("schema", "kind", "reference_point_m", "K", "mass", "dofs"):
        if key not in d:
            p.append(key + " not given")
    if p:
        return p
    for cp, K in d["K"].items():
        K = np.asarray(K, float)
        if K.shape != (6, 6):
            p.append("K[%s] not 6x6" % cp)
            continue
        if np.abs(K - K.T).max() > 1e-6 * np.abs(K).max():
            p.append("K[%s] not symmetric" % cp)
        ev = np.linalg.eigvalsh(0.5 * (K + K.T))
        if ev.min() <= 0:
            p.append("K[%s] not positive definite (min eig %.3g)" % (cp, ev.min()))
    return p


LINK_MODES = ("4x4 at reference point", "centre of stiffness", "lateral at station")
_S_FLIP = np.diag([1.0, 1.0, -1.0, -1.0])        # mirror x -> -x: tz and b change sign


def link_arguments(d: dict, key: str, mode: str = "4x4 at reference point", ref_offset_m: float = 0.0,
                   flip: bool = False, kt_override=None) -> dict:
    """Stiffness of a link (k and kt, or k4) and its offset from a stored support result.

    mode '4x4 at reference point': the coupled 4x4 K4_rdcore[key] acting at the reference point O, reached by
         a rigid lever of length ref_offset_m (= x_O - x_station) from the link station (exact for a rigid
         bearing seat and a rigid hub);
    mode 'centre of stiffness': diagonal k, kt of link[key] acting at the centre of stiffness x_c (lever
         x_c - x_station); exact when the coupling residual at x_c is zero (symmetric supports);
    mode 'lateral at station': k, kt of link[key] at the station itself (an approximation).
    flip mirrors the support about its reference plane (x -> -x). kt_override replaces the tilt block of the
    diagonal modes (the user's direct tilt stiffness)."""
    le = d["link"][key]
    s = -1.0 if flip else 1.0
    if mode.startswith("4x4"):
        K4 = np.asarray(d["K4_rdcore"][key], float)
        if flip:
            K4 = _S_FLIP @ K4 @ _S_FLIP
        return dict(k4=K4.tolist(), offset=float(ref_offset_m))
    kt = le["kt"] if kt_override is None else kt_override
    if mode.startswith("centre"):
        # diagonal k, kt at x_c transferred to the station by rigid levers, written as a 4x4 at the station so that
        # the damper of the link (bearing / SFD) stays at the station
        a = float(ref_offset_m + s * le["dx_centre_m"])
        T = np.array([[1.0, 0, a, 0], [0, 1.0, 0, a], [0, 0, 1.0, 0], [0, 0, 0, 1.0]])
        kt2 = np.asarray(kt, float) * np.eye(2) if np.ndim(kt) == 0 else np.asarray(kt, float)
        D = np.zeros((4, 4))
        D[:2, :2] = np.asarray(le["k"], float)
        D[2:, 2:] = kt2
        return dict(k4=(T.T @ D @ T).tolist(), offset=0.0)
    if mode.startswith("lateral"):
        return dict(k=le["k"], kt=kt, offset=0.0)
    raise ValueError("unknown link mode %r (one of %s)" % (mode, ", ".join(LINK_MODES)))


def split_masses(d: dict, mode: str, x_inner_m: float, x_outer_m: float):
    """Support mass shared between the inner (bearing-side) and outer (casing-side) attachment.

    mode 'none'      -> None
    mode 'lumped'    -> everything on the outer side (hub): m, It about the outer point, Ip
    mode 'condensed' -> d['mass_condensed'] (Guyan mass of the inner interface from the FEM static shapes, outer
                        interface fixed) on the inner side, the remainder of m on the outer side; without a
                        condensed mass (analytic results) the lever rule on the centre of mass is used.
    Returns dict(inner=dict(m, It, Ip), outer=dict(m, It, Ip), method) in SI; x positions in the result frame.
    """
    if mode in (None, "", "none"):
        return None
    ms = d.get("mass") or {}
    m = float(ms.get("m_kg", 0.0))
    if m <= 0:
        return None
    J = np.asarray(ms.get("inertia_cg_kgm2", np.zeros((3, 3))), float)
    xg = float(ms.get("cg_m", [x_outer_m])[0])
    Ip = float(J[0, 0])
    It_cg = 0.5 * float(J[1, 1] + J[2, 2])
    if mode.startswith("lumped"):
        return dict(inner=dict(m=0.0, It=0.0, Ip=0.0),
                    outer=dict(m=m, It=It_cg + m * (xg - x_outer_m) ** 2, Ip=Ip), method="lumped on the outer side")
    mc = d.get("mass_condensed")
    if mc:
        mi = float(mc["m_inner"])
        Iti = float(mc.get("It_inner", 0.0))
        Ipi = float(mc.get("Ip_inner", 0.0))
        mo = max(m - mi, 0.0)
        frac = mo / m
        return dict(inner=dict(m=mi, It=Iti, Ip=Ipi),
                    outer=dict(m=mo, It=frac * (It_cg + m * (xg - x_outer_m) ** 2), Ip=frac * Ip),
                    method="condensed (Guyan, FEM static shapes)")
    L = x_outer_m - x_inner_m
    wi = 0.5 if abs(L) < 1e-12 else min(max((x_outer_m - xg) / L, 0.0), 1.0)
    return dict(inner=dict(m=wi * m, It=wi * It_cg, Ip=wi * Ip), outer=dict(m=(1 - wi) * m, It=(1 - wi) * It_cg,
                                                                          Ip=(1 - wi) * Ip),
                method="lever rule on the centre of mass (no condensed mass stored)")


def save(d: dict, path: str):
    with open(path, "w") as fh:
        json.dump(d, fh, indent=1)


def load(path: str) -> dict:
    with open(path) as fh:
        return json.load(fh)
