# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""Analytic (beam-theory) stiffness of support-structure templates.  numpy only, no FreeCAD.

Conventions: rotor axis = global x, lateral axes y and z, SI units.
Generalised dofs of a reference point O: q = [ux, uy, uz, rx, ry, rz] (translations, small rotations about the
global axes).  K6 is the 6x6 stiffness of the inner (bearing-side) interface, treated as a rigid ring attached to O,
with the outer (casing-side) interface fixed.

Method: a small 3-D frame FE.  Every rib / strut is a 2-node Timoshenko beam (12 dofs).  Rigid rings are rigid links
(u_s = u_m + theta_m x (x_s - x_m), theta_s = theta_m).  The model is condensed exactly (static condensation) to the
6 dofs of O.  For a set of N >= 3 equally spaced identical guided-guided ribs this reproduces the closed forms

    k_lat  = (N/2) (k_r + k_t),  k_r = 12 E I_r / (L^3 (1 + Phi_r)),  k_t = 12 E I_t / (L^3 (1 + Phi_t))

(I_r: bending with radial deflection, I_t: tangential deflection), which for a square rib b = h gives the
`rig.py` formula k = N E b h (b^2 + h^2) / (2 L^3) when Phi = 0 (Euler-Bernoulli).
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np


# ============================================================================================ section helpers
def rect_section(b: float, h: float, nu: float = 0.3) -> dict:
    """Rectangle, b along local y, h along local z.  Iy = b h^3/12 (bending about local y: deflection along z),
    Iz = h b^3/12 (deflection along y).  J by the Saint-Venant series approximation, kappa (Cowper) for shear."""
    a, c = max(b, h), min(b, h)
    beta = 1.0 / 3.0 - 0.21 * (c / a) * (1.0 - c ** 4 / (12.0 * a ** 4))
    kappa = 10.0 * (1.0 + nu) / (12.0 + 11.0 * nu)
    return dict(A=b * h, Iy=b * h ** 3 / 12.0, Iz=h * b ** 3 / 12.0, J=beta * a * c ** 3, kappa=kappa)


def skew(r: Sequence[float]) -> np.ndarray:
    x, y, z = r
    return np.array([[0.0, -z, y], [z, 0.0, -x], [-y, x, 0.0]])


def rigid_map(r: Sequence[float]) -> np.ndarray:
    """6x6 A with [u_s; th_s] = A [u_m; th_m] for a slave at offset r from the master (small rotations)."""
    A = np.eye(6)
    A[0:3, 3:6] = -skew(r)        # th x r = -r x th
    return A


# ============================================================================================ beam element
def beam_k_local(L, E, G, A, Iy, Iz, J, kappa=None, timoshenko=True) -> np.ndarray:
    """12x12 local stiffness, dofs per node [u, v, w, rx, ry, rz], x along the element."""
    if timoshenko and kappa:
        phy = 12.0 * E * Iz / (kappa * G * A * L * L)      # bending in x-y plane (v, rz)
        phz = 12.0 * E * Iy / (kappa * G * A * L * L)      # bending in x-z plane (w, ry)
    else:
        phy = phz = 0.0
    k = np.zeros((12, 12))
    ea, gj = E * A / L, G * J / L
    k[0, 0] = k[6, 6] = ea
    k[0, 6] = k[6, 0] = -ea
    k[3, 3] = k[9, 9] = gj
    k[3, 9] = k[9, 3] = -gj
    # x-y plane: v1 (1), rz1 (5), v2 (7), rz2 (11)
    c = E * Iz / (L ** 3 * (1 + phy))
    idx = [1, 5, 7, 11]
    m = np.array([[12, 6 * L, -12, 6 * L],
                  [6 * L, (4 + phy) * L * L, -6 * L, (2 - phy) * L * L],
                  [-12, -6 * L, 12, -6 * L],
                  [6 * L, (2 - phy) * L * L, -6 * L, (4 + phy) * L * L]]) * c
    for i in range(4):
        for j in range(4):
            k[idx[i], idx[j]] += m[i, j]
    # x-z plane: w1 (2), ry1 (4), w2 (8), ry2 (10)  (ry = -dw/dx)
    c = E * Iy / (L ** 3 * (1 + phz))
    idx = [2, 4, 8, 10]
    m = np.array([[12, -6 * L, -12, -6 * L],
                  [-6 * L, (4 + phz) * L * L, 6 * L, (2 - phz) * L * L],
                  [-12, 6 * L, 12, 6 * L],
                  [-6 * L, (2 - phz) * L * L, 6 * L, (4 + phz) * L * L]]) * c
    for i in range(4):
        for j in range(4):
            k[idx[i], idx[j]] += m[i, j]
    return k


def local_axes(p1, p2, yref) -> np.ndarray:
    """Rows = local x (p1->p2), y (from yref, orthogonalised), z."""
    ex = np.asarray(p2, float) - np.asarray(p1, float)
    L = np.linalg.norm(ex)
    ex /= L
    ey = np.asarray(yref, float) - np.dot(yref, ex) * ex
    ey /= np.linalg.norm(ey)
    ez = np.cross(ex, ey)
    return np.vstack([ex, ey, ez])


# ============================================================================================ frame model
@dataclass
class Frame:
    """Small 3-D frame: nodes, beams, rigid links, fixed nodes, one reference (master) node."""
    nodes: List[np.ndarray] = field(default_factory=list)
    beams: List[tuple] = field(default_factory=list)       # (n1, n2, sec dict, E, G, yref)
    links: Dict[int, int] = field(default_factory=dict)    # slave -> master (rigid)
    fixed: set = field(default_factory=set)

    def node(self, p) -> int:
        self.nodes.append(np.asarray(p, float))
        return len(self.nodes) - 1

    def beam(self, n1, n2, sec, E, G, yref):
        self.beams.append((n1, n2, sec, E, G, np.asarray(yref, float)))

    def assemble(self, timoshenko=True) -> np.ndarray:
        n = len(self.nodes)
        K = np.zeros((6 * n, 6 * n))
        for n1, n2, s, E, G, yref in self.beams:
            p1, p2 = self.nodes[n1], self.nodes[n2]
            L = float(np.linalg.norm(p2 - p1))
            kl = beam_k_local(L, E, G, s["A"], s["Iy"], s["Iz"], s["J"], s.get("kappa"), timoshenko)
            R = local_axes(p1, p2, yref)
            T = np.zeros((12, 12))
            for b in range(4):
                T[3 * b:3 * b + 3, 3 * b:3 * b + 3] = R
            kg = T.T @ kl @ T
            ix = list(range(6 * n1, 6 * n1 + 6)) + list(range(6 * n2, 6 * n2 + 6))
            K[np.ix_(ix, ix)] += kg
        return K

    def condense(self, ref: int, timoshenko=True) -> np.ndarray:
        """6x6 stiffness at node `ref` after rigid links, fixed nodes and static condensation of all other dofs."""
        K = self.assemble(timoshenko)
        n = len(self.nodes)
        # independent dofs: every node that is neither fixed nor a slave
        indep = [i for i in range(n) if i not in self.fixed and i not in self.links]
        col = {i: 6 * k for k, i in enumerate(indep)}
        T = np.zeros((6 * n, 6 * len(indep)))
        for i in range(n):
            if i in self.fixed:
                continue
            if i in self.links:
                m = self.links[i]
                if m in self.fixed:
                    continue
                A = rigid_map(self.nodes[i] - self.nodes[m])
                T[6 * i:6 * i + 6, col[m]:col[m] + 6] = A
            else:
                T[6 * i:6 * i + 6, col[i]:col[i] + 6] = np.eye(6)
        Kr = T.T @ K @ T
        m = list(range(col[ref], col[ref] + 6))
        s = [j for j in range(Kr.shape[0]) if j not in m]
        if not s:
            return Kr
        Kss = Kr[np.ix_(s, s)]
        Ksm = Kr[np.ix_(s, m)]
        return Kr[np.ix_(m, m)] - Ksm.T @ np.linalg.solve(Kss, Ksm)


# ============================================================================================ templates
def cage_frame(n_ribs, rib_b, rib_h, rib_L, r_rib, E, nu, x_rib0=0.0, x_ref=None, phi0=0.0) -> Tuple[Frame, int]:
    """Squirrel cage with rigid end rings: N ribs (tangential width rib_b, radial thickness rib_h, free length
    rib_L) at pitch radius r_rib between x_rib0 (inner, bearing-side ring) and x_rib0 + rib_L (outer ring, fixed).
    Reference point on the axis at x_ref (default: inner rib ends)."""
    G = E / (2 * (1 + nu))
    fr = Frame()
    xr = x_rib0 if x_ref is None else x_ref
    ref = fr.node([xr, 0.0, 0.0])
    sec = rect_section(rib_h, rib_b, nu)      # local y = radial (dimension rib_h), local z = tangential (rib_b)
    # rect_section(b=radial, h=tangential): Iz = h b^3/12 = rib_b rib_h^3/12 -> deflection along local y = radial
    for i in range(n_ribs):
        ph = phi0 + 2 * math.pi * i / n_ribs
        er = np.array([0.0, math.cos(ph), math.sin(ph)])
        a = fr.node(np.array([x_rib0, 0, 0]) + r_rib * er)
        b = fr.node(np.array([x_rib0 + rib_L, 0, 0]) + r_rib * er)
        fr.beam(a, b, sec, E, G, er)
        fr.links[a] = ref
        fr.fixed.add(b)
    return fr, ref


def cage_closed_form(n_ribs, rib_b, rib_h, rib_L, E, nu=0.3, timoshenko=False) -> float:
    """Lateral stiffness of N >= 3 guided-guided ribs (rigid rings), N/2 (k_r + k_t)."""
    G = E / (2 * (1 + nu))
    kap = 10 * (1 + nu) / (12 + 11 * nu)
    A = rib_b * rib_h
    I_r = rib_b * rib_h ** 3 / 12.0
    I_t = rib_h * rib_b ** 3 / 12.0
    ph_r = 12 * E * I_r / (kap * G * A * rib_L ** 2) if timoshenko else 0.0
    ph_t = 12 * E * I_t / (kap * G * A * rib_L ** 2) if timoshenko else 0.0
    return n_ribs / 2.0 * 12 * E / rib_L ** 3 * (I_r / (1 + ph_r) + I_t / (1 + ph_t))


def strut_frame_rigid(n_struts, r_hub, r_out, E, nu, segments, x0=0.0, phi0=0.0) -> Tuple[Frame, int]:
    """Radial struts between a rigid hub ring (radius r_hub) and a rigid, fixed outer ring (radius r_out), all in
    the plane x = x0.  `segments` = [(length_fraction, w_axial, t_tangential), ...] along the strut from hub to
    outer ring (a necked gauge section is one segment).  Reference point at the hub centre."""
    G = E / (2 * (1 + nu))
    fr = Frame()
    ref = fr.node([x0, 0.0, 0.0])
    tot = sum(s[0] for s in segments)
    Ls = r_out - r_hub
    for i in range(n_struts):
        ph = phi0 + 2 * math.pi * i / n_struts
        er = np.array([0.0, math.cos(ph), math.sin(ph)])
        prev = fr.node(np.array([x0, 0, 0]) + r_hub * er)
        fr.links[prev] = ref
        r = r_hub
        for frac, w_ax, t_tg in segments:
            r += Ls * frac / tot
            nxt = fr.node(np.array([x0, 0, 0]) + r * er)
            # local y = axial (x) direction: dimension w_ax; local z = tangential: t_tg
            sec = rect_section(w_ax, t_tg, nu)
            fr.beam(prev, nxt, sec, E, G, [1.0, 0.0, 0.0])
            prev = nxt
        fr.fixed.add(prev)
    return fr, ref


def strut_axial_stiffness(r_hub, r_out, E, segments) -> float:
    """Series axial stiffness EA/L of one stepped strut."""
    tot = sum(s[0] for s in segments)
    Ls = r_out - r_hub
    c = sum(Ls * f / tot / (E * w * t) for f, w, t in segments)
    return 1.0 / c


def strut_frame_flexring(n_struts, r_hub, r_ring, E, nu, segments, ring_w, ring_t, n_ring=144,
                         phi0=0.0, load_dir=0.0) -> dict:
    """Lateral compliance of a strut frame whose outer ring (centroid radius r_ring, axial width ring_w, radial
    thickness ring_t) is flexible and supported by the casing through the classical shear flow of a thin tube in
    bending, q(theta) = F sin(theta - load_dir) / (pi r_ring) (tangential, self-equilibrated with the hub force F).
    The struts end at the ring centroid (radial offset neglected).  Returns k_eff [N/m] for a hub force in the
    direction load_dir (angle in the y-z plane from +y), computed from the work-conjugate compliance
    (F . u_hub - sum q ds . u_ring) / F^2, which does not depend on the rigid-body motion of the free system."""
    G = E / (2 * (1 + nu))
    fr = Frame()
    hub = fr.node([0.0, 0.0, 0.0])
    ring_nodes = []
    for j in range(n_ring):
        th = 2 * math.pi * j / n_ring
        ring_nodes.append(fr.node([0.0, r_ring * math.cos(th), r_ring * math.sin(th)]))
    rsec = rect_section(ring_w, ring_t, nu)    # local y = axial (width), local z = radial (thickness)
    for j in range(n_ring):
        a, b = ring_nodes[j], ring_nodes[(j + 1) % n_ring]
        fr.beam(a, b, rsec, E, G, [1.0, 0.0, 0.0])
    tot = sum(s[0] for s in segments)
    Ls = r_ring - r_hub
    for i in range(n_struts):
        ph = phi0 + 2 * math.pi * i / n_struts
        jr = int(round(ph / (2 * math.pi) * n_ring)) % n_ring
        er = np.array([0.0, math.cos(2 * math.pi * jr / n_ring), math.sin(2 * math.pi * jr / n_ring)])
        prev = fr.node(r_hub * er)
        fr.links[prev] = hub
        r = r_hub
        for k, (frac, w_ax, t_tg) in enumerate(segments):
            r += Ls * frac / tot
            if k == len(segments) - 1:
                nxt = ring_nodes[jr]
            else:
                nxt = fr.node(r * er)
            fr.beam(prev, nxt, rect_section(w_ax, t_tg, nu), E, G, [1.0, 0.0, 0.0])
            prev = nxt
    K = fr.assemble(True)
    n = len(fr.nodes)
    # rigid links (strut hub ends -> hub)
    indep = [i for i in range(n) if i not in fr.links]
    col = {i: 6 * k for k, i in enumerate(indep)}
    T = np.zeros((6 * n, 6 * len(indep)))
    for i in range(n):
        if i in fr.links:
            m = fr.links[i]
            T[6 * i:6 * i + 6, col[m]:col[m] + 6] = rigid_map(fr.nodes[i] - fr.nodes[m])
        else:
            T[6 * i:6 * i + 6, col[i]:col[i] + 6] = np.eye(6)
    Kr = T.T @ K @ T
    f = np.zeros(Kr.shape[0])
    d = np.array([0.0, math.cos(load_dir), math.sin(load_dir)])
    f[col[hub]:col[hub] + 3] = d                     # unit hub force
    ds = 2 * math.pi * r_ring / n_ring
    for j, nj in enumerate(ring_nodes):
        th = 2 * math.pi * j / n_ring
        et = np.array([0.0, -math.sin(th), math.cos(th)])
        q = math.sin(th - load_dir) / (math.pi * r_ring)    # reaction shear flow on the ring
        # sum over the ring of q ds e_t = -d (the casing holds the ring against the hub force)
        f[col[nj]:col[nj] + 3] += q * ds * et
    # check self-equilibrium (force) and fix the out-of-plane / rigid modes with a pseudo-inverse
    u = np.linalg.lstsq(Kr, f, rcond=None)[0]
    c = float(f @ u)
    tot_force = np.zeros(3)
    for i in indep:
        tot_force += f[col[i]:col[i] + 3]
    return dict(k_eff=1.0 / c, compliance=c, residual_force=float(np.linalg.norm(tot_force)))


def tube_clamped_lateral(R_mean, t, E, nu, half_length) -> float:
    """Lateral stiffness at the middle of a thin tube clamped at both ends (span 2a, central load), bending + shear:
    delta = F (2a)^3 / (192 E I) + F (2a) / (4 kappa G A), kappa = 0.5 (thin tube)."""
    I = math.pi * R_mean ** 3 * t
    A = 2 * math.pi * R_mean * t
    G = E / (2 * (1 + nu))
    span = 2 * half_length
    c = span ** 3 / (192 * E * I) + span / (4 * 0.5 * G * A)
    return 1.0 / c


# ============================================================================================ utilities
def lateral_block(K6: np.ndarray) -> np.ndarray:
    """4x4 [uy, uz, ry, rz] block of a 6x6 [ux, uy, uz, rx, ry, rz] matrix."""
    ix = [1, 2, 4, 5]
    return K6[np.ix_(ix, ix)]


def shift_reference(K6: np.ndarray, dr: Sequence[float]) -> np.ndarray:
    """K6 about a new reference point O' = O + dr (same rigid interface): q_O = A q_O' with A = rigid_map(-dr)."""
    A = rigid_map(-np.asarray(dr, float))
    return A.T @ K6 @ A


def stiffness_centre_x(K6: np.ndarray) -> float:
    """Axial offset a from O where the y-translation / z-rotation coupling vanishes:
    with O = O' - a e_x, u_y(O) = u_y(O') - a rz, so K'_{y,rz}(a) = K_{y,rz} - a K_yy = 0."""
    return K6[1, 5] / K6[1, 1]


def free_tilt_lateral(K6: np.ndarray) -> float:
    """Lateral stiffness at O with the tilt free (bearing hub free to rotate): k_yy - k_y,rz^2 / k_rz,rz."""
    return K6[1, 1] - K6[1, 5] ** 2 / K6[5, 5]
