# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
#
# ref_propeller_bem.py - reference blade-element / momentum solution of a propeller in axial flight for the
# aerodynamic tests of the multibody core (t_aero), a separate implementation in Python.
#
# Propeller: tests/data/mq9_prop_v2 (3 blades, R = 1.4 m, inferred data, see its NOTICE). Rigid blades; stations are
# the Gauss points of 4 equal blade elements, each split into 3 portions [-1, -1/sqrt 3], [-1/sqrt 3, 1/sqrt 3],
# [1/sqrt 3, 1] with 2 Gauss points per portion (24 stations per blade). The section table of a station is the table
# of the t/c at the centre of its band (8 equal bands between the root and the tip radius); the tables of the family
# (t/c 6, 9, 12, 15, 21 %) are interpolated entry by entry, linearly in t/c. Table lookup: Mach number first (|M|,
# linear, held at the ends), then the angle of attack in degrees wrapped to [-180, 180) (numpy.interp).
#
# Inflow models (vi: axial induced velocity, positive against the thrust; vt: swirl velocity in the direction of
# rotation; phi = atan2(V + vi, Omega r - vt); W = |(V + vi, Omega r - vt)|; F the Prandtl tip factor):
#   annulus  per station, dT = 4 pi r rho (V + vi) vi F and dQ = 4 pi r^2 rho (V + vi) vt F (all blades, per unit
#            radius), solved for phi between two values with residuals of opposite sign; the Mach number of the section
#            loads is iterated to convergence (60 passes) inside the residual
#   uniform  T = 2 rho pi R^2 vi |V + vi| over the disc (no swirl)
#   none     vi = vt = 0
# Flight point: 25,000 ft ISA, 160 KEAS; the three operating points of the MQ-9A-class turboprop (trim at 1,591 rpm,
# and two windmilling points).
#
# Other air speeds (cases with an air speed of their own: static thrust, 1 and 5 m/s, negative pitch in still air, and
# air from behind the disk with thrust against and along the motion): with the direction phi of the air as the unknown,
# the swirl equation dQ = 4 pi r^2 rho |V + vi| vt F gives the relative speed, and phi is the root of the axial
# equation dT = 4 pi r rho F g(vi), where g = vi |V + vi|, but -V^2/4 - (vi + V/2)^2 for V > 0 and vi < -V/2. The
# root is searched on both sides of phi = 0, which is a solution without throughflow whose air turns with the blades,
# and the one with the smallest |vi| is taken.
#
# Output (tests/ref_propeller_bem.txt): the blade sections and geometry of the propeller file, a table-lookup sample
# (t/c, alpha, Mach, cl, cd, cm) and, for every case, the total thrust and torque and the station values.
#
#   python ref_propeller_bem.py [output file]
import json
import math
import os
import sys

import numpy as np
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data", "mq9_prop_v2")
D13 = 1.0 / math.sqrt(3.0)
RHO, A_SOUND, V = 0.5489454393872284, 309.6695361252056, 122.9593454785688
CASES = [("trim", 1591.0, 38.374), ("hold", 1092.5837218025895, 38.37), ("govern", 1440.5871667510025, 18.52)]
LOW = [("static", 1591.0, 15.0, 0.0), ("roll", 1591.0, 20.0, 1.0), ("taxi", 1100.0, 25.0, 5.0),
       ("reverse", 1591.0, -8.0, 0.0), ("back", 1591.0, -8.0, -10.0), ("descent", 1591.0, -8.0, -40.0)]
MACH_PASSES = 60


def read_c81(path):
    with open(path) as f:
        lines = [ln for ln in f.read().splitlines() if ln.strip()]
    if lines[0].upper().startswith("# FREE FORMAT"):
        lines = lines[1:]
    title, dims = lines[0].split(";")
    nml, nal, nmd, nad, nmm, nam = (int(v) for v in dims.split())
    k = 1
    out = {}
    for key, nm, na in (("cl", nml, nal), ("cd", nmd, nad), ("cm", nmm, nam)):
        mach = [float(v) for v in lines[k].split()]
        rows = [[float(v) for v in lines[k + 1 + i].split()] for i in range(na)]
        k += 1 + na
        out[key + "_mach"] = np.array(mach)
        out[key + "_alpha"] = np.array([r[0] for r in rows])
        out[key] = np.array([r[1:] for r in rows])
    for key in ("cd", "cm"):
        assert np.array_equal(out[key + "_mach"], out["cl_mach"]) and np.array_equal(out[key + "_alpha"],
                                                                                     out["cl_alpha"])
    out["mach"], out["alpha"] = out["cl_mach"], out["cl_alpha"]
    return out


class Family:
    def __init__(self, model):
        t = model["tables"]
        self.tc = [float(x) for x in t["tc_percent"]]
        self.tabs = [read_c81(os.path.join(DATA, t["files"][str(int(x))])) for x in t["tc_percent"]]
        self.mach, self.alpha = self.tabs[0]["mach"], self.tabs[0]["alpha"]

    def table(self, tc):
        tc = min(max(float(tc), self.tc[0]), self.tc[-1])
        j = max(i for i, x in enumerate(self.tc) if x <= tc + 1e-12)
        j = min(j, len(self.tc) - 2)
        w = (tc - self.tc[j]) / (self.tc[j + 1] - self.tc[j])
        a, b = self.tabs[j], self.tabs[j + 1]
        return dict(mach=self.mach, alpha=self.alpha, cl=(1 - w) * a["cl"] + w * b["cl"],
                    cd=(1 - w) * a["cd"] + w * b["cd"], cm=(1 - w) * a["cm"] + w * b["cm"])


class Section:
    def __init__(self, t):
        self.m = np.asarray(t["mach"], float)
        self.a = np.asarray(t["alpha"], float)
        self.cl, self.cd, self.cm = (np.asarray(t[k], float) for k in ("cl", "cd", "cm"))

    def _col(self, tab, mach):
        m = min(max(abs(mach), self.m[0]), self.m[-1])
        j = int(np.searchsorted(self.m, m, side="right") - 1)
        j = min(max(j, 0), len(self.m) - 2)
        w = (m - self.m[j]) / (self.m[j + 1] - self.m[j])
        return (1.0 - w) * tab[:, j] + w * tab[:, j + 1]

    def coef(self, alpha_rad, mach, with_cm=False):
        ad = math.degrees(alpha_rad)
        ad = (ad + 180.0) % 360.0 - 180.0
        cl = float(np.interp(ad, self.a, self._col(self.cl, mach)))
        cd = float(np.interp(ad, self.a, self._col(self.cd, mach)))
        if with_cm:
            return cl, cd, float(np.interp(ad, self.a, self._col(self.cm, mach)))
        return cl, cd


def geom(m, r):
    g = m["geometry"]
    rr = np.array(g["r"])
    return (np.interp(r, rr, g["chord"]), np.radians(np.interp(r, rr, g["twist_deg_rel_75"])),
            np.interp(r, rr, g["tc_percent"]))


def stations(m, nel=4, ng=2):
    r0, R = m["r_root"], m["R"]
    x, w = np.polynomial.legendre.leggauss(ng)
    Le = (R - r0) / nel
    rr, ww = [], []
    for k in range(nel):
        mid = r0 + (k + 0.5) * Le
        for a, b in ((-1.0, -D13), (-D13, D13), (D13, 1.0)):
            pm, ph = 0.5 * (a + b), 0.5 * (b - a)
            for xi, wi in zip(x, w):
                rr.append(mid + 0.5 * Le * (pm + ph * xi))
                ww.append(0.5 * Le * ph * wi)
    return np.array(rr), np.array(ww)


def bem(m, fam, rpm, theta75, inflow, n_bands=8):
    NB, R = m["NB"], m["R"]
    om = rpm * math.pi / 30.0
    r, w = stations(m)
    c, tw, _ = geom(m, r)
    e = np.linspace(m["r_root"], R, n_bands + 1)
    k = np.clip(np.searchsorted(e, r, side="right") - 1, 0, n_bands - 1)
    tcb = geom(m, 0.5 * (e[k] + e[k + 1]))[2]
    secs = [Section(fam.table(t)) for t in tcb]
    beta = theta75 + tw

    def strip(i, Va, Vt):
        W = math.hypot(Va, Vt)
        phi = math.atan2(Va, Vt)
        al = beta[i] - phi
        cl, cd = secs[i].coef(al, W / A_SOUND)
        cn = cl * math.cos(phi) - cd * math.sin(phi)
        ct = cl * math.sin(phi) + cd * math.cos(phi)
        q = 0.5 * RHO * W * W * c[i]
        return dict(W=W, phi=phi, alpha=al, cl=cl, cd=cd, dT=NB * q * cn, dQ=NB * q * ct * r[i])

    out = []
    if inflow in ("uniform", "none"):
        A = math.pi * R * R

        def total(vi):
            res = [strip(i, V + vi, om * r[i]) for i in range(len(r))]
            return res, sum(x["dT"] * wi for x, wi in zip(res, w))
        vi = 0.0
        if inflow == "uniform":
            def f(v):
                return total(v)[1] - 2.0 * RHO * A * v * abs(V + v)
            T0 = total(0.0)[1]
            v0 = T0 / (2.0 * RHO * A * max(V, 1.0))
            lo, hi = sorted([v0 * 0.2 - 1.0, v0 * 2.0 + 1.0])
            while f(lo) * f(hi) > 0:
                lo -= abs(lo) + 1.0
                hi += abs(hi) + 1.0
            vi = brentq(f, lo, hi, xtol=1e-12)
        res, _ = total(vi)
        for x in res:
            x.update(F=1.0, vi=vi, vt=0.0)
        out = res
    else:
        for i in range(len(r)):
            sig = NB * c[i] / (2.0 * math.pi * r[i])
            Vt0 = om * r[i]

            def resid(phi, ret=False):
                s, co = math.sin(phi), math.cos(phi)
                ft = 0.5 * NB * (R - r[i]) / (r[i] * abs(s))
                F = max(2.0 / math.pi * math.acos(min(1.0, math.exp(-ft))), 1e-9)
                Wm = math.hypot(V, Vt0)
                for _ in range(MACH_PASSES):
                    cl, cd = secs[i].coef(beta[i] - phi, Wm / A_SOUND)
                    cn = cl * co - cd * s
                    ct = cl * s + cd * co
                    kk = sig * cn / (4.0 * F * s * s)
                    kp = sig * ct / (4.0 * F * s * co)
                    a = kk / (1.0 - kk)
                    ap = kp / (1.0 + kp)
                    Wm = math.hypot(V * (1 + a), Vt0 * (1 - ap))
                if ret:
                    return dict(a=a, ap=ap, F=F)
                return s / (1.0 + a) - (V / Vt0) * co / (1.0 - ap)
            eps = 1e-6
            grid = np.linspace(eps, 0.5 * math.pi - eps, 400)
            vals = [resid(g) for g in grid]
            ref = math.atan2(V, Vt0)
            best = None
            for j in range(len(grid) - 1):
                if np.isfinite(vals[j]) and np.isfinite(vals[j + 1]) and vals[j] * vals[j + 1] < 0:
                    try:
                        pj = brentq(resid, grid[j], grid[j + 1], xtol=1e-13)
                    except ValueError:
                        continue
                    if best is None or abs(pj - ref) < abs(best - ref):
                        best = pj
            if best is None:
                raise RuntimeError("no inflow-angle root at r = %.4f" % r[i])
            ii = resid(best, True)
            x = strip(i, V * (1 + ii["a"]), Vt0 * (1 - ii["ap"]))
            x.update(F=ii["F"], vi=V * ii["a"], vt=Vt0 * ii["ap"])
            out.append(x)
    T = float(sum(x["dT"] * wi for x, wi in zip(out, w)))
    Q = float(sum(x["dQ"] * wi for x, wi in zip(out, w)))
    return dict(T=T, Q=Q, r=r, w=w, c=c, beta=beta, tcb=tcb, st=out)


def bem_low(m, fam, rpm, theta75, V0, inflow, n_bands=8):
    """annulus or uniform model at the air speed V0, zero included"""
    NB, R = m["NB"], m["R"]
    om = rpm * math.pi / 30.0
    r, w = stations(m)
    c, tw, _ = geom(m, r)
    e = np.linspace(m["r_root"], R, n_bands + 1)
    k = np.clip(np.searchsorted(e, r, side="right") - 1, 0, n_bands - 1)
    tcb = geom(m, 0.5 * (e[k] + e[k + 1]))[2]
    secs = [Section(fam.table(t)) for t in tcb]
    beta = theta75 + tw

    def loads(i, phi, W):
        cl, cd = secs[i].coef(beta[i] - phi, W / A_SOUND)
        q = 0.5 * RHO * W * W * c[i]
        return dict(W=W, phi=phi, alpha=beta[i] - phi, cl=cl, cd=cd,
                    dT=NB * q * (cl * math.cos(phi) - cd * math.sin(phi)),
                    dQ=NB * q * (cl * math.sin(phi) + cd * math.cos(phi)) * r[i])

    out = []
    if inflow == "uniform":
        def state(v):
            return [loads(i, math.atan2(V0 + v, om * r[i]), math.hypot(V0 + v, om * r[i])) for i in range(len(r))]

        def f(v):
            return sum(x["dT"] * wi for x, wi in zip(state(v), w)) - 2.0 * RHO * math.pi * R * R * v * abs(V0 + v)
        side = 1.0 if f(0.0) > 0.0 else -1.0
        b = side * 0.5
        while f(b) * side > 0.0:
            b += side * 0.5
        v = brentq(f, *sorted((b - side * 0.5, b)), xtol=1e-13, rtol=1e-15)
        out = state(v)
        for x in out:
            x.update(F=1.0, vi=v, vt=0.0)
    else:
        for i in range(len(r)):
            Vt0 = om * r[i]
            K = 4.0 * math.pi * RHO * r[i]

            def at(phi):
                s, co = math.sin(phi), math.cos(phi)
                F = max(2.0 / math.pi * math.acos(min(1.0, math.exp(-0.5 * NB * (R - r[i]) / (r[i] * abs(s))))), 1e-9)
                W = Vt0 / co
                for _ in range(MACH_PASSES):  # dQ = K r |U| vt F with U = W sin(phi) and vt = Vt0 - W cos(phi)
                    q = loads(i, phi, W)["dQ"] / (W * W)
                    W = K * r[i] * F * abs(s) * Vt0 / (q + K * r[i] * F * abs(s) * co)
                x = loads(i, phi, W)
                vi, vt = W * s - V0, Vt0 - W * co
                turbulent = V0 > 0.0 and vi < -0.5 * V0
                g = -0.25 * V0 * V0 - (vi + 0.5 * V0) ** 2 if turbulent else vi * abs(V0 + vi)
                x.update(F=F, vi=vi, vt=vt, res=x["dT"] - K * F * g)
                return x
            roots = []
            grid = np.concatenate([-np.geomspace(1e-3, 1.5, 300)[::-1], np.geomspace(1e-3, 1.5, 300)])
            vals = [at(g)["res"] for g in grid]
            for a, b, fa, fb in zip(grid, grid[1:], vals, vals[1:]):
                if a * b > 0.0 and fa * fb < 0.0:
                    roots.append(at(brentq(lambda p: at(p)["res"], a, b, xtol=1e-15, rtol=1e-15)))
            if not roots:
                raise RuntimeError("no inflow-angle root at r = %.4f" % r[i])
            out.append(min(roots, key=lambda x: abs(x["vi"])))
    T = float(sum(x["dT"] * wi for x, wi in zip(out, w)))
    Q = float(sum(x["dQ"] * wi for x, wi in zip(out, w)))
    return dict(T=T, Q=Q, r=r, w=w, c=c, beta=beta, tcb=tcb, st=out)


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "ref_propeller_bem.txt")
    with open(os.path.join(DATA, "prop_v2.json")) as f:
        m = json.load(f)
    fam = Family(m)
    g = "%.17g"
    lines = ["# ref_propeller_bem.py: blade-element / momentum reference of the MQ-9A-class propeller v2",
             "# flight: rho %s a %s V %s; NB %d R %s r_root %s" % (g % RHO, g % A_SOUND, g % V, m["NB"], g % m["R"],
                                                                 g % m["r_root"])]
    rows = m["sections"]["rows"]
    keys = ("s", "EA", "GA", "EI2", "EI3", "GJ", "m", "i11", "i22", "i33")
    lines.append("sections %d" % len(rows))
    for x in rows:
        lines.append(" ".join(g % x[k] for k in keys))
    geo = m["geometry"]
    lines.append("geometry %d" % len(geo["r"]))
    for i in range(len(geo["r"])):
        lines.append(" ".join(g % geo[k][i] for k in ("r", "chord", "twist_deg_rel_75", "tc_percent")))
    # table lookup sample: random points (clamped t/c, wrapped angles, clamped Mach) and grid points
    rng = np.random.default_rng(20261215)
    pts = [(float(rng.uniform(3.0, 24.0)), float(rng.uniform(-3.6, 3.6)), float(rng.uniform(-0.2, 1.2)))
           for _ in range(400)]
    sec9 = Section(fam.table(9.0))
    for ad in (-180.0, -10.0, 0.0, 4.0, 180.0):
        for mach in (0.0, 0.3, 0.75, 0.95, 1.5):
            pts.append((9.0, math.radians(ad), mach))
    pts += [(6.0, 0.05, 0.5), (21.0, 0.05, 0.5), (12.0 + 1e-13, 0.05, 0.5), (10.5, -0.1, 0.62)]
    lines.append("lookup %d" % len(pts))
    for tc, al, mach in pts:
        s = sec9 if tc == 9.0 else Section(fam.table(tc))
        cl, cd, cm = s.coef(al, mach, True)
        lines.append(" ".join(g % v for v in (tc, al, mach, cl, cd, cm)))
    for name, rpm, th in CASES:
        for inflow in ("annulus", "uniform", "none"):
            b = bem(m, fam, rpm, math.radians(th), inflow)
            n = len(b["r"])
            lines.append("case %s %s %s %s %d" % (name, inflow, g % rpm, g % math.radians(th), n))
            lines.append("total %s %s" % (g % b["T"], g % b["Q"]))
            for i in range(n):
                x = b["st"][i]
                lines.append("st " + " ".join(g % v for v in (b["r"][i], b["w"][i], b["c"][i], b["beta"][i],
                                                              b["tcb"][i], x["vi"], x["vt"], x["F"], x["alpha"],
                                                              x["cl"], x["cd"], x["dT"], x["dQ"])))
            print("%-6s %-7s T %14.6f N  Q %14.6f N m" % (name, inflow, b["T"], b["Q"]))
    for name, rpm, th, V0 in LOW:
        for inflow in ("annulus", "uniform"):
            b = bem_low(m, fam, rpm, math.radians(th), V0, inflow)
            n = len(b["r"])
            lines.append("case %s %s %s %s %d %s" % (name, inflow, g % rpm, g % math.radians(th), n, g % V0))
            lines.append("total %s %s" % (g % b["T"], g % b["Q"]))
            for i in range(n):
                x = b["st"][i]
                lines.append("st " + " ".join(g % v for v in (b["r"][i], b["w"][i], b["c"][i], b["beta"][i],
                                                              b["tcb"][i], x["vi"], x["vt"], x["F"], x["alpha"],
                                                              x["cl"], x["cd"], x["dT"], x["dQ"])))
            print("%-7s %-7s T %14.6f N  Q %14.6f N m" % (name, inflow, b["T"], b["Q"]))
    with open(path, "w", newline="\n") as f:
        f.write("\n".join(lines) + "\n")
    print("wrote", path)


if __name__ == "__main__":
    main()
