# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
#
# ref_peters_he.py - reference solutions of the rigid propeller of ref_propeller_bem.py with the finite-state wake of
# Peters and He, for the wake checks of t_aero, computed independently of the core.
#
# Wake (Peters, Boyd and He, Journal of the American Helicopter Society 34 (4), 1989, in dimensional form):
# states a_k [m/s], cosine states (m, n), m = 0..N, n = m + 1, m + 3, ... <= N + 1, then one
# sine state for each cosine state with m > 0; induced velocity lam(r, psi) = sum_k a_k phi_k(r / R) {1, cos m psi,
# sin m psi}, positive against the thrust;
#     R M_k (da_k/dt + Omega_f (K a)_k) + 2 (L^-1 V a)_k = tau_k,  tau_k = sum_points w dT h_k / (c_k rho R^2),
# M_k = (4/pi) H^m_n, c_k = 2 pi (m = 0) or pi, V = diag(Vm, Vbar, ...), Vm = |Vz|, Vbar = Vz (Vz + vm) / Vm,
# Vz = V + vm, vm = 3^(1/2) a_0 (axial flow: no in-plane velocity, so the skew parameter X = 0), dT the thrust of one
# blade per unit length. The propeller turns at Omega with the azimuth reference of the states fixed to it
# (Omega_f = Omega), which couples the cosine and sine states of each harmonic: (K a)_cos = -m a_sin, (K a)_sin =
# m a_cos. Blade b lies at psi_b = 2 pi b / 3.
#
# Blade loads: the stations, tables and section lookup of ref_propeller_bem.py; axial velocity V + lam, in-plane
# velocity Omega r, phi = atan2(V + lam, Omega r), alpha = beta - phi, dT = q c (cl cos phi - cd sin phi).
#
# Output (tests/ref_peters_he.txt):
#   steady N ntot: thrust, torque (all blades), states, and station values of blade 0 at the trim point (1,591 rpm,
#   38.374 deg at 0.75 R) for N = 0, 2, 4, 6;
#   transient N ntot: the collective step of +1 deg at t = 0 from the steady solution of N = 4, integrated with
#   classical Runge-Kutta (100 steps per 10 deg of rotation); thrust and states every 10 deg for one revolution.
#
#   python ref_peters_he.py [output file]
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ref_propeller_bem as bem  # noqa: E402

RPM, THETA75 = 1591.0, math.radians(38.374)
STEP = math.radians(1.0)


def dfact(n):
    out = 1
    while n > 1:
        out *= n
        n -= 2
    return out


def hmn(m, n):
    return dfact(n + m - 1) * dfact(n - m - 1) / (dfact(n + m) * dfact(n - m))


class Wake:
    def __init__(self, N):
        self.cos = [(m, n) for m in range(N + 1) for n in range(m + 1, N + 2, 2)]
        self.sin = [(m, n) for (m, n) in self.cos if m > 0]
        self.st = [(m, n, "c") for (m, n) in self.cos] + [(m, n, "s") for (m, n) in self.sin]
        self.nt = len(self.st)
        self.M = np.array([4.0 / math.pi * hmn(m, n) for (m, n, _) in self.st])
        self.c = np.array([2.0 * math.pi if m == 0 else math.pi for (m, n, _) in self.st])

    @staticmethod
    def gamma(r, j, m, n):
        H = math.sqrt(hmn(m, n) * hmn(r, j))
        if (r + m) % 2 == 0:
            return ((-1) ** ((n + j - 2 * r) // 2) * 2.0 * math.sqrt((2 * n + 1) * (2 * j + 1)) /
                    (H * (j + n) * (j + n + 2) * ((j - n) ** 2 - 1)))
        if abs(j - n) == 1:
            return math.pi * (1.0 if r >= m else -1.0) / (2.0 * H * math.sqrt((2 * n + 1) * (2 * j + 1)))
        return 0.0

    def L(self, X):
        nc = len(self.cos)
        Lc = np.zeros((nc, nc))
        for i, (r, j) in enumerate(self.cos):
            for k, (m, n) in enumerate(self.cos):
                g = self.gamma(r, j, m, n)
                Lc[i, k] = X ** m * g if r == 0 else (X ** abs(m - r) + (-1) ** min(r, m) * X ** (m + r)) * g
        ns = len(self.sin)
        Ls = np.zeros((ns, ns))
        for i, (r, j) in enumerate(self.sin):
            for k, (m, n) in enumerate(self.sin):
                Ls[i, k] = (X ** abs(m - r) - (-1) ** min(r, m) * X ** (m + r)) * self.gamma(r, j, m, n)
        out = np.zeros((self.nt, self.nt))
        out[:nc, :nc] = Lc
        out[nc:, nc:] = Ls
        return out

    def phi(self, m, n, x):
        s = sum(x ** q * (-1) ** ((q - m) // 2) * dfact(n + q) / (dfact(q - m) * dfact(q + m) * dfact(n - q - 1))
                for q in range(m, n, 2))
        return math.sqrt((2 * n + 1) * hmn(m, n)) * s

    def basis(self, x, psi):
        out = np.zeros(self.nt)
        for k, (m, n, t) in enumerate(self.st):
            f = 1.0 if m == 0 else (math.cos(m * psi) if t == "c" else math.sin(m * psi))
            out[k] = self.phi(m, n, x) * f

        return out

    def Ka(self, a):
        out = np.zeros(self.nt)
        idx = {(m, n, t): k for k, (m, n, t) in enumerate(self.st)}
        for k, (m, n, t) in enumerate(self.st):
            if m == 0:
                continue
            if t == "c":
                out[k] = -m * a[idx[(m, n, "s")]]
            else:
                out[k] = m * a[idx[(m, n, "c")]]
        return out


class Prop:
    def __init__(self, N):
        with open(os.path.join(bem.DATA, "prop_v2.json")) as f:
            self.m = json.load(f)
        fam = bem.Family(self.m)
        self.NB, self.R = self.m["NB"], self.m["R"]
        self.r, self.w = bem.stations(self.m)
        self.c, tw, _ = bem.geom(self.m, self.r)
        e = np.linspace(self.m["r_root"], self.R, 9)
        k = np.clip(np.searchsorted(e, self.r, side="right") - 1, 0, 7)
        tcb = bem.geom(self.m, 0.5 * (e[k] + e[k + 1]))[2]
        self.secs = [bem.Section(fam.table(t)) for t in tcb]
        self.tw = tw
        self.om = RPM * math.pi / 30.0
        self.wk = Wake(N)
        self.h = [[self.wk.basis(self.r[i] / self.R, 2.0 * math.pi * b / self.NB) for i in range(len(self.r))]
                  for b in range(self.NB)]

    def loads(self, a, theta):
        """thrust, torque (all blades), tau, and the station values of blade 0"""
        tau = np.zeros(self.wk.nt)
        T = Q = 0.0
        st = []
        for b in range(self.NB):
            for i in range(len(self.r)):
                lam = float(self.h[b][i] @ a)
                Va, Vt = bem.V + lam, self.om * self.r[i]
                W = math.hypot(Va, Vt)
                ph = math.atan2(Va, Vt)
                al = theta + self.tw[i] - ph
                cl, cd = self.secs[i].coef(al, W / bem.A_SOUND)
                q = 0.5 * bem.RHO * W * W * self.c[i]
                dT = q * (cl * math.cos(ph) - cd * math.sin(ph))
                dQ = q * (cl * math.sin(ph) + cd * math.cos(ph)) * self.r[i]
                T += dT * self.w[i]
                Q += dQ * self.w[i]
                tau += self.w[i] * dT * self.h[b][i] / (self.wk.c * bem.RHO * self.R ** 2)
                if b == 0:
                    st.append((self.r[i], lam, al, cl))
        return T, Q, tau, st

    def g(self, a, theta):
        """wake equations without the rate term: R M Omega_f K a + 2 L^-1 V a - tau"""
        vm = math.sqrt(3.0) * a[0]
        Vz = bem.V + vm
        Vm = abs(Vz)
        Vbar = Vz * (Vz + vm) / Vm
        Vd = np.full(self.wk.nt, Vbar)
        Vd[0] = Vm
        L = self.wk.L(0.0)
        tau = self.loads(a, theta)[2]
        return self.R * self.wk.M * self.om * self.wk.Ka(a) + 2.0 * np.linalg.solve(L, Vd * a) - tau

    def steady(self, theta, a0=None):
        a = np.zeros(self.wk.nt) if a0 is None else a0.copy()
        if a0 is None:
            T0 = self.loads(a, theta)[0]
            c = T0 / (2.0 * bem.RHO * math.pi * self.R ** 2)
            a[0] = (-0.5 * bem.V + math.sqrt(0.25 * bem.V ** 2 + c)) / math.sqrt(3.0)
        for it in range(50):
            r = self.g(a, theta)
            J = np.zeros((self.wk.nt, self.wk.nt))
            for k in range(self.wk.nt):
                h = 1e-6 * max(1.0, abs(a[k]))
                ap, am = a.copy(), a.copy()
                ap[k] += h
                am[k] -= h
                J[:, k] = (self.g(ap, theta) - self.g(am, theta)) / (2.0 * h)
            da = np.linalg.solve(J, -r)
            a += da
            if np.max(np.abs(da)) <= 1e-14 * max(1.0, np.max(np.abs(a))):
                return a, it + 1
        raise RuntimeError("steady wake: no convergence")

    def rate(self, a, theta):
        return -self.g(a, theta) / (self.R * self.wk.M)


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "ref_peters_he.txt")
    g = "%.17g"
    lines = ["# ref_peters_he.py: Peters-He wake of the rigid MQ-9A-class propeller v2 in axial flight",
             "# rpm %s theta75 %s step %s" % (g % RPM, g % THETA75, g % STEP)]
    a4 = None
    for N in (0, 2, 4, 6):
        p = Prop(N)
        a, its = p.steady(THETA75)
        T, Q, _, st = p.loads(a, THETA75)
        res = np.max(np.abs(p.g(a, THETA75)))
        lines.append("steady %d %d %d" % (N, p.wk.nt, len(st)))
        lines.append("total %s %s" % (g % T, g % Q))
        lines.append("states " + " ".join(g % x for x in a))
        for s in st:
            lines.append("st " + " ".join(g % x for x in s))
        print("N %d: %2d states, %d iterations, residual %.1e, T %.6f N, Q %.6f N m, a0 %.9f m/s" %
              (N, p.wk.nt, its, res, T, Q, a[0]))
        if N == 4:
            a4, p4 = a, p
    # collective step from the steady solution of N = 4: RK4, 100 steps per 10 deg, one revolution
    p, a = p4, a4.copy()
    th = THETA75 + STEP
    dt10 = (10.0 * math.pi / 180.0) / p.om
    dt = dt10 / 100.0
    out = [(0.0, p.loads(a, th)[0], a.copy())]
    t = 0.0
    for j in range(36):
        for _ in range(100):
            k1 = p.rate(a, th)
            k2 = p.rate(a + 0.5 * dt * k1, th)
            k3 = p.rate(a + 0.5 * dt * k2, th)
            k4 = p.rate(a + dt * k3, th)
            a = a + dt / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
            t += dt
        out.append((dt10 * (j + 1), p.loads(a, th)[0], a.copy()))
    af, _ = p.steady(th, a)
    lines.append("transient %d %d %d" % (4, p.wk.nt, len(out)))
    for (tt, T, aa) in out:
        lines.append("tr %s %s " % (g % tt, g % T) + " ".join(g % x for x in aa))
    lines.append("final " + " ".join(g % x for x in af))
    print("step: T %.6f -> %.6f N after one revolution; a0 %.9f -> %.9f (steady %.9f)" %
          (out[0][1], out[-1][1], out[0][2][0], out[-1][2][0], af[0]))
    with open(path, "w", newline="\n") as f:
        f.write("\n".join(lines) + "\n")
    print("wrote", path)


if __name__ == "__main__":
    main()
