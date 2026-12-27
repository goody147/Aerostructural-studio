# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
#
# ref_wake.py - references of the vortex-wake checks of t_wake, from a separate implementation in Python: the classical
# solutions for a lifting line whose wake is a vortex sheet along the undisturbed stream.
#
# Output (tests/ref_wake.txt):
#   wing <name> <aspect ratio> <lift slope> <CL per angle of attack> <CDi per its square> <A_1> <A_3> ...
#     Prandtl's lifting-line equation for a wing of the span 1 with a rectangular or elliptic planform, solved by
#     collocation with Glauert's sine series, G(th) = 2 b V sum A_n sin(n th), y = -(b / 2) cos(th), per unit angle of
#     attack of the plane wing;
#   downwash <x> <y> <z> <v_x> <v_y> <v_z>
#     velocity, per unit speed and angle of attack, of the elliptic wing of the aspect ratio above at a point (span 1,
#     x with the stream, z in the direction of the lift): the vortex on the lifting line and the trailing sheet, by
#     Gauss-Chebyshev quadrature of the closed form of a semi-infinite straight vortex;
#   helix <blades> <l / R> <r0 / R> <r / R> <v_axial> <v_tangential>
#     velocity on a radial lifting line of a propeller with a rigid helical wake of the pitch 2 pi l at the radius r,
#     for the circulation G(r) of circulation() on every blade: one half of the velocity of infinite helices, from the
#     series of Hardin (Physics of Fluids 25, 1982, 1949-1952) with the first three terms of the expansions of the
#     Bessel functions for large order summed in closed form, integrated over the trailing vorticity with the principal
#     value.
#     v_axial against the thrust, v_tangential in the direction of rotation, per unit circulation and radius.
#
#   python ref_wake.py [output file]
import os
import sys

import numpy as np
from scipy.special import ive, kve, spence

SLOPE = 2.0 * np.pi
TERMS = 120                       # odd terms of the sine series
ORDERS = 400                      # terms of the series of Bessel functions


def wing(chord, a0):
    """coefficients A_n, n = 1, 3, .., of a wing of the span 1 with the chord chord(sin th) per unit angle of attack"""
    n = 2 * np.arange(TERMS) + 1
    th = (np.arange(TERMS) + 0.5) * np.pi / (2 * TERMS)
    mu = a0 * chord(np.sin(th)) / 4.0
    M = np.sin(np.outer(th, n)) * (np.outer(mu / np.sin(th), n) + 1.0)
    return n, np.linalg.solve(M, mu)


def sheet_velocity(p, n, A, m=4000):
    """velocity at p of the lifting line along y and of the vortex sheet that leaves it along x"""
    th = (np.arange(m) + 0.5) * np.pi / m
    y = -0.5 * np.cos(th)
    # trailing vortices of the strength -dG in the direction of the stream; G > 0 about +y (lift along +z)
    dG = 2.0 * (np.cos(np.outer(th, n)) * n) @ A * np.pi / m
    r = np.stack([np.full(m, p[0]), p[1] - y, np.full(m, p[2])], axis=1)
    R = np.linalg.norm(r, axis=1)
    e = np.array([1.0, 0.0, 0.0])
    f = 1.0 / (R * (R - r[:, 0]))        # semi-infinite vortex from the line along e: e x r / (R (R - e . r)) / 4 pi
    v = (-dG[:, None] * np.cross(e, r) * f[:, None]).sum(axis=0) / (4.0 * np.pi)
    # vortex on the line: G dy (j x r) / R^3 / 4 pi
    G = 2.0 * np.sin(np.outer(th, n)) @ A
    dy = 0.5 * np.sin(th) * np.pi / m
    j = np.array([0.0, 1.0, 0.0])
    return v + ((G * dy / R**3)[:, None] * np.cross(j, r)).sum(axis=0) / (4.0 * np.pi)


def helices(B, a, l, r):
    """axial and tangential velocity at the radius r on the radial line through one of B semi-infinite helices of the
    radii a (array) and the pitch 2 pi l, which leave the disk against the thrust. The unit circulation of each is
    positive toward the disk, the axial velocity against the thrust, the tangential velocity in the direction of
    rotation"""
    m = B * np.arange(1.0, ORDERS + 1.0)[:, None]
    x, y = r / l, np.atleast_1d(a) / l
    inside = x < y                                  # the point is inside the helix
    with np.errstate(over="ignore", invalid="ignore"):
        t = np.where(inside,
                     ive(m, m * x) * -0.5 * (kve(m - 1, m * y) + kve(m + 1, m * y)) * np.exp(m * (x - y)),
                     kve(m, m * x) * 0.5 * (ive(m - 1, m * y) + ive(m + 1, m * y)) * np.exp(m * (y - x)))
    # expansions for large order m: I_m(m x) K_m'(m y) and K_m(m x) I_m'(m y) go to -+ q exp(m d) (1 + c1 / m +
    # c2 / m^2) / (2 m) (Abramowitz and Stegun, 9.7.7 to 9.7.10)
    def eta(z):
        return np.sqrt(1.0 + z * z) + np.log(z / (1.0 + np.sqrt(1.0 + z * z)))

    p, s = 1.0 / np.sqrt(1.0 + x * x), 1.0 / np.sqrt(1.0 + y * y)
    u1, u2 = (3.0 * p - 5.0 * p**3) / 24.0, (81.0 * p**2 - 462.0 * p**4 + 385.0 * p**6) / 1152.0
    v1, v2 = (-9.0 * s + 7.0 * s**3) / 24.0, (-135.0 * s**2 + 594.0 * s**4 - 455.0 * s**6) / 1152.0
    sign = np.where(inside, 1.0, -1.0)              # the odd terms of K_m change their sign
    c1 = sign * (u1 - v1)
    c2 = u2 + v2 - u1 * v1
    q = -sign * np.sqrt(p / s) / y
    d = -np.abs(eta(x) - eta(y))
    z = np.exp(B * d)
    rest = m * t - 0.5 * q * np.exp(m * d) * (1.0 + c1 / m + c2 / m**2)
    # no remainder where the scaled Bessel functions are out of the range of the numbers (m above 200 for the pitches
    # of this file, where it is below 1e-7 of the term) or where exp(m d) is negligible
    used = (m * np.abs(eta(x) - x) < 600.0) & (m * np.abs(eta(y) - y) < 600.0) & (m * d > -60.0)
    rest = np.where(used, rest, 0.0).sum(axis=0)
    total = rest + 0.5 * q * (z / (1.0 - z) - c1 * np.log1p(-z) / B + c2 * spence(1.0 - z) / B**2)
    ut = a / (np.pi * r * l) * total * B + np.where(inside, 0.0, B / (2.0 * np.pi * r))
    uz = B / (2.0 * np.pi * l) - r / l * ut          # no velocity along the helices relative to that on the axis
    return np.stack([-0.5 * uz, 0.5 * ut], axis=1)


def circulation(r, r0):
    x = np.clip((r - r0) / (1.0 - r0), 0.0, 1.0)
    return np.sqrt(x * (1.0 - x)) * (0.6 + 0.8 * x)


def helix_line(B, l, r0, r, m):
    """velocities at the radius r: trailing vortices halfway between the nodes of a grid in th through the point. The
    velocity of a helix next to a point has a logarithmic part besides its pole, for which the error of this rule has
    terms in 1 / m and 1 / m^2; the values of m, 2 m and 4 m are extrapolated"""
    L = 1.0 - r0
    v = []
    for k in (m, 2 * m, 4 * m):
        d = np.pi / k
        t = np.arccos(1.0 - 2.0 * (r - r0) / L) + (np.arange(-2 * k, 2 * k) + 0.5) * d
        t = t[(t > 0.0) & (t < np.pi)]
        ends = np.concatenate([[0.0], 0.5 * (t[1:] + t[:-1]), [np.pi]])
        G = circulation(r0 + 0.5 * L * (1.0 - np.cos(ends)), r0)
        v.append((G[1:] - G[:-1]) @ helices(B, r0 + 0.5 * L * (1.0 - np.cos(t)), l, r))
    a, b = 2.0 * v[1] - v[0], 2.0 * v[2] - v[1]
    return (4.0 * b - a) / 3.0


def main():
    out = []
    planform = {"rectangular": lambda ar: (lambda s: np.full_like(s, 1.0 / ar)),
                "elliptic": lambda ar: (lambda s: 4.0 / (np.pi * ar) * s)}
    ellipse = None
    for name, ar in (("rectangular", 10.0), ("rectangular", 5.0), ("elliptic", 8.0)):
        n, A = wing(planform[name](ar), SLOPE)
        cl, cd = np.pi * ar * A[0], np.pi * ar * (n * A * A).sum()
        used = np.abs(A) > 1e-9 * abs(A[0])
        out.append("wing %s %.17g %.17g %.12e %.12e " % (name, ar, SLOPE, cl, cd) +
                   " ".join("%.12e" % a for a in A[:used.nonzero()[0].max() + 1]))
        if name == "elliptic":
            ellipse = n, A
    # points off the plane of the sheet, behind, above, ahead of the line and outboard of the tip
    for p in ((0.5, 0.0, 0.1), (1.0, 0.0, 0.1), (2.0, 0.0, 0.2), (1.0, 0.25, -0.1), (1.0, 0.6, 0.05), (-0.5, 0.0, 0.0),
              (0.3, 0.8, 0.0), (1.5, 0.1, 0.3)):
        v = sheet_velocity(np.array(p), *ellipse)
        w = sheet_velocity(np.array(p), *ellipse, m=2000)
        assert np.abs(v - w).max() < 1e-9 * np.abs(v).max(), "quadrature of the sheet"
        out.append("downwash %.17g %.17g %.17g " % p + "%.12e %.12e %.12e" % tuple(v))
    # points at the Gauss points (4) of 4 equal elements
    g = np.polynomial.legendre.leggauss(4)[0]
    for B, l, r0 in ((3, 0.53, 0.15), (2, 0.2, 0.15), (4, 0.08, 0.2)):
        for e in range(4):
            for x in g:
                r = r0 + (1.0 - r0) * (e + 0.5 * (1.0 + x)) / 4.0
                v, w = helix_line(B, l, r0, r, 120), helix_line(B, l, r0, r, 60)
                assert np.abs(v - w).max() < 1e-4 * np.abs(v).max(), "quadrature of the helical sheet"
                out.append("helix %d %.17g %.17g %.17g %.10e %.10e" % (B, l, r0, r, v[0], v[1]))
    here = os.path.dirname(os.path.abspath(__file__))
    path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, "ref_wake.txt")
    with open(path, "w", newline="\n") as f:
        f.write("\n".join(out) + "\n")
    print("%d lines in %s" % (len(out), path))


if __name__ == "__main__":
    main()
