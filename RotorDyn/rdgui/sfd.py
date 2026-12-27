# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""Squeeze-film damper (SFD) linear coefficients, short open-ended damper, pi film (cavitated), circular centred
orbit (CCO) of eccentricity ratio eps.  numpy-free.

With K0 = mu R L^3 / c^3 (R journal radius, L land length, c radial clearance, mu oil viscosity), whirl speed w:

    radial force      F_r = -K0 c eps w * 2 eps / (1 - eps^2)^2         -> direct stiffness  K = 2 K0 eps w / (1 - eps^2)^2
    tangential force  F_t = -K0 c eps w * pi / (2 (1 - eps^2)^(3/2))    -> direct damping    C = pi K0 / (2 (1 - eps^2)^(3/2))

(the CCO limits of the pi-film integrals I11 = 2 eps / (1 - eps^2)^2 and I02 = pi / (2 (1 - eps^2)^(3/2)), the same
closed forms as the nonlinear law of rotordyn has for this orbit).  For synchronous whirl w = Omega, so K grows
linearly with the speed: it enters the model as a table of two speeds, which is exact because the program interpolates
linearly.
At eps = 0 the damper is a pure damper C0 = pi mu R L^3 / (2 c^3) with no stiffness.
"""
import math

RPM2RAD = math.pi / 30.0


def k0(mu, R, L, c):
    """mu R L^3 / c^3 [N s/m] (SI inputs)."""
    return mu * R * L ** 3 / c ** 3


def cco_coefficients(mu, R, L, c, eps=0.0, w=0.0):
    """(K [N/m], C [N s/m]) of the pi-film short SFD for a circular centred orbit at whirl speed w [rad/s]."""
    if not (0.0 <= eps < 1.0):
        raise ValueError("eccentricity ratio must be in [0, 1)")
    K0 = k0(mu, R, L, c)
    s = 1.0 - eps * eps
    return 2.0 * K0 * eps * w / s ** 2, math.pi * K0 / (2.0 * s ** 1.5)


def link_table(mu, R, L, c, eps, rpm_max):
    """Speed table of a link for synchronous whirl: kyy = kzz = K(Omega) (linear in rpm), cyy = czz = C.
    Two points from 0 to 10 x rpm_max (linear interpolation is exact; constant beyond)."""
    r1 = 10.0 * max(rpm_max, 1.0)
    k1, c1 = cco_coefficients(mu, R, L, c, eps, r1 * RPM2RAD)
    _, c0 = cco_coefficients(mu, R, L, c, eps, 0.0)
    return {"rpm": [0.0, r1], "kyy": [0.0, k1], "kzz": [0.0, k1], "cyy": [c0, c0], "czz": [c0, c0]}
