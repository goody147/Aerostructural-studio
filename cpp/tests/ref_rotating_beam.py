# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
#
# ref_rotating_beam.py - reference flap frequencies of a uniform rotating cantilever (Euler-Bernoulli beam, root on
# the axis of rotation), computed independently of the beam element with Hermite cubic finite elements. The
# centrifugal tension is T(x) = m Omega^2 (L^2 - x^2) / 2. Frequencies are nondimensional,
# w_bar = w sqrt(m L^4 / EI), at Omega_bar = Omega sqrt(m L^4 / EI).
#
#   python ref_rotating_beam.py [output file]      (default: ref_rotating_beam.txt beside this script)
import os
import sys

import numpy as np
from scipy.linalg import eigh


def flap_frequencies(Wbar, n_el, n_modes=3):
    L, EI, m = 1.0, 1.0, 1.0
    h = L / n_el
    ndof = 2 * (n_el + 1)
    K = np.zeros((ndof, ndof))
    M = np.zeros((ndof, ndof))
    ke = EI / h**3 * np.array([[12, 6 * h, -12, 6 * h], [6 * h, 4 * h * h, -6 * h, 2 * h * h],
                               [-12, -6 * h, 12, -6 * h], [6 * h, 2 * h * h, -6 * h, 4 * h * h]])
    me = m * h / 420.0 * np.array([[156, 22 * h, 54, -13 * h], [22 * h, 4 * h * h, 13 * h, -3 * h * h],
                                   [54, 13 * h, 156, -22 * h], [-13 * h, -3 * h * h, -22 * h, 4 * h * h]])
    gp, gw = np.polynomial.legendre.leggauss(4)
    for e in range(n_el):
        x0 = e * h
        kg = np.zeros((4, 4))
        for xi, w in zip(gp, gw):
            s = 0.5 * (xi + 1.0)
            x = x0 + s * h
            T = 0.5 * m * Wbar**2 * (L * L - x * x)
            # derivatives of the Hermite shape functions with respect to x
            dN = np.array([(-6 * s + 6 * s * s) / h, 1 - 4 * s + 3 * s * s,
                           (6 * s - 6 * s * s) / h, -2 * s + 3 * s * s])
            kg += T * np.outer(dN, dN) * w * 0.5 * h
        idx = slice(2 * e, 2 * e + 4)
        K[idx, idx] += ke + kg
        M[idx, idx] += me
    # largest eigenvalues of (M, K): mu = 1 / w^2, accurate to round-off relative to mu (eigenvalues of (K, M)
    # near zero would have an error of round-off times the largest w^2)
    mu = eigh(M[2:, 2:], K[2:, 2:], eigvals_only=True)[::-1]
    return 1.0 / np.sqrt(mu[:n_modes])


def main():
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                                               "ref_rotating_beam.txt")
    lines = ["# Omega_bar  mode  w_bar (Hermite cubic, 160 elements; relative change against 80 elements after #)"]
    for Wbar in (0.0, 1.0, 2.0, 5.0, 10.0):
        fine = flap_frequencies(Wbar, 160)
        coarse = flap_frequencies(Wbar, 80)
        for k in range(3):
            lines.append("%5.1f %d %.10f   # %.1e" % (Wbar, k + 1, fine[k], abs(fine[k] - coarse[k]) / fine[k]))
    open(out, "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
