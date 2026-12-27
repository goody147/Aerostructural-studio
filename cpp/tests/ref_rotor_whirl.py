# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
#
# ref_rotor_whirl.py - reference whirl eigenvalues of a shaft with an overhung disk on two isotropic damped bearings,
# computed independently of the multibody core with the linear rotordynamics model of an axisymmetric rotor in an
# inertial frame: Euler-Bernoulli Hermite elements with rotary inertia and gyroscopic matrices, a rigid disk and
# bearings with stiffness and damping fixed in the inertial frame.
#
# With complex coordinates r = v + i w (displacement) and rho = v' + i w' (slope), spin Omega about +x,
#   M q'' + (C - i Omega G) q' + K q = 0,
# where G holds the polar inertia (shaft i_p per length, disk J_p). An eigenvalue s with Im s > 0 is a forward whirl.
# In a frame turning with the shaft, r_rot = r exp(-i Omega t), so the eigenvalues are s_rot = s - i Omega; the
# multibody test solves the real equations in that frame and finds s_rot and its conjugate.
#
#   python ref_rotor_whirl.py [output file]       (default: ref_rotor_whirl.txt beside this script)
import os
import sys

import numpy as np

# rotor data (SI): steel shaft d = 50 mm, L = 1 m; disk at x = 0.3 m; bearings at x = 0 and x = 1 m
L, EI, m, i_d = 1.0, 6.44e4, 15.4, 2.41e-3
i_p = 2.0 * i_d
x_disk, m_d, Jp_d, Jd_d = 0.3, 20.0, 0.4, 0.2
k_b, c_b = 1.0e7, 1.0e3
SPEEDS = [0.0, 300.0, 1000.0, 3000.0]
N_MODES = 8


def matrices(n_el):
    h = L / n_el
    n = 2 * (n_el + 1)
    K = np.zeros((n, n))
    M = np.zeros((n, n))
    G = np.zeros((n, n))
    C = np.zeros((n, n))
    ke = EI / h**3 * np.array([[12, 6 * h, -12, 6 * h], [6 * h, 4 * h * h, -6 * h, 2 * h * h],
                               [-12, -6 * h, 12, -6 * h], [6 * h, 2 * h * h, -6 * h, 4 * h * h]])
    mt = m * h / 420.0 * np.array([[156, 22 * h, 54, -13 * h], [22 * h, 4 * h * h, 13 * h, -3 * h * h],
                                   [54, 13 * h, 156, -22 * h], [-13 * h, -3 * h * h, -22 * h, 4 * h * h]])
    S = 1.0 / (30.0 * h) * np.array([[36, 3 * h, -36, 3 * h], [3 * h, 4 * h * h, -3 * h, -h * h],
                                     [-36, -3 * h, 36, -3 * h], [3 * h, -h * h, -3 * h, 4 * h * h]])
    for e in range(n_el):
        idx = slice(2 * e, 2 * e + 4)
        K[idx, idx] += ke
        M[idx, idx] += mt + i_d * S
        G[idx, idx] += i_p * S
    j = int(round(x_disk / h))
    assert abs(j * h - x_disk) < 1e-12
    M[2 * j, 2 * j] += m_d
    M[2 * j + 1, 2 * j + 1] += Jd_d
    G[2 * j + 1, 2 * j + 1] += Jp_d
    for j in (0, n_el):
        K[2 * j, 2 * j] += k_b
        C[2 * j, 2 * j] += c_b
    return K, M, G, C


def eigenvalues(Omega, n_el):
    K, M, G, C = matrices(n_el)
    n = K.shape[0]
    Mi = np.linalg.inv(M)
    A = np.zeros((2 * n, 2 * n), dtype=complex)
    A[:n, n:] = np.eye(n)
    A[n:, :n] = -Mi @ K
    A[n:, n:] = -Mi @ (C - 1j * Omega * G)
    s = np.linalg.eigvals(A)
    s_rot = s - 1j * Omega
    s_rot = s_rot[np.argsort(np.abs(s_rot.imag) + 1e-9 * s_rot.real)]
    return s, s_rot


def main():
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                                              "ref_rotor_whirl.txt")
    lines = ["# whirl eigenvalues in the frame turning with the shaft, s_rot = s - i Omega (rad/s), 160 elements",
             "# Omega  k  Re(s_rot)  Im(s_rot)  Re(s)  Im(s)  (s: inertial frame; Im s > 0 forward whirl)"]
    for W in SPEEDS:
        s, s_rot = eigenvalues(W, 160)
        _, s_rot2 = eigenvalues(W, 320)
        # lowest N_MODES by |Im s_rot| among the complex modes; mesh check against 320 elements
        sel = s_rot[:N_MODES]
        diff = max(np.min(np.abs(s_rot2 - z)) / abs(z) for z in sel)
        print(f"Omega {W:7.1f} rad/s: lowest |Im s_rot| {np.abs(sel.imag).round(4)}; 160 vs 320 elements: {diff:.1e}")
        for k, z in enumerate(sel):
            zi = z + 1j * W
            lines.append(f"{W:.1f} {k} {z.real:.12e} {z.imag:.12e} {zi.real:.12e} {zi.imag:.12e}")
    with open(out, "w", newline="\n") as f:
        f.write("\n".join(lines) + "\n")
    print("written", out)


if __name__ == "__main__":
    main()
