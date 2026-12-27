# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
#
# ref_typical_section.py - typical section with Theodorsen's airloads for C(k) = 1, the reference of the unsteady
# airload checks of t_aero, computed independently of the core.
#
# Rigid flat plate of semichord b in a uniform stream U, plunge h (positive down) and pitch alpha (nose up) about the
# elastic axis at e b aft of the mid-chord, on springs k_h and k_alpha; per unit span the mass m and the moment of
# inertia I_alpha about the elastic axis, the mass center x_alpha b aft of the elastic axis, S = m x_alpha b
# (Theodorsen 1935; Bisplinghoff, Ashley and Halfman 1955, sections 5-6):
#     m h'' + S alpha'' + k_h h = -L,   S h'' + I_alpha alpha'' + k_alpha alpha = M
#     L = pi rho b^2 (h'' + U alpha' - b e alpha'') + 2 pi rho U b w
#     M = pi rho b^2 (b e h'' - U b (1/2 - e) alpha' - b^2 (1/8 + e^2) alpha'') + 2 pi rho U b^2 (e + 1/2) w
#     w = h' + U alpha + b (1/2 - e) alpha'   (normal velocity at the 3/4 chord)
# with the lift deficiency function C(k) = 1.
#
# Output (tests/ref_typical_section.txt):
#   params: b, rho, m, e, x_alpha, r_alpha^2, omega_h, omega_alpha (I_alpha = m r_alpha^2 b^2, k_h = m omega_h^2,
#   k_alpha = I_alpha omega_alpha^2);
#   eigen: the four eigenvalues of the first-order system at each speed, sorted by imaginary part and real part;
#   flutter: the speed at which the largest real part of the eigenvalues is zero (bisection);
#   response: the free response to the initial plunge rate h'(0) = hd0 at the speed Ut (0.8 of the flutter speed),
#   exact solution from the eigen decomposition: t, h, alpha.
#
#   python ref_typical_section.py [output file]
import os
import sys

import numpy as np

B, RHO = 0.15, 1.225
MU = 20.0                       # mass ratio m / (pi rho b^2)
E, XA, RA2 = -0.4, 0.2, 0.25    # elastic axis at 30 % chord, mass center at 40 % chord
WA = 2.0 * np.pi * 10.0
WH = 0.5 * WA
M = MU * np.pi * RHO * B * B
IA = M * RA2 * B * B
S = M * XA * B
KH, KA = M * WH * WH, IA * WA * WA
SPEEDS = [0.0, 5.0, 10.0, 15.0, 20.0, 25.0, 30.0]


def system(U):
    """first-order matrix A of x' = A x, x = [h, alpha, h', alpha']"""
    q = np.pi * RHO * B * B
    c = 2.0 * np.pi * RHO * U * B
    # aerodynamic lift L = La2 q'' + La1 q' + La0 q and moment M = Ma2 q'' + Ma1 q' + Ma0 q, q = [h, alpha]
    La2 = np.array([q, -q * B * E])
    La1 = np.array([c, q * U + c * B * (0.5 - E)])
    La0 = np.array([0.0, c * U])
    Ma2 = np.array([q * B * E, -q * B * B * (0.125 + E * E)])
    Ma1 = np.array([c * B * (E + 0.5), -q * U * B * (0.5 - E) + c * B * B * (E + 0.5) * (0.5 - E)])
    Ma0 = np.array([0.0, c * B * (E + 0.5) * U])
    # [m S; S I] q'' + K q = [-L; M]  ->  (Ms + Ma) q'' + Ca q' + (K + Ka) q = 0
    Mt = np.array([[M, S], [S, IA]]) + np.vstack([La2, -Ma2])
    Ct = np.vstack([La1, -Ma1])
    Kt = np.diag([KH, KA]) + np.vstack([La0, -Ma0])
    Mi = np.linalg.inv(Mt)
    A = np.zeros((4, 4))
    A[0:2, 2:4] = np.eye(2)
    A[2:4, 0:2] = -Mi @ Kt
    A[2:4, 2:4] = -Mi @ Ct
    return A


def eig_sorted(U):
    s = np.linalg.eigvals(system(U))
    return sorted(s, key=lambda z: (abs(z.imag), z.real, z.imag))


def flutter_speed():
    lo, hi = 0.0, 5.0
    while max(z.real for z in eig_sorted(hi)) < 0.0:
        lo, hi = hi, 2.0 * hi
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if max(z.real for z in eig_sorted(mid)) < 0.0:
            lo = mid
        else:
            hi = mid
        if hi - lo < 1e-13 * hi:
            break
    return 0.5 * (lo + hi)


def response(U, hd0, times):
    s, V = np.linalg.eig(system(U))
    x0 = np.array([0.0, 0.0, hd0, 0.0])
    c = np.linalg.solve(V, x0)
    out = []
    for t in times:
        x = (V @ (c * np.exp(s * t))).real
        out.append((t, x[0], x[1]))
    return out


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                                              'ref_typical_section.txt')
    UF = flutter_speed()
    Ut, hd0 = 0.8 * UF, -1e-3
    times = [0.05 * k for k in range(1, 11)]
    with open(path, 'w', newline='\n') as f:
        f.write('# typical section with Theodorsen airloads, C(k) = 1 (ref_typical_section.py)\n')
        f.write('params %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n' % (B, RHO, M, E, XA, RA2, WH, WA))
        f.write('eigen %d\n' % len(SPEEDS))
        for U in SPEEDS:
            f.write('%.17g' % U + ''.join(' %.17g %.17g' % (z.real, z.imag) for z in eig_sorted(U)) + '\n')
        f.write('flutter %.17g\n' % UF)
        f.write('response %.17g %.17g %d\n' % (Ut, hd0, len(times)))
        for t, h, a in response(Ut, hd0, times):
            f.write('%.17g %.17g %.17g\n' % (t, h, a))
    print('flutter speed %.6f m/s (U / (b omega_alpha) = %.4f)' % (UF, UF / (B * WA)))
    for U in SPEEDS:
        print('U %5.1f: ' % U + '  '.join('%10.4f%+10.4fi' % (z.real, z.imag) for z in eig_sorted(U)))


if __name__ == '__main__':
    main()
