# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""Unit checks of the numpy-only parts (analytic.py, support_format.py).  python t5_analytic_unit.py"""
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
def _rdstudio_root(here):
    """RDSTUDIO_ROOT, else the first folder above here that holds the workbench (source tree or package)."""
    d = os.environ.get("RDSTUDIO_ROOT") or here
    while not os.path.isfile(os.path.join(d, "RotorDyn", "rdgui", "locations.py")):
        if os.path.dirname(d) == d:
            raise RuntimeError("RotorDyn Studio root not found above %s: set RDSTUDIO_ROOT" % here)
        d = os.path.dirname(d)
    return os.path.abspath(d)


ROOT = _rdstudio_root(HERE)
sys.path.insert(0, os.path.join(ROOT, "RotorDyn"))
from convert import analytic as an, support_format as sf  # noqa: E402

fails = []


def check(name, a, b, tol):
    e = abs(a - b) / max(abs(b), 1e-300)
    print("%-55s %.6g vs %.6g  rel %.2e %s" % (name, a, b, e, "ok" if e <= tol else "FAIL"))
    if e > tol:
        fails.append(name)


E = 2.06e11
# 1 frame model = closed form (Euler-Bernoulli), several rib counts and aspect ratios
for n, b, h in ((12, 1.9e-3, 1.9e-3), (8, 2e-3, 3e-3), (5, 3e-3, 1.5e-3)):
    fr, r = an.cage_frame(n, b, h, 0.03, 0.025, E, 0.3)
    K = fr.condense(r, False)
    check("cage frame vs closed form N=%d b=%g h=%g" % (n, b, h), K[1, 1], an.cage_closed_form(n, b, h, 0.03, E), 1e-12)
    check("  isotropy kzz/kyy", K[2, 2], K[1, 1], 1e-12)
check("closed form of square ribs = N E b^4 / L^3", an.cage_closed_form(12, 1.9e-3, 1.9e-3, 32e-3, E),
      12 * E * 1.9e-3 ** 4 / 32e-3 ** 3, 1e-12)
# 2 centre of stiffness of guided ribs = rib mid-span; tilt there = N/2 (EA r^2/L + E (Ir+It)/L)
fr, r = an.cage_frame(12, 1.9e-3, 1.9e-3, 0.032, 0.0245, E, 0.3)
K = fr.condense(r, False)
check("x_c of guided ribs = L/2", an.stiffness_centre_x(K), 0.016, 1e-12)
Kc = an.shift_reference(K, [0.016, 0, 0])
A, I = 1.9e-3 ** 2, 1.9e-3 ** 4 / 12
check("tilt at mid-span", Kc[5, 5], 6 * (E * A * 0.0245 ** 2 / 0.032 + E * 2 * I / 0.032), 1e-12)
check("coupling at mid-span ~ 0", abs(Kc[1, 5]) + 1.0, 1.0, 1e-9)
# 3 strut frame, rigid rings: (N/2)(EA/L + 12 E I_ip / L^3)
segs = [(1.0, 0.015, 0.006)]
fr, r = an.strut_frame_rigid(6, 0.059, 0.134, 7e10, 0.33, segs)
K = fr.condense(r, False)
L = 0.075
check("strut frame rigid (EB)", K[1, 1], 3 * (7e10 * 0.015 * 0.006 / L + 12 * 7e10 * 0.015 * 0.006 ** 3 / 12 / L ** 3), 1e-12)
# 4 flexible ring with a very stiff ring -> rigid-ring value
fr, r = an.strut_frame_rigid(6, 0.059, 0.134, 7e10, 0.33, segs)
k_rigid = fr.condense(r, True)[1, 1]
k_flex = an.strut_frame_flexring(6, 0.059, 0.134, 7e10, 0.33, segs, 0.5, 0.5)["k_eff"]
check("flexring with huge ring -> rigid ring (2 %)", k_flex, k_rigid, 2e-2)
# 5 coordinates of the lateral model: b = -ry, tz = rz
K6 = np.diag([1.0, 2.0, 3.0, 4.0, 5.0, 6.0])
K6[1, 5] = K6[5, 1] = 0.7
K6[2, 4] = K6[4, 2] = -0.9
K4 = sf.lateral_block(K6)
check("K4[v,tz] = K6[y,rz]", K4[0, 2], 0.7, 1e-15)
check("K4[w,b] = -K6[z,ry]", K4[1, 3], 0.9, 1e-15)
check("K4[b,b] = K6[ry,ry]", K4[3, 3], 5.0, 1e-15)
# 6 link equivalent of the cage: x_c and zero residual
fr, r = an.cage_frame(12, 1.9e-3, 1.9e-3, 0.032, 0.0245, E, 0.3, x_rib0=0.012, x_ref=0.006)
le = sf.link_equivalent(fr.condense(r, True))
check("link: dx_centre (ref at 6 mm, ribs 12..44 mm)", le["dx_centre_m"], 0.022, 1e-9)
check("link: residual coupling ~ 0", le["coupling_residual"] + 1.0, 1.0, 1e-9)
print("FAILURES:", fails if fails else "none")
sys.exit(1 if fails else 0)
