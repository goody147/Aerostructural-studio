# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""Converter self-test on a solid cantilever cylinder (D = 20 mm, L = 200 mm, steel): the tip face is the 'inner'
interface (rigid / distributing coupling to a node at the tip centre), the root face is fixed.  Compare the 6x6
with Timoshenko beam theory.  Run:  <FreeCAD>/bin/python.exe t0_cantilever.py"""
import json
import math
import os
import sys

FCBIN = os.environ.get("RD_FREECAD_BIN") or os.path.dirname(sys.executable)   # run with <FreeCAD>/bin/python.exe
sys.path.append(FCBIN)
def _rdstudio_root(here):
    """RDSTUDIO_ROOT, else the first folder above here that holds the workbench (source tree or package)."""
    d = os.environ.get("RDSTUDIO_ROOT") or here
    while not os.path.isfile(os.path.join(d, "RotorDyn", "rdgui", "locations.py")):
        if os.path.dirname(d) == d:
            raise RuntimeError("RotorDyn Studio root not found above %s: set RDSTUDIO_ROOT" % here)
        d = os.path.dirname(d)
    return os.path.abspath(d)


ROOT = _rdstudio_root(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "RotorDyn"))
import numpy as np
import FreeCAD as App
import Part
from convert import fem

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out", "t0")
D, L = 20.0, 200.0
E, nu, rho = 2.06e11, 0.3, 7850.0
shape = Part.makeCylinder(D / 2, L, App.Vector(0, 0, 0), App.Vector(1, 0, 0))
h = float(sys.argv[1]) if len(sys.argv) > 1 else 3.0
res = fem.condensed_stiffness(shape, {"plane_x": {"x": L}}, {"plane_x": {"x": 0.0}}, E, nu, rho, h_max=h,
                              couplings=("rigid", "distributing"), workdir=OUT, name="cant",
                              source="t0 cantilever")
I = math.pi * (D * 1e-3) ** 4 / 64
A = math.pi * (D * 1e-3) ** 2 / 4
Lm = L * 1e-3
G = E / (2 * (1 + nu))
kap = 6 * (1 + nu) / (7 + 6 * nu)
ph = 12 * E * I / (kap * G * A * Lm * Lm)
ref = {"kxx": E * A / Lm, "kyy": 12 * E * I / (Lm ** 3 * (1 + ph)), "k_y_rz": -6 * E * I / (Lm ** 2 * (1 + ph)),
       "krz": (4 + ph) * E * I / (Lm * (1 + ph)), "krx": G * math.pi * (D * 1e-3) ** 4 / 32 / Lm}
out = {"beam": ref, "mesh": res["mesh"], "timings": res["timings_s"]}
for cp, K in res["K"].items():
    K = np.array(K)
    out[cp] = {"kxx": K[0, 0], "kyy": K[1, 1], "kzz": K[2, 2], "k_y_rz": K[1, 5], "krz": K[5, 5], "krx": K[3, 3],
               "asym": float(np.abs(K - K.T).max() / np.abs(K).max())}
    out[cp]["ratio"] = {k: out[cp][k] / ref[k] for k in ref}
print(json.dumps(out, indent=1))
fem.save_json(res, os.path.join(OUT, "support.json"))
