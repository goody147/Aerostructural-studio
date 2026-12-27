# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""Template geometry and analytic checks (fast, no FEM).  Run: <FreeCAD>/bin/python.exe t1_templates.py"""
import json
import os
import sys

FCBIN = os.environ.get("RD_FREECAD_BIN") or os.path.dirname(sys.executable)   # run with <FreeCAD>/bin/python.exe
sys.path.append(FCBIN)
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
import numpy as np  # noqa: E402
from convert import templates, fem, api, support_format as sf  # noqa: E402


def rib_stiffness(n=12, E=2.06e11, b=1.9e-3, h=1.9e-3, L=32e-3):
    """Lateral stiffness [N/m] of N guided ribs between rigid rings, the value of the rig study for its cage."""
    return n * E * b * h * (b * b + h * h) / (2.0 * L ** 3)


out = {}
for nm, t in (("cage", templates.squirrel_cage()),
              ("cage_ribs_only", templates.cage_ribs_only()),
              ("strut_rigid", templates.strut_frame()),
              ("strut_casing", templates.strut_frame(casing_t=6.0, casing_half=60.0)),
              ("housing", templates.bearing_housing())):
    sh = t["shape"]
    inner = fem.select_faces(sh, t["inner"])
    outer = fem.select_faces(sh, t["outer"])
    regs = [fem.select_faces(sh, s) for s, _ in t["regions"]]
    r = dict(type=sh.ShapeType, valid=sh.isValid(), solids=len(sh.Solids), faces=len(sh.Faces),
             volume_mm3=sh.Volume, inner=inner, outer=outer, region_faces=[len(x) for x in regs])
    an = {k: v for k, v in t["analytic"].items() if k != "K6"}
    for k, K in t["analytic"].get("K6", {}).items():
        K = np.asarray(K)
        an[k] = dict(kyy=K[1, 1], kzz=K[2, 2], kxx=K[0, 0], krz=K[5, 5], k_y_rz=K[1, 5])
        an[k]["link"] = {kk: v for kk, v in sf.link_equivalent(K).items() if kk in ("dx_centre_m", "k_free_tilt")}
    r["analytic"] = an
    out[nm] = r
out["rib_stiffness"] = rib_stiffness()
print(json.dumps(out, indent=1, default=float))
os.makedirs(os.path.join(HERE, "out"), exist_ok=True)
with open(os.path.join(HERE, "out", "t1_templates.json"), "w") as fh:
    json.dump(out, fh, indent=1, default=float)
