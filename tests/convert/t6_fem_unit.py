# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""Unit checks of the converter (FreeCAD Python: fem.py imports FreeCAD).

  <FreeCAD>/bin/python.exe t6_fem_unit.py          -> out/t6_fem_unit.json

(1) Richardson-type estimate: synthetic f = f_inf + C h^p on uniform and non-uniform refinement recovers p and
    f_inf; oscillatory and non-asymptotic data give no extrapolation;
(2) consistent tet10 mass of a straight-sided element (exact barycentric integration): symmetric, sum 1, row sums
    -1/20 (corners) and +1/5 (midside nodes) as the textbook element;
(3) condensed (Guyan) mass through CalculiX: solid steel cantilever D 20 mm x L 200 mm, root face fixed, tip face as
    the rigid inner interface: axial Guyan mass vs m/3 (linear static shape), lateral (tip rotation held) vs 13/35 m
    (clamped-guided Euler-Bernoulli shape), torsional vs Ip/3;
(4) support_format.link_arguments / split_masses on a stored FEM result;
(5) programs that the converter starts: output, exit code, time limit, power throttling of Windows switched off.
"""
import json
import math
import os
import subprocess
import sys
import time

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
import FreeCAD as App  # noqa: E402
import Part  # noqa: E402
from convert import api, fem, process, support_format as sf  # noqa: E402
from convert.convergence import richardson  # noqa: E402

REP = dict(checks={})


def check(name, val, tol, **kw):
    ok = bool(abs(val) <= tol)
    REP["checks"][name] = dict(value=val, tol=tol, ok=ok, **kw)
    print("%-70s %.3e %s" % (name, val, "OK" if ok else "FAIL"))


# (1) Richardson
for hs in ([1.0, 0.7, 0.5], [1.0, 0.5, 0.25], [0.95, 0.633, 0.475]):
    f = [2.0 + 0.3 * h ** 1.7 for h in hs]
    r = richardson([1, 2, 3], f, sizes=hs)
    check("Richardson p (h %s)" % hs, r["p"] - 1.7, 1e-9)
    check("Richardson f_ext (h %s)" % hs, r["f_ext"] - 2.0, 1e-12)
r = richardson([1, 2, 3], [1.0, 0.9, 0.95], sizes=[1, 0.7, 0.5])
check("oscillatory data: no extrapolation", 0.0 if (not r["ok"] and r["f_ext"] is None) else 1.0, 0.0)
r = richardson([89128, 204167, 357841], [0.9080, 0.9013, 0.8967], sizes=[0.95, 0.633, 0.475])
REP["sharp_cage"] = r
check("sharp cage: apparent order below 0.2, no extrapolation", 0.0 if not r["ok"] else 1.0, 0.0,
      p=r["p"])

# (2) tet10 reference mass
M = fem._tet10_mass_ref()
check("tet10 mass symmetric", float(np.abs(M - M.T).max()), 1e-15)
check("tet10 mass sum = 1", float(M.sum() - 1.0), 1e-14)
rs = M.sum(1)
check("tet10 corner row sums = -1/20", float(np.abs(rs[:4] + 0.05).max()), 1e-14)
check("tet10 midside row sums = 1/5", float(np.abs(rs[4:] - 0.2).max()), 1e-14)

# (3) Guyan mass of a cantilever
L, D, rho = 200.0, 20.0, 7850.0
cyl = Part.makeCylinder(D / 2, L, App.Vector(0, 0, 0), App.Vector(1, 0, 0))
wd = os.path.join(HERE, "out", "t6_cantilever")
d = api.fem_support_shape(cyl, {"plane_x": {"x": L}}, {"plane_x": {"x": 0.0}}, dict(E=2.06e11, nu=0.3, rho=rho),
                          h_max=4.0, couplings=("rigid",), workdir=wd, name="cantilever", mass_condensed=True)
mc = d["mass_condensed"]
m = d["mass"]["m_kg"]
Ip = d["mass"]["inertia_cg_kgm2"][0][0]
M6 = np.asarray(mc["M6"])
REP["cantilever"] = dict(m=m, Ip=Ip, M6_diag=np.diag(M6).tolist(), nodes=d["mesh"]["nodes"],
                         m_mesh_over_solid=mc["m_mesh_over_solid"])
check("mesh mass / solid mass (curved tet10, 64-point rule)", mc["m_mesh_over_solid"] - 1.0, 1e-3)
check("cantilever Guyan axial mass / (m/3) - 1", M6[0, 0] / (m / 3) - 1.0, 1e-2)
check("cantilever Guyan torsional inertia / (Ip/3) - 1", M6[3, 3] / (Ip / 3) - 1.0, 1e-2)
# lateral: unit tip translation with the tip rotation held (the 6x6 condensed mass is for unit motions of each
# reference dof with the others held): clamped-guided cubic shape, Guyan mass 13/35 m (Euler-Bernoulli)
check("cantilever Guyan lateral mass, tip rotation held / (13/35 m) - 1 (L/D 10: shear and rotary inertia small)",
      0.5 * (M6[1, 1] + M6[2, 2]) / (13.0 / 35.0 * m) - 1.0, 2e-2)

# (4) link arguments and masses of the stored result of the cage
from rdgui import locations  # noqa: E402
dd = json.load(open(locations.ref("cage_h0.95_3_support.json")))
k4 = np.asarray(sf.link_arguments(dd, "rigid", "4x4 at reference point")["k4"])
check("4x4 block of the link = stored block", float(np.abs(k4 - np.asarray(dd["K4_rdcore"]["rigid"])).max()), 0.0)
kc = np.asarray(sf.link_arguments(dd, "rigid", "centre of stiffness")["k4"])
check("centre-of-stiffness 4x4 vs full 4x4 (residual coupling 2.5e-5)", float(np.abs(kc - k4).max() / np.abs(k4).max()),
      1e-4)
kf = np.asarray(sf.link_arguments(dd, "rigid", "4x4 at reference point", flip=True)["k4"])
check("flip: coupling terms change sign, diagonal the same", float(np.abs(kf[0, 2] + k4[0, 2])
                                                                   + np.abs(kf[0, 0] - k4[0, 0])),
      1e-9 * abs(k4[0, 0]))
sm = sf.split_masses(dd, "lumped", 0.006, 0.006)
check("lumped split: all mass outside", sm["outer"]["m"] - dd["mass"]["m_kg"], 0.0)

# (5) programs started by the converter
r = process.run([sys.executable, "-c", "import sys; print('out'); sys.stderr.write('err'); sys.exit(3)"],
                encoding="utf-8")
right = (r.returncode, r.stdout, r.stderr) == (3, "out\n", "err")
check("started program: output and exit code", 0.0 if right else 1.0, 0.0)
t0, late = time.time(), 0.0
try:
    process.run([sys.executable, "-c", "import time; time.sleep(60)"], timeout=1)
except subprocess.TimeoutExpired:
    late = time.time() - t0
check("started program: stopped at its time limit of 1 s", late - 1.0, 0.99, seconds=late)
if process.full_speed():                                # this process; False where the system has no such property
    p = subprocess.Popen([sys.executable, "-c", "input()"], stdin=subprocess.PIPE)
    before, done, after = process.throttling(p.pid), process.full_speed(p.pid), process.throttling(p.pid)
    p.communicate(b"\n")
    check("started program: power throttling of Windows switched off", 0.0 if done and after == (1, 0) else 1.0, 0.0,
          before=before, after=after, this_process=process.throttling())
REP["ok"] = all(c["ok"] for c in REP["checks"].values())
with open(os.path.join(HERE, "out", "t6_fem_unit.json"), "w") as fh:
    json.dump(REP, fh, indent=1, default=float)
print("ok:", REP["ok"])
