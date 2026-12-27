# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""Checks of the limit of the mesh size and of the detection of an incomplete CalculiX run (FreeCAD Python).

  <FreeCAD>/bin/python.exe t9_fem_guard.py            -> out/t9_fem_guard.json

(1) ccx_output_check on a synthetic crashed run (exit code 0xC0000005, empty .dat, stdout ending after the banner,
    as the bundled ccx 2.22 on the 376k-node mesh) and on a complete small run; Richardson estimate on data whose
    apparent order runs away;
(2) node-count guard: condensed_stiffness with max_nodes below the mesh size raises MeshTooLarge before CalculiX;
(3) runner (FreeCADCmd convert_runner.py) with a 3-mesh study of a small solid: without a limit; with a limit between
    the node counts of meshes 2 and 3 (mesh 3 replaced by a coarser one below the limit, recorded as 'capped');
    with a limit below mesh 1 (runner fails, error.json holds the message, exit code 1);
(4) optional (RD_T9_CRASH_DECK = folder with k_rigid.inp + mesh.inp of a deck that crashes ccx): run_ccx raises
    CcxIncomplete with the exit code and '0 of 6 load steps' (about 150 s for the 376k-node deck).
"""
import json
import os
import shutil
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
MOD = os.path.join(ROOT, "RotorDyn")
sys.path.insert(0, MOD)
import FreeCAD as App  # noqa: E402
import Part  # noqa: E402
from convert import fem  # noqa: E402

OUT = os.path.join(HERE, "out", "t9")
REP = dict(checks={}, timings={})


def check(name, ok, **kw):
    REP["checks"][name] = dict(ok=bool(ok), **kw)
    print("%-78s %s %s" % (name, "OK" if ok else "FAIL", json.dumps(kw, default=str)[:240]), flush=True)


def fresh(d):
    if os.path.exists(d):
        shutil.rmtree(d)          # own test output folder only
    os.makedirs(d)
    return d


os.makedirs(OUT, exist_ok=True)
E, nu, rho = 2.06e11, 0.3, 7850.0
D, L = 20.0, 60.0
shape = Part.makeCylinder(D / 2, L, App.Vector(0, 0, 0), App.Vector(1, 0, 0))
IN, OUTSEL = {"plane_x": {"x": L}}, {"plane_x": {"x": 0.0}}

# (1) synthetic crash record
wd = fresh(os.path.join(OUT, "synthetic_crash"))
open(os.path.join(wd, "k_rigid.dat"), "w").close()
with open(os.path.join(wd, "k_rigid.frd"), "w") as fh:
    fh.write("    1C\n")
banner = "\nCalculiX Version 2.22, Copyright(C) 1998-2024 Guido Dhondt\n\nYou are using an executable made on Mon Aug  5\n"
c = fem.ccx_output_check(wd, "k_rigid", 3221225477, banner, node_file=True, nodes=376342)
check("crash record (0xC0000005, empty .dat) detected as incomplete",
      (not c["ok"]) and any("0xC0000005" in p for p in c["problems"]) and c["dat_steps"] == 0
      and c["frd_complete"] is False, problems=c["problems"])

# Richardson estimate on non-asymptotic data whose fixed-point iteration for the order runs away
from convert.convergence import richardson  # noqa: E402
try:
    r = richardson([1, 2, 3], [0.936863, 0.936640, 0.93663], sizes=[0.95, 0.8636, 0.86])
    check("Richardson on run-away order data: no exception, no extrapolation", not r["ok"] and r["f_ext"] is None,
          p=r["p"], note=r["note"])
except Exception as e:
    check("Richardson on run-away order data: no exception, no extrapolation", False, error=repr(e))

# small complete run (also the reference node count of the guard check)
t = time.time()
wd = fresh(os.path.join(OUT, "small"))
d = fem.condensed_stiffness(shape, IN, OUTSEL, E, nu, rho, h_max=4.0, workdir=wd, name="t9", source="t9",
                            mass_condensed=True, max_nodes=0)
REP["timings"]["small_s"] = time.time() - t
c = fem.ccx_output_check(wd, "k_rigid", 0, open(os.path.join(wd, "k_rigid.log")).read(), node_file=True)
check("complete small run passes the check (6 steps, .frd end record, 'Job finished')",
      c["ok"] and c["dat_steps"] == 6 and c["frd_complete"] is True, nodes=d["mesh"]["nodes"], problems=c["problems"])
n_small = d["mesh"]["nodes"]

# (2) guard before CalculiX
wd = fresh(os.path.join(OUT, "guard"))
try:
    fem.condensed_stiffness(shape, IN, OUTSEL, E, nu, rho, h_max=4.0, workdir=wd, name="t9g", max_nodes=n_small // 2)
    check("MeshTooLarge raised before CalculiX", False)
except fem.MeshTooLarge as e:
    check("MeshTooLarge raised before CalculiX", e.nodes == n_small and not os.path.exists(os.path.join(wd, "k_rigid.inp")),
          message=str(e), nodes=e.nodes, limit=e.limit)

# (3) runner with a mesh study
FCCMD = next((os.path.join(FCBIN, f) for f in ("FreeCADCmd.exe", "freecadcmd.exe") if os.path.exists(os.path.join(FCBIN, f))),
             None)
brep = os.path.join(OUT, "cyl.brep")
shape.exportBrep(brep)


def runner(tag, max_nodes):
    wd = fresh(os.path.join(OUT, "runner_" + tag))
    job = dict(kind="user", params=None, mat=dict(E=E, nu=nu, rho=rho), h_max=6.0, h_region=3.0, couplings=["rigid"],
               workdir=wd, name="t9", result=os.path.join(wd, "support.json"), mass_condensed=False,
               max_nodes=max_nodes, mesh_study=[[6.0, 3.0], [6.0, 3.0 / 1.4], [6.0, 3.0 / 1.4 ** 2]], brep=brep,
               inner_sel=IN, outer_sel=OUTSEL, regions=[[{"slab_x": [0.0, L]}, 3.0]], source="t9 cylinder")
    jp = os.path.join(wd, "job.json")
    json.dump(job, open(jp, "w"), indent=1)
    env = dict(os.environ, RD_CONVERT_JOB=jp, RD_MOD_DIR=MOD)
    shutil.copy(os.path.join(MOD, "rdgui", "convert_runner.py"), wd)         # as rdgui/convertjobs.py does
    t0 = time.time()
    p = subprocess.run([FCCMD, "convert_runner.py"], cwd=wd, env=env, capture_output=True, encoding="utf-8",
                       errors="replace")
    REP["timings"]["runner_%s_s" % tag] = time.time() - t0
    res = json.load(open(job["result"])) if os.path.exists(job["result"]) else None
    err = json.load(open(os.path.join(wd, "error.json"))) if os.path.exists(os.path.join(wd, "error.json")) else None
    return p.returncode, res, err, p.stdout


rc, res, err, _ = runner("nolimit", 0)
rows = res["mesh_study"]["rows"] if res else []
n = [r["nodes"] for r in rows]
check("runner, 3-mesh study without a limit", rc == 0 and len(n) == 3 and n[0] < n[1] < n[2], nodes=n, error=err)
if len(n) == 3:
    lim = (n[1] + n[2]) // 2
    rc, res, err, _ = runner("cap", lim)
    rows = res["mesh_study"]["rows"] if res else []
    cap = rows[2].get("capped") if len(rows) == 3 else None
    h = [r["h_region"] for r in rows]
    check("runner, limit between meshes 2 and 3: mesh 3 replaced by a coarser one under the limit",
          rc == 0 and cap is not None and rows[2]["nodes"] <= lim and h[1] > h[2] > 3.0 / 1.4 ** 2
          and rows[2]["nodes"] > n[1] and res["mesh_study"]["capped"][0]["mesh"] == 3,
          limit=lim, nodes=[r["nodes"] for r in rows], h_region=h, capped=cap, error=err)
    REP["cap_study"] = dict(limit=lim, rows=rows, capped=res["mesh_study"]["capped"] if res else None)
    rc, res, err, out = runner("below_mesh1", n[0] // 2)
    check("runner, limit below mesh 1: exit code 1, error.json with the message, RDERROR line on stdout",
          rc == 1 and res is None and err is not None and "already has" in err["error"] and "RDERROR" in out,
          rc=rc, error=err and err["error"])

# (4) optional: the real crash deck
deck = os.environ.get("RD_T9_CRASH_DECK")
if deck:
    wd = fresh(os.path.join(OUT, "crash_deck"))
    for f in ("k_rigid.inp", "mesh.inp"):
        shutil.copy(os.path.join(deck, f), wd)
    t0 = time.time()
    try:
        fem.run_ccx(wd, "k_rigid", node_file=True, nodes=int(os.environ.get("RD_T9_CRASH_NODES", "0")) or None)
        check("real crash deck: CcxIncomplete raised", False)
    except fem.CcxIncomplete as e:
        check("real crash deck: CcxIncomplete raised", "0 of 6 load steps" in str(e), message=str(e))
    REP["timings"]["crash_deck_s"] = time.time() - t0
    for f in ("k_rigid.frd", "mesh.inp"):          # large files of the own test folder
        p = os.path.join(wd, f)
        if os.path.exists(p):
            os.remove(p)

REP["ok"] = all(v["ok"] for v in REP["checks"].values())
with open(os.path.join(HERE, "out", "t9_fem_guard.json"), "w") as fh:
    json.dump(REP, fh, indent=1, default=str)
print("ALL OK" if REP["ok"] else "FAILED")
sys.exit(0 if REP["ok"] else 1)
