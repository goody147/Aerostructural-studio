# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
# FEM conversion of one support, run in a separate FreeCADCmd process by the "Convert to equivalent model" panel:
#   set RD_CONVERT_JOB=<job.json>  RD_MOD_DIR=<.../RotorDyn>;  FreeCADCmd.exe convert_runner.py
# job.json: kind (cage | strut | user), params (template kwargs, mm), mat (E, nu, rho), h_max, h_region,
# couplings, workdir, name, result, mass_condensed (bool), max_nodes (node-count guard, default
# convert.fem.MAX_NODES = RD_FEM_MAX_NODES or 300,000; 0 = none);
#   kind = user: brep, inner_sel / outer_sel (fem.select_faces selectors: {"faces": [...]}, {"cylinder": ...},
#                {"plane_x": ...}, {"plane": ...}), regions [[selector, size_mm], ...], source;
#                (jobs with inner / outer face-name lists are accepted too)
#   mesh_study: [[h_max, h_region], ...] (3 meshes, coarse -> fine): one conversion per mesh in workdir/mesh<k>,
#                the result is the finest mesh with 'mesh_study' (table + Richardson estimate) added.  A study
#                mesh above max_nodes is replaced by a coarser one sized for about 0.97 max_nodes (node count
#                ~ h^-p fitted on the meshes already made); the row records the planned and the used size.
# Prints "PROGRESS <fraction> <text>" lines and writes the rdstudio-support/1 result to job['result'].
# Status file <workdir>/status.json (last progress line, pid, time) and, on failure, <workdir>/error.json
# (message, type, traceback): the panel reads error.json, so the message survives a lost stdout.  When the
# parent (GUI) goes away and stdout breaks, the runner continues and still writes the result.
import json
import math
import os
import sys
import time
import traceback

sys.dont_write_bytecode = bool(os.environ.get("PYTHONDONTWRITEBYTECODE"))        # FreeCAD does not read this variable
sys.path.insert(0, os.environ.get("RD_MOD_DIR", ""))
_STDOUT_OK = [True]
_WORKDIR = [None]


def _status(f, txt):
    if _WORKDIR[0]:
        now = time.strftime("%Y-%m-%d %H:%M:%S")
        try:
            with open(os.path.join(_WORKDIR[0], "status.json"), "w", encoding="utf-8") as fh:
                json.dump(dict(fraction=f, text=txt, pid=os.getpid(), time=now), fh)
            with open(os.path.join(_WORKDIR[0], "progress.log"), "a", encoding="utf-8") as fh:
                fh.write("%s %.3f %s\n" % (now, f, txt))
        except OSError:
            pass


def progress(f, txt):
    _status(f, txt)
    if _STDOUT_OK[0]:
        try:
            print("PROGRESS %.3f %s" % (f, txt), flush=True)
        except (OSError, ValueError):          # parent gone (pipe closed): only status.json
            _STDOUT_OK[0] = False


def one(job, h_max, h_region, workdir, f0=0.1, f1=1.0):
    from convert import api, templates
    import Part
    os.makedirs(workdir, exist_ok=True)
    mc = bool(job.get("mass_condensed", False))
    mx = job.get("max_nodes")
    if job["kind"] in ("cage", "strut"):
        t = (templates.squirrel_cage if job["kind"] == "cage" else templates.strut_frame)(mat=job["mat"],
                                                                                          **job["params"])
        progress(f0, "meshing (gmsh) and %d CalculiX runs of 6 load cases, h_max %g mm" % (len(job["couplings"]),
                                                                                         h_max))
        d = api.fem_support(t, h_max=h_max, h_region=h_region, couplings=tuple(job["couplings"]), workdir=workdir,
                            name=job["name"], mass_condensed=mc, max_nodes=mx)
        try:
            d["analytic"] = {k: v for k, v in api.analytic_support(t)["link"].items()}
        except Exception:
            pass
        return d
    sh = Part.Shape()
    sh.read(job["brep"])
    sols = sh.Solids
    shape = sols[0] if len(sols) == 1 else sh
    inner = job.get("inner_sel") or {"faces": job["inner"]}
    outer = job.get("outer_sel") or {"faces": job["outer"]}
    regions = [(sel, (h_region if h_region else size)) for sel, size in job.get("regions") or []]
    progress(f0, "meshing (gmsh) and %d CalculiX runs of 6 load cases, h_max %g mm" % (len(job["couplings"]), h_max))
    d = api.fem_support_shape(shape, inner, outer, job["mat"], h_max=h_max, regions=regions,
                              couplings=tuple(job["couplings"]), workdir=workdir, name=job["name"],
                              source=job.get("source", "user solid"), mass_condensed=mc, max_nodes=mx)
    d["selectors"] = dict(inner=inner, outer=outer, regions=job.get("regions") or [])
    return d


def summary(d):
    key = "rigid" if "rigid" in d["link"] else next(iter(d["link"]))
    le = d["link"][key]
    return dict(nodes=d["mesh"]["nodes"], tets=d["mesh"]["tets"], h_max=d["mesh"]["h_max_mm"],
                kyy=le["k"][0][0], kzz=le["k"][1][1], kt=le["kt"][0][0], x_c=le["x_centre_m"],
                k_free_tilt=le["k_free_tilt"], k_axial=le["k_axial"], k_torsion=le["k_torsion"],
                m_inner=(d.get("mass_condensed") or {}).get("m_inner"), t_total=d["timings_s"].get("total_s"))


def capped_size(made, h_try, n_try, limit, target=0.97):
    """Size for about target * limit nodes, from node count ~ C h^-p fitted on (h, nodes) of the meshes made and
    the rejected try (h_try, n_try).  made = [(h, nodes), ...] (coarse -> fine)."""
    pts = list(made) + [(h_try, n_try)]
    if len(pts) >= 2:
        (h1, n1), (h2, n2) = pts[-2], pts[-1]
        p = math.log(n2 / n1) / math.log(h1 / h2) if h1 != h2 and n1 > 0 and n2 > n1 else 2.0
        p = min(max(p, 0.3), 3.0)
    else:
        p = 2.0
    return h_try * (n_try / (target * limit)) ** (1.0 / p), p


def study_mesh(job, k, n, hm, hr, wd, made, rows_note):
    """One mesh of the study with the node-count cap: returns (result, hm, hr, cap record or None)."""
    from convert.fem import MeshTooLarge
    f0 = 0.05 + 0.9 * k / n
    cap = None
    for attempt in range(4):
        try:
            try:
                return one(job, hm, hr, wd, f0=f0), hm, hr, cap
            except RuntimeError as e:
                if isinstance(e, MeshTooLarge) or "inverted" not in str(e):
                    raise
                # flat slivers with inverted second-order elements depend on the exact sizes: retry once with
                # sizes 3 % smaller (the study uses the sizes actually meshed)
                progress(f0, "mesh %d: inverted elements, retry with sizes x 0.97" % (k + 1))
                hm, hr = 0.97 * float(hm), None if hr is None else 0.97 * float(hr)
                wd = wd + "_retry"
                return one(job, hm, hr, wd, f0=f0), hm, hr, cap
        except MeshTooLarge as e:
            if k == 0:
                raise RuntimeError("mesh-study mesh 1 already has %d nodes > limit %d: start the study with larger "
                                   "element sizes (h_max %g, region %s mm)" % (e.nodes, e.limit, hm, hr))
            h = hr if hr is not None else hm
            h_new, p = capped_size(made, h, e.nodes, e.limit)
            h_prev = made[-1][0]
            if h_new >= h_prev * 0.995:
                raise RuntimeError("mesh-study mesh %d: %d nodes > limit %d, and a size below the previous mesh "
                                   "(%g mm) cannot stay under the limit" % (k + 1, e.nodes, e.limit, h_prev))
            if cap is None:
                cap = dict(planned_size_mm=h, planned_nodes=e.nodes, limit=e.limit, tries=[])
            cap["tries"].append(dict(size_mm=h, nodes=e.nodes, exponent=p))
            progress(f0, "mesh %d: %d nodes > limit %d, size %.4g -> %.4g mm" % (k + 1, e.nodes, e.limit, h, h_new))
            if hr is not None:
                hr = h_new
            else:
                hm = h_new
            wd = os.path.join(os.path.dirname(wd), "mesh%d_cap%d" % (k + 1, attempt + 1))
    raise RuntimeError("mesh-study mesh %d: no size under the node limit found in 4 tries" % (k + 1))


def main():
    from convert.process import full_speed
    full_speed()
    with open(os.environ["RD_CONVERT_JOB"], encoding="utf-8") as fh:
        job = json.load(fh)
    _WORKDIR[0] = job["workdir"]
    t0 = time.time()
    os.makedirs(job["workdir"], exist_ok=True)
    progress(0.02, "starting (%s)" % job["kind"])
    study = job.get("mesh_study")
    if not study:
        d = one(job, job["h_max"], job.get("h_region"), job["workdir"])
    else:
        from convert.convergence import richardson
        rows, results, made, replaced = [], [], [], []
        n = len(study)
        for k, (hm, hr) in enumerate(study):
            wd = os.path.join(job["workdir"], "mesh%d" % (k + 1))
            d, hm, hr, cap = study_mesh(job, k, n, float(hm), None if hr is None else float(hr), wd, made,
                                        replaced)
            study[k] = [hm, hr]
            s = summary(d)
            s.update(mesh=k + 1, h_region=hr)
            if cap is not None:
                cap.update(used_size_mm=hr if hr is not None else hm, used_nodes=s["nodes"])
                s["capped"] = cap
                replaced.append(dict(mesh=k + 1, **cap))
            rows.append(s)
            results.append(d)
            made.append((hr if hr is not None else hm, s["nodes"]))
            progress(0.05 + 0.9 * (k + 1) / n, "mesh %d of %d: %d nodes, k_yy %.5g MN/m" % (k + 1, n, s["nodes"],
                                                                                        s["kyy"] / 1e6))
        est = {}
        if n == 3:
            sizes = [r["h_region"] if r["h_region"] else r["h_max"] for r in rows]
            for q in ("kyy", "kt", "x_c", "k_axial"):
                est[q] = richardson([r["nodes"] for r in rows], [r[q] for r in rows], sizes=sizes)
        d = results[-1]
        d["mesh_study"] = dict(rows=rows, richardson=est, sizes_mm=study, capped=replaced,
                               max_nodes=results[-1]["mesh"].get("max_nodes"),
                               note="result = finest mesh; Richardson-type estimate on the refined-region size"
                                    + ("; meshes above the node limit replaced by coarser ones (capped)" if replaced
                                       else ""))
    d["timestamp"] = time.strftime("%Y-%m-%d %H:%M:%S")
    d["runner_s"] = time.time() - t0
    with open(job["result"], "w", encoding="utf-8") as fh:
        json.dump(d, fh, indent=1)
    progress(1.0, "done in %.0f s" % (time.time() - t0))


try:
    main()
except BaseException as e:
    tb = traceback.format_exc()
    msg = "%s: %s" % (type(e).__name__, e)
    try:
        if _WORKDIR[0]:
            with open(os.path.join(_WORKDIR[0], "error.json"), "w", encoding="utf-8") as fh:
                json.dump(dict(error=msg, type=type(e).__name__, traceback=tb,
                               time=time.strftime("%Y-%m-%d %H:%M:%S")), fh, indent=1)
    except OSError:
        pass
    try:
        os.write(1, ("RDERROR %s\n%s\n" % (msg.replace("\n", " "), tb)).encode("utf-8", "replace"))
    except OSError:
        pass
    os._exit(1)
os._exit(0)
