# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""Equivalent-model conversion of BearingSupport / StrutFrame objects through convert.api.

analytic_job  template + beam-theory 6x6 (instant; FreeCAD Part for the geometry and the mass)
fem_command   job file + FreeCADCmd command that runs convert_runner.py (gmsh + CalculiX) in a separate process,
              so that the GUI stays responsive and the FEM document of the mesher never touches the GUI document
summarize     rows for the comparison table (k, kt, x_c, mass per idealisation)
"""
from __future__ import annotations

import json
import os
import shutil
import time

from . import objects as O

MM = 1000.0


def support_kind(obj):
    """('cage' | 'strut' | 'user', template kwargs or None)."""
    st = obj.SupportType
    if st == "Squirrel cage template":
        return "cage", O.template_kwargs(obj, O.CAGE_PROPS)
    if st == "Strut frame template":
        return "strut", O.template_kwargs(obj, O.STRUT_PROPS)
    if st == "User solid":
        return "user", None
    return "direct", None


def material(obj):
    return dict(E=float(obj.YoungsModulus), nu=float(obj.PoissonRatio), rho=float(obj.Density))


def analytic_job(kind, params, mat, name="support", progress=None, cancel=None):
    from convert import api, templates
    if progress:
        progress(0.1, "template geometry")
    if kind == "cage":
        t = templates.squirrel_cage(mat=mat, **params)
    elif kind == "strut":
        t = templates.strut_frame(mat=mat, **params)
    else:
        raise ValueError("analytic conversion needs a template (cage or strut frame), got %r" % kind)
    if progress:
        progress(0.6, "beam-theory 6x6")
    d = api.analytic_support(t)
    d["name"] = name
    d["timestamp"] = time.strftime("%Y-%m-%d %H:%M:%S")
    if progress:
        progress(1.0, "done")
    return d


def preferred_key(d, coupling="rigid"):
    links = d.get("link", {})
    if coupling in links:
        return coupling
    for k in links:
        if "timoshenko" in k:
            return k
    return d.get("K_default", next(iter(links)) if links else None)


def summarize(d):
    """[(key, k_yy N/m, k_zz N/m, kt N m/rad, x_c m, residual, mass kg)] of a support result."""
    rows = []
    for key, le in d.get("link", {}).items():
        rows.append(dict(key=key, kyy=le["k"][0][0], kzz=le["k"][1][1], kt=le["kt"][0][0], x_c=le["x_centre_m"],
                         resid=le["coupling_residual"], k_free_tilt=le.get("k_free_tilt"),
                         mass=d.get("mass", {}).get("m_kg"), method=d.get("method", "")))
    return rows


MESH_STUDY_RATIO = 1.4


def mesh_study_sizes(h_max, h_region=None, ratio=MESH_STUDY_RATIO):
    """Three meshes, coarse -> fine. With a refinement region only the region size is refined (h_reg, h_reg / r,
    h_reg / r^2; the region holds the stiffness-controlling detail), otherwise h_max."""
    if h_region is not None:
        return [[h_max, h_region / ratio ** k] for k in range(3)]
    return [[h_max / ratio ** k, None] for k in range(3)]


def interface_faces(obj):
    """(shape in document coordinates, inner face names, outer face names, region face names) of a support object
    as the FEM run will select them (user solid: its selectors; template: the template's selectors on the placed
    template solid)."""
    from convert import fem
    kind, params = support_kind(obj)
    if kind == "user":
        if obj.SolidSource is None:
            raise ValueError("%s: SolidSource is empty" % obj.Label)
        sh = obj.SolidSource.Shape
        P = obj.Proxy
        inner = fem.select_faces(sh, P.selector(obj, "Inner"))
        outer = fem.select_faces(sh, P.selector(obj, "Outer"))
        reg = []
        for sel, _ in P.regions(obj):
            reg += fem.select_faces(sh, sel)
        from . import symbols
        return symbols.baked(sh), inner, outer, reg
    if kind in ("cage", "strut"):
        from convert import templates
        from . import symbols
        t = (templates.squirrel_cage if kind == "cage" else templates.strut_frame)(mat=material(obj), **params)
        inner = fem.select_faces(t["shape"], t["inner"])
        outer = fem.select_faces(t["shape"], t["outer"])
        reg = []
        for sel, _ in t.get("regions", []):
            reg += fem.select_faces(t["shape"], sel)
        if O.rd_type(obj) == "StrutFrame" and obj.Support is not None:
            x = O.length_mm(obj.Support.X)
        else:
            x = O.length_mm(obj.X)
        return symbols.placed(t["shape"], t["ref_mm"][0], x, obj.Flip), inner, outer, reg
    raise ValueError("%s: SupportType is 'Direct stiffness': no solid to convert" % obj.Label)


def fem_command(obj, workdir, h_max, h_region=None, distributing=False, mesh_study=False, mass_condensed=None,
                max_nodes=None):
    """(cmd list, env, result path, job dict) for the FEM conversion of a support object, to be run in workdir.
    max_nodes: node-count guard of the runner (None: RD_FEM_MAX_NODES or 300,000; 0: none)."""
    from .workers import freecadcmd
    os.makedirs(workdir, exist_ok=True)
    kind, params = support_kind(obj)
    if mass_condensed is None:
        mass_condensed = bool(getattr(obj, "FemCondensedMass", False))
    if max_nodes is None:
        max_nodes = int(os.environ.get("RD_FEM_MAX_NODES", "300000") or 0)
    job = dict(kind=kind, params=params, mat=material(obj), h_max=float(h_max),
               h_region=None if h_region is None else float(h_region),
               couplings=["rigid", "distributing"] if distributing else ["rigid"], workdir=workdir, name=obj.Label,
               result=os.path.join(workdir, "support.json"), mass_condensed=bool(mass_condensed),
               max_nodes=int(max_nodes))
    ratio = float(getattr(obj, "FemStudyRatio", MESH_STUDY_RATIO) or MESH_STUDY_RATIO)
    if mesh_study:
        job["mesh_study"] = mesh_study_sizes(float(h_max), None if h_region is None or kind == "user"
                                             else float(h_region), ratio)
    if kind == "user":
        if obj.SolidSource is None:
            raise ValueError("%s: SolidSource is empty" % obj.Label)
        P = obj.Proxy
        inner_sel, outer_sel = P.selector(obj, "Inner"), P.selector(obj, "Outer")
        if inner_sel.get("faces") == [] or outer_sel.get("faces") == []:
            raise ValueError("%s: pick the inner (bearing-side) and outer (casing-side) faces first, or use a geometric "
                             "selector" % obj.Label)
        from convert import fem
        if not fem.select_faces(obj.SolidSource.Shape, inner_sel) or not fem.select_faces(obj.SolidSource.Shape,
                                                                                        outer_sel):
            raise ValueError("%s: a selector matches no face (use Preview)" % obj.Label)
        brep = os.path.join(workdir, "solid.brep")
        obj.SolidSource.Shape.exportBrep(brep)
        regions = P.regions(obj)
        if mesh_study and regions:
            job["mesh_study"] = mesh_study_sizes(float(h_max), regions[0][1], ratio)
        job.update(brep=brep, inner_sel=inner_sel, outer_sel=outer_sel, regions=regions,
                   source="user solid %s" % obj.SolidSource.Label)
    elif kind == "direct":
        raise ValueError("%s: SupportType is 'Direct stiffness'; choose a template or a user solid" % obj.Label)
    jp = os.path.join(workdir, "job.json")
    with open(jp, "w", encoding="utf-8") as fh:
        json.dump(job, fh, indent=1)
    from . import MOD_DIR
    env = dict(os.environ)
    env["RD_CONVERT_JOB"] = jp
    env["RD_MOD_DIR"] = MOD_DIR
    env.setdefault("OMP_NUM_THREADS", "4")
    env.setdefault("OPENBLAS_NUM_THREADS", "4")
    env.setdefault("RD_CCX_THREADS", "4")
    # FreeCADCmd opens no script whose path has letters outside ASCII: a copy in workdir, named without its folder
    shutil.copyfile(os.path.join(MOD_DIR, "rdgui", "convert_runner.py"), os.path.join(workdir, "convert_runner.py"))
    return [freecadcmd(), "convert_runner.py"], env, job["result"], job
