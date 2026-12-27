# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""Converter entry points (run inside FreeCAD's Python).

    from convert import api, templates
    t = templates.squirrel_cage()                       # parametric template (mm)
    d = api.analytic_support(t)                         # instant: beam-theory 6x6
    d = api.fem_support(t, h_max=3.0, workdir=...)      # FEM: gmsh + CalculiX, rigid and distributing coupling
    d = api.fem_support_shape(shape, inner_sel, outer_sel, mat, ...)   # any solid (user model, STEP import)

All results are dicts in the rdstudio-support/1 format (support_format.py, FORMAT.md), SI units.
"""
from __future__ import annotations

import numpy as np

from . import fem
from . import support_format as sf


def _mat(t):
    p = t["params"]
    return p["E"], p["nu"], p["rho"]


def analytic_support(t: dict, which: str = None) -> dict:
    """Support element from a template's analytic 6x6 (no mass matrix condensation; mass from the solid)."""
    K6 = t["analytic"].get("K6", {})
    if not K6:
        raise ValueError("template %s has no analytic 6x6" % t["kind"])
    E, nu, rho = _mat(t)
    sh = t["shape"]
    d = dict(schema=sf.SCHEMA, name=t["kind"], kind=t["kind"], source="template:%s (analytic)" % t["kind"],
             method="analytic", dofs=["ux", "uy", "uz", "rx", "ry", "rz"],
             reference_point_m=[v * 1e-3 for v in t["ref_mm"]],
             K={k: np.asarray(v).tolist() for k, v in K6.items() if which is None or k == which},
             mass=fem.mass_properties(sh, rho),
             material=dict(E_Pa=E, nu=nu, rho=rho), params=t["params"],
             analytic_scalars={k: v for k, v in t["analytic"].items() if k != "K6"})
    return sf.finish(d)


def fem_support(t: dict, h_max: float, h_region: float = None, couplings=("rigid", "distributing"),
                workdir=".", name=None, mass_condensed=False, max_nodes=None) -> dict:
    """FEM conversion of a template (uses its interface selectors and refinement regions)."""
    E, nu, rho = _mat(t)
    regs = [(sel, h_region or size) for sel, size in t.get("regions", [])]
    d = fem.condensed_stiffness(t["shape"], t["inner"], t["outer"], E, nu, rho, h_max=h_max, regions=regs,
                                ref_point=t["ref_mm"], couplings=couplings, workdir=workdir,
                                name=name or t["kind"], source="template:%s (FEM)" % t["kind"],
                                mass_condensed=mass_condensed, max_nodes=max_nodes)
    d["kind"] = t["kind"]
    d["params"] = t["params"]
    return sf.finish(d)


def fem_support_shape(shape, inner_sel, outer_sel, mat: dict, h_max: float, regions=(), ref_mm=None,
                      couplings=("rigid", "distributing"), workdir=".", name="user_support", source="user solid",
                      kind="user_solid", mass_condensed=False, max_nodes=None) -> dict:
    """FEM conversion of any solid (mm) with interface selectors (fem.select_faces)."""
    d = fem.condensed_stiffness(shape, inner_sel, outer_sel, mat["E"], mat["nu"], mat["rho"], h_max=h_max,
                                regions=regions, ref_point=ref_mm, couplings=couplings, workdir=workdir,
                                name=name, source=source, mass_condensed=mass_condensed, max_nodes=max_nodes)
    d["kind"] = kind
    return sf.finish(d)
