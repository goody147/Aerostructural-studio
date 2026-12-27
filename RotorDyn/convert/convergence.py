# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""Mesh-convergence estimate from three meshes (Richardson-type extrapolation, numpy-free).

    est = richardson([n1, n2, n3], [f1, f2, f3])      # node counts (coarse -> fine) and values

The representative element size of mesh i is h_i = N_i^(-1/3) (3-D mesh with N_i nodes; Roache 1998, Celik et al.
2008, J. Fluids Eng. 130, 078001). With r21 = h1/h2, r32 = h2/h3, e21 = f2 - f1, e32 = f3 - f2, the apparent
order p solves

    p = | ln|e21 / e32| + q(p) | / ln r32,   q(p) = ln((r32^p - s) / (r21^p - s)),   s = sign(e21 / e32)

(fixed-point iteration), the extrapolated value is f_ext = (r32^p f3 - f2) / (r32^p - 1) and the fine-grid
convergence index GCI = 1.25 |(f3 - f2) / f3| / (r32^p - 1).  Oscillatory convergence (s < 0) or an order
outside [0.2, 8] is reported, and no extrapolated value is given then.
"""
from __future__ import annotations

import math


def richardson(nodes, values, sizes=None, p_min=0.2, p_max=8.0, it=200):
    """nodes: node counts; sizes: element sizes of the refined region (optional; when given they define h,
    e.g. when only a refinement region is scaled, otherwise h = N^(-1/3))."""
    if len(nodes) != 3 or len(values) != 3:
        raise ValueError("three meshes needed")
    o = sorted(range(3), key=lambda i: nodes[i])            # coarse -> fine
    n = [float(nodes[i]) for i in o]
    f = [float(values[i]) for i in o]
    h = [float(sizes[i]) for i in o] if sizes is not None else [v ** (-1.0 / 3.0) for v in n]
    r21, r32 = h[0] / h[1], h[1] / h[2]
    e21, e32 = f[1] - f[0], f[2] - f[1]
    out = dict(nodes=n, values=f, h_rel=[x / h[2] for x in h], h_from="sizes" if sizes is not None else "nodes",
               r21=r21, r32=r32, e21=e21, e32=e32,
               change_last_rel=e32 / f[2] if f[2] else None)
    if e32 == 0.0 or e21 == 0.0:
        out.update(ok=False, note="two meshes give the same value: no order can be estimated", p=None,
                   f_ext=f[2] if e32 == 0.0 else None, gci=0.0 if e32 == 0.0 else None)
        return out
    s = 1.0 if e21 / e32 > 0 else -1.0
    if s < 0:
        out.update(ok=False, note="oscillatory convergence (the change reverses sign): no extrapolation", p=None,
                   f_ext=None, gci=None)
        return out
    p = math.log(abs(e21 / e32)) / math.log(r32) if abs(r21 - r32) < 1e-12 else 1.0
    P_STOP = 100.0          # far outside [p_min, p_max]: the data are not asymptotic; stop before r^p overflows
    for _ in range(it):
        try:
            q = math.log((r32 ** p - s) / (r21 ** p - s))
        except (ValueError, ZeroDivisionError, OverflowError):
            q = 0.0
        pn = abs(math.log(abs(e21 / e32)) + q) / math.log(r32)
        if abs(pn - p) < 1e-12 or pn > P_STOP:
            p = pn
            break
        p = pn
    out["p"] = p
    if not (p_min <= p <= p_max):
        out.update(ok=False, note="apparent order %.3g outside [%g, %g]: no extrapolation" % (p, p_min, p_max),
                   f_ext=None, gci=None)
        return out
    rp = r32 ** p
    f_ext = (rp * f[2] - f[1]) / (rp - 1.0)
    gci = 1.25 * abs(e32 / f[2]) / (rp - 1.0) if f[2] else None
    out.update(ok=True, f_ext=f_ext, gci=gci, ext_minus_fine_rel=(f_ext - f[2]) / f[2] if f[2] else None,
               note="monotonic convergence")
    return out


def table_rows(study):
    """Rows (mesh, nodes, h/h_fine, value, change to the previous mesh) of a richardson() result."""
    rows = []
    for i in range(3):
        rows.append(dict(mesh=i + 1, nodes=study["nodes"][i], h_rel=study["h_rel"][i], value=study["values"][i],
                         change=None if i == 0 else (study["values"][i] - study["values"][i - 1]) /
                         study["values"][i - 1]))
    return rows
