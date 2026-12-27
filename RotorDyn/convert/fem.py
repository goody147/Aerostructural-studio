# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""FEM route of the equivalent-model converter: any solid (template, user model or STEP file) -> condensed
stiffness of its inner (bearing-side) interface with the outer (casing-side) interface fixed.

Runs inside FreeCAD's Python (freecadcmd.exe, or FreeCAD's bin/python.exe with bin on sys.path).

Pipeline
  1. interface faces: by face names ("Face12") or geometric criteria (cylinder of given radius in an axial range,
     plane at given x within a radial range), see `select_faces`;
  2. mesh: gmsh through FreeCAD's FEM mesher (FemMeshGmsh + GmshTools), second-order tetrahedra, optional local
     refinement regions (MeshRegion) on chosen faces;
  3. CalculiX deck written here (the mesh is exported by FemMesh.writeABAQUS and included): outer interface nodes
     fixed (dofs 1-3); inner interface tied to a reference node O on the rotor axis by
       'rigid'        *RIGID BODY (REF NODE + ROT NODE): the bore stays a rigid ring (kinematic coupling); this is
                      the same idealisation as prescribing rigid unit displacements u = u0 + th x (x - xO) on all
                      bore nodes and summing the reactions;
       'distributing' *COUPLING + *DISTRIBUTING: O moves with the force-weighted mean motion of the bore, which may
                      deform (ovalize): a softer, "flexible ring" limit;
     six static unit-load steps (unit force / moment at O) -> 6x6 compliance -> stiffness;
  4. mass properties from the exact solid (volume x density, centre of mass, inertia tensor).
Internal units: mm, N, MPa (FreeCAD); the result is converted to SI.
"""
from __future__ import annotations

import functools
import json
import math
import os
import re
import subprocess
import tempfile
import time
from typing import Dict, List, Optional, Sequence

import numpy as np

import FreeCAD as App
import Part

from . import process
from .analytic import shift_reference

CCX = os.environ.get("RD_CCX", os.path.join(os.path.dirname(App.getHomePath().rstrip("/\\")), "bin", "ccx.exe"))
if not os.path.exists(CCX):
    CCX = os.path.join(App.getHomePath(), "bin", "ccx.exe")
CCX_THREADS = os.environ.get("RD_CCX_THREADS", "4")
# Limit of the number of nodes: the CalculiX 2.22 of FreeCAD 1.1.4 (SPOOLES only) stops without a message on a mesh
# of 376k nodes of the filleted cage (README, section 5); meshes up to 302k nodes were solved.  A mesh above
# MAX_NODES is not sent to CalculiX (MeshTooLarge); RD_FEM_MAX_NODES changes the limit (0 = no limit).
MAX_NODES = int(os.environ.get("RD_FEM_MAX_NODES", "300000") or 0)


class MeshTooLarge(RuntimeError):
    """The mesh has more nodes than the limit; holds the node count, the limit and the sizes."""

    def __init__(self, nodes, limit, h_max, regions):
        self.nodes, self.limit, self.h_max, self.regions = int(nodes), int(limit), h_max, regions
        super().__init__("mesh too large: %d nodes > limit %d (h_max %g mm, region sizes %s mm); the bundled "
                         "CalculiX (SPOOLES) stopped without a message on a 376k-node mesh: use larger element "
                         "sizes, or set RD_FEM_MAX_NODES" % (nodes, limit, h_max,
                                                            [round(s, 4) for s in regions] or "-"))


class CcxIncomplete(RuntimeError):
    """CalculiX ended without writing a complete result (return code, steps, end-of-job line checked)."""


# ============================================================================================ face selection
def select_faces(shape, sel, tol=1e-3) -> List[str]:
    """Face names of `shape` matching a selector (lengths in mm, rotor axis = x):
      {"faces": ["Face3", ...]}                                   explicit names
      {"cylinder": {"radius": r, "x_range": [x0, x1]}}            cylindrical faces of radius r (axis // x through
                                                                  the origin) whose centre of mass lies in x_range
      {"plane": {"x": x0, "r_range": [r0, r1]}}                   planar faces normal to x at x = x0 whose centre of
                                                                  mass radius lies in r_range (annulus: centre on axis)
      {"plane_x": {"x": x0}}                                      every planar face at x = x0 (normal // x)
      {"box_x": [x0, x1]}                                         planar faces inside the slab x0 <= x <= x1
      {"slab_x": [x0, x1]}                                        faces of any type inside the slab (fillets)
      {"radial_box": [r0, r1]}                                    planar faces with all vertices in r0 <= r <= r1
    Several selectors can be combined in a list (union)."""
    if isinstance(sel, (list, tuple)):
        out = []
        for s in sel:
            out += [f for f in select_faces(shape, s, tol) if f not in out]
        return out
    if "faces" in sel:
        return list(sel["faces"])
    out = []
    for i, f in enumerate(shape.Faces):
        nm = "Face%d" % (i + 1)
        surf = f.Surface
        cm = f.CenterOfMass
        if "box_x" in sel:                     # planar faces lying within an axial slab (refinement regions)
            x0, x1 = sel["box_x"]
            bb = f.BoundBox
            if surf.__class__.__name__ == "Plane" and bb.XMin >= x0 - tol and bb.XMax <= x1 + tol:
                out.append(nm)
            continue
        if "slab_x" in sel:                    # faces of any surface type lying within an axial slab (with
            x0, x1 = sel["slab_x"]             # fillets and other curved faces of a user solid)
            bb = f.BoundBox
            if bb.XMin >= x0 - tol and bb.XMax <= x1 + tol:
                out.append(nm)
            continue
        if "radial_box" in sel:                # planar faces whose vertices lie within a radial band
            r0, r1 = sel["radial_box"]
            if surf.__class__.__name__ == "Plane" and f.Vertexes and all(
                    r0 - tol <= math.hypot(v.Y, v.Z) <= r1 + tol for v in f.Vertexes):
                out.append(nm)
            continue
        if "cylinder" in sel:
            c = sel["cylinder"]
            if surf.__class__.__name__ != "Cylinder":
                continue
            ax = surf.Axis
            if abs(abs(ax.x) - 1.0) > 1e-6:
                continue
            if abs(surf.Radius - c["radius"]) > max(tol, 1e-6 * c["radius"]):
                continue
            if math.hypot(surf.Center.y, surf.Center.z) > tol:
                continue
            x0, x1 = c.get("x_range", (-1e30, 1e30))
            bb = f.BoundBox
            if bb.XMin >= x0 - tol and bb.XMax <= x1 + tol:
                out.append(nm)
        elif "plane" in sel or "plane_x" in sel:
            c = sel.get("plane") or sel.get("plane_x")
            if surf.__class__.__name__ != "Plane":
                continue
            n = f.normalAt(0, 0) if hasattr(f, "normalAt") else surf.Axis
            if abs(abs(n.x) - 1.0) > 1e-6 or abs(cm.x - c["x"]) > tol:
                continue
            if "r_range" in c:
                bb = f.BoundBox
                rmax = max(math.hypot(y, z) for y in (bb.YMin, bb.YMax) for z in (bb.ZMin, bb.ZMax))
                r0, r1 = c["r_range"]
                # all vertices inside the annulus
                ok = all(r0 - tol <= math.hypot(v.Y, v.Z) <= r1 + tol for v in f.Vertexes) if f.Vertexes else \
                    (rmax <= r1 * 1.42 + tol)
                if not ok:
                    continue
            out.append(nm)
    return out


# ============================================================================================ meshing
def mesh_solid(shape, h_max, h_min=0.0, regions=(), order=2, name="Support", optimize=None, straight=False):
    """Mesh `shape` with gmsh through FreeCAD FEM.  regions = [(face_names, size), ...].  optimize: gmsh high-order
    optimisation ('Optimization', ...; None = FreeCAD default 'None').  Returns (doc, part_obj, mesh_obj, info)."""
    import ObjectsFem
    from femmesh import gmshtools
    doc = App.newDocument(name)
    part = doc.addObject("Part::Feature", "Solid")
    part.Shape = shape
    mesh = ObjectsFem.makeMeshGmsh(doc, "Mesh")
    mesh.Shape = part
    mesh.ElementOrder = "2nd" if order == 2 else "1st"
    mesh.CharacteristicLengthMax = "%g mm" % h_max
    mesh.CharacteristicLengthMin = "%g mm" % h_min
    mesh.SecondOrderLinear = bool(straight)
    if optimize:
        mesh.HighOrderOptimize = optimize
    for k, (faces, size) in enumerate(regions):
        if not faces:
            continue
        reg = ObjectsFem.makeMeshRegion(doc, mesh, size, "Region%d" % k)
        reg.CharacteristicLength = "%g mm" % size
        reg.References = [(part, tuple(faces))]
    doc.recompute()
    t0 = time.time()
    mesh.WorkingDirectory = "."              # an existing folder: FreeCAD makes none (the files go into the one below)
    gt = gmshtools.GmshTools(mesh)
    with tempfile.TemporaryDirectory(prefix="rotordyn_mesh_") as folder:
        err = _run_gmsh(gt, folder)
    fm = mesh.FemMesh
    info = dict(mesher="gmsh %s via FreeCAD FemMeshGmsh" % _gmsh_version(gt), order=order, h_max_mm=h_max,
                h_min_mm=h_min, regions=[dict(faces=list(f), size_mm=s) for f, s in regions],
                nodes=fm.NodeCount, tets=fm.VolumeCount, mesh_s=time.time() - t0, error=err)
    if fm.VolumeCount == 0:
        raise RuntimeError("gmsh produced no volume elements: %s" % (err or "it gave no message"))
    return doc, part, mesh, info


def _run_gmsh(gt, folder):
    """Meshes the object of a GmshTools instance with the files of gmsh in `folder`; returns the messages of gmsh. gmsh
    runs in the folder and gets the name of its input file only: it opens no path with letters outside ASCII, such as
    that of the folder for temporary files of a user with a Korean name. FreeCAD writes these paths as a comment into
    the input file, in the code page of Windows, which does not have every letter: UTF-8 is used instead."""
    from femmesh import gmshtools
    gt.load_properties()
    gt.update_mesh_data()
    gt.get_tmp_file_paths(folder)
    gt.get_gmsh_command()
    gmshtools.open = functools.partial(open, encoding="utf-8")
    try:
        gt.write_gmsh_input_files()
    finally:
        del gmshtools.open
    p = process.run([gt.gmsh_bin, "-", os.path.basename(gt.temp_file_geo)], cwd=folder,
                    creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
    if p.returncode == 0:
        gt.update_properties()
    return p.stderr.decode("utf-8", "replace").strip()


def _gmsh_version(gt):
    try:
        m = re.search(r"(\d+\.\d+\.\d+)", str(gt.version()))
        return m.group(1) if m else "?"
    except Exception:
        return "?"


# ============================================================================================ CalculiX deck
_TET10_FACES = {1: (0, 1, 2), 2: (0, 3, 1), 3: (1, 3, 2), 4: (2, 3, 0)}     # ccx / Abaqus corner nodes per face


def _read_inp_mesh(path):
    nodes, elems = {}, {}
    mode = None
    with open(path) as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("**"):
                continue
            if s.startswith("*"):
                u = s.upper()
                if u.startswith("*NODE"):
                    mode = "n"
                elif u.startswith("*ELEMENT") and "C3D10" in u:
                    mode = "e"
                else:
                    mode = None
                continue
            if mode == "n":
                p = s.split(",")
                nodes[int(p[0])] = (float(p[1]), float(p[2]), float(p[3]))
            elif mode == "e":
                p = [int(v) for v in s.rstrip(",").split(",") if v.strip()]
                elems[p[0]] = p[1:]
    return nodes, elems


def _surface_faces(elems, nodeset):
    """(element, face number) of tet10 faces whose 6 nodes all lie in nodeset."""
    ns = set(nodeset)
    out = []
    mids = {1: (4, 5, 6), 2: (7, 8, 4), 3: (8, 9, 5), 4: (6, 9, 7)}   # 0-based midside nodes of each face
    for e, c in elems.items():
        hit = [n in ns for n in c[:4]]
        if sum(hit) < 3:
            continue
        for fn, cc in _TET10_FACES.items():
            if all(c[i] in ns for i in cc) and all(c[i] in ns for i in mids[fn]):
                out.append((e, fn))
    return out


def _write_lines(fh, vals, per=8):
    for i in range(0, len(vals), per):
        fh.write(", ".join(str(v) for v in vals[i:i + per]) + ",\n")


def _deck_head(fh, mesh_inp, inner_nodes, outer_nodes, E, nu, coupling):
    fh.write("** RotorDyn Studio support converter, coupling = %s\n" % coupling)
    fh.write("*INCLUDE, INPUT=%s\n" % os.path.basename(mesh_inp))
    fh.write("*NSET, NSET=NINNER\n")
    _write_lines(fh, sorted(inner_nodes))
    fh.write("*NSET, NSET=NOUTER\n")
    _write_lines(fh, sorted(outer_nodes))
    fh.write("*MATERIAL, NAME=MAT\n*ELASTIC\n%.9g, %.6g\n" % (E, nu))
    fh.write("*SOLID SECTION, ELSET=Evolumes, MATERIAL=MAT\n")


def write_deck_rigid(path, mesh_inp, nodes, inner_nodes, outer_nodes, ref_xyz, E, nu, node_file=False):
    """Rigid ring: *RIGID BODY on the inner nodes, six unit-load steps on REF (forces) / ROT (moments) node.
    node_file=True also writes the displacement field of every step to the .frd file (condensed mass)."""
    nmax = max(nodes)
    ref, rot = nmax + 1, nmax + 2
    with open(path, "w") as fh:
        _deck_head(fh, mesh_inp, inner_nodes, outer_nodes, E, nu, "rigid")
        fh.write("*NODE\n%d, %.9g, %.9g, %.9g\n%d, %.9g, %.9g, %.9g\n" % (ref, *ref_xyz, rot, *ref_xyz))
        fh.write("*NSET, NSET=NREF\n%d, %d\n" % (ref, rot))
        fh.write("*RIGID BODY, NSET=NINNER, REF NODE=%d, ROT NODE=%d\n" % (ref, rot))
        fh.write("*BOUNDARY\nNOUTER, 1, 3\n")
        for j in range(6):
            node, dof = (ref, j + 1) if j < 3 else (rot, j - 2)
            fh.write("*STEP\n*STATIC, SOLVER=SPOOLES\n*CLOAD, OP=NEW\n%d, %d, 1.0\n" % (node, dof))
            fh.write("*NODE PRINT, NSET=NREF\nU\n")
            if node_file:
                fh.write("*NODE FILE\nU\n")
            fh.write("*END STEP\n")
    return ref, rot


# ============================================================================================ condensed mass
def _tet10_mass_ref():
    """10x10 integral of N_a N_b over a straight-sided tet10, divided by its volume (exact, barycentric
    monomial integration int L1^a L2^b L3^c L4^d dV = 6 V a! b! c! d! / (a + b + c + d + 3)!).
    Node order of CalculiX C3D10: corners 1-4, midside (1-2), (2-3), (3-1), (1-4), (2-4), (3-4)."""
    from itertools import product
    corners = [{tuple(2 if k == i else 0 for k in range(4)): 2.0,
                tuple(1 if k == i else 0 for k in range(4)): -1.0} for i in range(4)]
    mids = []
    for i, j in ((0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)):
        e = [0, 0, 0, 0]
        e[i] += 1
        e[j] += 1
        mids.append({tuple(e): 4.0})
    N = corners + mids

    def integ(p):
        s = 0.0
        for ex, c in p.items():
            s += c * 6.0 * math.prod(math.factorial(a) for a in ex) / math.factorial(sum(ex) + 3)
        return s
    M = np.zeros((10, 10))
    for a, b in product(range(10), range(10)):
        prod_ = {}
        for e1, c1 in N[a].items():
            for e2, c2 in N[b].items():
                e = tuple(x + y for x, y in zip(e1, e2))
                prod_[e] = prod_.get(e, 0.0) + c1 * c2
        M[a, b] = integ(prod_)
    return M


def read_frd_disp(path, nsteps=6):
    """Displacement fields of an ASCII .frd file: list (one per step) of dict node -> (ux, uy, uz)."""
    steps, cur = [], None
    with open(path, errors="replace") as fh:
        for line in fh:
            if line.startswith(" -4  DISP"):
                cur = {}
                steps.append(cur)
                continue
            if cur is None:
                continue
            if line.startswith(" -1"):
                try:
                    cur[int(line[3:13])] = (float(line[13:25]), float(line[25:37]), float(line[37:49]))
                except ValueError:
                    pass
            elif line.startswith(" -3"):
                cur = None
    if len(steps) != nsteps:
        raise RuntimeError("expected %d displacement steps in %s, found %d" % (nsteps, path, len(steps)))
    return steps


def _tet_rule(n=4):
    """Duffy's Gauss rule on the unit tetrahedron: n^3 points, exact to polynomial degree 2n - 3 at
    least (n = 4: degree 5, the curved-tet10 mass integrand N_a N_b det J is degree 4 + 3)."""
    g, w = np.polynomial.legendre.leggauss(n)
    g = 0.5 * (g + 1.0)
    w = 0.5 * w
    pts, wts = [], []
    for i in range(n):
        for j in range(n):
            for k in range(n):
                u, v, s = g[i], g[j], g[k]
                x = u
                y = v * (1.0 - u)
                z = s * (1.0 - u) * (1.0 - v)
                pts.append((x, y, z))
                wts.append(w[i] * w[j] * w[k] * (1.0 - u) ** 2 * (1.0 - v))
    return np.array(pts), np.array(wts)


def _tet10_shape(p):
    """Shape functions (np, 10) and derivatives (np, 10, 3) of C3D10 at local points p = (xi, eta, zeta) with
    L1 = 1 - xi - eta - zeta, L2 = xi, L3 = eta, L4 = zeta (node order corners 1-4, midside 12, 23, 31, 14, 24,
    34)."""
    xi, et, ze = p[:, 0], p[:, 1], p[:, 2]
    L = np.stack([1.0 - xi - et - ze, xi, et, ze], 1)
    dL = np.array([[-1.0, -1.0, -1.0], [1.0, 0, 0], [0, 1.0, 0], [0, 0, 1.0]])
    N = np.zeros((len(p), 10))
    dN = np.zeros((len(p), 10, 3))
    for a in range(4):
        N[:, a] = L[:, a] * (2 * L[:, a] - 1)
        dN[:, a, :] = (4 * L[:, a] - 1)[:, None] * dL[a]
    for k, (a, b) in enumerate(((0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3))):
        N[:, 4 + k] = 4 * L[:, a] * L[:, b]
        dN[:, 4 + k, :] = 4 * (L[:, b][:, None] * dL[a] + L[:, a][:, None] * dL[b])
    return N, dN


def repair_midside_nodes(mesh_inp, nodes, elems, chunk=50000):
    """Move the midside nodes of tet10 elements with a non-positive Jacobian ratio to their chord midpoints and
    rewrite the *NODE block of mesh_inp.  Returns dict(elements, nodes_moved, max_shift_mm)."""
    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [0.5, 0, 0], [0.5, 0.5, 0], [0, 0.5, 0],
                    [0, 0, 0.5], [0.5, 0, 0.5], [0, 0.5, 0.5], [0.25, 0.25, 0.25]], float)
    _, dN = _tet10_shape(pts)
    pairs = ((0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3))
    new, bad = {}, 0
    for e, c in elems.items():
        if len(c) < 10:
            continue
        Xe = np.array([nodes[n] for n in c[:10]])
        d0 = np.linalg.det(np.array([Xe[1] - Xe[0], Xe[2] - Xe[0], Xe[3] - Xe[0]]))
        dJ = np.linalg.det(np.einsum("qai,aj->qij", dN, Xe))
        if np.min(dJ / d0) > 0.0:
            continue
        bad += 1
        for k, (i, j) in enumerate(pairs):
            new[c[4 + k]] = tuple(0.5 * (Xe[i] + Xe[j]))
    shift = max((float(np.linalg.norm(np.subtract(new[n], nodes[n]))) for n in new), default=0.0)
    lines, mode = [], None
    with open(mesh_inp) as fh:
        for line in fh:
            st = line.strip()
            if st.startswith("*"):
                mode = "n" if st.upper().startswith("*NODE") else None
            elif mode == "n" and st:
                nid = int(st.split(",")[0])
                if nid in new:
                    line = "%d, %.13e, %.13e, %.13e\n" % (nid, *new[nid])
            lines.append(line)
    with open(mesh_inp, "w") as fh:
        fh.writelines(lines)
    return dict(elements=bad, nodes_moved=len(new), max_shift_mm=shift)


def min_jacobian_ratio(nodes, elems, chunk=50000):
    """Smallest det J of the curved tet10 elements at the 4 corners, 6 midside nodes and centroid, divided by the
    det J of the straight-sided element with the same corners (<= 0: inverted element)."""
    if not elems:
        return 1.0
    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [0.5, 0, 0], [0.5, 0.5, 0], [0, 0.5, 0],
                    [0, 0, 0.5], [0.5, 0, 0.5], [0, 0.5, 0.5], [0.25, 0.25, 0.25]], float)
    _, dN = _tet10_shape(pts)
    ids = {n: i for i, n in enumerate(nodes)}
    X = np.array([nodes[n] for n in nodes])
    con = np.array([[ids[n] for n in c[:10]] for c in elems.values() if len(c) >= 10])
    worst = np.inf
    for c0 in range(0, len(con), chunk):
        Xe = X[con[c0:c0 + chunk]]
        dJ = np.linalg.det(np.einsum("qai,eaj->eqij", dN, Xe))
        P = Xe[:, :4]
        d0 = np.einsum("ij,ij->i", np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0]), P[:, 3] - P[:, 0])
        worst = min(worst, float(np.min(dJ / d0[:, None])))
    return worst


def condensed_mass(nodes, elems, steps, Kmm, rho, ref_xyz, chunk=20000):
    """Guyan mass of the inner interface (outer fixed) about the reference point O.

    steps: displacement fields of the six unit LOADS at O (rigid ring); the fields for unit MOTIONS of O (the other
    five reference dofs held) are Phi_load @ Kmm.  M_c = Phi^T M Phi with the consistent mass of the curved
    (isoparametric) tet10 elements, rho int N^T N det J, Duffy's Gauss rule with 64 points.
    Units in: mm, kg/m^3; returns SI (kg, kg m, kg m^2) and the mesh mass check."""
    ids = sorted(nodes)
    pos = {n: i for i, n in enumerate(ids)}
    U = np.zeros((len(ids), 3, 6))
    for j, st in enumerate(steps):
        for n, u in st.items():
            if n in pos:
                U[pos[n], :, j] = u
    Phi = np.einsum("nij,jk->nik", U, Kmm)              # per unit motion of O (mm per mm, mm per rad)
    X = np.array([nodes[n] for n in ids])
    con = np.array([[pos[n] for n in c[:10]] for c in elems.values() if len(c) >= 10])
    pts, wts = _tet_rule(4)
    N, dN = _tet10_shape(pts)
    rho_mm = rho * 1e-9                                   # kg / mm^3
    Mc = np.zeros((6, 6))
    vol = 0.0
    for c0 in range(0, len(con), chunk):
        cc = con[c0:c0 + chunk]
        Xe = X[cc]                                        # (ne, 10, 3)
        J = np.einsum("qai,eaj->eqij", dN, Xe)   # (ne, nq, 3 local, 3 global)
        dJ = np.abs(np.linalg.det(J))                     # (ne, nq)
        wq = dJ * wts[None, :]                            # (ne, nq)
        vol += float(wq.sum())
        Me = np.einsum("eq,qa,qb->eab", wq, N, N)         # (ne, 10, 10) volume-weighted N^T N
        Pe = Phi[cc]                                      # (ne, 10, 3, 6)
        W = np.einsum("eab,ebil->eail", Me, Pe)
        Mc += rho_mm * np.einsum("eaik,eail->kl", Pe, W)
    Mc = 0.5 * (Mc + Mc.T)
    S = np.diag([1.0, 1.0, 1.0, 1e-3, 1e-3, 1e-3])        # kg mm -> kg m, kg mm^2 -> kg m^2
    Mc = S @ Mc @ S
    return dict(M6=Mc.tolist(), m_inner=float(0.5 * (Mc[1, 1] + Mc[2, 2])), m_axial=float(Mc[0, 0]),
                It_inner=float(0.5 * (Mc[4, 4] + Mc[5, 5])), Ip_inner=float(Mc[3, 3]), m_mesh_kg=rho_mm * vol,
                reference_point_m=[v * 1e-3 for v in ref_xyz],
                method="Guyan: consistent curved-tet10 mass (64-point rule) on the static shapes of the rigid inner "
                       "interface for unit motions of the reference point (other reference dofs held), outer "
                       "interface fixed")


def distributing_weights(nodes, elems, inner_nodes):
    """Nodal weights of the inner surface = consistent nodal forces of a uniform unit traction on its 6-node
    triangles (corner 0, midside A/3).  Returns dict node -> weight [mm^2]."""
    w = {}
    mids = {1: (4, 5, 6), 2: (7, 8, 4), 3: (8, 9, 5), 4: (6, 9, 7)}
    for e, fn in _surface_faces(elems, inner_nodes):
        c = elems[e]
        a, b, d = (np.array(nodes[c[i]]) for i in _TET10_FACES[fn])
        A = 0.5 * np.linalg.norm(np.cross(b - a, d - a))
        for i in mids[fn]:
            w[c[i]] = w.get(c[i], 0.0) + A / 3.0
    return w


def _dist_frame(nodes, w):
    """Weighted centroid c, offsets r (n x 3), weights (n), node ids, and J = sum w (|r|^2 I - r r^T)."""
    ids = sorted(w)
    X = np.array([nodes[i] for i in ids])
    wt = np.array([w[i] for i in ids])
    c = (wt[:, None] * X).sum(0) / wt.sum()
    r = X - c
    J = np.zeros((3, 3))
    for ri, wi in zip(r, wt):
        J += wi * (np.dot(ri, ri) * np.eye(3) - np.outer(ri, ri))
    return c, r, wt, ids, J


def write_deck_distributing(path, mesh_inp, nodes, elems, inner_nodes, outer_nodes, E, nu):
    """Distributing coupling written out explicitly (ccx 2.22 *COUPLING/*DISTRIBUTING returned zero reference-node
    motion in our test): the unit force / moment at the weighted centroid c of the inner surface is spread as nodal
    forces f_i = w_i F / W (force) and f_i = w_i (J^-1 M) x r_i (moment); the work-conjugate motion of c is
    u_c = sum w_i u_i / W, th_c = J^-1 sum w_i r_i x u_i (read back by read_distributing).  The surface may deform."""
    w = distributing_weights(nodes, elems, inner_nodes)
    if not w:
        raise RuntimeError("no element faces found on the inner interface")
    c, r, wt, ids, J = _dist_frame(nodes, w)
    Ji = np.linalg.inv(J)
    W = wt.sum()
    with open(path, "w") as fh:
        _deck_head(fh, mesh_inp, inner_nodes, outer_nodes, E, nu, "distributing")
        fh.write("*NSET, NSET=NLOAD\n")
        _write_lines(fh, ids)
        fh.write("*BOUNDARY\nNOUTER, 1, 3\n")
        for j in range(6):
            if j < 3:
                F = np.zeros((len(ids), 3))
                F[:, j] = wt / W
            else:
                M = np.zeros(3)
                M[j - 3] = 1.0
                a = Ji @ M
                F = wt[:, None] * np.cross(a[None, :], r)
            fh.write("*STEP\n*STATIC, SOLVER=SPOOLES\n*CLOAD, OP=NEW\n")
            for n, f in zip(ids, F):
                for d in range(3):
                    if f[d] != 0.0:
                        fh.write("%d, %d, %.12g\n" % (n, d + 1, f[d]))
            fh.write("*NODE PRINT, NSET=NLOAD\nU\n*END STEP\n")
    return dict(c=c, r=r, wt=wt, ids=ids, J=J, W=W)


def _read_dat_steps(path):
    steps = []
    with open(path) as fh:
        for line in fh:
            if "displacements (vx,vy,vz)" in line:
                steps.append({})
                continue
            p = line.split()
            if len(p) == 4 and steps:
                try:
                    steps[-1][int(p[0])] = [float(v) for v in p[1:]]
                except ValueError:
                    pass
    if len(steps) != 6:
        raise RuntimeError("expected 6 steps in %s, found %d" % (path, len(steps)))
    return steps


def read_distributing(path, dd):
    """6x6 compliance about the weighted centroid c (mm, rad per N, N mm)."""
    steps = _read_dat_steps(path)
    Ji = np.linalg.inv(dd["J"])
    C = np.zeros((6, 6))
    for j, st in enumerate(steps):
        U = np.array([st[i] for i in dd["ids"]])
        C[0:3, j] = (dd["wt"][:, None] * U).sum(0) / dd["W"]
        C[3:6, j] = Ji @ (dd["wt"][:, None] * np.cross(dd["r"], U)).sum(0)
    return C


def ccx_output_check(workdir, job, rc, stdout, nsteps=6, node_file=False, nodes=None):
    """Completeness of a CalculiX run: return code, '*ERROR' lines, 'Job finished' in stdout, number of
    displacement blocks in <job>.dat, and (node_file) the end record ' 9999' of <job>.frd.
    Returns dict(ok, problems, ...); used by run_ccx, which raises CcxIncomplete when ok is False."""
    dat = os.path.join(workdir, job + ".dat")
    frd = os.path.join(workdir, job + ".frd")
    n_dat = 0
    if os.path.exists(dat):
        with open(dat, errors="replace") as fh:
            n_dat = sum(1 for line in fh if "displacements (vx,vy,vz)" in line)
    frd_end = None
    if node_file:
        frd_end = False
        if os.path.exists(frd) and os.path.getsize(frd) > 0:
            with open(frd, "rb") as fh:
                fh.seek(max(0, os.path.getsize(frd) - 200))
                tail = fh.read().strip().splitlines()
                frd_end = bool(tail) and tail[-1].strip().startswith(b"9999")
    lines = [l for l in (stdout or "").splitlines() if l.strip()]
    probs = []
    if rc != 0:
        probs.append("exit code %d (0x%08X)" % (rc, rc & 0xFFFFFFFF))
    errs = [l.strip() for l in lines if "*ERROR" in l]
    if errs:
        probs.append("; ".join(errs[:5]))
    finished = "Job finished" in (stdout or "")
    if not finished:
        probs.append("no 'Job finished' line (last line: %r)" % (lines[-1].strip() if lines else ""))
    if n_dat != nsteps:
        probs.append("%d of %d load steps in %s.dat" % (n_dat, nsteps, job))
    if node_file and not frd_end:
        probs.append("%s.frd incomplete (no end record)" % job)
    return dict(ok=not probs, problems=probs, rc=rc, job_finished=finished, dat_steps=n_dat, frd_complete=frd_end,
                nodes=nodes)


def run_ccx(workdir, job, timeout=3600, nsteps=6, node_file=False, nodes=None):
    """Run CalculiX on <workdir>/<job>.inp; raise CcxIncomplete with a clear message when it stops early (the
    bundled ccx can end without an error message: e.g. SPOOLES on a 376k-node mesh).  Returns the wall time."""
    env = dict(os.environ)
    env["OMP_NUM_THREADS"] = CCX_THREADS
    env["CCX_NPROC_EQUATION_SOLVER"] = CCX_THREADS
    t0 = time.time()
    try:
        p = process.run([CCX, "-i", job], timeout=timeout, cwd=workdir, env=env, encoding="utf-8", errors="replace")
    except subprocess.TimeoutExpired:
        raise CcxIncomplete("CalculiX did not finish within %.0f s (%s nodes; %s)" % (timeout, nodes, workdir))
    dt = time.time() - t0
    with open(os.path.join(workdir, job + ".log"), "w", encoding="utf-8") as fh:
        fh.write(p.stdout)
        fh.write(p.stderr or "")
        fh.write("\n[RotorDyn] exit code %d, wall %.1f s\n" % (p.returncode, dt))
    chk = ccx_output_check(workdir, job, p.returncode, p.stdout, nsteps, node_file, nodes)
    if not chk["ok"]:
        raise CcxIncomplete("CalculiX stopped before finishing (%s nodes, %.0f s): %s. The bundled CalculiX (SPOOLES) "
                            "can stop without a message on large meshes or when memory runs out; use larger element "
                            "sizes. Files: %s" % (nodes if nodes is not None else "?", dt, "; ".join(chk["problems"]),
                                                  workdir))
    return dt


def read_rigid(path, ref, rot):
    """6x6 compliance of the rigid ring: translations of REF, rotations of ROT per step (mm, rad per N, N mm)."""
    steps = _read_dat_steps(path)
    C = np.zeros((6, 6))
    for j, st in enumerate(steps):
        C[0:3, j] = st[ref]
        C[3:6, j] = st[rot]
    return C


# ============================================================================================ mass
def mass_properties(shape, rho):
    """Mass, centre of mass and inertia tensor about the centre of mass (SI) of a solid or compound (mm)."""
    sols = shape.Solids if shape.ShapeType != "Solid" else [shape]
    m_tot, s1, J0 = 0.0, np.zeros(3), np.zeros((3, 3))
    for s in sols:
        v = s.Volume * 1e-9
        m = rho * v
        c = np.array([s.CenterOfMass.x, s.CenterOfMass.y, s.CenterOfMass.z]) * 1e-3
        Jc = np.array(s.MatrixOfInertia.A).reshape(4, 4)[:3, :3] * 1e-15 * rho
        # move to the origin (parallel axes), accumulate
        J0 += Jc + m * (np.dot(c, c) * np.eye(3) - np.outer(c, c))
        s1 += m * c
        m_tot += m
    cg = s1 / m_tot
    Jcg = J0 - m_tot * (np.dot(cg, cg) * np.eye(3) - np.outer(cg, cg))
    return dict(m_kg=m_tot, cg_m=cg.tolist(), inertia_cg_kgm2=Jcg.tolist(), volume_m3=m_tot / rho, rho=rho)


# ============================================================================================ main entry
SI = np.diag([1e3, 1e3, 1e3, 1.0, 1.0, 1.0])      # q_mm = SI q_SI
FS = np.diag([1.0, 1.0, 1.0, 1e-3, 1e-3, 1e-3])    # f_SI = FS f_mm


def condensed_stiffness(shape, inner_sel, outer_sel, E_pa, nu, rho, h_max, h_min=0.0, regions=(),
                        ref_point=None, couplings=("rigid",), workdir=".", name="support", source="",
                        mass_condensed=False, max_nodes=None) -> dict:
    """Full FEM conversion.  Lengths of `shape`, selectors, h and ref_point in mm.  E in Pa, rho in kg/m^3.
    regions = [(selector or face list, size_mm), ...].  mass_condensed=True adds the Guyan mass of the inner
    interface from the rigid-coupling static shapes ('mass_condensed').  max_nodes: node-count guard (None =
    MAX_NODES, RD_FEM_MAX_NODES; 0 = none): a larger mesh raises MeshTooLarge before CalculiX runs.  Returns a dict
    in the support-element format (SI)."""
    max_nodes = MAX_NODES if max_nodes is None else int(max_nodes)
    os.makedirs(workdir, exist_ok=True)
    T = {}
    t0 = time.time()
    inner = select_faces(shape, inner_sel)
    outer = select_faces(shape, outer_sel)
    if not inner or not outer:
        raise RuntimeError("interface selection failed: inner %s outer %s" % (inner, outer))
    regs = []
    for sel, size in regions:
        faces = sel if isinstance(sel, (list, tuple)) and sel and isinstance(sel[0], str) else select_faces(shape, sel)
        regs.append((faces, size))
    doc, part, mesh, minfo = mesh_solid(shape, h_max, h_min, regs, 2, name)
    minfo["max_nodes"] = max_nodes
    if max_nodes and minfo["nodes"] > max_nodes:
        n = minfo["nodes"]
        App.closeDocument(doc.Name)
        raise MeshTooLarge(n, max_nodes, h_max, [s for _, s in regs])
    # second-order tets with a non-positive Jacobian make CalculiX stop ('nonpositive jacobian'). Found on the
    # filleted cage: flat sliver tets (volume ~1e-4 mm^3, 1-2 mm edges) whose midside nodes lie ~1e-4 mm off the
    # chord; gmsh high-order optimisation and straight-sided elements did not remove them. Repair: the midside
    # nodes of the inverted elements are moved to their chord midpoints (shift reported) and mesh.inp is rewritten.
    mesh_inp = os.path.join(workdir, "mesh.inp")
    t1 = time.time()
    mesh.FemMesh.writeABAQUS(mesh_inp, 1, False)
    T["export_s"] = time.time() - t1
    nodes, elems = _read_inp_mesh(mesh_inp)
    jmin = min_jacobian_ratio(nodes, elems)
    minfo["min_jacobian_ratio"] = jmin
    if jmin <= 0.0:
        rep = repair_midside_nodes(mesh_inp, nodes, elems)
        nodes, elems = _read_inp_mesh(mesh_inp)
        rep["min_jacobian_ratio_before"] = jmin
        rep["min_jacobian_ratio_after"] = min_jacobian_ratio(nodes, elems)
        minfo["midside_repair"] = rep
        minfo["min_jacobian_ratio"] = rep["min_jacobian_ratio_after"]
        if rep["min_jacobian_ratio_after"] <= 0.0:
            raise RuntimeError("the mesh has %d inverted second-order elements (min Jacobian ratio %.3g; flat slivers "
                               "that the midside repair does not remove): change the element sizes (another h_max "
                               "or refinement-region size) and run again" % (rep["elements"], jmin))
    T["mesh_s"] = minfo["mesh_s"]
    fm = mesh.FemMesh
    sh = part.Shape

    def nodes_of(faces):
        s = set()
        for f in faces:
            s.update(fm.getNodesByFace(sh.getElement(f)))
        return s

    ni, no = nodes_of(inner), nodes_of(outer)
    if ni & no:
        raise RuntimeError("inner and outer interfaces share %d nodes" % len(ni & no))
    # reference point: centre of the inner faces' area on the axis (x of the area centroid)
    if ref_point is None:
        a = sum(sh.getElement(f).Area for f in inner)
        xc = sum(sh.getElement(f).Area * sh.getElement(f).CenterOfMass.x for f in inner) / a
        ref_point = (xc, 0.0, 0.0)
    xo = [sh.getElement(f).CenterOfMass.x for f in outer]

    res, asym, centroid = {}, {}, {}
    mcond = None
    for cp in couplings:
        job = "k_" + cp
        deck = os.path.join(workdir, job + ".inp")
        if cp == "rigid":
            ref, rot = write_deck_rigid(deck, mesh_inp, nodes, ni, no, ref_point, E_pa * 1e-6, nu,
                                        node_file=mass_condensed)
        elif cp == "distributing":
            dd = write_deck_distributing(deck, mesh_inp, nodes, elems, ni, no, E_pa * 1e-6, nu)
        else:
            raise ValueError(cp)
        T["ccx_%s_s" % cp] = run_ccx(workdir, job, node_file=(cp == "rigid" and mass_condensed),
                                     nodes=minfo["nodes"])
        if cp == "rigid":
            C = read_rigid(os.path.join(workdir, job + ".dat"), ref, rot)
        else:
            C = read_distributing(os.path.join(workdir, job + ".dat"), dd)
        Kmm = np.linalg.inv(C)
        asym[cp] = float(np.abs(Kmm - Kmm.T).max() / np.abs(Kmm).max())
        Kmm = 0.5 * (Kmm + Kmm.T)
        if cp == "rigid" and mass_condensed:
            t2 = time.time()
            steps = read_frd_disp(os.path.join(workdir, job + ".frd"))
            mcond = condensed_mass(nodes, elems, steps, Kmm, rho, ref_point)
            T["mass_condensed_s"] = time.time() - t2
        if cp == "distributing":       # about the weighted centroid c -> about the reference point
            Kmm = shift_reference(Kmm, np.asarray(ref_point) - dd["c"])
            centroid[cp] = (dd["c"] * 1e-3).tolist()
        K = FS @ Kmm @ SI
        res[cp] = K

    mp = mass_properties(sh, rho)
    T["total_s"] = time.time() - t0
    out = dict(
        schema="rdstudio-support/1",
        name=name,
        source=source,
        method="fem",
        dofs=["ux", "uy", "uz", "rx", "ry", "rz"],
        reference_point_m=[v * 1e-3 for v in ref_point],
        interfaces=dict(
            inner=dict(role="bearing", faces=inner, nodes=len(ni), x_m=ref_point[0] * 1e-3),
            outer=dict(role="casing", faces=outer, nodes=len(no), x_m=[v * 1e-3 for v in xo],
                       condition="fixed (dofs 1-3 of all interface nodes)")),
        K={cp: res[cp].tolist() for cp in res},
        coupling=list(res),
        K_asymmetry=asym,
        distributing_centroid_m=centroid,
        mass=mp,
        material=dict(E_Pa=E_pa, nu=nu, rho=rho),
        mesh=minfo,
        timings_s=T,
        solver="CalculiX %s (SPOOLES), %s threads" % (_ccx_version(), CCX_THREADS),
    )
    if mcond is not None:
        mcond["m_mesh_over_solid"] = mcond["m_mesh_kg"] / mp["m_kg"]
        out["mass_condensed"] = mcond
    App.closeDocument(doc.Name)
    return out


_CCX_VER = None


def _ccx_version():
    global _CCX_VER
    if _CCX_VER is None:
        try:
            p = subprocess.run([CCX, "-v"], capture_output=True, text=True, timeout=30)
            m = re.search(r"Version\s+([\d.]+)", p.stdout + p.stderr)
            _CCX_VER = m.group(1) if m else "?"
        except Exception:
            _CCX_VER = "?"
    return _CCX_VER


def save_json(d, path):
    with open(path, "w") as fh:
        json.dump(d, fh, indent=1)
