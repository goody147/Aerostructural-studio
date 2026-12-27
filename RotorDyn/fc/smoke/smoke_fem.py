# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""Test of the finite-element tools of FreeCAD that the converter uses (run headless with FreeCADCmd):

  freecadcmd.exe smoke_fem.py

(1) PartDesign Body with a constrained Sketcher half-profile of a stepped shaft, revolved about the sketch X axis
    (= global X = rotor axis);
(2) FEM analysis: steel material, fixed end face, transverse tip force on the other end face, gmsh second-order
    tetrahedra through FreeCAD's FEM mesher API, CalculiX through FreeCAD's solver object (ccxtools);
(3) reads the maximum displacement and compares it with a Timoshenko hand estimate of the stepped cantilever.
Writes out/smoke_result.json and out/smoke_shaft.FCStd (opened by smoke_gui.FCMacro for the screenshot).
Units inside FreeCAD: mm, N, MPa.
"""
import json
import math
import os
import sys
import time

import FreeCAD as App
import Part
import Sketcher
import ObjectsFem

HERE = os.path.dirname(os.path.abspath(__file__)) if "__file__" in dir() else os.getcwd()
OUT = os.path.join(HERE, "out" + os.environ.get("SMOKE_TAG", ""))   # SMOKE_TAG: separate output folder
os.makedirs(OUT, exist_ok=True)

# stepped shaft: (x0, x1, diameter) [mm]
STEPS = ((0.0, 100.0, 20.0), (100.0, 250.0, 30.0), (250.0, 350.0, 20.0))
E_MPA, NU, RHO = 206000.0, 0.30, 7850.0
F_TIP = 500.0          # N, along -y at x = 350 mm
H_MESH = float(os.environ.get("SMOKE_H", "4.0"))   # characteristic length max [mm]

T = {}
t0 = time.time()

# CalculiX with 4 threads (ccxtools ignores OMP_NUM_THREADS unless this preference is > 1)
App.ParamGet("User parameter:BaseApp/Preferences/Mod/Fem/Ccx").SetInt("AnalysisNumCPUs", 4)

doc = App.newDocument("smoke_shaft")

# ------------------------------------------------------------------------------------------- (1) sketch + revolve
body = doc.addObject("PartDesign::Body", "Body")
xy = None
for f in body.Origin.OriginFeatures:
    role = getattr(f, "Role", "") or f.Name
    if role.startswith("XY_Plane"):
        xy = f
sk = body.newObject("Sketcher::SketchObject", "Profile")
sk.AttachmentSupport = [(xy, "")]
sk.MapMode = "FlatFace"

# closed half-profile: axis line, then outline back to the origin
pts = [(0.0, 0.0), (STEPS[-1][1], 0.0)]
for x0, x1, d in reversed(STEPS):
    pts.append((x1, d / 2))
    pts.append((x0, d / 2))
# remove consecutive duplicates (end of one step = start of the next has two radii: both remain)
P = [App.Vector(x, y, 0) for x, y in pts]
n = len(P)
for i in range(n):
    sk.addGeometry(Part.LineSegment(P[i], P[(i + 1) % n]), False)
cons = []
for i in range(n):
    cons.append(Sketcher.Constraint("Coincident", i, 2, (i + 1) % n, 1))
# point 1 of line 0 on the origin (root point = -1, 1)
cons.append(Sketcher.Constraint("Coincident", 0, 1, -1, 1))
for i in range(n):
    a, b = P[i], P[(i + 1) % n]
    if abs(a.y - b.y) < 1e-9:
        cons.append(Sketcher.Constraint("Horizontal", i))
    else:
        cons.append(Sketcher.Constraint("Vertical", i))
sk.addConstraint(cons)
# dimensions: step lengths and radii (the axis length is the sum of the step lengths; adding it would
# over-constrain the sketch)
geo_dims = 0
for i in range(1, n):
    a, b = P[i], P[(i + 1) % n]
    if abs(a.y - b.y) < 1e-9:      # horizontal outline segment: its length and its height
        sk.addConstraint(Sketcher.Constraint("DistanceX", i, 2, i, 1, abs(a.x - b.x)))
        sk.addConstraint(Sketcher.Constraint("DistanceY", -1, 1, i, 1, a.y))
        geo_dims += 1
doc.recompute()
dof = sk.solve()
T["sketch_s"] = time.time() - t0
print("sketch: %d lines, %d constraints, solve() -> %s, fully constrained: %s" % (
    n, len(sk.Constraints), dof, getattr(sk, "FullyConstrained", "n/a")))

rev = body.newObject("PartDesign::Revolution", "Revolution")
rev.Profile = sk
rev.ReferenceAxis = (sk, ["H_Axis"])
rev.Angle = 360.0
sk.Visibility = False
doc.recompute()
shape = body.Shape
print("revolution valid:", shape.isValid(), "volume %.1f mm3, faces %d" % (shape.Volume, len(shape.Faces)))
vol_hand = sum(math.pi * d * d / 4 * (x1 - x0) for x0, x1, d in STEPS)
T["revolve_s"] = time.time() - t0 - T["sketch_s"]

# planar end faces by geometry
def end_face(x):
    for i, f in enumerate(shape.Faces):
        if f.Surface.__class__.__name__ == "Plane" and abs(f.CenterOfMass.x - x) < 1e-6:
            return "Face%d" % (i + 1)
    raise RuntimeError("no planar face at x=%g" % x)

f_fix, f_load = end_face(0.0), end_face(STEPS[-1][1])
print("fixed face", f_fix, "load face", f_load)

# ------------------------------------------------------------------------------------------- (2) FEM
t1 = time.time()
analysis = ObjectsFem.makeAnalysis(doc, "Analysis")
solver = ObjectsFem.makeSolverCalculiXCcxTools(doc, "CalculiXCcxTools")
solver.AnalysisType = "static"
solver.SplitInputWriter = False
analysis.addObject(solver)

mat_obj = ObjectsFem.makeMaterialSolid(doc, "Steel")
mat = mat_obj.Material
mat["Name"] = "rig steel"
mat["YoungsModulus"] = "%g MPa" % E_MPA
mat["PoissonRatio"] = str(NU)
mat["Density"] = "%g kg/m^3" % RHO
mat_obj.Material = mat
analysis.addObject(mat_obj)

fix = ObjectsFem.makeConstraintFixed(doc, "Fixed")
fix.References = [(body, f_fix)]
analysis.addObject(fix)

line = doc.addObject("Part::Line", "LoadDirection")      # straight edge along -y gives the force direction
line.X1, line.Y1, line.Z1 = 0.0, 0.0, 0.0
line.X2, line.Y2, line.Z2 = 0.0, -10.0, 0.0
line.Visibility = False
force = ObjectsFem.makeConstraintForce(doc, "TipForce")
force.References = [(body, f_load)]
force.Force = "%g N" % F_TIP
force.Direction = (line, ["Edge1"])
force.Reversed = False
analysis.addObject(force)
doc.recompute()
print("force DirectionVector", force.DirectionVector)
if force.DirectionVector.y > 0:      # make sure it points to -y
    force.Reversed = True
    doc.recompute()
    print("  reversed ->", force.DirectionVector)

mesh = ObjectsFem.makeMeshGmsh(doc, "Mesh")
mesh.Shape = body
mesh.ElementOrder = "2nd"
mesh.CharacteristicLengthMax = "%g mm" % H_MESH
mesh.CharacteristicLengthMin = "0 mm"
analysis.addObject(mesh)
doc.recompute()

from femmesh import gmshtools
tm = time.time()
gt = gmshtools.GmshTools(mesh)
err = gt.create_mesh()
T["mesh_s"] = time.time() - tm
fm = mesh.FemMesh
print("gmsh: error=%r nodes %d volumes %d (%.2f s)" % (err, fm.NodeCount, fm.VolumeCount, T["mesh_s"]))

from femtools import ccxtools
ts = time.time()
fea = ccxtools.FemToolsCcx(analysis, solver)
fea.purge_results()
fea.update_objects()
wdir = os.path.join(OUT, "ccx_work")
os.makedirs(wdir, exist_ok=True)       # setup_working_dir(create=True) does not create it (falls back to %TEMP%)
fea.setup_working_dir(wdir)
fea.setup_ccx()
msg = fea.check_prerequisites()
if msg:
    print("prerequisites:", msg)
    sys.exit(1)
fea.write_inp_file()
T["write_inp_s"] = time.time() - ts
tc = time.time()
fea.ccx_run()
T["ccx_run_s"] = time.time() - tc
tc = time.time()
fea.load_results()
T["load_results_s"] = time.time() - tc
T["solve_s"] = time.time() - ts
print("ccx working dir:", fea.working_dir)

res = None
for o in analysis.Group:
    if o.isDerivedFrom("Fem::FemResultObjectPython") or o.TypeId == "Fem::FemResultObjectPython":
        res = o
if res is None:
    for o in doc.Objects:
        if hasattr(o, "DisplacementLengths"):
            res = o
umax = max(res.DisplacementLengths)
uy = [v.y for v in res.DisplacementVectors]
uy_min = min(uy)

# ------------------------------------------------------------------------------------------- (3) hand estimate
E = E_MPA                      # N/mm^2
G = E / (2 * (1 + NU))
L = STEPS[-1][1]
kappa = 6 * (1 + NU) / (7 + 6 * NU)      # solid circle (Cowper)
bend = shear = 0.0
for x0, x1, d in STEPS:
    I = math.pi * d ** 4 / 64
    A = math.pi * d * d / 4
    # tip deflection by unit load: int (L-x)^2 / EI dx  (+ shear int 1/(kGA) dx)
    bend += ((L - x0) ** 3 - (L - x1) ** 3) / 3 / (E * I)
    shear += (x1 - x0) / (kappa * G * A)
d_hand_eb = F_TIP * bend
d_hand_t = F_TIP * (bend + shear)

# the force constraint spreads F over the end face nodes; uy at the axis node of the tip face
out = dict(
    sketch=dict(lines=n, constraints=len(sk.Constraints), solve_return=dof,
                fully_constrained=bool(getattr(sk, "FullyConstrained", False))),
    solid=dict(valid=shape.isValid(), volume_mm3=shape.Volume, volume_hand_mm3=vol_hand, faces=len(shape.Faces)),
    mesh=dict(h_max_mm=H_MESH, order=2, nodes=fm.NodeCount, tets=fm.VolumeCount),
    fem=dict(umax_mm=umax, uy_min_mm=uy_min),
    hand=dict(euler_bernoulli_mm=d_hand_eb, timoshenko_mm=d_hand_t,
              ratio_fem_to_timoshenko=umax / d_hand_t, ratio_fem_to_eb=umax / d_hand_eb),
    timings_s=T,
    freecad=App.Version()[:4],
)
T["total_s"] = time.time() - t0
fcstd = os.path.join(OUT, "smoke_shaft.FCStd")
doc.saveAs(fcstd)
out["fcstd"] = fcstd
with open(os.path.join(OUT, "smoke_result.json"), "w") as fh:
    json.dump(out, fh, indent=1)
print(json.dumps(out, indent=1))
