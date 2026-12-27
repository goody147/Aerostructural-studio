# convert: equivalent-model converter for support structures

The package `convert` reduces a support structure of a rotor (squirrel cage, strut frame, bearing housing, or any
solid from a template, a user model, or a STEP (ISO 10303) file) to a 6x6 stiffness and the mass properties at the
bearing for the lateral model. Parametric templates have a closed-form beam-theory stiffness, and any solid can
be converted by the finite-element method (FEM) with gmsh and CalculiX inside FreeCAD. The result is a support
element in JSON (JavaScript Object Notation) with the format `rdstudio-support/1` ([FORMAT.md](FORMAT.md)).

The FEM route runs in FreeCAD 1.1.4 (Windows portable build) with the Python 3.11, gmsh 4.15.0, and CalculiX 2.22
(SPOOLES solver) bundled with it; nothing else is installed or downloaded. `analytic.py` and `support_format.py` need
numpy only. Paths outside this folder are relative to the root folder of the package or repository, and `<FreeCAD>`
is the FreeCAD 1.1.4 folder.

## 1. Contents

| File | Content |
|---|---|
| `api.py` | entry points `analytic_support`, `fem_support` (template), and `fem_support_shape` (any solid) |
| `templates.py` | FreeCAD Part geometry (mm), interface selectors, refinement regions, and analytic matrices of the templates `squirrel_cage`, `cage_ribs_only` (diagnostic), `strut_frame` (rigid outer ring or ring in a casing tube), and `bearing_housing` |
| `fem.py` | face selection by name or geometry, gmsh meshing through FreeCAD FEM, element check, CalculiX decks (rigid and distributing), run checks, result parsing, mass properties, condensed mass |
| `analytic.py` | numpy-only 3-D Timoshenko frame model with rigid links and static condensation; closed forms of the cage and the strut frame; flexible outer ring on the casing shear flow; reference-point shift; center of stiffness |
| `support_format.py` | output format: derived 4x4 lateral-tilt block, equivalent link at the center of stiffness, stiffness and masses for the links of the lateral model, validation |
| `convergence.py` | Richardson-type estimate from three meshes |
| `process.py` | start of gmsh and CalculiX without the power throttling of Windows |
| `FORMAT.md` | the `rdstudio-support/1` format |
| `RotorDyn/fc/stepio.py` | STEP export and import |
| `RotorDyn/fc/smoke/` | FreeCAD FEM smoke test (`smoke_fem.py`, `smoke_gui.FCMacro`) |
| `RotorDyn/rdgui/convert_runner.py` | FEM conversion in a separate FreeCADCmd process, started by the panel of the graphical user interface (GUI) |
| `tests/convert/` | test scripts `t0`, `t1`, `t5`, `t6`, and `t9` (section 2) |
| `tests/ref/` | stored conversions and a STEP solid of a squirrel cage, which the tests read ([tests/ref/REF_README.md](../../tests/ref/REF_README.md)) |

## 2. Use

### Workbench

Select a bearing support or a strut frame and run RotorDyn > Convert to equivalent model. The panel computes the
analytic stiffness of a template in a background thread and runs the FEM conversion in a separate FreeCADCmd process
(`RotorDyn/rdgui/convert_runner.py`). RotorDyn > Import support from STEP adds a user solid, whose interfaces are
picked faces (Pick inner faces, Pick outer faces), a cylinder, or a plane at x. The FEM properties of the support
select the condensed mass (`FemCondensedMass`, on by default) and a study on three meshes (`FemMeshStudy`, off by
default, refinement ratio `FemStudyRatio` = 1.4); `ConvertedLinkModel` and `SupportMass` select how the analysis uses
the result ([FORMAT.md](FORMAT.md)).

### Library

The converter runs inside FreeCAD's Python with the folder `RotorDyn` on the Python path:

```python
from convert import templates, api, support_format as sf
t = templates.squirrel_cage(n_ribs=12, rib_b=1.9, rib_h=1.9, rib_L=32.0, r_rib=24.5)   # mm
d0 = api.analytic_support(t)                                  # instant, beam theory
d1 = api.fem_support(t, h_max=3.0, h_region=0.95, workdir="out/cage")   # gmsh + CalculiX
from fc import stepio
shape, rep = stepio.import_step("user_support.step")
d2 = api.fem_support_shape(shape, {"cylinder": {"radius": 21.0, "x_range": [0, 12]}},
                           {"plane_x": {"x": 50.0}}, dict(E=2.06e11, nu=0.3, rho=7850.0), h_max=3.0,
                           regions=[({"box_x": [12, 44]}, 0.95)], workdir="out/user")
sf.save(d1, "cage_support.json")
```

`fem_support` and `fem_support_shape` take `mass_condensed=True` for the condensed mass and `max_nodes` for the node
limit (section 3). CalculiX runs with `OMP_NUM_THREADS=4` (`RD_CCX_THREADS` changes it), one job at a time.

### Test scripts

The test scripts in `tests/convert/` run in FreeCAD's bundled Python (`<FreeCAD>/bin/python.exe`, which imports
FreeCAD after `sys.path.append(<FreeCAD>/bin)`) or in `freecadcmd.exe`; those marked "numpy only" run in any Python
with numpy. The scripts find the package root themselves (or through `RDSTUDIO_ROOT`) and write their results to
`tests/convert/out/`, one folder per FEM run with its decks, logs, and `support.json`.

```
# FreeCAD FEM smoke test
cd RotorDyn/fc/smoke
<FreeCAD>/bin/freecadcmd.exe smoke_fem.py                      # -> out/smoke_result.json, out/smoke_shaft.FCStd
SMOKE_H=2.5 SMOKE_TAG=_h2.5 <FreeCAD>/bin/freecadcmd.exe smoke_fem.py    # other mesh size, separate folder
<FreeCAD>/bin/freecad.exe smoke_gui.FCMacro                    # -> out/smoke_screenshot.png (+ _log.json), quits

# converter
cd tests/convert
<FreeCAD>/bin/python.exe t0_cantilever.py 4                    # self-test against a beam (rigid + distributing)
<FreeCAD>/bin/python.exe t1_templates.py                       # template geometry, selectors, analytic values (fast)
python t5_analytic_unit.py                                     # unit checks of analytic.py, support_format.py (numpy only)
<FreeCAD>/bin/python.exe t6_fem_unit.py                        # Richardson estimate, tet10 mass, Guyan mass
<FreeCAD>/bin/python.exe t9_fem_guard.py                       # node limit, detection of incomplete CalculiX runs
```

With SPOOLES on 4 threads of an Intel Core i9-13900KF, the six load cases of one idealization take approximately 50 s at
90k nodes, 160 s at 200k nodes, and 340 s at 300k nodes, and meshing takes 3-20 s. A full cage conversion with both
idealizations takes approximately 2 min (coarse mesh) to 6 min (medium mesh), and a strut frame 0.5-4 min. Windows 11
runs programs without a window on slow cores and at a low clock. The converter switches this off for gmsh, CalculiX, and
its own process, which shortens the solution by a factor of approximately 1.6.

## 3. Method

### Interfaces and selectors

The input is a solid (template, user model, or STEP import), two interface selectors, and a material. The
bearing-side (inner) interface is a set of faces, normally the bore of the bearing ring. The casing-side (outer)
interface is a set of faces held fixed, such as a flange back face, an outer ring face, or the ends of a casing tube.
The stiffness is given about a reference point O on the rotor axis, by default the center of the bearing-side
interface. The rotor axis is the global x axis, and lengths inside FreeCAD are in mm. Selectors choose faces by name
or by geometry, and a list of selectors selects the union of their faces.

| Selector | Faces |
|---|---|
| `{"faces": ["Face12", ...]}` | the named faces (the GUI pick) |
| `{"cylinder": {"radius": r, "x_range": [x0, x1]}}` | cylindrical faces of radius r about the x axis whose center of mass lies in `x_range` |
| `{"plane": {"x": x0, "r_range": [r0, r1]}}` | planar faces normal to x at x = x0 whose center-of-mass radius lies in `r_range` |
| `{"plane_x": {"x": x0}}` | every planar face at x = x0 |
| `{"box_x": [x0, x1]}` | planar faces inside the axial slab (refinement regions) |
| `{"slab_x": [x0, x1]}` | faces of any type inside the axial slab, including fillets |
| `{"radial_box": [r0, r1]}` | planar faces with all vertices in the radial band (refinement regions) |

### Finite-element model

gmsh meshes the solid with second-order 10-node tetrahedra (tet10) through FreeCAD (`FemMeshGmsh`, `MeshRegion`),
and the mesh is exported with `FemMesh.writeABAQUS`. `fem.py` writes the CalculiX deck itself, not through the
solver writer of FreeCAD, to control the six load cases and the couplings, and CalculiX solves six static steps with
SPOOLES. Before CalculiX runs, `fem.py` refuses meshes above `MAX_NODES` = 300,000 nodes (`RD_FEM_MAX_NODES` or
the argument `max_nodes`, 0 for no limit; exception `MeshTooLarge`) and checks the curved elements. If a second-order
tetrahedron has a non-positive Jacobian (`min_jacobian_ratio` <= 0), the midside nodes of the inverted elements are
moved to their chord midpoints, and the conversion stops with a message when inverted elements remain. After the run,
`run_ccx` checks that CalculiX has finished all six steps (exception `CcxIncomplete`).

Two interface idealizations are run by default:

- `rigid`: `*RIGID BODY` on the interface nodes with a reference node at O and a rotation node, and a unit force or
  moment per step; the displacements of the two nodes give the 6x6 compliance. The constraint is the same as
  prescribing rigid unit motions u = u0 + theta x (x - xO) on all bore nodes and summing the reactions.
- `distributing`: unit loads at the weighted centroid c of the interface become nodal forces w_i F / W (force) and
  w_i (J^-1 M) x r_i (moment), where w_i are the consistent nodal forces of a unit traction on the 6-node faces,
  W = sum w_i, and J = sum w_i (|r_i|^2 I - r_i r_i^T). The motion of c is read back as the work-conjugate mean
  u_c = sum w_i u_i / W, theta_c = J^-1 sum w_i r_i x u_i, which makes the compliance symmetric by construction (the
  measured asymmetry before symmetrization is 1e-9 to 6e-9). The matrix is then moved from c to O. Because the
  interface may ovalize, this idealization gives the softer of the two limits. The loads are written out explicitly
  because `*COUPLING` with `*DISTRIBUTING` returns zero motion of the reference node in the bundled CalculiX
  (section 5).

### Result

The result holds the 6x6 stiffness K of each idealization about O, the 4x4 lateral-tilt block in the order
[v, w, tz, b], an equivalent diagonal link (k and kt at the center of stiffness x_c, where the lateral-tilt
coupling vanishes), the mass, center of mass, and inertia of the exact solid, the interface faces and node counts, and
the mesh and timing data ([FORMAT.md](FORMAT.md)). With `mass_condensed=True`, `fem.condensed_mass` adds the
Guyan-condensed mass of the inner interface, computed from the static displacement fields of the rigid-coupling run.
The lateral model uses either the coupled 4x4 block or the diagonal link at the center of stiffness.

### Mesh study

The GUI runner can convert a support on three meshes, from coarse to fine, and adds a Richardson-type estimate of
each quantity (apparent order, extrapolated value, and grid convergence index, `convergence.py`); the result is that
of the finest mesh. A study mesh above the node limit is replaced by a coarser one (marked `capped` in the study).

### Analytic route

`analytic.py` is a small 3-D Timoshenko frame finite-element model: ribs and struts are beams, rigid rings are rigid
links, and the stiffness is condensed statically to O. For N >= 3 equally spaced guided ribs, the lateral stiffness is

    k = (N/2) (12 E I_r / L^3 + 12 E I_t / L^3)

with radial (I_r) and tangential (I_t) bending; each rib at angle phi contributes k_r cos^2 phi + k_t sin^2 phi, and
the sums of cos^2 phi and sin^2 phi are N/2. With ribs of the width b and the height h, this is
k = N E b h (b^2 + h^2) / (2 L^3). With rigid rings, the coupling vanishes at the rib mid-span (x_c = L/2), where the tilt
stiffness is (N/2)(E A R^2 / L + E (I_r + I_t) / L).

## 4. Limitations

- Each idealization requires six factorizations with SPOOLES, the only direct solver linked in the bundled CalculiX;
  they dominate the run time.
- The rigid-bore idealization has stress singularities where the bore meets a free surface. Use the distributing value,
  or a finer region at the bore edges, where this matters.
- The converter gives the support stiffness relative to a fixed casing interface. The flexibility of the casing side
  (casing shell modes, outer-ring mass) belongs to the stator model.
- The FEM fixes all nodes of the outer faces in the translational degrees of freedom 1-3; a bolted flange with
  discrete bolts or a spigot fit is not modeled.
- Meshes above 300,000 nodes are refused by default, because the bundled CalculiX stops without a message on the
  376,342-node mesh of a cage with rounded rib roots (section 5).
- The converted stiffnesses are not compared with measurements. The beam theory of section 3 gives an independent value
  for the templates.

## 5. Notes on FreeCAD 1.1.4 and CalculiX 2.22

The converter and the smoke test use the calls of the FreeCAD application programming interface (API) and the solver
settings listed below.

- Sketch: `body.newObject("Sketcher::SketchObject", ...)`, `AttachmentSupport = [(xy_plane, "")]` (1.x name; the
  XY plane is the body origin feature whose `Role` starts with `XY_Plane`), `MapMode = "FlatFace"`; geometry
  `Part.LineSegment`; constraints `Coincident`, `Horizontal`, `Vertical`, `DistanceX`, `DistanceY` (root point
  = geometry -1, vertex 1). An axis-length dimension on top of all step lengths over-constrains the sketch.
  `sk.solve()` returns 0, and `sk.FullyConstrained` is True.
- Revolve: `body.newObject("PartDesign::Revolution")`, `Profile = sk`, `ReferenceAxis = (sk, ["H_Axis"])`,
  `Angle = 360`. Faces are then found by geometry (planar, `CenterOfMass.x`).
- FEM objects: `ObjectsFem.makeAnalysis`, `makeSolverCalculiXCcxTools`, `makeMaterialSolid` (Material dict with
  unit strings such as `"206000 MPa"`), `makeConstraintFixed` / `makeConstraintForce` with `References =
  [(body, "FaceN")]`. The force direction needs a geometric reference, `Direction = (line_obj, ["Edge1"])` (a
  `Part::Line` along the direction); check `DirectionVector` and flip it with `Reversed`.
- Mesh: `makeMeshGmsh`, `ElementOrder = "2nd"`, `CharacteristicLengthMax = "4 mm"`; `makeMeshRegion(doc, mesh,
  size)` with `References` for local refinement; `femmesh.gmshtools.GmshTools(mesh).create_mesh()` works headless,
  returns None in every case, and finds `bin/gmsh.exe` by itself. It gives gmsh the full path of the input file, and
  gmsh opens no path with letters outside ASCII. The converter therefore writes the files with the methods of
  `GmshTools` into a temporary folder, runs gmsh in that folder, and removes the folder afterwards. FreeCADCmd runs no
  script with such a path either. The panel therefore copies `convert_runner.py` into the folder of the job and starts
  it there by its name.
- Solver: `femtools.ccxtools.FemToolsCcx(analysis, solver)` with `purge_results`, `update_objects`,
  `setup_working_dir(dir)`, `setup_ccx`, `check_prerequisites`, `write_inp_file`, `ccx_run`, and `load_results`.
  `setup_working_dir(dir, create=True)` does not create the folder and falls back silently to `%TEMP%`; the folder
  must therefore exist first. ccxtools ignores `OMP_NUM_THREADS` and uses all cores unless the preference
  `User parameter:BaseApp/Preferences/Mod/Fem/Ccx/AnalysisNumCPUs` is greater than 1; `smoke_fem.py` sets it to 4,
  and the setting remains in the FreeCAD configuration of the user. The solver object `SolverCalculiX` (based on
  `QProcess`, with results in the Visualization Toolkit (VTK) format) is not used.
- Results: the result object has `DisplacementLengths`, `DisplacementVectors`, `NodeNumbers`, and `Mesh`; in the
  GUI, `vo = res.Mesh.ViewObject; vo.setNodeDisplacementByVectors(...); vo.applyDisplacement(10);
  vo.setNodeColorByScalars(...)`; `Gui.getDocument(name).activeView().saveImage(png, 1600, 900, "White")`.
- GUI macro: `freecad.exe macro.FCMacro` runs the macro after start-up; quit with `App.closeDocument(name)` for every
  document (no save prompt) and `QtCore.QTimer.singleShot(200, Gui.getMainWindow().close)`. `view.__class__`
  returns a dict on the view proxy; use `type(view)`.
- Imports: FreeCAD imports in the bundled `bin/python.exe` after `sys.path.append(<FreeCAD>/bin)` (no freecadcmd
  needed); `FemMesh.getNodesByFace(shape.getElement("FaceN"))` and `FemMesh.writeABAQUS(path, 1, False)` give node
  sets and a CalculiX-ready mesh file. `Part.Compound` has no `CenterOfMass` (sum over `Solids`).
- Solvers of the bundled CalculiX 2.22: only SPOOLES and the iterative solvers are linked (PaStiX and PARDISO report
  "library not linked"); SPOOLES is the fastest of these on an 83k-node mesh.
- Size limit: on the 376,342-node mesh of the filleted cage, the bundled CalculiX ends with exit code 0xC0000005,
  without a message and with none of the 6 steps in the `.dat` file, with 4 threads and with 1 thread alike; a mesh
  of 301,866 nodes is solved. `fem.condensed_stiffness` therefore refuses meshes above `MAX_NODES` = 300,000, and
  `run_ccx` checks the exit code, the line 'Job finished', the 6 steps of the `.dat` file, and the end record of the
  `.frd` file (`CcxIncomplete`). The GUI runner replaces a study mesh above the limit by a coarser one (`capped`).
  `tests/convert/t9_fem_guard.py` checks this behavior.
- Couplings: with the bundled CalculiX, `*COUPLING` with `*DISTRIBUTING` returns zero motion of the reference node,
  and `*SUBSTRUCTURE GENERATE` with a `*RIGID BODY` gives a wrong reduced matrix (kxx 170 times the value of the six
  load cases, with spurious couplings of the same order). The converter uses neither (section 3).

## 6. License

The converter is part of RotorDyn Studio and is distributed under the BSD-3-Clause license
([RotorDyn/LICENSE](../LICENSE)). FreeCAD, gmsh, and CalculiX are separate programs under their own licenses, which
the license notes of the package (`LICENSE_NOTES.md`) list.
