# Support-element format `rdstudio-support/1`

The equivalent-model converter of RotorDyn Studio (`convert.api`) writes the stiffness and mass of a support
structure (bearing support, squirrel cage, strut frame, housing, or any solid), obtained by the finite-element method
(FEM) or from beam theory, in this format, and the workbench uses it as the stiffness of a link of the lateral model.
Each support is one JSON (JavaScript Object Notation) object. All values are in SI units (m, kg, N, s, rad).
The rotor axis is the global x axis, and y and z are the lateral axes.

## Required fields

| Field | Type | Meaning |
|---|---|---|
| `schema` | string | `"rdstudio-support/1"` |
| `kind` | string | `squirrel_cage`, `strut_frame`, `bearing_housing`, `cage_ribs_only`, `user_solid` |
| `name` | string | label |
| `source` | string | origin of the numbers, such as `template:squirrel_cage (FEM)` or `STEP file cage.step` |
| `method` | string | `fem` or `analytic` |
| `dofs` | list | `["ux","uy","uz","rx","ry","rz"]`: translations and small rotations of the reference point about the global axes |
| `reference_point_m` | [x, y, z] | point O at which `K` is given (on the rotor axis; by default the center of the inner, bearing-side interface) |
| `K` | {coupling: 6x6} | stiffness of the inner interface about O with the outer interface fixed, one matrix per interface idealization (see below); the force and moment on the support are `K q` |
| `K_default` | string | key of `K` that the solver uses unless told otherwise (`rigid`) |
| `mass` | object | `m_kg`, `cg_m` [x, y, z], `inertia_cg_kgm2` (3x3 about the center of mass), `volume_m3`, `rho`, all of the exact solid, not of the mesh |
| `interfaces` | object | `inner` (role `bearing`: face names, node count, `x_m`) and `outer` (role `casing`: face names, node count, `x_m` list, `condition`) |

## Interface idealizations (keys of `K`)

- `rigid`: the bearing-side faces move as a rigid ring tied to O (CalculiX `*RIGID BODY`, kinematic coupling), which
  is equivalent to prescribing rigid unit motions of all interface nodes and summing the reactions. This
  idealization gives the upper limit of the stiffness and is appropriate when a stiff bearing outer race or sleeve is
  fitted in the bore.
- `distributing`: unit loads at O are spread over the interface as nodal forces proportional to the
  consistent-traction weights (force) and to weight x lever arm (moment), and the motion of O is the work-conjugate
  weighted mean of the interface motion. Because the interface may ovalize, this idealization gives the softer
  limit. The loads and the mean are written out explicitly (nodal loads and post-processing), because `*COUPLING`
  with `*DISTRIBUTING` returns zero motion of the reference node in the bundled CalculiX 2.22. The idealization is not
  meaningful when the interface consists of disconnected pieces (as in `cage_ribs_only`).
- Analytic templates: `rigid_rings_euler_bernoulli`, `rigid_rings_timoshenko` (cage), and
  `rigid_outer_ring_timoshenko` (strut frame).

## Derived fields (added by `support_format.finish`)

| Field | Meaning |
|---|---|
| `K4_rdcore` | {coupling: 4x4} lateral and tilt block in the order of the degrees of freedom of the lateral model, [v, w, tz, b] with v = uy, w = uz, tz = rz, b = dw/dx = -ry, about O |
| `link` | {coupling: {...}} values of an equivalent link without lateral-tilt coupling (k and kt): `x_centre_m` = axial position of the center of stiffness, where the uy-rz and uz-ry couplings vanish (`dx_centre_y_m`, `dx_centre_z_m` separately), lateral 2x2 `k` and tilt 2x2 `kt` (order [tz, b]) at that point, `coupling_residual` (normalized coupling remaining there), `k_free_tilt` (lateral stiffness at O with free tilt), `k_axial`, `k_torsion` |
| `C` | damping matrix, or `null` for structural supports (a loss factor may be given in `loss_factor`) |

## Fields of FEM conversions

| Field | Meaning |
|---|---|
| `mass_condensed` | (when requested) Guyan mass of the inner interface (outer interface fixed) about O: `M6` (6x6, SI, for unit motions of each degree of freedom of the reference point with the other five held), `m_inner` (lateral), `m_axial`, `It_inner`, `Ip_inner`, `m_mesh_kg` and `m_mesh_over_solid` (mesh volume check), `method`; computed from the static displacement fields of the rigid-coupling run (CalculiX `*NODE FILE`, U) and the consistent mass of the curved 10-node tetrahedra (tet10, 64-point rule) |
| `mesh_study` | (three-mesh study) `rows` (mesh, nodes, h_region, k_yy, kt, x_c, ...), `richardson` per quantity (`convert.convergence`: apparent order `p`, `f_ext`, `gci`, `ok`, `note`), `sizes_mm`, `capped` (meshes replaced by coarser ones below the node limit), `max_nodes`, `note`; the result itself is that of the finest mesh |
| `selectors` | (user solids) interface selectors used: `inner`, `outer`, `regions` |
| `mesh.min_jacobian_ratio` | smallest Jacobian determinant (det J) of the curved tet10 elements divided by det J of the straight element (<= 0: inverted element; CalculiX stops with 'nonpositive jacobian') |

## Other optional fields

`mesh` (mesher, element order, `h_max_mm`, refinement `regions`, `nodes`, `tets`, mesh time), `timings_s`,
`solver` (CalculiX version, threads), `material` (`E_Pa`, `nu`, `rho`), `params` (template parameters, mm),
`K_asymmetry` (max |K - K^T| / max |K| before symmetrization), `distributing_centroid_m`, `analytic`
(template beam-theory matrices for comparison), `step_import` (report of the round trip through a STEP file,
ISO 10303).

## Use in the lateral model

`support_format.link_arguments` turns a stored result into the stiffness and the offset of a link (`@LINK_DEFINITION` of
the input deck) in one of the three modes listed below (property `ConvertedLinkModel` of the graphical user interface,
GUI).

- `4x4 at reference point`: the stiffness `K4_rdcore[key]` with the offset x_O - x_station, which is the full
  lateral-tilt coupling at O, reached by a rigid lever from the station; exact for a rigid bearing seat and a rigid hub.
- `centre of stiffness`: the diagonal k and kt of `link[key]` at x_c, connected to the station by rigid levers and
  written as a 4x4 at the station, which leaves the bearing damper at the station; exact when `coupling_residual` is
  small, which holds for the symmetric templates.
- `lateral at station`: k and kt of `link[key]` at the station itself, an approximation that neglects the distance
  between the center of stiffness and the station.

`support_format.split_masses` divides the support mass between the bearing side and the casing side. The GUI
property `SupportMass` selects `none`, `lumped on hub` (the whole mass on the outer side), or `condensed` (the Guyan
mass of the inner interface on the bearing side and the remainder on the casing side).

## Example (abridged)

```json
{
 "schema": "rdstudio-support/1", "kind": "squirrel_cage", "name": "cage",
 "source": "template:squirrel_cage (FEM)", "method": "fem",
 "dofs": ["ux","uy","uz","rx","ry","rz"], "reference_point_m": [0.006, 0.0, 0.0],
 "K": {"rigid": [[...6x6...]], "distributing": [[...6x6...]]}, "K_default": "rigid",
 "K4_rdcore": {"rigid": [[...4x4...]]},
 "link": {"rigid": {"x_centre_m": 0.0274, "k": [[kyy, kyz], [kzy, kzz]], "kt": [[...]], "k_free_tilt": ...}},
 "mass": {"m_kg": 0.228, "cg_m": [...], "inertia_cg_kgm2": [[...]]},
 "interfaces": {"inner": {"role": "bearing", "faces": ["Face40"], "x_m": 0.006},
                "outer": {"role": "casing", "faces": ["Face56"], "x_m": [0.05], "condition": "fixed"}},
 "C": null, "loss_factor": null
}
```
