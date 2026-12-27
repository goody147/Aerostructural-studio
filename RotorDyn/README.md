# Workbench for FreeCAD

This folder is the optional workbench of RotorDyn Studio for FreeCAD 1.1.4. It builds models from sketches, solids and
STEP files, runs them with the program `rotordyn` and shows the results in FreeCAD. The program itself and its examples
need no workbench ([README of the repository](../README.md), section "Start").

| Folder | Content |
|---|---|
| `rdgui` | commands, panels, objects of the document, decks of a document, graphs |
| `convert` | converter of support structures to springs and masses ([README](convert/README.md)) |
| `fc` | reader of STEP files |
| `Resources` | icons and propeller data |

`install_workbench.ps1` in the main folder of the package connects this folder to an installed FreeCAD. The Korean
[user guide](../docs/user_guide_ko.md) describes the commands and the panels.

## Use from a script

The modules that write the decks need no FreeCAD, so a script can use them. `rdgui.deckmodel` holds the lateral model as
data and writes its deck, and `rdgui.solver` runs a deck and reads the result files:

```python
import sys

sys.path.insert(0, "RotorDyn")                 # folder of the workbench
from rdgui import deckmodel as dm, solver
from rdgui.outline import Line, Outline

corners = [(0.0, 0.0), (0.0, 0.03), (0.25, 0.03), (0.25, 0.09), (0.31, 0.09), (0.31, 0.03), (0.6, 0.03), (0.6, 0.0)]
outline = Outline([Line(a, b) for a, b in zip(corners, corners[1:] + corners[:1])])

m = dm.Model("rig")
m.materials["steel"] = dm.Material("steel", 2.06e11, 0.3, 7850.0)
m.shafts.append(dm.Shaft("ROTOR", outline, "steel", speed_ratio=1.0, h=0.01, disks="auto"))
m.links.append(dm.Link("FRONT", dm.Ref("ROTOR", 0.05), k=2.0e7, c=500.0))
m.links.append(dm.Link("REAR", dm.Ref("ROTOR", 0.55), k=2.0e7, c=500.0))
m.unbalances.append(dm.Unbalance("U1", dm.Ref("ROTOR", 0.28), 1.0e-5))

text = m.deck([dm.campbell(m, "WHIRL", range(0, 30001, 1000), orders=[1.0]),
               dm.critical_speeds(m, "CRITICAL", range(200, 30001, 20))])
with solver.run(text, folder="rig", name="rig") as results:
    print([speed / solver.RPM for speed in results.table("WHIRL_crossings")["speed"]])
```

The example writes the deck `rig/rig.rdk` and its results to `rig/rig_results`, and prints the two crossings with the
1x line, 10,486.1 and 24,465.9 rpm. The program is found through the solver settings of the workbench or the
environment variable `RD_ROTORDYN_EXE`. The functions take speeds in rpm, frequencies in Hz and angles in degrees and
write them as expressions (`6000.0 * RPM`). Characters of a name other than letters, digits, `_`, `-` and `.` are
written as `_`, so the link `P2 (No. 2, SFD)` of a model is `P2__No._2__SFD_` in the deck and in the result files. An
equally spaced list of speeds is written as `@SPEED_RANGE`.
