# Test models and stored results of the tests

The files of this folder are read by the tests in `tests/gui/` and `tests/convert/` and by `tests/run_package_tests.py`.
None of them is an input that a user edits. The tests of the program itself have their models and stored values in
`cpp/tests/`.

## Test models

| File | Content | Read by |
|---|---|---|
| `f404_3pt/f404_3pt.FCStd`, `f404_3pt/f404_3pt.json` | rotor rig with the three-point support of the F404 low-pressure rotor. Only the arrangement of the bearings is taken from public NASA reports; the dimensions, stiffnesses and damping values of the rig are assumed. The document is built from sketches; the JSON file holds the same model, written from the data of the rig without FreeCAD | `test_headless_lateral.py` |
| `f404_3pt_sfd/f404_3pt_sfd.FCStd` | the same rig with a nonlinear squeeze-film damper without a cage at the third support, and an unbalance of 60 g mm on the turbine disk | `test_headless_lateral.py`, `test_headless_multibody.py`, `test_gui_lateral.FCMacro`, `test_gui_multibody.FCMacro` |
| `user_solids/cage_fillet_r0.5.step` | solid of the squirrel cage at the first bearing of the rig, with rib roots rounded by a radius of 0.5 mm | `test_gui_lateral.FCMacro` |
| `decks/*.rdk` | input decks of the T700-class drive train with a fuel governor and of the TPE331-class turboprop, with the same data as the documents of the workbench, whose results are compared with those of the decks | `test_headless_multibody.py` |
| `earlier_turboprop_tpe331.FCStd`, `earlier_f404_engine.FCStd` | documents of an earlier version of the workbench, whose properties are converted when they are opened | `test_headless_multibody.py` |

## Stored results

The stored results are values of the programs of this package. They show whether a build or an installation computes the
same values, and they are not reference values from another source.

| File | Content | Read by |
|---|---|---|
| `lateral.json` | Campbell diagrams, critical speeds, unbalance responses, frequency responses and modes of the rig, the P400-class and the T700-class model; run-up of the rig with the damper | `test_headless_lateral.py`, `test_gui_lateral.FCMacro` |
| `engines.json` | masses, modes at rest, critical speeds, damped modes and forces of the P400-class and the T700-class model and of three variants of the T700-class model | `test_headless_engines.py` |
| `cage_h0.95_3_support.json` | stiffness and mass of the squirrel cage from CalculiX (89,128 nodes) | `test_headless_lateral.py`, `test_gui_lateral.FCMacro`, `t6_fem_unit.py` |
| `gui_mesh_study_support.json` | the same of the cage with rounded rib roots, with three meshes | `test_gui_lateral.FCMacro` |
| `example_decks.json` | last, smallest and largest value of every column of the results of the example decks | `run_package_tests.py` |

Some records name the folders of the computer that produced them; these paths are replaced by placeholders such as
`<runs>`.
