# Aerostructural-studio
A General Purpose Aerospace Application Studio: Aerodynamics, Structural dynamics, Control, Propulsion, Multi-disciplinary

This repository holds **RotorDyn Studio**, a tool for the integrated dynamics of rotors, casings, support structures,
engines and propellers. One C++ program runs every analysis. Its page lists the examples, takes the input values, draws
the model and shows the results, and it needs no other installation. A model is a text file, the input deck, which the
page can also edit. An optional workbench for FreeCAD 1.1.4 builds models from sketches and solids.

![Page of the program with the first example](docs/img/studio_example.png)

<p>
<img src="docs/img/eng_07_t700_3d.png" width="32%" alt="T700-class turboshaft, 3-D model">
<img src="docs/img/mb_06_turboprop.png" width="32%" alt="turboprop drive train with flexible propeller blades">
<img src="docs/img/eng_06_p400_bending_mode.png" width="32%" alt="P400-class rotor, forward bending mode">
</p>

## Features

- **Models from geometry.** A rotor is given by its outline, or in the workbench by a revolved sketch, a solid or a
  STEP file. The program finds the disks and computes the sections, the masses and the bending stiffness, including the
  reduced stiffness at steps and disks.
- **Support conversion (workbench).** Squirrel-cage, strut-frame and bearing-housing templates with closed-form
  stiffness, or any solid through gmsh and CalculiX, condensed to a 6x6 stiffness and mass at the bearing.
- **Lateral rotordynamics.** Campbell diagram and critical speeds, unbalance response, frequency response and mode
  shapes of rotors at several speeds with flexible casings and supports; bearing coefficients that depend on speed.
- **Nonlinear run-up.** Time histories with squeeze-film dampers, bore contact and rub.
- **Multibody dynamics.** Geometrically exact beams, rigid bodies, joints, gear meshes, gas-turbine engines on their gas
  path, governors, and propellers and wings with airfoil tables; static solutions, modes, time histories, parameter
  studies and trim. The induced velocities come from momentum theory, from a finite-state wake or from the free vortex
  wakes of all blades and wings, which act on each other.
- **Thermal bow after shutdown.** Heat transfer of a rotor that cools at rest, the bow of its shaft and the response of
  the bowed rotor at a restart. The cooling starts from a temperature table or from the running engine, and the result
  is a range over the uncertain inputs.
- **Analysis in words (optional).** The page accepts a request in Korean or English. A language model on the same
  computer writes the input deck, the program checks and runs it, and the answer lists every assumed value. It needs no
  internet and no account.

## Start (Windows)

1. Download `RotorDynStudio_<date>_public.zip` from the latest GitHub release and unzip it.
2. Start `RotorDyn Studio.exe`. A window opens with the list of the examples.
3. Select an example, change its input values if needed, and press **Run**. The first example, a shaft with a disk
   on two bearings, takes one second.

**Save as my model** copies an example to the folder `my_decks`, where it becomes a model of your own, and
**Edit input file** opens its text. Each run is stored in the folder `runs` with its report and its CSV files. A deck
also runs when it is dropped on `bin\rotordyn.exe`, or at the command line:

```
bin\rotordyn.exe cpp\examples\t700_lateral.rdk -j 8
```

[cpp/examples](cpp/examples/README.md) describes the examples, [cpp/doc/INPUT.md](cpp/doc/INPUT.md) every keyword of
the decks, and [INSTALL_ko.md](INSTALL_ko.md) the installation in Korean. A clone of this repository has no binaries;
[cpp/README.md](cpp/README.md) describes how to build the program.

### Requests in words (optional)

The page has the button **New request** if the folder `llm` of the package holds a language model and the program
llama.cpp. Both run on the computer itself, also without internet. The model has 35 GB and is not part of the release;
[cpp/doc/ASSISTANT.md](cpp/doc/ASSISTANT.md) describes the installation, the computer that it needs, and how reliable
the answers are.

### Workbench for FreeCAD (optional)

The workbench draws rotors and casings as sketches or takes them from STEP files, adds bearings, gears, engines and
propellers as objects of the document, and runs the same program.

1. With FreeCAD 1.1.4 installed, run
   `powershell -ExecutionPolicy Bypass -File install_workbench.ps1 -FreeCAD <FreeCAD folder>`.
2. Without FreeCAD, download the official portable archive `FreeCAD_1.1.4-Windows-x86_64-py311.7z` from the FreeCAD
   releases (https://github.com/FreeCAD/FreeCAD/releases) and run
   `powershell -ExecutionPolicy Bypass -File install_all.ps1 -Archive <7z file> [-Target <folder>]`. The script checks
   the SHA-256 of the archive against the value published with FreeCAD 1.1.4, extracts it and installs the workbench.
3. Start `<FreeCAD>\bin\freecad.exe`, select the RotorDyn workbench, and open an example with RotorDyn > Load example.
   RotorDyn > Save input deck writes the deck of a document.

`-Uninstall` removes the workbench again. The [user guide](docs/user_guide_ko.md) (Korean) describes its commands.

## Examples

Each folder has a README with the model data, the results and the full list of references. Where published data of the
engine exist, the README compares the results with them.

| Folder | What it shows | Data basis |
|---|---|---|
| [cpp/examples](cpp/examples/README.md) | the 32 examples of the program: a first rotor and a first drive train, eleven basic functions (beams under a load, a mechanism, the start of a machine, the tooth force of a gear pair, a planetary gear stage, a rotating blade, a propeller, a rotor in hover, a wing, engine performance, the cooling of a rotor at rest), the three engines below, a rotor given by its outline, a light airplane whose wing, tail and propeller act on each other through their wakes, and four comparisons with published results | as below; the first models, the basic functions, the outline and the airplane are invented |
| [p400](examples/p400/README.md) | P400-class micro turbojet: 3-D structure, critical speeds, unbalance response, gas path, fuel cut, thermal bow after shutdown | public envelope; internals inferred |
| [t700](examples/t700/README.md) | T700-class turboshaft: two rotors on squeeze-film dampers, casing, mounts; gas path with dynamometer and fuel governor; thermal bow after shutdown | public NASA reports; casing and mounts assumed |
| [turboprop_tpe331](examples/turboprop_tpe331/README.md) | TPE331-class engine, flexible propeller, pitch governor: trim and fuel cut | engine inferred; public NACA section data |

## Comparison with published results

The first four comparisons are examples of the program (`compare_*.rdk`): each run shows the computed and the published
values side by side.

| Model | Published source | Result | Details |
|---|---|---|---|
| T700-class gas path at three trims | Ballin, NASA TM-100991, Table B.1 | speed of the gas generator within 0.15 %, compressor discharge pressure within 0.7 %, torque of the power turbine 3.4 to 6.7 % high | [t700 README](examples/t700/README.md), section 4 |
| T700-class gas generator on its bearings | NASA/TM-2010-216094, Table 1 | fourth critical speed 0.9 % high; the first three are used to fit the supports | [t700 README](examples/t700/README.md), section 3 |
| T700-class power turbine on its bearings | NASA CR-159586 | third critical speed 20 % low; the first two are used to fit the shaft | [t700 README](examples/t700/README.md), section 3 |
| P400-class gas path | JetCat P400-PRO specification sheet | thrust 7.4 % low at the maximum speed and 2 % high at idle, idle fuel flow 12 % low | [p400 README](examples/p400/README.md), section 4 |
| Cooling of a steel drum in still air | measurements of Smith et al., ASME GT2016-56800 | mean temperature within 3 K, top-to-bottom difference within 13 % from 10 to 60 min; the measured bow is approximately twice the computed one | [thermal_bow.pdf](docs/thermal_bow.pdf) |
| Rotor in a sealed annulus | measurements of Fahy, University of Oxford, 2020 | the measured top-to-bottom difference of the rotor is approximately 2.4 times the computed one | [thermal_bow.pdf](docs/thermal_bow.pdf) |
| Dynamic stall of pitching airfoils | NREL/OSU tests, 216 cases | rms difference of the lift coefficient 0.18 to 0.19, against 0.24 with the static table and 0.06 between the measured cycles | [INPUT.md](cpp/doc/INPUT.md), `@DYNAMIC_STALL` |
| Rigid helical wakes of propellers | series of Hardin, 1982 | velocities at the blades within 0.75 % rms | [INPUT.md](cpp/doc/INPUT.md), "Vortex wakes" |
| Rectangular and elliptic wings | lifting-line theory (Glauert) | lift within 0.2 %, induced drag within 0.31 % | [INPUT.md](cpp/doc/INPUT.md), "Vortex wakes" |
| Oscillating wing | Theodorsen, NACA Report 496 | lift deficiency within 0.009 up to the reduced frequency 0.2 | [INPUT.md](cpp/doc/INPUT.md), "Vortex wakes" |
| Finite-state wake | Peters, Boyd and He, 1989 | coefficients of the published formulas reproduced to roundoff | `cpp/tests/t_aero.cpp` |
| Planetary gear set with four planets | Lin and Parker, 1999 | the published groups of 6 rotational, 12 translational and 3 planet modes | `cpp/tests/t_mb_gear.cpp` |

[docs/REFERENCES.md](docs/REFERENCES.md) and the READMEs of the examples give the full references. No published data
were found for the turboprop drive train, the flexible rotor of the P400-class engine and the thermal bow of the
engines, and their results are model values.

The folders `cpp/tests` and `tests` hold tests of a build and of an installation ([cpp/README.md](cpp/README.md),
[tests/ref/REF_README.md](tests/ref/REF_README.md)).

## Repository layout

```
cpp/             the program rotordyn: source, input description, example decks, tests
gaspath/         gas-path library of the engines (C) and engine data files
RotorDyn/        workbench for FreeCAD (rdgui) and converter of support structures (convert)
examples/        documents of the workbench and READMEs of the engine examples
docs/            user guide (Korean), references, thermal-bow document, screenshots
tests/           tests of the workbench and the converter, test models, stored results
licenses/        license texts of all shipped components
```

## Licenses and data notices

- The code of this project is distributed under BSD-3-Clause ([LICENSE](LICENSE)).
- `rotordyn` contains the linear-algebra library Eigen (MPL-2.0), whose source is in `cpp/third_party`. FreeCAD, gmsh
  and CalculiX are separate programs that come with FreeCAD. All third-party components:
  [LICENSE_NOTES.md](LICENSE_NOTES.md), texts in [licenses/](licenses/INDEX.md).
- Data: the TPE331-class and P400-class engine files and the propeller data are inferred by this project, not
  manufacturer data ([gaspath/data/NOTICE.md](gaspath/data/NOTICE.md),
  [RotorDyn/Resources/propellers/mq9_prop_v2/NOTICE.md](RotorDyn/Resources/propellers/mq9_prop_v2/NOTICE.md)); the T700
  data come from public NASA reports and the propeller section tables from public NACA reports. Results are model
  values, not predictions for a real engine.

## Documentation

- [cpp/examples/README.md](cpp/examples/README.md): the examples, their models and their results.
- [cpp/doc/INPUT.md](cpp/doc/INPUT.md): input decks of `rotordyn`, with the equations of the models.
- [cpp/doc/ASSISTANT.md](cpp/doc/ASSISTANT.md): requests in words, with a language model on the same computer.
- [docs/user_guide_ko.md](docs/user_guide_ko.md): user guide of the workbench (Korean);
  [RotorDyn/README.md](RotorDyn/README.md): its folders and its use from scripts.
- [docs/thermal_bow.pdf](docs/thermal_bow.pdf): technical document of the thermal-bow model (network, film
  distributions, comparison with rig measurements, engine examples).
- [docs/REFERENCES.md](docs/REFERENCES.md): literature for the methods and the software used.
- [RotorDyn/convert/README.md](RotorDyn/convert/README.md): support conversion;
  [RotorDyn/convert/FORMAT.md](RotorDyn/convert/FORMAT.md): its file format.
- [gaspath/README.md](gaspath/README.md): gas-path library.
