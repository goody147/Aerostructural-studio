# rotordyn

`rotordyn` is the analysis program of RotorDyn Studio, written in C++17. It reads one text file, the input deck, and
writes its results as CSV files, a log and a report with graphs. The program has a page of its own, which lists the
decks, takes their input values, draws the models, starts the runs and shows the results in a window of the browser. It
needs neither FreeCAD nor Python.

| Model | Analyses |
|---|---|
| lateral bending of rotors, casings and supports | Campbell diagram, critical speeds, unbalance and frequency response, linear run-up, nonlinear run-up with squeeze-film dampers and contact |
| cooling of a rotor at rest | thermal bow after shutdown, the range of the bow over uncertain inputs, response of the bowed rotor at a restart |
| flexible multibody systems | static solutions, modes about a static, steady or moving state, time histories, parameter studies and trim, with geometrically exact beams, rigid bodies, joints, springs, gears, bearings, gas-turbine engines, governors, and propellers and wings with their vortex wakes |
| gas-turbine engines | operating points, ratings and maps of a gas path |

Shafts and their disks can be given by the outline of the rotor. The program then finds the disks and computes the
sections, masses and bending stiffness.

## Run

`RotorDyn Studio.exe`, or `rotordyn.exe` started without a deck by a double click, opens the page. A deck that is
dropped on `rotordyn.exe` is run, and its report opens. At the command line:

```
rotordyn <deck> [-o <folder>] [-p NAME=value ...] [-a NAME ...] [-j N] [--check] [--no-report] [-q]
rotordyn --gui
rotordyn --version
```

[doc/INPUT.md](doc/INPUT.md) describes the options and every keyword of a deck, and
[doc/ASSISTANT.md](doc/ASSISTANT.md) requests in words with a language model on the same computer, an optional function
of the page. [examples/](examples/README.md) holds
32 decks: first models of a rotor and of a drive train, eleven basic functions from a beam under a load to a wing in
flight, three engine classes, a rotor given by its outline, a light airplane, and four comparisons with published
results.

The results do not depend on the number of threads nor on the type of the processor core that runs the program. On
Windows 11 the program asks for the full speed of the processor, which a program without a window does not get
otherwise.

## Build

The program was built and tested on Windows 11 with g++ 16.2.0 of the MSYS2 UCRT64 environment. In its shell:

```
./build.sh -j 8            # builds build/rotordyn.exe, build/RotorDyn Studio.exe and the tests
./build.sh -j 8 check      # builds and runs the tests, output in build/<test>.log
```

The script also compiles the gas-path library from `../gaspath/src`. `third_party/eigen-3.4.0` holds the
linear-algebra library Eigen, the only other dependency. The program is linked statically and needs only libraries that
are part of Windows. The variables `CXX` and `CC` select other compilers. The GNU assembler and linker open no file
whose path has letters outside the code page of Windows: build in a folder without such letters.

| Source folder | Content |
|---|---|
| `src/app` | main program; for Windows its manifest, which selects UTF-8 for texts and paths, and the start program `RotorDyn Studio.exe` |
| `src/ui` | page of the program: local server, list of decks, runs, the report of a run, and requests in words. `src/ui/assets` holds the page itself, which the build puts into the program |
| `src/deck` | reader of the decks, models from their blocks, driver of the analyses, result files |
| `src/geom` | outlines and sections of bodies of revolution, disk detection, bending stiffness of a solid |
| `src/lat` | lateral model: matrices, eigenvalues, responses, run-ups |
| `src/thermal` | heat transfer of a rotor and its casing, thermal bow |
| `src/mb` | multibody model: assembly, static solution, induced velocities at the start, steady wakes, modes, time integration |
| `src/elem` | elements of the multibody model: beam, rigid body, joint, spring, gear mesh, bearing laws, engine, governor, airfoil sections, inflow and vortex wakes |
| `src/gas` | engine models with component maps |
| `src/core` | rotations, derivatives by dual numbers, eigenvalue solver, threads, settings of the process |

## Tests

The test programs check a build of `rotordyn`. They compare its results with closed forms, published solutions and
stored values (`tests/ref_*.txt`), print every difference that they measure and fail if one exceeds its limit. They need
no Python: the scripts `tests/ref_*.py` document how the stored values of published formulas were computed. The
[README of the repository](../README.md) lists the comparisons with published measurements and solutions.

| Program | What it tests |
|---|---|
| `t_rotation` | rotation matrices, their tangent operators and derivatives |
| `t_geb_fd`, `t_mb_fd` | derivatives of the beam, rigid-body, spring, joint and gear equations |
| `t_geb_static` | beam bent to a full circle, torsion beyond one turn |
| `t_geb_dynamics` | modes of a cantilever at rest and in rotation, energy of large free vibrations |
| `t_mb_rigid` | torque-free body, pendulum, heavy top, coupled bodies, clamped and revolute joints |
| `t_mb_eigen` | sparse and dense eigenvalue solutions |
| `t_mb_gear` | mesh modes, tooth forces, planetary sets (groups of modes of Lin and Parker) |
| `t_mb_engine`, `t_engine` | engines and governors: fuel cut, windmilling, component relations, steady states, ratings, engines with two spools, returned cooling air |
| `t_aero` | airfoil tables, momentum inflow in static thrust, cruise, reverse thrust and descent, finite-state wake (formulas of Peters, Boyd and He), flutter of an airfoil (Theodorsen), rigid and flexible propellers |
| `t_propeller`, `t_drive` | propellers from spanwise tables, operating points, start of time analyses and run-up from rest, drive trains on flexible shafts |
| `t_wake` | vortex wakes of propellers (series of Hardin) and wings (lifting-line theory, Theodorsen's function, Munk's theorem) |
| `t_airframe` | section tables, wings, joints driven by a governor, trim |
| `t_rotor` | whirl, unbalance response and run-ups of the multibody model |
| `t_start` | time and modal analyses of turning parts that start from a static state |
| `t_lat`, `t_runup` | lateral model: eigenvalues, crossings, stability limits, responses, linear and nonlinear run-ups |
| `t_geom`, `t_shaft` | outlines, triangulation, sections, disks and bending stiffness of a shaft |
| `t_thermal`, `t_study`, `t_running` | thermal networks, thermal bow, uncertainty runs, state of the running engine |
| `t_deck` | input decks and the same models built in code |
| `t_ui` | page of the program: its protection, runs and their end, reports, the text of every example, and requests in words with a program that replaces the language model |

## License

BSD-3-Clause. Eigen is distributed under the Mozilla Public License 2.0 (`third_party/eigen-3.4.0/COPYING.README`);
the build uses only the parts of Eigen under this license.
