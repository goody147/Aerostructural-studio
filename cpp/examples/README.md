# Examples

Each example is an input deck: a text file that `rotordyn`, the analysis program of this package, reads. The program
needs no other installation.

## Start

1. Start `RotorDyn Studio.exe` in the main folder of the package. A window opens with the list of the examples.
2. Select an example. The page shows what the deck computes, a picture of the model, and the values that can be changed.
3. Press **Run**. The page shows the main results, the graphs and all other output of the analyses.

![Page of the program with an example](../../docs/img/studio_example.png)

Each run is stored in a folder of its own in `runs`, with a report (`report.html`) that opens in any browser and with
all results as CSV files. **Save as my model** copies the deck to the folder `my_decks`, where it can be changed, and
**Edit input file** opens its text. The first three examples and the group "Basic functions" are templates for models
of your own. The examples of the group "Comparison with published results" show the computed values beside those of the
publication.

A deck also runs without the page. Drop it on `bin\rotordyn.exe`: the report opens when the analysis has finished. On
the command line:

```
bin\rotordyn.exe cpp\examples\simple_rotor.rdk -p RPM_MAX=9000 -j 4
```

The option `-p` replaces the value of a parameter, `-j` sets the number of threads and `-o` the folder of the results.
The manual [INPUT.md](../doc/INPUT.md) describes every keyword of the decks.

## Decks

| Deck | What it computes | Run time |
|---|---|---|
| `simple_rotor` | **start here**: a shaft with one disk on two bearings: Campbell diagram, unbalance response, critical speeds | 1 s |
| `geared_shafts` | **start here for drive trains**: a motor drives a load through two shafts and a gear pair: torsional frequencies, torques after the start of the motor | 3 s |
| `rotor_outline` | a rotor with two disks, given only by its outline: masses and stiffness from the geometry, Campbell diagram, unbalance response, thermal bow | 1 s |
| `airplane_wakes` | wing, tail and propeller of a light airplane, whose vortex wakes act on each other | 10 s, 8 threads |
| `basic_static_load` | a post with an arm under a load and its weight: deflection, forces and moments of the support | 1 s |
| `basic_mechanism` | a crane arm lifts a swinging load: torque of the drive, force in the rope, motion | 2 s |
| `basic_drive_start` | a motor starts a pump, whose torque grows with the square of the speed: speeds and shaft torque against time, time to a speed | 1 s |
| `basic_gear_mesh` | a gear pair at a constant speed, whose mesh stiffness and transmission error change with the mesh frequency: tooth force, dynamic factor | 1 s |
| `basic_planetary_gear` | planetary gear stage with four planets: torsional natural frequencies | 1 s |
| `basic_rotating_blade` | blade with a mass at its tip: natural frequencies at rest and at two speeds of the rotor | 1 s |
| `basic_propeller` | propeller at an altitude and an airspeed: pitch for a thrust, torque, power, efficiency | 1 s |
| `basic_hover_rotor` | helicopter rotor in hover: collective pitch for a thrust, torque and power | 1 s |
| `basic_wing` | elastic wing in steady flight with its vortex wake: lift, induced drag, deflection of the tip | 1 s |
| `basic_engine_performance` | gas path of the P400-class engine at fuel flows, altitudes and a Mach number: thrust, speed, temperatures | 1 s |
| `basic_rotor_cooling` | a hot rotor that cools at rest in its casing: thermal bow, temperatures of the rotor and of the casing | 1 s |
| `t700_fuel_step` | T700-class turboshaft with a dynamometer: step of the fuel flow | 2 s |
| `t700_reference_step` | the same with a fuel governor: step of the reference speed | 4 s |
| `t700_lateral` | both rotors of the T700-class engine in their casing: Campbell diagram, unbalance response, critical speeds | 8 s, 4 threads |
| `t700_runup` | run-up of the gas generator with linear and with nonlinear squeeze-film dampers | 35 s |
| `t700_thermal_bow` | bow of the gas-generator rotor after a shutdown, and the response of the bowed rotor at a restart | 20 s |
| `t700_thermal_study` | range of this bow over the uncertain inputs | 2 min, 8 threads |
| `p400_lateral` | P400-class micro turbojet: Campbell diagram, unbalance response, critical speeds | 2 s |
| `p400_fuel_cut` | the same engine as a multibody model: fuel cut at full speed | 20 s |
| `p400_thermal_bow` | bow of the rotor after a shutdown | 20 s |
| `p400_thermal_study` | range of this bow over the uncertain inputs | 90 s, 8 threads |
| `tpe331_flight` | TPE331-class turboprop in flight: trim for altitude, airspeed and thrust, then a step of the fuel flow | 20 s |
| `tpe331_fuel_cut_hold` | fuel cut in cruise with the pitch held: windmilling | 95 s |
| `tpe331_fuel_cut_governed` | fuel cut in cruise with the pitch governor | 2 min |
| `compare_t700_gas_path` | gas path of the T700-class engine against the operating points of NASA TM-100991 | 1 s |
| `compare_t700_gas_generator` | critical speeds of the gas generator against NASA/TM-2010-216094 | 1 s |
| `compare_t700_power_turbine` | critical speeds of the power turbine against NASA CR-159586 | 1 s |
| `compare_p400_gas_path` | thrust and fuel flow of the P400-class engine against the specification sheet of the JetCat P400-PRO | 1 s |

The times were measured on a desktop computer with an Intel Core i9-13900KF. The folder `models` holds the parts that
several decks include, such as the shafts of an engine.

**Data notice.** The three engines are built from public data, with inferred or assumed values where no public data
exist. They are not manufacturer data. The READMEs of the engines ([t700](../../examples/t700/README.md),
[turboprop_tpe331](../../examples/turboprop_tpe331/README.md), [p400](../../examples/p400/README.md)) give the source of
every value. The other models are invented.

## Comparisons with published results

Four decks compute quantities for which published values of the engines exist. Each value of the publication is written
in the deck beside the result that it is compared with, and the report lists both with their difference.

| Deck | Quantity | Computed | Published |
|---|---|---|---|
| `compare_t700_gas_path` | speed of the gas generator at three fuel flows | 41,659 / 39,825 / 38,036 rpm | 41,638 / 39,768 / 38,072 rpm |
| `compare_t700_gas_path` | torque of the power turbine at these points | 321.1 / 196.6 / 110.0 N·m | 310.5 / 188.3 / 103.1 N·m |
| `compare_t700_gas_generator` | critical speeds on springs | 6,260 / 12,713 / 26,632 / 77,303 rpm | 6,260 / 12,700 / 26,600 / 76,600 rpm |
| `compare_t700_power_turbine` | critical speeds on its bearings | 8,500 / 13,740 / 28,388 rpm | 8,500 / 13,740 / 35,700 rpm |
| `compare_p400_gas_path` | thrust at the maximum speed and at idle | 393.6 / 14.30 N | 425 / 14 N |
| `compare_p400_gas_path` | fuel flow at idle | 175 ml/min | 200 ml/min |

Only a part of these values tests the models. The supports of the gas generator were fitted to its first three critical
speeds and the shaft of the power turbine to its first two, so that the fourth speed of the first rotor and the third
speed of the second one are predictions. The gas path of the T700 is computed from the component maps of the same NASA
report, and that of the P400 from inferred maps. The READMEs of the [T700](../../examples/t700/README.md) and
[P400](../../examples/p400/README.md) examples discuss the differences.

## Drive trains

In every drive-train deck of an engine a gas-path model of the `gaspath` library supplies the engine torque.

| Deck | Model and analysis | Unknowns | Time steps |
|---|---|---|---|
| `geared_shafts` | Motor, pinion, gear wheel and load on revolute joints; two shafts as beams and the gear mesh as a spring along the line of action. The torque of the motor rises to 50 N·m at 0.02 s; 0.3 s. | 248 | 3,000 of 1e-4 s |
| `t700_fuel_step` | Gas generator and power turbine as speed unknowns of the gas path; the power turbine drives the dynamometer (24.2 kg·m², quadratic load) through the torsional stiffness of the power-turbine shaft. Fuel step from 400 to 775 lb/hr at 0.5 s; 3 s. | 20 | 30,000 of 1e-4 s |
| `t700_reference_step` | The same drive train with a PI fuel governor on the dynamometer speed: reference step of −0.5 % at 0.5 s; 6 s. | 22 | 60,000 of 1e-4 s |
| `tpe331_flight` | Engine spool geared 26.2287:1 to the propeller hub, which turns on a revolute joint; three flexible blades of four beam elements with C81 section tables and annulus momentum inflow; PI pitch governor. Fuel step of 5 % at 1 s; 3 s. | 375 | 28,638 (1° of propeller rotation) |
| `tpe331_fuel_cut_hold`, `tpe331_fuel_cut_governed` | The same model with a fuel cut at 1 s, with the pitch held, or governed down to its lower limit 20° below the pitch in cruise; the propeller windmills; 31 s. | 375 | 147,963 (2°) |
| `p400_fuel_cut` | Solid shaft with the compressor and turbine wheels on two ball bearings in the shaft tunnel; the tunnel tied to the sheet casing by the diffuser plate and the nozzle guide-vane ring; the casing held at the clamp band (206 beam elements in all). The gas-path torque acts at the turbine node and its reaction on the casing. Fuel cut at 10 ms from full load at 98,000 rpm; 0.1 s. | 5,016 | 29,400 (2° of rotor rotation) |

Two modeling choices matter for users of these decks.

- In the TPE331 decks the engine spool is geared to the hub with a rigid ratio. The hub body therefore includes the
  reflected spool inertia (gear ratio squared times the spool inertia), and the engine element adds only the
  gyroscopic moment of the spool.
- The bearings of the P400 rotor are springs with `@FREE_ROTATION {YES}`. The shaft spins in the analysis frame, so
  its rotation relative to the tunnel passes half a turn within the first steps, and a spring that measures the
  relative rotation would stop the analysis there.

The time analyses of the engines reuse the Newton Jacobian over iterations and steps (`@JACOBIAN_UPDATE {AS_NEEDED}`),
which makes them several times faster. Deleting the keyword in a deck runs Newton's method.

### Results

The engines and the propeller contain inferred data, and the results are model values.

| Deck | Quantity | Result |
|---|---|---|
| `geared_shafts` | torsional frequencies | 59.73 and 206.2 Hz |
| `geared_shafts` | largest torque in the motor shaft and in the load shaft | 85.4 and 265.9 N·m |
| `t700_fuel_step` | dynamometer speed at 3 s | 21,221.6 rpm |
| `t700_fuel_step` | shaft power at the start and at 3 s | 535.8 and 1,302.8 kW |
| `t700_reference_step` | dynamometer speed at 6 s | 20,772.5 rpm |
| `t700_reference_step` | shaft power at the start and at 6 s | 535.8 and 518.9 kW |
| `tpe331_fuel_cut_hold` | propeller speed, mean of the last second | 68.0 % of 1,591 rpm |
| `tpe331_fuel_cut_governed` | propeller speed, mean of the last second | 90.5 % of 1,591 rpm |
| `p400_fuel_cut` | engine speed at 0.1 s | 82,950.5 rpm |

The motor of `geared_shafts` starts suddenly, and the drive oscillates at its first torsional frequency. The largest
torque in each shaft is therefore nearly twice the mean value. The torque in the load shaft is approximately three
times that in the motor shaft, which is the ratio of the gears.

After the fuel step of the T700, the dynamometer speed oscillates at 42.7 Hz, the first torsional mode of the
power-turbine shaft, and the oscillation decays within approximately one second. The governor of the reference step
moves the fuel flow between 261.2 and 400.0 lb/hr.

In the P400 engine, the cut excites two oscillations of the engine speed, which is the speed of the rotor relative to
the casing. The first torsional mode of the rotor, in which the two wheels turn against each other through the shaft,
appears at 632 Hz with an amplitude of 27 rpm. The rotation of the casing on its mount appears at 208 Hz with an
amplitude of 10 rpm.

### An operating point inside the deck

`tpe331_flight` finds its trim itself. The altitude, the airspeed and the thrust are input values, and the program
computes the operating point before the analysis starts. The flight point gives the state of the air. The propeller
point gives the pitch at which the propeller with its deflected blades has the thrust at 1,591 rpm, and the torque
there. The engine point gives the fuel flow for that torque. The log and the file `points.csv` list the values.

| Altitude | Equivalent airspeed | Thrust | Pitch at 0.75 R | Torque | Efficiency | Fuel flow |
|---|---|---|---|---|---|---|
| 25,000 ft | 160 kt | 2,813.3 N | 38.754° | 2,322.4 N·m | 0.894 | 124.5 kg/h |
| 25,000 ft | 180 kt | 3,000 N | 41.808° | 2,800.9 N·m | 0.889 | 141.1 kg/h |
| 10,000 ft | 120 kt | 3,500 N | 26.180° | 1,736.1 N·m | 0.869 | 132.6 kg/h |

In the run the fuel flow rises by 5 % at 1 s. The pitch governor increases the pitch by 0.44° and returns the propeller
to 1,591 rpm after a largest deviation of 3.1 rpm, and the thrust rises by 6.6 %.

## Lateral models

A lateral model is the linear bending model of rotordynamics: shafts and casings as beams along the engine axis, with
disks, bearings, dampers and mounts, in the fixed frame ([INPUT.md](../doc/INPUT.md), section "Lateral model of
rotors"). `simple_rotor` is the smallest one, and two decks hold the models of the P400 and T700 engines.

| Deck | Model | Unknowns | Analyses |
|---|---|---|---|
| `p400_lateral` | Rotor with the compressor and turbine wheels on two ball bearings in the shaft tunnel; the tunnel tied to the sheet casing by the diffuser plate and the nozzle guide-vane ring; the casing held at the clamp band. | 424 | Campbell diagram to 2,000 Hz from 0 to 110,000 rpm with the crossings of 1x; response to the ISO 1940 G2.5 unbalance, in phase and opposed on the two wheels, from 1,000 to 100,000 rpm; critical speeds from the response peaks; forward bending mode at its crossing with 1x |
| `t700_lateral` | Gas-generator and power-turbine rotors on their bearings, four of them with squeeze-film dampers, in the casing; the casing on the engine mounts. The power turbine turns at 0.4676 of the gas-generator speed. | 1,196 | Campbell diagram to 900 Hz from 0 to 33,525 rpm of the gas generator with the crossings of the lines 1x NG and 1x NP; response to an unbalance at the impeller, the gas-generator turbine and the first power-turbine stage; critical speeds from the response peaks |

The option `-j` divides the speeds of these analyses among threads.

| Deck | Quantity | Result |
|---|---|---|
| `p400_lateral` | forward crossings with 1x | 14,499 / 19,437 / 25,027 / 37,829 / 85,596 / 102,558 rpm |
| `p400_lateral` | largest clamp-band force between 30,000 and 98,000 rpm, unbalance in phase and opposed | 83.03 N and 27.60 N, both at 37,830 rpm |
| `p400_lateral` | critical speeds from the response peaks | 14,500 / 19,450 / 25,025 / 37,825 / 85,050 / 85,600 rpm |
| `t700_lateral` | forward crossings with 1x NG | 1,982 / 6,604 / 7,819 / 12,658 / 14,523 / 19,012 / 20,018 / 26,512 / 30,550 / 31,391 rpm |
| `t700_lateral` | forward crossings with 1x NP, in gas-generator speed | 4,240 / 14,396 / 18,547 / 28,170 / 31,123 rpm |
| `t700_lateral` | critical speeds from the response peaks | 20 speeds from 1,250 to 31,000 rpm |

The crossings and the critical speeds answer different questions. A crossing is the speed at which an undamped
estimate, the frequency of a forward mode, equals the rotation frequency; it exists for every forward mode, whether
an unbalance excites it or not. A critical speed of the last analysis is a speed at which a response to unbalance
peaks. In the P400 model the two lists agree within one step of the speed list wherever both exist.

The unbalance responses have the keyword `@REFINE_PEAKS {YES}`. A mode with small damping has a sharp peak, which can
lie between two speeds of the list, and the largest value of the list is then too small. With the keyword the analysis
adds speeds at each peak. Without it the largest value of a response can be far below the true one, and the log warns
of such peaks.

The energy shares in `CAMPBELL_campbell.csv` show what moves at each crossing. In the P400 model the engine moves on the
clamp band at 14,499 rpm, and the clamp band holds 80 % of the strain energy. At 19,437 and 25,027 rpm, which the README
of the [P400 example](../../examples/p400/README.md) lists as the rigid-body critical speeds of the rotor, the rotor has
63 % and 49 % of the kinetic energy and the bending of the shafts a fifth of the strain energy. At 37,829 rpm the rotor
and the casing have nearly equal parts of the kinetic energy, and at 85,596 rpm the shaft tunnel has 75 % of it. The
crossing at 102,558 rpm, above the maximum speed of 98,000 rpm, is the first bending mode of the rotor: the rotor has
97 % of the kinetic energy and the bending of the shafts 68 % of the strain energy.

In the T700 model the crossings at 6,604, 12,658 and 26,512 rpm are those of the gas-generator modes, in which that
rotor has 85 % or more of the kinetic energy. The modes of the casing on its mounts, between 21 and 33 Hz, are nearly
planar: their forward fractions lie between 0.496 and 0.513 where they cross 1x NG. Only the mode at 33 Hz is above
the default limit of 0.5 and appears among the crossings, and the response shows peaks at 1,250 and 1,850 rpm, close to
the speeds at which two of the others cross 1x NG. `@MINIMUM_FORWARD_FRACTION {0.45}` in the Campbell analysis adds the
crossings of these modes at 1,258, 1,634 and 1,823 rpm. The mount links have a damping of 1,000 N·s/m each. This value
is an assumption, which gives these modes 3 to 5 % of the critical damping.

## Rotor from its outline

`rotor_outline` holds the outline of a rotor with a compressor disk and a turbine disk, with its fillets and
cones, and the materials along the axis. All dimensions are assumed. From this outline alone the program makes the
segments of the shaft, finds the two disks and computes their mass and inertias. The unbalances refer to the disks by
their positions `COMPRESSOR_X` and `TURBINE_X`, and the thermal model of the same deck takes its sections and core radii
from the outline as well.

The analysis `data` lists the model in tables:

| Disk | Length on the axis (m) | Center of mass (m) | Mass (kg) | Transverse and polar inertia (kg·m²) | Core radius (m) |
|---|---|---|---|---|---|
| `COMPRESSOR` | 0.086 to 0.108 | 0.09704 | 0.8996 | 1.181e-3, 2.332e-3 | 0.018 |
| `TURBINE` | 0.216 to 0.246 | 0.22984 | 1.8934 | 1.683e-3, 3.200e-3 | 0.011 |

The rotor weighs 4.4415 kg, of which the disks have 2.7930 kg. Its forward modes cross the 1x line twice below
60,000 rpm. The two crossings depend on how the shaft bends at the steps beside the disks:

| Stiffness of the shaft | First crossing (rpm) | Second crossing (rpm) |
|---|---|---|
| metal between lines at 30 degrees (default) | 19,031 | 56,776 |
| finite-element solution of the solid, `@STIFFNESS_MESH {0.002}` | 19,007 | 56,479 |
| full section, and the core radius inside the disks, `@STIFFNESS_ANGLE {90 * DEG}` | 17,516 | 54,028 |

The default agrees with the solution of the solid within 0.6 %. The full section with the core radius inside the disks
gives crossings that are 4 to 8 % too low, because the metal of the disks near the shaft takes no part in the bending
there. The section "A shaft from its profile" of [INPUT.md](../doc/INPUT.md) describes these choices.

## Airplane with vortex wakes

`airplane_wakes` models the wing, the tail and the tractor propeller of a generic light airplane in straight and level
flight at 70 m/s and an angle of attack of 4°. The dimensions, masses and stiffnesses are invented. The wing and the
tail are flexible beams on a body that is held, and the propeller has three flexible blades and turns at 1,800 rpm. Each
of them has a free vortex wake, and every wake acts on all of them ([INPUT.md](../doc/INPUT.md), section "Vortex
wakes"). The sections are flat plates without friction, so that every drag force is induced drag.

The analysis `REST` gives the deflections of the wing and the tail without the airloads of the propeller, which is at
rest in it. The analysis `RUN` starts from this state with the turning propeller and computes eight revolutions. The
file `RUN_wake.csv` holds the wakes at the end, and the report draws them with the airplane as a picture that can be
turned.

The figure shows the wakes from above, with the trailing vortices in red for a positive and in blue for a negative
strength.

![Vortex wakes of the airplane from above](airplane_wakes.png)

| Lift and induced drag | `REST`: propeller without airloads | `RUN`: mean of the last revolution |
|---|---|---|
| right half of the wing | 9,996 N, 152.6 N | 9,790 N, 185.8 N |
| left half of the wing | 9,996 N, 152.6 N | 10,418 N, 131.8 N |
| right half of the tail | 158.7 N, 4.7 N | −3.8 N, −1.2 N |
| left half of the tail | 158.7 N, 4.7 N | 214.4 N, 5.8 N |
| thrust and torque of the propeller | | 1,268 N, 495.5 N·m |

Without the propeller the airplane is symmetric, and the induced drag of the wing corresponds to a span efficiency of
0.965. The slipstream turns with the propeller, upward on the left side and downward on the right side. The left half of
the wing therefore has 6 % more lift than the right half, and the tail behind it has a rolling moment. The loads of the
wing reach their final values within the first revolution. Those of the tail take six revolutions, because the changes
in the wake of the wing move with the air to the tail.

## Run-up

`t700_runup` takes the T700 lateral model from rest to a gas-generator speed of 16,000 rpm in 4 s, with an
unbalance at the impeller and at the second stage of the gas-generator turbine. Its three analyses integrate this run
in time ([INPUT.md](../doc/INPUT.md), analysis types `RUNUP` and `NONLINEAR_RUNUP`).

| Analysis | Model | Unknowns | Time steps |
|---|---|---|---|
| `LINEAR` | The linear model, in which each of the four squeeze-film dampers is the damping coefficient of a centered film. | 1,196 | 42,000 of 1e-4 s |
| `FILM` | The model reduced to its 80 modes below 5 kHz and 13 static deflections. The film force of each damper is a function of the position and velocity of the journal in its clearance, and the run starts from the position at rest under the weight. | 93 | 84,000 of 5e-5 s |
| `FILM_LARGE` | The same with 20 times the unbalance (input value `U_FACTOR`). | 93 | 84,000 of 5e-5 s |

Each analysis writes its records in time and their curves against speed in bins of 100 rpm. The curves give the
largest value, the synchronous amplitude and the slowly varying part of the displacement of each journal in its
damper, and for the two film runs also the eccentricity ratio and the force of each damper support.

At rest the weight moves the four journals to eccentricity ratios between 0.05 and 0.23. With the unbalance of the
deck the journals stay near these positions, and the film law gives nearly the response of the linear model. The
journal of the No. 4 bearing moves most. Its synchronous displacement peaks at 5.8 μm at 6,850 rpm, against 6.4 μm at
6,750 rpm with the linearized film, and its eccentricity ratio stays below 0.30. With 20 times the unbalance the
response is not proportional to the unbalance. The eccentricity ratio of the No. 4 journal reaches 0.77, and the
force of its damper support per unit journal displacement is up to 34 % larger than with the unbalance of the deck at
the same speed. The journal displacement peaks at 59 μm at 7,450 rpm. Per unit unbalance this peak is half that of the
run with the unbalance of the deck, and it lies 600 rpm higher.

In the curves against speed, a sample whose speed lies on the edge between two bins belongs to the upper bin. The last
row of a curve file holds the samples at the largest speed of the run.

## Thermal bow

`t700_thermal_bow` and `p400_thermal_bow` let the rotor of each engine cool at rest after a shutdown from idle. The air
around a hot rotor at rest rises, so the top of the rotor cools more slowly than its lowest side, and the temperature
difference across each section bends the shaft. Each deck holds the lateral model of the engine, the thermal model of
one rotor and one analysis of the type `THERMAL_BOW` ([INPUT.md](../doc/INPUT.md), section "Thermal bow of a rotor at
rest"). The analysis integrates the cooling and gives the bow of the rotor on its bearings, the part of each listed
clearance that the bow takes, and the synchronous response of the rotor started again at the time of the largest bow.

| Deck | Thermal model | Rotor points | Time steps |
|---|---|---|---|
| `t700_thermal_bow` | Gas-generator rotor as a mesh of its revolved section with cells of 2 mm, with the mean and the first harmonic of the temperature around the circumference. The five axial compressor disks, the impeller and the two turbine disks are zones with the lumped mass of the structural model. Four annuli between the rotor and the casing (compressor rims, impeller tip, mid shaft and turbine rims), each with a casing ring that has a top-to-bottom difference of its own, and the radiation inside the compressor drum. The state at shutdown is the steady field at ground idle under 24 films of the running engine. 3 h of cooling. | 5,107 | 360 of 30 s |
| `p400_thermal_bow` | Rotor with the impeller and the turbine wheel as a mesh with cells of 0.8 mm, with the same two harmonics. Three annuli: the shaft tunnel, the impeller in its shroud and the turbine wheel in its nozzle. The state at shutdown is the steady field at idle (30,000 rpm) under 10 films of the running engine. 1 h of cooling. | 4,501 | 360 of 10 s |

**Data notice.** Every thermal input of the two decks is an assumption, and none is engine data. The layout of each
rotor is inferred from the outline and the lumped masses of the structural model, and the film coefficients, the gas
temperatures, the casings and the clearances are assumed. The READMEs of the engines list each input with its status.
The results are model values: they show orders of magnitude and trends, not a prediction for an engine.

Each deck computes one run, with the flow form of the annuli that gives the upper estimate of the bow. The next section
describes the studies that vary the uncertain inputs about these runs.

The film laws of the annuli depend on the temperatures, so each time step assembles and factorizes the thermal matrix
twice (`@PICARD_ITERATIONS {2}`). Each analysis writes the history of the
cooling (`COOLING_history.csv`), the bow line at the stored times (`COOLING_bow.csv`), the margins at the clearances
(`COOLING_margins.csv`) and the response of the bowed rotor against speed (`COOLING_runup.csv`).

The T700 rotor leaves ground idle at a mean temperature of 187 °C. The top-to-bottom difference at its surface
grows to 8.7 K, and the bow reaches 44 μm at the turbine end of the rotor 75 min after the shutdown; after 3 h it is
still 32 μm. At the three clearance stations the bow takes at most 6 % of the assumed clearance. A rotor started
again at the time of the largest bow responds as to a rotating force of constant amplitude. Its amplitude is close
to the bow at low speed and peaks at the critical speeds of the gas-generator rotor (section "Lateral models"), with
307 μm at the turbine end at 6,582 rpm and 297 μm at the front end at 26,500 rpm. The P400 rotor is small and its
shaft is solid, so a temperature difference across the shaft evens out in a time of the order of ten seconds. Its
bow reaches 0.52 μm at the free end of the turbine overhang 6.5 min after the shutdown and takes 0.1 % of a
clearance. The response of the bowed P400 rotor has two high peaks: 29 μm at the front end at 19,436 rpm and 21 μm at
the turbine end at 14,499 rpm, the critical speed at which the engine moves on its clamp band. The speed lists have
steps of 250 rpm (T700) and 500 rpm (P400), and the peaks of modes with low damping are narrower. With
`@REFINE_PEAKS {YES}` the analysis adds speeds at the peaks. The list of the P400 deck alone shows 19 μm in place of
29 μm.

The [technical document of the thermal model](../../docs/thermal_bow.pdf) compares the model with published
measurements on two cooling rigs.

## Range of the thermal bow

`t700_thermal_study` and `p400_thermal_study` give the range of the bow that results from the uncertain inputs of the
cooling (analysis type `THERMAL_STUDY`, [INPUT.md](../doc/INPUT.md)). They model the same rotors as the decks of the
section before, from data and formulas instead of computed numbers:

- `@ENGINE_POINT_DEFINITION` solves the gas path of the engine at idle. The gas generator of the T700 runs at its
  steady speed for a fuel flow of 125 lb/hr with the power turbine at 20,900 rpm, and the P400 rotor at 30,000 rpm with
  the fuel flow of zero net torque. The speeds, the temperatures and the pressures of the stations are parameters.
- `@DISK_LAYOUT` gives the lumped disks of the lateral model their metal: eight disks of the T700 gas generator and
  the two wheels of the P400.
- `@RUNNING_FILM` holds the films of the running engine, 24 for the T700 and 10 for the P400, with the film functions
  of a rotor that turns.
- `@REGION_DEFINITION` states where each length of the rotor lies during the cooling. The program takes the film laws
  and the ranges of their inputs from this statement.

| Deck | Uncertain inputs | Runs | Largest bow of the center runs | Range of the largest bow | Time of the largest bow |
|---|---|---|---|---|---|
| `t700_thermal_study` | 9 | 42 | 37 μm and 44 μm | 16 to 71 μm | 46 to 180 min |
| `p400_thermal_study` | 7 | 34 | 0.25 μm and 0.52 μm | 0.10 to 0.91 μm | 5.5 to 7.5 min |

The two values of the center runs belong to the two flow forms of the annuli, the flow in cells and the upper
estimate. The latest time of the T700 rotor is the end of the analysis, where the bow of one run still grows slowly. At
the upper end of the range the bow takes 10 % of the assumed clearance at the second turbine disk of the T700 rotor
and less than 0.2 % of a clearance of the P400 rotor. The data notice of the section before holds for these decks as
well.

The runs of a study are independent, and the number of threads sets how many are computed at the same time.

The operating point before the shutdown and the scale of the running film coefficients are input values of the decks.
With a fuel flow of 500 lb/hr (`FUEL_LB_HR`) the center runs of the T700 give 80 μm and 90 μm, approximately twice the
values after idle, and with 98,000 rpm (`RPM_IDLE`) those of the P400 give 0.51 μm and 1.04 μm. Half or twice the
running film coefficients (`H_SCALE`) change the center runs of both rotors by less than 6 %.
