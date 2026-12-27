# P400-class micro turbojet: 3-D structural model, critical speeds, unbalance, gas path

This example is a stator-rotor model of a JetCat P400-PRO-class micro turbojet. It covers the critical speeds and the
unbalance response, a fuel cut of the inferred gas path on the flexible rotor, and the thermal bow of the shaft after
shutdown. The program `rotordyn` computes all of them.

The model exists in two forms. The examples of the program (`p400_*` and `compare_p400_gas_path` in
[cpp/examples](../../cpp/examples/README.md)) run without FreeCAD. The document `p400.FCStd` of the optional workbench
holds it as sketches and objects, and `p400_engine.FCStd` adds the gas path on the flexible rotor. RotorDyn > Load
example: P400-class micro turbojet (3-D structure) and RotorDyn > Load example: P400 + gas path on the flexible rotor
load the two documents. The model is that of the author's study of a P400-class engine (layout `design`: axial scale
1.70, support stiffness 7.5e6 N/m); the study is not part of this repository.

**Data notice.** No internal drawing, blading or map of the JetCat P400-PRO is public. The layout is the P100RX
cross-section of Wattenbarger and Rouser scaled to the public P400 envelope; every internal dimension, mass,
stiffness and every blade row and map of the gas path is INFERRED. The model is not manufacturer data.

![3-D model](../../docs/img/eng_01_p400_3d.png)
![rotor, bearings and links without the casing](../../docs/img/eng_01b_p400_rotor.png)

## 1. Document contents

| Object (label) | RotorDyn type | Content |
|---|---|---|
| `ROT` (sketch `ShaftBody`) | Rotor | solid steel shaft (E 2.10e11 Pa, 7,850 kg/m^3): 11.8 mm at the bearings, 19.2 mm between them, x = 75.2-296.8 mm; Cowper shear coefficient; 5-mm elements |
| `COMP`, `TURB` | Disk on ROT | compressor impeller 0.23 kg, Ip 1.9e-4, It 1.2e-4 kg m^2 at x 101.6 mm (drawn r 50.8 mm); turbine wheel 0.30 kg, Ip 1.9e-4, It 1.0e-4 at x 274.4 mm (drawn r 44 mm) |
| `TUN` (sketch `TunnelBody`) | Casing (stator beam) | steel shaft tunnel (bearing housing tube) 34 / 30 mm, x = 147.7-254.7 mm |
| `CAS` (sketch `CasingBody`) | Casing | aluminum inlet housing D100 x 1.5 mm (x 30-70 mm), stainless casing D148 x 0.6 mm (70-297 mm), nozzle D92 x 0.5 mm (297-389 mm): one sketch, material zones `aluminium_inlet` and two 0.5-mm `connector` rings at the steps (near-zero density) |
| `NGV`, `STARTER`, `HOOD`, `DIFF`, `BAND`, `COMB`, `FLANGE` | Disk on TUN / CAS | ring of the nozzle guide vanes (NGV) 0.20 kg on the tunnel rear; stator masses 0.55 / 0.44 / 0.45 / 0.10 / 0.40 / 0.15 kg (Ip 0.5 m 0.05^2, It 0.25 m 0.05^2) |
| `B1`, `B2` | BearingSupport, rotor -> tunnel | hybrid angular-contact ball bearings in series with their housings: 7.5e6 N/m, 50 N s/m |
| `LDIF`, `LNGV` | BearingSupport, tunnel -> casing (a BearingSupport whose "Rotor" is a stator beam is a beam-to-beam link) | diffuser plate 5e7 N/m and 2e4 N m/rad; NGV ring 1e7 N/m and 2e3 N m/rad; 20 N s/m |
| `MNT` | MountLink | clamp band at x 146 mm to a rigid support: 2e7 N/m, 1e5 N m/rad, 50 N s/m |
| `static_*`, `couple_*` | Unbalance, cases `static` / `couple` | ISO 1940 G2.5 at 98,000 rpm: 0.2038 g mm in all (rotor 0.8366 kg), half on each wheel, in phase or opposed |
| `PROX_COMP`, `PROX_TURB`, `ACC_BAND`, `ACC_FRONT` | Sensor | displacement probes at the wheels, accelerometers at the band and the front casing |
| `ENG` (only `p400_engine.FCStd`) | Engine | `gaspath/data/p400_inferred.gpe` in node mode at the turbine station (the flexible rotor is the spool), reaction torques into the casing at the band, full-load fuel 1,392 ml/min |

The reference speed is the rotor speed (idle 30,000 rpm, maximum 98,000 rpm, model speed range 100,000 rpm).

## 2. Provenance

| Quantity | Value | Source |
|---|---|---|
| overall length, casing diameter, mount band, nozzle | 389 mm, 148 mm, band at 144-148 mm, nozzle 92 x 92 mm | JetCat P400-PRO-LN dimension sheet (public) |
| mass, speeds, pressure ratio, air flow, fuel, thrust, exhaust gas temperature (EGT) | 4.010 kg; idle 30,000 / max 98,000 rpm; 3.8; 0.67 kg/s; 1,392 / 200 ml/min; 425 / 14 N; 480-750 C | JetCat P400-PRO specification sheet (public) |
| layout (shaft, wheels, bearings, tunnel, casing) | P100RX cross-section scaled: radial 1.5258, axial 1.70 | Wattenbarger, Z. C., and Rouser, K. P., AIAA 2025-98963, Fig. 1 (public); scaling and the axial scale 1.70: author's study (INFERRED) |
| wheel masses and inertias, shaft diameters, bearing and link stiffnesses, stator masses | section 1 | author's study, list of inferred and assumed values (INFERRED / ASSUMED) |

## 3. Critical speeds and unbalance response

The internal dimensions of this engine are inferred, and no published critical speed or vibration record of it was found.
The results below are therefore model values without an external comparison. The mass of the model, 3.949 kg, is 1.5 %
below the 4.010 kg of the specification sheet.

| Result | Value |
|---|---|
| lateral modes at rest below 3 kHz | 237.6 (casing), 312.4 (rotor), 398.3, 588.3 (casing), 980.0 (rotor), 1,317.1, 1,563.7 (tunnel), 2,549.8 (rotor), 2,749.8 Hz (casing) |
| critical speeds of the rotor on its bearings (forward modes crossing 1x) | 19,437 and 25,027 rpm |
| crossing of a casing mode with 1x | 37,829 rpm (630 Hz) |
| first forward bending critical speed of the rotor | 102,558 rpm (1,709 Hz) |
| largest force through the clamp band between 30,000 and 98,000 rpm, G2.5 unbalance in phase / opposed on the two wheels | 83.0 / 27.6 N, both at 37,830 rpm |
| force through the clamp band at 98,000 rpm, in phase / opposed | 0.52 / 0.31 N |

**Forward bending critical speed.** The forward bending mode rises from 980 Hz at rest to 1,709 Hz at 102,558 rpm. It is
4.7 % above the maximum speed of 98,000 rpm. The usual separation margin of 15 % is therefore not met, although the
critical speed lies outside the operating range.

The figures below show the Campbell diagram, the response to the unbalance and the forward bending mode in the workbench.

![Campbell dock](../../docs/img/eng_04_p400_campbell.png)
![unbalance dock](../../docs/img/eng_05_p400_unbalance.png)
![forward bending mode](../../docs/img/eng_06_p400_bending_mode.png)

## 4. Gas path (INFERRED)

The engine file `gaspath/data/p400_inferred.gpe` (`gaspath/README.md`, section 12) has one centrifugal compressor
stage and one axial turbine stage, designed with the project's bladerow package at the public design point (pressure
ratio 3.8, 0.67 kg/s, 98,000 rpm, 1,392 ml/min) with assumed efficiencies (compressor 0.75, turbine 0.88) and the EGT
at the upper end of the sheet's band (750 C). The torque-form maps result from the mean-line rows (0-110 % speed),
and the spool inertia is 3.8e-4 kg m^2. The derived impeller tip radius is 50.7 mm; the published cross-section, scaled
to this engine, gives 50.8 mm. The table below compares the engine file with the specification sheet. The example
`compare_p400_gas_path` computes the values of the maximum speed and of idle.

| Quantity | Sheet | Engine file |
|---|---|---|
| air flow / pressure ratio at 98,000 rpm, full-load fuel | 0.67 kg/s / 3.8 | 0.6700 / 3.791 |
| thrust at maximum rpm | 425 N | 393.6 N (-7.4 %; turbine efficiency 0.80 gives 356 N, 0.96 still 412 N at a 750-C EGT) |
| exhaust velocity | 2,122 km/h = 589 m/s | 572 m/s |
| idle (30,000 rpm): fuel for zero spool torque, thrust, EGT | 200 ml/min, 14 N, 480-750 C | 175 ml/min (-12 %), 14.3 N (+2 %), 486 C |
| fuel step idle -> full load (J 3.907e-4 kg m^2) | - | 90 % of the speed rise 0.77 s after the step (no acceleration schedule; the compressor stays on its tabulated lines, beta 0.21-0.95; no surge model) |
| fuel cut at 98,000 rpm | - | 82,950 rpm after 0.1 s, 34,437 rpm after 1 s |

## 5. Fuel cut on the flexible rotor (`p400_engine.FCStd`)

RotorDyn > Multibody analysis runs the rotor, the tunnel and the casing in three dimensions. The rotor is free to spin,
because the gas path drives it, and the shafts have axial and torsional stiffness in addition to the sections of the
lateral model. The settings of the time run are the profile 'fuel cut', a rotor speed of 98,000 rpm, a cut at 0.01 s
over 1 ms, 0.1 s in all, 2 deg per step (3.4e-6 s) and an output every 10 steps. The run takes 29,400 steps and less
than 20 s.

After 0.1 s the speed at the turbine station, relative to the casing, is 82,947 rpm. The cut excites the first torsional
mode of the rotor, in which the two wheels turn against each other through the shaft, with an amplitude of 27 rpm at
632 Hz. Before the cut this oscillation has 1.7 rpm, because the run starts without an initial twist of the shaft. A
softer mount adds the rotation of the casing on its mount: with 1e4 N m/rad about the engine axis, as in the input deck
`cpp/examples/p400_fuel_cut.rdk`, this motion has 10 rpm at 208 Hz.

![speeds after the fuel cut](../../docs/img/mb_17_p400_fuel_cut.png)

The analysis 'modes over the speed' of the same panel gives the whirl modes of the multibody model beside those of the
lateral model. The multibody model also has torsional and axial modes, which the lateral model does not have.

## 6. Running

Without FreeCAD: start `RotorDyn Studio.exe` and select an example of the group "P400 micro turbojet", or use the
command line in the folder of the unpacked package:

```
bin/rotordyn.exe cpp/examples/p400_lateral.rdk
bin/rotordyn.exe cpp/examples/p400_fuel_cut.rdk
bin/rotordyn.exe cpp/examples/compare_p400_gas_path.rdk
```

In the workbench, with the settings of the results above:

```
RotorDyn > Load example: P400-class micro turbojet (3-D structure)
RotorDyn > Critical speeds: 0-110,000 rpm, step 5,000, 30 modes, f max 2,000 Hz, refined crossings, peaks from 1,000 rpm
RotorDyn > Unbalance response: 1,000-100,000 rpm, step 250, component major, link forces (MNT = clamp band)
RotorDyn > Show mode shape: 102,558 rpm (forward bending)
RotorDyn > Load example: P400 + gas path on the flexible rotor
RotorDyn > Multibody analysis: time run, 'fuel cut', settings of section 5
```

## 7. Limitations

- All internals are inferred (scaled cross-section, assumed wheel inertias, bearing and link stiffness); the bending
  critical depends on the bearing span and shaft diameter, which need a measurement.
- The lateral model has no axial or torsional degrees of freedom and no hysteretic damping.
- The connector rings of the casing sketch remove 0.25 mm of sheet on each side of a step (1.7 g in all).
- The gas path has inferred blade rows and a thrust 7 % below the sheet; it has no surge model, no acceleration
  schedule and no engine control unit (ECU).

## 8. References

Data sources of the structure (envelope, layout) and of the gas-path design point:

1. JetCat GmbH, "P400-PRO-LN," product page with technical data and data sheet `P400-PRO-LN.PDF` (thrust 425 N at
   98,000 rpm, 14 N at idle 30,000 rpm; pressure ratio 3.8; air flow 0.67 kg/s; fuel 1,392 / 200 ml/min; 4,010 g;
   diameter 148.4 mm; EGT 480-750 C; exhaust velocity 2,122 km/h), read 2026-12-06.
   https://www.jetcat.de/en/productdetails/produkte/jetcat/produkte/Professionell/p400%20pro
2. JetCat GmbH, "P400-PRO-LN Dimensions," dimension drawing linked from the same page (overall length 389 mm, casing
   diameter 148 mm, clamp band 144-148 mm from the front, nozzle 92 x 92 mm) [drawing not re-read online; the product
   page gives a length of 390 mm].
3. Wattenbarger, Z., and Rouser, K., "Development of a Micro-Turbojet Engine Control Unit for Component Level
   Efficiencies Monitoring," AIAA 2025-98963, *2025 AIAA Regional Student Conferences*, American Institute of
   Aeronautics and Astronautics, 2025 (Fig. 1: JetCat P100RX cross-section, scaled for the layout).
   https://doi.org/10.2514/6.2025-98963

Unbalance grade and beam model:

4. ISO 1940-1:2003, *Mechanical vibration - Balance quality requirements for rotors in a constant (rigid) state -
   Part 1: Specification and verification of balance tolerances*, International Organization for Standardization,
   Geneva, 2003 (grade G2.5); withdrawn and replaced by ISO 21940-11:2016. https://www.iso.org/standard/27092.html
5. Cowper, G. R., "The Shear Coefficient in Timoshenko's Beam Theory," *Journal of Applied Mechanics*, Vol. 33, No. 2,
   1966, pp. 335-340. https://doi.org/10.1115/1.3625046

Loss models and gas properties behind the inferred gas path (section 4):

6. Galvas, M. R., "FORTRAN Program for Predicting Off-Design Performance of Centrifugal Compressors," NASA TN D-7487,
   NASA Lewis Research Center, November 1973 (loss set of the centrifugal stage). https://ntrs.nasa.gov/citations/19740001912
7. Wiesner, F. J., "A Review of Slip Factors for Centrifugal Impellers," *Journal of Engineering for Power*, Vol. 89,
   No. 4, 1967, pp. 558-566. https://doi.org/10.1115/1.3616734
8. Dixon, S. L., and Hall, C. A., *Fluid Mechanics and Thermodynamics of Turbomachinery*, 7th ed.,
   Butterworth-Heinemann (Elsevier), Oxford, 2014, ISBN 978-0-12-415954-9 (Soderberg loss correlation of the turbine
   row).
9. Walsh, P. P., and Fletcher, P., *Gas Turbine Performance*, 2nd ed., Blackwell Science, Oxford, 2004 (polynomial
   gas properties). https://doi.org/10.1002/9780470774533

Methods of the analyses: [docs/REFERENCES.md](../../docs/REFERENCES.md).

## 9. Thermal bow of the shaft after shutdown

The rotor is cooled after shutdown from two starting states. The model, its film distributions and their comparison with
published measurements are described in the technical document
[docs/thermal_bow.pdf](../../docs/thermal_bow.pdf), and its input in [cpp/doc/INPUT.md](../../cpp/doc/INPUT.md).

- **Gas-path start** (input deck `cpp/examples/p400_thermal_study.rdk`). The inferred gas path of section 4 at idle
  (30,000 rpm) gives the stage temperatures. An inferred axisymmetric layout of the rotor, with the impeller and the
  turbine wheel as rectangles of the lumped mass of the structural model, receives running film coefficients, and
  level 2 of the thermal network computes the steady running field and then the cooling. The command
  `bin/rotordyn.exe cpp/examples/p400_thermal_study.rdk -j 8 -o DIR` runs the study of 34 runs in approximately 75 s
  on eight threads. Its input values change the case: `RPM_IDLE` 98,000 is a shutdown from the maximum speed, and
  `H_SCALE` 0.5 reduces all running film coefficients to half (on the command line `-p RPM_IDLE=98000`).
- **Table start** (`p400_thermal.FCStd`). The starting state is an axial table of shutdown metal temperatures on the
  beam stations, and level 1 of the network computes the cooling. The document of the workbench is the structural
  document of section 1 with a thermal-bow study of the shaft inside its tunnel (objects `ThermalBow` and one
  `ThermalFilm`). RotorDyn > Load example: P400-class micro turbojet, thermal bow loads it, and RotorDyn > Thermal bow
  after shutdown opens the panel of the study.

**Data notice.** The geometry is the INFERRED layout of section 2, and every thermal input is an ASSUMPTION. The
results are model values: a range and its trends, not a prediction for the engine.

| Input | Value | Status |
|---|---|---|
| operating point of the gas-path start | idle of the inferred gas path of section 4 (30,000 rpm) | inferred |
| running film coefficients | free rotating disk (ref. 15), half of it for faces near a stator wall; rotating shaft (ref. 16); disk rims as turbulent flat plates at the wheel speed (ref. 17) | assumed correlations |
| shutdown metal temperature of the table start | 60 C at the compressor end, 90 C at the front bearing, 250 C at the rear bearing, 450 C at the turbine end | assumed (public exhaust-gas range 480 to 750 C, ref. 1) |
| shaft tunnel (x = 0.148 to 0.255 m) | sealed annulus, shaft 19.2 mm inside 30 mm, steel wall 2 mm, emissivities 0.6, outer coefficient 10 W/(m^2 K) to 20 C; tunnel starts at 0.9 of the shaft temperature excess with the table start | inferred geometry, assumed conditions |
| shaft ends outside the tunnel (table start) | no film (insulated; heat leaves along the shaft) | simplification |
| flow form, film asymmetry, deposit | both forms; recommended values and ranges of the program (`cpp/doc/INPUT.md`) | refs. 10 to 13 |
| radial clearances | 0.2 mm impeller, 0.3 mm turbine wheel | assumed |

For each of the two flow forms, both studies run the center values, both ends of each uncertain input one at a time
and the two combinations of ends: 34 runs at level 2 with the gas-path start, 30 runs at level 1 (stations of 3 mm,
1 h of cooling in steps of 10 s) with the table start.

| Result (model values) | Gas-path start | Table start |
|---|---|---|
| mean rotor temperature at shutdown (heat-capacity weighted) | 156 C | 178 C |
| largest bow, center run, cellular flow / upper estimate | 0.25 / 0.52 um after 6 / 6.5 min | 0.12 / 0.30 um after 14 min |
| largest bow, range of all runs | 0.10 to 0.91 um, 5.5 to 7.5 min after shutdown | 0.045 to 0.57 um, 8.5 to 22.5 min after shutdown |
| position of the largest bow | free end of the turbine overhang (x = 0.297 m) | compressor end (x = 0.075 m) |
| equivalent unbalance of the bow, range | 0.022 to 0.152 g mm | 0.010 to 0.124 g mm |
| run-up with the bow at the upper end of the range, largest amplitude at a clearance station | 33 um at the impeller (0.16 of its clearance) | 34 um at the impeller (0.17 of its clearance) |
| shutdown from 98,000 rpm, center runs | 0.51 / 1.04 um after 5.5 / 6 min | |

![range of the bow](../../docs/img/th_p400_band.png)

**Interpretation.**

- The bow of this shaft is more than two orders of magnitude below the assumed clearances with both starts, and
  its equivalent unbalance remains below the G2.5 allowance of the structural example (0.204 g mm) over the whole
  range. In this model a thermal bow of the shaft is not the cause of a hot-restart problem of an engine of this
  size.
- The layout explains the difference between the two starts. In the running field the shaft between the bearings
  is nearly at the inlet temperature, whereas the turbine wheel is as hot as in the table. The wheel cools through
  its rim in the gas path, and the bending of the wheel section tilts the overhang behind it, so that the largest
  bow occurs earlier and at the free end of the overhang.
- The flow form sets the level. The upper estimate is approximately twice (gas-path start) to 2.4 times (table
  start) the cellular center run, because a single sealed annulus is the only cased film of the shaft. In the
  T700-class example, by contrast, the casing-side inputs dominate.
- A solid shaft of 19 mm evens out a top-bottom difference in a time of the order of ten seconds (radius squared
  over diffusivity), and the tunnel gap of 5.4 mm conducts rather than convects (equivalent conductivity ratio of 1.00
  at Rayleigh numbers of 1.5e4 with the gas-path start and 1.8e3 with the table start), so that the values of the
  shaft section are an upper estimate.
- With both starts the largest run-up amplitude at the clearance stations occurs at the first critical speed of the
  rotor on its bearings (19,437 rpm, below idle speed), with the low damping of the structural model.

**Limitations.** The table start has no wheels, no casing and no gas path (the shaft ends are insulated); a level-2
run of the same case (time step 5 s) gives the center runs within 2 % (0.125 / 0.305 um). The gas-path start includes
the wheels on the inferred layout. The computed bow is not compared with a measurement.

References of the thermal model (complete list: [docs/REFERENCES.md](../../docs/REFERENCES.md), section 10):

10. Kuehn, T. H., and Goldstein, R. J., "Correlating Equations for Natural Convection Heat Transfer Between
    Horizontal Circular Cylinders," *International Journal of Heat and Mass Transfer*, Vol. 19, No. 10, 1976,
    pp. 1127-1134. https://doi.org/10.1016/0017-9310(76)90145-9
11. Fahy, D. D., "On Natural Convection in a Large Civil Gas Turbine," DPhil thesis, University of Oxford, 2020.
12. Fahy, D. D., and Ireland, P., "The Effect of Wall Thermal Boundary Condition on Natural Convective Shutdown
    Cooling in a Gas Turbine," *Journal of Turbomachinery*, Vol. 143, No. 11, 2021, 111011.
    https://doi.org/10.1115/1.4051272
13. Pilkington, A., "Numerical Prediction of Natural Convection in Gas Turbines," DPhil thesis, University of
    Oxford, 2018. https://doi.org/10.5287/ora-avxgeva80
14. Nicholas, J. C., Gunter, E. J., and Allaire, P. E., "Effect of Residual Shaft Bow on Unbalance Response and
    Balancing of a Single Mass Flexible Rotor. Part I: Unbalance Response," *Journal of Engineering for Power*,
    Vol. 98, No. 2, 1976, pp. 171-181. https://doi.org/10.1115/1.3446133
15. Owen, J. M., and Rogers, R. H., *Flow and Heat Transfer in Rotating-Disc Systems, Vol. 1: Rotor-Stator Systems*,
    Research Studies Press, Taunton, UK, 1989.
16. Anderson, J. T., and Saunders, O. A., "Convection from an Isolated Heated Horizontal Cylinder Rotating About Its
    Axis," *Proceedings of the Royal Society of London, Series A*, Vol. 217, 1953 (pages not verified).
    https://doi.org/10.1098/rspa.1953.0080
17. Bergman, T. L., Lavine, A. S., Incropera, F. P., and DeWitt, D. P., *Fundamentals of Heat and Mass Transfer*,
    7th ed., Wiley, Hoboken, NJ, 2011.
