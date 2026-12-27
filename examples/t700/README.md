# T700-class turboshaft: 3-D structural model, critical speeds, gas path, drive train

This example is a structural model of a T700-class turboshaft with its gas-generator (GG) and power-turbine (PT)
rotors, together with a drive train of its gas path. It covers the critical speeds and the unbalance response, a fuel
step and a governed speed step of the drive train, and the thermal bow of the GG rotor after shutdown. The program
`rotordyn` computes all of them.

The model exists in two forms. The examples of the program (`t700_*` and `compare_t700_*` in
[cpp/examples](../../cpp/examples/README.md)) run without FreeCAD. The document `t700.FCStd` of the optional workbench
holds the structure as sketches and objects: GG and PT rotors on bearings No. 1-6 with squeeze-film dampers (SFD), a
casing beam with static masses, six mount links and a physically sized PT shaft. The document `t700_drivetrain.FCStd`
holds the drive train: the gas path of Ballin's T700 data, as an engine file of the gas-path library, drives a
dynamometer through the torsion of the PT shaft under a fuel governor. RotorDyn > Load example: T700-class turboshaft
(3-D structure) and RotorDyn > Load example: T700 gas path + dynamometer load the two documents. The models are those
of two public-data studies of the author, which are not part of this repository.

**Data notice.** The model uses public sources only: NASA/TM-2010-216094 (GG rotor drawing and critical speeds),
NASA CR-159586 (PT rotor, bearings, dampers), Ballin NASA TM-100991 (gas path) and Duyar NASA TM-105805 (load
inertia). Casing sections, static masses, mount layout and stiffness, damper geometry, the GG lumped-mass split and
the PT shaft wall are ASSUMED or FITTED in the source study. The model is not GE data.

![3-D model](../../docs/img/eng_07_t700_3d.png)
![rotors and bearings without the casing](../../docs/img/eng_07b_t700_rotors.png)

## 1. Document contents (`t700.FCStd`)

The axis x points aft from the spline end of the PT shaft, and the reference speed is the GG speed. The PT rotor has
`SpeedRatio` = NP/NG = 20,900 / 44,700 = 0.467562, the ratio of the design speeds of the PT (NP) and the GG (NG) in
Ballin's Table A.1, so in a Campbell sweep both spools run at the same fraction of their design speed. N1, N2 and N3
denote the first three critical speeds of a rotor.

| Object (label) | RotorDyn type | Content |
|---|---|---|
| `GG` (sketch `GGRotorBody`, 26 digitized sections, 96 edges) | Rotor | TM-2010-216094 Fig. 2, digitized by the source study: steel front shaft, Ti-6Al-4V cone / drum / impeller hub, Inconel 718 rear shaft and disks; material zones `gg_titanium`, `gg_inconel`, the four disk blocks with 2 % of their mass (`gg_*_disk_block`: stiffness only, their mass is lumped), 0.5-mm connector rings where neighboring sections do not overlap radially; Cowper shear coefficient; 5-mm elements |
| `GG_FRONT`, `GG_C1`-`GG_C5`, `GG_IMP`, `GG_T1`, `GG_T2`, `GG_REAR` | Disk on GG | lumped masses of the source study: front stub 2.068 kg (fitted), five compressor stages 0.583 kg, impeller 5.0 kg (assumed), turbine stages 4.189 kg, rear 0.2 kg; total rotor 21.9 kg, J_GT 0.0603 kg m^2 |
| `PT` (sketch `PTShaftBody`) | Rotor, speed ratio 0.467562 | steel tube, outer diameter (OD) 30.30 mm, wall 5.0 mm, x 0-965 mm (OD = the drawn 1.2 in, wall fitted on N1) |
| `PT_T1`, `PT_T2` | Disk on PT with `AttachK` 4.836e7 N/m, `AttachKt` 1e8 N m/rad | the two PT stages (3.75 / 4.48 kg, inertias of CR-159586 Fig. 2 read in lbf s^2 in, x 34.6 / 36.0 in) on their attachment joints (lateral stiffness fitted on N2): own spinning bodies joined to the shaft node |
| `PT_OUT`, `PT_TT1`-`PT_TT6` | Disk on PT | output shaft 0.245 kg, torque-tube masses |
| `CAS` (sketch `CasingBody`) | Casing | titanium cold section D260 x 3.0 mm (x -5.4..20 in), Inconel hot and exhaust sections D360 x 2.5 mm (20..40.6 in; zone `inconel_casing`), connector ring at the step; shear coefficient 0.5 |
| `CFF`, `CAGB`, `CCC`, `CMF`, `CGT`, `CPT`, `CEF` | Disk on CAS | static masses 45 / 35 / 12 / 22 / 12 / 8 / 11.48 kg (frames, accessory section, stators, midframe, nozzles, exhaust frame = remainder of the 198.2-kg dry mass), points with the transverse inertia of the source's 2-in smeared lumps |
| `P1 (No. 1)` ... `P6 (No. 6)`, `G3 (No. 3, SFD)`, `G4 (No. 4, SFD)` | BearingSupport rotor -> casing | PT No. 1 3.968e7 (series K1, K1'), No. 2 4.4e6 + SFD, No. 5 7.88e6 + SFD, No. 6 1.42e7 N/m; GG No. 3 1.192e7 + SFD, No. 4 8.827e6 N/m + SFD (stiffness fitted on the GG criticals); dampers: land 12.7 mm, MIL-PRF-23699 at 100 C (4.65e-3 Pa s), R / c of the source study, linear pi film with eps 0 (`SFD_Mode` replace C) |
| `F1 vertical` ... `A2 lateral` | MountLink (direction-dependent, `Kz`) | the six pin-ended links: forward plane (1.5 in) two vertical (z, 2e6 N/m each), one lateral (y, 2e6), one axial (without lateral stiffness, so that it has no effect in the lateral model); aft plane (38.5 in) one vertical, one lateral |
| `gg_imp`, `gg_turb`, `pt_stage1` | Unbalance, cases `gg` / `pt` | ISO 1940 G2.5 at the design speed of each spool (GG 21.9 kg split over impeller and turbine; PT 11.89 kg at stage 1) |
| `PROX_*`, `ACC_C*` | Sensor | probes at the GG impeller and turbine and the PT stage 1 / output; casing accelerometers at both mount planes and the midframe |

## 2. Provenance

| Item | Source |
|---|---|
| GG geometry, critical speeds 6,260 / 12,700 / 26,600 / 76,600 rpm, mass 21.9 kg, rear-bearing load 170 N | NASA/TM-2010-216094 (Howard, Bruckner, Radil 2010), Fig. 2, Table 1 (public); digitization, materials, mass split, K3 / K4 / front-mass fit: source study (FITTED / ASSUMED) |
| PT rotor, bearings, damping, criticals 8,500 / 13,740 / 35,700 rpm | NASA CR-159586 Fig. 2, pp. 7-16 (public); physical shaft wall and stage attachment stiffness fitted on N1 / N2 by the source study |
| J_GT, NG / NP design speeds | Ballin, NASA TM-100991, Table A.1 (public) |
| casing, static masses, mounts, damper geometry and oil | source study (ASSUMED) |

## 3. Critical speeds

### 3.1 Comparison with the published values

NASA/TM-2010-216094 gives the critical speeds of the GG rotor, and NASA CR-159586 those of the PT rotor, each for the
rotor on its bearings without the engine casing. The table compares them with the two rotors of this model on ground
bearings without the dampers, which the examples `compare_t700_gas_generator` and `compare_t700_power_turbine` compute.

| Rotor | Critical speed | Published | `rotordyn` | Difference | Role |
|---|---|---|---|---|---|
| GG (NASA/TM-2010-216094, Table 1) | N1 | 6,260 rpm | 6,260 rpm | +0.003 % | used for the fit |
| | N2 | 12,700 rpm | 12,713 rpm | +0.10 % | used for the fit |
| | N3 | 26,600 rpm | 26,632 rpm | +0.12 % | used for the fit |
| | N4 | 76,600 rpm | 77,303 rpm | +0.9 % | comparison |
| PT (NASA CR-159586) | N1 | 8,500 rpm | 8,500 rpm | -0.001 % | used for the fit |
| | N2 | 13,740 rpm | 13,740 rpm | -0.001 % | used for the fit |
| | N3 | 35,700 rpm | 28,388 rpm | -20 % | comparison |

Only N4 of the GG and N3 of the PT test the model. The stiffnesses of the two GG bearing supports and the front stub
mass are fitted to N1 to N3 of the GG, and the wall of the PT shaft and the attachment stiffness of the PT stages to N1
and N2 of the PT. The model gives the fourth critical speed of the GG within 1 % of the published one, and a third
critical speed of the PT that is 20 % too low. Both speeds lie above the design speeds of the rotors (44,700 and
20,900 rpm).

### 3.2 Engine on its mounts

With the casing, the mounts and the squeeze-film dampers, the forward crossings of the GG modes with 1x NG lie at
6,604 / 12,658 / 26,512 rpm. The damping ratio of the rotor modes at their critical speeds is 3.5 / 4.8 / 3.3 % for N1
to N3 of the GG and 3.7 / 4.0 % for N1 and N2 of the PT. The response to the unbalance `pt_stage1` has its peaks near NP
8,700 and 14,500 rpm: the loads and displacements of the model reach their largest values between 8,554 and 8,739 rpm
and between 14,341 and 14,647 rpm. Each radial mount link has an assumed damping of 1,000 N s/m, which gives the modes
of the engine on its mounts 3 to 5 % of the critical damping. The casing, its masses and the mounts are assumed, so that
these speeds are model values. The decks `t700_lateral` and `t700_runup` of the program hold the same model.

![Campbell dock](../../docs/img/eng_10_t700_campbell.png)

## 4. Gas path: Ballin's T700 as an engine file (`gaspath/data/t700_ballin.gpe`)

The engine file `gaspath/data/t700_ballin.gpe` converts Ballin's public component data (NASA TM-100991, Appendix A
functions, Table A.1) into torque-form maps of the project's gas-path library, with two spools: the gas generator and
the free power turbine. `gaspath/README.md` describes the conversion and its simplifications in section 11 and the bleed
options that the conversion uses (cooling air returned at the PT inlet, bleed schedule) in section 10. The table below
compares the results of the example `compare_t700_gas_path` with the three trims that Ballin publishes in Table B.1.
In Ballin's nomenclature, PS3 is the static pressure at the compressor exit, T41 the temperature after the combustor at
the inlet of the GG turbine, and P45 and T45 the pressure and temperature at the PT inlet.

| Quantity at the trims 1-3 | Ballin, Table B.1 | Gas-path library | Difference |
|---|---|---|---|
| NG | 41,638 / 39,768 / 38,072 rpm | 41,659 / 39,825 / 38,036 | +0.05 / +0.14 / -0.10 % |
| PS3 | 176.3 / 142.1 / 114.3 psia | 177.0 / 142.7 / 113.5 | +0.37 / +0.38 / -0.69 % |
| P45 | 37.42 / 30.66 / 25.54 psia | 37.84 / 30.94 / 25.49 | +1.11 / +0.90 / -0.21 % |
| T41 | 2,292 / 2,102 / 1,982 R | 2,310 / 2,120 / 1,986 | +0.79 / +0.84 / +0.21 % |
| T45 | 1,632 / 1,501 / 1,424 R | 1,670 / 1,535 / 1,444 | +2.30 / +2.25 / +1.44 % |
| PT torque | 229.0 / 138.9 / 76.06 ft lbf | 236.9 / 145.0 / 81.2 | +3.4 / +4.4 / +6.7 % |

The gas generator matches (NG within 0.15 %, PS3 within 0.7 % and P45 within 1.2 % at the trims). The PT torque is 3-7 %
high, because the enthalpy polynomials of the library give a higher T41 than Ballin's linear relations, and the physical
mixing of the cooling air gives a higher T45 than his constant K_H45. Ballin's Figs. 9 and 10 show fuel steps of his
model, which includes a heat sink at the inlet of the GG turbine. The library has no heat sink, and the fuel steps are
therefore not compared.

## 5. Drive train (`t700_drivetrain.FCStd`)

| Object | Content |
|---|---|
| `ENG` (Engine) | `gaspath/data/t700_ballin.gpe`, `PowerSpool` 2 (the free PT); the GG spool is an internal free spool (J_GT of the file) that starts where its net torque is zero at the start fuel (40,606.7 rpm at 400 lb/hr and 20,900 rpm); the PT spool is internal (J_PT 0.08406 kg m^2) and coupled to `DYNO` by the torsional stiffness of the physical PT shaft from stage 1 to the output spline, k = G J / L = 5,983 N m/rad (initial twist in equilibrium); `Dynamometer`: Q = -C w|w| on DYNO, C balancing the start torque |
| `DYNO` (ShaftBody) | 24.21 kg m^2: Duyar's helicopter-rotor inertia referred to the PT (NASA TM-105805, C1 = 0.534753 rpm/s per ft lbf) |
| `FUEL_GOV` (Governor) | fuel governor on the DYNO speed: reference 20,900 rpm, PI 1.6e-3 kg/s per rad/s and 4e-4 kg/s per rad, lag 0.05 s, limits 125-900 lb/hr, anti-windup |

Each run starts from a steady state, in which the speed of the gas generator is that of zero net torque. The table
below lists two time runs of RotorDyn > Multibody analysis with steps of 1e-4 s and an output every 10 steps.

| Run (panel settings) | Result | Remarks |
|---|---|---|
| fuel step 400 -> 775 lb/hr at 0.5 s (Engine `FuelMode` constant; profile 'fuel step', step 93.75 %, ramp 0.01 s; 3 s) | NG 40,606.7 -> 44,088.8 rpm; DYNO 20,900 -> 21,221.6 rpm | the PT spool rings against the dynamometer at 42.6 Hz after the step, the first torsional mode of the PT shaft (largest difference of the speeds 52 rpm) |
| governed step of the reference speed -0.5 % at 0.5 s (`FuelMode` governor; profile 'reference speed step', ramp 0.01 s; 6 s) | DYNO 20,772.5 rpm at 6 s, 23 rpm below the new reference of 20,795.5 rpm and close to its lowest speed (20,783.6 rpm at 10 s); fuel 261-400 lb/hr, within the limits of the governor | the slow response results from the 24-kg m^2 load |

The two runs take 5 s and 12 s. In the figure below, the gas generator loses 5 % of its speed after the step of the
reference speed, whereas the power turbine and the dynamometer lose 0.6 %.

![speeds after the step of the reference speed](../../docs/img/eng_12_t700_reference_step.png)

## 6. Running

Without FreeCAD: start `RotorDyn Studio.exe` and select an example of the groups "T700 turboshaft" and "Comparison
with published results", or use the command line in the folder of the unpacked package:

```
bin/rotordyn.exe cpp/examples/t700_lateral.rdk
bin/rotordyn.exe cpp/examples/t700_reference_step.rdk
bin/rotordyn.exe cpp/examples/compare_t700_gas_path.rdk
```

In the workbench, with the settings of the results above:

```
RotorDyn > Load example: T700-class turboshaft (3-D structure)
RotorDyn > Critical speeds: 0-33,525 rpm (75 % NG), step 1,117.5, 60 modes, f max 900 Hz, crossings, peaks from 1,000 rpm
   GG criticals = forward crossings of 1x (GG modes); PT criticals = response peaks of the unbalance pt_stage1 in
   reference rpm x 0.467562 (the panel draws only the 1x line of the reference speed)
RotorDyn > Show mode shape at a critical speed
RotorDyn > Load example: T700 gas path + dynamometer
RotorDyn > Multibody analysis: time run, 'reference speed step', -0.5 %, 6 s, time step 1e-4 s (seconds)
```

## 7. Limitations

- The lateral model has no axial or torsional degrees of freedom. The axial and roll modes of the engine on its mounts
  and the torsion modes of the spools are absent, and the pitch stiffness of the forward axial link
  (k R^2 = 2e5 N m/rad) is not in the model, so that the pitch mode of the engine on its mounts (33.1 Hz) is too low. The
  critical speeds of the rotors lie far above these modes.
- The squeeze-film dampers use the linear centered-orbit coefficient with eps = 0 (isotropic). At the static
  eccentricity under the weight, the anisotropic coefficients are larger, by up to 8 % (C_tt) and 21 % (C_rr) at the
  bearing No. 4.
- Casing static masses are points with the transverse inertia of lumps of 2 in length.
- The GG front stub mass, the support stiffnesses and the PT wall and attachment stiffness are fitted to the published
  critical speeds, and the third critical speed of the PT is 20 % below that of CR-159586 (section 3.1).
- The gas path is quasi-steady, has no heat sink and gives a PT torque 3-7 % above Ballin's trims (section 4). The
  governor gains of the drive train are a stable choice for this load, not T700 control-law data.

## 8. References

Data sources of the structure:

1. Howard, S. A., Bruckner, R. J., and Radil, K. C., "Advancements Toward Oil-Free Rotorcraft Propulsion,"
   NASA/TM-2010-216094 (E-17147), NASA Glenn Research Center, March 2010 (Fig. 2: gas-generator rotor drawing; Table 1:
   critical speeds 6,260 / 12,700 / 26,600 / 76,600 rpm, mass 21.9 kg, rear-bearing load; Table 3: foil-bearing
   configuration). https://ntrs.nasa.gov/citations/20100015409
2. Burgess, G., and Rio, R., "T700 Power Turbine Rotor Multiplane/Multispeed Balancing Demonstration," NASA
   CR-159586 (MIT-79-TR-29 as listed on NTRS), Mechanical Technology Inc., February 1979 (Figs. 1-2: cross-section and power-turbine rotor
   model; pp. 7-16: bearings, damping, critical speeds 8,500 / 13,740 / 35,700 rpm).
   https://ntrs.nasa.gov/citations/19790017221
3. Ballin, M. G., "A High Fidelity Real-Time Simulation of a Small Turboshaft Engine," NASA TM-100991 (A-88151),
   NASA Ames Research Center, July 1988 (Table A.1: design speeds, gas-generator inertia J_GT; Appendix A functions and
   equations (1)-(53): gas path; Table B.1: trims).
   https://ntrs.nasa.gov/citations/19880016994
4. Duyar, A., Gu, Z., and Litt, J. S., "A Simplified Dynamic Model of the T700 Turboshaft Engine," NASA TM-105805
   (AVSCOM TR-92-C-024), NASA Lewis Research Center, June 1992 (helicopter-rotor load inertia referred to the power
   turbine, eqs. 17-18). https://ntrs.nasa.gov/citations/19920021654

Sources of assumed values:

5. Adams, M. L., Padovan, J., and Fertis, D. G., "Engine Dynamic Analysis with General Nonlinear Finite Element
   Codes," NASA CR-187222, University of Akron, October 1991 (squeeze-film dampers in engine models).
   https://ntrs.nasa.gov/citations/19920002161
6. Howland, G. R., Durno, J. A., and Twomey, W. J., "Ground Shake Test of the UH-60A Helicopter Airframe and
   Comparison with NASTRAN Finite Element Model Predictions," NASA CR-181993, Sikorsky Aircraft, March 1990 (no mount
   data; band of the engine responses used to choose the assumed mount stiffness).
   https://ntrs.nasa.gov/citations/19900015827
7. MIL-PRF-23699, *Lubricating Oil, Aircraft Turbine Engine, Synthetic Base*, U.S. Department of Defense (damper oil;
   viscosity 4.65e-3 Pa s at 100 C as assumed by the source study) [revision used not stated; current revision G,
   2014].
8. ISO 1940-1:2003, *Mechanical vibration - Balance quality requirements for rotors in a constant (rigid) state -
   Part 1: Specification and verification of balance tolerances*, International Organization for Standardization,
   Geneva, 2003 (grade G2.5); withdrawn and replaced by ISO 21940-11:2016. https://www.iso.org/standard/27092.html
9. Cowper, G. R., "The Shear Coefficient in Timoshenko's Beam Theory," *Journal of Applied Mechanics*, Vol. 33, No. 2,
   1966, pp. 335-340. https://doi.org/10.1115/1.3625046
10. Vance, J. M., Zeidan, F. Y., and Murphy, B. G., *Machinery Vibration and Rotordynamics*, Wiley, Hoboken, NJ, 2010
    (linear centred-orbit squeeze-film damper coefficients). https://doi.org/10.1002/9780470903704

Gas-path library:

11. Walsh, P. P., and Fletcher, P., *Gas Turbine Performance*, 2nd ed., Blackwell Science, Oxford, 2004 (polynomial
    gas properties of the library, which replace Ballin's linear relations). https://doi.org/10.1002/9780470774533

Methods of the analyses: [docs/REFERENCES.md](../../docs/REFERENCES.md).

## 9. Thermal bow of the gas-generator rotor after shutdown

The rotor is cooled after shutdown from two starting states. The model, its film distributions and their comparison with
published measurements are described in the technical document
[docs/thermal_bow.pdf](../../docs/thermal_bow.pdf), and its input in [cpp/doc/INPUT.md](../../cpp/doc/INPUT.md).

- **Gas-path start** (input deck `cpp/examples/t700_thermal_study.rdk`). The gas path of section 4 at ground idle gives
  the stage temperatures. An inferred axisymmetric layout of the rotor, with the five compressor disks, the impeller
  and the two turbine disks as rectangles of the lumped mass of the structural model, receives running film
  coefficients, and level 2 of the thermal network computes the steady running field and then the cooling. The command
  `bin/rotordyn.exe cpp/examples/t700_thermal_study.rdk -j 8 -o DIR` runs the study of 42 runs in approximately 100 s
  on eight threads. Its input values change the case: `FUEL_LB_HR` 500 is a shutdown from high power, and `H_SCALE`
  0.5 reduces all running film coefficients to half (on the command line `-p FUEL_LB_HR=500`). The parameter `RIM_ETA`
  of the deck, 0.3 instead of 0.5, moves the rim gas of the turbine disks toward the cooling air.
- **Table start** (`t700_thermal.FCStd`). The starting state is an axial table of shutdown metal temperatures on the
  beam stations, and level 1 of the network computes the cooling. The document of the workbench is the structural
  document of section 1 with a thermal-bow study (objects `ThermalBow`, three `ThermalFilm` regions, one
  `ThermalCavity`). RotorDyn > Load example: T700-class gas generator, thermal bow loads it, and RotorDyn > Thermal bow
  after shutdown opens the panel of the study.

**Data notice.** Every thermal input is an ASSUMPTION; none is engine data. The layout of the gas-path start is
INFERRED from the outline and the lumped masses of the structural model, and its running film coefficients, rim gas
temperatures and bearing temperatures are assumed. The table of the table start is of the order of the cycle
temperatures and describes a hotter state than ground idle. The casing diameters are read from the outline of the
structural model, and the clearances are round numbers that serve only to display a margin. The results are model
values: a range and its trends, not a prediction for the engine.

| Input | Value | Status |
|---|---|---|
| operating point of the gas-path start | ground idle of the gas path of section 4 (gas generator at 66 % speed) | public gas path, idle point of the model |
| running film coefficients | free rotating disk (ref. 19), half of it for faces near a stator wall; rotating shaft (ref. 20); disk rims as turbulent flat plates at the wheel speed (ref. 21) | assumed correlations |
| rim gas of the turbine disks | 0.5 of the way from the cooling air to the relative total temperature (range 0.3 to 0.7) | assumed |
| shutdown metal temperature of the table start | 80 C at the front stub, 120 C at stage 1, 380 C at the impeller, 480 C behind it, 650 C at the turbine disks | assumed |
| compressor span (to x = 0.500 m) | open gas path, rotor 105 mm inside 200 mm, half of the exchange by draft (range none to all) | assumed |
| mid shaft (0.500 to 0.690 m) | sealed annulus, 58 mm inside 180 mm | assumed |
| turbine span (from 0.690 m) | open gas path, 130 mm inside 230 mm, same draft model | assumed |
| emissivities | 0.55 (range 0.30 to 0.80) | assumed |
| casing | 3 mm wall, 15 W/(m K), heat capacity of three times the wall, outer coefficient 9 W/(m^2 K) (range 3 to 15), in still air; starts at 0.8 of the rotor temperature excess (range 0.6 to 1.0) with the table start and at the gas-path temperatures with the gas-path start | assumed |
| compressor drum | closed cavity, emissivity 0.55 | assumed |
| ambient | 30 C | assumed |
| flow form of the annuli, film asymmetry, deposit | both forms; recommended values and ranges of the program (`cpp/doc/INPUT.md`) | refs. 12 to 17 |
| radial clearances | 0.4 mm stage 1, 0.5 mm impeller, 0.6 mm turbine 2 | assumed |

Both studies compute 3 h of cooling. For each of the two flow forms, they run the center values, both ends of each
uncertain input one at a time and the two combinations of ends: 42 runs at level 2 with the gas-path start, 46 runs
at level 1 (steps of 30 s) with the table start.

| Result (model values) | Gas-path start | Table start |
|---|---|---|
| mean rotor temperature at shutdown (heat-capacity weighted) | 187 C | 524 C |
| largest bow, center run, cellular flow / upper estimate | 37 / 44 um after 72 / 75 min | 104 / 117 um after 38 / 37 min |
| largest bow, range of all runs | 16 to 71 um, 46 to 180 min after shutdown | 33.5 to 245 um, 23 to 82 min after shutdown |
| equivalent unbalance of the bow, range | 66 to 248 g mm | 110 to 700 g mm |
| run-up with the bow at the upper end of the range, largest amplitude at a clearance station | 461 um at turbine 2 (0.77 of its clearance) | 1,525 um at turbine 2 (2.5 times its clearance) |
| shutdown from high power, center runs | 80 / 90 um after 56 / 59 min | |

![range of the bow](../../docs/img/th_t700_band.png)

**Interpretation.**

- The starting state sets the level of the bow. At ground idle the compressor drum takes the temperatures of its
  stages, and only the turbine disks and the shaft between them exceed 200 C. The mean temperature of the rotor is
  therefore approximately one third of that of the assumed table, and so is the bow, which also develops more
  slowly.
- With both starts the bow is largest at the overhung turbine end (x = 0.781 m) and remains above half of its
  largest value for more than an hour.
- Reducing the running film coefficients to half or doubling them, and moving the rim gas temperature of the turbine
  within its range, change the bow of the gas-path start by less than 6 %. The power setting before shutdown has a
  much larger effect. A shutdown from high power approximately doubles the bow.
- With the table start, the flow form changes the center run by only approximately one-tenth. Two of the three
  spans are open gas paths whose cellular value is interpolated at diameter ratios of 1.8 to 1.9, and each casing-side
  input (outer coefficient of the casing, casing temperature ratio, emissivities, scale of the mean convection, draft
  share) moves the largest bow more than the range of the film asymmetry.
- A run-up to 49,000 rpm with the bow frozen at the restart time passes the critical speed near 26,500 rpm with the
  largest amplitude at the front end of the rotor (linear supports, no rub model). With the gas-path start the
  amplitude at the clearance stations remains below the assumed clearances over the whole range; with the table
  start it exceeds all three at the upper end. After a shutdown from high power the center runs of the gas-path
  start reach 89 to 99 % of the assumed turbine tip clearance in a restart at the time of their largest bow. The trend,
  not the value, is the result. The restart margin depends on the power setting before shutdown and on the heat loss of
  the casing, which must be known for a real engine.

**Limitations.** The gas-path start uses level 2 on the inferred layout. Level 1 of the table start has no disks and no
end faces, and it assumes a fixed radial shape of the first harmonic, which suits shaft-like rotors. The load-bearing
radii of the impeller and the two turbine disks are given as a table (`CoreRadius`). The automatic detection of the
program finds the same three parts, and the bow of the center runs then changes by 0.3 %. The draft through the blade
rows is the largest unknown of the open spans. The computed bow is not compared with a measurement.

References of the thermal model (complete list: [docs/REFERENCES.md](../../docs/REFERENCES.md), section 10):

12. Kuehn, T. H., and Goldstein, R. J., "Correlating Equations for Natural Convection Heat Transfer Between
    Horizontal Circular Cylinders," *International Journal of Heat and Mass Transfer*, Vol. 19, No. 10, 1976,
    pp. 1127-1134. https://doi.org/10.1016/0017-9310(76)90145-9
13. Kuehn, T. H., and Goldstein, R. J., "An Experimental and Theoretical Study of Natural Convection in the Annulus
    Between Horizontal Concentric Cylinders," *Journal of Fluid Mechanics*, Vol. 74, No. 4, 1976, pp. 695-719.
    https://doi.org/10.1017/S0022112076002012
14. Fahy, D. D., "On Natural Convection in a Large Civil Gas Turbine," DPhil thesis, University of Oxford, 2020.
15. Fahy, D. D., and Ireland, P., "The Effect of Wall Thermal Boundary Condition on Natural Convective Shutdown
    Cooling in a Gas Turbine," *Journal of Turbomachinery*, Vol. 143, No. 11, 2021, 111011.
    https://doi.org/10.1115/1.4051272
16. Fahy, D. D., and Ireland, P., "Axial Ventilation and Blade Row Effects on Transient Natural Convective Shutdown
    Cooling in a Gas Turbine," *Journal of Turbomachinery*, Vol. 145, No. 11, 2023, 111003.
    https://doi.org/10.1115/1.4063246
17. Pilkington, A., "Numerical Prediction of Natural Convection in Gas Turbines," DPhil thesis, University of
    Oxford, 2018. https://doi.org/10.5287/ora-avxgeva80
18. Nicholas, J. C., Gunter, E. J., and Allaire, P. E., "Effect of Residual Shaft Bow on Unbalance Response and
    Balancing of a Single Mass Flexible Rotor. Part I: Unbalance Response," *Journal of Engineering for Power*,
    Vol. 98, No. 2, 1976, pp. 171-181. https://doi.org/10.1115/1.3446133
19. Owen, J. M., and Rogers, R. H., *Flow and Heat Transfer in Rotating-Disc Systems, Vol. 1: Rotor-Stator Systems*,
    Research Studies Press, Taunton, UK, 1989.
20. Anderson, J. T., and Saunders, O. A., "Convection from an Isolated Heated Horizontal Cylinder Rotating About Its
    Axis," *Proceedings of the Royal Society of London, Series A*, Vol. 217, 1953 (pages not verified).
    https://doi.org/10.1098/rspa.1953.0080
21. Bergman, T. L., Lavine, A. S., Incropera, F. P., and DeWitt, D. P., *Fundamentals of Heat and Mass Transfer*,
    7th ed., Wiley, Hoboken, NJ, 2011.
