# rotordyn input decks

`rotordyn` reads one text file, the input deck, builds a model from it and runs the analyses the deck requests. A
deck defines one of two kinds of model: a multibody model, which the sections up to "Output files" describe, or the
lateral model of rotors, the linear bending model of rotordynamics, which has its own section after them. The deck
uses keyword blocks in the style of DYMORE. Results are written to a results folder as CSV files, a log and a report
with graphs, `report.html`, which any browser shows.

## Running the program

A double click on `RotorDyn Studio.exe`, or on `rotordyn.exe` itself, opens a page with the example decks and the decks
of the user. The page shows the input fields of a deck and a picture of its model, starts the run and shows the results.
A deck that is dropped on `rotordyn.exe` is run, and its report opens. In a console the program is used as follows:

```
rotordyn <deck> [-o <folder>] [-p NAME=value ...] [-a NAME ...] [-j N] [--subnormals] [--check] [--no-report] [-q]
rotordyn --gui [--no-window]
```

| Option | Meaning |
|---|---|
| `-o <folder>` | results folder (default: `<deck path without its extension>_results`) |
| `-p NAME=value` | replace the value of the deck parameter `NAME` (repeatable); the parameter must exist in the deck. The value is a number or an expression, which takes the place of the expression of the deck and may use the parameters that the deck defines above `NAME`, as in `-p TOP=0.9*NMAX`. An expression with spaces or parentheses is put in quotes for the shell |
| `-a NAME` | run only the analysis `NAME` (repeatable) instead of all analyses of the deck. An analysis of the multibody model that continues from the state of another runs with the analyses that give it that state (see Analyses) |
| `-j N` | threads (default 1): for the Jacobians of the beam elements and the rotor aerodynamic points of a multibody model and the velocities of its vortex wakes, for the speeds or frequencies of `CAMPBELL`, `UNBALANCE_RESPONSE`, `FREQUENCY_RESPONSE` and `CRITICAL_SPEEDS`, for the runs of a `THERMAL_STUDY`, and for the runs of a trim. The parts are computed separately and combined in their order, so the results are identical for any `N` |
| `--subnormals` | compute with subnormal numbers (magnitude below 2.2e-308) as IEEE 754 defines them. Without this option the processor's flush-to-zero and denormals-are-zero modes are set for the run, on every thread, so that subnormal results and operands become zero. Arithmetic with subnormal numbers is much slower than with normal numbers (about 150 times on the processor tested), and some models produce them in components that are zero in theory: the held-pitch fuel-cut example runs about twice as fast without this option, with Newton's method and with Jacobian reuse. The result files of the example decks are the same with and without it; values that are zero in theory can differ |
| `--check` | read the deck and build the model, print its size, then stop (no analyses, no files). With `-o`, the report of the model, with its picture and its parameters, is written to that folder |
| `--no-report` | do not write the report (`report.html` and `results.csv`) |
| `--gui` | open the page of the program in a window of the browser. The program answers the page on the address 127.0.0.1, which other computers cannot reach, and ends when the page is closed. Each run started there has a folder `runs/<deck>_<date>_<time>` with a copy of the deck and its results; the decks of the user are in `my_decks` |
| `--no-window` | with `--gui`: print the address of the page and open no window |
| `--version` | print the version of the program, which is also in the first line of each log file, and stop |
| `-q` | no progress output on the console (the log file is still written). Without this option the console shows the text of the log file and the progress of long analyses. A time analysis reports its time and its number of steps after each 5 percent of its steps, at most once per second and at least every 10 s. An analysis of the lateral or thermal model reports the percentage that is done, at most every half second |

Errors name the file and line of the block concerned, for example
`rotor.rdk:12: @POSITION: expected 3 values, found 2`. Errors in the deck stop the program before any file is
written.

The paths of the deck, of the files that it names and of the results folder may have spaces and letters of any
language. On Windows this requires version 1903 of Windows 10 or a later one.

## Syntax

A deck is a text in UTF-8, as are the files that the program writes. It is a sequence of blocks:

```
@KEYWORD {group} {group} ...
```

A group holds either further blocks or a list of values separated by commas. A value is a name, a file name or a
numeric expression. Spaces inside a value are part of it, so expressions may contain spaces; a value in double quotes
may contain commas. An exclamation mark starts a comment that runs to the end of the line. Keywords are written in
capitals; option words (`YES`, `REVOLUTE`, `SPARSE`, ...) may be written in any case.

```
@INCLUDE {common.rdk}
```

is replaced by the blocks of the named file (a path relative to the including file). Includes may be nested.

A file that a deck names, such as an included deck, an engine file or an airfoil table, is looked for beside the deck
first. If it is not there, the folders of the package follow: the examples (`cpp/examples`, with common models in its
folder `models`), the engine files (`gaspath/data`), the airfoil tables of the examples (`cpp/tests/data`) and the
folder of the user (`my_decks`). A copy of an example therefore runs in any folder, and a file in `my_decks` is found
by its name.

Most definitions name their objects:

```
@NODE_DEFINITION {
    @NODE_NAME {HUB} { @POSITION {0, 0, 0} }
    @NODE_NAME {TIP} { @POSITION {1.2, 0, 0} }
}
```

Names contain letters, digits, `_`, `-` and `.`. Each kind of object has its own names; `GROUND` is reserved for the
fixed ground in node lists.

### Numeric expressions

Every numeric value is an expression of numbers, parameters and the operators `+ - * / ^` (power, right-associative),
unary minus and parentheses. The comparisons `< <= > >= == <>` give 1 or 0 and have the lowest precedence (`!` cannot
be used, as it starts a comment). Functions:

| Function | Value |
|---|---|
| `sin cos tan asin acos atan sinh cosh tanh exp log log10 sqrt abs sign floor ceil` | as in C (`log` is the natural logarithm) |
| `atan2(y, x)`, `min(a, b, ...)`, `max(a, b, ...)` | as in C; `min` and `max` take any number of arguments |
| `step(t, t0)` | 1 for t > t0, else 0 |
| `ramp(t, t0, w)` | min(max((t − t0)/w, 0), 1) |
| `rampint(t, t0, w)` | integral of `ramp` up to t (a speed ramp turned into an angle) |
| `clip(x, lo, hi)` | min(max(x, lo), hi) |
| `if(c, a, b)` | a if c is not zero, else b |
| `h_free_disk(omega, r, T, p)`, `h_free_disk(omega, r, T, p, f)` | mean film coefficient on the face of a disk of radius r that turns in air, times f (1 without f) |
| `h_rotating_cylinder(omega, D, T, p)` | mean film coefficient on a cylinder of diameter D that turns in air at rest |
| `h_rim(omega, r, c, T, p)` | film coefficient on the rim of a disk of radius r under a blade row, over the length c |

The last three functions take the speed in rad/s, lengths in m, the temperature of the air in K and its pressure in
Pa, and give W/(m² K); the section on the thermal bow states their correlations.

Predefined constants are `PI`, `DEG` = PI/180 (degrees to radians) and `RPM` = PI/30 (rpm to rad/s). Numbers are read
with correct rounding, and an expression is evaluated in the order it is written with the usual precedence. An
expression written in the order of a C or C++ expression therefore gives the same floating-point result.

### Parameters

```
@PARAMETERS {
    @SPEED {6000 * RPM}
    @EI    {6.44e4}
    @KB    {1e7}
}
```

Parameters are defined in order and may use the parameters above them. Their names may not be `t`, `PI`, `DEG` or
`RPM`. The command-line option `-p` and the parameter study replace the value given in the deck. A value of `-p` is
evaluated where the deck defines the parameter, so it may use the parameters above it, and the parameters below it
take the new value. The log lists each parameter set in this way with its value. A warning names the parameters that
nothing in the deck uses, because their values have no effect on the results.

```
@INCLUDE {models/tpe331_drive_train.rdk}
@SET_PARAMETERS {
    @ALTITUDE_FT {20000}
}
```

`@SET_PARAMETERS` gives parameters of included files another value without a change of these files. The deck or one of
its included files must define the parameters. The expression is evaluated where the parameter is defined, as with
`-p`, and `-p` replaces it. The block may stand anywhere in the deck; of several values for one parameter the last one
counts.

### Time functions

Inputs that may vary in time (prescribed joint rotations, fuel flow, flight condition, reference speeds, load factors,
accessory torques) take a time function: either an expression in the variable `t` (time in s), a constant expression,
or the name of a function defined in

```
@TIME_FUNCTION_DEFINITION {
    @TIME_FUNCTION_NAME {FUEL} { @TIMES {0, 0.5, 1.0} @VALUES {0.07, 0.07, 0.02} }
    @TIME_FUNCTION_NAME {DRIVE} { @EXPRESSION {OMEGA * t + 3 * rampint(t, 0.1, 0.02)} }
}
```

| Keyword | Values |
|---|---|
| `@FUNCTION_TYPE` | `CONSTANT`, `TABLE`, `TABLE_INTEGRAL` or `EXPRESSION` (optional; implied by the keywords given) |
| `@VALUE` | constant value |
| `@EXPRESSION` | expression in `t` |
| `@TIMES`, `@VALUES` | table of increasing times and values: linear interpolation, end values held outside the range |

`TABLE_INTEGRAL` gives the integral of the table from its first time, for example a rotation angle from a speed
table. A function name may not equal a parameter name.

### Operating points

An operating point is a steady state that the program solves before it builds the model. Its quantities are parameters
of the expressions below its block, with the names `<point>_<quantity>`. Points and `@PARAMETERS` are read in the order
of the deck, so a point uses the parameters above it and the quantities of the points above it. A turboprop finds its
start in this way: the flight condition gives the air, the propeller the pitch and the torque for a thrust, and the
engine the fuel flow for that torque.

```
@FLIGHT_POINT_DEFINITION {
    @FLIGHT_POINT_NAME {CRUISE} { @ALTITUDE {7620} @EQUIVALENT_AIRSPEED {82.3} }
}
@PROPELLER_POINT_DEFINITION {
    @PROPELLER_POINT_NAME {TRIM} { @PROPELLER_NAME {PROP} @SPEED {1591 * RPM} @THRUST {2800} }
}
@ENGINE_POINT_DEFINITION {
    @ENGINE_POINT_NAME {START} {
        @ENGINE_FILE {turboprop.gpe} @SPOOL_SPEEDS {1591 * RPM * GEAR} @LIMIT {TORQUE, 1, TRIM_torque / GEAR}
        @ALTITUDES {CRUISE_altitude} @MACH_NUMBERS {CRUISE_mach_number} @CORRECTED_FUEL_FLOW_RANGE {0.03, 0.13}
    }
}
```

The name of a point has letters, digits and `_`, with no digit at its start. The log has a line on each point, and the
result file `points.csv` holds the quantities of all points. A state that does not exist is an error. A parameter study
or a trim varies parameters of `@PARAMETERS`; points that use them are solved again for every value.

**`@FLIGHT_POINT_NAME`** is a flight condition in the standard atmosphere.

| Keyword | Values | Default |
|---|---|---|
| `@ALTITUDE` | pressure altitude in m | 0 |
| `@TEMPERATURE_OFFSET` | offset from the standard temperature in K; the pressure stays that of the altitude | 0 |
| `@TRUE_AIRSPEED`, `@EQUIVALENT_AIRSPEED` or `@MACH_NUMBER` | airspeed in m/s, or the Mach number | 0 |

Its quantities are altitude, temperature_offset, pressure, temperature, density, speed_of_sound, true_airspeed,
equivalent_airspeed, mach_number and dynamic_pressure, in SI units. The equivalent airspeed is V √(ρ/1.225).

**`@ENGINE_POINT_NAME`** is a steady state of a gas-turbine engine. It takes the keywords of the analysis
`ENGINE_PERFORMANCE` for one state: one altitude and one Mach number, with one fuel flow, with limits and no
fractions, or with a balanced spool. The engine is given by its file or, in a deck of a multibody model, as an engine
model that stands above the point. Every number that the analysis writes for this state is a quantity of the point,
with the dot of a column name written as `_`, in SI units and with temperatures in kelvin.

**`@PROPELLER_POINT_NAME`** is a steady state of a propeller of the deck (`@PROPELLER_DEFINITION`, multibody models),
which may stand below the point.

| Keyword | Values | Default |
|---|---|---|
| `@PROPELLER_NAME` | propeller | *required* |
| `@SPEED` | its speed of rotation, positive for both senses of rotation | *required* |
| `@PITCH`, `@THRUST`, `@TORQUE` or `@POWER` | pitch, or the quantity for which the pitch is found | one is *required* |
| `@FLIGHT_SPEED` | speed of the propeller along its axis in air at rest, in place of the air velocity of the propeller | |
| `@PITCH_RANGE` | lower and upper limit of the pitch that is searched | −90°, 90° |

Its quantities are pitch, speed, flight_speed, thrust, torque, power, induced_velocity, advance_ratio V/(nD),
thrust_coefficient T/(ρn²D⁴), power_coefficient P/(ρn³D⁵) and efficiency TV/P, with n the revolutions per unit time
and D the diameter.

The propeller of the deck is built alone, without the wakes of other lines, in a frame that turns with it and solved
by a static analysis in axial flow; an air velocity that is not along the axis is refused. The pitch for a thrust, a
torque or a power is searched from the pitch at which the section at 0.75 R has no angle of attack without induced
velocity, first in steps of 2° until the quantity passes its target and then by the secant method inside the last
step. It is the solution nearest to that start on the side of the target; a propeller past its largest thrust is not
searched. The static analysis of the deck at the pitch found has the thrust of the target to roundoff. In a time
analysis in the inertial frame the thrust of the turning propeller differs from it by the error of the time step,
which for the propeller of `t_propeller` is −6.3e-4 of the thrust with steps of 4° of rotation and −1.6e-4 with 2°.

### Information, results and graphs

Three blocks describe a deck to its user. They do not change the model or the result files.

```
@INFORMATION {
    @TITLE {"Shaft with a disk"} @TITLE_KO {"원판이 달린 축"}
    @DESCRIPTION {"The analyses give the whirl frequencies against the speed"
                  "and the vibration from the unbalance."}
    @RUN_TIME {5} @THREADS {1}
    @INPUT {SHAFT_D} { @LABEL {"Diameter of the shaft"} @UNIT {"mm"} }
}
@RESULT_DEFINITION {
    @RESULT_NAME {FORCE} {
        @FILE_NAME {UNBALANCE} @COLUMN {F:BEARING_1.major} @VALUE {MAXIMUM} @UNIT {"N"}
        @LABEL {"Largest force of bearing 1"}
    }
}
@GRAPH_DEFINITION {
    @GRAPH_NAME {FORCES} {
        @FILE_NAME {UNBALANCE} @TITLE {"Forces of the bearings"}
        @X {speed} @X_SCALE {1 / RPM} @X_LABEL {"Speed [rpm]"} @Y_LABEL {"Force [N]"}
        @CURVE {F:BEARING_1.major} { @LABEL {"Bearing 1"} }
        @CURVE {F:BEARING_2.major} { @LABEL {"Bearing 2"} }
    }
}
```

Texts stand in quotes. A text may consist of several quoted parts, which are joined with a space. A keyword with the
ending of a language, such as `@TITLE_KO` and `@LABEL_KO`, gives the text in that language, and the page and the report
show it if the user has chosen the language.

| Keyword of `@INFORMATION` | Values | Default |
|---|---|---|
| `@TITLE`, `@DESCRIPTION` | texts at the top of the page and of the report | the name of the deck |
| `@RUN_TIME` | approximate duration of a run in s, shown before and during a run | |
| `@THREADS` | number of threads with which the page starts the deck | 1 |
| `@INPUT` | parameter of the deck that has a field on the page (repeatable), then optionally `{ @LABEL {text} @UNIT {text} }` | all parameters of the deck |

A `@RESULT_NAME` is one number of a result file. The report shows it at the top, and `results.csv` lists all of them.
A result with a `@REFERENCE`, for example a published or measured value, stands in a table with this value, the
difference and the source.

| Keyword of `@RESULT_NAME` | Values | Default |
|---|---|---|
| `@FILE_NAME` | result file without `.csv`, such as the name of the analysis | *required* |
| `@COLUMN` | column of the file | *required* |
| `@VALUE` | `LAST`, `FIRST`, `MAXIMUM`, `MINIMUM`, `MEAN`, or `AMPLITUDE` (half of the difference between the largest and the smallest value) | `LAST` |
| `@RANGE` | two values: only rows whose first column lies between them | all rows |
| `@LAST_PART` | a length: only rows in this last part of the first column, for example the last revolution | all rows |
| `@REACHED` | a value of the column, in the unit of the column. The result is then the time (the value of the first column) at which the column first reaches this value, linear between two rows (instead of `@VALUE`) | |
| `@ROW` | the value of this row, counted from 1 (instead of `@VALUE`, `@REACHED`, `@RANGE` and `@LAST_PART`) | |
| `@STUDY_VALUE` | with a parameter study: the value of its parameter for which the result is given | a result for each value |
| `@SCALE` | factor of the value, from the unit of the column to that of the result | 1 |
| `@UNIT`, `@LABEL` | texts | none |
| `@REFERENCE` | value to compare with, in the unit of the result | none |
| `@SOURCE` | text: where the value to compare with comes from | none |

`@REACHED` gives, for example, the time that a machine needs to reach a speed of 2,450 rpm:
`@FILE_NAME {START} @COLUMN {FAN.w1} @REACHED {2450 * RPM} @UNIT {"s"}`. If the column never reaches the value, there is
no result, and a warning gives the range of the column.

The columns are in m, kg, s, N, Pa and rad, with speeds in rad/s: a result in rpm needs `@SCALE {1 / RPM} @UNIT {"rpm"}`
and one in micrometers `@SCALE {1e6} @UNIT {"um"}`. A warning gives the right factor if `@UNIT` is another unit of the
quantity and `@SCALE` is missing or differs by the factor of a unit. Other factors, such as a gear ratio, are taken as
they are.

The largest or the smallest value of a time analysis can belong to its start. If such a value lies in the first tenth
of the time and the last fifth of the time has another one, a warning names both: `@LAST_PART` takes the state after the
start, and `@RANGE` with the whole time says that the start is meant.

A `@GRAPH_NAME` draws columns of a result file against another of its columns. A deck without graphs of its own gets
graphs that the program chooses for each analysis. The Campbell diagram and the table of the critical speeds are shown
in both cases, and the part "All outputs by analysis" at the end of the report has the graphs of all outputs.

| Keyword of `@GRAPH_NAME` | Values | Default |
|---|---|---|
| `@FILE_NAME` | result file | *required* |
| `@CURVE` | column of the curve (repeatable), then optionally `{ @LABEL {text} @SCALE {factor} @FILE_NAME {other file} @POINTS { ... } }`. A curve of another file is drawn against the column of the same name in that file | at least one |
| `@POINTS` | in a `@CURVE`, repeatable: `{ @X {values} @Y {values} @LABEL {text} }`, published or measured points in the units of the axes, drawn as dots in the color of the curve | none |
| `@X`, `@X_SCALE` | column of the horizontal axis and its factor | the first column, 1 |
| `@Y_SCALE` | factor of all curves that have no factor of their own | 1 |
| `@TITLE`, `@X_LABEL`, `@Y_LABEL` | texts | the names of the graph and of the column |
| `@LOGARITHMIC` | `X`, `Y` or `BOTH` | linear axes |
| `@X_RANGE`, `@Y_RANGE` | the two ends of an axis | the range of the values |

With a parameter study a result has one value for each value of the parameter. The report shows these values in a table
and in graphs against the parameter. They are taken from the rows of one value of the parameter, so `@RANGE`,
`@LAST_PART` and `@ROW` refer to these rows, and the first column is that behind the parameter, for example the speed
or the time. `@STUDY_VALUE` gives the result for one value of the parameter alone. The numbers of these blocks, for
example a `@SCALE` or a `@REFERENCE`, are computed with the parameters of each value; after a trim, with the trimmed
parameters. A graph has one curve for each value of the parameter. If a file has one row for each value, for example
that of a static analysis, a graph without `@X` is drawn against the parameter, and `@X` with the name of the parameter
does the same with a factor and a label.

A result or a graph whose file or column does not exist does not stop the run; the report names it in its notes.

## Units, frames and the order of the model

The program uses no unit system of its own: any consistent set may be used (SI in the examples, with angles in rad,
speeds in rad/s and moments of inertia in kg·m²).

Positions, axes, loads and gravity are given in the axes of the analysis frame. This frame is inertial unless
`@ENVIRONMENT` gives it a constant velocity or angular velocity; a rotor is then solved in a frame that turns with it.
Node frames start parallel to the analysis frame and turn with the nodes.

Objects are created in a fixed order of kinds: parameters and operating points, time functions, environment, materials,
sections, nodes, beams and the blades of propellers (in the order of their blocks, as all create nodes), node loads,
rigid bodies, springs, rotary loads, joints, the root joints of propellers, gear meshes, governors, engines, airfoils,
rotors, the airloads of propellers and wings, each kind in the order of its blocks. The unknowns are numbered in this
order.

## Model definition

A keyword marked *required* must be given; the others have the default shown.

### `@ENVIRONMENT`

| Keyword | Values | Default |
|---|---|---|
| `@GRAVITY` | gravity vector (scaled by the load factor) | 0, 0, 0 |
| `@FRAME_VELOCITY` | velocity of the analysis frame | 0, 0, 0 |
| `@FRAME_ANGULAR_VELOCITY` | angular velocity of the analysis frame | 0, 0, 0 |
| `@RIGID_BODY_MOMENTA` | `SPATIAL` (momenta in analysis-frame axes) or `BODY` (in body axes) | `SPATIAL` |

### `@SECTION_DEFINITION`, `@SECTION_NAME`

Beam cross sections. The section axes are 1 along the beam, 2 and 3 in the section plane (see `@ORIENTATION`).

A solid or hollow circular section and a solid rectangular section of one material need their dimensions alone:

```
@MATERIAL_DEFINITION {
    @MATERIAL_NAME {STEEL} { @YOUNG_MODULUS {2.06e11} @POISSON_RATIO {0.3} @DENSITY {7850} }
}
@SECTION_DEFINITION {
    @SECTION_NAME {TUBE}  { @MATERIAL_NAME {STEEL} @OUTER_DIAMETER {0.05} @INNER_DIAMETER {0.03} }
    @SECTION_NAME {STRIP} { @MATERIAL_NAME {STEEL} @WIDTH {0.1} @HEIGHT {0.01} }
}
```

| Keyword of a circle or a rectangle | Values | Default |
|---|---|---|
| `@MATERIAL_NAME` | material of `@MATERIAL_DEFINITION`, whose keywords are given in the section on the lateral model | *required* |
| `@OUTER_DIAMETER`, `@INNER_DIAMETER` | Do and Di; A = π (Do² − Di²) / 4, I = π (Do⁴ − Di⁴) / 64 | *required* for a circle, 0 |
| `@WIDTH`, `@HEIGHT` | b along axis 2 and h along axis 3; A = b h, I₂ = b h³ / 12 (bending about axis 2), I₃ = h b³ / 12 | *required* for a rectangle |
| `@SHEAR_COEFFICIENT` | κ, or `COWPER`: the value of Cowper (1966) for the hollow circle or the rectangle, 10 (1 + ν) / (12 + 11 ν) | `COWPER` |
| `@STRUCTURAL_DAMPING` | damping time μ in seconds | 0 |

Its stiffnesses are EA, κGA, GJ, EI₂ and EI₃, and its mass per length and moments of inertia are ρA, ρI₂ and ρI₃. The
torsion constant J is 2I for a circle and that of Saint-Venant for a rectangle. For a beam along x with the default
`@ORIENTATION`, the width lies along y and the height along z. Every other section is given by its stiffness and its
mass:

| Keyword | Values |
|---|---|
| `@AXIAL_STIFFNESS` | EA |
| `@SHEAR_STIFFNESS` | GA₂, GA₃ |
| `@TORSIONAL_STIFFNESS` | GJ |
| `@BENDING_STIFFNESS` | EI₂, EI₃: bending about axis 2 and about axis 3 |
| `@MASS_PER_LENGTH` | m |
| `@MASS_MOMENTS_OF_INERTIA` | i₂₂, i₃₃ per unit length (the polar value is i₂₂ + i₃₃) |
| `@STIFFNESS_MATRIX` | 6 × 6 stiffness, [F; M] = K [γ; κ]: 36 values row by row, or the 21 values of the upper triangle |
| `@MASS_MATRIX` | 6 × 6 mass per length, [P; H] = M [V; Ω]: 36 or 21 values |
| `@STRUCTURAL_DAMPING` | damping time μ in seconds (default 0) |

Give either `@STIFFNESS_MATRIX` or the four diagonal stiffness keywords, and either `@MASS_MATRIX` or
`@MASS_PER_LENGTH` with `@MASS_MOMENTS_OF_INERTIA`. The element uses the inverse of both matrices, so every stiffness,
the mass per length and both moments of inertia are positive: for a thin section m h²/12 with its thickness h.

With `@STRUCTURAL_DAMPING` the section forces are [F; M] = K ([γ; κ] + μ [γ′; κ′]), with the rates of the strain
components in the section axes: a viscous damping proportional to the stiffness. A beam at rest has the damping
matrix μ times its stiffness matrix, so a mode of the undamped frequency ω whose strain energy lies in such beams has
the eigenvalues of s² + μ ω² s + ω² = 0, a damping ratio of μ ω / 2. A rigid motion strains nothing and is not
damped. In a shaft that spins about its axis this is the damping of the turning material. A whirl at the speed and
in the direction of the spin is a deflection at rest in the shaft and is not damped. A whirl that turns faster than
the shaft, or against it, is damped, and a forward whirl that turns slower than the shaft is driven. Above a forward
critical speed a rotor is therefore stable only if the damping of its bearings and supports outweighs that of the
shaft (`@STEADY_SPIN` of the analysis `MODES` gives the eigenvalues).

At the start of a time analysis the rates of the section forces are zero, which is exact for a start from rest, from a
static solution or from a rigid motion of each connected part.

### `@NODE_DEFINITION`, `@NODE_NAME`

| Keyword | Values | Default |
|---|---|---|
| `@POSITION` | initial position | *required* |
| `@FIXED` | `YES`: all six motions of the node are suppressed | `NO` |

A node belongs to a beam or holds a rigid body, a spring or a joint. A node with none of them has no equations of its
own and is refused.

### `@BEAM_DEFINITION`, `@BEAM_NAME`

A straight geometrically exact beam (mixed formulation) between two existing nodes, divided into equal elements. The
deck `examples/basic_static_load.rdk` is a short complete example with loads, supports and reactions, and
`examples/basic_rotating_blade.rdk` one with modes at several speeds.

| Keyword | Values | Default |
|---|---|---|
| `@NODES` | end nodes | *required* |
| `@NUMBER_OF_ELEMENTS` | number of elements | *required* |
| `@SECTION_NAME` | section of the whole beam | *required* unless `@SECTIONS` is given |
| `@SECTIONS` | sections along the beam, as pairs of a position η and a section name (instead of `@SECTION_NAME`) | |
| `@TWIST` | structural twist along the beam, as pairs of a position η and an angle | 0 |
| `@ORIENTATION` | a vector in the plane of section axes 1 and 2 (it sets axis 2) | 0, 1, 0 |
| `@MOMENTA` | `SECTION` or `SPATIAL`: the axes of the unknown momenta of the elements (below) | `SECTION` |

The beam creates its interior nodes. All its nodes can be referred to as `BEAM:k`, k = 0 (first end) to n (second
end), for example `SHAFT:12`.

The position η runs from 0 at the first node to 1 at the second node. Every element has constant properties and a
constant twist, the values of the two tables at its middle. With `@SECTIONS` the stiffness and mass matrices and the
damping time are interpolated linearly between the positions of the table and held outside it. The positions must not
decrease; a position given twice is a step, and the section given second applies from that position on. `@TWIST`
turns the section axes 2 and 3 of each element about axis 1, positive from axis 2 toward axis 3, by the angle
interpolated linearly in its table (positions increasing, the angle held outside the table). The section properties
are then those in the twisted axes:

    @BEAM_NAME {BLADE} { @NODES {ROOT, TIP} @NUMBER_OF_ELEMENTS {16}
        @SECTIONS {0, S_ROOT, 0.25, S_ROOT, 0.25, S_MID, 1, S_TIP} @TWIST {0, 30 * DEG, 1, 5 * DEG} }

The error of the constant properties of the elements decreases with the square of the element length. The tip
deflection of a cantilever whose stiffness decreases linearly to 0.4 of its root value is too small by 2.3e-3, 5.7e-4
and 1.4e-4 of the exact value with 8, 16 and 32 elements. For a cantilever twisted by 90° from root to tip, with
bending stiffnesses in the ratio 4 to 9, the tip deflection along the tip force is too small by 3.1e-3, 7.8e-4 and
2.0e-4, and the deflection across the force too large by 1.1e-2, 2.7e-3 and 6.8e-4.

**Momenta.** The unknown momenta of an element are components in its section frame (`SECTION`) or in the axes of
the analysis frame (`SPATIAL`). In the section frame the momentum of a velocity across the axis of a spinning part
turns at the spin speed. A moving analysis frame (`@FRAME_VELOCITY`, `@FRAME_ANGULAR_VELOCITY`) gives every part
such a velocity, and the time integration then adds a constant force across the spin axis and the velocity. Its size
is c m V Ω (Ω Δt)² for the mass m, the velocity V across the axis, the spin speed Ω and the time step Δt, with
c = |1/24 + B/2| and B = α_m (1 − α_m) − α_f (1 − α_f) − γ (1 − γ) from the constants of the time integration:
c = 0.099 at the default spectral radius 0.6 and 0.084 at 0.9. In the axes of the analysis frame the momenta of a
shaft that is symmetric about its spin axis do not vary with the spin angle, and the velocity of the frame adds no
force. The two forms have the same eigenvalues, and their responses approach each other with the square of the time
step. A steel shaft of 2.2 kg on two bearings at 1,000 rad/s, with 90 steps per turn in a frame that moves at 5 m/s
across the axis, shows 5.36 N of this force with `SECTION`, a quarter of its weight, and less than 1e-12 N with
`SPATIAL`.
Airloads read the velocities of an element from its momenta in the section frame, so a beam of a blade or of a wing
is refused with `SPATIAL`.

### `@NODE_LOAD_DEFINITION`, `@NODE_LOAD_NAME`

Dead loads in analysis-frame axes, scaled by the load factor. Several loads on one node add up.

| Keyword | Values |
|---|---|
| `@NODE_NAME` | node (*required*) |
| `@FORCE` | force vector |
| `@MOMENT` | moment vector |

### `@RIGID_BODY_DEFINITION`, `@RIGID_BODY_NAME`

A rigid body on a node, with its joints and sensors in the short complete example `examples/basic_mechanism.rdk`.

| Keyword | Values | Default |
|---|---|---|
| `@NODE_NAME` | node of the body | *required* |
| `@MASS` | mass | *required* |
| `@MASS_CENTER` | position of the mass center relative to the node | 0, 0, 0 |
| `@INERTIA` | inertia tensor about the mass center: Jxx, Jyy, Jzz [, Jxy, Jxz, Jyz]; the off-diagonal values are tensor elements (minus the products of inertia); 0, 0, 0 for a point mass | *required* |

Several bodies may share a node.

### `@SPRING_DEFINITION`, `@SPRING_NAME`

Linear spring and damper between two nodes or between the ground and a node, with an optional law of a squeeze film
or of a contact.

| Keyword | Values | Default |
|---|---|---|
| `@NODES` | node a (or `GROUND`), node b | *required* |
| `@STIFFNESS` | 6 diagonal values, or 21 or 36 values of the 6 × 6 matrix (translations, then rotations) | zero |
| `@DAMPING` | as `@STIFFNESS` | zero |
| `@AXES` | three spring axes, 9 values (axis 1, axis 2, axis 3), turning with node a | analysis-frame axes |
| `@STATIONARY` | ground springs only: `YES` makes the translational damping act on the inertial velocity of node b | `NO` |
| `@FREE_ROTATION` | `YES`: the relative rotation of the nodes about spring axis 1 is free. The stiffness and the damping take no entries for that rotation; their entries for the rotations about the axes 2 and 3 act on the tilt of node b relative to node a | `NO` |
| `@NONLINEAR_LAW` | `{ @LAW_TYPE {SQUEEZE_FILM} ... }` or `{ @LAW_TYPE {CONTACT} ... }`: a force law in the plane of the spring axes 2 and 3 (below) | none |

`@STATIONARY` models a bearing fixed in inertial space for a shaft solved in a turning frame. The model stays
time-invariant only for an isotropic bearing on the axis of the frame rotation. A stationary spring with free
rotation takes translational coefficients only, and a stationary spring takes no law.

A spring measures the relative rotation of its nodes up to half a turn. A bearing between a casing and a shaft that
spins in the analysis frame therefore needs `@FREE_ROTATION {YES}` with spring axis 1 along the shaft; the rotation
about that axis is then never evaluated. The tilt is measured by the direction of axis 1 of node b: with its
components t in the spring axes of node a, the tilt angles are φ2 = −t3 and φ3 = t2, which are the rotations about
the axes 2 and 3 to first order. The `DEFORMATION` sensor gives these angles with φ1 = 0, and zero rotations for a
spring without entries for the tilt. The whirl eigenvalues of such a rotor are obtained with `@STEADY_SPIN {YES}` of
the analysis `MODES`.

The deformations of a spring and their rates are those seen in the axes of node a. A damper whose node a turns is
therefore a damper in turning axes, like the internal damping of a rotor: it damps a backward whirl and a forward
whirl that is faster than the spin of node a, and it drives a forward whirl that is slower. For a mass of 1 kg on a
spring of 1e4 N/m to the ground and on a damper of 2 N s/m to a sleeve that turns at 300 rad/s, the forward whirl at
100 rad/s grows at 2.0 1/s and the backward whirl decays at 4.0 1/s, in the eigenvalues and in time. The casing or
the ground is therefore node a of a bearing, and the rotor is node b.

**Nonlinear law.** `@NONLINEAR_LAW` adds the force of a squeeze-film damper or of a contact with a clearance to that
of the stiffness and the damping:

```
@SPRING_NAME {DAMPER} {
    @NODES {CASING, HOUSING} @STIFFNESS {1e9, 4e6, 4e6, 1e6, 1e4, 1e4}
    @NONLINEAR_LAW { @LAW_TYPE {SQUEEZE_FILM} @CLEARANCE {1.2e-4} @RADIUS {0.03} @LENGTH {0.012} @VISCOSITY {0.02} }
}
```

Node b is the journal and node a the housing. The law acts on the deformations d2 and d3 and on their rates; its
force acts on node b and the opposite force on node a. The laws and their keywords are those of the links of the
lateral model (`@LINK_DEFINITION` below): a squeeze film takes `@CLEARANCE`, `@RADIUS`, `@LENGTH`, `@VISCOSITY`,
`@ECCENTRICITY_LIMIT`, `@LIMIT_WIDTH`, `@VELOCITY_SMOOTHING` and the four keywords of its contact with the bore, and
a contact takes `@CLEARANCE`, `@CONTACT_STIFFNESS`, `@CONTACT_DAMPING`, `@PENETRATION_SMOOTHING`, `@FORCE_SMOOTHING`,
`@FRICTION`, `@SURFACE_RADIUS` and `@FRICTION_VELOCITY`, with the defaults given there. `@CENTER {c2, c3}` is the
position of the center of the bore in the coordinates (d2, d3). The keywords `@LINEAR_PART`, `@LENGTH_SCALE` and
`@SURFACE_SPEED_RATIO`, the center `STATIC` and the law `LINEAR` belong to the lateral model alone: the linear part
of a spring is its `@STIFFNESS` and `@DAMPING`. The surface of a contact with friction is on node b at the distance
`@SURFACE_RADIUS` from spring axis 1. Its speed is that radius times the angular velocity of node b relative to node
a about the axis, and the moment of the friction force about the axis acts on node b and the opposite on node a.

### `@ROTARY_LOAD_DEFINITION`, `@ROTARY_LOAD_NAME`

Torque T = T₀(t) − (c₁ Ω + c₂ Ω |Ω|) about an axis on node b, with the reaction on node a; Ω is the angular velocity of
node b relative to node a about the axis. The speed-dependent part is that of a dynamometer, a propeller absorption
curve or a viscous drag, and T₀ a drive or a load that is given against time. The deck
`examples/basic_drive_start.rdk` is a short complete example.

| Keyword | Values |
|---|---|
| `@NODES` | node a (or `GROUND`), node b (*required*) |
| `@AXIS` | axis, turning with node a (*required*) |
| `@LINEAR_COEFFICIENT` | c₁ |
| `@QUADRATIC_COEFFICIENT` | c₂ |
| `@TORQUE` | time function: the torque T₀, positive about the axis, scaled by the load factor |

At least one of the three is required.

### `@JOINT_DEFINITION`, `@JOINT_NAME`

| Keyword | Values | Default |
|---|---|---|
| `@JOINT_TYPE` | `CLAMP` (no relative motion), `SPHERICAL` (relative rotation free) or `REVOLUTE` (rotation about the axis free) | *required* |
| `@NODES` | node a (or `GROUND`), node b; the joint acts at node b | *required* |
| `@AXIS` | revolute axis, turning with node a | *required* for `REVOLUTE` |
| `@PRESCRIBED_ROTATION` | time function: the relative rotation angle about the axis | free |
| `@ROTATION_GOVERNOR` | governor whose output is added to the relative rotation angle of a `REVOLUTE` joint | none |
| `@RELEASE_TIME` | time from which a joint with `@PRESCRIBED_ROTATION` (and no governor) turns freely about its axis | never |

A support that lets a beam move along its axis is no joint but a spring without a stiffness in this direction (sensor
`FORCE`). Beams follow large deflections: a beam that joints hold along its axis at both ends is under tension when it
bends, and its deflection and reactions differ from those of a beam on simple supports.

The point of a joint is the initial position of node b: the parts on node b turn about this point, and a mass on node b
itself does not swing. For a pendulum or a lever, node b therefore stands at the hinge, and the mass lies at its
distance from it, by the `@MASS_CENTER` of the rigid body on node b or on a further node that a beam or a `CLAMP` joint
connects with node b. Node b may stand at any place; if it is not that of node a, the joint moves with node a as if a
rigid arm connected them.

A prescribed rotation holds its speed against every load. A torque on such a node does not change its speed, and its
inertia has no effect on a gear mesh. The log names such a shaft, with a warning if no `REACTION` sensor of the joint
reads the torque of the drive. A shaft that a given torque drives needs a joint without `@PRESCRIBED_ROTATION`, a
`@ROTARY_LOAD` for the torque and an initial motion for the speed.

The rotation angle of a `REVOLUTE` joint is measured from the initial configuration. With `@ROTATION_GOVERNOR` the
angle is the prescribed rotation, if one is given, plus the output of the governor within its output limits. The
joint turns the structure on node b, for example a blade on its pitch bearing, with its inertia and its structural
couplings, and the reaction moment about the axis is the torque of the actuator. `@PITCH_GOVERNOR` of a rotor, by
contrast, turns the aerodynamic sections only. A time analysis that starts from the initial conditions needs an
angle of zero at its start: a governor with the initial output y₀ is combined with `@PRESCRIBED_ROTATION {-y₀}` and
a model built at the pitch y₀. When the output of the governor has a rate at the start, the driven structure needs
an initial motion with the same rate; otherwise the reactions of the joint oscillate over the first steps.

With `@RELEASE_TIME` the joint drives the rotation up to that time and is a free `REVOLUTE` joint afterwards, with
no moment about its axis. A propeller can thus be turned up to its speed by the joint and then be driven by an
engine that starts at the same time (`@START_TIME` of the engine). The joint is released in the first time step
whose equations of motion are written at or after the release time; they are written at the generalized-α point
t_n + α_f Δt of the step, so the release time is resolved to within one time step.

### `@GEAR_DEFINITION`, `@GEAR_NAME`

Spur or helical mesh between the rigid gear bodies of two nodes with parallel axes. The center distance and the
operating pressure angle are taken from the node positions. The normal force is F = k(θ)(δ − e(θ)) + c δ′ along the
line of action, where θ is the mesh angle (z₁ times the rotation of gear 1 relative to the center line, plus the mesh
phase), δ the deflection along the tooth normal and e the static transmission error. Short complete examples are
`examples/basic_gear_mesh.rdk` for the tooth force of a turning pair, `examples/geared_shafts.rdk` for a drive train and
`examples/basic_planetary_gear.rdk` for a planetary stage.

The sensor `MESH` gives the normal force F (`force`) and its axial component on gear 2, F sin β_b (`axial_force`), where
β_b is the base helix angle. The transverse component F cos β_b acts along the line of action, which is tangent to both
base circles. The torque on gear i is therefore F cos β_b r_bi, and the pressure angle does not enter it. On the shafts
the transverse component divides into the tangential force F cos β_b cos α and the radial force F cos β_b sin α, where
α is the operating pressure angle.

| Keyword | Values | Default |
|---|---|---|
| `@NODES` | node of gear 1, node of gear 2 | *required* |
| `@BASE_RADII` | r_b1, r_b2 | *required* |
| `@NUMBER_OF_TEETH` | z₁, z₂ (z₁ sets the mesh frequency) | 1, 0 |
| `@INTERNAL` | `YES`: gear 2 is an internal (ring) gear with gear 1 inside it | `NO` |
| `@PRESSURE_ANGLE` | expected operating pressure angle; a warning is given if the geometry differs, with the distance of the axes that fits | from the geometry |
| `@BASE_HELIX_ANGLE` | base helix angle | 0 |
| `@HELIX_HAND` | 1 or −1: sign of the axial component of the tooth normal | 1 |
| `@FLANK` | 1 if the transmitted load gives positive deflection (gear 1 drives in the positive sense of its axis), −1 otherwise; not used with backlash | 1 |
| `@MESH_STIFFNESS` | mean stiffness k_m; with `@STIFFNESS_COSINE_COEFFICIENTS` and `@STIFFNESS_SINE_COEFFICIENTS` (relative harmonics a_n, b_n): k = k_m (1 + Σ a_n cos nθ + b_n sin nθ) | one of the three stiffness forms is *required* |
| `@CONTACT_RATIO` | ε_α, single-pair stiffness k_t, number of harmonics: the single/double-contact wave of a spur pair | |
| `@STIFFNESS_TABLE_ANGLES`, `@STIFFNESS_TABLE_VALUES` | periodic table k(θ) on [0, 2π), linear interpolation | |
| `@MESH_PHASE` | θ₀ | 0 |
| `@MESH_DAMPING` | c | 0 |
| `@TRANSMISSION_ERROR` | mean static transmission error e₀; with `@TRANSMISSION_ERROR_COSINE_COEFFICIENTS` and `@TRANSMISSION_ERROR_SINE_COEFFICIENTS` (lengths g_n, h_n, not relative to e₀): e = e₀ + Σ g_n cos nθ + h_n sin nθ | 0 |
| `@BACKLASH` | backlash along the tooth normal (contact on either flank, separation between) | none |
| `@BACKLASH_MODEL` | `PIECEWISE` or `SMOOTH` (contact law rounded over `@SMOOTHING_WIDTH`) | `PIECEWISE` |
| `@AXIS_1`, `@AXIS_2` | gear axes in the node frames | 1, 0, 0 |

A planetary set is built from its meshes: sun–planet and planet–ring meshes, the planets on revolute joints of the
carrier node (test deck `tests/decks/planetary.rdk`). The mesh angle is measured from the center line, so the meshes of
a planet orbiting with the carrier have the mesh frequency relative to the carrier.

### `@GOVERNOR_DEFINITION`, `@GOVERNOR_NAME`

Speed governor: a PI(D) law on the speed error drives a first-order actuator with optional limits. The governor applies
no load; its output is used as the fuel flow of an engine (`@FUEL_GOVERNOR`), as the collective pitch of a rotor
(`@PITCH_GOVERNOR`) or as the rotation angle of a revolute joint (`@ROTATION_GOVERNOR`).

    Ω = a·(ω_S − ω_R),   e = s (Ω − Ω_ref),   x_I′ = e,
    u = offset + k_p e + k_i x_I + k_d (e − x_D)/τ_d,   x_D′ = (e − x_D)/τ_d,
    y′ = (sat(u) − y)/τ

| Keyword | Values | Default |
|---|---|---|
| `@SPEED_NODE` | node S whose speed is governed | *required* |
| `@REFERENCE_NODE` | node R: the speed is measured relative to it, about an axis turning with it | ground |
| `@AXIS` | speed axis a | 1, 0, 0 |
| `@SENSE` | `DIRECT` (s = 1, e.g. propeller pitch) or `REVERSE` (s = −1, e.g. fuel flow) | `DIRECT` |
| `@PROPORTIONAL_GAIN`, `@INTEGRAL_GAIN`, `@DERIVATIVE_GAIN` | k_p, k_i, k_d | 0 |
| `@DERIVATIVE_FILTER_TIME` | τ_d | 0.01 |
| `@OFFSET` | output at zero error | 0 |
| `@ACTUATOR_TIME_CONSTANT` | τ > 0 | *required* |
| `@LIMITS` | lower, upper limit | none |
| `@LIMITS_ON` | `COMMAND` (on u, before the actuator) or `OUTPUT` (on y) | `COMMAND` |
| `@RATE_LIMIT` | largest actuator rate \|y′\| | none |
| `@ANTI_WINDUP` | `YES`: the integral is held while the command is limited | `NO` |
| `@INITIAL_INTEGRAL` | x_I at the start | 0 |
| `@INITIAL_OUTPUT` | y at the start | offset + k_i × initial integral, within the limits on the command |
| `@REFERENCE_SPEED` | time function Ω_ref | *required* |

### `@ENGINE_MODEL_DEFINITION`, `@ENGINE_MODEL_NAME`

Engine model: a gas-turbine engine described in the deck by its components, with compressor and turbine maps that
give the corrected flow and the isentropic efficiency. An engine (`@ENGINE_DEFINITION`) and the engine analyses
(`ENGINE_FILE`, `ENGINE_PERFORMANCE`) use an engine model by its name. An engine model adds nothing to the multibody
model. The deck `examples/basic_engine_performance.rdk` is a short complete example with an engine of the examples.

```
@ENGINE_MODEL_DEFINITION {
    @ENGINE_MODEL_NAME {TURBOSHAFT} {
        @SPOOL_NAME {GG} { @REFERENCE_SPEED {40000 * RPM} @INERTIA {0.05} }
        @SPOOL_NAME {PT} { @REFERENCE_SPEED {20000 * RPM} @INERTIA {0.08} @OFFTAKE_POWER {30e3} }
        @COMPONENT_NAME {INL} { @COMPONENT_TYPE {INLET} }
        @COMPONENT_NAME {CMP} {
            @COMPONENT_TYPE {COMPRESSOR} @SPOOL {GG} @SPEED_SCALE {400 * RPM}
            @SPEED_LINE {90}  { @FLOW {3.3, 3.5, 3.6} @PRESSURE_RATIO {7.6, 6.9, 5.6} @EFFICIENCY {0.80, 0.83, 0.79} }
            @SPEED_LINE {100} { @FLOW {3.9, 4.1, 4.2} @PRESSURE_RATIO {9.4, 8.5, 6.9} @EFFICIENCY {0.79, 0.82, 0.78} }
        }
        @COMPONENT_NAME {BRN} { @COMPONENT_TYPE {BURNER} @PRESSURE_LOSS {0.04} @EFFICIENCY {0.99} }
        @COMPONENT_NAME {GGT} {
            @COMPONENT_TYPE {TURBINE} @SPOOL {GG} @EXPANSION_RATIOS {1.5, 2.5, 4}
            @SPEED_LINE {1500} { @FLOW {0.95, 1.12, 1.17} @EFFICIENCY {0.80, 0.86, 0.84} }
            @SPEED_LINE {2100} { @FLOW {0.94, 1.11, 1.16} @EFFICIENCY {0.74, 0.85, 0.87} }
        }
        @COMPONENT_NAME {PT}  { @COMPONENT_TYPE {TURBINE} @SPOOL {PT} ... }
        @COMPONENT_NAME {NOZ} { @COMPONENT_TYPE {NOZZLE} @AREA {0.05} }
    }
}
```

The spools and the components are given in the order of the deck, the components in flow order: an inlet and ducts,
compressors, a burner, turbines and one convergent nozzle at the end. Only an inlet and ducts may stand ahead of the
first compressor. Every compressor and turbine belongs to one spool, in any combination: a single shaft, a gas
generator with a free power turbine, or two spools.

| Spool keyword | Values | Default |
|---|---|---|
| `@REFERENCE_SPEED` | speed from which a free spool starts in `ENGINE_PERFORMANCE` | *required* |
| `@INERTIA` | polar moment of inertia, written to the engine file (the engine element takes the inertia of a spool from its own spool block or from the body on its node) | 0 |
| `@OFFTAKE_TORQUE` | constant torque taken from the spool (accessories, gear losses) | 0 |
| `@OFFTAKE_POWER` | instead: a power. `ENGINE_PERFORMANCE` takes it at the speed of each steady state; the engine element and an engine file have the constant torque power/reference speed | |
| `@OFFTAKE_SPEED` | with `@OFFTAKE_POWER`: speed at which the power is given. Every analysis then has the constant torque power/speed | |

| `@COMPONENT_TYPE` | Component | Keywords (default) |
|---|---|---|
| `INLET` | ram pressure rise of the flight Mach number | `@RAM_RECOVERY` (1): recovered part of the rise |
| `DUCT` | loss of total pressure | `@PRESSURE_LOSS` (0): lost fraction of the total pressure |
| `COMPRESSOR`, `TURBINE` | map on a spool | `@SPOOL` and the map keywords below |
| `BURNER` | heat release of the fuel flow | `@PRESSURE_LOSS` (0), `@EFFICIENCY` (1), `@HEATING_VALUE` (42.8e6 J/kg), `@REFERENCE_TEMPERATURE` (298.15 K) |
| `NOZZLE` | convergent nozzle to the ambient pressure | `@AREA` (*required*), `@DISCHARGE_COEFFICIENT` (1), `@VELOCITY_COEFFICIENT` (1) |

A compressor map consists of lines of constant corrected speed, `@SPEED_LINE {speed} { ... }`. Each line gives the
corrected flow (`@FLOW`), the total pressure ratio (`@PRESSURE_RATIO`) and the isentropic efficiency (`@EFFICIENCY`)
at the same number of points, ordered from the surge end to the choke end. A turbine map gives the expansion ratios
(inlet over exit total pressure) once in `@EXPANSION_RATIOS`, and on each speed line the corrected flow and the
efficiency at these ratios. Corrected values refer to the inlet of the component: speed N/√θ and flow W√θ/δ with
θ = T<sub>t</sub>/288.15 K and δ = p<sub>t</sub>/101,325 Pa. The corrected speeds of a turbine are therefore far below
those of the compressor on the same spool: 80,000 rpm correspond to 40,600 rpm at an inlet temperature of 1,120 K. At
least two lines of increasing speed with two points are required.

| Map keyword | Values | Default |
|---|---|---|
| `@SPEED_SCALE` | factor from the speeds of the lines of this map to rad/s: `RPM` for a map in rpm, reference speed/100 for a map in percent | 1 |
| `@FLOW_SCALE`, `@EFFICIENCY_SCALE` | factors on the flows (to kg/s) and on the efficiencies | 1 |
| `@PRESSURE_RATIO_SCALE`, `@EXPANSION_RATIO_SCALE` | factor on (ratio − 1) of a compressor, of a turbine | 1 |
| `@FIRST_LINE_PARAMETER` | position on the speed line from which the matching starts (0: first point, 1: last point) | 0.5 |
| `@LINE_PARAMETER_RANGE` | range of that position during the matching | −0.25, 1.25 |

The tables are interpolated linearly between the speed lines and along a line: a compressor map at equal point
number, a turbine map at equal expansion ratio. Outside the table the values continue linearly. The result files of
`ENGINE_PERFORMANCE` mark such points (`in_map`), and a warning names the component, its corrected speed and the end of
its map. A time analysis gives the warning if the speed is outside the map in every step. Speeds far from those of the
map are often the sign of a missing `@SPEED_SCALE`. A component with a map changes the total enthalpy by the
isentropic enthalpy change Δh<sub>s</sub> of its pressure ratio, divided by the efficiency in a compressor and
multiplied by it in a turbine, and its torque is the flow times the enthalpy change over the spool speed. The spool of
a map must therefore turn at a positive speed. The burner releases the heating value at the reference temperature
T<sub>ref</sub>,

    W_in (h(T_in) − h(T_ref)) + W_f η LHV = W_out (h(T_out) − h(T_ref)),

with the enthalpies of air ahead of the burner and of the combustion products behind it. With
`@REFERENCE_TEMPERATURE {0}` the heating value is added to the enthalpies as they are (zero at 0 K), which is the
energy balance of engine models that take the enthalpy from one table without a reference temperature.

### `@ENGINE_DEFINITION`, `@ENGINE_NAME`

Gas-turbine engine: the net torque of each spool comes from a quasi-steady gas-path model, at the spool speeds, the
fuel flow and the flight condition of each instant. The gas path is read from an engine file (`.gpe`) or is an
engine model of the deck.

| Keyword | Values | Default |
|---|---|---|
| `@ENGINE_FILE` | engine file, relative to the deck | one of the two is *required* |
| `@ENGINE_MODEL` | engine model of the deck; the spool blocks then have the names of its spools | |
| `@SPOOL_NAME` | `{name} { ... }`, one block per spool of the engine, in the order of the engine file or model | *required* |
| `@CASING_NODE` | node of the casing: spool speeds are measured relative to it, and it takes the reactions | ground |
| `@AXIS` | spool axis in the casing frame | 1, 0, 0 |
| `@THRUST_AXIS` | direction of the net thrust in the casing frame; needs `@CASING_NODE` | no thrust force |
| `@START_TIME` | time from which the engine runs | runs from the start |
| `@FUEL_FLOW` | time function: fuel flow | 0 |
| `@FUEL_GOVERNOR` | governor whose output is the fuel flow (instead of `@FUEL_FLOW`) | |
| `@ALTITUDE` | time function: pressure altitude | 0 |
| `@MACH_NUMBER` | time function: flight Mach number | 0 |
| `@TEMPERATURE_OFFSET` | time function: offset from the standard-day temperature | 0 |

Each spool takes one of three forms:

| `@SPOOL_MODE` | The spool is | Keywords |
|---|---|---|
| `NODE` | a structural node; its inertia is a rigid body on that node | `@NODE_NAME` |
| `INTERNAL` | an internal speed unknown of the engine, of polar inertia J | `@INERTIA`, `@INITIAL_SPEED` (0); optionally `@OUTPUT_NODE` with `@GEAR_RATIO` (1, spool speed over output speed), `@SHAFT_STIFFNESS` (*required* then), `@SHAFT_DAMPING` (0) and `@INITIAL_TWIST` (0, spool-side rad) |
| `GEARED` | geared rigidly to a node with the ratio r (spool speed over node speed) | `@NODE_NAME`, `@GEAR_RATIO`, `@INERTIA` |

Every form accepts `@ACCESSORY_TORQUE` (time function, a torque subtracted from the spool's net torque).

In the geared form, the reflected spool inertia J r² belongs in the polar inertia of the body on that node, which
then has the kinetic energy of the spool and the torque balance of the geared shaft. Such a body holds r times the
angular momentum of the spool, however. On a turning casing the element therefore applies the gyroscopic moment of
the difference, −J (1 − r) Ω_s (ω × a), to the casing node, with the spool speed Ω_s, the spool axis a and the
angular velocity ω of the casing, so that the support of the engine is loaded by the gyroscopic moment of the true
angular momentum J Ω_s of the spool. The casing node is therefore the node on which the geared node is supported.
The reaction of that difference about the spool axis while the spool accelerates, (r − 1) J Ω_s′, is left out. An
`INTERNAL` spool applies the gyroscopic moment of its angular momentum J Ω_s to the casing node. The angular velocity
ω is the inertial one: in a turning analysis frame (`@FRAME_ANGULAR_VELOCITY`) it includes the rotation of the frame.

With `@THRUST_AXIS`, the net thrust of the gas path acts on the casing node along the given direction, which turns
with the node. The net thrust is the gross thrust of the nozzle less the ram drag of the air flow at the Mach number
of the element. Without the keyword the element applies torques only. The flight condition of the gas path
(`@ALTITUDE`, `@MACH_NUMBER`, `@TEMPERATURE_OFFSET`) is given by time functions and is not taken from the motion of
the model.

With `@START_TIME` the engine runs from that time on. Before it the element applies no loads, `INTERNAL` spools
stay at their initial speeds and the status of the `ENGINE` sensor is −1; a fuel governor runs from the start of the
analysis, so its reference speed should be the speed of the driven shaft until the engine starts. The engine starts
in the first time step whose equations of motion are written at or after the start time, as for the release of a
joint.

The gas path can have no steady state at the spool speeds, the fuel flow and the flight condition of an instant, for
example outside the range of its maps. The torques of the last steady state then act on, the status of the `ENGINE`
sensor is 1 or 2, and a warning gives the number of these time steps with the time and the state of the first one. The
results after that time do not describe the engine. A frequent cause is a load torque or a governor with the wrong
sign, which drives the spools away from the operating line.

### `@AIRFOIL_DEFINITION`, `@AIRFOIL_NAME`

Section coefficient tables in the C81 format: lift, drag and moment coefficients against the angle of attack (degrees,
−180 to 180) and the Mach number. The free format of MBDyn (first line `# FREE FORMAT`, then the title, a semicolon
and the six table sizes, then numbers separated by blanks) and the fixed format (fields of 7 columns) are read. Several
files form a family of thickness ratios: the table of a station is interpolated linearly in the thickness ratio, entry
by entry, between the two neighboring files (the first or last file outside their range); the files of a family must
share their Mach numbers and angles.

| Keyword | Values | Default |
|---|---|---|
| `@FILES` | C81 files, relative to the deck | *required* |
| `@THICKNESS_RATIOS` | thickness ratio of each file, increasing | *required* with more than one file |

A coefficient is interpolated linearly in |M| (held at the first and last Mach number of the table), then linearly in
the angle of attack.

### `@ROTOR_DEFINITION`, `@ROTOR_NAME`

Lifting-line aerodynamics of blades modeled as beams, with momentum inflow, the finite-state wake of Peters and He or a
free vortex wake, and optionally unsteady airloads and dynamic stall. Each blade is a chain of beams from root to tip.
The aerodynamic stations are points on the reference lines of the beams, at the same radii on every blade, placed by
linear interpolation of the node radii (distances from the rotor axis). A station has a chord c, a twist θ about the
section axis 1 (positive from axis 2 toward axis 3), an offset d of the aerodynamic center along the chord, an
integration weight w (a length) and the table of its thickness ratio. The chord axis e₂, toward the leading edge, is the
section axis 2 turned by θ; e₃ is the section axis 3 turned by θ, the direction of positive lift at zero angle of
attack. The twist is measured from the section axes set by `@ORIENTATION` of the beam: a structural `@TWIST` of the
beam does not turn the aerodynamic sections, so a blade whose structure and airfoils share one twist has the same
table in the beam and in the rotor. A station on the node shared by two elements belongs to the inboard element.

With the air velocity relative to the aerodynamic center U = v_air + v_i − v (v the velocity of the section, v_i the
induced velocity), u₂ = U·e₂, u₃ = U·e₃, W² = u₂² + u₃², the angle of attack α = atan2(u₃, −u₂) and the Mach number
M = W/a, the force and moment per unit length are

    f = ½ρW²c [c_l (u₃ e₂ − u₂ e₃) + c_d (u₂ e₂ + u₃ e₃)] / W,      m = ½ρW²c² c_m e₁ + (d e₂) × f,

applied to the two nodes of the element. Each node receives half the force of the station and half its moment about
the element middle, m + a × f with a the position of the station relative to the element middle. The thrust is the
component of the force along the rotor axis; the torque is the moment about the axis absorbed by the rotor (positive
against the sense of rotation). The loads are scaled by the load factor.

The velocity of a station is that of the rigid motion of its element. The node loads above do the same work in that
motion as the loads of the station (they are conjugate to the velocity of the station), so the airloads do no work on
a deformation of the element. `@NODE_LOADS {LINEAR}` applies the loads of the station to the two nodes with the
weights (1 ∓ ξ)/2 instead, where ξ is the station position on the element (−1 to 1). The resultant force and moment
on the element are the same, and the two distributions are identical for a station at the element middle. They
differ by loads that are in equilibrium on the element, so the difference of the solutions decreases with the element
length. With the weights the airloads do work on the deformation of single elements.
The modes in which single elements shear, far above the modes that the mesh resolves, can then have eigenvalues with
positive real parts in a MODES analysis. In a time analysis these modes grow at that rate when the numerical damping
does not remove them: with `@SPECTRAL_RADIUS {1}`, or with the default spectral radius and a time step much smaller
than their period (the modes of the test propeller grow with 37 steps per period and decay with 18 or fewer).

For the test propeller with 4 elements per blade (`tests/decks/propeller.rdk`) the real parts of these modes are
−149 1/s at 1.7e5 rad/s with the conjugate loads and +24 1/s with the weights. The steady thrust and torque of the
two distributions differ by 1e-6, the axial tip displacement by 3e-4, and the damping of the first flap, lag and
torsion modes by less than 0.1 percent. The damping of the higher bending modes differs by an amount that decreases
with the square of the element length and is comparable to or smaller than the error of the mesh (second flap
bending mode 1.4 percent and third 12 percent with 4 elements per blade, 0.3 and 1.6 percent with 8, 0.1 and 0.4
percent with 16).

The conjugate node loads of a station act on its element as a whole: its force and moment are applied at the element
middle, together with the moment of the force about the middle. The loads of a station that is not at the middle of
its element are therefore applied up to half an element away from the station, and the error of the elastic
deformation is then of first order in the element length instead of second order. For a flexible cantilever wing
with one station per element, the tip twist is too small by 4.4e-4, 1.1e-4 and 2.8e-5 of its value with 8, 16 and
32 elements when the stations are at the element middles, and by 14, 7.4 and 3.8 percent when they are at the
element nodes. Two stations per element placed symmetrically about its middle give 4.9e-4, 1.2e-4 and 3.0e-5, and
`@NODE_LOADS {LINEAR}` with the stations at the nodes 3.6e-3, 9.3e-4 and 2.4e-4. Stations are therefore placed at
the element middles or in sets that are symmetric about them. `@NUMBER_OF_STATIONS` does so when the number of
stations is a multiple of the number of elements and the elements are equal parts of the span of the stations. The
log notes the rotors and wings whose stations are not centered on their elements.

| `@INFLOW` | Induced velocity |
|---|---|
| `NONE` | v_i = 0 |
| `UNIFORM` | one axial velocity v over the disk of radius R, from T = 2ρπR² v \|V + v\| (axial momentum), with V the axial air speed through the disk relative to the blades |
| `ANNULUS` | per station radius r an axial velocity v_a and a swirl velocity v_t, from the momentum balance of the annulus: dT = 4πrρF v_a \|V + v_a\| and dQ = 4πr²ρF \|V + v_a\| v_t per unit radius, with dT and dQ the thrust and torque of the stations of that radius on all blades and F the Prandtl factor; for V > 0 and v_a < −V/2 the turbulent-wake form −V²/4 − (v_a + V/2)² replaces v_a \|V + v_a\| |
| `PETERS_HE` | axial velocity v(r, ψ) = Σ a_k h_k(r, ψ) from the finite-state wake of Peters and He, with wake states a_k that obey first-order equations (below) |
| `FREE_WAKE` | velocity that the vorticity behind the blades and behind all other lifting lines with a wake induces at the station (section "Vortex wakes" below) |

The momentum inflow velocities (`UNIFORM`, `ANNULUS`) are unknowns of the model. Their equations hold at the end of
each time step, like the joint constraints, and contain no time lag: the inflow adjusts to the loads without delay
(quasi-steady momentum theory).

The momentum equations have more than one solution. In one of them the air of an annulus turns with the blades, and
none of it passes through the disk. The program seeks the solution nearest to zero induced velocity at the start of an
analysis and the solution nearest to the last one in each time step. Both models therefore also hold for static
thrust, for a run-up from rest and for air that reaches the disk from behind. In a fast descent the solution is that
of the windmill-brake state. In a slow descent, where momentum theory has no such solution, it is that of the normal
working state, which does not represent the vortex-ring state. At a station without air speed the induced velocities
are zero. The log has a warning when no solution is found at the start of a time analysis.

The wake states of `PETERS_HE` (Peters, D. A., Boyd, D. D., and He, C. J., *Journal of the American Helicopter
Society*, Vol. 34, No. 4, 1989, pp. 5–17) are unknowns with rates. They are the cosine states (m, n), m = 0 to N and
n = m + 1, m + 3, … up to N + 1 (N = `@NUMBER_OF_MODES`, the highest power of r), and after them one sine state for each
cosine state with m > 0: 1, 3, 6, 10, 15, 21 and 28 states for N = 0 to 6, and 91 for N = 12. The basis of a state is
h_k = φ_n^m(r/R) times 1, cos mψ or sin mψ, with the radial functions φ_n^m of the model, the radius r of the station
and its azimuth ψ, measured on the disk from the azimuth reference in the sense of rotation. The states, in m/s, obey

    R M_k (da_k/dt + Ω_f (K a)_k) + 2 (L⁻¹ V a)_k = Σ λ w dT h_k / (c_k ρ R²),

with the sum over all stations of all blades, λ the load factor, w the weight and dT the thrust per unit length of a
station, M_k = (4/π) H_n^m, c_k = 2π for m = 0 and π otherwise. V = diag(V_m, V̄, …, V̄) holds the mass-flow
parameters V_m = (V_p² + V_z²)^½ and V̄ = (V_p² + V_z (V_z + v_m)) / V_m, with v_m = √3 a_0, V_z = V + v_m, and V and
V_p the axial and in-plane air speeds at the rotor center (the far-field air velocity minus the velocity of the
analysis frame at the center; the motion of the hub node is not included). L is the influence matrix of the wake skew
angle χ = atan(V_p / |V_z|), with the wake skewed toward the in-plane direction of the air velocity. In a turning
analysis frame the azimuth reference turns with the frame at the rate Ω_f about the rotor axis, and the term Ω_f K a,
(K a)_cos = −m a_sin and (K a)_sin = m a_cos, restores the rates of the states of a non-rotating reference. At the
start of an analysis the states solve the steady equations for the initial state; those whose harmonic m is a multiple
of the number of blades are then steady in axes that turn with the rotor, as are the loads of equal blades. With N = 0
the steady axial solution satisfies v (V + v) = (9/8) T / (2ρπR²), so the uniform induced velocity in hover is
(9/8)^½ ≈ 1.06 times that of axial momentum theory.

`@WAKE_LOADING {SECTION_NORMAL_FORCE}` replaces dT in the forcing by the force of the station along e₃, counted
positive in the direction of thrust. This is the loading of rotor codes written for small pitch angles, among them
the dynamic inflow model of DYMORE, where the normal force of a section and its thrust are nearly equal. On a
propeller, whose sections are pitched by tens of degrees, the normal force exceeds the thrust, and the option gives
a larger induced velocity and a lower thrust than the thrust loading; it is meant for comparisons with such codes.

Steady blade loads of N_B equally spaced blades force only the harmonics m = 0, N_B, 2N_B, … . In a frame that turns
with the rotor, the states of the harmonics m = N_B, 2N_B, … then take steady values of the size of a_0 and lower the
thrust, without converging up to N = 12: for a 3-blade propeller in axial flight the thrust is
3,429 N for N = 0 and 2, and 3,008, 2,794, 2,731, 2,601 and 2,489 N for N = 4 to 12, against 3,422 N with the states of
m = 0 alone. For axial flight in a turning frame, N below the blade number avoids these harmonics; otherwise the
results need a check of the convergence with N.

With `@UNSTEADY_AIRLOADS {YES}` the section loads are those of thin-airfoil theory for a moving section, without a lag
of the circulation, which only the shed vorticity of a vortex wake gives. The angle of attack, the Mach number and the
dynamic pressure of the coefficients are those of the air velocity relative to the three-quarter chord, half a chord
aft of the aerodynamic center (taken as the quarter chord). Lift and drag remain normal to and along the air velocity
relative to the aerodynamic center, where the circulatory loads act. The noncirculatory lift and moment

    L_nc = (a₀/2) ρ b² ẇ,      M_nc = −(b/2) L_nc − (a₀/4) ρ b³ U_c ω₁ − (a₀/16) ρ b⁴ ω̇₁

are added along e₃ at the aerodynamic center and about e₁, with b = c/2, a₀ = `@LIFT_CURVE_SLOPE` and U_c = −u₂ the
chordwise air speed. Here w is the normal speed of the air relative to the mid-chord (without the induced velocity),
ẇ its rate in the axes of the section, and ω₁ and ω̇₁ the angular velocity and acceleration of the section about e₁
(positive nose up). The rate ẇ is obtained from the momentum rates of the beam element as for a rigid section, with
the air velocity constant in the analysis frame; the strain rates and the rate of the pitch from a governor are not
included.

In a pitch rate the moments of the circulation about the aerodynamic center, M_c = ½ρW²c² c_m − (a₀/4) ρ b³ U_c ω₁,
do the work M_c ω₁ per unit time, whereas the airloads of a steady plane flow without drag do no work on the section.
The force

    f_w = M_c ω₁ (u₂ e₂ + u₃ e₃) / (u₂² + u₃²)

along the air velocity relative to the aerodynamic center is therefore added, whose work cancels that of M_c. The
resultant of the loads without drag is then normal to the air velocity at the center of pressure, which is the result
of thin-airfoil theory for a section with camber at a steady pitch rate.

For a flat plate (c_l = 2πα, a₀ = 2π) in a uniform stream these are Theodorsen's loads with the lift deficiency
function C(k) = 1, so the circulatory lift responds without lag to the normal velocity at the three-quarter chord,
and the chordwise force of the plate is the leading-edge suction of that theory. Because the noncirculatory loads
depend on the momentum rates, they add aerodynamic mass terms to the MODES analysis. A blade turning steadily about
an axis normal to its span, in still air or in a stream along that axis, has no pitch rate and no noncirculatory
loads, and its loads equal those of the steady model. With a component of the stream across the axis (a propeller at
an angle of attack, a rotor in forward flight) the normal air speed of each section varies once per turn, and the
noncirculatory lift of its rate adds an in-plane force of the rotor a quarter turn from that of the steady model, of
the order of Ωb/(2W) times that force (Ω the speed of the rotor, W the air speed of the sections). Airloads that take
the acceleration of the structure in place of ẇ do not have this part.
A wing held in a steady pull-up or turn has no noncirculatory lift either: the pitch rate changes its lift
through the angle of attack at the three-quarter chord, adds the moment −(a₀/4) ρ b³ U_c ω₁ and, with it, the force
f_w. The momentum inflow equations use the loads of the coefficients alone; the Peters-He wake is forced by the total
loads.

`@LIFT_CURVE_SLOPE {TABLE}` takes a₀ of each station from its airfoil table in place of one number for the rotor. The
slope is the secant of the lift coefficient between the two angles of attack of `@LIFT_SLOPE_ANGLES` (−2° and 2°
unless given) at the Mach number M of the section,

    a₀ = [c_l(α₂, M) − c_l(α₁, M)] / (α₂ − α₁),

so that it varies along a blade with the Mach number as the table does. A table with a negative slope at one of its
Mach numbers is rejected; a table without lift removes the noncirculatory loads of its stations.

`@SPANWISE_DRAG {YES}` adds the drag of the flow along the span. The loads of a station are otherwise those of the
flow in the plane of its section, without a force along e₁, also on a surface with sweep or dihedral and on a blade
in forward flight. With u₁ the component along e₁ of the air velocity relative to the aerodynamic center,
V_p = √(u₁² + u₂²) the speed in the plane of the planform and c_d0 the drag coefficient of the table at zero angle of
attack and the Mach number V_p/a, the force

    f_s = ½ρc c_d0 [V_p (u₁ e₁ + u₂ e₂) − |u₂| u₂ e₂]

is added at the aerodynamic center. It is the friction along the air velocity in the plane of the planform less the
chordwise friction without flow along the span, which the drag of the section contains. Without flow along the span
f_s is zero, and in a flow along the span alone it is ½ρc c_d0 |u₁| u₁ e₁. The force belongs to the loads of the
coefficients in the inflow equations.

With `@DYNAMIC_STALL {ONERA}` or `{SNEL}` every station has the states of a dynamic-stall model: the ONERA model
(Petot, D., *La Recherche Aérospatiale*, No. 5, 1989, pp. 60–72) or the model of Snel with the modifications of Adema,
N., Kloosterman, M., and Schepers, G. (*Wind Energy Science*, Vol. 5, 2020, pp. 577–590,
doi:10.5194/wes-5-577-2020). Both models start from attached-flow coefficients C_lin, least-squares
fits to each Mach column of the table over the angles of `@STALL_FIT_RANGE` (p₀ + p₁ sin α for lift and moment,
p₀ + p₁ sin α + p₂ sin²α for drag), interpolated in the Mach number like the table, and from the stall deviations
ΔC = C_lin − C_table, positive for the lift lost in stall. With b = c/2:

- `ONERA` (Petot's equations): two states λ and μ for each of lift, drag and moment,

      b λ̇ = W μ,      b μ̇ + W (η μ + ω² (λ + ΔC)) + ω² e b dΔC/dt = 0,

  with ω = ω₀ + ω₁ ΔC_l², η = η₀ + η₁ ΔC_l² and e = e₀ + e₁ ΔC_l² (six numbers per coefficient). The section
  coefficients are C_lin + λ. In a steady state λ = −ΔC, and the coefficients are those of the table.
- `SNEL` (Snel's model with the modifications of Adema et al.): three lift states c₁, c₂ and d₂, with τ = c/(2W) and
  α̇ the rate of the angle of attack,

      τ ċ₁ + f₁₀ c₁ = τ dΔC_l/dt,
      τ ċ₂ = d₂,      τ ḋ₂ + f₂₁ d₂ + f₂₀ c₂ = 0.01 k_s (−0.04 ΔC_l + C₂ τ dΔC_l/dt),

  with f₁₀ = (1 + C₁ ΔC_l) / (8 (1 + k τ |α̇|)), k = 60 for α̇ ΔC_l ≤ 0 and 80 otherwise,
  f₂₀ = k_s² (1 + 3c₂²)(1 + 280² τ² α̇²), and f₂₁ = 60 k_s (−0.01 (ΔC_l − 0.5) + 2c₂²) for α̇ > 0; for α̇ ≤ 0, f₂₁ takes
  14c₂² in place of 2c₂² while α ≥ α_c and equals 2k_s below α_c. A very small α_c applies the first form to the whole
  downstroke (Adema et al.), a very large one Snel's original 2k_s. The lift coefficient is C_l + c₁ + c₂; drag and
  moment are those of the table. In a steady state c₁ = d₂ = 0 and c₂ (1 + 3c₂²) = −0.0004 ΔC_l / k_s, which lowers the
  table lift by about 0.002 ΔC_l for k_s = 0.2. For ΔC_l > 0.5, f₂₁ is negative on the upstroke and above α_c: the
  steady state of a deeply stalled station is unstable, and c₂ grows into the oscillation by which Snel's model
  represents vortex shedding; the c₂² terms of f₂₁ add damping as c₂ grows.

The deviations (and for `SNEL` the angle of attack) are unknowns that hold at the end of each time step, like the
momentum inflow; the states are unknowns with rates, like the wake states. At the start of an analysis the states solve
the steady equations for the initial state. With ρ∞ = 1 the ONERA states are those of the trapezoidal rule for the
same deviations. The switches of `SNEL` (sign of α̇, α_c) make the error of a step that contains one first order in
the time step; elsewhere both models converge at second order. A MODES analysis adds the eigenvalues of the states, six
per station and blade with `ONERA` and three with `SNEL`. The models are meant for stall at moderate angles of attack:
through angles near ±90°, as in an impulsive start of a rotor, C_lin approaches p₀ ± p₁, several times the table lift,
and the lagging states give section coefficients of that size.

Both models were compared with the pitching-airfoil tests of the NREL/OSU unsteady aerodynamics data set
(doi:10.5281/zenodo.1135424): NACA 4415, S809 and LS(1)-0417MOD sections, mean angles of attack of 8°, 14° and 20°,
amplitudes of 5.5° and 10°, reduced frequencies k from 0.02 to 0.12, 216 cases. The model has the static tables of the
same tests, the measured pitch motion, `@UNSTEADY_AIRLOADS {YES}`, the default `ONERA` coefficients, and for `SNEL`
the coefficients of Adema et al. for the NACA 4415 (C₁ = 0.5, C₂ = 1) and the S809 (0.2, 1.5). The rms difference of
the lift coefficient from the measured cycle is 0.24 with the static table, 0.18 with `ONERA` and 0.19 with `SNEL`;
the rms deviation between the measured cycles is 0.06. The difference grows with the reduced frequency and with the
mean angle.
Both models give the lift above the static maximum on the upstroke: the largest lift of the cycle is 0.28 below the
measured one with the table, 0.07 with `ONERA` and 0.02 with `SNEL`. `ONERA` reaches its largest lift 1° to 4° before
the measurement at the mean angles of 14° and 20°. `SNEL` reaches it within about 1° of the measured angle and gives
too little lift on the downstroke, so the area of its lift loop is on average three quarters larger than the measured
one. The rms difference of the pressure drag coefficient is 0.053 with the static table, 0.056 with `ONERA` and
0.054 with `SNEL`, against 0.024 between the measured cycles. At the mean angle of 8° the measured drag is higher on
the upstroke than on the downstroke. The pitch-rate terms of the unsteady airloads give a loop of the same sense
with 0.4 to 0.7 of the measured area, and the drag is then nearer to the measurement than with the static table in
47 (`ONERA`) and 56 (`SNEL`) of the 72 cases. At the mean angles of 14° and 20° the same terms give a drag loop 2 to
9 times as large as the measured one. Neither model gives the sharp drop of the moment at the onset of stall. The
moment is nearer to the measurement through the pitch-rate terms
of the unsteady airloads, which provide about two thirds of the measured pitch damping. The rms difference of the
moment coefficient is 0.032 with the static table and 0.028 with those terms, with or without a stall model. Without
a vortex wake the circulatory lift of a section has no lag, and the pitch-rate terms raise the lift on the attached
part of the upstroke by up to 3πkA (A the pitch amplitude), which the measurement does not show. A station that stays
stalled over the whole cycle has no periodic response with `SNEL`: the state that represents vortex shedding is not
locked to the motion, and the lift differs from cycle to cycle by about 0.06 rms, as much as the measured cycles
differ.

| Keyword | Values | Default |
|---|---|---|
| `@BLADE` | beams of one blade from root to tip, each starting at the last node of the previous one; one `@BLADE` per blade | *required* |
| `@HUB_NODE` | node whose rotation turns the rotor axis and whose motion moves the rotor center | `GROUND` (fixed axis) |
| `@AXIS` | rotor axis, positive in the direction of thrust (initial axes, turning with the hub node) | *required* |
| `@CENTER` | rotor center (initial position) | position of the hub node, or the origin |
| `@ROTATION` | `RIGHT` or `LEFT`: sense of rotation about the axis | `RIGHT` |
| `@RADIUS` | tip radius R | *required* |
| `@ROOT_RADIUS` | root radius | 0 |
| `@AIR_DENSITY` | ρ | 1.225 |
| `@SPEED_OF_SOUND` | a | 340 |
| `@AIR_VELOCITY` | far-field air velocity v_air, analysis-frame axes; −V times the axis for flight at the speed V along the axis | 0, 0, 0 |
| `@INFLOW` | `NONE`, `UNIFORM`, `ANNULUS`, `PETERS_HE` or `FREE_WAKE` with the keywords of the section "Vortex wakes" | `NONE` |
| `@NUMBER_OF_MODES` | highest power of r of the Peters-He wake, N = 0 to 12 | *required* with `PETERS_HE` |
| `@AZIMUTH_REFERENCE` | direction from which the azimuth of the Peters-He wake is measured (analysis-frame axes, projected on the disk) | in-plane air velocity, else the coordinate axis least aligned with the rotor axis |
| `@WAKE_LOADING` | loading that forces the Peters-He wake: `THRUST` or `SECTION_NORMAL_FORCE` (above) | `THRUST` |
| `@TIP_LOSS`, `@ROOT_LOSS` | `YES`: Prandtl tip or root factor in the annulus balance | `YES`, `NO` |
| `@SWIRL` | `NO`: v_t = 0 in the annulus balance | `YES` |
| `@NODE_LOADS` | distribution of the loads of a station to the two nodes of its element: `CONJUGATE` (half the force and half the moment about the element middle) or `LINEAR` (weights (1 ∓ ξ)/2) | `CONJUGATE` |
| `@UNSTEADY_AIRLOADS` | `YES`: circulatory loads of the flow at the three-quarter chord and noncirculatory loads (above) | `NO` |
| `@LIFT_CURVE_SLOPE` | a₀ of the noncirculatory loads, per radian, or `TABLE` for the slope of the airfoil table of each station (above); only with `@UNSTEADY_AIRLOADS {YES}` | 2π |
| `@LIFT_SLOPE_ANGLES` | lower and upper angle of attack of the secant that gives the slope of a table; only with `@LIFT_CURVE_SLOPE {TABLE}` | −2°, 2° |
| `@SPANWISE_DRAG` | `YES`: drag of the flow along the span (above) | `NO` |
| `@DYNAMIC_STALL` | `NONE`, `ONERA` or `SNEL` (above) | `NONE` |
| `@STALL_FIT_RANGE` | lower and upper angle of attack of the attached-flow fits; only with a stall model | −8°, 8° |
| `@ONERA_LIFT_COEFFICIENTS` | ω₀, ω₁, η₀, η₁, e₀, e₁ of the lift; only with `ONERA` | 0.2, 0.2, 0.3, 0.2, 0, −0.05 |
| `@ONERA_DRAG_COEFFICIENTS` | the same for the drag; only with `ONERA` | 0.2, 0.2, 0.25, 0, 0, −0.015 |
| `@ONERA_MOMENT_COEFFICIENTS` | the same for the moment; only with `ONERA` | 0.2, 0.2, 0.25, 0.1, 0, 0.01 |
| `@SNEL_COEFFICIENTS` | C₁, C₂; only with `SNEL` | 0.2, 1 |
| `@STROUHAL_NUMBER` | k_s > 0; only with `SNEL` | 0.2 |
| `@SNEL_DOWNSTROKE_ANGLE` | α_c; only with `SNEL` | 12° |
| `@AIRFOIL_NAME` | airfoil | *required* |
| `@NUMBER_OF_STATIONS` | n stations at the centers of n equal strips from the root radius to the tip radius | |
| `@STATIONS`, `@WEIGHTS` | radii and integration weights of the stations (instead of `@NUMBER_OF_STATIONS`) | |
| `@CHORD` or `@STATION_CHORDS` | (radius, chord) pairs, linear and held outside the table, or one value per station | *required* |
| `@TWIST` or `@STATION_TWISTS` | twist θ, as (radius, value) pairs or one value per station | 0 |
| `@PITCH` | collective pitch added to the twist | 0 |
| `@PITCH_GOVERNOR` | governor whose output is added to the pitch | none |
| `@THICKNESS_RATIO` or `@STATION_THICKNESS_RATIOS` | thickness ratio that selects the table of the airfoil family | *required* for a family |
| `@AERODYNAMIC_CENTER` or `@STATION_AERODYNAMIC_CENTERS` | offset d along the chord axis, toward the leading edge | 0 |

The pitch from a governor turns the aerodynamic sections only; the blade structure does not turn with it. In a
turning analysis frame the air velocity is given in the turning axes, so it is constant only along the axis of the
frame rotation (a rotor in axial flow solved in a frame that turns with it).

### `@PROPELLER_DEFINITION`, `@PROPELLER_NAME`

A propeller is a rotor whose blades the program builds from tables along the radius. Short complete examples are
`examples/basic_propeller.rdk` for a propeller in flight and `examples/basic_hover_rotor.rdk` for a helicopter rotor in
hover with a trim.

```
@PROPELLER_DEFINITION {
    @PROPELLER_NAME {PROP} {
        @HUB_NODE {HUB} @AXIS {1, 0, 0} @NUMBER_OF_BLADES {3} @RADIUS {1.4} @ROOT_RADIUS {0.21}
        @SECTIONS {0.21, ROOT, 0.5, MIDDLE, 1.4, TIP}
        @AIRFOIL_NAME {NACA16} @INFLOW {ANNULUS}
        @AIR_DENSITY {CRUISE_density} @SPEED_OF_SOUND {CRUISE_speed_of_sound}
        @AIR_VELOCITY {-CRUISE_true_airspeed, 0, 0}
        @CHORD {0.21, 0.12, 0.7, 0.26, 1.4, 0.09}
        @TWIST {0.21, 40 * DEG, 0.7, 12 * DEG, 1.05, 0, 1.4, -8 * DEG}
        @THICKNESS_RATIO {0.21, 20, 0.7, 10, 1.4, 6}
        @PITCH {TRIM_pitch} @PITCH_GOVERNOR {GOV}
    }
}
```

Every blade is one beam from the root radius to the tip radius, along its direction in the plane of the disk, with a
joint that holds its root on the hub. The program names the beams `<propeller>_B1`, `<propeller>_B2`, … and the joints
at their roots likewise; the nodes of a blade are `<propeller>_B1:0` at the root to `<propeller>_B1:n` at the tip.
Sensors of the types `ROTOR` and `ROTOR_STATION` and the initial motions take the name of the propeller. The airloads,
the inflow and the keywords for them are those of a rotor (above), except for the keywords of this table.

| Keyword | Values | Default |
|---|---|---|
| `@HUB_NODE` | node that holds the blades, defined above the propeller | `GROUND` |
| `@AXIS`, `@CENTER`, `@ROTATION` | as for a rotor | as for a rotor |
| `@NUMBER_OF_BLADES` | number of blades at equal angles | *required* |
| `@FIRST_BLADE` | direction of the first blade, projected on the disk; the others come after it in the sense of rotation | the coordinate axis least aligned with the axis |
| `@RADIUS`, `@ROOT_RADIUS` | radii of the tips and of the roots | *required* |
| `@ELEMENTS_PER_BLADE` | number of equal beam elements of a blade | 4 |
| `@SECTIONS` or `@SECTION_NAME` | (radius, section) pairs, linear between them and held outside, taken at the middles of the elements, or one section | *required* |
| `@STRUCTURAL_TWIST` | `YES`: the axes of the beam sections turn with the table `@TWIST` as the airfoils do; `NO`: they have the direction of the pitch at every station | `YES` |
| `@PITCH` | pitch at the start | 0 |
| `@PITCH_SCHEDULE` | time function: the pitch, in place of `@PITCH` | |
| `@PITCH_GOVERNOR` | governor whose output is the pitch; it needs `@PITCH`, the initial output of the governor | |
| `@PITCH_MOTION` | what a governor turns: `BLADES`, on the joints at their roots, or `AIRFOILS`, the aerodynamic sections only | `BLADES` |
| `@STATIONS_PER_ELEMENT` | aerodynamic stations at the n Gauss points of every element (in place of `@NUMBER_OF_STATIONS` or `@STATIONS`) | 4 |
| `@THICKNESS_BANDS` | n: the thickness ratio changes in n equal steps along the blade, with the value of the table at the middle of each | the table at the station |

The pitch is the angle from the plane of the disk to the chord at the radius at which the table `@TWIST` is zero,
positive in the direction of thrust; with a table relative to 0.75 R it is the blade angle at 0.75 R. The blades are
built at the pitch of the start. A constant pitch is held by a clamp. With a schedule or a governor the root joint is
`REVOLUTE` about the span and turns the whole blade, with its inertia and the couplings of its sections, by the change
of the pitch; the reaction moment about the span is the torque of the pitch actuator. A time analysis starts with the
blades as they are built, so the initial output of the governor must be the pitch of `@PITCH`.

The sections, the airfoils and the twist of a left-handed propeller (`@ROTATION {LEFT}`) are given as for the
right-handed one: the program mirrors the coupling terms of the sections, the airfoil tables and the angles, and the
propeller is the mirror image of the right-handed one with the same data. (A rotor on beams of the deck takes all of
these as they are given.)

For the propeller of `tests/decks/propeller.rdk` in cruise at a given thrust, 4 elements with 4 stations each give the
pitch within 0.03° and the torque within 0.02 percent of the values with 16 elements and 6 stations. The structural
twist changes this pitch by 2e-4°, and the natural frequencies of a blade with unequal bending stiffnesses by several
percent.

### `@WING_DEFINITION`, `@WING_NAME`

Lifting-line aerodynamics of a wing, a tail surface or a body modeled as a chain of beams. The stations, their section
axes, the section loads and the node loads are those of a rotor blade (above). The deck `examples/basic_wing.rdk` is a
short complete example. Without an inflow model the far-field
air velocity is the only air velocity, and the downwash of a wing on a tail and the induced drag are absent unless the
airfoil tables contain them. With `@INFLOW {FREE_WAKE}` the stations also have the velocities that the vortex wake of
the wing itself and those of the other wings and propellers induce (section "Vortex wakes" below). An aircraft in
steady flight is solved in an analysis frame that moves with it: `@FRAME_VELOCITY` and `@FRAME_ANGULAR_VELOCITY` of
`@ENVIRONMENT` give the velocity and the angular rates of the aircraft in its own axes, the air is at rest, and the
gravity vector holds the acceleration of the maneuver. With a velocity along +x, a tail 5 m behind the wing lies at an
x that is 5 m smaller. If the wings and rotors lie at different places along the flight, a remark of the check of the
deck lists these places from the front to the rear.

The positions of the stations are fractions of the length of the chain, from 0 at its first node to 1 at its last.
The direction of the chain sets the section axes and with them the sign of the lift: axis 1 runs along the chain,
`@ORIENTATION` of the beams sets axis 2, the chord axis toward the leading edge at zero twist, and axis 3 completes
the right-handed set. For an aircraft with x forward, y to the right and z down, a right wing defined from root to tip
and a left wing defined from tip to root, both with the orientation (1, 0, 0), have axis 1 along y, the chord axis
forward and axis 3 pointing up, so a positive angle of attack gives lift along −z.

A station on the node shared by two elements belongs to the element whose middle is nearer to the reference point,
so that the left and right sides of a wing with one reference point are treated alike.

| Keyword | Values | Default |
|---|---|---|
| `@BEAMS` | beams of the chain, each starting at the last node of the previous one | *required* |
| `@REFERENCE_POINT` | point about which the `WING` sensor gives the moment, fixed in the analysis frame | position of the first node |
| `@AIR_DENSITY`, `@SPEED_OF_SOUND`, `@AIR_VELOCITY` | as for a rotor | 1.225, 340, 0 |
| `@INFLOW` | `NONE`, or `FREE_WAKE` with the keywords of the section "Vortex wakes" | `NONE` |
| `@NODE_LOADS`, `@UNSTEADY_AIRLOADS`, `@LIFT_CURVE_SLOPE`, `@LIFT_SLOPE_ANGLES`, `@SPANWISE_DRAG`, `@DYNAMIC_STALL` and the keywords of the stall models | as for a rotor | |
| `@AIRFOIL_NAME` | airfoil | *required* |
| `@NUMBER_OF_STATIONS` | n stations at the centers of n equal parts of the chain | |
| `@STATIONS`, `@WEIGHTS` | positions (0 to 1) and integration weights (fractions of the length) of the stations (instead of `@NUMBER_OF_STATIONS`) | |
| `@CHORD` or `@STATION_CHORDS` | (position, chord) pairs, linear and held outside the table, or one value per station | *required* |
| `@TWIST` or `@STATION_TWISTS` | twist θ, as (position, value) pairs or one value per station | 0 |
| `@PITCH` | incidence added to the twist | 0 |
| `@THICKNESS_RATIO` or `@STATION_THICKNESS_RATIOS` | thickness ratio that selects the table of the airfoil family | *required* for a family |
| `@AERODYNAMIC_CENTER` or `@STATION_AERODYNAMIC_CENTERS` | offset d along the chord axis, toward the leading edge | 0 |

A surface that turns as a whole, such as an all-moving tail, is a chain on a `REVOLUTE` joint with
`@PRESCRIBED_ROTATION` or `@ROTATION_GOVERNOR`. A wing and a rotor may not have the same name.

### Vortex wakes

`@INFLOW {FREE_WAKE}` gives the blades of a rotor or propeller, or the stations of a wing, the velocities that the
vorticity behind the lifting lines induces. All lines with this keyword act on each other: the blades of a propeller, a
wing on the tail behind it, a propeller on the wing in its slipstream. The induced drag of a wing and its downwash are
part of these velocities, so the airfoil tables hold the coefficients of the sections in two-dimensional flow. A rotor
or wing with another inflow model neither acts on the wakes nor receives their velocities, and bodies have no effect on
the air.

**Lifting lines.** The stations of a blade or of a wing form a line. Station j has the circulation

    Γ_j = ½ W c c_l

(Kutta and Joukowski), positive for lift along e₃ and directed along the chain. Two wings of which one ends where the
other begins, such as the left half from its tip to its root and the right half from the root to its tip, form one line
whose circulation is continuous across the joint. They need the same wake options. Where more wings meet, the two with
the smallest change of direction are joined. A line needs two stations or more, and all lines need the same
`@AIR_VELOCITY`.

Trailing vortices of the strengths Γ_j − Γ_j+1 leave the line between the stations. With s = L (1 − cos ϑ)/2, the
position along a line of the length L, they lie halfway between the stations in ϑ, the first and the last halfway
between a station and the end of the line. The velocity at a station contains, besides the sum over these vortices, the
difference between single vortices and a continuous sheet, which is proportional to dΓ/ds at the station.

**Wake.** The positions r and the circulations Γ of the wake are given at layers of constant age τ, the time since they
left the line:

    ∂r/∂t + ∂r/∂τ = v_air + v_i(r, t),      ∂Γ/∂t + ∂Γ/∂τ = 0,

with r and Γ at τ = 0 those of the line and v_i the velocity that all lines and wakes induce at r. With
`@WAKE_GEOMETRY {RIGID}` the wake moves with the undisturbed air (v_i = 0 in this equation). The equations are solved
with differences of fourth order in the age and the Runge-Kutta method of fourth order in time (Celi, R., *Journal of
the American Helicopter Society*, Vol. 50, No. 2, 2005, pp. 195–205). The number of layers and their ages do not depend
on the time step of the analysis. The circulation varies along a trailing vortex when it varies in time; the difference
is shed into vortices parallel to the line, whose velocity gives the lag of the circulatory lift
(`@SHED_VORTICITY {NO}` leaves them out).

The wake of a rotor has `@WAKE_REVOLUTIONS` with `@WAKE_STEPS_PER_REVOLUTION` layers each. After the last layer its
trailing vortices continue as helices over twice the length of the wake, with the motion of the rotor and the mean
axial velocity that the last layer has had since it left the blades, but not slower away from the rotor than the
induced velocity in hover that momentum theory gives for their circulation; the rest of the helices up to infinity acts
as a line of vortex loops. The wake of a wing has `@WAKE_STEPS` layers over the length `@WAKE_LENGTH` and continues
straight for 255 times this length.

A straight vortex from r_a to r_b of the circulation Γ induces at x the velocity (Biot and Savart)

    v = Γ/(4π) (r₁ × r₂) r₀·(r₁/|r₁| − r₂/|r₂|) / (|r₁ × r₂|² + r_c² |r₀|²),

with r₁ = x − r_a, r₂ = x − r_b, r₀ = r_b − r_a and the core radius r_c² = `@CORE_RADIUS`² + `@CORE_GROWTH` τ. The core
represents the size of a rolled-up vortex and removes the singular velocity next to it; the velocity at the distance h
from an endless straight vortex is Γ h / (2π (h² + r_c²)), the profile of Scully (1975). It applies to the nodes of the
wakes and to the stations of other lines. For the stations of its own line a trailing vortex of a wing has no core, and
that of a blade none during the first half revolution, because the loads would otherwise depend on the core radius.

**Analyses.**

- A `STATIC` analysis finds the steady state of the loads and of the wake together, by turns: Newton's method with the
  wake at its place, then the paths of the air in the velocities of all lines and wakes. The lines are at rest in the
  analysis frame. A rotor in axial flow is solved in a frame that turns with it, wings in a frame that moves with the
  aircraft. The iteration ends when no node of a wake moves by more than 1e-8 of the length of its line, or when the
  circulations change by less than 1e-5 of the largest one in five iterations. A rotor in hover has no steady wake that
  this iteration finds in general; the analysis then stops with an error, and a `TIME` analysis gives the mean loads.
  In an axial descent at up to approximately twice the induced velocity in hover the wake stays near the disk
  (vortex-ring state). The loads then vary strongly in time, and the model gives no more than their order of magnitude.
- A `TIME` analysis starts with the wake of the static state before it. At the initial conditions, or with
  `@INITIAL_MOTIONS {YES}` after a static analysis, it starts with the wake that lines with the initial velocities and
  loads would have in a steady state. If this state is not found in 60 iterations, the log says so, and the wake
  develops from the last iteration. Within a step the loads depend on the wake at the end of the step, whose part from
  older vorticity is determined before the iterations of the step.
- The static state of an airplane holds its propeller at rest. `@WITHOUT_AIRLOADS` leaves out the airloads and the wake
  of the propeller there, and a `TIME` analysis with `@INITIAL_MOTIONS {YES}` after it starts with the wakes of the
  turning propeller, the wing and the tail. The deck `examples/airplane_wakes.rdk` is an example. With the airloads of
  the blades at rest the layers of their wake need the speed of rotation from `@WAKE_REFERENCE_SPEED`, and the wake of
  stalled blades may have no steady state.
- A `MODES` analysis takes the wakes at their places and the circulation of each strip in a mode as constant along its
  wake. The induced velocities then respond to the loads without delay, which is the limit of low frequencies.
- An operating point of a propeller with a free wake is found from its steady states like that of the other models.

**Accuracy.** The test `t_wake` compares the model with exact solutions:

- Velocities at the blades from rigid helical wakes with a given circulation (series of Hardin, J. C., *Physics of
  Fluids*, Vol. 25, No. 11, 1982, pp. 1949–1952; 2 to 4 blades with 16 stations, 36 layers per revolution): rms
  difference 0.6 to 0.7 percent of the largest velocity, mean axial velocity −0.6 to −1.0 percent.
- Rectangular and elliptic wings of the aspect ratios 5 to 10 with 16 stations per half (series solution of the
  lifting-line equation): lift +0.13 to +0.18 percent, induced drag −0.3 to +0.2 percent.
- Velocity behind and beside an elliptic wing: within 0.3 percent of its largest value with a small core. The default
  core changes the velocity near the edges of the wake, there by up to 15 percent of the largest value.
- Oscillating wing of a very high aspect ratio with `@UNSTEADY_AIRLOADS {YES}` (Theodorsen's lift deficiency C(k)):
  within 0.004, 0.005 and 0.009 at the reduced frequencies 0.05, 0.1 and 0.2.

| Keyword (with `@INFLOW {FREE_WAKE}`) | Values | Default |
|---|---|---|
| `@WAKE_GEOMETRY` | `FREE`: the wake moves with the air and the induced velocities; `RIGID`: with the undisturbed air | `FREE` |
| `@SHED_VORTICITY` | `NO`: without the vorticity that a varying circulation sheds | `YES` |
| `@CORE_RADIUS` | core radius of a new vortex | half the mean chord of the line |
| `@CORE_GROWTH` | rate at which the square of the core radius grows with the age, m²/s | 0 |
| `@WAKE_REVOLUTIONS` | rotor: length of the wake in revolutions | 2 |
| `@WAKE_STEPS_PER_REVOLUTION` | rotor: layers per revolution, 8 or more | 36 |
| `@WAKE_LENGTH` | wing: length of the wake | twice the length of the line |
| `@WAKE_STEPS` | wing: number of layers, 5 or more | 40 |
| `@WAKE_REFERENCE_SPEED` | speed for which the age step is formed: speed of rotation of a rotor in rad/s, air speed of a wing | speed at the start of the wake |

## Initial conditions

All momenta start at zero, that is with the objects at rest in inertial space, unless initial motions are given. In a
moving analysis frame (`@FRAME_VELOCITY`, `@FRAME_ANGULAR_VELOCITY`) a time analysis therefore comes after a `STATIC`
analysis: it then starts from the steady state in this frame, for example a propeller that turns at its speed before
its pitch changes, or a wing in steady flight before a gust. Without the static analysis a warning names the objects
that start at rest in the air.
Velocities are inertial and given in analysis-frame axes, so in a turning analysis frame an object that turns with the
frame has the angular velocity of the frame:

```
@INITIAL_MOTION_DEFINITION {
    @INITIAL_MOTION_NAME {PLANETS} {
        @OBJECTS {P1, P2, P3} @ANGULAR_VELOCITY {WP, 0, 0} @ORBIT_ANGULAR_VELOCITY {WC, 0, 0}
    }
}
```

| Keyword | Values | Default |
|---|---|---|
| `@OBJECTS` | rigid bodies, beams, and propellers (all their blades) | *required* |
| `@ANGULAR_VELOCITY` | angular velocity W of the objects | 0, 0, 0 |
| `@ORBIT_ANGULAR_VELOCITY` | angular velocity W_v of the rigid motion that sets the velocities | W |
| `@CENTER` | point c of that rigid motion | origin |
| `@VELOCITY` | velocity v₀ of the point c | 0, 0, 0 |

A point x of the objects then has the velocity v₀ + W_v × (x − c). The momenta are obtained from the masses, the
induced velocities of rotors from their momentum equations, the vortex wakes from their steady state for the initial
velocities and loads, and the rates of all unknowns from the equations at the initial state. An object may be in one
initial motion only.
A warning names objects whose initial motions do not fit together, because the analysis then begins with an impact: a
rigid body and a beam on one node with different velocities, a joint whose two sides start with different velocities, a
joint with a prescribed rotation whose rate is not that of its nodes, and a gear pair with different speeds at the
pitch point, with the angular velocity that fits. An object that turns about an axis that does not pass through the
origin needs `@CENTER`; without it the object also moves about the origin. In a drive train that turns from the start,
every body and beam has its own initial speed, for example the wheel of a gear pair with the pinion speed `W`:
`@OBJECTS {WHEEL} @ANGULAR_VELOCITY {-W * Z1 / Z2, 0, 0} @CENTER {0, A_C, 0}`.

The equations at the initial state do not determine the velocity and the angular velocity of a beam node that holds
no rigid body. A spring with damping or with a law reads the velocities of its two nodes and the angular velocity of
its node a, and with entries for the tilt or with friction also the angular velocity of its node b. Rotary loads,
gear meshes, engines, governors, rotor hubs and the velocity sensors read the velocities of their nodes as well. On
such a node of a beam they are those of the initial motion of the beam, and those of the rest in inertial space for a
beam without one. A force that acts on such a node at the initial time, like that of a contact that is closed or the
torque of an engine, is taken by the section forces of the beam from the first step on.
Engine and governor states start from their own initial values (`@INITIAL_SPEED`, `@INITIAL_TWIST`,
`@INITIAL_INTEGRAL`, `@INITIAL_OUTPUT`).

## Sensors

Sensors define the columns of the result files:

```
@SENSOR_DEFINITION {
    @SENSOR_NAME {TIP} { @SENSOR_TYPE {DISPLACEMENT} @OBJECT_NAME {BLADE:20} }
    @SENSOR_NAME {ROOT} { @SENSOR_TYPE {SECTION_FORCES} @OBJECT_NAME {BLADE} @ELEMENT {1} @COMPONENTS {5, 6} }
}
```

`@COMPONENTS` selects components by number (default all); `@ELEMENT` (beam sensors) is the element number from 1.
A column is named `<sensor>.<component>`.

| Type | Object | Components |
|---|---|---|
| `DISPLACEMENT` | node | u1, u2, u3 |
| `POSITION` | node | x1, x2, x3 |
| `ROTATION` | node | r1, r2, r3: rotation vector (angle in [0, π] times the axis) |
| `VELOCITY` | rigid body or node | v1, v2, v3: inertial velocity of the node |
| `ANGULAR_VELOCITY` | rigid body or node | w1, w2, w3: inertial angular velocity |
| `MOMENTUM` | rigid body | p1, p2, p3, h1, h2, h3 (analysis-frame axes) |
| `SECTION_FORCES` | beam | F1, F2, F3, M1, M2, M3 at the element midpoint, in the deformed section axes (with structural damping, the forces of the strains and of their rates) |
| `REACTION` | joint | F1, F2, F3, M1, M2, M3 on node b, analysis-frame axes. For the reaction of a clamped node hold it with a joint of the type `CLAMP` to `GROUND` in place of `@FIXED` |
| `JOINT_ANGLE` | revolute joint | angle: relative rotation about the axis, counted over full turns |
| `DEFORMATION` | spring | d1, d2, d3, phi1, phi2, phi3 in spring axes |
| `FORCE` | spring | f1, f2, f3, m1, m2, m3: the forces of the stiffness, the damping and the law that belong to the six deformations, which are the force and the moment of the spring on node a in spring axes |
| `LAW` | spring with a law | f2, f3: force of the law on node b along the spring axes 2 and 3; normal, friction: normal force and friction force of the contact; eccentricity: distance of node b from the center of the bore, divided by the clearance if the law has one |
| `SPEED_AND_TORQUE` | rotary load | speed, torque |
| `MESH` | gear mesh | theta_m, delta_t, delta_n, delta_n_back, force (along the tooth normal), axial_force, contact (1 drive flank, −1 back flank, 0 separated; without backlash the sign of the deflection) |
| `ENGINE` | engine | speed_, rpm_, torque_, coupling_ per spool (name appended), then fuel_flow, status (0: gas path solved; 1 or 2: no steady state of the gas path, the last torques act; −1: the engine does not run, before its start time or in a static analysis), then power_ per spool: power in W that the spool gives to its shaft, which is coupling_ or, for the forms `NODE` and `GEARED`, torque_ times speed_ |
| `ENGINE_GAS_PATH` | engine | air_flow, fuel_air_ratio, net_thrust, gross_thrust, then total_pressure_ and total_temperature_ at the exit of each component of the gas path (name appended); zeros while the engine does not run or has no gas-path solution |
| `GOVERNOR` | governor | speed, error, command, state, output, integral |
| `ROTOR` | rotor or propeller | thrust, torque, power, inflow, F1, F2, F3, M1, M2, M3: thrust, absorbed torque, absorbed aerodynamic power, mean axial induced velocity (stations weighted by r w), resultant force and moment about the rotor center |
| `ROTOR_STATION` | rotor or propeller, with `@STATION` (from 1) and `@BLADE` (from 1, default 1) | r, alpha, mach, cl, cd, cm, va, vt, F, dT, dQ: radius, angle of attack, Mach number, coefficients, axial and swirl induced velocities, Prandtl factor, thrust and torque per unit length |
| `ROTOR_STATION_WAKE` | rotor or propeller with a vortex wake, with `@STATION` and `@BLADE` | circulation, v1, v2, v3: circulation of the station and velocity that the lines and wakes induce there |
| `WING` | wing | F1, F2, F3, M1, M2, M3: resultant aerodynamic force and its moment about the reference point of the wing |
| `WING_STATION` | wing, with `@STATION` (from 1) | alpha, mach, speed, cl, cd, cm: angle of attack, Mach number, air speed and coefficients of the station |
| `WING_STATION_WAKE` | wing with a vortex wake, with `@STATION` | circulation, v1, v2, v3: as for a rotor |
| `WAKE_VELOCITY` | node | v1, v2, v3: velocity that all lines and wakes induce at the position of the node |
| `ENERGY` | model | kinetic, strain, gravity, total |
| `TOTAL_MOMENTUM` | model | L1, L2, L3, H1, H2, H3 (H about the origin) |

A name that is both that of a rigid body and that of a node means the rigid body, whose velocities are those of its
momenta. The velocities of a node are those of its displacement and rotation unknowns. On a rigid body the two agree
at second order in the time step.

Vectors are in analysis-frame axes unless stated. In time analyses, joint reactions and mesh outputs are the values
at the generalized-α point of each step, where they enter the equations of motion; the end-of-step multipliers of an
undamped scheme (ρ∞ = 1) can oscillate. Reading a sensor never changes the solution.

The power of the `ROTOR` sensor is the rate of the work of the blades against the airloads, −Σ (f·v + m·ω) with the
force f and the moment m of the airloads at a station, its velocity v and the angular velocity ω of its section, both
with the motion of the analysis frame. For a rotor at constant speed whose center is at rest it is the shaft power,
torque × speed. With `@FRAME_VELOCITY` (a propeller in flight) it is the shaft
power less the product of the resultant force and the flight velocity, which is the power lost to the air in still
air, so the propulsive efficiency is 1 − power/(torque × speed).

## Analyses

```
@ANALYSIS_DEFINITION {
    @ANALYSIS_NAME {STEADY} { @ANALYSIS_TYPE {STATIC} }
    @ANALYSIS_NAME {WHIRL}  { @ANALYSIS_TYPE {MODES} @EIGEN_SOLVER {SPARSE} @NUMBER_OF_MODES {40} }
}
```

Analyses run in the order of the deck. Each starts from the state of the previous one, unless it gives
`@INITIAL_STATE {INITIAL_CONDITIONS}`: the model is then built again and started from the initial conditions. The name
of an analysis starts the names of its result files, so two names that differ only in the case of letters are refused,
and so is the name `trim` in a deck with a trim and `points` in a deck with operating points.

The option `-a` runs selected analyses. An analysis that continues from the state of another needs the analyses
before it, back to the last one that starts from the initial conditions, and these run as well and write their
result files. A modal analysis among them that itself continues from another analysis leaves the state as it is and
does not run, and neither do the analyses of an engine alone. With `STEADY` (static), `WHIRL` (modes) and `RUN`
(time) in this order, `-a RUN` runs `STEADY` and `RUN`. The results of the analyses that run are those of the run of
all analyses. A trim needs its analysis among those that run. The log names the selected analyses and those that
run for their state.

| Keyword (all types) | Values | Default |
|---|---|---|
| `@ANALYSIS_TYPE` | `STATIC`, `MODES` or `TIME`; `ENGINE_FILE` or `ENGINE_PERFORMANCE` for an engine alone (below) | *required* |
| `@INITIAL_STATE` | `PREVIOUS_ANALYSIS` or `INITIAL_CONDITIONS` | `PREVIOUS_ANALYSIS` |
| `@INITIAL_MOTIONS` | `TIME` and `MODES`: `YES` starts the objects of the initial motions with their velocities, `NO` without them | `YES` from the initial conditions, `NO` after another analysis |
| `@MAXIMUM_ITERATIONS` | Newton iterations per load or time step | 50 |
| `@RELATIVE_TOLERANCE` | Newton tolerance on the updates, relative to the size of each group of unknowns | 1e-10 |

**STATIC** solves the equilibrium with all rates zero, with the load factor raised in equal steps; each step starts
from the previous solution. In a turning analysis frame this is the steady state of the rotating system. A static
analysis that comes first starts from rest, without the initial motions. Engines and governors take no part in a
static analysis: their states stay as they are, and engines apply no loads. A time analysis after it starts from
the static state with the initial values of the engine and governor states. A rotor that is to turn then either
starts with the velocities of its initial motion (`@INITIAL_MOTIONS {YES}`, below) or is driven up to its speed by a
joint with `@PRESCRIBED_ROTATION`, which a `@RELEASE_TIME` can free once the engine starts.

| Keyword | Values | Default |
|---|---|---|
| `@LOAD_STEPS` | number of equal load steps | 1 |
| `@LOAD_FACTOR` | final load factor | 1 |
| `@HOLD_ROTATIONS` | `YES`: the parts that an initial motion turns are held against a rotation about its axis | `NO` |
| `@WITHOUT_AIRLOADS` | names of the rotors, propellers and wings whose airloads are left out | none |
| `@WAKE_FILE` | `YES`: file of the vortex wakes at the end of the analysis (section "Output files") | `NO` |

The loads can hold a part that nothing else holds, as gravity holds a pendulum that hangs from a joint, and the motion
of the frame a hinged blade. The result is then the stable equilibrium that the model reaches when it is released at
rest from the position in which it is drawn and moves slowly under the loads. A note names these parts if they turn by
more than 20°. A part that is drawn in an equilibrium that is not stable, such as a pendulum above its hinge, stays
there.

An equilibrium that is not stable has a warning with the rate at which a small disturbance grows. It also shows that a
column or a shaft under an axial load is beyond its buckling load, for which the static solution is the straight state.
Models with more than 50,000 unknowns are not examined for this.

A part that turns freely has no static equilibrium of its own, because nothing resists its rotation, and the analysis
stops. The message names the parts of each motion that nothing holds, with its axis or direction, and the joints that
hold the same motion of a part, whose reactions are not determined. A gear set, for example, needs a joint with
`@PRESCRIBED_ROTATION {0}` or a torsion spring on every shaft that does not turn. With `@HOLD_ROTATIONS {YES}` one node
of each connected part of the objects of an initial motion that turns in the analysis frame does not rotate about the
axis of the motion: the first rigid body of the part or, without one, its first beam node on the axis. The log gives
the number of parts and the largest torque of these holds, which is that of the weight of an eccentric disk or of a
load torque. A rotor that a joint with a prescribed rotation drives is held by the joint. A static step moves no
journal of a law by more than half of the clearance in one iteration, so that a journal that starts in the clearance
finds its place on the bore.

A blade on a flap or a lag hinge needs no spring at the hinge in a turning frame (`@FRAME_ANGULAR_VELOCITY`): the
static state contains its tension, and a modal analysis after it gives the flap and the lag mode. The modes contain the
centrifugal and the Coriolis force of the frame, for a blade of beams and for a rigid one: a uniform rigid blade of the
length L on a hinge at the radius e gives the closed solutions Ω √(1 + 3 e / 2 L) for flap and Ω √(3 e / 2 L) for lag.

The rotors, propellers and wings named by `@WITHOUT_AIRLOADS` have no airloads in the analysis, no induced velocities
and no wake; all other loads act on them as before. The keyword serves the static state of an airplane, in which the
propeller is at rest: the airloads of its blades, which are stalled in the stream, differ entirely from those of the
flight that the time analysis computes. The next analysis applies all airloads again. A time or modal analysis then
starts with the induced velocities and the wakes that belong to the static state.

**Turning parts in a static state.** `@INITIAL_MOTIONS {YES}` in a time or modal analysis that continues from a static
analysis adds the initial motions to the static state:

```
@ANALYSIS_DEFINITION {
    @ANALYSIS_NAME {REST} { @ANALYSIS_TYPE {STATIC} @HOLD_ROTATIONS {YES} }
    @ANALYSIS_NAME {RUN} { @ANALYSIS_TYPE {TIME} @INITIAL_MOTIONS {YES} @TIME_STEP {5e-5} @FINAL_TIME {1} }
}
```

The velocity of every node of the objects relative to the analysis frame is that of the motion at the initial
position of the node, turned with the rotation of the node in the static state. A shaft therefore turns about its
deflected axis, and its deflection under the weight does not turn with it. For a rotor of 14 kg on two bearings this
state is steady: with 0.86° of rotation per step its deflection of 0.016 mm changes by 3.9e-5 of itself in 0.05 s and
by a quarter of that with half the step, whereas a run from the undeformed state oscillates with the amplitude of the
deflection. Without the static analysis a journal in a squeeze-film damper without a spring starts at the center of the
bore and sinks through the film to its place. A modal analysis with `@INITIAL_MOTIONS {YES}` gives the whirl about the
static state, for example with the stiffness of a contact that the weight closes, and leaves the state as it is. The
blades of a propeller bend under their rotation and their airloads, so a run that starts from the static state of a
propeller at rest begins with an oscillation of its blades.

**MODES** linearizes the equations about the current state (including its rates) and solves for the eigenvalues
s = σ + iω. Damping ratio and frequency are −σ/|s| and |ω|/2π. The states of a Peters-He wake add eigenvalues of large
damping near the origin; a larger `@NUMBER_OF_MODES` or a shift near the frequency of interest finds the modes of the
structure. Vortex wakes stay at their places (section "Vortex wakes"). The constraints of the joints have no finite
eigenvalue, and the program leaves out the large values that roundoff gives for them.

Loads change the frequencies: gravity holds a pendulum, centrifugal forces stiffen a blade, and tension stiffens a rod.
Their stiffness comes from the internal forces of the state about which the analysis linearizes, so a `STATIC` analysis
with the same load factor comes before it. Without one, the analysis starts from the undeformed model without internal
forces. With `@FREQUENCY_RANGE` the program then computes the frequencies in equilibrium as well, and a warning gives
the first one that differs by more than 1 %. If the loads change the frequencies and no equilibrium is found, the
warning names the motions that nothing holds. This check leaves out models with rotors and wings.

A state that is not stable, such as that of an inverted pendulum or of a rod beyond its buckling load, has a positive
real eigenvalue. The list of a frequency range has no real eigenvalues; a warning gives the largest positive one, for
any range.

| Keyword | Values | Default |
|---|---|---|
| `@LOAD_FACTOR` | load factor of the linearization | 1 |
| `@EIGEN_SOLVER` | `DENSE` (all eigenvalues, small models) or `SPARSE` (shift-invert Krylov–Schur) | `DENSE` |
| `@NUMBER_OF_MODES` | eigenvalues written (dense: all if 0) or computed (sparse: *required*) | 0 |
| `@SHIFT` | shift: the eigenvalues nearest to it are found (sparse: re, im; dense: real only) | 0, or as described below for a model with eigenvalues at zero |
| `@FREQUENCY_RANGE` | ω₀, ω₁: all modes with a circular frequency between the two values in rad/s, in place of a solver, a number of modes and a shift | none |
| `@KRYLOV_VECTORS` | Krylov basis size (0: max(2n + 20, 40)) | 0 |
| `@EIGEN_TOLERANCE` | convergence tolerance of the sparse solver | 1e-12 |
| `@EIGEN_RESTARTS` | restarts of the sparse solver | 300 |
| `@MODE_SHAPES` | number of mode shapes to write (one of each conjugate pair) | 0 |
| `@STEADY_SPIN` | `YES`: linearization about the steady spin of the parts that turn in the analysis frame (below) | `NO` |

The shift must not be an eigenvalue. A model with a part that turns or moves freely, such as a drive train on its
bearings, has eigenvalues at zero. Without `@SHIFT` the program then takes a negative real shift, the first of −1,
−3.16, −10, … −10⁴ with which the equations can be solved accurately, and states it in the log. A given shift at an
eigenvalue is refused, and one so near to an eigenvalue that the results lose digits is noted in the log.

With `@FREQUENCY_RANGE` the analysis lists one eigenvalue of each conjugate pair, in the order of the frequencies. The
eigenvalues of motions that do not oscillate, those at zero included, are left out. A note names the parts that move
without a restoring force and their axis. For geared parts it adds the ratio of their speeds: a gear train is free to
turn as it does in operation, a planetary stage with a fixed ring included, and this motion strains no mesh. A range
without a mode gives a warning. The program selects the solver and the shift. A model with up to 400 rate unknowns is
solved completely. For a larger one the sparse solver finds the eigenvalues nearest to the middle of the range, and
their number is doubled until the farthest one lies 1.25 times as far from it as the ends of the range. A mode whose
decay rate or growth rate exceeds 0.75 of half the width of the range can therefore be left out. The log gives the
solver and the number of eigenvalues computed.

**Gear meshes.** The linearization takes the mesh at the angle of its state: the stiffness k(θ) and the transmission
error e(θ) at this angle, and no stiffness while the flanks of a pair with backlash are apart. For the modes with the
mean mesh stiffness, give the pair with `@MESH_STIFFNESS` alone.

**Whirl of rotors that spin in the analysis frame.** A rotor that spins in the analysis frame on bearings with
`@FREE_ROTATION {YES}` is in a steady motion and not at rest. Its rotation unknowns grow and its momenta turn with
its sections, so the equations frozen at one instant are not those of its small motions, and their eigenvalues are
not the whirl eigenvalues: for the rotor of `tests/decks/rotor_whirl_inertial.rdk` at 1000 rad/s they give the two
lowest modes at 178 and 509 rad/s where the whirl modes are at 277 and 332 rad/s. `@STEADY_SPIN {YES}` linearizes
about the steady spin. The perturbations are then measured in analysis-frame axes, in which the equations of a rotor
that is symmetric about its spin axis are constant. The eigenvalues are those of the whirl as seen in the analysis
frame, and the mode shapes are the displacements and rotations in that frame: a forward whirl about +x turns from +y
to +z. Parts that do not turn enter as in the default linearization, so the rotors of an engine can spin at different
speeds in a casing on mounts. Bearings, casings and supports may have unequal and cross-coupled coefficients, which
the analysis in a turning frame with `@STATIONARY` bearings does not allow. The axes of a spring turn with its node
a, so the casing or the ground is node a of a bearing and the rotor is node b.

The state must be a steady spin: the initial conditions of a balanced rotor with an initial motion about its axis, or
the end of a time analysis at constant speed. Each turning part must be symmetric about its spin axis, which means
sections with equal properties in the two directions across the axis and rigid bodies with equal transverse inertias
and the mass center on the axis. The log gives the largest angular velocity in the analysis frame and the largest
relative change of a section or body matrix under a rotation about the spin axis, and it warns when that change
exceeds 1e-3. The equations of a part that is not symmetric vary with its angle (a shaft with unequal bending
stiffnesses, a propeller), and the analysis then gives the eigenvalues of the equations at the current angle.
Without the option the log notes that parts turn in the analysis frame.

The eigenvalues near the shift are the accurate ones. The dense solver computes all eigenvalues from one
factorization at the shift, and the roundoff error of an eigenvalue grows with its distance from the shift and with
the size of the model. For the test propeller with 16 elements per blade (576 states) the real parts from the dense
solver differ from those of the sparse solver with a nearby shift by less than 4e-5 1/s below 2e4 rad/s, by up to
0.3 1/s below 2e5 rad/s, by up to 53 1/s below 1e6 rad/s and by up to 1e3 1/s above; with 4 elements per blade (144
states) the largest difference is 0.04 1/s. The real part of a high-frequency mode is therefore to be confirmed with
the sparse solver and a shift near that mode: two sparse solutions with shifts 0.4 percent below and above a mode
agree within 0.24 1/s (6e-7 of the frequency) over the whole spectrum of these models.

Small positive real parts can have these origins. A beam under a static load in a turning analysis frame has real
parts of opposite signs on pairs of modes, which are a discretization error. On the modes that the mesh resolves they
decrease with the square of the element length, and on the modes of the scale of one element they stay small (up to
0.07 1/s for the test propeller with 4, 8 and 16 elements per blade).
The quasi-steady airloads have no damping in pitch rate, so a torsion mode can have a small positive real part
(first torsion mode of the test propeller with 8 elements per blade +0.02 1/s, a damping ratio of −3e-6), which
`@UNSTEADY_AIRLOADS {YES}` changes to −4.8 1/s. Modes in which single elements shear have larger positive real parts
only with `@NODE_LOADS {LINEAR}` (rotor definition).

**TIME** integrates the equations by the generalized-α method.

| Keyword | Values | Default |
|---|---|---|
| `@TIME_STEP` | time step | *required* |
| `@FINAL_TIME` | end time; an analysis that continues another time analysis starts at the end time of that one, so its own is larger; the number of steps is the nearest integer to (end − start)/step | *required* |
| `@SPECTRAL_RADIUS` | ρ∞ in [0, 1]: 1 no numerical damping, smaller values damp the highest frequencies | 0.6 |
| `@START_PROCEDURE` | `YES`: the initial rates are converted into the rates of the generalized-α method by a short trapezoidal step, and the rates of beam momenta that the equations at the initial state leave free are taken from two short steps (no effect for ρ∞ = 1) | `YES` |
| `@OUTPUT_EVERY` | output every n steps (the last step is always written) | 1 |
| `@LOAD_FACTOR` | time function: load factor | 1 |
| `@JACOBIAN_UPDATE` | when the Newton Jacobian and its LU factors are formed: `EVERY_ITERATION` (Newton's method), `EVERY_STEP` (at the first iteration of each step, then reused within the step) or `AS_NEEDED` (reused over iterations and steps) | `EVERY_ITERATION` |
| `@JACOBIAN_RATE` | with reuse, a new Jacobian is formed at the iteration after an update larger than this fraction of the update before it | 0.5 |
| `@SPEED_CURVES` | `{ @ANGLE {...} @RECORD {...} ... }`: curves of sensor values against the speed of a rotor (below) | none |
| `@WAKE_FILE` | `YES`: file of the vortex wakes at the end of the analysis (section "Output files") | `NO` |

A time analysis that comes after a static analysis starts from the static solution, with the rates computed from the
equations. A time analysis that comes after another one continues it without a new start.

**Curves against speed.** A time analysis in which a rotor runs up or down can reduce sensor values to curves against
the speed of the rotor, as the run-ups of the lateral model do:

```
@ANALYSIS_NAME {UP} {
    @ANALYSIS_TYPE {TIME} @TIME_STEP {5e-5} @FINAL_TIME {2} @OUTPUT_EVERY {4}
    @SPEED_CURVES {
        @ANGLE {ROTOR_ANGLE.angle}
        @RECORD {DISK, DISK.u2, DISK.u3} @RECORD {BEARING, B1_F.f2, B1_F.f3}
        @ECCENTRICITY {DAMPER, DAMPER_L.eccentricity} @CONTACT {RUB, RUB_L.normal}
        @SPEED_BIN {20} @MINIMUM_1X_SPEED {50}
    }
}
```

| Keyword of `@SPEED_CURVES` | Values | Default |
|---|---|---|
| `@ANGLE` | sensor value `<sensor>.<component>` that is the angle of a rotor counted over full turns, such as the angle of a `JOINT_ANGLE` sensor | *required* |
| `@SPEED_RATIO` | speed ratio r of that rotor: the angle φ of the reference rotor is the sensor value divided by r | 1 |
| `@RECORD` | `name, value_y, value_z`: two sensor values that are the components of a vector across the rotor axis (repeatable) | |
| `@ECCENTRICITY` | `name, value`: a sensor value with the curves `.max` and `.min`, such as an eccentricity ratio (repeatable) | |
| `@CONTACT` | `name, value`: a sensor value with the curves `.max` and `.contact`, such as the normal force of a contact (repeatable) | |
| `@SHAFT_ANGLE` | `name, value`: the angle of another rotor, for a synchronous curve `.1x.<name>` of every record (repeatable) | none |
| `@SPEED_BIN`, `@CURVE_METHOD`, `@LOWPASS_FREQUENCY`, `@MINIMUM_1X_SPEED`, `@EDGE_TIME`, `@CURVES_FROM_TIME`, `@MAXIMUM_BIN_SPEED` | as for the run-ups of the lateral model | as there |

The block needs at least one record. The samples are the output points of the analysis, so `@OUTPUT_EVERY` sets their
rate; the last step is a sample only if it is an output point of that rate. The reference speed is the rate of φ,
taken from the samples by differences of second order, which are exact for a constant acceleration. The curves, their
methods and the file `<analysis>_curves.csv` are those described for the run-ups of the lateral model. The
demodulation needs more than 15 samples and a filter frequency below half the sample rate. A speed that is constant
during a run should not be the edge of a speed bin, because the differences then place the samples on either side.

A rotor that turns in a non-rotating analysis frame sets the time step by its number N of steps per turn. The balance
equations are taken at the generalized-α point of each step, at which the state is interpolated between the two ends
of the step, so the thrust and the torque at a given pitch and speed are low by an error of second order in 2π/N: for
the test propeller with the Peters-He wake the thrust is low by 0.09 % with 90 steps per turn, 0.02 % with 180 and
0.006 % with 360. The sensors give the airloads of the state at the end of the step, which are not exactly those of
the balance equations. The difference is largest with the Peters-He wake, whose states of the blade-number harmonic
oscillate in the non-rotating frame and are interpolated as well: the torque that the drive balances is larger than
the torque of the `ROTOR` sensor by 0.05 % with 90 steps per turn, 0.02 % with 180 and 0.005 % with 360 (test
propeller, three blades, ρ∞ = 0.6). With ρ∞ < 1 the method does not conserve the angular momentum of a mass whose
nodes move on a circle exactly: the mean drive torque of beams of polar inertia J about the axis at the speed Ω
differs from the rate of their angular momentum by c J Ω² (2π/N)³, with c = −0.006 for ρ∞ = 0.6, −0.002 for 0.9,
+0.023 for 0.3 and zero for 1. The coefficient changes by less than 10 % between 2 and 32 elements and with ten times
the bending stiffness. A rigid body on a node at the radius r has a difference of the same order (c = −0.002 for
ρ∞ = 0.6 and 0.9, +0.062 for 0.3, with J = m r²). A rigid body whose node is on the axis has none.

With a reused Jacobian, an iteration assembles only the residual and solves with the stored LU factors, which takes
a few percent of the time of a Newton iteration on models with beams and rotor aerodynamics. More iterations are needed
per step, but the time analyses of the drive-train examples run 3 to 14 times faster with `AS_NEEDED`, which their decks
use. A step that does not
converge within `@MAXIMUM_ITERATIONS` with a reused Jacobian is repeated by Newton's method. The convergence test is
the same, so each converged step differs from that of Newton's method by the error left after the last update, which
is of the order of the update tolerance (`@RELATIVE_TOLERANCE`); over many steps of a lightly damped system these
differences can add up. In the example decks the results differ by less than 2e-6 of the range of each output and by
less than 0.2 percent of the change made by reducing the time step to half its value. A repeated step takes the time
of the attempt with the reused Jacobian and of a Newton solve, so `@MAXIMUM_ITERATIONS` must leave room for the
additional iterations: the default (50) does, whereas a limit of a few iterations can make the analysis slower than
Newton's method. The log gives the number of Jacobians formed and of steps repeated. Iterations with a reused Jacobian
are mostly residual evaluations, which become much slower when a component that is zero in theory decays to subnormal
values. `rotordyn` therefore flushes subnormal numbers to zero unless `--subnormals` is given (with that option the
held-pitch fuel-cut example takes about twice as long).

### Engine analyses

Two analysis types treat an engine alone. They use neither the multibody model nor its state, take none of the
keywords above except `@ANALYSIS_TYPE`, and may stand in a deck that defines only an engine model.

```
@ANALYSIS_DEFINITION {
    @ANALYSIS_NAME {TURBOSHAFT_FILE} { @ANALYSIS_TYPE {ENGINE_FILE} @ENGINE_MODEL {TURBOSHAFT} }
    @ANALYSIS_NAME {RATING} {
        @ANALYSIS_TYPE {ENGINE_PERFORMANCE} @ENGINE_MODEL {TURBOSHAFT} @SPOOL_SPEEDS {FREE, 20000 * RPM}
        @ALTITUDES {0, 3000, 6000} @MACH_NUMBERS {0, 0.3}
        @LIMIT {TEMPERATURE, BRN, 1250} @LIMIT {SPEED, GG, 40000 * RPM} @LIMIT {POWER, PT, 700e3}
        @CORRECTED_FUEL_FLOW_RANGE {0.02, 0.10} @FUEL_FRACTIONS {0.9, 0.8, 0.7, 0.6}
    }
}
```

**ENGINE_FILE** writes the engine model named by `@ENGINE_MODEL` as the engine file `<analysis>.gpe`. The file gives
the same results as the engine model, in this program (`@ENGINE_FILE`) and in the gas-path library. The one exception
is an `@OFFTAKE_POWER` without `@OFFTAKE_SPEED`, which the file holds as the torque at the reference speed.

**ENGINE_PERFORMANCE** finds steady states of an engine at flight conditions. The speed of each spool is given, or
found from zero net torque (`FREE`), where the net torque is the torque of the turbines less that of the compressors
and the offtake. A spool at a given speed delivers its net torque, which the result file lists with the power. The
fuel flow is given, found from limits, or found from zero net torque of a spool whose speed is given.

| Keyword | Values | Default |
|---|---|---|
| `@ENGINE_MODEL` or `@ENGINE_FILE` | engine model of the deck, or engine file (its spools are named 1, 2, ...) | *required* |
| `@SPOOL_SPEEDS` | one entry per spool: its speed, or `FREE` | *required* |
| `@ALTITUDES` | pressure altitudes; every altitude is combined with every Mach number | 0 |
| `@MACH_NUMBERS` | flight Mach numbers | 0 |
| `@TEMPERATURE_OFFSET` | offset from the standard-day temperature | 0 |
| `@FUEL_FLOWS` | fuel flows, computed in the order given, each state starting from the one before it | |
| `@LIMIT` | `{kind, component or spool, value}`, one block per limit (instead of `@FUEL_FLOWS`) | |
| `@BALANCED_SPOOL` | spool with a given speed whose net torque is zero at the fuel flow to be found (instead of `@FUEL_FLOWS` and `@LIMIT`) | |
| `@CORRECTED_FUEL_FLOW_RANGE` | lowest and highest fuel flow of the search at sea level static, with `@LIMIT` and `@BALANCED_SPOOL` | from the compressor map |
| `@FUEL_FRACTIONS` | fractions (between 0 and 1) of the fuel flow of the limit point at which steady states are added | none |
| `@SCAN_STEPS` | steps of the scan of the fuel flow range | 16 |

| Limit kind | Limited quantity |
|---|---|
| `TEMPERATURE`, `PRESSURE` | total temperature, total pressure at the exit of a component |
| `CORRECTED_SPEED` | corrected speed of a compressor or turbine |
| `SPEED`, `POWER`, `TORQUE` | speed, delivered power, delivered torque of a spool |

With limits, the analysis finds at every flight condition the fuel flow at which the first limit is reached, with all
other limited quantities below their limits. The fuel flow range is given for sea level static on a standard day and
is multiplied by δ√θ of the total state of the free stream at each flight condition. The range is scanned upward from
its lowest value, each steady state starting from the one before it, and the crossing is refined until the limited
quantity agrees with its limit to 12 digits. The steady states of `@FUEL_FRACTIONS` come next, from the largest
fraction down. The lowest fuel flow of the range must give a steady state below all limits.

With `@BALANCED_SPOOL` the analysis finds at every flight condition the fuel flow at which the named spool runs by
itself at its given speed, for example the idle point of a jet engine. The range is multiplied by the same factor. The
net torque of the spool must have different signs at the two ends of the range, which is then divided in two until
the fuel flow is found to its last digits. Near idle the maps of an engine can give more than one steady speed at one
fuel flow. A point at a known speed is then found with `@BALANCED_SPOOL`, whereas a `FREE` spool with a limit on its
speed can end at another steady state or at none.

Without `@CORRECTED_FUEL_FLOW_RANGE` the range is 0.2 to 4 percent of the largest air flow of the first compressor map
at the reference speed of its spool. It is scanned from the first of 19 equal steps that has a steady state, because
a free gas generator can have none at the lowest fuel flows. Where the next state is not found from the last one, the
step is halved. For a balanced spool the search is between the two steps at which its net torque changes its sign.

The result file `<analysis>.csv` has one row per steady state: the flight condition, the fuel flow, with limits the
fraction and the name of the limit reached (`<kind>_<name>`, or `NONE` in the rows of the fractions), the status,
speed, net torque and power of each spool, air flow, fuel-air ratio, net and gross thrust, the ambient state and
flight speed, and the total state at the engine face. For each component it gives the exit total pressure and
temperature, and for each map the position on the speed line (`line_parameter`, 0 at the first point and 1 at the
last one; for a turbine linear in the expansion ratio), the corrected speed and flow, the pressure or expansion
ratio, the isentropic efficiency, the torque on the gas, `in_map` (1 inside the table, 0 on its linear continuation)
and the total temperature at the inlet (`inlet_temperature`; for a turbine at whose inlet bled air returns, that of
the mixture, from which the efficiency is computed as well).

| Status | Meaning |
|---|---|
| 0 | steady state found; with limits: limit point found |
| 1 | the speeds of the free spools did not converge |
| 2 | no matched gas path at this fuel flow |
| 3 | a limit is exceeded at the lowest fuel flow of the range |
| 4 | no limit is reached, and no steady state exists above the fuel flow written |
| 5 | no limit is reached at the highest fuel flow of the range |
| 6 | the net torque of the balanced spool has one sign over the range |

Rows with status 1 or 2 hold no gas-path values. Rows with status 3, 4 or 5 hold the steady state at the fuel flow
written, and the steady states of the fractions are not computed. A row with status 6 holds the state of the end of
the range with the smaller net torque.

### Parameter study

```
@PARAMETER_STUDY { @PARAMETER {OMEGA} @VALUES {0, 300, 1000, 3000} }
```

runs all analyses once for each value of the parameter, with the model built again each time. The result files
then begin with a column holding the parameter value. A `@RESULT_NAME` gives its result for each value of the
parameter, so one run shows, for example, the first critical speed against the stiffness of a bearing.

### Trim

```
@TRIM {
    @PARAMETERS {ALPHA, ELEVATOR} @STEPS {0.5 * DEG, 1 * DEG}
    @ANALYSIS_NAME {STEADY} @SENSOR_VALUES {HOLD.F3, HOLD.M2} @TOLERANCES {1, 1}
}
```

finds the values of parameters for which sensor values of one analysis reach their targets, for example the angle of
attack and the tail incidence for which the reactions of the joint that holds an aircraft vanish. The deck is run
with the starting values of the parameters (their values in `@PARAMETERS`, or those given on the command line), then
once for each parameter with that parameter raised by its step, which gives the sensitivities of the sensor values.
Newton steps on the parameters come next. After a step that lowers the largest ratio of error to tolerance to half
or less, the sensitivities are updated from the step itself (Broyden's update); otherwise they are formed again. A
step that raises the ratio is cut in half, up to three times. The iteration ends when every sensor value lies within
its tolerance of its target.

| Keyword | Values | Default |
|---|---|---|
| `@PARAMETERS` | trim parameters | *required* |
| `@STEPS` | steps of the parameters for the sensitivities | *required* |
| `@MAXIMUM_CHANGES` | largest change of each parameter in one Newton step; a larger step is scaled down as a whole | none |
| `@ANALYSIS_NAME` | `STATIC` or `TIME` analysis whose sensor values are taken | *required* |
| `@SENSOR_VALUES` | one sensor column `<sensor>.<component>` per parameter | *required* |
| `@TARGETS` | target of each sensor value | 0 |
| `@TOLERANCES` | tolerance of each sensor value | *required* |
| `@AVERAGING_TIME` | `TIME` analysis: the sensor values are means over the output points of this duration at the end of the analysis | last output point |
| `@MAXIMUM_ITERATIONS` | Newton steps | 20 |

The sensor values of a `STATIC` analysis are those of its last load step. For a periodic response, such as an
aircraft with a turning propeller, `@AVERAGING_TIME` is a whole number of periods, and the analysis must be long
enough for the starting transient to decay. Parameters defined after a trim parameter are evaluated again with its
new value. The sensitivities must be regular: a sensor value that no parameter changes, or two parameters with the
same effect, stop the run with a message. The result files are those of the last run of the iteration, and
`trim.csv` holds one row per iteration with the parameters, the sensor values and the largest ratio of error to
tolerance. With a parameter study the trim is repeated for each value of the study, starting from the trimmed
parameters of the value before; the runs of the iteration then write no result files, and the trimmed state is run
once more to write them.

With the option `-j N`, the runs that give the sensitivities are made at the same time, up to `N` of them, and those of
the first Newton step start together with the first run. With `N` of 4 or more, a trim of three parameters that
converges in one Newton step takes the time of two runs instead of five. The results and the order of the log are the
same as with one thread.

## Output files

| File | Content |
|---|---|
| `report.html` | report of the run with the results, a picture of the model, graphs and tables; one file that needs no other file and no connection to the internet |
| `results.csv` | the values of `@RESULT_DEFINITION`: name, value, unit, label, and for a comparison the reference value and its source; with a parameter study a row for each value of the parameter, which is the first column |
| `log.txt` | model summary, parameters, notes, per analysis the Newton iterations (with Jacobian reuse also the Jacobians formed), eigenvalues and wall time; an error that stops a run is written at its end |
| `<analysis>.csv` | STATIC: one row per load step (column `load_factor`); TIME: one row per output time (column `time`); then the sensor columns |
| `<analysis>_nodes.csv` | STATIC: position, displacement and rotation vector of every node at the last load step |
| `<analysis>_eigenvalues.csv` | MODES: mode, real, imag, frequency_hz, damping_ratio |
| `<analysis>_curves.csv` | TIME with `@SPEED_CURVES`: one row per speed bin, with the columns of the curves file of the lateral run-ups (below) |
| `<analysis>_wake.csv` | STATIC and TIME with `@WAKE_FILE`: line, layer, age, edge, x1, x2, x3, strength: positions of the trailing vortices of each lifting line at the layers of its wake (layer 0 on the line, edges from 0 at the start of the line) and the strength of each one up to the next layer |
| `points.csv` | with operating points: one row with the quantities of all points (columns `<point>_<quantity>`) |
| `trim.csv` | with `@TRIM`: one row per iteration with the trim parameters, the sensor values and the largest ratio of error to tolerance |
| `<analysis>.gpe` | ENGINE_FILE: engine file of the engine model |
| `<analysis>.csv` | ENGINE_PERFORMANCE: one row per steady state (columns in the section on engine analyses) |
| `<analysis>_shapes.csv` | MODES with `@MODE_SHAPES`: per mode and node the position and the complex displacements and rotations (real and imaginary parts), scaled so that the largest displacement component is 1; in a mode whose displacements are below 10<sup>-6</sup> of the largest rotation times the model size (torsion, free rotation), the largest rotation component is 1 |

Numbers are written with 17 significant digits, so a file can be read back without loss.

## Lateral model of rotors

A deck that holds one of the definitions `@SHAFT_DEFINITION`, `@POINT_BODY_DEFINITION`, `@DISK_DEFINITION`,
`@LINK_DEFINITION`, `@UNBALANCE_DEFINITION` or `@PROFILE_DEFINITION` defines a lateral model instead of a multibody
model. The deck `examples/simple_rotor.rdk` is a short complete example and a template for other rotors. The lateral
model is the linear model of rotordynamics: shafts and casings in bending with disks, bearings and mounts, described in
the fixed frame. Its analyses give Campbell diagrams, mode shapes, unbalance and frequency responses and critical
speeds. Two further analyses integrate the model in time along a speed schedule: a run-up of the linear model, and a
run-up in which links have nonlinear laws such as squeeze-film dampers and contacts with a clearance. A deck of the
lateral model can also hold the thermal model of one shaft: three more analyses give the bow of a rotor that cools at
rest after a shutdown, the range of this bow over the uncertain inputs, and the response of the bowed rotor when it is
started again.

The syntax, the numeric expressions, `@PARAMETERS`, `@INCLUDE`, the parameter study and the command-line options are
those described above. The blocks `@SENSOR_DEFINITION` and `@ANALYSIS_DEFINITION` take the keywords of this section,
and the other blocks of the multibody model are refused, except for operating points and the information, results and
graphs of the deck.

### Conventions and units

The shafts lie along the x axis. Each node has four unknowns: the displacements v and w along y and z, and the slopes
θ = dv/dx and β = dw/dx. A shaft or point body turns about +x at its speed ratio times the reference speed Ω, which the
analyses vary. The ratio is 1 for the reference rotor, 0 for a part that does not turn and negative for a rotor that
turns the other way. A rotor whose speed is not proportional to the reference speed has, in place of the ratio, a
constant spin speed or a table of its spin speed against the reference speed. A forward whirl turns from +y to +z. The
equations of motion are

```
M q'' + D(Ω) q' + K(Ω) q = f,     D(Ω) = C(Ω) + Ω G + Σ ω_b(Ω) G_b
```

where G holds the polar inertia of each turning part times its speed ratio, and G_b the polar inertia of a body b
whose spin speed ω_b is a constant or comes from a table. K and C depend on Ω only through links with a speed table or
a power law of the speed. A harmonic motion is written q(t) = Re(Q e^(iωt)) with the complex amplitude Q.

Any consistent set of units may be used. Speeds and frequencies are given in rad per unit time (`6000 * RPM`,
`2 * PI * 50`) and phases in rad (`30 * DEG`). The result files give speeds and excitation frequencies in the same unit,
and the frequencies of the modes also in cycles per unit time (columns `frequency_hz`).

### Operating points

A deck of the lateral model can hold flight points and engine points (section "Operating points" above). An engine
point gives, for example, the speed and the gas temperatures at idle for the films of the running engine:

```
@ENGINE_POINT_DEFINITION {
    @ENGINE_POINT_NAME {IDLE} {
        @ENGINE_FILE {turboshaft.gpe} @SPOOL_SPEEDS {FREE, 20900 * RPM} @FUEL_FLOWS {0.0157}
    }
}
@PARAMETERS {
    @OMEGA {IDLE_speed_1}  @T3 {IDLE_CMP_total_temperature - 273.15}  @P3 {IDLE_CMP_total_pressure}
}
```

### `@MATERIAL_DEFINITION`, `@MATERIAL_NAME`

| Keyword | Values | Default |
|---|---|---|
| `@YOUNG_MODULUS` | E > 0 | *required* |
| `@POISSON_RATIO` | ν in (−1, 0.5]; the shear modulus is G = E / (2 (1 + ν)) | *required* |
| `@DENSITY` | ρ ≥ 0 | *required* |

### `@PROFILE_DEFINITION`, `@PROFILE_NAME`

A profile is the section of a body of revolution through its axis. A shaft takes its segments and disks from a
profile, and the thermal model its sections and its mesh. A profile is given by its outline, or by a table of sections
as a CAD program gives them.

The outline is a closed loop of straight lines and circular arcs in the half plane x, r:

```
@PROFILE_DEFINITION {
    @PROFILE_NAME {WHEEL} {
        @OUTER {0, 0.02, 0.10, 0.02, ARC, 0.12, 0.04, 0.10, 0.04, CCW, 0.12, 0.08, 0.15, 0.08, 0.15, 0.02, 0.30, 0.02}
        @BORE {0, 0.01, 0.30, 0.01}
    }
}
```

| Keyword | Values | Default |
|---|---|---|
| `@OUTER` | line of the outer contour from one end of the body to the other | *required*, or `@OUTLINE` |
| `@BORE` | line of the bore between the same two ends | a solid body |
| `@OUTLINE` | closed outline, in place of the two lines; the last point is joined to the first | |
| `@CAVITY` | closed outline of a cavity inside the metal, such as the inside of a welded drum (repeatable) | none |

A line is a list of items: a point `x, r`, joined to the item before it by a straight line, or an arc
`ARC, x, r, xc, rc, CCW` (or `CW`) to the point x, r about the center xc, rc, counter-clockwise or clockwise in the
plane with x to the right and r upward. A step is two points with the same x. The bore line must lie below the outer
line. A contour with more than one radius at a station, such as the undercut of a drum, is drawn with `@OUTLINE`. The
breakpoints of a profile are the corners of its outline and the points at which an arc is normal to the axis. A cavity
that is closed on all sides has an outline of its own, away from the axis. Its walls exchange no heat in the thermal
model: the films act on the outside of the body only.

A table of sections describes a body whose outline is not known, for example a CAD solid with bolt holes or blades,
from the areas of cuts normal to the axis:

```
@PROFILE_NAME {DRUM} {
    @SECTION_SPAN { @X {0, 0.05} @AREA {1.2e-3} @INERTIA {2.1e-7} @OUTER_RADIUS {0.022} @INNER_RADIUS {0.01} }
    @SECTION_SPAN { @X {0.05, 0.09} @STATIONS {0.055, 0.07, 0.085} @AREA {1.4e-3, 2.0e-3, 2.6e-3}
        @INERTIA {2.6e-7, 5.0e-7, 8.3e-7} @OUTER_RADIUS {0.024, 0.028, 0.032} @INNER_RADIUS {0.01, 0.01, 0.01} }
}
```

| Keyword of `@SECTION_SPAN` | Values | Default |
|---|---|---|
| `@X` | x0, x1: ends of the span; the spans must join without a gap or an overlap | *required* |
| `@STATIONS` | increasing positions of the cuts inside the span | its middle |
| `@AREA`, `@INERTIA` | area and second moment of area about a diameter of each cut | *required* |
| `@OUTER_RADIUS`, `@INNER_RADIUS` | largest and smallest radius of the metal of each cut | *required* |
| `@ROUNDED` | `YES` for a span with a surface that is normal to the axis at an end, such as a fillet | `NO` |

Between the cuts of a span each value is that of the polynomial through all of them, so a cylinder needs one cut, and
a cone with a cylindrical bore five: its second moment of area is a polynomial of the fourth degree in x. The best
positions are the Gauss points of the span. In a rounded span the polynomial is one in t with
x = x0 + (x1 − x0) (1 − cos πt) / 2, because the radius of a fillet varies like a square root at its end.

### `@SHAFT_DEFINITION`, `@SHAFT_NAME`

A shaft is a beam along x made of segments of constant section. It is a rotor shaft, or a casing or another part
that does not turn.

```
@SHAFT_DEFINITION {
    @SHAFT_NAME {ROTOR} {
        @SPEED_RATIO {1} @ELEMENT_LENGTH {0.02} @MATERIAL_NAME {STEEL}
        @SEGMENT { @X {0, 0.4} @OUTER_DIAMETER {0.05} }
        @SEGMENT { @X {0.4, 1.0} @OUTER_DIAMETER {0.08} @INNER_DIAMETER {0.04} }
    }
}
```

| Keyword | Values | Default |
|---|---|---|
| `@SPEED_RATIO` | spin speed divided by the reference speed | one of these three is required |
| `@SPIN_SPEED` | constant spin speed, which is not zero | |
| `@SPIN_TABLE` | `{ @SPEED {...} @SPIN {...} }`: spin speed at two or more increasing reference speeds | |
| `@ELEMENT_LENGTH` | element length h aimed at | *required* |
| `@SEGMENT` | one segment (repeatable); the segments must join without a gap or an overlap | at least one, or `@PROFILE` |
| `@MATERIAL_NAME`, `@SHEAR_COEFFICIENT` | values for all segments that do not give their own | |
| `@PROFILE` | profile that gives the segments and disks of the shaft, as described below | |
| `@STATIONS` | additional node positions | none |
| `@ROLE` | name of the group in which the kinetic-energy shares of the modes are added | `ROTOR` for a shaft that turns, else `STATOR` |

The spin of a shaft is given in one of three ways. `@SPEED_RATIO` suits rotors that turn in a fixed ratio to the
reference rotor, such as two shafts joined by gears. `@SPIN_SPEED` gives a rotor that turns at one speed while the
reference speed varies, such as a power turbine at its governed speed while the gas generator runs up. `@SPIN_TABLE`
gives any other running line of a rotor against the reference speed:

```
@SHAFT_NAME {POWER_TURBINE} { @SPIN_SPEED {20000 * RPM} ... }
@SHAFT_NAME {LOW_SPOOL} { @SPIN_TABLE { @SPEED {0, 20000 * RPM, 40000 * RPM} @SPIN {0, 6000 * RPM, 15000 * RPM} } ... }
```

The spin speed of a table is interpolated linearly between its points and is constant outside them. A negative spin
speed turns the rotor backward. The disks of a shaft turn with it.

| Keyword of `@SEGMENT` | Values | Default |
|---|---|---|
| `@X` | x0, x1 with x1 > x0 | *required* |
| `@MATERIAL_NAME` | material of the segment | that of the shaft, else *required* |
| `@OUTER_DIAMETER`, `@INNER_DIAMETER` | solid or hollow circular section: A = π (Do² − Di²) / 4, I = π (Do⁴ − Di⁴) / 64 | inner diameter 0 |
| `@AREA`, `@INERTIA` | area A and diametral second moment I, in place of the diameters | |
| `@POLAR_INERTIA` | polar second moment Ip of the gyroscopic terms | 2 I |
| `@STIFFNESS_INERTIA` | second moment Ik of the bending stiffness E Ik | I |
| `@STIFFNESS_AREA` | area Ak of the shear stiffness κ G Ak | A |
| `@SHEAR_COEFFICIENT` | κ, or `COWPER`: the value of Cowper (1966) for the ring with the area and the second moment of area of the section | that of the shaft, else 0.9 |

The mass per length is ρ A, the rotary inertia per length ρ I and the polar inertia per length ρ Ip. A section whose
mass and stiffness do not come from one geometry (a bladed drum, a stiffened casing) is given by `@AREA`, `@INERTIA`
and the stiffness values.

The lamination stack of a motor, magnets and loose sleeves add mass and inertia over a length but no stiffness. With the
area A_S, the second moment I_S and the density RHO_S of the shaft, and A_P, I_P and RHO_P of the part around it, the
segment over the length of the part is

```
@SEGMENT { @X {X0, X1} @AREA {A_S + RHO_P / RHO_S * A_P} @INERTIA {I_S + RHO_P / RHO_S * I_P}
           @STIFFNESS_AREA {A_S} @STIFFNESS_INERTIA {I_S} }
```

One disk at the middle of such a part, with its mass and moments of inertia, is not the same model: for a stack over
42 % of the length between two bearings, it gave a first critical speed 6 % below that of this segment.

**A shaft from its profile.** In place of segments, a shaft can take its geometry from a profile:

```
@SHAFT_NAME {ROTOR} {
    @SPEED_RATIO {1} @ELEMENT_LENGTH {0.01}
    @PROFILE {WHEEL} @MATERIAL_NAME {STEEL} @MATERIAL_SPAN {0.16, 0.30, TITANIUM}
    @TAPER_LENGTH {0.004} @DISK_DETECTION {1.5, 0.5} @DISK_NAMES {TURBINE}
}
```

| Keyword | Values | Default |
|---|---|---|
| `@MATERIAL_NAME` | material of the shaft | *required* |
| `@MATERIAL_SPAN` | `x0, x1, material`: another material between x0 and x1 (repeatable; the last one counts where two overlap) | none |
| `@SHEAR_COEFFICIENT` | κ, or `COWPER` | `COWPER` |
| `@TAPER_LENGTH` | largest length of a segment where the section varies along x | the element length |
| `@STIFFNESS_ANGLE` | angle to the axis at which the load spreads from a thin length into a thicker one, up to `90 * DEG` for the full section | `30 * DEG` |
| `@STIFFNESS_MESH` | element size of a mesh of the solid whose bending gives the stiffness in place of the angle; needs an outline | |
| `@DISK_DETECTION` | `radius ratio, length ratio`: the program finds the disks | no disks |
| `@DISK_SPAN` | `x0, x1, core radius` and optionally a name: a disk between x0 and x1 (repeatable), in place of `@DISK_DETECTION` | |
| `@DISK_NAMES` | names of the disks in their order along the axis | prefix and number |
| `@DISK_PREFIX` | prefix of the names of disks without a name | `<shaft>_D` |

The program divides the profile at its breakpoints, at the limits of the materials and at the ends of the disks. A
length of constant section becomes one segment. A length of varying section or stiffness becomes segments no longer than
the taper length. Each has the mass and the rotary inertia of its piece of the profile. Its bending stiffness and its
shear stiffness are the harmonic means over the piece, which give the exact rotation between the ends of the piece under
a constant bending moment and the exact shear deflection under a constant force. The integrals are evaluated with Gauss
quadrature.

**Stiffness of steps and disks.** The bending stress of a thin length spreads gradually into a thicker one beside it,
and the metal near the step stays almost free of stress. A beam with the full section behind a step is therefore too
stiff, and a disk stiffens its shaft much less than its section suggests. The stiffness of a segment is that of the
metal between lines that leave the outer and the inner surface of the shaft at `@STIFFNESS_ANGLE` at every station. The
angle of 30 degrees was chosen from finite-element solutions of steps, of disks between equal and unequal shafts and
of rings in hollow shafts under a bending moment. In these the thick part turns by the angle by which a certain
length of the thin shaft would turn, and the lines at 30 degrees give this length within 0.08 shaft radii, against
0.43 radii for the common value of 45 degrees and nearly one radius for the full section. The natural frequencies of a
free shaft with two steps are then within 0.8 % of those of the solid, against 5 % with the full section. A wall steeper
than the lines, such as a conical shell, has its full section.

A thin web that joins two shafts of different radii, such as the end wall of a drum, bends as a plate. The lines leave
no metal in it, and the segments then have its full section, which is far too stiff. The log names such webs. With
`@STIFFNESS_MESH` the program solves the bending of the solid under a constant moment with finite elements of the first
circumferential harmonic, and each segment has the flexibility of the metal on its length. This holds for webs and for
any other shape of the outline. For a drum between two stub shafts the first two frequencies are 33 % too high with the
lines and 3 to 6 % too low with the mesh. The mesh needs a face normal to the axis at both ends of the outline. Elements
as large as the thinnest wall are sufficient, and a solution with 100,000 unknowns takes about two seconds.

The disks remain rigid in both cases, so modes in which a thin disk bends on its hub come out too high. In three rotors
with disks the first two bending frequencies were 2 to 6 % and the third 15 to 38 % above those of the solid. The same
rotors with rigid disks agreed within 6 %.

**Disks.** The metal of a disk outside its core radius is a rigid mass at its center of mass, with the exact mass and
moments of inertia, and the metal inside the core radius belongs to the segments. A disk from the profile is an entry
of the model like one of `@DISK_DEFINITION`, and the outputs refer to it by its name. Its position is the parameter
`<disk>_X` of the expressions below the shaft, for example of the location of an unbalance, if the name of the disk has
letters, digits and `_` only. With `@STIFFNESS_ANGLE {90 * DEG}` the stiffness of the shaft inside a disk is the one of
the metal inside the core radius.

`@DISK_DETECTION {1.5, 0.5}` finds the short thick parts of the profile. A part contains a largest radius of the
profile, and ends on each side at the breakpoint where the sum of two lengths is smallest: the outer radius just beyond
the breakpoint, and the distance from the largest radius. A cone steeper than 45 degrees, a hub that is higher than it
is long and a fillet therefore belong to the disk, whereas a long hub and a flat cone belong to the shaft. The core
radius is the smaller one of the outer radii just beyond the two ends. The part is a disk if its largest radius is at
least 1.5 times the core radius and its length at most 0.5 times its largest diameter. The log lists each disk with its
ends, its core radius and its mass. `@DISK_SPAN` gives the disks of a shaft for which the rule does not serve. A blade
row is not a body of revolution, so its mass and inertia enter as a disk of `@DISK_DEFINITION`.

Nodes are placed at the ends of the segments, at every station to which a disk, link, unbalance or sensor refers, and
at the `@STATIONS`. Each interval between these positions is divided into equal elements, their number being the whole
number nearest to its length divided by h, and at least one. The element has the Timoshenko bending stiffness with the
shear parameter 12 E Ik / (κ G Ak L²) and the consistent mass matrix of the translation; the rotary and polar inertias
of each half of the element are lumped at its end node.

### `@POINT_BODY_DEFINITION`, `@POINT_BODY_NAME`

A point body is a rigid body with a node of its own, for example a bearing housing between a rotor and a casing.

| Keyword | Values | Default |
|---|---|---|
| `@MASS`, `@TRANSVERSE_INERTIA`, `@POLAR_INERTIA` | mass and moments of inertia about a diameter and about x | 0 |
| `@SPEED_RATIO`, `@SPIN_SPEED` or `@SPIN_TABLE` | spin of the body, as for a shaft | speed ratio 0 |
| `@X` | axial position written to the result files | 0 |
| `@ROLE` | group of the kinetic-energy shares | `HUB` |

Unknowns without mass or inertia give infinite eigenvalues, which the eigenvalue analyses leave out. The analysis
`NONLINEAR_RUNUP` needs a mass matrix that is positive definite, so each point body of its model needs a mass and a
transverse inertia.

### `@DISK_DEFINITION`, `@DISK_NAME`

A disk adds a mass and inertia at a station of a shaft and turns with that shaft. It is given by its mass and inertias,
or as a round disk of constant width by its material and dimensions:

```
@DISK_DEFINITION {
    @DISK_NAME {IMPELLER} { @LOCATION {ROTOR, 0.4} @MASS {3.2} @TRANSVERSE_INERTIA {0.009} @POLAR_INERTIA {0.017} }
    @DISK_NAME {WHEEL} { @LOCATION {ROTOR, 0.8} @MATERIAL_NAME {STEEL} @OUTER_DIAMETER {0.15} @WIDTH {0.025} }
}
```

| Keyword | Values | Default |
|---|---|---|
| `@LOCATION` | shaft, x (of the center of mass) | *required* |
| `@MASS`, `@TRANSVERSE_INERTIA`, `@POLAR_INERTIA` | mass and moments of inertia about a diameter and about x | 0 |
| `@MATERIAL_NAME` | material of a disk given by its dimensions, in place of the mass and the inertias | |
| `@OUTER_DIAMETER`, `@WIDTH` | diameter D and width b of this disk | *required* with a material |
| `@INNER_DIAMETER` | diameter d of its bore | 0 |

The mass of a disk from its dimensions is m = ρ π (D² − d²) b / 4, its polar inertia m (D² + d²) / 8, and its transverse
inertia m (D² + d²) / 16 + m b² / 12. The shaft inside the bore belongs to the segments. With the default bore of 0 the
metal of the shaft inside the disk is counted twice; give the diameter of the shaft as the bore where this matters.

### `@LINK_DEFINITION`, `@LINK_NAME`

A link is a linear spring and damper between two points, or between a point and the ground: a bearing, a damper, a
mount or a flange.

```
@LINK_DEFINITION {
    @LINK_NAME {BEARING_1} { @POINT_A {ROTOR, 0.1} @POINT_B {CASING, 0.1} @STIFFNESS {4e7, 5e7} @DAMPING {800} }
    @LINK_NAME {MOUNT}     { @POINT_A {CASING, 0.3} @STIFFNESS {2e8} @TILT_STIFFNESS {1e6} }
}
```

| Keyword | Values | Default |
|---|---|---|
| `@POINT_A` | `shaft, x` or a point body | *required* |
| `@POINT_B` | `shaft, x`, a point body or `GROUND` | `GROUND` |
| `@STIFFNESS`, `@DAMPING` | lateral coefficients on (v, w): one value (the same along y and z), two values (y, z) or four (yy, yz, zy, zz) | 0 |
| `@TILT_STIFFNESS`, `@TILT_DAMPING` | coefficients on the slopes (θ, β), in the same three forms | 0 |
| `@STIFFNESS_MATRIX`, `@DAMPING_MATRIX` | full 4 × 4 matrix on (v, w, θ, β), 16 values by rows; used in place of the two forms above, for example for a bearing whose displacement and slope are coupled | |
| `@OFFSET` | axial distance d from the two points to the plane in which the coefficients act; both points are joined to that plane by rigid levers, so that the coefficients act on v + d θ and w + d β | 0 |
| `@SPEED_TABLE` | lateral coefficients against the reference speed | none |
| `@SPEED_POWER_LAW` | lateral coefficients proportional to a power of the reference speed | none |
| `@NONLINEAR_LAW` | nonlinear law of the link, used by the analysis `NONLINEAR_RUNUP` (described below) | none |

The force of the link on point B is (K + iωC)(u_A − u_B) and that on point A is the opposite. The two points of a link
are taken at the same axial position. The log gives a warning if the positions of the two points on their shafts
differ by more than 0.1 % of the length of the longest shaft.

An angular-contact or tapered roller bearing couples the lateral displacement with the slope: the coefficient k_c in N
(N/rad) gives the lateral force of a slope and the moment of a displacement. The slopes θ = dv/dx and β = dw/dx have the
same sign convention, so that k_c stands with the same sign in both planes. With the lateral stiffness k_r and the tilt
stiffness k_t the matrix is

```
@STIFFNESS_MATRIX { K_R, 0, K_C, 0,   0, K_R, 0, K_C,   K_C, 0, K_T, 0,   0, K_C, 0, K_T }
```

Two such bearings that face each other have k_c of opposite signs. The coupling k_c must be smaller than √(k_r k_t).

```
@SPEED_TABLE { @SPEED {0, 5000 * RPM, 10000 * RPM} @KYY {3e7, 4e7, 6e7} @KZZ {3e7, 5e7, 8e7} @CYY {900, 700, 600} }
```

`@SPEED` holds two or more increasing speeds. Each of `@KYY`, `@KYZ`, `@KZY`, `@KZZ`, `@CYY`, `@CYZ`, `@CZY` and
`@CZZ` that is given holds one value per speed and replaces the constant coefficient. The coefficients are
interpolated linearly and are constant outside the table.

```
@SPEED_POWER_LAW { @REFERENCE_SPEED {30000 * RPM} @EXPONENT {2} @KYZ {1.5e6} @KZY {-1.5e6} }
```

A coefficient of `@SPEED_POWER_LAW` is its value at `@REFERENCE_SPEED` times (|Ω| / reference speed)^p, with the
`@EXPONENT` p > 0, so it is zero at standstill. Each of the eight coefficients that is given replaces the constant
coefficient, and a coefficient is given either by the table or by the power law. The law suits the cross-coupled
stiffness of a seal or of the tip clearance of a bladed stage, which grows with the load of the stage: the pair k_yz
and k_zy is given by its value at the rated speed, and the direct coefficients stay constant.

A link without stiffness and damping is accepted and has no effect; the log gives a note.

**Nonlinear laws.** A link can have a nonlinear law besides its linear coefficients. The law is a force on point A
(and the opposite force on point B) that depends on the lateral coordinates d = (y, z) of point A relative to point B,
taken in the plane in which the link acts, and on their rates. Only the analysis `NONLINEAR_RUNUP` uses the law. Every
other analysis uses the linear coefficients of the link alone, which the log notes.

```
@LINK_NAME {DAMPER} {
    @POINT_A {HOUSING} @POINT_B {CASING, 0.3} @STIFFNESS {2e6}
    @NONLINEAR_LAW {
        @LAW_TYPE {SQUEEZE_FILM} @CLEARANCE {1.5e-4} @RADIUS {0.04} @LENGTH {0.015} @VISCOSITY {0.01}
        @CONTACT_STIFFNESS {1e7}
    }
}
```

| `@LAW_TYPE` | Force of the law |
|---|---|
| `SQUEEZE_FILM` | film force of a squeeze-film damper (short bearing, π film) and contact of the journal with its bore |
| `CONTACT` | radial contact beyond a clearance, with friction on a turning surface if a friction coefficient is given |
| `LINEAR` | −k d − c d′ with 2 × 2 matrices, a law for checks against the linear model |

| Keyword of all laws | Values | Default |
|---|---|---|
| `@LINEAR_PART` | coefficients of the link in the linear part of the run-up: `FULL` (the coefficients of the link), `NONE`, or a block `{ @STIFFNESS ... @DAMPING ... }` with the coefficient keywords of a link | `FULL` |
| `@LENGTH_SCALE` | length that scales the iteration of a `LINEAR` law and of a contact without clearance | 1e-4 |

With `@LINEAR_PART {FULL}` a squeeze-film damper in parallel with a centering spring is one link: the spring is the
`@STIFFNESS` of the link and the film is its law. A second link with this stiffness between the same points makes the
spring twice as stiff; a warning names such links. With `NONE` or with other coefficients the speed table and the power
law of the link are not used.

| Keyword of `SQUEEZE_FILM` | Values | Default |
|---|---|---|
| `@CLEARANCE` | radial clearance c | *required* |
| `@RADIUS`, `@LENGTH` | radius R of the journal and length L of the film | *required* |
| `@VISCOSITY` | dynamic viscosity μ of the oil | *required* |
| `@CENTER` | `cy, cz`: position of the center of the bore in the coordinates d; `STATIC`: the bore is centered on the position that the journal takes at rest under the weight with the forces of all laws off | 0, 0 |
| `@ECCENTRICITY_LIMIT` | value below 1 to which the eccentricity ratio in the film force is limited | 0.98 |
| `@LIMIT_WIDTH` | width of the smooth transition to this limit | 0.005 |
| `@VELOCITY_SMOOTHING` | velocity v0 > 0: the film force is multiplied by V / (V² + v0²)^½, V being the velocity of the journal center | 0 (factor 1) |
| `@CONTACT_STIFFNESS`, `@CONTACT_DAMPING` | k_c and c_c of the contact with the bore | 1e8, 25 |
| `@PENETRATION_SMOOTHING`, `@FORCE_SMOOTHING` | widths w_δ and w_f of the contact | 1e-8, 0.01 |

The film force is that of the short-bearing solution for an open-ended damper without a groove. The journal does not
turn, so the pressure comes from the velocity of the journal center alone and is positive over the half of the
circumference toward which the center moves; the other half gives no force (π film). The force is proportional to
μ R L³ / c³ and to the velocity, and it grows without limit as the eccentricity ratio ε = e / c approaches 1, e being
the distance of the journal center from the center of the bore. The film force is therefore evaluated with a ratio
that is limited smoothly to `@ECCENTRICITY_LIMIT`, and the contact takes the load beyond the clearance. At zero
velocity the film gives no force, so a journal at rest under a weight rests where its centering spring or the contact
holds it.

The contact acts along the line from the center of the bore to the journal center. The penetration δ = e − c is
smoothed to a = (δ + (δ² + w_δ²)^½) / 2, the normal force is N = k_c a (1 + c_c ė), and N is smoothed to
(N + (N² + w_f²)^½) / 2, which is not negative. This smoothing leaves a force of w_f / 2 within the clearance. Within
the distance w_δ of the center of the bore, where the direction of the force changes sign, N is multiplied by
s (3 − s²) / 2 with s = e / w_δ, so the force goes to zero at the center with a continuous slope.

| Keyword of `CONTACT` | Values | Default |
|---|---|---|
| `@CLEARANCE` | radial clearance c | 0 |
| `@CENTER` | as for the squeeze film | 0, 0 |
| `@CONTACT_STIFFNESS`, `@CONTACT_DAMPING` | k_c and c_c | 1e8, 0 |
| `@PENETRATION_SMOOTHING`, `@FORCE_SMOOTHING` | widths w_δ and w_f | 1e-8, 0.01 |
| `@FRICTION` | friction coefficient μ_f | 0 |
| `@SURFACE_RADIUS` | radius r_s of the turning surface of point A at the contact | 0 |
| `@SURFACE_SPEED_RATIO` | speed of that surface divided by the reference speed | 1 |
| `@FRICTION_VELOCITY` | sliding velocity v_f of the smoothed friction law | 1e-3 |

The friction force is −μ_f N tanh(v_t / v_f) along the tangent, where the sliding velocity v_t is the tangential
velocity of the journal center plus the surface velocity r_s times the speed of the surface.

| Keyword of `LINEAR` | Values | Default |
|---|---|---|
| `@STIFFNESS`, `@DAMPING` | k and c on (y, z): one, two or four values as for a link | 0 |

The defaults of the contact stiffness, the smoothing widths and the friction velocity are values for SI units. In a
deck with other units these keywords must be given.

### `@UNBALANCE_DEFINITION`, `@UNBALANCE_NAME`

| Keyword | Values | Default |
|---|---|---|
| `@LOCATION` | `shaft, x` or a point body | *required* |
| `@UNBALANCE` | mass times eccentricity | *required* |
| `@PHASE` | angle of the unbalance at t = 0, from +y in the direction of rotation of its body | 0 |

### Sensors

```
@SENSOR_DEFINITION {
    @SENSOR_NAME {PROBE} { @SENSOR_TYPE {DISPLACEMENT} @LOCATION {ROTOR, 0.25} }
}
```

| Keyword | Values | Default |
|---|---|---|
| `@SENSOR_TYPE` | `DISPLACEMENT`, `VELOCITY` or `ACCELERATION` | *required* |
| `@LOCATION` | `shaft, x` or a point body | *required* |

A sensor is an output of the response analyses.

### Analyses

```
@ANALYSIS_DEFINITION {
    @ANALYSIS_NAME {WHIRL} { @ANALYSIS_TYPE {CAMPBELL} @SPEED_RANGE {0, 12000 * RPM, 25} @ORDERS {1} }
    @ANALYSIS_NAME {RUNUP} { @ANALYSIS_TYPE {UNBALANCE_RESPONSE} @SPEED_RANGE {100 * RPM, 12000 * RPM, 239} }
}
```

The analyses run in the order of the deck and do not depend on each other, so the option `-a` runs the named
analyses alone.

| `@ANALYSIS_TYPE` | Result |
|---|---|
| `CAMPBELL` | whirl eigenvalues at a list of speeds, joined into branches, the crossings of the forward branches with order lines, and the speeds at which a mode becomes unstable |
| `MODE_SHAPES` | whirl eigenvalues and mode shapes at one speed |
| `UNBALANCE_RESPONSE` | synchronous response to unbalances at a list of speeds |
| `FREQUENCY_RESPONSE` | response to a unit harmonic force at a point, at a list of frequencies and one speed |
| `CRITICAL_SPEEDS` | critical speeds from the peaks of the unbalance response |
| `RUNUP` | response in time of the linear model to unbalances along a speed schedule, and its curves against speed |
| `NONLINEAR_RUNUP` | the same response with the nonlinear laws of the links, on a reduced model |
| `THERMAL_BOW` | cooling of a rotor at rest from its thermal model: bow of the rotor against time, margins at clearances, and the response of the bowed rotor |
| `THERMAL_STEADY` | steady thermal state of a rotor at rest and its bow |
| `MULTIBODY_DECK` | the model written as the blocks of a multibody model, for a deck that includes them |
| `MODEL_DATA` | tables of the model: bodies with their masses and inertias, nodes, segments, disks and link coefficients |

The two thermal analyses and the thermal model they need are described under "Thermal bow of a rotor at rest".

**Eigenvalues.** `CAMPBELL` and `MODE_SHAPES` solve (s² M + s D(Ω) + K(Ω)) x = 0 for the eigenvalues s = σ + iω. A
whirl eigenvalue is an eigenvalue whose imaginary part is above `@MINIMUM_FREQUENCY`, so that one eigenvalue of each
conjugate pair is taken. The analyses return the `@NUMBER_OF_MODES` whirl eigenvalues of lowest frequency, with the
damping ratio −σ/|s|.

| Keyword | Values | Default |
|---|---|---|
| `@NUMBER_OF_MODES` | whirl modes returned | 20 |
| `@MINIMUM_FREQUENCY` | lowest imaginary part of a whirl eigenvalue | 1 |
| `@EIGEN_SOLVER` | `SPARSE` (shift-invert Krylov–Schur) or `DENSE` (all eigenvalues) | `SPARSE` |
| `@SHIFT` | shift (sparse: re, im; dense: real only) | 0, or as described below for a model with eigenvalues at zero |
| `@NUMBER_OF_EIGENVALUES` | sparse solver: eigenvalues computed | 2 × modes + 8, increased as described below |
| `@KRYLOV_VECTORS` | sparse solver: size of the Krylov basis | max(2 × eigenvalues + 20, 40) |
| `@EIGEN_TOLERANCE` | sparse solver: convergence tolerance | 1e-12 |
| `@EIGEN_RESTARTS` | sparse solver: restarts | 300 |

The sparse solver computes the eigenvalues nearest to the shift with one sparse factorization. Conjugates, real
eigenvalues of overdamped motions and eigenvalues below the minimum frequency are also near the shift. Without
`@NUMBER_OF_EIGENVALUES` the solver therefore computes 2 × modes + 8 eigenvalues and twice as many again, as often as
needed, while fewer whirl eigenvalues than `@NUMBER_OF_MODES` are among them; a number that is given is not increased.
If this number reaches that of all eigenvalues, which happens for models of few unknowns, the dense solver is used.
The log gives a warning if fewer eigenvalues converged than were computed. The dense solver computes all eigenvalues,
and its time grows with at least the cube of the number of unknowns. On one core, one solution for 20 modes took 2.8 s
with the dense solver and 0.07 s with the sparse one for a model of 496 unknowns, and 69 s and 0.16 s for a model of
1,196 unknowns.

The two solvers return the same modes with these exceptions. A mode of low frequency and large damping lies far from a
real shift and can be absent from the sparse solution if `@NUMBER_OF_EIGENVALUES` is given; the dense solver returns
it. The shift must not be an eigenvalue; both solvers refuse such a shift with a message. A model with a part that moves
without a restoring force, for example a shaft without links to the ground or a casing on one mount without tilt
stiffness, has eigenvalues at zero. Without `@SHIFT` the program then takes a negative real shift, the first of
−w, −3.16 w, −10 w, … up to −10⁴ w (w: `@MINIMUM_FREQUENCY`) with which the equations are well conditioned, and gives it
in a note of the log.

With isotropic links two modes can have the same eigenvalue; at standstill every mode has a partner in the other
plane. Any combination of the two vectors is then an eigenvector. The program gives such a pair as a backward and a
forward circular mode, in this order, so that the branches of a Campbell diagram start from it without a jump.

**CAMPBELL**

| Keyword | Values | Default |
|---|---|---|
| `@SPEEDS` or `@SPEED_RANGE` | list of reference speeds, or the first speed, the last speed and the number of equally spaced speeds | *required* |
| `@MAXIMUM_FREQUENCY` | modes above this frequency are left out | none |
| `@ENERGY_SHARES` | `YES`: the energy shares of each mode are written | `NO` |
| `@ORDERS` | orders n of the lines ω = n Ω whose crossings are computed | none |
| `@SHAFT_ORDERS` | `body, n, ...`: orders n of the lines ω = n × the magnitude of the spin speed of the named shaft or point body (repeatable, one body each) | none |
| `@REFINE_CROSSINGS` | `YES`: the speed of a crossing or a stability limit is solved by Brent's method; `NO`: it is interpolated linearly between two speeds of the list | `YES` |
| `@CROSSING_TOLERANCE` | tolerance of the refined speed | 1e-7 × the largest speed |
| `@MINIMUM_FORWARD_FRACTION` | crossings are given for the modes with a forward fraction above this value | 0.5 |

The modes at successive speeds are joined into branches by the assignment that maximizes the sum of the modal
assurance criteria of the joined mode shapes. A crossing is searched between two successive speeds of a branch at which
ω − n Ω changes sign, for a mode whose forward fraction at the first of the two speeds is above
`@MINIMUM_FORWARD_FRACTION`. At standstill a mode has no whirl direction, so an interval that starts at standstill
takes the mode at its second speed. The refinement solves for the speed at which ω − n Ω of the mode is zero; the mode
at each speed is the one most similar to the joined modes at the two ends of the interval, each weighted with the
distance from the other end. Where two branches come near each other, the mode chosen can change over inside the
interval. An interval in which this happens, or in which two branches give the same crossing, is divided, up to 12
times, with the modes at the dividing speed.

`@ORDERS` gives lines in the reference speed. `@SHAFT_ORDERS` gives the lines of one body, which are needed when the
rotors do not turn in fixed ratios: the first-order line of a rotor at a constant spin speed is horizontal in the
Campbell diagram. Their crossings are written to `<analysis>_shaft_crossings.csv`. The unbalance of a body excites the
whirl in the direction in which the body turns. For a body with a negative spin speed the fraction that is compared
with `@MINIMUM_FORWARD_FRACTION`, and written to the file, is therefore that of the backward components. An order counts
per revolution of the named body: the unbalance of a rotor with the speed ratio 1.6 has the order 1, not 1.6, and the
program writes a warning for an order that is the speed ratio of its body.

Two properties of the crossings matter in use. A mode of a casing on anisotropic mounts is nearly planar: its forward
fraction lies within a few hundredths of 0.5, above or below, and it responds to an unbalance.
`@MINIMUM_FORWARD_FRACTION {0.45}` includes such modes. A branch that crosses a line twice between two speeds of the
list has no change of sign, so these two crossings are found only with a finer list. If the modes of the list end below
a line at some speed, crossings above them are not found; the program then writes a warning with this speed.

A mode is unstable where the real part σ of its eigenvalue is positive, for example under the cross-coupled stiffness
of a seal or a journal bearing. The speeds at which σ changes its sign along a branch, the onset speeds of
instability, are found in the same way as the crossings, for forward and backward modes, and written to the log and to
`<analysis>_stability.csv`. Its column `change` is 1 if the mode is unstable above the speed, −1 if it is stable again
above the speed, 0 if it is unstable at the first speed of the list, and 2 if it is unstable at the first speed at which
the list has it, because its frequency is above `@MAXIMUM_FREQUENCY` at lower speeds. A mode without a row −1 after it
stays unstable up to the last speed, and a value of a parameter study without rows has no unstable mode. The limits hold
for the modes that the analysis computes: with a small `@NUMBER_OF_MODES` an unstable mode of higher frequency is not
seen.

The column `lowest_damping_ratio` is the lowest damping ratio of the mode at the speeds of the list, a measure of how
strong its instability becomes. A mode whose nodes lie near the bearings has almost no damping in the model, and a small
cross-coupled stiffness is enough to make it unstable, often at a very low speed. The model leaves out the damping of
the shaft material, which stabilizes a mode whose frequency is above the speed of the shaft. Tables give loss factors of
steel from 0.0001 to 0.01, and the damping ratio is half of the loss factor. The column `almost_undamped` is therefore 1
for a mode with a lowest damping ratio above −0.001 and a frequency above the speeds of all shafts. A warning names this
mode, and its limit should not be taken as the onset speed of the instability of the real rotor without a closer look.

For this search σ is computed from the mode shape and the damping and stiffness matrices, because the real part of a
computed eigenvalue has rounding errors, which reach 1e-7 of its magnitude in a model with many elements. A σ below
1e-8 of the magnitude of the eigenvalue counts as zero, so a model without damping is not reported as unstable.

**MODE_SHAPES**

| Keyword | Values | Default |
|---|---|---|
| `@SPEED` | reference speed | *required* |
| `@MAXIMUM_FREQUENCY` | modes above this frequency are left out | none |
| `@ENERGY_SHARES` | `YES`: the energy shares of each mode are written | `NO` |
| `@WHIRL` | `FORWARD` or `BACKWARD`: only one mode is written, the mode of this whirl direction whose frequency is nearest to `@ORDER` × speed | all modes |
| `@ORDER` | order used with `@WHIRL` | 1 |

**UNBALANCE_RESPONSE**

| Keyword | Values | Default |
|---|---|---|
| `@SPEEDS` or `@SPEED_RANGE` | reference speeds | *required* |
| `@UNBALANCES` | unbalances applied together | all |
| `@REFINE_PEAKS` | `YES`: further speeds at the peaks, also at those between two speeds of the list | `NO` |
| `@OUTPUTS` | outputs written | all |

A peak with small damping is narrow and can lie between two speeds of the list, so that the largest value of the list is
too small. The program finds such resonances from the response of all points of the model at neighboring speeds, in
which each resonance is a pole. It therefore finds two resonances between the same speeds, a resonance in the first or
last interval, and one that no output shows as a local maximum of the list. With `@REFINE_PEAKS` it computes the speed
and the height of each peak of each output and adds this speed and some speeds beside it to the list. Without it a
warning says if a peak is more than 5 % higher than the values of the list. At a resonance without damping the response
has no limit: the program adds no speeds there and names the resonance in a warning. The program also writes a warning
if the amplitude of a displacement is more than 1 % of the length of the longest turning shaft, because the linear model
does not hold for such a deflection.

The force of an unbalance turns with its body. Its frequency ω is the magnitude of the spin speed, |r| Ω for a body
with the speed ratio r, and its amplitude is U ω²; it turns forward for a positive spin speed and backward for a
negative one. An unbalance on a body that does not turn is refused.

The unbalances of one analysis can be on bodies with different spin speeds. They are grouped by the frequency of their
forces: bodies whose speed ratios have one magnitude, or that have the same spin table, form one group. A response
with one group is written to `<analysis>.csv`. With several groups the response of each is written to
`<analysis>_1x_<body>.csv`, named after the body of its first unbalance, and the sum to `<analysis>_total.csv`. The
sum of components of different frequencies is not harmonic, so the file gives two measures of each output: `.largest`
is the largest magnitude of the sum when the components line up, the largest value over all directions of the sum of
the amplitudes of the components along that direction, and `.rms` is the root mean square of the magnitude over time.
The sum reaches `.largest` if the frequencies have no common period; otherwise `.largest` is an upper limit.

**FREQUENCY_RESPONSE**

| Keyword | Values | Default |
|---|---|---|
| `@FREQUENCIES` or `@FREQUENCY_RANGE` | excitation frequencies, or the first frequency, the last frequency and the number of equally spaced frequencies | *required* |
| `@LOCATION` | point of the force: `shaft, x` or a point body | *required* |
| `@DIRECTION` | `Y` or `Z`: unit force along y or z; `FORWARD` or `BACKWARD`: unit force that turns forward or backward; `SLOPE_Y` or `SLOPE_Z`: unit moment on the slope θ or β | *required* |
| `@SPEED` | reference speed of the rotors | 0 |
| `@OUTPUTS` | outputs written | all |

**CRITICAL_SPEEDS**

| Keyword | Values | Default |
|---|---|---|
| `@SPEEDS` or `@SPEED_RANGE` | three or more increasing reference speeds | *required* |
| `@CASE` | `name, unbalance, ...`: a set of unbalances applied together (repeatable) | one case per unbalance |
| `@OUTPUTS` | outputs searched | all |
| `@COMPONENT` | `Y`, `Z`, `FORWARD`, `BACKWARD`, `MAJOR` or `MINOR`: component whose peaks are searched | `MAJOR` |
| `@PROMINENCE` | smallest prominence of a peak, as a fraction of the largest value of its curve | 0.05 |
| `@CLUSTER_GAP` | a peak nearer than this speed to the peak before it belongs to the same critical speed | 0.015 × the last speed |
| `@ROUND_TO` | the peak speeds are rounded to multiples of this value before they are grouped | not rounded |
| `@REFINE_PEAKS` | `YES`: the speed and the amplitude of each peak are also refined between its neighbors in the speed list by Brent's method, and peaks between two speeds that the list does not show are added | `NO` |
| `@PEAK_TOLERANCE` | tolerance of the refined peak speed | 1e-7 × the last speed |

With anisotropic or cross-coupled links the orbits are ellipses and backward modes also respond to an unbalance. The
critical speeds are therefore taken from the response: for each case and output, the peaks of the chosen component over
the speed list. A warning of the log names the speeds of smaller peaks that `@PROMINENCE` leaves out although they rise
by at least 5 % of their own height and reach 5 % of the largest value. The peak speeds of all cases and outputs are
sorted and grouped, with `@REFINE_PEAKS` the refined ones, and the critical speed of a group is its median. The
unbalances of one case must give forces of one frequency, so they are on bodies whose speed ratios have one magnitude or
that have the same spin table. The crossings of the `CAMPBELL` analysis give the undamped estimate for comparison. A
peak with small damping can lie between two speeds of the list; the refined values then show its true height. Without
`@REFINE_PEAKS` a warning names the peaks between two speeds that are no local maximum of the list and therefore not
among the critical speeds. A model without damping gives the critical speeds, but the amplitudes of its peaks have no
meaning. Near a flat maximum the refined peak speed is defined only as far as the amplitude resolves it: two solutions
that differ by roundoff can give refined speeds that differ by more than `@PEAK_TOLERANCE` although the amplitudes
agree.

**RUNUP and NONLINEAR_RUNUP**

```
@ANALYSIS_NAME {UP} {
    @ANALYSIS_TYPE {NONLINEAR_RUNUP}
    @SPEED_SCHEDULE { @TIME {0, 0.3, 9.8} @SPEED {0, 0, 12000 * RPM} }
    @TIME_STEP {5e-5} @SAMPLE_EVERY {4}
    @OUTPUTS {E:DAMPER, N:DAMPER, F:MOUNT, D:TURBINE}
}
```

| Keyword of both run-ups | Values | Default |
|---|---|---|
| `@SPEED_SCHEDULE` | `{ @TIME {...} @SPEED {...} }`: reference speed at increasing times, the first of which is 0 | *required* |
| `@INITIAL_ANGLE` | angle φ of the reference rotor at t = 0 | 0 |
| `@TIME_STEP` | time step | *required* |
| `@END_TIME` | end of the run | last time of the schedule |
| `@SAMPLE_EVERY` | the outputs are sampled every so many steps | 1 |
| `@UNBALANCES` | unbalances applied together | all |
| `@OUTPUTS` | outputs recorded | all |
| `@HISTORY_EVERY` | the history file holds every so many samples; 0: no history file | 1 |
| `@SPEED_BIN` | width of the speed bins of the curves | 100 × RPM |
| `@CURVE_METHOD` | `DEMODULATION` or `FIT` | `DEMODULATION` |
| `@LOWPASS_FREQUENCY` | corner frequency of the low-pass filter of the demodulation | 2π × 6 |
| `@MINIMUM_1X_SPEED` | the synchronous and slow curves have no value below this speed | 900 × RPM |
| `@EDGE_TIME` | demodulation: the synchronous and slow curves have no value within this time of both ends of the run | 0.15 |
| `@CURVES_FROM_TIME` | samples before this time are left out of the curves | all samples |
| `@CURVE_SHAFTS` | shafts or point bodies that turn, each of which gets a synchronous curve of its own | none |
| `@MAXIMUM_BIN_SPEED` | the last bin is the one that holds this speed | largest speed of the run |

The speed varies linearly between the points of the schedule and is constant after the last point. A schedule with
a falling part gives a run-down, and several ramps and dwells can be joined in one run. The angle φ of the reference
rotor is the integral of the speed. An unbalance U with the phase φ0 on a body with the speed ratio r gives, with
ω = r Ω, α = r dΩ/dt and p = r φ + φ0, the force

```
f_y = U (ω² cos p + α sin p),   f_z = U (ω² sin p − α cos p)
```

so unbalances on rotors with different speed ratios can be applied together. For a body with a constant spin speed
or a spin table, ω is its spin speed at the current reference speed, α the time derivative of ω, and p the integral
of ω from t = 0 plus φ0. The defaults of the curve keywords are values for times in seconds.

`RUNUP` integrates the linear model with all its unknowns from rest by Newmark's method with average acceleration
(the trapezoidal rule), which is stable for every time step and adds no numerical damping. The coefficients of links
with a speed table or a power law are taken at the current speed, and the matrix of the step is factorized again at
every step in which the speed has changed. A schedule that starts at zero speed starts without a force, unless a body
with an unbalance has a spin speed at the reference speed zero. If the force at t = 0 is not zero, the acceleration
at the start is solved with the mass matrix, which must then be regular.

The time step is chosen against the highest frequency of the unbalance forces, which is the highest spin speed that
a rotor with an unbalance reaches in the run: the highest speed of the run times the magnitude of the speed ratio, or
the highest spin speed of a rotor with a constant spin speed or a spin table. For a force of the frequency ω, the
trapezoidal rule gives the response of the model at the frequency (2/Δt) tan(ωΔt/2), so a resonance at the frequency
ω appears at the lower speed (2/Δt) atan(ωΔt/2). With N steps in one period of the force the shift is about (π/N)²/3
of the speed: 0.8 % for 20 steps, 0.13 % for 50 and 0.03 % for 100. On the flank of a resonance the amplitude changes
by up to the shift divided by twice the damping ratio of the mode, so that lightly damped modes near the highest
speed need the smallest steps. The log of both run-ups gives N at the highest spin speed of the run and the shift of
a resonance there.

| Keyword of `NONLINEAR_RUNUP` | Values | Default |
|---|---|---|
| `@UNBALANCE_SCALE` | factor on the unbalances | 1 |
| `@GRAVITY` | acceleration of gravity along y and z | 0, −9.81 |
| `@START` | `STATIC`: start from the equilibrium at rest under the weight; `REST`: start from zero displacements | `STATIC` |
| `@REDUCTION` | `FREE`, `FIXED` or `FULL` | `FREE` |
| `@CUTOFF_FREQUENCY` | the modes of the linear part below this frequency enter the reduction | 2π × 5000 |
| `@STATIC_POINT` | `shaft, x` or a point body: point of unit forces whose static deflections enter the reduction (repeatable) | the points of the unbalances |
| `@REFERENCE_SPEED` | speed at which the coefficients of links with a speed table or a power law are taken for the modes | 0 |
| `@NEWTON_TOLERANCE` | tolerance on the link coordinates, relative to the smallest length scale of the laws | 1e-9 |
| `@NEWTON_ITERATIONS` | largest number of iterations in a step | 60 |
| `@REFACTOR_SPEED_CHANGE` | the matrix of the step is inverted again when the speed has changed by this amount; 0: at every step in which the speed has changed | 0.05 |

`NONLINEAR_RUNUP` divides the model into a linear part and the forces of the laws. The linear part is the model in
which each link with a law has the coefficients that `@LINEAR_PART` names. Its unknowns are reduced to a small basis:

- `FREE` takes the undamped modes of the linear part at standstill below `@CUTOFF_FREQUENCY`;
- `FIXED` takes the modes with the link coordinates of the laws held, and one constraint mode per held coordinate
  (Craig–Bampton);
- `FULL` takes every mode. It serves as a check, and its time grows with the cube of the number of unknowns.

To the modes of `FREE` and `FIXED` are added the static deflections under the force pairs of the laws, under the
weight and under unit forces at the static points, so that the reduced model has the static flexibility of the full
model at the points where forces act. When the lowest eigenvalue of the linear part lies below 1e-9 of its largest,
as for a part that no link holds to the ground and for a model with very stiff parts, the static deflections are
computed with the stiffness K + (2π × 1 Hz)² M, and the log notes it. The damping and gyroscopic matrices are
projected in full. The gyroscopic matrices of bodies with a constant spin speed or a spin table and the coefficients
of power laws are projected on the same basis and enter at their values for the current speed whenever the matrix of
the step is inverted again. The log gives the size of the reduced model and its highest frequency.

The reduced model is integrated by Newmark's method with average acceleration. In every step the forces of the laws
are solved by Newton's method on the link coordinates of the laws, so the nonlinear problem of a step has 2 m unknowns
for m laws, whatever the size of the model. The run starts from the equilibrium at rest under the weight, in which
a film gives no force and a journal that reaches its bore rests on the contact, or from zero displacements.

Each run is checked in two ways, and the log and the file `<analysis>_run.csv` give the results. The energy balance
compares the change of the kinetic and strain energy with the work of the unbalance forces and the weight, of the
linear damping and of the laws; its residual is given relative to the largest of these works. The number of steps in
which Newton's method did not converge is counted, and the log gives a warning if it is not zero.

Three properties of the model matter in use. The mass matrix must be positive definite, so every unknown needs mass
or inertia. The start `STATIC` needs a linear part that is held to the ground; a rotor that only laws hold is started
with `@START {REST}`. A stiffness with a skew part (cross-coupled coefficients k_yz ≠ k_zy of a bearing or a seal) is
used as it is: the modes are then those of the symmetric part, and the energy balance is an approximate check, which
the log notes. The energy balance is also approximate for a model with a power law, whose coefficients change with
the speed.

**Curves against speed.** Both run-ups write, besides the records in time, curves of each record against the speed
of the reference rotor in bins of the width `@SPEED_BIN`. A sample whose speed lies on the edge between two bins
belongs to the upper bin. For a record with components along y and z, taken as the complex number y + i z, the curves
are

- `.max`, the largest magnitude in the bin;
- `.1x`, the amplitude of the synchronous component, which turns forward with the angle φ of the reference rotor;
- `.0x`, the magnitude of the slowly varying part (demodulation only);
- `.1x.<body>`, the amplitude of the component that turns with the angle of a body named in `@CURVE_SHAFTS`.

With `DEMODULATION` the slow part is the record after a low-pass filter, and the synchronous amplitude is the
magnitude of the remainder times e^(−iφ) after the same filter; each curve gives the largest value in the bin. The
filter is a Butterworth filter of order 4 applied forward and backward, so it has no phase shift, and the run must
give more than 15 samples. With `FIT` the synchronous amplitude is |a1| of the least-squares fit of
a0 + a1 e^(iφ) + a2 e^(−iφ) to the samples of each bin that holds 8 samples or more. The demodulation suits a run
whose speed changes slowly against the filter frequency; the fit needs no filter and suits short runs and dwells.
For a body of `@CURVE_SHAFTS` with the angle ψ, the demodulation is repeated with e^(−iψ), and the fit holds the two
more terms b1 e^(iψ) + b2 e^(−iψ) in the same least-squares problem, |b1| being the amplitude; a bin then needs 8
more samples per body. The demodulation separates the components of two bodies by its filter alone. A component whose
frequency differs by Δf from the spin frequency of a curve enters that curve with the share 1 / (1 + (Δf / f_c)⁸) of
its amplitude, f_c being the filter frequency: one half at Δf = f_c, 0.4 % at 2 f_c and 1.5e-5 at 4 f_c. The share
can be larger while Δf changes during the run, so the curves of two bodies are read only where their spin frequencies
differ by several times the filter frequency; where the spin speeds are equal, the components have one frequency and
no method separates them. For the same reason a synchronous component enters the slow part `.0x` at low speed, with
the share for Δf equal to the spin frequency, and the synchronous amplitude is lower by that share. The demodulated
curves of a body leave out the samples below `@MINIMUM_1X_SPEED` of the reference speed. The history file holds the
angle of each named body.
An eccentricity ratio has the curves `.max` and `.min`, and a contact force `.max` and `.contact`, which is 1 in the
bins in which the normal force exceeds 1 and 0 in the others.

**Outputs.** `@OUTPUTS` lists outputs as `F:<link>`, `M:<link>`, `R:<link>`, `D:<disk>` or `S:<sensor>`. `F:` is the
lateral force of the link on its point B, `M:` its moment there, `R:` the lateral displacement of point A of the link
relative to point B in the plane in which the link acts, `D:` the displacement at the disk, and `S:` the displacement,
velocity or acceleration at the sensor. The two components of a moment are the ones that do work on the slopes θ and β,
so `M:<link>.y` turns the point in the plane x, y. Without `@OUTPUTS` the outputs are the forces of all links, the
displacements of the disks on turning shafts and all sensors. In the responses each output has the complex amplitudes
along y and z and the semi-axes of its orbit; in the run-ups it has its values along y and z at each sample.

A nonlinear run-up has three more outputs for a link with a law: `L:<link>` is the force of the law on point A,
`N:<link>` the normal force of the contact and `E:<link>` the eccentricity ratio, the last two for a law with a
clearance. `F:` of such a link is the force on point B of its linear part and of its law together. Without `@OUTPUTS`
a nonlinear run-up also records `R:`, `L:`, `N:` and `E:` of every law.

**MODEL_DATA** writes the model as tables and takes one keyword, `@SPEED`, the reference speed at which the spin speeds
of the bodies and the coefficients of the links are taken (default 0). The tables show what the program made of a
profile, and serve as input of other programs. The log gives the mass, the center of mass and the moments of inertia of
each body.

**MULTIBODY_DECK**

```
@ANALYSIS_NAME {MB} {
    @ANALYSIS_TYPE {MULTIBODY_DECK} @SPEED {30000 * RPM} @SUBDIVISIONS {2} @NONLINEAR_LAWS {YES}
    @PREFIX {E1_} @ORIGIN {2.1, 0, 0.3} @ROTOR_AXIS {1, 0, 0} @LATERAL_AXIS {0, 1, 0} @GROUND_NODE {ENGINE_BAY}
}
```

The analysis writes the lateral model as the blocks of a multibody model into the file `<analysis>.rdk`. A deck of
the multibody model takes the file with `@INCLUDE` and adds its environment and its analyses. The rotors, casings,
bearings and unbalances of the lateral model are then analyzed with the large motions and the other elements of the
multibody model, for example the rotors of an engine in the model of an aircraft during a maneuver, and one set of
rotor data serves both models.

| Keyword | Values | Default |
|---|---|---|
| `@SPEED` | reference speed Ω of the file: the value of its parameter `OMEGA`, and the speed at which speed-dependent coefficients are taken | *required* |
| `@SUBDIVISIONS` | beam elements per element of the lateral mesh | 1 |
| `@NONLINEAR_LAWS` | `YES`: the squeeze films and contacts of the links become laws of the springs; `NO`: the links enter with their linear coefficients | `NO` |
| `@AXIAL_STIFFNESS` | stiffness of every link along the rotor axis | 1e9 |
| `@ROLL_STIFFNESS` | stiffness about the rotor axis of a link between two parts that do not turn | 1e6 |
| `@PREFIX` | text put before every name of the file | none |
| `@ORIGIN` | position of the point x = 0 of the lateral model | 0, 0, 0 |
| `@ROTOR_AXIS`, `@LATERAL_AXIS` | directions of the x and y axes of the lateral model. The y axis is made normal to the x axis, and the z axis completes the right-handed set | 1, 0, 0 and 0, 1, 0 |
| `@GROUND_NODE` | node of the including deck that takes the place of the ground | the ground |
| `@DRIVE` | `YES`: each turning part is driven through a torsional spring by a joint with a prescribed angle | `NO` |
| `@DRIVE_STIFFNESS` | stiffness of that spring | 1e5 |
| `@SPIN_UP_TIME` | with a drive: the parts start at rest and the joints turn them up to their speeds in this time | the parts start with their spin |
| `@BEAM_MOMENTA` | `SPATIAL`: every beam of the file has `@MOMENTA {SPATIAL}`, for a moving analysis frame | `SECTION` |

The file holds these objects. Each name starts with the prefix.

| Lateral model | Objects of the file |
|---|---|
| shaft | a node `<shaft>_N<k>` per node of the lateral mesh and a beam `<shaft>_B<k>` per element of that mesh; a section `<shaft>_S<k>` per segment with the stiffnesses E A, κ G A, 2 G I and E I and the inertias ρ A, ρ I and ρ I_p per unit length (with the stiffness area and inertia of the segment where they are given) |
| point body | a node and a rigid body of its name |
| disk | a rigid body of its name on the node of its station |
| link | a spring of its name, and the sensors `<link>_D` (`DEFORMATION`), `<link>_F` (`FORCE`) and, for a law, `<link>_L` (`LAW`) |
| unbalance | the offset U / m of the mass center of the disk or point body at its station, times the parameter `UNBALANCE_FACTOR`; at a station of a shaft without a disk, offsets of the mass centers of two beam elements next to the station, in sections `<shaft>_S<k>_U<j>` |
| displacement sensor | a `DISPLACEMENT` sensor of its name on the node of its station |
| spin of a turning part | an initial motion `SPIN_<part>` about the rotor axis with the speed ratio of the part times the parameter `OMEGA` |

The parameters of the file are `OMEGA`, `UNBALANCE_FACTOR` (1) and `DAMPING_TIME` (0), the structural damping time of
all shaft sections. The option `-p`, a parameter study or a trim of the including deck changes them, so one file
serves a range of speeds unless it holds coefficients taken at the reference speed. A deck that takes the file needs
no initial conditions of its own for the rotors: each turning part starts with its spin, and `MODES` with
`@STEADY_SPIN {YES}` gives the whirl eigenvalues at that speed.

**Springs.** The lateral displacements y and z of a link are the deformations d2 and d3 of its spring, and its
slopes θ and β are φ3 and −φ2. The spring axes are the axes of the lateral model. A link with an offset enters with its
coefficients transferred to its two points, which must be at one station. A spring to a turning part has
`@FREE_ROTATION {YES}`, and its node a is the part that does not turn, so that its axes stay at rest: this is point B
of the link, or point A if point B alone turns. In that second case the sensors `<link>_D`, `<link>_F` and the
forces of `<link>_L` give the opposite of the lateral outputs `R:`, `F:` and `L:`, and the center of a law changes
its sign. With `@NONLINEAR_LAWS {YES}` a squeeze film or a
contact becomes the law of the spring beside the coefficients that its `@LINEAR_PART` names, and a `LINEAR` law adds
its coefficients to those of the link. Coefficients with a speed table or a power law are taken at the reference
speed, which the log notes.

A link between two turning parts, such as an intershaft bearing, has no part at rest. Its coefficients must be
isotropic (k_yy = k_zz and k_yz = −k_zy in every 2 × 2 block of the stiffness and of the damping), node a of its
spring is point B, and the spring axes turn with that part. A damper in turning axes differs from the damper of the
lateral model, which acts on the velocities in axes at rest. The file therefore adds to the stiffness the term
Ω_B C S, in which Ω_B is the spin speed of the part of point B and S turns a vector by a quarter turn about the rotor
axis; with it the spring gives the forces of the lateral model, which the log notes. The term holds the parameter
`OMEGA` and is valid at a constant speed.

**Drive.** Without a drive the rotors turn freely from their initial motion, which suits eigenvalue analyses and runs
at constant speed. With `@DRIVE {YES}` each turning part has a node `<part>_DRIVE` at its first station on a revolute
joint about the rotor axis, with the prescribed angle r (Ω t + a t² / 2): r is the speed ratio of the part, Ω the
parameter `OMEGA` and a the parameter `SPEED_RATE` (0). A spring `<part>_COUPLING` of the stiffness
`@DRIVE_STIFFNESS` about the rotor axis joins that node to the part, and the sensor `<part>_ANGLE` gives the angle of
the joint. A run-up is then a time analysis with a value of `SPEED_RATE`, and its block `@SPEED_CURVES` gives the
curves against speed. The file ends with comment lines that hold the lines of such a block for its sensors.

With `@SPIN_UP_TIME` the file has no initial motion. The parts start at rest and the reference speed of the drives
rises as Ω (3 s² − 2 s³) with s = t / T over the time T, the parameter `SPIN_UP_TIME`, which has no acceleration at
its two ends. Later than T the angle is r Ω (t − T / 2), and the rate `SPEED_RATE` acts from T on. This form serves
a deck that starts with a static analysis, which begins at rest: the model of an aircraft in a moving analysis frame
(`@FRAME_VELOCITY`, `@FRAME_ANGULAR_VELOCITY`) takes its steady state from a static analysis, and the rotors of the
file are then turned up in the time analysis after it. In a frame at rest a file without `@SPIN_UP_TIME` also takes a
static analysis before the time analysis, which then has `@INITIAL_MOTIONS {YES}`; its rotors start at their speed.
The initial motion of a file without `@SPIN_UP_TIME` is a spin in a frame at rest, so in a moving frame such a file
would start with the velocity of the frame taken away from its parts.

A file for a moving analysis frame is also written with `@BEAM_MOMENTA {SPATIAL}`. Every beam then has
`@MOMENTA {SPATIAL}`, and the velocity of the frame across the rotor axis adds no force to the shafts (see the
momenta of the beams). For a rotor of 291 N on two bearings in a frame that moves at 40 m/s across its axis, the mean
forces of the bearings are 1.88 N off without this keyword at a time step of 5e-5 s.

**Models that the file cannot hold.** Every body of the multibody model needs mass and inertia about every axis. A
disk or point body without mass or transverse inertia, a turning body without polar inertia and a shaft segment
without mass or inertia are refused; a body that does not turn and has no polar inertia takes twice its transverse
inertia, with a note. A law at an offset, a law with the center `STATIC` and a law between two turning parts are
refused. With a drive, damping between two turning parts and a part with a spin table are refused, and a spin-up
time is refused without a drive. Sensors of
velocity and acceleration are left out with a note. With turned axes the displacement sensors give their components
in the axes of the analysis frame.

**Unbalances at stations without a disk.** The beam elements of a shaft have their mass centers on the axis. An
unbalance U at a station of a shaft without a disk is written as first moments of mass of two beam elements, with
shares that leave the resultant at the station. The elements of the lengths l1 and l2 on the two sides of the station
take U l2 / (l1 + l2) and U l1 / (l1 + l2). At an end of the shaft the element of the length l1 at the end and the
next one of the length l2 take U (2 l1 + l2) / (l1 + l2) and -U l1 / (l1 + l2); a shaft with one beam element and
such an unbalance is refused. A beam whose elements differ takes its sections along the beam (`@SECTIONS`). A note
names each unbalance placed in this way.

**Number of beam elements.** The beam element of the multibody model has linear shape functions and the element of the
lateral model cubic ones, so the multibody model needs more elements: its differences from the lateral model fall with
the square of the element length. With 8 beam elements per element of the lateral mesh the lowest whirl eigenvalues of
the two models differ by less than 1e-3.

The multibody model also has the torsional and axial modes of the rotors, which the lateral model does not have. A
torsional mode can lie next to a whirl mode. The mode shapes of `MODES` (`@MODE_SHAPES`) tell them apart: a
torsional mode has its largest rotation about the rotor axis.

### Thermal bow of a rotor at rest

After a shutdown the rotor of a turbomachine cools in air that rises around it. Its top stays warmer than its bottom,
and the shaft bends. A deck of the lateral model can hold the thermal model of one shaft. The analyses `THERMAL_BOW`
and `THERMAL_STEADY` solve the temperature field of that shaft at rest, turn the temperature difference across each
section into a curvature of the beam elements, and give the bow of the rotor on its supports, the margins at given
clearances and the response of the bowed rotor when it is started again. The natural convection around the rotor is
known within ranges only: `THERMAL_STUDY` repeats the cooling over these ranges and gives the range of the bow. The
deck `examples/basic_rotor_cooling.rdk` is a short complete example with given film coefficients.

```
@THERMAL_MATERIAL_DEFINITION {
    @THERMAL_MATERIAL_NAME {STEEL} { @CONDUCTIVITY {25} @DENSITY {7800} @SPECIFIC_HEAT {500} @EXPANSION {1.2e-5} }
}
@THERMAL_MODEL_DEFINITION {
    @BODY {ROTOR} @LEVEL {2} @CELL_SIZE {0.005}
    @SECTION {0.00, 0.25, 0.03, 0.015}
    @SECTION {0.25, 0.31, 0.09, 0.015}
    @SECTION {0.31, 0.60, 0.03, 0.015}
    @INITIAL_TEMPERATURE {400}
}
@FILM_DEFINITION {
    @FILM_NAME {AIR} { @FILM_TYPE {STILL_AIR} @DIAMETER {0.06} @AMBIENT_TEMPERATURE {20} @EMISSIVITY {0.6} }
}
@ANALYSIS_DEFINITION {
    @ANALYSIS_NAME {COOLING} {
        @ANALYSIS_TYPE {THERMAL_BOW} @END_TIME {3600} @TIME_STEP {30} @OUTPUT_EVERY {2}
        @CLEARANCE {SEAL, 0.28, 0.3e-3}
        @SPEED_RANGE {200 * RPM, 12000 * RPM, 119}
    }
}
```

**Temperature field.** The temperature is a series in the angle φ around the rotor, measured from its top, which
is the +z side:

```
T(x, r, φ, t) = T0(x, r, t) + T1(x, r, t) cos φ + T2(x, r, t) cos 2φ + ...
```

T0 is the mean around the circumference, and 2 T1 at the outer surface is the difference between top and bottom. The
harmonics are coupled only by films whose coefficient varies around the circumference: with h(φ) = h0 + h1 cos φ, a
warm rotor that loses more heat at its bottom than at its top develops T1 from T0. Two levels of detail are
available.

- Level 1 divides the rotor into stations along x. Each station has the mean temperature T0 and the amplitude T1 of a
  first harmonic with the radial shape (r + ri²/r) / (R + ri²/R), the exact shape of a steady first harmonic in a ring
  with an insulated bore. The mean temperature is uniform over the radius, which suits shafts and drums with a small
  Biot number h R / k. In a transient of a solid section the model removes a top-to-bottom difference 18 % faster
  than the exact solution.
- Level 2 solves each harmonic on a mesh of linear triangles in the plane (x, r) of the revolved section, so that
  disks, drums and material zones have their own radial fields.

**Bow.** The thermal curvature of a section is κ = −∫ α E T z dA / ∫ E z² dA, to which only the first harmonic
contributes, and the curvature of a beam element is the mean over the element. The curvatures load the beam elements
of the shaft in the plane of z, and the static solution of the lateral model at rest gives the bow w(x) on the
supports. A rotor that is hotter at the top bows upward between two bearings. On two supports the rotor takes its
stress-free shape on the bearing line; with more supports the bearings have reactions.

**Surroundings.** What the rotor exchanges heat with is given in one of two ways. Film regions
(`@REGION_DEFINITION`) name the situation of each length of the rotor, such as still air or an annulus inside a
casing; the program chooses the film laws with recommended values and ranges of their inputs. Films
(`@FILM_DEFINITION`) give every law with all its inputs. One deck may hold both.

**Units.** The thermal model is dimensional. The film laws other than `CONSTANT` hold the properties of air at
101,325 Pa, the acceleration of gravity and the Stefan–Boltzmann constant in SI units, so a deck that uses them is
written in SI units with times in seconds. Temperatures are in degrees Celsius with the default
`@TEMPERATURE_OFFSET`, and in kelvin with the offset 0.

#### `@THERMAL_MATERIAL_DEFINITION`, `@THERMAL_MATERIAL_NAME`

| Keyword | Values | Default |
|---|---|---|
| `@CLASS` | `STEEL`, `IN718`, `TI64` or `ALUMINUM`: values of a class of materials; `AUTO`: the class chosen for the structural material of the same name | none |
| `@CONDUCTIVITY` | k | the class, or *required* |
| `@DENSITY` | ρ > 0 | the class, or *required* |
| `@SPECIFIC_HEAT` | c | the class, or *required* |
| `@EXPANSION` | coefficient of thermal expansion α | the class, or 1.2e-5 |
| `@YOUNG_MODULUS` | E, the weight of the curvature integral of level 2 | the class, or 2e11 |
| `@EMISSIVITY` | emissivity of the surface, which a film region of the rotor takes when it gives none | the class, or 0.8 |

Each of k, c, α and E is one value, or pairs `T, value` with increasing temperatures; the property is then linear
between the pairs and constant outside them. With a table of k or c the matrices of the model are assembled again
in every step.

The classes hold rounded handbook values from 20 to 600 °C (400 °C for `TI64`) in SI units and degrees Celsius:
low-alloy steel, the nickel alloy 718, Ti-6Al-4V and a wrought aluminum alloy with constant values. They are not the
data of one alloy or of one heat treatment. A property given beside the class replaces its value.

The thermal materials are separate from the materials of the shafts, and `@MATERIAL` or `@MATERIAL_SPAN` places them.
In a deck without thermal materials, or with `@MATERIAL_FROM_SHAFT {YES}` in the thermal model, each segment of the
shaft instead has the thermal material with the name of its structural material. If the deck defines none of this
name, it has the values of a class, which the program chooses from the name, the Young's modulus and the density of
the structural material; the log names the class chosen. A thermal material of this name with `@CLASS {AUTO}` has the
values of the same class, except for the properties given beside it.

#### `@THERMAL_MODEL_DEFINITION`

The block has no name, and a deck holds one at most.

| Keyword | Values | Default |
|---|---|---|
| `@BODY` | shaft whose beam elements receive the curvature | *required* |
| `@LEVEL` | 1 or 2 | 1 |
| `@HARMONICS` | highest harmonic: 0 to 8 on level 2, 0 or 1 on level 1 | 1 |
| `@SECTION` | `x0, x1, outer radius, bore radius` and optionally `area, second moment of area`: a length of the rotor with constant radii (repeatable) | the segments of the shaft |
| `@PROFILE` | name of a profile that gives the sections, in place of `@SECTION` | |
| `@DISK_LAYOUT` | level 2: `disk, rim radius, material, inner radius, core radius`: a disk of the lateral model added to the segments of the shaft (repeatable), in place of `@SECTION` | |
| `@MESH` | level 2, mesh of a profile or of a layout: `STEPPED`, `DELAUNAY`, or `AUTO`: stepped if the outline allows it | `AUTO` |
| `@CELL_SIZE` | level 1: largest length of a station; level 2: size of the triangles along x | 0.01 |
| `@RADIAL_CELL_SIZE` | level 2: size of the triangles along r | the cell size |
| `@MATERIAL` | thermal material of the rotor | the only material |
| `@MATERIAL_SPAN` | `x0, x1, material`: material between x0 and x1 (repeatable, with increasing x0) | |
| `@MATERIAL_FROM_SHAFT` | `YES`: the thermal material of each segment comes from its structural material | `YES` without thermal materials, else `NO` |
| `@MATERIAL_ZONE` | level 2: `x0, x1, r0, r1, material`: material of the triangles whose centroid lies in this rectangle (repeatable) | |
| `@CORE_RADIUS` | `x0, x1, radius`: between x0 and x1 the curvature is taken from the metal inside this radius (repeatable) | the whole section |
| `@CORE_DETECTION` | `radius ratio, length ratio`: core radii of the short thick parts that the program finds in the sections | none |
| `@INITIAL_TEMPERATURE` | one temperature, or pairs `x, T` with increasing x | *required* without running films |
| `@MESH_NODES`, `@MESH_TRIANGLES` | level 2: the mesh as pairs `x, r` and as triples of node numbers counted from 1 | mesh of the sections |
| `@RUNNING_FILM` | level 2: `name, surface, x0, x1, coefficient, temperature` and optionally `r_min, r_max` (repeatable) | none |
| `@RUNNING_ITERATIONS` | iterations of the steady solution with the running films | 4 |
| `@RUNNING_START_TEMPERATURE` | temperature at which these iterations start | 300 |
| `@AMBIENT_TEMPERATURE` | temperature of the surroundings of the film regions | 20 |
| `@THETA` | weight of the new time level in the time integration, in (0, 1]: 1 is the implicit Euler method, 0.5 the trapezoidal rule | 1 |
| `@PICARD_ITERATIONS` | iterations of a time step in a model whose coefficients depend on the temperatures | 1 |
| `@TEMPERATURE_OFFSET` | value added to the temperatures of the deck to obtain absolute temperatures | 273.15 |

The sections are given from one end of the rotor to the other and join without a gap. Each has the area
π (R² − ri²) and the second moment π (R⁴ − ri⁴) / 4 of its radii unless both are given, which serves a section such
as a bladed drum. Without `@SECTION` each segment of the shaft gives one section, the annulus with its area and its
second moment of area. Level 1 divides each section into equal stations no longer than the cell size. Level 2 builds
a mesh of triangles from the sections. A rotor with cones or fillets is given by a profile, which the program meshes.
A mesh made elsewhere is given by `@MESH_NODES` and `@MESH_TRIANGLES`; the sections then give the length of the rotor
and the outer radius at which the top-to-bottom difference is reported.

The initial temperature is uniform, or linear between the pairs of a table and constant beyond its ends. With
`@RUNNING_FILM` the initial state is instead the steady field of the running machine: each running film is a constant
film coefficient to a gas temperature on a part of the surface (`OUTER`, `BORE`, `END` or `ALL`), and the steady
solution with these films, which has no first harmonic, is the state at shutdown. The numbers of a running film may
be expressions. Three functions give the coefficients on a rotor that turns at the speed ω in air of the temperature
T and the pressure p, with the properties ν, k and Pr of air there:

| Function | Surface | Correlation |
|---|---|---|
| `h_free_disk(omega, r, T, p, f)` | face of a disk of radius r | h = f 0.0151 Re^0.8 k / r with Re = ω r² / ν: turbulent free disk (Owen and Rogers 1989) with a factor f for a face enclosed by a stator wall |
| `h_rotating_cylinder(omega, D, T, p)` | shaft of diameter D | h = 0.133 Re^(2/3) Pr^(1/3) k / D with Re = ω D² / ν (Anderson and Saunders 1953, Kays and Bjorklund 1958) |
| `h_rim(omega, r, c, T, p)` | rim of a disk of radius r and width c under a blade row | h = 0.037 Re^0.8 Pr^(1/3) k / c with Re = ω r c / ν: turbulent flat plate in a stream of the speed ω r (Bergman et al. 2011) |

With the values of an engine point the temperature field at shutdown then comes from the gas path at idle, as in the
example `t700_thermal_study.rdk`.

The beam model of a rotor often has only the core of a disk or of another short, thick part, the remainder being a
rigid disk. `@CORE_RADIUS` makes the curvature of such a length the one of the metal inside the core radius, so that
it belongs to the section whose stiffness the beam elements have. `@CORE_DETECTION {1.5, 0.5}` finds such parts in
the sections with the rule of `@DISK_DETECTION`, which is described with the shafts: parts whose largest radius is at
least 1.5 times their core radius and whose length is at most 0.5 times their largest diameter. The log lists the parts
found. Inside a core radius there must be metal on its whole length.

The time integration treats rows without heat capacity implicitly whatever `@THETA` is. A model with radiation, with
a film law that depends on the temperatures or with tabulated material properties is not linear: its coefficients are
evaluated at the state of the iteration before, and `@PICARD_ITERATIONS` repeats the step with the new state. A
linear model is factorized once.

#### Profile of the rotor

`@PROFILE` takes a profile (`@PROFILE_DEFINITION`, described with the shafts) as the rotor. One section lies between
two neighboring breakpoints of the profile, with the exact area and the second moment of area of the metal at its
middle. Level 1 uses these sections. On level 2 `@MESH {STEPPED}` meshes them directly, which needs lines along the
axis and normal to it and one interval of metal at every station. `@MESH {DELAUNAY}` builds a triangulation of the
profile with elements of the size `@CELL_SIZE`, in which arcs are replaced by chords. `AUTO` takes the stepped mesh
where it is possible and the triangulation otherwise. The log names the mesh with its numbers of nodes and triangles.
A profile that is a table of sections serves level 1 only.

If the shaft `@BODY` takes its segments from a profile as well, the disks found or given there have their core radii
already. They are then the core radii of the thermal model too, unless it has `@CORE_RADIUS` or `@CORE_DETECTION`.

#### Disks of the shaft

The lateral model has a disk as a lumped mass at one station. A thermal model made from the segments of the shaft does
not contain this mass: the disk has no influence on the temperatures and on the bow. This is the model of a disk that is
given by its mass and its inertias only. If the dimensions of the disk are given and its metal is to take part in the
heat transfer, a layout adds it to the segments of the shaft:

```
@DISK_LAYOUT {TURBINE, 0.045, NICKEL, SHAFT, 0.016}
```

The values are the name of a disk of the shaft, its rim radius, its thermal material, its inner radius and its core
radius. The inner radius is `SHAFT` for a disk on the outer surface of the shaft, `BORE` for a disk whose metal
reaches the bore, or a number. The core radius is `INNER`, the inner radius, or a number. There must be metal inside
it, so a disk that reaches the bore needs a number. The disk becomes an annulus between its inner radius and its rim,
centered at its station, with the width that gives the mass of the disk at the density of its thermal material. The
metal above the core radius has the thermal material of the disk, and the curvature on the width of the disk is taken
from the metal inside the core radius.

Lengths below 0.2 mm would give a poor mesh. A face of a disk nearer than 0.2 mm to a limit of a segment is therefore
moved onto it, and radii that differ by less than 0.2 mm are joined at the smallest one. The log lists the disks with
their faces. A remark of the check of the deck names the disks whose metal takes part in the heat transfer and those
whose metal does not.

A layout defines the parameters `<disk>_X0`, `<disk>_X1` and `<disk>_WIDTH`, the two faces and the width, for the
expressions below it, so the name of the disk has letters, digits and `_` only, with no digit at its start. Running
films and film regions can then refer to the faces of the disks:

```
@RUNNING_FILM {turbine_front, OUTER, TURBINE_X0 - 1e-4, TURBINE_X0 + 1e-4, h_free_disk(OMEGA, 0.045, 700, 1.5e5), 420}
```

#### `@THERMAL_NODE_DEFINITION`, `@THERMAL_LINK_DEFINITION`, `@THERMAL_SOURCE_DEFINITION`

Lumped nodes represent what surrounds the rotor: a casing, the gas of a cavity, the surroundings. The film laws below
add the nodes they need, and these blocks define further ones.

| Keyword of `@THERMAL_NODE_NAME` | Values | Default |
|---|---|---|
| `@CAPACITY` | heat capacity C; 0 gives a node without storage | 0 |
| `@TEMPERATURE` | initial temperature, or the temperature of a fixed node | 20 |
| `@FIXED` | `YES`: the temperature is prescribed | `NO` |
| `@HARMONIC` | n ≥ 1: the node is the amplitude of the cos nφ harmonic of a thin ring of the capacity C | 0 |

| Keyword of `@THERMAL_LINK_NAME` | Values | Default |
|---|---|---|
| `@NODES` | the two nodes | *required* |
| `@CONDUCTANCE` | G: heat flow G (Ta − Tb) | 0 |
| `@RADIATION_AREA` | F A: adds the grey radiation F A σ (Ta⁴ − Tb⁴) | 0 |

| Keyword of `@THERMAL_SOURCE_NAME` | Values | Default |
|---|---|---|
| `@NODE` | node that receives the heat flow | *required* |
| `@DRIVER` | `a, b`: the heat flow is G (Ta − Tb), without a reaction on a and b | *required* |
| `@CONDUCTANCE` | G | *required* |

#### `@REGION_DEFINITION`, `@REGION_NAME`

A film region states where a length of the rotor lies. The program takes the film law for this situation, with
recommended values of its inputs and with the ranges within which measurements and flow solutions leave them.

```
@REGION_DEFINITION {
    @REGION_NAME {SHAFT_END} { @SITUATION {STILL_AIR} @SPAN {0, 0.10} }
    @REGION_NAME {TURBINE}   { @SITUATION {OPEN_GAS_PATH} @SPAN {0.10, 0.30} @CASING_DIAMETER {0.13} }
    @REGION_NAME {DRUM}      { @SITUATION {CAVITY} @SPAN {0.12, 0.25} }
}
```

| `@SITUATION` | Rotor surface | Film law |
|---|---|---|
| `STILL_AIR` | outer surface without a casing | `STILL_AIR` |
| `SEALED_ANNULUS` | outer surface in a closed annulus inside a casing | `ANNULUS_RING` |
| `OPEN_GAS_PATH` | outer surface in an annulus that is open at an end, such as a compressor or a turbine | `ANNULUS_RING` with draft |
| `CAVITY` | wall of a closed cavity, such as the bore of a drum | `CAVITY_RADIATION` |

| Keyword | Values | Default |
|---|---|---|
| `@SITUATION` | see above | *required* |
| `@SPAN` | x0, x1: length of the region; it is limited to the rotor | the whole rotor |
| `@RADII` | level 2: r_min, r_max of the surface | no limits |
| `@SURFACE` | `CAVITY`: `BORE`, `OUTER` or `ALL` | `BORE` |
| `@EMISSIVITY` | `CAVITY`: emissivity of the wall | 0.5 |
| `@ROTOR_DIAMETER` | diameter of the correlations | largest outer diameter on the span |
| `@ROTOR_EMISSIVITY` | emissivity of the rotor surface | that of the thermal material at the middle of the span |
| `@FIRST_HARMONIC` | h1 / h0 of the film on the rotor; a value given here has no range | the recommended value |
| `@SCALE` | factor on the mean convective coefficient | 1 |
| `@RANGE` | `input, low, high`: ends of the range of an input, in place of the recommended ones (repeatable) | |
| `@CORRELATION` | `STILL_AIR`: `CHURCHILL_CHU`, `KUEHN_GOLDSTEIN` or `MORGAN` | `KUEHN_GOLDSTEIN` |

A region inside a casing takes these keywords as well:

| Keyword | Values | Default |
|---|---|---|
| `@CASING_DIAMETER` | inner diameter of the casing | *required* |
| `@CASING_WALL` | wall thickness of the casing | 0.003 |
| `@CASING_CONDUCTIVITY` | conductivity of the casing | 15 |
| `@CASING_HEAT_CAPACITY` | density times specific heat of the casing | 4.0e6 |
| `@CASING_CAPACITY_FACTOR` | factor on the heat capacity of the wall, for flanges and vanes | 1 |
| `@CASING_CAPACITY` | heat capacity of the casing, in place of the one of the wall | |
| `@CASING_EMISSIVITY` | emissivity of the casing | 0.8 |
| `@CASING_TEMPERATURE` | temperature of the casing at the start | |
| `@CASING_RATIO` | the same as a ratio: excess of the casing over the surroundings divided by that of the rotor | 0.8 |
| `@AMBIENT_COEFFICIENT` | loss coefficient on the outside of the casing | 10 |
| `@CASING_STILL_AIR` | `NO`: the loss outside the casing is uniform around it | `YES` |
| `@AMBIENT_FIRST_HARMONIC` | h1 / h0 of this loss for a casing in still air | −0.37 |
| `@FLOW_FORM` | `CELLULAR`, `STAGNANT_CAP` or `BOTH`: distributions of the film on the rotor that a study uses | `BOTH` |
| `@DEPOSIT_HARMONIC` | o1: the heat reaches the casing with the distribution 1 + o1 cos φ | 1 |
| `@NETWORK` | `RING`: law `ANNULUS_RING`; `GAS_NODE`: law `ANNULUS` with one gas node and without flow forms | `RING` |
| `@RATIO` | `GAS_NODE`: coefficient at the lowest point divided by that at the top | 1.4 |
| `@DRAFT` | `OPEN_GAS_PATH`: share of the convective exchange that goes to air drawn through | 0.93 |
| `@DRAFT_GAIN` | `OPEN_GAS_PATH`: coefficient of this share divided by the overall one | 1.5 |
| `@END_FACES` | `SEALED_ANNULUS`: `emissivity, loss coefficient` and optionally `length of the enclosure, capacity`: the two faces that close the annulus, as in the law `ANNULUS_RING` | none |

The surroundings have the `@AMBIENT_TEMPERATURE` of the thermal model. The name of a region is the name of its film,
and that of a cavity with `_cav` added, so the casing temperature of the region `TURBINE` is the column
`node.TURBINE_CAS` of the results.

**Flow forms.** For a hot rotor inside a casing two distributions of the film are available. In the `CELLULAR` form
the flow has cells in the top sector, as measurements in annuli and flow solutions show. The `STAGNANT_CAP` form is
an upper estimate for a layer of hot gas at rest below the top of the casing. The measured top-to-bottom difference of
the sealed rig used for the validation is approximately 2.4 times the result of the `CELLULAR` form, for a reason
that is not known, and the upper estimate includes this excess. The log repeats this remark together with the
conditions of the model that lie outside the measured ranges.

**Inputs and ranges.** Every input has a value and a range, from the end with the weaker to the end with the stronger
effect:

| Input | Quantity | Range |
|---|---|---|
| `FIRST_HARMONIC` | h1 / h0 of the film on the rotor | still air: −0.30 to −0.40, value −0.37; casing: see below |
| `DEPOSIT_HARMONIC` | o1 | 0.85 to 1.05 up to Do / Di = 1.4, rising to 1.30 at 2.6 |
| `AMBIENT_FIRST_HARMONIC` | h1 / h0 outside a casing in still air | −0.30 to −0.40 |
| `EMISSIVITY` | emissivity of the rotor; that of the casing changes by the same amount | ± 0.15 inside 0.05 to 0.95 |
| `SCALE` | factor on the mean convection | 0.75 to 1.30 times the value |
| `AMBIENT_COEFFICIENT` | loss coefficient outside the casing | 0.5 to 1.5 times the value |
| `CASING_RATIO` | ratio of the casing temperature at the start, unless the temperature is given | ± 0.2 inside 0 to 1 |
| `DRAFT` | share of the exchange that goes to air drawn through | 0.5 to 1 |
| `DRAFT_GAIN` | coefficient of this share | 1 to 2 |
| `CAVITY_EMISSIVITY` | emissivity of the cavities | ± 0.15 inside 0.05 to 0.95 |

The first harmonic of the film inside a casing depends on the form. `STAGNANT_CAP` has −0.60 with the range −0.55 to
−0.70. `CELLULAR` has −0.20 (−0.15 to −0.28) up to Do / Di = 1.4 and −0.45 (−0.34 to −0.60) from 2.6 on, and is linear
between. A given value of o1, of the loss outside the casing or of the draft that lies outside its range is itself the
end of the range, and with o1 = 0 or h1 / h0 = 0 outside the casing this input has no range.

#### `@FILM_DEFINITION`, `@FILM_NAME`

A film exchanges heat between a part of the rotor surface and a sink. A model needs at least one film or film region.

| Keyword of every film | Values | Default |
|---|---|---|
| `@FILM_TYPE` | `CONSTANT`, `STILL_AIR`, `ANNULUS`, `ANNULUS_RING`, `CAVITY_RADIATION` or `LINING` | `CONSTANT` |
| `@SURFACE` | `OUTER`, `BORE`, `FACE`, `END` or `ALL` | `OUTER` |
| `@SPAN` | x0, x1: the part of the rotor length | the whole rotor |
| `@RADII` | level 2: r_min, r_max of the surface | no limits |
| `@FACE` | level 1, surface `FACE`: `x`, or `x, inner radius, outer radius` | radii of the two stations at x |

On level 1 a film acts on the outer surface or on the bore of the stations in its span, or on the step face between
two stations of different outer radius. On level 2 `OUTER` is the surface that faces outward together with the step
faces of the outer contour, `BORE` the surface that faces the axis together with the step faces of the bore, `END`
the two end faces of the rotor and `ALL` the outer surface and the bore. A step face belongs to a film only if it
lies inside the span and not on one of its limits. A film that acts on no surface is an error.

**CONSTANT** is a film with given coefficients h = h0 + h1 cos φ + ..., with φ from the top. If the values at the top
and at the bottom are known, h0 is their mean and h1 half of the difference top − bottom. The other types compute their
coefficients themselves, and a known coefficient cannot be given to them.

| Keyword | Values | Default |
|---|---|---|
| `@COEFFICIENT` | harmonics h0, h1, ... of the film coefficient | 0 |
| `@SINK_TEMPERATURE` | harmonics Ts0, Ts1, ... of the sink temperature | 20 |
| `@SINK_NODE` | lumped node that is the sink, in place of the sink temperature | |
| `@SINK_HARMONICS` | harmonics n ≥ 1 of the sink temperature added to a sink node | none |
| `@SINK_HARMONIC_NODE` | `n, node`: harmonic n of the sink temperature is this node (repeatable) | none |
| `@DEPOSIT` | `n, o`: the node of harmonic n receives o / 2 times the mean heat flow of the film (repeatable) | the projection of the flux on cos nφ |
| `@RADIATION_FACTOR` | grey-body factor F of the radiation to the same sink | 0 |
| `@SELF_COEFFICIENT` | c0, c1, ...: a flux c_n T_n on harmonic n of the surface temperature alone | none |

The radiation F σ (T⁴ − Ts⁴) is linearized about the mean temperatures in every step. With `@DEPOSIT` the heat that
leaves the rotor reaches the sink wall with the distribution 1 + Σ o_n cos nφ.

**STILL_AIR** is a horizontal cylinder in still air without a casing. The mean coefficient is evaluated at the
current mean surface temperature from a correlation of natural convection, and an emissivity adds the radiation to
the surroundings.

| Keyword | Values | Default |
|---|---|---|
| `@DIAMETER` | diameter of the correlation | *required* |
| `@AMBIENT_TEMPERATURE` | temperature of the air and of the surroundings | 20 |
| `@CORRELATION` | `CHURCHILL_CHU`, `KUEHN_GOLDSTEIN` or `MORGAN` | `CHURCHILL_CHU` |
| `@SCALE` | factor on the coefficient | 1 |
| `@DISTRIBUTION` | `UNIFORM`, `PIECEWISE`, `HALF_SINE`, `LAMINAR_LAYER` or `KG1980` | `PIECEWISE` |
| `@RATIO` | `PIECEWISE` and `HALF_SINE`: coefficient at the lowest point divided by that at the top | 1.4 |
| `@FIRST_HARMONIC` | h1 / h0, in place of a distribution | |
| `@EMISSIVITY` | emissivity of the surface; 0: no radiation | 0 |

The distribution gives the harmonics of the coefficient around the circumference. `PIECEWISE` is constant over the
top 45° and over the lowest 45° and linear between; `HALF_SINE` rises from the top to the lowest point as sin(φ/2);
`LAMINAR_LAYER` is the thin laminar layer of an isothermal cylinder, with no exchange where the plume leaves; `KG1980`
takes the local Nusselt numbers computed by Kuehn and Goldstein (1980) at the current Rayleigh number. The top of a
hot rotor at rest cools least, so h1 is negative.

**ANNULUS** is a closed annulus of air between the rotor surface and a casing, with one node for the gas. The law adds
the nodes `<film>_GAS` and `<film>_CAS` and the fixed node `<film>_AMB`. The coefficients of the two walls come from
the correlating equations of Kuehn and Goldstein (1976) for horizontal concentric cylinders, the casing loses heat to
the surroundings, and the rotor and the casing exchange grey radiation.

| Keyword | Values | Default |
|---|---|---|
| `@ROTOR_DIAMETER`, `@CASING_DIAMETER` | diameters Di and Do of the two walls | *required* |
| `@LENGTH` | length of the annulus | *required* |
| `@CASING_CAPACITY` | heat capacity of the casing | *required* |
| `@CASING_TEMPERATURE` | initial temperature of the casing | 20 |
| `@AMBIENT_TEMPERATURE` | temperature of the surroundings | 20 |
| `@AMBIENT_COEFFICIENT` | loss coefficient of the outer casing surface | 10 |
| `@CASING_OUTER_DIAMETER` | diameter of the outer casing surface | Do |
| `@ROTOR_EMISSIVITY` | emissivity of the rotor surface; 0: no radiation | 0 |
| `@CASING_EMISSIVITY` | emissivity of the casing | 0.8 |
| `@OUTER_PRANDTL_FACTOR` | `NO`: the outer-wall equation without its Prandtl-number factor | `YES` |
| `@DISTRIBUTION`, `@RATIO`, `@FIRST_HARMONIC` | distribution of the rotor coefficient as for `STILL_AIR`, without `KG1980` | `PIECEWISE`, 1.4 |
| `@STRATIFICATION` | s: the gas seen by the rotor has the first harmonic s (T_rotor − T_casing) | 0 |
| `@GAS_CAPACITY` | heat capacity of the gas node | 0 |

**ANNULUS_RING** is the annulus with a casing ring that has a top-to-bottom difference of its own. The law adds the
nodes `<film>_CAS` (mean casing temperature) and `<film>_CAS1` (its first harmonic) and the fixed nodes `<film>_AMB`
and `<film>_ZERO`. The rotor exchanges heat with the casing wall opposite, at the overall coefficient of the
annulus, and the local sink of the flux is the local casing temperature. It takes the keywords of `ANNULUS` except
the last two, and these:

| Keyword | Values | Default |
|---|---|---|
| `@CASING_CONDUCTANCE` | conductivity times wall thickness of the casing, for the conduction around the ring | 0 |
| `@DEPOSIT_HARMONIC` | o1: the heat reaches the casing with the distribution 1 + o1 cos φ | 0 |
| `@AMBIENT_FIRST_HARMONIC` | h1 / h0 of the loss coefficient on the outer casing surface | 0 |
| `@SCALE` | factor on the convective coefficient | 1 |
| `@DRAFT` | share from 0 to 1 of the convective exchange that goes to air drawn through the annulus | 0 |
| `@DRAFT_GAIN` | coefficient of the draft divided by the overall one, or `CYLINDER` for the coefficient of an isolated cylinder in ambient air | 1.5 |
| `@DRAFT_WEIGHT` | `FAHY2023`, `COS` or `FAHY2020`: distribution of the draft around the circumference | `FAHY2023` |
| `@END_FACES` | `emissivity, loss coefficient` and optionally `length of the enclosure, capacity`, and after them `view factor rotor to casing, view factor casing to casing`: radiation to the two faces that close a sealed annulus, with the node `<film>_END` | none |

The draft represents an annulus that is open at an end, such as a gas path: ambient air enters at the lowest point
and replaces a part of the exchange with the casing. With end faces the rotor, the casing and the faces form a grey
enclosure of three surfaces. The two view factors of an annulus of finite length come from closed forms (Howell's
catalog of configuration factors) for the length of the enclosure, or for `@LENGTH` if this is not given or zero.

**CAVITY_RADIATION** is the grey radiation across a closed cylindrical cavity whose wall is the surface of the film,
for example the bore of a drum. It exchanges no net heat in the mean and levels the harmonics n ≥ 1 of the wall
temperature. Its keyword is `@EMISSIVITY` (*required*).

**LINING** is a layer of low conductivity with heat capacity on a rotor surface, such as an insulation or a coating:
a plane wall of cells, each with a node for the mean and one for the first harmonic.

| Keyword | Values | Default |
|---|---|---|
| `@CONDUCTIVITY`, `@THICKNESS` | conductivity and thickness of the layer | *required* |
| `@HEAT_CAPACITY` | density times specific heat of the layer | *required* |
| `@CELLS` | number of cells across the layer | 8 |
| `@INTERIOR_TEMPERATURE` | temperature of the far face, and optionally its first harmonic | 20, 0 |
| `@ADIABATIC` | `YES`: the far face is insulated | `NO` |
| `@WALL_TEMPERATURE` | rotor wall temperature of the initial state of the layer | the interior temperature |
| `@AREA` | surface area | from the model |

#### THERMAL_BOW and THERMAL_STEADY

`THERMAL_BOW` integrates the cooling from the initial state and gives the bow at the stored times
(`examples/basic_rotor_cooling.rdk`). `THERMAL_STEADY`
gives the steady state and its bow, for example under a sink temperature that differs between top and bottom:
`@SINK_TEMPERATURE {100, 30}` describes air at 130 °C above the rotor and at 70 °C below it. If all coefficients are
constant, the bow and the temperatures of the steady state do not depend on the initial temperature, the density and
the specific heat, so that usual values are sufficient for them. With film regions both analyses give the result for one
flow form and one position of the inputs.

| Keyword | Values | Default |
|---|---|---|
| `@END_TIME`, `@TIME_STEP` | `THERMAL_BOW`: end of the cooling and time step | *required* |
| `@OUTPUT_EVERY` | `THERMAL_BOW`: the results are stored every so many steps, and at the start and the end | 1 |
| `@FIELD_TIMES` | `THERMAL_BOW`: times at which the temperature field is written, each at the nearest step | none |
| `@ITERATIONS` | `THERMAL_STEADY`: iterations of a model that is not linear | 1 |
| `@FLOW_FORM` | film regions inside a casing: `CELLULAR` or `STAGNANT_CAP` | the first form of the regions |
| `@INPUT_POSITION` | film regions: `input, u`: position of an input in its range, from −1 to 1 (repeatable; see THERMAL_STUDY) | 0 |
| `@CLEARANCE` | `name, x, radial clearance`: a station of the bowed shaft at which the margin is reported (repeatable) | none |
| `@SPEEDS` or `@SPEED_RANGE` | reference speeds of the response of the bowed rotor | no response |
| `@REFINE_PEAKS` | `YES`: further speeds at the peaks of its largest amplitude, as in `UNBALANCE_RESPONSE` | `NO` |
| `@RESTART_TIME` | `THERMAL_BOW`: time whose bow the response takes | time of the largest bow |
| `@BOW_PHASE` | angle by which the bow is turned about the axis in the direction of rotation | 0 |
| `@UNBALANCES` | unbalances applied with the bow | none |
| `@OUTPUTS` | outputs of the response | all |

The log and the summary file give the largest bow, its time and its station, and for each clearance the largest bow
at its station over the stored times and the margin that remains. The equivalent unbalance |Σ m_i w_i| is the sum
over the nodes of the shaft of the lateral mass at the node, with its disks, times the bow there: the unbalance of
the bowed rotor about the bearing line.

**Response of the bowed rotor.** With speeds the analysis also gives the synchronous response of the rotor started
again with the bow of the restart time, which is interpolated between the stored times. The bending stiffness of the
shaft acts on the deflection measured from the bowed shape, which turns with the rotor, so the bow acts as a
rotating force K q_bow of constant amplitude: the response equals the bow at rest, rises through the critical speeds
and tends to zero far above them. The file `<analysis>_runup.csv` gives the largest amplitude along the shaft at each
speed, the largest amplitude relative to the turning bow, which is what a proximity probe shows after the
compensation of its slow-roll signal, and the amplitude at the node nearest to each clearance. The shaft of the
thermal model needs a speed ratio that is not zero; a constant spin speed or a spin table is not accepted for it.
Unbalances applied with the bow must be on bodies with the same magnitude of the speed ratio. With the phase 0 the
bow has, at t = 0, the position it has at rest, in the plane of z; the phases of the unbalances are measured from
+y. `@BOW_PHASE` turns the bow about the axis in the direction of rotation of the shaft.

#### THERMAL_STUDY

`THERMAL_STUDY` repeats the cooling of `THERMAL_BOW` over the flow forms and over the ranges of the inputs of the film
regions, and gives the range of the bow. The model needs film regions.

```
@ANALYSIS_NAME {STUDY} {
    @ANALYSIS_TYPE {THERMAL_STUDY} @END_TIME {7200} @TIME_STEP {30}
    @RUNS {CORNERS} @SAMPLES {200} @SEED {1}
    @CLEARANCE {SEAL, 0.28, 0.3e-3}
    @SPEED_RANGE {200 * RPM, 12000 * RPM, 119}
}
```

It takes the keywords of `THERMAL_BOW` except `@FIELD_TIMES`, `@FLOW_FORM` and `@INPUT_POSITION`, and these:

| Keyword | Values | Default |
|---|---|---|
| `@RUNS` | `CENTER`, `ONE_AT_A_TIME` or `CORNERS`: the runs of the study | `CORNERS` |
| `@SAMPLES` | number of runs of a random sample, at least 16 | none |
| `@SEED` | whole number that starts the random numbers of the sample | 1 |

The position u of an input places the input inside its range in all regions at once: u = −1 at the low ends, 0 at the
values and 1 at the high ends, linear on both sides of the value. With n inputs that have a range the study makes
these runs for each flow form:

- `CENTER`: all inputs at their values.
- `<input>:LOW` and `<input>:HIGH`: one input at an end of its range, the others at their values (2 n runs; not with
  `@RUNS {CENTER}`).
- `CORNER:LOW` and `CORNER:HIGH`: every input at the end that gave the smaller, or the larger, bow in the runs before
  (with `@RUNS {CORNERS}`).

The band of the study is the range of the bow over all these runs at every time, and its upper end is the value to
compare with a clearance. The runs at the two corners combine the unfavorable ends of all inputs, so the band is
wider than the spread to be expected. With speeds, the study gives the response of the bowed rotor for the run with
the largest bow and for the center run of each form, all with the bow at the same restart time, by default the time
of the largest bow of all runs.

**Samples.** `@SAMPLES` adds a Latin hypercube sample: each input is placed at random with the same probability
everywhere between u = −1 and 1, and with two flow forms one of them is chosen at random. The percentiles of the
largest bow then describe its spread. For every input the statistics file gives two measures of its effect on the
bow and on its time: the rank correlation of Spearman, and the first-order index, which is the share of the variance
that the input explains alone, estimated from the means of eight bins. A column `DUMMY` that no run uses shows the
values that both measures reach by chance at this sample size. The samples do not enter the band, and the same seed
gives the same sample.

The runs are independent. With the option `-j N` the program computes N of them at the same time, and the results do
not depend on N.

### Result files of the lateral model

| File | Content |
|---|---|
| `log.txt` | model summary, parameters, notes, and per analysis its size, the critical or crossing speeds found and the wall time |
| `<analysis>_campbell.csv` | CAMPBELL: per speed and mode `speed`, `mode`, `branch`, `real`, `imag`, `frequency_hz`, `damping_ratio`, `whirl` (1 forward, −1 backward), `forward_fraction`, then the energy shares |
| `<analysis>_crossings.csv` | CAMPBELL with `@ORDERS`: `order`, `speed`, `frequency_hz`, and the `forward_fraction` of the mode at the start of the interval in which the crossing lies: the speed of the list before the crossing, or a dividing speed (the end of the interval if it starts at standstill) |
| `<analysis>_shaft_crossings.csv` | CAMPBELL with `@SHAFT_ORDERS`: `shaft`, `order`, `speed`, `frequency_hz`, and `forward_fraction`, which is here the share of the whirl in the direction in which the body turns, for the mode at the start of the interval as in the row above |
| `<analysis>_stability.csv` | CAMPBELL: per stability limit `speed`, `frequency_hz`, `whirl`, `forward_fraction`, `change` (1: the mode is unstable above the speed, −1: stable again above it, 0: unstable already at the first speed of the list, 2: unstable at the first speed at which the list has the mode), `lowest_damping_ratio` and `almost_undamped` (1: the instability is so weak that the damping of the shaft material, which the model leaves out, can prevent it); no rows if no mode is unstable |
| `<analysis>_modes.csv` | MODE_SHAPES: per mode `mode`, `real`, `imag`, `frequency_hz`, `damping_ratio`, `whirl`, `forward_fraction`, then the energy shares |
| `<analysis>_shapes.csv` | MODE_SHAPES: per mode and node `mode`, `body`, `x` and the real and imaginary parts of v, w, θ and β (`y_`, `z_`, `slope_y_`, `slope_z_`), scaled so that the lateral component of largest magnitude is 1 |
| `<analysis>.csv` | responses: `speed`, `frequency`, then per output `<output>.y_re`, `.y_im`, `.z_re`, `.z_im`, and the semi-axes of its orbit `.major` and `.minor`; `.major` is the amplitude, from the center of the orbit to its farthest point, and half of the peak-to-peak value |
| `<analysis>_1x_<body>.csv`, `<analysis>_total.csv` | UNBALANCE_RESPONSE of unbalances with forces of several frequencies: the response of each frequency with the columns of `<analysis>.csv`, and the sum with `speed`, then per output `<output>.largest` and `<output>.rms` |
| `<analysis>_critical_speeds.csv` | CRITICAL_SPEEDS: `critical_speed`, `peak_speeds` (number of peak speeds in the group), `lowest`, `highest` |
| `<analysis>_peaks.csv` | CRITICAL_SPEEDS: `case`, `output`, `speed`, `amplitude`, and `refined_speed` and `refined_amplitude` with `@REFINE_PEAKS` |
| `<analysis>_maxima.csv` | CRITICAL_SPEEDS: `case`, `output`, `maximum` of the component over the speed list |
| `<analysis>_history.csv` | run-ups: per sample `time`, `speed`, `angle`, the angle `angle.<body>` of each body of `@CURVE_SHAFTS`, then per output `<output>.y` and `<output>.z`; one column `<output>` for `N:` and `E:` |
| `<analysis>_curves.csv` | run-ups: per speed bin `speed` (the middle of the bin), `speed_from`, `speed_to`, then per output `<output>.max`, `.1x`, `.0x` and `.1x.<body>` for each body of `@CURVE_SHAFTS`, or `.max` and `.min`, or `.max` and `.contact`; `nan` where a bin has no value |
| `<analysis>_run.csv` | run-ups: `steps`, `samples`, `time_step`, `unknowns`; NONLINEAR_RUNUP also `reduced_unknowns`, `modes`, `newton_iterations_max`, `newton_failures`, `newton_residual_max`, `energy_residual` and `energy_exact` (1, or 0 for an approximate check) |
| `<analysis>.rdk` | MULTIBODY_DECK: the model as the blocks of a multibody model |
| `<analysis>_bodies.csv` | MODEL_DATA: per shaft and point body `body`, `kind`, `role`, `speed_ratio`, `spin_speed`, the number of its `nodes` and its ends `x0` and `x1`, then of the body with its disks `mass`, `center` (x of the center of mass), `transverse_inertia` about that center and `polar_inertia`, and the parts `segment_mass` and `disk_mass` |
| `<analysis>_nodes.csv` | MODEL_DATA: per node `node`, `body`, `x` |
| `<analysis>_segments.csv` | MODEL_DATA: per segment `body`, `x0`, `x1`, `material`, `area`, `inertia`, `polar_inertia`, `stiffness_area`, `stiffness_inertia`, `shear_coefficient`, `mass`, and the radii `outer_radius` and `inner_radius` of the ring with its area and second moment of area |
| `<analysis>_disks.csv` | MODEL_DATA: per disk `disk`, `body`, `x`, `mass`, `transverse_inertia`, `polar_inertia`, and for a disk from a profile its ends `x0` and `x1`, its `core_radius` and its `largest_radius` (`nan` for other disks) |
| `<analysis>_links.csv` | MODEL_DATA: per link `link`, its points `body_a`, `x_a`, `body_b`, `x_b`, its `offset`, the 4 × 4 stiffness matrix `k11` to `k44` in the order y, z, θ, β and the damping matrix `c11` to `c44` |
| `<analysis>_static.csv` | NONLINEAR_RUNUP with `@START {STATIC}`: per law `link`, the link coordinates `y`, `z`, the force of the law `force_y`, `force_z`, `contact_force` and `eccentricity` at rest |
| `<analysis>_history.csv` | thermal analyses: per stored time `time`, `mean_temperature` of the rotor, `top_bottom_max` (largest top-to-bottom difference of a beam element), `bow_peak` and its station `bow_peak_x`, `unbalance` (the equivalent unbalance), then the temperature `node.<name>` of each lumped node |
| `<analysis>_elements.csv` | thermal analyses: per stored time and beam element `time`, `element`, `x0`, `x1`, `curvature`, `top_bottom` |
| `<analysis>_bow.csv` | thermal analyses: per stored time and node of the shaft `time`, `x`, `bow` (the displacement w on the supports) |
| `<analysis>_summary.csv` | thermal analyses: the largest bow `bow_peak` with its `time` and `x`, the equivalent `unbalance` at that time, and `top_bottom_max` |
| `<analysis>_margins.csv` | thermal analyses with `@CLEARANCE`: `clearance_name`, `x`, `clearance`, the largest `bow` at the station and its `time`, `margin` (clearance minus bow) and `ratio` (bow divided by clearance), in the order of increasing margin |
| `<analysis>_field.csv` | THERMAL_BOW with `@FIELD_TIMES`, and THERMAL_STEADY: per time and point of the thermal model `time`, `x`, `r` and the harmonics `T0`, `T1`, ...; a point of level 1 is a station, with the outer radius as `r` |
| `<analysis>_runup.csv` | thermal analyses with speeds: per speed `speed`, `frequency`, the largest major semi-axis along the shaft `amplitude_max` and its station `amplitude_max_x`, the largest one relative to the turning bow `relative_max`, then `amplitude.<clearance>` at the node nearest to each clearance |
| `<analysis>_restart.csv` | thermal analyses with speeds: the restart time `time`, the largest `bow` along the shaft at that time, and the largest amplitude of the run-up `amplitude_max` with its `speed` |

A `THERMAL_STUDY` writes these files. The columns of a flow form start with its name (`CELLULAR`, `STAGNANT_CAP`,
`GAS_NODE` or `STILL_AIR`).

| File | Content |
|---|---|
| `<analysis>_runs.csv` | per run `run`, `form`, `label`, the largest bow `bow_peak` with its `time` and `x`, the equivalent `unbalance` and `top_bottom_max`, then the position `u.<input>` of every input with a range |
| `<analysis>_ranges.csv` | per region, form and input the `low` end, the `value` and the `high` end |
| `<analysis>_band.csv` | per stored time `time`, `band_low` and `band_high`, then per form `<form>.center`, the range `<form>.low` and `<form>.high` of its runs, and for its center run `<form>.top_bottom` and `<form>.mean_temperature` |
| `<analysis>_sensitivity.csv` | per form and input the largest bow at the two ends of the range, `bow_low` and `bow_high`, and its times `time_low` and `time_high` |
| `<analysis>_margins.csv` | with `@CLEARANCE`: per run and clearance the columns of the margins file above, after `run`, `form` and `label` |
| `<analysis>_bow.csv` | per node of the shaft `x` and the bow at the time of the largest bow: `LOWER` and `UPPER` for the runs with the smallest and the largest bow, and `<form>.CENTER` |
| `<analysis>_elements.csv` | per beam element `element`, `x0`, `x1` and its top-to-bottom difference at the time of the largest bow, `UPPER` and `<form>.CENTER` |
| `<analysis>_nodes.csv` | per stored time the temperatures `<form>.<node>` of the lumped nodes in the center runs, such as `CELLULAR.TURBINE_CAS` |
| `<analysis>_summary.csv` | number of runs `runs`, the runs with the smallest and the largest bow, `run_low` and `run_high`, their bows `bow_low` and `bow_high`, and the ranges over all runs of the time of the largest bow, `time_min` and `time_max`, and of the equivalent unbalance, `unbalance_low` and `unbalance_high` |
| `<analysis>_runup.csv`, `<analysis>.csv` | with speeds: the response of the bowed rotor as above, with the columns `UPPER.` and `<form>.CENTER.`, and the outputs of the response for `UPPER` |
| `<analysis>_restart.csv` | with speeds: one row per `run` of the file above (`UPPER`, `<form>.CENTER`) with the columns of the single analysis |
| `<analysis>_samples.csv` | with `@SAMPLES`: per sample `sample`, `form`, `bow_peak`, `time`, the positions `u.<input>`, `flow_form` with two forms, and `dummy` |
| `<analysis>_statistics.csv` | with `@SAMPLES`: per `input` the rank correlation and the first-order index of the bow (`spearman_bow`, `first_order_bow`) and of its time (`spearman_time`, `first_order_time`) |
| `<analysis>_percentiles.csv` | with `@SAMPLES`: `percent` (0, 5, 25, 50, 75, 95, 100) and the largest bow `bow_peak` |

The forward fraction of a mode is the share of the forward circular components in the orbits of all nodes; it is 1 for
a forward circular whirl, 0 for a backward one and 0.5 for a planar motion. The energy shares are the columns
`kinetic.<body>` and `kinetic_role.<role>` (shares of the kinetic energy by shaft or point body and by role),
`strain.<link>` with its parts `strain_lateral.<link>` and `strain_tilt.<link>` (shares of the strain energy in each
link) and `strain_shafts` (the share in the bending of the shafts).

### Decks from the workbench

The optional workbench for FreeCAD makes its models and runs its analyses with decks of this format. The panels
"build analysis model" and "multibody analysis" have a button that saves the deck of the open document, which then runs
without FreeCAD. The panels of the nonlinear run-up and of the multibody analysis can also store the deck of each run
together with its result files.

## Examples

The folder `tests/decks` holds the decks of the test programs. They are short, and together they use most of the
keywords.

| Deck | Model |
|---|---|
| `beam_tip_moment.rdk` | cantilever rolled into a full circle by a tip moment (static, 40 load steps) |
| `spin_up.rdk` | beam spun up by a driven revolute joint |
| `rotor_whirl.rdk` | shaft with an overhung disk on damped bearings: whirl eigenvalues in the turning frame at four speeds |
| `rotor_whirl_inertial.rdk` | the same rotor spinning in the inertial frame on bearings with unequal and cross-coupled stiffness: whirl eigenvalues about the steady spin |
| `gear_pair.rdk` | spur pair on elastic bearings: spin-up and coupled lateral–torsional modes |
| `planetary.rdk` | planetary set (sun, three planets, fixed ring): static load sharing and time response |
| `pendulum.rdk` | compound pendulum released from 2 rad |
| `engine_fuel_cut.rdk`, `engine_fuel_cut_internal.rdk` | single-spool turboshaft, fuel cut from the design point (spool as a node, or internal) |
| `engine_two_spool.rdk` | two-spool engine run-down |
| `engine_gearbox.rdk`, `engine_quill.rdk` | turboprop spool driving a propeller and dynamometer through a rigid gearbox, or a quill shaft |
| `governors.rdk` | three governor laws on an imposed speed history |
| `closed_loop.rdk` | fuel governor on a turboshaft with a load step |
| `engine_start.rdk` | static analysis, propeller turned up by a joint that is released when the engine starts, net thrust on the casing |
| `propeller.rdk` | three-bladed propeller with flexible blades in axial flight: steady solution in the turning frame and its modes |
| `lateral_rotor_whirl.rdk` | the shaft of `rotor_whirl.rdk` as a lateral model: whirl eigenvalues in the fixed frame at four speeds |
| `lateral_feature.rdk` | two-rotor layout that uses every keyword of the lateral model, with the five analyses |
| `lateral_dampers.rdk` | shaft with heavy dampers to the ground: real eigenvalues near the shift of the sparse eigenvalue solver |
| `shaft_profile.rdk` | rotor of two materials with a wheel, from its outline: segments, the wheel as a disk, tables of the model, whirl, unbalance response and thermal bow |
| `runup_feature.rdk`, `runup_laws.rdk` | run-ups of the two-rotor layout in time, linear and with every nonlinear law of the links |
| `thermal_l1.rdk`, `thermal_l2.rdk`, `thermal_ring.rdk`, `thermal_l1law.rdk`, `thermal_study.rdk` | thermal models of both levels with every film law and lumped network: cooling, steady state, bow, margins and response of the bowed rotor |
| `thermal_regions.rdk` | overhung rotor with a disk in three film regions and a cavity, with materials and sections from the shaft: study with samples, and one run of a flow form |
| `thermal_profile.rdk` | rotor with a conical part and a wheel given by a profile: triangulation, view factors of end faces, every input of the regions away from its value |
| `thermal_layout.rdk`, `thermal_layout_values.rdk` | shaft with three disks of a layout and films of the running rotor, as expressions and as numbers |
| `thermal_closed.rdk` | hollow shaft on two supports under a sink temperature that differs between top and bottom: steady first harmonic, curvature and bow |

`engine_common.rdk` holds the parameters the engine decks include.

The folder `examples` holds decks to start from, and models of three engines from public and inferred data.
`examples/README.md` describes the models and their results.

| Deck | Model |
|---|---|
| `simple_rotor.rdk` | start here: shaft with one disk on two bearings; Campbell diagram, unbalance response, critical speeds |
| `geared_shafts.rdk` | start here for drive trains: motor, shaft, gear pair, shaft and load; torsional frequencies, and the torques after the motor is switched on |
| `rotor_outline.rdk` | generic rotor with two disks from one outline: segments, disks and thermal sections; Campbell diagram, unbalance response, thermal bow |
| `airplane_wakes.rdk` | propeller, elastic wing and tail with vortex wakes that act on each other: steady start and time response |
| `basic_static_load.rdk` | beams under a load and their weight: deflection, reactions of the support |
| `basic_mechanism.rdk` | rigid bodies on joints with a prescribed rotation: motion, joint forces, torque of the drive |
| `basic_drive_start.rdk` | start of a motor against a torque that depends on the speed, time to a speed |
| `basic_gear_mesh.rdk` | gear pair at a constant speed with a variable mesh stiffness and a transmission error: dynamic tooth force |
| `basic_planetary_gear.rdk` | planetary gear stage with four planets: torsional natural frequencies |
| `basic_rotating_blade.rdk` | natural frequencies of a rotating blade at several speeds, with a parameter study |
| `basic_propeller.rdk` | propeller at a flight point: pitch for a thrust, torque, efficiency |
| `basic_hover_rotor.rdk` | helicopter rotor in hover: collective pitch for a thrust with a trim |
| `basic_wing.rdk` | elastic wing in steady flight with its vortex wake: lift, induced drag, deflection |
| `basic_engine_performance.rdk` | steady states of an engine at fuel flows, altitudes and a Mach number |
| `basic_rotor_cooling.rdk` | hot rotor that cools at rest in its casing: thermal bow, temperatures of the rotor and of the casing |
| `t700_fuel_step.rdk` | T700-class turboshaft driving a dynamometer through the power-turbine shaft: step of the fuel flow |
| `t700_reference_step.rdk` | the same drive train with a fuel governor on the dynamometer speed: step of the reference speed |
| `t700_lateral.rdk` | lateral model of the T700-class engine (two rotors, squeeze-film dampers, casing on its mounts): Campbell diagram with the 1x lines of both rotors, unbalance response, critical speeds |
| `t700_runup.rdk` | run-up of the T700-class gas generator in time: linear model, and the squeeze-film dampers as nonlinear films at two unbalance levels |
| `p400_lateral.rdk` | lateral model of the P400-class micro turbojet (rotor, shaft tunnel, casing): Campbell diagram, unbalance response, critical speeds |
| `p400_fuel_cut.rdk` | the P400-class engine as a multibody model, a flexible rotor on two bearings in a flexible casing: fuel cut at 98,000 rpm |
| `tpe331_flight.rdk` | TPE331-class turboprop geared to a flexible three-bladed propeller with a pitch governor: trim from altitude, airspeed and thrust, then a step of the fuel flow |
| `tpe331_fuel_cut_hold.rdk`, `tpe331_fuel_cut_governed.rdk` | fuel cut in cruise with the pitch held, or governed down to its limit: windmilling |
| `t700_thermal_bow.rdk`, `p400_thermal_bow.rdk` | cooling of the T700-class gas generator and of the P400-class rotor after a shutdown from idle: thermal bow, margins at the clearances, and response of the bowed rotor |
| `t700_thermal_study.rdk`, `p400_thermal_study.rdk` | the same rotors with their disks and with the films of the running engine from the gas path at idle: range of the thermal bow over the flow forms and the uncertain inputs |
| `compare_t700_gas_path.rdk` | gas path of the T700-class engine at three fuel flows against the operating points of NASA TM-100991 |
| `compare_t700_gas_generator.rdk`, `compare_t700_power_turbine.rdk` | critical speeds of the two T700-class rotors against NASA/TM-2010-216094 and NASA CR-159586 |
| `compare_p400_gas_path.rdk` | thrust and fuel flow of the P400-class engine against the specification sheet of the JetCat P400-PRO |

The folder `examples/models` holds the parts that several of these decks include.
