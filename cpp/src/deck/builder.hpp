/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * builder.hpp - multibody model, initial motions, sensors and analyses from the blocks of an input deck.
 *
 * The keywords are described in doc/INPUT.md. Objects are built in this order: parameters, time functions, the
 * environment, materials, sections, nodes and beams (in the order of their blocks, since both create nodes), node
 * loads, rigid bodies, springs, rotary loads, joints, gear meshes, governors, engines, airfoils, rotors and wings (each
 * kind in the order of its blocks). Engine models (@ENGINE_MODEL_DEFINITION, deck/engine.hpp) are read before the
 * engines; they add no object to the model. A propeller (@PROPELLER_DEFINITION) is a rotor whose blades the program
 * builds: its nodes and beams come at the place of its block, its root joints after the joints and its rotor after the
 * rotors of the deck. Parameters and operating points (deck/points.hpp) are read first, in the order of the deck.
 * The unknowns are numbered by Model::number(), so a deck that lists its objects in the order of a program that calls
 * the Model functions builds the same model, and expressions written in the order of the C++ expressions give the
 * same numbers.
 */
#pragma once

#include <complex>
#include <map>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "deck/deck.hpp"
#include "lat/runup.hpp"
#include "mb/model.hpp"
#include "mb/steady.hpp"

namespace rd {
namespace deck {

enum ObjectKind {
    OBJ_NODE = 0, OBJ_BEAM, OBJ_BODY, OBJ_SPRING, OBJ_ROTARY_LOAD, OBJ_JOINT, OBJ_GEAR, OBJ_ENGINE, OBJ_GOVERNOR,
    OBJ_ROTOR, OBJ_WING, OBJ_MODEL, N_OBJ
};
const char* kind_name(ObjectKind k);

// output channel: one or more components of a quantity of one object
struct Sensor {
    std::string name, type;
    ObjectKind kind = OBJ_MODEL;
    int index = -1;                   // object index (Model vectors; beams: BuiltModel::beams; wings: Model::rotors)
    int sub = -1;                     // element of a beam, or point of a rotor (blade-major) or wing, 0-based
    std::vector<std::string> labels;  // component labels of the type
    std::vector<int> comps;           // selected components (0-based)
};

// initial rigid motion: angular velocity W of the listed bodies and beam sections, and node velocities
// v(x) = v0 + Wv x (x - c), with Wv = W unless an orbit angular velocity is given (absolute velocities, a-frame axes)
struct InitialMotion {
    std::string name, where;
    std::vector<int> bodies, beams;
    Eigen::Vector3d W = Eigen::Vector3d::Zero(), Wv = Eigen::Vector3d::Zero();
    Eigen::Vector3d v0 = Eigen::Vector3d::Zero(), c = Eigen::Vector3d::Zero();
    bool has_v0 = false, has_c = false;
};

struct EngineStudy;  // analysis of an engine alone (deck/engine.hpp)

// curves against speed of a TIME analysis: records taken from the sensor values of its output points and summarized
// per speed bin as those of the run-ups of the lateral model (lat/runup.hpp)
struct SpeedCurves {
    struct Record {
        std::string label;
        lat::Records::Role role = lat::Records::VECTOR;
        int y = -1, z = -1;  // positions among the sensor values of a result row (z: VECTOR only)
    };
    int angle = -1;      // position of the angle of the reference rotor
    double ratio = 1.0;  // that angle divided by this ratio is the angle whose rate is the reference speed
    std::vector<Record> records;
    std::vector<std::string> bodies;  // further rotors, each with a synchronous curve of its own
    std::vector<int> body_angle;      // positions of their angles
    lat::CurveOptions options;
};

struct Analysis {
    std::string name, type, where;  // type: STATIC, MODES, TIME, ENGINE_FILE or ENGINE_PERFORMANCE
    bool from_initial = false;      // start from the initial conditions (rebuilt model) instead of the current state
    int motions = -1;               // initial motions at the start: 1 with, 0 without them, -1: with them when the
                                    // analysis starts from the initial conditions, and without them after another one
    int maxit = 50;                 // Newton
    double rtol = 1e-10;
    // STATIC: load factors lam k / n, k = 1..n; MODES: load factor lam
    int load_steps = 1;
    bool hold_rotations = false;    // STATIC: the parts of the initial motions do not turn about their axes
    std::vector<int> no_airloads;   // STATIC: rotors and wings whose airloads are left out
    double lam = 1.0;
    // MODES
    bool sparse = false;
    bool steady_spin = false;  // linearization for perturbations that do not turn with spinning parts (dynamics.hpp)
    int nev = 0, ncv = 0, eig_maxit = 300, nshapes = 0;
    std::complex<double> shift = 0.0;
    bool shift_given = false;  // otherwise zero, or a value beside it for a model with eigenvalues at zero
    double tol = 1e-12;
    double w_lo = 0.0, w_hi = 0.0;  // range of the frequencies [rad/s], in place of a solver and a shift (w_hi 0: none)
    // TIME
    double dt = 0.0, t_end = 0.0, rho = 0.6;
    bool start = true;
    int every = 1;
    Newton::Update jacobian = Newton::EVERY_ITERATION;  // when the Newton Jacobian is formed (Newton::update)
    double reuse_rate = 0.5;
    TimeFunction load;  // load factor against time (default 1)
    std::shared_ptr<const SpeedCurves> curves;  // curves against speed (none by default)
    // STATIC and TIME: write the vortex wakes of the last state
    bool wake_file = false;
    // ENGINE_FILE, ENGINE_PERFORMANCE: the engine and the options of the analysis
    std::shared_ptr<const EngineStudy> engine;
};

struct BeamInfo {
    std::string name;
    std::vector<int> nodes;  // n + 1 nodes, ends included
    int elem0 = 0, nelem = 0;
    Mat6 Mass = Mat6::Identity();  // section mass matrix
    std::vector<Mat6> element_mass;  // section mass matrix of each element, for a beam with @SECTIONS (else empty)
    double outer = 0.0, inner = 0.0;  // radii of a round section given by its diameters, for the picture of the model
};

// trim: parameters of the deck are adjusted until sensor values of one analysis meet their targets (run.hpp)
struct Trim {
    std::string where;
    std::vector<std::string> params;      // adjusted parameters
    std::vector<double> steps;            // finite-difference step of each parameter
    std::vector<double> max_change;       // largest change of each parameter in one iteration (empty: no limit)
    std::string analysis;                 // analysis (STATIC or TIME) whose sensor values are trimmed
    std::vector<std::string> columns;     // sensor values "<sensor>.<component>"
    std::vector<int> column;              // their positions among the sensor values of a result row
    std::vector<double> targets, tolerances;
    double window = 0.0;                  // TIME: mean over the output points of the last seconds (0: last point)
    int maxit = 20;
    bool active() const { return !params.empty(); }
};

struct BuiltModel {
    Model m;
    std::vector<std::string> names[N_OBJ];  // object names by kind and index
    std::map<std::string, int> index[N_OBJ];
    std::vector<BeamInfo> beams;
    std::vector<InitialMotion> motions;
    std::vector<Sensor> sensors;
    std::vector<Analysis> analyses;
    std::vector<std::string> notes;                      // warnings of the build
    // unknowns whose rates an element or a sensor reads at beam nodes without a rigid body. The equations at a given
    // state do not determine these rates; at the start they are those of the initial motions (initial_state)
    std::vector<int> held_rates;
    std::vector<std::pair<std::string, double>> params;  // in the order of definition
    std::vector<std::pair<std::string, double>> points;  // quantities of the operating points (deck/points.hpp)
    std::string study_param;                             // parameter study: name and values
    std::vector<double> study_values;
    Trim trim;
};

// throws Error with the location in the deck. overrides replace the values of parameters defined in the deck;
// expressions replace their expressions and may use the parameters that the deck defines above the one replaced.
// threads: number of threads of the model (Model::threads) and of the propeller points
BuiltModel build_model(const std::vector<Block>& blocks, const std::map<std::string, double>& overrides = {},
                       const std::map<std::string, std::string>& expressions = {}, int threads = 1);

// initial state: momenta of the initial motions (if motions), engine and governor states, induced velocities and vortex
// wakes of the motions (if wakes; info: their iterations, mb/steady.hpp), rates consistent at the load factor lam
void initial_state(BuiltModel& b, Vec& y, Vec& yd, double lam, bool motions = true, bool wakes = true,
                   WakeIteration* info = nullptr);
// adds the initial motions to a static state (committed: Model::commit): the velocity of every node of the objects
// relative to the analysis frame is that of the motion at the initial position of the node, turned with the
// deformation rotation of the node, so a shaft turns about its deflected axis; the momenta are computed from the
// equations of the elements, the rates from those of the model; vortex wakes start again from these motions
void add_motions(BuiltModel& b, Vec& y, Vec& yd, double lam, WakeIteration* info = nullptr);
// rotations that a static analysis can hold: one node of each connected part of the objects of an initial motion that
// turns in the analysis frame, about the axis of that rotation
std::vector<RotationHold> rotation_holds(const BuiltModel& b);
// initial motions that do not fit together, one line for each: objects on one node with different velocities, joints
// whose nodes start against the constraint or against the prescribed rotation, gears whose surface speeds differ
// steady: the analysis comes after a static one, so objects without an initial motion move with the analysis frame
std::vector<std::string> motion_notes(const BuiltModel& b, bool steady = false);
// the same as warnings if an analysis of the deck starts with the initial motions
std::vector<std::string> start_warnings(const BuiltModel& b);

}  // namespace deck
}  // namespace rd
