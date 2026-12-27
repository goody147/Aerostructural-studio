// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026 RotorDyn Studio contributors
//
// t_drive.cpp - functions for drive trains whose engines, gears and loads are at any station of a shaft.
//
//   1  velocity sensors of nodes: a shaft in a rigid screw motion, at the start and in time, and a shaft at rest in a
//      moving analysis frame
//   2  the speeds that a rotary load, a governor, a gear mesh and an engine read at a beam node without a rigid body,
//      from the first output point on; the start after a static analysis with another load; the start of point masses
//      and thin rods, whose momenta do not contain all velocities; the notes on initial motions that do not fit
//      together
//   3  modes in a frequency range: the dense and the sparse solution against all eigenvalues of the model; modes of a
//      geared drive that turns freely, without a given shift, against the closed solution
//   4  the fuel flow range from the compressor map: limits and balanced spools against a range given by hand
//   5  input that is refused
//   6  blades on a flap hinge in a turning frame: coning under gravity and flap frequency against closed solutions; a
//      part that nothing holds; a rotation of half a turn in one time step
//   7  motions that nothing holds and joints that hold the same motion, named in the messages of static, modal and time
//      analyses; none in models with complete supports
//   8  parts that only the loads hold: the equilibrium and the frequencies of a hanging bar and of a double pendulum
//      against closed solutions, and the warning of a modal analysis without the equilibrium before it or about an
//      equilibrium that is not stable
//   9  the stable equilibrium of such parts far from the state in which they are drawn: blades that droop in a turning
//      frame, pendulums drawn at any angle, a blade drawn across the axis; an equilibrium that is not stable, also that
//      of a column above its buckling load
//  10  messages on modes and springs: a motion that grows, for narrow and wide ranges of the frequencies; the number of
//      free motions with dampers; a mode at a limit of the range; a spring that a shaft winds up
//
// Each comparison prints the difference it measured. The tolerances are about 10 times the differences measured when
// the test was written.
//
//   t_drive [folder of the tests]   (default tests; run from cpp)
#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include <Eigen/Eigenvalues>

#include "core/process.hpp"
#include "deck/builder.hpp"
#include "deck/run.hpp"
#include "mb/balance.hpp"
#include "mb/loose.hpp"

using namespace rd;
typedef std::complex<double> cplx;

static bool all_ok = true;
static std::string g_tests = "tests";
static const double kRpmToRad = kPi / 30.0;

static void check(const std::string& what, bool ok) {
    std::printf("  %-110s %s\n", what.c_str(), ok ? "OK" : "FAIL");
    all_ok = all_ok && ok;
}
static std::string text_of(const char* format, double a, double b = 0.0, double c = 0.0) {
    char s[200];
    std::snprintf(s, sizeof s, format, a, b, c);
    return s;
}
static std::string read_text(const std::string& path) {
    std::ifstream f(path, std::ios::in | std::ios::binary);
    if (!f) throw std::runtime_error("cannot open " + path);
    std::ostringstream s;
    s << f.rdbuf();
    return s.str();
}

typedef std::map<std::string, double> Row;  // sensor values by column name
struct Results : deck::Observer {
    std::map<std::string, std::vector<Row>> rows;  // output points of each analysis
    std::map<std::string, std::vector<cplx>> eig;  // eigenvalues of each modal analysis
    void point(const deck::BuiltModel& b, const deck::Analysis& a, const Vec& y, const Vec& yd, double lam,
               const GenAlpha* ga) override {
        Row r;
        const double t = ga ? b.m.time : 0.0;
        r["time"] = t;
        for (const deck::Sensor& s : b.sensors) {
            const std::vector<double> v = deck::sensor_values(b, s, y, yd, t, lam, ga);
            const std::vector<std::string> c = deck::sensor_columns(s);
            for (size_t i = 0; i < v.size(); ++i) r[c[i]] = v[i];
        }
        rows[a.name].push_back(r);
    }
    void modes(const deck::BuiltModel&, const deck::Analysis& a, const Modes& m) override { eig[a.name] = m.s; }
};
static Results run(const std::string& text, const std::string& file = "t_drive.rdk") {
    Results r;
    const std::string name = g_tests + "/decks/" + file;  // files of the texts are relative to this folder
    deck::RunOptions opt;
    opt.verbose = false;
    deck::run_blocks(deck::parse_text(text, name), name, opt, &r);
    return r;
}
static bool refused(const std::string& text, const std::string& words) {
    try {
        run(text);
    } catch (const std::exception& e) {
        const bool ok = std::string(e.what()).find(words) != std::string::npos;
        if (!ok) std::printf("  message: %s\n", e.what());
        return ok;
    }
    return false;
}

// ------------------------------------------------------------------------------------------------- a shaft
// two beams A-M-B with a rigid body at B; the node M at the middle has no rigid body
static const char* kShaft =
    "@SECTION_DEFINITION {\n"
    "    @SECTION_NAME {S} { @AXIAL_STIFFNESS {2e8} @SHEAR_STIFFNESS {7e7, 7e7} @TORSIONAL_STIFFNESS {2e4}\n"
    "        @BENDING_STIFFNESS {2.5e4, 2.5e4} @MASS_PER_LENGTH {8} @MASS_MOMENTS_OF_INERTIA {1e-3, 1e-3} }\n"
    "}\n"
    "@NODE_DEFINITION {\n"
    "    @NODE_NAME {A} { @POSITION {0, 0, 0} } @NODE_NAME {M} { @POSITION {0.2, 0, 0} }\n"
    "    @NODE_NAME {B} { @POSITION {0.4, 0, 0} }\n"
    "}\n"
    "@BEAM_DEFINITION {\n"
    "    @BEAM_NAME {S1} { @NODES {A, M} @NUMBER_OF_ELEMENTS {4} @SECTION_NAME {S} }\n"
    "    @BEAM_NAME {S2} { @NODES {M, B} @NUMBER_OF_ELEMENTS {4} @SECTION_NAME {S} }\n"
    "}\n"
    "@RIGID_BODY_DEFINITION { @RIGID_BODY_NAME {DISK} { @NODE_NAME {B} @MASS {2} @INERTIA {0.08, 0.04, 0.04} } }\n";
static const char* kWheel =  // a wheel beside the node M, on a joint of its own
    "@NODE_DEFINITION { @NODE_NAME {C} { @POSITION {0.2, 0.15, 0} } }\n"
    "@RIGID_BODY_DEFINITION { @RIGID_BODY_NAME {WHEEL} { @NODE_NAME {C} @MASS {1} @INERTIA {2e-3, 1e-3, 1e-3} } }\n"
    "@JOINT_DEFINITION { @JOINT_NAME {PIN} { @JOINT_TYPE {REVOLUTE} @NODES {GROUND, C} @AXIS {1, 0, 0} } }\n";
static const char* kBearings =
    "@SPRING_DEFINITION {\n"
    "    @SPRING_NAME {B1} { @NODES {GROUND, A} @FREE_ROTATION {YES} @STIFFNESS {1e7, 1e7, 1e7, 0, 0, 0} }\n"
    "    @SPRING_NAME {B2} { @NODES {GROUND, B} @FREE_ROTATION {YES} @STIFFNESS {0, 1e7, 1e7, 0, 0, 0} }\n"
    "}\n";

// ------------------------------------------------------------------------------------------------- 1
static void case_velocity() {
    std::printf("\n1. velocity sensors of nodes\n");
    const std::string sensors =
        "@SENSOR_DEFINITION {\n"
        "    @SENSOR_NAME {VM} { @SENSOR_TYPE {VELOCITY} @OBJECT_NAME {M} }\n"
        "    @SENSOR_NAME {WM} { @SENSOR_TYPE {ANGULAR_VELOCITY} @OBJECT_NAME {M} }\n"
        "    @SENSOR_NAME {VB} { @SENSOR_TYPE {VELOCITY} @OBJECT_NAME {B} }\n"
        "    @SENSOR_NAME {VD} { @SENSOR_TYPE {VELOCITY} @OBJECT_NAME {DISK} }\n"
        "    @SENSOR_NAME {WD} { @SENSOR_TYPE {ANGULAR_VELOCITY} @OBJECT_NAME {DISK} }\n"
        "}\n";
    // the free shaft turns about its axis and moves along and across it: every point has the same velocity. With the
    // momenta in the axes of the analysis frame this motion is an exact solution of the time integration
    const double w = 300.0, v[3] = {3.0, -2.0, 5.0};
    std::string shaft = kShaft;
    for (size_t at = 0; (at = shaft.find("@SECTION_NAME {S} }", at)) != std::string::npos; at += 40)
        shaft.replace(at, 19, "@SECTION_NAME {S} @MOMENTA {SPATIAL} }");
    const Results r = run(shaft + sensors +
                          "@INITIAL_MOTION_DEFINITION { @INITIAL_MOTION_NAME {MOVE} { @OBJECTS {S1, S2, DISK}\n"
                          "    @ANGULAR_VELOCITY {300, 0, 0} @VELOCITY {3, -2, 5} } }\n"
                          "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {RUN} { @ANALYSIS_TYPE {TIME} @TIME_STEP {1e-4}\n"
                          "    @FINAL_TIME {0.02} } }\n");
    double d0 = 0.0, d = 0.0;
    for (const Row& q : r.rows.at("RUN"))
        for (int i = 0; i < 3; ++i) {
            const std::string c = std::to_string(i + 1);
            double e = std::max(std::fabs(q.at("VM.v" + c) - v[i]), std::fabs(q.at("VB.v" + c) - v[i])) / 6.0;
            e = std::max(e, std::fabs(q.at("WM.w" + c) - (i == 0 ? w : 0.0)) / w);
            e = std::max(e, std::max(std::fabs(q.at("VD.v" + c) - v[i]) / 6.0,
                                     std::fabs(q.at("WD.w" + c) - (i == 0 ? w : 0.0)) / w));
            if (q.at("time") == 0.0) d0 = std::max(d0, e);
            d = std::max(d, e);
        }
    check(text_of("screw motion of a free shaft: relative difference at the start %.1e, over 200 steps %.1e", d0, d),
          d0 < 1e-13 && d < 1e-10);
    // a shaft on a clamp in a moving analysis frame: the velocities are those of the frame at each point
    const Results f = run(std::string(kShaft) + sensors +
                          "@ENVIRONMENT { @FRAME_VELOCITY {40, 2, -1} @FRAME_ANGULAR_VELOCITY {0.1, 0.2, 1.5} }\n"
                          "@JOINT_DEFINITION { @JOINT_NAME {HOLD} { @JOINT_TYPE {CLAMP} @NODES {GROUND, A} } }\n"
                          "@SENSOR_DEFINITION {\n"
                          "    @SENSOR_NAME {XM} { @SENSOR_TYPE {POSITION} @OBJECT_NAME {M} }\n"
                          "    @SENSOR_NAME {XB} { @SENSOR_TYPE {POSITION} @OBJECT_NAME {B} }\n}\n"
                          "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {HELD} { @ANALYSIS_TYPE {STATIC} } }\n");
    const Row& q = f.rows.at("HELD").back();
    const Eigen::Vector3d V(40, 2, -1), W(0.1, 0.2, 1.5);
    d = 0.0;
    for (const char* p : {"M", "B"}) {
        const std::string s = p;
        const Eigen::Vector3d x(q.at("X" + s + ".x1"), q.at("X" + s + ".x2"), q.at("X" + s + ".x3"));
        const Eigen::Vector3d u = V + W.cross(x);
        for (int i = 0; i < 3; ++i) d = std::max(d, std::fabs(q.at("V" + s + ".v" + std::to_string(i + 1)) - u[i]));
    }
    for (int i = 0; i < 3; ++i) d = std::max(d, std::fabs(q.at("WM.w" + std::to_string(i + 1)) - W[i]));
    for (int i = 0; i < 3; ++i)
        d = std::max(d, std::fabs(q.at("VD.v" + std::to_string(i + 1)) - q.at("VB.v" + std::to_string(i + 1))));
    check(text_of("shaft at rest in a moving frame: largest difference %.1e m/s of 40", d), d < 1e-10);
}

// ------------------------------------------------------------------------------------------------- 2
static void case_start() {
    std::printf("\n2. speeds at a beam node without a rigid body from the first output point on\n");
    const std::string text =
        std::string("@PARAMETERS { @W {41000 * RPM} }\n") + kShaft + kWheel + kBearings +
        "@ROTARY_LOAD_DEFINITION { @ROTARY_LOAD_NAME {LOAD} { @NODES {GROUND, M} @AXIS {1, 0, 0}\n"
        "    @QUADRATIC_COEFFICIENT {9e-6} } }\n"
        "@GEAR_DEFINITION { @GEAR_NAME {MESH} { @NODES {M, C} @BASE_RADII {0.05, 0.08} @NUMBER_OF_TEETH {40, 64}\n"
        "    @MESH_STIFFNESS {2e7} @MESH_DAMPING {400} } }\n"
        "@GOVERNOR_DEFINITION { @GOVERNOR_NAME {GOV} { @SPEED_NODE {M} @REFERENCE_SPEED {W} @SENSE {REVERSE}\n"
        "    @PROPORTIONAL_GAIN {1e-4} @OFFSET {0.07} @ACTUATOR_TIME_CONSTANT {0.05} } }\n"
        "@ENGINE_DEFINITION { @ENGINE_NAME {ENG} { @ENGINE_FILE {../../../gaspath/data/tpe331qp5.gpe}\n"
        "    @FUEL_GOVERNOR {GOV} @SPOOL_NAME {S} { @SPOOL_MODE {NODE} @NODE_NAME {M} } } }\n"
        "@INITIAL_MOTION_DEFINITION {\n"
        "    @INITIAL_MOTION_NAME {SPIN} { @OBJECTS {S1, S2, DISK} @ANGULAR_VELOCITY {W, 0, 0} }\n"
        "    @INITIAL_MOTION_NAME {BACK} { @OBJECTS {WHEEL} @ANGULAR_VELOCITY {-W * 5 / 8, 0, 0}\n"
        "        @CENTER {0.2, 0.15, 0} }\n"
        "}\n"
        "@SENSOR_DEFINITION {\n"
        "    @SENSOR_NAME {LOAD} { @SENSOR_TYPE {SPEED_AND_TORQUE} @OBJECT_NAME {LOAD} }\n"
        "    @SENSOR_NAME {ENG} { @SENSOR_TYPE {ENGINE} @OBJECT_NAME {ENG} }\n"
        "    @SENSOR_NAME {GOV} { @SENSOR_TYPE {GOVERNOR} @OBJECT_NAME {GOV} }\n"
        "    @SENSOR_NAME {MESH} { @SENSOR_TYPE {MESH} @OBJECT_NAME {MESH} }\n"
        "    @SENSOR_NAME {NODE} { @SENSOR_TYPE {ANGULAR_VELOCITY} @OBJECT_NAME {M} }\n"
        "}\n"
        "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {RUN} { @ANALYSIS_TYPE {TIME} @TIME_STEP {2e-5} "
        "@FINAL_TIME {2e-3} } }\n";
    const Results r = run(text);
    const double w = 41000.0 * kRpmToRad;
    const std::vector<Row>& q = r.rows.at("RUN");
    double d0 = 0.0, d = 0.0, status = 0.0, power = 0.0, f0 = std::fabs(q[0].at("MESH.force")), f = 0.0;
    for (const Row& p : q)
        for (const char* c : {"LOAD.speed", "ENG.speed_S", "GOV.speed", "NODE.w1"}) {
            const double e = std::fabs(p.at(c) / w - 1.0);
            if (&p == &q[0]) d0 = std::max(d0, e);
            d = std::max(d, e);
            status = std::max(status, std::fabs(p.at("ENG.status")));
            power = std::max(power, std::fabs(p.at("ENG.power_S") - p.at("ENG.torque_S") * p.at("ENG.speed_S")));
            f = std::max(f, std::fabs(p.at("MESH.force")));
        }
    std::printf("  torque of the engine at the start %.4f N m, of the load %.4f N m; mesh force up to %.1f N\n",
                q[0].at("ENG.torque_S"), q[0].at("LOAD.torque"), f);
    check(text_of("load, engine, governor and sensor: relative difference from the spin %.1e at the start", d0),
          d0 < 1e-13);
    check(text_of("largest relative change of the speed over 100 steps %.1e, gas path solved at every output point", d),
          d < 2e-2 && status == 0.0);
    check("power of the engine: its torque times its speed", power == 0.0 && q[0].at("ENG.power_S") > 0.0);
    check(text_of("mesh force at the start %.1e N (the wheel turns with the kinematics of the mesh)", f0), f0 < 1e-6);

    // a static state under half of the torque, then the whole torque: the shaft starts at rest, although a damper reads
    // the velocity of the node with the torque
    const Results h = run(
        std::string(kShaft) +
        "@JOINT_DEFINITION { @JOINT_NAME {HOLD} { @JOINT_TYPE {CLAMP} @NODES {GROUND, A} } }\n"
        "@SPRING_DEFINITION { @SPRING_NAME {D} { @NODES {GROUND, M} @FREE_ROTATION {NO} @STIFFNESS {0, 0, 0, 0, 0, 0}\n"
        "    @DAMPING {0, 0, 0, 0.05, 0, 0} } }\n"
        "@ROTARY_LOAD_DEFINITION { @ROTARY_LOAD_NAME {T} { @NODES {GROUND, M} @AXIS {1, 0, 0} @TORQUE {30} } }\n"
        "@SENSOR_DEFINITION {\n"
        "    @SENSOR_NAME {W} { @SENSOR_TYPE {ANGULAR_VELOCITY} @OBJECT_NAME {M} }\n"
        "    @SENSOR_NAME {R} { @SENSOR_TYPE {ROTATION} @OBJECT_NAME {M} }\n}\n"
        "@ANALYSIS_DEFINITION {\n"
        "    @ANALYSIS_NAME {HALF} { @ANALYSIS_TYPE {STATIC} @LOAD_FACTOR {0.5} }\n"
        "    @ANALYSIS_NAME {RUN} { @ANALYSIS_TYPE {TIME} @TIME_STEP {1e-6} @FINAL_TIME {2e-5} }\n}\n");
    const std::vector<Row>& u = h.rows.at("RUN");
    const double twist = h.rows.at("HALF").back().at("R.r1"), w0 = std::fabs(u[0].at("W.w1"));
    double top = 0.0;
    for (const Row& p : u) top = std::max(top, std::fabs(p.at("W.w1")));
    check(text_of("start after a static state with half of the torque (twist %.4e rad): %.1e rad/s, then up to %.3f",
                  twist, w0, top),
          std::fabs(twist / (15.0 * 0.2 / 2e4) - 1.0) < 1e-6 && w0 < 1e-9 && top > 0.01);
}

// The momenta of a point mass and of a thin rod do not contain all velocities of their node: a pendulum of a mass m on
// a massless rod of the length L that starts with an angular velocity, and a shaft with point masses that turns freely.
static void case_point() {
    std::printf("\n   the start of point masses and of a thin rod with an initial motion\n");
    const double g = 9.81, m = 2.0, L = 1.0, w0 = 1.5, a = 40.0 * kPi / 180.0;
    for (const bool rod : {false, true}) {
        // the rod has no moment of inertia about its axis (sin a, 0, -cos a), J about the axes across it
        const double J = rod ? 0.3 : 0.0, s = std::sin(a), c = std::cos(a);
        char body[400];
        std::snprintf(body, sizeof body,
                      "@MASS {2} @MASS_CENTER {%.17g, 0, %.17g} @INERTIA {%.17g, %.17g, %.17g, 0, %.17g, 0}",
                      L * s, -L * c,
                      J * c * c, J, J * s * s, J * s * c);
        const Results r = run(
            std::string("@ENVIRONMENT { @GRAVITY {0, 0, -9.81} }\n"
                        "@NODE_DEFINITION { @NODE_NAME {PIN} { @POSITION {0, 0, 0} } }\n"
                        "@RIGID_BODY_DEFINITION { @RIGID_BODY_NAME {B} { @NODE_NAME {PIN} ") + body + " } }\n"
            "@JOINT_DEFINITION { @JOINT_NAME {PIN} { @JOINT_TYPE {REVOLUTE} @NODES {GROUND, PIN} @AXIS {0, 1, 0} } }\n"
            "@INITIAL_MOTION_DEFINITION { @INITIAL_MOTION_NAME {I} { @OBJECTS {B} @ANGULAR_VELOCITY {0, 1.5, 0} } }\n"
            "@SENSOR_DEFINITION { @SENSOR_NAME {W} { @SENSOR_TYPE {ANGULAR_VELOCITY} @OBJECT_NAME {B} }\n"
            "    @SENSOR_NAME {A} { @SENSOR_TYPE {JOINT_ANGLE} @OBJECT_NAME {PIN} }\n"
            "    @SENSOR_NAME {R} { @SENSOR_TYPE {REACTION} @OBJECT_NAME {PIN} } }\n"
            "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {RUN} { @ANALYSIS_TYPE {TIME} @TIME_STEP {1e-3} "
            "@FINAL_TIME {1.5} } }\n");
        // energy: w^2 = w0^2 + 2 m g L (cos(a - q) - cos a) / I for the angle q; the pin at the lowest point holds
        // m (g + w^2 L)
        const double I = m * L * L + J;
        double dw = 0.0, top = 0.0;
        for (const Row& p : r.rows.at("RUN")) {
            const double q = p.at("A.angle");
            const double w = std::sqrt(std::max(0.0, w0 * w0 + 2.0 * m * g * L * (std::cos(a - q) - std::cos(a)) / I));
            dw = std::max(dw, std::fabs(std::fabs(p.at("W.w2")) - w));
            top = std::max(top, std::fabs(p.at("R.F3")));
        }
        const double first = r.rows.at("RUN")[0].at("W.w2");
        const double low = w0 * w0 + 2.0 * m * g * L * (1.0 - std::cos(a)) / I;
        const double force = std::fabs(top / (m * (g + low * L)) - 1.0);
        check(text_of(rod ? "a thin rod on a hinge: %.15g rad/s at the start, later within %.1e rad/s, force %.1e"
                          : "a point mass on a hinge: %.15g rad/s at the start, later within %.1e rad/s, force %.1e",
                      first, dw, force),
              std::fabs(first / w0 - 1.0) < 1e-12 && dw < 2e-4 && force < 5e-4);
    }
    for (const char* inertia : {"0, 0, 0", "0, 1e-3, 1e-3"}) {
        const Results r = run(
            std::string("@MATERIAL_DEFINITION { @MATERIAL_NAME {ST} { @YOUNG_MODULUS {2.06e11} @POISSON_RATIO {0.3} "
                        "@DENSITY {7850} } }\n"
                        "@SECTION_DEFINITION { @SECTION_NAME {S} { @MATERIAL_NAME {ST} @OUTER_DIAMETER {0.02} } }\n"
                        "@NODE_DEFINITION { @NODE_NAME {A} { @POSITION {0, 0, 0} } @NODE_NAME {C} { @POSITION {0.25, "
                        "0, 0} }\n    @NODE_NAME {B} { @POSITION {0.5, 0, 0} } }\n"
                        "@BEAM_DEFINITION { @BEAM_NAME {S1} { @NODES {A, C} @NUMBER_OF_ELEMENTS {4} @SECTION_NAME {S} "
                        "}\n"
                        "    @BEAM_NAME {S2} { @NODES {C, B} @NUMBER_OF_ELEMENTS {4} @SECTION_NAME {S} } }\n"
                        "@RIGID_BODY_DEFINITION { @RIGID_BODY_NAME {MC} { @NODE_NAME {C} @MASS {1} @INERTIA {") +
            inertia + "} }\n    @RIGID_BODY_NAME {MB} { @NODE_NAME {B} @MASS {1} @INERTIA {" + inertia + "} } }\n"
            "@SPRING_DEFINITION {\n"
            "    @SPRING_NAME {B1} { @NODES {GROUND, A} @STIFFNESS {1e6, 1e6, 1e6, 0, 0, 0} @FREE_ROTATION {YES} }\n"
            "    @SPRING_NAME {B2} { @NODES {GROUND, B} @STIFFNESS {0, 1e6, 1e6, 0, 0, 0} @FREE_ROTATION {YES} } }\n"
            "@INITIAL_MOTION_DEFINITION {\n"
            "    @INITIAL_MOTION_NAME {SPIN} { @OBJECTS {S1, S2, MC, MB} @ANGULAR_VELOCITY {100, 0, 0} } }\n"
            "@SENSOR_DEFINITION { @SENSOR_NAME {C} { @SENSOR_TYPE {ANGULAR_VELOCITY} @OBJECT_NAME {MC} }\n"
            "    @SENSOR_NAME {B} { @SENSOR_TYPE {ANGULAR_VELOCITY} @OBJECT_NAME {MB} }\n"
            "    @SENSOR_NAME {L} { @SENSOR_TYPE {SECTION_FORCES} @OBJECT_NAME {S1} @ELEMENT {1} } }\n"
            "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {RUN} { @ANALYSIS_TYPE {TIME} @TIME_STEP {1e-4} "
            "@FINAL_TIME {0.01} } }\n");
        double d = 0.0, torque = 0.0;
        for (const Row& p : r.rows.at("RUN")) {
            d = std::max(d, std::max(std::fabs(p.at("C.w1") / 100.0 - 1.0), std::fabs(p.at("B.w1") / 100.0 - 1.0)));
            torque = std::max(torque, std::fabs(p.at("L.M1")));
        }
        check(text_of("a shaft with point masses that turns freely: its speed within %.1e, its torque below %.1e N m",
                      d,
                      torque),
              d < 1e-9 && torque < 1e-6);
    }
}

static void case_notes() {
    std::printf("\n   notes on initial motions that do not fit together\n");
    auto notes = [&](const std::string& text) {
        return deck::motion_notes(deck::build_model(deck::parse_text(text, g_tests + "/decks/t_drive.rdk")));
    };
    auto first = [](const std::vector<std::string>& n) { return n.empty() ? std::string() : n[0]; };
    const std::string gears =
        "@GEAR_DEFINITION { @GEAR_NAME {MESH} { @NODES {M, C} @BASE_RADII {0.05, 0.08} @NUMBER_OF_TEETH {40, 64}\n"
        "    @MESH_STIFFNESS {2e7} } }\n";
    const std::string model = std::string(kShaft) + kWheel + kBearings + gears;
    auto motion = [&](const std::string& objects, const std::string& wheel) {
        return model + "@INITIAL_MOTION_DEFINITION {\n    @INITIAL_MOTION_NAME {SPIN} { @OBJECTS {" + objects +
               "} @ANGULAR_VELOCITY {800, 0, 0} }\n    @INITIAL_MOTION_NAME {BACK} { @OBJECTS {WHEEL} " + wheel +
               " }\n}\n";
    };
    auto angle = [&](const std::string& a) {
        std::string text = model;
        text.replace(text.find("@MESH_STIFFNESS"), 0, "@PRESSURE_ANGLE {" + a + " * DEG} ");
        return first(deck::build_model(deck::parse_text(text, g_tests + "/decks/t_drive.rdk")).notes);
    };
    std::printf("  %s\n", angle("20").c_str());
    check("a pressure angle that the distance of the axes does not have, and one with a rounded distance",
          angle("20").find("warning: ") == 0 &&
              angle("20").find("20.0000 deg, differs from that of the node positions, 29.9264 deg") !=
                  std::string::npos &&
              angle("20").find("the distance 0.138343 m") != std::string::npos &&
              angle("29.93").find("gear mesh 'MESH': the pressure angle") != std::string::npos &&
              angle("29.93").find("warning") == std::string::npos);
    // a centering spring as a spring of its own beside the spring of the contact, which has the stiffness as well
    auto doubled = [&](const std::string& stiffness, const std::string& law) {
        return first(deck::build_model(deck::parse_text(
            "@NODE_DEFINITION { @NODE_NAME {A} { @POSITION {0, 0, 0} } }\n@RIGID_BODY_DEFINITION {\n"
            "@RIGID_BODY_NAME {A} { @NODE_NAME {A} @MASS {1} @INERTIA {1, 1, 1} } }\n@SPRING_DEFINITION {\n"
            "@SPRING_NAME {CAGE} { @NODES {GROUND, A} @STIFFNESS {0, 1e6, 1e6, 0, 0, 0} }\n"
            "@SPRING_NAME {STOP} { @NODES {GROUND, A} @STIFFNESS {" +
            stiffness + "} " + law + " }\n}\n", g_tests + "/decks/t_drive.rdk")).notes);
    };
    const std::string stop = "@NONLINEAR_LAW { @LAW_TYPE {CONTACT} @CLEARANCE {1e-4} @CONTACT_STIFFNESS {1e8} }";
    check("a warning for a centering spring that stands in two springs",
          doubled("0, 1e6, 1e6, 0, 0, 0", stop).find("warning: the spring CAGE and the spring STOP with a nonlinear "
                                                     "law join the same nodes with the same stiffness") == 0 &&
              doubled("0, 2e6, 2e6, 0, 0, 0", stop).empty() && doubled("0, 1e6, 1e6, 0, 0, 0", "").empty());
    const std::string good = "@ANGULAR_VELOCITY {-500, 0, 0} @CENTER {0.2, 0.15, 0}";
    const std::vector<std::string> none = notes(motion("S1, S2, DISK", good));
    check("motions that fit together: no note", none.empty());
    const std::vector<std::string> disk = notes(motion("S1, S2", good));
    std::printf("  %s\n", first(disk).c_str());
    check("a disk left out of the motion of its shaft",
          disk.size() == 1 &&
              first(disk) == "rigid body 'DISK' and beam 'S2' on node 'B' start with different velocities");
    const std::vector<std::string> center = notes(motion("S1, S2, DISK", "@ANGULAR_VELOCITY {-500, 0, 0}"));
    std::printf("  %s\n", first(center).c_str());
    check("a wheel that turns about the origin in place of its center: joint and mesh",
          center.size() == 2 && first(center) == "joint 'PIN': its two sides start with velocities that differ by 75; "
                                                 "an object that turns about its own axis needs a point of this axis "
                                                 "as @CENTER of its initial motion");
    const std::vector<std::string> ratio =
        notes(motion("S1, S2, DISK", "@ANGULAR_VELOCITY {-640, 0, 0} @CENTER {0.2, 0.15, 0}"));
    std::printf("  %s\n", first(ratio).c_str());
    check("a wheel with another speed ratio",
          ratio.size() == 1 &&
              first(ratio) == "gear mesh 'MESH': the two gears start with the speeds 46.1538 and 59.0769 at the pitch "
                              "point; the node 'C' needs -500 rad/s about its axis to fit the other gear");
    const std::vector<std::string> rest = notes(model + "@INITIAL_MOTION_DEFINITION {\n    @INITIAL_MOTION_NAME {BACK} "
                                                        "{ @OBJECTS {WHEEL} " + good + " }\n}\n");
    std::printf("  %s\n", first(rest).c_str());
    check("a shaft at rest beside a wheel that turns",
          rest.size() == 1 && first(rest).find("; the node 'M' needs 800 rad/s about its axis") != std::string::npos);
    const std::vector<std::string> drive =
        notes(std::string(kShaft) + "@JOINT_DEFINITION {\n"
              "    @JOINT_NAME {DRIVE} { @JOINT_TYPE {REVOLUTE} @NODES {GROUND, A}\n"
              "    @AXIS {1, 0, 0} @PRESCRIBED_ROTATION {800 * t} } }\n");
    std::printf("  %s\n", first(drive).c_str());
    check("a driven shaft that starts at rest",
          drive.size() == 1 && first(drive) == "joint 'DRIVE': it starts with the angular velocity 0, its prescribed "
                                               "rotation with 800; the parts that turn with it need an initial motion "
                                               "with this speed");
    const std::vector<std::string> ramp =
        notes(std::string(kShaft) + "@JOINT_DEFINITION {\n"
              "    @JOINT_NAME {DRIVE} { @JOINT_TYPE {REVOLUTE} @NODES {GROUND, A}\n"
              "    @AXIS {1, 0, 0} @PRESCRIBED_ROTATION {0.5 * 6000 * t^2} } }\n");
    check("a driven shaft that is turned up from rest: no note", ramp.empty());
    // the check of a deck gives them as warnings if an analysis starts with the motions
    auto warnings = [&](const std::string& analyses) {
        const std::string text = motion("S1, S2, DISK", "@ANGULAR_VELOCITY {-640, 0, 0} @CENTER {0.2, 0.15, 0}") +
                                 "@ANALYSIS_DEFINITION { " + analyses + " }\n";
        return deck::start_warnings(deck::build_model(deck::parse_text(text, g_tests + "/decks/t_drive.rdk")));
    };
    const std::string still = "@ANALYSIS_NAME {S} { @ANALYSIS_TYPE {STATIC} } ",
                      time = "@ANALYSIS_NAME {T} { @ANALYSIS_TYPE {TIME} @TIME_STEP {1e-4} @FINAL_TIME {0.01} ";
    check("the same as a warning before the run, for the analyses that start with the motions",
          warnings(time + "}").size() == 1 && warnings(time + "}")[0].find("warning: gear mesh 'MESH'") == 0 &&
              warnings(still + time + "}").empty() && warnings(still + time + "@INITIAL_MOTIONS {YES} }").size() == 1);
    // a moving analysis frame: an object without an initial motion is at rest, unless a static analysis comes before
    auto frame = [&](const std::string& moves, const std::string& more, const std::string& analyses) {
        const std::string text = "@ENVIRONMENT { " + moves + " }\n" + kShaft + "@JOINT_DEFINITION {\n"
                                 "    @JOINT_NAME {ROOT} { @JOINT_TYPE {CLAMP} @NODES {GROUND, A} } }\n" + more +
                                 "@ANALYSIS_DEFINITION { " + analyses + " }\n";
        return deck::start_warnings(deck::build_model(deck::parse_text(text, g_tests + "/decks/t_drive.rdk")));
    };
    const std::string turn = "@FRAME_ANGULAR_VELOCITY {800, 0, 0}", yes = "@INITIAL_MOTIONS {YES} }",
                      with = "@INITIAL_MOTION_DEFINITION { @INITIAL_MOTION_NAME {TURN} { @OBJECTS {S1, S2, DISK} "
                             "@ANGULAR_VELOCITY {800, 0, 0} } }\n",
                      part = "@INITIAL_MOTION_DEFINITION { @INITIAL_MOTION_NAME {TURN} { @OBJECTS {S1} "
                             "@ANGULAR_VELOCITY {800, 0, 0} } }\n";
    const std::vector<std::string> left = frame(turn, "", time + "}");
    std::printf("  %s\n", first(left).c_str());
    check("a shaft clamped to a turning frame, without an initial motion: one warning with the cause and the cure",
          left.size() == 1 &&
              left[0] == "warning: the analysis frame moves (@FRAME_ANGULAR_VELOCITY), but rigid body 'DISK', beam "
                         "'S1', beam 'S2' have no initial motion and start at rest, not with the frame; put a STATIC "
                         "analysis before this one, which then starts from the steady state in the moving frame");
    check("    in a frame that flies; after a static analysis or with the motion of the frame no warning",
          first(frame("@FRAME_VELOCITY {60, 0, 0}", "", time + "}")).find("moves (@FRAME_VELOCITY), but") !=
                  std::string::npos &&
              frame(turn, "", still + time + "}").empty() && frame(turn, with, time + "}").empty() &&
              frame(turn, part, still + time + yes).empty());
    const std::vector<std::string> some = frame(turn, part, time + "}");
    check("    a part with an initial motion beside parts without one: both are named",
          some.size() == 2 && first(some).find("(with @INITIAL_MOTIONS {YES} the objects") != std::string::npos &&
              some[1].find("start with different velocities") != std::string::npos);
}

// ------------------------------------------------------------------------------------------------- 3
static void case_range() {
    std::printf("\n3. modes in a frequency range\n");
    const std::string path = g_tests + "/decks/rotor_whirl_inertial.rdk", name = "rotor_whirl_inertial.rdk";
    const std::vector<deck::Block> blocks = deck::parse_text(read_text(path), path);
    deck::BuiltModel b = deck::build_model(blocks, {{"OMEGA", 3000.0}});
    Vec y, yd;
    deck::initial_state(b, y, yd, 1.0);
    const double w0 = 200.0, w1 = 9000.0;
    const Modes all = modes(b.m, y, yd, 1.0, -0.5 * w1, true);
    std::vector<cplx> ref;  // at the last speed of the parameter study of the deck
    for (const cplx& s : all.s)
        if (s.imag() >= w0 && s.imag() <= w1) ref.push_back(s);
    auto difference = [&](const std::vector<cplx>& a) {
        if (a.size() != ref.size()) return 1e300;
        double d = 0.0;
        for (size_t k = 0; k < a.size(); ++k) {
            double best = 1e300;
            for (const cplx& z : ref) best = std::min(best, std::abs(z - a[k]) / std::abs(z));
            d = std::max(d, best);
        }
        return d;
    };
    for (int dense_max : {100000, 0}) {
        cplx sigma;
        int n = 0;
        bool dense = false;
        const Modes md = modes_range(b.m, y, yd, 1.0, w0, w1, true, sigma, n, dense, dense_max);
        bool sorted = true;
        for (size_t k = 1; k < md.s.size(); ++k) sorted = sorted && md.s[k].imag() >= md.s[k - 1].imag();
        const double d = difference(md.s);
        std::printf("  %s solver: %zu modes from %d eigenvalues\n", dense ? "dense" : "sparse", md.s.size(), n);
        check(text_of("the modes between 200 and 9000 rad/s are those among all %.0f eigenvalues: %.1e",
                      double(all.s.size()), d),
              d < (dense ? 1e-14 : 1e-7) && sorted && dense == (dense_max > 0) && md.s.size() > 3);
    }
    // in a deck, with mode shapes
    const Results r = run(read_text(path) + "\n@ANALYSIS_DEFINITION {\n"
                          "    @ANALYSIS_NAME {IN_RANGE} { @ANALYSIS_TYPE {MODES}\n"
                          "    @STEADY_SPIN {YES} @FREQUENCY_RANGE {200, 9000} @MODE_SHAPES {2}\n"
                          "    @INITIAL_STATE {INITIAL_CONDITIONS} } }\n", name);
    const double d = difference(r.eig.at("IN_RANGE"));
    check(text_of("the same range in a deck: %.0f modes, %.1e", double(r.eig.at("IN_RANGE").size()), d), d < 1e-7);
}

// motor - shaft - pinion - gear - shaft - load on joints; the wheels and the load have mass, the shafts are springs
static std::string geared(const std::string& options, double mesh = 1e8) {
    return "@NODE_DEFINITION {\n"
           "    @NODE_NAME {M} { @POSITION {0, 0, 0} } @NODE_NAME {P} { @POSITION {0.5, 0, 0} }\n"
           "    @NODE_NAME {G} { @POSITION {0.5, 0.2 / cos(20 * DEG), 0} }\n"
           "    @NODE_NAME {L} { @POSITION {1, 0.2 / cos(20 * DEG), 0} }\n"
           "}\n"
           "@RIGID_BODY_DEFINITION {\n"
           "    @RIGID_BODY_NAME {M} { @NODE_NAME {M} @MASS {1} @INERTIA {0.02, 0.02, 0.02} }\n"
           "    @RIGID_BODY_NAME {P} { @NODE_NAME {P} @MASS {1} @INERTIA {0.002, 0.002, 0.002} }\n"
           "    @RIGID_BODY_NAME {G} { @NODE_NAME {G} @MASS {1} @INERTIA {0.08, 0.08, 0.08} }\n"
           "    @RIGID_BODY_NAME {L} { @NODE_NAME {L} @MASS {1} @INERTIA {1.5, 1.5, 1.5} }\n"
           "}\n"
           "@JOINT_DEFINITION {\n"
           "    @JOINT_NAME {JM} { @JOINT_TYPE {REVOLUTE} @NODES {GROUND, M} @AXIS {1, 0, 0} }\n"
           "    @JOINT_NAME {JP} { @JOINT_TYPE {REVOLUTE} @NODES {GROUND, P} @AXIS {1, 0, 0} }\n"
           "    @JOINT_NAME {JG} { @JOINT_TYPE {REVOLUTE} @NODES {GROUND, G} @AXIS {1, 0, 0} }\n"
           "    @JOINT_NAME {JL} { @JOINT_TYPE {REVOLUTE} @NODES {GROUND, L} @AXIS {1, 0, 0} }\n"
           "}\n"
           "@SPRING_DEFINITION {\n"
           "    @SPRING_NAME {K1} { @NODES {M, P} @STIFFNESS {0, 0, 0, 8000, 0, 0} }\n"
           "    @SPRING_NAME {K2} { @NODES {G, L} @STIFFNESS {0, 0, 0, 40000, 0, 0} }\n"
           "}\n" + text_of("@GEAR_DEFINITION { @GEAR_NAME {MESH} { @NODES {P, G} @BASE_RADII {0.05, 0.15} "
                           "@MESH_STIFFNESS {%.17g} } }\n", mesh) +
           "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {MODES} { @ANALYSIS_TYPE {MODES} " + options + " } }\n";
}
static void case_free() {
    // rotations q of the four inertias: J q'' + K q = 0 with the mesh as the spring k (r1 q2 + r2 q3)
    auto exact = [](double mesh) {
        const Eigen::Vector4d J(0.02, 0.002, 0.08, 1.5);
        Eigen::Matrix4d K = Eigen::Matrix4d::Zero();
        K.topLeftCorner<2, 2>() << 8000.0, -8000.0, -8000.0, 8000.0;
        K.bottomRightCorner<2, 2>() << 40000.0, -40000.0, -40000.0, 40000.0;
        const Eigen::Vector4d r(0.0, 0.05, 0.15, 0.0);
        K += mesh * r * r.transpose();
        const Eigen::Vector4d s = J.cwiseSqrt().cwiseInverse();
        const Eigen::Matrix4d A = s.asDiagonal() * K * s.asDiagonal();
        const Eigen::Vector4d w2 = Eigen::SelfAdjointEigenSolver<Eigen::Matrix4d>(A).eigenvalues();
        return std::vector<double>{std::sqrt(w2[1]), std::sqrt(w2[2]), std::sqrt(w2[3])};
    };
    auto difference = [](const std::vector<cplx>& a, const std::vector<double>& ref, size_t n) {  // of the first n
        std::vector<double> w;
        for (const cplx& s : a)  // without the motions that do not oscillate
            if (s.imag() > 0.9 * std::abs(s) && s.imag() > 1.0) w.push_back(s.imag());
        std::sort(w.begin(), w.end());
        double d = w.size() < n ? 1e300 : 0.0;
        for (size_t k = 0; k < n && k < w.size(); ++k) d = std::max(d, std::abs(w[k] / ref[k] - 1.0));
        return d;
    };
    double worst = 0.0;
    for (double mesh : {1e6, 1e8, 1e10, 1e12})
        worst = std::max(worst, difference(run(geared("", mesh)).eig.at("MODES"), exact(mesh), 2));
    check(text_of("a geared drive that turns freely, without a shift, for four mesh stiffnesses: %.1e", worst),
          worst < 1e-7);
    const std::vector<cplx> sparse = run(geared("@EIGEN_SOLVER {SPARSE} @NUMBER_OF_MODES {9}")).eig.at("MODES");
    const double ds = difference(sparse, exact(1e8), 3);
    check(text_of("the same with the sparse solver: %.1e", ds), ds < 1e-7);
    const std::vector<cplx> range = run(geared("@FREQUENCY_RANGE {0, 20000}")).eig.at("MODES");
    const double dr = difference(range, exact(1e8), 3);
    check(text_of("in a frequency range from zero only the three modes that oscillate: %.0f modes, %.1e",
                  double(range.size()), dr), range.size() == 3 && dr < 1e-7);
    // The constraints of a model have no finite eigenvalues. Finite are two for each free coordinate: 4 rotations here,
    // and in the second model 8 nodes with 6 coordinates and 2 nodes on revolute joints.
    const std::vector<cplx> all = run(geared("")).eig.at("MODES");
    double top = 0.0;
    for (const cplx& s : all) top = std::max(top, std::abs(s));
    const double dt = std::abs(top / exact(1e8)[2] - 1.0);
    const size_t beams = run(std::string(kShaft) + kWheel +
        "@JOINT_DEFINITION { @JOINT_NAME {J_A} { @JOINT_TYPE {REVOLUTE} @NODES {GROUND, A} @AXIS {1, 0, 0} } }\n"
        "@GEAR_DEFINITION { @GEAR_NAME {MESH} { @NODES {M, C} @BASE_RADII {0.07, 0.07} @MESH_STIFFNESS {1e8} } }\n"
        "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {MODES} { @ANALYSIS_TYPE {MODES} @LOAD_FACTOR {0} } }\n")
        .eig.at("MODES").size();
    check(text_of("all eigenvalues without a range: %.0f and %.0f, none of the constraints; the largest one %.1e",
                  double(all.size()), double(beams), dt), all.size() == 8 && beams == 100 && dt < 1e-7);
    deck::RunOptions opt;
    opt.verbose = false;
    opt.outdir = "build/t_drive_range";
    deck::run_blocks(deck::parse_text(geared("@FREQUENCY_RANGE {1, 50}"), "t_drive.rdk"), "t_drive.rdk", opt, nullptr);
    std::ifstream log(opt.outdir + "/log.txt");
    std::stringstream text;
    text << log.rdbuf();
    check("a range without a mode: a warning with both units", text.str().find("warning: MODES: no mode has a "
                                                                               "frequency between 1 and 50 rad/s "
                                                                               "(0.1591") != std::string::npos);
    check("the free rotation of the drive is a note", text.str().find("note: MODES: the model has eigenvalues at zero, "
                                                                      "which are not in the list: 1 motion without") !=
                                                          std::string::npos &&
              text.str().find("). In this motion the gears roll on each other as in operation, and no mesh is "
                              "strained") != std::string::npos);
    check("a shift at the eigenvalue of the free rotation is refused",
          refused(geared("@SHIFT {0}"), "the shift is at an eigenvalue"));
}

// ------------------------------------------------------------------------------------------------- 4
static void case_fuel() {
    std::printf("\n4. fuel flow range from the compressor map\n");
    struct Case {
        const char *what, *engine, *speeds, *search, *range;
    };
    const Case cases[] = {
        {"single-shaft turboprop, torque at 100 %", "tpe331qp5", "41730 * RPM", "@LIMIT {TORQUE, 1, 80}", "0.03, 0.13"},
        {"single-shaft turboprop, temperature at 7,620 m, Mach 0.4", "tpe331qp5",
         "41730 * RPM} @ALTITUDES {7620} @MACH_NUMBERS {0.4", "@LIMIT {TEMPERATURE, BRN, 1300}", "0.03, 0.13"},
        {"turboshaft with a free gas generator, power", "t700_ballin", "FREE, 20900 * RPM", "@LIMIT {POWER, 2, 700e3}",
         "0.03, 0.12"},
        {"micro turbojet, balanced at 98,000 rpm", "p400_inferred", "98000 * RPM", "@BALANCED_SPOOL {1}", "0.01, 0.03"},
        {"micro turbojet, balanced at 60,000 rpm", "p400_inferred", "60000 * RPM", "@BALANCED_SPOOL {1}",
         "0.002, 0.012"},
    };
    for (const Case& c : cases) {
        double wf[2];
        for (int k = 0; k < 2; ++k) {
            const std::string text = std::string("@ENGINE_POINT_DEFINITION { @ENGINE_POINT_NAME {P} {\n"
                                                 "    @ENGINE_FILE {../../../gaspath/data/") + c.engine +
                                     ".gpe} @SPOOL_SPEEDS {" + c.speeds + "} " + c.search + "\n" +
                                     (k ? std::string() : std::string("@CORRECTED_FUEL_FLOW_RANGE {") + c.range + "}") +
                                     "} }\n";
            const deck::BuiltModel b = deck::build_model(deck::parse_text(text, g_tests + "/decks/t_drive.rdk"));
            for (const auto& p : b.points)
                if (p.first == "P_fuel_flow") wf[k] = p.second;
        }
        check(std::string(c.what) +
                  text_of(": %.8f kg/s, relative difference %.1e", wf[1], std::fabs(wf[1] / wf[0] - 1)),
              std::fabs(wf[1] / wf[0] - 1) < 1e-9);
    }
}

// ------------------------------------------------------------------------------------------------- 5
static void case_refused() {
    std::printf("\n5. refused input\n");
    const std::string shaft = std::string(kShaft) + kBearings;
    auto modal = [&](const std::string& options) {
        return shaft + "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {E} { @ANALYSIS_TYPE {MODES} " + options + " } }\n";
    };
    check("a range that does not increase", refused(modal("@FREQUENCY_RANGE {500, 200}"), "two increasing values"));
    check("a negative frequency", refused(modal("@FREQUENCY_RANGE {-5, 200}"), "two increasing values"));
    check("a range with a solver", refused(modal("@FREQUENCY_RANGE {0, 200} @EIGEN_SOLVER {DENSE}"),
                                           "@EIGEN_SOLVER: not with @FREQUENCY_RANGE"));
    check("a range with a shift", refused(modal("@FREQUENCY_RANGE {0, 200} @SHIFT {5}"),
                                          "@SHIFT: not with @FREQUENCY_RANGE"));
    auto sensor = [&](const std::string& type, const std::string& object) {
        return shaft + "@SENSOR_DEFINITION { @SENSOR_NAME {V} { @SENSOR_TYPE {" + type + "} @OBJECT_NAME {" + object +
               "} } }\n@ANALYSIS_DEFINITION { @ANALYSIS_NAME {E} { @ANALYSIS_TYPE {STATIC} } }\n";
    };
    check("the velocity of an unknown object", refused(sensor("VELOCITY", "NONE"), "no rigid body named 'NONE'"));
    check("the momentum of a node", refused(sensor("MOMENTUM", "M"), "no rigid body named 'M'"));
    check("a node without an element",
          refused(shaft + "@NODE_DEFINITION { @NODE_NAME {LOOSE} { @POSITION {1, 0, 0} } }\n",
                  "is attached to node 'LOOSE'"));
}

// ------------------------------------------------------------------------------------------------- hinged blades
// a slender bar (rigid, or of 20 beam elements) on a flap hinge at the radius e and the azimuth psi in a frame that
// turns at the speed w about the vertical axis. Without tension it has no stiffness against flapping
static std::string blade(bool rigid, double e, double psi, double w, const std::string& analyses) {
    const double L = 5.7, m = 5.0, c = std::cos(psi), s = std::sin(psi), J = m * L * L * L / 12.0;
    char t[1600];
    std::snprintf(t, sizeof t,
                  "@ENVIRONMENT { @FRAME_ANGULAR_VELOCITY {0, 0, %.17g} @GRAVITY {0, 0, -9.81} }\n"
                  "@NODE_DEFINITION { @NODE_NAME {A} { @POSITION {%.17g, %.17g, 0} }%s }\n"
                  "@JOINT_DEFINITION { @JOINT_NAME {H} { @JOINT_TYPE {REVOLUTE} @NODES {GROUND, A} "
                  "@AXIS {%.17g, %.17g, 0} } }\n"
                  "@SENSOR_DEFINITION { @SENSOR_NAME {H} { @SENSOR_TYPE {JOINT_ANGLE} @OBJECT_NAME {H} } }\n",
                  w, e * c, e * s, rigid ? "" : " @NODE_NAME {T} { @POSITION {(E + 5.7) * C, (E + 5.7) * S, 0} }", -s,
                  c);
    std::string text = t;
    if (rigid) {
        std::snprintf(t, sizeof t,
                      "@RIGID_BODY_DEFINITION { @RIGID_BODY_NAME {B} { @NODE_NAME {A} @MASS {%.17g}\n"
                      "    @MASS_CENTER {%.17g, %.17g, 0} @INERTIA {%.17g, %.17g, %.17g, %.17g, 0, 0} } }\n",
                      m * L, 0.5 * L * c, 0.5 * L * s, J * s * s, J * c * c, J, -J * s * c);
        text += t;
    } else {
        std::snprintf(t, sizeof t, "@PARAMETERS { @E {%.17g} @C {%.17g} @S {%.17g} }\n", e, c, s);
        text = t + text +
               "@SECTION_DEFINITION { @SECTION_NAME {S} { @AXIAL_STIFFNESS {1e9} @SHEAR_STIFFNESS {5e8, 5e8} "
               "@TORSIONAL_STIFFNESS {1e7} @BENDING_STIFFNESS {1e8, 1e8} @MASS_PER_LENGTH {5} "
               "@MASS_MOMENTS_OF_INERTIA {1e-6, 1e-6} } }\n"
               "@BEAM_DEFINITION { @BEAM_NAME {B} { @NODES {A, T} @SECTION_NAME {S} @NUMBER_OF_ELEMENTS {20} } }\n";
    }
    return text + "@ANALYSIS_DEFINITION { " + analyses + " }\n";
}
static void case_hinge() {
    std::printf("\n6. hinged blades in a turning frame, large rotations in one time step\n");
    const double L = 5.7, w = 10.0 * kPi, g = 9.81;
    const std::string both = "@ANALYSIS_NAME {S} { @ANALYSIS_TYPE {STATIC} } "
                             "@ANALYSIS_NAME {M} { @ANALYSIS_TYPE {MODES} @FREQUENCY_RANGE {0, 50} }";
    double cone = 0.0, flap = 0.0;
    for (const bool rigid : {true, false})
        for (const double e : {0.0, 0.3})
            for (const double psi : {0.0, 37.0 * kPi / 180.0, 2.0 * kPi / 3.0}) {
                double lo = 0.0, hi = 1.0;  // moment of the centrifugal forces = moment of the weight
                for (int i = 0; i < 80; ++i) {
                    const double b = 0.5 * (lo + hi);
                    (w * w * std::sin(b) * (0.5 * e + std::cos(b) * L / 3.0) < 0.5 * g * std::cos(b) ? lo : hi) = b;
                }
                const Results r = run(blade(rigid, e, psi, w, both));
                cone = std::max(cone, std::abs(std::abs(r.rows.at("S").back().at("H.angle")) / lo - 1.0));
                double best = 1e300;
                for (const cplx& s : r.eig.at("M"))
                    best = std::min(best, std::abs(s.imag() / (w * std::sqrt(1.0 + 1.5 * e / L)) - 1.0));
                flap = std::max(flap, best);
            }
    check(text_of("static coning of a hinged bar, rigid and of beams, at three azimuths: %.1e", cone), cone < 1e-3);
    check(text_of("its flap frequency at two offsets of the hinge: %.1e", flap), flap < 1e-4);
    // a bar on an axis parallel to that of the frame, through its center of mass, turns freely
    const std::string loose =
        "@ENVIRONMENT { @FRAME_ANGULAR_VELOCITY {0, 0, 30} }\n"
        "@NODE_DEFINITION { @NODE_NAME {A} { @POSITION {1, 0, 0} } }\n"
        "@RIGID_BODY_DEFINITION { @RIGID_BODY_NAME {A} { @NODE_NAME {A} @MASS {2} @INERTIA {0.1, 0.1, 0.1} } }\n"
        "@JOINT_DEFINITION { @JOINT_NAME {J} { @JOINT_TYPE {REVOLUTE} @NODES {GROUND, A} @AXIS {0, 0, 1} } }\n"
        "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {S} { @ANALYSIS_TYPE {STATIC} } }\n";
    check("a wheel that nothing holds is still refused",
          refused(loose, "holds 1 motion of the model: A turns about (0, 0, 1)"));
    const std::string fast =
        "@NODE_DEFINITION { @NODE_NAME {A} { @POSITION {0, 0, 0} } }\n"
        "@RIGID_BODY_DEFINITION { @RIGID_BODY_NAME {A} { @NODE_NAME {A} @MASS {1} @INERTIA {0.1, 0.1, 0.1} } }\n"
        "@JOINT_DEFINITION { @JOINT_NAME {J} { @JOINT_TYPE {REVOLUTE} @NODES {GROUND, A} @AXIS {1, 0, 0} } }\n"
        "@ROTARY_LOAD_DEFINITION { @ROTARY_LOAD_NAME {Q} { @NODES {GROUND, A} @AXIS {1, 0, 0} @TORQUE {50} } }\n"
        "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {T} { @ANALYSIS_TYPE {TIME} @TIME_STEP {0.01} @FINAL_TIME {5} } }\n";
    check("half a turn in one step: the message names the time step", refused(fast, "a smaller @TIME_STEP is needed"));
}

// a planetary gear set; the ring turns freely or is held
static std::string planetary(bool held, const std::string& analyses) {
    std::string t =
        "@PARAMETERS { @RS {0.036} @RP {0.036} @RR {0.108} @C {cos(20 * DEG)} @A {RS + RP} }\n@NODE_DEFINITION {\n";
    const char* at[] = {"SUN} { @POSITION {0, 0, 0}", "RING} { @POSITION {0, 0, 0}", "CARRIER} { @POSITION {0, 0, 0}",
                        "P1} { @POSITION {0, A, 0}", "P2} { @POSITION {0, A * cos(120 * DEG), A * sin(120 * DEG)}"};
    for (const char* s : at) t += "    @NODE_NAME {" + std::string(s) + " }\n";
    t += "}\n@RIGID_BODY_DEFINITION {\n";
    for (const char* s : {"SUN", "RING", "CARRIER", "P1", "P2"})
        t += "    @RIGID_BODY_NAME {" + std::string(s) + "} { @NODE_NAME {" + s +
             "} @MASS {1} @INERTIA {1e-3, 1e-3, 1e-3} }\n";
    t += "}\n@JOINT_DEFINITION {\n"
         "    @JOINT_NAME {JS} { @JOINT_TYPE {REVOLUTE} @NODES {GROUND, SUN} @AXIS {1, 0, 0} }\n"
         "    @JOINT_NAME {JC} { @JOINT_TYPE {CLAMP} @NODES {GROUND, CARRIER} }\n"
         "    @JOINT_NAME {J1} { @JOINT_TYPE {REVOLUTE} @NODES {CARRIER, P1} @AXIS {1, 0, 0} }\n"
         "    @JOINT_NAME {J2} { @JOINT_TYPE {REVOLUTE} @NODES {CARRIER, P2} @AXIS {1, 0, 0} }\n";
    t += std::string("    @JOINT_NAME {JR} { @JOINT_TYPE {REVOLUTE} @NODES {GROUND, RING} @AXIS {1, 0, 0}") +
         (held ? " @PRESCRIBED_ROTATION {0}" : "") + " }\n}\n@GEAR_DEFINITION {\n";
    for (const char* p : {"1", "2"})
        t += "    @GEAR_NAME {S" + std::string(p) + "} { @NODES {SUN, P" + p +
             "} @BASE_RADII {RS * C, RP * C} @MESH_STIFFNESS {3e8} }\n    @GEAR_NAME {R" + p + "} { @NODES {P" + p +
             ", RING} @BASE_RADII {RP * C, RR * C} @INTERNAL {YES} @MESH_STIFFNESS {3e8} }\n";
    return t + "}\n@ROTARY_LOAD_DEFINITION { @ROTARY_LOAD_NAME {T} { @NODES {GROUND, SUN} @AXIS {1, 0, 0} "
               "@TORQUE {50} } }\n@ANALYSIS_DEFINITION { " + analyses + " }\n";
}
static void case_loose() {
    std::printf("\n7. motions that nothing holds, joints that hold the same motion\n");
    const std::string stat = "@ANALYSIS_NAME {S} { @ANALYSIS_TYPE {STATIC} }";
    check("planetary set with a free ring: the parts that turn and their axis",
          refused(planetary(false, stat), "1 motion of the model: SUN, RING, P1 and P2 turn about (1, 0, 0) at speeds "
                                          "in the ratio 1 : -0.333 : -1 : -1. A static"));
    bool ok = true;
    try {
        run(planetary(true, stat));
    } catch (const std::exception& e) {
        std::printf("  message: %s\n", e.what());
        ok = false;
    }
    check("with the ring held the analysis runs", ok);
    const std::string parts =
        "@SECTION_DEFINITION { @SECTION_NAME {S} { @AXIAL_STIFFNESS {8e7} @SHEAR_STIFFNESS {2.6e7, 2.6e7} "
        "@TORSIONAL_STIFFNESS {1.7e3} @BENDING_STIFFNESS {2.7e3, 2.7e3} @MASS_PER_LENGTH {3.1} "
        "@MASS_MOMENTS_OF_INERTIA {1e-4, 1e-4} } }\n"
        "@NODE_DEFINITION { @NODE_NAME {LEFT} { @POSITION {0, 0, 0} } @NODE_NAME {RIGHT} { @POSITION {1, 0, 0} }\n"
        "    @NODE_NAME {BALL} { @POSITION {0, 1, 0} } }\n"
        "@BEAM_DEFINITION { @BEAM_NAME {BAR} { @NODES {LEFT, RIGHT} @SECTION_NAME {S} @NUMBER_OF_ELEMENTS {10} } }\n"
        "@RIGID_BODY_DEFINITION { @RIGID_BODY_NAME {BALL} { @NODE_NAME {BALL} @MASS {1} @INERTIA {1, 1, 1} } }\n"
        "@SPRING_DEFINITION { @SPRING_NAME {GUIDE} { @NODES {GROUND, BALL} @STIFFNESS {1e6, 1e6, 0, 1e3, 1e3, 1e3} } }"
        "\n@NODE_LOAD_DEFINITION { @NODE_LOAD_NAME {P} { @NODE_NAME {RIGHT} @FORCE {0, 0, -10} } }\n";
    const std::string hinge =
        "@JOINT_DEFINITION { @JOINT_NAME {HINGE} { @JOINT_TYPE {REVOLUTE} @NODES {GROUND, LEFT} @AXIS {0, 1, 0} } }\n";
    check("two motions of separate parts: each with its own nodes",
          refused(parts + hinge + "@ANALYSIS_DEFINITION { " + stat + " }\n",
                  "2 motions of the model: BALL moves along (0, 0, 1); LEFT, RIGHT and BAR turn about (0, 1, 0)"));
    check("a beam without a support and the body: seven motions",
          refused(parts + "@ANALYSIS_DEFINITION { " + stat + " }\n", "nothing but the loads holds 7 motions"));
    const std::string modes = "@ANALYSIS_NAME {M} { @ANALYSIS_TYPE {MODES} @FREQUENCY_RANGE {0, 3000} }";
    deck::RunOptions opt;
    opt.verbose = false;
    opt.outdir = "build/t_drive_loose";
    deck::run_blocks(deck::parse_text(parts + hinge + "@ANALYSIS_DEFINITION { " + modes + " }\n", "loose.rdk"),
                     "loose.rdk", opt, nullptr);
    const std::string log = read_text(opt.outdir + "/log.txt");
    check("the note of a modal analysis names the same motions",
          log.find("2 motions without a restoring force (BALL moves along (0, 0, 1); LEFT, RIGHT and BAR turn about "
                   "(0, 1, 0))") != std::string::npos);
    const std::string twice =
        "@NODE_DEFINITION { @NODE_NAME {A} { @POSITION {0, 0, 0} } @NODE_NAME {B} { @POSITION {1, 0, 0} } }\n"
        "@RIGID_BODY_DEFINITION { @RIGID_BODY_NAME {A} { @NODE_NAME {A} @MASS {1} @INERTIA {1, 1, 1} }\n"
        "    @RIGID_BODY_NAME {B} { @NODE_NAME {B} @MASS {1} @INERTIA {1, 1, 1} } }\n"
        "@JOINT_DEFINITION { @JOINT_NAME {H_A} { @JOINT_TYPE {REVOLUTE} @NODES {GROUND, A} @AXIS {1, 0, 0} }\n"
        "    @JOINT_NAME {H_B} { @JOINT_TYPE {REVOLUTE} @NODES {GROUND, B} @AXIS {1, 0, 0} }\n"
        "    @JOINT_NAME {WELD} { @JOINT_TYPE {CLAMP} @NODES {A, B} } }\n"
        "@SPRING_DEFINITION { @SPRING_NAME {TWIST} { @NODES {GROUND, A} @STIFFNESS {0, 0, 0, 10, 0, 0} } }\n"
        "@NODE_LOAD_DEFINITION { @NODE_LOAD_NAME {P} { @NODE_NAME {B} @MOMENT {1, 0, 0} } }\n";
    const char* same = "the joints H_A, H_B and WELD hold the same motion of a part";
    check("two hinges on one axis: a static analysis names the joints",
          refused(twice + "@ANALYSIS_DEFINITION { " + stat + " }\n", same));
    check("a time analysis too",
          refused(twice + "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {T} { @ANALYSIS_TYPE {TIME} @TIME_STEP {0.01} "
                          "@FINAL_TIME {0.1} } }\n", same));
    auto loose = [](const std::string& name) {
        const deck::BuiltModel b = deck::build_model(deck::parse_file(g_tests + "/../examples/" + name + ".rdk"));
        return loose_parts(b.m, Vec::Zero(b.m.ndof), 0.0);
    };
    bool none = true;
    for (const char* name : {"basic_static_load", "basic_rotating_blade"}) {
        const Loose l = loose(name);
        none = none && l.motions.empty() && l.joints.empty();
    }
    check("examples with complete supports: no motion and no joint", none);
    const Loose train = loose("geared_shafts");
    check("two geared shafts that turn freely: one motion, a rotation about the shaft axes",
          train.joints.empty() && train.motions.size() == 1 && train.motions[0].turns && train.motions[0].same_axis &&
              std::abs(train.motions[0].axis[0] - 1.0) < 1e-9);
}

// frequencies of the modes of a deck, and the text of its log
static std::vector<double> frequencies(const std::string& text, std::string& log) {
    deck::RunOptions opt;
    opt.verbose = false;
    opt.outdir = "build/t_drive_loads";
    deck::run_blocks(deck::parse_text(text, "loads.rdk"), "loads.rdk", opt, nullptr);
    log = read_text(opt.outdir + "/log.txt");
    std::istringstream in(read_text(opt.outdir + "/M_eigenvalues.csv"));
    std::vector<double> f;
    std::string line;
    std::getline(in, line);
    while (std::getline(in, line)) {
        double v[4] = {0, 0, 0, 0};
        if (std::sscanf(line.c_str(), "%lf,%lf,%lf,%lf", v, v + 1, v + 2, v + 3) == 4) f.push_back(v[3]);
    }
    return f;
}

static void case_loads() {
    std::printf("\n8. parts that only the loads hold\n");
    const double g = 9.81, pi = 3.14159265358979323846;
    const std::string stat = "@ANALYSIS_NAME {S} { @ANALYSIS_TYPE {STATIC} }\n",
                      modes = "@ANALYSIS_NAME {M} { @ANALYSIS_TYPE {MODES} @FREQUENCY_RANGE {0, 30} }\n";
    const auto analyses = [](const std::string& a) { return "@ANALYSIS_DEFINITION { " + a + "}\n"; };
    // a uniform bar of N = 20 beam elements on a hinge: w^2 = 3 g / (2 L), and with the mass of each element at its
    // middle, which makes the moment of inertia smaller by the factor 1 - 1 / (4 N^2), w^2 is larger by this factor
    const auto bar = [](const std::string& direction) {
        return "@ENVIRONMENT { @GRAVITY {" + direction + "} }\n"
               "@SECTION_DEFINITION { @SECTION_NAME {S} { @AXIAL_STIFFNESS {8e8} @SHEAR_STIFFNESS {3e8, 3e8} "
               "@TORSIONAL_STIFFNESS {5e6} @BENDING_STIFFNESS {8e6, 8e6} @MASS_PER_LENGTH {5} "
               "@MASS_MOMENTS_OF_INERTIA {1e-6, 1e-6} } }\n"
               "@NODE_DEFINITION { @NODE_NAME {TOP} { @POSITION {0, 0, 0} }\n"
               "    @NODE_NAME {END} { @POSITION {0, 0, -2} } }\n"
               "@BEAM_DEFINITION {\n"
               "    @BEAM_NAME {BAR} { @NODES {TOP, END} @SECTION_NAME {S} @NUMBER_OF_ELEMENTS {20} } }\n"
               "@JOINT_DEFINITION {\n"
               "    @JOINT_NAME {HINGE} { @JOINT_TYPE {REVOLUTE} @NODES {GROUND, TOP} @AXIS {0, 1, 0} } }\n";
    };
    std::string log;
    const double swing = std::sqrt(1.5 * g / 2.0 / (1.0 - 1.0 / (4.0 * 20 * 20))) / (2.0 * pi);
    std::vector<double> f = frequencies(bar("0, 0, -9.81") + analyses(stat + modes), log);
    const double e = f.size() == 1 ? std::fabs(f[0] / swing - 1.0) : 1.0;
    check(text_of("a hanging bar: its equilibrium is found, and its frequency: %.1e", e), e < 1e-6);
    check("no warning after the static analysis", log.find("warning") == std::string::npos);
    // about the start, where the bar has no internal forces and its elements fall, this model has the same frequency
    f = frequencies(bar("0, 0, -9.81") + analyses(modes), log);
    check("the modal analysis alone: the same frequency and no warning",
          f.size() == 1 && std::fabs(f[0] / swing - 1.0) < 1e-6 && log.find("warning") == std::string::npos);
    // the bar above its hinge: an equilibrium that is not stable, with the real eigenvalues +-w
    f = frequencies(bar("0, 0, 9.81") + analyses(stat + modes), log);
    char text[80];
    std::snprintf(text, sizeof text, "a motion without oscillation grows as exp(%.4g t), t in s", 2.0 * pi * swing);
    check("a bar above its hinge: no frequency, and a warning gives the rate at which it falls",
          f.empty() && log.find(text) != std::string::npos);
    f = frequencies(bar("-9.81, 0, 0") + analyses(stat + modes), log);
    check("a load across the bar turns it by a right angle: the same frequency, and a note on the rotation",
          f.size() == 1 && std::fabs(f[0] / swing - 1.0) < 1e-6 && log.find("warning") == std::string::npos &&
              log.find("only the loads hold these parts: TOP, END and BAR turn about (0, 1, 0); in this analysis they "
                       "turn by up to 90 deg") != std::string::npos);
    f = frequencies(bar("-9.81, 0, 0") + analyses(modes), log);
    std::snprintf(text, sizeof text, "in equilibrium, a mode has %.4g Hz in place of ", swing);
    check("its modal analysis without the static one: the warning", log.find(text) != std::string::npos);
    // two point masses on massless rods: w^2 = (2 -+ sqrt(2)) g / L. Only in the equilibrium has the upper rod the load
    // of the lower one
    const std::string pendulum =
        "@ENVIRONMENT { @GRAVITY {0, 0, -9.81} }\n"
        "@NODE_DEFINITION { @NODE_NAME {A} { @POSITION {0, 0, 0} } @NODE_NAME {B} { @POSITION {0, 0, -1} } }\n"
        "@RIGID_BODY_DEFINITION {\n"
        "    @RIGID_BODY_NAME {A} { @NODE_NAME {A} @MASS {2} @MASS_CENTER {0, 0, -1} @INERTIA {0, 0, 0} }\n"
        "    @RIGID_BODY_NAME {B} { @NODE_NAME {B} @MASS {2} @MASS_CENTER {0, 0, -1} @INERTIA {0, 0, 0} } }\n"
        "@JOINT_DEFINITION { @JOINT_NAME {J_A} { @JOINT_TYPE {REVOLUTE} @NODES {GROUND, A} @AXIS {0, 1, 0} }\n"
        "    @JOINT_NAME {J_B} { @JOINT_TYPE {REVOLUTE} @NODES {A, B} @AXIS {0, 1, 0} } }\n";
    f = frequencies(pendulum + analyses(stat + modes), log);
    double d = 1.0;
    if (f.size() == 2)
        d = std::max(std::fabs(f[0] * 2.0 * pi / std::sqrt((2.0 - std::sqrt(2.0)) * g) - 1.0),
                     std::fabs(f[1] * 2.0 * pi / std::sqrt((2.0 + std::sqrt(2.0)) * g) - 1.0));
    check(text_of("a double pendulum: its two frequencies: %.1e", d), d < 1e-9);
    f = frequencies(pendulum + analyses(modes), log);
    std::snprintf(text, sizeof text, "in equilibrium, a mode has %.4g Hz in place of ",
                  std::sqrt((2.0 - std::sqrt(2.0)) * g) / (2.0 * pi));
    check("its modal analysis without the static one: the warning", log.find(text) != std::string::npos);
    std::string ball = pendulum;  // on a ball joint, about whose vertical axis nothing holds the bodies
    ball.replace(ball.find("REVOLUTE"), 8, "SPHERICAL");
    ball.erase(ball.find(" @AXIS"), 17);
    check("the same on a ball joint, with a motion without inertia and stiffness",
          refused(ball + analyses(modes), "a motion has neither inertia nor stiffness. The motions that nothing holds: "
                                          "A and B turn about (0, 0, 1)"));
    for (size_t k = 0; (k = ball.find("@INERTIA {0, 0, 0}", k)) != std::string::npos;)
        ball.replace(k, 18, "@INERTIA {0, 0, 1}");
    f = frequencies(ball + analyses(modes), log);
    check("with an inertia about this axis the warning names the motion that nothing holds",
          log.find("A static analysis finds no equilibrium: nothing holds 1 motion of the model: A and B turn about "
                   "(0, 0, 1)") != std::string::npos);
}

// static state of a deck: the rotation of node H about y, and the reaction of joint J
struct Rest {
    double turn = 0.0, growth = 0.0;
    Eigen::Vector3d force = Eigen::Vector3d::Zero();
    int iterations = 0;
};
static Rest rest_of(const std::string& text) {
    deck::BuiltModel b = deck::build_model(deck::parse_text(text, "rest.rdk"));
    Vec y, yd;
    deck::initial_state(b, y, yd, 1.0, false, false);
    Newton nw;
    const NewtonResult r = nw.solve_static(b.m, y, 1.0);
    if (!r.converged) throw std::runtime_error("a static solution did not converge");
    Rest q;
    q.iterations = r.iters;
    const Eigen::Matrix3d R = node_rotation(b.m, y, b.m.joints[0].nb);
    q.turn = std::atan2(R(0, 2), R(0, 0));
    q.force = y.segment<3>(b.m.joints[0].dof);
    const Growth g = growing_motions(b.m, y, 1.0);
    q.growth = g.rates.empty() ? 0.0 : g.rates[0];
    return q;
}

static void case_stable() {
    std::printf("\n9. the stable equilibrium of parts that only the loads hold\n");
    const double g = 9.81, deg = kPi / 180.0;
    const auto number = [](double v) {
        char s[32];
        std::snprintf(s, sizeof s, "%.17g", v);
        return std::string(s);
    };
    const std::string hinge = "@JOINT_DEFINITION { @JOINT_NAME {J} { @JOINT_TYPE {REVOLUTE} @NODES {GROUND, H} "
                              "@AXIS {0, 1, 0} } }\n";
    // a rigid blade on a flap hinge at the radius e in a frame that turns at w about z: with the droop b its weight and
    // the centrifugal load balance, g cos b = w^2 (e + R cos b) sin b, and the hinge holds -m w^2 (e + R cos b)
    const double e = 0.1, R = 1.0, m = 2.0;
    const auto droop = [&](double w) {
        double lo = 0.0, hi = 0.5 * kPi;
        for (int k = 0; k < 100; ++k) {
            const double b = 0.5 * (lo + hi);
            (g * std::cos(b) > w * w * (e + R * std::cos(b)) * std::sin(b) ? lo : hi) = b;
        }
        return lo;
    };
    const std::string frame = "@ENVIRONMENT { @FRAME_ANGULAR_VELOCITY {0, 0, W} @GRAVITY {0, 0, G} }\n"
                              "@NODE_DEFINITION { @NODE_NAME {H} { @POSITION {0.1, 0, 0} } ";
    double worst = 0.0, load = 0.0;
    int most = 0;
    for (int w = 4; w <= 100; w += w < 50 ? 2 : 10) {
        const Rest q = rest_of("@PARAMETERS { @W {" + number(w) + "} @G {-9.81} }\n" + frame + "}\n" + hinge +
                               "@RIGID_BODY_DEFINITION { @RIGID_BODY_NAME {B} { @NODE_NAME {H} @MASS {2} "
                               "@INERTIA {0.01, 0.01, 0.01} @MASS_CENTER {1, 0, 0} } }\n");
        const double b = droop(w);
        worst = std::max(worst, std::fabs(q.turn / b - 1.0));
        load = std::max(load, std::fabs(-q.force[0] / (m * w * w * (e + R * std::cos(b))) - 1.0));
        most = std::max(most, q.iterations);
    }
    std::printf("   rigid blade, 4 to 100 rad/s: droop within %.1e, load of the hinge within %.1e, at most %d "
                "iterations\n", worst, load, most);
    check("a blade that droops under its weight, at 29 speeds of the frame (1e-9)", worst < 1e-9 && load < 1e-9);
    // the same blade as a beam: for a stiff one g cos b / 2 = w^2 (e / 2 + cos b / 3) sin b
    worst = 0.0;
    for (const double w : {5.0, 10.0, 12.0, 14.0, 16.0, 20.0, 40.0}) {
        const Rest q = rest_of("@PARAMETERS { @W {" + number(w) + "} @G {-9.81} }\n" + frame +
                               "@NODE_NAME {T} { @POSITION {1.1, 0, 0} } }\n" + hinge +
                               "@SECTION_DEFINITION { @SECTION_NAME {S} { @AXIAL_STIFFNESS {5e7} "
                               "@SHEAR_STIFFNESS {1.7e7, 1.7e7} @TORSIONAL_STIFFNESS {2e7} "
                               "@BENDING_STIFFNESS {2.8e7, 2.8e7} @MASS_PER_LENGTH {1.9} "
                               "@MASS_MOMENTS_OF_INERTIA {1e-8, 1e-8} } }\n"
                               "@BEAM_DEFINITION { @BEAM_NAME {B} { @NODES {H, T} @NUMBER_OF_ELEMENTS {20} "
                               "@SECTION_NAME {S} } }\n");
        double lo = 0.0, hi = 0.5 * kPi;
        for (int k = 0; k < 100; ++k) {
            const double b = 0.5 * (lo + hi);
            (0.5 * g * std::cos(b) > w * w * (0.5 * e + std::cos(b) / 3.0) * std::sin(b) ? lo : hi) = b;
        }
        worst = std::max(worst, std::fabs(q.turn / lo - 1.0));
    }
    check(text_of("the same for a blade of 20 beam elements (its masses at the middle of the elements): %.1e", worst),
          worst < 2e-3);
    // a beam drawn at an angle to the plane of rotation, without weight. Beyond the angle a with cos a = -3 e / 2 the
    // loads turn it to the other side of the axis
    worst = 0.0;
    for (const double a : {10.0, 45.0, 80.0, 90.0, 97.0, 100.0, 120.0, 170.0}) {
        const Rest q = rest_of(
            "@PARAMETERS { @W {40} @G {0} @A {" + number(a) + "} }\n" + frame +
            "@NODE_NAME {T} { @POSITION {0.1 + cos(A * DEG), 0, sin(A * DEG)} } }\n" + hinge +
            "@SECTION_DEFINITION { @SECTION_NAME {S} { @AXIAL_STIFFNESS {5e7} @SHEAR_STIFFNESS {1.7e7, 1.7e7} "
            "@TORSIONAL_STIFFNESS {2e3} @BENDING_STIFFNESS {2.8e3, 2.8e3} @MASS_PER_LENGTH {1.9} "
            "@MASS_MOMENTS_OF_INERTIA {1e-4, 1e-4} } }\n"
            "@BEAM_DEFINITION { @BEAM_NAME {B} { @NODES {H, T} @NUMBER_OF_ELEMENTS {8} @SECTION_NAME {S} } }\n");
        const double limit = std::acos(-1.5 * 0.1) / deg;
        worst = std::max(worst, std::fabs(q.turn - (a < limit ? a : a - 180.0) * deg));
        if (q.growth > 0.0) worst = 1.0;
    }
    check(text_of("a blade drawn at angles up to 170 deg to the plane of rotation comes to rest in it: %.1e rad",
                  worst),
          worst < 1e-9);
    // a pendulum of a point mass or a rigid body, drawn at an angle to the vertical
    const auto pendulum = [&](double a, double j) {
        return "@PARAMETERS { @A {" + number(a) + "} }\n@ENVIRONMENT { @GRAVITY {0, 0, -9.81} }\n"
               "@NODE_DEFINITION { @NODE_NAME {H} { @POSITION {0, 0, 0} } }\n" + hinge +
               "@RIGID_BODY_DEFINITION { @RIGID_BODY_NAME {B} { @NODE_NAME {H} @MASS {2} "
               "@MASS_CENTER {sin(A * DEG), 0, -cos(A * DEG)} @INERTIA {" + number(j) + ", " + number(j) + ", " +
               number(j) + "} } }\n";
    };
    worst = 0.0;
    for (const double j : {0.0, 0.5})
        for (const double a : {1.0, 45.0, 89.0, 90.0, 91.0, 135.0, 170.0, 179.0, 179.9}) {
            const Rest q = rest_of(pendulum(a, j));
            worst = std::max(worst, std::max(std::fabs(q.turn - a * deg), std::fabs(q.force[2] / (m * g) - 1.0)));
            if (q.growth > 0.0) worst = 1.0;
        }
    check(text_of("pendulums drawn at up to 179.9 deg to the vertical hang below their hinge: %.1e",
                  worst), worst < 1e-9);
    const Rest up = rest_of(pendulum(180.0, 0.5));
    check(text_of("one drawn above its hinge stays there, and its fall is found: %.1e",
                  std::fabs(up.growth / std::sqrt(m * g / (m + 0.5)) - 1.0)),
          std::fabs(up.turn) < 1e-9 && std::fabs(up.growth / std::sqrt(m * g / (m + 0.5)) - 1.0) < 1e-9);
    // a clamped column under an axial load: the buckling load is (pi / 2)^2 E I / L^2
    const auto column = [&](double p) {
        return "@SECTION_DEFINITION { @SECTION_NAME {S} { @AXIAL_STIFFNESS {6e7} @SHEAR_STIFFNESS {2e7, 2e7} "
               "@TORSIONAL_STIFFNESS {1.2e3} @BENDING_STIFFNESS {1600, 1600} @MASS_PER_LENGTH {2.5} "
               "@MASS_MOMENTS_OF_INERTIA {6e-5, 6e-5} } }\n"
               "@NODE_DEFINITION { @NODE_NAME {F} { @POSITION {0, 0, 0} } @NODE_NAME {T} { @POSITION {0, 0, 1} } }\n"
               "@BEAM_DEFINITION { @BEAM_NAME {B} { @NODES {F, T} @NUMBER_OF_ELEMENTS {20} @SECTION_NAME {S} } }\n"
               "@JOINT_DEFINITION { @JOINT_NAME {J} { @JOINT_TYPE {CLAMP} @NODES {GROUND, F} } }\n"
               "@NODE_LOAD_DEFINITION { @NODE_LOAD_NAME {P} { @NODE_NAME {T} @FORCE {0, 0, -" + number(p) + "} } }\n"
               "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {S} { @ANALYSIS_TYPE {STATIC} } }\n";
    };
    const double buckling = 0.25 * kPi * kPi * 1600.0;
    std::string below, above;
    frequencies(column(0.98 * buckling), below);
    frequencies(column(1.02 * buckling), above);
    check("a column at 98 % of its buckling load: no warning; at 102 %: the straight state is not stable",
          below.find("warning") == std::string::npos &&
              above.find("warning: S: this equilibrium is not stable: a small disturbance grows as exp(") !=
                  std::string::npos);
}

// ------------------------------------------------------------------------------------------------- 10
static void case_range_notes() {
    std::printf("\n10. messages on modes and springs\n");
    // a point mass 1 m above its hinge beside a mass on a spring with 100 Hz: the first one falls with sqrt(g / L)
    char grows[80];
    std::snprintf(grows, sizeof grows, "a motion without oscillation grows as exp(%.4g t), t in s", std::sqrt(9.81));
    const std::string block = "@RIGID_BODY_NAME {Q} { @NODE_NAME {Q} @MASS {1} @INERTIA {0.01, 0.01, 0.01} } }\n"
                              "@SPRING_DEFINITION { @SPRING_NAME {S} { @NODES {GROUND, Q} @STIFFNESS {394784, 394784, "
                              "394784, 3948, 3948, 3948} } }\n";
    std::string log, wrong;
    for (const char* top : {"0.3", "0.6", "200", "1100", "5000", "200000"}) {
        frequencies("@ENVIRONMENT { @GRAVITY {0, 0, -9.81} }\n"
                    "@NODE_DEFINITION { @NODE_NAME {H} { @POSITION {0, 0, 0} } @NODE_NAME {Q} { @POSITION {1, 0, 0} } "
                    "}\n"
                    "@RIGID_BODY_DEFINITION { @RIGID_BODY_NAME {B} { @NODE_NAME {H} @MASS {1} @MASS_CENTER {0, 0, 1} "
                    "@INERTIA {0, 0, 0} } " + block +
                    "@JOINT_DEFINITION { @JOINT_NAME {J} { @JOINT_TYPE {REVOLUTE} @NODES {GROUND, H} @AXIS {0, 1, 0} } "
                    "}\n"
                    "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {M} { @ANALYSIS_TYPE {MODES} @FREQUENCY_RANGE {0, 2 * PI * "
                    "" +
                    top + "} } }\n", log);
        if (log.find(grows) == std::string::npos) wrong += std::string(wrong.empty() ? "" : ", ") + top;
    }
    check("a motion that grows is found for ranges up to 0.3 Hz to 200 kHz" +
              (wrong.empty() ? "" : ": not for " + wrong),
          wrong.empty());
    // two shafts that turn freely, without and with a drag: the second eigenvalue of such a motion is -c / J
    for (const char* drag : {"0", "0.1"}) {
        std::string text = "@NODE_DEFINITION {", bodies = "@RIGID_BODY_DEFINITION {", joints = "@JOINT_DEFINITION {",
                    loads = "@ROTARY_LOAD_DEFINITION {";
        for (const std::string n : {"A", "B"}) {
            text += " @NODE_NAME {" + n + "} { @POSITION {0, " + (n == "A" ? "1" : "2") + ", 0} }";
            bodies += " @RIGID_BODY_NAME {" + n + "} { @NODE_NAME {" + n + "} @MASS {1} @INERTIA {0.01, 0.01, 0.01} }";
            joints += " @JOINT_NAME {" + n + "} { @JOINT_TYPE {REVOLUTE} @NODES {GROUND, " + n + "} @AXIS {1, 0, 0} }";
            loads += " @ROTARY_LOAD_NAME {" + n + "} { @NODES {GROUND, " + n + "} @AXIS {1, 0, 0} @LINEAR_COEFFICIENT "
                                                                               "{" +
                     drag + "} }";
        }
        frequencies(text + " @NODE_NAME {Q} { @POSITION {1, 0, 0} } }\n" + bodies + " " + block + joints + " }\n" +
                    loads +
                    " }\n@ANALYSIS_DEFINITION { @ANALYSIS_NAME {M} { @ANALYSIS_TYPE {MODES} @FREQUENCY_RANGE {0, 1000} "
                    "} }\n", log);
        check(std::string("two shafts that turn freely, with a drag of ") + drag + " N m s: two motions, named",
              log.find("not in the list: 2 motions without a restoring force (A turns about (1, 0, 0); B turns about "
                       "(1, 0, 0))") != std::string::npos);
    }
    // a clamped column whose own weight lowers its first frequency by less than 1 %: the lower limit of the range lies
    // between the values with and without the weight
    const auto column = [](double low) {
        char range[80];
        std::snprintf(range, sizeof range, "@FREQUENCY_RANGE {%.17g, 1300} } }\n", low);
        return "@ENVIRONMENT { @GRAVITY {0, 0, -9.81} }\n"
               "@SECTION_DEFINITION { @SECTION_NAME {S} { @AXIAL_STIFFNESS {1.5e8} @SHEAR_STIFFNESS {5e7, 5e7} "
               "@TORSIONAL_STIFFNESS {6.3e3} @BENDING_STIFFNESS {8.19e3, 8.19e3} @MASS_PER_LENGTH {5.55} "
               "@MASS_MOMENTS_OF_INERTIA {3.1e-4, 3.1e-4} } }\n"
               "@NODE_DEFINITION { @NODE_NAME {A} { @POSITION {0, 0, 0} @FIXED {YES} } @NODE_NAME {B} { @POSITION {0, "
               "0, 1.5} } }\n@BEAM_DEFINITION { @BEAM_NAME {C} { @NODES {A, B} @NUMBER_OF_ELEMENTS {10} @SECTION_NAME "
               "{S} } }\n@ANALYSIS_DEFINITION { @ANALYSIS_NAME {M} { @ANALYSIS_TYPE {MODES} " + std::string(range);
    };
    const double without = 2.0 * kPi * frequencies(column(0.0), log)[0];
    const size_t pair = frequencies(column(without * (1.0 - 1e-6)), log).size();  // its weight is not in this state
    check("a mode at the lower limit of the range is not taken for another one",
          pair == 6 && log.find("in place of") == std::string::npos &&
              frequencies(column(without * (1.0 + 1e-6)), log).size() == 4 &&
              log.find("in place of") == std::string::npos);
    // a shaft in two bearings without @FREE_ROTATION
    check("a shaft that winds up its bearings: the springs are named, not the time step",
          refused("@MATERIAL_DEFINITION { @MATERIAL_NAME {ST} { @YOUNG_MODULUS {2.06e11} @POISSON_RATIO {0.3} @DENSITY "
                  "{7850} } }\n@SECTION_DEFINITION { @SECTION_NAME {S} { @MATERIAL_NAME {ST} @OUTER_DIAMETER {0.02} } "
                  "}\n"
                  "@NODE_DEFINITION { @NODE_NAME {A} { @POSITION {0, 0, 0} } @NODE_NAME {B} { @POSITION {0.5, 0, 0} } "
                  "}\n"
                  "@BEAM_DEFINITION { @BEAM_NAME {SH} { @NODES {A, B} @NUMBER_OF_ELEMENTS {4} @SECTION_NAME {S} } }\n"
                  "@SPRING_DEFINITION { @SPRING_NAME {B1} { @NODES {GROUND, A} @STIFFNESS {1e6, 1e6, 1e6, 0, 100, 100} "
                  "}\n"
                  "    @SPRING_NAME {B2} { @NODES {GROUND, B} @STIFFNESS {0, 1e6, 1e6, 0, 100, 100} } }\n"
                  "@INITIAL_MOTION_DEFINITION { @INITIAL_MOTION_NAME {SPIN} { @OBJECTS {SH} @ANGULAR_VELOCITY {100, 0, "
                  "0} } }\n@ANALYSIS_DEFINITION { @ANALYSIS_NAME {RUN} { @ANALYSIS_TYPE {TIME} @TIME_STEP {1e-3} "
                  "@FINAL_TIME "
                  "{0.1} } }\n",
                  "the springs 'B1' and 'B2' have turned by 17"));
}

int main(int argc, char** argv) {
    rd::start_process();
    if (argc > 1) g_tests = argv[1];
    const auto t0 = std::chrono::steady_clock::now();
    try {
        case_velocity();
        case_start();
        case_point();
        case_notes();
        case_range();
        case_free();
        case_fuel();
        case_refused();
        case_hinge();
        case_loose();
        case_loads();
        case_stable();
        case_range_notes();
    } catch (const std::exception& e) {
        std::printf("exception: %s\n", e.what());
        all_ok = false;
    }
    std::printf("\nwall time %.1f s\n%s\n",
                std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(),
                all_ok ? "ALL CHECKS PASSED" : "CHECKS FAILED");
    return all_ok ? 0 : 1;
}
