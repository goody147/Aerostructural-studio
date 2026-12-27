// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026 RotorDyn Studio contributors
//
// t_start.cpp - time and modal analyses of turning parts that start from a static state (@INITIAL_MOTIONS,
// @HOLD_ROTATIONS).
//
//   A  the state: on an undeformed model the momenta and rates of the initial motions added to a static state are
//      those of a start from the initial conditions, with both forms of the beam momenta, for a frame at rest and for
//      one that moves and turns; on a bent shaft every element has the angular velocity of the motion about its
//      deflected axis and no velocity, and so has the disk
//   B  a shaft that turns in its static deflection under gravity is a steady state: the run stays in it with an error
//      of second order in the time step, also for a large deflection
//   C  rotations held in a static analysis: the state is that of a very stiff torsion spring at the same node, and the
//      torque of the log is that of the weight of an eccentric disk; without the hold this weight turns the rotor
//   D  a rotor whose journal rests on the bore of a squeeze film damper: static state and response to an unbalance
//      against the nonlinear run-up of the lateral model from its static state, with two element lengths
//   E  whirl of that kind of rotor about its static state: the eigenvalues are those of a spring with the stiffness of
//      the contact; a modal analysis leaves the state as it is
//   F  refused inputs and a start without the initial motions
//
//   t_start [folder of the tests] [folder for result files]   (defaults tests and build/t_start; run from cpp)
#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "core/process.hpp"
#include "deck/builder.hpp"
#include "deck/lateral.hpp"
#include "deck/run.hpp"
#include "elem/bearing_law.hpp"
#include "mb/dynamics.hpp"

using namespace rd;
typedef std::complex<double> cplx;
typedef Eigen::Vector3d Vec3;

static bool all_ok = true;
static std::string g_out = "build/t_start";

static void check(const std::string& what, bool ok) {
    std::printf("  %-110s %s\n", what.c_str(), ok ? "OK" : "FAILED");
    std::fflush(stdout);
    all_ok = all_ok && ok;
}

struct Table {
    std::vector<std::string> names;
    std::vector<std::vector<double>> rows;
    size_t column(const std::string& n) const {
        for (size_t k = 0; k < names.size(); ++k)
            if (names[k] == n) return k;
        throw std::runtime_error("no column " + n);
    }
    double value(size_t row, const std::string& n) const { return rows.at(row)[column(n)]; }
};

static Table read_csv(const std::string& path) {
    std::ifstream f(path);
    if (!f) throw std::runtime_error("cannot open " + path);
    Table t;
    std::string line, cell;
    while (std::getline(f, line)) {
        while (!line.empty() && line.back() == '\r') line.pop_back();
        std::stringstream s(line);
        std::vector<std::string> cells;
        while (std::getline(s, cell, ',')) cells.push_back(cell);
        if (t.names.empty()) {
            t.names = cells;
        } else {
            t.rows.emplace_back();
            for (const std::string& c : cells) t.rows.back().push_back(std::strtod(c.c_str(), nullptr));
        }
    }
    return t;
}

static std::string read_text(const std::string& path) {
    std::ifstream f(path);
    if (!f) throw std::runtime_error("cannot open " + path);
    std::stringstream s;
    s << f.rdbuf();
    return s.str();
}

static std::string replaced(std::string s, const std::string& from, const std::string& to) {
    const size_t k = s.find(from);
    if (k == std::string::npos) throw std::runtime_error("no '" + from + "' in the deck");
    return s.replace(k, from.size(), to);
}

struct Recorder : deck::Observer {
    std::vector<std::vector<cplx>> eig;
    void modes(const deck::BuiltModel&, const deck::Analysis&, const Modes& md) override { eig.push_back(md.s); }
};

static std::vector<std::vector<cplx>> run_text(const std::string& text, const std::map<std::string, double>& values,
                                               const std::string& outdir) {
    Recorder r;
    deck::RunOptions opt;
    opt.verbose = false;
    opt.overrides = values;
    opt.outdir = outdir;
    for (const char* n : {"/REST.csv", "/RUN.csv", "/log.txt"}) std::remove((outdir + n).c_str());
    deck::run_blocks(deck::parse_text(text, "start.rdk"), "start.rdk", opt, &r);
    return r.eig;
}

// true if the deck is refused with a message that holds part
static bool stops(const std::string& text, const std::string& part) {
    try {
        run_text(text, {}, g_out + "/refused");
    } catch (const std::exception& e) {
        if (std::string(e.what()).find(part) != std::string::npos) return true;
        std::printf("   message: %s\n", e.what());
    }
    return false;
}

// shaft of two beams, one with momenta in the section frame and one with momenta in the analysis frame, a disk whose
// mass center lies off the axis, and a housing between the bearing at B and the ground
static const char* kRotor =
    "@PARAMETERS { @OMEGA {300} @DT {5e-5} @G {9.81} @EI {2.5e4} @E {0} @V1 {0} @V2 {0} @V3 {0} @W1 {0} @W2 {0}\n"
    "    @W3 {0} }\n"
    "@ENVIRONMENT { @GRAVITY {0, 0, -G} @FRAME_VELOCITY {V1, V2, V3} @FRAME_ANGULAR_VELOCITY {W1, W2, W3} }\n"
    "@SECTION_DEFINITION {\n"
    "    @SECTION_NAME {SHAFT} { @AXIAL_STIFFNESS {2e8} @SHEAR_STIFFNESS {7e7, 7e7} @TORSIONAL_STIFFNESS {EI * 0.8}\n"
    "        @BENDING_STIFFNESS {EI, EI} @MASS_PER_LENGTH {8} @MASS_MOMENTS_OF_INERTIA {1e-3, 1e-3} }\n"
    "}\n"
    "@NODE_DEFINITION {\n"
    "    @NODE_NAME {A} { @POSITION {0, 0, 0} } @NODE_NAME {M} { @POSITION {0.2, 0, 0} }\n"
    "    @NODE_NAME {B} { @POSITION {0.5, 0, 0} } @NODE_NAME {H} { @POSITION {0.5, 0, 0} }\n"
    "}\n"
    "@BEAM_DEFINITION {\n"
    "    @BEAM_NAME {S1} { @NODES {A, M} @NUMBER_OF_ELEMENTS {3} @SECTION_NAME {SHAFT} }\n"
    "    @BEAM_NAME {S2} { @NODES {M, B} @NUMBER_OF_ELEMENTS {4} @SECTION_NAME {SHAFT} @MOMENTA {SPATIAL} }\n"
    "}\n"
    "@RIGID_BODY_DEFINITION {\n"
    "    @RIGID_BODY_NAME {DISK} { @NODE_NAME {M} @MASS {10} @INERTIA {0.08, 0.05, 0.05} @MASS_CENTER {0, E, 0} }\n"
    "    @RIGID_BODY_NAME {HOUSING} { @NODE_NAME {H} @MASS {5} @INERTIA {0.02, 0.01, 0.01} }\n"
    "}\n"
    "@SPRING_DEFINITION {\n"
    "    @SPRING_NAME {KA} { @NODES {GROUND, A} @FREE_ROTATION {YES} @STIFFNESS {1e7, 1e7, 2e7, 0, 0, 0}\n"
    "        @DAMPING {0, 100, 200, 0, 0, 0} }\n"
    "    @SPRING_NAME {KH} { @NODES {GROUND, H} @STIFFNESS {1e8, 5e7, 5e7, 1e6, 1e6, 1e6} }\n"
    "    @SPRING_NAME {KB} { @NODES {H, B} @FREE_ROTATION {YES} @STIFFNESS {0, 2e7, 3e7, 0, 0, 0}\n"
    "        @DAMPING {0, 400, 300, 0, 0, 0} }\n"
    "}\n"
    "@INITIAL_MOTION_DEFINITION {\n"
    "    @INITIAL_MOTION_NAME {SPIN} { @OBJECTS {S1, S2, DISK} @ANGULAR_VELOCITY {W1 + OMEGA, W2, W3}\n"
    "        @VELOCITY {V1, V2, V3} }\n"
    "    @INITIAL_MOTION_NAME {STATOR} { @OBJECTS {HOUSING} @ANGULAR_VELOCITY {W1, W2, W3} @VELOCITY {V1, V2, V3} }\n"
    "}\n"
    "@SENSOR_DEFINITION {\n"
    "    @SENSOR_NAME {UM} { @SENSOR_TYPE {DISPLACEMENT} @OBJECT_NAME {M} }\n"
    "    @SENSOR_NAME {FA} { @SENSOR_TYPE {FORCE} @OBJECT_NAME {KA} }\n"
    "    @SENSOR_NAME {FB} { @SENSOR_TYPE {FORCE} @OBJECT_NAME {KB} }\n"
    "    @SENSOR_NAME {W} { @SENSOR_TYPE {ANGULAR_VELOCITY} @OBJECT_NAME {DISK} }\n"
    "}\n";

static const char* kRest = "    @ANALYSIS_NAME {REST} { @ANALYSIS_TYPE {STATIC} @HOLD_ROTATIONS {YES} }\n";

static std::string analyses(const std::string& text) { return "@ANALYSIS_DEFINITION {\n" + text + "}\n"; }

static double relative(const Vec& a, const Vec& b) {
    return (a - b).cwiseAbs().maxCoeff() / b.cwiseAbs().maxCoeff();
}

static void case_state() {
    std::printf("A  the initial motions on a static state\n");
    double same[2][2];
    for (int k = 0; k < 2; ++k) {
        std::map<std::string, double> v = {{"E", 1e-3}};
        if (k == 1)
            for (const auto& q : std::map<std::string, double>{{"V1", 30.0}, {"V2", 5.0}, {"V3", -4.0}, {"W1", 0.2},
                                                               {"W2", 0.1}, {"W3", -0.3}})
                v[q.first] = q.second;
        deck::BuiltModel b = deck::build_model(deck::parse_text(kRotor, "rotor.rdk"), v);
        Vec y, yd, z, zd;
        deck::initial_state(b, y, yd, 1.0, true);
        deck::initial_state(b, z, zd, 1.0, false);
        zd.setZero();
        b.m.commit(z, zd);
        deck::add_motions(b, z, zd, 1.0);
        same[k][0] = relative(z, y);
        same[k][1] = relative(zd, yd);
    }
    std::printf("   undeformed model: momenta within %.1e and rates within %.1e of those of a start from the initial "
                "conditions;\n   in a frame that moves and turns within %.1e and %.1e\n", same[0][0], same[0][1],
                same[1][0], same[1][1]);
    check("on an undeformed model the state is that of a start from the initial conditions (1e-13, rates 1e-10)",
          same[0][0] < 1e-13 && same[1][0] < 1e-13 && same[0][1] < 1e-10 && same[1][1] < 1e-10);

    // a soft shaft bent by its weight
    deck::BuiltModel b = deck::build_model(deck::parse_text(kRotor, "rotor.rdk"), {{"EI", 25.0}});
    Model& m = b.m;
    Vec y, yd;
    deck::initial_state(b, y, yd, 1.0, false);
    m.holds = deck::rotation_holds(b);
    const size_t held = m.holds.size();
    Newton nw;
    const bool found = nw.solve_static(m, y, 1.0).converged;
    m.holds.clear();
    yd.setZero();
    m.commit(y, yd);
    deck::add_motions(b, y, yd, 1.0);
    double tilt = 0.0, bend = 0.0, dv = 0.0, dw = 0.0;
    for (const GebElement& e : m.elems) {
        const Eigen::Matrix3d R = e.Cref * e.R0;
        Vec6 PH = y.segment<6>(e.dof + 12);
        if (e.spatial) PH << R.transpose() * y.segment<3>(e.dof + 12), R.transpose() * y.segment<3>(e.dof + 15);
        const Vec6 VW = e.Minv * PH;
        const Vec3 a = e.Cref.col(0);  // the x axis turned with the element
        tilt = std::max(tilt, std::acos(std::min(1.0, a[0])));
        bend = std::max(bend, (m.nodes[e.n2].Cref.col(0) - m.nodes[e.n1].Cref.col(0)).norm());
        dv = std::max(dv, VW.head<3>().norm() / (300.0 * 0.5));
        dw = std::max(dw, (R * VW.tail<3>() - 300.0 * a).norm() / 300.0);
    }
    Vec3 v, w;
    const int disk = m.bodies[0].node;
    node_velocity(m, y, yd, disk, v, w);
    const double db = std::max(v.norm() / (300.0 * 0.5), (w / 300.0 - m.nodes[disk].Cref.col(0)).norm());
    std::printf("   shaft bent by up to %.4f rad, %zu rotation held: velocity of its elements %.1e of the speed times "
                "the length, angular velocity within %.1e of the speed about the deflected axis (%.4f rad of bending "
                "in an element), that of the disk within %.1e\n", tilt, held, dv, dw, bend, db);
    check("a bent shaft turns about its deflected axis (elements within the square of their bending, disk 1e-12)",
          found && held == 1 && tilt > 0.05 && dv < 1e-12 && dw < bend * bend && db < 1e-12);
}

static void case_steady() {
    std::printf("B  a shaft that turns in its static deflection\n");
    const std::string run = analyses(
        std::string(kRest) + "    @ANALYSIS_NAME {RUN} { @ANALYSIS_TYPE {TIME} @INITIAL_MOTIONS {YES} @TIME_STEP {DT}\n"
        "        @FINAL_TIME {0.05} }\n");
    const std::string out = g_out + "/steady";
    bool ok = true;
    for (const double EI : {2.5e4, 25.0}) {
        double err[2], big = 0.0, weight = 0.0, plain = 0.0;
        for (int k = 0; k < 3; ++k) {  // two time steps, and a start from the undeformed state
            const std::string text = kRotor + (k < 2 ? run : analyses("    @ANALYSIS_NAME {RUN} { @ANALYSIS_TYPE {TIME}"
                                                                      " @TIME_STEP {DT} @FINAL_TIME {0.05} }\n"));
            Table rest;
            if (k == 2) rest = read_csv(out + "/REST.csv");
            run_text(text, {{"EI", EI}, {"DT", k == 1 ? 2.5e-5 : 5e-5}}, out);
            if (k < 2) rest = read_csv(out + "/REST.csv");
            const Table t = read_csv(out + "/RUN.csv");
            const cplx u(rest.value(0, "UM.u2"), rest.value(0, "UM.u3"));
            big = std::abs(u);
            weight = std::hypot(rest.value(0, "FA.f2") + rest.value(0, "FB.f2"),
                                rest.value(0, "FA.f3") + rest.value(0, "FB.f3"));
            double e = 0.0;
            for (size_t r = 0; r < t.rows.size(); ++r)
                e = std::max(e, std::abs(cplx(t.value(r, "UM.u2"), t.value(r, "UM.u3")) - u) / big);
            (k < 2 ? err[k] : plain) = e;
        }
        std::printf("   deflection %.4f mm, bearing forces %.4f N for the weight %.4f N: change in 0.05 s at 300 rad/s "
                    "%.2e and %.2e with steps of 5e-5 and 2.5e-5 s (ratio %.2f); from the undeformed state %.2f\n",
                    big * 1e3, weight, 14.0 * 9.81, err[0], err[1], err[0] / err[1], plain);
        ok = ok && std::fabs(weight / (14.0 * 9.81) - 1.0) < 1e-3 && err[0] < 1e-3 && err[0] / err[1] > 3.5 &&
             err[0] / err[1] < 4.5 && plain > 0.5;
    }
    check("the run stays in the static deflection (1e-3) with an error that falls by 4 when the time step is reduced "
          "to half, for a stiff and for a soft shaft", ok);
}

static void case_hold() {
    std::printf("C  rotations held in a static analysis\n");
    // the rotor along the axis (0.6, 0, 0.8), on two ground springs
    const std::string turned =
        "@PARAMETERS { @K {0} }\n"
        "@ENVIRONMENT { @GRAVITY {0, 0, -9.81} }\n"
        "@SECTION_DEFINITION {\n"
        "    @SECTION_NAME {SHAFT} { @AXIAL_STIFFNESS {2e8} @SHEAR_STIFFNESS {7e7, 7e7} @TORSIONAL_STIFFNESS {2e4}\n"
        "        @BENDING_STIFFNESS {2.5e4, 2.5e4} @MASS_PER_LENGTH {8} @MASS_MOMENTS_OF_INERTIA {1e-3, 1e-3} }\n"
        "}\n"
        "@NODE_DEFINITION {\n"
        "    @NODE_NAME {A} { @POSITION {0, 0, 0} } @NODE_NAME {M} { @POSITION {0.12, 0, 0.16} }\n"
        "    @NODE_NAME {B} { @POSITION {0.3, 0, 0.4} }\n"
        "}\n"
        "@BEAM_DEFINITION {\n"
        "    @BEAM_NAME {S1} { @NODES {A, M} @NUMBER_OF_ELEMENTS {2} @SECTION_NAME {SHAFT} }\n"
        "    @BEAM_NAME {S2} { @NODES {M, B} @NUMBER_OF_ELEMENTS {3} @SECTION_NAME {SHAFT} }\n"
        "}\n"
        "@RIGID_BODY_DEFINITION {\n"
        "    @RIGID_BODY_NAME {DISK} { @NODE_NAME {M} @MASS {10} @INERTIA {0.08, 0.08, 0.08}\n"
        "        @MASS_CENTER {0, 1e-3, 0} }\n"
        "}\n"
        "@SPRING_DEFINITION {\n"
        "    @SPRING_NAME {KA} { @NODES {GROUND, A} @AXES {0.6, 0, 0.8, 0, 1, 0, -0.8, 0, 0.6} @FREE_ROTATION {YES}\n"
        "        @STIFFNESS {1e7, 1e7, 2e7, 0, 0, 0} }\n"
        "    @SPRING_NAME {KB} { @NODES {GROUND, B} @AXES {0.6, 0, 0.8, 0, 1, 0, -0.8, 0, 0.6} @FREE_ROTATION {YES}\n"
        "        @STIFFNESS {0, 2e7, 3e7, 0, 0, 0} }\n"
        "    @SPRING_NAME {KT} { @NODES {GROUND, M} @AXES {0.6, 0, 0.8, 0, 1, 0, -0.8, 0, 0.6}\n"
        "        @STIFFNESS {0, 0, 0, K, 0, 0} }\n"
        "}\n"
        "@INITIAL_MOTION_DEFINITION {\n"
        "    @INITIAL_MOTION_NAME {SPIN} { @OBJECTS {S1, S2, DISK} @ANGULAR_VELOCITY {180, 0, 240} }\n"
        "}\n"
        "@SENSOR_DEFINITION {\n"
        "    @SENSOR_NAME {UA} { @SENSOR_TYPE {DISPLACEMENT} @OBJECT_NAME {A} }\n"
        "    @SENSOR_NAME {UM} { @SENSOR_TYPE {DISPLACEMENT} @OBJECT_NAME {M} }\n"
        "    @SENSOR_NAME {RM} { @SENSOR_TYPE {ROTATION} @OBJECT_NAME {M} }\n"
        "    @SENSOR_NAME {T} { @SENSOR_TYPE {FORCE} @OBJECT_NAME {KT} }\n"
        "}\n";
    const std::string out = g_out + "/hold";
    run_text(turned + analyses("    @ANALYSIS_NAME {REST} { @ANALYSIS_TYPE {STATIC} }\n"), {{"K", 1e12}}, out);
    const Table s = read_csv(out + "/REST.csv");
    run_text(turned + analyses(kRest), {}, out);
    const Table h = read_csv(out + "/REST.csv");
    const std::string log = read_text(out + "/log.txt");
    double du = 0.0, dr = 0.0, ub = 0.0, rb = 0.0, about = 0.0;
    for (const char* c : {"UA.u1", "UA.u2", "UA.u3", "UM.u1", "UM.u2", "UM.u3"}) {
        ub = std::max(ub, std::fabs(s.value(0, c)));
        du = std::max(du, std::fabs(h.value(0, c) - s.value(0, c)));
    }
    for (const char* c : {"RM.r1", "RM.r2", "RM.r3"}) {
        rb = std::max(rb, std::fabs(s.value(0, c)));
        dr = std::max(dr, std::fabs(h.value(0, c) - s.value(0, c)));
    }
    about = 0.6 * h.value(0, "RM.r1") + 0.8 * h.value(0, "RM.r3");
    const char* key = "largest torque ";
    const size_t at = log.find(key);
    const double torque =
        at == std::string::npos ? 0.0 : std::strtod(log.c_str() + at + std::string(key).size(), nullptr);
    const double exact = 0.6 * 10.0 * 9.81 * 1e-3;
    const bool one = log.find("1 part held against rotation") != std::string::npos &&
                     log.find("(node M)") != std::string::npos;
    // without the hold the weight turns the mass center below the axis
    run_text(turned + analyses("    @ANALYSIS_NAME {REST} { @ANALYSIS_TYPE {STATIC} }\n"), {}, out);
    const Table f = read_csv(out + "/REST.csv");
    const double roll = std::hypot(f.value(0, "RM.r1"), f.value(0, "RM.r3"));
    const std::string free = read_text(out + "/log.txt");
    const bool r1 = std::fabs(roll - 0.5 * kPi) < 1e-3 &&
                    free.find("warning: REST: only the loads hold these parts: ") != std::string::npos &&
                    free.find(" turn about (0.6, 0, 0.8); in this analysis they turn by up to 90 deg. "
                              "@HOLD_ROTATIONS {YES} holds the rotation") != std::string::npos;
    std::printf("   rotor along (0.6, 0, 0.8): displacements within %.1e and rotations within %.1e of those with a "
                "torsion spring of 1e12 N m/rad; rotation about the axis %.1e rad;\n   torque of the hold %.5g N m, of "
                "the eccentric weight %.5g N m, of the spring %.5g N m\n", du / ub, dr / rb, std::fabs(about), torque,
                exact, std::fabs(s.value(0, "T.m1")));
    check("the static state with a held rotation is that of a very stiff torsion spring (1e-6); the log gives the "
          "torque (1e-3); without the hold the disk turns its mass center down, with a warning",
          du < 1e-6 * ub && dr < 1e-6 * rb &&
          std::fabs(about) < 1e-14 && std::fabs(torque / exact - 1.0) < 1e-3 && one && r1);
}

// a rotor with a squeeze film damper under one bearing; the weak spring of the damper lets the journal rest on the bore
static const char* kLateral =
    "@PARAMETERS { @OMEGA {400} @NSUB {1} }\n"
    "@MATERIAL_DEFINITION {\n"
    "    @MATERIAL_NAME {STEEL} { @YOUNG_MODULUS {2.0e11} @POISSON_RATIO {0.3} @DENSITY {7850} }\n"
    "}\n"
    "@SHAFT_DEFINITION {\n"
    "    @SHAFT_NAME {ROT} {\n"
    "        @SPEED_RATIO {1} @ELEMENT_LENGTH {0.1}\n"
    "        @SEGMENT { @X {0, 0.6} @MATERIAL_NAME {STEEL} @AREA {7.07e-4} @INERTIA {3.98e-8} }\n"
    "    }\n"
    "}\n"
    "@POINT_BODY_DEFINITION {\n"
    "    @POINT_BODY_NAME {HOUSING} { @MASS {1.0} @TRANSVERSE_INERTIA {0.002} @POLAR_INERTIA {0.003} @X {0} }\n"
    "}\n"
    "@DISK_DEFINITION {\n"
    "    @DISK_NAME {D1} { @LOCATION {ROT, 0.3} @MASS {6} @TRANSVERSE_INERTIA {0.03} @POLAR_INERTIA {0.06} }\n"
    "}\n"
    "@LINK_DEFINITION {\n"
    "    @LINK_NAME {B1} { @POINT_A {ROT, 0} @POINT_B {HOUSING} @STIFFNESS {5.0e7} @DAMPING {200} }\n"
    "    @LINK_NAME {SFD} {\n"
    "        @POINT_A {HOUSING} @STIFFNESS {1.0e5} @TILT_STIFFNESS {1.0e4}\n"
    "        @NONLINEAR_LAW {\n"
    "            @LAW_TYPE {SQUEEZE_FILM} @CLEARANCE {1.0e-4} @RADIUS {0.03} @LENGTH {0.012} @VISCOSITY {0.02}\n"
    "            @LINEAR_PART { @STIFFNESS {1.0e5} @TILT_STIFFNESS {1.0e4} }\n"
    "        }\n"
    "    }\n"
    "    @LINK_NAME {B2} { @POINT_A {ROT, 0.6} @STIFFNESS {3.0e7} @DAMPING {500} }\n"
    "}\n"
    "@UNBALANCE_DEFINITION {\n"
    "    @UNBALANCE_NAME {U1} { @LOCATION {ROT, 0.3} @UNBALANCE {6e-5} @PHASE {0.4} }\n"
    "}\n"
    "@SENSOR_DEFINITION {\n"
    "    @SENSOR_NAME {P1} { @SENSOR_TYPE {DISPLACEMENT} @LOCATION {ROT, 0.3} }\n"
    "}\n"
    "@ANALYSIS_DEFINITION {\n"
    "    @ANALYSIS_NAME {LAT} {\n"
    "        @ANALYSIS_TYPE {NONLINEAR_RUNUP} @SPEED_SCHEDULE { @TIME {0, 0.05} @SPEED {OMEGA, OMEGA} }\n"
    "        @TIME_STEP {2e-5} @START {STATIC} @REDUCTION {FULL}\n"
    "        @SPEED_BIN {40} @CURVE_METHOD {FIT} @MINIMUM_1X_SPEED {10}\n"
    "    }\n"
    "    @ANALYSIS_NAME {MB} {\n"
    "        @ANALYSIS_TYPE {MULTIBODY_DECK} @SPEED {OMEGA} @SUBDIVISIONS {NSUB} @NONLINEAR_LAWS {YES} @DRIVE {YES}\n"
    "    }\n"
    "}\n";

static void case_contact() {
    std::printf("D  a rotor whose journal rests on the bore of its damper\n");
    const std::string out = g_out + "/contact";
    double stat[2] = {}, hist[2] = {}, ecc = 0.0, normal = 0.0, most = 0.0;
    bool rows = true;
    for (int k = 0; k < 2; ++k) {
        for (const char* n : {"/LAT_history.csv", "/LAT_static.csv", "/MB.rdk"}) std::remove((out + n).c_str());
        run_text(kLateral, {{"NSUB", k == 0 ? 2.0 : 4.0}}, out);
        const Table l = read_csv(out + "/LAT_history.csv"), ls = read_csv(out + "/LAT_static.csv");
        run_text("@ENVIRONMENT { @GRAVITY {0, 0, -9.81} }\n" + read_text(out + "/MB.rdk") + analyses(
                     "    @ANALYSIS_NAME {REST} { @ANALYSIS_TYPE {STATIC} }\n"
                     "    @ANALYSIS_NAME {RUN} { @ANALYSIS_TYPE {TIME} @INITIAL_MOTIONS {YES} @TIME_STEP {2e-5}\n"
                     "        @FINAL_TIME {0.05} }\n"), {}, out + "/mb");
        const Table s = read_csv(out + "/mb/REST.csv"), t = read_csv(out + "/mb/RUN.csv");
        ecc = ls.value(0, "eccentricity");
        normal = ls.value(0, "contact_force");
        stat[k] = std::max(std::fabs(s.value(0, "SFD_L.eccentricity") / ecc - 1.0),
                           std::fabs(s.value(0, "SFD_L.normal") / normal - 1.0));
        rows = rows && l.rows.size() == t.rows.size();
        if (!rows) continue;
        std::string cy, cz;
        for (const std::string& n : l.names) {
            if (n.find("P1") != std::string::npos && n.find("y") != std::string::npos) cy = n;
            if (n.find("P1") != std::string::npos && n.find("z") != std::string::npos) cz = n;
        }
        double big = 0.0;
        for (size_t r = 0; r < t.rows.size(); ++r) {
            const cplx a(l.value(r, cy), l.value(r, cz)), b(t.value(r, "P1.u2"), t.value(r, "P1.u3"));
            const cplx a0(l.value(0, cy), l.value(0, cz));
            big = std::max(big, std::abs(a));
            hist[k] = std::max(hist[k], std::abs(a - b));
            most = std::max(most, std::abs(a - a0));
        }
        hist[k] /= big;
    }
    std::printf("   static state: eccentricity ratio %.6f, contact force %.4f N, differences %.1e and %.1e with 2 and "
                "4 "
                "beams per segment;\n   disk against the lateral run in 0.05 s: %.1e and %.1e (ratio %.2f); largest "
                "motion %.1f um\n", ecc, normal, stat[0], stat[1], hist[0], hist[1], hist[0] / hist[1], most * 1e6);
    check("a rotor that rests on the bore: static state and response of the lateral model, with differences that fall "
          "by 4 with half the element length", rows && ecc > 1.0 && normal > 1.0 && stat[1] < 1e-4 && hist[1] < 2e-2 &&
          hist[0] / hist[1] > 3.5 && hist[0] / hist[1] < 4.5);
}

static void case_modes() {
    std::printf("E  whirl about a static state with a contact\n");
    const double c = 1.5e-4, kc = 1e7, w = 1e-8, wf = 0.01;
    char law[400];
    std::snprintf(law, sizeof law, "@STIFFNESS {0, 1e5, 1e5, 0, 0, 0}\n        @NONLINEAR_LAW { @LAW_TYPE {CONTACT} "
                  "@CLEARANCE {%g} @CONTACT_STIFFNESS {%g} @CONTACT_DAMPING {0} @PENETRATION_SMOOTHING {%g}\n"
                  "            @FORCE_SMOOTHING {%g} }", c, kc, w, wf);
    const std::string linear = "@STIFFNESS {0, 2e7, 3e7, 0, 0, 0}";
    std::string with = replaced(kRotor, linear, law);
    with = replaced(with, "    @SENSOR_NAME {W} {",
                    "    @SENSOR_NAME {D} { @SENSOR_TYPE {DEFORMATION} @OBJECT_NAME {KB} }\n"
                    "    @SENSOR_NAME {L} { @SENSOR_TYPE {LAW} @OBJECT_NAME {KB} }\n"
                    "    @SENSOR_NAME {W} {");
    const std::string whirl =
        "    @ANALYSIS_NAME {WHIRL} { @ANALYSIS_TYPE {MODES} %s @STEADY_SPIN {YES} @FREQUENCY_RANGE {1, 8000} }\n";
    const std::string run =
        "    @ANALYSIS_NAME {RUN} { @ANALYSIS_TYPE {TIME} @INITIAL_MOTIONS {YES} @TIME_STEP {DT}\n"
        "        @FINAL_TIME {2e-3} }\n";
    const std::string moving = replaced(whirl, "%s", "@INITIAL_MOTIONS {YES}");
    const std::string out = g_out + "/modes";
    const std::vector<std::vector<cplx>> a = run_text(with + analyses(kRest + moving + run), {}, out);
    const Table s = read_csv(out + "/REST.csv"), t1 = read_csv(out + "/RUN.csv");
    run_text(with + analyses(kRest + run), {}, out);
    const Table t2 = read_csv(out + "/RUN.csv");
    // stiffness of the contact at the static state
    typedef Dual<2> D;
    D f[3];
    blaw::contact<D>(D(s.value(0, "D.d2"), 0), D(s.value(0, "D.d3"), 1), D(0.0), D(0.0), c, kc, 0.0, w, wf, f[0], f[1],
                     f[2]);
    char k[600];  // 6 x 6 matrix by rows
    std::snprintf(k, sizeof k, "@STIFFNESS {0, 0, 0, 0, 0, 0,  0, %.17g, %.17g, 0, 0, 0,  0, %.17g, %.17g, 0, 0, 0,\n"
                  "        0, 0, 0, 0, 0, 0,  0, 0, 0, 0, 0, 0,  0, 0, 0, 0, 0, 0}", 1e5 - f[0].d[0], -f[0].d[1],
                  -f[1].d[0], 1e5 - f[1].d[1]);
    const std::vector<std::vector<cplx>> b = run_text(
        replaced(kRotor, linear, k) + analyses(replaced(whirl, "%s", "")), {{"G", 0.0}}, out);
    const std::vector<std::vector<cplx>> free = run_text(
        replaced(kRotor, linear, "@STIFFNESS {0, 1e5, 1e5, 0, 0, 0}") + analyses(replaced(whirl, "%s", "")),
        {{"G", 0.0}}, out);
    double d = 0.0, far = 0.0;
    for (const cplx& z : a.at(0)) {
        double best = 1e300, other = 1e300;
        for (const cplx& q : b.at(0)) best = std::min(best, std::abs(q - z) / std::abs(z));
        for (const cplx& q : free.at(0)) other = std::min(other, std::abs(q - z) / std::abs(z));
        d = std::max(d, best);
        far = std::max(far, other);
    }
    const bool same = t1.rows == t2.rows && !t1.rows.empty();
    std::printf("   contact force %.3f N at the eccentricity ratio %.5f: %zu and %zu modes below 8000 rad/s within "
                "%.1e "
                "of those of a spring with the stiffness of the contact (up to %.2f from those without contact)\n",
                s.value(0, "L.normal"), s.value(0, "L.eccentricity"), a[0].size(), b[0].size(), d, far);
    check("the whirl about a rotor at rest on its bore is that of a spring with the stiffness of the contact (1e-4); "
          "the modal analysis leaves the state of the time analysis after it unchanged",
          a[0].size() == b[0].size() && a[0].size() > 3 && d < 1e-4 && far > 0.05 && same);
}

static void case_inputs() {
    std::printf("F  inputs\n");
    const std::string time = "@ANALYSIS_TYPE {TIME} @TIME_STEP {1e-4} @FINAL_TIME {1e-3}";
    const std::string first = "    @ANALYSIS_NAME {T1} { " + time + " }\n";
    const std::string second = "    @ANALYSIS_NAME {T2} { @ANALYSIS_TYPE {TIME} @TIME_STEP {1e-4} @FINAL_TIME {2e-3} "
                               "@INITIAL_MOTIONS {YES} }\n";
    const char* moving = "the analysis continues from a time analysis, whose objects move already";
    const bool r1 = stops(kRotor + analyses(first + second), moving) &&
                    stops(kRotor + analyses(first) + analyses(second), moving);
    const bool r2 = stops(kRotor + analyses("    @ANALYSIS_NAME {S} { @ANALYSIS_TYPE {STATIC} "
                                            "@INITIAL_MOTIONS {YES} }\n"),
                          "INITIAL_MOTIONS");
    const bool r3 = stops(kRotor + analyses("    @ANALYSIS_NAME {T1} { " + time + " @HOLD_ROTATIONS {YES} }\n"),
                          "HOLD_ROTATIONS");
    const std::string out = g_out + "/inputs";
    run_text(kRotor + analyses("    @ANALYSIS_NAME {RUN} { " + time + " @INITIAL_MOTIONS {NO} }\n"), {{"G", 0.0}}, out);
    const Table t = read_csv(out + "/RUN.csv");
    double w = 0.0;
    for (size_t r = 0; r < t.rows.size(); ++r) w = std::max(w, std::fabs(t.value(r, "W.w1")));
    // a time analysis with the initial motions from the initial conditions after another one
    run_text(kRotor + analyses(first + "    @ANALYSIS_NAME {RUN} { " + time + " @INITIAL_STATE {INITIAL_CONDITIONS} "
                                       "@INITIAL_MOTIONS {YES} }\n"), {{"G", 0.0}}, out);
    const double w1 = read_csv(out + "/RUN.csv").value(0, "W.w1");
    std::printf("   refused: motions after a time analysis %d, in a static analysis %d, held rotations in a time "
                "analysis %d; without the motions the disk stays at rest (%.1e rad/s), with them it starts at %.1f "
                "rad/s\n",
                r1, r2, r3, w, w1);
    check("motions after a time analysis or in a static one and holds in a time analysis are refused; a start without "
          "the motions is at rest", r1 && r2 && r3 && w == 0.0 && std::fabs(w1 - 300.0) < 1e-9);
}

int main(int argc, char** argv) {
    rd::start_process();
    if (argc > 2) g_out = argv[2];
    const auto t0 = std::chrono::steady_clock::now();
    std::printf("t_start: result files in %s\n", g_out.c_str());
    try {
        case_state();
        case_steady();
        case_hold();
        case_contact();
        case_modes();
        case_inputs();
    } catch (const std::exception& e) {
        std::printf("exception: %s\n", e.what());
        all_ok = false;
    }
    std::printf("%.1f s\n%s\n", std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(),
                all_ok ? "ALL CHECKS PASSED" : "SOME CHECKS FAILED");
    return all_ok ? 0 : 1;
}
