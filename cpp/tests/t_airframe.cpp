// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026 RotorDyn Studio contributors
//
// t_airframe.cpp - beams with a section table and twist, wing lifting lines, revolute joints driven by a governor and
// the trim of deck parameters, each against a reference computed here without the model.
//
//   sections   a section table that repeats one section gives the solution of the uniform beam; a tapered cantilever
//              and a cantilever twisted by 90 deg converge at second order to the integrals of beam theory
//   wing       resultant force and moment of the two sides of a swept-back wing against sums over the strips written
//              out here (translation, and translation with a roll rate), station values, equilibrium of a flexible
//              wing with its support reaction, serial and threaded assembly
//   joint      Jacobian of a model with a governor-driven joint against central differences; the joint angle against
//              the governor output and the analytic actuator response; output limits; a propeller whose blades turn
//              on pitch joints against the same propeller with the pitch applied to the aerodynamic sections
//   trim       static trim of an aircraft in two parameters against a Newton solution of the strip sums, repeated
//              in a parameter study; trim of the mean of a periodic response against the static deflection
//   threads    the same trims, and one with vortex wakes, on several threads against one: files, log and summary; the
//              errors of runs at the same time; runs that are not needed end early
//
//   t_airframe [deck folder]     (default tests/decks; the airfoil tables are read relative to it)
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <map>
#include <random>
#include <sstream>
#include <string>
#include <vector>

#include <Eigen/Dense>

#include "core/process.hpp"
#include "deck/run.hpp"
#include "mb/dynamics.hpp"

using namespace rd;
typedef Eigen::Vector3d Vec3;

static bool all_ok = true;
static int n_checks = 0;
static std::string g_decks = "tests/decks";
static const double kDeg = 3.14159265358979323846 / 180.0;

static void check(const std::string& what, bool ok) {
    std::printf("  %-100s %s\n", what.c_str(), ok ? "OK" : "FAIL");
    all_ok = all_ok && ok;
    ++n_checks;
}
static std::string num(double v) {
    char b[64];
    std::snprintf(b, sizeof b, "%.3e", v);
    return b;
}
// check that |value| <= limit, with the measured value in the line
static void below(const std::string& what, double value, double limit) {
    check(what + ": " + num(value) + " (limit " + num(limit) + ")", std::fabs(value) <= limit);
}

// ------------------------------------------------------------------------------------------------- runs
struct Rec : deck::Observer {
    struct Pt {
        std::string analysis;
        double t;
        std::vector<double> v;
        Vec y;
    };
    std::vector<std::string> cols;
    std::vector<Pt> pts;
    void point(const deck::BuiltModel& b, const deck::Analysis& a, const Vec& y, const Vec& yd, double lam,
               const GenAlpha* ga) override {
        Pt p;
        p.analysis = a.name;
        p.t = b.m.time;
        p.y = y;
        cols.clear();
        for (const deck::Sensor& s : b.sensors) {
            for (const std::string& c : deck::sensor_columns(s)) cols.push_back(c);
            for (double x : deck::sensor_values(b, s, y, yd, b.m.time, lam, ga)) p.v.push_back(x);
        }
        pts.push_back(p);
    }
    int col(const std::string& name) const {
        for (size_t i = 0; i < cols.size(); ++i)
            if (cols[i] == name) return int(i);
        std::printf("no sensor column %s\n", name.c_str());
        std::exit(2);
    }
    double last(const std::string& name) const { return pts.back().v[col(name)]; }
    Vec3 last3(const std::string& sensor, const char* a, const char* b, const char* c) const {
        return Vec3(last(sensor + "." + a), last(sensor + "." + b), last(sensor + "." + c));
    }
};

static std::vector<deck::Block> parse(const std::string& text) {
    return deck::parse_text(text, g_decks + "/t_airframe.rdk", g_decks);
}

static deck::RunSummary run(const std::string& text, Rec& rec, const std::map<std::string, double>& ov = {},
                            const std::string& outdir = std::string(), int threads = 1) {
    deck::RunOptions opt;
    opt.verbose = false;
    opt.overrides = ov;
    opt.outdir = outdir;
    opt.threads = threads;
    return deck::run_blocks(parse(text), "t_airframe", opt, &rec);
}

static std::string error_of(const std::string& text) {
    try {
        Rec r;
        run(text, r);
    } catch (const std::exception& e) {
        return e.what();
    }
    return std::string();
}

static bool same(const Vec& a, const Vec& b) { return a.size() == b.size() && (a.array() == b.array()).all(); }

// ------------------------------------------------------------------------------------------------- sections
static std::string cantilever(const std::string& sections, const std::string& beam, const std::string& load, int ne,
                              const std::string& extra = std::string()) {
    std::ostringstream s;
    s << "@SECTION_DEFINITION {\n" << sections << "}\n"
      << "@NODE_DEFINITION { @NODE_NAME {A} { @POSITION {0, 0, 0} @FIXED {YES} } @NODE_NAME {B} { @POSITION {2, 0, 0} "
         "} }\n"
      << "@BEAM_DEFINITION { @BEAM_NAME {BM} { @NODES {A, B} @NUMBER_OF_ELEMENTS {" << ne << "} " << beam
      << " @ORIENTATION {0, 1, 0} } }\n"
      << "@NODE_LOAD_DEFINITION { @NODE_LOAD_NAME {L} { @NODE_NAME {B} " << load << " } }\n"
      << extra
      << "@SENSOR_DEFINITION { @SENSOR_NAME {TIP} { @SENSOR_TYPE {DISPLACEMENT} @OBJECT_NAME {B} } }\n"
      << "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {ST} { @ANALYSIS_TYPE {STATIC} @LOAD_STEPS {2} } }\n";
    return s.str();
}

static std::string section(const char* name, double f) {
    std::ostringstream s;
    s.precision(17);
    s << "  @SECTION_NAME {" << name << "} { @AXIAL_STIFFNESS {" << 4e7 * f << "} @SHEAR_STIFFNESS {" << 1.5e7 * f
      << ", " << 1.2e7 * f << "} @TORSIONAL_STIFFNESS {" << 3e3 * f << "} @BENDING_STIFFNESS {" << 4e3 * f << ", "
      << 9e3 * f << "} @MASS_PER_LENGTH {" << 0.8 * f << "} @MASS_MOMENTS_OF_INERTIA {" << 1e-4 * f << ", "
      << 3e-4 * f << "} }\n";
    return s.str();
}

static void case_sections() {
    std::printf("beams with a section table and twist\n");
    const std::string S = section("S", 1.0), load = "@FORCE {0, 300, 200} @MOMENT {50, 0, 0}";
    Rec a, b, c, d;
    run(cantilever(S, "@SECTION_NAME {S}", load, 8), a);
    run(cantilever(S, "@SECTIONS {0, S, 1, S}", load, 8), b);
    run(cantilever(S, "@SECTION_NAME {S} @TWIST {0, 0, 1, 0}", load, 8), c);
    run(cantilever(S, "@SECTIONS {0.3, S}", load, 8), d);
    const double tip = a.pts.back().y.cwiseAbs().maxCoeff();
    check("tip deflection of the loaded cantilever is large (" + num(a.last("TIP.u2")) + " m of 2 m)",
          std::fabs(a.last("TIP.u2")) > 0.05);
    below("section table of one section: largest state difference from the uniform beam, relative",
          (a.pts.back().y - b.pts.back().y).cwiseAbs().maxCoeff() / tip, 1e-12);
    check("zero twist table: states identical to the uniform beam", same(a.pts.back().y, c.pts.back().y));
    check("table with one position: states identical to the uniform beam", same(a.pts.back().y, d.pts.back().y));

    // initial momenta of a tapered beam turning about the clamped end: P = mu(eta) W x r at the element middles
    {
        const std::string two = section("S0", 1.0) + section("S1", 0.4);
        const std::string motion = "@INITIAL_MOTION_DEFINITION { @INITIAL_MOTION_NAME {M} { @OBJECTS {BM} "
                                   "@ANGULAR_VELOCITY {0, 0, 3} } }\n";
        deck::BuiltModel bm =
            deck::build_model(parse(cantilever(two, "@SECTIONS {0, S0, 1, S1}", load, 5, motion)));
        Vec y, yd;
        deck::initial_state(bm, y, yd, 0.0);
        double worst = 0.0;
        for (int k = 0; k < 5; ++k) {
            const GebElement& e = bm.m.elems[k];
            const double eta = (k + 0.5) / 5, mu = 0.8 * (1.0 - 0.6 * eta), x = 2.0 * eta;
            // section axes are the global axes: P = mu (0, 3 x, 0), H3 = i33 3
            const double p2 = mu * 3.0 * x, h3 = 3e-4 * (1.0 - 0.6 * eta) * 3.0;
            worst = std::max({worst, std::fabs(y[e.dof + 13] - p2) / p2, std::fabs(y[e.dof + 17] - h3) / h3,
                              std::fabs(y[e.dof + 12]), std::fabs(y[e.dof + 14])});
        }
        below("tapered beam: initial momenta of the elements against mu(eta) W x r, relative", worst, 1e-14);
    }

    // tapered cantilever under a small tip force: v = P L^3 / EI0 I(c) + P L / GA0 (-ln(1 - c) / c),
    // I(c) = int_0^1 (1 - x)^2 / (1 - c x) dx = (1/2 - 2a + 3 a^2 / 2 - a^2 ln a) / c^3, a = 1 - c
    {
        const double P = 1e-3, L = 2.0, cc = 0.6, a1 = 1.0 - cc;
        const double I = (0.5 - 2.0 * a1 + 1.5 * a1 * a1 - a1 * a1 * std::log(a1)) / (cc * cc * cc);
        const double exact = P * L * L * L / 9e3 * I + P * L / 1.5e7 * (-std::log(a1) / cc);
        // the same integral by Simpson's rule
        double simpson = 0.0;
        const int N = 2000;
        for (int i = 0; i <= N; ++i) {
            const double x = double(i) / N, w = (i == 0 || i == N) ? 1.0 : (i % 2 ? 4.0 : 2.0);
            simpson += w * ((1.0 - x) * (1.0 - x) * P * L * L * L / (9e3 * (1.0 - cc * x))
                            + P * L / (1.5e7 * (1.0 - cc * x)));
        }
        simpson /= 3.0 * N;
        below("tapered cantilever: closed form against Simpson's rule, relative", (exact - simpson) / exact, 1e-12);
        const std::string two = section("S0", 1.0) + section("S1", 0.4);
        double err[3];
        const int ne[3] = {8, 16, 32};
        for (int i = 0; i < 3; ++i) {
            Rec r;
            run(cantilever(two, "@SECTIONS {0, S0, 1, S1}", "@FORCE {0, 1e-3, 0}", ne[i]), r);
            err[i] = (r.last("TIP.u2") - exact) / exact;
            std::printf("    %2d elements: tip deflection %.9e m, exact %.9e m, relative error %+.3e\n", ne[i],
                        r.last("TIP.u2"), exact, err[i]);
        }
        below("tapered cantilever: relative error of the tip deflection with 32 elements", err[2], 5e-4);
        check("tapered cantilever: error ratios " + num(err[0] / err[1]) + ", " + num(err[1] / err[2]) +
                  " for half the element length (second order: 4)",
              std::fabs(err[0] / err[1] - 4.0) < 0.3 && std::fabs(err[1] / err[2] - 4.0) < 0.3);
    }

    // cantilever twisted by 90 deg from root to tip, tip force P along y:
    //   v = P L^3 int (1 - x)^2 (sin^2 th / EI2 + cos^2 th / EI3) dx + P L / GA,
    //   w = -P L^3 int (1 - x)^2 sin th cos th (1 / EI2 - 1 / EI3) dx,   th = (pi / 2) x
    {
        const double P = 1e-3, L = 2.0, EI2 = 4e3, EI3 = 9e3, GA = 1.5e7, thL = 90.0 * kDeg;
        double v = 0.0, w = 0.0;
        const int N = 4000;
        for (int i = 0; i <= N; ++i) {
            const double x = double(i) / N, q = (i == 0 || i == N) ? 1.0 : (i % 2 ? 4.0 : 2.0);
            const double s = std::sin(thL * x), c = std::cos(thL * x), g = (1.0 - x) * (1.0 - x);
            v += q * g * (s * s / EI2 + c * c / EI3);
            w -= q * g * s * c * (1.0 / EI2 - 1.0 / EI3);
        }
        v = P * L * L * L * v / (3.0 * N) + P * L / GA;
        w = P * L * L * L * w / (3.0 * N);
        std::ostringstream sec;
        sec << "  @SECTION_NAME {S} { @AXIAL_STIFFNESS {4e7} @SHEAR_STIFFNESS {1.5e7, 1.5e7} "
               "@TORSIONAL_STIFFNESS {3e3} @BENDING_STIFFNESS {4e3, 9e3} @MASS_PER_LENGTH {0.8} "
               "@MASS_MOMENTS_OF_INERTIA {1e-4, 3e-4} }\n";
        double ev[3], ew[3];
        const int ne[3] = {8, 16, 32};
        for (int i = 0; i < 3; ++i) {
            Rec r;
            run(cantilever(sec.str(), "@SECTION_NAME {S} @TWIST {0, 0, 1, 90 * DEG}", "@FORCE {0, 1e-3, 0}", ne[i]), r);
            ev[i] = (r.last("TIP.u2") - v) / v;
            ew[i] = (r.last("TIP.u3") - w) / w;
            std::printf("    %2d elements: tip deflection %.9e, %.9e m, reference %.9e, %.9e m, relative errors %+.3e, "
                        "%+.3e\n", ne[i], r.last("TIP.u2"), r.last("TIP.u3"), v, w, ev[i], ew[i]);
        }
        check("twisted cantilever: the tip moves across the load by " + num(w / v) + " of the deflection along it",
              std::fabs(w / v) > 0.1);
        below("twisted cantilever: relative error along the load with 32 elements", ev[2], 1e-3);
        below("twisted cantilever: relative error across the load with 32 elements", ew[2], 1e-3);
        check("twisted cantilever: error ratios along " + num(ev[0] / ev[1]) + ", " + num(ev[1] / ev[2]) + ", across " +
                  num(ew[0] / ew[1]) + ", " + num(ew[1] / ew[2]) + " (second order: 4)",
              std::fabs(ev[0] / ev[1] - 4.0) < 0.4 && std::fabs(ev[1] / ev[2] - 4.0) < 0.4 &&
                  std::fabs(ew[0] / ew[1] - 4.0) < 0.4 && std::fabs(ew[1] / ew[2] - 4.0) < 0.4);
    }

    // messages
    check("positions of a section table that decrease are refused",
          error_of(cantilever(S, "@SECTIONS {0.5, S, 0.2, S}", load, 4)).find("must not decrease") !=
              std::string::npos);
    check("an undefined section of a table is named",
          error_of(cantilever(S, "@SECTIONS {0, S, 1, T}", load, 4)).find("no section named 'T'") != std::string::npos);
    check("a beam without section is refused",
          error_of(cantilever(S, "", load, 4)).find("@SECTION_NAME or @SECTIONS is required") != std::string::npos);
}

// ------------------------------------------------------------------------------------------------- wing
// strip sums of a straight lifting line fixed in a frame that moves with the velocity vb and the angular velocity wb:
// n equal strips from x0 to x1, section axes b1 = (x1 - x0) / |x1 - x0|, b2 = e2 turned by the twist toward b3; chord,
// twist and offset of the aerodynamic center linear from (c0, t0) to (c1, t1). Returns the force and the moment about
// ref. unsteady = 1: unsteady airloads of strips at rest in the frame (coefficients and dynamic pressure of the
// flow at the 3/4 chord, lift and drag normal to and along the flow at the aerodynamic center, moment of the pitch
// rate with the lift-curve slope 2 pi, and the force along the flow whose work cancels that of the moments in the
// pitch rate); unsteady = 2: the same with lift and drag turned to the flow at the 3/4 chord; unsteady = 3: as 1
// without the force along the flow.
struct Strip {
    Vec3 F = Vec3::Zero(), M = Vec3::Zero();
    std::vector<double> alpha, speed;
};
static Strip strip_sum(const AirfoilTable& A, const Vec3& x0, const Vec3& x1, const Vec3& e2, int n, double c0,
                       double c1, double t0, double t1, double ac, double rho, double asound, const Vec3& vb,
                       const Vec3& wb, const Vec3& ref, int unsteady = 0) {
    Strip out;
    const double len = (x1 - x0).norm();
    const Vec3 b1 = (x1 - x0) / len;
    const Vec3 b20 = (e2 - e2.dot(b1) * b1).normalized(), b30 = b1.cross(b20);
    for (int j = 0; j < n; ++j) {
        const double eta = (j + 0.5) / n, c = c0 + (c1 - c0) * eta, tw = t0 + (t1 - t0) * eta;
        const Vec3 xp = x0 + eta * (x1 - x0);
        const Vec3 b2 = std::cos(tw) * b20 + std::sin(tw) * b30, b3 = -std::sin(tw) * b20 + std::cos(tw) * b30;
        const Vec3 xac = xp + ac * b2;
        const Vec3 Ua = -(vb + wb.cross(xac));
        const Vec3 U = unsteady ? Vec3(-(vb + wb.cross(xac - 0.5 * c * b2))) : Ua;
        const double u2 = b2.dot(U), u3 = b3.dot(U), W = std::sqrt(u2 * u2 + u3 * u3);
        const double al = std::atan2(u3, -u2), mach = W / asound, q = 0.5 * rho * W * W;
        const double cl = airfoil_coef(A, 0, al, mach), cd = airfoil_coef(A, 1, al, mach);
        const double cm = airfoil_coef(A, 2, al, mach);
        const Vec3 Ud = unsteady == 2 ? U : Ua;
        const double d2 = b2.dot(Ud), d3 = b3.dot(Ud), dd = d2 * d2 + d3 * d3;
        const double mn = unsteady ? 0.25 * (360.0 * kDeg) * rho * std::pow(0.5 * c, 3) * u2 * wb.dot(b1) : 0.0;
        const double mc = q * c * c * cm + mn;
        const double fw = unsteady == 1 || unsteady == 2 ? mc * wb.dot(b1) / dd : 0.0;
        const Vec3 f = q * c * (cl * (d3 * b2 - d2 * b3) + cd * (d2 * b2 + d3 * b3)) / std::sqrt(dd) +
                       fw * (d2 * b2 + d3 * b3);
        const Vec3 m = mc * b1;
        const double w = len / n;
        out.F += w * f;
        out.M += w * ((xac - ref).cross(f) + m);
        out.alpha.push_back(al);
        out.speed.push_back(W);
    }
    return out;
}

static const char* kAirfoil = "@AIRFOIL_DEFINITION { @AIRFOIL_NAME {AF} { @FILES "
                              "{../data/mq9_prop_v2/c81/naca16_312.c81} } }\n";

// right and left half of a wing with 20 deg of sweep; the left half runs from its tip to the root, so that its span
// axis also points to the right
static std::string wing_deck(double roll_rate, double EI, const std::string& options,
                             const std::string& ref = "0, 0, 0", const std::string& beam = std::string(), int ne = 6,
                             double pitch_rate = 0.0) {
    std::ostringstream s;
    s.precision(17);
    const double EA = std::max(1e9, EI);
    s << "@PARAMETERS { @V {60} @ALPHA {4 * DEG} @RHO {1.0} @A {330} @B {3} @C {0.5} @TW {2 * DEG} @SW {B * tan(20 * "
         "DEG)} }\n"
      << "@ENVIRONMENT { @FRAME_VELOCITY {V * cos(ALPHA), 0, V * sin(ALPHA)} @FRAME_ANGULAR_VELOCITY {" << roll_rate
      << ", " << pitch_rate << ", 0} }\n"
      << "@SECTION_DEFINITION { @SECTION_NAME {S} { @AXIAL_STIFFNESS {" << EA << "} @SHEAR_STIFFNESS {" << EA << ", "
      << EA << "} @TORSIONAL_STIFFNESS {" << EI << "} @BENDING_STIFFNESS {" << EI << ", " << 50.0 * EI
      << "} @MASS_PER_LENGTH {1e-3} @MASS_MOMENTS_OF_INERTIA {1e-6, 1e-6} } }\n"
      << "@NODE_DEFINITION {\n"
      << "  @NODE_NAME {ROOT} { @POSITION {0.3, 0, -0.1} }\n"
      << "  @NODE_NAME {RTIP} { @POSITION {0.3 - SW, B, -0.1} }\n"
      << "  @NODE_NAME {LTIP} { @POSITION {0.3 - SW, -B, -0.1} }\n}\n"
      << "@BEAM_DEFINITION {\n"
      << "  @BEAM_NAME {RW} { @NODES {ROOT, RTIP} @NUMBER_OF_ELEMENTS {" << ne << "} @SECTION_NAME {S} "
      << "@ORIENTATION {1, 0, 0} " << beam << " }\n"
      << "  @BEAM_NAME {LW} { @NODES {LTIP, ROOT} @NUMBER_OF_ELEMENTS {" << ne << "} @SECTION_NAME {S} "
      << "@ORIENTATION {1, 0, 0} }\n}\n"
      << "@JOINT_DEFINITION { @JOINT_NAME {HOLD} { @JOINT_TYPE {CLAMP} @NODES {GROUND, ROOT} } }\n"
      << kAirfoil
      << "@WING_DEFINITION {\n"
      << "  @WING_NAME {RIGHT} { @BEAMS {RW} @AIR_DENSITY {RHO} @SPEED_OF_SOUND {A} @AIRFOIL_NAME {AF} "
      << "@NUMBER_OF_STATIONS {12} @CHORD {0, C, 1, 0.6 * C} @TWIST {0, TW, 1, 0} @AERODYNAMIC_CENTER {0, 0.05, 1, "
         "0.05} "
      << "@REFERENCE_POINT {" << ref << "} " << options << " }\n"
      << "  @WING_NAME {LEFT} { @BEAMS {LW} @AIR_DENSITY {RHO} @SPEED_OF_SOUND {A} @AIRFOIL_NAME {AF} "
      << "@NUMBER_OF_STATIONS {12} @CHORD {0, 0.6 * C, 1, C} @TWIST {0, 0, 1, TW} @AERODYNAMIC_CENTER {0, 0.05, 1, "
         "0.05} "
      << "@REFERENCE_POINT {" << ref << "} " << options << " }\n}\n"
      << "@SENSOR_DEFINITION {\n"
      << "  @SENSOR_NAME {RIGHT} { @SENSOR_TYPE {WING} @OBJECT_NAME {RIGHT} }\n"
      << "  @SENSOR_NAME {LEFT} { @SENSOR_TYPE {WING} @OBJECT_NAME {LEFT} }\n"
      << "  @SENSOR_NAME {HOLD} { @SENSOR_TYPE {REACTION} @OBJECT_NAME {HOLD} }\n"
      << "  @SENSOR_NAME {R3} { @SENSOR_TYPE {WING_STATION} @OBJECT_NAME {RIGHT} @STATION {3} }\n"
      << "  @SENSOR_NAME {L3} { @SENSOR_TYPE {WING_STATION} @OBJECT_NAME {LEFT} @STATION {3} }\n"
      << "  @SENSOR_NAME {TIP} { @SENSOR_TYPE {DISPLACEMENT} @OBJECT_NAME {RTIP} }\n"
      << "  @SENSOR_NAME {TIPL} { @SENSOR_TYPE {DISPLACEMENT} @OBJECT_NAME {LTIP} }\n}\n"
      << "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {ST} { @ANALYSIS_TYPE {STATIC} @LOAD_STEPS {4} } }\n";
    return s.str();
}

static void case_wing() {
    std::printf("wing lifting line\n");
    const double kStiff = 1e13;  // the wing twists by less than 1e-10 rad under its airloads
    const AirfoilTable A = read_c81(g_decks + "/../data/mq9_prop_v2/c81/naca16_312.c81");
    const double V = 60.0, al = 4.0 * kDeg, rho = 1.0, as = 330.0, B = 3.0, C = 0.5, TW = 2.0 * kDeg;
    const double SW = B * std::tan(20.0 * kDeg);
    const Vec3 vb(V * std::cos(al), 0.0, V * std::sin(al)), root(0.3, 0.0, -0.1), rt(0.3 - SW, B, -0.1),
        lt(0.3 - SW, -B, -0.1), e2(1.0, 0.0, 0.0), ref = Vec3::Zero();
    for (int pass = 0; pass < 2; ++pass) {
        const double p = pass == 0 ? 0.0 : 0.2;
        const Vec3 wb(p, 0.0, 0.0);
        const Strip R = strip_sum(A, root, rt, e2, 12, C, 0.6 * C, TW, 0.0, 0.05, rho, as, vb, wb, ref);
        const Strip L = strip_sum(A, lt, root, e2, 12, 0.6 * C, C, 0.0, TW, 0.05, rho, as, vb, wb, ref);
        Rec r;
        run(wing_deck(p, kStiff, ""), r);
        const Vec3 FR = r.last3("RIGHT", "F1", "F2", "F3"), MR = r.last3("RIGHT", "M1", "M2", "M3");
        const Vec3 FL = r.last3("LEFT", "F1", "F2", "F3"), ML = r.last3("LEFT", "M1", "M2", "M3");
        const std::string tag = pass == 0 ? "translation" : "translation with a roll rate of 0.2 rad/s";
        std::printf("    %s: right half F = (%.4f, %.4f, %.4f) N, M = (%.4f, %.4f, %.4f) N m\n", tag.c_str(), FR[0],
                    FR[1], FR[2], MR[0], MR[1], MR[2]);
        below(tag + ": force of the right half against the strip sum, relative", (FR - R.F).norm() / R.F.norm(), 1e-7);
        below(tag + ": moment of the right half against the strip sum, relative", (MR - R.M).norm() / R.M.norm(), 1e-7);
        below(tag + ": force of the left half against the strip sum, relative", (FL - L.F).norm() / L.F.norm(), 1e-7);
        below(tag + ": moment of the left half against the strip sum, relative", (ML - L.M).norm() / L.M.norm(), 1e-7);
        below(tag + ": angle of attack of station 3, right and left, against the strip sum [rad]",
              std::max(std::fabs(r.last("R3.alpha") - R.alpha[2]), std::fabs(r.last("L3.alpha") - L.alpha[2])), 1e-9);
        below(tag + ": speed of station 3 against the strip sum, relative",
              std::max(std::fabs(r.last("R3.speed") - R.speed[2]), std::fabs(r.last("L3.speed") - L.speed[2])) / V,
              1e-9);
        if (pass == 0) {
            check("translation: lift of the right half is " + num(-FR[2]) + " N (upward, axis 3 points down)",
                  FR[2] < -100.0);
            below("translation: the two sides mirror each other (F1, F3, M2 equal; F2, M1, M3 opposite), relative",
                  (Vec3(FR[0] - FL[0], FR[1] + FL[1], FR[2] - FL[2]).norm() +
                   Vec3(MR[0] + ML[0], MR[1] - ML[1], MR[2] + ML[2]).norm() / B) / FR.norm(), 1e-9);
            // unsteady airloads in steady translation: the loads of the steady model
            Rec u;
            run(wing_deck(p, kStiff, "@UNSTEADY_AIRLOADS {YES}"), u);
            below("translation: unsteady airloads change the steady force by, relative",
                  (u.last3("RIGHT", "F1", "F2", "F3") - FR).norm() / FR.norm(), 1e-10);
            // structural twist of the beam: the aerodynamic twist is measured from the untwisted section axes, so
            // that the airloads of a stiff wing are those of the untwisted beam
            Rec tw;
            run(wing_deck(p, kStiff, "", "0, 0, 0", "@TWIST {0, 25 * DEG, 1, -10 * DEG}"), tw);
            below("translation: a structural twist of the stiff beam changes the force by, relative",
                  (tw.last3("RIGHT", "F1", "F2", "F3") - FR).norm() / FR.norm(), 1e-7);
            below("translation: a structural twist of the stiff beam changes the moment by, relative",
                  (tw.last3("RIGHT", "M1", "M2", "M3") - MR).norm() / MR.norm(), 1e-7);
            // threads
            Rec t4;
            run(wing_deck(p, kStiff, ""), t4, {}, std::string(), 4);
            check("translation: states identical with 4 assembly threads", same(r.pts.back().y, t4.pts.back().y));
        } else {
            check("roll rate: the right half has more lift than the left (" + num(-FR[2]) + " against " +
                      num(-FL[2]) + " N)",
                  -FR[2] > -FL[2] * 1.02);
        }
    }
    // pitch rate with unsteady airloads, a pull-up held in the turning frame: the flow at the 3/4 chord sets the
    // coefficients, the flow at the aerodynamic center the directions of lift and drag
    {
        const double qp = 0.3;
        const Vec3 wb(0.0, qp, 0.0);
        const Strip R = strip_sum(A, root, rt, e2, 12, C, 0.6 * C, TW, 0.0, 0.05, rho, as, vb, wb, ref, 1);
        const Strip L = strip_sum(A, lt, root, e2, 12, 0.6 * C, C, 0.0, TW, 0.05, rho, as, vb, wb, ref, 1);
        const Strip Rq = strip_sum(A, root, rt, e2, 12, C, 0.6 * C, TW, 0.0, 0.05, rho, as, vb, wb, ref, 0);
        const Strip R3 = strip_sum(A, root, rt, e2, 12, C, 0.6 * C, TW, 0.0, 0.05, rho, as, vb, wb, ref, 2);
        const Strip Rw = strip_sum(A, root, rt, e2, 12, C, 0.6 * C, TW, 0.0, 0.05, rho, as, vb, wb, ref, 3);
        Rec r;
        run(wing_deck(0.0, kStiff, "@UNSTEADY_AIRLOADS {YES}", "0, 0, 0", std::string(), 6, qp), r);
        const Vec3 FR = r.last3("RIGHT", "F1", "F2", "F3"), MR = r.last3("RIGHT", "M1", "M2", "M3");
        const Vec3 FL = r.last3("LEFT", "F1", "F2", "F3"), ML = r.last3("LEFT", "M1", "M2", "M3");
        const std::string tag = "pitch rate of 0.3 rad/s with unsteady airloads";
        std::printf("    %s: right half F = (%.4f, %.4f, %.4f) N, M = (%.4f, %.4f, %.4f) N m\n", tag.c_str(), FR[0],
                    FR[1], FR[2], MR[0], MR[1], MR[2]);
        below(tag + ": force of the right half against the strip sum, relative", (FR - R.F).norm() / R.F.norm(), 1e-7);
        below(tag + ": moment of the right half against the strip sum, relative", (MR - R.M).norm() / R.M.norm(), 1e-7);
        below(tag + ": force of the left half against the strip sum, relative", (FL - L.F).norm() / L.F.norm(), 1e-7);
        below(tag + ": moment of the left half against the strip sum, relative", (ML - L.M).norm() / L.M.norm(), 1e-7);
        below(tag + ": angle of attack of station 3, right and left, against the strip sum [rad]",
              std::max(std::fabs(r.last("R3.alpha") - R.alpha[2]), std::fabs(r.last("L3.alpha") - L.alpha[2])), 1e-9);
        check(tag + ": the flow at the 3/4 chord changes the force of the right half by " +
                  num((R.F - Rq.F).norm() / Rq.F.norm()) + " of the quasi-steady strip sum",
              (R.F - Rq.F).norm() / Rq.F.norm() > 1e-3);
        check(tag + ": lift and drag turned to the flow at the 3/4 chord would change the forward force by " +
                  num(R3.F[0] - R.F[0]) + " N of " + num(R.F[0]) + " N",
              std::fabs(R3.F[0] - R.F[0]) > 1e-3 * std::fabs(R.F[0]));
        check(tag + ": the force whose work cancels that of the moments gives " + num(R.F[0] - Rw.F[0]) +
                  " N of the forward force of " + num(R.F[0]) + " N",
              std::fabs(R.F[0] - Rw.F[0]) > 1e-4 * std::fabs(R.F[0]));
    }
    // flexible wing: the support reaction balances the airloads of the deformed wing (the frame does not turn and the
    // mass is small, so the inertial loads are zero)
    {
        Rec r;
        run(wing_deck(0.0, 1e4, "", "0.3, 0, -0.1"), r);
        const Vec3 F = r.last3("RIGHT", "F1", "F2", "F3") + r.last3("LEFT", "F1", "F2", "F3");
        const Vec3 M = r.last3("RIGHT", "M1", "M2", "M3") + r.last3("LEFT", "M1", "M2", "M3");
        const Vec3 RF = r.last3("HOLD", "F1", "F2", "F3"), RM = r.last3("HOLD", "M1", "M2", "M3");
        check("flexible wing: tip deflection " + num(r.last("TIP.u3")) + " m of a half span of 3 m",
              r.last("TIP.u3") < -0.2);
        below("flexible wing: support force plus airloads, relative", (RF + F).norm() / F.norm(), 1e-9);
        below("flexible wing: support moment plus moment of the airloads about the support, relative",
              (RM + M).norm() / M.norm(), 1e-9);
    }
    // stations on the nodes of two elements (8 elements and 12 stations: stations 2, 5, 8 and 11): each belongs to the
    // element nearer to the reference point, on both sides, and the two flexible sides deform as mirror images
    {
        const deck::BuiltModel b = deck::build_model(parse(wing_deck(0.0, 1e4, "", "0, 0, 0", "", 8)));
        bool inboard = b.m.rotors.size() == 2;
        int on_nodes = 0;
        for (size_t w = 0; inboard && w < 2; ++w)
            for (const AeroPoint& q : b.m.rotors[w].points) {
                if (std::fabs(std::fabs(q.xi) - 1.0) > 1e-6) continue;
                ++on_nodes;
                // the right half runs from the root, the left to it
                inboard = inboard && std::fabs(q.xi - (w == 0 ? 1.0 : -1.0)) < 1e-9;
            }
        check("stations on element nodes: " + std::to_string(on_nodes) + " stations, all on the inboard element",
              inboard && on_nodes == 8);
        check("stations that are not centered on their elements are noted for each wing",
              b.notes.size() == 2 && b.notes[0].find("not centered") != std::string::npos &&
                  b.notes[1].find("largest offset 0.167 element lengths") != std::string::npos);
        check("stations centered on their elements give no note",
              deck::build_model(parse(wing_deck(0.0, 1e4, ""))).notes.empty());
        check("no note with @NODE_LOADS {LINEAR}",
              deck::build_model(parse(wing_deck(0.0, 1e4, "@NODE_LOADS {LINEAR}", "0, 0, 0", "", 8))).notes.empty());
        Rec r;
        run(wing_deck(0.0, 1e4, "", "0, 0, 0", "", 8), r);
        const Vec3 FR = r.last3("RIGHT", "F1", "F2", "F3"), FL = r.last3("LEFT", "F1", "F2", "F3");
        const Vec3 UR = r.last3("TIP", "u1", "u2", "u3"), UL = r.last3("TIPL", "u1", "u2", "u3");
        check("stations on element nodes: tip deflection " + num(UR[2]) + " m", UR[2] < -0.2);
        below("stations on element nodes: the forces of the two flexible sides mirror each other, relative",
              Vec3(FR[0] - FL[0], FR[1] + FL[1], FR[2] - FL[2]).norm() / FR.norm(), 1e-9);
        below("stations on element nodes: the tip displacements mirror each other, relative",
              Vec3(UR[0] - UL[0], UR[1] + UL[1], UR[2] - UL[2]).norm() / UR.norm(), 1e-9);
    }
    // messages
    {
        std::string d = wing_deck(0.0, 1e9, "");
        const size_t at = d.find("@BEAMS {RW}");
        d.replace(at, 11, "@BEAMS {LW, RW, LW}");
        check("beams of a wing that do not form a chain are refused",
              error_of(d).find("does not start at the last node") != std::string::npos);
        check("a wing on a beam with momenta in the axes of the analysis frame is refused, and so is another word",
              error_of(wing_deck(0.0, 1e9, "", "0, 0, 0", "@MOMENTA {SPATIAL}"))
                      .find("airloads need the momenta in the section frame") != std::string::npos &&
                  error_of(wing_deck(0.0, 1e9, "", "0, 0, 0", "@MOMENTA {BODY}"))
                          .find("expected one of SECTION, SPATIAL") != std::string::npos);
    }
}

// ------------------------------------------------------------------------------------------------- joint
// rate0: initial angular velocity of the driven body; the start is consistent when it equals the initial rate of the
// joint angle (governor output and prescribed rotation)
static std::string joint_deck(const std::string& gov_extra, const std::string& joint_extra, double t_end,
                              const std::string& rate0 = "Y1 / TAU") {
    std::ostringstream s;
    s << "@PARAMETERS { @Y1 {0.6} @TAU {0.05} }\n"
      << "@NODE_DEFINITION { @NODE_NAME {N} { @POSITION {0, 0, 0} } @NODE_NAME {S} { @POSITION {1, 0, 0} } }\n"
      << "@RIGID_BODY_DEFINITION {\n"
      << "  @RIGID_BODY_NAME {RB} { @NODE_NAME {N} @MASS {2} @MASS_CENTER {0.1, 0.05, 0} @INERTIA {0.01, 0.02, 0.03} "
         "}\n"
      << "  @RIGID_BODY_NAME {SB} { @NODE_NAME {S} @MASS {1} @INERTIA {0.01, 0.01, 0.01} }\n}\n"
      << "@JOINT_DEFINITION {\n"
      << "  @JOINT_NAME {PITCH} { @JOINT_TYPE {REVOLUTE} @NODES {GROUND, N} @AXIS {0, 0, 1} @ROTATION_GOVERNOR {GOV} "
      << joint_extra << " }\n"
      << "  @JOINT_NAME {SPIN} { @JOINT_TYPE {REVOLUTE} @NODES {GROUND, S} @AXIS {1, 0, 0} @PRESCRIBED_ROTATION {3 * "
         "t} }\n}\n"
      << "@GOVERNOR_DEFINITION { @GOVERNOR_NAME {GOV} { @SPEED_NODE {S} @AXIS {1, 0, 0} @OFFSET {Y1} "
      << "@ACTUATOR_TIME_CONSTANT {TAU} @INITIAL_OUTPUT {0} @REFERENCE_SPEED {3} " << gov_extra << " } }\n"
      << "@INITIAL_MOTION_DEFINITION {\n"
      << "  @INITIAL_MOTION_NAME {M} { @OBJECTS {SB} @ANGULAR_VELOCITY {3, 0, 0} }\n"
      << "  @INITIAL_MOTION_NAME {P} { @OBJECTS {RB} @ANGULAR_VELOCITY {0, 0, " << rate0 << "} }\n}\n"
      << "@SENSOR_DEFINITION {\n"
      << "  @SENSOR_NAME {ANG} { @SENSOR_TYPE {JOINT_ANGLE} @OBJECT_NAME {PITCH} }\n"
      << "  @SENSOR_NAME {GOV} { @SENSOR_TYPE {GOVERNOR} @OBJECT_NAME {GOV} }\n"
      << "  @SENSOR_NAME {REA} { @SENSOR_TYPE {REACTION} @OBJECT_NAME {PITCH} }\n}\n"
      << "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {RUN} { @ANALYSIS_TYPE {TIME} @TIME_STEP {1e-3} @FINAL_TIME {" << t_end
      << "} } }\n";
    return s.str();
}

// largest difference, relative to the largest entry of each column, between the assembled Jacobian and central
// differences of the residual at a random state
static double jacobian_error(const Model& m, unsigned seed) {
    std::mt19937 gen(seed);
    std::uniform_real_distribution<double> u(-1.0, 1.0);
    const int n = m.ndof;
    Vec y(n), yd(n);
    for (int i = 0; i < n; ++i) {
        y[i] = 0.3 * u(gen);
        yd[i] = 0.5 * u(gen);
    }
    const double ce = 1.0, cy = 0.7, cyd = 40.0;
    Vec r;
    Triplets trip;
    assemble(m, y, y, yd, ce, cy, cyd, 1.0, r, &trip);
    Eigen::MatrixXd J = Eigen::MatrixXd::Zero(n, n);
    for (const auto& t : trip) J(t.row(), t.col()) += t.value();
    double worst = 0.0;
    for (int k = 0; k < n; ++k) {
        const double h = 1e-6;
        Vec y1p = y, yap = y, ydp = yd, y1m = y, yam = y, ydm = yd, rp, rm;
        y1p[k] += ce * h;
        yap[k] += cy * h;
        ydp[k] += cyd * h;
        y1m[k] -= ce * h;
        yam[k] -= cy * h;
        ydm[k] -= cyd * h;
        assemble(m, y1p, yap, ydp, ce, cy, cyd, 1.0, rp, nullptr);
        assemble(m, y1m, yam, ydm, ce, cy, cyd, 1.0, rm, nullptr);
        const Vec fd = (rp - rm) / (2.0 * h);
        const double scale = std::max(J.col(k).cwiseAbs().maxCoeff(), 1e-12);
        worst = std::max(worst, (fd - J.col(k)).cwiseAbs().maxCoeff() / scale);
    }
    return worst;
}

static std::string prop_deck(bool joints) {
    std::ostringstream s;
    s << "@PARAMETERS { @OM {100} @Y0 {0.1} }\n"
      << "@SECTION_DEFINITION { @SECTION_NAME {S} { @AXIAL_STIFFNESS {1e9} @SHEAR_STIFFNESS {1e9, 1e9} "
      << "@TORSIONAL_STIFFNESS {1e7} @BENDING_STIFFNESS {1e7, 1e7} @MASS_PER_LENGTH {1.0} "
      << "@MASS_MOMENTS_OF_INERTIA {1e-4, 1e-4} } }\n"
      << "@NODE_DEFINITION {\n"
      << "  @NODE_NAME {H} { @POSITION {0, 0, 0} }\n"
      << "  @NODE_NAME {R1} { @POSITION {0, 0.2, 0} } @NODE_NAME {T1} { @POSITION {0, 1.0, 0} }\n"
      << "  @NODE_NAME {R2} { @POSITION {0, -0.2, 0} } @NODE_NAME {T2} { @POSITION {0, -1.0, 0} }\n}\n"
      << "@BEAM_DEFINITION {\n"
      << "  @BEAM_NAME {B1} { @NODES {R1, T1} @NUMBER_OF_ELEMENTS {4} @SECTION_NAME {S} @ORIENTATION {0, 0, 1} }\n"
      << "  @BEAM_NAME {B2} { @NODES {R2, T2} @NUMBER_OF_ELEMENTS {4} @SECTION_NAME {S} @ORIENTATION {0, 0, -1} }\n}\n"
      << "@RIGID_BODY_DEFINITION { @RIGID_BODY_NAME {HUB} { @NODE_NAME {H} @MASS {5} @INERTIA {0.05, 0.03, 0.03} } }\n"
      << "@JOINT_DEFINITION {\n"
      << "  @JOINT_NAME {SHAFT} { @JOINT_TYPE {REVOLUTE} @NODES {GROUND, H} @AXIS {1, 0, 0} @PRESCRIBED_ROTATION {OM "
         "* t} }\n";
    if (joints)
        s << "  @JOINT_NAME {P1} { @JOINT_TYPE {REVOLUTE} @NODES {H, R1} @AXIS {0, 1, 0} @PRESCRIBED_ROTATION {-Y0} "
          << "@ROTATION_GOVERNOR {GOV} }\n"
          << "  @JOINT_NAME {P2} { @JOINT_TYPE {REVOLUTE} @NODES {H, R2} @AXIS {0, -1, 0} @PRESCRIBED_ROTATION {-Y0} "
          << "@ROTATION_GOVERNOR {GOV} }\n}\n";
    else
        s << "  @JOINT_NAME {P1} { @JOINT_TYPE {CLAMP} @NODES {H, R1} }\n"
          << "  @JOINT_NAME {P2} { @JOINT_TYPE {CLAMP} @NODES {H, R2} }\n}\n";
    s << "@GOVERNOR_DEFINITION { @GOVERNOR_NAME {GOV} { @SPEED_NODE {H} @AXIS {1, 0, 0} @OFFSET {0.25} "
      << "@ACTUATOR_TIME_CONSTANT {0.02} @INITIAL_OUTPUT {Y0} @REFERENCE_SPEED {OM} } }\n"
      << kAirfoil
      << "@ROTOR_DEFINITION { @ROTOR_NAME {PROP} { @BLADE {B1} @BLADE {B2} @HUB_NODE {H} @AXIS {1, 0, 0} @RADIUS {1.0} "
      << "@ROOT_RADIUS {0.2} @AIR_DENSITY {1.0} @SPEED_OF_SOUND {330} @AIR_VELOCITY {-20, 0, 0} @INFLOW {UNIFORM} "
      << "@AIRFOIL_NAME {AF} @NUMBER_OF_STATIONS {8} @CHORD {0.2, 0.12, 1.0, 0.08} @TWIST {0.2, 0.5, 1.0, 0.1} "
      << (joints ? "@PITCH {Y0}" : "@PITCH_GOVERNOR {GOV}") << " } }\n"
      << "@INITIAL_MOTION_DEFINITION { @INITIAL_MOTION_NAME {SPIN} { @OBJECTS {HUB, B1, B2} @ANGULAR_VELOCITY {OM, 0, "
         "0} } }\n"
      << "@SENSOR_DEFINITION {\n"
      << "  @SENSOR_NAME {PROP} { @SENSOR_TYPE {ROTOR} @OBJECT_NAME {PROP} @COMPONENTS {1, 2, 4} }\n"
      << "  @SENSOR_NAME {GOV} { @SENSOR_TYPE {GOVERNOR} @OBJECT_NAME {GOV} @COMPONENTS {5} }\n";
    if (joints) s << "  @SENSOR_NAME {ANG} { @SENSOR_TYPE {JOINT_ANGLE} @OBJECT_NAME {P1} }\n";
    s << "}\n@ANALYSIS_DEFINITION { @ANALYSIS_NAME {RUN} { @ANALYSIS_TYPE {TIME} @TIME_STEP {2e-4} @FINAL_TIME {0.1} "
      << "@OUTPUT_EVERY {5} } }\n";
    return s.str();
}

static void case_joint() {
    std::printf("revolute joint driven by a governor\n");
    {
        deck::BuiltModel b = deck::build_model(parse(joint_deck("", "", 0.3)));
        b.m.time = 0.123;
        below("Jacobian of the model with a governor-driven joint against central differences, relative",
              jacobian_error(b.m, 7), 1e-6);
        check("the driven joint has 6 constraints and reads the output state of its governor",
              b.m.joints[0].nc == 6 && b.m.joints[0].gov_dof == b.m.governors[0].dof + b.m.governors[0].core.P.iY);
    }
    {
        Rec r;
        run(joint_deck("", "", 0.3), r);
        const double Y1 = 0.6, tau = 0.05, J = 0.03 + 2.0 * (0.1 * 0.1 + 0.05 * 0.05), af = 1.0 / 1.6, dt = 1e-3;
        double dgov = 0.0, dana = 0.0, dtq = 0.0;
        const int ia = r.col("ANG.angle"), ig = r.col("GOV.output"), im = r.col("REA.M3");
        for (const Rec::Pt& p : r.pts) {
            dgov = std::max(dgov, std::fabs(p.v[ia] - p.v[ig]));
            dana = std::max(dana, std::fabs(p.v[ia] - Y1 * (1.0 - std::exp(-p.t / tau))));
            if (p.t > 0.0) {  // drive torque J phi'' at the generalized-alpha point of the step
                const double ta = p.t - (1.0 - af) * dt, tq = -J * Y1 / (tau * tau) * std::exp(-ta / tau);
                dtq = std::max(dtq, std::fabs(p.v[im] - tq) / std::fabs(tq));
            }
        }
        check("the joint turns by " + num(r.last("ANG.angle")) + " rad in 0.3 s", r.last("ANG.angle") > 0.59);
        below("joint angle against the governor output at every output point [rad]", dgov, 1e-12);
        below("joint angle against the actuator response Y1 (1 - exp(-t / tau)) [rad]", dana, 2e-5);
        below("drive torque against J phi'' at the generalized-alpha point, relative", dtq, 2e-3);
    }
    {
        Rec r;
        run(joint_deck("@LIMITS {-1, 0.4} @LIMITS_ON {OUTPUT}", "", 0.3), r);
        below("output limit of the governor: final joint angle against the limit of 0.4 rad",
              r.last("ANG.angle") - 0.4, 1e-12);
    }
    {
        Rec r;
        run(joint_deck("", "@PRESCRIBED_ROTATION {0.2 * ramp(t, 0, 0.05)}", 0.3), r);
        below("prescribed rotation and governor: final joint angle against 0.2 rad plus the governor output",
              r.last("ANG.angle") - 0.2 - r.last("GOV.output"), 1e-12);
    }
    check("a governor on a clamp is refused",
          error_of("@NODE_DEFINITION { @NODE_NAME {N} { @POSITION {0, 0, 0} } }\n"
                   "@JOINT_DEFINITION { @JOINT_NAME {J} { @JOINT_TYPE {CLAMP} @NODES {GROUND, N} @ROTATION_GOVERNOR "
                   "{G} } }\n")
                  .find("unknown keyword @ROTATION_GOVERNOR") != std::string::npos);
    {
        std::string d = joint_deck("", "", 0.3);
        const size_t at = d.find("@ROTATION_GOVERNOR {GOV}");
        d.replace(at, 24, "@ROTATION_GOVERNOR {NONE}");
        check("an undefined governor of a joint is named",
              error_of(d).find("no governor named 'NONE'") != std::string::npos);
    }
    // propeller: pitch applied to the aerodynamic sections against blades turning on pitch joints
    {
        Rec a, b;
        run(prop_deck(false), a);
        run(prop_deck(true), b);
        double dT = 0.0, dQ = 0.0, dth = 0.0, Tmax = 0.0, Qmax = 0.0;
        const int iT = a.col("PROP.thrust"), iQ = a.col("PROP.torque"), jT = b.col("PROP.thrust"),
            jQ = b.col("PROP.torque");
        const int jg = b.col("GOV.output"), ja = b.col("ANG.angle");
        for (size_t i = 0; i < a.pts.size(); ++i) {
            if (a.pts[i].t < 0.01) continue;  // after the start of the two models
            dT = std::max(dT, std::fabs(a.pts[i].v[iT] - b.pts[i].v[jT]));
            dQ = std::max(dQ, std::fabs(a.pts[i].v[iQ] - b.pts[i].v[jQ]));
            Tmax = std::max(Tmax, std::fabs(a.pts[i].v[iT]));
            Qmax = std::max(Qmax, std::fabs(a.pts[i].v[iQ]));
            dth = std::max(dth, std::fabs(b.pts[i].v[ja] - (b.pts[i].v[jg] - 0.1)));
        }
        std::printf("    thrust from %.2f to %.2f N, torque to %.2f N m while the pitch rises from 0.1 to %.4f rad\n",
                    a.pts[10].v[iT], a.last("PROP.thrust"), a.last("PROP.torque"), a.last("GOV.output"));
        check("propeller: the thrust changes by more than a third as the pitch rises",
              std::fabs(a.last("PROP.thrust") - a.pts[10].v[iT]) > 0.33 * std::fabs(a.pts[10].v[iT]));
        below("propeller: pitch joint angle against the governor output minus the built pitch [rad]", dth, 1e-12);
        below("propeller: thrust of the two pitch models, largest difference relative to the largest thrust",
              dT / Tmax, 2e-3);
        below("propeller: torque of the two pitch models, largest difference relative to the largest torque",
              dQ / Qmax, 2e-3);
    }
}

// ------------------------------------------------------------------------------------------------- wake loading
// two-blade propeller in axial flow, solved as a steady state in a frame that turns with it; blades at an angle to
// the coordinate axes, with two elements per station
static std::string wake_deck(const std::string& loading, int modes = 0) {
    std::ostringstream s;
    s << "@PARAMETERS { @OM {100} @C {cos(0.7)} @S {sin(0.7)} }\n"
      << "@ENVIRONMENT { @FRAME_ANGULAR_VELOCITY {OM, 0, 0} }\n"
      << "@SECTION_DEFINITION { @SECTION_NAME {S} { @AXIAL_STIFFNESS {1e9} @SHEAR_STIFFNESS {1e9, 1e9} "
      << "@TORSIONAL_STIFFNESS {1e7} @BENDING_STIFFNESS {1e7, 1e7} @MASS_PER_LENGTH {1.0} "
      << "@MASS_MOMENTS_OF_INERTIA {1e-4, 1e-4} } }\n"
      << "@NODE_DEFINITION {\n"
      << "  @NODE_NAME {R1} { @POSITION {0, 0.2 * C, 0.2 * S} } @NODE_NAME {T1} { @POSITION {0, C, S} }\n"
      << "  @NODE_NAME {R2} { @POSITION {0, -0.2 * C, -0.2 * S} } @NODE_NAME {T2} { @POSITION {0, -C, -S} }\n}\n"
      << "@BEAM_DEFINITION {\n"
      << "  @BEAM_NAME {B1} { @NODES {R1, T1} @NUMBER_OF_ELEMENTS {16} @SECTION_NAME {S} @ORIENTATION {0, -S, C} }\n"
      << "  @BEAM_NAME {B2} { @NODES {R2, T2} @NUMBER_OF_ELEMENTS {16} @SECTION_NAME {S} @ORIENTATION {0, S, -C} }\n}\n"
      << "@JOINT_DEFINITION {\n"
      << "  @JOINT_NAME {P1} { @JOINT_TYPE {CLAMP} @NODES {GROUND, R1} }\n"
      << "  @JOINT_NAME {P2} { @JOINT_TYPE {CLAMP} @NODES {GROUND, R2} }\n}\n"
      << kAirfoil
      << "@ROTOR_DEFINITION { @ROTOR_NAME {PROP} { @BLADE {B1} @BLADE {B2} @AXIS {1, 0, 0} @RADIUS {1.0} "
      << "@ROOT_RADIUS {0.2} @AIR_DENSITY {1.0} @SPEED_OF_SOUND {330} @AIR_VELOCITY {-20, 0, 0} "
      << "@INFLOW {" << (modes < 0 ? "UNIFORM" : "PETERS_HE") << "} ";
    if (modes >= 0) s << "@NUMBER_OF_MODES {" << modes << "} ";
    s << loading << " @AIRFOIL_NAME {AF} @NUMBER_OF_STATIONS {8} @CHORD {0.2, 0.12, 1.0, 0.08} "
      << "@TWIST {0.2, 0.5, 1.0, 0.1} @PITCH {0.25} } }\n"
      << "@SENSOR_DEFINITION {\n"
      << "  @SENSOR_NAME {PROP} { @SENSOR_TYPE {ROTOR} @OBJECT_NAME {PROP} }\n";
    for (int b = 1; b <= 2; ++b)
        for (int k = 1; k <= 8; ++k)
            s << "  @SENSOR_NAME {B" << b << "S" << k
                << "} { @SENSOR_TYPE {ROTOR_STATION} @OBJECT_NAME {PROP} @STATION {" << k
              << "} @BLADE {" << b << "} }\n";
    s << "}\n@ANALYSIS_DEFINITION { @ANALYSIS_NAME {ST} { @ANALYSIS_TYPE {STATIC} @LOAD_STEPS {4} } }\n";
    return s.str();
}

static void case_wake_loading() {
    std::printf("loading of the Peters-He wake\n");
    const double rho = 1.0, R = 1.0, V = 20.0, as = 330.0, w = 0.1, kPi = 3.14159265358979323846;
    // stations on element nodes belong to the inboard element on every blade
    {
        const deck::BuiltModel b = deck::build_model(parse(wake_deck("")));
        bool inboard = b.m.rotors.size() == 1 && b.m.rotors[0].points.size() == 16;
        for (const AeroPoint& q : b.m.rotors[0].points) inboard = inboard && std::fabs(q.xi - 1.0) < 1e-9;
        check("rotor stations on element nodes: all on the inboard element, on both blades", inboard);
    }
    double thrust[2] = {0.0, 0.0}, inflow[2] = {0.0, 0.0};
    for (int pass = 0; pass < 2; ++pass) {
        Rec r;
        run(wake_deck(pass == 0 ? "" : "@WAKE_LOADING {SECTION_NORMAL_FORCE}"), r);
        // loading from the station outputs: thrust and force normal to the chord, per unit length
        double T = 0.0, N = 0.0, blades = 0.0;
        for (int b = 1; b <= 2; ++b)
            for (int k = 1; k <= 8; ++k) {
                const std::string s = "B" + std::to_string(b) + "S" + std::to_string(k) + ".";
                const double W = r.last(s + "mach") * as, al = r.last(s + "alpha");
                const double c = 0.12 + (0.08 - 0.12) * (k - 0.5) / 8.0;  // chord at the station radius of the deck
                T += w * r.last(s + "dT");
                N += w * 0.5 * rho * W * W * c * (r.last(s + "cl") * std::cos(al) + r.last(s + "cd") * std::sin(al));
                blades = std::max(blades, std::fabs(r.last(s + "dT") - r.last("B1S" + std::to_string(k) + ".dT")));
            }
        const double v = r.last("PROP.inflow"), load = pass == 0 ? T : N;
        const std::string tag = pass == 0 ? "thrust loading" : "normal-force loading";
        std::printf("    %s: thrust %.3f N, sum of the normal forces %.3f N, induced velocity %.4f m/s\n", tag.c_str(),
                    r.last("PROP.thrust"), N, v);
        below(tag + ": sum of the station thrust against the rotor thrust, relative", T / r.last("PROP.thrust") - 1.0,
              1e-12);
        below(tag + ": v (V + v) against (9/8) of the loading over 2 rho pi R^2, relative",
              v * (V + v) / (1.125 * load / (2.0 * rho * kPi * R * R)) - 1.0, 1e-8);
        below(tag + ": station thrust of the two blades, largest difference [N/m]", blades, 1e-8);
        thrust[pass] = r.last("PROP.thrust");
        inflow[pass] = v;
        if (pass == 1) check("the normal forces exceed the thrust by more than 5 percent", N > 1.05 * T);
    }
    check("the normal-force loading raises the induced velocity by more than 5 percent (" + num(inflow[1]) +
              " against " + num(inflow[0]) + " m/s)",
          inflow[1] > 1.05 * inflow[0]);
    check("the normal-force loading lowers the thrust (" + num(thrust[1]) + " against " + num(thrust[0]) + " N)",
          thrust[1] < thrust[0]);
    check("@WAKE_LOADING without the Peters-He wake is refused",
          error_of(wake_deck("@WAKE_LOADING {SECTION_NORMAL_FORCE}", -1)).find("only with @INFLOW {PETERS_HE}") !=
              std::string::npos);
}

// ------------------------------------------------------------------------------------------------- trim
static std::string aircraft_deck(const std::string& tail, const std::string& wing_options = std::string()) {
    std::ostringstream s;
    s << "@PARAMETERS { @V {50} @ALPHA {0.02} @ELEV {0} @RHO {1.1} @A {330} @G {9.81} }\n"
      << "@ENVIRONMENT { @GRAVITY {-G * sin(ALPHA), 0, G * cos(ALPHA)} @FRAME_VELOCITY {V * cos(ALPHA), 0, V * "
         "sin(ALPHA)} }\n"
      << "@SECTION_DEFINITION { @SECTION_NAME {S} { @AXIAL_STIFFNESS {1e12} @SHEAR_STIFFNESS {1e12, 1e12} "
      << "@TORSIONAL_STIFFNESS {1e12} @BENDING_STIFFNESS {1e12, 1e12} @MASS_PER_LENGTH {0.5} "
      << "@MASS_MOMENTS_OF_INERTIA {1e-3, 1e-3} } }\n"
      << "@NODE_DEFINITION {\n"
      << "  @NODE_NAME {CG} { @POSITION {0, 0, 0} }\n"
      << "  @NODE_NAME {WR} { @POSITION {0.15, 0, -0.2} } @NODE_NAME {WTR} { @POSITION {0.15, 4, -0.2} } "
      << "@NODE_NAME {WTL} { @POSITION {0.15, -4, -0.2} }\n"
      << "  @NODE_NAME {TR} { @POSITION {-4, 0, -0.1} } @NODE_NAME {TTR} { @POSITION {-4, 1.5, -0.1} } "
      << "@NODE_NAME {TTL} { @POSITION {-4, -1.5, -0.1} }\n}\n"
      << "@BEAM_DEFINITION {\n"
      << "  @BEAM_NAME {RW} { @NODES {WR, WTR} @NUMBER_OF_ELEMENTS {4} @SECTION_NAME {S} @ORIENTATION {1, 0, 0} }\n"
      << "  @BEAM_NAME {LW} { @NODES {WTL, WR} @NUMBER_OF_ELEMENTS {4} @SECTION_NAME {S} @ORIENTATION {1, 0, 0} }\n"
      << "  @BEAM_NAME {RT} { @NODES {TR, TTR} @NUMBER_OF_ELEMENTS {2} @SECTION_NAME {S} @ORIENTATION {1, 0, 0} }\n"
      << "  @BEAM_NAME {LT} { @NODES {TTL, TR} @NUMBER_OF_ELEMENTS {2} @SECTION_NAME {S} @ORIENTATION {1, 0, 0} }\n}\n"
      << "@RIGID_BODY_DEFINITION { @RIGID_BODY_NAME {FUS} { @NODE_NAME {CG} @MASS {150} @INERTIA {50, 200, 220} } }\n"
      << "@JOINT_DEFINITION {\n"
      << "  @JOINT_NAME {HOLD} { @JOINT_TYPE {CLAMP} @NODES {GROUND, CG} }\n"
      << "  @JOINT_NAME {JW} { @JOINT_TYPE {CLAMP} @NODES {CG, WR} }\n"
      << "  @JOINT_NAME {JT} { @JOINT_TYPE {CLAMP} @NODES {CG, TR} }\n}\n"
      << kAirfoil
      << "@WING_DEFINITION {\n";
    const std::string common =
        "@AIR_DENSITY {RHO} @SPEED_OF_SOUND {A} @AIRFOIL_NAME {AF} @REFERENCE_POINT {0, 0, 0}" + wing_options;
    s << "  @WING_NAME {RW} { @BEAMS {RW} " << common
        << " @NUMBER_OF_STATIONS {8} @CHORD {0, 0.6, 1, 0.6} @PITCH {2 * DEG} }\n"
      << "  @WING_NAME {LW} { @BEAMS {LW} " << common
          << " @NUMBER_OF_STATIONS {8} @CHORD {0, 0.6, 1, 0.6} @PITCH {2 * DEG} }\n"
      << "  @WING_NAME {RT} { @BEAMS {RT} " << common
          << " @NUMBER_OF_STATIONS {4} @CHORD {0, 0.4, 1, 0.4} @PITCH {ELEV} }\n"
      << "  @WING_NAME {LT} { @BEAMS {LT} " << common
          << " @NUMBER_OF_STATIONS {4} @CHORD {0, 0.4, 1, 0.4} @PITCH {ELEV} }\n}\n"
      << "@SENSOR_DEFINITION { @SENSOR_NAME {HOLD} { @SENSOR_TYPE {REACTION} @OBJECT_NAME {HOLD} } }\n"
      << "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {ST} { @ANALYSIS_TYPE {STATIC} @RELATIVE_TOLERANCE {1e-13} } }\n"
      << tail;
    return s.str();
}

// vertical force and pitching moment about the center of gravity of the rigid aircraft of aircraft_deck
static Eigen::Vector2d aircraft_loads(const AirfoilTable& A, double V, double al, double el) {
    const double rho = 1.1, as = 330.0, g = 9.81;
    const Vec3 vb(V * std::cos(al), 0.0, V * std::sin(al)), gv(-g * std::sin(al), 0.0, g * std::cos(al));
    const Vec3 e2(1.0, 0.0, 0.0), z = Vec3::Zero(), wr(0.15, 0.0, -0.2), tr(-4.0, 0.0, -0.1);
    const Strip a = strip_sum(A, wr, Vec3(0.15, 4, -0.2), e2, 8, 0.6, 0.6, 2 * kDeg, 2 * kDeg, 0.0, rho, as, vb, z, z);
    const Strip b = strip_sum(A, Vec3(0.15, -4, -0.2), wr, e2, 8, 0.6, 0.6, 2 * kDeg, 2 * kDeg, 0.0, rho, as, vb, z, z);
    const Strip c = strip_sum(A, tr, Vec3(-4, 1.5, -0.1), e2, 4, 0.4, 0.4, el, el, 0.0, rho, as, vb, z, z);
    const Strip d = strip_sum(A, Vec3(-4, -1.5, -0.1), tr, e2, 4, 0.4, 0.4, el, el, 0.0, rho, as, vb, z, z);
    // weights: fuselage at the center of gravity, the wing beams (8 m) and the tail beams (3 m) at their middles
    Vec3 F = a.F + b.F + c.F + d.F + (150.0 + 0.5 * 8.0 + 0.5 * 3.0) * gv;
    Vec3 M = a.M + b.M + c.M + d.M + wr.cross(0.5 * 8.0 * gv) + tr.cross(0.5 * 3.0 * gv);
    return Eigen::Vector2d(F[2], M[1]);
}

static Eigen::Vector2d aircraft_trim(const AirfoilTable& A, double V) {
    Eigen::Vector2d x(0.02, 0.0);
    for (int it = 0; it < 50; ++it) {
        const Eigen::Vector2d r = aircraft_loads(A, V, x[0], x[1]);
        Eigen::Matrix2d J;
        const double h = 1e-7;
        J.col(0) = (aircraft_loads(A, V, x[0] + h, x[1]) - aircraft_loads(A, V, x[0] - h, x[1])) / (2 * h);
        J.col(1) = (aircraft_loads(A, V, x[0], x[1] + h) - aircraft_loads(A, V, x[0], x[1] - h)) / (2 * h);
        const Eigen::Vector2d dx = J.fullPivLu().solve(-r);
        x += dx;
        if (dx.norm() < 1e-13) break;
    }
    return x;
}

static void case_trim() {
    std::printf("trim\n");
    const AirfoilTable A = read_c81(g_decks + "/../data/mq9_prop_v2/c81/naca16_312.c81");
    const std::string trim = "@TRIM { @PARAMETERS {ALPHA, ELEV} @STEPS {0.5 * DEG, 0.5 * DEG} @ANALYSIS_NAME {ST} "
                             "@SENSOR_VALUES {HOLD.F3, HOLD.M2} @TOLERANCES {1e-4, 1e-4} }\n";
    {
        Rec r0;
        run(aircraft_deck(""), r0);
        const Eigen::Vector2d l0 = aircraft_loads(A, 50.0, 0.02, 0.0);
        below("untrimmed aircraft: support force and moment plus the strip sums and weights, relative to the weight",
              std::max(std::fabs(r0.last("HOLD.F3") + l0[0]), std::fabs(r0.last("HOLD.M2") + l0[1])) / (155.5 * 9.81),
              1e-7);
        const Eigen::Vector2d x = aircraft_trim(A, 50.0);
        Rec r;
        const deck::RunSummary sum = run(aircraft_deck(trim), r);
        std::printf("    trim at 50 m/s: angle of attack %.6f deg, tail incidence %.6f deg in %d iterations and %d "
                    "runs\n",
                    sum.trim_params[0] / kDeg, sum.trim_params[1] / kDeg, sum.trim_iterations, sum.trim_runs);
        check("the trim changes the angle of attack and the tail incidence by more than 0.5 deg",
              std::fabs(sum.trim_params[0] - 0.02) > 0.5 * kDeg && std::fabs(sum.trim_params[1]) > 0.5 * kDeg);
        below("trimmed angle of attack against the Newton solution of the strip sums [rad]", sum.trim_params[0] - x[0],
              1e-7);
        below("trimmed tail incidence against the Newton solution of the strip sums [rad]", sum.trim_params[1] - x[1],
              1e-7);
        below("support force of the trimmed state [N]", r.last("HOLD.F3"), 1e-4);
        below("support moment of the trimmed state [N m]", r.last("HOLD.M2"), 1e-4);
        check("runs of the trim: one start, two for the sensitivities, then one per iteration",
              sum.trim_runs == 3 + sum.trim_iterations && sum.trim_iterations >= 1 && sum.trim_iterations <= 8);
    }
    {
        // parameter study over the speed: the trim of each value in trim.csv
        const std::string out = "build/tmp/t_airframe_trim";
        Rec r;
        run(aircraft_deck(trim + "@PARAMETER_STUDY { @PARAMETER {V} @VALUES {45, 55} }\n"), r, {}, out);
        std::ifstream f(out + "/trim.csv");
        std::string line, header;
        std::getline(f, header);
        std::map<double, std::vector<double>> lastrow;
        while (std::getline(f, line)) {
            std::vector<double> v;
            std::stringstream ss(line);
            std::string cell;
            while (std::getline(ss, cell, ',')) v.push_back(std::atof(cell.c_str()));
            if (v.size() == 7) lastrow[v[0]] = v;
        }
        check("trim.csv of the study has the columns V, iteration, ALPHA, ELEV, HOLD.F3, HOLD.M2, error_ratio",
              header == "V,iteration,ALPHA,ELEV,HOLD.F3,HOLD.M2,error_ratio" && lastrow.size() == 2);
        double worst = 0.0;
        for (const auto& kv : lastrow) {
            const Eigen::Vector2d x = aircraft_trim(A, kv.first);
            worst = std::max({worst, std::fabs(kv.second[2] - x[0]), std::fabs(kv.second[3] - x[1])});
            std::printf("    V = %.0f m/s: angle of attack %.6f deg, tail incidence %.6f deg after %.0f iterations\n",
                        kv.first, kv.second[2] / kDeg, kv.second[3] / kDeg, kv.second[1]);
        }
        below("study: trimmed parameters of both speeds against the Newton solutions [rad]", worst, 1e-7);
        // the result file of the analysis holds one row per speed, each of the trimmed state
        std::ifstream g(out + "/ST.csv");
        int rows = 0;
        double fmax = 0.0;
        std::getline(g, line);
        while (std::getline(g, line)) {
            std::vector<double> v;
            std::stringstream ss(line);
            std::string cell;
            while (std::getline(ss, cell, ',')) v.push_back(std::atof(cell.c_str()));
            if (v.size() == 8) fmax = std::max({fmax, std::fabs(v[4]), std::fabs(v[6])});
            ++rows;
        }
        check("study: the result file has one row per speed with the trimmed support loads (largest " + num(fmax) + ")",
              rows == 2 && fmax < 1e-4);
    }
    // mean of a periodic response: mass on a spring and damper under the force F0 (1 + 0.5 sin(w t)); the mean
    // deflection over whole periods is F0 / k
    {
        const std::string d =
            "@PARAMETERS { @F0 {10} @W {2 * PI * 5} }\n"
            "@NODE_DEFINITION { @NODE_NAME {N} { @POSITION {0, 0, 0} } }\n"
            "@RIGID_BODY_DEFINITION { @RIGID_BODY_NAME {RB} { @NODE_NAME {N} @MASS {1} @INERTIA {0.01, 0.01, 0.01} } "
            "}\n"
            "@SPRING_DEFINITION { @SPRING_NAME {SP} { @NODES {GROUND, N} @STIFFNESS {4000, 4000, 4000, 10, 10, 10} "
            "@DAMPING {40, 40, 40, 0.1, 0.1, 0.1} } }\n"
            "@NODE_LOAD_DEFINITION { @NODE_LOAD_NAME {L} { @NODE_NAME {N} @FORCE {F0, 0, 0} } }\n"
            "@SENSOR_DEFINITION { @SENSOR_NAME {SP} { @SENSOR_TYPE {DEFORMATION} @OBJECT_NAME {SP} @COMPONENTS {1} } "
            "}\n"
            "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {RUN} { @ANALYSIS_TYPE {TIME} @TIME_STEP {2e-3} @FINAL_TIME {3} "
            "@LOAD_FACTOR {1 + 0.5 * sin(W * t)} } }\n";
        const std::string trim1 = "@TRIM { @PARAMETERS {F0} @STEPS {1} @ANALYSIS_NAME {RUN} @SENSOR_VALUES {SP.d1} "
                                  "@TARGETS {0.02} @TOLERANCES {1e-10} @AVERAGING_TIME {1.0} }\n";
        Rec r;
        const deck::RunSummary sum = run(d + trim1, r);
        below("periodic response: trimmed force against k times the target deflection (80 N), relative",
              (sum.trim_params[0] - 80.0) / 80.0, 1e-8);
        // mean of the last second of the last run, computed here: 500 output points after t = 2 s
        double mean = 0.0, lo = 1e9, hi = -1e9;
        int count = 0;
        const size_t per_run = 1501;
        for (size_t i = r.pts.size() - per_run; i < r.pts.size(); ++i)
            if (r.pts[i].t > 2.0 + 1e-3) {
                mean += r.pts[i].v[0];
                lo = std::min(lo, r.pts[i].v[0]);
                hi = std::max(hi, r.pts[i].v[0]);
                ++count;
            }
        mean /= count;
        check("periodic response: " + std::to_string(count) + " output points in the averaging time of 5 periods; the "
              "deflection swings by " + num((hi - lo) / mean) + " of its mean", count == 500 && (hi - lo) > 0.3 * mean);
        below("periodic response: mean of the trim against the mean of the recorded points, relative",
              (sum.trim_values[0] - mean) / mean, 1e-13);
        check("periodic response: 3 runs (start, sensitivity, one iteration of a linear system)",
              sum.trim_runs == 3 && sum.trim_iterations == 1);
        // a parameter without effect
        const std::string e = error_of("@PARAMETERS { @F0 {10} @W {2 * PI * 5} @Q {1} }\n" +
                                       d.substr(d.find("@NODE_DEFINITION")) +
                                       "@TRIM { @PARAMETERS {Q} @STEPS {1} @ANALYSIS_NAME {RUN} @SENSOR_VALUES {SP.d1} "
                                       "@TARGETS {0.02} @TOLERANCES {1e-10} @AVERAGING_TIME {1.0} }\n");
        check("a trim parameter without effect is reported as singular sensitivities",
              e.find("singular") != std::string::npos);
        // selected analyses (RunOptions::analyses): the analysis of the trim must be among those that run
        const std::string key = "@ANALYSIS_DEFINITION { ";
        std::string two = d;
        two.insert(two.find(key) + key.size(), "@ANALYSIS_NAME {REST} { @ANALYSIS_TYPE {STATIC} } ");
        std::string refused;
        double force[2] = {0.0, 0.0};
        for (int k = 0; k < 3; ++k) {
            deck::RunOptions opt;
            opt.verbose = false;
            if (k == 1) opt.analyses = {"RUN"};
            if (k == 2) opt.analyses = {"REST"};
            Rec r2;
            try {
                const deck::RunSummary s2 = deck::run_blocks(parse(two + trim1), "t_airframe", opt, &r2);
                if (k < 2) force[k] = s2.trim_params[0];
            } catch (const std::exception& ex) {
                refused = ex.what();
            }
        }
        std::printf("   %s\n", refused.c_str());
        check("selected analyses: the trim on a selected analysis gives the force of the run of all analyses bit for "
              "bit; a selection without the analysis of the trim is refused",
              force[0] == force[1] && std::fabs(force[0] - 80.0) < 1e-6 &&
                  refused.find("@TRIM: analysis 'RUN' is not among the analyses selected") != std::string::npos);
    }
    check("a trim on a sensor value that does not exist is refused",
          error_of(aircraft_deck("@TRIM { @PARAMETERS {ALPHA, ELEV} @STEPS {0.01, 0.01} @ANALYSIS_NAME {ST} "
                                 "@SENSOR_VALUES {HOLD.F3, HOLD.M9} @TOLERANCES {1, 1} }\n"))
                  .find("no sensor value named 'HOLD.M9'") != std::string::npos);
}

// ------------------------------------------------------------------------------------------------- threads of a trim
// a run without an observer: its files by name, its summary as text and the error that stopped it. The log is taken
// without the lines on wall times and threads.
struct Outcome {
    std::map<std::string, std::string> files;
    std::string summary, error;
    double seconds = 0.0;
    int runs = 0;
    bool operator==(const Outcome& o) const {
        return files == o.files && summary == o.summary && error == o.error;
    }
};
static Outcome outcome(const std::string& text, int threads) {
    namespace fs = std::filesystem;
    const fs::path out = "build/tmp/t_airframe_threads";
    fs::remove_all(out);
    Outcome r;
    deck::RunOptions opt;
    opt.verbose = false;
    opt.outdir = out.string();
    opt.threads = threads;
    const auto t0 = std::chrono::steady_clock::now();
    try {
        const deck::RunSummary s = deck::run_blocks(parse(text), "t_airframe", opt);
        std::ostringstream o;
        o.precision(17);
        o << s.analyses << " " << s.time_steps << " " << s.newton_max << " " << s.at_floor << " " << s.newton_mean
          << " " << s.trim_iterations << " " << s.trim_runs;
        for (double x : s.trim_params) o << " " << x;
        for (double x : s.trim_values) o << " " << x;
        r.summary = o.str();
        r.runs = s.trim_runs;
    } catch (const std::exception& e) {
        r.error = e.what();
    }
    r.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    if (!fs::exists(out)) return r;  // the deck was refused
    for (const fs::directory_entry& f : fs::directory_iterator(out)) {
        std::ifstream in(f.path());
        std::string line, all;
        while (std::getline(in, line)) {
            bool skip = false;
            for (const char* w : {"wall time", "finished:", "Jacobian assembly on", "at the same time"})
                skip = skip || line.find(w) != std::string::npos;
            if (!skip) all += line + "\n";
        }
        r.files[f.path().filename().string()] = all;
    }
    return r;
}

// mass on a spring and damper under a force that varies about its mean value F0
static std::string swinging_mass(const std::string& parameters, const std::string& trim) {
    return "@PARAMETERS { @F0 {10} @W {2 * PI * 5} @M {1} @DT {2e-3} @T_END {3} " + parameters + " }\n"
           "@NODE_DEFINITION { @NODE_NAME {N} { @POSITION {0, 0, 0} } }\n"
           "@RIGID_BODY_DEFINITION { @RIGID_BODY_NAME {RB} { @NODE_NAME {N} @MASS {M} @INERTIA {0.01, 0.01, 0.01} } }\n"
           "@SPRING_DEFINITION { @SPRING_NAME {SP} { @NODES {GROUND, N} @STIFFNESS {4000, 4000, 4000, 10, 10, 10} "
           "@DAMPING {40, 40, 40, 0.1, 0.1, 0.1} } }\n"
           "@NODE_LOAD_DEFINITION { @NODE_LOAD_NAME {L} { @NODE_NAME {N} @FORCE {F0, 0, 0} } }\n"
           "@SENSOR_DEFINITION { @SENSOR_NAME {SP} { @SENSOR_TYPE {DEFORMATION} @OBJECT_NAME {SP} "
           "@COMPONENTS {1, 2} } }\n"
           "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {RUN} { @ANALYSIS_TYPE {TIME} @TIME_STEP {DT} @FINAL_TIME {T_END} "
           "@LOAD_FACTOR {1 + 0.5 * sin(W * t)} } }\n"
           "@TRIM { @ANALYSIS_NAME {RUN} @AVERAGING_TIME {1.0} " + trim + " }\n";
}

static void case_trim_threads() {
    std::printf("threads of a trim\n");
    const std::string two = "@TRIM { @PARAMETERS {ALPHA, ELEV} @STEPS {0.5 * DEG, 0.5 * DEG} @ANALYSIS_NAME {ST} "
                            "@SENSOR_VALUES {HOLD.F3, HOLD.M2} @TOLERANCES {1e-4, 1e-4} }\n";
    const std::string study = "@PARAMETER_STUDY { @PARAMETER {V} @VALUES {45, 55} }\n";
    const std::string wakes = " @INFLOW {FREE_WAKE} @WAKE_GEOMETRY {RIGID} @WAKE_STEPS {20}";
    struct Case {
        const char* what;
        std::string deck;
        std::vector<int> threads;
    };
    const Case cases[] = {
        {"static trim in two parameters", aircraft_deck(two), {2, 3, 4}},
        {"the same in a parameter study", aircraft_deck(two + study), {3}},
        {"static trim with vortex wakes", aircraft_deck(two, wakes), {2, 7}},
        {"trim of the mean of a periodic response",
         swinging_mass("", "@PARAMETERS {F0} @STEPS {1} @SENSOR_VALUES {SP.d1} @TARGETS {0.02} @TOLERANCES {1e-10}"),
         {2, 8}},
    };
    for (const Case& c : cases) {
        const Outcome one = outcome(c.deck, 1);
        bool same = one.error.empty() && one.runs > 2 && one.files.count("trim.csv") && one.files.count("log.txt");
        std::string list;
        double t = 0.0;
        for (int n : c.threads) {
            const Outcome more = outcome(c.deck, n);
            same = same && more == one;
            list += (list.empty() ? "" : ", ") + std::to_string(n);
            t = more.seconds;
        }
        std::printf("    %s: %d runs, %.2f s with one thread, %.2f s with %d\n", c.what, one.runs, one.seconds, t,
                    c.threads.back());
        check(std::string(c.what) + ": files, log and summary with " + list + " threads as with one", same);
    }
    // errors: that of the first run, of one run for the sensitivities, and of two of them (the first in their order)
    const std::string rest = " @SENSOR_VALUES {SP.d1, SP.d2} @TARGETS {0.02, 0} @TOLERANCES {1e-6, 1e-6}";
    const std::string bad[3] = {swinging_mass("", "@PARAMETERS {F0, DT} @STEPS {1, 1}" + rest),
                                swinging_mass("", "@PARAMETERS {F0, M} @STEPS {1, -2}" + rest),
                                swinging_mass("", "@PARAMETERS {M, DT} @STEPS {-2, -1}" + rest)};
    std::string first = bad[0];
    first.replace(first.find("@T_END {3}"), 10, "@T_END {1e-4}");
    const std::string decks[3] = {first, bad[1], bad[2]};
    const char* expected[3] = {"final time", "mass of a rigid body", "mass of a rigid body"};
    bool same = true;
    for (int k = 0; k < 3; ++k) {
        const Outcome one = outcome(decks[k], 1), more = outcome(decks[k], 3);
        std::printf("    %s\n", more.error.c_str());
        same = same && one == more && one.error.find(expected[k]) != std::string::npos && one.files.count("log.txt");
    }
    check("errors of the first run and of runs for the sensitivities: message, files and log as with one thread", same);
    // targets met by the first run: the other runs, one of which would fail and one would take minutes, are not needed
    const std::string met = "@TARGETS {0.0025, 0} @TOLERANCES {1e-6, 1e-6} @SENSOR_VALUES {SP.d1, SP.d2} ";
    const std::string idle[2] = {swinging_mass("", met + "@PARAMETERS {F0, M} @STEPS {1, -2}"),
                                 swinging_mass("", met + "@PARAMETERS {F0, T_END} @STEPS {1, 1e5}")};
    same = true;
    double longest = 0.0;
    for (const std::string& d : idle) {
        const Outcome one = outcome(d, 1), more = outcome(d, 3);
        same = same && one == more && one.error.empty() && one.runs == 1;
        longest = std::max(longest, more.seconds);
    }
    std::printf("    targets met by the first run: %.2f s\n", longest);
    check("targets met by the first run: one run, and the runs that are not needed end early", same && longest < 10.0);
}

int main(int argc, char** argv) {
    rd::start_process();
    if (argc > 1) g_decks = argv[1];
    case_sections();
    case_wing();
    case_joint();
    case_wake_loading();
    case_trim();
    case_trim_threads();
    std::printf("\n%s (%d checks)\n", all_ok ? "ALL CHECKS PASSED" : "SOME CHECKS FAILED", n_checks);
    return all_ok ? 0 : 1;
}
