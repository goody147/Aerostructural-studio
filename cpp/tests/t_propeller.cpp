// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026 RotorDyn Studio contributors
//
// t_propeller.cpp - propellers built from spanwise tables (@PROPELLER_DEFINITION), operating points that define
// parameters of a multibody deck (@FLIGHT_POINT_, @ENGINE_POINT_, @PROPELLER_POINT_DEFINITION) and the torque against
// time of a rotary load.
//
//   1  the propeller of tests/decks/propeller.rdk, whose blades are single beams of the deck, as one propeller block:
//      steady state, stations and eigenvalues
//   2  the structural twist, the interpolation of the sections, the stations of the elements and the thickness bands
//      against a rotor on beams of the deck with tables, with sections that are coupled in every term
//   3  a left-handed propeller against the right-handed one with the same data: steady state, eigenvalues and the
//      response to a change of the pitch are mirror images; another axis, center and first blade give the same loads
//   4  propeller point: the pitch for a thrust, a torque and a power, checked by the static analysis of the deck; the
//      derived quantities; the points of the mirrored and of the turned propeller; a flight speed of its own
//   5  flight point: the standard atmosphere, the three forms of the airspeed, the values of the propeller deck
//   6  engine point in a multibody deck: an engine that starts at the point against a load with the same torque holds
//      its speed; the point of an engine model of the deck
//   7  pitch against time and governed pitch: the root joints turn the blades by the change of the pitch, and the
//      thrust goes to that of the propeller built at the new pitch; a governor that turns the airfoils only
//   8  propeller on a turning hub in the inertial frame: velocities of the initial motion, and the loads of the steady
//      state in the turning frame
//   9  torque against time of a rotary load: the exact speed of a body with a viscous drag, the sensor, and the twist
//      of a bar in a static analysis with load steps
//  10  induced velocities at the start of a time analysis on a turning hub against the static solution in the turning
//      frame, for each inflow model from still air to the flight speed, also after a static analysis with the propeller
//      at rest; run-up from rest to the steady state; the pitch for a static thrust
//  11  input that is refused
//
// Each comparison prints the difference it measured. The tolerances are about 10 times the differences measured when
// the test was written.
//
//   t_propeller [folder of the tests]   (default tests; run from cpp)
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

#include "core/process.hpp"
#include "deck/builder.hpp"
#include "deck/run.hpp"

using namespace rd;
typedef std::complex<double> cplx;

static bool all_ok = true;
static std::string g_tests = "tests";
static const double kDeg = kPi / 180.0;

static void check(const std::string& what, bool ok) {
    std::printf("  %-110s %s\n", what.c_str(), ok ? "OK" : "FAIL");
    all_ok = all_ok && ok;
}

// ------------------------------------------------------------------------------------------------- texts and results
static std::string read_text(const std::string& path) {
    std::ifstream f(path, std::ios::in | std::ios::binary);
    if (!f) throw std::runtime_error("cannot open " + path);
    std::ostringstream s;
    s << f.rdbuf();
    return s.str();
}
static std::string replaced(std::string s, const std::string& from, const std::string& to) {
    const size_t at = s.find(from);
    if (at == std::string::npos || s.find(from, at + 1) != std::string::npos)
        throw std::runtime_error("text to replace not found once: " + from);
    return s.replace(at, from.size(), to);
}
// block of a deck from its keyword to the brace that closes it
static std::string block_of(const std::string& text, const std::string& key) {
    const size_t at = text.find(key + " {");
    if (at == std::string::npos) throw std::runtime_error("no block " + key);
    int depth = 0;
    for (size_t i = at; i < text.size(); ++i) {
        if (text[i] == '{') ++depth;
        if (text[i] == '}' && --depth == 0) return text.substr(at, i - at + 1) + "\n";
    }
    throw std::runtime_error("block not closed: " + key);
}
static std::string g17(double v) {
    char b[64];
    std::snprintf(b, sizeof b, "%.17g", v);
    return b;
}

typedef std::map<std::string, double> Row;  // sensor values by column name
struct Results : deck::Observer {
    std::map<std::string, std::vector<Row>> rows;    // output points of each analysis
    std::map<std::string, std::vector<cplx>> eig;    // eigenvalues of each modal analysis
    std::map<std::string, double> params;            // quantities of the operating points
    std::vector<std::string> notes;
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
    const Row& last(const std::string& analysis) const { return rows.at(analysis).back(); }
};
static Results run(const std::string& text, const std::map<std::string, double>& values = {},
                   const std::vector<std::string>& analyses = {}) {
    Results r;
    const std::string name = g_tests + "/decks/t_propeller.rdk";  // files of the texts are relative to this folder
    const std::vector<deck::Block> blocks = deck::parse_text(text, name);
    deck::RunOptions opt;
    opt.verbose = false;
    opt.overrides = values;
    opt.analyses = analyses;
    deck::run_blocks(blocks, name, opt, &r);
    const deck::BuiltModel b = deck::build_model(blocks, values);
    for (const auto& p : b.points) r.params[p.first] = p.second;
    r.notes = b.notes;
    return r;
}

// largest difference of the columns that start with prefix, relative to the largest value of their sensor
static double difference(const Row& a, const Row& b, const std::string& prefix) {
    double d = 0.0, big = 0.0;
    int n = 0;
    for (const auto& kv : b)
        if (kv.first.compare(0, prefix.size(), prefix) == 0) {
            big = std::max(big, std::fabs(kv.second));
            d = std::max(d, std::fabs(kv.second - a.at(kv.first)));
            ++n;
        }
    if (!n) throw std::runtime_error("no column " + prefix);
    return big > 0.0 ? d / big : d;
}
// largest distance of the eigenvalues of a from the nearest one of b, relative to its magnitude
static double difference(const std::vector<cplx>& a, const std::vector<cplx>& b) {
    double worst = a.size() == b.size() && !a.empty() ? 0.0 : 1e300;
    for (const cplx& s : a) {
        double best = 1e300;
        for (const cplx& z : b) best = std::min(best, std::abs(z - s) / std::abs(z));
        worst = std::max(worst, best);
    }
    return worst;
}
static double rel(double a, double b) { return std::fabs(a - b) / std::fabs(b); }

// ------------------------------------------------------------------------------------------------- the propeller
static std::string g_deck;  // text of propeller.rdk

static const char* kParameters =
    "@PARAMETERS {\n"
    "    @OMEGA {1591 * RPM} @THETA {38.374 * DEG} @V {122.95934547856881} @RHO {0.5489454393872284}\n"
    "    @A_SOUND {309.66953612520558} @R_TIP {1.4} @R_ROOT {0.21} @L {R_TIP - R_ROOT} @MU {0}\n"
    "}\n";
static const char* kTurningFrame = "@ENVIRONMENT { @FRAME_ANGULAR_VELOCITY {OMEGA, 0, 0} }\n";
static const char* kAir =
    "        @AIR_DENSITY {RHO} @SPEED_OF_SOUND {A_SOUND} @AIR_VELOCITY {-V, 0, 0}\n"
    "        @AIRFOIL_NAME {NACA16} @INFLOW {ANNULUS} @TIP_LOSS {YES} @SWIRL {YES}\n";

// a blade of three sections coupled in every term, with the mass center off the reference axis, a short table of the
// chord, the twist and the thickness ratio against the radius
static const char* kCoupledSections =
    "@SECTION_DEFINITION {\n"
    "    @SECTION_NAME {SA} {\n"
    "        @STIFFNESS_MATRIX {2.4e8, 1e6, 2e6, 2e6, 6e5, 4e6,  1.2e8, 1e6, 4e5, 2e5, 3e5,  8e7, 3e5, 5e5, 1e5,\n"
    "                           1.2e6, 1e5, 2e5,  9e5, 3e5,  6e6} @STRUCTURAL_DAMPING {MU}\n"
    "        @MASS_MATRIX {12, 0, 0, 0, 0.06, -0.18,  12, 0, -0.06, 0, 0,  12, 0.18, 0, 0,\n"
    "                      0.08, 0, 0,  0.012, -0.004,  0.068}\n"
    "    }\n"
    "    @SECTION_NAME {SB} {\n"
    "        @STIFFNESS_MATRIX {1.6e8, 8e5, 1e6, 1e6, 4e5, 3e6,  8e7, 6e5, 3e5, 1e5, 2e5,  5e7, 2e5, 3e5, 8e4,\n"
    "                           6e5, 6e4, 1e5,  4e5, 2e5,  4e6} @STRUCTURAL_DAMPING {MU}\n"
    "        @MASS_MATRIX {9, 0, 0, 0, 0.03, -0.10,  9, 0, -0.03, 0, 0,  9, 0.10, 0, 0,\n"
    "                      0.06, 0, 0,  0.006, -0.002,  0.054}\n"
    "    }\n"
    "    @SECTION_NAME {SC} {\n"
    "        @STIFFNESS_MATRIX {6e7, 3e5, 4e5, 3e5, 1e5, 8e5,  3e7, 2e5, 1e5, 5e4, 8e4,  2e7, 6e4, 1e5, 3e4,\n"
    "                           1.6e5, 2e4, 3e4,  9e4, 5e4,  9e5} @STRUCTURAL_DAMPING {MU}\n"
    "        @MASS_MATRIX {4, 0, 0, 0, 0.01, -0.03,  4, 0, -0.01, 0, 0,  4, 0.03, 0, 0,\n"
    "                      0.012, 0, 0,  0.0012, -0.0004,  0.0108}\n"
    "    }\n"
    "}\n";
static const char* kShape =
    "        @CHORD {R_ROOT, 0.14, R_ROOT + 0.3 * L, 0.24, R_ROOT + 0.7 * L, 0.25, R_TIP, 0.11}\n"
    "        @TWIST {R_ROOT, 30 * DEG, R_ROOT + 0.25 * L, 15 * DEG, R_ROOT + 0.6 * L, 3 * DEG, R_TIP, -7 * DEG}\n";
static const char* kThickness =
    "        @THICKNESS_RATIO {R_ROOT, 20, R_ROOT + 0.25 * L, 13, R_ROOT + 0.6 * L, 9, R_TIP, 6}\n";
static const char* kSteady =
    "@ANALYSIS_DEFINITION {\n"
    "    @ANALYSIS_NAME {STEADY} { @ANALYSIS_TYPE {STATIC} @RELATIVE_TOLERANCE {1e-13} }\n"
    "    @ANALYSIS_NAME {MODES} { @ANALYSIS_TYPE {MODES} @NUMBER_OF_MODES {24} }\n"
    "}\n";
static const char* kSensors =
    "@SENSOR_DEFINITION {\n"
    "    @SENSOR_NAME {PROP} { @SENSOR_TYPE {ROTOR} @OBJECT_NAME {PROP} }\n"
    "    @SENSOR_NAME {TIP} { @SENSOR_TYPE {DISPLACEMENT} @OBJECT_NAME {PROP_B1:4} }\n"
    "}\n";

static std::string airfoil() { return block_of(g_deck, "@AIRFOIL_DEFINITION"); }

// the propeller with the coupled sections; more: further keywords of the block
static std::string coupled_block(const std::string& more, const std::string& axis = "1, 0, 0") {
    return std::string("@PROPELLER_DEFINITION {\n    @PROPELLER_NAME {PROP} {\n") +
           "        @AXIS {" + axis + "} @NUMBER_OF_BLADES {3} @RADIUS {R_TIP} @ROOT_RADIUS {R_ROOT}\n" +
           "        @SECTIONS {R_ROOT, SA, R_ROOT + 0.4 * L, SB, R_TIP, SC}\n" + kShape + more + "    }\n}\n";
}
static std::string coupled(const std::string& more = "        @PITCH {THETA}\n", const char* frame = kTurningFrame) {
    return std::string(kParameters) + frame + kCoupledSections + airfoil() +
           coupled_block(std::string(kAir) + kThickness + more) + kSensors;
}

// ------------------------------------------------------------------------------------------------- 1
static void case_single_beams() {
    std::printf("1. propeller of propeller.rdk as a propeller block, against its blades of single beams\n");
    const Results a = run(g_deck);
    const std::string text = std::string(kParameters) + kTurningFrame + block_of(g_deck, "@SECTION_DEFINITION") +
                             airfoil() + "@PROPELLER_DEFINITION {\n    @PROPELLER_NAME {PROP} {\n"
                             "        @AXIS {1, 0, 0} @NUMBER_OF_BLADES {3} @RADIUS {R_TIP} @ROOT_RADIUS {R_ROOT}\n"
                             "        @SECTIONS {R_ROOT + 0.125 * L, S1, R_ROOT + 0.375 * L, S2,\n"
                             "                   R_ROOT + 0.625 * L, S3, R_ROOT + 0.875 * L, S4}\n"
                             "        @STRUCTURAL_TWIST {NO} @PITCH {THETA}\n" + kAir +
                             block_of(g_deck, "@STATIONS") + block_of(g_deck, "@WEIGHTS") +
                             block_of(g_deck, "@STATION_THICKNESS_RATIOS") + block_of(g_deck, "@CHORD") +
                             block_of(g_deck, "@TWIST") + "    }\n}\n" +
                             replaced(block_of(g_deck, "@SENSOR_DEFINITION"), "B1_N4", "PROP_B1:4") +
                             block_of(g_deck, "@ANALYSIS_DEFINITION");
    const Results b = run(text);
    const Row &ra = a.last("STEADY"), &rb = b.last("STEADY");
    double d = 0.0;
    for (const char* s : {"PROP.", "ST12.", "ST24B3.", "TIP."}) d = std::max(d, difference(rb, ra, s));
    const double e = difference(b.eig.at("MODES"), a.eig.at("MODES"));
    std::printf("   thrust %.6f N, torque %.6f N m; largest difference of the sensors %.1e, of 12 eigenvalues %.1e\n",
                rb.at("PROP.thrust"), rb.at("PROP.torque"), d, e);
    check("the block gives the steady state (1e-10) and the eigenvalues (1e-8) of the deck of single beams",
          d < 1e-10 && e < 1e-8);
}

// ------------------------------------------------------------------------------------------------- 2
static void case_tables() {
    std::printf("2. tables along the blade against a rotor on beams with tables, sections coupled in every term\n");
    std::string beams = "@NODE_DEFINITION {\n", body, blades;
    for (int k = 0; k < 3; ++k) {
        const std::string B = "B" + std::to_string(k + 1), psi = "2 * PI * " + std::to_string(k) + " / 3";
        for (const char* end : {"ROOT", "TIP"})
            beams += "    @NODE_NAME {" + B + end + "} { @POSITION {0, R_" + end + " * cos(" + psi + "), R_" + end +
                     " * sin(" + psi + ")}" + (std::string(end) == "ROOT" ? " @FIXED {YES}" : "") + " }\n";
        body += "    @BEAM_NAME {" + B + "} { @NODES {" + B + "ROOT, " + B + "TIP} @NUMBER_OF_ELEMENTS {4}\n" +
                "        @ORIENTATION {sin(THETA), -cos(THETA) * sin(" + psi + "), cos(THETA) * cos(" + psi + ")}\n" +
                "        @SECTIONS {0, SA, 0.4, SB, 1, SC}\n" +
                "        @TWIST {0, 30 * DEG, 0.25, 15 * DEG, 0.6, 3 * DEG, 1, -7 * DEG} }\n";
        blades += "        @BLADE {" + B + "}\n";
    }
    beams += "}\n@BEAM_DEFINITION {\n" + body + "}\n";
    // 24 stations in 8 equal bands with the thickness ratio of the band centers
    auto thickness = [](double r) {
        const double x[4] = {0.21, 0.21 + 0.25 * 1.19, 0.21 + 0.6 * 1.19, 1.4}, t[4] = {20, 13, 9, 6};
        int i = 0;
        while (i < 2 && r > x[i + 1]) ++i;
        return t[i] + (t[i + 1] - t[i]) * (r - x[i]) / (x[i + 1] - x[i]);
    };
    std::string bands;
    for (int j = 0; j < 24; ++j) {
        const double rs = 0.21 + (j + 0.5) * 1.19 / 24.0, w = 1.19 / 8.0;
        bands += (j ? ", " : "") + g17(thickness(0.21 + (std::floor((rs - 0.21) / w) + 0.5) * w));
    }
    const std::string rotor = "@ROTOR_DEFINITION {\n    @ROTOR_NAME {PROP} {\n" + blades +
                              "        @AXIS {1, 0, 0} @RADIUS {R_TIP} @ROOT_RADIUS {R_ROOT}\n" + kAir + kShape +
                              "        @NUMBER_OF_STATIONS {24} @STATION_THICKNESS_RATIOS {" + bands + "}\n    }\n}\n";
    const std::string head = std::string(kParameters) + kTurningFrame + kCoupledSections + airfoil();
    const Results a = run(head + beams + rotor + replaced(kSensors, "PROP_B1:4", "B1TIP") + kSteady);
    auto block = [&](const std::string& more) {
        return run(head + coupled_block(std::string(kAir) + "        @PITCH {THETA}\n" + more) + kSensors + kSteady);
    };
    const std::string banded = std::string(kThickness) + "        @THICKNESS_BANDS {8}\n";
    const Results b = block(banded + "        @NUMBER_OF_STATIONS {24}\n");
    double d = 0.0;
    for (const char* s : {"PROP.", "TIP."}) d = std::max(d, difference(b.last("STEADY"), a.last("STEADY"), s));
    const double e = difference(b.eig.at("MODES"), a.eig.at("MODES"));
    std::printf("   thrust %.6f N; largest difference of the sensors %.1e, of 24 eigenvalues %.1e\n",
                b.last("STEADY").at("PROP.thrust"), d, e);
    check("sections, structural twist and thickness bands are those of the beams and stations of the deck (1e-10, "
          "eigenvalues 1e-8)", d < 1e-10 && e < 1e-8);
    const Results c = block(banded + "        @NUMBER_OF_STATIONS {24} @STRUCTURAL_TWIST {NO}\n");
    std::printf("   without the structural twist the lowest frequencies are %.2f and %.2f instead of %.2f and %.2f "
                "rad/s\n", std::abs(c.eig.at("MODES")[0]), std::abs(c.eig.at("MODES")[6]),
                std::abs(b.eig.at("MODES")[0]), std::abs(b.eig.at("MODES")[6]));
    check("the structural twist changes the eigenvalues (by more than 1e-3)",
          difference(c.eig.at("MODES"), b.eig.at("MODES")) > 1e-3);
    // stations of the elements: two points at +-1/sqrt(3) of each half element
    std::string rs, ws;
    for (int k = 0; k < 4; ++k)
        for (double x : {-1.0 / std::sqrt(3.0), 1.0 / std::sqrt(3.0)}) {
            rs += (rs.empty() ? "" : ", ") + g17(0.21 + (k + 0.5 + 0.5 * x) * 1.19 / 4.0);
            ws += (ws.empty() ? "" : ", ") + g17(1.19 / 8.0);
        }
    const Results s1 = block(std::string(kThickness) + "        @STATIONS_PER_ELEMENT {2}\n");
    const Results s2 = block(std::string(kThickness) + "        @STATIONS {" + rs + "} @WEIGHTS {" + ws + "}\n");
    const Results s4 = block(std::string(kThickness) + "        @STATIONS_PER_ELEMENT {4}\n"), s0 = block(kThickness);
    const double g = difference(s1.last("STEADY"), s2.last("STEADY"), "PROP.");
    const double f = difference(s0.last("STEADY"), s4.last("STEADY"), "PROP.");
    std::printf("   two Gauss points of each element against their radii in a list: %.1e; default against 4 points: "
                "%.1e\n", g, f);
    check("the stations of an element are its Gauss points (1e-12), 4 of them by default", g < 1e-12 && f == 0.0);
}

// ------------------------------------------------------------------------------------------------- 3
static void case_left_handed() {
    std::printf("3. left-handed propeller and other positions\n");
    const std::string schedule =
        "        @PITCH_SCHEDULE {THETA + 2 * DEG * ramp(t, 0.002, 0.01)}\n";
    const std::string analyses = std::string(kSteady) +
        "@ANALYSIS_DEFINITION {\n"
        "    @ANALYSIS_NAME {STEP} { @ANALYSIS_TYPE {TIME} @TIME_STEP {2e-4} @FINAL_TIME {0.02} }\n"
        "}\n";
    const std::string right = coupled(schedule) + analyses;
    std::string left = replaced(right, "{OMEGA, 0, 0}", "{-OMEGA, 0, 0}");
    left = replaced(left, "@NUMBER_OF_BLADES {3}", "@NUMBER_OF_BLADES {3} @ROTATION {LEFT}");
    const Results a = run(right), b = run(left);
    // mirror image in the plane of the axis and the first blade: z changes sign
    double d = 0.0, u = 0.0, big = 0.0, bigu = 0.0;
    int n = 0;
    for (const char* an : {"STEADY", "STEP"}) {
        const std::vector<Row>&ra = a.rows.at(an), &rb = b.rows.at(an);
        if (ra.size() != rb.size()) throw std::runtime_error("different numbers of output points");
        for (size_t i = 0; i < ra.size(); ++i, ++n) {
            for (const char* c : {"PROP.thrust", "PROP.torque", "PROP.power"}) {
                big = std::max(big, std::fabs(ra[i].at(c)));
                d = std::max(d, std::fabs(ra[i].at(c) - rb[i].at(c)) / std::fabs(ra[i].at(c)));
            }
            for (int k = 1; k <= 3; ++k) {
                const std::string c = "TIP.u" + std::to_string(k);
                bigu = std::max(bigu, std::fabs(ra[i].at(c)));
                u = std::max(u, std::fabs(ra[i].at(c) - (k == 3 ? -1.0 : 1.0) * rb[i].at(c)));
            }
        }
    }
    const double e = difference(b.eig.at("MODES"), a.eig.at("MODES"));
    std::printf("   %d states: loads within %.1e, tip displacement within %.1e of its largest value (%.2e m), "
                "eigenvalues %.1e\n", n, d, u / bigu, bigu, e);
    check("the left-handed propeller is the mirror image of the right-handed one with the same data: loads and "
          "displacements 1e-8, eigenvalues 1e-8", n > 90 && d < 1e-8 && u < 1e-8 * bigu && e < 1e-8);
    // the axis (0.6, 0, 0.8), a center on it and a first blade out of the disk plane
    const std::string base = coupled() + kSteady;
    std::string turned = replaced(base, "{OMEGA, 0, 0}", "{0.6 * OMEGA, 0, 0.8 * OMEGA}");
    turned = replaced(turned, "@AXIS {1, 0, 0}", "@AXIS {3, 0, 4} @CENTER {1.2, 0, 1.6} @FIRST_BLADE {1, 1, 1}");
    turned = replaced(turned, "{-V, 0, 0}", "{-0.6 * V, 0, -0.8 * V}");
    const Results p = run(base), q = run(turned);
    double t = 0.0;
    for (const char* c : {"PROP.thrust", "PROP.torque", "PROP.power", "PROP.inflow"})
        t = std::max(t, rel(q.last("STEADY").at(c), p.last("STEADY").at(c)));
    const double et = difference(q.eig.at("MODES"), p.eig.at("MODES"));
    const Row& f = q.last("STEADY");
    const double dir = std::hypot(f.at("PROP.F1") / f.at("PROP.thrust") - 0.6, f.at("PROP.F2") / f.at("PROP.thrust"),
                                  f.at("PROP.F3") / f.at("PROP.thrust") - 0.8);
    std::printf("   axis (0.6, 0, 0.8), another center and first blade: loads within %.1e, eigenvalues %.1e, direction "
                "of the force %.1e\n", t, et, dir);
    check("the loads and the eigenvalues do not depend on the direction of the axis, the center and the first blade "
          "(1e-9, 1e-7)", t < 1e-9 && et < 1e-7 && dir < 1e-9);
}

// ------------------------------------------------------------------------------------------------- 4
static std::string point(const std::string& name, const std::string& target, const std::string& more = "") {
    return "@PROPELLER_POINT_DEFINITION { @PROPELLER_POINT_NAME {" + name + "} { @PROPELLER_NAME {PROP}\n"
           "    @SPEED {OMEGA} " + target + " " + more + " } }\n";
}
static void case_propeller_point() {
    std::printf("4. propeller point\n");
    const std::string text = coupled("        @PITCH {TRIM_pitch}\n") + kSteady;
    const std::string mark = "@ENVIRONMENT {";
    const std::string deck = replaced(text, mark, point("TRIM", "@THRUST {3000}") + mark);
    const Results a = run(deck, {}, {"STEADY"});
    const Row& r = a.last("STEADY");
    const double T = a.params.at("TRIM_thrust"), Q = a.params.at("TRIM_torque"), P = a.params.at("TRIM_power");
    const double th = a.params.at("TRIM_pitch"), V = a.params.at("TRIM_flight_speed"), W = a.params.at("TRIM_speed");
    std::printf("   pitch %.9f deg for 3000 N; static analysis of the deck: thrust %.10f N; torque, power and induced "
                "velocity within %.1e\n", th / kDeg, r.at("PROP.thrust"),
                std::max({rel(Q, r.at("PROP.torque")), rel(P, r.at("PROP.power")),
                          rel(a.params.at("TRIM_induced_velocity"), r.at("PROP.inflow"))}));
    check("the deck at the pitch of the point has the thrust (1e-9) and the other quantities of the point (1e-9)",
          rel(T, 3000.0) < 1e-11 && rel(r.at("PROP.thrust"), 3000.0) < 1e-9 && rel(Q, r.at("PROP.torque")) < 1e-9 &&
              rel(P, r.at("PROP.power")) < 1e-9 &&
              rel(a.params.at("TRIM_induced_velocity"), r.at("PROP.inflow")) < 1e-9);
    // the other targets, a given pitch and a point after the one it uses
    const std::string more = point("TQ", "@TORQUE {TRIM_torque}") + point("TP", "@POWER {TRIM_power}") +
                             point("TG", "@PITCH {TRIM_pitch}") +
                             point("TR", "@THRUST {3000}", "@PITCH_RANGE {TRIM_pitch - 0.02, TRIM_pitch + 0.5}") +
                             point("TV", "@THRUST {3000}", "@FLIGHT_SPEED {1.1 * V}");
    const Results b = run(replaced(deck, mark, more + mark), {}, {"STEADY"});
    const double dq = std::fabs(b.params.at("TQ_pitch") - th), dp = std::fabs(b.params.at("TP_pitch") - th);
    const double dg = rel(b.params.at("TG_thrust"), T), dr = std::fabs(b.params.at("TR_pitch") - th);
    std::printf("   pitch from the torque and from the power: %.1e and %.1e rad from that of the thrust; thrust at the "
                "given pitch %.1e; inside a range %.1e rad\n", dq, dp, dg, dr);
    check("the thrust, the torque and the power of one state give one pitch (1e-10 rad), and the pitch that thrust "
          "(1e-10)", dq < 1e-10 && dp < 1e-10 && dg < 1e-10 && dr < 1e-10);
    const double n = W / (2.0 * kPi), D = 2.8, rho = 0.5489454393872284;
    double k = rel(a.params.at("TRIM_advance_ratio"), V / (n * D));
    k = std::max(k, rel(a.params.at("TRIM_thrust_coefficient"), T / (rho * n * n * std::pow(D, 4))));
    k = std::max(k, rel(a.params.at("TRIM_power_coefficient"), P / (rho * n * n * n * std::pow(D, 5))));
    k = std::max(k, rel(a.params.at("TRIM_efficiency"), T * V / P));
    k = std::max(k, rel(P, Q * W));
    std::printf("   efficiency %.4f at the advance ratio %.4f, power coefficient %.4f; formulas within %.1e\n",
                a.params.at("TRIM_efficiency"), a.params.at("TRIM_advance_ratio"),
                a.params.at("TRIM_power_coefficient"), k);
    check("advance ratio, coefficients, efficiency and power are those of the thrust and the torque (1e-12)",
          k < 1e-12 && rel(V, 122.95934547856881) < 1e-15);
    const std::string faster = replaced(replaced(deck, "@V {122.95934547856881}", "@V {1.1 * 122.95934547856881}"),
                                        "@OMEGA {", "@SAME {1} @OMEGA {");
    const double v = std::fabs(run(faster, {}, {"STEADY"}).params.at("TRIM_pitch") - b.params.at("TV_pitch"));
    std::printf("   flight speed of the point, 1.1 times that of the deck: pitch %.4f deg, %.1e rad from that of a "
                "deck at this speed\n", b.params.at("TV_pitch") / kDeg, v);
    check("the flight speed of a point replaces the air velocity of the propeller (1e-12 rad)", v < 1e-12);
    std::string left = replaced(deck, "{OMEGA, 0, 0}", "{-OMEGA, 0, 0}");
    left = replaced(left, "@NUMBER_OF_BLADES {3}", "@NUMBER_OF_BLADES {3} @ROTATION {LEFT}");
    std::string turned = replaced(deck, "{OMEGA, 0, 0}", "{0, 0, OMEGA}");
    turned = replaced(replaced(turned, "@AXIS {1, 0, 0}", "@AXIS {0, 0, 1}"), "{-V, 0, 0}", "{0, 0, -V}");
    const double l = std::fabs(run(left, {}, {"STEADY"}).params.at("TRIM_pitch") - th);
    const double z = std::fabs(run(turned, {}, {"STEADY"}).params.at("TRIM_pitch") - th);
    std::printf("   the same point of the left-handed propeller %.1e rad, about the axis z %.1e rad\n", l, z);
    check("the left-handed propeller and one about another axis have the pitch of the first (1e-10 rad)",
          l < 1e-10 && z < 1e-10);
}

// ------------------------------------------------------------------------------------------------- 5
static std::string flight(const std::string& name, const std::string& values) {
    return "@FLIGHT_POINT_DEFINITION { @FLIGHT_POINT_NAME {" + name + "} { " + values + " } }\n";
}
static void case_flight_point() {
    std::printf("5. flight point\n");
    const std::string body = "@NODE_DEFINITION { @NODE_NAME {N} { @POSITION {0, 0, 0} } }\n"
                             "@RIGID_BODY_DEFINITION { @RIGID_BODY_NAME {N} { @NODE_NAME {N} @MASS {1} "
                             "@INERTIA {1, 1, 1} } }\n";
    const std::string text =
        flight("SL", "@TRUE_AIRSPEED {100}") + flight("TROP", "@ALTITUDE {11000} @MACH_NUMBER {0.8}") +
        flight("DECK", "@ALTITUDE {25000 * 0.3048} @EQUIVALENT_AIRSPEED {160 * 0.514444}") +
        flight("HOT", "@ALTITUDE {2000} @TEMPERATURE_OFFSET {20} @TRUE_AIRSPEED {SL_true_airspeed}") + body;
    const deck::BuiltModel b = deck::build_model(deck::parse_text(text, "flight.rdk"));
    std::map<std::string, double> p;
    for (const auto& kv : b.points) p[kv.first] = kv.second;
    // standard atmosphere: 288.15 K, 101,325 Pa, 1.225 kg/m^3 and 340.294 m/s at sea level; 216.65 K, 22,632.06 Pa,
    // 0.36392 kg/m^3 and 295.07 m/s at 11,000 m
    double d = std::max({rel(p.at("SL_temperature"), 288.15), rel(p.at("SL_pressure"), 101325.0),
                         rel(p.at("SL_density"), 1.225), rel(p.at("SL_speed_of_sound"), 340.294)});
    d = std::max({d, rel(p.at("TROP_temperature"), 216.65), rel(p.at("TROP_pressure"), 22632.06),
                  rel(p.at("TROP_density"), 0.36392), rel(p.at("TROP_speed_of_sound"), 295.07)});
    std::printf("   standard atmosphere at sea level and 11,000 m within %.1e of the tabulated values\n", d);
    check("pressure, temperature, density and speed of sound are those of the standard atmosphere (2e-5)", d < 2e-5);
    // the three forms of the airspeed
    double k = std::fabs(p.at("SL_equivalent_airspeed") - 100.0 * std::sqrt(p.at("SL_density") / 1.225));
    for (const char* n : {"SL", "TROP", "DECK", "HOT"}) {
        const std::string q = n;
        const double V = p.at(q + "_true_airspeed"), rho = p.at(q + "_density");
        k = std::max({k, rel(p.at(q + "_equivalent_airspeed"), V * std::sqrt(rho / 1.225)),
                      rel(p.at(q + "_mach_number"), V / p.at(q + "_speed_of_sound")),
                      rel(p.at(q + "_dynamic_pressure"), 0.5 * rho * V * V)});
    }
    k = std::max({k, rel(p.at("TROP_mach_number"), 0.8), rel(p.at("DECK_equivalent_airspeed"), 160 * 0.514444),
                  rel(p.at("HOT_true_airspeed"), 100.0)});
    // the pressure of the altitude does not change with the offset of the temperature
    const double hot = rel(p.at("HOT_density") * p.at("HOT_temperature"),
                           p.at("HOT_density") * (p.at("HOT_temperature") - 20.0) *
                               p.at("HOT_temperature") / (p.at("HOT_temperature") - 20.0));
    const double deck = std::max({rel(p.at("DECK_density"), 0.5489454393872284),
                                  rel(p.at("DECK_speed_of_sound"), 309.66953612520558),
                                  rel(p.at("DECK_true_airspeed"), 122.95934547856881)});
    std::printf("   relations of the airspeeds within %.1e; air of propeller.rdk (25,000 ft, 160 KEAS) within %.1e\n",
                k, deck);
    check("true airspeed, equivalent airspeed, Mach number and dynamic pressure agree with each other (1e-12)",
          k < 1e-12 && hot < 1e-12 && rel(p.at("HOT_temperature"), 288.15 - 13.0 + 20.0) < 1e-4);
    check("the flight condition of propeller.rdk is reproduced (1e-6, another digit of the gas constant)",
          deck < 1e-6);
}

// ------------------------------------------------------------------------------------------------- 6
static void case_engine_point() {
    std::printf("6. engine point in a multibody deck\n");
    const std::string text =
        "@PARAMETERS { @GEAR {26} @OM {1591 * RPM} @TORQUE {2300} }\n" +
        flight("CRUISE", "@ALTITUDE {7620} @MACH_NUMBER {0.4}") +
        "@ENGINE_POINT_DEFINITION { @ENGINE_POINT_NAME {START} {\n"
        "    @ENGINE_FILE {../../../gaspath/data/tpe331qp5.gpe} @SPOOL_SPEEDS {OM * GEAR}\n"
        "    @ALTITUDES {CRUISE_altitude} @MACH_NUMBERS {CRUISE_mach_number} @LIMIT {TORQUE, 1, TORQUE / GEAR}\n"
        "    @CORRECTED_FUEL_FLOW_RANGE {0.03, 0.13} } }\n"
        "@PARAMETERS { @C2 {TORQUE / OM ^ 2} }\n"
        "@NODE_DEFINITION { @NODE_NAME {HUB} { @POSITION {0, 0, 0} } }\n"
        "@RIGID_BODY_DEFINITION { @RIGID_BODY_NAME {HUB} { @NODE_NAME {HUB} @MASS {25} @INERTIA {57, 30, 30} } }\n"
        "@JOINT_DEFINITION { @JOINT_NAME {B} { @JOINT_TYPE {REVOLUTE} @NODES {GROUND, HUB} @AXIS {1, 0, 0} } }\n"
        "@ROTARY_LOAD_DEFINITION { @ROTARY_LOAD_NAME {LOAD} { @NODES {GROUND, HUB} @AXIS {1, 0, 0}\n"
        "    @QUADRATIC_COEFFICIENT {C2} } }\n"
        "@ENGINE_DEFINITION { @ENGINE_NAME {ENGINE} { @ENGINE_FILE {../../../gaspath/data/tpe331qp5.gpe}\n"
        "    @SPOOL_NAME {SPOOL} { @SPOOL_MODE {GEARED} @NODE_NAME {HUB} @GEAR_RATIO {GEAR} @INERTIA {0.08} }\n"
        "    @FUEL_FLOW {START_fuel_flow} @ALTITUDE {CRUISE_altitude} @MACH_NUMBER {CRUISE_mach_number} } }\n"
        "@INITIAL_MOTION_DEFINITION { @INITIAL_MOTION_NAME {SPIN} { @OBJECTS {HUB} @ANGULAR_VELOCITY {OM, 0, 0} } }\n"
        "@SENSOR_DEFINITION { @SENSOR_NAME {HUB} { @SENSOR_TYPE {ANGULAR_VELOCITY} @OBJECT_NAME {HUB} }\n"
        "    @SENSOR_NAME {E} { @SENSOR_TYPE {ENGINE} @OBJECT_NAME {ENGINE} } }\n"
        "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {HOLD} { @ANALYSIS_TYPE {TIME} @TIME_STEP {1e-3} @FINAL_TIME {0.5}\n"
        "    @OUTPUT_EVERY {50} } }\n";
    const Results r = run(text);
    const double om = 1591.0 * kPi / 30.0;
    double d = 0.0;
    for (const Row& q : r.rows.at("HOLD")) d = std::max(d, rel(q.at("HUB.w1"), om));
    std::printf("   fuel flow %.9f kg/s for the torque of the load; speed within %.1e of its initial value over 0.5 s, "
                "%zu output points\n", r.params.at("START_fuel_flow"), d, r.rows.at("HOLD").size());
    check("an engine that starts at the point holds the speed of its load (1e-9)", d < 1e-9);
    const std::string more = replaced(text, "START_fuel_flow} @ALTITUDE", "1.01 * START_fuel_flow} @ALTITUDE");
    const Results s = run(more);
    std::printf("   with 1 percent more fuel the speed rises by %.1e\n", s.last("HOLD").at("HUB.w1") / om - 1.0);
    check("another fuel flow does not (the speed rises by more than 1e-4)",
          s.last("HOLD").at("HUB.w1") / om - 1.0 > 1e-4);
}

// ------------------------------------------------------------------------------------------------- 7
static void case_pitch() {
    std::printf("7. pitch against time and governed pitch\n");
    const std::string joint = "    @SENSOR_NAME {J1} { @SENSOR_TYPE {JOINT_ANGLE} @OBJECT_NAME {PROP_B1} }\n"
                              "    @SENSOR_NAME {J3} { @SENSOR_TYPE {JOINT_ANGLE} @OBJECT_NAME {PROP_B3} }\n";
    const std::string time = "@ANALYSIS_DEFINITION {\n"
                             "    @ANALYSIS_NAME {STEADY} { @ANALYSIS_TYPE {STATIC} }\n"
                             "    @ANALYSIS_NAME {STEP} { @ANALYSIS_TYPE {TIME} @TIME_STEP {5e-4} @FINAL_TIME {0.6}\n"
                             "        @JACOBIAN_UPDATE {AS_NEEDED} }\n}\n";
    const std::string tip = "    @SENSOR_NAME {TIP}";
    auto with = [&](const std::string& pitch, const std::string& rest, const std::string& sensors) {
        return replaced(coupled(pitch), tip, sensors + tip) + rest;
    };
    const Results c = run(coupled("        @PITCH {THETA + 2 * DEG}\n") + kSteady, {}, {"STEADY"});
    const Results c0 = run(coupled() + kSteady, {}, {"STEADY"});
    const double T1 = c.last("STEADY").at("PROP.thrust"), T0 = c0.last("STEADY").at("PROP.thrust");
    const std::map<std::string, double> damped = {{"MU", 2e-4}};
    const Results s =
        run(with("        @PITCH_SCHEDULE {THETA + 2 * DEG * ramp(t, 0.01, 0.1)}\n", time, joint), damped);
    double a = 0.0;
    for (const Row& r : s.rows.at("STEP")) {
        const double q = 2.0 * kDeg * std::min(std::max((r.at("time") - 0.01) / 0.1, 0.0), 1.0);
        a = std::max({a, std::fabs(r.at("J1.angle") - q), std::fabs(r.at("J3.angle") - q)});
    }
    const double e0 = rel(s.last("STEADY").at("PROP.thrust"), T0), e1 = rel(s.last("STEP").at("PROP.thrust"), T1);
    std::printf("   schedule: angle of the blade roots within %.1e rad; thrust before the change %.4f N (%.1e), after "
                "it %.4f N against %.4f N of the propeller built at the new pitch (%.1e)\n", a,
                s.last("STEADY").at("PROP.thrust"), e0, s.last("STEP").at("PROP.thrust"), T1, e1);
    check("the schedule turns the blade roots (1e-12 rad) to the state of a propeller built at the new pitch (1e-6)",
          a < 1e-12 && e0 < 1e-9 && e1 < 1e-6 && std::fabs(T1 - T0) > 100.0);
    // governor on a node at rest: a step of the reference speed changes its output by the proportional gain
    const std::string governor =
        "@NODE_DEFINITION { @NODE_NAME {REST} { @POSITION {0, 0, 0} } }\n"
        "@RIGID_BODY_DEFINITION { @RIGID_BODY_NAME {REST} { @NODE_NAME {REST} @MASS {1} @INERTIA {1, 1, 1} } }\n"
        "@JOINT_DEFINITION { @JOINT_NAME {REST} { @JOINT_TYPE {CLAMP} @NODES {GROUND, REST} } }\n"
        "@GOVERNOR_DEFINITION { @GOVERNOR_NAME {GOV} { @SPEED_NODE {REST} @AXIS {1, 0, 0}\n"
        "    @PROPORTIONAL_GAIN {2 * DEG} @OFFSET {THETA} @ACTUATOR_TIME_CONSTANT {0.02}\n"
        "    @REFERENCE_SPEED {-ramp(t, 0.01, 0.1)} } }\n";
    const std::string gov = "    @SENSOR_NAME {GOV} { @SENSOR_TYPE {GOVERNOR} @OBJECT_NAME {GOV} }\n";
    const Results g = run(with("        @PITCH {THETA} @PITCH_GOVERNOR {GOV}\n", governor + time, joint + gov), damped);
    double ag = 0.0, top = 0.0;
    for (const Row& r : g.rows.at("STEP")) {
        ag = std::max(ag, std::fabs(r.at("J1.angle") - (r.at("GOV.output") - 38.374 * kDeg)));
        top = std::max(top, r.at("J1.angle"));
    }
    const double e2 = rel(g.last("STEP").at("PROP.thrust"), T1);
    std::printf("   governor on the blades: angle of the root within %.1e rad of its output, largest change %.4f deg; "
                "thrust after it %.4f N (%.1e)\n", ag, top / kDeg, g.last("STEP").at("PROP.thrust"), e2);
    check("the governor turns the blade roots by the change of its output (1e-12 rad) to the same state (1e-6)",
          ag < 1e-12 && e2 < 1e-6 && std::fabs(top - 2.0 * kDeg) < 1e-6);
    const Results f = run(with("        @PITCH {THETA} @PITCH_GOVERNOR {GOV} @PITCH_MOTION {AIRFOILS}\n",
                               governor + time, gov), damped);
    const double e3 = rel(f.last("STEP").at("PROP.thrust"), T1), e4 = rel(f.last("STEADY").at("PROP.thrust"), T0);
    std::printf("   governor on the airfoils only: thrust before %.1e, after %.4f N (%.1e: the blades stay as they are "
                "built)\n", e4, f.last("STEP").at("PROP.thrust"), e3);
    check("with the motion of the airfoils only the thrust before is the same (1e-9), and after it differs by the "
          "direction of the blade sections (below 1e-2)", e4 < 1e-9 && e3 < 1e-2 && e3 > 1e-9);
}

// ------------------------------------------------------------------------------------------------- 8
static void case_turning_hub() {
    std::printf("8. propeller on a turning hub in the inertial frame\n");
    const double T = run(coupled() + kSteady, {}, {"STEADY"}).last("STEADY").at("PROP.thrust");
    const std::string hub =
        "@NODE_DEFINITION { @NODE_NAME {HUB} { @POSITION {0, 0, 0} } }\n"
        "@RIGID_BODY_DEFINITION { @RIGID_BODY_NAME {HUB} { @NODE_NAME {HUB} @MASS {25} @INERTIA {5, 3, 3} } }\n"
        "@JOINT_DEFINITION { @JOINT_NAME {SHAFT} { @JOINT_TYPE {REVOLUTE} @NODES {GROUND, HUB} @AXIS {1, 0, 0}\n"
        "    @PRESCRIBED_ROTATION {OMEGA * t} } }\n";
    const std::string rest =
        "@INITIAL_MOTION_DEFINITION { @INITIAL_MOTION_NAME {SPIN} { @OBJECTS {HUB, PROP}\n"
        "    @ANGULAR_VELOCITY {OMEGA, 0, 0} } }\n"
        "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {TURN} { @ANALYSIS_TYPE {TIME} @TIME_STEP {STEP * DEG / OMEGA}\n"
        "    @FINAL_TIME {0.4} @OUTPUT_EVERY {8} @JACOBIAN_UPDATE {AS_NEEDED} } }\n";
    std::string text = replaced(coupled("        @PITCH {THETA} @HUB_NODE {HUB}\n", ""), "@PROPELLER_DEFINITION {",
                                hub + "@PROPELLER_DEFINITION {") + rest;
    text = replaced(text, "@OMEGA {", "@STEP {2} @OMEGA {");
    double e[2], v0 = 0.0;
    for (int j = 0; j < 2; ++j) {
        const Results r = run(text, {{"STEP", j == 0 ? 4.0 : 2.0}, {"MU", 2e-4}});
        e[j] = r.last("TURN").at("PROP.thrust") / T - 1.0;
        if (j == 1) {
            // power at the start: the blades move with the angular velocity of the initial motion
            const Row& q = r.rows.at("TURN").front();
            v0 = rel(q.at("PROP.power"), q.at("PROP.torque") * 1591.0 * kPi / 30.0);
        }
    }
    std::printf("   thrust after 0.4 s against the steady state in the turning frame: %.2e with steps of 4 deg, %.2e "
                "with 2 deg (ratio %.2f); power at the start against torque times speed %.1e\n", e[0], e[1],
                e[0] / e[1], v0);
    check("the initial motion of the propeller gives its blades the speed of the hub (power = torque times speed, "
          "1e-12)", v0 < 1e-12);
    check("the thrust converges to that of the turning frame with the square of the time step (2e-4 at 2 deg)",
          std::fabs(e[1]) < 2e-4 && e[0] / e[1] > 3.5 && e[0] / e[1] < 4.5);
}

// ------------------------------------------------------------------------------------------------- 9
static void case_torque() {
    std::printf("9. torque against time of a rotary load\n");
    const std::string text =
        "@PARAMETERS { @J {2} @C1 {8} @A {50} @W {30} @DT {1e-3} }\n"
        "@NODE_DEFINITION { @NODE_NAME {N} { @POSITION {0, 0, 0} } }\n"
        "@RIGID_BODY_DEFINITION { @RIGID_BODY_NAME {N} { @NODE_NAME {N} @MASS {1} @INERTIA {1, 1, J} } }\n"
        "@JOINT_DEFINITION { @JOINT_NAME {B} { @JOINT_TYPE {REVOLUTE} @NODES {GROUND, N} @AXIS {0, 0, 1} } }\n"
        "@ROTARY_LOAD_DEFINITION {\n"
        "    @ROTARY_LOAD_NAME {DRIVE} { @NODES {GROUND, N} @AXIS {0, 0, 1} @TORQUE {A * sin(W * t)} }\n"
        "    @ROTARY_LOAD_NAME {DRAG} { @NODES {GROUND, N} @AXIS {0, 0, 1} @LINEAR_COEFFICIENT {C1} }\n"
        "}\n"
        "@SENSOR_DEFINITION {\n"
        "    @SENSOR_NAME {N} { @SENSOR_TYPE {ANGULAR_VELOCITY} @OBJECT_NAME {N} }\n"
        "    @SENSOR_NAME {DRIVE} { @SENSOR_TYPE {SPEED_AND_TORQUE} @OBJECT_NAME {DRIVE} }\n"
        "    @SENSOR_NAME {DRAG} { @SENSOR_TYPE {SPEED_AND_TORQUE} @OBJECT_NAME {DRAG} }\n"
        "}\n"
        "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {RUN} { @ANALYSIS_TYPE {TIME} @TIME_STEP {DT} @FINAL_TIME {0.5} } }\n";
    const double J = 2.0, c = 8.0, A = 50.0, w = 30.0, k = c / J;
    double e[2], s = 0.0, sv[2] = {0.0, 0.0};
    for (int j = 0; j < 2; ++j) {
        const Results r = run(text, {{"DT", j == 0 ? 2e-3 : 1e-3}});
        double big = 0.0;
        e[j] = 0.0;
        for (const Row& q : r.rows.at("RUN")) {
            const double t = q.at("time");
            const double om =
                A / J * (k * std::sin(w * t) - w * std::cos(w * t) + w * std::exp(-k * t)) / (k * k + w * w);
            big = std::max(big, std::fabs(om));
            e[j] = std::max(e[j], std::fabs(q.at("N.w3") - om));
            s = std::max({s, std::fabs(q.at("DRIVE.torque") - A * std::sin(w * t)) / A,
                          std::fabs(q.at("DRAG.torque") + c * q.at("DRAG.speed")) / A});
            sv[j] = std::max(sv[j], std::fabs(q.at("DRIVE.speed") - q.at("N.w3")));
        }
        e[j] /= big;
    }
    // one load with both parts is the same as the two loads
    std::string one =
        replaced(text, "@TORQUE {A * sin(W * t)} }", "@TORQUE {A * sin(W * t)} @LINEAR_COEFFICIENT {C1} }");
    one = replaced(one, "@AXIS {0, 0, 1} @LINEAR_COEFFICIENT {C1} }\n}",
                   "@AXIS {0, 0, 1} @LINEAR_COEFFICIENT {0} }\n}");
    const Results a = run(text), b = run(one);
    double d = 0.0;
    for (size_t i = 0; i < a.rows.at("RUN").size(); ++i)
        d = std::max(d, std::fabs(a.rows.at("RUN")[i].at("N.w3") - b.rows.at("RUN")[i].at("N.w3")));
    std::printf("   speed within %.1e and %.1e of the exact solution with steps of 2 and 1 ms (ratio %.2f); sensors "
                "%.1e; one load with both parts %.1e rad/s; speed of the load against that of the body %.1e and %.1e "
                "rad/s\n", e[0], e[1], e[0] / e[1], s, d, sv[0], sv[1]);
    check("the speed converges to the exact one with the square of the step (2e-4 at 1 ms), the sensors give the "
          "torque of each part (1e-12)",
          e[1] < 2e-4 && e[0] / e[1] > 3.8 && e[0] / e[1] < 4.2 && s < 1e-12 && d < 1e-12);
    check("the speed of the load converges to that of the body with the square of the step (2e-4 rad/s at 1 ms)",
          sv[1] < 2e-4 && sv[0] / sv[1] > 3.5);
    // static twist of a bar, half the torque at the first of two load steps
    const std::string bar =
        "@SECTION_DEFINITION { @SECTION_NAME {S} { @AXIAL_STIFFNESS {1e8} @SHEAR_STIFFNESS {4e7, 4e7}\n"
        "    @TORSIONAL_STIFFNESS {5e4} @BENDING_STIFFNESS {6e4, 6e4} @MASS_PER_LENGTH {10}\n"
        "    @MASS_MOMENTS_OF_INERTIA {1e-3, 1e-3} } }\n"
        "@NODE_DEFINITION { @NODE_NAME {A} { @POSITION {0, 0, 0} @FIXED {YES} } @NODE_NAME {B} { "
        "@POSITION {2, 0, 0} } }\n"
        "@BEAM_DEFINITION { @BEAM_NAME {BAR} { @NODES {A, B} @NUMBER_OF_ELEMENTS {4} @SECTION_NAME {S}\n"
        "    @ORIENTATION {0, 1, 0} } }\n"
        "@ROTARY_LOAD_DEFINITION { @ROTARY_LOAD_NAME {T} { @NODES {GROUND, B} @AXIS {1, 0, 0} @TORQUE {700} } }\n"
        "@SENSOR_DEFINITION { @SENSOR_NAME {B} { @SENSOR_TYPE {ROTATION} @OBJECT_NAME {B} } }\n"
        "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {TWIST} { @ANALYSIS_TYPE {STATIC} @LOAD_STEPS {2} } }\n";
    const std::vector<Row> q = run(bar).rows.at("TWIST");
    const double full = 700.0 * 2.0 / 5e4, d1 = rel(q.at(0).at("B.r1"), 0.5 * full), d2 = rel(q.at(1).at("B.r1"), full);
    std::printf("   static twist of a bar %.1e and %.1e from T L / GJ at half and at the full load\n", d1, d2);
    check("in a static analysis the torque is scaled by the load factor (twist T L / GJ, 1e-10)",
          q.size() == 2 && d1 < 1e-10 && d2 < 1e-10);
}

// ------------------------------------------------------------------------------------------------- 10
static void case_start() {
    std::printf("10. induced velocities at the start of a time analysis\n");
    // stiff blades, so that the shape of the blades at the start is that of the static solution
    const std::string sections =
        "@SECTION_DEFINITION { @SECTION_NAME {S} { @AXIAL_STIFFNESS {1e14} @SHEAR_STIFFNESS {1e14, 1e14}\n"
        "    @TORSIONAL_STIFFNESS {1e13} @BENDING_STIFFNESS {1e13, 1e13} @MASS_PER_LENGTH {7}\n"
        "    @MASS_MOMENTS_OF_INERTIA {0.0014, 0.007} } }\n";
    const std::string hub =
        "@NODE_DEFINITION { @NODE_NAME {HUB} { @POSITION {0, 0, 0} } }\n"
        "@JOINT_DEFINITION { @JOINT_NAME {SHAFT} { @JOINT_TYPE {REVOLUTE} @NODES {GROUND, HUB} @AXIS {1, 0, 0}\n"
        "    @PRESCRIBED_ROTATION {OMEGA * t} } }\n"
        "@INITIAL_MOTION_DEFINITION { @INITIAL_MOTION_NAME {SPIN} { @OBJECTS {PROP} @ANGULAR_VELOCITY {OMEGA, 0, 0} "
        "} }\n";
    auto propeller = [&](const std::string& inflow, const std::string& more) {
        std::string air = replaced(kAir, "@INFLOW {ANNULUS} @TIP_LOSS {YES} @SWIRL {YES}", inflow);
        return "@PROPELLER_DEFINITION { @PROPELLER_NAME {PROP} {\n"
               "    @AXIS {1, 0, 0} @NUMBER_OF_BLADES {3} @RADIUS {R_TIP} @ROOT_RADIUS {R_ROOT} @PITCH {THETA}\n"
               "    @SECTIONS {R_ROOT, S, R_TIP, S}\n" + std::string(kShape) + air + kThickness + more + "} }\n" +
               kSensors;
    };
    const char* steady = "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {STEADY} { @ANALYSIS_TYPE {STATIC} } }\n";
    const char* time = "@ANALYSIS_NAME {TURN} { @ANALYSIS_TYPE {TIME} @TIME_STEP {2 * DEG / OMEGA} "
                       "@FINAL_TIME {20 * DEG / OMEGA} @INITIAL_MOTIONS {YES} } }\n";
    const char* models[4] = {"@INFLOW {UNIFORM}", "@INFLOW {ANNULUS} @TIP_LOSS {YES} @SWIRL {YES}",
                             "@INFLOW {PETERS_HE} @NUMBER_OF_MODES {1}", "@INFLOW {PETERS_HE} @NUMBER_OF_MODES {4}"};
    double w0 = 0.0, w1 = 0.0, w2 = 0.0;
    for (const char* model : models)
        for (const std::vector<double>& c : {std::vector<double>{0.0, 15.0}, {1.0, 20.0}, {20.0, 25.0},
                                             {122.95934547856881, 38.374}, {0.0, -8.0}}) {
            const std::map<std::string, double> v = {{"V", c[0]}, {"THETA", c[1] * kDeg}};
            const std::string head = std::string(kParameters);
            const Row s = run(head + kTurningFrame + sections + airfoil() + propeller(model, "") + steady, v)
                              .last("STEADY");
            const std::string body = head + sections + airfoil() + hub + propeller(model, "    @HUB_NODE {HUB}\n");
            const Results r = run(body + "@ANALYSIS_DEFINITION { " + time, v);
            const Results q = run(body + "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {REST} { @ANALYSIS_TYPE {STATIC} } " +
                                      time, v);
            const double T = s.at("PROP.thrust"), Q = s.at("PROP.torque"), size = std::fabs(T) + std::fabs(Q);
            auto off = [&](const Row& x) {
                return (std::fabs(x.at("PROP.thrust") - T) + std::fabs(x.at("PROP.torque") - Q)) / size;
            };
            const double e0 = off(r.rows.at("TURN").front()), e1 = off(r.last("TURN")),
                         e2 = off(q.rows.at("TURN").front());
            std::printf("   %-52s V %7.3f, pitch %6.3f: static %9.3f N %9.3f N m; start %.1e, after 20 deg %.1e, start "
                        "after a static analysis %.1e\n", model, c[0], c[1], T, Q, e0, e1, e2);
            w0 = std::max(w0, e0);
            w1 = std::max(w1, e1);
            w2 = std::max(w2, e2);
        }
    check("thrust and torque at the start are those of the steady state (1e-7)", w0 < 1e-7 && w2 < 1e-7);
    check("they stay there: within 1e-2 after 20 deg with steps of 2 deg", w1 < 1e-2);
    // run-up from rest with a speed that rises evenly in 0.03 s, then two revolutions at this speed
    double w3 = 0.0;
    for (const char* model : models)
        for (const std::vector<double>& c : {std::vector<double>{0.0, 15.0}, {20.0, 25.0}}) {
            if (model == models[2] && c[0] > 0.0) continue;
            const std::map<std::string, double> v = {{"V", c[0]}, {"THETA", c[1] * kDeg}};
            const Row s = run(std::string(kParameters) + kTurningFrame + sections + airfoil() + propeller(model, "") +
                                  steady, v).last("STEADY");
            const Results r = run(std::string(kParameters) + sections + airfoil() +
                                      replaced(hub, "{OMEGA * t}", "{OMEGA * rampint(t, 0, 0.03)}") +
                                      propeller(model, "    @HUB_NODE {HUB}\n") +
                                      "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {RUNUP} { @ANALYSIS_TYPE {TIME} "
                                      "@TIME_STEP {5 * DEG / OMEGA} @FINAL_TIME {0.03 + 4 * PI / OMEGA} "
                                      "@INITIAL_MOTIONS {NO} } }\n", v);
            const double T = s.at("PROP.thrust"), e = rel(r.last("RUNUP").at("PROP.thrust"), T);
            std::printf("   %-52s V %7.3f, pitch %6.3f: thrust after a run-up from rest %9.3f N (static %9.3f, "
                        "%.1e)\n", model, c[0], c[1], r.last("RUNUP").at("PROP.thrust"), T, e);
            w3 = std::max(w3, e);
        }
    check("a run-up from rest ends in the steady state (1e-2)", w3 < 1e-2);
    // pitch for a static thrust
    const std::string point =
        "@PROPELLER_POINT_DEFINITION { @PROPELLER_POINT_NAME {P} { @PROPELLER_NAME {PROP} @SPEED {OMEGA} "
        "@THRUST {2500} } }\n";
    const std::string text = std::string(kParameters) + point + kTurningFrame + sections + airfoil() +
                             replaced(propeller(models[1], ""), "@PITCH {THETA}", "@PITCH {P_pitch}") + steady;
    const Results p = run(text, {{"V", 0.0}});
    std::printf("   pitch for a static thrust of 2500 N: %.6f deg; thrust of the static analysis %.9f N\n",
                p.params.at("P_pitch") / kDeg, p.last("STEADY").at("PROP.thrust"));
    check("propeller point in still air: the static analysis has the thrust (1e-9)",
          rel(p.last("STEADY").at("PROP.thrust"), 2500.0) < 1e-9);
}

// ------------------------------------------------------------------------------------------------- 11
static void refused(const std::string& text, const std::string& message) {
    std::string got;
    try {
        run(text, {}, {"STEADY"});
    } catch (const std::exception& e) {
        got = e.what();
    }
    const bool ok = got.find(message) != std::string::npos;
    if (!ok)
        std::printf("   expected: %s\n   got:      %s\n", message.c_str(), got.empty() ? "(no error)" : got.c_str());
    check("refused: " + message, ok);
}
static void case_refused() {
    std::printf("11. input that is refused\n");
    const std::string base = coupled() + kSteady, P = "        @PITCH {THETA}\n", E = "@ENVIRONMENT {";
    const std::string governor =
        "@NODE_DEFINITION { @NODE_NAME {REST} { @POSITION {0, 0, 0} } }\n"
        "@RIGID_BODY_DEFINITION { @RIGID_BODY_NAME {REST} { @NODE_NAME {REST} @MASS {1} @INERTIA {1, 1, 1} } }\n"
        "@JOINT_DEFINITION { @JOINT_NAME {REST} { @JOINT_TYPE {CLAMP} @NODES {GROUND, REST} } }\n"
        "@GOVERNOR_DEFINITION { @GOVERNOR_NAME {GOV} { @SPEED_NODE {REST} @OFFSET {0.5}\n"
        "    @ACTUATOR_TIME_CONSTANT {0.02} @REFERENCE_SPEED {0} } }\n";
    auto pitch = [&](const std::string& s) { return replaced(base, P, "        " + s + "\n"); };
    refused(pitch("@PITCH {THETA} @PITCH_SCHEDULE {0.5}"), "the schedule gives the pitch at every time");
    refused(pitch("@PITCH_GOVERNOR {GOV}") + governor, "@PITCH is required");
    refused(pitch("@PITCH {THETA} @PITCH_GOVERNOR {GOV}") + governor,
            "the initial output of the governor, 0.5, is not the pitch at the start");
    refused(pitch("@PITCH {THETA} @PITCH_GOVERNOR {NONE}"), "NONE");
    refused(pitch("@PITCH {THETA} @PITCH_MOTION {BLADES}"), "only with @PITCH_GOVERNOR");
    refused(pitch("@PITCH {0.5} @PITCH_GOVERNOR {GOV} @PITCH_MOTION {AIRFOILS} @ROTATION {LEFT}") + governor,
            "with @ROTATION {LEFT} the governor turns the blades");
    refused(pitch("@PITCH {THETA} @SECTION_NAME {SA}"), "give either @SECTION_NAME or @SECTIONS");
    refused(pitch("@PITCH {THETA} @STATIONS_PER_ELEMENT {3} @NUMBER_OF_STATIONS {12}"),
            "give one of @STATIONS_PER_ELEMENT, @NUMBER_OF_STATIONS and @STATIONS");
    refused(pitch("@PITCH {THETA} @FIRST_BLADE {2, 0, 0}"), "direction along the rotor axis");
    refused(pitch("@PITCH {THETA} @BLADE {X}"), "@BLADE");
    refused(replaced(base, "R_TIP, SC}", "R_TIP, SX}"), "no section named 'SX'");
    refused(replaced(base, "@SECTIONS {R_ROOT, SA, R_ROOT + 0.4 * L, SB",
                     "@SECTIONS {R_ROOT, SA, R_ROOT - 0.4 * L, SB"),
            "positions must not decrease");
    refused(replaced(base, "@ROOT_RADIUS {R_ROOT}", "@ROOT_RADIUS {2 * R_TIP}"), "bad @RADIUS or @ROOT_RADIUS");
    refused(replaced(base, "@NUMBER_OF_BLADES {3}", "@NUMBER_OF_BLADES {0}"), "at least one blade");
    auto pt = [&](const std::string& s) { return replaced(base, E, s + E); };
    refused(pt(point("A", "@THRUST {1e6}")), "no pitch gives the thrust 1000000: it reaches");
    refused(pt(point("A", "@THRUST {3000}", "@PITCH_RANGE {0.1, 0.2}")), "no pitch gives the thrust 3000: it reaches");
    refused(pt(point("A", "@THRUST {3000} @TORQUE {2}")), "give one of @PITCH, @THRUST, @TORQUE and @POWER");
    refused(pt(point("A", "@PITCH {0.6} @PITCH_RANGE {0, 1}")), "only with @THRUST, @TORQUE or @POWER");
    refused(pt(replaced(point("A", "@PITCH {0.6}"), "{PROP}", "{OTHER}")), "no propeller named 'OTHER'");
    refused(pt(replaced(point("A", "@PITCH {0.6}"), "@SPEED {OMEGA}", "@SPEED {-1}")), "positive value expected");
    refused(pt(point("A", "@PITCH {0.6}") + point("A", "@PITCH {0.7}")), "point defined twice");
    refused(pt(point("1A", "@PITCH {0.6}")), "starts the names of parameters");
    refused(pt("@PARAMETERS { @A_pitch {1} }\n" + point("A", "@PITCH {0.6}")),
            "the parameter A_pitch is defined already");
    refused(replaced(pt(point("A", "@PITCH {0.6}")), "{-V, 0, 0}", "{-V, 3, 0}"),
            "the air velocity of the propeller is not along its axis");
    refused(pt(flight("F", "@TRUE_AIRSPEED {1} @MACH_NUMBER {0.1}")), "give one of @TRUE_AIRSPEED");
    refused(pt(flight("F", "@TRUE_AIRSPEED {-1}")), "the airspeed must not be negative");
    refused(pt("@ROTARY_LOAD_DEFINITION { @ROTARY_LOAD_NAME {X} { @NODES {GROUND, PROP_B1:4} @AXIS {1, 0, 0} } }\n"),
            "give @LINEAR_COEFFICIENT, @QUADRATIC_COEFFICIENT or @TORQUE");
}

int main(int argc, char** argv) {
    rd::start_process();
    if (argc > 1) g_tests = argv[1];
    const auto t0 = std::chrono::steady_clock::now();
    std::printf("t_propeller: tests in %s\n", g_tests.c_str());
    try {
        g_deck = read_text(g_tests + "/decks/propeller.rdk");
        case_single_beams();
        case_tables();
        case_left_handed();
        case_propeller_point();
        case_flight_point();
        case_engine_point();
        case_pitch();
        case_turning_hub();
        case_torque();
        case_start();
        case_refused();
    } catch (const std::exception& e) {
        std::printf("exception: %s\n", e.what());
        all_ok = false;
    }
    std::printf("%.1f s\n%s\n", std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(),
                all_ok ? "ALL CHECKS PASSED" : "SOME CHECKS FAILED");
    return all_ok ? 0 : 1;
}
