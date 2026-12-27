// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026 RotorDyn Studio contributors
//
// t_wake.cpp - vortex wakes of rotors, propellers and wings (@INFLOW {FREE_WAKE}; elem/wake.hpp, mb/steady.hpp).
//
//   1  velocity of a straight vortex: regular polygons on their axis with and without a core, points on the vortex
//   2  rigid helical wakes of propellers with a given circulation against the series of Hardin (ref_wake.txt);
//      transport of a rigid wake in an inertial, a moving and a turning frame, along and across the axis of the rotor
//   3  rectangular and elliptic wings against the lifting-line equation (ref_wake.txt): lift, induced drag, circulation
//   4  velocity around an elliptic wing against a quadrature over its vortex sheet (ref_wake.txt), at nodes and at a
//      small tail surface; the induced drag of two wings with given circulations against their distance along the
//      stream (stagger theorem of Munk)
//   5  oscillating wing of a very high aspect ratio against Theodorsen's function
//   6  time analysis from the steady state; a propeller in the turning and in the inertial frame, after a static
//      analysis with the blades at rest, in moving air and in a moving frame; the mirrored propeller and another axis;
//      one and several threads
//   7  derivatives of the equations against central differences, without and with dynamic stall
//   8  propeller point; damping of a wing on a spring in modal analyses after a static and after a time analysis; file
//      of the wakes
//   9  static analysis without the airloads of a propeller, for every inflow model, or of a wing, and the time analysis
//      after it
//  10  airplane of examples/airplane_wakes.rdk against its mirror image
//  11  input that is refused
//
// Each comparison prints the difference it measured. The limits for discretization errors are 1.2 to 5 times the errors
// measured when the test was written.
//
//   t_wake [folder of the tests] [output folder]   (default tests and build/t_wake_out; run from cpp)
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <map>
#include <random>
#include <sstream>
#include <string>
#include <vector>

#include "core/process.hpp"
#include "deck/builder.hpp"
#include "deck/run.hpp"
#include "elem/wake.hpp"

using namespace rd;
typedef std::complex<double> cplx;

static bool all_ok = true;
static std::string g_tests = "tests", g_out = "build/t_wake_out";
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
static std::string list(const std::vector<double>& v) {
    std::string s;
    for (double x : v) s += (s.empty() ? "" : ", ") + g17(x);
    return s;
}
static double rel(double a, double b) { return a / b - 1.0; }

// rows of ref_wake.txt that start with the word key, without this word
typedef std::vector<std::vector<std::string>> Lines;
static Lines reference(const std::string& key) {
    std::istringstream f(read_text(g_tests + "/ref_wake.txt"));
    Lines out;
    std::string line, w;
    while (std::getline(f, line)) {
        std::istringstream s(line);
        s >> w;
        if (w != key) continue;
        out.emplace_back();
        while (s >> w) out.back().push_back(w);
    }
    if (out.empty()) throw std::runtime_error("no reference " + key);
    return out;
}
static double num(const std::string& s) { return std::strtod(s.c_str(), nullptr); }

typedef std::map<std::string, double> Row;  // sensor values by column name
struct Results : deck::Observer {
    std::map<std::string, std::vector<Row>> rows;    // output points of each analysis
    std::map<std::string, std::vector<cplx>> eig;    // eigenvalues of each modal analysis
    std::map<std::string, double> params;            // quantities of the operating points
    Vec G;                                           // circulations at the last output point
    std::vector<Eigen::Vector3d> v;                  // induced velocities there
    std::vector<double> s;                           // positions of the points along the first line
    double length = 0.0;                             // length of that line
    void point(const deck::BuiltModel& b, const deck::Analysis& a, const Vec& y, const Vec& yd, double lam,
               const GenAlpha* ga) override {
        Row r;
        const double t = ga ? b.m.time : 0.0;
        r["time"] = t;
        for (const deck::Sensor& q : b.sensors) {
            const std::vector<double> x = deck::sensor_values(b, q, y, yd, t, lam, ga);
            const std::vector<std::string> c = deck::sensor_columns(q);
            for (size_t i = 0; i < x.size(); ++i) r[c[i]] = x[i];
        }
        rows[a.name].push_back(r);
        if (b.m.wake.lines.empty()) return;
        G = wake_circulations(b.m, y);
        v.clear();
        for (size_t k = 0; k < b.m.rotors.size(); ++k)
            if (b.m.rotors[k].inflow == INFLOW_WAKE)
                for (const RotorPointOutput& p : rotor_output(b.m, y, int(k), lam).points) v.push_back(p.v);
        s = b.m.wake.lines[0].s;
        length = b.m.wake.lines[0].length;
    }
    void modes(const deck::BuiltModel&, const deck::Analysis& a, const Modes& m) override { eig[a.name] = m.s; }
    const Row& last(const std::string& analysis) const { return rows.at(analysis).back(); }
};
static const char* kDeckName = "/decks/t_wake.rdk";  // files of the texts are relative to this folder
static Results run(const std::string& text, int threads = 1, const std::string& outdir = "") {
    Results r;
    const std::string name = g_tests + kDeckName;
    const std::vector<deck::Block> blocks = deck::parse_text(text, name);
    deck::RunOptions opt;
    opt.verbose = false;
    opt.threads = threads;
    opt.outdir = outdir;
    deck::run_blocks(blocks, name, opt, &r);
    const deck::BuiltModel b = deck::build_model(blocks);
    for (const auto& p : b.points) r.params[p.first] = p.second;
    return r;
}
static bool refused(const std::string& text, const std::string& message) {
    try {
        run(text);
    } catch (const std::exception& e) {
        if (std::string(e.what()).find(message) != std::string::npos) return true;
        std::printf("   other message: %s\n", e.what());
        return false;
    }
    std::printf("   accepted, expected: %s\n", message.c_str());
    return false;
}

static const double kGauss[4] = {-0.86113631159405257522, -0.33998104358485626480, 0.33998104358485626480,
                                 0.86113631159405257522};
static const double kWeight[4] = {0.34785484513745385737, 0.65214515486254614263, 0.65214515486254614263,
                                  0.34785484513745385737};
// 4 Gauss points in each of n equal parts of (0, 1), and their weights
static void gauss_points(int n, std::vector<double>& s, std::vector<double>& w) {
    s.clear();
    w.clear();
    for (int e = 0; e < n; ++e)
        for (int k = 0; k < 4; ++k) {
            s.push_back((e + 0.5 * (1.0 + kGauss[k])) / n);
            w.push_back(0.5 * kWeight[k] / n);
        }
}

// ------------------------------------------------------------------------------------------------- 1
static void case_segment() {
    std::printf("1. straight vortex\n");
    typedef Eigen::Vector3d V;
    double worst = 0.0;
    int cases = 0;
    for (int n : {3, 8, 40})
        for (double z : {0.0, 0.3, 2.0})
            for (double rc : {0.0, 0.2}) {
                V v = V::Zero();
                auto corner = [&](int k) { return V(std::cos(2.0 * kPi * k / n), std::sin(2.0 * kPi * k / n), 0.0); };
                for (int k = 0; k < n; ++k) v += vortex_segment(V(0.0, 0.0, z), corner(k), corner(k + 1), rc * rc);
                const double a = std::cos(kPi / n), s = 2.0 * std::sin(kPi / n), h2 = a * a + z * z;
                const double exact = n / (4.0 * kPi) * a * s / ((h2 + rc * rc) * std::sqrt(h2 + 0.25 * s * s));
                worst = std::max(worst, (v - V(0.0, 0.0, exact)).norm() / exact);
                ++cases;
            }
    const V a(0.3, -0.2, 1.0), b(1.1, 0.5, 0.4), m = 0.5 * (a + b), far = a + 1e3 * (b - a);
    double on = 0.0;
    for (const V& x : {a, b, m, far}) on = std::max(on, vortex_segment(x, a, b, 0.01).norm());
    for (const V& x : {a, b}) on = std::max(on, vortex_segment(x, a, b, 0.0).norm());
    std::printf("   %d polygons on their axis within %.1e; velocity on the line of a vortex with a core and at the "
                "ends of one without %.1e\n", cases, worst, on);
    check("polygons with and without a core give the exact velocity on their axis (1e-14), a vortex with a core none "
          "on its line", worst < 1e-14 && on < 1e-12);
}

// ------------------------------------------------------------------------------------------------- 2
static void case_helices() {
    std::printf("2. rigid helical wakes against the series of Hardin\n");
    const Lines ref = reference("helix");
    if (ref.size() != 48) throw std::runtime_error("48 points expected");
    double top = 0.0, all = 0.0, mean = 0.0;
    for (int c = 0; c < 3; ++c) {
        const std::vector<std::string>& h = ref[16 * c];
        const int B = std::atoi(h[0].c_str()), n = 16;
        const double l = num(h[1]), r0 = num(h[2]), L = 1.0 - r0;
        std::vector<double> s, w;
        gauss_points(4, s, w);
        WakeSystem sys;
        sys.clear(B * n);
        std::vector<WakePoint> p(B * n);
        Vec G(B * n);
        for (int b = 0; b < B; ++b) {
            WakeLine q;
            q.name = "blade";
            q.rotor = true;
            q.length = L;
            q.opt.free_geometry = false;
            q.opt.core = 1e-6;
            const Eigen::Vector3d er(std::cos(2.0 * kPi * b / B), std::sin(2.0 * kPi * b / B), 0.0), ez(0.0, 0.0, 1.0);
            for (int j = 0; j < n; ++j) {
                const double r = num(ref[16 * c + j][3]), x = (r - r0) / L;
                if (std::fabs(x - s[j]) > 1e-12) throw std::runtime_error("other radii than those of the reference");
                q.pts.push_back(b * n + j);
                q.s.push_back(L * s[j]);
                q.weight.push_back(L * w[j]);
                q.chord.push_back(0.1);
                WakePoint& a = p[b * n + j];  // speed 1 rad/s about z, advance l per radian along z
                a.x = r * er;
                a.v = r * ez.cross(er) + l * ez;
                a.w = ez;
                G[b * n + j] = std::sqrt(x * (1.0 - x)) * (0.6 + 0.8 * x);
            }
            sys.add(q);
        }
        p.resize(B * n + 1);  // the last entry is the center of the rotor
        sys.start(p, 0.0);
        sys.steady_influence(p, 1);
        const Vec v = sys.A * G + sys.V0;
        double worst = 0.0, sum = 0.0, ax = 0.0, axr = 0.0, other = 0.0, big = 0.0;
        for (int j = 0; j < n; ++j) big = std::max(big, std::hypot(num(ref[16 * c + j][4]), num(ref[16 * c + j][5])));
        for (int j = 0; j < n; ++j) {  // blade 1 along x: axial velocity along -z, tangential along y
            const double va = num(ref[16 * c + j][4]), vt = num(ref[16 * c + j][5]);
            const double e = std::hypot(-v[3 * j + 2] - va, v[3 * j + 1] - vt) / big;
            worst = std::max(worst, e);
            sum += e * e / n;
            ax -= w[j] * s[j] * v[3 * j + 2];
            axr += w[j] * s[j] * va;
            for (int b = 1; b < B; ++b)
                other = std::max(other, std::fabs(v[3 * (b * n + j) + 2] - v[3 * j + 2]) / big);
        }
        std::printf("   %d blades, advance %.2f R per radian: rms difference %.2f percent and largest difference %.2f "
                    "percent of the largest velocity, mean axial velocity %+.2f percent; blades alike within %.1e\n", B,
                    l, 100.0 * std::sqrt(sum), 100.0 * worst, 100.0 * rel(ax, axr), other);
        top = std::max(top, worst);
        all = std::max(all, std::sqrt(sum));
        mean = std::max({mean, std::fabs(rel(ax, axr)), 1e6 * other});
    }
    check("16 points per blade and 36 steps per revolution give the velocities at the blades (rms 0.9 percent, largest "
          "difference 2 percent, mean 1.5 percent)", all < 9e-3 && top < 0.02 && mean < 0.015);
}

// rigid wake of a rotor with two blades that moves uniformly while its circulation oscillates: positions and
// circulations of the layers after 1.5 lengths of the wake against r(age) = c - age (v_c - v_air) + R(-w age)(x - c)
// and g(age) = G(t - age)
static void case_transport() {
    typedef Eigen::Vector3d V;
    const V axis = V(1.0, 0.2, -0.1).normalized(), r0 = axis.cross(V(0.0, 0.0, 1.0)).normalized();
    const double Om = 100.0;
    const char* name[4] = {"inertial frame, oblique air", "frame that moves with the rotor, oblique air",
                           "frame that turns with the rotor, axial air", "inertial frame, no advance"};
    double worst = 0.0, wg = 0.0;
    for (int c = 0; c < 4; ++c) {
        const V vc = c == 3 ? V::Zero() : c == 2 ? V(35.0 * axis) : V(30.0, 4.0, -6.0);
        const V air = c >= 2 ? V::Zero() : V(-20.0, 3.0, 1.0);
        WakeSystem sys;
        const int n = 4, B = 2;
        sys.clear(B * n);
        sys.v_air = air;
        if (c == 1 || c == 2) sys.va = vc;
        if (c == 2) sys.wa = Om * axis;
        const double dtau = 2.0 * kPi / (Om * 36), h = 0.6 * dtau, wG = 0.7 * Om;
        auto state = [&](double t, std::vector<WakePoint>& p, Vec& G) {
            p.assign(B * n + 1, WakePoint());
            G.resize(B * n);
            const V x0 = c == 1 || c == 2 ? V::Zero() : V(t * vc);
            const Eigen::Matrix3d Rt = rotmat(V((c == 2 ? 0.0 : Om * t) * axis));
            for (int b = 0; b < B; ++b)
                for (int j = 0; j < n; ++j) {
                    const V r = Rt * ((b ? -1.0 : 1.0) * (0.3 + 0.7 * (j + 0.5) / n) * r0);
                    WakePoint& q = p[b * n + j];
                    q.x = x0 + r;
                    q.v = vc + Om * axis.cross(r);
                    q.w = Om * axis;
                    G[b * n + j] = 1.0 + 0.3 * j + 0.2 * std::sin(wG * t);
                }
            p[B * n].x = x0;
        };
        for (int b = 0; b < B; ++b) {
            WakeLine q;
            q.name = "blade";
            q.rotor = true;
            q.length = 0.7;
            q.opt.free_geometry = false;
            q.opt.revolutions = 1.0;
            for (int j = 0; j < n; ++j) {
                q.pts.push_back(b * n + j);
                q.s.push_back(0.7 * (j + 0.5) / n);
                q.weight.push_back(0.7 / n);
                q.chord.push_back(0.1);
            }
            sys.add(q);
        }
        std::vector<WakePoint> p;
        Vec G;
        state(0.0, p, G);
        sys.start(p, 0.0);
        sys.steady_step(p, G, 1.0, 1.0, 1);  // circulation of the layers
        const int steps = 90;
        for (int i = 1; i <= steps; ++i) {
            state(i * h, p, G);
            sys.accept(p, G, h, 1);
        }
        double e = 0.0, eg = 0.0, start = 0.0;
        WakeSystem fresh = sys;
        fresh.start(p, steps * h);
        for (int b = 0; b < B; ++b) {
            const WakeLine &l = sys.lines[b], &f = fresh.lines[b];
            for (int k = 0; k <= l.K; ++k) {
                const Eigen::Matrix3d Rk = rotmat(V(-Om * l.age(k) * axis));
                for (int i = 0; i <= n; ++i) {
                    const V x = (1.0 - l.ew[i]) * p[l.pts[l.ej[i]]].x + l.ew[i] * p[l.pts[l.ej[i] + 1]].x;
                    const V c0 = p[B * n].x;
                    const V exact = c0 - l.age(k) * (vc - air) + Rk * (x - c0);
                    e = std::max(e, (Eigen::Map<const V>(l.node(k, i)) - exact).norm());
                    start = std::max(start, (Eigen::Map<const V>(f.node(k, i)) - exact).norm());
                }
                for (int j = 0; j < n; ++j)
                    eg = std::max(eg, std::fabs(l.g[k * n + j] - (1.0 + 0.3 * j + 0.2 * std::sin(wG * (steps * h -
                                                                                                 l.age(k))))));
            }
        }
        std::printf("   %-45s layers after 1.5 lengths of the wake within %.1e R, their circulations within %.1e; "
                    "at the start %.1e\n", (std::string(name[c]) + ":").c_str(), e, eg / 0.2, start);
        worst = std::max({worst, e, 1e10 * start});
        wg = std::max(wg, eg / 0.2);
    }
    check("the transport of a rigid wake and of its circulation gives their exact values (1e-3 of the radius and of "
          "the amplitude), the start the exact positions (1e-13)", worst < 1e-3 && wg < 1e-3);
}

// ------------------------------------------------------------------------------------------------- 3
static const char* kStiff =
    "@SECTION_DEFINITION { @SECTION_NAME {STIFF} { @AXIAL_STIFFNESS {1e10} @SHEAR_STIFFNESS {1e10, 1e10}\n"
    "    @TORSIONAL_STIFFNESS {1e8} @BENDING_STIFFNESS {1e8, 1e8} @MASS_PER_LENGTH {1}\n"
    "    @MASS_MOMENTS_OF_INERTIA {1e-4, 1e-4} } }\n";
static const char* kPlate = "@AIRFOIL_DEFINITION { @AIRFOIL_NAME {PLATE} { @FILES {../data/flat_plate.c81} } }\n";
static const char* kStatic =
    "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {STEADY} { @ANALYSIS_TYPE {STATIC} @RELATIVE_TOLERANCE {1e-13} } }\n";
static const double kRho = 1.2, kSpeed = 50.0;

// chord of a wing of the span 1 at the fraction x of its half span
static double chord_of(const std::string& planform, double ar, double x) {
    return planform == "elliptic" ? 4.0 / (kPi * ar) * std::sqrt(1.0 - x * x) : 1.0 / ar;
}
// flat wing of the span 1 along y through the point p in an air stream along -x: a left half from its tip to its root
// and a right half from its root to its tip, the root held at its node, ne elements with 4 points each per half
static std::string wing(const std::string& planform, double ar, int ne, const std::string& options,
                        const std::string& incidence, const std::string& root = "@FIXED {YES}") {
    std::vector<double> s, w, c;
    gauss_points(ne, s, w);
    for (double x : s) c.push_back(chord_of(planform, ar, x));
    std::vector<double> sl(s.rbegin(), s.rend()), cl(c.rbegin(), c.rend());
    for (double& x : sl) x = 1.0 - x;
    const std::string common = " @AIRFOIL_NAME {PLATE} @AIR_DENSITY {1.2} @SPEED_OF_SOUND {340}\n"
                               "        @AIR_VELOCITY {-50, 0, 0} @PITCH {" + incidence + "} " + options + "\n";
    const std::string beam = "@NUMBER_OF_ELEMENTS {" + std::to_string(ne) +
                             "} @SECTION_NAME {STIFF} @ORIENTATION {1, 0, 0} }\n";
    return "@NODE_DEFINITION { @NODE_NAME {LTIP} { @POSITION {0, -0.5, 0} }\n"
           "    @NODE_NAME {ROOT} { @POSITION {0, 0, 0} " + root + " } @NODE_NAME {RTIP} { @POSITION {0, 0.5, 0} } }\n"
           "@BEAM_DEFINITION {\n    @BEAM_NAME {LW} { @NODES {LTIP, ROOT} " + beam +
           "    @BEAM_NAME {RW} { @NODES {ROOT, RTIP} " + beam + "}\n" +
           "@WING_DEFINITION {\n    @WING_NAME {LEFT} { @BEAMS {LW}" + common + "        @STATIONS {" + list(sl) +
           "} @WEIGHTS {" + list(w) + "} @STATION_CHORDS {" + list(cl) + "} }\n" +
           "    @WING_NAME {RIGHT} { @BEAMS {RW}" + common + "        @STATIONS {" + list(s) + "} @WEIGHTS {" +
           list(w) + "} @STATION_CHORDS {" + list(c) + "} }\n}\n";
}
static const char* kWingSensors =
    "@SENSOR_DEFINITION { @SENSOR_NAME {LEFT} { @SENSOR_TYPE {WING} @OBJECT_NAME {LEFT} }\n"
    "    @SENSOR_NAME {RIGHT} { @SENSOR_TYPE {WING} @OBJECT_NAME {RIGHT} } }\n";
static const char* kRigidWake = "@INFLOW {FREE_WAKE} @WAKE_GEOMETRY {RIGID}";

static void case_wings() {
    std::printf("3. wings against the lifting-line equation\n");
    const Lines ref = reference("wing");
    const double al = 0.5 * kDeg, q = 0.5 * kRho * kSpeed * kSpeed;
    double lift = 0.0, drag = 0.0, circ = 0.0, side = 0.0;
    double coarse[3] = {0.0, 0.0, 0.0};
    for (const std::vector<std::string>& w : ref) {
        const std::string planform = w[0];
        const double ar = num(w[1]), CL = num(w[3]) * al, CD = num(w[4]) * al * al, S = 1.0 / ar;
        std::vector<double> A;
        for (size_t i = 5; i < w.size(); ++i) A.push_back(num(w[i]) * al);
        for (int ne : {2, 4, 8}) {
            const Results r = run(std::string(kStiff) + kPlate + wing(planform, ar, ne, kRigidWake, "0.5 * DEG") +
                                  kWingSensors + kStatic);
            const Row& a = r.last("STEADY");
            const double L = -(a.at("LEFT.F3") + a.at("RIGHT.F3")) / (q * S);
            const double D = -(a.at("LEFT.F1") + a.at("RIGHT.F1")) / (q * S);
            double big = 0.0, d = 0.0;
            for (size_t j = 0; j < r.s.size(); ++j) {
                const double th = std::acos(1.0 - 2.0 * r.s[j] / r.length);
                double g = 0.0;
                for (size_t i = 0; i < A.size(); ++i) g += 2.0 * kSpeed * A[i] * std::sin((2 * i + 1) * th);
                big = std::max(big, std::fabs(g));
                d = std::max(d, std::fabs(r.G[int(j)] - g));
            }
            const double sym = std::fabs(a.at("LEFT.F3") / a.at("RIGHT.F3") - 1.0);
            std::printf("   %-11s aspect ratio %2.0f, %d elements per half: lift %+.3f percent, induced drag %+.3f "
                        "percent, circulation within %.3f percent; left and right alike within %.1e\n",
                        planform.c_str(), ar, ne, 100.0 * rel(L, CL), 100.0 * rel(D, CD), 100.0 * d / big, sym);
            double* e = ne == 4 ? nullptr : coarse;
            if (ne == 4) {
                lift = std::max(lift, std::fabs(rel(L, CL)));
                drag = std::max(drag, std::fabs(rel(D, CD)));
                circ = std::max(circ, d / big);
                side = std::max(side, sym);
            } else if (ne == 8 && planform == "rectangular") {
                e[0] = std::max(e[0], std::fabs(rel(L, CL)));
                e[1] = std::max(e[1], std::fabs(rel(D, CD)));
                e[2] = std::max(e[2], d / big);
            }
        }
    }
    check("4 elements with 4 points per half give the lift within 0.4 percent, the induced drag within 0.7 percent and "
          "the circulation within 1 percent of its largest value", lift < 4e-3 && drag < 7e-3 && circ < 0.01);
    check("the left and the right half have the same lift (1e-9), and twice the elements reduce the three errors of "
          "the rectangular wings", side < 1e-9 && coarse[0] < lift && coarse[1] < drag && coarse[2] < circ);
}

// ------------------------------------------------------------------------------------------------- 4
static void case_downwash() {
    std::printf("4. velocity around a wing\n");
    const Lines ref = reference("downwash");
    const double al = 0.5 * kDeg;
    // the reference has x along the stream and z along the lift: -x and -z of the deck
    std::string nodes = "@NODE_DEFINITION {\n", joints = "@JOINT_DEFINITION {\n", sensors = "@SENSOR_DEFINITION {\n";
    for (size_t k = 0; k < ref.size(); ++k) {
        const std::string n = "P" + std::to_string(k);
        nodes += "    @NODE_NAME {" + n + "} { @POSITION {" + list({-num(ref[k][0]), num(ref[k][1]), -num(ref[k][2])}) +
                 "} }\n";
        joints += "    @JOINT_NAME {" + n + "} { @JOINT_TYPE {CLAMP} @NODES {GROUND, " + n + "} }\n";
        sensors += "    @SENSOR_NAME {" + n + "} { @SENSOR_TYPE {WAKE_VELOCITY} @OBJECT_NAME {" + n + "} }\n";
    }
    const std::string fine = std::string(kRigidWake) + " @CORE_RADIUS {1e-3} @WAKE_LENGTH {3} @WAKE_STEPS {60}";
    const std::string base = std::string(kStiff) + kPlate + nodes + "}\n" + joints + "}\n" + sensors + "}\n";
    double worst = 0.0, big = 0.0;
    const Results r = run(base + wing("elliptic", 8.0, 8, fine, "0.5 * DEG") + kStatic);
    const Results c = run(base + wing("elliptic", 8.0, 8, kRigidWake, "0.5 * DEG") + kStatic);
    for (size_t k = 0; k < ref.size(); ++k) {
        const std::string n = "P" + std::to_string(k) + ".v";
        const Eigen::Vector3d exact(-num(ref[k][3]), num(ref[k][4]), -num(ref[k][5]));
        auto got = [&](const Results& q) -> Eigen::Vector3d {
            const Row& a = q.last("STEADY");
            return Eigen::Vector3d(a.at(n + "1"), a.at(n + "2"), a.at(n + "3")) / (kSpeed * al);
        };
        const double e = (got(r) - exact).norm(), f = (got(c) - exact).norm();
        std::printf("   x %5.2f y %5.2f z %5.2f: velocity %+.4f %+.4f %+.4f of V times the incidence, difference %.4f; "
                    "with the default core %.4f\n", num(ref[k][0]), num(ref[k][1]), num(ref[k][2]), -exact[0], exact[1],
                    -exact[2], e, f);
        worst = std::max(worst, e);
        big = std::max(big, exact.norm());
    }
    check("the wake of an elliptic wing induces the velocity of its vortex sheet at 8 points (0.5 percent of the "
          "largest value)", worst < 5e-3 * big);
    // tail surface with a chord so small that its own circulation has no effect
    const Lines at1 = {ref[1]};
    const std::string tail =
        "@NODE_DEFINITION { @NODE_NAME {T1} { @POSITION {" + list({-num(at1[0][0]), -0.01, -num(at1[0][2])}) +
        "} @FIXED {YES} } @NODE_NAME {T2} { @POSITION {" + list({-num(at1[0][0]), 0.01, -num(at1[0][2])}) + "} } }\n" +
        "@BEAM_DEFINITION { @BEAM_NAME {T} { @NODES {T1, T2} @NUMBER_OF_ELEMENTS {1} @SECTION_NAME {STIFF}\n"
        "    @ORIENTATION {1, 0, 0} } }\n"
        "@WING_DEFINITION { @WING_NAME {TAIL} { @BEAMS {T} @AIRFOIL_NAME {PLATE} @AIR_VELOCITY {-50, 0, 0}\n"
        "    @INFLOW {FREE_WAKE} @WAKE_GEOMETRY {RIGID} @NUMBER_OF_STATIONS {2} @CHORD {0, 1e-6, 1, 1e-6}\n"
        "    @PITCH {1 * DEG} } }\n"
        "@SENSOR_DEFINITION { @SENSOR_NAME {TAIL} { @SENSOR_TYPE {WING_STATION} @OBJECT_NAME {TAIL} @STATION {1} } }\n";
    const Results t = run(std::string(kStiff) + kPlate + wing("elliptic", 8.0, 8, fine, "0.5 * DEG") + tail + kStatic);
    const double eps = 1.0 * kDeg - t.last("STEADY").at("TAIL.alpha"), exact = -num(at1[0][5]) * al;
    std::printf("   tail surface at %s spans behind the wing: downwash angle %.6f deg, %.6f deg from the reference "
                "(%+.2f percent)\n", at1[0][0].c_str(), eps / kDeg, exact / kDeg, 100.0 * rel(eps, exact));
    check("the wake of the wing lowers the angle of attack of a tail surface by the downwash angle (0.05 percent)",
          std::fabs(rel(eps, exact)) < 5e-4);

    // two lines with given circulations: the drag of each depends on the distance along the stream, the sum does not
    const double span[2] = {1.0, 0.8};
    double sum0 = 0.0, change = 0.0, lo = 1e300, hi = -1e300;
    std::vector<double> s, w;
    gauss_points(8, s, w);
    const int n = int(s.size());
    for (double dx : {0.0, 0.2, 0.5, 1.0, 3.0}) {
        WakeSystem sys;
        sys.clear(2 * n);
        sys.v_air = Eigen::Vector3d(-kSpeed, 0.0, 0.0);
        std::vector<WakePoint> p(2 * n);
        Vec G(2 * n);
        for (int b = 0; b < 2; ++b) {
            WakeLine q;
            q.name = "wing";
            q.group = b;
            q.length = span[b];
            q.opt.free_geometry = false;
            q.opt.core = 1e-3;
            for (int j = 0; j < n; ++j) {
                q.pts.push_back(b * n + j);
                q.s.push_back(span[b] * s[j]);
                q.weight.push_back(span[b] * w[j]);
                q.chord.push_back(0.1);
                p[b * n + j].x = Eigen::Vector3d(b ? -dx : 0.0, span[b] * (s[j] - 0.5) + 0.1 * b, b ? -0.15 : 0.0);
                G[b * n + j] = std::sqrt(s[j] * (1.0 - s[j])) * (b ? 1.4 - 0.8 * s[j] : 1.0);
            }
            sys.add(q);
        }
        p.resize(2 * n + 2);
        sys.start(p, 0.0);
        sys.steady_influence(p, 1);
        const Vec v = sys.A * G;
        double D[2] = {0.0, 0.0};
        for (int b = 0; b < 2; ++b)
            for (int j = 0; j < n; ++j) D[b] += kRho * G[b * n + j] * v[3 * (b * n + j) + 2] * span[b] * w[j];
        if (dx == 0.0) sum0 = D[0] + D[1];
        std::printf("   second wing %.1f spans downstream: induced drag %.5f + %.5f = %.5f N (%+.4f percent)\n", dx,
                    D[0], D[1], D[0] + D[1], 100.0 * rel(D[0] + D[1], sum0));
        change = std::max(change, std::fabs(rel(D[0] + D[1], sum0)));
        lo = std::min(lo, D[0]);
        hi = std::max(hi, D[0]);
    }
    check("the sum of the induced drags of two wings with given circulations does not depend on their distance along "
          "the stream (0.02 percent; the drag of the first one varies by more than 20 percent)",
          change < 2e-4 && hi - lo > 0.2 * hi);
}

// ------------------------------------------------------------------------------------------------- 5
static void case_oscillation() {
    std::printf("5. oscillating wing of a very high aspect ratio against Theodorsen's function\n");
    double worst[3] = {0.0, 0.0, 0.0}, none = 0.0;
    int at = 0;
    for (double k : {0.05, 0.1, 0.2}) {
        // chord 1, half span 5000: pitch A (1 - cos wt) / 2 about the line, 10 wave lengths of wake in 24 cells each
        const double w = k * kSpeed / 0.5, wave = 2.0 * kPi * kSpeed / w;
        auto text = [&](const std::string& inflow) {
            std::string joints;
            for (const char* n : {"LTIP", "ROOT", "RTIP"})
                joints += std::string("    @JOINT_NAME {") + n + "} { @JOINT_TYPE {REVOLUTE} @NODES {GROUND, " + n +
                          "} @AXIS {0, 1, 0}\n        @PRESCRIBED_ROTATION {0.25 * DEG * (1 - cos(W * t))} }\n";
            std::string s = "@PARAMETERS { @W {" + g17(w) + "} }\n" + kStiff + kPlate +
                "@NODE_DEFINITION { @NODE_NAME {LTIP} { @POSITION {0, -5000, 0} } @NODE_NAME {ROOT} { @POSITION {0, 0, "
                "0} }\n    @NODE_NAME {RTIP} { @POSITION {0, 5000, 0} } }\n@JOINT_DEFINITION {\n" + joints + "}\n" +
                "@BEAM_DEFINITION {\n";
            const std::string beam = "@NUMBER_OF_ELEMENTS {1} @SECTION_NAME {STIFF} @ORIENTATION {1, 0, 0} }\n";
            s += "    @BEAM_NAME {LW} { @NODES {LTIP, ROOT} " + beam;
            s += "    @BEAM_NAME {RW} { @NODES {ROOT, RTIP} " + beam + "}\n@WING_DEFINITION {\n";
            for (const char* n : {"LW", "RW"})
                s += std::string("    @WING_NAME {") + n + "} { @BEAMS {" + n + "} @AIRFOIL_NAME {PLATE} " +
                     "@AIR_VELOCITY {-50, 0, 0}\n        @NUMBER_OF_STATIONS {2} @CHORD {0, 1, 1, 1} " +
                     "@UNSTEADY_AIRLOADS {YES} " + inflow + " }\n";
            return s + "}\n@SENSOR_DEFINITION { @SENSOR_NAME {S} { @SENSOR_TYPE {WING_STATION} @OBJECT_NAME {RW} "
                       "@STATION {1} } }\n@ANALYSIS_DEFINITION { @ANALYSIS_NAME {RUN} { @ANALYSIS_TYPE {TIME}\n"
                       "    @TIME_STEP {2 * PI / W / 72} @FINAL_TIME {12 * PI / W} } }\n";
        };
        auto harmonic = [&](const Results& r) {  // first harmonic of the lift coefficient over the last period
            const std::vector<Row>& q = r.rows.at("RUN");
            cplx a = 0.0;
            for (size_t i = q.size() - 72; i < q.size(); ++i)
                a += q[i].at("S.cl") * std::exp(cplx(0.0, -w * q[i].at("time"))) / 36.0;
            return a;
        };
        const std::string wake = "@INFLOW {FREE_WAKE} @WAKE_GEOMETRY {RIGID} @WAKE_LENGTH {" + g17(10.0 * wave) +
                                 "} @WAKE_STEPS {240}";
        const cplx c = harmonic(run(text(wake))) / harmonic(run(text("")));
        const cplx f = harmonic(run(text(wake + " @SHED_VORTICITY {NO}"))) / harmonic(run(text("")));
        const cplx H0(std::cyl_bessel_j(0.0, k), -std::cyl_neumann(0.0, k));
        const cplx H1(std::cyl_bessel_j(1.0, k), -std::cyl_neumann(1.0, k));
        const cplx C = H1 / (H1 + cplx(0.0, 1.0) * H0);
        std::printf("   reduced frequency %.2f: lift deficiency %.4f %+.4fi, Theodorsen %.4f %+.4fi, difference %.4f; "
                    "without shed vorticity %.4f %+.4fi\n", k, c.real(), c.imag(), C.real(), C.imag(), std::abs(c - C),
                    f.real(), f.imag());
        worst[at++] = std::abs(c - C);
        none = std::max(none, std::abs(f - 1.0));
    }
    check("the shed vorticity gives the lag of the circulatory lift: C(k) within 0.005, 0.01 and 0.02 at the reduced "
          "frequencies 0.05, 0.1 and 0.2, and no lag without it (1e-3)",
          worst[0] < 5e-3 && worst[1] < 0.01 && worst[2] < 0.02 && none < 1e-3);
}

// ------------------------------------------------------------------------------------------------- 6
static std::string g_deck;  // text of propeller.rdk
static const char* kParameters =
    "@PARAMETERS {\n"
    "    @OMEGA {1591 * RPM} @THETA {38.374 * DEG} @V {122.95934547856881} @RHO {0.5489454393872284}\n"
    "    @A_SOUND {309.66953612520558} @R_TIP {1.4} @R_ROOT {0.21} @L {R_TIP - R_ROOT}\n"
    "}\n";
static const char* kTurningFrame = "@ENVIRONMENT { @FRAME_ANGULAR_VELOCITY {OMEGA, 0, 0} }\n";
static const char* kShortWake = "@INFLOW {FREE_WAKE} @WAKE_REVOLUTIONS {1} @WAKE_STEPS_PER_REVOLUTION {24}";

static std::string propeller(const std::string& inflow, const std::string& more = "@PITCH {THETA}",
                             const std::string& sections = "R_ROOT + 0.25 * L, S2, R_ROOT + 0.75 * L, S3") {
    return "@PROPELLER_DEFINITION {\n    @PROPELLER_NAME {PROP} {\n"
           "        @AXIS {1, 0, 0} @NUMBER_OF_BLADES {3} @RADIUS {R_TIP} @ROOT_RADIUS {R_ROOT}\n"
           "        @SECTIONS {" + sections + "}\n        " + more + "\n" +
           "        @AIR_DENSITY {RHO} @SPEED_OF_SOUND {A_SOUND} @AIR_VELOCITY {-V, 0, 0} @AIRFOIL_NAME {NACA16}\n"
           "        @ELEMENTS_PER_BLADE {2} @STATIONS_PER_ELEMENT {4} " + inflow + "\n" + block_of(g_deck, "@CHORD") +
           block_of(g_deck, "@TWIST") +
           "        @THICKNESS_RATIO {R_ROOT, 20, R_ROOT + 0.25 * L, 13, R_ROOT + 0.6 * L, 9, R_TIP, 6}\n    }\n}\n";
}
static std::string propeller_head(const char* frame = kTurningFrame) {
    return std::string(kParameters) + frame + block_of(g_deck, "@SECTION_DEFINITION") + kStiff +
           block_of(g_deck, "@AIRFOIL_DEFINITION");
}
static const char* kPropSensors =
    "@SENSOR_DEFINITION { @SENSOR_NAME {PROP} { @SENSOR_TYPE {ROTOR} @OBJECT_NAME {PROP} }\n"
    "    @SENSOR_NAME {W} { @SENSOR_TYPE {ROTOR_STATION_WAKE} @OBJECT_NAME {PROP} @BLADE {2} @STATION {6} } }\n";

// blades with the section STIFF on a hub that turns in the inertial frame
static const char* kStiffBlades = "R_ROOT, STIFF, R_TIP, STIFF";
static const char* kHub =
    "@NODE_DEFINITION { @NODE_NAME {HUB} { @POSITION {0, 0, 0} } }\n"
    "@RIGID_BODY_DEFINITION { @RIGID_BODY_NAME {HUB} { @NODE_NAME {HUB} @MASS {25} @INERTIA {5, 3, 3} } }\n"
    "@JOINT_DEFINITION { @JOINT_NAME {SHAFT} { @JOINT_TYPE {REVOLUTE} @NODES {GROUND, HUB} @AXIS {1, 0, 0}\n"
    "    @PRESCRIBED_ROTATION {OMEGA * t} } }\n";
static const char* kSpin =
    "@INITIAL_MOTION_DEFINITION { @INITIAL_MOTION_NAME {SPIN} { @OBJECTS {HUB, PROP}\n"
    "    @ANGULAR_VELOCITY {OMEGA, 0, 0} } }\n";

// a small wing behind the propeller; one end of its beam is fixed
static std::string wing_behind(const std::string& section, const std::string& options, int stations) {
    return "@NODE_DEFINITION { @NODE_NAME {T1} { @POSITION {-1, 0.3, 0.1} @FIXED {YES} }\n"
           "    @NODE_NAME {T2} { @POSITION {-1, 1.1, 0.1} } }\n"
           "@BEAM_DEFINITION { @BEAM_NAME {T} { @NODES {T1, T2} @NUMBER_OF_ELEMENTS {1} @SECTION_NAME {" + section +
           "}\n    @ORIENTATION {1, 0, 0} } }\n"
           "@WING_DEFINITION { @WING_NAME {TAIL} { @BEAMS {T} @AIRFOIL_NAME {NACA16} @THICKNESS_RATIO {0, 9, 1, 9}\n"
           "    @AIR_VELOCITY {-V, 0, 0} @INFLOW {FREE_WAKE} @NUMBER_OF_STATIONS {" + std::to_string(stations) +
           "} @CHORD {0, 0.3, 1, 0.2}\n    @PITCH {3 * DEG}" + options + " } }\n";
}

static void case_propeller() {
    std::printf("6. propeller\n");
    const std::string march =
        "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {MARCH} { @ANALYSIS_TYPE {TIME} @TIME_STEP {3 * DEG / OMEGA}\n"
        "    @FINAL_TIME {360 * DEG / OMEGA} } }\n";
    const std::string text = propeller_head() + propeller(kShortWake) + kPropSensors + kStatic + march;
    const Results a = run(text);
    const Row& s = a.last("STEADY");
    double dT = 0.0, dQ = 0.0;
    for (const Row& q : a.rows.at("MARCH")) {
        dT = std::max(dT, std::fabs(rel(q.at("PROP.thrust"), s.at("PROP.thrust"))));
        dQ = std::max(dQ, std::fabs(rel(q.at("PROP.torque"), s.at("PROP.torque"))));
    }
    std::printf("   steady state: thrust %.3f N, torque %.3f N m; a time analysis of one revolution from it stays "
                "within %.1e and %.1e\n", s.at("PROP.thrust"), s.at("PROP.torque"), dT, dQ);
    check("a time analysis that starts from the steady state with its free wake stays there (0.2 percent of thrust and "
          "torque)", dT < 2e-3 && dQ < 2e-3 && a.rows.at("MARCH").size() == 121);

    // stiff blades on a hub that turns in the inertial frame
    const double T = run(propeller_head() + propeller(kShortWake, "@PITCH {THETA}", kStiffBlades) + kPropSensors +
                         kStatic).last("STEADY").at("PROP.thrust");
    const std::string turning =
        kHub + propeller(kShortWake, "@PITCH {THETA} @HUB_NODE {HUB}", kStiffBlades) + kPropSensors + kSpin;
    const Results i = run(propeller_head("") + turning + march);
    double e = 0.0, wave = 0.0;
    const std::vector<Row>& q = i.rows.at("MARCH");
    for (const Row& r : q) e = std::max(e, std::fabs(rel(r.at("PROP.thrust"), T)));
    wave = std::hypot(q.back().at("PROP.F2"), q.back().at("PROP.F3")) / T;
    std::printf("   stiff blades: thrust %.3f N in the turning frame; on a hub that turns in the inertial frame within "
                "%.1e over one revolution, force across the axis %.1e of the thrust\n", T, e, wave);
    check("the propeller has the same thrust in the turning and in the inertial frame (0.5 percent)",
          e < 5e-3 && wave < 1e-6);

    // after a static analysis with the blades at rest in the stream; needs the speed of rotation for the wake
    const bool rest = refused(propeller_head("") + turning + kStatic + march, "no reference speed");
    const std::string moving = replaced(march, "@ANALYSIS_TYPE {TIME}", "@ANALYSIS_TYPE {TIME} @INITIAL_MOTIONS {YES}");
    const Results j = run(propeller_head("") + replaced(turning, kShortWake, std::string(kShortWake) +
                                                        " @WAKE_REFERENCE_SPEED {OMEGA}") + kStatic + moving);
    double first = 0.0, after = 0.0;
    for (size_t k = 0; k < q.size(); ++k) {
        double& d = 2 * k < q.size() ? first : after;
        d = std::max(d, std::fabs(rel(j.rows.at("MARCH")[k].at("PROP.thrust"), q[k].at("PROP.thrust"))));
    }
    std::printf("   blades at rest: thrust %.3f N in a static analysis; the time analysis after it within %.1e of the "
                "one without it, %.1e in the second half of the revolution\n", j.last("STEADY").at("PROP.thrust"),
                first, after);
    check("a static analysis with the blades at rest needs a reference speed; the wakes of a time analysis after it "
          "start with the motion (1e-5)", rest && j.last("STEADY").at("PROP.thrust") < 0.0 && after < 1e-5);

    // air across the axis: moving air or a moving frame; the momenta of the blades contain the velocity of the frame,
    // whose components turn in the axes of the blades: difference of second order in the time step
    double frame[2] = {0.0, 0.0}, across = 0.0;
    for (int n : {0, 1}) {
        const std::string third = replaced(replaced(march, "{360 * DEG / OMEGA}", "{120 * DEG / OMEGA}"),
                                           "{3 * DEG / OMEGA}", n ? "{1.5 * DEG / OMEGA}" : "{3 * DEG / OMEGA}");
        const Results u = run(propeller_head("") + replaced(turning, "{-V, 0, 0}", "{-V, 12, -8}") + third);
        const Results w = run(propeller_head("@ENVIRONMENT { @FRAME_VELOCITY {V, -12, 8} }\n") +
                              replaced(replaced(turning, "{-V, 0, 0}", "{0, 0, 0}"), "@ANGULAR_VELOCITY {OMEGA, 0, 0}",
                                       "@ANGULAR_VELOCITY {OMEGA, 0, 0} @VELOCITY {V, -12, 8}") + third);
        for (size_t k = 0; k < u.rows.at("MARCH").size(); ++k)
            for (const char* c : {"PROP.F1", "PROP.F2", "PROP.F3", "PROP.M1", "PROP.M2", "PROP.M3"}) {
                const double x = u.rows.at("MARCH")[k].at(c);
                frame[n] = std::max(frame[n], std::fabs(w.rows.at("MARCH")[k].at(c) - x) / T);
                if (c[5] == 'F' && c[6] != '1') across = std::max(across, std::fabs(x) / T);
            }
    }
    std::printf("   air across the axis: moving air and moving frame within %.1e of the thrust, with half the time "
                "step %.1e; force across the axis up to %.2f of the thrust\n", frame[0], frame[1], across);
    check("moving air and a moving frame give the same loads (2e-4 of the thrust) with a difference of second order in "
          "the time step", frame[0] < 2e-4 && frame[0] > 3.0 * frame[1] && across > 0.1);

    // mirror image, another axis
    std::string left = replaced(text, "{OMEGA, 0, 0}", "{-OMEGA, 0, 0}");
    left = replaced(left, "@NUMBER_OF_BLADES {3}", "@NUMBER_OF_BLADES {3} @ROTATION {LEFT}");
    std::string turned = replaced(text, "{OMEGA, 0, 0}", "{0.6 * OMEGA, 0, 0.8 * OMEGA}");
    turned = replaced(turned, "@AXIS {1, 0, 0}", "@AXIS {3, 0, 4} @CENTER {1.2, 0, 1.6} @FIRST_BLADE {1, 1, 1}");
    turned = replaced(turned, "{-V, 0, 0}", "{-0.6 * V, 0, -0.8 * V}");
    const Results m = run(left), o = run(turned);
    double dm = 0.0, dt = 0.0;
    for (const char* an : {"STEADY", "MARCH"})
        for (size_t j = 0; j < a.rows.at(an).size(); ++j)
            for (const char* c : {"PROP.thrust", "PROP.torque", "W.circulation"}) {
                const double x = a.rows.at(an)[j].at(c);
                dm = std::max(dm, std::fabs(std::fabs(m.rows.at(an)[j].at(c) / x) - 1.0));
                dt = std::max(dt, std::fabs(rel(o.rows.at(an)[j].at(c), x)));
            }
    std::printf("   left-handed propeller within %.1e, another axis, center and first blade within %.1e, in both "
                "analyses\n", dm, dt);
    check("the mirrored propeller and one about another axis have the same loads and circulations (1e-6)",
          dm < 1e-6 && dt < 1e-6);
    const Results p = run(text, 4);
    double dp = 0.0;
    for (const char* an : {"STEADY", "MARCH"})
        for (size_t j = 0; j < a.rows.at(an).size(); ++j)
            for (const auto& kv : a.rows.at(an)[j])
                dp = std::max(dp, std::fabs(kv.second - p.rows.at(an)[j].at(kv.first)));
    std::printf("   4 threads against one: largest difference of all sensors %.1e\n", dp);
    check("the results do not depend on the number of threads", dp == 0.0);

    // hover: the old part of the wake becomes disordered; the far wake that continues it stays away from the disk
    std::string hover = propeller_head("") + kHub +
                        propeller("@INFLOW {FREE_WAKE} @WAKE_REVOLUTIONS {4} @WAKE_STEPS_PER_REVOLUTION {18}",
                                  "@PITCH {THETA} @HUB_NODE {HUB}") + kPropSensors + kSpin +
                        replaced(replaced(march, "{3 * DEG / OMEGA}", "{20 * DEG / OMEGA}"), "{360 * DEG / OMEGA}",
                                 "{12 * 360 * DEG / OMEGA}");
    hover = replaced(replaced(hover, "{38.374 * DEG}", "{20 * DEG}"), "@V {122.95934547856881}", "@V {0}");
    hover = replaced(replaced(hover, "@ELEMENTS_PER_BLADE {2}", "@ELEMENTS_PER_BLADE {1}"), "{6}", "{3}");
    const Results hv = run(hover, 4);
    std::vector<double> sorted;
    for (const Row& r : hv.rows.at("MARCH")) sorted.push_back(r.at("PROP.thrust"));
    std::sort(sorted.begin(), sorted.end());
    const double median = sorted[sorted.size() / 2];
    std::printf("   hover with a wake of four revolutions: thrust %.0f N, over 12 revolutions between %+.1f and %+.1f "
                "percent\n", median, 100.0 * rel(sorted.front(), median), 100.0 * rel(sorted.back(), median));
    check("the thrust in hover varies by less than 5 percent", sorted.front() > 0.95 * median &&
                                                               sorted.back() < 1.05 * median && sorted.size() == 217);

    // run-up from rest in still air: the end of the wake is near the disk when the far wake becomes strong
    std::string rise = propeller_head("") + replaced(kHub, "{OMEGA * t}", "{OMEGA * rampint(t, 0, 0.3)}") +
                       propeller("@INFLOW {FREE_WAKE} @WAKE_STEPS_PER_REVOLUTION {18} @WAKE_REFERENCE_SPEED {OMEGA}",
                                 "@PITCH {THETA} @HUB_NODE {HUB}") + kPropSensors +
                       replaced(replaced(march, "{3 * DEG / OMEGA}", "{10 * DEG / OMEGA}"), "{360 * DEG / OMEGA}",
                                "{0.105}");
    rise = replaced(replaced(rise, "{38.374 * DEG}", "{30 * DEG}"), "@V {122.95934547856881}", "@V {0}");
    const Results rs = run(rise);
    const std::vector<Row>& up = rs.rows.at("MARCH");
    const double end = up.back().at("PROP.thrust");
    double least = 1.0, most = 0.0;
    for (size_t k = 1; k < up.size(); ++k) {
        const double d = (up[k].at("PROP.thrust") - up[k - 1].at("PROP.thrust")) / end;
        least = std::min(least, d);
        most = std::max(most, d);
    }
    std::printf("   run-up from rest: thrust %.1f N after 0.105 s; it changes in one step by %.1e to %.1e of this "
                "value\n", end, least, most);
    check("the thrust grows in every step of a run-up in still air by less than 3 percent of its last value",
          least > -1e-3 && most < 0.03 && end > 0.0);
}

// ------------------------------------------------------------------------------------------------- 7
// largest difference, relative to the largest entry of each column, between the assembled derivatives and central
// differences at a random state
static double jacobian_error(const Model& m, unsigned seed) {
    std::mt19937 gen(seed);
    std::uniform_real_distribution<double> u(-1.0, 1.0);
    const int n = m.ndof;
    Vec y(n), yd(n);
    for (int i = 0; i < n; ++i) {
        y[i] = 0.3 * u(gen);
        yd[i] = 0.5 * u(gen);
    }
    const double ce = 0.9, cy = 0.7, cyd = 40.0, h = 1e-5;
    Vec r;
    Triplets trip;
    assemble(m, y, y, yd, ce, cy, cyd, 0.8, r, &trip);
    Eigen::MatrixXd J = Eigen::MatrixXd::Zero(n, n);
    for (const auto& t : trip) J(t.row(), t.col()) += t.value();
    double worst = 0.0;
    for (int k = 0; k < n; ++k) {
        Vec rp, rm;
        for (double s : {h, -h}) {
            Vec y1 = y, ya = y, yda = yd;
            y1[k] += ce * s;
            ya[k] += cy * s;
            yda[k] += cyd * s;
            assemble(m, y1, ya, yda, ce, cy, cyd, 0.8, s > 0.0 ? rp : rm, nullptr);
        }
        const Vec fd = (rp - rm) / (2.0 * h);
        const double size = std::max(J.col(k).cwiseAbs().maxCoeff(), 1e-12);
        worst = std::max(worst, (fd - J.col(k)).cwiseAbs().maxCoeff() / size);
    }
    return worst;
}
static void case_derivatives() {
    std::printf("7. derivatives of the equations\n");
    double worst = 0.0;
    for (const char* stall : {"", " @DYNAMIC_STALL {SNEL}", " @DYNAMIC_STALL {ONERA}"}) {
        std::string prop = replaced(propeller(std::string(kShortWake) + " @UNSTEADY_AIRLOADS {YES}" + stall),
                                    "@STATIONS_PER_ELEMENT {4}", "@STATIONS_PER_ELEMENT {1}");
        deck::BuiltModel b = deck::build_model(
            deck::parse_text(propeller_head() + prop + wing_behind("STIFF", stall, 2), g_tests + kDeckName));
        Vec y, yd;
        deck::initial_state(b, y, yd, 1.0, true, false);
        const std::vector<WakePoint> p = wake_points(b.m, y, true);  // lines at rest in the turning frame
        b.m.wake.start(p, 0.0);
        b.m.wake.steady_step(p, Vec::LinSpaced(b.m.wake.npoints(), 1.0, 3.0), 1.0, 0.3, 1);
        b.m.wake.predict(1e-4, 1);
        double e = 0.0;
        for (unsigned seed : {1u, 2u}) e = std::max(e, jacobian_error(b.m, seed));
        std::printf("   %-24s %d unknowns, %d points with a wake: difference from central differences %.1e\n",
                    *stall ? stall + 1 : "without dynamic stall", b.m.ndof, b.m.wake.npoints(), e);
        worst = std::max(worst, e);
    }
    check("the derivatives of the equations with a wake are those of central differences (2e-5)", worst < 2e-5);
}

// ------------------------------------------------------------------------------------------------- 8
static void case_analyses() {
    std::printf("8. propeller point, modal analysis, file of the wakes\n");
    const std::string point =
        "@PROPELLER_POINT_DEFINITION { @PROPELLER_POINT_NAME {TRIM} { @PROPELLER_NAME {PROP}\n"
        "    @SPEED {OMEGA} @THRUST {2600} } }\n";
    const Results t = run(replaced(propeller_head(), "@ENVIRONMENT {", point + "@ENVIRONMENT {") +
                          propeller(kShortWake, "@PITCH {TRIM_pitch}") + kPropSensors + kStatic);
    const Row& s = t.last("STEADY");
    const double eT = std::fabs(rel(s.at("PROP.thrust"), 2600.0));
    const double eQ = std::fabs(rel(t.params.at("TRIM_torque"), s.at("PROP.torque")));
    std::printf("   pitch %.6f deg for 2600 N; static analysis at this pitch: thrust within %.1e, torque within %.1e\n",
                t.params.at("TRIM_pitch") / kDeg, eT, eQ);
    check("the propeller point with a free wake gives the pitch of the thrust and the torque of the deck (1e-4)",
          eT < 1e-4 && eQ < 1e-4);

    // wing on a spring across the stream: m x'' + c x' + k x = 0 with c = rho V S dCL/da / 2 of the wing with its wake
    const Lines ref = reference("wing");
    const std::vector<std::string>& w = ref[2];
    const double ar = num(w[1]), slope = num(w[3]), S = 1.0 / ar, mass = 20.0 + 1.0, k = 21.0 * 900.0;
    const std::string support =
        "@RIGID_BODY_DEFINITION { @RIGID_BODY_NAME {MASS} { @NODE_NAME {ROOT} @MASS {20} @INERTIA {5, 5, 5} } }\n"
        "@SPRING_DEFINITION { @SPRING_NAME {SPRING} { @NODES {GROUND, ROOT}\n"
        "    @STIFFNESS {1e12, 1e12, " + g17(k) + ", 1e12, 1e12, 1e12} } }\n";
    const std::string modes =
        "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {MODES} { @ANALYSIS_TYPE {MODES} @NUMBER_OF_MODES {2} } }\n";
    const std::string later =
        "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {RUN} { @ANALYSIS_TYPE {TIME} @TIME_STEP {1e-3} @FINAL_TIME {0.02} }\n"
        "    @ANALYSIS_NAME {LATER} { @ANALYSIS_TYPE {MODES} @NUMBER_OF_MODES {2} } }\n";
    const double q = 0.5 * kRho * kSpeed * S;
    double e[2], same = 0.0;
    int at = 0;
    for (const char* inflow : {"", kRigidWake}) {
        const Results r = run(std::string(kStiff) + kPlate + wing("elliptic", ar, 4, inflow, "0.5 * DEG", "") +
                              support + kStatic + modes + later);
        const std::vector<cplx>& z = r.eig.at("MODES");
        same = std::max(same, std::abs(r.eig.at("LATER")[0] - z[0]) / std::fabs(z[0].real()));
        const double c = -2.0 * z[0].real() * mass, exact = q * (*inflow ? slope : 2.0 * kPi);
        std::printf("   wing on a spring %s: eigenvalue %.5f %+.5fi rad/s, damping %.5f N s/m, from the lift slope "
                    "%.5f (%+.2f percent)\n", *inflow ? "with its wake" : "without wake ", z[0].real(),
                    std::fabs(z[0].imag()), c, exact, 100.0 * rel(c, exact));
        e[at++] = std::fabs(rel(c, exact));
    }
    check("a modal analysis has the damping of the lift slope of the section without a wake (1e-3) and of the wing "
          "with its steady wake (0.5 percent)", e[0] < 1e-3 && e[1] < 5e-3);
    std::printf("   the same modal analysis after a time analysis from the static state: eigenvalue within %.1e of its "
                "real part\n", same);
    check("a modal analysis after a time analysis has the same eigenvalue (1e-6)", same < 1e-6);

    const std::string file = "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {STEADY} { @ANALYSIS_TYPE {STATIC} @WAKE_FILE "
                             "{YES} } }\n";
    std::remove((g_out + "/STEADY_wake.csv").c_str());
    run(std::string(kStiff) + kPlate + wing("elliptic", 8.0, 2, std::string(kRigidWake) + " @WAKE_STEPS {10}", "DEG") +
            file, 1, g_out);
    std::istringstream f(read_text(g_out + "/STEADY_wake.csv"));
    std::string line;
    std::getline(f, line);
    int rows = 0;
    double sum = 0.0, big = 0.0, end = 0.0;
    while (std::getline(f, line)) {
        std::vector<double> x;
        std::istringstream c(line);
        std::string cell;
        while (std::getline(c, cell, ',')) x.push_back(num(cell));
        ++rows;
        if (x.size() != 8) throw std::runtime_error("8 columns expected");
        sum += x[7];
        big = std::max(big, std::fabs(x[7]));
        end = std::min(end, x[4]);
    }
    std::printf("   file: %d rows, sum of the strengths %.1e of the largest one, end of the wake at %.4f m\n", rows,
                std::fabs(sum) / big, end);
    check("the file holds 11 layers with 17 vortices, whose strengths have the sum zero, over the length of the wake",
          rows == 11 * 17 && std::fabs(sum) < 1e-12 * big && std::fabs(end + 2.0) < 1e-9);
}

// ------------------------------------------------------------------------------------------------- 9
static void case_left_out() {
    std::printf("9. static analysis without the airloads of a propeller or a wing\n");
    const std::string without = "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {STEADY} { @ANALYSIS_TYPE {STATIC}\n"
                                "    @WITHOUT_AIRLOADS {PROP} } }\n";
    const std::string march =
        "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {MARCH} { @ANALYSIS_TYPE {TIME} @INITIAL_MOTIONS {YES}\n"
        "    @TIME_STEP {3 * DEG / OMEGA} @FINAL_TIME {30 * DEG / OMEGA} } }\n";
    const std::string sensors = std::string(kPropSensors) +
                                "@SENSOR_DEFINITION { @SENSOR_NAME {T} { @SENSOR_TYPE {WING} @OBJECT_NAME {TAIL} } }\n";
    const std::string tail = wing_behind("S3", "", 4);
    const char* names[4] = {"uniform", "annulus", "Peters-He", "free wake"};
    const std::string inflow[4] = {"@INFLOW {UNIFORM}", "@INFLOW {ANNULUS}",
                                   "@INFLOW {PETERS_HE} @NUMBER_OF_MODES {4}", kShortWake};
    // the wing behind the propeller without the propeller
    const std::string head = propeller_head("");
    const Row alone = run(head + tail + replaced(sensors, block_of(sensors, "@SENSOR_DEFINITION"), "") + kStatic)
                          .last("STEADY");
    double loads = 0.0, effect = 0.0, after = 0.0;
    for (int k = 0; k < 4; ++k) {
        const std::string s = k == 3 ? sensors : replaced(sensors, "ROTOR_STATION_WAKE", "ROTOR_STATION");
        const std::string text = head + kHub + tail + propeller(inflow[k], "@PITCH {THETA} @HUB_NODE {HUB}",
                                                                kStiffBlades) + s + kSpin;
        const Results a = run(text + without + march), b = run(text + march);
        const Row& q = a.last("STEADY");
        double e = 0.0;
        for (const char* c : {"thrust", "torque", "power", "inflow", "F1", "F2", "F3", "M1", "M2", "M3"})
            loads = std::max(loads, std::fabs(q.at(std::string("PROP.") + c)));
        for (const char* c : {"T.F1", "T.F2", "T.F3", "T.M1", "T.M2", "T.M3"})
            effect = std::max(effect, std::fabs(q.at(c) - alone.at(c)) / std::fabs(alone.at("T.F3")));
        for (size_t j = 0; j < b.rows.at("MARCH").size(); ++j)
            for (const char* c : {"PROP.thrust", "PROP.torque"})
                e = std::max(e, std::fabs(rel(a.rows.at("MARCH")[j].at(c), b.rows.at("MARCH")[j].at(c))));
        std::printf("   %-10s thrust at the start %.3f N; time analysis after the static one and alone within %.1e\n",
                    names[k], a.rows.at("MARCH")[0].at("PROP.thrust"), e);
        after = std::max(after, e);
    }
    std::printf("   static analysis: loads of the propeller %.1e, wing behind it within %.1e of the wing alone\n",
                loads, effect);
    check("without its airloads a propeller at rest has no loads and no effect on a wing (1e-12), and a time analysis "
          "starts with all airloads (1e-5)", loads == 0.0 && effect < 1e-12 && after < 1e-5);

    // a wing: the time analysis after the static one starts with the steady airloads
    const std::string w = std::string(kStiff) + kPlate + wing("rectangular", 10.0, 2, kRigidWake, "DEG") +
                          kWingSensors;
    const std::string hold = "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {HOLD} { @ANALYSIS_TYPE {STATIC}\n"
                             "    @WITHOUT_AIRLOADS {LEFT, RIGHT} } }\n";
    const std::string run_on = "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {MARCH} { @ANALYSIS_TYPE {TIME}\n"
                               "    @TIME_STEP {1e-3} @FINAL_TIME {1e-2} } }\n";
    const double L = run(w + kStatic).last("STEADY").at("RIGHT.F3");
    const Results c = run(w + hold + run_on);
    double e = 0.0;
    for (const Row& r : c.rows.at("MARCH")) e = std::max(e, std::fabs(rel(r.at("RIGHT.F3"), L)));
    // one half alone
    const double r1 = run(w + replaced(hold, "{LEFT, RIGHT}", "{LEFT}")).last("HOLD").at("RIGHT.F3");
    const double l1 = run(w + replaced(hold, "{LEFT, RIGHT}", "{RIGHT}")).last("HOLD").at("LEFT.F3");
    const double none = c.last("HOLD").at("RIGHT.F3"), side = std::fabs(rel(l1, r1));
    // a modal analysis with the initial motions works on a copy of the state, and an analysis from the initial
    // conditions starts its wakes itself
    const std::string rest = "@INITIAL_MOTION_DEFINITION { @INITIAL_MOTION_NAME {REST} { @OBJECTS {LW, RW}\n"
                             "    @VELOCITY {0, 0, 0} } }\n";
    const std::string modes = "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {MODES} { @ANALYSIS_TYPE {MODES}\n"
                              "    @INITIAL_MOTIONS {YES} @NUMBER_OF_MODES {2} } }\n";
    const std::string plain = replaced(run_on, "{TIME}", "{TIME} @INITIAL_MOTIONS {NO}");
    const std::string anew = replaced(plain, "{TIME}", "{TIME} @INITIAL_STATE {INITIAL_CONDITIONS}");
    const Results m0 = run(w + rest + hold + plain), m1 = run(w + rest + hold + modes + plain);
    const Results n0 = run(w + rest + plain), n1 = run(w + rest + hold + anew);
    double same = 0.0;
    for (size_t j = 0; j < m0.rows.at("MARCH").size(); ++j) {
        same = std::max(same, std::fabs(m1.rows.at("MARCH")[j].at("RIGHT.F3") - m0.rows.at("MARCH")[j].at("RIGHT.F3")));
        same = std::max(same, std::fabs(n1.rows.at("MARCH")[j].at("RIGHT.F3") - n0.rows.at("MARCH")[j].at("RIGHT.F3")));
    }
    std::printf("   wing: a modal analysis between the two, and a time analysis from the initial conditions change the "
                "lift by %.1e N\n", same);
    std::printf("   wing: lift of a half %.3f N, without airloads %.1e N; time analysis after it within %.1e; one half "
                "alone %.3f N, the other one within %.1e\n", -L, std::fabs(none), e, -r1, side);
    check("a wing starts a time analysis with its steady lift (1e-4), and one half without the other is a wing of its "
          "own", none == 0.0 && e < 1e-4 && side < 1e-10 && r1 / L < 0.95);
    check("the wakes start once: not in the state after a modal analysis on a copy, and not again after the initial "
          "conditions", same == 0.0 && m0.rows.at("MARCH").size() > 5);
}

// ------------------------------------------------------------------------------------------------- 10
static void case_airplane() {
    std::printf("10. airplane of the examples\n");
    std::string text = read_text(g_tests + "/../examples/airplane_wakes.rdk");
    text = replaced(text, "../tests/data/", "../data/");
    text = replaced(text, "@REVS    {8}", "@REVS {0.25}");
    std::string mirror = replaced(text, "@NUMBER_OF_BLADES {3}", "@NUMBER_OF_BLADES {3} @ROTATION {LEFT} "
                                                                 "@FIRST_BLADE {0, -1, 0}");
    mirror = replaced(mirror, "{W_PROP * t}", "{-W_PROP * t}");
    mirror = replaced(mirror, "@ANGULAR_VELOCITY {W_PROP, 0, 0}", "@ANGULAR_VELOCITY {-W_PROP, 0, 0}");
    const Results a = run(text, 4), b = run(mirror, 4);
    // loads of the right and the left surfaces, whose lateral components have opposite signs
    auto difference = [](const Row& p, const Row& q) {
        double d = 0.0;
        for (const std::string s : {"WING_", "TAIL_"})
            for (const char* c : {".F1", ".F2", ".F3"}) {
                const double sign = c[2] == '2' ? -1.0 : 1.0;
                d = std::max(d, std::fabs(p.at(s + "R" + c) - sign * q.at(s + "L" + c)) / std::fabs(p.at("WING_R.F3")));
                d = std::max(d, std::fabs(p.at(s + "L" + c) - sign * q.at(s + "R" + c)) / std::fabs(p.at("WING_R.F3")));
            }
        return d;
    };
    const double rest = difference(a.last("REST"), a.last("REST"));
    double run_ = 0.0;
    for (size_t k = 0; k < a.rows.at("RUN").size(); ++k)
        run_ = std::max(run_, difference(a.rows.at("RUN")[k], b.rows.at("RUN")[k]));
    const Row& e = a.last("RUN");
    std::printf("   lift of the right and the left half: %.1f and %.1f N without the propeller, %.1f and %.1f N behind "
                "it\n", -a.last("REST").at("WING_R.F3"), -a.last("REST").at("WING_L.F3"), -e.at("WING_R.F3"),
                -e.at("WING_L.F3"));
    std::printf("   differences in units of this lift: the two half wings without the propeller %.1e, airplane and "
                "mirror image %.1e\n", rest, run_);
    check("the airplane is symmetric without the propeller, the mirrored one has the mirrored loads (1e-8), and the "
          "half behind the rising blades has more lift", rest < 1e-12 && run_ < 1e-8 &&
          e.at("WING_L.F3") < e.at("WING_R.F3") && a.rows.at("RUN").size() == 19);
}

// ------------------------------------------------------------------------------------------------- 11
static void case_refused() {
    std::printf("11. refused input\n");
    const std::string head = std::string(kStiff) + kPlate;
    const std::string good = head + wing("rectangular", 10.0, 1, kRigidWake, "DEG") + kStatic;
    const Results r = run(good);
    const bool ok = r.G.size() == 8;
    const std::string left = "@WING_NAME {LEFT} { @BEAMS {LW} @AIRFOIL_NAME {PLATE} @AIR_DENSITY {1.2} @SPEED_OF_SOUND "
                             "{340}\n        @AIR_VELOCITY {-50, 0, 0} @PITCH {DEG} ";
    const bool a = refused(replaced(good, left, left + "@WAKE_STEPS {30} "), "join and need the same options");
    const bool b = refused(replaced(good, left, replaced(left, "{-50, 0, 0}", "{-40, 0, 0}")), "same air velocity");
    const std::string plain = head + wing("rectangular", 10.0, 1, "", "DEG");
    const bool c = refused(replaced(plain, "@WING_NAME {LEFT} {", "@WING_NAME {LEFT} { @CORE_RADIUS {0.1}") + kStatic,
                           "only with @INFLOW {FREE_WAKE}");
    const bool d = refused(plain + "@SENSOR_DEFINITION { @SENSOR_NAME {V} { @SENSOR_TYPE {WAKE_VELOCITY} @OBJECT_NAME "
                                   "{RTIP} } }\n" + kStatic, "has a wake");
    const bool e = refused(plain + "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {S} { @ANALYSIS_TYPE {STATIC} @WAKE_FILE "
                                   "{YES} } }\n", "has a wake");
    const bool f = refused(replaced(good, left, left + "@WAKE_REVOLUTIONS {2} "), "WAKE_REVOLUTIONS");
    std::string still = replaced(good, left, replaced(left, "{-50, 0, 0}", "{0, 0, 0}"));
    const std::string right = "@WING_NAME {RIGHT} { @BEAMS {RW} @AIRFOIL_NAME {PLATE} @AIR_DENSITY {1.2} "
                              "@SPEED_OF_SOUND {340}\n        @AIR_VELOCITY {-50, 0, 0}";
    still = replaced(still, right, replaced(right, "{-50, 0, 0}", "{0, 0, 0}"));
    const bool g = refused(still, "at rest");
    const std::string left_out = "@ANALYSIS_TYPE {STATIC} @WITHOUT_AIRLOADS {NOBODY}";
    const bool h = refused(replaced(good, "@ANALYSIS_TYPE {STATIC}", left_out), "'NOBODY'");
    std::printf("   accepted %d; refused: options of joined wings %d, air velocities %d, option without a wake %d, "
                "sensor %d, file %d, option of a rotor %d, line at rest %d, unknown object without airloads %d\n", ok,
                a, b, c, d, e, f, g, h);
    check("input that has no meaning is refused with a message", ok && a && b && c && d && e && f && g && h);
}

int main(int argc, char** argv) {
    rd::start_process();
    if (argc > 1) g_tests = argv[1];
    if (argc > 2) g_out = argv[2];
    try {
        g_deck = read_text(g_tests + "/decks/propeller.rdk");
        case_segment();
        case_helices();
        case_transport();
        case_wings();
        case_downwash();
        case_oscillation();
        case_propeller();
        case_derivatives();
        case_analyses();
        case_left_out();
        case_airplane();
        case_refused();
    } catch (const std::exception& e) {
        std::printf("  stopped: %s\n", e.what());
        all_ok = false;
    }
    std::printf(all_ok ? "\nALL CHECKS PASSED\n" : "\nCHECKS FAILED\n");
    return all_ok ? 0 : 1;
}
