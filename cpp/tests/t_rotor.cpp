// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026 RotorDyn Studio contributors
//
// t_rotor.cpp - rotordynamics of the multibody model, against the lateral model of the same rotors.
//
//   A  whirl about a steady spin in the inertial frame (tests/decks/rotor_whirl_inertial.rdk): the eigenvalues of the
//      deck against the same analysis through the interface; on bearings with unequal and cross-coupled stiffness,
//      which no turning frame makes constant, against the lateral model after extrapolation in the element length;
//      circular mode shapes and their whirl directions on isotropic bearings; the same eigenvalues after a time
//      analysis at constant speed; the lines of the log
//   B  structural damping of a shaft: a bar under a step force against the exact damped oscillator, with the section
//      force of the sensor; the whirl of the rotor of A with a damped shaft changes from decay to growth at the
//      forward critical speed, where its eigenvalue is that of the undamped rotor
//   C  a lateral model written as a multibody deck (analysis MULTIBODY_DECK): two rotors at different speeds with an
//      intershaft bearing, a housing, tilt terms, an offset and full matrices, placed with turned axes. The whirl
//      eigenvalues against the lateral model after extrapolation in the element length; the same eigenvalues for
//      another placement, a prefix and a node in place of the ground; the response to the unbalances at constant
//      speed against the run-up of the lateral model, with two element lengths; unbalances at stations of the shafts
//      without a disk, held by the beam elements next to the station; a squeeze film and a contact with
//      friction against the nonlinear run-up, with the speed curves of a run on a drive at constant speed; a run-up
//      on a drive with its speed curves against the curves of the lateral run-up; a rotor turned up from rest by
//      its drive after a static analysis against the run that starts at the speed; beam momenta in the axes of
//      the analysis frame (the same eigenvalues; in a frame that moves across the rotor axis the bearing forces of
//      the frame at rest, where the momenta in the section frame add a constant force of second order in the
//      step); the models that the deck cannot hold and the blocks of speed curves that are refused
//   D  a damper on a turning part: the whirl eigenvalues of a mass on a spring with a damper to a turning sleeve
//      against the roots of the damper in turning axes, with the sleeve as a rigid body and as a beam whose node has
//      no body; the same eigenvalues after a time analysis; the response in time against the exact solution
//   E  a journal at the center of its bore: the force of the contact law and its derivatives there; a rotor in a
//      squeeze film that starts at the center and falls under its weight: the momentum rates of the start against
//      those of the free fall, the order of the error in the time step
//
// Each comparison prints the difference it measured. The tolerances are about 10 times the differences measured when
// the test was written.
//
//   t_rotor [folder of the tests] [folder for result files]   (defaults tests and build/t_rotor; run from cpp)
#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include "core/process.hpp"
#include "deck/builder.hpp"
#include "deck/lateral.hpp"
#include "deck/run.hpp"
#include "mb/dynamics.hpp"

using namespace rd;
typedef std::complex<double> cplx;

static bool all_ok = true;
static std::string g_tests = "tests", g_out = "build/t_rotor";

static void check(const std::string& what, bool ok) {
    std::printf("  %-110s %s\n", what.c_str(), ok ? "OK" : "FAIL");
    all_ok = all_ok && ok;
}

// ------------------------------------------------------------------------------------------------- files
static std::string read_text(const std::string& path) {
    std::ifstream f(path, std::ios::in | std::ios::binary);
    if (!f) throw std::runtime_error("cannot open " + path);
    std::ostringstream s;
    s << f.rdbuf();
    return s.str();
}

struct Table {
    std::vector<std::string> cols;
    std::vector<std::vector<std::string>> rows;
    int col(const std::string& name) const {
        for (size_t i = 0; i < cols.size(); ++i)
            if (cols[i] == name) return int(i);
        throw std::runtime_error("no column " + name);
    }
    double value(size_t r, const std::string& name) const { return std::strtod(rows[r][col(name)].c_str(), nullptr); }
};
static Table read_csv(const std::string& path) {
    std::ifstream f(path);
    if (!f) throw std::runtime_error("cannot open " + path);
    Table t;
    bool first = true;
    for (std::string l; std::getline(f, l);) {
        if (!l.empty() && l.back() == '\r') l.pop_back();
        if (l.empty()) continue;
        std::vector<std::string> cells;
        std::istringstream is(l);
        for (std::string c; std::getline(is, c, ',');) cells.push_back(c);
        if (first) t.cols = cells;
        else t.rows.push_back(cells);
        first = false;
    }
    return t;
}

static std::string replaced(std::string s, const std::string& from, const std::string& to) {
    const size_t at = s.find(from);
    if (at == std::string::npos || s.find(from, at + 1) != std::string::npos)
        throw std::runtime_error("text to replace not found once: " + from);
    return s.replace(at, from.size(), to);
}

// eigenvalues of every modal analysis of a run, in the order of the run
struct Recorder : deck::Observer {
    std::vector<std::vector<cplx>> eig;
    void modes(const deck::BuiltModel&, const deck::Analysis&, const Modes& md) override { eig.push_back(md.s); }
};

static std::vector<std::vector<cplx>> run_text(const std::string& text, const std::string& name,
                                               const std::map<std::string, double>& values,
                                               const std::string& outdir = std::string(),
                                               const std::vector<std::string>& analyses = {}) {
    Recorder r;
    deck::RunOptions opt;
    opt.verbose = false;
    opt.overrides = values;
    opt.outdir = outdir;
    opt.analyses = analyses;
    deck::run_blocks(deck::parse_text(text, name), name, opt, &r);
    return r.eig;
}

// the value of v nearest to z, both taken with a positive imaginary part
static cplx nearest(const std::vector<cplx>& v, cplx z) {
    const cplx zz(z.real(), std::fabs(z.imag()));
    cplx best;
    double d = 1e300;
    for (const cplx& s : v) {
        const cplx ss(s.real(), std::fabs(s.imag()));
        if (std::abs(ss - zz) < d) {
            d = std::abs(ss - zz);
            best = ss;
        }
    }
    return best;
}

// ------------------------------------------------------------------------------------------------- A
// the rotor of rotor_whirl_inertial.rdk as a lateral model with 160 elements
static const char* kLateral =
    "@PARAMETERS {\n"
    "    @OMEGA {0} @L {1} @EI {6.44e4} @MU {15.4} @ID {2.41e-3} @E {2.0e11} @RHO {7850}\n"
    "    @KY {1e7} @KZ {2.5e6} @KC {2e6} @CY {1e3} @CZ {2e3}\n"
    "}\n"
    "@MATERIAL_DEFINITION {\n"
    "    @MATERIAL_NAME {STEEL} { @YOUNG_MODULUS {E} @POISSON_RATIO {0.3} @DENSITY {RHO} }\n"
    "}\n"
    "@SHAFT_DEFINITION {\n"
    "    @SHAFT_NAME {SHAFT} {\n"
    "        @SPEED_RATIO {1} @ELEMENT_LENGTH {L / 160}\n"
    "        @SEGMENT {\n"
    "            @X {0, L} @MATERIAL_NAME {STEEL} @AREA {MU / RHO} @INERTIA {ID / RHO}\n"
    "            @STIFFNESS_INERTIA {EI / E} @SHEAR_COEFFICIENT {1e6}\n"
    "        }\n"
    "    }\n"
    "}\n"
    "@DISK_DEFINITION {\n"
    "    @DISK_NAME {DISK} { @LOCATION {SHAFT, 0.3 * L} @MASS {20} @TRANSVERSE_INERTIA {0.2} @POLAR_INERTIA {0.4} }\n"
    "}\n"
    "@LINK_DEFINITION {\n"
    "    @LINK_NAME {BEARING_A} { @POINT_A {SHAFT, 0} @STIFFNESS {KY, KC, -KC, KZ} @DAMPING {CY, CZ} }\n"
    "    @LINK_NAME {BEARING_B} { @POINT_A {SHAFT, L} @STIFFNESS {KY, KC, -KC, KZ} @DAMPING {CY, CZ} }\n"
    "}\n"
    "@ANALYSIS_DEFINITION {\n"
    "    @ANALYSIS_NAME {WHIRL} { @ANALYSIS_TYPE {MODE_SHAPES} @SPEED {OMEGA} @NUMBER_OF_MODES {24} }\n"
    "}\n"
    "@PARAMETER_STUDY {\n"
    "    @PARAMETER {OMEGA} @VALUES {300, 1000, 3000}\n"
    "}\n";

static void case_steady_spin() {
    const std::string name = "rotor_whirl_inertial.rdk";
    std::printf("A  %s: whirl about a steady spin in the inertial frame\n", name.c_str());
    const std::string text = read_text(g_tests + "/decks/" + name);
    const double Ws[3] = {300.0, 1000.0, 3000.0};

    // the deck against the interface
    const std::string out = g_out + "/spin";
    std::remove((out + "/log.txt").c_str());
    const std::vector<std::vector<cplx>> e4 = run_text(text, name, {}, out);
    bool same = e4.size() == 3;
    for (size_t k = 0; k < 3 && same; ++k) {
        deck::BuiltModel b = deck::build_model(deck::parse_text(text, name), {{"OMEGA", Ws[k]}});
        Vec y, yd;
        deck::initial_state(b, y, yd, 1.0);
        const Modes md = modes_sparse(b.m, y, yd, 1.0, 40, cplx(0.0, 50.0), 0, 1e-12, 300, true);
        same = md.nconv == 40 && md.s == e4[k];
    }
    check("the deck gives the eigenvalues of the linearization about the steady spin through the interface, digit for "
          "digit, at three speeds", same);

    // against the lateral model: 40 and 80 elements, extrapolated with the square of the element length
    const std::vector<std::vector<cplx>> e8 = run_text(text, name, {{"NE", 8.0}});
    const std::string lout = g_out + "/spin_lateral";
    run_text(kLateral, "lateral.rdk", {}, lout);
    const Table lt = read_csv(lout + "/WHIRL_modes.csv");
    double worst = 0.0, worst80 = 0.0;
    int unstable = 0, compared = 0;
    for (size_t k = 0; k < 3 && e8.size() == 3; ++k) {
        std::vector<cplx> lat;
        for (size_t r = 0; r < lt.rows.size(); ++r)
            if (lt.value(r, "OMEGA") == Ws[k]) lat.emplace_back(lt.value(r, "real"), std::fabs(lt.value(r, "imag")));
        std::sort(lat.begin(), lat.end(), [](const cplx& a, const cplx& b) { return std::abs(a) < std::abs(b); });
        double w = 0.0, w80 = 0.0;
        for (size_t i = 0; i < 8 && i < lat.size(); ++i) {
            const cplx a = nearest(e4[k], lat[i]), b = nearest(e8[k], lat[i]);
            w = std::max(w, std::abs((4.0 * b - a) / 3.0 - lat[i]) / std::abs(lat[i]));
            w80 = std::max(w80, std::abs(b - lat[i]) / std::abs(lat[i]));
            if (lat[i].real() > 0.0 && b.real() > 0.0) ++unstable;
            ++compared;
        }
        std::printf("   Omega %6.0f rad/s: the 8 lowest eigenvalues of the lateral model within %.1e of the multibody "
                    "model with 80 elements, %.1e after extrapolation\n", Ws[k], w80, w);
        worst = std::max(worst, w);
        worst80 = std::max(worst80, w80);
    }
    check("unequal and cross-coupled bearing stiffness: whirl eigenvalues within 1e-4 of the lateral model at three "
          "speeds, with the forward mode that the cross-coupled stiffness makes unstable at each speed",
          compared == 24 && unstable == 3 && worst < 1e-4 && worst80 < 2e-3);

    // isotropic bearings: every bending mode is a circular whirl; its direction against the lateral model
    const std::map<std::string, double> iso = {{"KZ", 1e7}, {"KC", 0.0}, {"CZ", 1e3}, {"OMEGA", 1000.0}};
    const std::string iout = g_out + "/spin_isotropic";
    const std::string one = replaced(replaced(text, "@MODE_SHAPES {4}", "@MODE_SHAPES {9}"),
                                     "@PARAMETER_STUDY {\n    @PARAMETER {OMEGA} @VALUES {300, 1000, 3000}\n}\n", "");
    run_text(one, name, iso, iout);
    run_text(replaced(kLateral, "@PARAMETER_STUDY {\n    @PARAMETER {OMEGA} @VALUES {300, 1000, 3000}\n}\n", ""),
             "lateral.rdk", iso, iout + "_lateral");
    const Table sh = read_csv(iout + "/WHIRL_shapes.csv"), ev = read_csv(iout + "/WHIRL_eigenvalues.csv");
    const Table li = read_csv(iout + "_lateral/WHIRL_modes.csv");
    double circle = 0.0;
    int nmodes = 0, directions = 0;
    std::vector<int> ids;  // the shapes are numbered as the eigenvalues, one of each conjugate pair
    for (size_t r = 0; r < sh.rows.size(); ++r)
        if (ids.empty() || ids.back() != int(sh.value(r, "mode"))) ids.push_back(int(sh.value(r, "mode")));
    for (int mode : ids) {
        const cplx s(ev.value(mode - 1, "real"), ev.value(mode - 1, "imag"));
        if (std::abs(s) < 1.0 || std::fabs(s.real()) < 1e-6 * std::abs(s)) continue;  // free rotation, torsion, axial
        double big = 0.0, off[2] = {0.0, 0.0};
        for (size_t r = 0; r < sh.rows.size(); ++r) {
            if (int(sh.value(r, "mode")) != mode) continue;
            const cplx u2(sh.value(r, "u2_re"), sh.value(r, "u2_im")), u3(sh.value(r, "u3_re"), sh.value(r, "u3_im"));
            big = std::max({big, std::abs(u2), std::abs(u3)});
            off[0] = std::max(off[0], std::abs(u3 + cplx(0.0, 1.0) * u2));  // u3 = -i u2: from +y to +z for Im s > 0
            off[1] = std::max(off[1], std::abs(u3 - cplx(0.0, 1.0) * u2));
        }
        const int turn = (off[0] < off[1] ? 1 : -1) * (s.imag() > 0.0 ? 1 : -1);
        circle = std::max(circle, std::min(off[0], off[1]) / big);
        // the mode of the lateral model with the nearest eigenvalue
        size_t best = 0;
        double d = 1e300;
        for (size_t r = 0; r < li.rows.size(); ++r) {
            const cplx z(li.value(r, "real"), std::fabs(li.value(r, "imag")));
            if (std::abs(z - cplx(s.real(), std::fabs(s.imag()))) < d) {
                d = std::abs(z - cplx(s.real(), std::fabs(s.imag())));
                best = r;
            }
        }
        if (int(li.value(best, "whirl")) == turn) ++directions;
        ++nmodes;
    }
    std::printf("   isotropic bearings at 1000 rad/s: %d bending modes among the %zu shapes; largest departure from a "
                "circle %.1e of the largest displacement; whirl direction as in the lateral model: %d\n", nmodes,
                ids.size(), circle, directions);
    check("on isotropic bearings the shapes of the bending modes are circular whirls (1e-6), forward or backward as "
          "the modes of the lateral model", ids.size() == 9 && nmodes >= 4 && directions == nmodes && circle < 1e-6);

    // after a time analysis of 5 rad of spin the rotor is at another angle and the state is a steady spin as before
    {
        const std::string run =
            "    @ANALYSIS_NAME {RUN} { @ANALYSIS_TYPE {TIME} @TIME_STEP {1e-5} @FINAL_TIME {5e-3} }\n";
        const std::string mark = "    @ANALYSIS_NAME {WHIRL} {\n";
        const std::vector<std::vector<cplx>> et = run_text(replaced(text, mark, run + mark), name, {{"NE", 2.0}});
        const std::vector<std::vector<cplx>> e0 = run_text(text, name, {{"NE", 2.0}});
        double w = 0.0;
        int n = 0;
        for (size_t k = 0; k < 3 && et.size() == 3 && e0.size() == 3; ++k)
            for (const cplx& z : e0[k]) {
                if (std::abs(z) < 1.0 || std::abs(z) > 8000.0) continue;
                double d = 1e300;
                for (const cplx& s : et[k]) d = std::min(d, std::abs(s - z));
                w = std::max(w, d / std::abs(z));
                ++n;
            }
        std::printf("   after 500 time steps at constant speed (20 elements): %d eigenvalues below 8000 rad/s within "
                    "%.1e of those at the initial conditions\n", n, w);
        check("after a time analysis at constant speed the eigenvalues about the steady spin are those at the initial "
              "conditions (1e-8)", n >= 3 * 20 && w < 1e-8);
    }

    // the lines of the log
    const std::string log1 = read_text(out + "/log.txt");
    const std::string line = "40 eigenvalues (sparse solver, shift 0+50i) about a steady spin";
    const bool said = log1.find(line) != std::string::npos &&
                      log1.find("steady spin: angular velocities up to 3000 rad/s") != std::string::npos &&
                      log1.find("warning") == std::string::npos && log1.find("note: parts turn") == std::string::npos;
    run_text(replaced(text, "@STEADY_SPIN {YES}", "@STEADY_SPIN {NO}"), name, {}, g_out + "/spin_frozen");
    const std::string log2 = read_text(g_out + "/spin_frozen/log.txt");
    const bool noted = log2.find("note: parts turn in the analysis frame (up to 1000 rad/s)") != std::string::npos &&
                       log2.find(line) == std::string::npos;
    run_text(replaced(text, "@BENDING_STIFFNESS {EI, EI}", "@BENDING_STIFFNESS {EI, 1.02 * EI}"), name, {},
             g_out + "/spin_unequal");
    const std::string log3 = read_text(g_out + "/spin_unequal/log.txt");
    const bool warned =
        log3.find("warning: element 1 of beam SHAFT_1 is not symmetric about its spin axis") != std::string::npos;
    check("the log names the linearization and the largest angular velocity; without the option it notes that parts "
          "turn; a shaft with unequal bending stiffnesses gets a warning that names it", said && noted && warned);
}

// ------------------------------------------------------------------------------------------------- B
// one beam element and a tip body: an oscillator of the stiffness EA / L and the mass m + mu L / 4
static const char* kBar =
    "@PARAMETERS { @MUS {2e-4} @DT {2e-5} @RHO {0.6} }\n"
    "@SECTION_DEFINITION {\n"
    "    @SECTION_NAME {BAR} {\n"
    "        @AXIAL_STIFFNESS {2e6} @SHEAR_STIFFNESS {1e8, 1e8} @TORSIONAL_STIFFNESS {5e4}\n"
    "        @BENDING_STIFFNESS {6e4, 6e4} @MASS_PER_LENGTH {4} @MASS_MOMENTS_OF_INERTIA {1e-3, 1e-3}\n"
    "        @STRUCTURAL_DAMPING {MUS}\n"
    "    }\n"
    "}\n"
    "@NODE_DEFINITION {\n"
    "    @NODE_NAME {ROOT} { @POSITION {0, 0, 0} @FIXED {YES} }\n"
    "    @NODE_NAME {TIP} { @POSITION {0.5, 0, 0} }\n"
    "}\n"
    "@BEAM_DEFINITION {\n"
    "    @BEAM_NAME {BAR} { @NODES {ROOT, TIP} @NUMBER_OF_ELEMENTS {1} @SECTION_NAME {BAR} }\n"
    "}\n"
    "@RIGID_BODY_DEFINITION {\n"
    "    @RIGID_BODY_NAME {TIP} { @NODE_NAME {TIP} @MASS {2} @INERTIA {1e-3, 1e-3, 1e-3} }\n"
    "}\n"
    "@NODE_LOAD_DEFINITION {\n"
    "    @NODE_LOAD_NAME {PULL} { @NODE_NAME {TIP} @FORCE {100, 0, 0} }\n"
    "}\n"
    "@SENSOR_DEFINITION {\n"
    "    @SENSOR_NAME {TIP} { @SENSOR_TYPE {DISPLACEMENT} @OBJECT_NAME {TIP} @COMPONENTS {1} }\n"
    "    @SENSOR_NAME {FORCE} { @SENSOR_TYPE {SECTION_FORCES} @OBJECT_NAME {BAR} @ELEMENT {1} @COMPONENTS {1} }\n"
    "}\n"
    "@ANALYSIS_DEFINITION {\n"
    "    @ANALYSIS_NAME {RUN} { @ANALYSIS_TYPE {TIME} @TIME_STEP {DT} @FINAL_TIME {0.01} @SPECTRAL_RADIUS {RHO} }\n"
    "}\n";

// forward whirl of the lowest pair of bending modes of the rotor of A on isotropic bearings without damping
static cplx forward_whirl(const std::string& text, double W, double mus) {
    const std::map<std::string, double> v = {{"OMEGA", W}, {"MUS", mus}, {"NE", 2.0}, {"KZ", 1e7},
                                             {"KC", 0.0},  {"CY", 0.0},  {"CZ", 0.0}};
    deck::BuiltModel b = deck::build_model(deck::parse_text(text, "rotor_whirl_inertial.rdk"), v);
    Vec y, yd;
    deck::initial_state(b, y, yd, 1.0);
    const Modes md = modes_sparse(b.m, y, yd, 1.0, 12, cplx(0.0, W + 20.0), 0, 1e-12, 300, true);
    cplx lo[2] = {cplx(0.0, 1e300), cplx(0.0, 1e300)};  // the two lowest frequencies above 100 rad/s
    for (const cplx& s : md.s) {
        if (!(s.imag() > 100.0)) continue;
        if (s.imag() < lo[0].imag()) {
            lo[1] = lo[0];
            lo[0] = s;
        } else if (s.imag() < lo[1].imag()) {
            lo[1] = s;
        }
    }
    return lo[1];
}

static void case_structural_damping() {
    std::printf("B  structural damping of a shaft\n");
    // step force on the bar: displacement and section force against the exact solution, two time steps and three
    // spectral radii
    const double k = 2e6 / 0.5, M = 2.0 + 4.0 * 0.5 / 4.0, mu = 2e-4, F0 = 100.0;
    const double w = std::sqrt(k / M), z = 0.5 * mu * w, wd = w * std::sqrt(1.0 - z * z);
    double worst_x = 0.0, worst_f = 0.0, lo = 1e300, hi = 0.0, f0 = 0.0;
    for (double rho : {0.6, 1.0, 0.0}) {
        double ex[2], ef[2];
        for (int j = 0; j < 2; ++j) {
            const std::string out = g_out + "/bar";
            std::remove((out + "/RUN.csv").c_str());
            run_text(kBar, "bar.rdk", {{"DT", j == 0 ? 2e-5 : 1e-5}, {"RHO", rho}}, out);
            const Table t = read_csv(out + "/RUN.csv");
            ex[j] = ef[j] = 0.0;
            for (size_t r = 0; r < t.rows.size(); ++r) {
                const double tt = t.value(r, "time"), e = std::exp(-z * w * tt);
                const double x = F0 / k * (1.0 - e * (std::cos(wd * tt) + z * w / wd * std::sin(wd * tt)));
                const double v = F0 / k * e * (w * w / wd) * std::sin(wd * tt);
                ex[j] = std::max(ex[j], std::fabs(t.value(r, "TIP.u1") - x) / (F0 / k));
                ef[j] = std::max(ef[j], std::fabs(t.value(r, "FORCE.F1") - (k * x + mu * k * v)) / F0);
            }
            f0 = std::max(f0, std::fabs(t.value(0, "FORCE.F1")));
        }
        std::printf("   bar, spectral radius %.1f: displacement within %.1e and %.1e of the static value with steps of "
                    "2e-5 and 1e-5 s (ratio %.2f); section force within %.1e and %.1e of the load (ratio %.2f)\n", rho,
                    ex[0], ex[1], ex[0] / ex[1], ef[0], ef[1], ef[0] / ef[1]);
        worst_x = std::max(worst_x, ex[1]);
        worst_f = std::max(worst_f, ef[1]);
        for (double q : {ex[0] / ex[1], ef[0] / ef[1]}) {
            lo = std::min(lo, q);
            hi = std::max(hi, q);
        }
    }
    check("the response of a bar to a step force is that of the damped oscillator (damping ratio 0.13): displacement "
          "and section force within 2e-4 with the step 1e-5 s, errors in the ratio 4 of the two steps (3.9 to 4.1)",
          worst_x < 2e-4 && worst_f < 2e-4 && lo > 3.9 && hi < 4.1);
    check("the section force of the sensor is zero at the start", f0 == 0.0);

    // the rotor of A on isotropic bearings without damping: forward critical speed of the undamped rotor
    const std::string text = read_text(g_tests + "/decks/rotor_whirl_inertial.rdk");
    double a = 300.0, b = 400.0;
    double ga = forward_whirl(text, a, 0.0).imag() - a, gb = forward_whirl(text, b, 0.0).imag() - b;
    int it = 0;
    for (; it < 20 && std::fabs(gb) > 1e-11 * b; ++it) {
        const double c = b - gb * (b - a) / (gb - ga);
        a = b;
        ga = gb;
        b = c;
        gb = forward_whirl(text, b, 0.0).imag() - b;
    }
    const double Wc = b;
    double off = 0.0;
    bool sign = true;
    for (double mus : {2e-5, 2e-4}) {
        const cplx s = forward_whirl(text, Wc, mus);
        const double below = forward_whirl(text, 0.99 * Wc, mus).real();
        const double above = forward_whirl(text, 1.01 * Wc, mus).real();
        std::printf("   damping time %.0e s: at the forward critical speed %.4f rad/s of the undamped rotor the whirl "
                    "eigenvalue differs from i Omega by %.1e of it; real part %+.4f 1/s at 0.99 and %+.4f 1/s at 1.01 "
                    "of that speed\n", mus, Wc, std::abs(s - cplx(0.0, Wc)) / Wc, below, above);
        off = std::max(off, std::abs(s - cplx(0.0, Wc)) / Wc);
        sign = sign && below < 0.0 && above > 0.0;
    }
    check("at the forward critical speed the whirl is a deflection at rest in the shaft: the structural damping leaves "
          "its eigenvalue unchanged (1e-12), and the whirl decays below that speed and grows above it",
          it < 20 && off < 1e-12 && sign);
}

// ------------------------------------------------------------------------------------------------- C
// two rotors at different speeds on a housing and on the ground: an intershaft bearing with cross-coupled stiffness
// and damping, tilt terms, an offset, full 4 x 4 matrices with a damping matrix that is not symmetric, and an
// unbalance on each rotor; the multibody deck is placed at an origin with turned axes
static const char* kEngine =
    "@PARAMETERS { @OMEGA {800} @NSUB {1} @H {0.05} @C4 {400} @CT4 {1.5} }\n"
    "@MATERIAL_DEFINITION {\n"
    "    @MATERIAL_NAME {STEEL} { @YOUNG_MODULUS {2.0e11} @POISSON_RATIO {0.3} @DENSITY {7850} }\n"
    "}\n"
    "@SHAFT_DEFINITION {\n"
    "    @SHAFT_NAME {LP} {\n"
    "        @SPEED_RATIO {1} @ELEMENT_LENGTH {H}\n"
    "        @SEGMENT { @X {0, 1.0} @MATERIAL_NAME {STEEL} @AREA {7.07e-4} @INERTIA {3.98e-8} }\n"
    "    }\n"
    "    @SHAFT_NAME {HP} {\n"
    "        @SPEED_RATIO {1.5} @ELEMENT_LENGTH {H}\n"
    "        @SEGMENT { @X {0.3, 0.8} @MATERIAL_NAME {STEEL} @AREA {1.2e-3} @INERTIA {6.0e-7} }\n"
    "    }\n"
    "}\n"
    "@POINT_BODY_DEFINITION {\n"
    "    @POINT_BODY_NAME {HOUSING} { @MASS {2} @TRANSVERSE_INERTIA {0.004} @POLAR_INERTIA {0.006} @X {0} }\n"
    "}\n"
    "@DISK_DEFINITION {\n"
    "    @DISK_NAME {FAN} { @LOCATION {LP, 0.15} @MASS {6} @TRANSVERSE_INERTIA {0.03} @POLAR_INERTIA {0.06} }\n"
    "    @DISK_NAME {LPT} { @LOCATION {LP, 0.9} @MASS {4} @TRANSVERSE_INERTIA {0.015} @POLAR_INERTIA {0.03} }\n"
    "    @DISK_NAME {HPC} { @LOCATION {HP, 0.4} @MASS {5} @TRANSVERSE_INERTIA {0.02} @POLAR_INERTIA {0.04} }\n"
    "    @DISK_NAME {HPT} { @LOCATION {HP, 0.7} @MASS {3} @TRANSVERSE_INERTIA {0.01} @POLAR_INERTIA {0.02} }\n"
    "}\n"
    "@LINK_DEFINITION {\n"
    "    @LINK_NAME {B1} {\n"
    "        @POINT_A {LP, 0} @POINT_B {HOUSING} @STIFFNESS {3.0e7, 2.0e7} @DAMPING {600, 900}\n"
    "        @TILT_STIFFNESS {4.0e4, 6.0e4} @TILT_DAMPING {2, 3} @OFFSET {0.02}\n"
    "    }\n"
    "    @LINK_NAME {SUPPORT} {\n"
    "        @POINT_A {HOUSING}\n"
    "        @STIFFNESS_MATRIX {5.0e7, 2.0e6, 3.0e4, 0,  2.0e6, 4.0e7, 0, -2.0e4,  3.0e4, 0, 8.0e4, 5.0e3,\n"
    "                           0, -2.0e4, 5.0e3, 9.0e4}\n"
    "        @DAMPING_MATRIX {1500, 100, 2, 0,  -100, 1200, 0, 1,  2, 0, 6, 0.5,  0, 1, -0.5, 5}\n"
    "    }\n"
    "    @LINK_NAME {B2} { @POINT_A {LP, 1.0} @STIFFNESS {2.5e7, 1.0e6, -1.0e6, 1.8e7} @DAMPING {700, 500} }\n"
    "    @LINK_NAME {B3} { @POINT_A {HP, 0.3} @STIFFNESS {4.0e7, 5.0e7} @DAMPING {900} @TILT_STIFFNESS {3.0e4} }\n"
    "    @LINK_NAME {B4} {\n"
    "        @POINT_A {HP, 0.8} @POINT_B {LP, 0.8} @STIFFNESS {1.5e7, 2.0e6, -2.0e6, 1.5e7} @DAMPING {C4}\n"
    "        @TILT_STIFFNESS {2.0e4} @TILT_DAMPING {CT4}\n"
    "    }\n"
    "}\n"
    "@UNBALANCE_DEFINITION {\n"
    "    @UNBALANCE_NAME {U1} { @LOCATION {LP, 0.15} @UNBALANCE {2e-5} @PHASE {0.3} }\n"
    "    @UNBALANCE_NAME {U2} { @LOCATION {HP, 0.7} @UNBALANCE {1e-5} @PHASE {-1.1} }\n"
    "}\n"
    "@SENSOR_DEFINITION {\n"
    "    @SENSOR_NAME {S_FAN} { @SENSOR_TYPE {DISPLACEMENT} @LOCATION {LP, 0.15} }\n"
    "    @SENSOR_NAME {S_HPT} { @SENSOR_TYPE {DISPLACEMENT} @LOCATION {HP, 0.7} }\n"
    "}\n"
    "@ANALYSIS_DEFINITION {\n"
    "    @ANALYSIS_NAME {MODES} { @ANALYSIS_TYPE {MODE_SHAPES} @SPEED {OMEGA} @NUMBER_OF_MODES {20} }\n"
    "    @ANALYSIS_NAME {RUN} {\n"
    "        @ANALYSIS_TYPE {RUNUP} @SPEED_SCHEDULE { @TIME {0, 0.01} @SPEED {OMEGA, OMEGA} } @TIME_STEP {2e-5}\n"
    "        @SPEED_BIN {50} @MINIMUM_1X_SPEED {10}\n"
    "    }\n"
    "    @ANALYSIS_NAME {MB} {\n"
    "        @ANALYSIS_TYPE {MULTIBODY_DECK} @SPEED {OMEGA} @SUBDIVISIONS {NSUB}\n"
    "        @ORIGIN {0.4, -0.2, 1.1} @ROTOR_AXIS {0.6, 0, 0.8} @LATERAL_AXIS {0, 1, 0}\n"
    "    }\n"
    "}\n";

// a rotor on a housing with a squeeze film damper and with a rub at its disk
static const char* kLaws =
    "@PARAMETERS { @OMEGA {500} @NSUB {1} }\n"
    "@MATERIAL_DEFINITION {\n"
    "    @MATERIAL_NAME {STEEL} { @YOUNG_MODULUS {2.0e11} @POISSON_RATIO {0.3} @DENSITY {7850} }\n"
    "}\n"
    "@SHAFT_DEFINITION {\n"
    "    @SHAFT_NAME {ROT} {\n"
    "        @SPEED_RATIO {1} @ELEMENT_LENGTH {0.06}\n"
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
    "        @POINT_A {HOUSING} @STIFFNESS {4.0e6} @TILT_STIFFNESS {1.0e4}\n"
    "        @NONLINEAR_LAW {\n"
    "            @LAW_TYPE {SQUEEZE_FILM} @CLEARANCE {1.2e-4} @RADIUS {0.03} @LENGTH {0.012} @VISCOSITY {0.02}\n"
    "            @CENTER {1e-5, -2e-5}\n"
    "            @LINEAR_PART { @STIFFNESS {4.0e6} @TILT_STIFFNESS {1.0e4} }\n"
    "        }\n"
    "    }\n"
    "    @LINK_NAME {B2} { @POINT_A {ROT, 0.6} @STIFFNESS {3.0e7} @DAMPING {500} }\n"
    "    @LINK_NAME {RUB} {\n"
    "        @POINT_A {ROT, 0.3}\n"
    "        @NONLINEAR_LAW {\n"
    "            @LAW_TYPE {CONTACT} @CLEARANCE {5e-5} @CENTER {0, 1e-5} @CONTACT_STIFFNESS {3.0e6}\n"
    "            @CONTACT_DAMPING {20} @PENETRATION_SMOOTHING {1e-7} @FORCE_SMOOTHING {0.05}\n"
    "            @FRICTION {0.15} @SURFACE_RADIUS {0.04} @SURFACE_SPEED_RATIO {1} @FRICTION_VELOCITY {0.05}\n"
    "            @LINEAR_PART {NONE}\n"
    "        }\n"
    "    }\n"
    "}\n"
    "@UNBALANCE_DEFINITION {\n"
    "    @UNBALANCE_NAME {U1} { @LOCATION {ROT, 0.3} @UNBALANCE {6e-5} @PHASE {0.4} }\n"
    "}\n"
    "@SENSOR_DEFINITION {\n"
    "    @SENSOR_NAME {P1} { @SENSOR_TYPE {DISPLACEMENT} @LOCATION {ROT, 0.3} }\n"
    "}\n"
    "@ANALYSIS_DEFINITION {\n"
    "    @ANALYSIS_NAME {RUN} {\n"
    "        @ANALYSIS_TYPE {NONLINEAR_RUNUP} @SPEED_SCHEDULE { @TIME {0, 0.04} @SPEED {OMEGA, OMEGA} }\n"
    "        @TIME_STEP {2e-5} @GRAVITY {0, 0} @START {REST} @REDUCTION {FULL}\n"
    "        @SPEED_BIN {40} @CURVE_METHOD {FIT} @MINIMUM_1X_SPEED {10}\n"
    "    }\n"
    "    @ANALYSIS_NAME {MB} {\n"
    "        @ANALYSIS_TYPE {MULTIBODY_DECK} @SPEED {OMEGA} @SUBDIVISIONS {NSUB} @NONLINEAR_LAWS {YES}\n"
    "    }\n"
    "}\n";

// a stiff rotor on soft bearings with unequal and cross-coupled stiffness: its two critical speeds lie in the run-up
static const char* kRunup =
    "@PARAMETERS { @W0 {200} @W1 {900} @TEND {0.25} @DT {5e-5} @NSUB {1} }\n"
    "@MATERIAL_DEFINITION {\n"
    "    @MATERIAL_NAME {STEEL} { @YOUNG_MODULUS {2.0e11} @POISSON_RATIO {0.3} @DENSITY {7850} }\n"
    "}\n"
    "@SHAFT_DEFINITION {\n"
    "    @SHAFT_NAME {ROT} {\n"
    "        @SPEED_RATIO {1} @ELEMENT_LENGTH {0.1}\n"
    "        @SEGMENT { @X {0, 0.6} @MATERIAL_NAME {STEEL} @AREA {5.03e-3} @INERTIA {2.01e-6} }\n"
    "    }\n"
    "}\n"
    "@DISK_DEFINITION {\n"
    "    @DISK_NAME {D1} { @LOCATION {ROT, 0.2} @MASS {6} @TRANSVERSE_INERTIA {0.03} @POLAR_INERTIA {0.06} }\n"
    "}\n"
    "@LINK_DEFINITION {\n"
    "    @LINK_NAME {B1} { @POINT_A {ROT, 0} @STIFFNESS {2.0e6, 2.4e6} @DAMPING {400, 500} }\n"
    "    @LINK_NAME {B2} { @POINT_A {ROT, 0.6} @STIFFNESS {2.2e6, 3.0e5, -3.0e5, 2.6e6} @DAMPING {450} }\n"
    "}\n"
    "@UNBALANCE_DEFINITION {\n"
    "    @UNBALANCE_NAME {U1} { @LOCATION {ROT, 0.2} @UNBALANCE {3e-5} @PHASE {0.7} }\n"
    "}\n"
    "@SENSOR_DEFINITION {\n"
    "    @SENSOR_NAME {P1} { @SENSOR_TYPE {DISPLACEMENT} @LOCATION {ROT, 0.2} }\n"
    "}\n"
    "@ANALYSIS_DEFINITION {\n"
    "    @ANALYSIS_NAME {UP} {\n"
    "        @ANALYSIS_TYPE {RUNUP} @SPEED_SCHEDULE { @TIME {0, TEND} @SPEED {W0, W1} } @TIME_STEP {DT}\n"
    "        @SAMPLE_EVERY {2} @SPEED_BIN {25} @MINIMUM_1X_SPEED {50} @EDGE_TIME {0.02}\n"
    "    }\n"
    "    @ANALYSIS_NAME {MB} {\n"
    "        @ANALYSIS_TYPE {MULTIBODY_DECK} @SPEED {W0} @SUBDIVISIONS {NSUB} @DRIVE {YES} @DRIVE_STIFFNESS {1e7}\n"
    "    }\n"
    "}\n";

static const char* kWhirl =
    "@ANALYSIS_DEFINITION {\n"
    "    @ANALYSIS_NAME {WHIRL} {\n"
    "        @ANALYSIS_TYPE {MODES} @EIGEN_SOLVER {SPARSE} @NUMBER_OF_MODES {80} @SHIFT {0, 50} @STEADY_SPIN {YES}\n"
    "    }\n"
    "}\n";

// the multibody deck of the analysis MULTIBODY_DECK of a lateral deck; change (may be empty) alters its options
static std::string converted(const std::string& text, const std::map<std::string, double>& values,
                             const std::function<void(deck::MbDeckOptions&)>& change = nullptr,
                             std::vector<std::string>* notes = nullptr) {
    const deck::LatDeck d = deck::build_lateral(deck::parse_text(text, "lateral.rdk"), values);
    const lat::System sys(d.model);
    for (const deck::LatAnalysis& a : d.analyses) {
        if (a.type != deck::LatAnalysis::MULTIBODY_DECK) continue;
        deck::MbDeckOptions o = a.mbdeck;
        if (change) change(o);
        std::vector<std::string> n;
        const std::string t = deck::multibody_deck(
            sys, o, "Lateral model written by the analysis " + a.name + " as a multibody model", n);
        if (notes) *notes = n;
        return t;
    }
    throw std::runtime_error("no analysis MULTIBODY_DECK");
}

// true if the deck is refused with a message that holds part
static bool refused(const std::string& text, const std::string& part,
                    const std::function<void(deck::MbDeckOptions&)>& change = nullptr) {
    try {
        converted(text, {}, change);
    } catch (const std::exception& e) {
        if (std::string(e.what()).find(part) != std::string::npos) return true;
        std::printf("   message: %s\n", e.what());
    }
    return false;
}

static std::vector<cplx> columns(const Table& t, const std::string& a, const std::string& b = std::string()) {
    std::vector<cplx> z(t.rows.size());
    for (size_t r = 0; r < t.rows.size(); ++r) z[r] = cplx(t.value(r, a), b.empty() ? 0.0 : t.value(r, b));
    return z;
}

// true if the run of a deck text stops with a message that holds part
static bool stops(const std::string& text, const std::string& part) {
    try {
        run_text(text, "multibody.rdk", {});
    } catch (const std::exception& e) {
        if (std::string(e.what()).find(part) != std::string::npos) return true;
        std::printf("   message: %s\n", e.what());
    }
    return false;
}

// largest |b - a| over the largest |a|
static double difference(const std::vector<cplx>& a, const std::vector<cplx>& b) {
    double big = 0.0, d = 0.0;
    if (a.size() != b.size() || a.empty()) return 1e300;
    for (size_t i = 0; i < a.size(); ++i) {
        big = std::max(big, std::abs(a[i]));
        d = std::max(d, std::abs(b[i] - a[i]));
    }
    return d / big;
}

// largest relative distance from an eigenvalue of a between 1 and 8000 rad/s to the nearest one of b
static double set_difference(const std::vector<cplx>& a, const std::vector<cplx>& b, int& n) {
    double w = 0.0;
    n = 0;
    for (const cplx& z : a) {
        if (std::abs(z) < 1.0 || std::abs(z) > 8000.0) continue;
        double d = 1e300;
        for (const cplx& s : b) d = std::min(d, std::abs(s - z));
        w = std::max(w, d / std::abs(z));
        ++n;
    }
    return w;
}

static void case_conversion() {
    std::printf("C  a lateral model as a multibody deck\n");
    const std::string out = g_out + "/conv";
    const double W = 800.0;

    // the file of the analysis, the text of the interface and the lines of the log
    std::remove((out + "/MB.rdk").c_str());
    std::remove((out + "/log.txt").c_str());
    run_text(kEngine, "engine.rdk", {}, out);
    run_text(kEngine, "engine.rdk", {}, out + "_again", {"MB"});
    std::vector<std::string> notes;
    const std::string file = read_text(out + "/MB.rdk"), text = converted(kEngine, {}, nullptr, &notes);
    const std::string log = read_text(out + "/log.txt");
    bool noted = notes.size() == 1 && notes[0].find("link 'B4' joins two turning parts") == 0;
    noted = noted && log.find("note: link 'B4' joins two turning parts") != std::string::npos &&
            log.find("33 nodes, 30 beams of 1 elements, 5 rigid bodies, 5 springs") != std::string::npos &&
            log.find("written MB.rdk") != std::string::npos;
    check("the analysis writes the text of the interface, the same in a second run; the log gives the sizes of the "
          "model and notes the link between two turning parts",
          !file.empty() && file == text && file == read_text(out + "_again/MB.rdk") && noted);

    // eigenvalues: 4 and 8 beam elements per element of the lateral mesh, extrapolated with the square of the element
    // length, against the lateral model with a quarter of its element length
    const std::map<std::string, double> balanced = {{"UNBALANCE_FACTOR", 0.0}};
    run_text(kEngine, "engine.rdk", {{"H", 0.0125}}, out + "_fine", {"MODES"});
    const Table lt = read_csv(out + "_fine/MODES_modes.csv");
    const std::string mb4 = converted(kEngine, {{"NSUB", 4.0}});
    const std::vector<cplx> e4 = run_text(mb4 + kWhirl, "multibody.rdk", balanced).at(0);
    const std::string mb8 = converted(kEngine, {{"NSUB", 8.0}});
    const std::vector<cplx> e8 = run_text(mb8 + kWhirl, "multibody.rdk", balanced).at(0);
    double worst = 0.0, worst8 = 0.0, apart = 1e300;
    int unstable = 0;
    std::vector<cplx> picked;
    for (size_t r = 0; r < lt.rows.size(); ++r) {
        const cplx z(lt.value(r, "real"), std::fabs(lt.value(r, "imag")));
        const cplx b = nearest(e8, z), a = nearest(e4, b);
        for (const cplx& p : picked) apart = std::min(apart, std::abs(p - b) / std::abs(b));
        picked.push_back(b);
        worst = std::max(worst, std::abs((4.0 * b - a) / 3.0 - z) / std::abs(z));
        worst8 = std::max(worst8, std::abs(b - z) / std::abs(z));
        if (z.real() > 0.0 && b.real() > 0.0) ++unstable;
    }
    std::printf("   %zu whirl modes at %.0f rad/s: the multibody model with 8 elements per element of the lateral mesh "
                "within %.1e, %.1e after extrapolation; modes apart by %.1e at least; unstable in both models: %d\n",
                lt.rows.size(), W, worst8, worst, apart, unstable);
    check("two rotors with an intershaft bearing, a housing, tilt terms, an offset and full matrices: the 20 lowest "
          "whirl eigenvalues within 2e-5 of the lateral model after extrapolation (2e-3 with 8 elements)",
          lt.rows.size() == 20 && worst < 2e-5 && worst8 < 2e-3 && apart > 10.0 * worst8);

    // placement, prefix and a node in place of the ground
    {
        int n1 = 0, n2 = 0;
        const std::string plain = converted(kEngine, {{"NSUB", 4.0}}, [](deck::MbDeckOptions& o) {
            o.origin.setZero();
            o.axes.setIdentity();
        });
        const double d1 = set_difference(e4, run_text(plain + kWhirl, "multibody.rdk", balanced).at(0), n1);
        const std::string named = converted(kEngine, {{"NSUB", 4.0}}, [](deck::MbDeckOptions& o) {
            o.prefix = "E1_";
            o.ground_node = "BASE";
        });
        const std::string base =
            "@NODE_DEFINITION {\n    @NODE_NAME {BASE} { @POSITION {2, -1, 0.5} @FIXED {YES} }\n}\n";
        const double d2 = set_difference(
            e4, run_text(base + named + kWhirl, "multibody.rdk", {{"E1_UNBALANCE_FACTOR", 0.0}}).at(0), n2);
        bool prefixed = named.find("{GROUND") == std::string::npos && named.find("@NODES {BASE, ") != std::string::npos;
        int names = 0;
        for (size_t at = named.find("_NAME {"); at != std::string::npos; at = named.find("_NAME {", at + 1)) {
            prefixed = prefixed && named.compare(at + 7, 3, "E1_") == 0;
            ++names;
        }
        std::printf("   %d eigenvalues below 8000 rad/s: within %.1e for the placement on the axes of the lateral "
                    "model, within %.1e with a prefix on the %d names and a fixed node in place of the ground\n", n1,
                    d1, d2, names);
        check("the eigenvalues do not depend on the placement, on the prefix of the names or on a fixed node that "
              "takes the place of the ground (1e-8)",
              n1 >= 40 && n2 == n1 && d1 < 1e-8 && d2 < 1e-8 && prefixed && names > 100);
    }

    // beam momenta in the axes of the analysis frame: the same eigenvalues about the steady spin
    {
        int n3 = 0;
        const std::string sp = converted(kEngine, {{"NSUB", 4.0}}, [](deck::MbDeckOptions& o) { o.spatial = true; });
        auto count = [](const std::string& s, const std::string& w) {
            size_t n = 0;
            for (size_t at = s.find(w); at != std::string::npos; at = s.find(w, at + 1)) ++n;
            return n;
        };
        const size_t beams = count(sp, "@BEAM_NAME {"), marked = count(sp, "@MOMENTA {SPATIAL}");
        const double d3 = set_difference(e4, run_text(sp + kWhirl, "multibody.rdk", balanced).at(0), n3);
        std::printf("   momenta in the axes of the analysis frame on the %zu beams of the file: %d eigenvalues below "
                    "8000 rad/s within %.1e\n", beams, n3, d3);
        check("with beam momenta in the axes of the analysis frame, written on every beam of the file, the eigenvalues "
              "about the steady spin are the same (3e-8)",
              beams > 0 && marked == beams && count(mb4, "@MOMENTA") == 0 && n3 >= 40 && d3 < 3e-8);
    }

    // response to the two unbalances at constant speed, from rest: 1 and 2 beam elements per lateral element
    {
        const Table hl = read_csv(out + "/RUN_history.csv");
        const char* time_run =
            "@ANALYSIS_DEFINITION {\n"
            "    @ANALYSIS_NAME {RUN} { @ANALYSIS_TYPE {TIME} @TIME_STEP {2e-5} @FINAL_TIME {0.01} }\n"
            "}\n";
        const char* names[5] = {"disk of the first rotor", "disk of the second rotor", "bearing on the housing",
                                "support of the housing", "intershaft bearing"};
        double d[2][5];
        bool rows = true;
        for (int j = 0; j < 2; ++j) {
            const std::string o2 = out + "_time";
            std::remove((o2 + "/RUN.csv").c_str());
            run_text(converted(kEngine, {{"NSUB", j == 0 ? 1.0 : 2.0}}) + time_run, "multibody.rdk", {}, o2);
            const Table hm = read_csv(o2 + "/RUN.csv");
            rows = rows && hm.rows.size() == hl.rows.size() && hm.rows.size() == 501;
            if (!rows) break;
            // lateral axes in the analysis frame: y = (0, 1, 0), z = (-0.8, 0, 0.6)
            auto placed = [&](const std::string& s) {
                std::vector<cplx> z(hm.rows.size());
                for (size_t r = 0; r < z.size(); ++r)
                    z[r] = cplx(hm.value(r, s + ".u2"), -0.8 * hm.value(r, s + ".u1") + 0.6 * hm.value(r, s + ".u3"));
                return z;
            };
            // the axes of the intershaft spring turn with the first rotor
            std::vector<cplx> f4 = columns(hm, "B4_F.f2", "B4_F.f3");
            for (size_t r = 0; r < f4.size(); ++r) f4[r] *= std::exp(cplx(0.0, W * hm.value(r, "time")));
            d[j][0] = difference(columns(hl, "S:S_FAN.y", "S:S_FAN.z"), placed("S_FAN"));
            d[j][1] = difference(columns(hl, "S:S_HPT.y", "S:S_HPT.z"), placed("S_HPT"));
            d[j][2] = difference(columns(hl, "F:B1.y", "F:B1.z"), columns(hm, "B1_F.f2", "B1_F.f3"));
            d[j][3] = difference(columns(hl, "F:SUPPORT.y", "F:SUPPORT.z"),
                                 columns(hm, "SUPPORT_F.f2", "SUPPORT_F.f3"));
            d[j][4] = difference(columns(hl, "F:B4.y", "F:B4.z"), f4);
        }
        double lo = 1e300, hi = 0.0, big = 0.0;
        for (int i = 0; i < 5 && rows; ++i) {
            std::printf("   %-24s differs from the run-up of the lateral model by %.1e and %.1e of its largest value "
                        "with 1 and 2 elements (ratio %.2f)\n", names[i], d[0][i], d[1][i], d[0][i] / d[1][i]);
            lo = std::min(lo, d[0][i] / d[1][i]);
            hi = std::max(hi, d[0][i] / d[1][i]);
            big = std::max(big, d[1][i]);
        }
        check("the response to two unbalances at 800 and 1200 rad/s in 500 time steps is that of the lateral model: "
              "displacements and link forces within 3e-2 with 2 elements, differences in the ratio 3.5 to 4.5",
              rows && big < 3e-2 && lo > 3.5 && hi < 4.5);
    }

    // unbalances at stations of the shafts without a disk: inside the first rotor and at an end of the second one
    {
        const std::string moved =
            replaced(replaced(kEngine, "@UNBALANCE_NAME {U1} { @LOCATION {LP, 0.15}",
                              "@UNBALANCE_NAME {U1} { @LOCATION {LP, 0.5}"),
                     "@UNBALANCE_NAME {U2} { @LOCATION {HP, 0.7}", "@UNBALANCE_NAME {U2} { @LOCATION {HP, 0.8}");
        // the axes of the lateral model in the analysis frame, and its origin
        const Eigen::Vector3d ax(0.6, 0.0, 0.8), ay(0.0, 1.0, 0.0), az(-0.8, 0.0, 0.6), origin(0.4, -0.2, 1.1);
        struct Held {
            const char* beams;
            double station, U, phase;
        };
        const Held held[2] = {{"LP_B", 0.5, 2e-5, 0.3}, {"HP_B", 0.8, 1e-5, -1.1}};
        double sum_error = 0.0, moment_error = 0.0;
        int elements = 0, noted = 0, tables = 0;
        for (int n = 1; n <= 3; ++n) {
            std::vector<std::string> notes;
            const std::string text = converted(moved, {{"NSUB", double(n)}}, nullptr, &notes);
            for (const std::string& t : notes)
                if (t.find("unbalance 'U1' is at a station of the shaft 'LP' without a disk") != std::string::npos ||
                    t.find("unbalance 'U2' is at an end of the shaft 'HP' without a disk") != std::string::npos)
                    ++noted;
            for (size_t at = text.find("@SECTIONS {"); at != std::string::npos; at = text.find("@SECTIONS {", at + 1))
                ++tables;
            // the first moments of mass of the beam elements of each shaft: their sum, and their moment about the
            // station of the unbalance
            const deck::BuiltModel b = deck::build_model(deck::parse_text(text, "multibody.rdk"));
            for (const Held& h : held) {
                Eigen::Vector3d sum = Eigen::Vector3d::Zero(), moment = Eigen::Vector3d::Zero();
                for (const deck::BeamInfo& beam : b.beams) {
                    if (beam.name.compare(0, 4, h.beams) != 0) continue;
                    for (int j = 0; j < beam.nelem; ++j) {
                        const GebElement& e = b.m.elems[beam.elem0 + j];
                        if (e.xi.isZero(0.0)) continue;
                        const Eigen::Vector3d q = e.mu * e.dL * (e.R0 * e.xi);
                        sum += q;
                        moment += (ax.dot(e.rc - origin) - h.station) * q;
                        ++elements;
                    }
                }
                const Eigen::Vector3d U = h.U * (std::cos(h.phase) * ay + std::sin(h.phase) * az);
                sum_error = std::max(sum_error, (sum - U).norm() / h.U);
                moment_error = std::max(moment_error, moment.norm() / (h.U * 0.05));
            }
        }
        std::printf("   unbalances at stations without a disk, 1 to 3 beam elements per lateral element: %d beam "
                    "elements hold them; their first moments of mass sum to the unbalances within %.1e and have a "
                    "moment about the stations of %.1e of the unbalance times the element length; %d notes, %d "
                    "tables of sections\n", elements, sum_error, moment_error, noted, tables);
        check("an unbalance at a station of a shaft without a disk, inside the shaft or at its end, is held by two "
              "beam elements whose first moments of mass sum to it and have no moment about the station (1e-12)",
              elements == 12 && noted == 6 && tables == 6 && sum_error < 1e-12 && moment_error < 1e-12);

        // the response against the run-up of the lateral model, as for the unbalances at the disks
        const std::string lo_ = out + "_moved";
        std::remove((lo_ + "/RUN_history.csv").c_str());
        run_text(moved, "engine.rdk", {}, lo_, {"RUN"});
        const Table hl = read_csv(lo_ + "/RUN_history.csv");
        const char* time_run =
            "@ANALYSIS_DEFINITION {\n"
            "    @ANALYSIS_NAME {RUN} { @ANALYSIS_TYPE {TIME} @TIME_STEP {2e-5} @FINAL_TIME {0.01} }\n"
            "}\n";
        const char* names[5] = {"disk of the first rotor", "disk of the second rotor", "bearing on the housing",
                                "support of the housing", "intershaft bearing"};
        double d[2][5];
        bool rows = true;
        for (int j = 0; j < 2; ++j) {
            const std::string o2 = lo_ + "_time";
            std::remove((o2 + "/RUN.csv").c_str());
            run_text(converted(moved, {{"NSUB", j == 0 ? 1.0 : 2.0}}) + time_run, "multibody.rdk", {}, o2);
            const Table hm = read_csv(o2 + "/RUN.csv");
            rows = rows && hm.rows.size() == hl.rows.size() && hm.rows.size() == 501;
            if (!rows) break;
            auto placed = [&](const std::string& s) {
                std::vector<cplx> z(hm.rows.size());
                for (size_t r = 0; r < z.size(); ++r)
                    z[r] = cplx(hm.value(r, s + ".u2"), -0.8 * hm.value(r, s + ".u1") + 0.6 * hm.value(r, s + ".u3"));
                return z;
            };
            std::vector<cplx> f4 = columns(hm, "B4_F.f2", "B4_F.f3");
            for (size_t r = 0; r < f4.size(); ++r) f4[r] *= std::exp(cplx(0.0, W * hm.value(r, "time")));
            d[j][0] = difference(columns(hl, "S:S_FAN.y", "S:S_FAN.z"), placed("S_FAN"));
            d[j][1] = difference(columns(hl, "S:S_HPT.y", "S:S_HPT.z"), placed("S_HPT"));
            d[j][2] = difference(columns(hl, "F:B1.y", "F:B1.z"), columns(hm, "B1_F.f2", "B1_F.f3"));
            d[j][3] = difference(columns(hl, "F:SUPPORT.y", "F:SUPPORT.z"),
                                 columns(hm, "SUPPORT_F.f2", "SUPPORT_F.f3"));
            d[j][4] = difference(columns(hl, "F:B4.y", "F:B4.z"), f4);
        }
        // The intershaft bearing is at the station of the unbalance at the end of the second rotor. Its force holds
        // the local response to the sudden start, whose difference falls more slowly at these element lengths.
        double lo = 1e300, hi = 0.0, big = 0.0;
        for (int i = 0; i < 5 && rows; ++i) {
            std::printf("   %-24s differs from the run-up of the lateral model by %.1e and %.1e of its largest value "
                        "with 1 and 2 elements (ratio %.2f)\n", names[i], d[0][i], d[1][i], d[0][i] / d[1][i]);
            if (i == 4) continue;
            lo = std::min(lo, d[0][i] / d[1][i]);
            hi = std::max(hi, d[0][i] / d[1][i]);
            big = std::max(big, d[1][i]);
        }
        check("the response to these unbalances is that of the lateral model: displacements and the forces of the "
              "links at the housing within 3.5e-2 with 2 elements, differences in the ratio 3.3 to 4.5; the force of "
              "the intershaft bearing within 8e-2 with 2 elements, less than with 1 element by a factor above 1.5",
              rows && big < 3.5e-2 && lo > 3.3 && hi < 4.5 && d[1][4] < 8e-2 && d[0][4] > 1.5 * d[1][4]);
    }

    // a squeeze film and a contact with friction
    {
        const std::string lo_ = out + "_laws";
        run_text(kLaws, "laws.rdk", {}, lo_);
        const Table hl = read_csv(lo_ + "/RUN_history.csv");
        const char* time_run =
            "@ANALYSIS_DEFINITION {\n"
            "    @ANALYSIS_NAME {RUN} { @ANALYSIS_TYPE {TIME} @TIME_STEP {2e-5} @FINAL_TIME {0.04} }\n"
            "}\n";
        // the second run is on a drive at constant speed and gives speed curves
        const char* time_curves =
            "@ANALYSIS_DEFINITION {\n"
            "    @ANALYSIS_NAME {RUN} {\n"
            "        @ANALYSIS_TYPE {TIME} @TIME_STEP {2e-5} @FINAL_TIME {0.04}\n"
            "        @SPEED_CURVES {\n"
            "            @ANGLE {ROT_ANGLE.angle} @RECORD {L_SFD, SFD_L.f2, SFD_L.f3}\n"
            "            @ECCENTRICITY {E_SFD, SFD_L.eccentricity} @CONTACT {N_RUB, RUB_L.normal}\n"
            "            @SPEED_BIN {40} @CURVE_METHOD {FIT} @MINIMUM_1X_SPEED {10}\n"
            "        }\n"
            "    }\n"
            "}\n";
        const char* names[5] = {"disk displacement", "film force", "film eccentricity ratio", "contact force",
                                "contact normal force"};
        double d[2][5];
        bool rows = true;
        int touching = 0;
        for (size_t r = 0; r < hl.rows.size(); ++r)
            if (hl.value(r, "N:RUB") > 1.0) ++touching;
        const std::string o2 = out + "_laws_time";
        std::remove((o2 + "/RUN_curves.csv").c_str());
        for (int j = 0; j < 2; ++j) {
            std::remove((o2 + "/RUN.csv").c_str());
            const std::string mb = converted(kLaws, {{"NSUB", j == 0 ? 1.0 : 2.0}},
                                             [j](deck::MbDeckOptions& o) { o.drive = j == 1; });
            run_text(mb + (j == 1 ? time_curves : time_run), "multibody.rdk", {}, o2);
            const Table hm = read_csv(o2 + "/RUN.csv");
            rows = rows && hm.rows.size() == hl.rows.size() && hm.rows.size() == 2001;
            if (!rows) break;
            d[j][0] = difference(columns(hl, "S:P1.y", "S:P1.z"), columns(hm, "P1.u2", "P1.u3"));
            d[j][1] = difference(columns(hl, "L:SFD.y", "L:SFD.z"), columns(hm, "SFD_L.f2", "SFD_L.f3"));
            d[j][2] = difference(columns(hl, "E:SFD"), columns(hm, "SFD_L.eccentricity"));
            d[j][3] = difference(columns(hl, "L:RUB.y", "L:RUB.z"), columns(hm, "RUB_L.f2", "RUB_L.f3"));
            d[j][4] = difference(columns(hl, "N:RUB"), columns(hm, "RUB_L.normal"));
        }
        double lo = 1e300, hi = 0.0, big = 0.0;
        for (int i = 0; i < 5 && rows; ++i) {
            std::printf("   %-24s differs from the nonlinear run-up of the lateral model by %.1e and %.1e of its "
                        "largest value with 1 and 2 elements (ratio %.2f)\n", names[i], d[0][i], d[1][i],
                        d[0][i] / d[1][i]);
            lo = std::min(lo, d[0][i] / d[1][i]);
            hi = std::max(hi, d[0][i] / d[1][i]);
            big = std::max(big, d[1][i]);
        }
        std::printf("   the contact is closed in %d of %zu samples\n", touching, hl.rows.size());
        // curves of the run on the drive: one speed bin holds the samples
        const Table cl = read_csv(lo_ + "/RUN_curves.csv"), cm = read_csv(o2 + "/RUN_curves.csv");
        const char* cols[6][2] = {{"L:SFD.max", "L_SFD.max"}, {"L:SFD.1x", "L_SFD.1x"},
                                  {"E:SFD.max", "E_SFD.max"}, {"E:SFD.min", "E_SFD.min"},
                                  {"N:RUB.max", "N_RUB.max"}, {"N:RUB.contact", "N_RUB.contact"}};
        bool bins = cl.rows.size() == cm.rows.size() && cl.rows.size() == 13;
        double dc = 0.0;
        for (int i = 0; i < 6 && bins; ++i) {
            const size_t r = cl.rows.size() - 1;
            const double a = cl.value(r, cols[i][0]), b = cm.value(r, cols[i][1]);
            for (size_t q = 0; q < r; ++q) bins = bins && std::isnan(cm.value(q, cols[i][1]));
            std::printf("   curve value %-14s %.5g in the lateral run-up, %.5g in the multibody run on a drive\n",
                        cols[i][0], a, b);
            dc = std::max(dc, std::fabs(b - a) / std::fabs(a));
        }
        check("the speed curves of the run on a drive at constant speed hold the values of the lateral run-up in the "
              "one speed bin of the run: force, eccentricity ratio and contact within 5e-2", bins && dc < 5e-2);
        const std::string linear = converted(replaced(kLaws, "@NONLINEAR_LAWS {YES}", "@NONLINEAR_LAWS {NO}"), {});
        check("a squeeze film on a housing and a rub with friction at the disk give the forces of the nonlinear run-up "
              "of the lateral model: within 4e-2 with 2 elements, differences in the ratio 3.5 to 4.5",
              rows && touching > 100 && big < 4e-2 && lo > 3.5 && hi < 4.5);
        check("without the option the deck holds the linear coefficients of the links and no law",
              linear.find("@NONLINEAR_LAW") == std::string::npos &&
                  converted(kLaws, {}).find("@LAW_TYPE {SQUEEZE_FILM}") != std::string::npos);
    }

    // links from the housing to the rotor (point B turns), one of them with a linear law, and a contact that is
    // closed at the initial time
    {
        const std::string b2 = "    @LINK_NAME {B2} { @POINT_A {ROT, 0.6} @STIFFNESS {3.0e7} @DAMPING {500} }\n";
        const std::string text = replaced(
            kLaws, b2,
            b2 +
                "    @LINK_NAME {SEAL} {\n"
                "        @POINT_A {HOUSING} @POINT_B {ROT, 0} @STIFFNESS {2.0e6, 5.0e5, -5.0e5, 2.5e6} @DAMPING {150}\n"
                "        @NONLINEAR_LAW {\n"
                "            @LAW_TYPE {LINEAR} @STIFFNESS {1.0e6, 3.0e5, -2.0e5, 1.5e6} @DAMPING {80, 60}\n"
                "        }\n"
                "    }\n"
                "    @LINK_NAME {RUB2} {\n"
                "        @POINT_A {HOUSING} @POINT_B {ROT, 0}\n"
                "        @NONLINEAR_LAW {\n"
                "            @LAW_TYPE {CONTACT} @CLEARANCE {1e-6} @CENTER {2e-6, -1e-6} @CONTACT_STIFFNESS {2.0e6}\n"
                "            @PENETRATION_SMOOTHING {1e-7} @FORCE_SMOOTHING {0.05} @LINEAR_PART {NONE}\n"
                "        }\n"
                "    }\n");
        const std::string lo_ = out + "_swap";
        run_text(text, "swap.rdk", {}, lo_);
        const Table hl = read_csv(lo_ + "/RUN_history.csv");
        const char* time_run =
            "@ANALYSIS_DEFINITION {\n"
            "    @ANALYSIS_NAME {RUN} { @ANALYSIS_TYPE {TIME} @TIME_STEP {2e-5} @FINAL_TIME {0.04} }\n"
            "}\n";
        auto opposite = [](std::vector<cplx> z) {
            for (cplx& v : z) v = -v;
            return z;
        };
        const char* names[4] = {"seal displacement", "seal force", "contact force", "contact normal force"};
        double d[2][4], first = 1e300;
        bool rows = true, held = false;
        int touching = 0;
        for (size_t r = 0; r < hl.rows.size(); ++r)
            if (hl.value(r, "N:RUB2") > 1.0) ++touching;
        const std::string o2 = out + "_swap_time";
        for (int j = 0; j < 2; ++j) {
            std::remove((o2 + "/RUN.csv").c_str());
            const std::string mb = converted(text, {{"NSUB", j == 0 ? 1.0 : 2.0}});
            // node a is the housing: the coefficients of the law are added, and the center changes its sign
            held = mb.find("@NODES {HOUSING, ROT_N1} @FREE_ROTATION {YES}") != std::string::npos &&
                   mb.find("0, 3000000, 800000, 0, 0, 0,") != std::string::npos &&
                   mb.find("0, -700000, 4000000, 0, 0, 0,") != std::string::npos &&
                   mb.find("@DAMPING {0, 230, 210, 0, 0, 0}") != std::string::npos &&
                   mb.find("@CENTER {-1.9999999999999999e-06, 9.9999999999999995e-07}") != std::string::npos;
            run_text(mb + time_run, "multibody.rdk", {}, o2);
            const Table hm = read_csv(o2 + "/RUN.csv");
            rows = rows && hm.rows.size() == hl.rows.size() && hm.rows.size() == 2001;
            if (!rows) break;
            d[j][0] = difference(columns(hl, "R:SEAL.y", "R:SEAL.z"), opposite(columns(hm, "SEAL_D.d2", "SEAL_D.d3")));
            d[j][1] = difference(columns(hl, "F:SEAL.y", "F:SEAL.z"), opposite(columns(hm, "SEAL_F.f2", "SEAL_F.f3")));
            d[j][2] = difference(columns(hl, "L:RUB2.y", "L:RUB2.z"), opposite(columns(hm, "RUB2_L.f2", "RUB2_L.f3")));
            d[j][3] = difference(columns(hl, "N:RUB2"), columns(hm, "RUB2_L.normal"));
            // the seal starts without deformation and without rate: its force at the initial time is zero, while
            // the contact acts on the same node of the shaft
            first = std::hypot(hm.value(0, "SEAL_F.f2"), hm.value(0, "SEAL_F.f3")) / hm.value(0, "RUB2_L.normal");
        }
        double lo = 1e300, hi = 0.0, big = 0.0;
        for (int i = 0; i < 4 && rows; ++i) {
            std::printf("   %-24s differs from the nonlinear run-up of the lateral model by %.1e and %.1e of its "
                        "largest value with 1 and 2 elements (ratio %.2f)\n", names[i], d[0][i], d[1][i],
                        d[0][i] / d[1][i]);
            if (i != 1) {
                lo = std::min(lo, d[0][i] / d[1][i]);
                hi = std::max(hi, d[0][i] / d[1][i]);
            }
            big = std::max(big, d[1][i]);
        }
        std::printf("   the contact is closed in %d of %zu samples; force of the seal at the initial time %.1e of the "
                    "contact force\n", touching, hl.rows.size(), first);
        check("a link whose point B alone turns has the housing as node a: its sensors give the opposite of the "
              "lateral outputs, a linear law adds its coefficients and the center of a contact changes its sign; "
              "within 5e-2 with 2 elements, differences of displacement and contact in the ratio 3.5 to 4.5",
              rows && held && touching > 1000 && big < 5e-2 && lo > 3.5 && hi < 4.5);
        check("a damper on a node of the shaft starts with the velocity of the initial motion: its force at the "
              "initial time is zero while a contact acts on that node (1e-9 of the contact force)", first < 1e-9);
    }

    // run-up on a drive: the speed curves of the time analysis against those of the lateral run-up
    {
        const std::string ro = out + "_runup";
        run_text(kRunup, "runup.rdk", {}, ro);
        const std::string up =
            "@ANALYSIS_DEFINITION {\n"
            "    @ANALYSIS_NAME {UP} {\n"
            "        @ANALYSIS_TYPE {TIME} @TIME_STEP {5e-5} @FINAL_TIME {0.25} @OUTPUT_EVERY {2}\n"
            "        @SPEED_CURVES {\n"
            "            @ANGLE {ROT_ANGLE.angle}\n"
            "            @RECORD {P1, P1.u2, P1.u3} @RECORD {F_B1, B1_F.f2, B1_F.f3} @RECORD {F_B2, B2_F.f2, B2_F.f3}\n"
            "            @SPEED_BIN {25} @MINIMUM_1X_SPEED {50} @EDGE_TIME {0.02}\n"
            "        }\n"
            "    }\n"
            "}\n";
        const Table cl = read_csv(ro + "/UP_curves.csv");
        const char* pairs[3][2] = {{"S:P1", "P1"}, {"F:B1", "F_B1"}, {"F:B2", "F_B2"}};
        double d1[2][3], dm[2][3];
        int bins = 0;
        bool same = !cl.rows.empty(), said = true;
        for (int j = 0; j < 2 && same; ++j) {
            const std::string mb = converted(kRunup, {{"NSUB", j == 0 ? 1.0 : 2.0}});
            std::remove((ro + "_mb/UP_curves.csv").c_str());
            std::remove((ro + "_mb/log.txt").c_str());
            run_text(mb + up, "multibody.rdk", {{"SPEED_RATE", 2800.0}}, ro + "_mb");
            const Table cm = read_csv(ro + "_mb/UP_curves.csv");
            same = cl.rows.size() == cm.rows.size();
            for (int i = 0; i < 3 && same; ++i) {
                double peak_1x = 0.0, peak_max = 0.0;
                d1[j][i] = dm[j][i] = 0.0;
                bins = 0;
                for (size_t r = 0; r < cl.rows.size(); ++r) {
                    const double a = cl.value(r, std::string(pairs[i][0]) + ".1x");
                    const double b = cm.value(r, std::string(pairs[i][1]) + ".1x");
                    same = same && std::isnan(a) == std::isnan(b) && cl.value(r, "speed") == cm.value(r, "speed");
                    if (std::isnan(a) || std::isnan(b)) continue;
                    const double am = cl.value(r, std::string(pairs[i][0]) + ".max");
                    const double bm = cm.value(r, std::string(pairs[i][1]) + ".max");
                    peak_1x = std::max(peak_1x, a);
                    peak_max = std::max(peak_max, am);
                    d1[j][i] = std::max(d1[j][i], std::fabs(b - a));
                    dm[j][i] = std::max(dm[j][i], std::fabs(bm - am));
                    ++bins;
                }
                d1[j][i] /= peak_1x;
                dm[j][i] /= peak_max;
            }
            said = said && read_text(ro + "_mb/log.txt").find("speed curves: 2501 samples of 3 records") !=
                               std::string::npos &&
                   mb.find("!     @ANGLE {ROT_ANGLE.angle} @SPEED_RATIO {1}") != std::string::npos;
        }
        double worst_1x = 0.0, worst_max = 0.0;
        for (int i = 0; i < 3 && same; ++i) {
            std::printf("   %-5s %d speed bins with a synchronous amplitude: it differs from the curve of the lateral "
                        "run-up by %.1e and %.1e of its peak with 1 and 2 elements, the largest value by %.1e and "
                        "%.1e\n", pairs[i][0], bins, d1[0][i], d1[1][i], dm[0][i], dm[1][i]);
            worst_1x = std::max(worst_1x, d1[1][i]);
            worst_max = std::max(worst_max, dm[1][i]);
        }
        check("a run-up of the multibody deck on its drive gives the speed curves of the lateral run-up: synchronous "
              "amplitudes and largest values of a displacement and two bearing forces within 3e-2 of their peaks with "
              "2 elements; the largest difference, of the force of the bearing near a node of the whirl, falls by 4",
              same && said && bins >= 20 && worst_1x < 3e-2 && worst_max < 3e-2 && d1[0][1] / d1[1][1] > 3.5 &&
                  d1[0][1] / d1[1][1] < 4.5);
    }

    // spin-up on a drive: a deck that starts with a static analysis turns the rotor up from rest. Later than the
    // spin-up time T the angle of the drive is W (t - T / 2), so the response is that of the run that starts at the
    // speed W, taken T / 2 earlier, once the start of each run has decayed.
    {
        const std::string so = out + "_spinup";
        const double W = 200.0, T = 0.05;
        const std::string drive = "@DRIVE {YES} @DRIVE_STIFFNESS {1e7}";
        const std::string up = converted(replaced(kRunup, drive, drive + " @SPIN_UP_TIME {0.05}"), {{"NSUB", 2.0}});
        const std::string at = converted(kRunup, {{"NSUB", 2.0}});
        const bool text = up.find("@INITIAL_MOTION_DEFINITION") == std::string::npos &&
                          up.find("@SPIN_UP_TIME {0.05") != std::string::npos &&
                          up.find("OMEGA * if(t < SPIN_UP_TIME,") != std::string::npos &&
                          at.find("@INITIAL_MOTION_DEFINITION") != std::string::npos &&
                          at.find("SPIN_UP_TIME") == std::string::npos;
        const std::string head = "@ANALYSIS_DEFINITION {\n";
        const std::string run =
            "    @ANALYSIS_NAME {RUN} { @ANALYSIS_TYPE {TIME} @TIME_STEP {5e-5} @FINAL_TIME {0.8} @OUTPUT_EVERY {2} }\n"
            "}\n";
        for (const char* f : {"/RUN.csv", "_at/RUN.csv"}) std::remove((so + f).c_str());
        const std::string still = "    @ANALYSIS_NAME {STATIC} { @ANALYSIS_TYPE {STATIC} }\n";
        run_text(up + head + still + run, "multibody.rdk", {}, so);
        run_text(at + head + run, "multibody.rdk", {}, so + "_at");
        const Table a = read_csv(so + "/RUN.csv"), b = read_csv(so + "_at/RUN.csv");
        const size_t n = a.rows.size(), shift = 250;   // T / 2 in samples of 1e-4 s
        bool same = n == 8001 && b.rows.size() == n;
        double angle = 0.0, half = 0.0, rest = 0.0, du = 0.0, df = 0.0, au = 0.0, af = 0.0;
        if (same) {
            for (size_t r = 501; r < n; ++r) {   // later than T
                const double t = a.value(r, "time");
                angle = std::max(angle, std::fabs(a.value(r, "ROT_ANGLE.angle") / (W * (t - 0.5 * T)) - 1.0));
            }
            half = std::fabs(a.value(250, "ROT_ANGLE.angle") / (0.09375 * W * T) - 1.0);
            rest = std::fabs(a.value(0, "ROT_ANGLE.angle"));
            const std::vector<cplx> ua = columns(a, "P1.u2", "P1.u3"), ub = columns(b, "P1.u2", "P1.u3");
            const std::vector<cplx> fa = columns(a, "B1_F.f2", "B1_F.f3"), fb = columns(b, "B1_F.f2", "B1_F.f3");
            for (size_t r = 7000; r < n; ++r) {   // the last 0.1 s of the run with the spin-up
                du = std::max(du, std::abs(ua[r] - ub[r - shift]));
                df = std::max(df, std::abs(fa[r] - fb[r - shift]));
                au = std::max(au, std::abs(ub[r - shift]));
                af = std::max(af, std::abs(fb[r - shift]));
            }
        }
        const bool r11 = refused(kRunup, "a spin-up time needs a drive",
                                 [](deck::MbDeckOptions& o) { o.drive = false; o.spin_up = 0.05; });
        const bool r12 = refused(replaced(kRunup, drive, drive + " @SPIN_UP_TIME {0}"), "expected a positive value");
        std::printf("   spin-up in %.2f s to %.0f rad/s after a static analysis: the angle of the drive is "
                    "W (t - T / 2) within %.1e later than T and 0.09375 W T within %.1e at T / 2, and %.1e at the "
                    "start\n   in the last 0.1 s the displacement of the disk and the force of a bearing differ "
                    "by %.1e and %.1e of their amplitudes from those of the run that starts at the speed, at the same "
                    "shaft angle\n   refused: spin-up time without a drive %d, of zero %d\n",
                    T, W, angle, half, rest, same ? du / au : -1.0, same ? df / af : -1.0, r11, r12);
        check("with a spin-up time the deck has no initial motion, and after a static analysis its drive turns the "
              "rotor up from rest: the angle of the drive within 1e-12, and the displacement of the disk and the force "
              "of a bearing within 2e-3 of those of the run that starts at the speed",
              text && same && angle < 1e-12 && half < 1e-12 && rest == 0.0 && du < 2e-3 * au && df < 2e-3 * af &&
                  r11 && r12);
    }

    // a frame that moves across the rotor axis: gravity, a static analysis and a spin-up, with the frame velocity
    // and without it. With beam momenta in the axes of the analysis frame the velocity changes nothing. With momenta
    // in the section frame it adds a constant force across the axis and the velocity: c m V W (W dt)^2 for the mass
    // m of the shaft, with c = 0.09896 for the spectral radius 0.6 of the time integration (t_mb_rigid, part L).
    {
        const std::string so = out + "_frame";
        const double W = 200.0, dt = 5e-5, V = 40.0, mass = 7850.0 * 5.03e-3 * 0.6, c = 0.0989583;
        const std::string drive = "@DRIVE {YES} @DRIVE_STIFFNESS {1e7}";
        const std::string up = drive + " @SPIN_UP_TIME {0.05}";
        const std::string files[2] = {
            converted(replaced(kRunup, drive, up), {{"NSUB", 2.0}}),
            converted(replaced(kRunup, drive, up + " @BEAM_MOMENTA {SPATIAL}"), {{"NSUB", 2.0}})};
        const std::string run =
            "@ANALYSIS_DEFINITION {\n"
            "    @ANALYSIS_NAME {STATIC} { @ANALYSIS_TYPE {STATIC} }\n"
            "    @ANALYSIS_NAME {RUN} { @ANALYSIS_TYPE {TIME} @TIME_STEP {5e-5} @FINAL_TIME {0.8} @OUTPUT_EVERY {2} }\n"
            "}\n";
        const char* envs[2] = {"@ENVIRONMENT { @GRAVITY {0, 0, -9.81} }\n",
                               "@ENVIRONMENT { @GRAVITY {0, 0, -9.81} @FRAME_VELOCITY {3, 0, 40} }\n"};
        const char* tags[2][2] = {{"_sec0", "_sec1"}, {"_spa0", "_spa1"}};
        double added[2] = {0.0, 0.0}, spread[2] = {0.0, 0.0}, across[2] = {0.0, 0.0}, weight = 0.0;
        bool rows = true;
        for (int f = 0; f < 2; ++f) {
            Table t[2];
            for (int v = 0; v < 2; ++v) {
                std::remove((so + tags[f][v] + "/RUN.csv").c_str());
                run_text(envs[v] + files[f] + run, "multibody.rdk", {}, so + tags[f][v]);
                t[v] = read_csv(so + tags[f][v] + "/RUN.csv");
            }
            const size_t n = t[0].rows.size();
            rows = rows && n == 8001 && t[1].rows.size() == n;
            if (!rows) continue;
            std::vector<cplx> d(n);
            for (int v = 0; v < 2; ++v) {
                const std::vector<cplx> b1 = columns(t[v], "B1_F.f2", "B1_F.f3"),
                                        b2 = columns(t[v], "B2_F.f2", "B2_F.f3");
                for (size_t r = 0; r < n; ++r) d[r] += (v ? 1.0 : -1.0) * (b1[r] + b2[r]);
                if (v == 0) {  // mean over the last 0.3 s, about 10 turns: the weight of the rotor
                    cplx m0 = 0.0;
                    for (size_t r = 5000; r < n; ++r) m0 += (b1[r] + b2[r]) / double(n - 5000);
                    weight = std::abs(m0);
                }
            }
            cplx mean = 0.0;
            for (size_t r = 5000; r < n; ++r) mean += d[r] / double(n - 5000);
            for (size_t r = 5000; r < n; ++r) spread[f] = std::max(spread[f], std::abs(d[r] - mean));
            added[f] = std::abs(mean);
            across[f] = std::fabs(mean.real());
        }
        const double predicted = c * mass * V * W * (W * dt) * (W * dt);
        const bool r13 = refused(replaced(kRunup, drive, drive + " @BEAM_MOMENTA {FRAME}"),
                                 "expected one of SECTION, SPATIAL");
        std::printf("   frame velocity (3, 0, 40) m/s, rotor axis x, gravity along -z, static analysis and spin-up to "
                    "%.0f rad/s; mean over the last 0.3 s; bearings hold %.3f N at rest\n   momenta in the section "
                    "frame: the velocity adds %.4f N to the two bearings (%.4f N across the velocity), within %.1e of "
                    "its mean; c m V W (W dt)^2 = %.4f N, ratio %.4f\n   momenta in the axes of the analysis frame: "
                    "it adds %.1e N, within %.1e\n   refused: another word for the momenta %d\n",
                    W, weight, added[0], across[0], spread[0], predicted, added[0] / predicted, added[1], spread[1],
                    r13);
        check("in a frame that moves across the rotor axis, after a static analysis and a spin-up: beam momenta in the "
              "axes of the analysis frame give the bearing forces of the frame at rest (1e-9 of the weight); momenta "
              "in the section frame add a constant force across axis and velocity, c m V W (W dt)^2 within 1 %",
              rows && std::fabs(weight / ((mass + 6.0) * 9.81) - 1.0) < 1e-3 && added[1] < 1e-9 * weight &&
                  spread[1] < 1e-9 * weight && std::fabs(added[0] / predicted - 1.0) < 0.01 &&
                  across[0] > 0.99 * added[0] && spread[0] < 0.005 * added[0] && r13);
    }

    // blocks of speed curves that are refused
    {
        const std::string mb = converted(kRunup, {});
        const std::string up =
            "@ANALYSIS_DEFINITION {\n"
            "    @ANALYSIS_NAME {UP} {\n"
            "        @ANALYSIS_TYPE {TIME} @TIME_STEP {5e-5} @FINAL_TIME {1e-3} @OUTPUT_EVERY {2}\n"
            "        @SPEED_CURVES { @ANGLE {ROT_ANGLE.angle}"
            " @RECORD {P1, P1.u2, P1.u3} @RECORD {F_B1, B1_F.f2, B1_F.f3} }\n"
            "    }\n"
            "}\n";
        const bool s1 = stops(mb + replaced(up, "@ANGLE {ROT_ANGLE.angle}", "@ANGLE {ROT_ANGLE.turn}"),
                              "no sensor value named 'ROT_ANGLE.turn'");
        const bool s2 = stops(mb + replaced(up, "@RECORD {P1, P1.u2, P1.u3}", "@RECORD {P1, P1.u2}"),
                              "expected a name and two sensor values");
        const bool s3 = stops(mb + replaced(up, "@RECORD {F_B1,", "@RECORD {P1,"), "the name 'P1' is given twice");
        const bool s4 = stops(mb + replaced(up, "@FINAL_TIME {1e-3}", "@FINAL_TIME {1e-4}"),
                              "the speed curves need three output points or more");
        const bool s5 = stops(mb + replaced(up, " @RECORD {P1, P1.u2, P1.u3} @RECORD {F_B1, B1_F.f2, B1_F.f3}", ""),
                              "expected at least one @RECORD, @ECCENTRICITY or @CONTACT");
        std::printf("   refused: unknown sensor value %d, record without its second value %d, name given twice %d, "
                    "two output points %d, no record %d\n", s1, s2, s3, s4, s5);
        check("a block of speed curves with an unknown sensor value, an incomplete record, a name given twice, fewer "
              "than three output points or no record is refused", s1 && s2 && s3 && s4 && s5);
    }

    // models that the deck cannot hold
    {
        // a shaft of one element with an unbalance at its end
        const char* stub =
            "@MATERIAL_DEFINITION {\n"
            "    @MATERIAL_NAME {STEEL} { @YOUNG_MODULUS {2.0e11} @POISSON_RATIO {0.3} @DENSITY {7850} }\n"
            "}\n"
            "@SHAFT_DEFINITION {\n"
            "    @SHAFT_NAME {ROT} {\n"
            "        @SPEED_RATIO {1} @ELEMENT_LENGTH {0.2}\n"
            "        @SEGMENT { @X {0, 0.2} @MATERIAL_NAME {STEEL} @AREA {7.07e-4} @INERTIA {3.98e-8} }\n"
            "    }\n"
            "}\n"
            "@LINK_DEFINITION {\n"
            "    @LINK_NAME {B1} { @POINT_A {ROT, 0} @STIFFNESS {1.0e7} }\n"
            "    @LINK_NAME {B2} { @POINT_A {ROT, 0.2} @STIFFNESS {1.0e7} }\n"
            "}\n"
            "@UNBALANCE_DEFINITION {\n"
            "    @UNBALANCE_NAME {U1} { @LOCATION {ROT, 0.2} @UNBALANCE {1e-5} }\n"
            "}\n"
            "@ANALYSIS_DEFINITION {\n"
            "    @ANALYSIS_NAME {MB} { @ANALYSIS_TYPE {MULTIBODY_DECK} @SPEED {500} }\n"
            "}\n";
        const bool r1 = refused(stub, "the unbalance 'U1' is at an end of the shaft 'ROT', which has one beam element");
        const bool r2 = refused(replaced(kEngine, "@POINT_B {LP, 0.8}", "@POINT_B {LP, 0.75}"),
                                "link 'B4': the two points of a link must be at one station");
        const bool r3 = refused(replaced(kEngine, "-2.0e6, 1.5e7} @DAMPING {C4}", "-2.0e6, 1.6e7} @DAMPING {C4}"),
                                "link 'B4' joins two turning parts: its coefficients must be isotropic");
        const bool r4 = refused(kEngine, "link 'B4' joins two turning parts with damping",
                                [](deck::MbDeckOptions& o) { o.drive = true; });
        const bool r5 = refused(replaced(kLaws, "@POINT_A {HOUSING} @STIFFNESS {4.0e6}",
                                         "@POINT_A {HOUSING} @OFFSET {0.01} @STIFFNESS {4.0e6}"),
                                "link 'SFD': a squeeze film or a contact at an offset");
        const std::string tilt = "@TILT_STIFFNESS {2.0e4} @TILT_DAMPING {CT4}\n";
        const std::string rub = "        @NONLINEAR_LAW { @LAW_TYPE {CONTACT} @CLEARANCE {1e-4} }\n";
        const bool r6 = refused(replaced(kEngine, tilt, tilt + rub),
                                "link 'B4' joins two turning parts: a squeeze film or a contact",
                                [](deck::MbDeckOptions& o) { o.laws = true; });
        const bool r7 = refused(replaced(kLaws, "@MASS {6} @TRANSVERSE_INERTIA {0.03} @POLAR_INERTIA {0.06}",
                                         "@MASS {6} @TRANSVERSE_INERTIA {0.03} @POLAR_INERTIA {0}"),
                                "turns and has no polar inertia");
        const bool r8 = refused(replaced(kLaws, "@CENTER {1e-5, -2e-5}", "@CENTER {STATIC}"),
                                "link 'SFD': the center of the law must be given by its two values");
        const std::string table = "@SPIN_TABLE { @SPEED {0, 1000} @SPIN {0, 800} }";
        const bool r9 = refused(replaced(kRunup, "@SPEED_RATIO {1}", table),
                                "'ROT' has a spin table: a drive needs a speed ratio");
        const bool r10 = refused(replaced(kLaws, "@MASS {1.0} @TRANSVERSE_INERTIA {0.002}",
                                          "@MASS {1.0} @TRANSVERSE_INERTIA {0}"), "has no transverse inertia");
        std::printf("   refused: unbalance at the end of a shaft of one element %d, link over two stations %d, "
                    "unequal coefficients "
                    "between turning parts %d, their damping with a drive %d, law at an offset %d, law between "
                    "turning parts %d, turning body without polar inertia %d, center of a law at the static position "
                    "%d, spin table with a drive %d, body without transverse inertia %d\n", r1, r2, r3, r4, r5, r6, r7,
                    r8, r9, r10);
        check("the models that the multibody deck cannot hold are refused with a message that names the object",
              r1 && r2 && r3 && r4 && r5 && r6 && r7 && r8 && r9 && r10);
    }

    // notes: a body at rest without polar inertia, a sensor that the deck leaves out, coefficients and a spin speed
    // taken at the reference speed
    {
        std::string t = replaced(kLaws, "@TRANSVERSE_INERTIA {0.002} @POLAR_INERTIA {0.003}",
                                 "@TRANSVERSE_INERTIA {0.002}");
        t = replaced(t, "    @SENSOR_NAME {P1} {",
                     "    @SENSOR_NAME {V1} { @SENSOR_TYPE {VELOCITY} @LOCATION {ROT, 0.3} }\n    @SENSOR_NAME {P1} {");
        t = replaced(t, "@POINT_A {ROT, 0.6} @STIFFNESS {3.0e7} @DAMPING {500}",
                     "@POINT_A {ROT, 0.6} @STIFFNESS {3.0e7} @DAMPING {500}\n"
                     "        @SPEED_TABLE { @SPEED {0, 1000} @KYY {3.0e7, 5.0e7} @KZZ {3.0e7, 7.0e7} }");
        t = replaced(t, "@SPEED_RATIO {1}", "@SPIN_TABLE { @SPEED {0, 1000} @SPIN {0, 800} }");
        std::vector<std::string> notes;
        const std::string mb = converted(t, {}, nullptr, &notes);
        const char* parts[4] = {"'HOUSING' has no polar inertia: twice its transverse inertia is used",
                                "link 'B2': coefficients at the reference speed 500",
                                "'ROT' has a spin table: its spin speed at the reference speed 500",
                                "sensor 'V1' is left out"};
        int found = 0;
        for (const char* part : parts)
            for (const std::string& n : notes)
                if (n.find(part) != std::string::npos) {
                    ++found;
                    break;
                }
        // the values at 500: stiffnesses 4e7 and 5e7 of the table, spin speed 400, inertia 0.004 about the axis
        const bool values = mb.find("@STIFFNESS {1000000000, 40000000, 50000000, 0, 0, 0}") != std::string::npos &&
                            mb.find("@ANGULAR_VELOCITY {400, 0, 0}") != std::string::npos &&
                            mb.find("@INERTIA {0.0040000000000000001, 0.002, 0.002") != std::string::npos &&
                            mb.find("{V1}") == std::string::npos;
        std::printf("   notes of the deck: %d of 4 found among %zu\n", found, notes.size());
        check("the deck notes a body at rest without polar inertia, coefficients and a spin speed taken at the "
              "reference speed and a sensor left out, and holds the values at that speed", found == 4 && values);
    }
}

// ------------------------------------------------------------------------------------------------- D
// a mass of 1 kg on a spring of 1e4 N/m to the ground and on a damper of 2 N s/m to a sleeve that turns at OMEGA
static const char* kSleeveBody =
    "@PARAMETERS { @OMEGA {300} @V0 {0} @DT {1e-4} }\n"
    "@NODE_DEFINITION {\n"
    "    @NODE_NAME {R} { @POSITION {0, 0, 0} }\n"
    "    @NODE_NAME {T} { @POSITION {0, 0, 0} }\n"
    "}\n"
    "@RIGID_BODY_DEFINITION {\n"
    "    @RIGID_BODY_NAME {MASS} { @NODE_NAME {R} @MASS {1} @INERTIA {0.02, 0.01, 0.01} }\n"
    "    @RIGID_BODY_NAME {SLEEVE} { @NODE_NAME {T} @MASS {50} @INERTIA {2, 1, 1} }\n"
    "}\n"
    "@SPRING_DEFINITION {\n"
    "    @SPRING_NAME {K} { @NODES {GROUND, R} @STIFFNESS {1e6, 1e4, 1e4, 1e3, 1e3, 1e3} }\n"
    "    @SPRING_NAME {HOLD} { @NODES {GROUND, T} @FREE_ROTATION {YES} @STIFFNESS {1e9, 1e9, 1e9, 0, 1e6, 1e6} }\n"
    "    @SPRING_NAME {C} { @NODES {T, R} @FREE_ROTATION {YES} @DAMPING {0, 2, 2, 0, 0, 0} }\n"
    "}\n"
    "@INITIAL_MOTION_DEFINITION {\n"
    "    @INITIAL_MOTION_NAME {SPIN} { @OBJECTS {SLEEVE} @ANGULAR_VELOCITY {OMEGA, 0, 0} }\n"
    "    @INITIAL_MOTION_NAME {KICK} { @OBJECTS {MASS} @VELOCITY {0, V0, 0} }\n"
    "}\n"
    "@SENSOR_DEFINITION {\n"
    "    @SENSOR_NAME {U} { @SENSOR_TYPE {DISPLACEMENT} @OBJECT_NAME {R} }\n"
    "}\n"
    "@ANALYSIS_DEFINITION {\n"
    "    @ANALYSIS_NAME {WHIRL} { @ANALYSIS_TYPE {MODES} @EIGEN_SOLVER {DENSE} @SHIFT {30} @STEADY_SPIN {YES} }\n"
    "}\n";

// the same with a shaft of two beam elements as the sleeve: the damper is on the node between them, which has no body
static const char* kSleeveBeam =
    "@PARAMETERS { @OMEGA {300} @V0 {0} @DT {1e-4} }\n"
    "@SECTION_DEFINITION {\n"
    "    @SECTION_NAME {SLEEVE} {\n"
    "        @AXIAL_STIFFNESS {1e9} @SHEAR_STIFFNESS {4e8, 4e8} @TORSIONAL_STIFFNESS {1e6}\n"
    "        @BENDING_STIFFNESS {1e6, 1e6} @MASS_PER_LENGTH {20} @MASS_MOMENTS_OF_INERTIA {0.01, 0.01}\n"
    "    }\n"
    "}\n"
    "@NODE_DEFINITION {\n"
    "    @NODE_NAME {S1} { @POSITION {-0.1, 0, 0} }\n"
    "    @NODE_NAME {S2} { @POSITION {0, 0, 0} }\n"
    "    @NODE_NAME {S3} { @POSITION {0.1, 0, 0} }\n"
    "    @NODE_NAME {R} { @POSITION {0, 0, 0} }\n"
    "}\n"
    "@BEAM_DEFINITION {\n"
    "    @BEAM_NAME {SA} { @NODES {S1, S2} @NUMBER_OF_ELEMENTS {1} @SECTION_NAME {SLEEVE} }\n"
    "    @BEAM_NAME {SB} { @NODES {S2, S3} @NUMBER_OF_ELEMENTS {1} @SECTION_NAME {SLEEVE} }\n"
    "}\n"
    "@RIGID_BODY_DEFINITION {\n"
    "    @RIGID_BODY_NAME {MASS} { @NODE_NAME {R} @MASS {1} @INERTIA {0.02, 0.01, 0.01} }\n"
    "}\n"
    "@SPRING_DEFINITION {\n"
    "    @SPRING_NAME {K} { @NODES {GROUND, R} @STIFFNESS {1e6, 1e4, 1e4, 1e3, 1e3, 1e3} }\n"
    "    @SPRING_NAME {HOLD_A} { @NODES {GROUND, S1} @FREE_ROTATION {YES} @STIFFNESS {1e9, 1e9, 1e9, 0, 0, 0} }\n"
    "    @SPRING_NAME {HOLD_B} { @NODES {GROUND, S3} @FREE_ROTATION {YES} @STIFFNESS {0, 1e9, 1e9, 0, 0, 0} }\n"
    "    @SPRING_NAME {C} { @NODES {S2, R} @FREE_ROTATION {YES} @DAMPING {0, 2, 2, 0, 0, 0} }\n"
    "}\n"
    "@INITIAL_MOTION_DEFINITION {\n"
    "    @INITIAL_MOTION_NAME {SPIN} { @OBJECTS {SA, SB} @ANGULAR_VELOCITY {OMEGA, 0, 0} }\n"
    "    @INITIAL_MOTION_NAME {KICK} { @OBJECTS {MASS} @VELOCITY {0, V0, 0} }\n"
    "}\n"
    "@SENSOR_DEFINITION {\n"
    "    @SENSOR_NAME {U} { @SENSOR_TYPE {DISPLACEMENT} @OBJECT_NAME {R} }\n"
    "    @SENSOR_NAME {FC} { @SENSOR_TYPE {FORCE} @OBJECT_NAME {C} }\n"
    "}\n"
    "@ANALYSIS_DEFINITION {\n"
    "    @ANALYSIS_NAME {WHIRL} { @ANALYSIS_TYPE {MODES} @EIGEN_SOLVER {DENSE} @SHIFT {30} @STEADY_SPIN {YES} }\n"
    "}\n";

static void case_turning_damper() {
    std::printf("D  a damper on a turning part\n");
    // m z'' + c (z' - i W z) + k z = 0 for z = y + i z: the damper acts on the velocity seen from the sleeve
    const double c = 2.0, m = 1.0, k = 1e4, W = 300.0;
    const cplx root = std::sqrt(cplx(0.25 * c * c / (m * m) - k / m, W * c / m));
    const cplx s1 = -0.5 * c / m + root, s2 = -0.5 * c / m - root;
    const cplx fwd = s1, bwd = std::conj(s2);
    const char* texts[2] = {kSleeveBody, kSleeveBeam};
    const char* what[2] = {"a rigid body", "a beam node without a body"};
    double worst = 0.0;
    for (int i = 0; i < 2; ++i) {
        const std::vector<cplx> e = run_text(texts[i], "sleeve.rdk", {}).at(0);
        const cplx f = nearest(e, fwd), b = nearest(e, bwd);
        const double d = std::max(std::abs(f - fwd), std::abs(b - bwd)) / std::abs(fwd);
        std::printf("   sleeve as %s: forward whirl %+.5f%+.4fi, backward whirl %+.5f%+.4fi 1/s; within %.1e of the "
                    "roots %+.5f and %+.5f 1/s of a damper in turning axes\n", what[i], f.real(), f.imag(), b.real(),
                    b.imag(), d, fwd.real(), bwd.real());
        worst = std::max(worst, d);
    }
    check("the damper of a spring acts in the axes of its node a: with that node on a sleeve at 300 rad/s the forward "
          "whirl at 100 rad/s grows and the backward whirl decays twice as fast, as the exact roots (1e-6), for a "
          "sleeve that is a rigid body and for a node of a turning beam",
          worst < 1e-6 && fwd.real() > 1.9 && bwd.real() < -3.9);

    // the same linearization after a time analysis
    {
        const std::string run =
            "    @ANALYSIS_NAME {RUN} { @ANALYSIS_TYPE {TIME} @TIME_STEP {1e-4} @FINAL_TIME {5e-2} }\n";
        const std::string mark = "    @ANALYSIS_NAME {WHIRL} {";
        const std::vector<cplx> e0 = run_text(kSleeveBeam, "sleeve.rdk", {}).at(0);
        const std::vector<cplx> et = run_text(replaced(kSleeveBeam, mark, run + mark), "sleeve.rdk", {}).at(0);
        int n = 0;
        const double d = set_difference(e0, et, n);
        std::printf("   after 500 time steps: %d eigenvalues below 8000 rad/s within %.1e of those at the initial "
                    "conditions\n", n, d);
        check("the eigenvalues at the initial conditions are those after a time analysis: the initial state holds the "
              "angular velocity of the beam node that the damper reads (1e-8)", n >= 4 && d < 1e-8);
    }

    // response to an initial velocity of the mass against the exact solution, two time steps
    {
        const double v0 = 0.01;
        const std::string run =
            "    @ANALYSIS_NAME {RUN} { @ANALYSIS_TYPE {TIME} @TIME_STEP {DT} @FINAL_TIME {5e-2} }\n";
        const std::string mark = "    @ANALYSIS_NAME {WHIRL} {";
        const std::string text = replaced(kSleeveBeam, mark, run + mark);
        double e[2], ef[2], f0 = 0.0;
        for (int j = 0; j < 2; ++j) {
            const std::string out = g_out + "/sleeve";
            std::remove((out + "/RUN.csv").c_str());
            run_text(text, "sleeve.rdk", {{"V0", v0}, {"DT", j == 0 ? 1e-4 : 5e-5}}, out, {"RUN"});
            const Table t = read_csv(out + "/RUN.csv");
            double big = 0.0, bigf = 0.0;
            e[j] = ef[j] = 0.0;
            for (size_t r = 0; r < t.rows.size(); ++r) {
                const double tt = t.value(r, "time");
                const cplx z = v0 * (std::exp(s1 * tt) - std::exp(s2 * tt)) / (s1 - s2);
                const cplx zd = v0 * (s1 * std::exp(s1 * tt) - s2 * std::exp(s2 * tt)) / (s1 - s2);
                // force of the damper on the sleeve in the axes of the sleeve: c times the velocity seen from it
                const cplx f = c * (zd - cplx(0.0, W) * z) * std::exp(cplx(0.0, -W * tt));
                big = std::max(big, std::abs(z));
                bigf = std::max(bigf, std::abs(f));
                e[j] = std::max(e[j], std::abs(cplx(t.value(r, "U.u2"), t.value(r, "U.u3")) - z));
                ef[j] = std::max(ef[j], std::abs(cplx(t.value(r, "FC.f2"), t.value(r, "FC.f3")) - f));
            }
            e[j] /= big;
            ef[j] /= bigf;
            f0 = std::hypot(t.value(0, "FC.f2") - c * v0, t.value(0, "FC.f3")) / (c * v0);
        }
        std::printf("   response to an initial velocity: within %.1e and %.1e of the exact orbit with steps of 1e-4 "
                    "and 5e-5 s (ratio %.2f)\n", e[0], e[1], e[0] / e[1]);
        std::printf("   force of the damper: within %.1e and %.1e of the largest exact force, at the initial time "
                    "within %.1e of c v0\n", ef[0], ef[1], f0);
        check("the response in time is that of the damper in turning axes: within 1e-4 of the exact orbit with the "
              "step 5e-5 s, errors in the ratio 3.8 to 4.2 of the two steps",
              e[1] < 1e-4 && e[0] / e[1] > 3.8 && e[0] / e[1] < 4.2);
        check("the force of the damper is the exact one from the initial time (1e-3 of its largest value, 1e-12 at "
              "the initial time): the beam node that the damper reads starts with the velocity of its initial motion",
              ef[0] < 1e-3 && ef[1] < 1e-3 && f0 < 1e-12);
    }
}

// ------------------------------------------------------------------------------------------------- E
// a shaft with a disk on a spring at one end and in a squeeze film with a centering spring at the other end, in a
// housing on springs; it starts at the center of the bore
static const char* kBore =
    "@PARAMETERS { @OMEGA {300} @DT {1e-4} @G {9.81} @WF {0.01} }\n"
    "@ENVIRONMENT { @GRAVITY {0, 0, -G} }\n"
    "@SECTION_DEFINITION {\n"
    "    @SECTION_NAME {SHAFT} { @AXIAL_STIFFNESS {2e8} @SHEAR_STIFFNESS {7e7, 7e7} @TORSIONAL_STIFFNESS {2e4}\n"
    "        @BENDING_STIFFNESS {2.5e4, 2.5e4} @MASS_PER_LENGTH {8} @MASS_MOMENTS_OF_INERTIA {1e-3, 1e-3} }\n"
    "}\n"
    "@NODE_DEFINITION {\n"
    "    @NODE_NAME {A} { @POSITION {0, 0, 0} } @NODE_NAME {M} { @POSITION {0.2, 0, 0} }\n"
    "    @NODE_NAME {B} { @POSITION {0.5, 0, 0} } @NODE_NAME {H} { @POSITION {0.5, 0, 0} }\n"
    "}\n"
    "@BEAM_DEFINITION {\n"
    "    @BEAM_NAME {S1} { @NODES {A, M} @NUMBER_OF_ELEMENTS {2} @SECTION_NAME {SHAFT} }\n"
    "    @BEAM_NAME {S2} { @NODES {M, B} @NUMBER_OF_ELEMENTS {3} @SECTION_NAME {SHAFT} }\n"
    "}\n"
    "@RIGID_BODY_DEFINITION {\n"
    "    @RIGID_BODY_NAME {DISK} { @NODE_NAME {M} @MASS {10} @INERTIA {0.08, 0.05, 0.05} }\n"
    "    @RIGID_BODY_NAME {HOUSING} { @NODE_NAME {H} @MASS {5} @INERTIA {0.02, 0.01, 0.01} }\n"
    "}\n"
    "@SPRING_DEFINITION {\n"
    "    @SPRING_NAME {KA} { @NODES {GROUND, A} @FREE_ROTATION {YES} @STIFFNESS {1e7, 1e7, 1e7, 0, 0, 0} }\n"
    "    @SPRING_NAME {KH} { @NODES {GROUND, H} @STIFFNESS {1e8, 5e7, 5e7, 1e6, 1e6, 1e6} }\n"
    "    @SPRING_NAME {FILM} { @NODES {H, B} @FREE_ROTATION {YES} @STIFFNESS {0, 1e6, 1e6, 0, 0, 0}\n"
    "        @NONLINEAR_LAW { @LAW_TYPE {SQUEEZE_FILM} @CLEARANCE {1.5e-4} @RADIUS {0.028} @LENGTH {0.012}\n"
    "            @VISCOSITY {0.025} @FORCE_SMOOTHING {WF} } }\n"
    "}\n"
    "@INITIAL_MOTION_DEFINITION {\n"
    "    @INITIAL_MOTION_NAME {SPIN} { @OBJECTS {S1, S2, DISK} @ANGULAR_VELOCITY {OMEGA, 0, 0} }\n"
    "}\n"
    "@SENSOR_DEFINITION {\n"
    "    @SENSOR_NAME {E} { @SENSOR_TYPE {LAW} @OBJECT_NAME {FILM} }\n"
    "    @SENSOR_NAME {U} { @SENSOR_TYPE {DISPLACEMENT} @OBJECT_NAME {B} }\n"
    "}\n"
    "@ANALYSIS_DEFINITION {\n"
    "    @ANALYSIS_NAME {RUN} { @ANALYSIS_TYPE {TIME} @TIME_STEP {DT} @FINAL_TIME {0.02} @SPECTRAL_RADIUS {0.6} }\n"
    "}\n";

static void case_bore_center() {
    std::printf("E  a journal at the center of its bore\n");
    {
        typedef Dual<4> D;
        const double c = 1.5e-4, w = 1e-8, wf = 0.01, kc = 1e7;
        auto law = [&](double y, double z, double vy, double vz, double* f) {
            blaw::contact<double>(y, z, vy, vz, c, kc, 25.0, w, wf, f[0], f[1], f[2]);
        };
        auto dual = [&](double y, double z, double vy, double vz, D* f) {
            blaw::contact<D>(D(y, 0), D(z, 1), D(vy, 2), D(vz, 3), c, kc, 25.0, w, wf, f[0], f[1], f[2]);
        };
        double worst = 0.0;
        const double angle = 0.7;
        for (double e : {0.0, 0.3 * w, 0.9 * w, 1.1 * w, 0.1 * c}) {
            for (double v : {0.0, 1e-3}) {
                const double y = e * std::cos(angle), z = e * std::sin(angle), vy = v, vz = -2.0 * v;
                D f[3];
                dual(y, z, vy, vz, f);
                const double h = 1e-4 * std::max(w, e);
                for (int k = 0; k < 2; ++k) {
                    double a[3], b[3];
                    law(y + (k == 0 ? h : 0.0), z + (k == 1 ? h : 0.0), vy, vz, a);
                    law(y - (k == 0 ? h : 0.0), z - (k == 1 ? h : 0.0), vy, vz, b);
                    for (int i = 0; i < 2; ++i)
                        worst = std::max(worst, std::fabs((a[i] - b[i]) / (2.0 * h) - f[i].d[k]) / (wf / w));
                }
            }
        }
        D f0[3];
        dual(0.0, 0.0, 0.0, 0.0, f0);
        const double a0 = kc * 0.25 * w * w / c, n0 = 0.5 * (a0 + std::sqrt(a0 * a0 + wf * wf));
        const double slope = -1.5 * n0 / w;
        const double at0 = std::max({std::fabs(f0[0].v), std::fabs(f0[1].v), std::fabs(f0[2].v)});
        const double ds = std::max({std::fabs(f0[0].d[0] / slope - 1.0), std::fabs(f0[1].d[1] / slope - 1.0),
                                    std::fabs(f0[0].d[1] / slope), std::fabs(f0[1].d[0] / slope)});
        double in[3], out[3];
        law(w * (1.0 - 1e-9), 0.0, 0.0, 0.0, in);
        law(w * (1.0 + 1e-9), 0.0, 0.0, 0.0, out);
        const double jump = std::max(std::fabs(in[0] - out[0]), std::fabs(in[2] - out[2])) / n0;
        std::printf("   contact force at the center %.1e N, its slope %.6e N/m within %.1e of -3 N / (2 w); jump at "
                    "the "
                    "distance w %.1e; derivatives within %.1e of central differences\n", at0, f0[0].d[0], ds, jump,
                    worst);
        check("the force of a contact goes to zero at the center of the bore with a continuous slope (1e-8 of the "
              "force and 1e-6 of the slope)", at0 == 0.0 && ds < 1e-6 && jump < 1e-8 && worst < 1e-6);
    }
    {
        // at the start every part falls freely: the rate of every momentum is the weight. The rate equations do not
        // determine it (two rigid bodies, a damper on the node B without a body)
        deck::BuiltModel b = deck::build_model(deck::parse_text(kBore, "bore.rdk"), {{"OMEGA", 0.0}});
        Vec y, yd;
        deck::initial_state(b, y, yd, 1.0);
        auto rates = [&](const Vec& v) {  // largest difference from the weight, relative
            double d = 0.0;
            for (const GebElement& e : b.m.elems) d = std::max(d, std::fabs(v[e.dof + 14] / (-9.81 * e.mu) - 1.0));
            for (const RigidBody& r : b.m.bodies) d = std::max(d, std::fabs(v[r.dof + 2] / (-9.81 * r.mass) - 1.0));
            return d;
        };
        const double given = rates(yd);
        double err[2];
        for (int k = 0; k < 2; ++k) {
            Vec ys = y, ds = yd;
            GenAlpha ga(k == 0 ? 2e-5 : 1e-5, 0.6);
            if (!ga.start(b.m, ys, ds, 1.0, &b.held_rates)) throw std::runtime_error("the start failed");
            err[k] = rates(ds + ga.rate_shift);
        }
        std::printf("   momentum rates at the start: within %.1e and %.1e of the weights with steps of 2e-5 and 1e-5 "
                    "s; a solution of the rate equations alone differs by %.1e\n", err[0], err[1], given);
        check("the start procedure finds the momentum rates that the rate equations leave free (1e-3 of the weights)",
              err[0] < 1e-3 && err[1] < 0.5 * err[0] && given > 0.1);
    }
    {
        // the journal starts at the center: displacement of the journal at common times with three time steps
        const double dts[3] = {4e-5, 2e-5, 1e-5};
        double err[2][2] = {}, big = 0.0, ecc = 0.0, wide = 0.0;
        for (int s = 0; s < 2; ++s) {
            std::vector<std::vector<cplx>> u(3);
            for (int j = 0; j < 4; ++j) {  // the last run: a tenth of the smoothing width of the force
                const int k = std::min(j, 2);
                const std::string out = g_out + "/bore";
                std::remove((out + "/RUN.csv").c_str());
                run_text(kBore, "bore.rdk",
                         {{"OMEGA", s == 0 ? 0.0 : 300.0}, {"DT", dts[k]}, {"WF", j == 3 ? 1e-3 : 0.01}}, out, {"RUN"});
                const Table t = read_csv(out + "/RUN.csv");
                std::vector<cplx> z;
                for (size_t r = 0; r < t.rows.size(); r += size_t(1) << k) {
                    z.push_back({t.value(r, "U.u2"), t.value(r, "U.u3")});
                    ecc = std::max(ecc, t.value(r, "E.eccentricity"));
                    big = std::max(big, std::abs(z.back()));
                }
                if (j < 3) {
                    u[j] = z;
                } else {
                    for (size_t r = 0; r < z.size(); ++r) wide = std::max(wide, std::abs(z[r] - u[2][r]));
                }
            }
            for (int j = 0; j < 2; ++j)
                for (size_t r = 0; r < u[0].size(); ++r)
                    err[s][j] = std::max(err[s][j], std::abs(u[j][r] - u[j + 1][r]));
        }
        std::printf("   fall of the journal from the center: %.2f um at an eccentricity ratio up to %.3f; the results "
                    "of "
                    "two time steps differ by %.1e and %.1e at rest (ratio %.2f), %.1e and %.1e at 300 rad/s (ratio "
                    "%.2f); a tenth of the smoothing force changes the motion by %.1e\n",
                    big * 1e6, ecc, err[0][0] / big,
                    err[0][1] / big, err[0][0] / err[0][1], err[1][0] / big, err[1][1] / big, err[1][0] / err[1][1],
                    wide / big);
        bool order = true;
        for (int s = 0; s < 2; ++s) order = order && err[s][0] / err[s][1] > 3.5 && err[s][0] / err[s][1] < 4.5;
        check("a rotor in a squeeze film starts at the center of the bore under its weight, at rest and turning, with "
              "errors that fall by 4 when the time step is reduced to half", order && ecc > 0.2);
    }
}

int main(int argc, char** argv) {
    rd::start_process();
    if (argc > 1) g_tests = argv[1];
    if (argc > 2) g_out = argv[2];
    const auto t0 = std::chrono::steady_clock::now();
    std::printf("t_rotor: tests in %s, result files in %s\n", g_tests.c_str(), g_out.c_str());
    try {
        case_steady_spin();
        case_structural_damping();
        case_conversion();
        case_turning_damper();
        case_bore_center();
    } catch (const std::exception& e) {
        std::printf("exception: %s\n", e.what());
        all_ok = false;
    }
    std::printf("%.1f s\n%s\n", std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(),
                all_ok ? "ALL CHECKS PASSED" : "SOME CHECKS FAILED");
    return all_ok ? 0 : 1;
}
