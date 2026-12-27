// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026 RotorDyn Studio contributors
//
// t_deck.cpp - input decks (tests/decks) against the models of the other tests built in code.
//
// For every deck that describes a model of another test, the model is also built here with the code of that test
// (copied), and:
//   (1) both have the same unknowns, and their residuals and Jacobians are bit-identical at three perturbed states
//       and times (time functions of drives, fuel, reference speeds and load factors included);
//   (2) the initial state of the deck (initial motions, element states, consistent rates) is bit-identical to the one
//       the test sets up;
//   (3) the analyses of the deck, run by the deck driver, give bit-identical states at every output point and
//       bit-identical eigenvalues to the solution loops of the test. Without --full the time analyses are cut short
//       (FINAL_TIME replaced); with --full they run over the horizons of the tests.
// One deck has no counterpart: the compound pendulum, whose period is checked against the elliptic integral.
// The deck of the engine start (static analysis, joint release, engine start, thrust) is also checked through its
// sensors: engine off and joint driven before the release time, gas-path values against the library after it.
// Jacobian reuse (@JACOBIAN_UPDATE) is checked against Newton's method on five of the decks (case_jacobian_update).
// Files with Korean letters and spaces in their names are read and written like files with ASCII names (case_texts).
//
//   t_deck [--full] [deck folder]     (default folder tests/decks; engine files from RD_GASPATH_DATA or
//   ../gaspath/data)
#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <functional>
#include <limits>
#include <map>
#include <random>
#include <sstream>
#include <string>
#include <vector>

#include <Eigen/Dense>

#include "core/fpmode.hpp"
#include "core/process.hpp"
#include "deck/run.hpp"
#include "gaspath.h"
#include "mb/dynamics.hpp"

using namespace rd;
typedef Eigen::Vector3d Vec3;
typedef std::complex<double> cplx;

static bool all_ok = true;
static bool g_full = false;
static std::string g_decks = "tests/decks";

static void check(const std::string& what, bool ok) {
    std::printf("  %-92s %s\n", what.c_str(), ok ? "OK" : "FAIL");
    all_ok = all_ok && ok;
}

// ------------------------------------------------------------------------------------------------- records
struct Point {
    std::string analysis;
    Vec y;
};
struct Record {
    std::vector<Point> pts;
    std::vector<std::vector<cplx>> eig;
};

struct Recorder : deck::Observer {
    Record rec;
    void point(const deck::BuiltModel&, const deck::Analysis& a, const Vec& y, const Vec&, double,
               const GenAlpha*) override {
        rec.pts.push_back({a.name, y});
    }
    void modes(const deck::BuiltModel&, const deck::Analysis&, const Modes& md) override { rec.eig.push_back(md.s); }
};

static void replace_values(std::vector<deck::Block>& bl, const std::string& key, const std::string& value) {
    for (deck::Block& b : bl) {
        if (b.key == key && b.groups.size() == 1 && !b.groups[0].has_blocks) b.groups[0].values = {value};
        for (deck::Group& g : b.groups)
            if (g.has_blocks) replace_values(g.children, key, value);
    }
}

// runs the analyses of a deck (FINAL_TIME replaced by t_end if given)
static Record run_deck(const std::string& name, const std::string& t_end) {
    std::vector<deck::Block> bl = deck::parse_file(g_decks + "/" + name);
    if (!t_end.empty()) replace_values(bl, "FINAL_TIME", t_end);
    Recorder r;
    deck::RunOptions opt;
    opt.verbose = false;
    deck::run_blocks(bl, name, opt, &r);
    return r.rec;
}

static deck::BuiltModel build_deck(const std::string& name) {
    return deck::build_model(deck::parse_file(g_decks + "/" + name));
}

static bool same(const Vec& a, const Vec& b) { return a.size() == b.size() && (a.array() == b.array()).all(); }

// (3): points and eigenvalues
static void compare_records(const Record& d, const Record& r, const std::string& what) {
    bool ok = d.pts.size() == r.pts.size() && d.eig.size() == r.eig.size();
    double worst = 0.0;
    size_t first_bad = 0;
    for (size_t k = 0; ok && k < d.pts.size(); ++k) {
        if (d.pts[k].analysis != r.pts[k].analysis || d.pts[k].y.size() != r.pts[k].y.size()) {
            ok = false;
            break;
        }
        const double e = (d.pts[k].y - r.pts[k].y).cwiseAbs().maxCoeff();
        if (!same(d.pts[k].y, r.pts[k].y) && worst == 0.0) first_bad = k;
        worst = std::max(worst, e);
    }
    size_t neig = 0;
    for (size_t k = 0; ok && k < d.eig.size(); ++k) {
        ok = d.eig[k] == r.eig[k];
        neig += d.eig[k].size();
    }
    ok = ok && worst == 0.0;
    std::printf("   %s: %zu output points (deck %zu)%s; largest state difference %.1e%s\n", what.c_str(), r.pts.size(),
                d.pts.size(), neig ? (", " + std::to_string(neig) + " eigenvalues").c_str() : "", worst,
                worst > 0.0 ? (" (first at point " + std::to_string(first_bad) + ")").c_str() : "");
    check(what + ": states" + (neig ? " and eigenvalues" : "") + " bit-identical to the test's solution loop", ok);
}

// (1): residual and Jacobian at perturbed states; (2) checked by the caller
static void compare_models(const std::string& what, const Model& a, const Model& b, const Vec& y0, const Vec& yd0,
                           double lam) {
    bool ok = a.ndof == b.ndof && a.groups() == b.groups() && y0.size() == a.ndof;
    double wr = ok ? 0.0 : 1e300, wj = wr;
    std::mt19937 gen(12345);
    std::uniform_real_distribution<double> U(-1.0, 1.0);
    for (int trial = 0; ok && trial < 3; ++trial) {
        Vec y1 = y0, ya = y0, yda = yd0;
        for (int i = 0; i < a.ndof; ++i) {
            const double s = 1e-3 * (1.0 + std::fabs(y0[i]));
            y1[i] += s * U(gen);
            ya[i] += s * U(gen);
            yda[i] += 1e-3 * (1.0 + std::fabs(yd0[i])) * U(gen);
        }
        Model ma = a, mb = b;
        ma.time = mb.time = 0.37 + 0.81 * trial + 0.1 * U(gen);
        ma.alpha_shift = mb.alpha_shift = 1e-4 * trial;
        const double l = lam * (1.0 + 0.1 * U(gen));
        Vec ra, rb;
        Triplets ta, tb;
        assemble(ma, y1, ya, yda, 1.0, 0.7, 1234.5, l, ra, &ta);
        assemble(mb, y1, ya, yda, 1.0, 0.7, 1234.5, l, rb, &tb);
        Eigen::SparseMatrix<double> A(a.ndof, a.ndof), B(a.ndof, a.ndof);
        A.setFromTriplets(ta.begin(), ta.end());
        B.setFromTriplets(tb.begin(), tb.end());
        wr = std::max(wr, (ra - rb).cwiseAbs().maxCoeff());
        const Eigen::SparseMatrix<double> D = A - B;
        for (int k = 0; k < D.outerSize(); ++k)
            for (Eigen::SparseMatrix<double>::InnerIterator it(D, k); it; ++it)
                wj = std::max(wj, std::fabs(it.value()));
        ok = ok && same(ra, rb) && ta.size() == tb.size();
    }
    std::printf("   %s: %d unknowns; largest residual difference %.1e, Jacobian %.1e\n", what.c_str(), a.ndof, wr, wj);
    check(what + ": same unknowns, bit-identical residual and Jacobian at 3 perturbed states",
          ok && wr == 0.0 && wj == 0.0);
}

static void compare_initial(const std::string& what, const Vec& y, const Vec& yd, const Vec& yr, const Vec& ydr) {
    check(what + ": initial state and rates bit-identical", same(y, yr) && same(yd, ydr));
}

// ------------------------------------------------------------------------------------------------- engine models
static std::string data_file(const char* name) {
    const char* d = std::getenv("RD_GASPATH_DATA");
    return std::string(d ? d : "../gaspath/data") + "/" + name;
}
static const double RPM = 30.0 / kPi;  // rad/s -> rpm
static const double N100 = 41730.0, GEAR = 26.2287, J_PROP = 35.0, J_ROTOR = 0.08;
static const double J_SPOOL = (J_PROP + GEAR * GEAR * J_ROTOR) / (GEAR * GEAR);
static const double W100 = N100 / RPM, WF_DES = 0.07106668896473085;
static const double C_DYNO = 1.3047620542911756e-03 * 1.3558179483314004 * RPM * RPM;

static double fuel_cut(double t) {
    if (t <= 0.02) return WF_DES;
    if (t >= 0.07) return 0.0;
    return WF_DES * (0.07 - t) / 0.05;
}
static int spool_node(Model& m, double J, double J0 = 0.01) {
    const int n = m.add_node(Vec3::Zero());
    m.add_rigid_body(n, 1.0, Vec3::Zero(), Vec3(J, J0, J0).asDiagonal());
    m.add_joint(JOINT_REVOLUTE, -1, n, Vec3::UnitX());
    return n;
}
static void engine_initial_state(const Model& m, const std::vector<std::pair<int, double>>& spins, Vec& y, Vec& yd,
                                 double lam = 1.0) {
    y = Vec::Zero(m.ndof);
    yd = Vec::Zero(m.ndof);
    for (const RigidBody& b : m.bodies)
        for (const auto& s : spins)
            if (b.node == s.first) {
                Vec6 VW;
                VW << Vec3::Zero(), s.second * Vec3::UnitX();
                y.segment<6>(b.dof) = b.Mass * VW;
            }
    m.init_element_states(y);
    consistent_rates(m, y, lam, yd);
}
// generalized-alpha loop of the tests; records the start and every 'every' steps (and the last)
static void integrate(Model& m, Vec& y, Vec& yd, double dt, double t_end, int every, const std::string& name,
                      Record& rec, const std::function<double(double)>& lam = nullptr, double rho = 0.6,
                      bool start = true) {
    GenAlpha ga(dt, rho);
    if (start && !ga.start(m, y, yd, lam ? lam(0.0) : 1.0)) throw std::runtime_error("start failed");
    rec.pts.push_back({name, y});
    const int steps = int(std::lround(t_end / dt));
    for (int s = 1; s <= steps; ++s) {
        const double ta = m.time + ga.af * dt;
        if (!ga.step(m, y, yd, lam ? lam(ta) : 1.0).converged) throw std::runtime_error("step did not converge");
        if (s % every == 0 || s == steps) rec.pts.push_back({name, y});
    }
}

// part A of t_mb_engine (node or internal mode)
static Model spool_model(bool internal) {
    Model m;
    rdengine::Params P;
    P.nspool = 1;
    if (internal) {
        P.sp[0].mode = 1;
        P.sp[0].J = J_SPOOL;
        P.sp[0].omega0 = W100;
        m.add_engine(data_file("tpe331qp5.gpe"), P, {});
    } else {
        const int n = spool_node(m, J_SPOOL);
        P.sp[0].mode = 0;
        P.sp[0].node = 0;
        m.add_engine(data_file("tpe331qp5.gpe"), P, {n});
        m.nodes[n].load << 0, 0, 0, 0.0, 0, 0;
    }
    EngineElem& e = m.engines[0];
    e.Wf = fuel_cut;
    e.mach = [](double) { return 0.0; };
    m.number();
    return m;
}

static void case_engine_a(bool internal) {
    const std::string deck = internal ? "engine_fuel_cut_internal.rdk" : "engine_fuel_cut.rdk";
    std::printf("%s (t_mb_engine part A, %s mode)\n", deck.c_str(), internal ? "internal" : "node");
    deck::BuiltModel b = build_deck(deck);
    Model m = spool_model(internal);
    Vec y, yd, yr, ydr;
    deck::initial_state(b, y, yd, 1.0);
    engine_initial_state(m, {{internal ? -1 : 0, W100}}, yr, ydr);
    compare_models(deck, b.m, m, yr, ydr, 1.0);
    compare_initial(deck, y, yd, yr, ydr);
    const double T = g_full ? 15.0 : 0.1;
    const Record d = run_deck(deck, g_full ? "" : "0.1");
    Record r;
    Model mr = spool_model(internal);
    engine_initial_state(mr, {{internal ? -1 : 0, W100}}, yr, ydr);
    integrate(mr, yr, ydr, 1e-4, T, 10, "FUEL_CUT", r);
    compare_records(d, r, deck);
}

static Model two_spool_model() {
    Model m;
    const double J[2] = {0.08, 0.05};
    const int n1 = spool_node(m, J[0]), n2 = spool_node(m, J[1]);
    rdengine::Params P;
    P.nspool = 2;
    P.sp[0].mode = P.sp[1].mode = 0;
    P.sp[0].node = 0;
    P.sp[1].node = 1;
    m.add_engine(data_file("tpe331qp5_2spool_test.gpe"), P, {n1, n2});
    m.engines[0].mach = [](double) { return 0.20; };
    m.number();
    return m;
}

static void case_engine_c() {
    const std::string deck = "engine_two_spool.rdk";
    std::printf("%s (t_mb_engine part C)\n", deck.c_str());
    const double Om0 = 0.5 * W100;
    deck::BuiltModel b = build_deck(deck);
    Model m = two_spool_model();
    Vec y, yd, yr, ydr;
    deck::initial_state(b, y, yd, 1.0);
    engine_initial_state(m, {{0, Om0}, {1, Om0}}, yr, ydr);
    compare_models(deck, b.m, m, yr, ydr, 1.0);
    compare_initial(deck, y, yd, yr, ydr);
    const Record d = run_deck(deck, g_full ? "" : "0.05");
    Record r;
    Model mr = two_spool_model();
    engine_initial_state(mr, {{0, Om0}, {1, Om0}}, yr, ydr);
    integrate(mr, yr, ydr, 1e-4, g_full ? 1.0 : 0.05, 1, "RUN_DOWN", r);
    compare_records(d, r, deck);
}

static Model gearbox_model() {
    Model m;
    const int np = spool_node(m, J_PROP + GEAR * GEAR * J_ROTOR, 1.0);
    m.add_rotary_load(-1, np, Vec3::UnitX(), 0.0, C_DYNO);
    rdengine::Params P;
    P.nspool = 1;
    P.sp[0].mode = 2;
    P.sp[0].node = 0;
    P.sp[0].ratio = GEAR;
    P.sp[0].J = J_ROTOR;
    m.add_engine(data_file("tpe331qp5.gpe"), P, {np});
    m.engines[0].Wf = fuel_cut;
    m.number();
    return m;
}

static Model quill_model() {
    const double k = 4e4, c = 2.0, Wp0 = W100 / GEAR;
    Model m;
    const int np = spool_node(m, J_PROP, 1.0);
    m.add_rotary_load(-1, np, Vec3::UnitX(), 0.0, C_DYNO);
    rdengine::Params P;
    P.nspool = 1;
    P.sp[0].mode = 1;
    P.sp[0].out = 0;
    P.sp[0].J = J_ROTOR;
    P.sp[0].ratio = GEAR;
    P.sp[0].k = k;
    P.sp[0].c = c;
    P.sp[0].omega0 = W100;
    P.sp[0].delta0 = C_DYNO * Wp0 * Wp0 / GEAR / k;
    m.add_engine(data_file("tpe331qp5.gpe"), P, {np});
    m.engines[0].Wf = fuel_cut;
    m.number();
    return m;
}

static void case_engine_d() {
    const double Wp0 = W100 / GEAR;
    {
        const std::string deck = "engine_gearbox.rdk";
        std::printf("%s (t_mb_engine part D, geared spool)\n", deck.c_str());
        deck::BuiltModel b = build_deck(deck);
        Model m = gearbox_model();
        Vec y, yd, yr, ydr;
        deck::initial_state(b, y, yd, 1.0);
        engine_initial_state(m, {{0, Wp0}}, yr, ydr);
        compare_models(deck, b.m, m, yr, ydr, 1.0);
        compare_initial(deck, y, yd, yr, ydr);
        const Record d = run_deck(deck, g_full ? "" : "0.1");
        Record r;
        Model mr = gearbox_model();
        engine_initial_state(mr, {{0, Wp0}}, yr, ydr);
        integrate(mr, yr, ydr, 1e-4, g_full ? 3.0 : 0.1, 10, "FUEL_CUT", r);
        compare_records(d, r, deck);
    }
    {
        const std::string deck = "engine_quill.rdk";
        std::printf("%s (t_mb_engine part D, quill shaft, two time steps)\n", deck.c_str());
        deck::BuiltModel b = build_deck(deck);
        Model m = quill_model();
        Vec y, yd, yr, ydr;
        deck::initial_state(b, y, yd, 1.0);
        engine_initial_state(m, {{0, Wp0}}, yr, ydr);
        compare_models(deck, b.m, m, yr, ydr, 1.0);
        compare_initial(deck, y, yd, yr, ydr);
        const double T = g_full ? 1.0 : 0.02;
        const Record d = run_deck(deck, g_full ? "" : "0.02");
        Record r;
        for (double dt : {1e-4, 5e-5}) {
            Model mr = quill_model();
            engine_initial_state(mr, {{0, Wp0}}, yr, ydr);
            integrate(mr, yr, ydr, dt, T, int(std::lround(1e-4 / dt)), dt == 1e-4 ? "STEP_1E4" : "STEP_5E5", r);
        }
        compare_records(d, r, deck);
    }
}

// part E of t_mb_engine
static const double OM0 = 1591.0 / RPM, DEG = kPi / 180.0;
static double ramp_int(double t, double a, double w) {
    if (t <= a) return 0.0;
    if (t <= a + w) return (t - a) * (t - a) / (2.0 * w);
    return w / 2.0 + (t - a - w);
}
static double hub_angle(double t) {
    double a = OM0 * t + 3.0 * ramp_int(t, 0.1, 0.02) - 60.0 * ramp_int(t, 0.6, 0.1) + 60.0 * ramp_int(t, 1.5, 0.1);
    if (t > 2.0) a += (1.0 - std::cos(2.0 * kPi * 2.0 * (t - 2.0))) / (2.0 * kPi);
    return a;
}
static rdgovernor::Params g1_params() {
    rdgovernor::Params P;
    P.sense = 1;
    P.kp = 0.012;
    P.ki = 0.05;
    P.offset = 38.52 * DEG;
    P.tau = 0.05;
    P.has_limits = 1;
    P.lo = 18.52 * DEG;
    P.hi = 58.52 * DEG;
    P.limit_at_output = 1;
    P.y0 = 38.52 * DEG;
    P.y0_given = 1;
    return P;
}
static rdgovernor::Params g2_params() {
    rdgovernor::Params P;
    P.sense = -1;
    P.kp = 4.0e-4;
    P.ki = 2.0e-3;
    P.kd = 2.0e-5;
    P.tau_d = 0.02;
    P.offset = 0.0345;
    P.tau = 0.1;
    P.has_limits = 1;
    P.lo = 0.004;
    P.hi = 0.045;
    P.limit_at_output = 0;
    P.rate = 0.02;
    P.anti_windup = 1;
    P.y0 = 0.0345;
    P.y0_given = 1;
    return P;
}
static Model governor_model() {
    rdgovernor::Params g3 = g2_params();
    g3.anti_windup = 0;
    const rdgovernor::Params G[3] = {g1_params(), g2_params(), g3};
    Model m;
    const int n = m.add_node(Vec3::Zero());
    m.add_rigid_body(n, 1.0, Vec3::Zero(), Vec3(1.0, 0.5, 0.5).asDiagonal());
    m.add_joint(JOINT_REVOLUTE, -1, n, Vec3::UnitX(), hub_angle);
    const auto oref = [](double) { return OM0; };
    for (int j = 0; j < 3; ++j) m.add_governor(G[j], {n}, oref);
    m.number();
    return m;
}

static void case_engine_e() {
    const std::string deck = "governors.rdk";
    std::printf("%s (t_mb_engine part E)\n", deck.c_str());
    deck::BuiltModel b = build_deck(deck);
    Model m = governor_model();
    Vec y, yd, yr, ydr;
    deck::initial_state(b, y, yd, 1.0);
    engine_initial_state(m, {{0, OM0}}, yr, ydr);
    for (Joint& jt : m.joints) jt.phi_ref = 0.0;
    compare_models(deck, b.m, m, yr, ydr, 1.0);
    compare_initial(deck, y, yd, yr, ydr);
    const double T = g_full ? 3.0 : 0.7;
    const Record d = run_deck(deck, g_full ? "" : "0.7");
    Record r;
    Model mr = governor_model();
    engine_initial_state(mr, {{0, OM0}}, yr, ydr);
    for (Joint& jt : mr.joints) jt.phi_ref = 0.0;
    integrate(mr, yr, ydr, 1e-3, T, 1, "SPEED_HISTORY", r);
    compare_records(d, r, deck);
}

// part F of t_mb_engine
static double design_torque() {
    char msg[512];
    gp_engine* gp = gp_load(data_file("tpe331qp5.gpe").c_str(), msg, int(sizeof msg));
    if (!gp) throw std::runtime_error(msg);
    gp_input in;
    gp_input_init(&in);
    in.N[0] = W100 * RPM;
    in.Wf = WF_DES;
    gp_result res;
    if (gp_solve(gp, &in, nullptr, &res) != 0) throw std::runtime_error("gas path failed");
    gp_free(gp);
    return res.Qnet[0];
}
static Model closed_loop_model(double Qdes) {
    const double cd = Qdes / W100, L = 0.1 * Qdes;
    rdgovernor::Params G;
    G.sense = -1;
    G.kp = 2.0e-4;
    G.ki = 4.0e-4;
    G.offset = WF_DES;
    G.tau = 0.05;
    G.has_limits = 1;
    G.lo = 0.01;
    G.hi = 0.12;
    Model m;
    const int n = spool_node(m, J_SPOOL);
    m.add_rotary_load(-1, n, Vec3::UnitX(), cd);
    m.nodes[n].load << 0, 0, 0, -L, 0, 0;
    rdengine::Params P;
    P.nspool = 1;
    P.sp[0].mode = 0;
    P.sp[0].node = 0;
    m.add_engine(data_file("tpe331qp5.gpe"), P, {n});
    m.add_governor(G, {n}, [](double) { return W100; });
    m.engines[0].fuel_gov = 0;
    m.number();
    return m;
}

static void case_engine_f() {
    const std::string deck = "closed_loop.rdk";
    std::printf("%s (t_mb_engine part F)\n", deck.c_str());
    const double Qdes = design_torque();
    std::printf("   design torque from the gas path %.17g N m (deck literal 170.6640129359136)\n", Qdes);
    const auto lam = [](double t) { return std::clamp((t - 0.5) / 0.05, 0.0, 1.0); };
    deck::BuiltModel b = build_deck(deck);
    bool same_lam = true;
    for (int k = 0; k <= 2000; ++k) same_lam = same_lam && b.analyses[0].load(k * 1e-3 + 1e-4) == lam(k * 1e-3 + 1e-4);
    check(deck + ": load factor of the deck bit-identical to the test's at 2,001 times", same_lam);
    Model m = closed_loop_model(Qdes);
    Vec y, yd, yr, ydr;
    deck::initial_state(b, y, yd, 0.0);
    engine_initial_state(m, {{0, W100}}, yr, ydr, 0.0);
    compare_models(deck, b.m, m, yr, ydr, 1.0);
    compare_initial(deck, y, yd, yr, ydr);
    const double T = g_full ? 2.0 : 0.7;
    const Record d = run_deck(deck, g_full ? "" : "0.7");
    Record r;
    Model mr = closed_loop_model(Qdes);
    engine_initial_state(mr, {{0, W100}}, yr, ydr, 0.0);
    integrate(mr, yr, ydr, 1e-3, T, 1, "LOAD_STEP", r, lam);
    compare_records(d, r, deck);
}

// start on a driven hub (engine_start.rdk): static analysis, driven rise, joint release and engine start
static const double T_UP = 0.4, T_REL = 0.5;
static Model start_model() {
    const double Wp0 = W100 / GEAR;
    rdgovernor::Params G;
    G.sense = -1;
    G.kp = 5.0e-3;
    G.ki = 1.0e-2;
    G.offset = WF_DES;
    G.tau = 0.05;
    G.has_limits = 1;
    G.lo = 0.01;
    G.hi = 0.12;
    Model m;
    const int nc = m.add_node(Vec3::Zero()), np = m.add_node(Vec3::Zero());
    m.nodes[nc].load << 0, 0, -600.0, 0, 0, 0;
    m.add_rigid_body(nc, 40.0, Vec3::Zero(), Vec3(2.0, 3.0, 3.0).asDiagonal());
    m.add_rigid_body(np, 20.0, Vec3::Zero(), Vec3(J_PROP + GEAR * GEAR * J_ROTOR, 18.0, 18.0).asDiagonal());
    Mat6 K = Mat6::Zero(), C = Mat6::Zero();
    K.diagonal() << 4e6, 4e6, 4e6, 2e7, 2e7, 2e7;
    C.diagonal() << 4e3, 4e3, 4e3, 2e4, 2e4, 2e4;
    m.add_spring(-1, nc, K, C);
    m.add_rotary_load(nc, np, Vec3::UnitX(), 0.0, C_DYNO);
    const int js = m.add_joint(JOINT_REVOLUTE, nc, np, Vec3::UnitX(),
                               [Wp0](double t) { return Wp0 * ramp_int(t, 0.0, T_UP); });
    m.joints[js].release = T_REL;
    m.add_governor(G, {np}, [Wp0](double t) { return Wp0 * std::clamp(t / T_UP, 0.0, 1.0); });
    rdengine::Params P;
    P.nspool = 1;
    P.sp[0].mode = 2;
    P.sp[0].node = 0;
    P.sp[0].ratio = GEAR;
    P.sp[0].J = J_ROTOR;
    P.casing = 1;
    P.thrust = 1;
    P.t0[0] = 0.6;
    P.t0[1] = 0.0;
    P.t0[2] = 0.8;
    m.add_engine(data_file("tpe331qp5.gpe"), P, {np, nc});
    m.engines[0].fuel_gov = 0;
    m.engines[0].start = T_REL;
    m.number();
    return m;
}

// sensor rows of the deck at the output points of its time analysis
struct StartProbe : deck::Observer {
    Record rec;
    std::vector<std::vector<double>> rows;  // time, ENGINE (speed, rpm, torque, coupling, fuel, status), GAS, SHAFT
    void point(const deck::BuiltModel& b, const deck::Analysis& a, const Vec& y, const Vec& yd, double lam,
               const GenAlpha* ga) override {
        rec.pts.push_back({a.name, y});
        if (!ga || ga->t_alpha == 0.0) return;
        std::vector<double> row = {b.m.time};
        for (const char* name : {"ENGINE", "GAS", "SHAFT"})
            for (const deck::Sensor& s : b.sensors)
                if (s.name == name) {
                    const std::vector<double> v = deck::sensor_values(b, s, y, yd, b.m.time, lam, ga);
                    row.insert(row.end(), v.begin(), v.end());
                }
        rows.push_back(row);
    }
    void modes(const deck::BuiltModel&, const deck::Analysis&, const Modes&) override {}
};

static void case_engine_g() {
    const std::string deck = "engine_start.rdk";
    std::printf("%s (static analysis, joint release and engine start; checks of t_mb_engine part G)\n", deck.c_str());
    deck::BuiltModel b = build_deck(deck);
    Model m = start_model();
    Vec y, yd, yr, ydr;
    deck::initial_state(b, y, yd, 1.0, false);
    engine_initial_state(m, {}, yr, ydr);
    compare_models(deck, b.m, m, yr, ydr, 1.0);
    compare_initial(deck + " (at rest)", y, yd, yr, ydr);
    // the deck, with the sensor rows
    const double T = g_full ? 0.8 : 0.55, dt = 1e-4;
    std::vector<deck::Block> bl = deck::parse_file(g_decks + "/" + deck);
    if (!g_full) replace_values(bl, "FINAL_TIME", "0.55");
    StartProbe pr;
    deck::RunOptions opt;
    opt.verbose = false;
    deck::run_blocks(bl, deck, opt, &pr);
    // the solution loops of the deck driver: static solution from rest, rates from the equations, time steps
    Record r;
    Model mr = start_model();
    engine_initial_state(mr, {}, yr, ydr);
    const Vec y_rest = yr;
    ydr.setZero();
    Newton nw;
    if (!nw.solve_static(mr, yr, 1.0).converged) throw std::runtime_error("start: static solution not converged");
    r.pts.push_back({"REST", yr});
    const GovernorElem& g = mr.governors[0];
    double held = 0.0;
    for (int j = 0; j < g.core.P.ndof; ++j) held = std::max(held, std::fabs(yr[g.dof + j] - y_rest[g.dof + j]));
    const double sag = yr[mr.nodes[0].dof + 2];
    std::printf("   static analysis: casing displacement %.6e m (weight / stiffness %.6e), largest change of the "
                "governor states %.1e\n", sag, -600.0 / 4e6, held);
    check(deck + ": static solution with the governor states unchanged, displacement = weight / stiffness",
          held == 0.0 && std::fabs(sag + 600.0 / 4e6) < 1e-15);
    ydr.setZero();
    mr.commit(yr, ydr);
    consistent_rates(mr, yr, 1.0, ydr);
    integrate(mr, yr, ydr, dt, T, 1, "START", r);
    compare_records(pr.rec, r, deck);
    // sensors: columns 1..7 ENGINE, 8.. GAS (air flow, fuel-air ratio, net thrust, gross thrust, ...), last 6 SHAFT
    char msg[512];
    gp_engine* gp = gp_load(data_file("tpe331qp5.gpe").c_str(), msg, int(sizeof msg));
    if (!gp) throw std::runtime_error(msg);
    const double Qd = C_DYNO * (W100 / GEAR) * (W100 / GEAR);
    bool before_ok = true, after_ok = true;
    double drive_before = 0.0, drive_after = 0.0, thrust_err = 0.0, flow_err = 0.0, torque_err = 0.0, thrust = 0.0;
    int nb = 0, na = 0;
    for (const std::vector<double>& row : pr.rows) {
        const size_t n = row.size();
        const double t = row[0], status = row[6], drive = row[n - 3];
        if (std::fabs(t - T_REL) < 0.5 * dt) continue;  // the output point at the release
        if (t < T_REL) {
            ++nb;
            before_ok = before_ok && status == -1.0 && row[3] == 0.0 && row[4] == 0.0;
            for (size_t c = 7; c < n - 6; ++c) before_ok = before_ok && row[c] == 0.0;
            if (t > T_REL - 0.005) drive_before = std::max(drive_before, std::fabs(drive / Qd - 1.0));
        } else {
            ++na;
            gp_input in;
            gp_input_init(&in);
            in.N[0] = row[2];
            in.Wf = row[5];
            gp_result res;
            if (gp_solve(gp, &in, nullptr, &res) != 0) throw std::runtime_error("gas path failed");
            after_ok = after_ok && status == 0.0;
            drive_after = std::max(drive_after, std::fabs(drive) / Qd);
            thrust_err = std::max(thrust_err, std::fabs(row[10] / res.Fn - 1.0));
            flow_err = std::max(flow_err, std::fabs(row[8] / res.W - 1.0));
            torque_err = std::max(torque_err, std::fabs(row[3] / res.Qnet[0] - 1.0));
            thrust = row[10];
        }
    }
    gp_free(gp);
    std::printf("   sensors: %d output points before the release (engine status -1, no torque, gas-path columns zero; "
                "drive torque within %.2e of the dynamometer torque in the last 5 ms), %d after (status 0, "
                "drive torque %.1e of it)\n", nb, drive_before, na, drive_after);
    std::printf("   gas-path sensor against the library at the speed and fuel flow of the engine sensor: net thrust "
                "%.2e (%.2f N at the end), air flow %.2e, spool torque %.2e\n", thrust_err, thrust, flow_err,
                torque_err);
    check(deck + ": engine off and joint driven before the release time, engine on and joint free after it",
          before_ok && after_ok && nb > 1000 && na > 400 && drive_before < 3e-3 && drive_after < 1e-12);
    check(deck + ": gas-path sensor equal to the library solution within 1e-10",
          thrust_err < 1e-10 && flow_err < 1e-10 && torque_err < 1e-10 && thrust > 100.0);
}

// ------------------------------------------------------------------------------------------------- gears
static const double kAlpha = 20.0 * kPi / 180.0;
static const double kModule = 0.002, kZs = 24, kZp = 18, kZr = 60;
static double disk_mass(double r) { return 7850.0 * kPi * r * r * 0.02; }

// planetary(3, false, 2e8, 2e8, 500) of t_mb_gear with the carrier torque
static Model planetary_model(std::vector<int>& planets, int& sun, int& carrier) {
    const int N = 3;
    const double ksp = 2e8, krp = 2e8, cm = 500.0;
    Model m;
    const double rs = kModule * kZs / 2, rp = kModule * kZp / 2, rr = kModule * kZr / 2, a = rs + rp;
    sun = m.add_node(Vec3::Zero());
    const int ring = m.add_node(Vec3::Zero());
    carrier = m.add_node(Vec3::Zero());
    planets.clear();
    for (int n = 0; n < N; ++n) {
        const double psi = 2.0 * kPi * n / N;
        planets.push_back(m.add_node(Vec3(0.0, a * std::cos(psi), a * std::sin(psi))));
    }
    auto body = [&](int node, double r) {
        const double mass = disk_mass(r), J = 0.5 * mass * r * r;
        m.add_rigid_body(node, mass, Vec3::Zero(), Vec3(J, J / 2, J / 2).asDiagonal());
    };
    body(sun, rs);
    body(carrier, 0.05);
    for (int pl : planets) body(pl, rp);
    m.nodes[ring].fixed = true;
    m.add_joint(JOINT_REVOLUTE, -1, sun, Vec3::UnitX(), [](double t) { return 100.0 * t; });
    m.add_joint(JOINT_REVOLUTE, -1, carrier, Vec3::UnitX());
    for (int pl : planets) m.add_joint(JOINT_REVOLUTE, carrier, pl, Vec3::UnitX());
    const double ca = std::cos(kAlpha);
    for (int pl : planets) {
        rdgear::Params sp, pr;
        sp.rb1 = rs * ca;
        sp.rb2 = rp * ca;
        sp.z1 = kZs;
        sp.z2 = kZp;
        sp.km = ksp;
        sp.c = cm;
        sp.alpha_in = kAlpha;
        pr.rb1 = rp * ca;
        pr.rb2 = rr * ca;
        pr.z1 = kZp;
        pr.z2 = kZr;
        pr.internal = true;
        pr.flank = -1;
        pr.km = krp;
        pr.c = cm;
        pr.alpha_in = kAlpha;
        m.add_gear(sun, pl, sp);
        m.add_gear(pl, ring, pr);
    }
    m.number();
    m.nodes[carrier].load << 0, 0, 0, -30.0, 0, 0;
    return m;
}

static void planetary_initial(const Model& m, const std::vector<int>& planets, int sun, int carrier, Vec& y, Vec& yd) {
    const double Ws = 100.0, ratio_cf = kZs / (kZs + kZr), Wc = Ws * ratio_cf, Wp = Wc - kZs / kZp * (Ws - Wc);
    y = Vec::Zero(m.ndof);
    yd = Vec::Zero(m.ndof);
    for (const RigidBody& b : m.bodies) {
        const Vec3 x = m.nodes[b.node].x0;
        Vec3 w = Vec3::Zero(), v = Vec3::Zero();
        if (b.node == sun) w = Ws * Vec3::UnitX();
        if (b.node == carrier) w = Wc * Vec3::UnitX();
        for (int pl : planets)
            if (b.node == pl) {
                w = Wp * Vec3::UnitX();
                v = (Wc * Vec3::UnitX()).cross(x);
            }
        Vec6 VW;
        VW << v, w;
        y.segment<6>(b.dof) = b.Mass * VW;
    }
    consistent_rates(m, y, 0.0, yd);
}

static void case_planetary() {
    const std::string deck = "planetary.rdk";
    std::printf("%s (t_mb_gear part D)\n", deck.c_str());
    deck::BuiltModel b = build_deck(deck);
    std::vector<int> planets;
    int sun, carrier;
    Model m = planetary_model(planets, sun, carrier);
    Vec y, yd, yr, ydr;
    deck::initial_state(b, y, yd, 0.0);
    planetary_initial(m, planets, sun, carrier, yr, ydr);
    compare_models(deck, b.m, m, yr, ydr, 1.0);
    compare_initial(deck, y, yd, yr, ydr);
    const double T = g_full ? 0.4 : 0.004;
    const Record d = run_deck(deck, g_full ? "" : "0.004");
    Record r;
    {
        Model mr = planetary_model(planets, sun, carrier);
        Vec ys = Vec::Zero(mr.ndof);
        Newton nw;
        if (!nw.solve_static(mr, ys, 1.0).converged) throw std::runtime_error("planetary: static");
        r.pts.push_back({"STATIC", ys});
        planetary_initial(mr, planets, sun, carrier, yr, ydr);
        integrate(mr, yr, ydr, 2e-5, T, 50, "RUN", r, [](double t) { return std::min(t / 0.05, 1.0); });
    }
    compare_records(d, r, deck);
}

// pair_model(external spur, elastic bearings) of t_mb_gear part B, spun up, modes
static Model gear_pair_model() {
    const double RB1 = 0.030, RB2 = 0.050, J1 = 2e-3, J2 = 8e-3, KN = 2e8, kb = 5e7, m1 = 2.0, m2 = 5.0;
    Model m;
    const double d = (RB1 + RB2) / std::cos(kAlpha);
    const int g1 = m.add_node(Vec3::Zero()), g2 = m.add_node(Vec3(0, d, 0));
    m.add_rigid_body(g1, m1, Vec3::Zero(), Vec3(J1, J1 / 2, J1 / 2).asDiagonal());
    m.add_rigid_body(g2, m2, Vec3::Zero(), Vec3(J2, J2 / 2, J2 / 2).asDiagonal());
    for (int n : {g1, g2}) {
        const int a = m.add_node(m.nodes[n].x0);
        m.add_joint(JOINT_REVOLUTE, a, n, Vec3::UnitX());
        Mat6 K = Mat6::Zero();
        K.diagonal() << 1e10, kb, kb, 1e4, 1e10, 1e10;
        m.add_spring(-1, a, K, Mat6::Zero());
    }
    rdgear::Params P;
    P.rb1 = RB1;
    P.rb2 = RB2;
    P.z1 = 24;
    P.z2 = 40;
    P.internal = false;
    P.beta_b = 0.0;
    P.hand = 1;
    P.km = KN;
    P.c = 0.0;
    P.alpha_in = kAlpha;
    m.add_gear(g1, g2, P, Vec3::UnitX(), Vec3::UnitX());
    m.number();
    return m;
}
static void gear_pair_initial(const Model& m, Vec& y, Vec& yd) {
    const double Om1 = 300.0, Om2 = Om1 * 0.030 / 0.050 * (-1.0);
    y = Vec::Zero(m.ndof);
    yd = Vec::Zero(m.ndof);
    for (const RigidBody& b : m.bodies) {
        const double w = b.node == 0 ? Om1 : Om2;
        Vec6 VW;
        VW << Vec3::Zero(), w * Vec3::UnitX();
        y.segment<6>(b.dof) = b.Mass * VW;
    }
    consistent_rates(m, y, 0.0, yd);
}

static void case_gear_pair() {
    const std::string deck = "gear_pair.rdk";
    std::printf("%s (t_mb_gear part B, external pair at 300 rad/s)\n", deck.c_str());
    deck::BuiltModel b = build_deck(deck);
    Model m = gear_pair_model();
    Vec y, yd, yr, ydr;
    deck::initial_state(b, y, yd, 0.0);
    gear_pair_initial(m, yr, ydr);
    compare_models(deck, b.m, m, yr, ydr, 0.0);
    compare_initial(deck, y, yd, yr, ydr);
    const Record d = run_deck(deck, "");
    Record r;
    Model mr = gear_pair_model();
    gear_pair_initial(mr, yr, ydr);
    integrate(mr, yr, ydr, 1e-6, 1e-5, 1, "SPIN_UP", r, [](double) { return 0.0; }, 1.0);
    r.pts.push_back({"MODES", yr});
    r.eig.push_back(modes(mr, yr, ydr, 0.0, -1.0).s);
    compare_records(d, r, deck);
    // frequencies of the coupled modes against the independent 6-dof model of t_mb_gear part B
    const double ny = std::sin(kAlpha), nz = std::cos(kAlpha), kb = 5e7, KN = 2e8;
    Eigen::Matrix<double, 6, 1> G;
    G << ny, nz, 0.030, -ny, -nz, 0.050;
    Eigen::Matrix<double, 6, 6> K = KN * G * G.transpose(), M = Eigen::Matrix<double, 6, 6>::Zero();
    K(0, 0) += kb;
    K(1, 1) += kb;
    K(3, 3) += kb;
    K(4, 4) += kb;
    M.diagonal() << 2.0, 2.0, 2e-3, 5.0, 5.0, 8e-3;
    Eigen::GeneralizedSelfAdjointEigenSolver<Eigen::Matrix<double, 6, 6>> es(K, M);
    // deck model after the spin-up: the sparse solver shifted to 1.01 i w at each reference w, as t_mb_gear does
    std::vector<deck::Block> bl = deck::parse_file(g_decks + "/" + deck);
    deck::BuiltModel bs = deck::build_model(bl);
    {
        Vec y1, yd1;
        deck::initial_state(bs, y1, yd1, 0.0);
        GenAlpha ga(1e-6, 1.0);
        for (int s = 0; s < 10; ++s)
            if (!ga.step(bs.m, y1, yd1, 0.0).converged) throw std::runtime_error("gear pair: spin-up step failed");
        yr = y1;
        ydr = yd1;
    }
    double wd = 0.0, ws = 0.0;
    std::printf("   coupled modes, Hz (dense solver of the deck / sparse solver at shifts near each mode / "
                "independent):\n  ");
    for (int i = 0; i < 6; ++i) {
        if (es.eigenvalues()[i] <= 1.0) continue;
        const double w = std::sqrt(es.eigenvalues()[i]);
        double best = 0.0, dist = 1e300;
        for (const cplx& s : d.eig[0])
            if (s.imag() > 0.0 && std::fabs(s.imag() - w) < dist) {
                dist = std::fabs(s.imag() - w);
                best = s.imag();
            }
        double bsp = 0.0;
        dist = 1e300;
        for (const cplx& s : modes_sparse(bs.m, yr, ydr, 0.0, 4, cplx(0.0, 1.01 * w)).s)
            if (s.imag() > 0.0 && std::fabs(s.imag() - w) < dist) {
                dist = std::fabs(s.imag() - w);
                bsp = s.imag();
            }
        std::printf(" %.4f/%.4f/%.4f", best / (2 * kPi), bsp / (2 * kPi), w / (2 * kPi));
        wd = std::max(wd, std::fabs(best / w - 1.0));
        ws = std::max(ws, std::fabs(bsp / w - 1.0));
    }
    std::printf("\n   largest relative differences to the independent model: dense %.1e, sparse %.1e\n", wd, ws);
    check(deck + ": the 5 coupled modes within 1e-9 of the independent model by the sparse solver (as in t_mb_gear), "
                 "within 1e-8 by the dense solver", ws < 1e-9 && wd < 1e-8);
}

// ------------------------------------------------------------------------------------------------- beams
static Model rotor_model(double W) {
    const int n = 40;
    const double L = 1.0, EI = 6.44e4, mu = 15.4, id = 2.41e-3, md = 20.0, Jp = 0.4, Jd = 0.2, kb = 1e7, cb = 1e3;
    Model m;
    const int a = m.add_node(Eigen::Vector3d::Zero()), b = m.add_node(Eigen::Vector3d(L, 0.0, 0.0));
    const std::vector<int> ids =
        m.add_beam(a, b, n, Eigen::Vector3d::UnitY(), Section::diagonal(4.1e8, 1e12, 1e12, 5e4, EI, EI, mu, id, id));
    m.add_rigid_body(ids[3 * n / 10], md, Eigen::Vector3d::Zero(), Eigen::Vector3d(Jp, Jd, Jd).asDiagonal());
    Mat6 K0 = Mat6::Zero(), K1 = Mat6::Zero(), C = Mat6::Zero();
    K0.diagonal() << 1e9, kb, kb, 1e5, 0.0, 0.0;
    K1.diagonal() << 0.0, kb, kb, 0.0, 0.0, 0.0;
    C.diagonal() << 0.0, cb, cb, 0.0, 0.0, 0.0;
    m.add_spring(-1, a, K0, C, Eigen::Matrix3d::Identity(), true);
    m.add_spring(-1, b, K1, C, Eigen::Matrix3d::Identity(), true);
    m.wa = Eigen::Vector3d(W, 0.0, 0.0);
    m.number();
    return m;
}

static void case_rotor() {
    const std::string deck = "rotor_whirl.rdk";
    std::printf("%s (t_mb_rigid part H, 40 elements, parameter study over the speed)\n", deck.c_str());
    {
        deck::BuiltModel b = deck::build_model(deck::parse_file(g_decks + "/" + deck), {{"OMEGA", 1000.0}});
        Model m = rotor_model(1000.0);
        Vec y, yd;
        deck::initial_state(b, y, yd, 1.0);
        Vec yr = Vec::Zero(m.ndof), ydr = Vec::Zero(m.ndof);
        compare_models(deck + " at 1000 rad/s", b.m, m, yr, ydr, 1.0);
        check(deck + ": initial state at rest (the static analysis starts from it)", same(y, yr));
    }
    const Record d = run_deck(deck, "");
    Record r;
    for (double W : {0.0, 300.0, 1000.0, 3000.0}) {
        Model m = rotor_model(W);
        Vec y = Vec::Zero(m.ndof);
        Newton nw;
        if (!nw.solve_static(m, y, 1.0).converged) throw std::runtime_error("rotor: steady state not converged");
        r.pts.push_back({"STEADY", y});
        r.pts.push_back({"WHIRL", y});
        r.eig.push_back(modes_sparse(m, y, Vec::Zero(m.ndof), 1.0, 40).s);
    }
    compare_records(d, r, deck);
}

static Model spin_up_model() {
    const double W = 10.0, Tup = 2.0;
    const Section s = Section::diagonal(1e6, 1e6, 1e6, 100.0, 100.0, 400.0, 1.0, 1e-4, 1e-4);
    auto angle = [=](double t) {
        if (t <= Tup) return 0.5 * W * (t - Tup / kPi * std::sin(kPi * t / Tup));
        return 0.5 * W * Tup + W * (t - Tup);
    };
    Model m;
    const int r = m.add_node(Eigen::Vector3d::Zero()), tip = m.add_node(Eigen::Vector3d(1.0, 0.0, 0.0));
    m.add_beam(r, tip, 20, Eigen::Vector3d::UnitY(), s);
    m.add_joint(JOINT_REVOLUTE, -1, r, Eigen::Vector3d::UnitZ(), angle);
    m.number();
    return m;
}

static void case_spin_up() {
    const std::string deck = "spin_up.rdk";
    std::printf("%s (t_mb_rigid part G)\n", deck.c_str());
    deck::BuiltModel b = build_deck(deck);
    Model m = spin_up_model();
    Vec y, yd;
    deck::initial_state(b, y, yd, 1.0);
    const Vec yr = Vec::Zero(m.ndof), ydr = Vec::Zero(m.ndof);
    compare_models(deck, b.m, m, yr, ydr, 1.0);
    compare_initial(deck + " (rates of the state at rest: zero, as the test sets them)", y, yd, yr, ydr);
    const double T = g_full ? 3.0 : 0.3;
    const Record d = run_deck(deck, g_full ? "" : "0.3");
    Record r;
    Model mr = spin_up_model();
    Vec y1 = Vec::Zero(mr.ndof), yd1 = Vec::Zero(mr.ndof);
    const double dt = 2.0 * kPi / 10.0 / 128.0;
    GenAlpha ga(dt, 1.0);
    r.pts.push_back({"SPIN_UP", y1});
    const int steps = int(std::lround(T / dt));
    for (int k = 1; k <= steps; ++k) {
        if (!ga.step(mr, y1, yd1, 1.0).converged) throw std::runtime_error("spin-up: no convergence");
        r.pts.push_back({"SPIN_UP", y1});
    }
    compare_records(d, r, deck);
}

static Model cantilever_model() {
    const double EI = 100.0, Mmax = 2.0 * kPi * EI;
    Vec6 load = Vec6::Zero();
    load(5) = Mmax;
    Model m;
    const int root = m.add_node(Vec3(0, 0, 0)), tip = m.add_node(Vec3(1, 0, 0));
    m.nodes[root].fixed = true;
    m.add_beam(root, tip, 20, Vec3(0, 1, 0), Section::diagonal(1e6, 1e6, 1e6, 100.0, 100.0, 100.0, 1.0, 1e-3, 1e-3));
    m.nodes[tip].load = load;
    m.number();
    return m;
}

static void case_beam() {
    const std::string deck = "beam_tip_moment.rdk";
    std::printf("%s (t_geb_static case 1, 20 elements, 40 load steps)\n", deck.c_str());
    deck::BuiltModel b = build_deck(deck);
    Model m = cantilever_model();
    Vec y, yd;
    deck::initial_state(b, y, yd, 1.0, false);
    const Vec yr = Vec::Zero(m.ndof), ydr = Vec::Zero(m.ndof);
    compare_models(deck, b.m, m, yr, ydr, 1.0);
    const Record d = run_deck(deck, "");
    Record r;
    Model mr = cantilever_model();
    Vec ys = Vec::Zero(mr.ndof), yds = ys;
    Newton nw;
    for (int k = 1; k <= 40; ++k) {
        if (!nw.solve_static(mr, ys, double(k) / 40).converged) throw std::runtime_error("arc: no convergence");
        r.pts.push_back({"ARC", ys});
        mr.commit(ys, yds);
    }
    compare_records(d, r, deck);
    // tip against the circular arc of radius EI / M
    const Node& t = b.m.nodes[1];
    double worst = 0.0;
    for (int k = 10; k <= 40; k += 10) {
        const double lam = k / 40.0, phi = lam * 2.0 * kPi, R = 1.0 / (lam * 2.0 * kPi);
        const Vec3 ue(R * std::sin(phi) - 1.0, R * (1.0 - std::cos(phi)), 0.0);
        worst = std::max(worst, (Vec3(d.pts[k - 1].y.segment<3>(t.dof)) - ue).norm());
    }
    std::printf("   tip against the circular arc at load factors 0.25 to 1: largest distance %.2e m\n", worst);
}

// ------------------------------------------------------------------------------------------------- pendulum
static double ellipk(double k) {
    double a = 1.0, b = std::sqrt(1.0 - k * k);
    for (int i = 0; i < 60 && std::fabs(a - b) > 1e-16 * a; ++i) {
        const double an = 0.5 * (a + b);
        b = std::sqrt(a * b);
        a = an;
    }
    return kPi / (2.0 * a);
}

struct PendulumRecorder : deck::Observer {
    std::vector<double> t, angle, energy;
    const deck::Sensor* sa = nullptr;
    const deck::Sensor* se = nullptr;
    void point(const deck::BuiltModel& b, const deck::Analysis&, const Vec& y, const Vec& yd, double lam,
               const GenAlpha*) override {
        for (const deck::Sensor& s : b.sensors) {
            if (s.name == "ANGLE") angle.push_back(deck::sensor_values(b, s, y, yd, b.m.time, lam, nullptr)[0]);
            if (s.name == "ENERGY") energy.push_back(deck::sensor_values(b, s, y, yd, b.m.time, lam, nullptr)[3]);
        }
        t.push_back(b.m.time);
    }
};

static void case_pendulum() {
    const std::string deck = "pendulum.rdk";
    std::printf("%s (compound pendulum, 400 steps per period, rho_inf 1)\n", deck.c_str());
    const double mass = 1.5, l = 0.4, g = 9.81, th0 = 2.0, IO = 0.025 + mass * l * l;
    const double T = 4.0 * std::sqrt(IO / (mass * g * l)) * ellipk(std::sin(0.5 * th0));
    PendulumRecorder rec;
    deck::RunOptions opt;
    opt.verbose = false;
    deck::run_deck(g_decks + "/" + deck, opt, &rec);
    std::vector<double> up;
    for (size_t k = 1; k < rec.t.size(); ++k) {
        const double a0 = th0 + rec.angle[k - 1], a1 = th0 + rec.angle[k];
        if (a0 < 0.0 && a1 >= 0.0) up.push_back(rec.t[k] - (rec.t[k] - rec.t[k - 1]) * a1 / (a1 - a0));
    }
    double dE = 0.0;
    for (double e : rec.energy) dE = std::max(dE, std::fabs(e - rec.energy[0]));
    const double period = up.size() >= 2 ? (up.back() - up.front()) / double(up.size() - 1) : 0.0;
    std::printf("   period %.9f s against the elliptic integral %.9f s (%+.2e); largest energy error %.1e of %.4f J\n",
                period, T, period / T - 1.0, dE, std::fabs(rec.energy[0]));
    check(deck + ": period within 1e-5 and energy within 1e-3 (t_mb_rigid: 1e-3 for both at 200 steps per period)",
          up.size() >= 2 && std::fabs(period / T - 1.0) < 1e-5 && dE < 1e-3 * std::fabs(rec.energy[0]));
}

// ------------------------------------------------------------------------------------------- Jacobian reuse
// Time analyses with @JACOBIAN_UPDATE {EVERY_STEP} or {AS_NEEDED} against Newton's method (the default), on decks with
// one time analysis and output at every step: the states at every output point agree with those of Newton's method
// within 10 n rtol of the magnitude of each group of unknowns after n steps (a converged step differs by less than
// the update tolerance rtol = 1e-10, and the difference can add up over the steps of an undamped system such as the
// pendulum; the measured differences are printed), EVERY_STEP forms at least one Jacobian per step and AS_NEEDED
// fewer, a step that does not converge within @MAXIMUM_ITERATIONS with a reused Jacobian is repeated by Newton's
// method, and the states do not depend on the number of threads.
struct ReuseRecorder : deck::Observer {
    Record rec;
    std::vector<int> grp;
    std::vector<double> floor;
    long jac = 0, rep = 0;
    int steps = 0, flushed = 0;  // flushed: output points with flush-to-zero and denormals-are-zero set
    void point(const deck::BuiltModel& b, const deck::Analysis& a, const Vec& y, const Vec&, double,
               const GenAlpha* ga) override {
#ifdef RD_HAVE_MXCSR
        flushed += (_mm_getcsr() & 0x8040u) == 0x8040u;
#endif
        if (grp.empty()) {
            grp = b.m.groups();
            floor.assign(b.m.floor, b.m.floor + N_GROUPS);
        }
        rec.pts.push_back({a.name, y});
        if (ga && ga->t_alpha > 0.0) {
            ++steps;
            jac = ga->newton.jacobians;
            rep = ga->newton.repeats;
        }
    }
};

// the deck with keywords added to its time analyses, FINAL_TIME replaced by t_end if given
static ReuseRecorder run_with(const std::string& name, const std::string& kw, const std::string& t_end, int threads = 1,
                              bool flush = false) {
    std::ifstream f(g_decks + "/" + name);
    std::stringstream ss;
    ss << f.rdbuf();
    std::string s = ss.str();
    const std::string key = "@ANALYSIS_TYPE {TIME}";
    if (!kw.empty())
        for (size_t p = s.find(key); p != std::string::npos; p = s.find(key, p + key.size()))
            s.insert(p + key.size(), " " + kw);
    // file names relative to the deck
    std::vector<deck::Block> bl = deck::parse_text(s, g_decks + "/" + name, g_decks);
    if (!t_end.empty()) replace_values(bl, "FINAL_TIME", t_end);
    ReuseRecorder r;
    deck::RunOptions opt;
    opt.verbose = false;
    opt.threads = threads;
    opt.flush_subnormals = flush;
    deck::run_blocks(bl, name, opt, &r);
    return r;
}

// largest difference of the states over the output points, relative to the magnitude of each group of unknowns
// (largest |y| of the group over the points plus the floor of the update test)
static double group_difference(const ReuseRecorder& ref, const ReuseRecorder& r) {
    if (r.rec.pts.size() != ref.rec.pts.size() || ref.grp.empty()) return 1.0;
    double ymax[N_GROUPS] = {0}, dmax[N_GROUPS] = {0};
    for (size_t k = 0; k < ref.rec.pts.size(); ++k) {
        const Vec& a = ref.rec.pts[k].y;
        const Vec& b = r.rec.pts[k].y;
        if (a.size() != b.size()) return 1.0;
        for (int i = 0; i < a.size(); ++i) {
            const int g = ref.grp[i];
            ymax[g] = std::max(ymax[g], std::fabs(a[i]));
            dmax[g] = std::max(dmax[g], std::fabs(b[i] - a[i]));
        }
    }
    double q = 0.0;
    for (int g = 0; g < N_GROUPS; ++g) q = std::max(q, dmax[g] / (ymax[g] + 1e-4 * ref.floor[g]));
    return q;
}

static void case_jacobian_update() {
    std::printf("Jacobian reuse (@JACOBIAN_UPDATE) against Newton's method\n");
    struct C {
        const char* deck;
        const char* t_end;
    };
    const C cases[] = {{"pendulum.rdk", ""}, {"spin_up.rdk", "1.5"}, {"engine_two_spool.rdk", "0.2"},
                       {"governors.rdk", ""}, {"engine_start.rdk", "0.55"}};
    double worst = 0.0;
    bool counts = true;
    for (const C& c : cases) {
        const ReuseRecorder ref = run_with(c.deck, "", c.t_end);
        const ReuseRecorder st = run_with(c.deck, "@JACOBIAN_UPDATE {EVERY_STEP}", c.t_end);
        const ReuseRecorder an = run_with(c.deck, "@JACOBIAN_UPDATE {AS_NEEDED}", c.t_end);
        const double qs = group_difference(ref, st), qa = group_difference(ref, an);
        std::printf("   %-22s %4d steps; EVERY_STEP %5ld Jacobians, difference %.1e; AS_NEEDED %5ld Jacobians, "
                    "difference %.1e (limit %.1e)\n", c.deck, ref.steps, st.jac, qs, an.jac, qa, 1e-9 * ref.steps);
        worst = std::max(worst, std::max(qs, qa) / (1e-9 * std::max(ref.steps, 1)));
        counts = counts && ref.steps > 0 && st.steps == ref.steps && an.steps == ref.steps && st.jac >= st.steps &&
                 an.jac < an.steps && st.rep == 0 && an.rep == 0;
    }
    check("EVERY_STEP and AS_NEEDED: states within 10 n rtol of each group's magnitude of Newton's method",
          worst <= 1.0);
    check("EVERY_STEP forms at least one Jacobian per step, AS_NEEDED fewer than one", counts);
    {  // reuse that cannot converge within 3 iterations: those steps are repeated by Newton's method
        const ReuseRecorder ref = run_with("engine_two_spool.rdk", "", "0.2");
        const ReuseRecorder r = run_with("engine_two_spool.rdk", "@JACOBIAN_UPDATE {AS_NEEDED} @MAXIMUM_ITERATIONS {3}",
                                         "0.2");
        const double q = group_difference(ref, r);
        std::printf("   @MAXIMUM_ITERATIONS {3}: %ld of %d steps repeated by Newton's method, difference %.1e\n", r.rep,
                    r.steps, q);
        check("AS_NEEDED: steps not converged with reuse are repeated by Newton's method (states within 10 n rtol)",
              r.rep > 0 && r.steps == ref.steps && q <= 1e-9 * r.steps);
    }
    {  // threads: the Jacobians are thread-independent and the reused iterations assemble serially
        const ReuseRecorder a = run_with("spin_up.rdk", "@JACOBIAN_UPDATE {AS_NEEDED}", "1.5", 1);
        const ReuseRecorder b = run_with("spin_up.rdk", "@JACOBIAN_UPDATE {AS_NEEDED}", "1.5", 3);
        bool same_states = a.rec.pts.size() == b.rec.pts.size() && a.jac == b.jac;
        for (size_t k = 0; same_states && k < a.rec.pts.size(); ++k) same_states = same(a.rec.pts[k].y, b.rec.pts[k].y);
        check("AS_NEEDED: states and Jacobian count at 3 threads bit-identical to 1 thread", same_states);
    }
    {  // a NaN state with a reused LU: the residual is NaN, the update too, and it must not pass the update test (which
       // skips NaN entries). The repetition by Newton's method then meets a singular Jacobian (NaN entries).
        deck::BuiltModel b = build_deck("spin_up.rdk");
        Newton nw;
        nw.update = Newton::AS_NEEDED;
        Vec y = Vec::Zero(b.m.ndof);
        const bool first = nw.solve_static(b.m, y, 1.0).converged;
        y[b.m.elems[0].dof] = std::numeric_limits<double>::quiet_NaN();
        std::string outcome;
        bool converged = false;
        try {
            const NewtonResult r = nw.solve_static(b.m, y, 1.0);
            converged = r.converged;
            outcome = r.converged ? "converged" : "not converged";
        } catch (const std::exception& e) {
            outcome = std::string("error: ") + e.what();
        }
        std::printf("   AS_NEEDED, NaN in a beam displacement after a converged solve: %s\n", outcome.c_str());
        check("AS_NEEDED: a NaN update with a reused LU is not reported as converged", first && !converged);
    }
}

// ------------------------------------------------------------------------------------------------- syntax
static void case_syntax() {
    std::printf("deck syntax: expressions, comments, errors with their location\n");
    const std::map<std::string, double> P = {{"A", 2.0}, {"B", 3.0}};
    struct E {
        const char* s;
        double v;
    };
    const E ex[] = {{"1 + 2 * 3", 7.0},          {"2 ^ 3 ^ 2", 512.0},     {"-2 ^ 2", -4.0},
                    {"(A + B) * 2", 10.0},       {"min(3, A, 7)", 2.0},    {"if(A < B, 1, 2)", 1.0},
                    {"if(A <> 2, 1, 2)", 2.0},   {"clip(5, 0, 1)", 1.0},   {"rampint(3, 1, 2)", 1.0},
                    {"0.07106668896473085", 0.07106668896473085},          {"1e-4 * 2", 2e-4},
                    {"30 / PI", 30.0 / kPi},    {"41730 / (30 / PI)", 41730.0 / (30.0 / kPi)}};
    bool ok = true;
    for (const E& e : ex) {
        const double v = deck::eval_number(e.s, P, "test");
        if (v != e.v) {
            std::printf("   '%s' = %.17g, expected %.17g\n", e.s, v, e.v);
            ok = false;
        }
    }
    check("expressions: precedence, functions and literals bit-identical to C++", ok);
    int errs = 0;
    const char* bad[] = {"@NODE_DEFINITION { @NODE_NAME {A} { @POSITION {0, 0} } }",
                         "@NODE_DEFINITION { @NODE_NAME {A} { @POSITON {0, 0, 0} } }",
                         "@NODE_DEFINITION { @NODE_NAME {A} { @POSITION {0, 0, Z} } }",
                         "@PARAMETERS { @X {1 +} }",
                         "@NODE_DEFINITION { @NODE_NAME {A} { @POSITION {0, 0, 0} }",
                         "@JOINT_DEFINITION { @JOINT_NAME {J} { @JOINT_TYPE {REVOLUTE} @NODES {GROUND, B} "
                         "@AXIS {1, 0, 0} } }"};
    for (const char* t : bad) {
        try {
            deck::build_model(deck::parse_text(std::string("! comment\n") + t, "bad.rdk"));
            std::printf("   no error for: %s\n", t);
        } catch (const std::exception& e) {
            errs += std::string(e.what()).rfind("bad.rdk:2:", 0) == 0;
            std::printf("   %s\n", e.what());
        }
    }
    check("malformed decks rejected, the message starting with file and line", errs == int(sizeof bad / sizeof bad[0]));
}

// ----------------------------------------------------------------------------- expressions and selected analyses
static std::string error_text(const std::function<void()>& f) {
    try {
        f();
    } catch (const std::exception& e) {
        return e.what();
    }
    return std::string();
}

// A deck, the file that it includes, its results folder, an airfoil table and an engine file with Korean letters and
// spaces in their names (UTF-8) give the results of the same files with ASCII names, byte for byte. The deck and the
// included file start with the byte-order mark of UTF-8. A deck in UTF-16 is refused.
static void case_texts() {
    std::printf("texts and file names in UTF-8\n");
    const std::string dir = "build/t_deck/회전체 시험", bom = "\xEF\xBB\xBF";
    const std::string table = "tests/data/flat_plate.c81", engine = data_file("p400_inferred.gpe");
    std::filesystem::create_directories(dir);
    const auto bytes = [](const std::string& path) {
        std::ifstream f(path, std::ios::binary);
        std::stringstream ss;
        ss << f.rdbuf();
        return ss.str();
    };
    const auto write = [](const std::string& path, const std::string& text) {
        std::ofstream(path, std::ios::binary) << text;
    };
    write(dir + "/공통 값.rdk", bom + bytes(g_decks + "/pendulum.rdk"));
    write(dir + "/진자.rdk", bom + "! 흔들이\n@INCLUDE {공통 값.rdk}\n");
    write(dir + "/날개 단면.c81", bytes(table));
    write(dir + "/엔진.gpe", bytes(engine));
    write(dir + "/utf16.rdk", std::string("\xFF\xFE@\0", 4));
    deck::RunOptions a, b;
    a.verbose = b.verbose = false;
    a.outdir = "build/t_deck/pendulum";
    b.outdir = dir + "/결과";
    std::filesystem::remove(b.outdir + "/SWING.csv");
    deck::run_deck(g_decks + "/pendulum.rdk", a);
    deck::run_deck(dir + "/진자.rdk", b);
    const std::string ra = bytes(a.outdir + "/SWING.csv"), rb = bytes(b.outdir + "/SWING.csv");
    check("a deck with an included file: the same result file, byte for byte", ra.size() > 1000 && ra == rb);
    const AirfoilTable ta = read_c81(table), tb = read_c81(dir + "/날개 단면.c81");
    check("an airfoil table", !ta.c[0].empty() && ta.c[0] == tb.c[0] && ta.alpha[0] == tb.alpha[0]);
    char err[512] = "";
    gp_engine *ea = gp_load(engine.c_str(), err, sizeof err), *eb = gp_load((dir + "/엔진.gpe").c_str(), err, sizeof err);
    check("an engine file", ea && eb && gp_nx(ea) > 0 && gp_nx(ea) == gp_nx(eb) && gp_ncomp(ea) == gp_ncomp(eb));
    gp_free(ea);
    gp_free(eb);
    const std::string e16 = error_text([&] { deck::parse_file(dir + "/utf16.rdk"); });
    std::printf("   %s\n", e16.c_str());
    check("a deck in UTF-16 is refused with its name", e16.find("회전체 시험/utf16.rdk: this text is in UTF-16") !=
                                                           std::string::npos);
}

// @SET_PARAMETERS gives parameters of an included file other expressions. They are evaluated where the file defines the
// parameters, the last of several values counts, and a value of RunOptions::expressions (rotordyn -p) comes first.
static void case_set_parameters() {
    std::printf("@SET_PARAMETERS: values of parameters of an included file\n");
    const auto value = [](const std::vector<deck::Block>& b, const std::string& name,
                          const std::map<std::string, std::string>& given = {}) {
        for (const auto& kv : deck::build_model(b, {}, given).params)
            if (kv.first == name) return kv.second;
        return std::numeric_limits<double>::quiet_NaN();
    };
    const auto blocks = [](const std::string& text) { return deck::parse_text(text, "set.rdk", g_decks); };
    const std::string file = "@INCLUDE {pendulum.rdk}\n";
    const std::vector<deck::Block> above = blocks("@SET_PARAMETERS { @JC {JA + JB} @JA {0.05} }\n" + file),
                                   below = blocks(file + "@SET_PARAMETERS { @JC {JA + JB} @JA {0.05} }\n"),
                                   twice = blocks("@SET_PARAMETERS { @JA {1} }\n" + file +
                                                  "@SET_PARAMETERS { @JA {0.03} @JA {0.04} }\n");
    bool right = true;
    for (const auto* b : {&above, &below})
        right = right && value(*b, "JA") == 0.05 && value(*b, "JB") == 0.010 && value(*b, "JC") == 0.05 + 0.010;
    check("the new values replace those of the file, whether the block stands above the file or below it", right);
    check("the last of several values counts", value(twice, "JA") == 0.04 && value(twice, "JC") == 0.025);
    check("a value given from outside comes first",
          value(above, "JA", {{"JA", "0.07"}}) == 0.07 && value(above, "JC", {{"JA", "0.07"}}) == 0.07 + 0.010);
    const std::string none = error_text([&] { blocks(file + "@SET_PARAMETERS {\n    @NONE {1}\n}\n"); }),
                      form = error_text([&] { blocks(file + "\n@SET_PARAMETERS {0.05}\n"); }),
                      late =
                          error_text([&] { deck::build_model(blocks(file + "@SET_PARAMETERS { @JA {2 * JC} }\n")); });
    std::printf("   %s\n   %s\n   %s\n", none.c_str(), form.c_str(), late.c_str());
    check("a parameter that no file defines, a block without parameters and an expression with a parameter below are "
          "refused with their line",
          none.find("set.rdk:3: @NONE: the deck and its included files define no parameter of this name") == 0 &&
              form.find("set.rdk:3: @SET_PARAMETERS: expected") == 0 && late.find("set.rdk:2:") == 0);
    const std::string again =
        error_text([&] { deck::build_model(blocks(file + "@PARAMETERS {\n    @JA {0.05}\n}\n")); });
    std::printf("   %s\n", again.c_str());
    check("a parameter that is defined twice: the message names the block for another value",
          again.find("set.rdk:3: @JA: parameter defined twice") == 0 &&
              again.find("@SET_PARAMETERS") != std::string::npos);
}

// sections whose stiffness or mass matrix has no inverse are refused with the name of the value
static void case_sections() {
    std::printf("sections without a stiffness or a mass\n");
    const auto of = [](const std::string& stiffness, const std::string& mass, const std::string& sensor) {
        return error_text([&] {
            deck::build_model(deck::parse_text(
                "@SECTION_DEFINITION { @SECTION_NAME {S} {\n" + stiffness + "\n" + mass + "\n} }\n"
                "@NODE_DEFINITION { @NODE_NAME {A} { @POSITION {0, 0, 0} @FIXED {YES} } @NODE_NAME {B} "
                "{ @POSITION {1, 0, 0} } }\n@BEAM_DEFINITION { @BEAM_NAME {B} { @NODES {A, B} @SECTION_NAME {S} "
                "@NUMBER_OF_ELEMENTS {2} } }\n@SENSOR_DEFINITION { @SENSOR_NAME {B} { @SENSOR_TYPE {" + sensor +
                "} @OBJECT_NAME {B} } }\n@ANALYSIS_DEFINITION { @ANALYSIS_NAME {S} { @ANALYSIS_TYPE {STATIC} } }\n",
                "s.rdk"));
        });
    };
    const std::string k = "@AXIAL_STIFFNESS {1e7} @SHEAR_STIFFNESS {1e7, 1e7} @TORSIONAL_STIFFNESS {95} "
                          "@BENDING_STIFFNESS {180, 9000}",
                      m = "@MASS_PER_LENGTH {1.6} @MASS_MOMENTS_OF_INERTIA {1e-5, 2e-3}",
                      flat = of(k, "@MASS_PER_LENGTH {1.6} @MASS_MOMENTS_OF_INERTIA {0, 2e-3}", "DISPLACEMENT"),
                      light = of(k, "@MASS_PER_LENGTH {0} @MASS_MOMENTS_OF_INERTIA {1e-5, 2e-3}", "DISPLACEMENT"),
                      soft = of("@AXIAL_STIFFNESS {1e7} @SHEAR_STIFFNESS {1e7, 1e7} @TORSIONAL_STIFFNESS {0} "
                                "@BENDING_STIFFNESS {180, 9000}", m, "DISPLACEMENT"),
                      coupled = of(k, "@MASS_MATRIX {1.6, 0, 0, 0, 0, 0, 1.6, 0, 0, 0, 0, 1.6, 0.064, 0, 0, 1e-3, 0, "
                                      "0, 1e-4, 0, 1e-3}", "DISPLACEMENT"),
                      type = of(k, m, "NODE_DISPLACEMENT"), clamped = of(k, m, "REACTION");
    for (const std::string& e : {flat, light, soft, coupled, type, clamped}) std::printf("   %s\n", e.c_str());
    check("the reaction of a node: the message names the joint that gives it",
          clamped.find("a joint of the type CLAMP and the nodes {GROUND, B} in place of @FIXED") != std::string::npos);
    check("a value of zero is named", flat.find("the mass moment of inertia about axis 2 of section 'S' must be "
                                                "positive") != std::string::npos &&
              light.find("the mass per length of section 'S' must be positive") != std::string::npos &&
              soft.find("the torsional stiffness of section 'S' must be positive") != std::string::npos);
    check("a coupling term that is too large",
          coupled.find("the mass matrix of section 'S' is not positive definite") != std::string::npos);
    check("an unknown sensor type: the message lists the types",
          type.find("unknown sensor type 'NODE_DISPLACEMENT' (the types are DISPLACEMENT, ") != std::string::npos);
    check("the section with positive values is right", of(k, m, "DISPLACEMENT").empty());
}

// RunOptions::expressions (rotordyn -p) and RunOptions::analyses (rotordyn -a) on the pendulum with six analyses:
// A (time), M (modes), B (time, continues), C (time, from the initial conditions), M2 (modes, from the initial
// conditions), D (time, continues from the state that M2 takes).
static void case_unused() {
    std::printf("parameters that nothing uses\n");
    const auto of = [](const std::string& text) {
        return deck::unused_parameters(deck::parse_text(text, "u.rdk"), "u.rdk");
    };
    const std::string rest = "@ENVIRONMENT { @GRAVITY {0, 0, -A} }\n";
    check("a parameter in an expression, also in that of another parameter, is used",
          of("@PARAMETERS { @B {2} @A {2 * B} }\n" + rest).empty());
    check("two parameters without a use, in the order of the deck",
          of("@PARAMETERS { @A {1} @N_1 {2} @N_2 {A} }\n" + rest) ==
              "warning: nothing in the deck uses the parameters N_1, N_2; their values have no effect on the results");
    check("an input field of the page and a study are no use",
          of("@INFORMATION { @INPUT {V} { @LABEL {V} } }\n@PARAMETERS { @A {1} @V {2} }\n" + rest +
             "@PARAMETER_STUDY { @PARAMETER {V} @VALUES {1, A} }\n") ==
              "warning: nothing in the deck uses the parameter V; its value has no effect on the results");
    check("a parameter in the scale of a curve is used, one that stands only in its label is not",
          of("@PARAMETERS { @K {2} @N {3} @Q {4} }\n@GRAPH_DEFINITION { @GRAPH_NAME {G} { @CURVE {c} { @SCALE {K} "
             "@LABEL {\"the speed N\"} } } }\n@THERMAL_SOURCE_DEFINITION { @THERMAL_SOURCE_NAME {H} { @POWER {Q} } "
             "}\n") ==
              "warning: nothing in the deck uses the parameter N; its value has no effect on the results");
    check("parameters of another file are left out", deck::unused_parameters(
        deck::parse_text("@PARAMETERS { @C {1} }\n", "other.rdk"), "u.rdk").empty());
}

static void case_messages() {
    std::printf("messages that tell how to correct the deck\n");
    const auto message = [](const std::string& text) -> std::string {
        try {
            deck::build_model(deck::parse_text(text, "e.rdk"));
        } catch (const std::exception& e) {
            return e.what();
        }
        return "";
    };
    const auto node = [](const std::string& name, const std::string& y) {
        return " @NODE_NAME {" + name + "} { @POSITION {0, " + y + ", 0} }";
    };
    const auto body = [](const std::string& name) {
        return " @RIGID_BODY_NAME {" + name + "} { @NODE_NAME {" + name + "} @MASS {1} @INERTIA {1, 1, 1} }";
    };
    const std::string at = "the name of a parameter is written without '@' in a value";
    const auto value = [&](const std::string& v) {
        return message("@PARAMETERS { @A {2} @B {" + v + "} }\n@NODE_DEFINITION {" + node("N", "B") + " }\n" +
                       "@RIGID_BODY_DEFINITION {" + body("N") + " }\n");
    };
    check("a parameter with '@' in an expression: at its start, behind an operator, alone",
          value("@A * 2") == "e.rdk:1: " + at + ": A, not @A" &&
              value("2 * @A") == "e.rdk:1: unexpected '@': " + at &&
              value("@A") == "e.rdk:1: @B: " + at + ": A, not @A" && value("2 * A").empty());
    const auto gears = [&](const std::string& y) {
        return message("@NODE_DEFINITION {" + node("P", "0") + node("G", y) + " }\n" +
                       "@RIGID_BODY_DEFINITION {" + body("P") + body("G") + " }\n" +
                       "@GEAR_DEFINITION { @GEAR_NAME {M} { @NODES {P, G} @BASE_RADII {0.04, 0.1} "
                       "@MESH_STIFFNESS {1e8} } }\n");
    };
    check("wheels of a mesh on one axis",
          gears("0") == "e.rdk:3: @GEAR_NAME: the two nodes lie on one line along the axis; the centers of the wheels "
                        "need the distance (r1 + r2) / cos(pressure angle) across the axis");
    check("wheels of a mesh too close to each other",
          gears("0.12") == "e.rdk:3: @GEAR_NAME: the centers of the wheels are 0.12 m apart across the axis, but the "
                           "base radii 0.04 m and 0.1 m need more: the distance is (r1 + r2) / cos(pressure angle), "
                           "0.148985 m for 20 deg" && gears("0.148985").empty());
    // a warning for a shaft whose rotation is prescribed although a mesh or a torque acts on it
    const auto shaft = [&](const std::string& turn, const std::string& more) {
        const std::string joint = "} { @JOINT_TYPE {REVOLUTE} @AXIS {1, 0, 0} @NODES {GROUND, ";
        const deck::BuiltModel b = deck::build_model(deck::parse_text(
            "@NODE_DEFINITION {" + node("P", "0") + node("G", "0.15") + " }\n@RIGID_BODY_DEFINITION {" + body("P") +
            body("G") + " }\n@JOINT_DEFINITION { @JOINT_NAME {A" + joint + "P} " + turn + " } @JOINT_NAME {B" + joint +
            "G} } }\n" + more, "e.rdk"));
        std::string o;
        for (const std::string& n : b.notes) o += n + "\n";
        return o;
    };
    const std::string mesh = "@GEAR_DEFINITION { @GEAR_NAME {M} { @NODES {P, G} @BASE_RADII {0.04, 0.1} "
                             "@MESH_STIFFNESS {1e8} } }\n",
                      torque = "@ROTARY_LOAD_DEFINITION { @ROTARY_LOAD_NAME {T} { @NODES {GROUND, P} @AXIS {1, 0, 0} "
                               "@TORQUE {100} } }\n",
                      turns = "@PRESCRIBED_ROTATION {300 * t}",
                      start = "warning: the joint 'A' prescribes the rotation of the node 'P': ";
    check("a torque on a shaft with a prescribed rotation gives a warning",
          shaft(turns, torque).find(start + "the torque of 'T' does not change its speed. A shaft") == 0 &&
              shaft(turns, mesh + torque).find("does not change its speed, its inertia") != std::string::npos);
    check("it is a remark if a sensor reads the torque of the drive, or if only a gear mesh acts on the shaft",
          shaft(turns, torque + "@SENSOR_DEFINITION { @SENSOR_NAME {R} { @SENSOR_TYPE {REACTION} "
                                "@OBJECT_NAME {A} } }\n")
                      .find(start.substr(9) + "the torque of 'T'") == 0 &&
              shaft(turns, mesh).find(start.substr(9) + "its inertia about the axis has no effect on the gear mesh "
                                                        "'M'. A shaft") == 0);
    check("nothing for a shaft that turns freely, is held or is released",
          shaft("", mesh + torque).empty() && shaft("@PRESCRIBED_ROTATION {0}", mesh + torque).empty() &&
              shaft(turns + " @RELEASE_TIME {0.1}", mesh + torque).empty() && shaft(turns, "").empty());
    const auto time = [](const char* end) {
        return std::string("@ANALYSIS_DEFINITION { @ANALYSIS_NAME {R} { @ANALYSIS_TYPE {TIME} @TIME_STEP {1e-3} "
                           "@FINAL_TIME {") + end + "} } }\n";
    };
    const std::string late = "@PRESCRIBED_ROTATION {100 * rampint(t, 2, 0.5)}";
    check("a rotation that starts after 2 s counts if an analysis goes on to 3 s",
          shaft(late, torque + time("3")).find(start) == 0 && shaft(late, torque + time("1")).empty());
    // the places of a wing and a tail along their flight
    const auto wings = [&](const std::string& frame, const std::string& air, const char* tail_x) {
        const std::string half = "@NUMBER_OF_ELEMENTS {2} @ORIENTATION {1, 0, 0} @SECTION_NAME {S} } ",
                          data = " @AIRFOIL_NAME {A} @NUMBER_OF_STATIONS {4} @CHORD {0, 1, 1, 1} " + air + " } ",
                          x = std::string("@POSITION {") + tail_x + ", ";
        const deck::BuiltModel b = deck::build_model(deck::parse_text(
            "@ENVIRONMENT { @FRAME_VELOCITY {" + frame + "} }\n@NODE_DEFINITION { @NODE_NAME {R} { @POSITION {0, 0, 0} "
            "@FIXED {YES} } @NODE_NAME {TR} { @POSITION {0, 4, 0} } @NODE_NAME {TL} { @POSITION {0, -4, 0} } "
            "@NODE_NAME {Q} { " + x + "0, -0.5} @FIXED {YES} } @NODE_NAME {TQ} { " + x + "2, -0.5} } }\n"
            "@SECTION_DEFINITION { @SECTION_NAME {S} { @AXIAL_STIFFNESS {1e8} @SHEAR_STIFFNESS {1e8, 1e8} "
            "@TORSIONAL_STIFFNESS {1e6} @BENDING_STIFFNESS {1e6, 1e6} @MASS_PER_LENGTH {1} "
            "@MASS_MOMENTS_OF_INERTIA {1, 1} } }\n"
            "@BEAM_DEFINITION { @BEAM_NAME {BR} { @NODES {R, TR} " + half + "@BEAM_NAME {BL} { @NODES {TL, R} " + half +
            "@BEAM_NAME {BQ} { @NODES {Q, TQ} " + half + "}\n"
            "@AIRFOIL_DEFINITION { @AIRFOIL_NAME {A} { @FILES {tests/data/flat_plate.c81} } }\n"
            "@WING_DEFINITION { @WING_NAME {RIGHT} { @BEAMS {BR}" + data + "@WING_NAME {LEFT} { @BEAMS {BL}" + data +
            "@WING_NAME {TAIL} { @BEAMS {BQ}" + data + "}\n", "e.rdk"));
        return b.notes.empty() ? std::string() : b.notes[0];
    };
    const std::string places = "places along the flight, whose direction is (1, 0, 0), from the front to the rear: ";
    check("the places of the wings along the flight: a tail behind its wing and one in front of it",
          wings("50, 0, 0", "", "-5") == places + "RIGHT 0 m, LEFT 0 m, TAIL -5 m" &&
              wings("50, 0, 0", "", "5") == places + "TAIL 5 m, RIGHT 0 m, LEFT 0 m" &&
              wings("0, 0, 0", "@AIR_VELOCITY {-50, 0, 0}", "-5") == places + "RIGHT 0 m, LEFT 0 m, TAIL -5 m");
    check("no remark without a flight or if the wings lie side by side",
          wings("0, 0, 0", "", "-5").empty() && wings("50, 0, 0", "", "0").empty());
    const auto relative = [&](const std::string& clamp) {  // P turns relative to G
        const deck::BuiltModel b = deck::build_model(deck::parse_text(
            "@NODE_DEFINITION {" + node("P", "0") + node("G", "0.15") + " }\n@RIGID_BODY_DEFINITION {" + body("P") +
            body("G") + " }\n@JOINT_DEFINITION { @JOINT_NAME {A} { @JOINT_TYPE {REVOLUTE} @AXIS {1, 0, 0} @NODES {G, "
                        "P} " +
            turns + " } " + clamp + " }\n" + torque, "e.rdk"));
        return b.notes.empty() ? std::string() : b.notes[0];
    };
    check("a rotation relative to a part that moves changes the speed; one relative to a clamped part does not",
          relative("").empty() &&
              relative("@JOINT_NAME {C} { @JOINT_TYPE {CLAMP} @NODES {GROUND, G} }").find(start) == 0);
    check("a section of a material without mass",
          message("@MATERIAL_DEFINITION { @MATERIAL_NAME {M} { @YOUNG_MODULUS {2e11} @POISSON_RATIO {0.3} @DENSITY {0} "
                  "} }\n@SECTION_DEFINITION { @SECTION_NAME {S} { @MATERIAL_NAME {M} @WIDTH {0.1} @HEIGHT {0.01} } }\n")
                  .find("e.rdk:2: @MATERIAL_NAME: the material 'M' has no mass") == 0);
    const auto beam = [&](const std::string& more) {
        return message("@NODE_DEFINITION {" + node("A", "0") + node("B", "1") + " }\n" +
                       "@MATERIAL_DEFINITION { @MATERIAL_NAME {S} { @YOUNG_MODULUS {2e11} @POISSON_RATIO {0.3} "
                       "@DENSITY {7850} } }\n@SECTION_DEFINITION { @SECTION_NAME {S} { @MATERIAL_NAME {S} "
                       "@OUTER_DIAMETER {0.02} } }\n@BEAM_DEFINITION { @BEAM_NAME {L} { @NODES {A, B} "
                       "@SECTION_NAME {S} @NUMBER_OF_ELEMENTS {2} " + more + "} }\n");
    };
    check("a beam whose orientation vector lies along its axis",
          beam("") == "e.rdk:4: @BEAM_NAME: the orientation vector b2 (0, 1, 0 if none is given) is parallel to the "
                      "axis of the beam");
    const std::string b2 = "@ORIENTATION {1, 0, 0} ";
    check("one number in the place of a table of pairs",
          beam(b2 + "@TWIST {0.5} ") ==
                  "e.rdk:4: @TWIST: expected pairs of position and angle, found 1 value; a constant angle takes the "
                  "same value at both ends: @TWIST {first position, angle, last position, angle}" &&
              beam(b2 + "@TWIST {0, 0.5, 1} ") == "e.rdk:4: @TWIST: expected pairs of position and angle, found 3 "
                                                  "values" &&
              beam(b2 + "@TWIST {0, 0.5, 1, 0.5} ").empty());
}

static void case_options() {
    std::printf("options of a run: expressions in place of those of parameters, selected analyses\n");
    std::ifstream in(g_decks + "/pendulum.rdk");
    std::stringstream ss;
    ss << in.rdbuf();
    std::string text = ss.str();
    text.erase(text.find("@ANALYSIS_DEFINITION"));
    const std::string step = "@TIME_STEP {PERIOD / 400} @SPECTRAL_RADIUS {1} ";
    text += "@ANALYSIS_DEFINITION {\n"
            "    @ANALYSIS_NAME {A} { @ANALYSIS_TYPE {TIME} " + step + "@FINAL_TIME {0.05 * PERIOD} }\n"
            "    @ANALYSIS_NAME {M} { @ANALYSIS_TYPE {MODES} }\n"
            "    @ANALYSIS_NAME {B} { @ANALYSIS_TYPE {TIME} " + step + "@FINAL_TIME {0.1 * PERIOD} }\n"
            "    @ANALYSIS_NAME {C} { @ANALYSIS_TYPE {TIME} @INITIAL_STATE {INITIAL_CONDITIONS} " + step +
            "@FINAL_TIME {0.05 * PERIOD} }\n"
            "    @ANALYSIS_NAME {M2} { @ANALYSIS_TYPE {MODES} @INITIAL_STATE {INITIAL_CONDITIONS} }\n"
            "    @ANALYSIS_NAME {D} { @ANALYSIS_TYPE {TIME} " + step + "@FINAL_TIME {0.05 * PERIOD} }\n"
            "}\n";
    const std::vector<deck::Block> bl = deck::parse_text(text, "pendulum_options.rdk");

    // expressions
    auto param = [](const deck::BuiltModel& b, const std::string& name) {
        for (const auto& kv : b.params)
            if (kv.first == name) return kv.second;
        return std::numeric_limits<double>::quiet_NaN();
    };
    const double ja = 0.020, jb = 0.010;
    const bool values = param(deck::build_model(bl, {}, {{"JC", "JA + JB"}}), "JC") == ja + jb &&
                        param(deck::build_model(bl, {{"JA", 0.05}}, {{"JC", "JA + JB"}}), "JC") == 0.05 + jb &&
                        param(deck::build_model(bl, {{"JC", 0.04}}, {{"JC", "JA + JB"}}), "JC") == 0.04 &&
                        param(deck::build_model(bl), "JC") == 0.025;
    const std::string below = error_text([&] { deck::build_model(bl, {}, {{"JA", "2 * JC"}}); });
    const std::string none = error_text([&] { deck::build_model(bl, {}, {{"NONE", "1"}}); });
    const std::string syntax = error_text([&] { deck::build_model(bl, {}, {{"JC", "JA +"}}); });
    std::printf("   %s\n   %s\n   %s\n", below.c_str(), none.c_str(), syntax.c_str());
    check("an expression given from outside replaces that of a parameter and uses the parameters above it, with the "
          "values given for them from outside; a value given for the same parameter comes first",
          values);
    check("refused with a message: a parameter that the deck defines below, a name that the deck does not define, a "
          "malformed expression",
          below.find("unknown name 'JC'") != std::string::npos && below.find("above JA") != std::string::npos &&
              none.find("'NONE' is not defined in the deck") != std::string::npos &&
              syntax.rfind("-p JC:", 0) == 0 && syntax.find("above") == std::string::npos);

    // selected analyses
    struct Run {
        Record rec;
        int analyses = 0;
        std::string order;  // names of the analyses with output points, in the order of the run
    };
    auto run = [&](const std::vector<std::string>& only) {
        Recorder r;
        deck::RunOptions opt;
        opt.verbose = false;
        opt.analyses = only;
        Run out;
        out.analyses = deck::run_blocks(bl, "pendulum_options.rdk", opt, &r).analyses;
        out.rec = r.rec;
        std::string last;
        for (const Point& p : out.rec.pts) {
            if (p.analysis != last) out.order += (out.order.empty() ? "" : " ") + p.analysis;
            last = p.analysis;
        }
        return out;
    };
    // the output points of one analysis in two runs, bit for bit
    auto same_points = [](const Run& a, const Run& b, const std::string& name) {
        std::vector<const Vec*> pa, pb;
        for (const Point& p : a.rec.pts)
            if (p.analysis == name) pa.push_back(&p.y);
        for (const Point& p : b.rec.pts)
            if (p.analysis == name) pb.push_back(&p.y);
        if (pa.empty() || pa.size() != pb.size()) return false;
        for (size_t i = 0; i < pa.size(); ++i)
            if (!same(*pa[i], *pb[i])) return false;
        return true;
    };
    const Run all = run({});
    const Run a = run({"A"}), b = run({"B"}), m = run({"M"}), c = run({"C"}), d = run({"D"}), m2 = run({"M2"});
    const Run da = run({"D", "A"});
    std::printf("   analyses run without a selection: %s; B: %s; M: %s; C: %s; D: %s; M2: %s; D and A: %s\n",
                all.order.c_str(), b.order.c_str(), m.order.c_str(), c.order.c_str(), d.order.c_str(),
                m2.order.c_str(), da.order.c_str());
    check("without a selection the six analyses run in the order of the deck",
          all.analyses == 6 && all.order == "A M B C M2 D" && all.rec.eig.size() == 2);
    check("a time analysis that continues: the time analysis before it runs as well, the modal analysis between them "
          "does not; the states of both equal those of the run of all analyses bit for bit",
          b.analyses == 2 && b.order == "A B" && b.rec.eig.empty() && same_points(all, b, "A") &&
              same_points(all, b, "B"));
    check("a modal analysis that continues: the time analysis before it runs as well; the same eigenvalues",
          m.analyses == 2 && m.order == "A M" && m.rec.eig.size() == 1 && m.rec.eig[0] == all.rec.eig[0]);
    check("the first analysis and an analysis from the initial conditions run alone, with the same states",
          a.analyses == 1 && a.order == "A" && same_points(all, a, "A") && c.analyses == 1 && c.order == "C" &&
              same_points(all, c, "C") && m2.analyses == 1 && m2.order == "M2" && m2.rec.eig.size() == 1 &&
              m2.rec.eig[0] == all.rec.eig[1]);
    check("a time analysis after a modal analysis from the initial conditions: that modal analysis runs as well, as it "
          "takes the starting state; the same states",
          d.analyses == 2 && d.order == "M2 D" && same_points(all, d, "D") && d.rec.eig.size() == 1 &&
              d.rec.eig[0] == all.rec.eig[1]);
    check("two analyses selected in any order run in the order of the deck with the analyses they need",
          da.analyses == 3 && da.order == "A M2 D" && same_points(all, da, "A") && same_points(all, da, "D"));
    const std::string unknown = error_text([&] { run({"B", "X"}); });
    std::printf("   %s\n", unknown.c_str());
    check("an analysis that the deck does not define is refused with the names of the deck",
          unknown.find("analysis 'X' is not defined in the deck, which defines A, M, B, C, M2, D") !=
              std::string::npos);
}

// ------------------------------------------------------------------------------------------- flush-to-zero
// RunOptions::flush_subnormals (the rotordyn default; --subnormals turns it off): the flush-to-zero and
// denormals-are-zero modes hold at every output point of the run and the previous modes return after it. The states
// differ from those of the run without the option only in components that are numerically zero (below 1e-250 in
// magnitude), where subnormal values arise: in the 2-spool engine deck even Newton's method gives such components. With
// the option, the states at 1 and 3 threads are the same bits (the workers take the modes of the caller).
static void case_flush_subnormals() {
    std::printf("flush-to-zero (RunOptions::flush_subnormals, the rotordyn default)\n");
#ifdef RD_HAVE_MXCSR
    const unsigned csr0 = _mm_getcsr();
    struct Run {
        const char *deck, *kw, *t_end;
    };
    const Run runs[] = {{"pendulum.rdk", "", ""},
                        {"engine_two_spool.rdk", "", "0.2"},
                        {"engine_two_spool.rdk", "@JACOBIAN_UPDATE {AS_NEEDED}", "0.2"},
                        {"spin_up.rdk", "@JACOBIAN_UPDATE {AS_NEEDED}", "1.5"}};
    bool modes = true, small = true, threads_same = true;
    for (const Run& c : runs) {
        const ReuseRecorder a = run_with(c.deck, c.kw, c.t_end, 1, false);
        const ReuseRecorder b = run_with(c.deck, c.kw, c.t_end, 1, true);
        const ReuseRecorder b3 = run_with(c.deck, c.kw, c.t_end, 3, true);
        bool ok = a.rec.pts.size() == b.rec.pts.size() && !a.rec.pts.empty() && a.jac == b.jac;
        long ndiff = 0;
        double ymax = 0.0;  // largest magnitude of a differing component in the run without the option
        for (size_t k = 0; ok && k < a.rec.pts.size(); ++k) {
            const Vec &ya = a.rec.pts[k].y, &yb = b.rec.pts[k].y;
            ok = ya.size() == yb.size();
            for (int i = 0; ok && i < ya.size(); ++i)
                if (std::memcmp(&ya[i], &yb[i], sizeof(double)) != 0) {
                    ++ndiff;
                    ymax = std::max(ymax, std::fabs(ya[i]));
                }
        }
        bool same3 = b3.rec.pts.size() == b.rec.pts.size() && b3.jac == b.jac;
        for (size_t k = 0; same3 && k < b.rec.pts.size(); ++k)
            same3 = std::memcmp(b.rec.pts[k].y.data(), b3.rec.pts[k].y.data(),
                                sizeof(double) * b.rec.pts[k].y.size()) == 0;
        const int n = int(b.rec.pts.size());
        std::printf("   %-22s %-12s modes at %d of %d points (without: %d); %ld differing components, largest |y| "
                    "%.1e; 3 threads %s\n", c.deck, c.kw[0] ? "AS_NEEDED" : "Newton", b.flushed, n, a.flushed, ndiff,
                    ymax, same3 ? "identical bits" : "DIFFERENT");
        modes = modes && b.flushed == n && b3.flushed == int(b3.rec.pts.size()) && a.flushed == 0;
        small = small && ok && ymax <= 1e-250;
        threads_same = threads_same && same3;
    }
    const bool restored = _mm_getcsr() == csr0;
    check("flush_subnormals: modes set during the run and restored after it", modes && restored);
    check("flush_subnormals: states differ only in components below 1e-250 (same Jacobian count)", small);
    check("flush_subnormals: states at 3 threads bit-identical to 1 thread", threads_same);
#else
    std::printf("   not available on this processor (no check)\n");
#endif
}

int main(int argc, char** argv) {
    rd::start_process();
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        if (a == "--full") g_full = true;
        else g_decks = a;
    }
    const auto t0 = std::chrono::steady_clock::now();
    std::printf("t_deck: decks in %s%s\n", g_decks.c_str(), g_full ? " (full horizons)" : "");
    try {
        case_syntax();
        case_texts();
        case_set_parameters();
        case_unused();
    case_sections();
        case_messages();
        case_options();
        case_beam();
        case_spin_up();
        case_rotor();
        case_gear_pair();
        case_planetary();
        case_engine_a(false);
        case_engine_a(true);
        case_engine_c();
        case_engine_d();
        case_engine_e();
        case_engine_f();
        case_engine_g();
        case_pendulum();
        case_jacobian_update();
        case_flush_subnormals();
    } catch (const std::exception& e) {
        std::printf("exception: %s\n", e.what());
        all_ok = false;
    }
    std::printf("%.1f s\n%s\n", std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(),
                all_ok ? "ALL CHECKS PASSED" : "SOME CHECKS FAILED");
    return all_ok ? 0 : 1;
}
