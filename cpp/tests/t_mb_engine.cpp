// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026 RotorDyn Studio contributors
//
// t_mb_engine.cpp - engine and governor elements (elem/engine_governor.hpp) against independent integrations of their
// equations. Engine data: the inferred TPE331-class engine file of the gas-path library (tpe331qp5.gpe; its blade rows
// are inferred from the cycle design point, not manufacturer data) and its two-spool bookkeeping test file.
//
//   A  single spool, fuel cut from the design point (design fuel to 0.02 s, zero at 0.07 s, 15 s): spool as a node on
//      a revolute joint (node mode) and as an internal state (internal mode), against a classical Runge-Kutta
//      integration of J dOmega/dt = Qnet(N, Wf(t)) with the gas-path library; time-step study of the node mode
//   B  driven spool (windmilling): no fuel, sea level, Mach 0.20, 500 N m on the propeller shaft (19.063 N m at the
//      spool), 60 s: node mode from 30 % speed with a couple on the node, internal mode from rest with the drive as a
//      negative accessory torque
//   C  two spools (test file: the turbine on spool 2; J 0.08 and 0.05 kg m^2; unfuelled, Mach 0.20, both from 50 %
//      speed, 1 s): cross terms dQ_i/dN_j
//   D  gearbox (ratio 26.2287, propeller 35 kg m^2, dynamometer load C2 Omega |Omega| on the propeller shaft as in
//      a propeller), fuel cut: geared spool (rigid ratio, spool inertia reflected to the propeller node)
//      and internal spool on a quill shaft (4e4 N m/rad, 2 N m s/rad at the spool side; torsional mode near 180 Hz);
//      the load is a rotary load element (rotary_load.hpp)
//   E  speed governors on a node turning with an imposed speed history (steps, saturating ramps, a sine): PI pitch law
//      with limits at the output, and PID fuel law with filter, command limits, rate limit and
//      anti-windup, against an integration of their equations with a step of 1e-5 s
//   F  closed loop: fuel governor on the spool speed and the engine (node mode), load step on the spool, against a
//      Runge-Kutta integration of the coupled equations
//   G  engine on a turning casing (0.8 rad/s about an axis normal to the spool axis; casing on a driven joint, and
//      casing clamped in a turning analysis frame): the moment that holds the casing against wp x H, with H the
//      angular momentum of the hub and of the spool (geared spool with its reflected inertia in the hub, internal
//      spool on a quill shaft); thrust on the casing node against the net thrust of the gas path; an engine that
//      starts when the drive of the hub joint is released, against a Runge-Kutta integration from the release; a
//      static solution with an engine and a governor in the model
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <string>
#include <vector>

#include <Eigen/Dense>

#include "core/process.hpp"
#include "gaspath.h"
#include "mb/dynamics.hpp"

using namespace rd;
typedef Eigen::Vector3d Vec3;

static bool all_ok = true;
static void check(const char* what, bool ok) {
    std::printf("  %-92s %s\n", what, ok ? "OK" : "FAIL");
    all_ok = all_ok && ok;
}

static std::string data_file(const char* name) {
    const char* d = std::getenv("RD_GASPATH_DATA");
    return std::string(d ? d : "../gaspath/data") + "/" + name;
}

static const double RPM = 30.0 / kPi;  // rad/s -> rpm
static const double N100 = 41730.0, GEAR = 26.2287, J_PROP = 35.0, J_ROTOR = 0.08;
static const double J_SPOOL = (J_PROP + GEAR * GEAR * J_ROTOR) / (GEAR * GEAR);
static const double W100 = N100 / RPM, WF_DES = 0.07106668896473085, Q_DRIVE = 500.0;
// dynamometer: 1.3047620542911756e-3 ft lbf / rpm^2 at the propeller shaft
static const double C_DYNO = 1.3047620542911756e-03 * 1.3558179483314004 * RPM * RPM;  // N m / (rad/s)^2

static double fuel_cut(double t) {
    if (t <= 0.02) return WF_DES;
    if (t >= 0.07) return 0.0;
    return WF_DES * (0.07 - t) / 0.05;
}

// ------------------------------------------------------------------------------------------------- references
// gas path alone: net torques at spool speeds Omega [rad/s], warm-started from the previous solution
struct GasPath {
    gp_engine* gp = nullptr;
    double x[GP_MAXX];
    bool warm = false;
    explicit GasPath(const std::string& path) {
        char msg[512];
        gp = gp_load(path.c_str(), msg, int(sizeof msg));
        if (!gp) throw std::runtime_error(msg);
    }
    ~GasPath() { gp_free(gp); }
    GasPath(const GasPath&) = delete;
    GasPath& operator=(const GasPath&) = delete;
    void torque(const double* Om, double Wf, double mach, const double* Qx, double* Q) {
        gp_input in;
        gp_input_init(&in);
        const int ns = gp_nspool(gp);
        for (int k = 0; k < ns; ++k) {
            in.N[k] = Om[k] * RPM;
            in.Qx[k] = Qx ? Qx[k] : 0.0;
        }
        in.Wf = Wf;
        in.mach = mach;
        gp_result res;
        if (gp_solve(gp, &in, warm ? x : nullptr, &res) != 0) throw std::runtime_error("gas path failed");
        std::copy(res.x, res.x + GP_MAXX, x);
        warm = true;
        for (int k = 0; k < ns; ++k) Q[k] = res.Qnet[k];
    }
};

// classical Runge-Kutta, fixed step: x' = f(t, x); records every step
typedef std::function<void(double, const std::vector<double>&, std::vector<double>&)> Rhs;
struct History {
    double dt = 0.0;
    std::vector<std::vector<double>> x;
    double at(double t, int i) const {  // value at a grid time (rounded to the nearest record)
        const long k = std::lround(t / dt);
        return x[std::min<size_t>(size_t(std::max(0L, k)), x.size() - 1)][i];
    }
};
static History rk4(const Rhs& f, std::vector<double> x, double t_end, double dt) {
    History h;
    h.dt = dt;
    const int n = int(std::lround(t_end / dt)), m = int(x.size());
    std::vector<double> k1(m), k2(m), k3(m), k4(m), tmp(m);
    h.x.push_back(x);
    for (int s = 0; s < n; ++s) {
        const double t = s * dt;
        f(t, x, k1);
        for (int i = 0; i < m; ++i) tmp[i] = x[i] + 0.5 * dt * k1[i];
        f(t + 0.5 * dt, tmp, k2);
        for (int i = 0; i < m; ++i) tmp[i] = x[i] + 0.5 * dt * k2[i];
        f(t + 0.5 * dt, tmp, k3);
        for (int i = 0; i < m; ++i) tmp[i] = x[i] + dt * k3[i];
        f(t + dt, tmp, k4);
        for (int i = 0; i < m; ++i) x[i] += dt * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]) / 6.0;
        h.x.push_back(x);
    }
    return h;
}

// ------------------------------------------------------------------------------------------------- time integration
struct RunStats {
    int steps = 0, iters_max = 0, at_floor = 0;
    double iters_mean = 0.0, wall = 0.0;
};
typedef std::function<void(const Model&, const Vec&, const Vec&)> Recorder;

// generalized-alpha from (y, yd) to t_end; rec is called at t = 0 and after every 'every' steps; lam(t) is the load
// factor (null: 1)
static RunStats integrate(Model& m, Vec& y, Vec& yd, double dt, double t_end, int every, const Recorder& rec,
                          const std::function<double(double)>& lam = nullptr, double rho = 0.6) {
    const auto t0 = std::chrono::steady_clock::now();
    RunStats st;
    GenAlpha ga(dt, rho);
    if (!ga.start(m, y, yd, lam ? lam(0.0) : 1.0)) throw std::runtime_error("start failed");
    rec(m, y, yd);
    st.steps = int(std::lround(t_end / dt));
    long its = 0;
    for (int s = 1; s <= st.steps; ++s) {
        const double ta = m.time + ga.af * dt;
        const NewtonResult r = ga.step(m, y, yd, lam ? lam(ta) : 1.0);
        if (!r.converged) throw std::runtime_error("step did not converge at t = " + std::to_string(m.time));
        its += r.iters;
        st.iters_max = std::max(st.iters_max, r.iters);
        st.at_floor += r.at_floor;
        if (s % every == 0) rec(m, y, yd);
    }
    st.iters_mean = double(its) / st.steps;
    st.wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    return st;
}

// node on a revolute joint about x with a body of polar inertia J (transverse J0); returns the node
static int spool_node(Model& m, double J, double J0 = 0.01) {
    const int n = m.add_node(Vec3::Zero());
    m.add_rigid_body(n, 1.0, Vec3::Zero(), Vec3(J, J0, J0).asDiagonal());
    m.add_joint(JOINT_REVOLUTE, -1, n, Vec3::UnitX());
    return n;
}

// state with the body of node n turning at w about x (all other unknowns zero), element states initialized, rates
// consistent at the load factor lam
static void initial_state(const Model& m, const std::vector<std::pair<int, double>>& spins, Vec& y, Vec& yd,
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

// largest difference of a recorded history (times t, values v) to a reference history, relative to 'scale'
static double max_diff(const std::vector<double>& t, const std::vector<double>& v, const History& ref, int i,
                       double scale, double* t_at = nullptr) {
    double e = 0.0;
    for (size_t k = 0; k < t.size(); ++k) {
        const double d = std::fabs(v[k] - ref.at(t[k], i)) / scale;
        if (d > e) {
            e = d;
            if (t_at) *t_at = t[k];
        }
    }
    return e;
}

// ------------------------------------------------------------------------------------------------- A, B
struct SpoolRun {
    std::vector<double> t, Om;
    RunStats st;
};

// one spool, node mode (couple qn on the node) or internal mode (accessory torque qacc)
static SpoolRun single_spool(bool internal, double Om0, double dt, double t_end, int every,
                             const std::function<double(double)>& wf, double mach, double qn, double qacc) {
    Model m;
    rdengine::Params P;
    P.nspool = 1;
    int n = -1;
    if (internal) {
        P.sp[0].mode = 1;
        P.sp[0].J = J_SPOOL;
        P.sp[0].omega0 = Om0;
        m.add_engine(data_file("tpe331qp5.gpe"), P, {});
    } else {
        n = spool_node(m, J_SPOOL);
        P.sp[0].mode = 0;
        P.sp[0].node = 0;
        m.add_engine(data_file("tpe331qp5.gpe"), P, {n});
        m.nodes[n].load << 0, 0, 0, qn, 0, 0;
    }
    EngineElem& e = m.engines[0];
    e.Wf = wf;
    e.mach = [mach](double) { return mach; };
    if (qacc != 0.0) e.Qacc[0] = [qacc](double) { return qacc; };
    m.number();
    Vec y, yd;
    initial_state(m, {{n, Om0}}, y, yd);
    SpoolRun r;
    const int body_dof = internal ? -1 : m.bodies[0].dof;
    r.st = integrate(m, y, yd, dt, t_end, every, [&](const Model& mm, const Vec& yy, const Vec&) {
        r.t.push_back(mm.time);
        r.Om.push_back(internal ? yy[mm.engines[0].dof] : yy[body_dof + 3] / J_SPOOL);
    });
    return r;
}

static History spool_reference(double Om0, double t_end, double dt, const std::function<double(double)>& wf,
                               double mach, double qload) {
    GasPath gp(data_file("tpe331qp5.gpe"));
    return rk4([&](double t, const std::vector<double>& x, std::vector<double>& f) {
        double Q;
        gp.torque(&x[0], wf(t), mach, nullptr, &Q);
        f[0] = (Q - qload) / J_SPOOL;
    }, {Om0}, t_end, dt);
}

static void part_a() {
    std::printf("A  fuel cut from the design point, one spool (J %.6f kg m^2), 15 s, against the Runge-Kutta "
                "integration (step 2.5e-4 s)\n", J_SPOOL);
    const double T = 15.0;
    const History ref = spool_reference(W100, T, 2.5e-4, fuel_cut, 0.0, 0.0);
    const History ref2 = spool_reference(W100, T, 5e-4, fuel_cut, 0.0, 0.0);
    double eref = 0.0;
    for (size_t k = 0; k < ref2.x.size(); ++k) eref = std::max(eref, std::fabs(ref2.x[k][0] - ref.at(k * 5e-4, 0)));
    std::printf("   reference: end speed %.3f rpm; step 5e-4 against 2.5e-4 s: largest difference %.1e of 41,730 rpm "
                "(fourth order: the reference error is near 1/15 of it)\n", ref.x.back()[0] * RPM, eref / W100);
    std::vector<double> err;
    for (double dt : {2e-4, 1e-4}) {
        const SpoolRun r = single_spool(false, W100, dt, T, int(std::lround(1e-3 / dt)), fuel_cut, 0.0, 0.0, 0.0);
        double ta = 0.0;
        const double e = max_diff(r.t, r.Om, ref, 0, W100, &ta);
        err.push_back(e);
        std::printf("   node mode, step %.0e s: %d steps in %.1f s, Newton iterations mean %.2f max %d; end speed %.3f "
                    "rpm; largest difference %.2e of 41,730 rpm (t %.3f s)\n", dt, r.st.steps, r.st.wall,
                    r.st.iters_mean, r.st.iters_max, r.Om.back() * RPM, e, ta);
    }
    const SpoolRun ri = single_spool(true, W100, 1e-4, T, 10, fuel_cut, 0.0, 0.0, 0.0);
    const double ei = max_diff(ri.t, ri.Om, ref, 0, W100);
    std::printf("   internal mode, step 1e-4 s: %d steps in %.1f s, Newton iterations mean %.2f max %d; end speed %.3f "
                "rpm; largest difference %.2e of 41,730 rpm\n", ri.st.steps, ri.st.wall, ri.st.iters_mean,
                ri.st.iters_max, ri.Om.back() * RPM, ei);
    std::printf("   error ratio for half the step: %.2f (second order: 4)\n", err[0] / err[1]);
    check("node mode within 1e-8 of 41,730 rpm at step 1e-4 s; error ratio for half the step above 3",
          err[1] < 1e-8 && err[0] / err[1] > 3.0);
    check("internal mode within 1e-8 of 41,730 rpm at step 1e-4 s", ei < 1e-8);
}

static void part_b() {
    const double qd = Q_DRIVE / GEAR;
    std::printf("B  driven spool (windmilling): no fuel, sea level, Mach 0.20, %.3f N m at the spool, 60 s, step "
                "1e-3 s\n", qd);
    const double T = 60.0;
    const auto nofuel = [](double) { return 0.0; };
    double worst = 0.0;
    for (int c = 0; c < 2; ++c) {
        const bool internal = c == 1;
        const double Om0 = internal ? 0.0 : 0.30 * W100;
        const History ref = spool_reference(Om0, T, 1e-3, nofuel, 0.20, -qd);
        const SpoolRun r = single_spool(internal, Om0, 1e-3, T, 1, nofuel, 0.20, internal ? 0.0 : qd,
                                        internal ? -qd : 0.0);
        const double e = max_diff(r.t, r.Om, ref, 0, W100);
        worst = std::max(worst, e);
        std::printf("   %-13s from %5.0f rpm: %d steps in %.1f s, Newton iterations mean %.2f max %d; end speed "
                    "%.3f rpm (reference %.3f); largest difference %.2e of 41,730 rpm\n",
                    internal ? "internal mode" : "node mode", Om0 * RPM, r.st.steps, r.st.wall, r.st.iters_mean,
                    r.st.iters_max, r.Om.back() * RPM, ref.x.back()[0] * RPM, e);
    }
    check("windmilling histories within 1e-9 of 41,730 rpm (node and internal modes)", worst < 1e-9);
}

// ------------------------------------------------------------------------------------------------- C
static void part_c() {
    std::printf("C  two spools (test file), J 0.08 and 0.05 kg m^2, unfuelled, Mach 0.20, from 50 %% speed, 1 s\n");
    const std::string f2 = data_file("tpe331qp5_2spool_test.gpe");
    const double J[2] = {0.08, 0.05}, T = 1.0, Om0 = 0.5 * W100;
    GasPath gp(f2);
    const History ref = rk4([&](double, const std::vector<double>& x, std::vector<double>& f) {
        double Q[2];
        gp.torque(x.data(), 0.0, 0.20, nullptr, Q);
        f[0] = Q[0] / J[0];
        f[1] = Q[1] / J[1];
    }, {Om0, Om0}, T, 1e-4);
    Model m;
    const int n1 = spool_node(m, J[0]), n2 = spool_node(m, J[1]);
    rdengine::Params P;
    P.nspool = 2;
    P.sp[0].mode = P.sp[1].mode = 0;
    P.sp[0].node = 0;
    P.sp[1].node = 1;
    m.add_engine(f2, P, {n1, n2});
    m.engines[0].mach = [](double) { return 0.20; };
    m.number();
    Vec y, yd;
    initial_state(m, {{n1, Om0}, {n2, Om0}}, y, yd);
    std::vector<double> t, O1, O2;
    const RunStats st = integrate(m, y, yd, 1e-4, T, 1, [&](const Model& mm, const Vec& yy, const Vec&) {
        t.push_back(mm.time);
        O1.push_back(yy[mm.bodies[0].dof + 3] / J[0]);
        O2.push_back(yy[mm.bodies[1].dof + 3] / J[1]);
    });
    const double e1 = max_diff(t, O1, ref, 0, W100), e2 = max_diff(t, O2, ref, 1, W100);
    std::printf("   %d steps of 1e-4 s in %.1f s, Newton iterations mean %.2f max %d; end speeds %.3f / %.3f rpm "
                "(reference %.3f / %.3f); largest differences %.2e / %.2e of 41,730 rpm\n", st.steps, st.wall,
                st.iters_mean, st.iters_max, O1.back() * RPM, O2.back() * RPM, ref.x.back()[0] * RPM,
                ref.x.back()[1] * RPM, e1, e2);
    check("both spool histories within 1e-9 of 41,730 rpm", e1 < 1e-9 && e2 < 1e-9);
}

// ------------------------------------------------------------------------------------------------- D
static void part_d() {
    std::printf("D  gearbox %.4f, propeller %.0f kg m^2, dynamometer %.6e N m s^2 on the propeller shaft, fuel cut\n",
                GEAR, J_PROP, C_DYNO);
    GasPath gp(data_file("tpe331qp5.gpe"));
    double Qdes;
    {
        const double Om = W100;
        gp.torque(&Om, WF_DES, 0.0, nullptr, &Qdes);
    }
    const double Wp0 = W100 / GEAR, c2s = C_DYNO / (GEAR * GEAR * GEAR);  // load coefficient at the spool
    std::printf("   design point: net spool torque %.4f N m, dynamometer torque at the spool %.4f N m\n", Qdes,
                c2s * W100 * W100);
    // (d1) geared spool: rigid ratio, reflected inertia J_PROP + r^2 J_ROTOR on the propeller node
    {
        const double T = 3.0;
        const History ref = rk4([&](double t, const std::vector<double>& x, std::vector<double>& f) {
            double Q;
            gp.torque(&x[0], fuel_cut(t), 0.0, nullptr, &Q);
            f[0] = (Q - c2s * x[0] * std::fabs(x[0])) / J_SPOOL;
        }, {W100}, T, 2.5e-4);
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
        Vec y, yd;
        initial_state(m, {{np, Wp0}}, y, yd);
        std::vector<double> t, Om;
        const double Jp = J_PROP + GEAR * GEAR * J_ROTOR;
        const RunStats st = integrate(m, y, yd, 1e-4, T, 10, [&](const Model& mm, const Vec& yy, const Vec&) {
            t.push_back(mm.time);
            Om.push_back(GEAR * yy[mm.bodies[0].dof + 3] / Jp);
        });
        const double e = max_diff(t, Om, ref, 0, W100);
        std::printf("   geared spool: %d steps of 1e-4 s in %.1f s, Newton iterations mean %.2f max %d; spool speed at "
                    "3 s %.3f rpm (reference %.3f); largest difference %.2e of 41,730 rpm\n", st.steps, st.wall,
                    st.iters_mean, st.iters_max, Om.back() * RPM, ref.x.back()[0] * RPM, e);
        check("geared spool history within 2e-8 of 41,730 rpm", e < 2e-8);
    }
    // (d2) internal spool on a quill shaft to the propeller node
    {
        const double T = 1.0, k = 4e4, c = 2.0;
        // states: spool speed, twist (spool side), propeller speed
        const History ref = rk4([&](double t, const std::vector<double>& x, std::vector<double>& f) {
            double Q;
            gp.torque(&x[0], fuel_cut(t), 0.0, nullptr, &Q);
            const double dtw = x[0] - GEAR * x[2], Tc = k * x[1] + c * dtw;
            f[0] = (Q - Tc) / J_ROTOR;
            f[1] = dtw;
            f[2] = (GEAR * Tc - C_DYNO * x[2] * std::fabs(x[2])) / J_PROP;
        }, {W100, C_DYNO * Wp0 * Wp0 / GEAR / k, Wp0}, T, 1e-5);
        // J_PROP / r^2 at the spool
        const double fn = std::sqrt(k * (1.0 / J_ROTOR + GEAR * GEAR / J_PROP)) / (2.0 * kPi);
        std::printf("   quill shaft: torsional mode %.1f Hz\n", fn);
        std::vector<double> err;
        for (double dt : {1e-4, 5e-5}) {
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
            Vec y, yd;
            initial_state(m, {{np, Wp0}}, y, yd);
            std::vector<double> t, Om, Wp;
            const RunStats st = integrate(m, y, yd, dt, T, int(std::lround(1e-4 / dt)),
                                          [&](const Model& mm, const Vec& yy, const Vec&) {
                                              t.push_back(mm.time);
                                              Om.push_back(yy[mm.engines[0].dof]);
                                              Wp.push_back(yy[mm.bodies[0].dof + 3] / J_PROP);
                                          });
            double ta = 0.0;
            const double e = max_diff(t, Om, ref, 0, W100, &ta), ep = max_diff(t, Wp, ref, 2, Wp0);
            err.push_back(e);
            std::printf("   quill shaft, step %.0e s: %d steps in %.1f s, Newton iterations mean %.2f max %d; largest "
                        "difference of the spool speed %.2e of 41,730 rpm (t %.4f s), of the propeller speed %.2e of "
                        "its design speed\n", dt, st.steps, st.wall, st.iters_mean, st.iters_max, e, ta, ep);
        }
        std::printf("   error ratio for half the step %.2f\n", err[0] / err[1]);
        check("quill-shaft spool history within 1e-7 of 41,730 rpm at step 5e-5 s, error ratio above 3",
              err[1] < 1e-7 && err[0] / err[1] > 3.0);
    }
}

// ------------------------------------------------------------------------------------------------- E
static const double OM0 = 1591.0 / RPM, DEG = kPi / 180.0;

static double ramp_int(double t, double a, double w) {  // integral of clip((t - a) / w, 0, 1)
    if (t <= a) return 0.0;
    if (t <= a + w) return (t - a) * (t - a) / (2.0 * w);
    return w / 2.0 + (t - a - w);
}
static double hub_speed(double t) {
    double w = OM0 + 3.0 * std::clamp((t - 0.1) / 0.02, 0.0, 1.0) - 60.0 * std::clamp((t - 0.6) / 0.1, 0.0, 1.0) +
               60.0 * std::clamp((t - 1.5) / 0.1, 0.0, 1.0);
    if (t > 2.0) w += 2.0 * std::sin(2.0 * kPi * 2.0 * (t - 2.0));
    return w;
}
static double hub_angle(double t) {
    double a = OM0 * t + 3.0 * ramp_int(t, 0.1, 0.02) - 60.0 * ramp_int(t, 0.6, 0.1) + 60.0 * ramp_int(t, 1.5, 0.1);
    if (t > 2.0) a += (1.0 - std::cos(2.0 * kPi * 2.0 * (t - 2.0))) / (2.0 * kPi);
    return a;
}

static rdgovernor::Params g1_params() {  // pitch: PI, limits at the output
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
static rdgovernor::Params g2_params() {  // fuel: PID with filter, command limits, rate limit, anti-windup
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

// right-hand side of the governor equations with the imposed speed (written from the equations of
// rdgovernor_core.h)
static void governor_rhs(const rdgovernor::Params& g, double w, const std::vector<double>& x, std::vector<double>& f) {
    const double e = g.sense * (w - OM0), xI = x[0], xD = x[1], y = x[2];
    const double dfil = g.kd != 0.0 ? (e - xD) / g.tau_d : 0.0;
    const double u = g.offset + g.kp * e + g.ki * xI + g.kd * dfil;
    const double uc = g.limit_at_output ? u : std::clamp(u, g.lo, g.hi);
    double gg = 1.0;
    if (g.anti_windup) {
        const double v = g.limit_at_output ? y : u;
        if ((v >= g.hi && g.ki * e > 0.0) || (v <= g.lo && g.ki * e < 0.0)) gg = 0.0;
    }
    double yd = (uc - y) / g.tau;
    if (g.rate > 0.0) yd = std::clamp(yd, -g.rate, g.rate);
    f[0] = gg * e;
    f[1] = dfil;
    f[2] = yd;
}

// anti-windup hold of the governor g at the speed w and the state x (the condition of rdgovernor_core.h)
static bool governor_held(const rdgovernor::Params& g, double w, const std::vector<double>& x) {
    if (!g.anti_windup || !g.has_limits) return false;
    const double e = g.sense * (w - OM0);
    const double u = g.offset + g.kp * e + g.ki * x[0] + (g.kd != 0.0 ? g.kd * (e - x[1]) / g.tau_d : 0.0);
    const double v = g.limit_at_output ? x[2] : u;
    return (v >= g.hi && g.ki * e > 0.0) || (v <= g.lo && g.ki * e < 0.0);
}

static void part_e() {
    std::printf("E  speed governors on a node with an imposed speed history (3 s): G1 pitch PI law, G2 fuel PID law, "
                "G3 = G2 without anti-windup\n");
    const double T = 3.0, h = 1e-5;
    rdgovernor::Params g3 = g2_params();
    g3.anti_windup = 0;
    const rdgovernor::Params G[3] = {g1_params(), g2_params(), g3};
    History ref[3];
    for (int j = 0; j < 3; ++j)
        ref[j] = rk4([&](double t, const std::vector<double>& x, std::vector<double>& f) {
            governor_rhs(G[j], hub_speed(t), x, f);
        }, {G[j].x0, 0.0, G[j].y0}, T, h);
    double span[3];
    for (int j = 0; j < 3; ++j) {
        double lo = 1e300, hi = -1e300;
        for (const auto& x : ref[j].x) {
            const double v = j == 0 ? std::clamp(x[2], G[0].lo, G[0].hi) : x[2];
            lo = std::min(lo, v);
            hi = std::max(hi, v);
        }
        span[j] = hi - lo;
    }
    // anti-windup switches of G2 in the reference: a fixed step places a switch only to within one step, so the
    // integral state can be wrong by |e| dt at each switch and the output by ki |e| dt (first order in dt)
    double kesum = 0.0;
    std::string sw;
    for (size_t k = 1; k < ref[1].x.size(); ++k) {
        const double t = k * h;
        if (governor_held(G[1], hub_speed(t), ref[1].x[k]) != governor_held(G[1], hub_speed(t - h), ref[1].x[k - 1])) {
            const double e = G[1].sense * (hub_speed(t) - OM0);
            kesum += std::fabs(G[1].ki * e);
            char b[64];
            std::snprintf(b, sizeof b, "%s%.4f s (speed error %.1f rad/s)", sw.empty() ? "" : ", ", t, e);
            sw += b;
        }
    }
    double err[3][2] = {{0, 0}, {0, 0}, {0, 0}};
    int nsat[2] = {0, 0}, nrate = 0, nheld = 0;
    for (int c = 0; c < 2; ++c) {
        const double dt = c == 0 ? 1e-3 : 5e-4;
        Model m;
        const int n = m.add_node(Vec3::Zero());
        m.add_rigid_body(n, 1.0, Vec3::Zero(), Vec3(1.0, 0.5, 0.5).asDiagonal());
        m.add_joint(JOINT_REVOLUTE, -1, n, Vec3::UnitX(), hub_angle);
        const auto oref = [](double) { return OM0; };
        for (int j = 0; j < 3; ++j) m.add_governor(G[j], {n}, oref);
        m.number();
        Vec y, yd;
        initial_state(m, {{n, OM0}}, y, yd);
        for (Joint& jt : m.joints) jt.phi_ref = 0.0;
        std::vector<double> t, out[3];
        const RunStats st = integrate(m, y, yd, dt, T, 1, [&](const Model& mm, const Vec& yy, const Vec& yyd) {
            t.push_back(mm.time);
            for (int j = 0; j < 3; ++j) {
                const rdgovernor::Output o = governor_output(mm, yy, yyd, j, mm.time);
                out[j].push_back(o.yout);
                if (c == 0 && j < 2) {
                    nsat[j] += o.sat_cmd != 0 || (j == 0 && o.yout != o.y);
                    if (j == 1) {
                        nrate += o.sat_rate != 0;
                        nheld += o.held;
                    }
                }
            }
        });
        for (int j = 0; j < 3; ++j) {
            for (size_t k = 0; k < t.size(); ++k) {
                const double yr = j == 0 ? std::clamp(ref[j].at(t[k], 2), G[0].lo, G[0].hi) : ref[j].at(t[k], 2);
                err[j][c] = std::max(err[j][c], std::fabs(out[j][k] - yr));
            }
        }
        std::printf("   step %.0e s: %d steps in %.1f s, Newton iterations mean %.2f max %d; largest output "
                    "differences "
                    "of the span: G1 %.1e, G2 %.1e, G3 %.1e\n", dt, st.steps, st.wall, st.iters_mean, st.iters_max,
                    err[0][c] / span[0], err[1][c] / span[1], err[2][c] / span[2]);
    }
    std::printf("   limited steps at 1e-3 s: G1 output %d, G2 command %d, G2 rate %d, G2 integral held %d\n", nsat[0],
                nsat[1], nrate, nheld);
    std::printf("   G2 anti-windup switches in the reference at %s; switch-timing estimate of the output error, sum of "
                "ki |e| dt: %.1e of the span at 1e-3 s, %.1e at 5e-4 s\n", sw.c_str(), kesum * 1e-3 / span[1],
                kesum * 5e-4 / span[1]);
    std::printf("   error ratios for half the step: G1 %.2f, G2 %.2f, G3 %.2f\n", err[0][0] / err[0][1],
                err[1][0] / err[1][1], err[2][0] / err[2][1]);
    check("G1 within 5e-5 of its span at step 1e-3 s, error ratio for half the step above 3",
          err[0][0] / span[0] < 5e-5 && err[0][0] / err[0][1] > 3.0);
    check("G3 (command and rate limits) within 1e-4 of its span at step 1e-3 s, smaller at 5e-4 s",
          err[2][0] / span[2] < 1e-4 && err[2][1] < err[2][0]);
    check("G2 within the switch-timing estimate at both steps, smaller at 5e-4 s; limits active",
          err[1][0] < kesum * 1e-3 && err[1][1] < kesum * 5e-4 && err[1][1] < err[1][0] && nsat[0] > 0 &&
              nsat[1] > 0 && nrate > 0 && nheld > 0);
}

// ------------------------------------------------------------------------------------------------- F
static void part_f() {
    std::printf("F  closed loop: fuel governor (PI, command limits) on the spool speed, engine in node mode, damper "
                "load, load step of 10 %% of the design torque at 0.5 s\n");
    GasPath gp(data_file("tpe331qp5.gpe"));
    double Qdes;
    {
        const double Om = W100;
        gp.torque(&Om, WF_DES, 0.0, nullptr, &Qdes);
    }
    const double cd = Qdes / W100, L = 0.1 * Qdes, T = 2.0;
    rdgovernor::Params G;
    G.sense = -1;
    G.kp = 2.0e-4;
    G.ki = 4.0e-4;
    G.offset = WF_DES;
    G.tau = 0.05;
    G.has_limits = 1;
    G.lo = 0.01;
    G.hi = 0.12;
    const auto lam = [](double t) { return std::clamp((t - 0.5) / 0.05, 0.0, 1.0); };
    // reference: spool speed, integral state, actuator state
    const History ref = rk4([&](double t, const std::vector<double>& x, std::vector<double>& f) {
        double Q;
        gp.torque(&x[0], x[2], 0.0, nullptr, &Q);
        const double e = -(x[0] - W100);
        const double uc = std::clamp(G.offset + G.kp * e + G.ki * x[1], G.lo, G.hi);
        f[0] = (Q - cd * x[0] - L * lam(t)) / J_SPOOL;
        f[1] = e;
        f[2] = (uc - x[2]) / G.tau;
    }, {W100, 0.0, WF_DES}, T, 1e-4);
    double err[2] = {0, 0}, errf[2] = {0, 0}, dip = 0.0;
    RunStats st[2];
    for (int c = 0; c < 2; ++c) {
        const double dt = c == 0 ? 1e-3 : 5e-4;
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
        Vec y, yd;
        initial_state(m, {{n, W100}}, y, yd, 0.0);
        std::vector<double> t, Om, Wf;
        st[c] = integrate(m, y, yd, dt, T, int(std::lround(1e-3 / dt)),
                          [&](const Model& mm, const Vec& yy, const Vec&) {
                              t.push_back(mm.time);
                              Om.push_back(yy[mm.bodies[0].dof + 3] / J_SPOOL);
                              Wf.push_back(yy[mm.governors[0].dof + mm.governors[0].core.P.iY]);
                          }, lam);
        err[c] = max_diff(t, Om, ref, 0, W100);
        errf[c] = max_diff(t, Wf, ref, 2, WF_DES);
        if (c == 0)
            for (double v : Om) dip = std::max(dip, (W100 - v) / W100);
        std::printf("   step %.0e s: %d steps in %.1f s, Newton iterations mean %.2f max %d; largest differences: "
                    "speed "
                    "%.2e of 41,730 rpm, fuel flow %.2e of the design flow; speed at 2 s %.3f rpm (reference %.3f)\n",
                    dt, st[c].steps, st[c].wall, st[c].iters_mean, st[c].iters_max, err[c], errf[c],
                    Om.back() * RPM, ref.x.back()[0] * RPM);
    }
    std::printf("   largest speed dip %.2e of the design speed; error ratios for half the step: speed %.2f, fuel "
                "%.2f\n", dip, err[0] / err[1], errf[0] / errf[1]);
    check("closed-loop speed and fuel histories within 1e-7 and 2e-6 at step 1e-3 s, second-order reduction",
          err[0] < 1e-7 && errf[0] < 2e-6 && err[0] / err[1] > 3.0 && errf[0] / errf[1] > 3.0);
    check("Newton converges in at most 4 iterations (fuel coupling in the Jacobian)",
          st[0].iters_max <= 4 && st[1].iters_max <= 4);
}

// ------------------------------------------------------------------------------------------------- G
static const double G_JH = 2.0, G_IT = 1.5, G_WP = 0.8, G_K = 4e4, G_C = 2.0;
static const double G_T0[3] = {0.6, 0.0, 0.8};  // thrust direction in the casing

static double casing_angle(double t) { return G_WP * ramp_int(t, 0.0, 0.05); }

// hub (polar inertia Jp, transverse G_IT) on a revolute joint about x in a casing node, both at the origin, with the
// dynamometer between casing and hub. mode 0: no engine; 1: geared spool, its reflected inertia in Jp; 2: internal
// spool on a quill shaft. The casing turns about z at G_WP: on a driven joint, or (frame) clamped in a turning a frame
struct GyroCase {
    Model m;
    int C = -1, H = -1, hold = -1;  // nodes, joint that holds the casing
    double Jp = 0.0;
};
static void gyro_model(GyroCase& g, int mode, bool frame, bool thrust) {
    Model& m = g.m;
    g.C = m.add_node(Vec3::Zero());
    g.H = m.add_node(Vec3::Zero());
    g.Jp = G_JH + (mode == 1 ? GEAR * GEAR * J_ROTOR : 0.0);
    m.add_rigid_body(g.C, 3.0, Vec3::Zero(), Vec3(0.4, 0.5, 0.6).asDiagonal());
    m.add_rigid_body(g.H, 5.0, Vec3::Zero(), Vec3(g.Jp, G_IT, G_IT).asDiagonal());
    if (frame) {
        m.wa = Vec3(0.0, 0.0, G_WP);
        g.hold = m.add_joint(JOINT_CLAMP, -1, g.C);
    } else {
        g.hold = m.add_joint(JOINT_REVOLUTE, -1, g.C, Vec3::UnitZ(), casing_angle);
    }
    m.add_joint(JOINT_REVOLUTE, g.C, g.H, Vec3::UnitX());
    m.add_rotary_load(g.C, g.H, Vec3::UnitX(), 0.0, C_DYNO);
    if (mode > 0) {
        rdengine::Params P;
        P.nspool = 1;
        P.casing = 1;
        P.sp[0].J = J_ROTOR;
        P.sp[0].ratio = GEAR;
        if (mode == 1) {
            P.sp[0].mode = 2;
            P.sp[0].node = 0;
        } else {
            const double Wp0 = W100 / GEAR;
            P.sp[0].mode = 1;
            P.sp[0].out = 0;
            P.sp[0].k = G_K;
            P.sp[0].c = G_C;
            P.sp[0].omega0 = W100;
            P.sp[0].delta0 = C_DYNO * Wp0 * Wp0 / GEAR / G_K;
        }
        if (thrust) {
            P.thrust = 1;
            for (int i = 0; i < 3; ++i) P.t0[i] = G_T0[i];
        }
        m.add_engine(data_file("tpe331qp5.gpe"), P, {g.H, g.C});
        m.engines[0].Wf = [](double) { return WF_DES; };
    }
    m.number();
}

// hub turning at Wp0 about x relative to the a frame, casing at rest in it: momenta with the frame rotation
static void gyro_initial(const GyroCase& g, double Wp0, Vec& y, Vec& yd) {
    const Model& m = g.m;
    y = Vec::Zero(m.ndof);
    yd = Vec::Zero(m.ndof);
    for (const RigidBody& b : m.bodies) {
        Vec6 VW;
        VW << Vec3::Zero(), Vec3(m.wa + (b.node == g.H ? Wp0 : 0.0) * Vec3::UnitX());
        y.segment<6>(b.dof) = b.Mass * VW;
    }
    m.init_element_states(y);
    consistent_rates(m, y, 1.0, yd);
}

struct GyroOut {
    double lo = 1e300, hi = -1e300;  // range of (holding moment about z x a) / (wp x angular momentum about a)
    double thrust_err = 0.0, thrust = 0.0;
};
// 0.3 s at 1e-4 s; the values at the generalized-alpha point of every step from 0.1 s on
static GyroOut gyro_run(int mode, bool frame, bool thrust = false) {
    GyroCase g;
    gyro_model(g, mode, frame, thrust);
    Model& m = g.m;
    const double dt = 1e-4;
    Vec y, yd;
    gyro_initial(g, W100 / GEAR, y, yd);
    GenAlpha ga(dt, 0.6);
    if (!ga.start(m, y, yd, 1.0)) throw std::runtime_error("start failed");
    const int hub = m.bodies[1].dof + 3;
    GasPath gp(data_file("tpe331qp5.gpe"));
    GyroOut out;
    for (int s = 1; s <= 3000; ++s) {
        const Vec y0 = y;
        if (!ga.step(m, y, yd, 1.0).converged) throw std::runtime_error("step did not converge");
        if (m.time < 0.1) continue;
        const double ang = frame ? 0.0 : casing_angle(ga.t_alpha);
        const Vec3 a(std::cos(ang), std::sin(ang), 0.0), e = Vec3::UnitZ().cross(a);
        // hub speed about a and spool speed at the alpha point (momenta and states are interpolated linearly)
        const Vec3 ha = (1.0 - ga.af) * Vec3(y0.segment<3>(hub)) + ga.af * Vec3(y.segment<3>(hub));
        const double Wh = ha.dot(a) / g.Jp;
        double H = g.Jp * Wh;  // angular momentum about a: the hub alone, with the geared or the internal spool
        if (mode == 1) H = (G_JH + GEAR * J_ROTOR) * Wh;
        if (mode == 2) {
            const int d = m.engines[0].dof;
            H = G_JH * Wh + J_ROTOR * ((1.0 - ga.af) * y0[d] + ga.af * y[d]);
        }
        const Vec6 rc = ga.joint_alpha[g.hold];
        const double q = Vec3(rc.tail<3>()).dot(e) / (G_WP * H);
        out.lo = std::min(out.lo, q);
        out.hi = std::max(out.hi, q);
        if (thrust) {  // the joint returns the thrust force: reaction + Fn t = 0, t turning with the casing
            gp_input in;
            gp_input_init(&in);
            in.N[0] = GEAR * Wh * RPM;
            in.Wf = WF_DES;
            gp_result res;
            if (gp_solve(gp.gp, &in, nullptr, &res) != 0) throw std::runtime_error("gas path failed");
            const Vec3 t = std::cos(ang) * Vec3(G_T0[0], 0.0, 0.0) + std::sin(ang) * Vec3(0.0, G_T0[0], 0.0) +
                           Vec3(0.0, 0.0, G_T0[2]);
            out.thrust = res.Fn;
            out.thrust_err = std::max(out.thrust_err, (Vec3(rc.head<3>()) + res.Fn * t).norm() / std::fabs(res.Fn));
        }
    }
    return out;
}

// hub on a joint that is driven at Wp0 until t_rel, engine (geared, fuel 0.9 of the design flow) starting at t_rel.
// ref holds the speed of the released hub, records every dt from the release. The differences to it are taken with
// the release at t_rel (speed_err0) and at t_rel + (alpha_f - 1/2) dt (speed_err): the balance equations of a step
// are those of its generalized-alpha point, and a load that starts in the step from t_rel acts on the momentum as
// one that starts (alpha_f - 1/2) dt after t_rel. The rates of the scheme take some steps to adapt to the jump of
// the load (their error changes sign from step to step and decreases by the factor (1 - alpha_m) / alpha_m, 1/3
// for a spectral radius of 0.6), so the shifted difference is taken over the first 20 steps (speed_err20) and after
struct ReleaseOut {
    double drive_err = 0.0, drive_after = 0.0, speed_err = 0.0, speed_err0 = 0.0, speed_err20 = 0.0, speed_end = 0.0;
    int status_before = 0, status_after = -9;
    double torque_before = 1.0;
    long jacobians = 0;
};
static ReleaseOut release_run(Newton::Update update, const History& ref, double t_rel, double T, double dt) {
    const double Wp0 = W100 / GEAR, Jp = J_PROP + GEAR * GEAR * J_ROTOR;
    Model m;
    const int n = m.add_node(Vec3::Zero());
    m.add_rigid_body(n, 1.0, Vec3::Zero(), Vec3(Jp, 1.0, 1.0).asDiagonal());
    const int jd = m.add_joint(JOINT_REVOLUTE, -1, n, Vec3::UnitX(), [Wp0](double t) { return Wp0 * t; });
    m.joints[jd].release = t_rel + 0.3 * dt;
    m.add_rotary_load(-1, n, Vec3::UnitX(), 0.0, C_DYNO);
    rdengine::Params P;
    P.nspool = 1;
    P.sp[0].mode = 2;
    P.sp[0].node = 0;
    P.sp[0].ratio = GEAR;
    P.sp[0].J = J_ROTOR;
    m.add_engine(data_file("tpe331qp5.gpe"), P, {n});
    m.engines[0].Wf = [](double) { return 0.9 * WF_DES; };
    m.engines[0].start = t_rel + 0.3 * dt;
    m.number();
    Vec y, yd;
    initial_state(m, {{n, Wp0}}, y, yd);
    GenAlpha ga(dt, 0.6);
    ga.newton.update = update;
    if (!ga.start(m, y, yd, 1.0)) throw std::runtime_error("start failed");
    ReleaseOut out;
    const int steps = int(std::lround(T / dt)), k_rel = int(std::lround(t_rel / dt));
    for (int s = 1; s <= steps; ++s) {
        if (!ga.step(m, y, yd, 1.0).converged) throw std::runtime_error("step did not converge");
        const double tau = ga.joint_alpha[jd][3];  // drive torque about x
        const double W = y[m.bodies[0].dof + 3] / Jp;
        if (s <= k_rel) {
            out.drive_err = std::max(out.drive_err, std::fabs(tau / (C_DYNO * Wp0 * Wp0) - 1.0));
            if (s == k_rel) {
                const rdengine::Output o = engine_output(m, y, yd, 0, m.time);
                out.status_before = o.gas_status;
                out.torque_before = o.T[0];
            }
        } else {
            out.drive_after = std::max(out.drive_after, std::fabs(tau) / (C_DYNO * Wp0 * Wp0));
            auto ref_at = [&](double t) {  // linear interpolation of the records
                const double q = t / ref.dt;
                const size_t k = std::min(size_t(q), ref.x.size() - 2);
                return ref.x[k][0] + (q - double(k)) * (ref.x[k + 1][0] - ref.x[k][0]);
            };
            out.speed_err0 = std::max(out.speed_err0, std::fabs(W - ref_at(m.time - t_rel)) / Wp0);
            const double es = std::fabs(W - ref_at(m.time - t_rel - (ga.af - 0.5) * dt)) / Wp0;
            if (s <= k_rel + 20) out.speed_err20 = std::max(out.speed_err20, es);
            else out.speed_err = std::max(out.speed_err, es);
        }
        if (s == steps) {
            out.speed_end = W;
            out.status_after = engine_output(m, y, yd, 0, m.time).gas_status;
        }
    }
    out.jacobians = ga.newton.jacobians;
    return out;
}

static void part_g() {
    std::printf("G  turning casing (%.1f rad/s), thrust, start and release, static solution\n", G_WP);
    // (g1) moment that holds the casing about z x a, relative to wp times the angular momentum about the spool axis
    const char* names[3] = {"hub alone", "geared spool", "internal spool"};
    double worst = 0.0;
    for (int frame = 0; frame < 2; ++frame)
        for (int mode = 0; mode < 3; ++mode) {
            const GyroOut o = gyro_run(mode, frame != 0);
            std::printf("   %-14s %s: holding moment / (wp H) from %.9f to %.9f\n", names[mode],
                        frame ? "turning frame " : "driven casing", o.lo, o.hi);
            worst = std::max(worst, std::max(std::fabs(o.lo - 1.0), std::fabs(o.hi - 1.0)));
        }
    std::printf("   reflected inertia alone would give %.3f for the geared spool, the spool momentum added to it "
                "%.3f\n",
                (G_JH + GEAR * GEAR * J_ROTOR) / (G_JH + GEAR * J_ROTOR),
                (G_JH + GEAR * GEAR * J_ROTOR + GEAR * J_ROTOR) / (G_JH + GEAR * J_ROTOR));
    check("gyroscopic moment of hub and spool on the casing within 1e-6 (six cases)", worst < 1e-6);
    // (g2) thrust on the turning casing
    {
        const GyroOut o = gyro_run(1, false, true);
        std::printf("   thrust %.3f N on the driven casing: largest difference of the joint force to -Fn t %.2e of Fn; "
                    "holding moment ratio from %.9f to %.9f\n", o.thrust, o.thrust_err, o.lo, o.hi);
        check("joint force equal to the net thrust of the gas path along the turning axis within 1e-8",
              o.thrust_err < 1e-8 && std::fabs(o.thrust) > 100.0);
    }
    // (g3) engine start and joint release
    {
        const double t_rel = 0.05, T = 0.3, dt = 1e-4, Wp0 = W100 / GEAR, Jp = J_PROP + GEAR * GEAR * J_ROTOR;
        GasPath gp(data_file("tpe331qp5.gpe"));
        const History ref = rk4([&](double, const std::vector<double>& x, std::vector<double>& f) {
            double Q;
            const double Om = GEAR * x[0];
            gp.torque(&Om, 0.9 * WF_DES, 0.0, nullptr, &Q);
            f[0] = (GEAR * Q - C_DYNO * x[0] * std::fabs(x[0])) / Jp;
        }, {Wp0}, T - t_rel, dt);
        const ReleaseOut a = release_run(Newton::EVERY_ITERATION, ref, t_rel, T, dt);
        const ReleaseOut b = release_run(Newton::AS_NEEDED, ref, t_rel, T, dt);
        std::printf("   before the release: drive torque within %.2e of the dynamometer torque, engine status %d, "
                    "torque %.1f\n", a.drive_err, a.status_before, a.torque_before);
        std::printf("   after: drive torque %.2e of the dynamometer torque, engine status %d; hub speed at %.1f s "
                    "%.6f rad/s (start %.6f); largest difference to the reference %.2e of the start speed with the "
                    "release at the start of its step; with the release (alpha_f - 1/2) dt later %.2e in the first 20 "
                    "steps and %.2e after\n",
                    a.drive_after, a.status_after, T, a.speed_end, Wp0, a.speed_err0, a.speed_err20, a.speed_err);
        std::printf("   Jacobian reuse: %ld Jacobians (Newton's method %ld), speed at the end differs by %.2e, "
                    "largest difference to the reference %.2e\n", b.jacobians, a.jacobians,
                    std::fabs(b.speed_end - a.speed_end) / Wp0, b.speed_err);
        check("drive torque equal to the load before the release (1e-7) and zero after it (1e-12)",
              a.drive_err < 1e-7 && a.drive_after < 1e-12 && b.drive_err < 1e-7 && b.drive_after < 1e-12);
        check("engine without torque before its start (status -1), running after it (status 0)",
              a.status_before == -1 && a.torque_before == 0.0 && a.status_after == 0);
        check("hub speed from 20 steps after the release within 1e-10 of the reference, also with Jacobian reuse",
              a.speed_err < 1e-10 && b.speed_err < 1e-10 && std::fabs(ref.x.back()[0] - Wp0) > 1e-4 * Wp0);
    }
    // (g4) static solution: a node on a spring under a dead load, an engine with an internal spool and a governor
    {
        Model m;
        const int n = m.add_node(Vec3::Zero());
        m.add_rigid_body(n, 2.0, Vec3::Zero(), Vec3(0.3, 0.2, 0.25).asDiagonal());
        Mat6 K = Mat6::Zero(), Cd = Mat6::Zero();
        K.diagonal() << 1e4, 2e4, 3e4, 50.0, 60.0, 70.0;
        m.add_spring(-1, n, K, Cd);
        m.nodes[n].load << 10.0, 0.0, -30.0, 0.0, 0.0, 0.0;
        rdengine::Params P;
        P.nspool = 1;
        P.sp[0].mode = 1;
        P.sp[0].J = J_ROTOR;
        P.sp[0].omega0 = 0.9 * W100;
        m.add_engine(data_file("tpe331qp5.gpe"), P, {});
        m.engines[0].Wf = [](double) { return WF_DES; };
        rdgovernor::Params gv = g1_params();
        m.add_governor(gv, {n}, [](double) { return 100.0; });
        m.number();
        Vec y = Vec::Zero(m.ndof);
        m.init_element_states(y);
        const Vec y0 = y;
        Newton nw;
        const NewtonResult r = nw.solve_static(m, y, 1.0);
        const GovernorElem& g = m.governors[0];
        double held = std::fabs(y[m.engines[0].dof] - y0[m.engines[0].dof]);
        for (int j = 0; j < g.core.P.ndof; ++j) held = std::max(held, std::fabs(y[g.dof + j] - y0[g.dof + j]));
        const Node& nd = m.nodes[n];
        const double eu = std::max(std::fabs(y[nd.dof] - 1e-3), std::fabs(y[nd.dof + 2] + 1e-3));
        std::printf("   static solution: %s in %d iterations, displacements within %.2e m of F / k, largest change of "
                    "the engine and governor states %.1e\n", r.converged ? "converged" : "NOT converged", r.iters, eu,
                    held);
        check("static solution with an engine and a governor: converged, their states unchanged",
              r.converged && held == 0.0 && eu < 1e-12 && !m.hold_states);
    }
}

// argument: the parts to run, e.g. "EF" (default all)
int main(int argc, char** argv) {
    rd::start_process();
    std::setvbuf(stdout, nullptr, _IONBF, 0);
    const std::string parts = argc > 1 ? argv[1] : "ABCDEFG";
    const auto t0 = std::chrono::steady_clock::now();
    void (*const fn[7])() = {part_a, part_b, part_c, part_d, part_e, part_f, part_g};
    for (int i = 0; i < 7; ++i)
        if (parts.find(char('A' + i)) != std::string::npos) fn[i]();
    const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::printf("%s (%.1f s)\n", all_ok ? "ALL CHECKS PASSED" : "SOME CHECKS FAILED", secs);
    return all_ok ? 0 : 1;
}
