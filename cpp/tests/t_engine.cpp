// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026 RotorDyn Studio contributors
//
// t_engine.cpp - engine models with maps of the efficiency form (gas/engine_model.hpp, deck/engine.hpp).
//
// The engine of the checks is a synthetic two-spool turboshaft (gas generator and free power turbine) whose maps are
// analytic functions. It describes no existing engine.
//   A  component relations: at unknowns that are not matched, the stations of the gas-path library against the
//      relations of the efficiency form evaluated here with an own interpolation of the tables;
//   B  torque form: the compressor and the power turbine with maps converted here to the torque form at the inlet
//      state of the evaluation give the same stations at points of the tables;
//   C  engine file: the text of the model read from memory and read from a file gives identical results;
//   D  steady states: the speed of the free spool against a bisection on the speed, other starts, two free spools;
//   E  limits: the fuel flow at the first limit for every kind of limit, and the cases without a limit point;
//   F  deck: engine model blocks, scale factors, the result files of the two engine analyses, the engine element with
//      an engine model against the same element with the written engine file, and input errors;
//   G  engine files: an engine whose turbine is moved to a second spool against the engine with one spool, bled air
//      that returns downstream, a bleed against the corrected speed, errors of the file, and the state before a
//      turbine at whose inlet cooling air returns.
//
//   t_engine [result folder]     (default build/t_engine)
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <functional>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "core/process.hpp"
#include "deck/builder.hpp"
#include "deck/engine.hpp"
#include "deck/run.hpp"
#include "gas/engine_model.hpp"

using namespace rd;
using gas::ComponentSpec;

static bool all_ok = true;
static std::string g_out = "build/t_engine";
static const double RPM = 30.0 / 3.14159265358979323846;  // rad/s -> rpm

static void check(const std::string& what, bool ok) {
    std::printf("  %-98s %s\n", what.c_str(), ok ? "OK" : "FAIL");
    all_ok = all_ok && ok;
}
static void below(const std::string& what, double v, double lim) {
    char b[200];
    std::snprintf(b, sizeof b, "%s: %.2e (limit %.0e)", what.c_str(), v, lim);
    check(b, v < lim);  // false for a value that is not a number
}
static double rel(double a, double b) {
    const double s = std::max(std::fabs(a), std::fabs(b));
    return s > 0.0 ? std::fabs(a - b) / s : 0.0;
}
static std::string num(double v) {
    char b[40];
    std::snprintf(b, sizeof b, "%.17g", v);
    return b;
}

// ------------------------------------------------------------------------------------------------- synthetic engine
// components in flow order
enum { INL, CMP, BRN, GGT, ITD, PT, NOZ };

static ComponentSpec turbine(const char* name, int spool, const std::vector<double>& speeds, int np, double er_lo,
                             double er_span, double er_exp, double wt, double kw, double w0, double eta0,
                             double er0) {
    ComponentSpec c;
    c.name = name;
    c.type = ComponentSpec::TURBINE;
    c.spool = spool;
    c.speeds = speeds;
    for (int k = 0; k < np; ++k) c.er.push_back(er_lo + er_span * std::pow(double(k) / (np - 1), er_exp));
    for (double s : speeds) {
        std::vector<double> w, e;
        for (double r : c.er) {
            // flow of a nozzle below its critical pressure ratio; efficiency against the blade-speed ratio
            w.push_back(wt * (1.0 + kw * (1.0 - s / w0)) * std::sqrt(1.0 - std::pow(r, -2.2)));
            const double u = (s / w0) / std::sqrt((1.0 - std::pow(r, -0.25)) / (1.0 - std::pow(er0, -0.25)));
            e.push_back(eta0 / (1.0 + 0.6 * (u - 1.0) * (u - 1.0)));
        }
        c.flow.push_back(w);
        c.eta.push_back(e);
    }
    return c;
}

static gas::EngineModel synth_model(double pt_offtake = 0.0) {
    gas::EngineModel em;
    em.name = "SYNTH";
    gas::SpoolSpec gg, pt;
    gg.name = "GG";
    gg.speed_ref = 4000.0;
    gg.inertia = 0.05;
    pt.name = "PT";
    pt.speed_ref = 2000.0;
    pt.inertia = 0.08;
    pt.offtake_torque = pt_offtake;
    em.spools = {gg, pt};
    ComponentSpec inl, cmp, brn, itd, noz;
    inl.name = "INL";
    inl.type = ComponentSpec::INLET;
    inl.ram_recovery = 0.99;
    cmp.name = "CMP";
    cmp.type = ComponentSpec::COMPRESSOR;
    cmp.spool = 0;
    for (double n : {0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1}) {
        std::vector<double> w, p, e;
        for (int k = 0; k < 9; ++k) {
            const double t = k / 8.0;
            w.push_back(4.2 * std::pow(n, 1.6) * (0.86 + 0.20 * t - 0.06 * t * t));
            p.push_back(1.0 + 7.4 * std::pow(n, 2.4) * (1.14 - 0.10 * t - 0.30 * t * t));
            e.push_back(0.83 * (1.0 - 0.35 * (t - 0.45) * (t - 0.45) - 0.25 * (n - 0.95) * (n - 0.95)));
        }
        cmp.speeds.push_back(4000.0 * n);
        cmp.flow.push_back(w);
        cmp.pr.push_back(p);
        cmp.eta.push_back(e);
    }
    brn.name = "BRN";
    brn.type = ComponentSpec::BURNER;
    brn.loss = 0.04;
    brn.efficiency = 0.99;
    brn.heating_value = 43.0e6;
    itd.name = "ITD";
    itd.type = ComponentSpec::DUCT;
    itd.loss = 0.01;
    noz.name = "NOZ";
    noz.type = ComponentSpec::NOZZLE;
    noz.area = 0.0504;
    noz.cd = 0.98;
    noz.cv = 0.99;
    em.comps = {inl, cmp, brn,
                turbine("GGT", 0, {900.0, 1200.0, 1500.0, 1800.0, 2100.0, 2400.0}, 13, 1.4, 3.6, 1.3, 1.192, 0.02,
                        1900.0, 0.87, 2.8),
                itd,
                turbine("PT", 1, {400.0, 600.0, 800.0, 1000.0, 1200.0, 1400.0}, 11, 1.2, 2.8, 1.2, 3.007, 0.015,
                        1050.0, 0.88, 2.6),
                noz};
    return em;
}

// linear interpolation of the table t over the axes xs (lines) and ys (points), inside the table
static double interp2(const std::vector<double>& xs, const std::vector<double>& ys,
                      const std::vector<std::vector<double>>& t, double x, double y) {
    size_t i = 0, k = 0;
    while (i + 2 < xs.size() && x > xs[i + 1]) ++i;
    while (k + 2 < ys.size() && y > ys[k + 1]) ++k;
    const double a = (x - xs[i]) / (xs[i + 1] - xs[i]), b = (y - ys[k]) / (ys[k + 1] - ys[k]);
    return (1.0 - a) * ((1.0 - b) * t[i][k] + b * t[i][k + 1]) + a * ((1.0 - b) * t[i + 1][k] + b * t[i + 1][k + 1]);
}
static std::vector<double> point_axis(size_t n) {
    std::vector<double> b;
    for (size_t k = 0; k < n; ++k) b.push_back(double(k) / double(n - 1));
    return b;
}
// line parameter of point k of a turbine map (as written to the engine file)
static double turbine_beta(const ComponentSpec& c, size_t k) {
    return k == 0 ? 0.0 : k + 1 == c.er.size() ? 1.0 : (c.er[k] - c.er[0]) / (c.er.back() - c.er[0]);
}
// enthalpy after an isentropic change of the total pressure by the ratio pr from the total temperature tt
static double h_isentropic(double tt, double pr, double fa) {
    return gp_h(gp_t_from_phi(gp_phi(tt, fa) + GP_GAS_CONSTANT * std::log(pr), fa, tt), fa);
}

// turbine by the relations of the efficiency form: expansion ratio, map values, exit enthalpy, flow of the map
struct TurbineHand {
    double er, wc, eta, h_in, h_out, w_map;
};
static TurbineHand turbine_hand(const ComponentSpec& c, double omega, double tt, double pt, double fa, double beta) {
    TurbineHand t;
    const double th = tt / 288.15, de = pt / 101325.0;
    t.er = c.er.front() + beta * (c.er.back() - c.er.front());
    t.wc = interp2(c.speeds, c.er, c.flow, omega / std::sqrt(th), t.er);
    t.eta = interp2(c.speeds, c.er, c.eta, omega / std::sqrt(th), t.er);
    t.h_in = gp_h(tt, fa);
    t.h_out = t.h_in + t.eta * (h_isentropic(tt, 1.0 / t.er, fa) - t.h_in);
    t.w_map = t.wc * de / std::sqrt(th);
    return t;
}

// ------------------------------------------------------------------------------------------------- A relations
static void part_a(const gas::EngineModel& em, const gas::EnginePtr& e) {
    std::printf("A  component relations of the efficiency form at unknowns that are not matched\n");
    const ComponentSpec &cmp = em.comps[CMP], &brn = em.comps[BRN], &ggt = em.comps[GGT], &itd = em.comps[ITD],
                        &pt = em.comps[PT];
    double worst = 0.0, worst_r = 0.0;
    bool ok = true;
    for (int cas = 0; cas < 2; ++cas) {
        gp_input in;
        gp_input_init(&in);
        const double om[2] = {cas ? 3350.0 : 3700.0, cas ? 2150.0 : 1900.0};
        const double x[3] = {cas ? 0.71 : 0.37, cas ? 0.33 : 0.52, cas ? 0.47 : 0.61};
        in.N[0] = om[0] * RPM;
        in.N[1] = om[1] * RPM;
        in.Wf = cas ? 0.031 : 0.06;
        in.alt = cas ? 6000.0 : 0.0;
        in.mach = cas ? 0.35 : 0.0;
        double r[GP_MAXX];
        gp_result g;
        ok = ok && gp_eval(e.get(), &in, x, r, &g) == 0;
        auto acc = [&](double a, double b) { worst = std::max(worst, rel(a, b)); };
        // compressor: the first map component sets the air flow
        const double th = g.Tt2 / 288.15, de = g.Pt2 / 101325.0, nc = om[0] / std::sqrt(th);
        const std::vector<double> bc = point_axis(cmp.flow[0].size());
        const double wc = interp2(cmp.speeds, bc, cmp.flow, nc, x[0]), prc = interp2(cmp.speeds, bc, cmp.pr, nc, x[0]);
        const double etac = interp2(cmp.speeds, bc, cmp.eta, nc, x[0]), W2 = wc * de / std::sqrt(th);
        const double h2 = gp_h(g.Tt2, 0.0), h3 = h2 + (h_isentropic(g.Tt2, prc, 0.0) - h2) / etac;
        const gp_station& s1 = g.st[CMP];
        acc(s1.Wc, wc);
        acc(s1.PR, prc);
        acc(s1.Nc, nc * RPM);
        acc(s1.W, W2);
        acc(s1.Pt, prc * g.Pt2);
        acc(gp_h(s1.Tt, 0.0), h3);
        acc(s1.Q, W2 * (h3 - h2) / om[0]);
        // burner: heating value at the reference temperature
        const double W4 = W2 + in.Wf, fa = in.Wf / W2;
        const double h4 = (W2 * (h3 - gp_h(brn.t_ref, 0.0)) + in.Wf * brn.efficiency * brn.heating_value) / W4 +
                          gp_h(brn.t_ref, fa);
        const gp_station& s2 = g.st[BRN];
        acc(s2.W, W4);
        acc(s2.fuel_air, fa);
        acc(s2.Pt, s1.Pt * (1.0 - brn.loss));
        acc(gp_h(s2.Tt, fa), h4);
        // turbines: work from the isentropic enthalpy drop and the efficiency, with the flow through the component
        const TurbineHand tg = turbine_hand(ggt, om[0], s2.Tt, s2.Pt, fa, x[1]);
        const gp_station& s3 = g.st[GGT];
        acc(s3.Wc, tg.wc);
        acc(s3.PR, 1.0 / tg.er);
        acc(s3.Pt, s2.Pt / tg.er);
        acc(gp_h(s3.Tt, fa), tg.h_out);
        acc(s3.Q, W4 * (tg.h_out - tg.h_in) / om[0]);
        worst_r = std::max(worst_r, std::fabs(r[0] - (tg.w_map / W4 - 1.0)));
        const gp_station& s4 = g.st[ITD];
        acc(s4.Pt, s3.Pt * (1.0 - itd.loss));
        acc(s4.Tt, s3.Tt);
        const TurbineHand tp = turbine_hand(pt, om[1], s4.Tt, s4.Pt, fa, x[2]);
        const gp_station& s5 = g.st[PT];
        acc(s5.Wc, tp.wc);
        acc(s5.PR, 1.0 / tp.er);
        acc(s5.Pt, s4.Pt / tp.er);
        acc(gp_h(s5.Tt, fa), tp.h_out);
        acc(s5.Q, W4 * (tp.h_out - tp.h_in) / om[1]);
        worst_r = std::max(worst_r, std::fabs(r[1] - (tp.w_map / W4 - 1.0)));
        // spools, and the efficiency recovered from the stations
        acc(g.Qnet[0], -(s1.Q + s3.Q));
        acc(g.Qnet[1], -s5.Q);
        acc(gas::isentropic_efficiency(GP_COMPRESSOR, g.Tt2, s1.Tt, prc, 0.0), etac);
        acc(gas::isentropic_efficiency(GP_TURBINE, s2.Tt, s3.Tt, 1.0 / tg.er, fa), tg.eta);
        acc(gas::isentropic_efficiency(GP_TURBINE, s4.Tt, s5.Tt, 1.0 / tp.er, fa), tp.eta);
        ok = ok && s1.Q > 0.0 && s3.Q < 0.0 && s5.Q < 0.0 && fa > 0.0;
    }
    check("two flight conditions evaluated; the compressor takes torque and the turbines deliver torque", ok);
    below("stations, torques and efficiencies against the relations, largest relative difference", worst, 1e-11);
    below("flow residuals of the turbines against flow of the map over flow through the turbine - 1", worst_r, 1e-12);
}

// ------------------------------------------------------------------------------------------------- B torque form
static std::string rows_text(const char* key, const std::vector<std::vector<double>>& t) {
    std::string s = std::string("  ") + key + "\n";
    for (const std::vector<double>& r : t) {
        s += "   ";
        for (double v : r) s += " " + num(v);
        s += "\n";
    }
    return s;
}
// engine file text with the table 'from' of component comp replaced by the table 'to' (up to the next table 'next')
static std::string replace_table(const std::string& text, const std::string& comp, const std::string& from,
                                 const std::string& next, const char* to, const std::vector<std::vector<double>>& t) {
    const size_t c = text.find("component " + comp + " ");
    const size_t a = text.find("  " + from + "\n", c), b = text.find("  " + next, a + 1);
    if (c == std::string::npos || a == std::string::npos || b == std::string::npos)
        throw std::runtime_error("replace_table: table not found");
    return text.substr(0, a) + rows_text(to, t) + text.substr(b);
}

static void part_b(const gas::EngineModel& em, const gas::EnginePtr& e) {
    std::printf("B  maps converted to the torque form at the inlet state of the evaluation\n");
    const ComponentSpec &cmp = em.comps[CMP], &pt = em.comps[PT];
    const std::string text = em.file_text();
    // compressor at sea level static: inlet at 288.15 K and 101,325 Pa, so corrected and physical values agree.
    // Corrected torque = corrected flow x enthalpy rise / corrected speed
    std::vector<std::vector<double>> tq(cmp.speeds.size());
    const double h2 = gp_h(288.15, 0.0);
    for (size_t i = 0; i < cmp.speeds.size(); ++i)
        for (size_t k = 0; k < cmp.flow[i].size(); ++k)
            tq[i].push_back(cmp.flow[i][k] * (h_isentropic(288.15, cmp.pr[i][k], 0.0) - h2) / cmp.eta[i][k] /
                            cmp.speeds[i]);
    const gas::EnginePtr ec = gas::load_engine_text(replace_table(text, "CMP", "eta", "endmap", "Tq", tq), "torque");
    double worst = 0.0;
    bool ok = true;
    gp_input in;
    gp_input_init(&in);
    in.Wf = 0.06;
    in.N[1] = 1900.0 * RPM;
    for (size_t i : {size_t(2), size_t(5)})
        for (size_t k : {size_t(1), size_t(4), size_t(7)}) {
            in.N[0] = cmp.speeds[i] * RPM;
            const double x[3] = {double(k) / 8.0, 0.45, 0.55};
            double r1[GP_MAXX], r2[GP_MAXX];
            gp_result g1, g2;
            ok = ok && gp_eval(e.get(), &in, x, r1, &g1) == 0 && gp_eval(ec.get(), &in, x, r2, &g2) == 0;
            ok = ok && g1.Tt2 == 288.15 && g1.Pt2 == 101325.0;
            for (int c = 0; c < gp_ncomp(e.get()); ++c) {
                worst = std::max(worst, rel(g1.st[c].Tt, g2.st[c].Tt));
                worst = std::max(worst, rel(g1.st[c].Pt, g2.st[c].Pt));
                worst = std::max(worst, rel(g1.st[c].W, g2.st[c].W));
                worst = std::max(worst, rel(g1.st[c].Q, g2.st[c].Q));
            }
            for (int j = 0; j < 3; ++j) worst = std::max(worst, std::fabs(r1[j] - r2[j]));
            for (int s = 0; s < 2; ++s) worst = std::max(worst, rel(g1.Qnet[s], g2.Qnet[s]));
            worst = std::max(worst, rel(g1.Fn, g2.Fn));
        }
    check("compressor: six points of the table evaluated in both forms at the reference inlet state", ok);
    below("compressor in the torque form: stations, residuals, spool torques and thrust, largest difference", worst,
          1e-12);
    // power turbine: its inlet state does not depend on its own speed and line parameter, so the map is converted at
    // the inlet state of the evaluation and the speed is set on a line of the map
    in.N[0] = 3700.0 * RPM;
    const double x0[3] = {0.37, 0.52, 0.5};
    double r0[GP_MAXX];
    gp_result g0;
    ok = gp_eval(e.get(), &in, x0, r0, &g0) == 0;
    const double tt = g0.st[ITD].Tt, fa = g0.st[ITD].fuel_air, th = tt / 288.15, h1 = gp_h(tt, fa);
    std::vector<std::vector<double>> tqp(pt.speeds.size()), prp(pt.speeds.size());
    for (size_t i = 0; i < pt.speeds.size(); ++i)
        for (size_t k = 0; k < pt.er.size(); ++k) {
            tqp[i].push_back(pt.flow[i][k] * pt.eta[i][k] * (h_isentropic(tt, 1.0 / pt.er[k], fa) - h1) /
                             (pt.speeds[i] * th));
            prp[i].push_back(1.0 / pt.er[k]);
        }
    const gas::EnginePtr ep = gas::load_engine_text(
        replace_table(replace_table(text, "PT", "eta", "endmap", "Tq", tqp), "PT", "ER", "Tq", "PR", prp), "torque");
    worst = 0.0;
    double worst_up = 0.0;
    for (size_t i : {size_t(1), size_t(4)})
        for (size_t k : {size_t(2), size_t(5), size_t(8)}) {
            in.N[1] = pt.speeds[i] * std::sqrt(th) * RPM;
            const double x[3] = {x0[0], x0[1], turbine_beta(pt, k)};
            double r1[GP_MAXX], r2[GP_MAXX];
            gp_result g1, g2;
            ok = ok && gp_eval(e.get(), &in, x, r1, &g1) == 0 && gp_eval(ep.get(), &in, x, r2, &g2) == 0;
            for (int c = 0; c < PT; ++c) worst_up = std::max(worst_up, rel(g1.st[c].Tt, g2.st[c].Tt));
            // torque form: torque of the map flow; efficiency form: torque of the flow through the turbine
            worst = std::max(worst, rel(g2.st[PT].Q, g1.st[PT].Q * (1.0 + r1[1])));
            worst = std::max(worst, rel(gp_h(g2.st[PT].Tt, fa) - h1, (gp_h(g1.st[PT].Tt, fa) - h1) * (1.0 + r1[1])));
            worst = std::max(worst, rel(g1.st[PT].Pt, g2.st[PT].Pt));
            worst = std::max(worst, std::fabs(r1[1] - r2[1]));
            ok = ok && std::fabs(r1[1]) > 1e-3;  // the flows differ, so the two torques are told apart
        }
    check("power turbine: six points of the table evaluated in both forms, with unequal flows", ok);
    below("power turbine: stations ahead of it, largest relative difference", worst_up, 1e-15);
    below("power turbine in the torque form: torque and enthalpy drop x flow ratio, pressure, residual", worst, 1e-11);
}

// ------------------------------------------------------------------------------------------------- C engine file
static bool same_result(const gp_result& a, const gp_result& b, int ncomp) {
    bool same = a.status == b.status && a.W == b.W && a.Fn == b.Fn && a.Fg == b.Fg && a.far4 == b.far4;
    for (int i = 0; i < a.nx; ++i) same = same && a.x[i] == b.x[i];
    for (int s = 0; s < a.nspool; ++s) same = same && a.Qnet[s] == b.Qnet[s] && a.Pnet[s] == b.Pnet[s];
    for (int c = 0; c < ncomp; ++c)
        same = same && a.st[c].W == b.st[c].W && a.st[c].Pt == b.st[c].Pt && a.st[c].Tt == b.st[c].Tt &&
               a.st[c].Q == b.st[c].Q && a.st[c].beta == b.st[c].beta && a.st[c].Wc == b.st[c].Wc;
    return same;
}

static void part_c(const gas::EngineModel& em, const gas::EnginePtr& e) {
    std::printf("C  engine file text\n");
    const std::string text = em.file_text(), path = g_out + "/synth.gpe";
    {
        std::ofstream f(path, std::ios::binary);
        f << text;
    }
    const gas::EnginePtr ef = gas::load_engine_file(path);
    bool same = true, solved = true;
    for (int cas = 0; cas < 3; ++cas) {
        gp_input in;
        gp_input_init(&in);
        in.N[0] = (cas == 1 ? 3300.0 : 3900.0) * RPM;
        in.N[1] = 2000.0 * RPM;
        in.Wf = cas == 1 ? 0.02 : 0.07;
        in.alt = cas == 2 ? 0.0 : 5000.0 * cas;
        in.mach = 0.2 * cas;
        gp_result a, b;
        gp_solve(e.get(), &in, nullptr, &a);
        gp_solve(ef.get(), &in, nullptr, &b);
        solved = solved && a.status == 0;
        same = same && same_result(a, b, gp_ncomp(e.get()));
    }
    check("matched points at three conditions found", solved);
    check("engine read from the text and from the file: identical results", same);
    // the checks of the model
    auto rejected = [](std::function<void(gas::EngineModel&)> change) {
        gas::EngineModel m = synth_model();
        change(m);
        try {
            m.file_text();
        } catch (const std::exception&) {
            return true;
        }
        return false;
    };
    check("model checks: decreasing speed lines, unequal point numbers, efficiency above one, unordered expansion "
          "ratios",
          rejected([](gas::EngineModel& m) { std::swap(m.comps[CMP].speeds[1], m.comps[CMP].speeds[2]); }) &&
              rejected([](gas::EngineModel& m) { m.comps[CMP].flow[3].pop_back(); }) &&
              rejected([](gas::EngineModel& m) { m.comps[GGT].eta[2][4] = 1.01; }) &&
              rejected([](gas::EngineModel& m) { m.comps[PT].er[3] = m.comps[PT].er[2]; }) &&
              !rejected([](gas::EngineModel&) {}));
    // an engine file with a table in neither form
    bool refused = false;
    try {
        std::string t = text;
        const size_t a = t.find("  eta\n", t.find("component PT "));
        t.replace(a, 6, "  ETA\n");
        gas::load_engine_text(t, "text");
    } catch (const std::exception&) {
        refused = true;
    }
    check("engine file with an unknown table name refused", refused);
}

// ------------------------------------------------------------------------------------------------- D steady states
// largest net torque of a free spool over half the sum of the magnitudes of its component torques
static double balance_error(const gp_engine* e, const gp_result& g, const std::vector<int>& free_spools) {
    double err = 0.0;
    for (int k : free_spools) {
        double q = std::fabs(g.Qoff[k]);
        for (int c = 0; c < gp_ncomp(e); ++c)
            if (gp_comp_spool(e, c) == k) q += std::fabs(g.st[c].Q);
        err = std::max(err, std::fabs(g.Qnet[k]) / (0.5 * q));
    }
    return err;
}

static void part_d(const gas::EnginePtr& e) {
    std::printf("D  steady states\n");
    const gas::Flight f0;
    const gas::SteadySolver sol(e, {3600.0, 2000.0}, {true, false});
    const gas::SteadyState s = sol.solve(f0, 0.0755);
    check("gas generator free, power turbine at 2,000 rad/s: steady state found in at most 8 iterations",
          s.status == 0 && s.iterations >= 1 && s.iterations <= 8);
    below("net torque of the gas generator over half the sum of its component torques",
          balance_error(e.get(), s.gas, {0}),
          1e-11);
    // bisection on the speed with matched gas paths (no tangent)
    gp_input in;
    gp_input_init(&in);
    in.Wf = 0.0755;
    in.N[1] = 2000.0 * RPM;
    auto qnet = [&](double om) {
        gp_result g;
        in.N[0] = om * RPM;
        gp_solve(e.get(), &in, s.gas.x, &g);
        return g.status == 0 ? g.Qnet[0] : std::nan("");
    };
    double a = 0.97 * s.omega[0], b = 1.03 * s.omega[0];
    const bool falling = qnet(a) > 0.0 && qnet(b) < 0.0;
    for (int it = 0; it < 60; ++it) {
        const double c = 0.5 * (a + b);
        (qnet(c) > 0.0 ? a : b) = c;
    }
    check("the net torque falls with the speed about the steady state (stable balance)", falling);
    below("speed of the gas generator against the bisection, relative difference", rel(s.omega[0], 0.5 * (a + b)),
          1e-11);
    // other starts
    const gas::SteadyState low = sol.solve(f0, 0.03), warm = sol.solve(f0, 0.0755, &low);
    const gas::SteadySolver far_start(e, {3000.0, 2000.0}, {true, false});
    const gas::SteadyState cold = far_start.solve(f0, 0.0755);
    check("part power state found, and the state from it and from a start at 76 % speed", low.status == 0 &&
          warm.status == 0 && cold.status == 0 && low.omega[0] < 0.8 * s.omega[0]);
    below("speed from the part power state and from the start at 76 % speed, relative difference",
          std::max(rel(warm.omega[0], s.omega[0]), rel(cold.omega[0], s.omega[0])), 1e-11);
    // a first speed at which this fuel flow has no matched gas path
    const gas::SteadySolver no_path(e, {2600.0, 2000.0}, {true, false});
    check("start at 65 % speed, where the gas path has no matched state at this fuel flow: reported as such",
          no_path.solve(f0, 0.0755).status == 2);
    // no free spool: the matched gas path
    const gas::SteadySolver fixed(e, {3900.0, 2000.0}, {false, false});
    const gas::SteadyState sf = fixed.solve(f0, 0.07);
    gp_result g;
    in.Wf = 0.07;
    in.N[0] = 3900.0 * RPM;
    gp_solve(e.get(), &in, nullptr, &g);
    check("both speeds given: the matched gas path without iterations on the speeds",
          sf.status == 0 && sf.iterations == 0 && same_result(sf.gas, g, gp_ncomp(e.get())));
    // two free spools: the power turbine against a constant torque
    const gas::EnginePtr eo = gas::load_engine_text(synth_model(400.0).file_text(), "text");
    const gas::SteadySolver both(eo, {3600.0, 1500.0}, {true, true});
    const gas::SteadyState s2 = both.solve(f0, 0.0755);
    check("both spools free, 400 N m taken from the power turbine: steady state found in at most 10 iterations",
          s2.status == 0 && s2.iterations >= 1 && s2.iterations <= 10);
    below("net torques of both spools over half the sums of their component torques",
          s2.status == 0 ? balance_error(eo.get(), s2.gas, {0, 1}) : 1.0, 1e-11);
    below("torque of the power turbine against the torque taken off, relative difference",
          rel(-s2.gas.st[PT].Q, 400.0), 1e-11);
    const gas::SteadySolver one(eo, {3600.0, s2.omega[1]}, {true, false});
    const gas::SteadyState s1 = one.solve(f0, 0.0755);
    below("speed of the gas generator with the power turbine held at the speed found, relative difference",
          rel(s1.omega[0], s2.omega[0]), 1e-11);
    // not converged within the allowed iterations
    gas::SteadySolver few(e, {3000.0, 2000.0}, {true, false});
    few.maxit = 1;
    check("one iteration allowed from the start at 76 % speed: reported as not converged",
          few.solve(f0, 0.0755).status == 1);
}

// ------------------------------------------------------------------------------------------------- E limits
static void part_e(const gas::EnginePtr& e) {
    std::printf("E  fuel flow at the first limit\n");
    using gas::Limit;
    const gas::SteadySolver sol(e, {3600.0, 2000.0}, {true, false});
    auto limit = [](Limit::Kind kind, int index, double value) {
        Limit l;
        l.kind = kind;
        l.index = index;
        l.value = value;
        return l;
    };
    const gas::Flight f0;
    gas::Flight f1;
    f1.alt = 11000.0;
    f1.mach = 0.5;
    const std::vector<Limit> lims{limit(Limit::TEMPERATURE, BRN, 1250.0), limit(Limit::SPEED, 0, 4000.0),
                                  limit(Limit::CORRECTED_SPEED, CMP, 4200.0)};
    // the other quantities stay below their limits at the limit point
    auto others_below = [&](const gas::LimitedState& ls) {
        bool ok = true;
        for (size_t i = 0; i < lims.size(); ++i)
            if (int(i) != ls.active) ok = ok && sol.quantity(lims[i], ls.state) < lims[i].value;
        return ok;
    };
    const gas::LimitedState a = sol.limited(f0, lims, 0.02, 0.10);
    check("sea level static: the burner exit temperature is the first limit, the other two are not reached",
          a.status == 0 && a.active == 0 && others_below(a));
    below("burner exit temperature against its limit, relative difference", rel(a.state.gas.st[BRN].Tt, 1250.0), 1e-12);
    double P0, T0;
    gp_isa(f1.alt, 0.0, &P0, &T0);
    const double sc = P0 / 101325.0 * std::pow(1.05, 3.5) * std::sqrt(T0 / 288.15 * 1.05);
    const gas::LimitedState b = sol.limited(f1, lims, 0.02 * sc, 0.10 * sc);
    check("11,000 m, Mach number 0.5: the corrected speed of the compressor is the first limit",
          b.status == 0 && b.active == 2 && others_below(b));
    below("corrected speed of the compressor against its limit, relative difference",
          rel(b.state.gas.st[CMP].Nc / RPM, 4200.0), 1e-12);
    const gas::LimitedState c = sol.limited(f0, lims, 0.02, 0.10, 5);
    below("fuel flow at the limit with 5 and with 16 scan steps, relative difference",
          rel(a.state.fuel_flow, c.state.fuel_flow), 1e-10);
    // the remaining kinds, one at a time
    const gas::LimitedState p = sol.limited(f0, {limit(Limit::POWER, 1, 600.0e3)}, 0.02, 0.10);
    const gas::LimitedState q = sol.limited(f0, {limit(Limit::TORQUE, 1, 350.0)}, 0.02, 0.10);
    const gas::LimitedState pr = sol.limited(f0, {limit(Limit::PRESSURE, CMP, 7.0e5)}, 0.02, 0.10);
    const gas::LimitedState sp = sol.limited(f0, {limit(Limit::SPEED, 0, 3800.0)}, 0.02, 0.10);
    check("limits of power, torque, pressure and speed: limit points found",
          p.status == 0 && q.status == 0 && pr.status == 0 && sp.status == 0);
    below("power, torque, pressure and speed against their limits, largest relative difference",
          std::max(std::max(rel(p.state.gas.Pnet[1], 600.0e3), rel(q.state.gas.Qnet[1], 350.0)),
                   std::max(rel(pr.state.gas.st[CMP].Pt, 7.0e5), rel(sp.state.omega[0], 3800.0))),
          1e-12);
    check("power = torque x speed of the power turbine at the limit points",
          rel(p.state.gas.Pnet[1], p.state.gas.Qnet[1] * 2000.0) < 1e-14 &&
              rel(q.state.gas.Pnet[1], 350.0 * 2000.0) < 1e-12);
    // no limit point
    const gas::LimitedState over = sol.limited(f0, lims, 0.09, 0.10);
    const gas::LimitedState none = sol.limited(f0, {limit(Limit::TEMPERATURE, BRN, 2500.0)}, 0.02, 0.08);
    check("limit exceeded at the lowest fuel flow (status 3) and no limit up to the highest fuel flow (status 5)",
          over.status == 3 && over.active == 0 && none.status == 5 && rel(none.state.fuel_flow, 0.08) < 1e-15);
}

// ------------------------------------------------------------------------------------------------- F deck
static std::string list(const std::vector<double>& v, std::function<double(double)> f = nullptr) {
    std::string s;
    for (size_t i = 0; i < v.size(); ++i) s += (i ? ", " : "") + num(f ? f(v[i]) : v[i]);
    return s;
}

// engine model blocks; scaled: speeds in rpm, flows in lb/s, pressure ratios and efficiencies with scale factors
static std::string model_blocks(const gas::EngineModel& em, bool scaled) {
    const double LB = 0.45359237;
    std::string s = "@ENGINE_MODEL_DEFINITION {\n  @ENGINE_MODEL_NAME {" + em.name + "} {\n";
    for (const gas::SpoolSpec& sp : em.spools)
        s += "    @SPOOL_NAME {" + sp.name + "} { @REFERENCE_SPEED {" + num(sp.speed_ref) + "} @INERTIA {" +
             num(sp.inertia) + "} @OFFTAKE_TORQUE {" + num(sp.offtake_torque) + "} }\n";
    for (const ComponentSpec& c : em.comps) {
        s += "    @COMPONENT_NAME {" + c.name + "} {\n      @COMPONENT_TYPE {";
        if (c.type == ComponentSpec::INLET) {
            s += "INLET} @RAM_RECOVERY {" + num(c.ram_recovery) + "}\n";
        } else if (c.type == ComponentSpec::DUCT) {
            s += "DUCT} @PRESSURE_LOSS {" + num(c.loss) + "}\n";
        } else if (c.type == ComponentSpec::BURNER) {
            s += "BURNER} @PRESSURE_LOSS {" + num(c.loss) + "} @EFFICIENCY {" + num(c.efficiency) +
                 "} @HEATING_VALUE {" + num(c.heating_value) + "} @REFERENCE_TEMPERATURE {" + num(c.t_ref) + "}\n";
        } else if (c.type == ComponentSpec::NOZZLE) {
            s += "NOZZLE} @AREA {" + num(c.area) + "} @DISCHARGE_COEFFICIENT {" + num(c.cd) +
                 "} @VELOCITY_COEFFICIENT {" + num(c.cv) + "}\n";
        } else {
            const bool turb = c.type == ComponentSpec::TURBINE;
            s += std::string(turb ? "TURBINE" : "COMPRESSOR") + "} @SPOOL {" + em.spools[c.spool].name + "}\n";
            if (scaled)
                s += std::string("      @SPEED_SCALE {PI / 30} @FLOW_SCALE {") + num(LB) +
                     "} @EFFICIENCY_SCALE {0.5} " +
                     (turb ? "@EXPANSION_RATIO_SCALE {4}\n" : "@PRESSURE_RATIO_SCALE {4}\n");
            auto ratio = [&](double v) { return scaled ? 1.0 + (v - 1.0) / 4.0 : v; };
            if (turb) s += "      @EXPANSION_RATIOS {" + list(c.er, ratio) + "}\n";
            for (size_t i = 0; i < c.speeds.size(); ++i) {
                s += "      @SPEED_LINE {" + num(scaled ? c.speeds[i] * RPM : c.speeds[i]) + "} {\n";
                s += "        @FLOW {" + list(c.flow[i], [&](double v) { return scaled ? v / LB : v; }) + "}\n";
                if (!turb) s += "        @PRESSURE_RATIO {" + list(c.pr[i], ratio) + "}\n";
                s += "        @EFFICIENCY {" + list(c.eta[i], [&](double v) { return scaled ? 2.0 * v : v; }) + "}\n";
                s += "      }\n";
            }
        }
        s += "    }\n";
    }
    return s + "  }\n}\n";
}

static const char* kEngineAnalyses = R"(
@ANALYSIS_DEFINITION {
    @ANALYSIS_NAME {SYNTH_FILE} { @ANALYSIS_TYPE {ENGINE_FILE} @ENGINE_MODEL {SYNTH} }
    @ANALYSIS_NAME {FUEL} {
        @ANALYSIS_TYPE {ENGINE_PERFORMANCE} @ENGINE_MODEL {SYNTH} @SPOOL_SPEEDS {FREE, 2000}
        @ALTITUDES {0, 6000} @MACH_NUMBERS {0, 0.35} @FUEL_FLOWS {0.02, 0.035}
    }
    @ANALYSIS_NAME {RATING} {
        @ANALYSIS_TYPE {ENGINE_PERFORMANCE} @ENGINE_MODEL {SYNTH} @SPOOL_SPEEDS {FREE, 2000}
        @ALTITUDES {0, 11000} @MACH_NUMBERS {0, 0.5}
        @LIMIT {TEMPERATURE, BRN, 1250} @LIMIT {SPEED, GG, 4000} @LIMIT {CORRECTED_SPEED, CMP, 4200}
        @CORRECTED_FUEL_FLOW_RANGE {0.02, 0.10} @FUEL_FRACTIONS {0.6, 0.9}
    }
}
)";

// spools on two nodes; the engine from the engine model or from a file
static std::string element_deck(const std::string& source) {
    return R"(
@NODE_DEFINITION {
    @NODE_NAME {SPOOL1} { @POSITION {0, 0, 0} }
    @NODE_NAME {SPOOL2} { @POSITION {0, 0, 0} }
}
@RIGID_BODY_DEFINITION {
    @RIGID_BODY_NAME {SPOOL1} { @NODE_NAME {SPOOL1} @MASS {1} @INERTIA {0.05, 0.01, 0.01} }
    @RIGID_BODY_NAME {SPOOL2} { @NODE_NAME {SPOOL2} @MASS {1} @INERTIA {0.08, 0.01, 0.01} }
}
@JOINT_DEFINITION {
    @JOINT_NAME {BEARING1} { @JOINT_TYPE {REVOLUTE} @NODES {GROUND, SPOOL1} @AXIS {1, 0, 0} }
    @JOINT_NAME {BEARING2} { @JOINT_TYPE {REVOLUTE} @NODES {GROUND, SPOOL2} @AXIS {1, 0, 0} }
}
@ENGINE_DEFINITION {
    @ENGINE_NAME {ENGINE} {
        )" + source + R"(
        @SPOOL_NAME {GG} { @SPOOL_MODE {NODE} @NODE_NAME {SPOOL1} }
        @SPOOL_NAME {PT} { @SPOOL_MODE {NODE} @NODE_NAME {SPOOL2} }
        @FUEL_FLOW {0.06}
    }
}
@INITIAL_MOTION_DEFINITION {
    @INITIAL_MOTION_NAME {SPIN1} { @OBJECTS {SPOOL1} @ANGULAR_VELOCITY {3600, 0, 0} }
    @INITIAL_MOTION_NAME {SPIN2} { @OBJECTS {SPOOL2} @ANGULAR_VELOCITY {1500, 0, 0} }
}
@SENSOR_DEFINITION {
    @SENSOR_NAME {ENGINE} { @SENSOR_TYPE {ENGINE} @OBJECT_NAME {ENGINE} }
}
@ANALYSIS_DEFINITION {
    @ANALYSIS_NAME {RUN} { @ANALYSIS_TYPE {TIME} @TIME_STEP {1e-3} @FINAL_TIME {0.05} @SPECTRAL_RADIUS {0.6} }
}
)";
}

struct Table {
    std::vector<std::string> cols;
    std::vector<std::vector<std::string>> rows;
    size_t col(const std::string& name) const {
        for (size_t i = 0; i < cols.size(); ++i)
            if (cols[i] == name) return i;
        throw std::runtime_error("no column " + name);
    }
    double value(size_t r, const std::string& name) const { return std::strtod(rows[r][col(name)].c_str(), nullptr); }
    const std::string& text(size_t r, const std::string& name) const { return rows[r][col(name)]; }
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
static std::string read_file(const std::string& path) {
    std::ifstream f(path, std::ios::binary);
    std::stringstream ss;
    ss << f.rdbuf();
    return ss.str();
}

struct States : deck::Observer {
    std::vector<Vec> y;
    void point(const deck::BuiltModel&, const deck::Analysis&, const Vec& yy, const Vec&, double,
               const GenAlpha*) override {
        y.push_back(yy);
    }
};

// message of the error of a deck (empty: no error)
static std::string deck_error(const std::string& text) {
    try {
        deck::build_model(deck::parse_text(text, "deck"));
    } catch (const std::exception& e) {
        return e.what();
    }
    return std::string();
}
static bool has(const std::string& s, const char* part) { return s.find(part) != std::string::npos; }
static std::string replaced(std::string s, const std::string& from, const std::string& to) {
    const size_t p = s.find(from);
    if (p == std::string::npos) throw std::runtime_error("replaced: '" + from + "' not found");
    return s.replace(p, from.size(), to);
}

static void part_f(const gas::EngineModel& em, const gas::EnginePtr& e) {
    std::printf("F  input deck\n");
    const std::string blocks = model_blocks(em, false), text = em.file_text();
    // engine model blocks
    const deck::BuiltModel bm = deck::build_model(deck::parse_text(blocks + kEngineAnalyses, "deck"));
    check("engine model of the deck: three engine analyses, the engine file text of the model built in code",
          bm.analyses.size() == 3 && bm.analyses[0].engine && bm.analyses[0].engine->text == text &&
              bm.analyses[2].engine->limits.size() == 3 && bm.m.ndof == 0);
    const deck::BuiltModel bs = deck::build_model(deck::parse_text(model_blocks(em, true) + kEngineAnalyses, "deck"));
    double worst = 0.0;
    for (int c : {CMP, GGT, PT})
        for (double nc : {0.55, 0.8, 1.05})
            for (double be : {0.1, 0.45, 0.93}) {
                double o1[3], o2[3];
                const double n = nc * em.comps[c].speeds.back() * RPM;
                gp_map_lookup(e.get(), c, n, be, 288.15, o1);
                gp_map_lookup(bs.analyses[0].engine->engine.get(), c, n, be, 288.15, o2);
                for (int j = 0; j < 3; ++j) worst = std::max(worst, rel(o1[j], o2[j]));
            }
    below("maps given in other units with scale factors: flow, pressure ratio and efficiency, largest difference",
          worst, 1e-13);
    // the engine analyses
    deck::RunOptions opt;
    opt.verbose = false;
    opt.outdir = g_out + "/deck";
    const deck::RunSummary sum = deck::run_blocks(deck::parse_text(blocks + kEngineAnalyses, "deck"), "deck", opt);
    check("deck without a multibody model: three analyses run, the written engine file holds the text of the model",
          sum.analyses == 3 && read_file(opt.outdir + "/SYNTH_FILE.gpe") == text);
    {  // one of the three analyses selected (RunOptions::analyses)
        deck::RunOptions o1 = opt;
        o1.outdir = g_out + "/deck_selected";
        o1.analyses = {"RATING"};
        std::remove((o1.outdir + "/FUEL.csv").c_str());
        std::remove((o1.outdir + "/SYNTH_FILE.gpe").c_str());
        const deck::RunSummary s1 = deck::run_blocks(deck::parse_text(blocks + kEngineAnalyses, "deck"), "deck", o1);
        const std::string rating = read_file(o1.outdir + "/RATING.csv");
        check("one engine analysis selected: it alone runs and its result file equals that of the run of all analyses "
              "byte for byte",
              s1.analyses == 1 && !rating.empty() && rating == read_file(opt.outdir + "/RATING.csv") &&
                  read_file(o1.outdir + "/FUEL.csv").empty() && read_file(o1.outdir + "/SYNTH_FILE.gpe").empty());
    }
    const gas::SteadySolver sol(e, {4000.0, 2000.0}, {true, false});
    {
        const Table t = read_csv(opt.outdir + "/FUEL.csv");
        bool ok = t.rows.size() == 8 && t.cols.size() == 5 + 6 + 9 + 2 * 7 + 3 * 8;
        double dw = 0.0, de = 0.0;
        size_t r = 0;
        for (double alt : {0.0, 6000.0})
            for (double mach : {0.0, 0.35})
                for (double wf : {0.02, 0.035}) {
                    if (!ok) break;
                    gas::Flight f;
                    f.alt = alt;
                    f.mach = mach;
                    const gas::SteadyState s = sol.solve(f, wf);
                    ok = ok && s.status == 0 && t.value(r, "status") == 0.0 && t.value(r, "altitude") == alt &&
                         t.value(r, "mach") == mach && t.value(r, "fuel_flow") == wf &&
                         t.value(r, "speed_PT") == 2000.0;
                    for (const char* q : {"speed_GG", "torque_PT", "power_PT", "air_flow", "net_thrust",
                                          "BRN.total_temperature", "CMP.pressure_ratio", "PT.expansion_ratio"}) {
                        const std::string n = q;
                        const double v = n == "speed_GG" ? s.omega[0]
                                         : n == "torque_PT" ? s.gas.Qnet[1]
                                         : n == "power_PT" ? s.gas.Pnet[1]
                                         : n == "air_flow" ? s.gas.W
                                         : n == "net_thrust" ? s.gas.Fn
                                         : n == "BRN.total_temperature" ? s.gas.st[BRN].Tt
                                         : n == "CMP.pressure_ratio" ? s.gas.st[CMP].PR
                                         : 1.0 / s.gas.st[PT].PR;
                        dw = std::max(dw, std::fabs(t.value(r, n) - v) / std::max(std::fabs(v), 1.0));
                    }
                    // efficiencies of the file: those of the maps at the matched points
                    const ComponentSpec &cmp = em.comps[CMP], &pt = em.comps[PT];
                    de = std::max(de, rel(t.value(r, "CMP.efficiency"),
                                          interp2(cmp.speeds, point_axis(9), cmp.eta, t.value(r, "CMP.corrected_speed"),
                                                  t.value(r, "CMP.line_parameter"))));
                    de = std::max(de, rel(t.value(r, "PT.efficiency"),
                                          interp2(pt.speeds, pt.er, pt.eta, t.value(r, "PT.corrected_speed"),
                                                  t.value(r, "PT.expansion_ratio"))));
                    ok = ok && t.value(r, "CMP.in_map") == 1.0 && std::fabs(t.value(r, "torque_GG")) < 1e-4;
                    ++r;
                }
        check("given fuel flows: 8 rows (2 altitudes x 2 Mach numbers x 2 fuel flows) with the inputs, all found", ok);
        below("speed, torque, power, flow, thrust, temperature and ratios of the file against separate solutions", dw,
              1e-10);
        below("efficiencies of the file against the maps at the corrected speed and line position of the file", de,
              1e-9);
    }
    {
        const Table t = read_csv(opt.outdir + "/RATING.csv");
        bool ok = t.rows.size() == 12 && t.cols.size() == 7 + 6 + 9 + 2 * 7 + 3 * 8;
        double dl = 0.0, df = 0.0;
        int n_temp = 0, n_corr = 0;
        for (size_t r = 0; ok && r < t.rows.size(); r += 3) {
            const std::string& lim = t.text(r, "limit");
            const double wf = t.value(r, "fuel_flow");
            ok = ok && t.value(r, "status") == 0.0 && t.value(r, "fuel_fraction") == 1.0 &&
                 t.text(r + 1, "limit") == "NONE" && t.text(r + 2, "limit") == "NONE" &&
                 t.value(r + 1, "fuel_fraction") == 0.9 && t.value(r + 2, "fuel_fraction") == 0.6 &&
                 t.value(r + 1, "status") == 0.0 && t.value(r + 2, "status") == 0.0;
            df = std::max(df, std::max(rel(t.value(r + 1, "fuel_flow"), 0.9 * wf),
                                       rel(t.value(r + 2, "fuel_flow"), 0.6 * wf)));
            if (lim == "TEMPERATURE_BRN") {
                dl = std::max(dl, rel(t.value(r, "BRN.total_temperature"), 1250.0));
                ++n_temp;
            } else if (lim == "CORRECTED_SPEED_CMP") {
                dl = std::max(dl, rel(t.value(r, "CMP.corrected_speed"), 4200.0));
                ++n_corr;
            } else {
                ok = false;
            }
            ok = ok && t.value(r, "BRN.total_temperature") < 1250.0 * (1.0 + 1e-12) &&
                 t.value(r, "speed_GG") < 4000.0 && t.value(r, "CMP.corrected_speed") < 4200.0 * (1.0 + 1e-12) &&
                 t.value(r + 2, "power_PT") < t.value(r + 1, "power_PT") &&
                 t.value(r + 1, "power_PT") < t.value(r, "power_PT");
        }
        check("limits: 4 conditions x (limit point + 2 fractions in decreasing order), every limit observed", ok);
        check("the temperature limit and the corrected speed limit are each the first limit at some condition",
              n_temp >= 1 && n_corr >= 1 && n_temp + n_corr == 4);
        below("limited quantity against its limit, and the fuel flows of the fractions, largest relative difference",
              std::max(dl, df), 1e-12);
        // the range of the fuel flow from the compressor map
        deck::RunOptions o2 = opt;
        o2.outdir = g_out + "/deck_range";
        o2.analyses = {"RATING"};
        std::remove((o2.outdir + "/RATING.csv").c_str());
        deck::run_blocks(deck::parse_text(blocks + replaced(kEngineAnalyses,
                                                            "@CORRECTED_FUEL_FLOW_RANGE {0.02, 0.10}", ""),
                                          "deck"),
                         "deck", o2);
        const Table u = read_csv(o2.outdir + "/RATING.csv");
        bool same = u.rows.size() == t.rows.size() && u.cols == t.cols;
        double dr = 0.0;
        for (size_t r = 0; same && r < t.rows.size(); ++r) {
            same = u.text(r, "limit") == t.text(r, "limit") && u.value(r, "status") == 0.0;
            for (const char* q : {"fuel_flow", "speed_GG", "power_PT", "air_flow", "BRN.total_temperature"})
                dr = std::max(dr, rel(u.value(r, q), t.value(r, q)));
        }
        check("limits without a range of the fuel flow: the same limits observed in all 12 rows", same);
        below("fuel flow, speed, power, air flow and temperature against the analysis with a range", dr, 1e-10);
    }
    // engine element from the engine model and from the written file
    {
        States a, b;
        deck::RunOptions o;
        o.verbose = false;
        deck::run_blocks(deck::parse_text(blocks + element_deck("@ENGINE_MODEL {SYNTH}"), "deck"), "deck", o, &a);
        deck::run_blocks(deck::parse_text(element_deck("@ENGINE_FILE {SYNTH_FILE.gpe}"), opt.outdir + "/element.rdk",
                                          opt.outdir),
                         "deck", o, &b);
        bool same = a.y.size() == b.y.size() && a.y.size() == 51;
        for (size_t k = 0; same && k < a.y.size(); ++k)
            same = a.y[k].size() == b.y[k].size() && (a.y[k].array() == b.y[k].array()).all();
        check("engine element with the engine model and with the written engine file: 51 identical states", same);
        check("the spools accelerate from the initial speeds (the turbines deliver more torque than is taken)",
              same && (a.y.back() - a.y.front()).norm() > 0.0);
    }
    // a power taken off the free spool: it does not depend on the reference speed, at which the iteration begins
    {
        const double power = 20e3;
        auto run = [&](double ref, const std::string& offtake, const std::string& dir) {
            gas::EngineModel m = em;
            m.spools[0].speed_ref = ref;
            const std::string old = "@OFFTAKE_TORQUE {" + num(m.spools[0].offtake_torque) + "}";
            deck::RunOptions o;
            o.verbose = false;
            o.outdir = g_out + "/" + dir;
            o.analyses = {"FUEL"};
            std::remove((o.outdir + "/FUEL.csv").c_str());
            deck::run_blocks(deck::parse_text(replaced(model_blocks(m, false), old, offtake) + kEngineAnalyses, "deck"),
                             "deck", o);
            return read_csv(o.outdir + "/FUEL.csv");
        };
        const std::string given = "@OFFTAKE_POWER {" + num(power) + "}";
        const Table a = run(4000.0, given, "deck_power1"), b = run(3500.0, given, "deck_power2");
        double ds = 0.0, dt = 0.0;
        bool ok = a.rows.size() == 8 && b.rows.size() == 8;
        for (size_t r = 0; ok && r < 8; ++r) {
            ok = a.value(r, "status") == 0.0 && b.value(r, "status") == 0.0;
            for (const char* q : {"speed_GG", "power_PT", "net_thrust", "BRN.total_temperature"})
                ds = std::max(ds, std::fabs(b.value(r, q) / a.value(r, q) - 1.0));
        }
        // the same state with the constant torque power / speed of this state
        for (size_t r : {size_t(0), size_t(7)}) {
            if (!ok) break;
            const double w = a.value(r, "speed_GG");
            const Table t = run(4000.0, "@OFFTAKE_TORQUE {" + num(power / w) + "}", "deck_power3");
            dt = std::max({dt, std::fabs(t.value(r, "speed_GG") / w - 1.0),
                           std::fabs(t.value(r, "power_PT") / a.value(r, "power_PT") - 1.0)});
        }
        check("a power taken off the free spool: 8 states from each of two reference speeds", ok);
        below("the states of the two reference speeds, largest relative difference", ds, 1e-9);
        below("against the constant torque power/speed at the speed of the state", dt, 1e-9);
        // with a speed the power is a constant torque
        run(4000.0, given + " @OFFTAKE_SPEED {3000}", "deck_power4");
        run(4000.0, "@OFFTAKE_TORQUE {" + num(power / 3000.0) + "}", "deck_power5");
        check("a power with its speed: the results of the constant torque byte for byte",
              read_file(g_out + "/deck_power4/FUEL.csv") == read_file(g_out + "/deck_power5/FUEL.csv") &&
                  read_file(g_out + "/deck_power4/FUEL.csv") != read_file(g_out + "/deck_power1/FUEL.csv"));
    }
    // a small turbojet whose first steady states lie at such low fuel flows that a full step of the scan doubles them:
    // the gas path has no solution at the speed of the last state, and the step must be halved
    {
        auto point = [&](double ref, const std::string& offtake) {
            const std::string text = R"(
@ENGINE_MODEL_DEFINITION {
    @ENGINE_MODEL_NAME {JET} {
        @SPOOL_NAME {S} { @REFERENCE_SPEED {)" + num(ref) + R"( * RPM} )" + offtake + R"( }
        @COMPONENT_NAME {INL} { @COMPONENT_TYPE {INLET} @RAM_RECOVERY {0.95} }
        @COMPONENT_NAME {CMP} {
            @COMPONENT_TYPE {COMPRESSOR} @SPOOL {S} @SPEED_SCALE {RPM}
            @SPEED_LINE {72000} {
                @FLOW {0.44, 0.47, 0.49} @PRESSURE_RATIO {2.45, 2.30, 2.00} @EFFICIENCY {0.74, 0.77, 0.73}
            }
            @SPEED_LINE {90000} {
                @FLOW {0.60, 0.65, 0.68} @PRESSURE_RATIO {3.80, 3.50, 3.00} @EFFICIENCY {0.73, 0.76, 0.72}
            }
        }
        @COMPONENT_NAME {BRN} { @COMPONENT_TYPE {BURNER} @PRESSURE_LOSS {0.04} @EFFICIENCY {0.98} }
        @COMPONENT_NAME {TRB} {
            @COMPONENT_TYPE {TURBINE} @SPOOL {S} @SPEED_SCALE {RPM} @EXPANSION_RATIOS {1.4, 1.8, 2.4}
            @SPEED_LINE {36000} { @FLOW {0.36, 0.395, 0.405} @EFFICIENCY {0.80, 0.84, 0.82} }
            @SPEED_LINE {48000} { @FLOW {0.355, 0.392, 0.402} @EFFICIENCY {0.79, 0.845, 0.83} }
        }
        @COMPONENT_NAME {NOZ} { @COMPONENT_TYPE {NOZZLE} @AREA {0.0029} @DISCHARGE_COEFFICIENT {0.97} }
    }
}
@ANALYSIS_DEFINITION {
    @ANALYSIS_NAME {JET} {
        @ANALYSIS_TYPE {ENGINE_PERFORMANCE} @ENGINE_MODEL {JET} @SPOOL_SPEEDS {FREE}
        @LIMIT {TEMPERATURE, BRN, 1120} @ALTITUDES {3000} @MACH_NUMBERS {0.5}
    }
}
)";
            deck::RunOptions o;
            o.verbose = false;
            o.outdir = g_out + "/deck_jet";
            std::remove((o.outdir + "/JET.csv").c_str());
            deck::run_blocks(deck::parse_text(text, "deck"), "deck", o);
            return read_csv(o.outdir + "/JET.csv");
        };
        double worst = 0.0;
        bool ok = true;
        std::vector<double> thrust;
        for (const char* offtake : {"", "@OFFTAKE_TORQUE {0.1}", "@OFFTAKE_POWER {3e3}"}) {
            const Table t = point(90000.0, offtake);
            thrust.push_back(t.value(0, "net_thrust"));
            for (double ref : {60000.0, 72000.0, 80000.0, 110000.0}) {
                const Table u = point(ref, offtake);
                ok = ok && t.value(0, "status") == 0.0 && u.value(0, "status") == 0.0 &&
                     rel(u.value(0, "BRN.total_temperature"), 1120.0) < 1e-11;
                if (!ok) break;
                for (const char* q : {"speed_S", "net_thrust", "fuel_flow"})
                    worst = std::max(worst, rel(u.value(0, q), t.value(0, q)));
            }
        }
        check("small turbojet: the temperature limit found from 5 reference speeds, without an offtake, with a torque "
              "and with a power",
              ok && thrust[0] > thrust[1] && thrust[1] > thrust[2]);
        below("speed, thrust and fuel flow of the limit point, largest difference between the reference speeds", worst,
              1e-9);
    }
    // the speeds of one map in rpm without its scale factor: the turbine works far outside its map
    {
        const std::string right = model_blocks(em, true), scale = "@SPEED_SCALE {PI / 30} ";
        std::string wrong = right;
        wrong.erase(wrong.find(scale, wrong.find("@COMPONENT_NAME {GGT}")), scale.size());
        auto warnings = [&](const std::string& text) {
            deck::RunOptions o;
            o.verbose = false;
            o.outdir = g_out + "/deck_maps";
            deck::run_blocks(deck::parse_text(text, "deck"), "deck", o);
            std::istringstream log(read_file(o.outdir + "/log.txt"));
            std::string line, all;
            while (std::getline(log, line))
                if (has(line, "outside its map")) all += line + "\n";
            return all;
        };
        const std::string fuel = replaced(replaced(kEngineAnalyses, "@ALTITUDES {0, 6000}", "@ALTITUDES {0}"),
                                          "@FUEL_FLOWS {0.02, 0.035}", "@FUEL_FLOWS {0.06}");
        const std::string run = element_deck("@ENGINE_MODEL {SYNTH}");
        const std::string w1 = warnings(wrong + fuel), w2 = warnings(wrong + run);
        std::printf("%s%s", w1.c_str(), w2.c_str());
        check("a warning for a map without its speed scale, in the performance and in a time analysis",
              has(w1, "warning: GGT is outside its map in ") && has(w1, ". @SPEED_SCALE is the factor") &&
                  has(w2, "warning: engine ENGINE: the speed of GGT stays outside its map") &&
                  has(w2, ". @SPEED_SCALE is the factor"));
        check("none with the scale", !has(warnings(right + fuel), "GGT") && warnings(right + run).empty());
    }
    // input errors
    const std::string an = kEngineAnalyses;
    check("errors: unknown engine model, spool names of the element, analysis without speeds",
          has(deck_error(replaced(an, "@ENGINE_MODEL {SYNTH} }", "@ENGINE_MODEL {OTHER} }")),
              "no engine model named") &&
              has(deck_error(blocks + replaced(element_deck("@ENGINE_MODEL {SYNTH}"), "@SPOOL_NAME {GG}",
                                               "@SPOOL_NAME {HP}")),
                  "is named 'GG'") &&
              has(deck_error(blocks + replaced(an, "@SPOOL_SPEEDS {FREE, 2000}", "")), "@SPOOL_SPEEDS is required"));
    check("errors: fuel flows together with limits, limit of an unknown component",
          has(deck_error(blocks + replaced(an, "@LIMIT {SPEED, GG, 4000}", "@FUEL_FLOWS {0.05}")),
              "give one of @FUEL_FLOWS, @LIMIT blocks and @BALANCED_SPOOL") &&
              has(deck_error(blocks + replaced(an, "@LIMIT {SPEED, GG, 4000}", "@LIMIT {PRESSURE, HPC, 1e6}")),
                  "no component named 'HPC'"));
    check("errors: turbine without expansion ratios, unequal speed lines, limit in a time analysis",
          has(deck_error(replaced(blocks, "@EXPANSION_RATIOS", "@UNUSED")), "@EXPANSION_RATIOS is required") &&
              has(deck_error(replaced(blocks, "@FLOW {", "@FLOW {1.0, ")), "same number of points") &&
              has(deck_error(blocks + replaced(element_deck("@ENGINE_MODEL {SYNTH}"), "@TIME_STEP {1e-3}",
                                               "@TIME_STEP {1e-3} @LIMIT {SPEED, GG, 1}")),
                  "unknown keyword @LIMIT"));
}

// ------------------------------------------------------------------------------------------------- G: engine files
static std::string data_file(const char* name) {
    const char* d = std::getenv("RD_GASPATH_DATA");
    return std::string(d ? d : "../gaspath/data") + "/" + name;
}
static std::string file_text(const std::string& path) {
    std::ifstream f(path, std::ios::binary);
    if (!f) throw std::runtime_error("cannot open " + path);
    std::ostringstream os;
    os << f.rdbuf();
    return os.str();
}
static gp_input point(double rpm, double wf, double alt = 0.0, double mach = 0.0) {
    gp_input in;
    gp_input_init(&in);
    in.N[0] = in.N[1] = rpm;
    in.Wf = wf;
    in.alt = alt;
    in.mach = mach;
    return in;
}
static int comp(const gas::EnginePtr& e, const std::string& name) {
    for (int i = 0; i < gp_ncomp(e.get()); ++i)
        if (name == gp_comp_name(e.get(), i)) return i;
    throw std::runtime_error("no component " + name);
}
static void part_g() {
    std::printf("G: engine files\n");
    const std::string base = file_text(data_file("tpe331qp5.gpe"));
    const gas::EnginePtr one = gas::load_engine_text(base, "one spool");
    // the turbine on a spool of its own, the offtake on the first spool
    {
        const gas::EnginePtr two = gas::load_engine_file(data_file("tpe331qp5_2spool_test.gpe"));
        double sum = 0.0, flow = 0.0, slope = 0.0, side = 0.0;
        bool ok = gp_nspool(two.get()) == 2;
        for (const gp_input& in :
             {point(41730, 0.0710667), point(20865, 0.0, 0.0, 0.2), point(41730, 0.0345, 7620, 0.4)}) {
            gp_result a, b, p, m;
            double ta[GP_MAXSPOOL * GP_MAXSPOOL], tb[GP_MAXSPOOL * GP_MAXSPOOL];
            ok = ok && gp_solve(one.get(), &in, nullptr, &a) == 0 && gp_solve(two.get(), &in, nullptr, &b) == 0 &&
                 gp_tangent(one.get(), &in, &a, ta, nullptr) == 0 && gp_tangent(two.get(), &in, &b, tb, nullptr) == 0;
            sum = std::max(sum, rel(b.Qnet[0] + b.Qnet[1], a.Qnet[0]));
            flow = std::max(flow, rel(a.W, b.W));
            slope = std::max(slope, rel(tb[0] + tb[1] + tb[GP_MAXSPOOL] + tb[GP_MAXSPOOL + 1], ta[0]));
            gp_input q = in;  // torque of the compressor spool against the speed of the turbine spool
            q.N[1] = in.N[1] + 5.0;
            ok = ok && gp_solve(two.get(), &q, b.x, &p) == 0;
            q.N[1] = in.N[1] - 5.0;
            ok = ok && gp_solve(two.get(), &q, b.x, &m) == 0;
            const double secant = (p.Qnet[0] - m.Qnet[0]) / 10.0;
            side = std::max(side, std::fabs(secant - tb[1]) / std::max(std::fabs(secant), 1e-9));
        }
        check("two spools at equal speeds: three operating points found", ok);
        below("sum of the two net torques against the engine with one spool", sum, 1e-12);
        below("air flow against the engine with one spool", flow, 1e-12);
        below("sum of the four derivatives of the torques against the derivative with one spool", slope, 1e-6);
        below("derivative of the torque of one spool by the speed of the other against a difference", side, 1e-6);
    }
    const auto with = [&](const std::string& line) {  // engine file with one more component before the burner
        return replaced(base, "component BRN burner", line + "\ncomponent BRN burner");
    };
    // bled air that returns at the next component changes nothing
    {
        const gas::EnginePtr e = gas::load_engine_text(with("component BX bleed fraction 0.07 to BRN"), "next");
        double worst = 0.0;
        bool ok = true;
        for (const gp_input& in : {point(41730, 0.0710667), point(30000, 0.03), point(41730, 0.0345, 7620, 0.4)}) {
            gp_result a, b;
            ok = ok && gp_solve(one.get(), &in, nullptr, &a) == 0 && gp_solve(e.get(), &in, nullptr, &b) == 0;
            for (double d : {rel(a.W, b.W), rel(a.Fn, b.Fn), rel(a.Qnet[0], b.Qnet[0])}) worst = std::max(worst, d);
            for (const char* c : {"BRN", "TRB", "NOZ"})
                worst = std::max(worst, rel(a.st[comp(one, c)].Tt, b.st[comp(e, c)].Tt));
        }
        check("bled air that returns at the next component: three operating points found", ok);
        below("flow, thrust, torque and temperatures against the engine without the bleed", worst, 1e-10);
    }
    // cooling air around the burner and the turbine: balances of mass and enthalpy
    {
        const gas::EnginePtr e = gas::load_engine_text(with("component CL bleed fraction 0.06 to DCT"), "cooling");
        const gp_input in = point(41730, 0.0710667);
        gp_result g;
        check("cooling air around the turbine: operating point found", gp_solve(e.get(), &in, nullptr, &g) == 0);
        const gp_station &c = g.st[comp(e, "CMP")], &b = g.st[comp(e, "CL")], &t = g.st[comp(e, "TRB")],
                         &d = g.st[comp(e, "DCT")], &n = g.st[comp(e, "NOZ")];
        const double wb = c.W - b.W;
        below("flow after the turbine, at the mixing and at the nozzle against the balance of mass",
              std::max({rel(t.W, 0.94 * g.W + g.Wf), rel(d.W, t.W + wb), rel(n.W, g.W + g.Wf)}), 1e-12);
        below("enthalpy of the mixture against the sum of the two streams",
              rel(d.W * gp_h(d.Tt, d.fuel_air), t.W * gp_h(t.Tt, t.fuel_air) + wb * gp_h(c.Tt, 0.0)), 1e-12);
    }
    // fraction against the corrected speed, constant beyond the ends of the table
    {
        const gas::EnginePtr e = gas::load_engine_text(
            with("component SB bleed fraction 0.5 schedule_spool 1 schedule 2  20000 0.0  40000 0.10"), "schedule");
        double worst = 0.0;
        bool ok = true;
        for (double rpm : {30000.0, 45000.0, 10000.0, 25000.0}) {
            const gp_input in = point(rpm, rpm > 15000.0 ? 0.02 : 0.004, 0.0, 0.2);
            gp_result g;
            ok = ok && gp_solve(e.get(), &in, nullptr, &g) == 0;
            const double nc = rpm / std::sqrt(g.Tt2 / 288.15);
            const double want = std::min(std::max((nc - 20000.0) / 20000.0 * 0.10, 0.0), 0.10);
            worst = std::max(worst, std::fabs(1.0 - g.st[comp(e, "SB")].W / g.st[comp(e, "CMP")].W - want));
        }
        check("bleed against the corrected speed: four operating points found", ok);
        below("bled fraction against the interpolated table", worst, 1e-12);
    }
    const auto refused = [&](const std::string& line, const char* text) {
        try {
            gas::load_engine_text(with(line), "error");
        } catch (const std::exception& ex) {
            return has(ex.what(), text);
        }
        return false;
    };
    check("errors of a bleed: return upstream, return to an unknown component, falling speeds of the table",
          refused("component BX bleed fraction 0.05 to CMP", "not a downstream component") &&
              refused("component BX bleed fraction 0.05 to NOPE", "not a downstream component") &&
              refused("component BX bleed schedule 2 30000 0.1 20000 0.2", "not increasing"));
    // table of a deck: state before a turbine at whose inlet cooling air returns
    {
        const std::string path = data_file("t700_ballin.gpe");
        deck::RunOptions o;
        o.verbose = false;
        o.outdir = g_out + "/t700";
        std::filesystem::create_directories(o.outdir);
        deck::run_blocks(
            deck::parse_text("@ANALYSIS_DEFINITION { @ANALYSIS_NAME {POINT} {\n"
                             "    @ANALYSIS_TYPE {ENGINE_PERFORMANCE} @ENGINE_FILE {" + path + "}\n"
                             "    @SPOOL_SPEEDS {FREE, 20895 * RPM} @FUEL_FLOWS {0.06} } }\n", "deck"),
            "deck", o);
        const Table t = read_csv(o.outdir + "/POINT.csv");
        const gas::EnginePtr e = gas::load_engine_file(path);
        gp_input in = point(20895, 0.06);
        in.N[0] = t.value(0, "speed_1") * RPM;
        gp_result g;
        check("engine with cooling air that returns before the power turbine: operating point found",
              t.value(0, "status") == 0.0 && gp_solve(e.get(), &in, nullptr, &g) == 0);
        const gp_station &c = g.st[comp(e, "B12")], &b = g.st[comp(e, "BCL")], &h = g.st[comp(e, "GGT")],
                         &p = g.st[comp(e, "PT")];
        const double wb = c.W - b.W;
        const double tin = gp_t_from_h((h.W * gp_h(h.Tt, h.fuel_air) + wb * gp_h(c.Tt, 0.0)) / p.W, p.fuel_air, h.Tt);
        const double work = p.Q * in.N[1] / RPM / p.W, h1 = gp_h(tin, p.fuel_air);
        const double ideal = h_isentropic(tin, p.Pt / h.Pt, p.fuel_air) - h1;
        below("inlet temperature of the power turbine against the balance of enthalpy",
              rel(t.value(0, "PT.inlet_temperature"), tin), 1e-9);
        below("inlet temperature of the gas-generator turbine against the exit of the burner",
              rel(t.value(0, "GGT.inlet_temperature"), t.value(0, "BRN.total_temperature")), 1e-12);
        below("efficiency of the power turbine against its torque",
              rel(t.value(0, "PT.efficiency"), work / ideal), 1e-9);
    }
}

int main(int argc, char** argv) {
    rd::start_process();
    if (argc > 1) g_out = argv[1];
    std::printf("t_engine: result files in %s\n", g_out.c_str());
    try {
        std::filesystem::create_directories(g_out);
        const gas::EngineModel em = synth_model();
        const gas::EnginePtr e = gas::load_engine_text(em.file_text(), "engine model 'SYNTH'");
        check("synthetic engine: 7 components, 2 spools, 3 unknowns",
              gp_ncomp(e.get()) == 7 && gp_nspool(e.get()) == 2 && gp_nx(e.get()) == 3);
        part_a(em, e);
        part_b(em, e);
        part_c(em, e);
        part_d(e);
        part_e(e);
        part_f(em, e);
        part_g();
    } catch (const std::exception& ex) {
        std::printf("exception: %s\n", ex.what());
        all_ok = false;
    }
    std::printf("%s\n", all_ok ? "ALL CHECKS PASSED" : "SOME CHECKS FAILED");
    return all_ok ? 0 : 1;
}
