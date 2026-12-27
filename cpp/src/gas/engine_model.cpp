/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * engine_model.cpp - engine model with maps of the efficiency form, its engine file, steady states (engine_model.hpp).
 */
#include "gas/engine_model.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>

#include <Eigen/Dense>

namespace rd {
namespace gas {

namespace {

const double kRpm = 30.0 / 3.14159265358979323846;  // rad/s to rpm

[[noreturn]] void fail(const std::string& msg) { throw std::runtime_error(msg); }

std::string num(double v) {
    char b[40];
    std::snprintf(b, sizeof b, "%.17g", v);
    return b;
}

bool increasing(const std::vector<double>& v) {
    for (size_t i = 1; i < v.size(); ++i)
        if (!(v[i] > v[i - 1])) return false;
    return true;
}

void rows(std::string& s, const char* key, const std::vector<std::vector<double>>& t) {
    s += std::string("  ") + key + "\n";
    for (const std::vector<double>& r : t) {
        s += "   ";
        for (double v : r) s += " " + num(v);
        s += "\n";
    }
}

}  // namespace

// ------------------------------------------------------------------------------------------------- engine model
void EngineModel::check() const {
    const std::string who = "engine model '" + name + "': ";
    if (name.empty() || name.size() > 63) fail(who + "the name must have 1 to 63 characters");
    if (spools.empty() || spools.size() > size_t(GP_MAXSPOOL))
        fail(who + "1 to " + std::to_string(GP_MAXSPOOL) + " spools are required");
    if (comps.size() > size_t(GP_MAXCOMP)) fail(who + "more than " + std::to_string(GP_MAXCOMP) + " components");
    for (const SpoolSpec& s : spools) {
        if (!(s.speed_ref > 0.0)) fail(who + "spool '" + s.name + "': the reference speed must be positive");
        if (s.inertia < 0.0) fail(who + "spool '" + s.name + "': negative inertia");
    }
    int nmap = 0;
    for (const ComponentSpec& c : comps) {
        const std::string cw = who + "component '" + c.name + "': ";
        if (c.name.empty() || c.name.size() > size_t(GP_NAMELEN - 1))
            fail(cw + "the name must have 1 to " + std::to_string(GP_NAMELEN - 1) + " characters");
        if (c.type == ComponentSpec::COMPRESSOR || c.type == ComponentSpec::TURBINE) {
            const bool turb = c.type == ComponentSpec::TURBINE;
            ++nmap;
            if (c.spool < 0 || c.spool >= int(spools.size())) fail(cw + "invalid spool");
            const size_t nl = c.speeds.size();
            if (nl < 2) fail(cw + "at least two speed lines are required");
            if (!increasing(c.speeds) || !(c.speeds[0] > 0.0))
                fail(cw + "the corrected speeds of the lines must be positive and increase");
            if (c.flow.size() != nl || c.eta.size() != nl || (!turb && c.pr.size() != nl))
                fail(cw + "every speed line needs its flows, efficiencies and pressure ratios");
            const size_t np = c.flow[0].size();
            if (np < 2) fail(cw + "at least two points on a speed line are required");
            if (turb) {
                if (c.er.size() != np) fail(cw + "one flow and one efficiency for each expansion ratio are required");
                if (!increasing(c.er) || !(c.er[0] > 0.0))
                    fail(cw + "the expansion ratios must be positive and increase");
            }
            for (size_t i = 0; i < nl; ++i) {
                if (c.flow[i].size() != np || c.eta[i].size() != np || (!turb && c.pr[i].size() != np))
                    fail(cw + "every speed line needs the same number of points");
                for (size_t k = 0; k < np; ++k) {
                    if (!(c.flow[i][k] > 0.0)) fail(cw + "the corrected flows must be positive");
                    if (!(c.eta[i][k] > 0.0 && c.eta[i][k] <= 1.0)) fail(cw + "the efficiencies must lie in (0, 1]");
                    if (!turb && !(c.pr[i][k] > 0.0)) fail(cw + "the pressure ratios must be positive");
                }
            }
            if (!(c.beta_min < c.guess && c.guess < c.beta_max))
                fail(cw + "the first value of the line parameter must lie inside its range");
        } else if (c.type == ComponentSpec::INLET) {
            if (!(c.ram_recovery >= 0.0)) fail(cw + "negative ram recovery");
        } else if (c.type == ComponentSpec::DUCT) {
            if (!(c.loss >= 0.0 && c.loss < 1.0)) fail(cw + "the pressure loss must lie in [0, 1)");
        } else if (c.type == ComponentSpec::BURNER) {
            if (!(c.loss >= 0.0 && c.loss < 1.0)) fail(cw + "the pressure loss must lie in [0, 1)");
            if (!(c.efficiency > 0.0)) fail(cw + "the efficiency must be positive");
            if (!(c.heating_value > 0.0)) fail(cw + "the heating value must be positive");
            if (!(c.t_ref >= 0.0)) fail(cw + "negative reference temperature");
        } else {
            if (!(c.area > 0.0)) fail(cw + "the area must be positive");
            if (!(c.cd > 0.0) || !(c.cv > 0.0)) fail(cw + "the coefficients must be positive");
        }
    }
    if (nmap > GP_MAXX) fail(who + "more than " + std::to_string(GP_MAXX) + " compressors and turbines");
}

std::string EngineModel::file_text() const {
    check();
    std::string s = "rdgaspath 1\n";
    s += "# engine file of the gas-path library, written by rotordyn from the engine model " + name + "\n";
    s += "# (maps of the efficiency form: corrected flow, pressure ratio PR or expansion ratio ER, efficiency)\n";
    s += "name " + name + "\n";
    s += "spools " + std::to_string(spools.size()) + "\n";
    for (size_t k = 0; k < spools.size(); ++k) {
        const SpoolSpec& sp = spools[k];
        s += "spool " + std::to_string(k + 1) + " rpm_ref " + num(sp.speed_ref * kRpm) + " inertia " + num(sp.inertia) +
             " offtake_torque " + num(sp.offtake_torque) + "   # " + sp.name + "\n";
    }
    for (const ComponentSpec& c : comps) {
        s += "component " + c.name + " ";
        if (c.type == ComponentSpec::INLET) {
            s += "inlet eram " + num(c.ram_recovery) + "\n";
        } else if (c.type == ComponentSpec::DUCT) {
            s += "duct dp " + num(c.loss) + "\n";
        } else if (c.type == ComponentSpec::BURNER) {
            s += "burner dp " + num(c.loss) + " eta " + num(c.efficiency) + " lhv " + num(c.heating_value) + " tref " +
                 num(c.t_ref) + "\n";
        } else if (c.type == ComponentSpec::NOZZLE) {
            s += "nozzle_conv area " + num(c.area) + " cd " + num(c.cd) + " cv " + num(c.cv) + "\n";
        } else {
            const bool turb = c.type == ComponentSpec::TURBINE;
            const size_t nl = c.speeds.size(), np = c.flow[0].size();
            s += std::string(turb ? "turbine" : "compressor") + " spool " + std::to_string(c.spool + 1) + " guess " +
                 num(c.guess) + " beta_min " + num(c.beta_min) + " beta_max " + num(c.beta_max) + "\n";
            s += "  map tt_ref 288.15 nN " + std::to_string(nl) + " nB " + std::to_string(np) + "\n";
            s += "  Nc";
            for (double w : c.speeds) s += " " + num(w * kRpm);
            s += "\n  beta";
            for (size_t k = 0; k < np; ++k) {
                // compressor: point number; turbine: linear in the expansion ratio (0 and 1 at the ends)
                const double b = k == 0        ? 0.0
                                 : k == np - 1 ? 1.0
                                 : turb        ? (c.er[k] - c.er[0]) / (c.er[np - 1] - c.er[0])
                                               : double(k) / double(np - 1);
                s += " " + num(b);
            }
            s += "\n";
            rows(s, "Wc", c.flow);
            if (turb) rows(s, "ER", std::vector<std::vector<double>>(nl, c.er));
            else rows(s, "PR", c.pr);
            rows(s, "eta", c.eta);
            s += "  endmap\n";
        }
    }
    s += "end\n";
    return s;
}

EnginePtr load_engine_file(const std::string& path) {
    char err[512] = "";
    gp_engine* e = gp_load(path.c_str(), err, int(sizeof err));
    if (!e) fail("engine file " + path + ": " + err);
    return EnginePtr(e, gp_free);
}

EnginePtr load_engine_text(const std::string& text, const std::string& label) {
    char err[512] = "";
    gp_engine* e = gp_load_text(text.c_str(), label.c_str(), err, int(sizeof err));
    if (!e) fail(label + ": " + err);
    return EnginePtr(e, gp_free);
}

double isentropic_efficiency(int type, double tt_in, double tt_out, double pr, double fa) {
    const double h1 = gp_h(tt_in, fa), dh = gp_h(tt_out, fa) - h1;
    const double dhs = gp_h(gp_t_from_phi(gp_phi(tt_in, fa) + GP_GAS_CONSTANT * std::log(pr), fa, tt_in), fa) - h1;
    return type == GP_COMPRESSOR ? dhs / dh : dh / dhs;
}

// ------------------------------------------------------------------------------------------------- steady states
SteadySolver::SteadySolver(EnginePtr engine, std::vector<double> omega, std::vector<bool> free_spool)
    : e_(std::move(engine)), omega_(std::move(omega)), free_(std::move(free_spool)) {
    const size_t ns = size_t(gp_nspool(e_.get()));
    if (omega_.size() != ns || free_.size() != ns) fail("SteadySolver: one speed for each spool is required");
    for (size_t k = 0; k < ns; ++k)
        if (free_[k] && !(omega_[k] > 0.0)) fail("SteadySolver: a free spool needs a positive first speed");
}

SteadyState SteadySolver::solve(const Flight& f, double wf, const SteadyState* start) const {
    const gp_engine* e = e_.get();
    const int ns = gp_nspool(e), nc = gp_ncomp(e), nx = gp_nx(e);
    SteadyState s;
    s.fuel_flow = wf;
    s.omega = omega_;
    std::vector<int> fr;
    for (int k = 0; k < ns; ++k)
        if (free_[k]) {
            fr.push_back(k);
            if (start && start->status == 0) s.omega[k] = start->omega[k];
        }
    const int n = int(fr.size());
    gp_input in;
    gp_input_init(&in);
    in.Wf = wf;
    in.alt = f.alt;
    in.mach = f.mach;
    in.dT = f.dT;
    for (int k = 0; k < ns && size_t(k) < offtake.size(); ++k) in.Qx[k] = offtake[size_t(k)];
    double x[GP_MAXX];
    bool have_x = start && start->status == 0;
    if (have_x)
        for (int i = 0; i < nx; ++i) x[i] = start->gas.x[i];
    // gas path at the speeds om; the line parameters of the last solution are the first values of the next. near: the
    // speeds lie next to those of that solution, and the gas path is solved from its line parameters alone; a point
    // without a solution then takes one iteration in place of all starts of the library
    auto gas = [&](const std::vector<double>& om, gp_result& r, bool near) {
        for (int k = 0; k < ns; ++k) in.N[k] = om[k] * kRpm;
        const int st = near && have_x ? gp_solve_from(e, &in, x, &r) : gp_solve(e, &in, have_x ? x : nullptr, &r);
        if (st == 0) {
            for (int i = 0; i < nx; ++i) x[i] = r.x[i];
            have_x = true;
        }
        return st;
    };
    // largest net torque of a free spool over half the sum of the magnitudes of its component torques
    auto error = [&](const gp_result& r) {
        double err = 0.0;
        for (int k : fr) {
            double q = std::fabs(r.Qoff[k]);
            for (int i = 0; i < nc; ++i)
                if (gp_comp_spool(e, i) == k) q += std::fabs(r.st[i].Q);
            err = std::max(err, std::fabs(r.Qnet[k]) / (q > 0.0 ? 0.5 * q : 1.0));
        }
        return err;
    };
    if (gas(s.omega, s.gas, false) != 0) {
        s.status = 2;
        return s;
    }
    double err = error(s.gas);
    // Newton iterations on the speeds of the free spools. One further iteration is made after the tolerance is met
    // (last): the error then falls to the roundoff level of the gas path, and the state does not depend on its start.
    // That iteration takes the full step if it lowers the error and no step otherwise
    for (bool last = false; n > 0 && !last;) {
        last = err < tol;
        if (!last && s.iterations >= maxit) {
            s.status = 1;
            return s;
        }
        ++s.iterations;
        double dQdN[GP_MAXSPOOL * GP_MAXSPOOL];
        if (gp_tangent(e, &in, &s.gas, dQdN, nullptr) != 0) {
            if (last) break;
            s.status = 2;
            return s;
        }
        Eigen::MatrixXd J(n, n);
        Eigen::VectorXd q(n);
        for (int i = 0; i < n; ++i) {
            q[i] = s.gas.Qnet[fr[i]];
            for (int j = 0; j < n; ++j) J(i, j) = dQdN[fr[i] * GP_MAXSPOOL + fr[j]] * kRpm;  // per rad/s
        }
        Eigen::VectorXd d = J.partialPivLu().solve(-q);
        double lam = 1.0;
        for (int i = 0; i < n; ++i)  // at most a tenth of the speed in one iteration
            if (std::fabs(d[i]) * lam > 0.1 * s.omega[fr[i]]) lam = 0.1 * s.omega[fr[i]] / std::fabs(d[i]);
        if (!(lam == lam) || !d.allFinite()) {
            if (last) break;
            s.status = 1;
            return s;
        }
        bool ok = false;
        for (int ls = 0; ls < (last ? 1 : 30) && !ok; ++ls) {
            std::vector<double> om = s.omega;
            for (int i = 0; i < n; ++i) om[fr[i]] += lam * d[i];
            gp_result r;
            if (gas(om, r, true) == 0) {
                const double e1 = error(r);
                if (last ? e1 < err : (e1 < (1.0 - 1e-4 * lam) * err || e1 < tol)) {
                    s.omega = om;
                    s.gas = r;
                    err = e1;
                    ok = true;
                }
            }
            lam *= 0.5;
        }
        if (!ok && !last) {
            s.status = 1;
            return s;
        }
    }
    return s;
}

SteadyState SteadySolver::from_below(const Flight& f, SteadyState& a, double wf,
                                     const std::function<bool(const SteadyState&)>& stop) const {
    SteadyState s = solve(f, wf, &a);
    double step = 0.5 * (wf - a.fuel_flow);
    while (s.status != 0 && step > 1e-12 * wf) {
        const double c = a.fuel_flow + step;
        const SteadyState t = c < wf ? solve(f, c, &a) : solve(f, wf, &a);
        if (t.status != 0) {
            step *= 0.5;
        } else if (c >= wf || (stop && stop(t))) {
            s = t;
        } else {
            a = t;
        }
    }
    return s;
}

double SteadySolver::quantity(const Limit& l, const SteadyState& s) const {
    switch (l.kind) {
    case Limit::TEMPERATURE: return s.gas.st[l.index].Tt;
    case Limit::PRESSURE: return s.gas.st[l.index].Pt;
    case Limit::SPEED: return s.omega[l.index];
    case Limit::CORRECTED_SPEED: return s.gas.st[l.index].Nc / kRpm;
    case Limit::POWER: return s.gas.Pnet[l.index];
    default: return s.gas.Qnet[l.index];
    }
}

LimitedState SteadySolver::limited(const Flight& f, const std::vector<Limit>& limits, double wf_lo, double wf_hi,
                                   int nscan) const {
    if (limits.empty()) fail("SteadySolver::limited: at least one limit is required");
    for (const Limit& l : limits)
        if (!(l.value > 0.0)) fail("SteadySolver::limited: the limit values must be positive");
    if (!(wf_lo > 0.0 && wf_hi > wf_lo) || nscan < 1) fail("SteadySolver::limited: invalid fuel flow range");
    // largest excess of a quantity over its limit, relative to the limit, and its index
    auto excess = [&](const SteadyState& s, int& active) {
        double g = -std::numeric_limits<double>::infinity();
        for (size_t i = 0; i < limits.size(); ++i) {
            const double v = quantity(limits[i], s) / limits[i].value - 1.0;
            if (v > g) {
                g = v;
                active = int(i);
            }
        }
        return g;
    };
    LimitedState out;
    SteadyState sa = solve(f, wf_lo), sb;
    int act = -1, actb = -1;
    if (sa.status != 0) {
        out.status = sa.status;
        out.state = sa;
        return out;
    }
    double a = wf_lo, b = wf_lo, ga = excess(sa, act), gb = 0.0;
    if (ga >= 0.0) {
        out.status = 3;
        out.active = act;
        out.state = sa;
        return out;
    }
    // scan upward to the first fuel flow with an exceeded limit or to the end of the steady states
    bool found = false;
    for (int j = 1; j <= nscan && !found; ++j) {
        const double next = j == nscan ? wf_hi : wf_lo + (wf_hi - wf_lo) * double(j) / double(nscan);
        sb = from_below(f, sa, next, [&](const SteadyState& s) {
            int i = -1;
            return excess(s, i) >= 0.0;
        });
        if (sb.status != 0) {
            out.status = 4;
            out.state = sa;
            return out;
        }
        b = sb.fuel_flow;
        gb = excess(sb, actb);
        if (gb >= 0.0) {
            found = true;
            a = sa.fuel_flow;
            ga = excess(sa, act);
        } else {
            sa = sb;
        }
    }
    if (!found) {
        out.status = 5;
        out.state = sa;
        return out;
    }
    // ga < 0 <= gb: false position with the Illinois modification
    double fa = ga, fb = gb;
    int side = 0;
    out.state = sb;
    out.active = actb;
    for (int it = 0; it < 200 && gb > 1e-12 && b - a > 1e-14 * b; ++it) {
        double c = b - fb * (b - a) / (fb - fa);
        if (!(c > a && c < b)) c = 0.5 * (a + b);
        SteadyState sc = solve(f, c, &sb);
        if (sc.status != 0) {
            c = 0.5 * (a + b);
            sc = solve(f, c, &sa);
        }
        if (sc.status != 0) {
            out.status = sc.status;
            out.state = sc;
            return out;
        }
        int actc = -1;
        const double gc = excess(sc, actc);
        if (gc >= 0.0) {
            b = c;
            sb = sc;
            gb = fb = gc;
            actb = actc;
            if (side == 1) fa *= 0.5;
            side = 1;
        } else {
            a = c;
            sa = sc;
            ga = fa = gc;
            if (side == -1) fb *= 0.5;
            side = -1;
            if (-gc < 1e-12) {  // within the tolerance from below
                sb = sc;
                gb = 0.0;
                actb = actc;
            }
        }
        out.state = sb;
        out.active = actb;
    }
    return out;
}

double SteadySolver::first_state(const Flight& f, double wf_lo, double wf_hi, int nscan, SteadyState* state) const {
    for (int j = 0; j < nscan; ++j) {
        const double wf = wf_lo + (wf_hi - wf_lo) * double(j) / double(nscan);
        const SteadyState s = solve(f, wf);
        if (s.status == 0) {
            if (state) *state = s;
            return wf;
        }
    }
    if (state) *state = solve(f, wf_lo);
    return wf_lo;
}

SteadyState SteadySolver::balanced(const Flight& f, int spool, double wf_lo, double wf_hi) const {
    if (spool < 0 || spool >= gp_nspool(e_.get()) || free_[size_t(spool)])
        fail("SteadySolver::balanced: the spool must have a given speed");
    if (!(wf_lo > 0.0 && wf_hi > wf_lo)) fail("SteadySolver::balanced: invalid fuel flow range");
    SteadyState sa = solve(f, wf_lo);
    if (sa.status != 0) return sa;
    SteadyState sb = solve(f, wf_hi, &sa);
    if (sb.status != 0) return sb;
    double a = wf_lo, b = wf_hi;
    const bool up = sb.gas.Qnet[spool] > 0.0;  // sign of the net torque at the upper end
    if (sa.gas.Qnet[spool] == 0.0) return sa;
    if (sb.gas.Qnet[spool] == 0.0) return sb;
    if ((sa.gas.Qnet[spool] > 0.0) == up) {
        SteadyState out = std::fabs(sa.gas.Qnet[spool]) < std::fabs(sb.gas.Qnet[spool]) ? sa : sb;
        out.status = 6;
        return out;
    }
    for (int it = 0; it < 200; ++it) {
        const double c = 0.5 * (a + b);
        if (!(c > a && c < b)) break;
        SteadyState sc = solve(f, c, &sa);
        if (sc.status != 0) return sc;
        const double g = sc.gas.Qnet[spool];
        if (g == 0.0) return sc;
        if ((g > 0.0) == up) {
            b = c;
            sb = sc;
        } else {
            a = c;
            sa = sc;
        }
    }
    return std::fabs(sa.gas.Qnet[spool]) < std::fabs(sb.gas.Qnet[spool]) ? sa : sb;
}

}  // namespace gas
}  // namespace rd
