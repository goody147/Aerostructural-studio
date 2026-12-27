/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * steady.cpp - steady state and starting state of models with vortex wakes (steady.hpp).
 */
#include "mb/steady.hpp"

#include <algorithm>
#include <cmath>
#include <functional>

namespace rd {

// wakes of lines that have moved with the velocities of the points p for all time. The wake of a rotor drifts with
// the induced velocity of momentum theory for its present thrust T, v = T / (2 rho pi R^2 U), U the speed of the air
// through the disk with v
static void begin(Model& m, const Vec& y, const std::vector<WakePoint>& p, double lam) {
    std::vector<Eigen::Vector3d> drift;
    for (const WakeLine& l : m.wake.lines) drift.resize(std::max<size_t>(drift.size(), l.group + 1), {0.0, 0.0, 0.0});
    size_t line = 0;
    for (int k = 0; k < int(m.rotors.size()); ++k) {
        const Rotor& rt = m.rotors[k];
        if (!rt.has_wake() || rt.wing) continue;
        const int group = m.wake.lines[line].group;
        line += rt.NB;
        Eigen::Vector3d v = Eigen::Vector3d::Zero();  // velocity of the rotor in the air
        for (size_t i = 0; i < rt.points.size(); ++i)
            v += (p[rt.wake_point + i].v - rt.v_air) / double(rt.points.size());
        const Eigen::Vector3d a = rt.hub >= 0 ? Eigen::Vector3d(node_rotation(m, y, rt.hub) * rt.a0) : rt.a0;
        const double c = rotor_output(m, y, k, lam).T / (2.0 * rt.rho * 3.14159265358979323846 * rt.R * rt.R);
        const double V = v.dot(a), Vt2 = (v - V * a).squaredNorm();
        double lo = 0.0, hi = std::sqrt(std::fabs(c));  // |v| grows from 0 to at most sqrt(|c|)
        const double s = c < 0.0 ? -1.0 : 1.0;
        for (int i = 0; i < 60; ++i) {
            const double x = 0.5 * (lo + hi), U = std::sqrt(Vt2 + (V + s * x) * (V + s * x));
            (x * U < std::fabs(c) ? lo : hi) = x;
        }
        drift[group] = -s * lo * a;
    }
    m.wake.start(p, m.time, drift);
}

// iterations of the wakes; solve: the state with the wakes at their places (false: stop), points: the lines in it
static void iterate(Model& m, const Vec& y, std::vector<WakePoint>& p, WakeIteration& w,
                    const std::function<bool()>& solve, const std::function<void()>& points) {
    double relax = 1.0, high = 0.0, before = 0.0;
    int calm = 0;
    Vec G;
    w.converged = false;
    for (w.iterations = 0; w.iterations < w.maxit;) {
        m.wake.steady_influence(p, m.threads);
        if (!solve()) return;
        points();
        const Vec G1 = wake_circulations(m, y);
        const double big = G1.cwiseAbs().maxCoeff();
        w.load_change = w.iterations == 0 ? 1.0 : big > 0.0 ? (G1 - G).cwiseAbs().maxCoeff() / (relax * big) : 0.0;
        G = G1;
        w.change = m.wake.steady_step(p, G, relax, 0.3, m.threads);
        ++w.iterations;
        calm = w.load_change <= w.load_tol ? calm + 1 : 0;
        if (w.change <= w.tol || calm >= 5) {
            w.converged = true;
            return;
        }
        high = std::max(high, w.change);
        if (w.iterations % 5) continue;
        if (w.iterations > 5 && high > 0.9 * before) relax = std::max(0.7 * relax, 0.1);
        before = high;
        high = 0.0;
    }
}

NewtonResult solve_steady(Newton& nw, Model& m, Vec& y, double lam, WakeIteration* info) {
    if (m.wake.lines.empty()) return nw.solve_static(m, y, lam);
    WakeIteration own;
    WakeIteration& w = info ? *info : own;
    NewtonResult r;
    int its = 0;
    if (!m.wake.started) {  // the state without induced velocities is the starting point
        r = nw.solve_static(m, y, lam);
        if (!r.converged) return r;
        its = r.iters;
        begin(m, y, wake_points(m, y, true), lam);
    }
    std::vector<WakePoint> p = wake_points(m, y, true);
    iterate(m, y, p, w,
            [&] {
                r = nw.solve_static(m, y, lam);
                its += r.iters;
                return r.converged;
            },
            [&] { p = wake_points(m, y, true); });
    r.iters = its;
    r.converged = r.converged && w.converged;
    return r;
}

bool start_wakes(Model& m, Vec& y, double lam, WakeIteration* info) {
    WakeIteration own;
    own.tol = 1e-6;
    own.maxit = 60;
    WakeIteration& w = info ? *info : own;
    if (m.wake.lines.empty()) return w.inflow = solve_inflow(m, y, lam);
    std::vector<WakePoint> p = wake_points(m, y, false);
    m.wake.stop();
    bool ok = solve_inflow(m, y, lam);
    if (!ok) return w.inflow = false;
    begin(m, y, p, lam);
    iterate(m, y, p, w, [&] { return ok = solve_inflow(m, y, lam); }, [] {});
    return w.inflow = ok;
}

}  // namespace rd
