// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026 RotorDyn Studio contributors
#include "mb/inflow.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

#include <Eigen/LU>

namespace rd {

namespace {

bool starts(const Rotor& rt) {
    return !rt.off &&
           (rt.inflow == INFLOW_UNIFORM || rt.inflow == INFLOW_ANNULUS || rt.inflow == INFLOW_PETERS_HE);
}

// loads and momentum rows of the points of a rotor at given induced velocities, for the state y of the blades
struct Points {
    const Model& m;
    Rotor rt;  // with the coefficients of the airfoil tables (no stall model)
    double lam;
    Eigen::Matrix3d Ch = Eigen::Matrix3d::Identity();
    Eigen::Vector3d xh = Eigen::Vector3d::Zero();
    std::vector<std::vector<double>> z;  // inputs of each point (AERO_NI)
    std::vector<double> states;          // zero wake states

    Points(const Model& m_, const Rotor& r, const Vec& y, double lam_) : m(m_), rt(r), lam(lam_) {
        rt.stall = STALL_NONE;
        states.assign(rt.inflow == INFLOW_PETERS_HE ? rt.wake.ntot : 0, 0.0);
        double hub[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        if (rt.hub >= 0) {
            const Node& n = m.nodes[rt.hub];
            Ch = n.Cref;
            xh = n.x0;
            for (int i = 0; i < 6 && !n.fixed; ++i) hub[i] = y[n.dof + i];
        }
        for (const AeroPoint& p : rt.points) {
            std::vector<double> q(AERO_NI, 0.0);
            for (int i = 0; i < 18; ++i) q[i] = y[m.elems[p.elem].dof + i];
            for (int i = 0; i < 6; ++i) q[20 + i] = hub[i];
            if (rt.pitch_dof >= 0) q[26] = y[rt.pitch_dof];
            z.push_back(q);
        }
    }
    AeroEval<double> eval(int k, double va, double vt) {
        z[k][18] = va;
        z[k][19] = vt;
        AeroEval<double> q;
        const AeroPoint& p = rt.points[k];
        const double* s = z[k].data();
        aero_eval<double>(rt, p, m.elems[p.elem], Ch, xh, s, s + 18, s + 20, s + 26, q,
                          states.empty() ? nullptr : states.data());
        return q;
    }
    double speed(const std::vector<int>& list, double va, double vt) {  // largest air speed of a list of points
        double W = 0.0;
        for (int k : list) W = std::max(W, eval(k, va, vt).W);
        return W;
    }
    // momentum equations of a list of points: axial and swirl
    void rows(const std::vector<int>& list, double va, double vt, double& axial, double& swirl) {
        axial = swirl = 0.0;
        for (int k : list) {
            const AeroEval<double> q = eval(k, va, vt);
            double out[AERO_NO];
            std::fill(out, out + AERO_NO, 0.0);
            aero_momentum_rows<double>(rt, rt.points[k], q, lam, z[k].data(), out);
            axial += out[12];
            swirl += out[13];
        }
    }
};

// Root of f nearest to zero on the side of the sign of f(0), for a function that falls at large arguments: steps of
// growing size until the sign changes, then the method of false position with the Illinois weights. Zero if f(0) = 0
// or without a change of sign.
template <class F>
double first_root(F f, double step) {
    double a = 0.0, fa = f(0.0);
    if (fa == 0.0 || !std::isfinite(fa) || !(step > 0.0)) return 0.0;
    const double side = fa > 0.0 ? 1.0 : -1.0;
    double b = 0.0, fb = fa;
    for (int k = 0; fb * side > 0.0; ++k) {
        if (k == 60) return 0.0;
        a = b;
        fa = fb;
        b += side * step;
        step *= 1.2;
        fb = f(b);
        if (!std::isfinite(fb)) return 0.0;
    }
    for (int k = 0; k < 60 && fb != 0.0 && std::fabs(b - a) > 1e-9 * std::fabs(b); ++k) {
        const double c = b - fb * (b - a) / (fb - fa), fc = f(c);
        if (fc * fb < 0.0) {
            a = b;
            fa = fb;
        } else {
            fa *= 0.5;
        }
        b = c;
        fb = fc;
    }
    return b;
}

// points of annulus j, or all points for the uniform model
std::vector<int> momentum_points(const Rotor& r, int j) {
    std::vector<int> list;
    for (int k = 0; k < int(r.points.size()); ++k)
        if (r.inflow == INFLOW_UNIFORM || r.points[k].station == j) list.push_back(k);
    return list;
}

// solution of the momentum equations of these points next to va, vt: Newton's method with updates of at most a tenth
// of the air speed at the blades. False if it does not converge, as on the way to the solution without air speed at
// the blades, where each update is half of the remaining air speed; va and vt are then left as they are
bool near_solution(Points& q, const std::vector<int>& list, double& va, double& vt) {
    const bool swirl = q.rt.inflow == INFLOW_ANNULUS;
    double a = va, t = vt;
    for (int it = 0; it < 30; ++it) {
        const double W = q.speed(list, a, t), h = 1e-6 * W;
        if (!(W > 0.0)) return false;
        double A, S, Aa, Sa, At, St;
        q.rows(list, a, t, A, S);
        q.rows(list, a + h, t, Aa, Sa);
        Eigen::Vector2d x(-A * h / (Aa - A), 0.0);
        if (swirl) {
            q.rows(list, a, t + h, At, St);
            Eigen::Matrix2d D;
            D << (Aa - A) / h, (At - A) / h, (Sa - S) / h, (St - S) / h;
            x = -(D.partialPivLu().solve(Eigen::Vector2d(A, S)));
        }
        if (!x.allFinite()) return false;
        const double big = x.cwiseAbs().maxCoeff();
        if (big > 0.1 * W) x *= 0.1 * W / big;
        a += x[0];
        t += x[1];
        if (big > 1e-7 * W) continue;
        va = a;
        vt = t;
        return true;
    }
    return false;
}

// induced velocity of the uniform model from zero; true if it satisfies its equation
bool start_uniform(Points& q, const std::vector<int>& all, double& va) {
    const Rotor& rt = q.rt;
    double T = 0.0, A, S, vt = 0.0;
    for (int k : all) T += q.lam * rt.points[k].weight * q.eval(k, 0.0, 0.0).dT;
    va = first_root([&](double v) { q.rows(all, v, 0.0, A, S); return A; },
                    0.125 * std::sqrt(std::fabs(T) / (2.0 * rt.rho * kPi * rt.R * rt.R)));
    return near_solution(q, all, va, vt);
}

// induced velocities of an annulus from zero; true if they satisfy its equations
bool start_annulus(Points& q, const std::vector<int>& list, double& va, double& vt) {
    const Rotor& rt = q.rt;
    double T0, Q0;
    q.rows(list, 0.0, 0.0, T0, Q0);
    const AeroEval<double> e = q.eval(list[0], 0.0, 0.0);
    // velocity of the momentum balance in still air, a scale of the search
    const double vh = std::sqrt(std::fabs(T0) / (4.0 * kPi * rt.rho * e.r * double(list.size()) / rt.NB));
    const double h = 1e-4 * e.W, lim = 0.3 * e.W;  // the swirl of blades that turn the air with them is e.Vt
    va = vt = 0.0;
    for (int it = 0; it < 20; ++it) {
        const double va0 = va, vt0 = vt;
        double A, S0, S1;
        va = first_root([&](double v) { q.rows(list, v, vt, A, S0); return A; }, 0.125 * vh);
        if (!rt.swirl || va == 0.0 || h == 0.0) break;
        q.rows(list, va, vt, A, S0);
        q.rows(list, va, vt + h, A, S1);
        vt = S1 < S0 ? vt - S0 * h / (S1 - S0) : S0 > 0.0 ? lim : -lim;
        vt = std::min(std::max(vt, -lim), lim);
        if (std::fabs(va - va0) <= 1e-3 * e.W && std::fabs(vt - vt0) <= 1e-3 * e.W) break;
    }
    return near_solution(q, list, va, vt);
}

}  // namespace

void start_inflow(const Model& m, Vec& y, double lam, bool at_rest, bool in_step) {
    for (const Rotor& r : m.rotors) {
        if (!starts(r) || lam == 0.0 || !y.segment(r.dof, r.ninflow()).isZero(0.0)) continue;
        if (in_step && r.inflow == INFLOW_PETERS_HE) continue;
        if (at_rest) {
            for (const AeroPoint& p : r.points) {
                const GebElement& e = m.elems[p.elem];
                if (!y.segment<6>(e.dof + 12).isZero(0.0)) continue;
                const Eigen::Matrix3d R = rotmat(Eigen::Vector3d(y.segment<3>(e.dof + 3))) * e.Cref * e.R0;
                const Eigen::Vector3d x = e.rc + y.segment<3>(e.dof);
                Vec6 v;
                v << R.transpose() * (m.va + m.wa.cross(x)), R.transpose() * m.wa;
                Vec6 ph = e.Minv.partialPivLu().solve(v);
                if (e.spatial) ph << R * Eigen::Vector3d(ph.head<3>()), R * Eigen::Vector3d(ph.tail<3>());
                y.segment<6>(e.dof + 12) = ph;
            }
        }
        Points q(m, r, y, lam);
        if (r.inflow == INFLOW_ANNULUS) {
            for (int j = 0; j < r.npb; ++j)
                start_annulus(q, momentum_points(r, j), y[r.dof + 2 * j], y[r.dof + 2 * j + 1]);
            continue;
        }
        if (r.inflow == INFLOW_UNIFORM) {
            start_uniform(q, momentum_points(r, 0), y[r.dof]);
            continue;
        }
        double T = 0.0;
        for (int k = 0; k < int(r.points.size()); ++k) T += lam * r.points[k].weight * q.eval(k, 0.0, 0.0).dT;
        const double c = T / (2.0 * r.rho * kPi * r.R * r.R);
        const double V = -(q.Ch * r.a0).dot(r.v_air - m.va), d = 0.25 * V * V + std::fabs(c);
        double v;
        if (T >= 0.0)
            v = -0.5 * V + std::sqrt(0.25 * V * V + c);
        else if (V > 0.0)
            v = 0.25 * V * V + c >= 0.0 ? -0.5 * V + std::sqrt(0.25 * V * V + c) : -0.5 * V;
        else
            v = -(0.5 * V + std::sqrt(d));
        y[r.dof] = v / std::sqrt(3.0);
    }
}

bool solve_inflow(const Model& m, Vec& y, double lam) {
    std::vector<int> idx;
    for (const Rotor& rt : m.rotors)
        for (int i = 0; i < rt.ninflow(); ++i) idx.push_back(rt.dof + i);
    for (const Rotor& rt : m.rotors)
        for (int i = 0; i < rt.nstall() * int(rt.points.size()); ++i) idx.push_back(rt.sdof + i);
    const int n = int(idx.size());
    if (n == 0) return true;
    start_inflow(m, y, lam, false);
    std::vector<int> pos(m.ndof, -1);
    for (int i = 0; i < n; ++i) pos[idx[i]] = i;
    // states of a Peters-He wake that turn with the rotor: rate of state k = factor x state partner
    std::vector<int> partner(m.ndof, -1);
    std::vector<double> factor(m.ndof, 0.0);
    bool turning = false;
    for (const Rotor& rt : m.rotors) {
        if (rt.inflow != INFLOW_PETERS_HE) continue;
        Points q(m, rt, y, lam);
        double speed = 0.0;  // of the blades relative to the air, from the mean over the points
        for (int k = 0; k < int(rt.points.size()); ++k) {
            const AeroEval<double> a = q.eval(k, 0.0, 0.0);
            speed += a.Vt / a.r / double(rt.points.size());
        }
        speed -= rt.sense * m.wa.dot(q.Ch * rt.a0);
        const PetersHeWake& w = rt.wake;
        for (int k = w.off; k < w.ncos; ++k) {
            if (w.m[k] % rt.NB != 0 || std::fabs(speed) <= 1e-12 * m.wa.norm() || speed == 0.0) continue;
            const int c = rt.dof + k, s = rt.dof + w.ncos + k - w.off;
            partner[c] = s;
            factor[c] = -w.m[k] * speed;
            partner[s] = c;
            factor[s] = w.m[k] * speed;
            turning = true;
        }
    }
    const bool wakes = !m.wake.lines.empty();  // regular equations, more unknowns
    Vec yd = Vec::Zero(m.ndof);
    for (int it = 0; it < 50; ++it) {
        Vec r;
        Triplets trip;
        if (turning)
            for (int k = 0; k < m.ndof; ++k)
                if (partner[k] >= 0) yd[k] = factor[k] * y[partner[k]];
        assemble(m, y, y, yd, 1.0, 1.0, 0.0, lam, r, &trip);
        Eigen::MatrixXd J = Eigen::MatrixXd::Zero(n, n);
        Vec rs(n);
        for (const auto& t : trip)
            if (pos[t.row()] >= 0 && pos[t.col()] >= 0) J(pos[t.row()], pos[t.col()]) += t.value();
        for (int i = 0; i < n; ++i) rs[i] = r[idx[i]];
        if (turning) {
            Vec r1;
            Triplets rates;
            assemble(m, y, y, yd, 0.0, 0.0, 1.0, lam, r1, &rates);
            for (const auto& t : rates)
                if (pos[t.row()] >= 0 && partner[t.col()] >= 0)
                    J(pos[t.row()], pos[partner[t.col()]]) += t.value() * factor[t.col()];
        }
        Vec dx = wakes ? Vec(J.partialPivLu().solve(-rs)) : Vec(J.fullPivLu().solve(-rs));
        if (wakes) {
            Vec dy = Vec::Zero(m.ndof);
            for (int i = 0; i < n; ++i) dy[idx[i]] = dx[i];
            dx *= wake_step(m, y, dy);
        }
        double xmax = 1.0, dmax = 0.0;
        for (int i = 0; i < n; ++i) {
            y[idx[i]] += dx[i];
            xmax = std::max(xmax, std::fabs(y[idx[i]]));
            dmax = std::max(dmax, std::fabs(dx[i]));
        }
        if (!std::isfinite(dmax)) return false;
        if (dmax <= 1e-12 * xmax) return true;
    }
    return false;
}

bool correct_inflow(const Model& m, const Vec& y0, const Vec& dy, double lam, Vec& y, Vec& d) {
    bool any = false;
    for (const Rotor& r : m.rotors) {
        if (r.off || (r.inflow != INFLOW_UNIFORM && r.inflow != INFLOW_ANNULUS)) continue;
        const int nu = r.inflow == INFLOW_ANNULUS ? 2 : 1;
        if (dy.segment(r.dof, r.ninflow()).isZero(0.0)) continue;
        Points now(m, r, y, lam);
        for (int j = 0; j < r.ninflow() / nu; ++j) {
            const int k = r.dof + nu * j;
            const std::vector<int> list = momentum_points(r, j);
            const double W = now.speed(list, 0.0, 0.0);
            if (W == 0.0 || dy.segment(k, nu).cwiseAbs().maxCoeff() <= 0.02 * W) continue;
            double va = y0[k], vt = nu == 2 ? y0[k + 1] : 0.0;
            if (!near_solution(now, list, va, vt) &&
                !(nu == 2 ? start_annulus(now, list, va, vt) : start_uniform(now, list, va)))
                continue;
            if (!any) d = Vec::Zero(m.ndof);
            any = true;
            d[k] = va - y[k];
            if (nu == 2) d[k + 1] = vt - y[k + 1];
        }
    }
    if (any) y += d;
    return any;
}

void clear_inflow(const Model& m, Vec& y) {
    for (const Rotor& rt : m.rotors)
        if (starts(rt)) y.segment(rt.dof, rt.ninflow()).setZero();
}

}  // namespace rd
