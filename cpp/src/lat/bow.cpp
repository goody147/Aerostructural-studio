/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * bow.cpp - shaft bow of the lateral model (bow.hpp).
 */
#include "lat/bow.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <set>
#include <stdexcept>

#include <Eigen/SparseLU>

namespace rd {
namespace lat {

namespace {

typedef std::complex<double> cplx;
const double kPi = 3.141592653589793238463;

[[noreturn]] void fail(const std::string& msg) { throw std::runtime_error(msg); }

std::string sci(double v) {
    char buf[32];
    std::snprintf(buf, sizeof(buf), "%.1e", v);
    return buf;
}

}  // namespace

std::vector<double> element_EI(const System& s, int body) {
    if (body < 0 || body >= int(s.model.shafts.size())) fail("the bow needs a shaft");
    const Shaft& b = s.model.shafts[body];
    const std::vector<double>& xs = s.body_x[body];
    std::vector<const Segment*> segs;
    for (const Segment& sg : b.segments) segs.push_back(&sg);
    std::stable_sort(segs.begin(), segs.end(), [](const Segment* p, const Segment* q) { return p->x0 < q->x0; });
    std::vector<double> out(xs.size() - 1, 0.0);
    for (size_t e = 0; e + 1 < xs.size(); ++e) {
        const double xm = 0.5 * (xs[e] + xs[e + 1]);
        const Segment* sel = nullptr;
        for (const Segment* sg : segs)
            if (sg->x0 - 1e-12 <= xm && xm <= sg->x1 + 1e-12) {
                sel = sg;
                break;
            }
        if (!sel) fail("shaft '" + b.name + "': no segment at the middle of an element");
        out[e] = s.model.materials[sel->material].E * (std::isnan(sel->Ik) ? sel->I : sel->Ik);
    }
    return out;
}

Eigen::VectorXd curvature_load(const System& s, int body, const std::vector<double>& kappa_y,
                               const std::vector<double>& kappa_z) {
    Eigen::VectorXd f = Eigen::VectorXd::Zero(s.n);
    const std::vector<double> EI = element_EI(s, body);
    const std::vector<int>& nodes = s.body_nodes[body];
    const std::vector<double>* kap[2] = {&kappa_y, &kappa_z};
    for (int plane = 0; plane < 2; ++plane) {
        if (kap[plane]->empty()) continue;
        if (kap[plane]->size() != EI.size())
            fail("the curvature of shaft '" + s.body_name[body] + "' needs one value per element (" +
                 std::to_string(EI.size()) + ")");
        for (size_t e = 0; e < EI.size(); ++e) {
            const double m = EI[e] * (*kap[plane])[e];
            f(NDOF * nodes[e] + 2 + plane) -= m;
            f(NDOF * nodes[e + 1] + 2 + plane) += m;
        }
    }
    return f;
}

struct StaticSolver::Data {
    SpMat K;
    Eigen::VectorXd d;
    Eigen::SparseLU<SpMat, Eigen::COLAMDOrdering<int>> lu;
};

StaticSolver::StaticSolver(const System& s, double speed) : d_(new Data) {
    SpMat& K = d_->K;
    SpMat C;
    s.KC(speed, K, C);
    const int n = s.n;
    Eigen::VectorXd& d = d_->d;
    d.resize(n);
    for (int i = 0; i < n; ++i) d(i) = std::sqrt(std::fabs(K.coeff(i, i)));
    if ((d.array() == 0.0).any())
        fail("the stiffness matrix has an unknown without stiffness: the model needs supports to the ground");
    // symmetric scaling (stiff pins next to soft shafts)
    SpMat Ks = K;
    for (int k = 0; k < Ks.outerSize(); ++k)
        for (SpMat::InnerIterator it(Ks, k); it; ++it) it.valueRef() = it.value() / (d(it.row()) * d(it.col()));
    if (n <= 3000) {
        const Eigen::MatrixXd dense = Eigen::MatrixXd(Ks);
        const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(0.5 * (dense + dense.transpose()),
                                                                 Eigen::EigenvaluesOnly);
        const double lmin = es.eigenvalues()(0);
        if (es.info() != Eigen::Success || !(lmin >= 1e-11))
            fail("the stiffness matrix is singular (smallest scaled eigenvalue " + sci(lmin) +
                 "): a body has no path to the ground; a static bow needs supports");
    }
    Ks.makeCompressed();
    d_->lu.compute(Ks);
    if (d_->lu.info() != Eigen::Success)
        fail("the stiffness matrix is singular: the model needs supports to the ground");
}

Eigen::VectorXd StaticSolver::solve(const Eigen::VectorXd& f) const {
    const Eigen::VectorXd& d = d_->d;
    const Eigen::VectorXd fs = (f.array() / d.array()).matrix();
    const Eigen::VectorXd q = (d_->lu.solve(fs).array() / d.array()).matrix();
    const double res = ((d_->K * q - f).array() / d.array()).matrix().norm();
    if (d_->lu.info() != Eigen::Success || !q.allFinite() || res > std::sqrt(1e-13) * std::max(fs.norm(), 1e-300))
        fail("the static solution failed (residual " + sci(res) + "): singular stiffness or no supports");
    return q;
}

Eigen::VectorXd static_solve(const System& s, const Eigen::VectorXd& f, double speed) {
    return StaticSolver(s, speed).solve(f);
}

std::vector<double> lumped_masses(const System& s, int body) {
    const std::vector<int>& nd = s.body_nodes[body];
    std::set<int> cols;
    for (int i : nd) cols.insert(NDOF * i);
    std::vector<double> m(nd.size(), 0.0);
    for (size_t a = 0; a < nd.size(); ++a)
        for (int j : cols) m[a] += s.M.coeff(NDOF * nd[a], j);
    return m;
}

EquivalentUnbalance equivalent_unbalance(const System& s, const Eigen::VectorXd& q, int body) {
    EquivalentUnbalance out;
    const std::vector<int>& nd = s.body_nodes[body];
    out.x = s.body_x[body];
    out.m = lumped_masses(s, body);
    for (size_t a = 0; a < nd.size(); ++a) {
        const cplx u = out.m[a] * cplx(q(NDOF * nd[a]), q(NDOF * nd[a] + 1));
        out.U.push_back(u);
        out.U_total += u;
        out.U_abs_sum += std::abs(u);
    }
    return out;
}

Eigen::VectorXcd bow_force(const System& s, const Eigen::VectorXd& f, double phase, double& ratio) {
    std::set<double> ratios;
    for (size_t b = 0; b < s.body_nodes.size(); ++b) {
        bool loaded = false;
        for (int nd : s.body_nodes[b])
            for (int a = 0; a < NDOF; ++a) loaded = loaded || f(NDOF * nd + a) != 0.0;
        if (loaded && !s.body_table[b].empty())
            fail("the bowed bodies must have a speed ratio; '" + s.body_name[b] + "' has a spin table");
        if (loaded) ratios.insert(s.body_spin[b]);
    }
    if (ratios.size() != 1 || ratios.count(0.0))
        fail("the bowed bodies must have one common speed ratio that is not zero");
    ratio = *ratios.begin();
    const double sgn = ratio > 0 ? 1.0 : -1.0;
    const cplx ph = std::exp(cplx(0.0, phase));
    Eigen::VectorXcd F = Eigen::VectorXcd::Zero(s.n);
    // the rotor axes are turned by sgn w t about x: the amplitude along y is (f_y + i sgn f_z) e^(i phase), and the
    // amplitude along z is -i sgn times it
    for (int nd = 0; nd < s.nnode; ++nd)
        for (int a = 0; a < 2; ++a) {  // (v, w) and (tz, b)
            const cplx c = cplx(f(NDOF * nd + 2 * a), sgn * f(NDOF * nd + 2 * a + 1)) * ph;
            F(NDOF * nd + 2 * a) = c;
            F(NDOF * nd + 2 * a + 1) = cplx(0.0, -sgn) * c;
        }
    return F;
}

Response bow_response(const System& s, const std::vector<double>& speeds, const Eigen::VectorXd& f, double phase,
                      const std::vector<int>& unbalances) {
    double ratio = 0.0;
    const Eigen::VectorXcd F = bow_force(s, f, phase, ratio);
    Response r;
    r.sys = &s;
    r.speed = speeds;
    r.w.assign(speeds.size(), 0.0);
    r.Q = Eigen::MatrixXcd::Zero(speeds.size(), s.n);
    for (size_t k = 0; k < speeds.size(); ++k) {
        r.w[k] = std::fabs(ratio) * speeds[k];
        Eigen::VectorXcd Fk = F;
        if (!unbalances.empty()) {
            Eigen::VectorXcd fu;
            double wu = 0.0;
            unbalance_force(s, speeds[k], unbalances, fu, wu);
            if (std::fabs(wu - r.w[k]) > 1e-9 * std::max(r.w[k], 1.0))
                fail("the unbalances and the bow must be on bodies with speed ratios of the same magnitude");
            Fk += fu;
        }
        r.Q.row(k) = s.solve_harmonic(r.w[k], speeds[k], Fk).transpose();
    }
    return r;
}

Eigen::MatrixXcd relative_response(const Response& r, const Eigen::VectorXd& q_bow, double phase, double ratio) {
    const cplx ph = std::exp(cplx(0.0, phase));
    const double sgn = ratio > 0 ? 1.0 : -1.0;
    Eigen::RowVectorXcd B(q_bow.size());
    for (int nd = 0; nd < int(q_bow.size()) / NDOF; ++nd)
        for (int a = 0; a < 2; ++a) {
            const cplx c = cplx(q_bow(NDOF * nd + 2 * a), sgn * q_bow(NDOF * nd + 2 * a + 1)) * ph;
            B(NDOF * nd + 2 * a) = c;
            B(NDOF * nd + 2 * a + 1) = cplx(0.0, -sgn) * c;
        }
    return r.Q.rowwise() - B;
}

std::vector<Margin> clearance_margins(const std::vector<double>& x, const std::vector<double>& v,
                                      const std::vector<double>& w, const std::vector<Clearance>& clearances) {
    std::vector<double> amp(x.size());
    for (size_t i = 0; i < x.size(); ++i) amp[i] = std::hypot(v[i], w[i]);
    std::vector<Margin> out;
    for (const Clearance& c : clearances) {
        Margin m;
        m.name = c.name;
        m.x = c.x;
        m.bow = interpolate(c.x, x, amp);
        m.clearance = c.clearance;
        m.margin = c.clearance - m.bow;
        m.ratio = c.clearance != 0.0 ? m.bow / c.clearance : std::numeric_limits<double>::infinity();
        out.push_back(m);
    }
    std::stable_sort(out.begin(), out.end(), [](const Margin& a, const Margin& b) { return a.margin < b.margin; });
    return out;
}

}  // namespace lat
}  // namespace rd
