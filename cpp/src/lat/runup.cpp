/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * runup.cpp - see runup.hpp.
 */
#include "lat/runup.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <utility>

#include <Eigen/Dense>
#include <Eigen/SparseLU>

namespace rd {
namespace lat {

namespace {

const double kPi = 3.141592653589793238463;

[[noreturn]] void fail(const std::string& msg) { throw std::runtime_error(msg); }

std::string num(double v) {
    char b[64];
    std::snprintf(b, sizeof b, "%.10g", v);
    return b;
}

// u_a - u_b of a link in [v, w, tz, b] at the point where the link acts
Eigen::Vector4d link_rel_real(const System& s, const Link& l, const Eigen::VectorXd& q) {
    Eigen::Vector4d d;
    for (int a = 0; a < 4; ++a) {
        d[a] = q[s.dof(l.a, a)];
        if (!l.b.ground()) d[a] -= q[s.dof(l.b, a)];
    }
    if (l.offset != 0.0) d = (lever(l.offset) * d).eval();
    return d;
}

// largest value of y in each bin, without the NaN values; NaN for a bin without a value
Eigen::VectorXd binned_max(const std::vector<int>& bin, const Eigen::VectorXd& y, int nbin) {
    Eigen::VectorXd out = Eigen::VectorXd::Constant(nbin, std::numeric_limits<double>::quiet_NaN());
    for (int i = 0; i < int(bin.size()); ++i) {
        const int k = bin[i];
        if (k < 0 || k >= nbin || std::isnan(y[i])) continue;
        if (std::isnan(out[k]) || y[i] > out[k]) out[k] = y[i];
    }
    return out;
}

// one section of the low-pass filter: y = b0 x + z1, z1 = b1 x - a1 y + z2, z2 = b2 x - a2 y
struct Section {
    double b0, b1, b2, a1, a2;
};

void run_sections(const std::vector<Section>& sos, std::vector<cplx>& x) {
    for (const Section& s : sos) {
        // steady state of the section for a constant input equal to the first value (each section has the gain 1
        // at zero frequency)
        cplx z1 = x[0] * (1.0 - s.b0), z2 = x[0] * (s.b2 - s.a2);
        for (cplx& v : x) {
            const cplx y = s.b0 * v + z1;
            z1 = s.b1 * v - s.a1 * y + z2;
            z2 = s.b2 * v - s.a2 * y;
            v = y;
        }
    }
}

}  // namespace

// ------------------------------------------------------------------------------------------------- schedule
void SpinProfile::prepare() {
    const size_t n = t.size();
    if (n < 2 || speed.size() != n) fail("speed schedule: at least two points, with one speed per time");
    for (size_t i = 0; i + 1 < n; ++i)
        if (!(t[i] < t[i + 1])) fail("speed schedule: the times must increase");
    acc_.assign(n, 0.0);
    phi_.assign(n, 0.0);
    phi_[0] = phi0;
    for (size_t i = 0; i + 1 < n; ++i) {
        acc_[i] = (speed[i + 1] - speed[i]) / (t[i + 1] - t[i]);
        const double tau = t[i + 1] - t[i];
        phi_[i + 1] = phi_[i] + speed[i] * tau + 0.5 * acc_[i] * tau * tau;
    }
}

void SpinProfile::at(double time, double& om, double& al, double& phi) const {
    const int n = int(t.size());
    if (time > t[n - 1] + 1e-9) {
        om = speed[n - 1];
        al = 0.0;
        phi = phi_[n - 1] + speed[n - 1] * (time - t[n - 1]);
        return;
    }
    int i = 0;
    while (i < n - 2 && time >= t[i + 1]) ++i;
    const double tau = time - t[i];
    om = speed[i] + acc_[i] * tau;
    al = acc_[i];
    phi = phi_[i] + speed[i] * tau + 0.5 * acc_[i] * tau * tau;
}

double SpinProfile::top_speed() const {
    double v = 0.0;
    for (double x : speed) v = std::max(v, std::fabs(x));
    return v;
}

SpinProfile body_profile(const SpinProfile& ref, const SpinTable& table) {
    SpinProfile out;
    const size_t n = ref.t.size();
    for (size_t i = 0; i < n; ++i) {
        out.t.push_back(ref.t[i]);
        out.speed.push_back(table.at(ref.speed[i]));
        if (i + 1 == n) break;
        const double w0 = ref.speed[i], w1 = ref.speed[i + 1], t0 = ref.t[i], t1 = ref.t[i + 1];
        if (w0 == w1) continue;
        std::vector<std::pair<double, double>> pts;  // time and spin speed at the speeds of the table in this interval
        for (size_t k = 0; k < table.speed.size(); ++k) {
            const double x = (table.speed[k] - w0) / (w1 - w0), tk = t0 + x * (t1 - t0);
            if (x > 0.0 && x < 1.0 && tk > t0 && tk < t1) pts.emplace_back(tk, table.spin[k]);
        }
        std::sort(pts.begin(), pts.end());
        for (const auto& pt : pts)
            if (pt.first > out.t.back()) {
                out.t.push_back(pt.first);
                out.speed.push_back(pt.second);
            }
    }
    out.prepare();
    return out;
}

BodyMotion::BodyMotion(const System& s, const SpinProfile& p) : ratio_(s.body_spin), index_(s.body_name.size(), -1) {
    for (int b : s.table_bodies) {
        index_[b] = int(profile_.size());
        profile_.push_back(body_profile(p, s.body_table[b]));
    }
}

void BodyMotion::at(int body, double time, double om, double al, double phi, double& w, double& a,
                    double& angle) const {
    if (index_[body] < 0) {
        w = ratio_[body] * om;
        a = ratio_[body] * al;
        angle = ratio_[body] * phi;
        return;
    }
    profile_[index_[body]].at(time, w, a, angle);
}

double BodyMotion::top(int body, double T, double top_reference) const {
    if (index_[body] < 0) return std::fabs(ratio_[body]) * top_reference;
    const SpinProfile& p = profile_[index_[body]];
    double w, a, angle;
    p.at(T, w, a, angle);
    double v = std::fabs(w);
    for (size_t i = 0; i < p.t.size(); ++i)
        if (p.t[i] <= T) v = std::max(v, std::fabs(p.speed[i]));
    return v;
}

int Records::find(const std::string& name) const {
    for (size_t i = 0; i < label.size(); ++i)
        if (label[i] == name) return int(i);
    return -1;
}

int Curves::find(const std::string& curve) const {
    for (size_t i = 0; i < name.size(); ++i)
        if (name[i] == curve) return int(i);
    return -1;
}

// ------------------------------------------------------------------------------------------------- outputs
void output_time(const System& s, const Output& o, const Eigen::VectorXd& q, const Eigen::VectorXd& v,
                 const Eigen::VectorXd& a, double speed, double& y, double& z) {
    if (o.kind == Output::LINK_FORCE || o.kind == Output::LINK_MOMENT || o.kind == Output::LINK_RELATIVE) {
        const Link& l = s.model.links[o.index];
        const Eigen::Vector4d d = link_rel_real(s, l, q);
        if (o.kind == Output::LINK_RELATIVE) {
            y = d[0];
            z = d[1];
            return;
        }
        const Eigen::Vector4d dv = link_rel_real(s, l, v);
        Mat4 K4, C4;
        l.matrices(speed, K4, C4);
        const int i = o.kind == Output::LINK_FORCE ? 0 : 2;
        y = K4.row(i).dot(d) + C4.row(i).dot(dv);
        z = K4.row(i + 1).dot(d) + C4.row(i + 1).dot(dv);
    } else if (o.kind == Output::DISPLACEMENT) {
        y = q[s.dof(o.at, 0)];
        z = q[s.dof(o.at, 1)];
    } else if (o.kind == Output::SENSOR) {
        const Sensor& sn = s.model.sensors[o.index];
        const Eigen::VectorXd& u = sn.quantity == Sensor::VELOCITY ? v : sn.quantity == Sensor::ACCELERATION ? a : q;
        y = u[s.dof(sn.at, 0)];
        z = u[s.dof(sn.at, 1)];
    } else {
        fail("the output '" + o.label + "' is not available in this analysis");
    }
}

// ------------------------------------------------------------------------------------------------- linear run-up
Records runup(const System& s, const SpinProfile& p, const std::vector<int>& unbalances,
              const std::vector<Output>& outputs, const RunupOptions& o, const Progress& progress) {
    const int n = s.n;
    const double dt = o.dt;
    if (!(dt > 0.0)) fail("run-up: the time step must be positive");
    if (o.every < 1) fail("run-up: a sample at least every step");
    const double T = std::isnan(o.T) ? p.end() : o.T;
    if (!(T > 0.0)) fail("run-up: the end time must be positive");
    const long nsteps = std::lround(T / dt);
    if (nsteps < 1) fail("run-up: the end time is shorter than one time step");
    const int nu = int(unbalances.size());
    std::vector<int> iy(nu), iz(nu), ub(nu);
    std::vector<double> U(nu), ph0(nu);
    for (int k = 0; k < nu; ++k) {
        const Unbalance& u = s.model.unbalances[unbalances[k]];
        iy[k] = s.dof(u.at, 0);
        iz[k] = s.dof(u.at, 1);
        U[k] = u.U;
        ph0[k] = u.phase;
        ub[k] = s.body(u.at.body);
    }
    const BodyMotion motion(s, p);
    auto force = [&](double time, double om, double al, double phi, Eigen::VectorXd& f) {
        f.setZero();
        for (int k = 0; k < nu; ++k) {
            double w, a_, ang;
            motion.at(ub[k], time, om, al, phi, w, a_, ang);
            const double c = std::cos(ang + ph0[k]), sn = std::sin(ang + ph0[k]);
            f[iy[k]] += U[k] * (w * w * c + a_ * sn);
            f[iz[k]] += U[k] * (w * w * sn - a_ * c);
        }
    };
    Records rec;
    const int nout = int(nsteps / o.every) + 1, no = int(outputs.size());
    rec.x = Eigen::MatrixXcd::Zero(nout, no);
    for (const Output& out : outputs) {
        rec.label.push_back(out.label);
        rec.role.push_back(Records::VECTOR);
    }
    for (int b : o.angle_bodies) rec.body.push_back(s.body_name.at(b));
    rec.body_angle.resize(o.angle_bodies.size());
    Eigen::VectorXd q = Eigen::VectorXd::Zero(n), v = Eigen::VectorXd::Zero(n), a = Eigen::VectorXd::Zero(n);
    Eigen::VectorXd f(n), rhs(n), qn(n), an(n), vn(n);
    double om, al, phi;
    p.at(0.0, om, al, phi);
    force(0.0, om, al, phi, f);
    if (f.cwiseAbs().maxCoeff() > 0.0) {  // acceleration that satisfies the equation at the start
        Eigen::SparseLU<SpMat, Eigen::COLAMDOrdering<int>> lm;
        lm.compute(s.M);
        if (lm.info() == Eigen::Success) a = lm.solve(f);
        if (lm.info() != Eigen::Success || !a.allFinite())
            fail("run-up: the force at the start is not zero and the mass matrix is singular (an unknown without mass "
                 "or inertia), so the acceleration at the start cannot be computed; start the schedule at rest with "
                 "a first interval at zero speed, or give every body its inertias");
    }
    auto sample = [&](int row, double time, double speed, double angle) {
        rec.t.push_back(time);
        rec.speed.push_back(speed);
        rec.angle.push_back(angle);
        for (size_t j = 0; j < o.angle_bodies.size(); ++j) {
            double w, a_, ang;
            motion.at(o.angle_bodies[j], time, speed, 0.0, angle, w, a_, ang);
            rec.body_angle[j].push_back(ang);
        }
        for (int j = 0; j < no; ++j) {
            double y, z;
            output_time(s, outputs[j], q, v, a, speed, y, z);
            rec.x(row, j) = cplx(y, z);
        }
    };
    sample(0, 0.0, om, phi);
    const double b = 0.25, g = 0.5;
    SpMat K = s.K0, C = s.C0, D, Keff;
    Eigen::SparseLU<SpMat, Eigen::COLAMDOrdering<int>> lu;
    bool analyzed = false;
    double w_fact = std::numeric_limits<double>::quiet_NaN();
    int row = 1;
    for (long k = 1; k <= nsteps; ++k) {
        const double t = double(k) * dt;
        p.at(t, om, al, phi);
        if (!(om == w_fact)) {
            if (s.speed_dependent()) s.KC(om, K, C);
            D = s.damping(C, om);
            Keff = K + (g / (b * dt)) * D + (1.0 / (b * dt * dt)) * s.M;
            Keff.makeCompressed();
            if (!analyzed || s.speed_dependent()) {
                lu.analyzePattern(Keff);
                analyzed = true;
            }
            lu.factorize(Keff);
            if (lu.info() != Eigen::Success) fail("run-up: the effective matrix is singular at the time " + num(t));
            w_fact = om;
        }
        force(t, om, al, phi, f);
        rhs = f + s.M * (q / (b * dt * dt) + v / (b * dt) + (0.5 / b - 1.0) * a) +
              D * ((g / (b * dt)) * q + (g / b - 1.0) * v + (dt * (0.5 * g / b - 1.0)) * a);
        qn = lu.solve(rhs);
        an = (qn - q) / (b * dt * dt) - v / (b * dt) - (0.5 / b - 1.0) * a;
        vn = v + dt * ((1.0 - g) * a + g * an);
        q = qn;
        v = vn;
        a = an;
        if (k % o.every == 0) sample(row++, t, om, phi);
        if (progress && k % 2000 == 0) progress(double(k) / double(nsteps));
    }
    return rec;
}

// ------------------------------------------------------------------------------------------------- filter
Eigen::VectorXcd lowpass(const Eigen::VectorXcd& x, double dt, double fc) {
    const int n = int(x.size()), pad = 15;
    if (n <= pad) fail("low-pass filter: the record must be longer than 15 samples");
    const double wn = fc * 2.0 * dt;  // corner frequency relative to half the sampling rate
    if (!(wn > 0.0 && wn < 1.0)) fail("low-pass filter: the corner frequency must be below half the sampling rate");
    // poles of the analog filter -exp(i pi m / 8), m = 1 and 3 with their conjugates, scaled to the corner frequency
    // (with the frequency warping of the bilinear transformation at the sampling rate 2); z = (4 + s) / (4 - s)
    const double warped = 4.0 * std::tan(kPi * wn / 2.0);
    std::vector<Section> sos;
    for (int m : {1, 3}) {
        const cplx pa = -warped * std::exp(cplx(0.0, kPi * m / 8.0));
        const cplx pz = (4.0 + pa) / (4.0 - pa);
        const cplx one_minus = -2.0 * pa / (4.0 - pa);  // 1 - pz without cancellation
        const double gain = std::norm(one_minus) / 4.0;  // (1 + a1 + a2) / 4: unit gain at zero frequency
        Section s;
        s.a1 = -2.0 * pz.real();
        s.a2 = std::norm(pz);
        s.b0 = gain;
        s.b1 = 2.0 * gain;
        s.b2 = gain;
        sos.push_back(s);
    }
    std::vector<cplx> e(n + 2 * pad);
    for (int i = 0; i < pad; ++i) {
        e[i] = 2.0 * x[0] - x[pad - i];
        e[pad + n + i] = 2.0 * x[n - 1] - x[n - 2 - i];
    }
    for (int i = 0; i < n; ++i) e[pad + i] = x[i];
    run_sections(sos, e);
    std::reverse(e.begin(), e.end());
    run_sections(sos, e);
    std::reverse(e.begin(), e.end());
    Eigen::VectorXcd y(n);
    for (int i = 0; i < n; ++i) y[i] = e[pad + i];
    return y;
}

// ------------------------------------------------------------------------------------------------- curves
Curves summarize(const Records& r, const CurveOptions& o) {
    const int ns = r.samples(), nrec = int(r.label.size());
    if (ns < 2) fail("curves: the records hold fewer than two samples");
    if (!(o.bin > 0.0)) fail("curves: the width of the speed bins must be positive");
    double hi = o.speed_max;
    if (std::isnan(hi)) {
        hi = 0.0;
        for (double v : r.speed) hi = std::max(hi, v);
    }
    // edges 0, bin, 2 bin, ... up to the first one above the largest speed: a sample on an edge belongs to the bin
    // above it, so the samples at the largest speed (a dwell at the top of a run-up, say) have a bin as well
    const int nedge = int(std::floor(hi / o.bin + 1e-9)) + 2;
    Curves c;
    for (int k = 0; k < nedge; ++k) c.edges.push_back(double(k) * o.bin);
    const int nbin = nedge - 1;
    // a sample on an edge belongs to the bin above it (within 1e-9 of a bin width)
    std::vector<int> bin(ns);
    for (int i = 0; i < ns; ++i)
        bin[i] = r.t[i] < o.t_from ? -1 : int(std::floor(r.speed[i] / o.bin + 1e-9));
    const double dt = r.t[1] - r.t[0];
    std::vector<char> lo(ns);
    for (int i = 0; i < ns; ++i)
        lo[i] = r.speed[i] < o.speed_1x_min || r.t[i] < r.t[0] + o.edge_time || r.t[i] > r.t[ns - 1] - o.edge_time;
    const double nan = std::numeric_limits<double>::quiet_NaN();
    std::vector<Eigen::VectorXd> cols;
    auto add = [&](const std::string& name, const Eigen::VectorXd& y) {
        c.name.push_back(name);
        cols.push_back(y);
    };
    Eigen::VectorXcd rot(ns);
    for (int i = 0; i < ns; ++i) rot[i] = std::exp(cplx(0.0, -r.angle[i]));
    std::vector<Eigen::VectorXcd> rot_body(r.body.size(), Eigen::VectorXcd(ns));
    for (size_t b = 0; b < r.body.size(); ++b)
        for (int i = 0; i < ns; ++i) rot_body[b][i] = std::exp(cplx(0.0, -r.body_angle[b][i]));
    std::vector<std::vector<int>> members(nbin);  // FIT: samples of each bin
    if (o.method == CurveOptions::FIT)
        for (int i = 0; i < ns; ++i)
            if (bin[i] >= 0 && bin[i] < nbin) members[bin[i]].push_back(i);
    // FIT: least squares of a0 + a1 e^(i phi) + a2 e^(-i phi) in each bin, with two more terms for the angle of each
    // recorded body; column 0 of the result is |a1| and column 1 + b the magnitude of the term e^(i angle of body b)
    const int nb = int(r.body.size()), nterm = 3 + 2 * nb;
    auto fit = [&](const Eigen::VectorXcd& x) {
        Eigen::MatrixXd amp = Eigen::MatrixXd::Constant(nbin, 1 + nb, nan);
        for (int k = 0; k < nbin; ++k) {
            const std::vector<int>& mk = members[k];
            if (int(mk.size()) < 8 + 8 * nb || 0.5 * (c.edges[k] + c.edges[k + 1]) < o.speed_1x_min) continue;
            Eigen::MatrixXcd A(mk.size(), nterm);
            Eigen::VectorXcd rhs(mk.size());
            for (size_t i = 0; i < mk.size(); ++i) {
                A(i, 0) = 1.0;
                A(i, 1) = std::conj(rot[mk[i]]);
                A(i, 2) = rot[mk[i]];
                for (int b = 0; b < nb; ++b) {
                    A(i, 3 + 2 * b) = std::conj(rot_body[b][mk[i]]);
                    A(i, 4 + 2 * b) = rot_body[b][mk[i]];
                }
                rhs[i] = x[mk[i]];
            }
            const Eigen::ColPivHouseholderQR<Eigen::MatrixXcd> qr(A);
            if (qr.rank() < nterm) continue;
            const Eigen::VectorXcd a = qr.solve(rhs);
            amp(k, 0) = std::abs(a[1]);
            for (int b = 0; b < nb; ++b) amp(k, 1 + b) = std::abs(a[3 + 2 * b]);
        }
        return amp;
    };
    for (int j = 0; j < nrec; ++j) {
        const Eigen::VectorXcd x = r.x.col(j);
        const std::string& name = r.label[j];
        if (r.role[j] == Records::ECCENTRICITY) {
            add(name + ".max", binned_max(bin, x.real(), nbin));
            add(name + ".min", -binned_max(bin, -x.real(), nbin));
            continue;
        }
        if (r.role[j] == Records::CONTACT) {
            add(name + ".max", binned_max(bin, x.real(), nbin));
            Eigen::VectorXd on(ns);
            for (int i = 0; i < ns; ++i) on[i] = x[i].real() > 1.0 ? 1.0 : 0.0;
            add(name + ".contact", binned_max(bin, on, nbin));
            continue;
        }
        add(name + ".max", binned_max(bin, x.cwiseAbs(), nbin));
        if (o.method == CurveOptions::FIT) {
            const Eigen::MatrixXd amp = fit(x);
            add(name + ".1x", amp.col(0));
            for (int b = 0; b < nb; ++b) add(name + ".1x." + r.body[b], amp.col(1 + b));
        } else {
            const double fc = o.w_lowpass / (2.0 * kPi);
            const Eigen::VectorXcd m0 = lowpass(x, dt, fc);
            const Eigen::VectorXcd d1 = lowpass(((x - m0).array() * rot.array()).matrix(), dt, fc);
            Eigen::VectorXd y1(ns), y0(ns);
            for (int i = 0; i < ns; ++i) {
                y1[i] = lo[i] ? nan : std::abs(d1[i]);
                y0[i] = lo[i] ? nan : std::abs(m0[i]);
            }
            add(name + ".1x", binned_max(bin, y1, nbin));
            add(name + ".0x", binned_max(bin, y0, nbin));
            for (size_t b = 0; b < r.body.size(); ++b) {
                const Eigen::VectorXcd db = lowpass(((x - m0).array() * rot_body[b].array()).matrix(), dt, fc);
                for (int i = 0; i < ns; ++i) y1[i] = lo[i] ? nan : std::abs(db[i]);
                add(name + ".1x." + r.body[b], binned_max(bin, y1, nbin));
            }
        }
    }
    c.y.resize(nbin, int(cols.size()));
    for (size_t j = 0; j < cols.size(); ++j) c.y.col(j) = cols[j];
    return c;
}

}  // namespace lat
}  // namespace rd
