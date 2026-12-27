/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * system.cpp - lateral model checks, mesh and global matrices (model.hpp, system.hpp).
 */
#include "lat/system.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <set>

#include <Eigen/SparseLU>

namespace rd {
namespace lat {

typedef std::complex<double> cplx;

namespace {

[[noreturn]] void fail(const std::string& msg) { throw std::runtime_error(msg); }

std::string num(double v) {
    char b[64];
    std::snprintf(b, sizeof b, "%.10g", v);
    return b;
}

// nearest multiple of 1e-10 (the decimal rounding of the exact value, as a correctly rounded "%.10f")
double round10(double x) {
    if (!(std::fabs(x) < 1e15)) return x;
    char b[64];
    std::snprintf(b, sizeof b, "%.10f", x);
    return std::strtod(b, nullptr);
}

}  // namespace

// ------------------------------------------------------------------------------------------------- model
double Shaft::x0() const {
    double v = segments.at(0).x0;
    for (const Segment& s : segments) v = std::min(v, s.x0);
    return v;
}

double Shaft::x1() const {
    double v = segments.at(0).x1;
    for (const Segment& s : segments) v = std::max(v, s.x1);
    return v;
}

bool Link::coupled() const {
    for (const Mat4* m : {&K, &C})
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j)
                if ((i < 2) != (j < 2) && (*m)(i, j) != 0.0) return true;
    return false;
}

bool PowerLaw::empty() const {
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j)
            if (has_k[i][j] || has_c[i][j]) return false;
    return true;
}

double PowerLaw::scale(double speed) const { return std::pow(std::fabs(speed) / speed_ref, exponent); }

double SpinTable::at(double reference) const { return interpolate(reference, speed, spin); }

void Link::matrices(double speed, Mat4& Kout, Mat4& Cout, bool with_power) const {
    Kout = K;
    Cout = C;
    if (!power.empty()) {
        const double sc = with_power ? power.scale(speed) : 0.0;
        for (int i = 0; i < 2; ++i)
            for (int j = 0; j < 2; ++j) {
                if (power.has_k[i][j]) Kout(i, j) = sc * power.k(i, j);
                if (power.has_c[i][j]) Cout(i, j) = sc * power.c(i, j);
            }
    }
    if (table.empty()) return;
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j) {
            if (!table.k[i][j].empty()) Kout(i, j) = interpolate(speed, table.speed, table.k[i][j]);
            if (!table.c[i][j].empty()) Cout(i, j) = interpolate(speed, table.speed, table.c[i][j]);
        }
}

Mat4 lever(double d) {
    Mat4 T = Mat4::Identity();
    T(0, 2) = d;
    T(1, 3) = d;
    return T;
}

double interpolate(double x, const std::vector<double>& xs, const std::vector<double>& ys) {
    if (x <= xs.front()) return ys.front();
    if (x >= xs.back()) return ys.back();
    for (size_t i = 0; i + 1 < xs.size(); ++i)
        if (xs[i] <= x && x <= xs[i + 1]) {
            const double t = (x - xs[i]) / (xs[i + 1] - xs[i]);
            return ys[i] + t * (ys[i + 1] - ys[i]);
        }
    return ys.back();
}

void Model::validate() const {
    std::set<std::string> names;
    for (const Shaft& b : shafts)
        if (!names.insert(b.name).second) fail("two bodies are named '" + b.name + "'");
    for (const PointBody& p : points)
        if (!names.insert(p.name).second) fail("two bodies are named '" + p.name + "'");
    auto shaft = [&](const std::string& name) -> const Shaft* {
        for (const Shaft& b : shafts)
            if (b.name == name) return &b;
        return nullptr;
    };
    auto check = [&](const Ref& r, const std::string& what) {
        if (r.ground()) return;
        if (!names.count(r.body)) fail(what + " refers to the unknown body '" + r.body + "'");
        if (const Shaft* b = shaft(r.body)) {
            if (!r.has_x) fail(what + ": a station x is required on the shaft '" + b->name + "'");
            if (!(b->x0() - 1e-12 <= r.x && r.x <= b->x1() + 1e-12))
                fail(what + ": x = " + num(r.x) + " is outside the shaft '" + b->name + "' (" + num(b->x0()) + " to " +
                     num(b->x1()) + ")");
        }
    };
    auto check_spin = [&](const std::string& name, double ratio, const SpinTable& t) {
        if (t.empty()) return;
        if (ratio != 0.0) fail("body '" + name + "' has a speed ratio and a spin table; one of them is allowed");
        if (t.spin.size() != t.speed.size()) fail("body '" + name + "': the spin table has not one spin per speed");
        for (size_t i = 0; i + 1 < t.speed.size(); ++i)
            if (!(t.speed[i] < t.speed[i + 1])) fail("body '" + name + "': the speeds of the spin table must increase");
    };
    for (const Shaft& b : shafts) check_spin(b.name, b.speed_ratio, b.spin_table);
    for (const PointBody& p : points) check_spin(p.name, p.speed_ratio, p.spin_table);
    for (const Shaft& b : shafts) {
        if (b.segments.empty()) fail("shaft '" + b.name + "' has no segment");
        if (!(b.h > 0.0)) fail("shaft '" + b.name + "': the element length must be positive");
        std::vector<const Segment*> segs;
        for (const Segment& s : b.segments) {
            if (s.material < 0 || s.material >= int(materials.size()))
                fail("shaft '" + b.name + "': a segment has no material");
            if (!(s.x1 > s.x0)) fail("shaft '" + b.name + "': a segment ends before it starts");
            segs.push_back(&s);
        }
        std::stable_sort(segs.begin(), segs.end(), [](const Segment* p, const Segment* q) { return p->x0 < q->x0; });
        for (size_t i = 0; i + 1 < segs.size(); ++i)
            if (std::fabs(segs[i]->x1 - segs[i + 1]->x0) > 1e-9)
                fail("shaft '" + b.name + "': gap or overlap between segments at x = " + num(segs[i]->x1));
    }
    for (const Disk& d : disks) {
        check(d.at, "disk '" + d.name + "'");
        if (d.at.ground() || !shaft(d.at.body))
            fail("disk '" + d.name + "' must be on a shaft (give the mass of a point body in its definition)");
    }
    for (const Link& l : links) {
        if (l.a.ground()) fail("link '" + l.name + "': point a cannot be the ground");
        check(l.a, "link '" + l.name + "'");
        check(l.b, "link '" + l.name + "'");
        if (!l.table.empty()) {
            const size_t m = l.table.speed.size();
            for (size_t i = 0; i + 1 < m; ++i)
                if (!(l.table.speed[i] < l.table.speed[i + 1]))
                    fail("link '" + l.name + "': the speeds of the table must increase");
            for (int i = 0; i < 2; ++i)
                for (int j = 0; j < 2; ++j)
                    for (const std::vector<double>* v : {&l.table.k[i][j], &l.table.c[i][j]})
                        if (!v->empty() && v->size() != m)
                            fail("link '" + l.name + "': a table column has not one value per speed");
        }
        if (!l.power.empty()) {
            if (!(l.power.speed_ref > 0.0) || !(l.power.exponent > 0.0))
                fail("link '" + l.name + "': the power law needs a positive reference speed and a positive exponent");
            for (int i = 0; i < 2; ++i)
                for (int j = 0; j < 2; ++j)
                    if ((l.power.has_k[i][j] && !l.table.k[i][j].empty()) ||
                        (l.power.has_c[i][j] && !l.table.c[i][j].empty()))
                        fail("link '" + l.name + "': a coefficient is given by the speed table and by the power law");
        }
    }
    for (const Unbalance& u : unbalances) {
        if (u.at.ground()) fail("unbalance '" + u.name + "' has no point");
        check(u.at, "unbalance '" + u.name + "'");
    }
    for (const Sensor& s : sensors) {
        if (s.at.ground()) fail("sensor '" + s.name + "' has no point");
        check(s.at, "sensor '" + s.name + "'");
    }
}

// ------------------------------------------------------------------------------------------------- matrices
SpMat Accumulator::sparse() const {
    const int n = int(cols_.size());
    SpMat A(n, n);
    std::vector<int> nnz(n);
    for (int j = 0; j < n; ++j) nnz[j] = int(cols_[j].size());
    A.reserve(nnz);
    for (int j = 0; j < n; ++j)
        for (const auto& kv : cols_[j]) A.insert(kv.first, j) = kv.second;
    A.makeCompressed();
    return A;
}

void beam_element(double EI, double kGA, double m, double rI, double L, Mat4& K, Mat4& M) {
    const double ph = 12.0 * EI / (kGA * L * L);
    const double c = EI / ((1.0 + ph) * std::pow(L, 3));
    K << 12.0, 6.0 * L, -12.0, 6.0 * L,
         6.0 * L, (4.0 + ph) * L * L, -6.0 * L, (2.0 - ph) * L * L,
         -12.0, -6.0 * L, 12.0, -6.0 * L,
         6.0 * L, (2.0 - ph) * L * L, -6.0 * L, (4.0 + ph) * L * L;
    K *= c;
    M << 156.0, 22.0 * L, 54.0, -13.0 * L,
         22.0 * L, 4.0 * L * L, 13.0 * L, -3.0 * L * L,
         54.0, 13.0 * L, 156.0, -22.0 * L,
         -13.0 * L, -3.0 * L * L, -22.0 * L, 4.0 * L * L;
    M *= m * L / 420.0;
    M(1, 1) += rI * L / 2.0;
    M(3, 3) += rI * L / 2.0;
}

std::vector<double> grid(double x0, double x1, double h, const std::vector<double>& stations) {
    std::set<double> s = {round10(x0), round10(x1)};
    for (double v : stations) s.insert(round10(v));
    std::vector<double> xs;  // stations that nearly coincide are one: an element between them would be far too stiff
    for (double v : s)
        if (xs.empty() || v - xs.back() > 1e-7 * h) xs.push_back(v);
    if (xs.size() > 1) xs.back() = *s.rbegin();
    std::vector<double> out = {xs[0]};
    for (size_t i = 0; i + 1 < xs.size(); ++i) {
        const double a = xs[i], b = xs[i + 1];
        const int ne = std::max(1, int(std::nearbyint((b - a) / h)));  // ties to the even number
        for (int k = 0; k < ne; ++k) out.push_back(a + (b - a) * double(k + 1) / double(ne));
    }
    for (double& x : out) x = round10(x);
    return out;
}

System::System(const Model& mdl, double tol_station) : model(mdl), tol_(tol_station) {
    model.validate();
    std::map<std::string, std::vector<double>> st;  // stations referred to, per shaft
    auto add = [&](const Ref& r) {
        if (!r.ground() && r.has_x) st[r.body].push_back(r.x);
    };
    for (const Disk& d : model.disks) add(d.at);
    for (const Link& l : model.links) {
        add(l.a);
        add(l.b);
    }
    for (const Unbalance& u : model.unbalances) add(u.at);
    for (const Sensor& s : model.sensors) add(s.at);
    for (const Shaft& b : model.shafts) {
        std::vector<double> stations;
        for (const Segment& s : b.segments) {
            stations.push_back(s.x0);
            stations.push_back(s.x1);
        }
        const auto it = st.find(b.name);
        if (it != st.end()) stations.insert(stations.end(), it->second.begin(), it->second.end());
        stations.insert(stations.end(), b.extra_stations.begin(), b.extra_stations.end());
        const std::vector<double> xs = grid(b.x0(), b.x1(), b.h, stations);
        std::vector<int> nodes;
        for (double x : xs) {
            nodes.push_back(int(node_x.size()));
            node_body.push_back(int(body_name.size()));
            node_x.push_back(x);
        }
        body_name.push_back(b.name);
        body_role.push_back(b.role);
        body_spin.push_back(b.spin_table.empty() ? b.speed_ratio : std::numeric_limits<double>::quiet_NaN());
        body_table.push_back(b.spin_table);
        body_nodes.push_back(nodes);
        body_x.push_back(xs);
    }
    for (const PointBody& p : model.points) {
        body_nodes.push_back({int(node_x.size())});
        body_x.push_back({p.x});
        node_body.push_back(int(body_name.size()));
        node_x.push_back(p.x);
        body_name.push_back(p.name);
        body_role.push_back(p.role);
        body_spin.push_back(p.spin_table.empty() ? p.speed_ratio : std::numeric_limits<double>::quiet_NaN());
        body_table.push_back(p.spin_table);
    }
    nnode = int(node_x.size());
    n = NDOF * nnode;
    std::vector<int> table_of(body_name.size(), -1);  // index into table_bodies
    for (size_t b = 0; b < body_name.size(); ++b)
        if (!body_table[b].empty()) {
            table_of[b] = int(table_bodies.size());
            table_bodies.push_back(int(b));
        }

    Accumulator Ma(n), Ka(n), Ca(n), Ga(n);
    std::vector<Accumulator> Gta(table_bodies.size(), Accumulator(n));
    auto gyro = [&](Accumulator& A, int node, double ip) {
        const int tz = NDOF * node + 2, b = NDOF * node + 3;
        A.add(tz, b, ip);
        A.add(b, tz, -ip);
    };
    auto lump = [&](int node, double m, double it, double ip, int body) {
        const int i = NDOF * node;
        Ma.add(i, i, m);
        Ma.add(i + 1, i + 1, m);
        Ma.add(i + 2, i + 2, it);
        Ma.add(i + 3, i + 3, it);
        if (table_of[body] >= 0)
            gyro(Gta[table_of[body]], node, ip);
        else if (body_spin[body] != 0.0)
            gyro(Ga, node, body_spin[body] * ip);
    };
    for (size_t ib = 0; ib < model.shafts.size(); ++ib) {
        const Shaft& b = model.shafts[ib];
        const std::vector<double>& xs = body_x[ib];
        const std::vector<int>& nodes = body_nodes[ib];
        std::vector<const Segment*> segs;
        for (const Segment& s : b.segments) segs.push_back(&s);
        std::stable_sort(segs.begin(), segs.end(), [](const Segment* p, const Segment* q) { return p->x0 < q->x0; });
        for (size_t e = 0; e + 1 < xs.size(); ++e) {
            const double xa = xs[e], xb = xs[e + 1], xm = 0.5 * (xa + xb);
            const Segment* s = nullptr;
            for (const Segment* sg : segs)
                if (sg->x0 - 1e-12 <= xm && xm <= sg->x1 + 1e-12) {
                    s = sg;
                    break;
                }
            if (!s) fail("shaft '" + b.name + "': no segment at x = " + num(xm));
            const Material& mat = model.materials[s->material];
            const double ipv = std::isnan(s->Ip) ? 2.0 * s->I : s->Ip;
            const double ik = std::isnan(s->Ik) ? s->I : s->Ik, ak = std::isnan(s->Ak) ? s->A : s->Ak;
            const double EI = mat.E * ik, kGA = s->kappa * mat.G() * ak, mpl = mat.rho * s->A, rI = mat.rho * s->I,
                         ip = mat.rho * ipv;
            const double L = xb - xa;
            Mat4 ke, me;
            beam_element(EI, kGA, mpl, rI, L, ke, me);
            for (int plane = 0; plane < 2; ++plane) {
                const int idx[4] = {NDOF * nodes[e] + plane, NDOF * nodes[e] + 2 + plane, NDOF * nodes[e + 1] + plane,
                                    NDOF * nodes[e + 1] + 2 + plane};
                for (int i = 0; i < 4; ++i)
                    for (int j = 0; j < 4; ++j) {
                        Ka.add(idx[i], idx[j], ke(i, j));
                        Ma.add(idx[i], idx[j], me(i, j));
                    }
            }
            if (table_of[ib] >= 0)
                for (int nd : {nodes[e], nodes[e + 1]}) gyro(Gta[table_of[ib]], nd, ip * L / 2.0);
            else if (b.speed_ratio != 0.0)
                for (int nd : {nodes[e], nodes[e + 1]}) gyro(Ga, nd, b.speed_ratio * ip * L / 2.0);
        }
    }
    for (const Disk& d : model.disks) lump(node(d.at), d.m, d.It, d.Ip, body(d.at.body));
    for (size_t ip = 0; ip < model.points.size(); ++ip) {
        const PointBody& p = model.points[ip];
        lump(body_nodes[model.shafts.size() + ip][0], p.m, p.It, p.Ip, int(model.shafts.size() + ip));
    }
    for (size_t il = 0; il < model.links.size(); ++il) {
        if (model.links[il].speed_dependent())
            dyn_links_.push_back(int(il));
        else
            link4(Ka, Ca, model.links[il], 0.0);
    }
    M = Ma.sparse();
    G = Ga.sparse();
    for (const Accumulator& A : Gta) Gt.push_back(A.sparse());
    K0 = Ka.sparse();
    C0 = Ca.sparse();
    K0acc_ = Ka;
    C0acc_ = Ca;
}

int System::body(const std::string& name) const {
    for (size_t i = 0; i < body_name.size(); ++i)
        if (body_name[i] == name) return int(i);
    fail("no body named '" + name + "'");
}

int System::node(const Ref& r) const {
    const int b = body(r.body);
    const std::vector<int>& idx = body_nodes[b];
    if (!r.has_x || idx.size() == 1) return idx[0];
    const std::vector<double>& xs = body_x[b];
    size_t k = 0;
    for (size_t i = 1; i < xs.size(); ++i)
        if (std::fabs(xs[i] - r.x) < std::fabs(xs[k] - r.x)) k = i;
    if (std::fabs(xs[k] - r.x) > tol_)
        fail("no node on '" + r.body + "' at x = " + num(r.x) + " (nearest at " + num(xs[k]) + ")");
    return idx[k];
}

void System::link4(Accumulator& K, Accumulator& C, const Link& l, double speed, bool with_power) const {
    Mat4 k4, c4;
    l.matrices(speed, k4, c4, with_power);
    if (l.offset != 0.0) {
        const Mat4 T = lever(l.offset);
        k4 = (T.transpose() * k4 * T).eval();
        c4 = (T.transpose() * c4 * T).eval();
    }
    const bool ground = l.b.ground();
    int p[4], q[4] = {0, 0, 0, 0};
    for (int a = 0; a < 4; ++a) {
        p[a] = dof(l.a, a);
        if (!ground) q[a] = dof(l.b, a);
    }
    for (int which = 0; which < 2; ++which) {
        Accumulator& mat = which == 0 ? K : C;
        const Mat4& val = which == 0 ? k4 : c4;
        if (val.isZero(0.0)) continue;
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j) mat.add(p[i], p[j], val(i, j));
        if (ground) continue;
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j) mat.add(q[i], q[j], val(i, j));
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j) mat.add(p[i], q[j], -val(i, j));
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j) mat.add(q[i], p[j], -val(i, j));
    }
}

double System::spin(int body, double speed) const {
    return body_table[body].empty() ? body_spin[body] * speed : body_table[body].at(speed);
}

SpMat System::damping(const SpMat& C, double speed) const {
    if (table_bodies.empty()) return C + speed * G;
    SpMat D = C + speed * G;
    for (size_t k = 0; k < table_bodies.size(); ++k) D += body_table[table_bodies[k]].at(speed) * Gt[k];
    return D;
}

void System::KC(double speed, SpMat& K, SpMat& C, bool with_power) const {
    if (dyn_links_.empty()) {
        K = K0;
        C = C0;
        return;
    }
    Accumulator Ka = K0acc_, Ca = C0acc_;
    for (int i : dyn_links_) link4(Ka, Ca, model.links[i], speed, with_power);
    K = Ka.sparse();
    C = Ca.sparse();
}

Eigen::VectorXcd System::solve_harmonic(double w, double speed, const Eigen::VectorXcd& f) const {
    SpMat Kv, Cv;
    if (!dyn_links_.empty()) KC(speed, Kv, Cv);
    const SpMat& K = dyn_links_.empty() ? K0 : Kv;
    const SpMat& C = dyn_links_.empty() ? C0 : Cv;
    const SpMat D = damping(C, speed);
    Eigen::SparseLU<SpMatC, Eigen::COLAMDOrdering<int>> lu;
    const auto solution = [&](double at, Eigen::VectorXcd& Q) {  // false if the matrix is singular
        SpMatC Z = K.cast<cplx>() + cplx(0.0, at) * D.cast<cplx>() - cplx(at * at, 0.0) * M.cast<cplx>();
        Z.makeCompressed();
        lu.compute(Z);
        if (lu.info() != Eigen::Success) return false;
        Q = lu.solve(f);
        if (lu.info() != Eigen::Success) fail("the harmonic solution failed at the frequency " + num(at));
        return true;
    };
    Eigen::VectorXcd Q, farther;
    if (solution(w, Q)) return Q;
    if (w == 0.0 || !solution(w * (1.0 + 1e-10), Q) || !solution(w * (1.0 + 2e-10), farther))
        fail("the dynamic stiffness matrix is singular at the frequency " + num(w) + " and the speed " + num(speed));
    // Singular at this frequency alone, that of a mode without damping. If the forces excite the mode, its part in the
    // solution beside it falls with the distance; otherwise the solution beside it is that at the frequency.
    if ((Q - farther).norm() <= 1e-3 * Q.norm()) return Q;
    throw NoLimit("the response has no limit at the frequency " + num(w) + " rad/s and the speed " + num(speed) +
                  " rad/s, the resonance of a mode without damping: give the model a damping, or leave this point out "
                  "of the list");
}

Eigen::Vector4cd System::link_rel(const Link& l, const Eigen::VectorXcd& Q) const {
    Eigen::Vector4cd d;
    for (int a = 0; a < 4; ++a) {
        d[a] = Q[dof(l.a, a)];
        if (!l.b.ground()) d[a] -= Q[dof(l.b, a)];
    }
    if (l.offset != 0.0) d = (lever(l.offset).cast<cplx>() * d).eval();
    return d;
}

}  // namespace lat
}  // namespace rd
