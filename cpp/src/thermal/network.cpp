/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * network.cpp - assembly and time integration of the harmonic thermal model (network.hpp).
 */
#include "thermal/network.hpp"

#include <algorithm>
#include <cmath>
#include <set>
#include <stdexcept>

#include <Eigen/SparseLU>

namespace rd {
namespace thermal {

namespace {

typedef Eigen::Triplet<double> Trip;

[[noreturn]] void fail(const std::string& msg) { throw std::runtime_error("thermal model: " + msg); }

// harmonics of a film at the previous iterate
struct Coefficients {
    Vec h, ts;  // film harmonics; sink harmonics 0..nharm (the part of a sink node is zero)
    bool node = false;
    double hr0 = 0.0, hrt_s = 0.0, hrt_k = 0.0;  // radiation: secant and the two tangents
};

Coefficients film_coefficients(const Film& film, const FilmCtx& ctx, int nharm) {
    Coefficients c;
    c.h = film.h_fn ? film.h_fn(ctx) : film.h;
    c.ts = Vec::Zero(nharm + 1);
    if (!film.sink_node.empty()) {
        c.node = true;
        Vec sh;
        if (film.sink_harm_fn)
            sh = film.sink_harm_fn(ctx);
        else
            sh = film.sink_harm;
        const int m = std::min(int(sh.size()), nharm);
        c.ts.segment(1, m) = sh.head(m);
    } else {
        const Vec s = film.sink_fn ? film.sink_fn(ctx.t) : film.sink;
        const int m = std::min(int(s.size()), nharm + 1);
        c.ts.head(m) = s.head(m);
    }
    if (film.rad_F != 0.0) {
        const double Ta = ctx.state->K(ctx.T_surf), Tb = ctx.state->K(ctx.T_sink);
        c.hr0 = film.rad_F * SIGMA * (Ta * Ta + Tb * Tb) * (Ta + Tb);
        c.hrt_s = 4.0 * film.rad_F * SIGMA * std::pow(Ta, 3);
        c.hrt_k = 4.0 * film.rad_F * SIGMA * std::pow(Tb, 3);
    }
    for (const auto& kv : film.sink_nodes)  // a harmonic that is a node is not prescribed as well
        if (kv.first >= 1 && kv.first <= nharm) c.ts(kv.first) = 0.0;
    return c;
}

}  // namespace

double g3(int m, int n, int p) {
    int c = 0;
    for (int s : {m + n - p, m - n + p, -m + n + p, m + n + p}) c += s == 0 ? 1 : 0;
    return 0.5 * c;
}

Eigen::MatrixXd film_blocks(const Vec& h, int nharm) {
    Eigen::MatrixXd H = Eigen::MatrixXd::Zero(nharm + 1, nharm + 1);
    for (int m = 0; m <= nharm; ++m)
        for (int n = 0; n <= nharm; ++n) {
            double s = 0.0;
            for (int p = 0; p < h.size(); ++p)
                if (h(p) != 0.0) s += g3(m, n, p) * h(p);
            H(m, n) = s;
        }
    return H;
}

double State::node(const std::string& name) const {
    const auto it = nodes.find(name);
    if (it == nodes.end()) fail("no node named '" + name + "'");
    return it->second;
}

double State::surface(const std::string& film) const {
    const auto it = surf.find(film);
    if (it == surf.end()) fail("no film named '" + film + "'");
    return it->second;
}

struct HarmonicModel::Linear {
    double dt = 0.0;
    Eigen::SparseLU<SpMat, Eigen::COLAMDOrdering<int>> lu;
    SpMat A, R, Cdt, IDK;  // C / dt + D K;  C / dt - (I - D) K;  C / dt;  (I - D) K
    Vec f;
    std::vector<int> outer, inner;  // pattern of the matrix on which the ordering of lu was found

    // factorizes A. The ordering depends on the pattern alone and is found again only when the pattern has changed,
    // which gives the numbers of a complete factorization.
    void factorize() {
        A.makeCompressed();
        const int* po = A.outerIndexPtr();
        const int* pi = A.innerIndexPtr();
        const size_t no = size_t(A.outerSize()) + 1, ni = size_t(A.nonZeros());
        if (outer.size() != no || inner.size() != ni || !std::equal(po, po + no, outer.begin()) ||
            !std::equal(pi, pi + ni, inner.begin())) {
            lu.analyzePattern(A);
            outer.assign(po, po + no);
            inner.assign(pi, pi + ni);
        }
        lu.factorize(A);
    }
};

HarmonicModel::HarmonicModel(int nharm_, double theta_, double T_offset_)
    : nharm(nharm_), theta(theta_), T_offset(T_offset_) {
    if (nharm < 0) fail("the number of harmonics must not be negative");
    if (!(theta > 0.0 && theta <= 1.0)) fail("the parameter of the time integration must lie in (0, 1]");
}

// ------------------------------------------------------------------------------------------------- building
Node& HarmonicModel::add_node(const std::string& name, double C, double T, int harmonic) {
    Node nd;
    nd.name = name;
    nd.C = C;
    nd.T = T;
    nd.harmonic = harmonic;
    nodes.push_back(nd);
    lin_.reset();
    return nodes.back();
}

Node& HarmonicModel::add_fixed_node(const std::string& name, double T, int harmonic) {
    Node& nd = add_node(name, 0.0, T, harmonic);
    nd.fixed = true;
    nd.fixed_value = T;
    return nd;
}

Node& HarmonicModel::add_fixed_node(const std::string& name, const TimeFn& T, int harmonic) {
    Node& nd = add_node(name, 0.0, T(0.0), harmonic);
    nd.fixed = true;
    nd.fixed_fn = T;
    return nd;
}

NodeLink& HarmonicModel::add_link(const std::string& a, const std::string& b, double G, double rad) {
    NodeLink l;
    l.a = a;
    l.b = b;
    l.G = G;
    l.rad = rad;
    l.name = a + "-" + b;
    links.push_back(l);
    lin_.reset();
    return links.back();
}

NodeLink& HarmonicModel::add_link(const std::string& a, const std::string& b, const StateFn& G) {
    NodeLink& l = add_link(a, b, 0.0, 0.0);
    l.G_fn = G;
    return l;
}

Film& HarmonicModel::add_film(const Film& f) {
    for (const Film& g : films)
        if (g.name == f.name) fail("film '" + f.name + "' is defined twice");
    films.push_back(f);
    invalidate();
    return films.back();
}

Film& HarmonicModel::add_film(const std::string& name, const Where& where, const Vec& h, const Vec& sink) {
    Film f;
    f.name = name;
    f.where = where;
    f.h = h;
    f.sink = sink;
    return add_film(f);
}

void HarmonicModel::add_source(const std::string& row, const std::string& col, const std::string& ref, double G) {
    Source s;
    s.row = row;
    s.col = col;
    s.ref = ref;
    s.G = G;
    sources.push_back(s);
    lin_.reset();
}

void HarmonicModel::add_source(const std::string& row, const std::string& col, const std::string& ref,
                               const StateFn& G) {
    add_source(row, col, ref, 0.0);
    sources.back().G_fn = G;
}

// ------------------------------------------------------------------------------------------------- layout
void HarmonicModel::layout() {
    free_nodes_.clear();
    node_dof_.clear();
    std::set<std::string> names;
    for (size_t i = 0; i < nodes.size(); ++i) {
        if (!names.insert(nodes[i].name).second) fail("node '" + nodes[i].name + "' is defined twice");
        if (nodes[i].fixed) continue;
        node_dof_[nodes[i].name] = nh() * nrot + int(free_nodes_.size());
        free_nodes_.push_back(int(i));
    }
    ndof_ = nh() * nrot + int(free_nodes_.size());
    auto known = [&](const std::string& n, const std::string& owner) {
        if (!names.count(n)) fail(owner + " refers to the node '" + n + "', which is not defined");
    };
    for (const NodeLink& l : links) {
        known(l.a, "link '" + l.name + "'");
        known(l.b, "link '" + l.name + "'");
    }
    for (const Source& s : sources)
        for (const std::string* n : {&s.row, &s.col, &s.ref}) known(*n, "a source");
    for (const Film& f : films) {
        if (!f.sink_node.empty()) known(f.sink_node, "film '" + f.name + "'");
        for (const auto& kv : f.sink_nodes) known(kv.second, "film '" + f.name + "'");
    }
    std::vector<char> on(ndof_, 1);
    for (int n = 0; n < nh(); ++n)
        for (int i : constrained(n)) on[n * nrot + i] = 0;
    active_.clear();
    slot_.assign(ndof_, -1);
    for (int i = 0; i < ndof_; ++i)
        if (on[i]) {
            slot_[i] = int(active_.size());
            active_.push_back(i);
        }
}

void HarmonicModel::initialize(double T_init) { initialize(Vec::Constant(nrot, T_init)); }

void HarmonicModel::initialize(const Vec& T0) {
    if (T0.size() != nrot) fail("one initial temperature per rotor point is required");
    layout();
    u = Vec::Zero(ndof_);
    u.head(nrot) = T0;
    for (int i : free_nodes_) u(node_dof_[nodes[i].name]) = nodes[i].T;
    t = 0.0;
    hist_t.clear();
    hist_u.clear();
    invalidate();
}

const Node& HarmonicModel::node(const std::string& name) const {
    for (const Node& nd : nodes)
        if (nd.name == name) return nd;
    fail("no node named '" + name + "'");
}

int HarmonicModel::node_index(const std::string& name) const {
    const auto it = node_dof_.find(name);
    if (it == node_dof_.end()) fail("no free node named '" + name + "'");
    return it->second;
}

double HarmonicModel::node_T(const std::string& name) const {
    const Node& nd = node(name);
    return nd.fixed ? nd.fixed_at(t) : u(node_index(name));
}

Vec HarmonicModel::adjust_film(const Film&, const Vec& h, const Vec&) { return h; }

// ------------------------------------------------------------------------------------------------- assembly
const HarmonicModel::Surf& HarmonicModel::surf(size_t film) {
    if (surf_.size() != films.size()) {
        surf_.assign(films.size(), Surf());
        for (size_t i = 0; i < films.size(); ++i) {
            Surf& s = surf_[i];
            film_surface(films[i], s.B, s.b, s.S);
            if (s.S.empty()) s.S.assign(nh(), Vec::Ones(nrot));
            if (int(s.S.size()) != nh() || s.b.size() != nrot || s.B.rows() != nrot) fail("film surface of wrong size");
            if (!(s.b.sum() > 0.0)) fail("film '" + films[i].name + "' acts on no surface of the rotor");
        }
    }
    return surf_[film];
}

State HarmonicModel::state(const Vec& uu, double tt) {
    State st;
    st.t = tt;
    st.T_offset = T_offset;
    for (const Node& nd : nodes) st.nodes[nd.name] = nd.fixed ? nd.fixed_at(tt) : uu(node_dof_.at(nd.name));
    for (size_t i = 0; i < films.size(); ++i) {
        const Surf& s = surf(i);
        const double a = s.b.sum();
        st.surf[films[i].name] = a > 0.0 ? s.b.dot(uu.head(nrot)) / a : std::numeric_limits<double>::quiet_NaN();
    }
    return st;
}

bool HarmonicModel::linear() const {
    if (!materials_constant) return false;
    for (const Film& f : films)
        if (f.h_fn || f.sink_fn || f.sink_harm_fn || f.rad_F != 0.0 || f.h_self_fn) return false;
    for (const NodeLink& l : links)
        if (l.G_fn || l.rad != 0.0) return false;
    for (const Source& s : sources)
        if (s.G_fn) return false;
    for (const Node& nd : nodes)
        if (nd.fixed && nd.fixed_fn) return false;
    return true;
}

void HarmonicModel::assemble(const Vec& uu, double tt, SpMat& C, SpMat& K, Vec& f) {
    const int nr = nrot, nhm = nh();
    const State st = state(uu, tt);
    std::vector<SpMat> Cs, Ks;
    volume_matrices(uu.head(nr), Cs, Ks);
    if (int(Cs.size()) != nhm || int(Ks.size()) != nhm) fail("volume matrices of wrong size");
    std::vector<Trip> kt, ct;
    f = Vec::Zero(ndof_);
    auto fixed = [&](const std::string& name) { return node(name).fixed; };
    auto dof = [&](const std::string& name) { return node_dof_.at(name); };
    for (int n = 0; n < nhm; ++n) {
        for (int k = 0; k < Ks[n].outerSize(); ++k)
            for (SpMat::InnerIterator it(Ks[n], k); it; ++it)
                kt.emplace_back(n * nr + int(it.row()), n * nr + int(it.col()), it.value());
        for (int k = 0; k < Cs[n].outerSize(); ++k)
            for (SpMat::InnerIterator it(Cs[n], k); it; ++it)
                ct.emplace_back(n * nr + int(it.row()), n * nr + int(it.col()), it.value());
    }
    for (int i : free_nodes_)
        ct.emplace_back(dof(nodes[i].name), dof(nodes[i].name), nodes[i].C / PI * (nodes[i].harmonic ? 0.5 : 1.0));

    for (size_t fi = 0; fi < films.size(); ++fi) {
        const Film& fl = films[fi];
        const Surf& sf = surf(fi);
        const SpMat& B = sf.B;
        const Vec& b = sf.b;
        const std::vector<Vec>& S = sf.S;
        FilmCtx ctx;
        ctx.t = tt;
        ctx.T_surf = st.surface(fl.name);
        ctx.state = &st;
        ctx.film = &fl;
        if (!fl.sink_node.empty()) {
            ctx.T_sink = st.node(fl.sink_node);
        } else {
            const Vec s0 = fl.sink_fn ? fl.sink_fn(tt) : fl.sink;
            if (s0.size() == 0) fail("film '" + fl.name + "' has no sink temperature");
            ctx.T_sink = s0(0);
        }
        const Coefficients co = film_coefficients(fl, ctx, nharm);
        const Vec h = adjust_film(fl, co.h, uu.head(nr));
        Eigen::MatrixXd Hs = film_blocks(h, nharm);
        Eigen::MatrixXd Hk = Hs;
        if (fl.rad_F != 0.0) {
            Hs(0, 0) += 2.0 * co.hr0;
            Hk(0, 0) += 2.0 * co.hr0;
            for (int n = 1; n < nhm; ++n) {
                Hs(n, n) += co.hrt_s;
                Hk(n, n) += co.hrt_k;
            }
        }
        Eigen::MatrixXd Hrr = Hs;
        if (fl.h_self_fn || fl.h_self.size() > 0) {  // exchange of the surface with itself (no sink)
            const Vec c = fl.h_self_fn ? fl.h_self_fn(ctx) : fl.h_self;
            for (int n = 0; n < std::min(nhm, int(c.size())); ++n) Hrr(n, n) += weight(n) * c(n);
        }
        for (int m = 0; m < nhm; ++m)
            for (int n = 0; n < nhm; ++n) {
                if (Hrr(m, n) != 0.0)
                    for (int k = 0; k < B.outerSize(); ++k)
                        for (SpMat::InnerIterator it(B, k); it; ++it)
                            kt.emplace_back(m * nr + int(it.row()), n * nr + int(it.col()),
                                            Hrr(m, n) * S[m](it.row()) * it.value() * S[n](it.col()));
                if (Hk(m, n) != 0.0 && co.ts(n) != 0.0)
                    f.segment(m * nr, nr).array() += Hk(m, n) * co.ts(n) * S[m].array() * b.array();
            }
        // harmonics of the sink that are lumped nodes: p = 0 is the sink node itself, p >= 1 from sink_nodes
        std::map<int, std::string> snodes;
        if (co.node) {
            snodes[0] = fl.sink_node;
            for (const auto& kv : fl.sink_nodes)
                if (kv.first >= 1 && kv.first <= nharm) snodes[kv.first] = kv.second;
        }
        for (const auto& pn : snodes) {
            const int p = pn.first;
            const std::string& nm = pn.second;
            const bool nm_fixed = fixed(nm);
            for (int m = 0; m < nhm; ++m) {
                if (Hk(m, p) == 0.0) continue;
                if (nm_fixed) {
                    f.segment(m * nr, nr).array() += Hk(m, p) * st.node(nm) * S[m].array() * b.array();
                } else {
                    const int k = dof(nm);
                    for (int i = 0; i < nr; ++i) {
                        const double v = -Hk(m, p) * S[m](i) * b(i);
                        if (v != 0.0) kt.emplace_back(m * nr + i, k, v);
                    }
                }
            }
            if (nm_fixed) continue;
            const int k = dof(nm);
            // row of the node: the projection p of the flux, or o_p / 2 times the mean flux (row 0)
            int src = p;
            double fac = 1.0;
            const auto dit = fl.sink_dist.find(p);
            if (p != 0 && dit != fl.sink_dist.end()) {
                src = 0;
                fac = 0.5 * dit->second;
            }
            for (int n = 0; n < nhm; ++n) {
                if (Hs(src, n) == 0.0) continue;
                for (int i = 0; i < nr; ++i) {
                    const double v = -fac * Hs(src, n) * S[n](i) * b(i);
                    if (v != 0.0) kt.emplace_back(k, n * nr + i, v);
                }
            }
            for (int q = 0; q < nhm; ++q) {
                if (Hk(src, q) == 0.0) continue;
                const double area_q = (S[q].array() * b.array()).sum();
                const auto sq = snodes.find(q);
                if (sq != snodes.end()) {
                    if (fixed(sq->second))
                        f(k) -= fac * Hk(src, q) * st.node(sq->second) * area_q;
                    else
                        kt.emplace_back(k, dof(sq->second), fac * Hk(src, q) * area_q);
                } else if (co.ts(q) != 0.0) {
                    f(k) -= fac * Hk(src, q) * co.ts(q) * area_q;
                }
            }
        }
    }
    for (const NodeLink& l : links) {
        double G = l.G_fn ? l.G_fn(st) : l.G;
        if (l.rad != 0.0) {
            const double Ta = st.K(st.node(l.a)), Tb = st.K(st.node(l.b));
            G += l.rad * SIGMA * (Ta * Ta + Tb * Tb) * (Ta + Tb);
        }
        G /= PI;
        const std::string* ends[2][2] = {{&l.a, &l.b}, {&l.b, &l.a}};
        for (const auto& pq : ends) {
            if (fixed(*pq[0])) continue;
            const int k = dof(*pq[0]);
            kt.emplace_back(k, k, G);
            if (fixed(*pq[1]))
                f(k) += G * st.node(*pq[1]);
            else
                kt.emplace_back(k, dof(*pq[1]), -G);
        }
    }
    for (const Source& s : sources) {
        if (fixed(s.row)) continue;
        const double G = (s.G_fn ? s.G_fn(st) : s.G) / PI;
        const int k = dof(s.row);
        const std::pair<const std::string*, double> terms[2] = {{&s.col, 1.0}, {&s.ref, -1.0}};
        for (const auto& term : terms) {  // the right side receives + G (T_col - T_ref)
            if (fixed(*term.first))
                f(k) += term.second * G * st.node(*term.first);
            else
                kt.emplace_back(k, dof(*term.first), -term.second * G);
        }
    }
    K.resize(ndof_, ndof_);
    K.setFromTriplets(kt.begin(), kt.end());
    C.resize(ndof_, ndof_);
    C.setFromTriplets(ct.begin(), ct.end());
}

void HarmonicModel::reduced(const SpMat& A, SpMat& out) const {
    std::vector<Trip> tr;
    tr.reserve(A.nonZeros());
    for (int k = 0; k < A.outerSize(); ++k)
        for (SpMat::InnerIterator it(A, k); it; ++it)
            if (slot_[it.row()] >= 0 && slot_[it.col()] >= 0)
                tr.emplace_back(slot_[it.row()], slot_[it.col()], it.value());
    out.resize(int(active_.size()), int(active_.size()));
    out.setFromTriplets(tr.begin(), tr.end());
}

Vec HarmonicModel::gather(const Vec& full) const {
    Vec part(active_.size());
    for (size_t i = 0; i < active_.size(); ++i) part(i) = full(active_[i]);
    return part;
}

void HarmonicModel::scatter(const Vec& part, Vec& full) const {
    for (size_t i = 0; i < active_.size(); ++i) full(active_[i]) = part(i);
}

// ------------------------------------------------------------------------------------------------- time integration
// matrices of one step: rows without capacity are implicit
void HarmonicModel::solve_step(const SpMat& Cfull, const SpMat& Kfull, double dt, Linear& lin) const {
    SpMat C, K;
    reduced(Cfull, C);
    reduced(Kfull, K);
    const int n = int(active_.size());
    Vec rowsum = Vec::Zero(n);
    for (int k = 0; k < C.outerSize(); ++k)
        for (SpMat::InnerIterator it(C, k); it; ++it) rowsum(it.row()) += std::fabs(it.value());
    Vec thr(n);
    for (int i = 0; i < n; ++i) thr(i) = rowsum(i) == 0.0 ? 1.0 : theta;
    lin.dt = dt;
    lin.Cdt = C / dt;
    const SpMat DK = thr.asDiagonal() * K;
    // the factor is a vector, not an expression: the product would evaluate the whole expression for every column
    const Vec rest = Vec::Ones(n) - thr;
    lin.IDK = rest.asDiagonal() * K;
    lin.A = lin.Cdt + DK;
    lin.R = lin.Cdt - lin.IDK;
    lin.factorize();
    if (lin.lu.info() != Eigen::Success) fail("the matrix of the time step is singular");
}

void HarmonicModel::step(double dt) {
    if (u.size() != ndof_ || ndof_ == 0) fail("the model is not initialized");
    if (!(dt > 0.0)) fail("the time step must be positive");
    Vec un = u;
    if (linear()) {
        if (!lin_ || lin_->dt != dt) {
            SpMat C, K;
            Vec f;
            assemble(u, t, C, K, f);
            lin_.reset(new Linear);
            solve_step(C, K, dt, *lin_);
            lin_->f = gather(f);
        }
        const Vec uk = gather(u);
        const Vec rhs = lin_->R * uk + lin_->f;
        const Vec sol = lin_->lu.solve(rhs);
        if (lin_->lu.info() != Eigen::Success || !sol.allFinite()) fail("the solution of the time step failed");
        scatter(sol, un);
    } else {
        Vec ug = u;
        const Vec uk = gather(u);
        if (!work_) work_.reset(new Linear);
        Linear& lin = *work_;
        for (int it = 0; it < std::max(1, picard); ++it) {
            const Vec umid = theta * ug + (1.0 - theta) * u;
            SpMat C, K;
            Vec f;
            assemble(umid, t + theta * dt, C, K, f);
            solve_step(C, K, dt, lin);
            const Vec rhs = lin.Cdt * uk - lin.IDK * uk + gather(f);
            const Vec sol = lin.lu.solve(rhs);
            if (lin.lu.info() != Eigen::Success || !sol.allFinite()) fail("the solution of the time step failed");
            un = u;
            scatter(sol, un);
            ug = un;
        }
    }
    u = un;
    t += dt;
}

void HarmonicModel::solve_steady(int iterations) {
    if (u.size() != ndof_ || ndof_ == 0) fail("the model is not initialized");
    for (int it = 0; it < std::max(1, iterations); ++it) {
        SpMat C, K, Kr;
        Vec f;
        assemble(u, t, C, K, f);
        reduced(K, Kr);
        Kr.makeCompressed();
        Eigen::SparseLU<SpMat, Eigen::COLAMDOrdering<int>> lu;
        lu.compute(Kr);
        if (lu.info() != Eigen::Success)
            fail("the steady state is not determined (no path to a prescribed temperature?)");
        const Vec sol = lu.solve(gather(f));
        if (lu.info() != Eigen::Success || !sol.allFinite())
            fail("the steady state is not determined (no path to a prescribed temperature?)");
        scatter(sol, u);
    }
}

void HarmonicModel::run(double t_end, double dt, int out_every, const std::function<void(HarmonicModel&)>& callback) {
    const long n = std::lround((t_end - t) / dt);
    if (hist_t.empty()) {
        hist_t.push_back(t);
        hist_u.push_back(u);
    }
    for (long k = 0; k < n; ++k) {
        step(dt);
        if ((k + 1) % out_every == 0 || k == n - 1) {
            hist_t.push_back(t);
            hist_u.push_back(u);
            if (callback) callback(*this);
        }
    }
}

double HarmonicModel::stored_energy(const Vec& uu) {
    std::vector<SpMat> Cs, Ks;
    volume_matrices(uu.head(nrot), Cs, Ks);
    return PI * (Cs[0] * uu.head(nrot)).sum();
}

}  // namespace thermal
}  // namespace rd
