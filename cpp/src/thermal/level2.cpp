/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * level2.cpp - axisymmetric mesh and thermal model of level 2 (level2.hpp).
 */
#include "thermal/level2.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <stdexcept>

namespace rd {
namespace thermal {

namespace {

typedef Eigen::Triplet<double> Trip;
[[noreturn]] void fail(const std::string& msg) { throw std::runtime_error("thermal model: " + msg); }

// 6-point rule of degree 4 on the triangle (interior points)
const double A1 = 0.816847572980459, B1 = 0.091576213509771, W1 = 0.109951743655322;
const double A2 = 0.108103018168070, B2 = 0.445948490915965, W2 = 0.223381589678011;
const double TRI_L[6][3] = {{A1, B1, B1}, {B1, A1, B1}, {B1, B1, A1}, {A2, B2, B2}, {B2, A2, B2}, {B2, B2, A2}};
const double TRI_W[6] = {W1, W1, W1, W2, W2, W2};

// 3-point Gauss rule on (-1, 1)
const double G3X[3] = {-0.7745966692414834, 0.0, 0.7745966692414834};
const double G3W[3] = {0.5555555555555556, 0.8888888888888888, 0.5555555555555556};

int cells(double a, double b, double h) { return std::max(1, int(std::ceil((b - a) / h - 1e-9))); }

// first index with v[i] >= x
int lower(const std::vector<double>& v, double x) { return int(std::lower_bound(v.begin(), v.end(), x) - v.begin()); }

// a + i (b - a) / n for i = 0..n with the last value equal to b
std::vector<double> linspace(double a, double b, int n) {
    std::vector<double> v(n + 1);
    const double step = (b - a) / n;
    for (int i = 0; i <= n; ++i) v[i] = i * step + a;
    v[n] = b;
    return v;
}

}  // namespace

// ------------------------------------------------------------------------------------------------- mesh
Mesh::Mesh(const Eigen::MatrixX2d& nodes_, const Eigen::MatrixX3i& tris_, const Eigen::VectorXi& region_)
    : nodes(nodes_), tris(tris_) {
    const int M = int(tris.rows());
    if (M == 0) fail("the mesh has no triangle");
    area.resize(M);
    for (int e = 0; e < M; ++e) {
        for (int j = 0; j < 3; ++j)
            if (tris(e, j) < 0 || tris(e, j) >= nodes.rows()) fail("a triangle refers to a node that is not given");
        const double x0 = nodes(tris(e, 0), 0), r0 = nodes(tris(e, 0), 1);
        const double a2 = (nodes(tris(e, 1), 0) - x0) * (nodes(tris(e, 2), 1) - r0) -
                          (nodes(tris(e, 2), 0) - x0) * (nodes(tris(e, 1), 1) - r0);
        if (a2 < 0) std::swap(tris(e, 1), tris(e, 2));
        area(e) = 0.5 * std::fabs(a2);
        if (!(area(e) > 0.0)) fail("a triangle of the mesh has no area");
    }
    if (region_.size() == 0)
        region = Eigen::VectorXi::Zero(M);
    else if (region_.size() == M)
        region = region_;
    else
        fail("one material region per triangle is required");
    edges();
}

void Mesh::edges() {
    const int M = int(tris.rows());
    // edges that belong to one triangle only, ordered by their node pair, with the orientation of the triangle
    std::map<std::pair<int, int>, std::pair<int, std::pair<int, int>>> seen;
    static const int side[3][2] = {{0, 1}, {1, 2}, {2, 0}};
    for (const auto& s : side)
        for (int e = 0; e < M; ++e) {
            const int a = tris(e, s[0]), b = tris(e, s[1]);
            auto ins = seen.insert({{std::min(a, b), std::max(a, b)}, {0, {a, b}}});
            ins.first->second.first += 1;
        }
    std::vector<std::pair<int, int>> be;
    std::map<int, std::vector<int>> from;  // all edges of one triangle only, by their first node
    std::vector<std::pair<int, int>> all;
    for (const auto& kv : seen) {
        if (kv.second.first != 1) continue;
        const int a = kv.second.second.first, b = kv.second.second.second;
        from[a].push_back(int(all.size()));
        all.push_back({a, b});
    }
    // These edges form closed loops with the metal on their left: the outline runs counter-clockwise, and the wall
    // of a cavity clockwise.
    std::vector<char> done(all.size(), 0), hole(all.size(), 0);
    for (size_t i = 0; i < all.size(); ++i) {
        std::vector<int> loop;
        double twice = 0.0;
        for (int e = int(i); e >= 0 && !done[e];) {
            done[e] = 1;
            loop.push_back(e);
            const int a = all[e].first, b = all[e].second;
            twice += nodes(a, 0) * nodes(b, 1) - nodes(b, 0) * nodes(a, 1);
            e = -1;
            for (int k : from[b])
                if (!done[k] && e < 0) e = k;
        }
        if (twice < 0.0)
            for (int e : loop) hole[e] = 1;
    }
    enclosed.clear();
    for (size_t i = 0; i < all.size(); ++i) {
        const int a = all[i].first, b = all[i].second;
        if (std::fabs(nodes(a, 1)) < 1e-14 && std::fabs(nodes(b, 1)) < 1e-14) continue;  // on the axis
        be.push_back({a, b});
        enclosed.push_back(hole[i]);
    }
    const int E = int(be.size());
    bedges.resize(E, 2);
    blen.resize(E);
    bmid.resize(E, 2);
    bnormal.resize(E, 2);
    for (int i = 0; i < E; ++i) {
        const Eigen::RowVector2d p0 = nodes.row(be[i].first), p1 = nodes.row(be[i].second);
        const Eigen::RowVector2d d = p1 - p0;
        const double len = std::hypot(d(0), d(1));
        bedges(i, 0) = be[i].first;
        bedges(i, 1) = be[i].second;
        blen(i) = len;
        bmid.row(i) = 0.5 * (p0 + p1);
        bnormal(i, 0) = d(1) / len;  // outward for counter-clockwise triangles
        bnormal(i, 1) = -d(0) / len;
    }
}

Mesh Mesh::stepped(const std::vector<double>& xs, const std::vector<double>& ro, const std::vector<double>& ri,
                   double hx, double hr) {
    const int nint = int(xs.size()) - 1;
    if (nint < 1 || int(ro.size()) != nint || int(ri.size()) != nint)
        fail("stepped mesh: one outer and one bore radius per interval");
    if (!(hx > 0.0) || !(hr > 0.0)) fail("stepped mesh: the cell sizes must be positive");
    std::vector<double> xl = {xs[0]};
    for (int k = 0; k < nint; ++k) {
        const double a = xs[k], b = xs[k + 1];
        if (!(b > a) || !(ro[k] > ri[k]) || !(ri[k] >= 0.0)) fail("stepped mesh: invalid interval");
        const int n = cells(a, b, hx);
        for (int j = 0; j < n; ++j) xl.push_back(a + (b - a) * (j + 1) / n);
    }
    // radial lines: radii within 1e-9 of each other are one line, at the smallest of them. Radii that are computed,
    // such as those of a segment from its area and second moment, would give bands without thickness otherwise.
    std::set<double> rset(ro.begin(), ro.end());
    rset.insert(ri.begin(), ri.end());
    std::vector<double> rb;
    for (double r : rset)
        if (rb.empty() || r - rb.back() > 1e-9) rb.push_back(r);
    auto line = [&rb](double r) {
        size_t k = 0;
        while (k + 1 < rb.size() && rb[k + 1] <= r) ++k;
        return rb[k];
    };
    std::vector<double> rol(ro.size()), ril(ri.size());
    for (int k = 0; k < nint; ++k) {
        rol[k] = line(ro[k]), ril[k] = line(ri[k]);
        if (!(rol[k] > ril[k])) fail("stepped mesh: invalid interval");
    }
    std::vector<double> rl = {rb[0]};
    for (size_t k = 0; k + 1 < rb.size(); ++k) {
        const int n = cells(rb[k], rb[k + 1], hr);
        for (int j = 0; j < n; ++j) rl.push_back(rb[k] + (rb[k + 1] - rb[k]) * (j + 1) / n);
    }
    std::map<std::pair<int, int>, int> ids;
    std::vector<std::pair<double, double>> pts;
    std::vector<Eigen::Vector3i> tl;
    auto nid = [&](int i, int j) {
        const auto it = ids.find({i, j});
        if (it != ids.end()) return it->second;
        const int id = int(pts.size());
        ids[{i, j}] = id;
        pts.push_back({xl[i], rl[j]});
        return id;
    };
    for (int i = 0; i + 1 < int(xl.size()); ++i) {
        const double xm = 0.5 * (xl[i] + xl[i + 1]);
        const int k = std::min(lower(xs, xm) - 1, nint - 1);
        for (int j = 0; j + 1 < int(rl.size()); ++j) {
            const double rm = 0.5 * (rl[j] + rl[j + 1]);
            if (!(ril[k] < rm && rm < rol[k])) continue;
            const int a = nid(i, j), b = nid(i + 1, j), c = nid(i + 1, j + 1), d = nid(i, j + 1);
            if ((i + j) % 2 == 0) {
                tl.push_back({a, b, c});
                tl.push_back({a, c, d});
            } else {
                tl.push_back({a, b, d});
                tl.push_back({b, c, d});
            }
        }
    }
    Eigen::MatrixX2d N(pts.size(), 2);
    for (size_t i = 0; i < pts.size(); ++i) N.row(i) << pts[i].first, pts[i].second;
    Eigen::MatrixX3i T(tl.size(), 3);
    for (size_t i = 0; i < tl.size(); ++i) T.row(i) = tl[i].transpose();
    Mesh m(N, T);
    m.xs = xs;
    m.ro = rol;
    m.ri = ril;
    return m;
}

std::vector<int> Mesh::select(const std::function<bool(double, double, double, double)>& fn) const {
    std::vector<int> out;
    for (int i = 0; i < bedges.rows(); ++i)
        if (fn(bmid(i, 0), bmid(i, 1), bnormal(i, 0), bnormal(i, 1))) out.push_back(i);
    return out;
}

double Mesh::volume() const {
    double s = 0.0;
    for (int e = 0; e < tris.rows(); ++e)
        s += area(e) * ((nodes(tris(e, 0), 1) + nodes(tris(e, 1), 1) + nodes(tris(e, 2), 1)) / 3.0);
    return 2.0 * PI * s;
}

std::vector<std::pair<double, double>> Mesh::intervals(double x) const {
    std::vector<std::pair<double, double>> out;
    if (!xs.empty()) {
        const int nint = int(xs.size()) - 1;
        const int k = std::min(std::max(lower(xs, x) - 1, 0), nint - 1);
        out.push_back({ri[k], ro[k]});
        return out;
    }
    // crossings of the outline with the line of constant x; a face normal to the axis belongs to the side below x
    std::vector<double> rc;
    std::map<std::pair<int, int>, std::pair<int, std::pair<int, int>>> seen;
    static const int side[3][2] = {{0, 1}, {1, 2}, {2, 0}};
    if (outline_.empty()) {
        for (const auto& s : side)
            for (int e = 0; e < tris.rows(); ++e) {
                const int a = tris(e, s[0]), b = tris(e, s[1]);
                auto ins = seen.insert({{std::min(a, b), std::max(a, b)}, {0, {a, b}}});
                ins.first->second.first += 1;
            }
        for (const auto& kv : seen)
            if (kv.second.first == 1) outline_.push_back(kv.second.second);
    }
    for (const auto& ab : outline_) {
        const double x0 = nodes(ab.first, 0), x1 = nodes(ab.second, 0);
        if ((x0 < x) == (x1 < x)) continue;
        const double r0 = nodes(ab.first, 1), r1 = nodes(ab.second, 1);
        rc.push_back(r0 + (x - x0) / (x1 - x0) * (r1 - r0));
    }
    std::sort(rc.begin(), rc.end());
    for (size_t i = 0; i + 1 < rc.size(); i += 2)
        if (rc[i + 1] > rc[i]) out.push_back({rc[i], rc[i + 1]});
    return out;
}

void Mesh::build_bins() const {
    const int M = int(tris.rows());
    const double x0 = nodes.col(0).minCoeff(), x1 = nodes.col(0).maxCoeff();
    const double r0 = nodes.col(1).minCoeff(), r1 = nodes.col(1).maxCoeff();
    const double h = std::sqrt(2.0 * area.mean());
    nbx_ = std::max(1, std::min(4096, int((x1 - x0) / h)));
    nbr_ = std::max(1, std::min(4096, int((r1 - r0) / h)));
    bx0_ = x0;
    br0_ = r0;
    bdx_ = (x1 - x0) / nbx_;
    bdr_ = (r1 - r0) / nbr_;
    if (!(bdx_ > 0.0)) bdx_ = 1.0;
    if (!(bdr_ > 0.0)) bdr_ = 1.0;
    bins_.assign(size_t(nbx_) * nbr_, {});
    for (int e = 0; e < M; ++e) {
        double ex0 = 1e300, ex1 = -1e300, er0 = 1e300, er1 = -1e300;
        for (int j = 0; j < 3; ++j) {
            ex0 = std::min(ex0, nodes(tris(e, j), 0)), ex1 = std::max(ex1, nodes(tris(e, j), 0));
            er0 = std::min(er0, nodes(tris(e, j), 1)), er1 = std::max(er1, nodes(tris(e, j), 1));
        }
        const int i0 = std::max(0, int(std::floor((ex0 - bx0_) / bdx_ - 1e-6)));
        const int i1 = std::min(nbx_ - 1, int(std::floor((ex1 - bx0_) / bdx_ + 1e-6)));
        const int j0 = std::max(0, int(std::floor((er0 - br0_) / bdr_ - 1e-6)));
        const int j1 = std::min(nbr_ - 1, int(std::floor((er1 - br0_) / bdr_ + 1e-6)));
        for (int i = i0; i <= i1; ++i)
            for (int j = j0; j <= j1; ++j) bins_[size_t(i) * nbr_ + j].push_back(e);
    }
}

int Mesh::locate(double x, double r, Eigen::Vector3d& bary) const {
    if (bins_.empty()) build_bins();
    const int i = std::min(nbx_ - 1, std::max(0, int(std::floor((x - bx0_) / bdx_))));
    const int j = std::min(nbr_ - 1, std::max(0, int(std::floor((r - br0_) / bdr_))));
    int elem = -1;
    double best = -std::numeric_limits<double>::infinity();
    for (int e : bins_[size_t(i) * nbr_ + j]) {
        const double px = nodes(tris(e, 0), 0), pr = nodes(tris(e, 0), 1);
        const double v1x = nodes(tris(e, 1), 0) - px, v1r = nodes(tris(e, 1), 1) - pr;
        const double v2x = nodes(tris(e, 2), 0) - px, v2r = nodes(tris(e, 2), 1) - pr;
        const double det = v1x * v2r - v1r * v2x;
        const double dx = x - px, dr = r - pr;
        const double l1 = (v2r / det) * dx + (-v2x / det) * dr;
        const double l2 = (-v1r / det) * dx + (v1x / det) * dr;
        const double l0 = 1.0 - l1 - l2;
        const double mn = std::min(std::min(l0, l1), l2);
        if (mn > best) {
            best = mn;
            elem = e;
            bary << l0, l1, l2;
        }
    }
    return best < -1e-7 ? -1 : elem;
}

double Mesh::interpolate(const Eigen::Ref<const Vec>& field, double x, double r) const {
    Eigen::Vector3d b;
    const int e = locate(x, r, b);
    if (e < 0) return std::numeric_limits<double>::quiet_NaN();
    return field(tris(e, 0)) * b(0) + field(tris(e, 1)) * b(1) + field(tris(e, 2)) * b(2);
}

// ------------------------------------------------------------------------------------------------- model
Level2::Level2(const Mesh& mesh_, const std::vector<Material>& materials, int nharm_, double theta_,
               double T_offset_)
    : HarmonicModel(nharm_, theta_, T_offset_), mesh(mesh_), mats(materials) {
    nrot = int(mesh.nodes.rows());
    const int M = int(mesh.tris.rows());
    materials_constant = true;
    for (const Material& m : mats) materials_constant = materials_constant && m.constant();
    Kc_.resize(M), Mr_.resize(M), Mi_.resize(M);
    for (int e = 0; e < M; ++e) {
        if (mesh.region(e) < 0 || mesh.region(e) >= int(mats.size()))
            fail("a triangle refers to a material that is not given");
        Eigen::Vector3d xe, re;
        for (int j = 0; j < 3; ++j) {
            xe(j) = mesh.nodes(mesh.tris(e, j), 0);
            re(j) = mesh.nodes(mesh.tris(e, j), 1);
        }
        const Eigen::Vector3d b(re(1) - re(2), re(2) - re(0), re(0) - re(1));  // dN/dx times 2 A
        const Eigen::Vector3d c(xe(2) - xe(1), xe(0) - xe(2), xe(1) - xe(0));  // dN/dr times 2 A
        const double A = mesh.area(e);
        const double rbar = (re(0) + re(1) + re(2)) / 3.0;
        Kc_[e] = (b * b.transpose() + c * c.transpose()) * (rbar / (4.0 * A));
        // int N_i N_j r dA and int N_i N_j / r dA by the 6-point rule (the first is exact)
        Eigen::Matrix3d mr = Eigen::Matrix3d::Zero(), mi = Eigen::Matrix3d::Zero();
        for (int q = 0; q < 6; ++q) {
            const Eigen::Vector3d Lq(TRI_L[q][0], TRI_L[q][1], TRI_L[q][2]);
            const double rq = re.dot(Lq);
            mr += (TRI_W[q] * rq) * (Lq * Lq.transpose());
            mi += (TRI_W[q] * (1.0 / rq)) * (Lq * Lq.transpose());
        }
        Mr_[e] = mr * A;
        Mi_[e] = mi * A;
    }
    for (int i = 0; i < nrot; ++i)
        if (std::fabs(mesh.nodes(i, 1)) < 1e-14) axis_.push_back(i);
    std::vector<double> a(mesh.area.data(), mesh.area.data() + M);
    std::sort(a.begin(), a.end());
    const double med = M % 2 ? a[M / 2] : 0.5 * (a[M / 2 - 1] + a[M / 2]);
    hmesh_ = std::sqrt(2.0 * med);
    xa_ = mesh.nodes.col(0).minCoeff();
    xb_ = mesh.nodes.col(0).maxCoeff();
}

std::vector<int> Level2::constrained(int n) const { return n >= 1 ? axis_ : std::vector<int>(); }

void Level2::volume_matrices(const Vec& T0, std::vector<SpMat>& Cs, std::vector<SpMat>& Ks) {
    if (materials_constant && !Cs_.empty()) {
        Cs = Cs_;
        Ks = Ks_;
        return;
    }
    const int M = int(mesh.tris.rows()), N = nrot;
    Vec k(M), rc(M);
    for (int e = 0; e < M; ++e) {
        const double Te = (T0(mesh.tris(e, 0)) + T0(mesh.tris(e, 1)) + T0(mesh.tris(e, 2))) / 3.0;
        const Material& m = mats[mesh.region(e)];
        k(e) = m.k(Te);
        rc(e) = m.rho * m.cp(Te);
    }
    Cs.clear();
    Ks.clear();
    for (int n = 0; n < nh(); ++n) {
        const double w = weight(n);
        std::vector<Trip> kt, ct;
        kt.reserve(size_t(9) * M);
        ct.reserve(size_t(9) * M);
        for (int e = 0; e < M; ++e) {
            const Eigen::Matrix3d Ke = k(e) * (Kc_[e] + double(n * n) * Mi_[e]) * w;
            const Eigen::Matrix3d Ce = rc(e) * Mr_[e] * w;
            for (int i = 0; i < 3; ++i)
                for (int j = 0; j < 3; ++j) {
                    kt.emplace_back(mesh.tris(e, i), mesh.tris(e, j), Ke(i, j));
                    ct.emplace_back(mesh.tris(e, i), mesh.tris(e, j), Ce(i, j));
                }
        }
        SpMat Kn(N, N), Cn(N, N);
        Kn.setFromTriplets(kt.begin(), kt.end());
        Cn.setFromTriplets(ct.begin(), ct.end());
        Ks.push_back(Kn);
        Cs.push_back(Cn);
    }
    if (materials_constant) {
        Cs_ = Cs;
        Ks_ = Ks;
    }
}

Where::Surface Level2::edge_kind(double x, double r, double, double nr) const {
    if (nr > 0.5) return Where::OUTER;
    if (nr < -0.5) return Where::BORE;
    std::vector<double> ro;
    for (double xx : {x - 1e-7, x + 1e-7}) {
        if (!(xa_ < xx && xx < xb_)) continue;
        const auto iv = mesh.intervals(xx);
        if (iv.empty()) continue;
        double top = iv[0].second;
        for (const auto& ab : iv) top = std::max(top, ab.second);
        ro.push_back(top);
    }
    if (ro.size() < 2) return Where::END;  // end face of the rotor
    return r >= std::min(ro[0], ro[1]) - 1e-9 ? Where::OUTER : Where::BORE;
}

std::vector<int> Level2::film_edges(const Film& f) const {
    const Where& w = f.where;
    if (!w.edges.empty()) {
        for (int i : w.edges)
            if (i < 0 || i >= mesh.bedges.rows()) fail("film '" + f.name + "': no surface edge with this number");
        return w.edges;
    }
    if (w.test) return mesh.select(w.test);
    if (w.surface == Where::FACE) fail("film '" + f.name + "': a step face is a surface of level 1");
    const double tol = 1e-9;
    std::vector<int> open = mesh.select([&](double x, double r, double nx, double nr) {
        if (!(w.x0 - tol <= x && x <= w.x1 + tol)) return false;
        if (!std::isnan(w.r_min) && r < w.r_min - tol) return false;
        if (!std::isnan(w.r_max) && r > w.r_max + tol) return false;
        const Where::Surface k = edge_kind(x, r, nx, nr);
        if (k != w.surface && !(w.surface == Where::ALL && k != Where::END)) return false;
        // a step face on a limit of the span is not part of the span
        if (k != Where::END && std::fabs(nx) > 0.5 && (std::fabs(x - w.x0) < tol || std::fabs(x - w.x1) < tol) &&
            nr <= 0.5)
            return w.x0 + tol < x && x < w.x1 - tol;
        return true;
    });
    open.erase(std::remove_if(open.begin(), open.end(), [&](int i) { return mesh.enclosed[i] != 0; }), open.end());
    return open;
}

void Level2::film_surface(const Film& f, SpMat& B, Vec& b, std::vector<Vec>& S) {
    const std::vector<int> idx = film_edges(f);
    if (idx.empty()) fail("film '" + f.name + "' selects no surface edge");
    const int N = nrot;
    std::vector<Trip> tr;
    b = Vec::Zero(N);
    for (int i : idx) {
        const int e0 = mesh.bedges(i, 0), e1 = mesh.bedges(i, 1);
        const double len = mesh.blen(i), r1 = mesh.nodes(e0, 1), r2 = mesh.nodes(e1, 1);
        const double v11 = len / 12.0 * (3 * r1 + r2), v12 = len / 12.0 * (r1 + r2), v22 = len / 12.0 * (r1 + 3 * r2);
        tr.emplace_back(e0, e0, v11);
        tr.emplace_back(e0, e1, v12);
        tr.emplace_back(e1, e0, v12);
        tr.emplace_back(e1, e1, v22);
        b(e0) += len / 6.0 * (2 * r1 + r2);
        b(e1) += len / 6.0 * (r1 + 2 * r2);
    }
    B.resize(N, N);
    B.setFromTriplets(tr.begin(), tr.end());
    S.clear();
}

double Level2::film_area(const Film& f) { return 2.0 * PI * surf(size_t(&f - &films[0])).b.sum(); }

void Level2::section_moment(double x, int n, const Vec& uu, double r_cut,
                            const std::function<double(double)>& weight_fn, double& num, double& den) const {
    num = den = 0.0;
    const Eigen::Ref<const Vec> Tn = uu.segment(n * nrot, nrot), T0 = uu.head(nrot);
    for (const auto& ab : mesh.intervals(x)) {
        const double a = ab.first;
        const double b = std::isnan(r_cut) ? ab.second : std::min(ab.second, r_cut);
        if (b <= a) continue;
        const int ns = std::max(2, int(std::ceil((b - a) / hmesh_)) * 2);
        const std::vector<double> ed = linspace(a, b, ns);
        for (int i = 0; i < ns; ++i)
            for (int g = 0; g < 3; ++g) {
                const double rr = 0.5 * (ed[i] + ed[i + 1]) + 0.5 * (ed[i + 1] - ed[i]) * G3X[g];
                const double ww = 0.5 * (ed[i + 1] - ed[i]) * G3W[g];
                const double tn = mesh.interpolate(Tn, x, rr);
                if (std::isnan(tn)) fail("a point of the section integral lies outside the mesh");
                const double wf = weight_fn ? weight_fn(mesh.interpolate(T0, x, rr)) : 1.0;
                num += ww * wf * tn * rr * rr;
                den += ww * rr * rr * rr;
            }
    }
}

double Level2::mean_T0(double x, const Vec& uu, double r_cut) const {
    double num = 0.0, den = 0.0;
    const Eigen::Ref<const Vec> T0 = uu.head(nrot);
    for (const auto& ab : mesh.intervals(x)) {
        const double a = ab.first;
        const double b = std::isnan(r_cut) ? ab.second : std::min(ab.second, r_cut);
        if (b <= a) continue;
        const std::vector<double> rr = linspace(a, b, 8);
        double y0 = 0.0;
        for (int i = 0; i < 9; ++i) {
            const double t = mesh.interpolate(T0, x, rr[i]);
            if (std::isnan(t)) fail("a point of the section mean lies outside the mesh");
            const double y = t * rr[i];
            if (i > 0) num += 0.5 * (y + y0) * (rr[i] - rr[i - 1]);
            y0 = y;
        }
        den += 0.5 * (b * b - a * a);
    }
    return den != 0.0 ? num / den : 0.0;
}

double Level2::surface_harmonic(double x, double r, int n, const Vec& uu) const {
    return mesh.interpolate(uu.segment(n * nrot, nrot), x, r);
}

}  // namespace thermal
}  // namespace rd
