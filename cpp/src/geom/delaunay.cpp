/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * delaunay.cpp - Delaunay triangulation and mesh of a profile (delaunay.hpp).
 */
#include "geom/delaunay.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>

namespace rd {
namespace geom {

namespace {

std::string g(double v) {
    char buf[40];
    std::snprintf(buf, sizeof buf, "%.9g", v);
    return buf;
}

// ------------------------------------------------------------------------------------------------- exact sums
// An expansion is a list of doubles of increasing size whose bits do not overlap. Its value is the exact sum of its
// terms and its sign is that of the last term. The operations below return expansions without zero terms.
typedef std::vector<double> Expansion;

inline void two_sum(double a, double b, double& x, double& y) {
    x = a + b;
    const double bv = x - a, av = x - bv;
    y = (a - av) + (b - bv);
}
inline void split(double a, double& hi, double& lo) {
    const double c = 134217729.0 * a;  // 2^27 + 1
    hi = c - (c - a);
    lo = a - hi;
}
inline void two_product(double a, double b, double& x, double& y) {
    x = a * b;
    double ah, al, bh, bl;
    split(a, ah, al);
    split(b, bh, bl);
    y = al * bl - (((x - ah * bh) - al * bh) - ah * bl);
}
// e + b in place
void grow(Expansion& e, double b) {
    double q = b;
    size_t k = 0;
    for (size_t i = 0; i < e.size(); ++i) {
        double s, r;
        two_sum(q, e[i], s, r);
        q = s;
        if (r != 0.0) e[k++] = r;
    }
    e.resize(k);
    if (q != 0.0) e.push_back(q);
}
Expansion add(Expansion e, const Expansion& f) {
    for (double v : f) grow(e, v);
    return e;
}
Expansion sub(Expansion e, const Expansion& f) {
    for (double v : f) grow(e, -v);
    return e;
}
Expansion scale(const Expansion& e, double b) {
    Expansion h;
    if (e.empty() || b == 0.0) return h;
    h.reserve(2 * e.size());
    double q, r;
    two_product(e[0], b, q, r);
    if (r != 0.0) h.push_back(r);
    for (size_t i = 1; i < e.size(); ++i) {
        double hi, lo, s;
        two_product(e[i], b, hi, lo);
        two_sum(q, lo, s, r);
        if (r != 0.0) h.push_back(r);
        two_sum(hi, s, q, r);
        if (r != 0.0) h.push_back(r);
    }
    if (q != 0.0) h.push_back(q);
    return h;
}
Expansion mul(const Expansion& e, const Expansion& f) {
    Expansion h;
    for (double v : f) h = add(std::move(h), scale(e, v));
    return h;
}
Expansion diff(double a, double b) {
    double x, y;
    two_sum(a, -b, x, y);
    Expansion e;
    if (y != 0.0) e.push_back(y);
    if (x != 0.0) e.push_back(x);
    return e;
}
int sign(const Expansion& e) { return e.empty() ? 0 : (e.back() > 0.0 ? 1 : -1); }

}  // namespace

// ------------------------------------------------------------------------------------------------- tests
int orientation(const Point& a, const Point& b, const Point& c) {
    const double l = (a.x - c.x) * (b.r - c.r), r = (a.r - c.r) * (b.x - c.x);
    const double det = l - r;
    const double err = 3.3306690738754716e-16 * (std::fabs(l) + std::fabs(r));
    if (det > err) return 1;
    if (det < -err) return -1;
    return sign(sub(mul(diff(a.x, c.x), diff(b.r, c.r)), mul(diff(a.r, c.r), diff(b.x, c.x))));
}

int in_circle(const Point& a, const Point& b, const Point& c, const Point& d) {
    const double adx = a.x - d.x, ady = a.r - d.r, bdx = b.x - d.x, bdy = b.r - d.r, cdx = c.x - d.x, cdy = c.r - d.r;
    const double bc1 = bdx * cdy, bc2 = cdx * bdy, ca1 = cdx * ady, ca2 = adx * cdy, ab1 = adx * bdy, ab2 = bdx * ady;
    const double al = adx * adx + ady * ady, bl = bdx * bdx + bdy * bdy, cl = cdx * cdx + cdy * cdy;
    const double det = al * (bc1 - bc2) + bl * (ca1 - ca2) + cl * (ab1 - ab2);
    const double size = (std::fabs(bc1) + std::fabs(bc2)) * al + (std::fabs(ca1) + std::fabs(ca2)) * bl +
                        (std::fabs(ab1) + std::fabs(ab2)) * cl;
    const double err = 1.1102230246251577e-15 * size;
    if (det > err) return 1;
    if (det < -err) return -1;
    const Expansion ax = diff(a.x, d.x), ay = diff(a.r, d.r), bx = diff(b.x, d.x), by = diff(b.r, d.r),
                    cx = diff(c.x, d.x), cy = diff(c.r, d.r);
    const Expansion la = add(mul(ax, ax), mul(ay, ay)), lb = add(mul(bx, bx), mul(by, by)),
                    lc = add(mul(cx, cx), mul(cy, cy));
    Expansion e = mul(la, sub(mul(bx, cy), mul(cx, by)));
    e = add(std::move(e), mul(lb, sub(mul(cx, ay), mul(ax, cy))));
    e = add(std::move(e), mul(lc, sub(mul(ax, by), mul(bx, ay))));
    return sign(e);
}

// ------------------------------------------------------------------------------------------------- triangulation
namespace {

const int kInfinity = -1;  // the vertex at infinity

// position of a cell of a 65536 by 65536 grid along the Hilbert curve
std::uint64_t hilbert(std::uint32_t x, std::uint32_t y) {
    const std::uint32_t n = 65536;
    std::uint64_t d = 0;
    for (std::uint32_t s = n / 2; s > 0; s /= 2) {
        const std::uint32_t rx = (x & s) ? 1 : 0, ry = (y & s) ? 1 : 0;
        d += std::uint64_t(s) * s * ((3 * rx) ^ ry);
        if (ry == 0) {
            if (rx == 1) {
                x = n - 1 - x;
                y = n - 1 - y;
            }
            std::swap(x, y);
        }
    }
    return d;
}

// Triangle with its three neighbors: n[i] lies across the edge from v[i] to v[i + 1]. A triangle outside the hull
// has the vertex at infinity as its last vertex; its first edge is an edge of the hull, with the outside on its left.
struct Tri {
    int v[3];
    int n[3];
};

class Triangulation {
public:
    explicit Triangulation(const std::vector<Point>& p) : p_(p) {}

    std::vector<std::array<int, 3>> run() {
        const int n = int(p_.size());
        std::vector<std::array<int, 3>> out;
        if (n < 3) return out;
        // order of insertion along a Hilbert curve: the search of a point starts near the point before it
        double x0 = p_[0].x, x1 = x0, y0 = p_[0].r, y1 = y0;
        for (const Point& q : p_) {
            x0 = std::min(x0, q.x), x1 = std::max(x1, q.x);
            y0 = std::min(y0, q.r), y1 = std::max(y1, q.r);
        }
        const double size = std::max(x1 - x0, y1 - y0);
        if (!(size > 0.0)) throw std::runtime_error("two points of the triangulation coincide");
        std::vector<std::pair<std::uint64_t, int>> key(n);
        for (int i = 0; i < n; ++i) {
            const std::uint32_t ix = std::uint32_t(std::min(65535.0, (p_[i].x - x0) / size * 65535.0));
            const std::uint32_t iy = std::uint32_t(std::min(65535.0, (p_[i].r - y0) / size * 65535.0));
            key[i] = {hilbert(ix, iy), i};
        }
        std::sort(key.begin(), key.end());
        int a = key[0].second, b = key[1].second, c = -1, kc = -1;
        if (p_[a].x == p_[b].x && p_[a].r == p_[b].r) coincide(p_[a]);
        for (int k = 2; k < n && c < 0; ++k)
            if (orientation(p_[a], p_[b], p_[key[k].second]) != 0) c = key[k].second, kc = k;
        if (c < 0) return out;  // all points on one line
        if (orientation(p_[a], p_[b], p_[c]) < 0) std::swap(a, b);
        t_.reserve(2 * size_t(n) + 8);
        t_.push_back({{a, b, c}, {1, 2, 3}});
        t_.push_back({{b, a, kInfinity}, {0, 3, 2}});
        t_.push_back({{c, b, kInfinity}, {0, 1, 3}});
        t_.push_back({{a, c, kInfinity}, {0, 2, 1}});
        alive_.assign(4, 1);
        stamp_.assign(4, 0);
        from_.assign(size_t(n) + 1, -1);
        to_.assign(size_t(n) + 1, -1);
        last_ = 0;
        for (int k = 2; k < n; ++k)
            if (k != kc) insert(key[k].second);
        for (size_t i = 0; i < t_.size(); ++i)
            if (alive_[i] && t_[i].v[2] != kInfinity) out.push_back({t_[i].v[0], t_[i].v[1], t_[i].v[2]});
        return out;
    }

private:
    const std::vector<Point>& p_;
    std::vector<Tri> t_;
    std::vector<char> alive_;
    std::vector<int> stamp_, free_, cavity_, stack_, fresh_, from_, to_;
    std::vector<std::pair<int, int>> border_;
    int mark_ = 0, last_ = 0;

    [[noreturn]] static void coincide(const Point& q) {
        throw std::runtime_error("two points of the triangulation coincide at x = " + g(q.x) + ", r = " + g(q.r));
    }
    // true when q lies inside the circle through the vertices of the triangle; for a triangle outside the hull: on
    // the outer side of its hull edge, or on that edge between its two ends
    bool holds(int t, const Point& q) const {
        const Tri& T = t_[t];
        if (T.v[2] != kInfinity) return in_circle(p_[T.v[0]], p_[T.v[1]], p_[T.v[2]], q) > 0;
        const Point& u = p_[T.v[0]];
        const Point& w = p_[T.v[1]];
        const int o = orientation(u, w, q);
        if (o != 0) return o > 0;
        if (u.x != w.x) return std::min(u.x, w.x) < q.x && q.x < std::max(u.x, w.x);
        return std::min(u.r, w.r) < q.r && q.r < std::max(u.r, w.r);
    }
    int new_tri() {
        if (!free_.empty()) {
            const int i = free_.back();
            free_.pop_back();
            alive_[i] = 1;
            return i;
        }
        t_.push_back({{0, 0, 0}, {0, 0, 0}});
        alive_.push_back(1);
        stamp_.push_back(0);
        return int(t_.size()) - 1;
    }

    void insert(int iq) {
        const Point& q = p_[iq];
        // walk from the last new triangle across the edges that have q on their outer side
        int t = last_;
        for (size_t steps = 0;; ++steps) {
            if (steps > 4 * t_.size() + 64) throw std::runtime_error("the search of the triangulation does not end");
            const Tri& T = t_[t];
            if (T.v[2] == kInfinity) break;
            int next = -1;
            for (int i = 0; i < 3 && next < 0; ++i)
                if (orientation(p_[T.v[i]], p_[T.v[(i + 1) % 3]], q) < 0) next = T.n[i];
            if (next < 0) break;
            t = next;
        }
        if (t_[t].v[2] != kInfinity)
            for (int i = 0; i < 3; ++i)
                if (p_[t_[t].v[i]].x == q.x && p_[t_[t].v[i]].r == q.r) coincide(q);
        // the triangles that hold q form a connected hole around it
        ++mark_;
        cavity_.assign(1, t);
        stack_.assign(1, t);
        border_.clear();
        stamp_[t] = mark_;
        while (!stack_.empty()) {
            const int c = stack_.back();
            stack_.pop_back();
            for (int i = 0; i < 3; ++i) {
                const int nb = t_[c].n[i];
                if (stamp_[nb] == mark_) continue;
                if (holds(nb, q)) {
                    stamp_[nb] = mark_;
                    stack_.push_back(nb);
                    cavity_.push_back(nb);
                } else {
                    border_.emplace_back(c, i);
                }
            }
        }
        // one new triangle on every edge of the hole
        const size_t nb = border_.size();
        fresh_.resize(nb);
        for (size_t k = 0; k < nb; ++k) fresh_[k] = new_tri();
        for (size_t k = 0; k < nb; ++k) {
            const int c = border_[k].first, i = border_[k].second;
            const int e0 = t_[c].v[i], e1 = t_[c].v[(i + 1) % 3], outer = t_[c].n[i];
            Tri& N = t_[fresh_[k]];
            N.v[0] = e0, N.v[1] = e1, N.v[2] = iq;
            N.n[0] = outer;
            from_[e0 + 1] = fresh_[k];
            to_[e1 + 1] = fresh_[k];
            Tri& O = t_[outer];
            for (int j = 0; j < 3; ++j)
                if (O.v[j] == e1 && O.v[(j + 1) % 3] == e0) O.n[j] = fresh_[k];
        }
        for (size_t k = 0; k < nb; ++k) {
            Tri& N = t_[fresh_[k]];
            N.n[1] = from_[N.v[1] + 1];  // across the edge to q: the triangle whose edge of the hole starts there
            N.n[2] = to_[N.v[0] + 1];    // across the edge from q: the triangle whose edge of the hole ends there
        }
        for (size_t k = 0; k < nb; ++k) {
            Tri& N = t_[fresh_[k]];
            if (N.v[1] == kInfinity) {
                const Tri o = N;
                N = {{o.v[2], o.v[0], o.v[1]}, {o.n[2], o.n[0], o.n[1]}};
            } else if (N.v[0] == kInfinity) {
                const Tri o = N;
                N = {{o.v[1], o.v[2], o.v[0]}, {o.n[1], o.n[2], o.n[0]}};
            } else {
                last_ = fresh_[k];
            }
        }
        for (int c : cavity_) {
            alive_[c] = 0;
            free_.push_back(c);
        }
    }
};

// points of the list inside the closed polygons (even-odd rule along x); next: the point after each point
bool inside(const std::vector<Point>& poly, const std::vector<int>& next, double x, double y) {
    bool in = false;
    for (size_t i = 0; i < next.size(); ++i) {
        const Point& a = poly[i];
        const Point& b = poly[next[i]];
        if (a.r == b.r) continue;
        if (((a.r > y) != (b.r > y)) && (x < (b.x - a.x) * (y - a.r) / (b.r - a.r) + a.x)) in = !in;
    }
    return in;
}

// true when the point is farther than the distance d from every segment of the closed polygons
bool away(const std::vector<Point>& poly, const std::vector<int>& next, double x, double y, double d) {
    const double m = d * (1.0 + 1e-9);
    for (size_t i = 0; i < next.size(); ++i) {
        const Point& a = poly[i];
        const Point& b = poly[next[i]];
        if (x < std::min(a.x, b.x) - m || x > std::max(a.x, b.x) + m || y < std::min(a.r, b.r) - m ||
            y > std::max(a.r, b.r) + m)
            continue;
        const double abx = b.x - a.x, aby = b.r - a.r;
        const double l2 = abx * abx + aby * aby;
        if (l2 == 0.0) continue;
        const double s = std::min(std::max(((x - a.x) * abx + (y - a.r) * aby) / l2, 0.0), 1.0);
        if (!(std::hypot(x - (a.x + s * abx), y - (a.r + s * aby)) > d)) return false;
    }
    return true;
}

// values start, start + step, ... below stop
std::vector<double> range(double start, double stop, double step) {
    std::vector<double> v;
    const double len = std::ceil((stop - start) / step);
    if (!(len > 0.0)) return v;
    const double delta = (start + step) - start;
    for (long i = 0; i < long(len); ++i) v.push_back(i == 0 ? start : i == 1 ? start + step : start + i * delta);
    return v;
}

}  // namespace

std::vector<std::array<int, 3>> delaunay(const std::vector<Point>& points) { return Triangulation(points).run(); }

TriMesh profile_points(const Profile& profile, double h, double arc_tol) {
    if (!(h > 0.0)) throw std::runtime_error("the cell size of the mesh must be positive");
    if (std::isnan(arc_tol)) arc_tol = h / 50.0;
    TriMesh m;
    std::vector<Point>& B = m.nodes;
    std::vector<size_t> start;  // first point of the outline and of each cavity
    const std::vector<int>& first = profile.first_edges();
    for (size_t ie = 0; ie < profile.edges().size(); ++ie) {
        const Edge& e = profile.edges()[ie];
        if (start.size() < first.size() && int(ie) == first[start.size()]) start.push_back(B.size());
        if (e.arc) {
            double t0, d;
            e.angles(t0, d);
            const double R = e.radius();
            int n = std::max(2, int(std::ceil(std::fabs(d) * R / h)));
            if (R > arc_tol)
                n = std::max(n, int(std::ceil(std::fabs(d) / (2.0 * std::acos(std::max(0.0, 1.0 - arc_tol / R))))));
            for (int k = 0; k < n; ++k) B.push_back(k == 0 ? e.p0 : e.at(t0 + d * k / n));
        } else {
            const double L = std::hypot(e.p1.x - e.p0.x, e.p1.r - e.p0.r);
            const int n = std::max(1, int(std::ceil(L / h - 1e-9)));
            for (int k = 0; k < n; ++k) {
                Point q;
                q.x = e.p0.x + (e.p1.x - e.p0.x) * k / n;
                q.r = e.p0.r + (e.p1.r - e.p0.r) * k / n;
                B.push_back(q);
            }
        }
    }
    const size_t nb = B.size();
    m.n_outline = int(nb);
    double x0 = B[0].x, x1 = x0, r0 = B[0].r, r1 = r0;
    for (size_t k = 0; k < start.size(); ++k) {
        const size_t end = k + 1 < start.size() ? start[k + 1] : nb;
        double area = 0.0;
        for (size_t i = start[k]; i < end; ++i) {
            x0 = std::min(x0, B[i].x), x1 = std::max(x1, B[i].x);
            r0 = std::min(r0, B[i].r), r1 = std::max(r1, B[i].r);
            m.next.push_back(int(i + 1 < end ? i + 1 : start[k]));
            const Point& b = B[m.next[i]];
            area += B[i].x * b.r - b.x * B[i].r;
        }
        m.area += (k == 0 ? 0.5 : -0.5) * std::fabs(area);
    }
    const double dy = h * std::sqrt(3.0) / 2.0;
    const std::vector<double> rows = range(r0 + 0.5 * dy, r1, dy);
    for (size_t j = 0; j < rows.size(); ++j) {
        const double off = j % 2 ? 0.5 * h : 0.0;
        for (double x : range(x0 + 0.5 * h + off, x1, h))
            if (inside(B, m.next, x, rows[j]) && away(B, m.next, x, rows[j], 0.6 * h)) {
                Point q;
                q.x = x, q.r = rows[j];
                m.nodes.push_back(q);
            }
    }
    return m;
}

TriMesh mesh_profile(const Profile& profile, double h, double arc_tol) {
    TriMesh m = profile_points(profile, h, arc_tol);
    const std::vector<Point>& P = m.nodes;
    const size_t nb = size_t(m.n_outline);
    double sum = 0.0;
    std::set<std::pair<int, int>> have;
    for (const std::array<int, 3>& t : delaunay(P)) {
        const Point &a = P[t[0]], &b = P[t[1]], &c = P[t[2]];
        // triangles outside the outline (centroid) and triangles without an area are left out
        if (!inside(P, m.next, (a.x + b.x + c.x) / 3.0, (a.r + b.r + c.r) / 3.0)) continue;
        const double a2 = (b.x - a.x) * (c.r - a.r) - (c.x - a.x) * (b.r - a.r);
        if (!(std::fabs(a2) > 1e-14 * h * h)) continue;
        m.tris.push_back(t);
        sum += 0.5 * std::fabs(a2);
        for (int j = 0; j < 3; ++j) have.insert({std::min(t[j], t[(j + 1) % 3]), std::max(t[j], t[(j + 1) % 3])});
    }
    int absent = 0, first = -1;
    for (size_t k = 0; k < nb; ++k) {
        const int i = int(k), j = m.next[k];
        if (!have.count({std::min(i, j), std::max(i, j)})) {
            if (first < 0) first = i;
            ++absent;
        }
    }
    if (absent)
        throw std::runtime_error("the mesh does not contain " + std::to_string(absent) +
                                 " segments of the outline (the first at x = " + g(P[first].x) + ", r = " +
                                 g(P[first].r) + "): use a smaller cell size");
    if (std::fabs(sum - m.area) > 1e-9 * m.area)
        throw std::runtime_error("the area of the mesh, " + g(sum) + ", differs from that of the outline, " +
                                 g(m.area) + ": use a smaller cell size");
    return m;
}

}  // namespace geom
}  // namespace rd
