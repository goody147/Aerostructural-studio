/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * profile.cpp - profile of a body of revolution (profile.hpp).
 */
#include "geom/profile.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <set>
#include <stdexcept>
#include <string>

namespace rd {
namespace geom {

namespace {

const double kPi = 3.141592653589793238463;

std::string g(double v) {
    char buf[40];
    std::snprintf(buf, sizeof buf, "%.9g", v);
    return buf;
}
// a mod m for m > 0, in [0, m)
double mod(double a, double m) {
    double v = std::fmod(a, m);
    if (v != 0.0 && v < 0.0) v += m;
    return v;
}
// x rounded to 12 decimal places
double round12(double x) {
    char buf[64];
    std::snprintf(buf, sizeof buf, "%.12f", x);
    return std::strtod(buf, nullptr);
}
bool same(const Point& a, const Point& b) { return a.x == b.x && a.r == b.r; }

// edges of a line of items; cur receives its last point
std::vector<Edge> chain(const std::vector<Item>& items, Point& cur) {
    std::vector<Edge> out;
    bool has = false;
    for (const Item& it : items) {
        if (it.arc) {
            if (!has) throw std::runtime_error("an arc needs a point before it");
            Edge e;
            e.p0 = cur, e.p1 = it.p, e.arc = true, e.c = it.c, e.ccw = it.ccw;
            const double R0 = e.radius(), R1 = std::hypot(it.p.x - it.c.x, it.p.r - it.c.r);
            if (!(R0 > 0.0) || std::fabs(R1 - R0) > 1e-6 * R0)
                throw std::runtime_error("the two ends of an arc do not have the same distance from its center (" +
                                         g(R0) + " and " + g(R1) + ")");
            out.push_back(e);
        } else if (has && !same(it.p, cur)) {
            Edge e;
            e.p0 = cur, e.p1 = it.p;
            out.push_back(e);
        }
        cur = it.p;
        has = true;
    }
    return out;
}

}  // namespace

// ------------------------------------------------------------------------------------------------- edges
double Edge::radius() const { return std::hypot(p0.x - c.x, p0.r - c.r); }

void Edge::angles(double& t0, double& sweep) const {
    t0 = std::atan2(p0.r - c.r, p0.x - c.x);
    const double t1 = std::atan2(p1.r - c.r, p1.x - c.x);
    if (ccw) {
        const double d = mod(t1 - t0, 2.0 * kPi);
        sweep = d > 0.0 ? d : 2.0 * kPi;
    } else {
        const double d = -mod(t0 - t1, 2.0 * kPi);
        sweep = d < 0.0 ? d : -2.0 * kPi;
    }
}

Point Edge::at(double angle) const {
    const double R = radius();
    Point p;
    p.x = c.x + R * std::cos(angle);
    p.r = c.r + R * std::sin(angle);
    return p;
}

Edge Edge::reversed() const {
    Edge e = *this;
    e.p0 = p1, e.p1 = p0;
    e.ccw = !ccw;
    return e;
}

// ------------------------------------------------------------------------------------------------- sections
Section annuli_section(const std::vector<std::pair<double, double>>& intervals, double r_cut, double r_low) {
    Section s;
    double rmax = 0.0, rmin = std::numeric_limits<double>::infinity();
    for (const auto& ab : intervals) {
        const double a = std::max(ab.first, r_low);
        double b = ab.second;
        if (!std::isnan(r_cut)) b = std::min(b, r_cut);
        if (b <= a) continue;
        s.A += kPi * (b * b - a * a);
        s.I += kPi / 4.0 * (std::pow(b, 4) - std::pow(a, 4));
        rmax = std::max(rmax, b);
        rmin = std::min(rmin, a);
    }
    s.r_out = rmax;
    s.r_in = std::isinf(rmin) ? 0.0 : rmin;
    return s;
}

// ------------------------------------------------------------------------------------------------- profile
double Profile::Piece::at(double x) const {
    if (arc) {
        const double u = x - c.x;
        return c.r + s * std::sqrt(std::max(R * R - u * u, 0.0));
    }
    return p0.r + (p1.r - p0.r) * (x - p0.x) / (p1.x - p0.x);
}

bool Profile::Piece::crossing(double x, double& r) const {
    const double lo = std::min(p0.x, p1.x), hi = std::max(p0.x, p1.x);
    if (!(lo < x && x < hi)) return false;
    r = at(x);
    return true;
}

Profile::Profile(const std::vector<Edge>& edges) : edges_(edges), first_(1, 0) {
    if (edges_.empty()) throw std::runtime_error("the profile has no edge");
    for (size_t i = 0; i < edges_.size(); ++i) {
        const Edge& a = edges_[i];
        const Edge& b = edges_[(i + 1) % edges_.size()];
        if (std::hypot(a.p1.x - b.p0.x, a.p1.r - b.p0.r) > 1e-9)
            throw std::runtime_error("the profile is not closed at x = " + g(a.p1.x) + ", r = " + g(a.p1.r));
        for (const Point* p : {&a.p0, &a.p1})
            if (p->r < -1e-12)
                throw std::runtime_error("a point of the profile lies below the axis: x = " + g(p->x) + ", r = " +
                                         g(p->r));
    }
    for (const Edge& e : edges_) {
        if (!e.arc) {
            Piece q;
            q.p0 = e.p0, q.p1 = e.p1;
            pieces_.push_back(q);
            continue;
        }
        // an arc is cut at its vertical tangents (angles k pi), so that x is monotonic on every piece
        double t0, d;
        e.angles(t0, d);
        std::vector<double> cuts = {t0};
        const int k0 = int(std::floor(std::min(t0, t0 + d) / kPi)) + 1;
        const int k1 = int(std::ceil(std::max(t0, t0 + d) / kPi)) - 1;
        std::vector<double> ks;
        for (int k = k0; k <= k1; ++k) {
            const double t = k * kPi;
            if (std::fabs(t - t0) > 1e-12 && std::fabs(t - t0 - d) > 1e-12) ks.push_back(t);
        }
        if (d < 0.0) std::reverse(ks.begin(), ks.end());
        cuts.insert(cuts.end(), ks.begin(), ks.end());
        cuts.push_back(t0 + d);
        const double R = e.radius();
        for (size_t i = 0; i + 1 < cuts.size(); ++i) {
            const double a = cuts[i], b = cuts[i + 1];
            Piece q;
            q.arc = true;
            q.c = e.c, q.R = R;
            q.p0 = a == t0 ? e.p0 : e.at(a);
            q.p1 = b == t0 + d ? e.p1 : e.at(b);
            q.s = std::sin(0.5 * (a + b)) >= 0.0 ? 1.0 : -1.0;
            pieces_.push_back(q);
        }
    }
}

Profile Profile::from_outline(const std::vector<Item>& items) {
    Point cur;
    std::vector<Edge> e = chain(items, cur);
    if (e.empty()) throw std::runtime_error("an outline needs at least three points");
    const Point first = e[0].p0;
    if (!same(cur, first)) {
        Edge c;
        c.p0 = cur, c.p1 = first;
        e.push_back(c);
    }
    return Profile(e);
}

Profile Profile::from_radii(const std::vector<Item>& outer, const std::vector<Item>& bore) {
    Point eo, ei;
    const std::vector<Edge> so = chain(outer, eo);
    if (so.empty()) throw std::runtime_error("the outer line needs at least two points");
    const double x0 = so[0].p0.x, x1 = eo.x;
    if (!(x1 > x0)) throw std::runtime_error("the outer line must run from the smaller x to the larger x");
    std::vector<Item> inner = bore;
    if (inner.empty()) {
        inner.resize(2);
        inner[0].p.x = x0, inner[1].p.x = x1;
    }
    const std::vector<Edge> si = chain(inner, ei);
    if (si.empty()) throw std::runtime_error("the bore line needs at least two points");
    if (std::fabs(si[0].p0.x - x0) > 1e-12 || std::fabs(ei.x - x1) > 1e-12)
        throw std::runtime_error("the outer line and the bore line must start and end at the same x");
    std::vector<Edge> e = so;
    if (!same(ei, eo)) {
        Edge c;
        c.p0 = eo, c.p1 = ei;
        e.push_back(c);
    }
    for (size_t i = si.size(); i-- > 0;) e.push_back(si[i].reversed());
    if (!same(si[0].p0, so[0].p0)) {
        Edge c;
        c.p0 = si[0].p0, c.p1 = so[0].p0;
        e.push_back(c);
    }
    const Profile out(e);
    if (!bore.empty()) {
        // the bore line must lie inside the body under the outer line: checked between the breakpoints, at the
        // middle and beside the two ends of each interval, so that two lines that cross are found
        const Profile body = from_radii(outer, {}), hole = from_radii(bore, {});
        const std::vector<double> bk = out.breakpoints();
        for (size_t i = 0; i + 1 < bk.size(); ++i) {
            const double a = bk[i], b = bk[i + 1];
            if (!(b - a > 1e-12)) continue;
            for (double xm : {a + 1e-6 * (b - a), 0.5 * (a + b), b - 1e-6 * (b - a)}) {
                const std::vector<std::pair<double, double>> metal = body.intervals(xm);
                for (double rb : hole.crossings(xm)) {
                    if (!(rb > 0.0)) continue;  // the axis
                    bool inside = false;
                    for (const auto& ab : metal) inside = inside || (rb >= ab.first && rb < ab.second);
                    if (!inside)
                        throw std::runtime_error("the bore line does not lie below the outer line at x = " + g(xm));
                }
            }
        }
    }
    return out;
}

Profile Profile::with_cavities(const std::vector<std::vector<Item>>& outlines) const {
    Profile out = *this;
    std::vector<Profile> part = {*this};
    for (const std::vector<Item>& items : outlines) {
        const Profile c = from_outline(items);
        for (const Edge& e : c.edges_)
            if (e.p0.r <= 1e-12)
                throw std::runtime_error("a cavity that reaches the axis is a part of the outline of the body");
        out.first_.push_back(int(out.edges_.size()));
        out.edges_.insert(out.edges_.end(), c.edges_.begin(), c.edges_.end());
        out.pieces_.insert(out.pieces_.end(), c.pieces_.begin(), c.pieces_.end());
        part.push_back(c);
    }
    // Along the radius the outline of a cavity is met inside the metal of the body and outside the other cavities.
    // This is checked between the breakpoints, at the middle and beside the two ends of each interval, so that
    // outlines that cross are found.
    const std::vector<double> bk = out.breakpoints();
    for (size_t i = 0; i + 1 < bk.size(); ++i) {
        const double a = bk[i], b = bk[i + 1];
        if (!(b - a > 1e-12)) continue;
        for (double xm : {a + 1e-6 * (b - a), 0.5 * (a + b), b - 1e-6 * (b - a)}) {
            std::vector<std::pair<double, size_t>> met;
            for (size_t k = 0; k < part.size(); ++k)
                for (double r : part[k].crossings(xm)) met.emplace_back(r, k);
            std::sort(met.begin(), met.end());
            bool metal = false;
            size_t in = 0;  // the cavity between two of its walls; 0: none
            for (const auto& m : met) {
                if (m.second == 0) {
                    metal = !metal;
                    if (in == 0) continue;
                } else if (metal && (in == 0 || in == m.second)) {
                    in = in == 0 ? m.second : 0;
                    continue;
                }
                const bool two = in != 0 && m.second != 0 && metal;
                throw std::runtime_error((two ? "two cavities overlap at x = "
                                              : "a cavity does not lie inside the metal of the body at x = ") + g(xm));
            }
        }
    }
    return out;
}

void Profile::x_range(double& x0, double& x1) const {
    x0 = std::numeric_limits<double>::infinity(), x1 = -x0;
    for (const Edge& e : edges_)
        for (double x : {e.p0.x, e.p1.x}) {
            x0 = std::min(x0, x);
            x1 = std::max(x1, x);
        }
}

std::vector<double> Profile::breakpoints() const {
    std::set<double> xs;
    for (const Piece& q : pieces_) {
        xs.insert(round12(q.p0.x));
        xs.insert(round12(q.p1.x));
    }
    return std::vector<double>(xs.begin(), xs.end());
}

std::vector<double> Profile::crossings(double x) const {
    std::vector<double> rs;
    double r;
    for (const Piece& q : pieces_)
        if (q.crossing(x, r)) rs.push_back(r);
    std::sort(rs.begin(), rs.end());
    return rs;
}

std::vector<std::pair<double, double>> Profile::intervals(double x) const {
    const std::vector<double> rs = crossings(x);
    if (rs.size() % 2)
        throw std::runtime_error("the station x = " + g(x) + " meets the outline an odd number of times (an open "
                                 "profile, or a station at a vertex)");
    std::vector<std::pair<double, double>> out;
    for (size_t i = 0; i + 1 < rs.size(); i += 2) out.emplace_back(rs[i], rs[i + 1]);
    return out;
}

Section Profile::section(double x, double r_cut, double r_low) const {
    return annuli_section(intervals(x), r_cut, r_low);
}

const Profile::Piece* Profile::surface(double x0, double x1, bool top) const {
    // the edges do not cross each other, so the outermost one at the middle is the outermost one between the stations
    const double xm = 0.5 * (x0 + x1);
    const Piece* p = nullptr;
    double r, rm = 0.0;
    for (const Piece& q : pieces_)
        if (q.crossing(xm, r) && (!p || (top ? r > rm : r < rm))) rm = r, p = &q;
    return p;
}

Surface Profile::inner(double x0, double x1) const {
    Surface f;
    if (const Piece* p = surface(x0, x1, false)) {
        f.r0 = p->at(x0);
        f.r1 = p->at(x1);
        f.r_max = std::max(f.r0, f.r1);
    }
    return f;
}

std::vector<double> Profile::slope_stations(double x0, double x1, double slope) const {
    std::vector<double> out;
    for (bool top : {true, false}) {
        const Piece* p = surface(x0, x1, top);
        if (!p || !p->arc) continue;
        for (double sign : {-1.0, 1.0}) {
            const double x = p->c.x + sign * p->R * slope / std::sqrt(1.0 + slope * slope);
            if (x > x0 && x < x1) out.push_back(x);
        }
    }
    return out;
}

Surface Profile::outer(double x0, double x1) const {
    const Piece* top = surface(x0, x1, true);
    Surface f;
    if (!top) return f;
    f.r0 = top->at(x0);
    f.r1 = top->at(x1);
    f.r_max = std::max(f.r0, f.r1);
    if (top->arc && top->s > 0.0 && x0 < top->c.x && top->c.x < x1) f.r_max = top->c.r + top->R;
    return f;
}

bool Profile::rounded(double x0, double x1) const {
    for (const Piece& q : pieces_)
        if (q.arc && std::fabs(q.c.r) > 1e-15 &&
            std::min(std::max(q.p0.x, q.p1.x), x1) - std::max(std::min(q.p0.x, q.p1.x), x0) > 1e-12)
            return true;
    return false;
}

bool Profile::rectilinear() const {
    for (const Edge& e : edges_)
        if (e.arc || !(std::fabs(e.p0.x - e.p1.x) < 1e-12 || std::fabs(e.p0.r - e.p1.r) < 1e-12)) return false;
    return true;
}

}  // namespace geom
}  // namespace rd
