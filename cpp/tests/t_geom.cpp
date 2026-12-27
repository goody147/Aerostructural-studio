// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026 RotorDyn Studio contributors
//
// t_geom.cpp - profiles of bodies of revolution, the Delaunay triangulation, the mesh of a profile and the view
// factors of an annulus of finite length (src/geom, src/thermal/correlations), and their use by the thermal model of
// a deck.
//
//   (1) profiles: breakpoints, radial intervals and sections against a separate Python implementation that is not part
//       of this distribution (tests/ref_geom.txt), the angles of arcs, malformed profiles;
//   (2) the orientation of three points and the position of a point against a circle, for points that lie on one
//       line or on one circle within a few units of the last digit, against exact rational arithmetic;
//   (3) the triangulation of 500 random points against scipy (the triangulation of these points is the only one),
//       points of a grid, which lie on one circle by fours, points on one line, and 20,000 random points;
//   (4) the mesh of a profile with arcs against that of the Python implementation: the same nodes, the same number of
//       triangles and the same area; a triangle that differs has four points on one circle with a neighbor;
//   (5) closed cavities: sections, mesh, the surfaces of the thermal model and the mass of a shaft in closed form;
//   (6) the view factors of a concentric annulus of finite length against a numerical integration;
//   (7) the thermal model of a deck from a profile: the sections, the stepped mesh, and the case of the deck
//       thermal_study.rdk (mesh and films given one by one) written with a profile and film regions;
//   (8) errors of decks with profiles and end faces.
//
// Each comparison prints the difference it measured. The tolerances are 10 to 50 times the differences measured when
// the test was written.
//
//   t_geom [folder of the tests] [folder for result files]
//   (defaults tests and build/t_geom; run from the folder cpp)
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include "core/process.hpp"
#include "core/sample.hpp"
#include "deck/deck.hpp"
#include "deck/lateral.hpp"
#include "deck/run.hpp"
#include "deck/study.hpp"
#include "geom/delaunay.hpp"
#include "geom/profile.hpp"
#include "thermal/correlations.hpp"

using namespace rd;
typedef std::vector<double> Vd;
typedef std::array<int, 3> Tri3;

static bool all_ok = true;
static std::string g_tests = "tests", g_out = "build/t_geom";

static void check(const std::string& what, bool ok) {
    std::printf("  %-110s %s\n", what.c_str(), ok ? "OK" : "FAIL");
    all_ok = all_ok && ok;
}
static void within(const std::string& what, double d, double tol) {
    char buf[64];
    std::snprintf(buf, sizeof buf, ": %.1e (limit %.0e)", d, tol);
    check(what + buf, d <= tol);
}
static double num(const std::string& s) { return std::strtod(s.c_str(), nullptr); }

struct Reference {
    std::map<std::string, Vd> v;
    explicit Reference(const std::string& path) {
        std::ifstream f(path);
        if (!f) throw std::runtime_error("cannot open " + path);
        for (std::string l; std::getline(f, l);) {
            if (l.empty() || l[0] == '#') continue;
            std::istringstream is(l);
            std::string name;
            size_t n = 0;
            is >> name >> n;
            Vd& x = v[name];
            x.reserve(n);
            for (std::string w; is >> w;) x.push_back(num(w));
            if (x.size() != n) throw std::runtime_error("reference file: wrong count of " + name);
        }
    }
    const Vd& operator()(const std::string& name) const {
        const auto it = v.find(name);
        if (it == v.end()) throw std::runtime_error("reference file: no values named " + name);
        return it->second;
    }
};
static std::string read_text(const std::string& path) {
    std::ifstream f(path, std::ios::binary);
    if (!f) throw std::runtime_error("cannot open " + path);
    std::ostringstream os;
    os << f.rdbuf();
    return os.str();
}
// largest difference divided by the largest reference value (1e300 for a different count)
static double diff(const Vd& a, const Vd& ref, double floor_ = 1e-300) {
    if (a.size() != ref.size()) return 1e300;
    double d = 0.0, s = floor_;
    for (size_t i = 0; i < a.size(); ++i) {
        d = std::max(d, std::fabs(a[i] - ref[i]));
        s = std::max(s, std::fabs(ref[i]));
    }
    return d / s;
}
static Vd flat(const Eigen::MatrixXd& m) {
    Vd v;
    for (int i = 0; i < m.rows(); ++i)
        for (int j = 0; j < m.cols(); ++j) v.push_back(m(i, j));
    return v;
}
static double run_diff(const deck::ThermalRun& a, const deck::ThermalRun& b) {
    double d = diff(a.peak, b.peak);
    d = std::max(d, diff(flat(a.kap), flat(b.kap)));
    d = std::max(d, diff(flat(a.dT), flat(b.dT)));
    d = std::max(d, diff(a.T_mean, b.T_mean));
    d = std::max(d, diff(flat(a.node_T), flat(b.node_T)));
    return d;
}
static geom::Item pt(double x, double r) {
    geom::Item it;
    it.p.x = x, it.p.r = r;
    return it;
}
static geom::Item arc(double x, double r, double xc, double rc, bool ccw) {
    geom::Item it = pt(x, r);
    it.arc = true;
    it.c.x = xc, it.c.r = rc, it.ccw = ccw;
    return it;
}
static geom::Point P2(double x, double r) {
    geom::Point p;
    p.x = x, p.r = r;
    return p;
}
static bool throws(const std::function<void()>& f, const std::string& part) {
    try {
        f();
    } catch (const std::exception& e) {
        const bool ok = std::string(e.what()).find(part) != std::string::npos;
        if (!ok) std::printf("   other message: %s\n", e.what());
        return ok;
    }
    return false;
}

// the three profiles of the reference file
static geom::Profile profile_radii() {
    return geom::Profile::from_radii({pt(0.0, 0.02), pt(0.10, 0.02), pt(0.16, 0.05), pt(0.20, 0.05), pt(0.20, 0.08),
                                      pt(0.23, 0.08), pt(0.23, 0.05), pt(0.30, 0.05),
                                      arc(0.34, 0.05, 0.32, 0.06, false), pt(0.40, 0.05),
                                      arc(0.42, 0.03, 0.42, 0.05, true), pt(0.50, 0.03)},
                                     {pt(0.0, 0.01), pt(0.25, 0.01), pt(0.25, 0.015), pt(0.50, 0.015)});
}
static geom::Profile profile_outline() {
    return geom::Profile::from_outline({pt(0.0, 0.01), pt(0.0, 0.03), pt(0.05, 0.03), pt(0.05, 0.06), pt(0.02, 0.06),
                                        pt(0.02, 0.07), pt(0.08, 0.07), pt(0.08, 0.03), pt(0.12, 0.03),
                                        pt(0.12, 0.01)});
}

// ------------------------------------------------------------------------------------------------- (1) profiles
static void compare_profile(const Reference& ref, const std::string& tag, const geom::Profile& p, double r_cut,
                            const std::string& what) {
    const Vd bp = p.breakpoints();
    Vd xm, cnt, iv, A, I, ro, ri, Ac, Ic;
    for (size_t i = 0; i + 1 < bp.size(); ++i) {
        if (!(bp[i + 1] - bp[i] > 1e-12)) continue;
        const double x = 0.5 * (bp[i] + bp[i + 1]);
        xm.push_back(x);
        const auto v = p.intervals(x);
        cnt.push_back(double(v.size()));
        for (const auto& ab : v) {
            iv.push_back(ab.first);
            iv.push_back(ab.second);
        }
        const geom::Section s = p.section(x), c = p.section(x, r_cut);
        A.push_back(s.A), I.push_back(s.I), ro.push_back(s.r_out), ri.push_back(s.r_in);
        Ac.push_back(c.A), Ic.push_back(c.I);
    }
    check(what + ": breakpoints and number of intervals at the stations equal the reference",
          diff(bp, ref(tag + "_breakpoints")) == 0.0 && diff(xm, ref(tag + "_stations")) == 0.0 &&
              diff(cnt, ref(tag + "_count"), 1.0) == 0.0);
    double d = diff(iv, ref(tag + "_intervals"));
    d = std::max({d, diff(A, ref(tag + "_A")), diff(I, ref(tag + "_I")), diff(ro, ref(tag + "_r_out")),
                  diff(ri, ref(tag + "_r_in"), 1.0), diff(Ac, ref(tag + "_A_cut")), diff(Ic, ref(tag + "_I_cut"))});
    within(what + ": radial intervals, area and second moment, with and without a cut radius", d, 1e-14);
}

static void case_profiles(const Reference& ref) {
    std::printf("profiles\n");
    const geom::Profile pa = profile_radii(), pb = profile_outline();
    compare_profile(ref, "radii", pa, 0.04, "outer line with a cone, a wheel, a ball and a fillet, stepped bore");
    compare_profile(ref, "outline", pb, 0.05, "closed outline with a lip (two intervals of metal under it)");
    compare_profile(ref, "solid", geom::Profile::from_radii({pt(0.0, 0.03), pt(0.2, 0.05)}, {}), 0.035,
                    "solid cone without a bore line");
    double x0, x1;
    pa.x_range(x0, x1);
    check("range of x, number of edges (11 of the outer line, an end, 3 of the bore, an end), not rectilinear",
          x0 == 0.0 && x1 == 0.5 && pa.edges().size() == 16 && !pa.rectilinear() && pb.rectilinear() &&
              pb.edges().size() == 10);
    // arcs: start angle, swept angle and number of pieces between vertical tangents
    const Vd& a = ref("arcs");
    double da = 0.0;
    bool sense = true;
    for (size_t i = 0; i + 9 < a.size(); i += 10) {
        geom::Edge e;
        e.arc = true;
        e.p0 = P2(a[i], a[i + 1]), e.p1 = P2(a[i + 2], a[i + 3]), e.c = P2(a[i + 4], a[i + 5]);
        e.ccw = a[i + 6] != 0.0;
        double t0, d;
        e.angles(t0, d);
        da = std::max({da, std::fabs(t0 - a[i + 7]), std::fabs(d - a[i + 8])});
        sense = sense && (d > 0.0) == e.ccw;
        const geom::Edge r = e.reversed();
        double t1, d1;
        r.angles(t1, d1);
        da = std::max(da, std::fabs(d1 + d));
    }
    within("angles of five arcs, also across the cut of the angle and for a full turn; the reversed arc sweeps back",
           da, 1e-15);
    check("the sense of an arc gives the sign of its swept angle", sense);
    // an arc that passes two vertical tangents gives stations with three crossings of the outer line
    const auto iv = pa.intervals(0.299);
    check("under the overhang of the ball the station meets the outline four times",
          iv.size() == 2 && iv[0].first == 0.015 && iv[0].second == 0.05 && iv[1].first > 0.05 && iv[1].second > 0.06);
    // malformed profiles
    bool bad = throws([] { geom::Profile::from_radii({pt(0, 0.02), pt(0.1, 0.02)}, {pt(0, 0.01), pt(0.2, 0.01)}); },
                      "start and end at the same x");
    bad = bad && throws([] { geom::Profile::from_radii({pt(0.1, 0.02), pt(0, 0.02)}, {}); }, "smaller x");
    bad = bad && throws([] { geom::Profile::from_radii({pt(0, 0.02)}, {}); }, "at least two points");
    bad = bad && throws([] { geom::Profile::from_radii({arc(0.1, 0.02, 0.05, 0.02, true), pt(0.2, 0.02)}, {}); },
                        "a point before it");
    bad = bad && throws([] { geom::Profile::from_radii({pt(0, 0.02), arc(0.1, 0.02, 0.04, 0.02, true)}, {}); },
                        "same distance");
    bad = bad && throws([] { geom::Profile::from_outline({pt(0, 0.02), pt(0.1, -0.02), pt(0.1, 0.03)}); },
                        "below the axis");
    bad = bad && throws([] { geom::Profile::from_outline({pt(0, 0.02)}); }, "at least three points");
    bad = bad && throws([&] { pa.intervals(0.6); (void)pa.section(0.2); }, "odd number");
    bad = bad && throws([] { geom::Profile::from_radii({pt(0, 0.02), pt(0.1, 0.02)}, {pt(0, 0.03), pt(0.1, 0.03)}); },
                        "below the outer line");
    // two lines that cross, with the bore line below the outer line at the middle
    bad = bad && throws([] { geom::Profile::from_radii({pt(0, 0.02), pt(0.1, 0.04)}, {pt(0, 0.03), pt(0.1, 0.02)}); },
                        "below the outer line at x = 1e-07");
    check("malformed profiles rejected with a message that names the defect", bad);
}

// ------------------------------------------------------------------------------------------------- (2) tests
static void case_tests(const Reference& ref) {
    std::printf("orientation of three points and position of a point against a circle\n");
    const Vd& p = ref("orientation_points");
    const Vd& s = ref("orientation_signs");
    int wrong = 0, wrong_r = 0;
    for (size_t i = 0; i < s.size(); ++i) {
        const geom::Point a = P2(p[6 * i], p[6 * i + 1]), b = P2(p[6 * i + 2], p[6 * i + 3]),
                          c = P2(p[6 * i + 4], p[6 * i + 5]);
        wrong += geom::orientation(a, b, c) != int(s[i]);
        wrong_r += geom::orientation(b, a, c) != -int(s[i]) || geom::orientation(c, a, b) != int(s[i]);
    }
    const Vd& t = ref("orientation_tally");
    char buf[160];
    std::snprintf(buf, sizeof buf, "300 triples near one line (%d clockwise, %d on the line, %d counter-clockwise): "
                                   "the sign of the rational value", int(t[0]), int(t[1]), int(t[2]));
    check(buf, wrong == 0 && s.size() == 300);
    check("the sign changes with the order of two points and stays under a cyclic exchange", wrong_r == 0);
    const Vd& q = ref("circle_points");
    const Vd& sc = ref("circle_signs");
    wrong = 0, wrong_r = 0;
    for (size_t i = 0; i < sc.size(); ++i) {
        const geom::Point a = P2(q[8 * i], q[8 * i + 1]), b = P2(q[8 * i + 2], q[8 * i + 3]),
                          c = P2(q[8 * i + 4], q[8 * i + 5]), d = P2(q[8 * i + 6], q[8 * i + 7]);
        wrong += geom::in_circle(a, b, c, d) != int(sc[i]);
        wrong_r += geom::in_circle(b, c, a, d) != int(sc[i]);
    }
    const Vd& tc = ref("circle_tally");
    std::snprintf(buf, sizeof buf, "300 points near a circle through three others (%d outside, %d on it, %d inside): "
                                   "the sign of the rational value", int(tc[0]), int(tc[1]), int(tc[2]));
    check(buf, wrong == 0 && sc.size() == 300);
    check("the same sign for a cyclic exchange of the three points of the circle", wrong_r == 0);
}

// ------------------------------------------------------------------------------------------------- (3) triangulation
static std::set<Tri3> sorted_set(const std::vector<Tri3>& t) {
    std::set<Tri3> s;
    for (Tri3 e : t) {
        std::sort(e.begin(), e.end());
        s.insert(e);
    }
    return s;
}
// Tallies of a triangulation: triangles that are not counter-clockwise, neighbors inside the circle of a triangle,
// neighbors on the circle, edges of one triangle only; area.
struct Tally {
    int clockwise = 0, inside = 0, on_circle = 0, hull = 0;
    double area = 0.0;
};
static Tally tally(const std::vector<geom::Point>& p, const std::vector<Tri3>& t) {
    Tally out;
    std::map<std::pair<int, int>, std::vector<std::pair<int, int>>> edges;  // edge -> (triangle, opposite vertex)
    for (size_t k = 0; k < t.size(); ++k) {
        const Tri3& e = t[k];
        out.clockwise += geom::orientation(p[e[0]], p[e[1]], p[e[2]]) <= 0;
        out.area += 0.5 * ((p[e[1]].x - p[e[0]].x) * (p[e[2]].r - p[e[0]].r) -
                           (p[e[2]].x - p[e[0]].x) * (p[e[1]].r - p[e[0]].r));
        for (int j = 0; j < 3; ++j) {
            const int a = e[j], b = e[(j + 1) % 3];
            edges[{std::min(a, b), std::max(a, b)}].push_back({int(k), e[(j + 2) % 3]});
        }
    }
    for (const auto& kv : edges) {
        if (kv.second.size() == 1) ++out.hull;
        if (kv.second.size() != 2) continue;
        for (int side = 0; side < 2; ++side) {
            const Tri3& e = t[kv.second[side].first];
            const int s = geom::in_circle(p[e[0]], p[e[1]], p[e[2]], p[kv.second[1 - side].second]);
            out.inside += s > 0;
            out.on_circle += s == 0;
        }
    }
    return out;
}

static void case_triangulation(const Reference& ref) {
    std::printf("Delaunay triangulation\n");
    const Vd& xy = ref("delaunay_points");
    std::vector<geom::Point> p;
    for (size_t i = 0; i + 1 < xy.size(); i += 2) p.push_back(P2(xy[i], xy[i + 1]));
    const std::vector<Tri3> t = geom::delaunay(p);
    const Vd& rt = ref("delaunay_triangles");
    std::set<Tri3> want;
    for (size_t i = 0; i + 2 < rt.size(); i += 3) want.insert({int(rt[i]), int(rt[i + 1]), int(rt[i + 2])});
    const Tally ta = tally(p, t);
    check("500 random points: the triangles of scipy, all counter-clockwise",
          p.size() == 500 && sorted_set(t) == want && t.size() == want.size() && ta.clockwise == 0 &&
              ta.inside == 0 && ta.on_circle == 0 && int(t.size()) == 2 * 500 - 2 - ta.hull);
    // points of a grid: every cell has its four corners on one circle
    std::vector<geom::Point> grid;
    for (int j = 0; j < 5; ++j)
        for (int i = 0; i < 7; ++i) grid.push_back(P2(0.01 * i, 0.01 * j));
    const std::vector<Tri3> tg = geom::delaunay(grid);
    const Tally tb = tally(grid, tg);
    check("35 points of a grid: 48 triangles that fill the rectangle, no neighbor inside a circle, the neighbors "
          "across the diagonals on it",
          tg.size() == 48 && tb.clockwise == 0 && tb.inside == 0 && tb.on_circle >= 48 && tb.hull == 20 &&
              std::fabs(tb.area - 0.06 * 0.04) < 1e-17);
    // degenerate sets
    std::vector<geom::Point> line;
    for (int i = 0; i < 6; ++i) line.push_back(P2(0.1 * i, 0.05 * i));
    bool ok = geom::delaunay(line).empty() && geom::delaunay({P2(0, 0), P2(1, 0)}).empty();
    line.push_back(P2(0.2, 0.3));  // one point off the line: a fan of five triangles
    const std::vector<Tri3> tf = geom::delaunay(line);
    ok = ok && tf.size() == 5 && tally(line, tf).clockwise == 0;
    check("points on one line give no triangle; with one point beside the line, a fan", ok);
    check("two points at the same place are rejected",
          throws([] { geom::delaunay({P2(0, 0), P2(1, 0), P2(0, 1), P2(1, 0)}); }, "coincide") &&
              throws([] { geom::delaunay({P2(1, 1), P2(1, 1), P2(1, 1)}); }, "coincide"));
    // the order of the points does not change the triangles of a set without points on one circle
    std::vector<geom::Point> rev(p.rbegin(), p.rend());
    std::set<Tri3> back;
    for (Tri3 e : geom::delaunay(rev)) {
        for (int& k : e) k = 499 - k;
        std::sort(e.begin(), e.end());
        back.insert(e);
    }
    check("the same triangles for the points given in the opposite order", back == want);
    // many points
    Random g(3);
    std::vector<geom::Point> many;
    for (int i = 0; i < 20000; ++i) many.push_back(P2(g.uniform(), 0.2 * g.uniform()));
    const auto t0 = std::chrono::steady_clock::now();
    const std::vector<Tri3> tm = geom::delaunay(many);
    const double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    const Tally tc = tally(many, tm);
    char buf[160];
    std::snprintf(buf, sizeof buf, "20,000 random points in %.2f s: %d triangles, no neighbor inside a circle, the "
                                   "count of the hull", dt, int(tm.size()));
    check(buf, tc.clockwise == 0 && tc.inside == 0 && int(tm.size()) == 2 * 20000 - 2 - tc.hull);
}

// ------------------------------------------------------------------------------------------------- (4) mesh
// Compares a mesh with the triangles of the reference. Returns the number of triangles that differ; off receives the
// largest distance, over these triangles, of the nearest neighbor point from the circle of the triangle, divided by
// its radius. The triangulation of four points on one circle is not unique, and the reference decides in floating
// point: a triangle may differ where four points lie on one circle within the rounding.
static int mesh_differences(const std::vector<geom::Point>& p, const std::vector<Tri3>& t, const std::set<Tri3>& want,
                            double& off) {
    std::map<std::pair<int, int>, std::vector<int>> opposite;
    for (const Tri3& e : t)
        for (int j = 0; j < 3; ++j)
            opposite[{std::min(e[j], e[(j + 1) % 3]), std::max(e[j], e[(j + 1) % 3])}].push_back(e[(j + 2) % 3]);
    int n = 0;
    off = 0.0;
    for (const Tri3& e : t) {
        Tri3 s = e;
        std::sort(s.begin(), s.end());
        if (want.count(s)) continue;
        ++n;
        // center and radius of the circle through the three points
        const double ax = p[e[0]].x, ay = p[e[0]].r, bx = p[e[1]].x - ax, by = p[e[1]].r - ay, cx = p[e[2]].x - ax,
                     cy = p[e[2]].r - ay;
        const double d = 2.0 * (bx * cy - by * cx), b2 = bx * bx + by * by, c2 = cx * cx + cy * cy;
        const double ux = (cy * b2 - by * c2) / d, uy = (bx * c2 - cx * b2) / d, R = std::hypot(ux, uy);
        double nearest = 1e300;
        for (int j = 0; j < 3; ++j)
            for (int k : opposite[{std::min(e[j], e[(j + 1) % 3]), std::max(e[j], e[(j + 1) % 3])}])
                if (k != e[(j + 2) % 3])
                    nearest = std::min(nearest, std::fabs(std::hypot(p[k].x - ax - ux, p[k].r - ay - uy) - R) / R);
        off = std::max(off, nearest);
    }
    return n;
}

static void case_mesh(const Reference& ref) {
    std::printf("mesh of a profile\n");
    const geom::Profile pa = profile_radii();
    const geom::TriMesh m = geom::mesh_profile(pa, 0.006);
    Vd nodes;
    for (const geom::Point& q : m.nodes) {
        nodes.push_back(q.x);
        nodes.push_back(q.r);
    }
    const Vd& rn = ref("mesh_nodes");
    const Vd& rt = ref("mesh_triangles");
    char buf[200];
    std::snprintf(buf, sizeof buf, "profile with a cone, a ball and a fillet at the size 6 mm: %d nodes (%d on the "
                                   "outline) at the places of the reference", int(m.nodes.size()), m.n_outline);
    within(buf, diff(nodes, rn), 1e-14);
    std::set<Tri3> want;
    for (size_t i = 0; i + 2 < rt.size(); i += 3) want.insert({int(rt[i]), int(rt[i + 1]), int(rt[i + 2])});
    double off = 0.0;
    const int nd = mesh_differences(m.nodes, m.tris, want, off);
    const Tally ta = tally(m.nodes, m.tris);
    std::snprintf(buf, sizeof buf, "%d triangles as the reference, of which %d differ", int(m.tris.size()), nd);
    check(buf, m.tris.size() == want.size() && nd <= 4);
    within("where a triangle differs, a fourth point lies on its circle: distance from the circle / radius", off,
           1e-12);
    within("area of the triangles against that of the reference", std::fabs(ta.area - ref("mesh_area")[0]) / ta.area,
           1e-14);
    within("area of the triangles against the polygon of the outline points", std::fabs(ta.area - m.area) / m.area,
           1e-14);
    check("all triangles counter-clockwise, no neighbor inside the circle of a triangle",
          ta.clockwise == 0 && ta.inside == 0 && ta.hull == m.n_outline);
    // closed outline with a lip
    const geom::TriMesh mo = geom::mesh_profile(profile_outline(), 0.004);
    Vd no;
    for (const geom::Point& q : mo.nodes) {
        no.push_back(q.x);
        no.push_back(q.r);
    }
    const Vd& rc = ref("mesh_outline_counts");
    const Tally tb = tally(mo.nodes, mo.tris);
    within("outline with a lip at the size 4 mm: nodes at the places of the reference",
           diff(no, ref("mesh_outline_nodes")), 1e-14);
    check("the same number of nodes and triangles, the same area; the gap under the lip is not meshed",
          int(mo.nodes.size()) == int(rc[0]) && int(mo.tris.size()) == int(rc[1]) &&
              std::fabs(tb.area - rc[2]) < 1e-15 && tb.clockwise == 0 && tb.hull == mo.n_outline);
    // spacing of the points on an arc: the chord stays within h / 50 of the arc
    const geom::TriMesh pp = geom::profile_points(pa, 0.02);
    double sag = 0.0;
    int on_ball = 0;
    for (int i = 0; i < pp.n_outline; ++i) {
        const geom::Point& a = pp.nodes[i];
        const geom::Point& b = pp.nodes[(i + 1) % pp.n_outline];
        const double ra = std::hypot(a.x - 0.32, a.r - 0.06), rb = std::hypot(b.x - 0.32, b.r - 0.06);
        const double R = std::hypot(0.02, 0.01);
        if (std::fabs(ra - R) < 1e-12 && std::fabs(rb - R) < 1e-12) {
            ++on_ball;
            sag = std::max(sag, R - std::hypot(0.5 * (a.x + b.x) - 0.32, 0.5 * (a.r + b.r) - 0.06));
        }
    }
    check("at the size 20 mm the ball has 11 chords, each within 0.4 mm of the arc", on_ball == 11 && sag <= 0.02 / 50);
    // a wall between a notch and a tooth: without points on it, the triangles of its corners cross the wall
    const geom::Profile wall = geom::Profile::from_outline(
        {pt(0.00, 0.01), pt(0.00, 0.055), pt(0.02, 0.06), pt(0.00, 0.065), pt(0.00, 0.10), pt(0.03, 0.10),
         pt(0.03, 0.02), pt(0.04, 0.02), pt(0.04, 0.055), pt(0.035, 0.06), pt(0.04, 0.065), pt(0.04, 0.10),
         pt(0.07, 0.10), pt(0.07, 0.01)});
    check("a mesh that does not hold the outline is refused with the advice of a smaller cell size",
          throws([&] { geom::mesh_profile(wall, 0.2); }, "use a smaller cell size"));
    const geom::TriMesh mw = geom::mesh_profile(wall, 0.003);
    const Tally tw = tally(mw.nodes, mw.tris);
    within("the same outline at the size 3 mm: area of the triangles against the area of the outline, 54.25 cm2",
           std::max(std::fabs(tw.area - 0.005425), std::fabs(mw.area - 0.005425)) / 0.005425, 1e-13);
}

// ------------------------------------------------------------------------------------------------- (5) cavities
static void case_cavities() {
    std::printf("closed cavities\n");
    using thermal::PI;
    // a drum on two stub shafts with two cavities, a wall between them and a fillet in the first one
    const std::vector<geom::Item> outer = {pt(0.0, 0.03),  pt(0.05, 0.03), pt(0.05, 0.10),
                                           pt(0.25, 0.10), pt(0.25, 0.03), pt(0.30, 0.03)},
                                  front = {pt(0.06, 0.02), pt(0.14, 0.02), pt(0.14, 0.08),
                                           arc(0.13, 0.09, 0.13, 0.08, true), pt(0.06, 0.09)},
                                  rear = {pt(0.16, 0.04), pt(0.16, 0.09), pt(0.24, 0.09), pt(0.24, 0.04)};
    const geom::Profile body = geom::Profile::from_radii(outer, {}), p = body.with_cavities({front, rear});
    check("breakpoints of the outline and of its cavities",
          diff(p.breakpoints(), {0.0, 0.05, 0.06, 0.13, 0.14, 0.16, 0.24, 0.25, 0.30}) == 0.0);
    const double rf = 0.08 + std::sqrt(0.01 * 0.01 - 0.005 * 0.005);
    double d = 0.0;
    for (const Vd& s : {Vd{0.03, 0.03, 0.0, 0.0}, Vd{0.10, 0.10, 0.09, 0.02}, Vd{0.135, 0.10, rf, 0.02},
                        Vd{0.15, 0.10, 0.0, 0.0}, Vd{0.20, 0.10, 0.09, 0.04}}) {
        const geom::Section q = p.section(s[0]);
        const double A = PI * (s[1] * s[1] - s[2] * s[2] + s[3] * s[3]),
                     I = PI / 4 * (std::pow(s[1], 4) - std::pow(s[2], 4) + std::pow(s[3], 4));
        d = std::max({d, std::fabs(q.A - A) / A, std::fabs(q.I - I) / I, std::fabs(q.r_out - s[1]), std::fabs(q.r_in)});
    }
    within("sections beside, inside and between the cavities and in the fillet", d, 1e-14);
    const geom::TriMesh m = geom::mesh_profile(p, 0.005);
    const Tally t = tally(m.nodes, m.tris);
    const double exact = 2 * 0.05 * 0.03 + 0.2 * 0.10 - (0.08 * 0.07 - (1 - PI / 4) * 1e-4) - 0.08 * 0.05;
    within("mesh: area of the triangles against the polygons of the outline points",
           std::fabs(t.area - m.area) / m.area, 1e-13);
    within("mesh: area against that of the metal, of which the chords of the fillet leave out a part",
           std::fabs(t.area - exact) / exact, 1e-4);
    const int T = int(m.tris.size()), E = (3 * T + t.hull) / 2;
    check("mesh: its edge is the outline with the walls of two holes", t.hull == m.n_outline && t.clockwise == 0 &&
                                                                      int(m.nodes.size()) - E + T == -1);
    // thermal model: the films act on the outside only
    Eigen::MatrixX2d nodes(m.nodes.size(), 2);
    Eigen::MatrixX3i tris(T, 3);
    for (size_t i = 0; i < m.nodes.size(); ++i) nodes.row(Eigen::Index(i)) << m.nodes[i].x, m.nodes[i].r;
    for (int i = 0; i < T; ++i) tris.row(i) << m.tris[i][0], m.tris[i][1], m.tris[i][2];
    thermal::Material steel;
    steel.k = thermal::Prop(25.0), steel.cp = thermal::Prop(500.0), steel.rho = 7800.0;
    const thermal::Level2 l2(thermal::Mesh(nodes, tris), {steel}, 1);
    double area = 0.0;
    thermal::Film f;
    for (thermal::Where::Surface s : {thermal::Where::ALL, thermal::Where::END}) {
        f.where = thermal::Where();
        f.where.surface = s, f.where.x0 = 0.0, f.where.x1 = 0.30;
        for (int i : l2.film_edges(f)) area += 2 * PI * l2.mesh.bmid(i, 1) * l2.mesh.blen(i);
    }
    const double outside = 2 * PI * (2 * 0.05 * 0.03 + 0.2 * 0.10) + 2 * PI * (0.01 - 0.0009) + 2 * PI * 0.0009;
    within("area of the surfaces of the thermal model against the outside of the body",
           std::fabs(area - outside) / outside, 1e-13);
    int walls = 0, first = 0;
    for (char c : l2.mesh.enclosed) walls += c;
    while (m.next[first] == first + 1) ++first;  // last point of the outline of the body
    check("the edges on the walls of the cavities are known as such", walls == m.n_outline - first - 1);
    // the deck
    auto line = [](const std::vector<geom::Item>& v) {
        std::string s;
        char b[200];
        for (const geom::Item& it : v) {
            if (it.arc)
                std::snprintf(b, sizeof b, "ARC, %.17g, %.17g, %.17g, %.17g, %s", it.p.x, it.p.r, it.c.x, it.c.r,
                              it.ccw ? "CCW" : "CW");
            else
                std::snprintf(b, sizeof b, "%.17g, %.17g", it.p.x, it.p.r);
            s += (s.empty() ? "" : ", ") + std::string(b);
        }
        return s;
    };
    auto build = [&](const std::string& profile, int level = 0) {
        const std::string thermal = level == 0 ? "" :
            "@THERMAL_MODEL_DEFINITION { @BODY {ROT} @PROFILE {DRUM} @LEVEL {" + std::to_string(level) +
            "} @CELL_SIZE {0.01} @INITIAL_TEMPERATURE {300} @AMBIENT_TEMPERATURE {25} }\n"
            "@REGION_DEFINITION { @REGION_NAME {A} { @SITUATION {STILL_AIR} @SPAN {-1, 1} } }\n";
        return deck::build_lateral(deck::parse_text(
            "@MATERIAL_DEFINITION { @MATERIAL_NAME {S} { @YOUNG_MODULUS {2e11} @POISSON_RATIO {0.3} "
            "@DENSITY {7800} } }\n"
            "@PROFILE_DEFINITION { @PROFILE_NAME {DRUM} { " + profile + " } }\n"
            "@SHAFT_DEFINITION { @SHAFT_NAME {ROT} { @SPEED_RATIO {1} @ELEMENT_LENGTH {0.01} @PROFILE {DRUM} "
            "@MATERIAL_NAME {S} } }\n" + thermal, "drum.rdk"));
    };
    const std::string holes = " @CAVITY {" + line(front) + "} @CAVITY {" + line(rear) + "}";
    const deck::LatDeck k = build("@OUTER {" + line(outer) + "}" + holes);
    double mass = 0.0;
    for (const lat::Segment& s : k.model.shafts.at(0).segments) mass += 7800.0 * s.A * (s.x1 - s.x0);
    // volume of the first cavity: a ring of rectangular section without the corner outside the fillet, whose area is
    // (1 - pi / 4) R^2 and whose centroid lies R / 6 / (1 - pi / 4) above the center of the fillet
    const double R = 0.01, corner = (1 - PI / 4) * R * R, rc = 0.08 + R / 6 / (1 - PI / 4);
    const double volume = PI * (2 * 0.05 * 0.0009 + 0.2 * 0.01) -
                          (PI * 0.08 * (0.0081 - 0.0004) - 2 * PI * rc * corner) - PI * 0.08 * (0.0081 - 0.0016);
    within("mass of a shaft whose profile has two blocks @CAVITY", std::fabs(mass / 7800.0 - volume) / volume, 1e-13);
    bool said = true;
    for (int level : {1, 2})
        for (const std::string& h : {holes, " @CAVITY {" + line(front) + "}", std::string()}) {
            const deck::LatDeck q = build("@OUTER {" + line(outer) + "}" + h, level);
            std::string all;
            for (const std::string& n : q.thermal.notes)
                if (n.find("profile DRUM: ") == 0) all = n;
            const std::string part = h == holes ? "; the walls of 2 closed cavities exchange no heat"
                                                : "; the walls of 1 closed cavity exchange no heat";
            said = said && !all.empty() &&
                   (h.empty() ? all.find("cavit") == std::string::npos : all.find(part) != std::string::npos);
        }
    check("the note of a thermal model names the closed cavities, whose walls exchange no heat", said);
    // malformed cavities
    auto bad = [&](const std::vector<std::vector<geom::Item>>& c, const std::string& part) {
        return throws([&] { body.with_cavities(c); }, part);
    };
    auto rect = [](double x0, double x1, double r0, double r1) {
        return std::vector<geom::Item>{pt(x0, r0), pt(x1, r0), pt(x1, r1), pt(x0, r1)};
    };
    bool ok = bad({rect(0.01, 0.04, 0.05, 0.06)}, "inside the metal of the body at x = ");
    ok = bad({rect(0.10, 0.20, 0.09, 0.11)}, "inside the metal") && ok;
    ok = bad({rect(0.02, 0.10, 0.01, 0.05)}, "inside the metal") && ok;
    ok = bad({front, rect(0.13, 0.15, 0.03, 0.05)}, "two cavities overlap at x = ") && ok;
    ok = bad({front, rect(0.08, 0.10, 0.04, 0.05)}, "two cavities overlap") && ok;
    ok = bad({rect(0.10, 0.20, 0.0, 0.05)}, "reaches the axis") && ok;
    ok = throws([&] { build("@SECTION_SPAN { @X {0, 1} @AREA {1e-3} @INERTIA {1e-7} @OUTER_RADIUS {0.03} "
                            "@INNER_RADIUS {0.01} }" + holes); }, "by its outline or by a table of sections") && ok;
    check("cavities outside the body, across its surface, over each other or on the axis are errors", ok);
}

// ------------------------------------------------------------------------------------------------- (6) view factors
static void case_view_factors(const Reference& ref) {
    std::printf("view factors of a concentric annulus of finite length\n");
    using namespace thermal::cor;
    const Vd& c = ref("view_cases");
    Vd oo, oi;
    double closure = 0.0;
    for (size_t i = 0; i + 2 < c.size(); i += 3) {
        oo.push_back(howell_outer_to_itself(c[i], c[i + 1], c[i + 2]));
        oi.push_back(howell_cylinder_to_coaxial(c[i], c[i + 1], c[i + 2]));
        closure = std::max(closure, oo.back() + oi.back());
    }
    within("casing to itself, 9 annuli with Do / Di from 1.1 to 10 and length / Di from 0.5 to 50", diff(oo, ref(
           "view_outer_to_itself")), 1e-9);
    within("casing to rotor, the same annuli", diff(oi, ref("view_outer_to_inner")), 1e-13);
    check("the two factors leave a share for the end faces", closure < 1.0);
    within("a long annulus: the casing sees the rotor with Di / Do and itself with the rest",
           std::max(std::fabs(howell_cylinder_to_coaxial(0.1, 0.25, 1e4) - 0.4),
                    std::fabs(howell_outer_to_itself(0.1, 0.25, 1e4) - 0.6)), 1e-4);
}

// ------------------------------------------------------------------------------------------------- (7) decks
static void case_decks() {
    std::printf("thermal model of a deck from a profile\n");
    using namespace deck;
    // stepped rotor of thermal_regions.rdk: sections from the shaft against the same rotor as a profile
    const std::string text = read_text(g_tests + "/decks/thermal_regions.rdk");
    const size_t i0 = text.find("@THERMAL_MODEL_DEFINITION");
    const std::string profile =
        "@PROFILE_DEFINITION { @PROFILE_NAME {STEPS} {\n"
        "    @OUTER {0, 0.020,  0.10, 0.020,  0.10, 0.060,  0.12, 0.060,  0.12, 0.025,  0.30, 0.025,  0.30, 0.030,\n"
        "            0.42, 0.030}\n"
        "    @BORE {0, 0.010,  0.12, 0.010,  0.12, 0.015,  0.30, 0.015,  0.30, 0.020,  0.42, 0.020} } }\n";
    std::string with = text;
    with.insert(with.find("@BODY", i0), "@PROFILE {STEPS} ");
    with.insert(i0, profile);
    const LatDeck d0 = build_lateral(parse_text(text, "shaft.rdk"));
    const LatDeck d1 = build_lateral(parse_text(with, "profile.rdk"));
    const lat::System s(d0.model);
    double ds = 0.0;
    bool counts = d1.thermal.sections.size() == 4 && d0.thermal.sections.size() == 4;
    for (size_t i = 0; i < 4 && counts; ++i) {
        const ThermalDeck::Section &a = d1.thermal.sections[i], &b = d0.thermal.sections[i];
        ds = std::max({ds, std::fabs(a.x0 - b.x0), std::fabs(a.x1 - b.x1), std::fabs(a.ro / b.ro - 1.0),
                       std::fabs(a.ri / b.ri - 1.0), std::fabs(a.A / b.A - 1.0), std::fabs(a.I / b.I - 1.0)});
    }
    check("level 1: four sections between the breakpoints of the profile", counts);
    within("the sections of the profile against those of the shaft", ds, 1e-14);
    ThermalOptions o;
    o.t_end = 600.0, o.dt = 30.0;
    const StudyPoint u{};
    const ThermalRun r0 = run_thermal(s, study_deck(d0.thermal, FORM_STAGNANT_CAP, u), o, {}, {});
    const ThermalRun r1 = run_thermal(s, study_deck(d1.thermal, FORM_STAGNANT_CAP, u), o, {}, {});
    within("level 1: a run of the model from the profile against the run of the model from the shaft",
           run_diff(r1, r0), 1e-13);
    // level 2 on the stepped mesh
    auto level2 = [](std::string t) {
        const std::string a = "@LEVEL {1}";
        t.replace(t.find(a), a.size(), "@LEVEL {2}");
        return t;
    };
    const LatDeck e0 = build_lateral(parse_text(level2(text), "shaft2.rdk"));
    const LatDeck e1 = build_lateral(parse_text(level2(with), "profile2.rdk"));
    std::string forced = level2(with);
    forced.insert(forced.find("@BODY", forced.find("@THERMAL_MODEL_DEFINITION")), "@MESH {DELAUNAY} ");
    const LatDeck e2 = build_lateral(parse_text(forced, "profile3.rdk"));
    auto noted = [](const ThermalDeck& t, const std::string& part) {
        for (const std::string& n : t.notes)
            if (n.find("profile STEPS:") == 0 && n.find(part) != std::string::npos) return true;
        return false;
    };
    char line[160];
    std::snprintf(line, sizeof line, "level 2: a profile of steps takes the stepped mesh; on request a Delaunay mesh "
                                     "(%d nodes, %d triangles)", int(e2.thermal.mesh_nodes.rows()),
                  int(e2.thermal.mesh_tris.rows()));
    check(line, e1.thermal.mesh_nodes.rows() == 0 && e2.thermal.mesh_nodes.rows() > 60 &&
                    e2.thermal.mesh_tris.rows() > 60 && noted(e1.thermal, "stepped mesh") &&
                    noted(e2.thermal, "Delaunay mesh of"));
    const ThermalRun q0 = run_thermal(s, study_deck(e0.thermal, FORM_STAGNANT_CAP, u), o, {}, {});
    const ThermalRun q1 = run_thermal(s, study_deck(e1.thermal, FORM_STAGNANT_CAP, u), o, {}, {});
    const ThermalRun q2 = run_thermal(s, study_deck(e2.thermal, FORM_STAGNANT_CAP, u), o, {}, {});
    within("level 2, stepped mesh: the model from the profile against the model from the shaft", run_diff(q1, q0),
           1e-13);
    within("level 2: largest bow on the Delaunay mesh against the stepped mesh of the same size",
           std::fabs(q2.peak_max / q1.peak_max - 1.0), 5e-4);
    within("level 2 against level 1: largest bow", std::fabs(q1.peak_max / r1.peak_max - 1.0), 2e-1);

    // the case of thermal_study.rdk from a profile and film regions
    const LatDeck twin = build_lateral(parse_file(g_tests + "/decks/thermal_study.rdk"));
    const LatDeck prof = build_lateral(parse_file(g_tests + "/decks/thermal_profile.rdk"));
    const lat::System st(twin.model);
    const ThermalDeck& tw = twin.thermal;
    const ThermalDeck& tp = prof.thermal;
    const LatAnalysis& an = prof.analyses.at(0);
    bool shape = tp.sections.size() == tw.sections.size() && tp.mesh_nodes.rows() == tw.mesh_nodes.rows() &&
                 tp.mesh_tris.rows() == tw.mesh_tris.rows() && tp.regions.size() == 4 && tp.cavities.size() == 1;
    check("the same number of sections, nodes and triangles as the deck with the mesh written out", shape);
    if (!shape) return;
    ds = 0.0;
    for (size_t i = 0; i < tp.sections.size(); ++i) {
        const ThermalDeck::Section &a = tp.sections[i], &b = tw.sections[i];
        ds = std::max({ds, std::fabs(a.x0 - b.x0), std::fabs(a.x1 - b.x1), std::fabs(a.ro / b.ro - 1.0),
                       std::fabs(a.ri / b.ri - 1.0), std::fabs(a.A / b.A - 1.0), std::fabs(a.I / b.I - 1.0)});
    }
    within("sections with the metal at the middle between the breakpoints (the cone at its mean radius)", ds, 1e-14);
    within("nodes of the mesh against the nodes written out", (tp.mesh_nodes - tw.mesh_nodes).cwiseAbs().maxCoeff(),
           1e-15);
    std::vector<geom::Point> pts;
    std::vector<Tri3> tris;
    std::set<Tri3> want;
    for (int i = 0; i < tp.mesh_nodes.rows(); ++i) pts.push_back(P2(tp.mesh_nodes(i, 0), tp.mesh_nodes(i, 1)));
    for (int i = 0; i < tp.mesh_tris.rows(); ++i) {
        tris.push_back({tp.mesh_tris(i, 0), tp.mesh_tris(i, 1), tp.mesh_tris(i, 2)});
        Tri3 e = {tw.mesh_tris(i, 0), tw.mesh_tris(i, 1), tw.mesh_tris(i, 2)};
        std::sort(e.begin(), e.end());
        want.insert(e);
    }
    double off = 0.0;
    const int nd = mesh_differences(pts, tris, want, off);
    char buf[200];
    std::snprintf(buf, sizeof buf, "%d of %d triangles differ from those written out", nd, int(tris.size()));
    check(buf, nd <= 4);
    within("where a triangle differs, a fourth point lies on its circle: distance from the circle / radius", off,
           1e-12);
    // the films of the regions on the mesh written out, with its view factors: the run of the written films
    check("the run of the deck: upper estimate, ten inputs away from their values",
          an.thermal.form == FORM_STAGNANT_CAP && an.thermal.point[IN_FIRST_HARMONIC] == 0.4 &&
              an.thermal.point[IN_CAVITY_EMISSIVITY] == -0.8 && an.thermal.point[IN_DRAFT] == -0.2);
    const thermal::films::EndFaces* ef_twin = nullptr;
    for (const ThermalFilm& f : tw.films)
        if (f.name == "CONE") ef_twin = &f.ring.end_faces;
    ThermalDeck on_twin = tp;
    on_twin.mesh_nodes = tw.mesh_nodes, on_twin.mesh_tris = tw.mesh_tris;
    prepare_study(on_twin);
    ThermalDeck films = study_deck(on_twin, an.thermal.form, an.thermal.point);
    thermal::films::EndFaces mine;
    for (ThermalFilm& f : films.films)
        if (f.name == "CONE") {
            mine = f.ring.end_faces;
            f.ring.end_faces.F_io = ef_twin->F_io, f.ring.end_faces.F_oo = ef_twin->F_oo;
        }
    ThermalOptions oc = an.thermal;
    const ThermalRun rt = run_thermal(st, tw, oc, {}, {});
    const ThermalRun ra = run_thermal(st, films, oc, {}, {});
    within("films of the regions on the mesh and with the view factors written out: bow, curvature, temperatures",
           run_diff(ra, rt), 1e-13);
    check("the casing nodes of the regions have the names of the written films", ra.node_names == rt.node_names);
    // view factors: closed forms against the ray count of the written deck
    within("view factors of the end faces: closed forms against the ray count of the written deck (rotor to "
           "casing, casing to casing)",
           std::max(std::fabs(mine.F_io - ef_twin->F_io), std::fabs(mine.F_oo - ef_twin->F_oo)), 5e-3);
    check("end faces of the region: emissivity 0.85, loss coefficient 4, the length of the ring, no capacity",
          mine.on && mine.eps == 0.85 && mine.U == 4.0 && mine.length == 0.0 && mine.C == 0.0);
    // the deck itself: own mesh and closed forms
    const ThermalRun rp = run_thermal(st, study_deck(tp, an.thermal.form, an.thermal.point), oc, {}, {});
    ThermalDeck own_mesh = study_deck(tp, an.thermal.form, an.thermal.point);
    for (ThermalFilm& f : own_mesh.films)
        if (f.name == "CONE") f.ring.end_faces.F_io = ef_twin->F_io, f.ring.end_faces.F_oo = ef_twin->F_oo;
    const ThermalRun rm = run_thermal(st, own_mesh, oc, {}, {});
    // the diagonal of four points on one circle is free, so another compiler may place it differently
    within("own mesh against the mesh written out, the same view factors: largest bow",
           std::fabs(rm.peak_max / rt.peak_max - 1.0), 1e-4);
    within("closed forms against the ray count, the same mesh: largest bow",
           std::fabs(rp.peak_max / rm.peak_max - 1.0), 1e-4);
    within("the deck against the deck with the mesh and the films written out: bow, curvature, temperatures",
           run_diff(rp, rt), 2e-4);
    // result files of the driver
    RunOptions opt;
    opt.outdir = g_out + "/profile";
    opt.verbose = false;
    opt.threads = 1;
    std::remove((opt.outdir + "/COOL_summary.csv").c_str());
    run_blocks(parse_file(g_tests + "/decks/thermal_profile.rdk"), "thermal_profile.rdk", opt);
    const std::string log = read_text(opt.outdir + "/log.txt");
    std::ifstream sf(opt.outdir + "/COOL_summary.csv");
    std::string head, row;
    std::getline(sf, head);
    std::getline(sf, row);
    check("the driver writes the run and names the profile, its mesh and the flow form in the log",
          std::fabs(num(row.substr(0, row.find(','))) - rp.peak_max) == 0.0 &&
              log.find("profile ROTOR: 5 sections between its breakpoints; Delaunay mesh of") != std::string::npos &&
              log.find("films of the regions for the flow form STAGNANT_CAP") != std::string::npos);
}

// ------------------------------------------------------------------------------------------------- (8) errors
static void case_errors() {
    std::printf("errors of decks with profiles and end faces\n");
    const std::string text = read_text(g_tests + "/decks/thermal_regions.rdk");
    const size_t i0 = text.find("@THERMAL_MODEL_DEFINITION"), i1 = text.find("@REGION_DEFINITION");
    const std::string lateral = text.substr(0, i0), model = text.substr(i0, i1 - i0);
    auto prof = [](const std::string& body) {
        return "@PROFILE_DEFINITION { @PROFILE_NAME {P} { " + body + " } }\n";
    };
    const std::string steps = prof("@OUTER {0, 0.02, 0.42, 0.02} @BORE {0, 0.01, 0.42, 0.01}");
    const std::string cone = prof("@OUTER {0, 0.02, 0.42, 0.04} @BORE {0, 0.01, 0.42, 0.01}");
    auto use = [&](const std::string& extra) {
        std::string m = model;
        m.insert(m.find("@BODY"), extra + " ");
        return m;
    };
    auto reg = [](const std::string& body) { return "@REGION_DEFINITION { @REGION_NAME {A} { " + body + " } }\n"; };
    const std::string still = reg("@SITUATION {STILL_AIR}");
    const std::string ann = "@SITUATION {SEALED_ANNULUS} @CASING_DIAMETER {0.2} ";
    auto film = [](const std::string& ends) {
        return "@FILM_DEFINITION { @FILM_NAME {A} { @FILM_TYPE {ANNULUS_RING} @SPAN {0.12, 0.30} @LENGTH {0.18}\n"
               "    @ROTOR_DIAMETER {0.05} @CASING_DIAMETER {0.09} @CASING_CAPACITY {500} @ROTOR_EMISSIVITY {0.6}\n"
               "    @END_FACES {" + ends + "} } }\n";
    };
    auto level2 = [](std::string t) {
        const std::string a = "@LEVEL {1}";
        t.replace(t.find(a), a.size(), "@LEVEL {2}");
        return t;
    };
    const std::string bad[] = {
        use("@PROFILE {P}") + still,
        steps + use("@PROFILE {Q}") + still,
        steps + steps + use("@PROFILE {P}") + still,
        steps + use("@PROFILE {P} @SECTION {0, 0.42, 0.02, 0.01}") + still,
        steps + use("@MESH {AUTO}") + still,
        steps + use("@PROFILE {P} @MESH {AUTO}") + still,
        steps + level2(use("@PROFILE {P} @MESH {FINE}")) + still,
        cone + level2(use("@PROFILE {P} @MESH {STEPPED}")) + still,
        cone + level2(use("@PROFILE {P} @MESH_NODES {0, 0, 1, 0, 0, 1} @MESH_TRIANGLES {1, 2, 3}")) + still,
        cone + level2(use("@PROFILE {P} @CELL_SIZE {0.05}")) + still,
        prof("@BORE {0, 0.01, 0.42, 0.01}") + use("@PROFILE {P}") + still,
        prof("@OUTER {0, 0.02, 0.42, 0.02} @OUTLINE {0, 0, 0.42, 0, 0.42, 0.02}") + use("@PROFILE {P}") + still,
        prof("@OUTER {0, 0.02, 0.42}") + use("@PROFILE {P}") + still,
        prof("@OUTER {0, 0.02, ARC, 0.42, 0.02, 0.21}") + use("@PROFILE {P}") + still,
        prof("@OUTER {0, 0.02, ARC, 0.42, 0.02, 0.21, 0.02, LEFT}") + use("@PROFILE {P}") + still,
        prof("@OUTER {0, 0.02, ARC, 0.42, 0.02, 0.20, 0.02, CW}") + use("@PROFILE {P}") + still,
        prof("@OUTER {0, 0.02, 0.42, 0.02} @BORE {0, 0.01, 0.40, 0.01}") + use("@PROFILE {P}") + still,
        prof("@OUTLINE {0, 0.02, 0.42, -0.02, 0.42, 0.03}") + use("@PROFILE {P}") + still,
        prof("@OUTER {0, 0.02, 0.42, 0.02} @BORE {0, 0.03, 0.42, 0.03}") + use("@PROFILE {P}") + still,
        prof("@OUTER {0, 0.02, 0.42, 0.02} @INNER {0, 0.01, 0.42, 0.01}") + use("@PROFILE {P}") + still,
        model + reg("@SITUATION {OPEN_GAS_PATH} @CASING_DIAMETER {0.2} @END_FACES {0.9, 5}"),
        model + reg(ann + "@NETWORK {GAS_NODE} @END_FACES {0.9, 5}"),
        model + reg(ann + "@END_FACES {0.9}"),
        model + reg(ann + "@END_FACES {1.2, 5}"),
        model + reg(ann + "@END_FACES {0.9, -1}"),
        model + reg(ann + "@END_FACES {0.9, 5, -0.1}"),
        model + reg(ann + "@END_FACES {0.9, 5, 0.3, -2}"),
        model + reg(ann + "@END_FACES {0.9, 5, 0.3, 0, 0.5}"),
        model + reg("@SITUATION {STILL_AIR} @END_FACES {0.9, 5}"),
        model + film("0.9"),
        model + film("0.9, 5, 0.18, 0, 0.5"),
        model + film("0.9, 5, 0.18, 0, 1.2, 0.1"),
        model + film("0.9, 5, -0.18")};
    int errs = 0;
    const int nbad = int(sizeof bad / sizeof bad[0]);
    for (const std::string& t : bad) {
        try {
            deck::build_lateral(deck::parse_text(lateral + t, "bad.rdk"));
            std::printf("   no error for: %s\n", t.c_str());
        } catch (const std::exception& e) {
            const bool located = std::string(e.what()).rfind("bad.rdk:", 0) == 0;
            errs += located;
            std::printf("   %s%s\n", located ? "" : "NO LOCATION: ", e.what());
        }
    }
    check("malformed profiles, mesh choices and end faces rejected, the message starting with file and line",
          errs == nbad);
    bool ok = true;
    try {
        const deck::LatDeck a = deck::build_lateral(
            deck::parse_text(lateral + model + reg(ann + "@END_FACES {0.7, 3, 0.5, 120}"), "ok.rdk"));
        const thermal::films::EndFaces& e = a.thermal.regions.at(0).end_faces;
        const deck::ThermalDeck f = deck::study_deck(a.thermal, deck::FORM_CELLULAR, deck::StudyPoint{});
        const thermal::films::EndFaces& g = f.films.at(0).ring.end_faces;
        const double Di = a.thermal.regions[0].Di;
        ok = e.on && e.eps == 0.7 && e.U == 3.0 && e.length == 0.5 && e.C == 120.0 && g.on && g.length == 0.5 &&
             g.F_io == 0.2 / Di * thermal::cor::howell_cylinder_to_coaxial(Di, 0.2, 0.5) &&
             g.F_oo == thermal::cor::howell_outer_to_itself(Di, 0.2, 0.5) && g.F_io > 0.5 && g.F_io < 1.0;
    } catch (const std::exception& e) {
        std::printf("   %s\n", e.what());
        ok = false;
    }
    check("end faces with a length of the enclosure and a capacity: view factors for that length", ok);
    try {
        auto faces = [&](const std::string& ends) {
            return deck::build_lateral(deck::parse_text(lateral + model + film(ends), "ok.rdk"))
                .thermal.films.at(0).ring.end_faces;
        };
        auto of_length = [](const thermal::films::EndFaces& e, double L) {
            return e.F_io == 0.09 / 0.05 * thermal::cor::howell_cylinder_to_coaxial(0.05, 0.09, L) &&
                   e.F_oo == thermal::cor::howell_outer_to_itself(0.05, 0.09, L);
        };
        const thermal::films::EndFaces a = faces("0.9, 5"), b = faces("0.9, 5, 0.3, 20"),
                                       c = faces("0.9, 5, 0.3, 20, 0.7, 0.1");
        ok = of_length(a, 0.18) && of_length(b, 0.3) && b.F_io > a.F_io && b.C == 20.0 && c.F_io == 0.7 &&
             c.F_oo == 0.1 && c.length == 0.3;
    } catch (const std::exception& e) {
        std::printf("   %s\n", e.what());
        ok = false;
    }
    check("end faces of a film: view factors of its length, of the length of the enclosure, or the given ones", ok);
}

int main(int argc, char** argv) {
    rd::start_process();
    if (argc > 1) g_tests = argv[1];
    if (argc > 2) g_out = argv[2];
    const auto t0 = std::chrono::steady_clock::now();
    std::printf("t_geom: tests in %s, result files in %s\n", g_tests.c_str(), g_out.c_str());
    try {
        const Reference ref(g_tests + "/ref_geom.txt");
        case_profiles(ref);
        case_tests(ref);
        case_triangulation(ref);
        case_mesh(ref);
        case_cavities();
        case_view_factors(ref);
        case_decks();
        case_errors();
    } catch (const std::exception& e) {
        std::printf("exception: %s\n", e.what());
        all_ok = false;
    }
    std::printf("%.1f s\n%s\n", std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(),
                all_ok ? "ALL CHECKS PASSED" : "SOME CHECKS FAILED");
    return all_ok ? 0 : 1;
}
