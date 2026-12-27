// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026 RotorDyn Studio contributors
//
// t_shaft.cpp - segments and disks of a shaft from its geometry (src/geom/features.hpp, src/geom/sections,
// src/lat/shaft_geometry, src/deck/profile_input), the analysis MODEL_DATA and the moment of a link.
//
//   (1) the Gauss-Legendre rules on polynomials, and Cowper's shear coefficient at its limits;
//   (2) the wheel on a shaft of the deck shaft_profile.rdk: ends and core radius of the wheel, its mass, center and
//       inertias, every segment and the whole body against adaptive quadrature (tests/ref_shaft.txt);
//   (3) the same rotor given by a table of sections, as a CAD program gives them;
//   (4) the tip deflection of a conical cantilever against its closed form: second order in the length of the
//       segments;
//   (5) the rule that finds disks: 200 random rotors against a second implementation, their mirror images, and
//       single parts next to a limit of the rule;
//   (6) a shaft with given disks: hand formulas of a plain disk, of two materials and of a groove;
//   (7) the metal that bends with a shaft: 200 random hollow rotors against a second implementation, closed forms of
//       the stiffness of a step, a disk, a fillet and a ring in a hollow shaft, a conical shell and a web;
//   (8) the bending stiffness from the solid: a hollow shaft and a slender cone against beam theory, stepped rotors
//       against finite elements of another kind on another mesh, and the segments made from it;
//   (9) the deck: the same model as written out in segments and a disk, the parameter of the position of the disk, the
//       files of MODEL_DATA, and the core radius of the thermal model;
//  (10) the moment of a link: a spring with tilt stiffness against the pair of springs that is equivalent to it, in
//       the linear response, the run-up and the nonlinear run-up;
//  (11) errors of decks.
//
// Each comparison prints the difference it measured. The tolerances are 10 to 50 times the differences measured when
// the test was written.
//
//   t_shaft [folder of the tests] [folder for result files]
//   (defaults tests and build/t_shaft; run from the folder cpp)
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include "core/process.hpp"
#include "deck/deck.hpp"
#include "deck/lateral.hpp"
#include "deck/run.hpp"
#include "geom/load_path.hpp"
#include "geom/sections.hpp"
#include "geom/solid_bending.hpp"
#include "lat/analysis.hpp"
#include "lat/nonlinear.hpp"
#include "lat/runup.hpp"
#include "lat/shaft_geometry.hpp"

using namespace rd;
typedef std::vector<double> Vd;

static bool all_ok = true;
static std::string g_tests = "tests", g_out = "build/t_shaft";
static const double PI = 3.14159265358979323846;

static void check(const std::string& what, bool ok) {
    std::printf("  %-110s %s\n", what.c_str(), ok ? "OK" : "FAIL");
    all_ok = all_ok && ok;
}
// a measured difference against its limit
static void within(const std::string& what, double d, double tol) {
    char buf[64];
    std::snprintf(buf, sizeof buf, ": %.1e (limit %.0e)", d, tol);
    check(what + buf, d <= tol);
}
static double num(const std::string& s) { return std::strtod(s.c_str(), nullptr); }
static std::string g17(double v) {
    char buf[40];
    std::snprintf(buf, sizeof buf, "%.17g", v);
    return buf;
}
static double rel(double a, double b) { return std::fabs(a - b) / std::max(std::fabs(b), 1e-300); }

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
static std::string replaced(std::string text, const std::string& a, const std::string& b) {
    const size_t at = text.find(a);
    if (at == std::string::npos) throw std::runtime_error("the text of the test has no '" + a + "'");
    return text.replace(at, a.size(), b);
}
static bool throws(const std::function<void()>& f, const std::string& part) {
    try {
        f();
    } catch (const std::exception& e) {
        const bool ok = std::string(e.what()).find(part) != std::string::npos;
        if (!ok) std::printf("   other message: %s\n", e.what());
        return ok;
    }
    std::printf("   no error: %s\n", part.c_str());
    return false;
}
// columns of a result file
struct Table {
    std::vector<std::string> names;
    std::vector<std::vector<std::string>> rows;
    explicit Table(const std::string& path) {
        std::istringstream is(read_text(path));
        for (std::string l; std::getline(is, l);) {
            if (!l.empty() && l.back() == '\r') l.pop_back();
            std::vector<std::string> c;
            std::istringstream ls(l);
            for (std::string w; std::getline(ls, w, ',');) c.push_back(w);
            if (names.empty())
                names = c;
            else
                rows.push_back(c);
        }
    }
    const std::string& text(size_t row, const std::string& col) const {
        for (size_t i = 0; i < names.size(); ++i)
            if (names[i] == col) return rows.at(row).at(i);
        throw std::runtime_error("no column " + col);
    }
    double at(size_t row, const std::string& col) const { return num(text(row, col)); }
};

static geom::Item point(double x, double r) {
    geom::Item it;
    it.p.x = x, it.p.r = r;
    return it;
}
static geom::Item arc(double x, double r, double cx, double cr, bool ccw) {
    geom::Item it = point(x, r);
    it.arc = true, it.c.x = cx, it.c.r = cr, it.ccw = ccw;
    return it;
}
static lat::Material material(const char* name, double E, double nu, double rho) {
    lat::Material m;
    m.name = name, m.E = E, m.nu = nu, m.rho = rho;
    return m;
}
static double Ik(const lat::Segment& s) { return std::isnan(s.Ik) ? s.I : s.Ik; }
static double Ak(const lat::Segment& s) { return std::isnan(s.Ak) ? s.A : s.Ak; }

// ------------------------------------------------------------------------------------------------- (1) rules
static void case_rules() {
    std::printf("quadrature rules and shear coefficient\n");
    double worst = 0.0;
    for (int n = 1; n <= 16; ++n) {
        Vd x, w;
        geom::gauss_legendre(n, x, w);
        for (int k = 0; k < 2 * n; ++k) {
            double s = 0.0;
            for (int i = 0; i < n; ++i) s += w[i] * std::pow(x[i], k);
            worst = std::max(worst, std::fabs(s - (k % 2 ? 0.0 : 2.0 / (k + 1))));
        }
    }
    within("1 to 16 points integrate every polynomial up to the degree 2 n - 1", worst, 1e-14);
    const double nu = 0.3;
    const double d = std::max({rel(lat::cowper(nu, 0.0), 6 * (1 + nu) / (7 + 6 * nu)),
                               rel(lat::cowper(nu, 1.0), 2 * (1 + nu) / (4 + 3 * nu)),
                               rel(lat::cowper_ring(nu, PI * (0.0025 - 0.0009), PI / 4 * (6.25e-6 - 0.81e-6)),
                                   lat::cowper(nu, 0.6))});
    within("Cowper's coefficient of a solid circle and of a thin tube, and of the ring with a given area and inertia",
           d, 1e-14);
}

// ------------------------------------------------------------------------------------------------- (2), (3) wheel
static geom::Profile wheel() {
    return geom::Profile::from_radii(
        {point(0.0, 0.020), point(0.10, 0.020), point(0.13, 0.030), point(0.15, 0.030),
         arc(0.154, 0.034, 0.150, 0.034, true), point(0.154, 0.075), point(0.167, 0.075),
         arc(0.170, 0.072, 0.167, 0.072, false), point(0.185, 0.035), point(0.185, 0.025), point(0.30, 0.025)},
        {point(0.0, 0.008), point(0.12, 0.008), point(0.16, 0.012), point(0.30, 0.012)});
}
static lat::GeometryOptions wheel_options() {
    lat::GeometryOptions o;
    o.spans.push_back({0.16, 0.30, 1});
    o.taper = 0.004;
    o.detect = true;
    return o;
}
static double segment_diff(const std::vector<lat::Segment>& s, const Vd& ref, const std::vector<lat::Material>& mats) {
    if (ref.size() != 7 * s.size()) return 1e300;
    double d = 0.0;
    for (size_t i = 0; i < s.size(); ++i) {
        const double v[7] = {s[i].x0, s[i].x1, s[i].A, s[i].I, Ak(s[i]), Ik(s[i]), mats[s[i].material].rho};
        for (int j = 0; j < 7; ++j) {
            const double r = ref[7 * i + j];
            d = std::max(d, std::fabs(v[j] - r) / std::max(std::fabs(r), j < 2 ? 1.0 : 1e-300));
        }
    }
    return d;
}
static void case_wheel(const Reference& ref) {
    std::printf("wheel on a shaft of two materials\n");
    const std::vector<lat::Material> mats = {material("steel", 2.06e11, 0.3, 7850.0),
                                             material("titanium", 1.14e11, 0.33, 4430.0)};
    const geom::Profile p = wheel();
    const lat::ShaftGeometry g = lat::shaft_geometry(geom::ShaftSections(p), mats, wheel_options());
    const Vd &b = ref("wheel_body"), &w = ref("wheel_disk");
    check("one part is found, from the start of the fillet to the end of the cone behind the wheel",
          g.disks.size() == 1 && std::fabs(g.disks[0].x0 - w[0]) < 1e-12 && std::fabs(g.disks[0].x1 - w[1]) < 1e-12 &&
              g.disks[0].r_core == w[2] && std::fabs(g.disks[0].r_peak - 0.075) < 1e-15);
    if (g.disks.size() != 1) return;
    const lat::GeometryDisk& k = g.disks[0];
    within("mass, transverse and polar inertia of the wheel outside the core radius",
           std::max({rel(k.m, w[3]), rel(k.It, w[5]), rel(k.Ip, w[6])}), 1e-12);
    within("its center of mass (rounded to 1e-10 m)", std::fabs(k.x - w[4]), 1e-10);
    within("mass, center, transverse and polar inertia of the body",
           std::max({rel(g.mass, b[0]), rel(g.x, b[1]), rel(g.It, b[2]), rel(g.Ip, b[3])}), 1e-12);
    within("mass of the segments and of the wheel against the body", rel(g.mass_segments + g.mass_disks, g.mass),
           1e-12);
    within("ends, area, inertia, stiffness area, stiffness inertia and density of the " +
               std::to_string(g.segments.size()) + " segments",
           segment_diff(g.segments, ref("wheel_segments"), mats), 1e-10);

    // a table of sections at the Gauss points of each span between two breakpoints
    auto table = [&](int straight, int round) {
        std::vector<geom::ShaftSections::Span> spans;
        const Vd xs = p.breakpoints();
        for (size_t i = 0; i + 1 < xs.size(); ++i) {
            geom::ShaftSections::Span s;
            s.x0 = xs[i], s.x1 = xs[i + 1];
            s.rounded = p.rounded(s.x0, s.x1);
            Vd u, weight;
            geom::gauss_legendre(s.rounded ? round : straight, u, weight);
            for (double v : u) {
                const double t = 0.5 * (1.0 + v), L = s.x1 - s.x0;
                s.x.push_back(s.x0 + L * (s.rounded ? 0.5 * (1.0 - std::cos(PI * t)) : t));
                s.s.push_back(p.section(s.x.back()));
            }
            spans.push_back(s);
        }
        return geom::ShaftSections(spans);
    };
    // The core of the wheel is the full ring up to the core radius there, as in the outline.
    for (int round : {5, 9}) {
        const lat::ShaftGeometry t = lat::shaft_geometry(table(5, round), mats, wheel_options());
        double d = 1e300, ds = 1e300;
        if (t.disks.size() == 1 && t.segments.size() == g.segments.size()) {
            d = std::max({rel(t.disks[0].m, k.m), rel(t.disks[0].It, k.It), rel(t.disks[0].Ip, k.Ip),
                          rel(t.mass, g.mass), rel(t.It, g.It), rel(t.Ip, g.Ip), rel(t.disks[0].r_core, k.r_core)});
            ds = 0.0;
            for (size_t i = 0; i < g.segments.size(); ++i) {
                const lat::Segment &u = t.segments[i], &v = g.segments[i];
                ds = std::max({ds, rel(u.A, v.A), rel(u.I, v.I), rel(Ik(u), Ik(v)), rel(u.kappa, v.kappa)});
            }
        }
        const std::string n = std::to_string(round);
        within("table with 5 sections on a straight span and " + n + " on a rounded one: wheel and body", d,
               round == 5 ? 1e-4 : 1e-8);
        within("table with 5 sections on a straight span and " + n + " on a rounded one: segments", ds,
               round == 5 ? 1e-6 : 1e-12);
    }
}

// ------------------------------------------------------------------------------------------------- (4) cone
// tip deflection of a solid conical cantilever of root radius r0 and tip radius r1 under a unit force, without
// shear: 4 L^3 / (3 pi E r0^3 r1)
static void case_cone() {
    std::printf("conical cantilever\n");
    const double L = 0.4, r0 = 0.03, r1 = 0.012, E = 2.0e11;
    const std::vector<lat::Material> mats = {material("steel", E, 0.3, 7850.0)};
    const geom::ShaftSections cone(geom::Profile::from_radii({point(0.0, r0), point(L, r1)}, {}));
    Vd err, mass;
    for (int n : {4, 8, 16, 32}) {
        lat::GeometryOptions o;
        o.taper = L / n;
        o.kappa = 1e9;  // no shear deflection
        const lat::ShaftGeometry g = lat::shaft_geometry(cone, mats, o);
        lat::Model m;
        m.materials = mats;
        lat::Shaft s;
        s.name = "C";
        s.h = L;  // one element per segment
        s.segments = g.segments;
        m.shafts.push_back(s);
        lat::Link root;
        root.name = "ROOT";
        root.a.body = "C", root.a.has_x = true, root.a.x = 0.0;
        root.K = lat::Mat4::Identity() * 1e13;
        m.links.push_back(root);
        const lat::System sys(m);
        lat::Ref tip;
        tip.body = "C", tip.has_x = true, tip.x = L;
        const lat::Response r = lat::frequency_response(sys, {0.0}, tip, lat::DIR_Y, 0.0);
        const double w = r.Q(0, sys.dof(tip, 0)).real();
        err.push_back(rel(w, 4.0 * std::pow(L, 3) / (3.0 * PI * E * std::pow(r0, 3) * r1)));
        mass.push_back(rel(g.mass_segments, 7850.0 * PI * L / 3.0 * (r0 * r0 + r0 * r1 + r1 * r1)));
    }
    std::printf("   difference of the tip deflection with 4, 8, 16 and 32 segments: %.2e %.2e %.2e %.2e\n", err[0],
                err[1], err[2], err[3]);
    check("half the length of the segments gives a quarter of the difference (3.8 to 4.2)",
          err[1] / err[2] > 3.8 && err[1] / err[2] < 4.2 && err[2] / err[3] > 3.8 && err[2] / err[3] < 4.2);
    within("mass of the cone with every number of segments", *std::max_element(mass.begin(), mass.end()), 1e-13);
}

// ------------------------------------------------------------------------------------------------- (5) rule
static void case_rule(const Reference& ref) {
    std::printf("short thick parts\n");
    const Vd &size = ref("rotor_sizes"), &x = ref("rotor_xs"), &r0 = ref("rotor_r0"), &r1 = ref("rotor_r1"),
             &rm = ref("rotor_rmax"), &count = ref("rotor_counts"), &want = ref("rotor_features");
    size_t ix = 0, ir = 0, iw = 0;
    int same = 0, mirrored = 0, parts = 0;
    for (size_t q = 0; q < size.size(); ++q) {
        const size_t n = size_t(size[q]);
        const Vd xs(x.begin() + ix, x.begin() + ix + n + 1);
        std::vector<geom::Surface> s(n), back(n);
        Vd xb(n + 1);
        for (size_t i = 0; i < n; ++i) {
            s[i] = {r0[ir + i], r1[ir + i], rm[ir + i]};
            back[n - 1 - i] = {r1[ir + i], r0[ir + i], rm[ir + i]};
        }
        for (size_t i = 0; i <= n; ++i) xb[i] = xs[n] - xs[n - i];
        ix += n + 1, ir += n;
        const std::vector<geom::Feature> f = geom::detect_features(xs, s), b = geom::detect_features(xb, back);
        bool ok = f.size() == size_t(count[q]), turned = b.size() == f.size();
        for (size_t i = 0; i < size_t(count[q]); ++i, iw += 4) {
            ok = ok && f[i].first == int(want[iw]) && f[i].last == int(want[iw + 1]) && f[i].r_core == want[iw + 2] &&
                 f[i].r_peak == want[iw + 3];
            if (turned) {
                const geom::Feature& m = b[f.size() - 1 - i];
                turned = m.first == int(n) - 1 - f[i].last && m.last == int(n) - 1 - f[i].first &&
                         m.r_core == f[i].r_core && m.r_peak == f[i].r_peak;
            }
        }
        same += ok, mirrored += turned, parts += int(f.size());
    }
    check("200 random rotors with " + std::to_string(parts) + " parts: the same parts as a second implementation (" +
              std::to_string(same) + ")", same == 200);
    check("their mirror images have the mirrored parts (" + std::to_string(mirrored) + ")", mirrored == 200);

    // parts of a shaft of the radius 20: a hub that is shorter or longer than it is high, a drum, a flange
    auto found = [](const Vd& xs, const Vd& r) { return geom::detect_features(xs, r); };
    auto is = [](const geom::Feature& f, int a, int b, double rc) {
        return f.first == a && f.last == b && f.r_core == rc;
    };
    const Vd hub = {20, 40, 90, 20};
    std::vector<geom::Feature> f = found({0, 100, 119, 130, 300}, hub);
    check("a hub of the height 20 belongs to the disk with the length 19",
          f.size() == 1 && is(f[0], 1, 2, 20));
    f = found({0, 100, 121, 132, 300}, hub);
    check("and to the shaft with the length 21; the core radius is that of the other side",
          f.size() == 1 && is(f[0], 2, 2, 20));
    check("a drum longer than its radius is no part, a shorter one is",
          found({0, 100, 191, 300}, {20, 90, 20}).empty() && found({0, 100, 189, 300}, {20, 90, 20}).size() == 1);
    f = found({0, 100, 105, 300, 304}, {20, 29, 20, 31});
    check("a ring of less than 1.5 times the shaft is no part; a flange at the end is one", f.size() == 1 &&
                                                                                             is(f[0], 3, 3, 20));
    f = found({0, 100, 110, 125, 135, 300}, {20, 90, 20, 60, 15});
    check("two disks with a shaft between them", f.size() == 2 && is(f[0], 1, 1, 20) && is(f[1], 3, 3, 15));
    check("a body of one radius and an empty list", found({0, 1, 2}, {5, 5}).empty() && found({0}, {}).empty());
    // surface of a cone that ends at the radius of the disk
    auto cone = [&](double length) {
        std::vector<geom::Surface> s(4);
        s[0] = {20, 20, 20}, s[1] = {20, 80, 80}, s[2] = {80, 80, 80}, s[3] = {20, 20, 20};
        return geom::detect_features({0, 100, 100 + length, 110 + length, 300}, s);
    };
    const std::vector<geom::Feature> steep = cone(50), flat = cone(70);
    check("a cone up to a disk belongs to the disk above 45 degrees and to the shaft below",
          steep.size() == 1 && is(steep[0], 1, 2, 20) && flat.size() == 1 && is(flat[0], 2, 2, 20));
}

// ------------------------------------------------------------------------------------------------- (6) given disks
static void case_given() {
    std::printf("given disks\n");
    const double rho1 = 7850.0, rho2 = 4430.0, ro = 0.018, ri = 0.013, rd = 0.085, h = 0.022, xd = 0.11;
    const std::vector<lat::Material> mats = {material("a", 2.0e11, 0.3, rho1), material("b", 1.1e11, 0.3, rho2)};
    const geom::ShaftSections s(geom::Profile::from_radii(
        {point(0.0, ro), point(xd - h / 2, ro), point(xd - h / 2, rd), point(xd + h / 2, rd), point(xd + h / 2, ro),
         point(0.5, ro)},
        {point(0.0, ri), point(0.5, ri)}));
    lat::GeometryOptions o;
    o.taper = 0.01;
    o.cores.push_back({xd - h / 2, xd + h / 2, ro, "DISK"});
    const lat::ShaftGeometry g = lat::shaft_geometry(s, mats, o);
    const double m = rho1 * PI * h * (rd * rd - ro * ro);
    const lat::GeometryDisk& k = g.disks.at(0);
    within("a plain disk: mass, polar and transverse inertia, center",
           std::max({rel(k.m, m), rel(k.Ip, m * (rd * rd + ro * ro) / 2),
                     rel(k.It, m * (3 * (rd * rd + ro * ro) + h * h) / 12), std::fabs(k.x - xd)}), 1e-13);
    check("the shaft under it is one segment", g.segments.size() == 1 && k.name == "DISK");
    // the disk in two parts of different density: the first one, of the length h1, of the material b
    lat::GeometryOptions o2 = o;
    const double h1 = 0.4 * h, h2 = h - h1, A = PI * (rd * rd - ro * ro);
    o2.spans.push_back({xd - h / 2, xd - h / 2 + h1, 1});
    const lat::ShaftGeometry g2 = lat::shaft_geometry(s, mats, o2);
    const double m1 = rho2 * A * h1, m2 = rho1 * A * h2, x1 = xd - h / 2 + h1 / 2, x2 = xd + h / 2 - h2 / 2;
    const double xg = (m1 * x1 + m2 * x2) / (m1 + m2), q = (rd * rd + ro * ro) / 4;
    const double It = m1 * (q + h1 * h1 / 12 + (x1 - xg) * (x1 - xg)) + m2 * (q + h2 * h2 / 12 + (x2 - xg) * (x2 - xg));
    const lat::GeometryDisk& k2 = g2.disks.at(0);
    within("a disk of two materials: mass, polar and transverse inertia, center",
           std::max({rel(k2.m, m1 + m2), rel(k2.Ip, 2 * q * (m1 + m2)), rel(k2.It, It), std::fabs(k2.x - xg)}), 1e-10);
    check("the shaft under it has three segments", g2.segments.size() == 3 && g2.segments[1].material == 1);
    // ends of a disk inside a cylinder: a groove for the beam, whose metal outside the core radius is lumped
    lat::GeometryOptions o3;
    o3.taper = 0.01;
    o3.cores.push_back({0.30, 0.31, 0.015, ""});
    o3.prefix = "G";
    const lat::ShaftGeometry g3 = lat::shaft_geometry(s, mats, o3);
    within("the metal of a groove from 0.015 to 0.018",
           rel(g3.disks.at(0).m, rho1 * PI * 0.01 * (ro * ro - 0.015 * 0.015)), 1e-12);
    check("the shaft has the full disk and the narrow section in the groove",
          g3.disks[0].name == "G1" && g3.segments.size() == 5 &&
              rel(g3.segments[3].A, PI * (0.015 * 0.015 - ri * ri)) < 1e-14);
}

// ------------------------------------------------------------------------------------------------- (7) load path
// integral of dx / I and of dx / A of the segments between two stations
static std::pair<double, double> flexibility(const lat::ShaftGeometry& g, double x0, double x1) {
    double fi = 0.0, fa = 0.0;
    for (const lat::Segment& s : g.segments) {
        if (s.x0 < x0 - 1e-9 || s.x1 > x1 + 1e-9) continue;
        fi += (s.x1 - s.x0) / Ik(s);
        fa += (s.x1 - s.x0) / Ak(s);
    }
    return {fi, fa};
}
static geom::ShaftSections stepped(const Vd& x, const Vd& ro, const Vd& ri) {
    std::vector<geom::Item> outer, bore;
    bool hollow = false;
    for (size_t i = 0; i + 1 < x.size(); ++i) {
        outer.push_back(point(x[i], ro[i])), outer.push_back(point(x[i + 1], ro[i]));
        bore.push_back(point(x[i], ri[i])), bore.push_back(point(x[i + 1], ri[i]));
        hollow = hollow || ri[i] > 0.0;
    }
    return geom::ShaftSections(geom::Profile::from_radii(outer, hollow ? bore : std::vector<geom::Item>()));
}
static void case_path(const Reference& ref) {
    std::printf("metal that bends with a shaft\n");
    const double s30 = std::tan(PI / 6);
    const Vd &size = ref("path_sizes"), &xs = ref("path_xs"), &ro = ref("path_ro"), &ri = ref("path_ri"),
             &at = ref("path_at"), &lim = ref("path_limits");
    size_t ix = 0, ir = 0, ia = 0;
    double d = 0.0;
    int web = 0, webs = 0;
    for (double q : size) {
        const size_t n = size_t(q);
        const geom::ShaftSections s = stepped(Vd(xs.begin() + ix, xs.begin() + ix + n + 1),
                                              Vd(ro.begin() + ir, ro.begin() + ir + n),
                                              Vd(ri.begin() + ir, ri.begin() + ir + n));
        const geom::LoadPath path(s, s30);
        ix += n + 1, ir += n;
        for (int k = 0; k < 4; ++k, ++ia) {
            double lo, hi;
            const bool beam = path.limits(at[ia], lo, hi);
            d = std::max({d, std::fabs(lo - lim[3 * ia]), std::fabs(hi - lim[3 * ia + 1])});
            web += beam == (lim[3 * ia + 2] == 1.0);
            webs += !beam;
        }
    }
    within("limits at 800 stations of 200 random stepped rotors against a second implementation", d, 1e-11);
    check("the same " + std::to_string(webs) + " stations lie in a web", web == 800 && webs > 10);

    // closed forms: a cone of the slope s from the radius a over the length L
    const std::vector<lat::Material> mats = {material("steel", 2.06e11, 0.3, 7850.0)};
    lat::GeometryOptions o;
    o.taper = 0.002;
    o.angle = PI / 6;
    auto cone_i = [&](double a, double L) {
        return 4 / (3 * PI * s30) * (std::pow(a, -3) - std::pow(a + s30 * L, -3));
    };
    auto cone_a = [&](double a, double L) { return 1 / (PI * s30) * (1 / a - 1 / (a + s30 * L)); };
    {
        const double a = 0.015, R = 0.024, L = (R - a) / s30;
        const lat::ShaftGeometry g = lat::shaft_geometry(stepped({0.0, 0.1, 0.3}, {a, R}, {0.0, 0.0}), mats, o);
        const auto f = flexibility(g, 0.1, 0.3);
        const double fi = cone_i(a, L) + (0.2 - L) * 4 / (PI * std::pow(R, 4)),
                     fa = cone_a(a, L) + (0.2 - L) / (PI * R * R);
        within("a step: bending and shear flexibility of the thicker length",
               std::max(rel(f.first, fi), rel(f.second, fa)), 1e-12);
        check("the thicker length beyond the cone is one segment", g.segments.back().x1 - g.segments.back().x0 > 0.18);
    }
    {
        const double a = 0.012, b = 0.02;
        lat::GeometryOptions q = o;
        q.detect = true;
        const geom::ShaftSections s = stepped({0.0, 0.1, 0.1 + b, 0.3}, {a, 0.07, a}, {0.0, 0.0, 0.0});
        const lat::ShaftGeometry g = lat::shaft_geometry(s, mats, q);
        const auto f = flexibility(g, 0.1, 0.1 + b);
        within("a disk: flexibility of two cones that meet at its middle",
               std::max(rel(f.first, 2 * cone_i(a, b / 2)), rel(f.second, 2 * cone_a(a, b / 2))), 1e-12);
        within("mass of the disk outside the core radius, whatever the angle",
               rel(g.disks.at(0).m, 7850.0 * PI * b * (0.07 * 0.07 - a * a)), 1e-13);
    }
    {
        // a fillet of the radius rf: the cone starts where the fillet has its slope
        const double a = 0.02, rf = 0.01, R = 0.06, x0 = 0.1;
        const geom::ShaftSections s(geom::Profile::from_radii(
            {point(0.0, a), point(x0, a), arc(x0 + rf, a + rf, x0, a + rf, true), point(x0 + rf, R), point(0.4, R)},
            {}));
        const geom::LoadPath path(s, s30);
        double lo, hi, dm = 0.0;
        for (double u : {0.1, 0.4, 0.55, 0.9, 1.5, 4.0}) {
            const double x = x0 + u * rf, xt = x0 + rf * 0.5, rt = a + rf * (1 - std::sqrt(0.75));
            path.limits(x, lo, hi);
            const double r = x < xt ? a + rf - std::sqrt(rf * rf - (x - x0) * (x - x0)) : rt + s30 * (x - xt);
            dm = std::max(dm, std::fabs(hi - std::min(r, R)));
        }
        within("a fillet: the surface up to the slope of the lines, then the line", dm, 1e-12);
    }
    {
        // a ring inside a hollow shaft
        const double a = 0.04, w = 0.008, b = 0.01, bore = 0.01;
        const geom::ShaftSections s = stepped({0.0, 0.1, 0.1 + b, 0.3}, {a, a, a}, {a - w, bore, a - w});
        double lo, hi;
        geom::LoadPath(s, s30).limits(0.1 + 0.3 * b, lo, hi);
        within("a ring in a hollow shaft: the line from the bore", std::max(std::fabs(lo - (a - w - s30 * 0.3 * b)),
                                                                           std::fabs(hi - a)), 1e-15);
    }
    {
        // a conical shell at 60 degrees with the wall 0.004 (along r), and a web between two shafts
        const double m = std::tan(PI / 3), w = 0.004;
        const geom::ShaftSections cone(geom::Profile::from_radii(
            {point(0.0, 0.02), point(0.05, 0.02), point(0.08, 0.02 + 0.03 * m), point(0.2, 0.02 + 0.03 * m)},
            {point(0.0, 0.02 - w), point(0.05, 0.02 - w), point(0.08, 0.02 - w + 0.03 * m),
             point(0.2, 0.02 - w + 0.03 * m)}));
        const geom::LoadPath path(cone, s30);
        double lo, hi, dm = 0.0;
        for (double x : {0.02, 0.055, 0.065, 0.075, 0.1}) {
            const bool beam = path.limits(x, lo, hi);
            const geom::Section q = cone.at(x);
            dm = std::max({dm, std::fabs(lo - q.r_in), std::fabs(hi - q.r_out), beam ? 0.0 : 1.0});
        }
        within("a conical shell steeper than the lines has its full wall", dm, 1e-15);
        const lat::ShaftGeometry g = lat::shaft_geometry(
            stepped({0.0, 0.1, 0.11, 0.3, 0.31, 0.4}, {0.015, 0.05, 0.05, 0.05, 0.015}, {0.0, 0.0, 0.045, 0.0, 0.0}),
            mats, o);
        check("end walls between stub shafts and a drum are named in the log, one by one",
              g.notes.size() == 2 && g.notes[0].find("at x = 0.1 to 0.11:") != std::string::npos &&
                  g.notes[1].find("at x = 0.3 to 0.31:") != std::string::npos);
    }
}

// ------------------------------------------------------------------------------------------------- (8) solid
static void case_solid(const Reference& ref) {
    std::printf("bending stiffness from the solid\n");
    auto unit = [](double, double& E, double& nu) { E = 1.0, nu = 0.3; };
    {
        // the bending of a prismatic shaft is a polynomial that the elements represent
        const double ro = 0.03, ri = 0.018, I = PI / 4 * (std::pow(ro, 4) - std::pow(ri, 4));
        for (double bore : {0.0, ri}) {
            const geom::Profile p = geom::Profile::from_radii(
                {point(0.0, ro), point(0.2, ro)},
                bore > 0.0 ? std::vector<geom::Item>{point(0.0, bore), point(0.2, bore)} : std::vector<geom::Item>());
            const geom::SolidBending s(geom::mesh_profile(p, 0.006), unit);
            const double i = bore > 0.0 ? I : PI / 4 * std::pow(ro, 4);
            within(bore > 0.0 ? "a hollow shaft: flexibility of three lengths" : "a solid shaft: flexibility of three "
                   "lengths",
                   std::max({rel(s.flexibility(0.0, 0.2) * i, 0.2), rel(s.flexibility(0.0, 0.0411) * i, 0.0411),
                             rel(s.flexibility(0.0713, 0.0715) * i, 0.0002)}), 1e-9);
        }
        // a cone with the slope 0.05: beam theory leaves an error of the order of the square of the slope
        const double a = 0.02, k = 0.05, L = 0.2;
        const geom::Profile p = geom::Profile::from_radii({point(0.0, a), point(L, a + k * L)}, {});
        const geom::SolidBending s(geom::mesh_profile(p, 0.005), unit);
        within("a slender cone against beam theory",
               rel(s.flexibility(0.0, L), 4 / (3 * PI * k) * (std::pow(a, -3) - std::pow(a + k * L, -3))), 0.01);
    }
    {
        // a drum with a tie shaft through its closed cavity: between the end walls the two parts bend alike
        const geom::Profile p = geom::Profile::from_radii({point(0.0, 0.05), point(0.6, 0.05)}, {}).with_cavities(
            {{point(0.02, 0.01), point(0.58, 0.01), point(0.58, 0.04), point(0.02, 0.04)}});
        const geom::SolidBending s(geom::mesh_profile(p, 0.005), unit);
        const double I = PI / 4 * (std::pow(0.05, 4) - std::pow(0.04, 4) + std::pow(0.01, 4));
        within("a drum with a tie shaft in its cavity, between the end walls", rel(s.flexibility(0.2, 0.4) * I, 0.2),
               1e-3);
    }
    const Vd &size = ref("solid_sizes"), &xs = ref("solid_xs"), &ro = ref("solid_ro"), &ri = ref("solid_ri"),
             &rot = ref("solid_rotation");
    size_t ix = 0, ir = 0;
    double d = 0.0, work = 0.0, sum = 0.0, dm = 0.0, order = 9.0;
    for (size_t k = 0; k < size.size(); ++k) {
        const size_t n = size_t(size[k]);
        const geom::ShaftSections s = stepped(Vd(xs.begin() + ix, xs.begin() + ix + n + 1),
                                              Vd(ro.begin() + ir, ro.begin() + ir + n),
                                              Vd(ri.begin() + ir, ri.begin() + ir + n));
        const double x0 = xs[ix], x1 = xs[ix + n];
        ix += n + 1, ir += n;
        const geom::SolidBending b(geom::mesh_profile(s.outline(), 0.0015), unit);
        std::printf("   rotation %.6e, reference %.6e (%+.1e)\n", b.flexibility(x0, x1), rot[k],
                    b.flexibility(x0, x1) / rot[k] - 1);
        d = std::max(d, rel(b.flexibility(x0, x1), rot[k]));
        if (n > 1) {
            const geom::SolidBending c(geom::mesh_profile(s.outline(), 0.003), unit);
            order = std::min(order, std::log2(rel(c.rotation(), rot[k]) / rel(b.rotation(), rot[k])));
        }
        work = std::max(work, rel(b.flexibility(x0, x1), b.rotation()));
        // the segments of a shaft
        lat::GeometryOptions o;
        o.taper = 0.004;
        o.angle = PI / 6;
        o.detect = true;
        o.mesh = 0.0015;
        const std::vector<lat::Material> mats = {material("steel", 2.06e11, 0.3, 7850.0)};
        const lat::ShaftGeometry g = lat::shaft_geometry(s, mats, o);
        o.mesh = 0.0;
        const lat::ShaftGeometry h = lat::shaft_geometry(s, mats, o);
        double f = 0.0;
        for (const lat::Segment& q : g.segments) f += (q.x1 - q.x0) / Ik(q);
        sum = std::max(sum, rel(f, b.flexibility(x0, x1)));
        dm = std::max({dm, rel(g.mass_segments, h.mass_segments), rel(g.mass, h.mass),
                       std::fabs(g.mass_disks - h.mass_disks) / h.mass});
    }
    within("six rotors with steps, disks, bores and end walls against 8-node elements on a graded mesh", d, 1e-2);
    std::printf("   lowest order of convergence: %.2f (1.09 for the stress at the corner of a step)\n", order);
    check("the difference shrinks in proportion to the size of the elements or faster", order > 0.9);
    within("strain energy of the metal against the rotation of the ends", work, 1e-7);
    within("the segments of the shaft have the flexibility of the solid", sum, 1e-7);
    within("the masses do not depend on the source of the stiffness", dm, 1e-13);
    {
        // two materials: far from their joint each length has the flexibility of its own material
        const double r = 0.02, I = PI / 4 * std::pow(r, 4);
        lat::GeometryOptions o;
        o.taper = 0.005;
        o.mesh = 0.004;
        o.spans.push_back({0.1, 0.2, 1});
        const std::vector<lat::Material> mats = {material("steel", 2.06e11, 0.3, 7850.0),
                                                 material("titanium", 1.1e11, 0.31, 4430.0)};
        const lat::ShaftGeometry g = lat::shaft_geometry(stepped({0.0, 0.2}, {r}, {0.0}), mats, o);
        within("a shaft of two materials: second moments of area at its ends",
               std::max(rel(Ik(g.segments.front()), I), rel(Ik(g.segments.back()), I)), 1e-3);
        bool error = false;
        try {
            const geom::Profile p = geom::Profile::from_outline({point(0.0, 0.0), point(0.1, 0.0), point(0.05, 0.02)});
            geom::SolidBending(geom::mesh_profile(p, 0.004), unit);
        } catch (const std::exception& e) {
            error = std::string(e.what()).find("face normal to the axis at both ends") != std::string::npos;
        }
        check("an outline without end faces is an error", error);
    }
}

// ------------------------------------------------------------------------------------------------- (9) deck
static void case_deck() {
    std::printf("deck with a profile\n");
    using namespace deck;
    const std::string text = read_text(g_tests + "/decks/shaft_profile.rdk");
    const LatDeck d = build_lateral(parse_text(text, "shaft_profile.rdk"));
    const lat::Disk& w = d.model.disks.at(0);
    check("the wheel is a disk of the model, and the unbalance is at its center",
          w.name == "WHEEL" && d.model.unbalances.at(0).at.x == w.at.x && std::fabs(w.at.x - 0.1643615084) < 1e-12);
    // the same model written out: segments and a disk
    std::string shaft = "@SHAFT_NAME {ROT} { @SPEED_RATIO {1.0} @ELEMENT_LENGTH {0.01}\n";
    for (const lat::Segment& s : d.model.shafts[0].segments) {
        shaft += "@SEGMENT { @X {" + g17(s.x0) + ", " + g17(s.x1) + "} @AREA {" + g17(s.A) + "} @INERTIA {" + g17(s.I) +
                 "} @MATERIAL_NAME {" + d.model.materials[s.material].name + "}";
        if (!std::isnan(s.Ik))
            shaft += " @STIFFNESS_INERTIA {" + g17(s.Ik) + "} @STIFFNESS_AREA {" + g17(s.Ak) +
                     "} @SHEAR_COEFFICIENT {" + g17(s.kappa) + "}";
        else
            shaft += " @SHEAR_COEFFICIENT {COWPER}";
        shaft += " }\n";
    }
    std::string plain = text;
    const size_t a = plain.find("    @SHAFT_NAME {ROT}"), b = plain.find("@LINK_DEFINITION");
    plain = plain.substr(0, a) + shaft + "} }\n@DISK_DEFINITION { @DISK_NAME {WHEEL} { @LOCATION {ROT, " + g17(w.at.x) +
            "} @MASS {" + g17(w.m) + "} @TRANSVERSE_INERTIA {" + g17(w.It) + "} @POLAR_INERTIA {" + g17(w.Ip) +
            "} } }\n" + plain.substr(b);
    plain = replaced(plain, "{ROT, WHEEL_X}", "{ROT, " + g17(w.at.x) + "}");
    plain = replaced(plain, "@PROFILE {ROTOR} @INITIAL", "@PROFILE {ROTOR} @CORE_RADIUS {0.15, 0.185, 0.025} @INITIAL");
    std::filesystem::create_directories(g_out + "/profile");
    std::filesystem::create_directories(g_out + "/plain");
    for (const std::string f : {"camp_campbell", "resp", "bow_bow", "data_bodies", "data_disks", "data_segments",
                                "data_nodes", "data_links"})
        for (const std::string dir : {"/profile/", "/plain/"}) std::remove((g_out + dir + f + ".csv").c_str());
    RunOptions opt;
    opt.verbose = false;
    opt.outdir = g_out + "/profile";
    run_blocks(parse_text(text, "shaft_profile.rdk"), "shaft_profile.rdk", opt);
    opt.outdir = g_out + "/plain";
    run_blocks(parse_text(plain, "shaft_plain.rdk"), "shaft_plain.rdk", opt);
    auto difference = [&](const std::string& file) {
        const Table p(g_out + "/profile/" + file), q(g_out + "/plain/" + file);
        if (p.rows.size() != q.rows.size() || p.names != q.names || p.rows.empty()) return 1e300;
        double dm = 0.0;
        for (size_t j = 0; j < p.names.size(); ++j) {
            double top = 1e-300, dj = 0.0;
            for (size_t i = 0; i < p.rows.size(); ++i) {
                top = std::max(top, std::fabs(num(p.rows[i][j])));
                dj = std::max(dj, std::fabs(num(p.rows[i][j]) - num(q.rows[i][j])));
            }
            if (top > 1e-9) dm = std::max(dm, dj / top);
        }
        return dm;
    };
    within("eigenvalues of the deck and of the model written out in segments and a disk",
           difference("camp_campbell.csv"), 1e-12);
    within("unbalance response of the two", difference("resp.csv"), 1e-12);
    within("thermal bow with the core radius of the wheel from the shaft and with the same one given",
           difference("bow_bow.csv"), 1e-12);

    // files of the model
    const std::string dir = g_out + "/profile/data_";
    const Table bodies(dir + "bodies.csv"), nodes(dir + "nodes.csv"), segs(dir + "segments.csv"),
        disks(dir + "disks.csv"), links(dir + "links.csv");
    const lat::ShaftGeometry& g = d.geometry.at("ROT");
    double mass = 0.0;
    for (size_t i = 0; i < segs.rows.size(); ++i) mass += segs.at(i, "mass");
    within("mass of the body: segments, wheel and geometry",
           std::max({rel(bodies.at(0, "mass"), g.mass), rel(mass + disks.at(0, "mass"), g.mass),
                     rel(bodies.at(0, "polar_inertia"), g.Ip)}), 1e-12);
    // the mass of a piece of a cone is spread evenly over it: its center moves by less than the length of a piece / 8
    within("center of mass and transverse inertia of the body in the model",
           std::max(std::fabs(bodies.at(0, "center") - g.x) / 0.3, rel(bodies.at(0, "transverse_inertia"), g.It)),
           1e-3);
    check("limits, core radius and largest radius of the wheel, nodes and coefficients of the links",
          disks.at(0, "x0") == 0.15 && disks.at(0, "x1") == 0.185 && disks.at(0, "core_radius") == 0.025 &&
              std::fabs(disks.at(0, "largest_radius") - 0.075) < 1e-15 &&
              nodes.rows.size() == size_t(bodies.at(0, "nodes")) && nodes.at(nodes.rows.size() - 1, "x") == 0.3 &&
              links.text(1, "body_b") == "GROUND" && links.at(1, "k11") == 2.0e7 &&
              links.at(1, "k44") == 2.0e4 && links.at(1, "c33") == 5.0 && links.at(1, "k12") == 0.0 &&
              bodies.at(0, "spin_speed") == 1000.0);
}

// ------------------------------------------------------------------------------------------------- (10) moment
// A rotor in a rigid housing. The housing is held by one spring with the lateral stiffness 2 k and the tilt stiffness
// 2 k a^2, or by two springs of the stiffness k at the distances a and -a from its center (the damping likewise).
static std::string housing_deck(bool pair, bool law) {
    const double k = 8.0e6, c = 900.0, a = 0.06;
    std::string t =
        "@MATERIAL_DEFINITION { @MATERIAL_NAME {steel} { @YOUNG_MODULUS {2.0e11} @POISSON_RATIO {0.3} "
        "@DENSITY {7850.0} } }\n"
        "@SHAFT_DEFINITION { @SHAFT_NAME {R} { @SPEED_RATIO {1.0} @ELEMENT_LENGTH {0.02}\n"
        "    @SEGMENT { @X {0.0, 0.4} @OUTER_DIAMETER {0.03} @MATERIAL_NAME {steel} } } }\n"
        "@POINT_BODY_DEFINITION { @POINT_BODY_NAME {H} { @MASS {6.0} @TRANSVERSE_INERTIA {0.05} } }\n"
        "@DISK_DEFINITION { @DISK_NAME {D} { @LOCATION {R, 0.36} @MASS {3.0} @TRANSVERSE_INERTIA {0.006} "
        "@POLAR_INERTIA {0.011} } }\n"
        "@LINK_DEFINITION {\n"
        "    @LINK_NAME {B1} { @POINT_A {R, 0.06} @POINT_B {H} @STIFFNESS {4.0e7} @DAMPING {200.0} "
        "@TILT_STIFFNESS {5.0e3} }\n"
        "    @LINK_NAME {B2} { @POINT_A {R, 0.26} @POINT_B {H} @STIFFNESS {4.0e7} @DAMPING {200.0} "
        "@TILT_STIFFNESS {3.0e4} }\n";
    const double ks = pair ? k : 2 * k, cs = pair ? c : 2 * c;
    const std::string kc = " @STIFFNESS {" + g17(ks) + ", " + g17(1.3 * ks) + "} @DAMPING {" + g17(cs) + "}";
    if (pair) {
        t += "    @LINK_NAME {P1} { @POINT_A {H} @POINT_B {GROUND} @OFFSET {" + g17(a) + "}" + kc + " }\n";
        t += "    @LINK_NAME {P2} { @POINT_A {H} @POINT_B {GROUND} @OFFSET {" + g17(-a) + "}" + kc + " }\n";
    } else {
        t += "    @LINK_NAME {S} { @POINT_A {H} @POINT_B {GROUND}" + kc + " @TILT_STIFFNESS {" + g17(ks * a * a) +
             ", " + g17(1.3 * ks * a * a) + "} @TILT_DAMPING {" + g17(cs * a * a) + "} }\n";
    }
    if (law)
        t += "    @LINK_NAME {L} { @POINT_A {R, 0.36} @POINT_B {GROUND} @NONLINEAR_LAW { @LAW_TYPE {LINEAR} "
             "@STIFFNESS {1.0e5} @DAMPING {50.0} } }\n";
    t += "}\n@UNBALANCE_DEFINITION { @UNBALANCE_NAME {U} { @LOCATION {R, 0.36} @UNBALANCE {5.0e-5} } }\n";
    const std::string outs = pair ? "@OUTPUTS {F:P1, F:P2}" : "@OUTPUTS {F:S, M:S}";
    t += "@ANALYSIS_DEFINITION {\n"
         "    @ANALYSIS_NAME {resp} { @ANALYSIS_TYPE {UNBALANCE_RESPONSE} @SPEED_RANGE {50.0, 1500.0, 30} " + outs +
         " }\n    @ANALYSIS_NAME {up} { @ANALYSIS_TYPE {" + (law ? "NONLINEAR_RUNUP" : "RUNUP") + "} " + outs +
         " @SPEED_SCHEDULE { @TIME {0.0, 0.5} @SPEED {0.0, 900.0} } @TIME_STEP {1.0e-4}" +
         (law ? " @REDUCTION {FULL}" : "") + " }\n}\n";
    return t;
}
static void case_moment() {
    std::printf("moment of a link\n");
    using namespace deck;
    const double a = 0.06;
    for (bool law : {false, true}) {
        std::map<bool, std::string> dirs;
        for (bool pair : {false, true}) {
            dirs[pair] = g_out + (pair ? "/pair" : "/single") + (law ? "_law" : "");
            std::filesystem::create_directories(dirs[pair]);
            for (const std::string f : {"/resp.csv", "/up_history.csv"}) std::remove((dirs[pair] + f).c_str());
            RunOptions opt;
            opt.verbose = false;
            opt.outdir = dirs[pair];
            run_blocks(parse_text(housing_deck(pair, law), "housing.rdk"), "housing.rdk", opt);
        }
        for (const std::string f : {"/resp.csv", "/up_history.csv"}) {
            const Table s(dirs[false] + f), p(dirs[true] + f);
            double df = 0.0, dm = 0.0, tf = 0.0, tm = 0.0;
            const std::vector<std::string> cols =
                f == "/resp.csv" ? std::vector<std::string>{".y_re", ".y_im", ".z_re", ".z_im"}
                                 : std::vector<std::string>{".y", ".z"};
            for (size_t i = 0; i < s.rows.size(); ++i)
                for (const std::string& c : cols) {
                    const double f1 = p.at(i, "F:P1" + c), f2 = p.at(i, "F:P2" + c);
                    df = std::max(df, std::fabs(s.at(i, "F:S" + c) - (f1 + f2)));
                    dm = std::max(dm, std::fabs(s.at(i, "M:S" + c) - a * (f1 - f2)));
                    tf = std::max(tf, std::fabs(f1 + f2));
                    tm = std::max(tm, std::fabs(a * (f1 - f2)));
                }
            const std::string what = f == "/resp.csv" ? "linear response" : law ? "nonlinear run-up" : "run-up";
            within(what + ": force of the spring against the sum of the two forces", df / tf, 1e-10);
            within(what + ": moment of the spring against that of the two forces", dm / tm, 1e-10);
        }
    }
}

// ------------------------------------------------------------------------------------------------- (11) errors
static void case_errors() {
    std::printf("errors\n");
    using namespace deck;
    const std::string text = read_text(g_tests + "/decks/shaft_profile.rdk");
    auto fails = [&](const std::string& a, const std::string& b, const std::string& part) {
        return throws([&] { build_lateral(parse_text(replaced(text, a, b), "shaft_error.rdk")); }, part);
    };
    const std::string det = "@DISK_DETECTION {1.5, 0.5} @DISK_NAMES {WHEEL}";
    check("a profile that does not exist, a shaft without segments, segments beside a profile",
          fails("@PROFILE {ROTOR} @MATERIAL_NAME", "@PROFILE {NONE} @MATERIAL_NAME", "no profile named 'NONE'") &&
              fails("@PROFILE {ROTOR} @MATERIAL_NAME {steel} @MATERIAL_SPAN {0.16, 0.30, titanium}\n        "
                    "@TAPER_LENGTH {0.004} " + det, "", "@PROFILE or at least one @SEGMENT is required") &&
              fails("@PROFILE {ROTOR} @MATERIAL_NAME",
                    "@SEGMENT { @X {0, 1} @OUTER_DIAMETER {0.1} @MATERIAL_NAME {steel} } @PROFILE {ROTOR} "
                    "@MATERIAL_NAME", "the segments come from the profile"));
    check("keywords that belong to a profile",
          fails("@PROFILE {ROTOR} @MATERIAL_NAME {steel} @MATERIAL_SPAN {0.16, 0.30, titanium}",
                "@SEGMENT { @X {0, 1} @OUTER_DIAMETER {0.1} @MATERIAL_NAME {steel} }",
                "@TAPER_LENGTH: belongs to a shaft with @PROFILE"));
    check("disks: both forms, names without disks, more names than disks, names that are not valid",
          fails(det, det + " @DISK_SPAN {0.15, 0.185, 0.025}", "give either @DISK_SPAN or @DISK_DETECTION") &&
              fails(det, "@DISK_NAMES {WHEEL}", "the shaft has no disks") &&
              fails(det, "@DISK_DETECTION {1.5, 0.5} @DISK_NAMES {WHEEL, B}", "2 names are given for 1 disks") &&
              fails(det, "@DISK_DETECTION {1.5, 0.5} @DISK_NAMES {W/1}", "invalid name 'W/1'") &&
              fails(det, "@DISK_DETECTION {0.9, 0.5}", "expected {radius ratio above 1"));
    check("a given disk: outside the shaft, without metal inside or outside the core radius, two that overlap",
          fails(det, "@DISK_SPAN {0.15, 0.31, 0.025, WHEEL}", "does not lie on the shaft") &&
              fails(det, "@DISK_SPAN {0.15, 0.185, 0.011, WHEEL}", "leaves no metal in the disk") &&
              fails(det, "@DISK_SPAN {0.15, 0.185, 0.08, WHEEL}", "has no metal outside its core radius") &&
              fails(det, "@DISK_SPAN {0.15, 0.185, 0.025, WHEEL} @DISK_SPAN {0.18, 0.19, 0.02, B}",
                    "two disks overlap at x = 0.18"));
    check("a material: unknown, on no part of the shaft",
          fails("0.30, titanium}", "0.30, brass}", "no material named 'brass'") &&
              fails("@MATERIAL_SPAN {0.16, 0.30, titanium}", "@MATERIAL_SPAN {0.30, 0.40, titanium}",
                    "the material from x = 0.3 to 0.4 does not lie on the shaft"));
    check("a disk with the name of another disk, a parameter with the name of a position",
          fails("@LINK_DEFINITION {", "@DISK_DEFINITION { @DISK_NAME {WHEEL} { @LOCATION {ROT, 0.1} } }\n"
                "@LINK_DEFINITION {", "disk defined twice") &&
              fails("@R_RIM {0.075}", "@R_RIM {0.075} @WHEEL_X {0.1}", "the parameter WHEEL_X is defined already"));
    const size_t at = text.find("        @OUTER {0.0");
    const std::string outline = text.substr(at, text.find("    }\n}\n@SHAFT_DEFINITION") - at);
    auto span = [](const std::string& x, const std::string& rest) {
        return "@SECTION_SPAN { @X {" + x + "} " + rest + " }\n";
    };
    const std::string s1 = "@AREA {1.0e-3} @INERTIA {1.0e-7} @OUTER_RADIUS {0.02} @INNER_RADIUS {0.01}";
    const std::string first = span("0.0, 0.16", s1), last = span("0.16, 0.3", s1);
    check("a table of sections: beside an outline, spans that do not join, stations outside their span",
          fails("        @OUTER {0.0", first + last + "        @OUTER {0.0", "by its outline or by a table") &&
              fails(outline, first + span("0.17, 0.3", s1), "gap or overlap between the spans at x = 0.17") &&
              fails(outline, first + span("0.16, 0.3", "@STATIONS {0.31} " + s1), "must increase inside the span") &&
              fails(outline, first + span("0.16, 0.3", "@STATIONS {0.2, 0.25} " + s1), "@AREA: expected 2 values, ") &&
              fails(outline, first + span("0.16, 0.3", "@AREA {1.0e-3} @INERTIA {1.0e-7} @OUTER_RADIUS {0.01} "
                                                       "@INNER_RADIUS {0.02}"),
                    "an outer radius above the inner radius"));
    auto table = [&](const std::string& level) {
        std::string t = replaced(text, outline, first + last);
        t = replaced(t, det, "@DISK_SPAN {0.15, 0.185, 0.015, WHEEL}");
        t = replaced(t, "@LEVEL {1}", "@LEVEL {" + level + "}");
        return build_lateral(parse_text(t, "shaft_error.rdk"));
    };
    check("a thermal model of level 2 needs an outline; one of level 1 takes the sections of a table",
          throws([&] { table("2"); }, "level 2 needs the outline of the body") &&
              table("1").thermal.sections.size() == 2);
    check("an output of the moment of a link that does not exist, a shear coefficient that is not positive",
          fails("M:B2", "M:B3", "'M:B3' is not an output of this model") &&
              fails("@TAPER_LENGTH {0.004}", "@SHEAR_COEFFICIENT {0.0}", "expected a positive value or COWPER"));
    check("an angle of the load path that is not above 0 and up to 90 degrees",
          fails("@TAPER_LENGTH {0.004}", "@STIFFNESS_ANGLE {0.0}", "expected an angle above 0 and up to 90 * DEG") &&
              fails("@TAPER_LENGTH {0.004}", "@STIFFNESS_ANGLE {100 * DEG}", "expected an angle above 0"));
    check("a mesh of the solid: size, beside an angle",
          fails("@TAPER_LENGTH {0.004}", "@STIFFNESS_MESH {0}", "expected a positive value") &&
              fails("@TAPER_LENGTH {0.004}", "@STIFFNESS_MESH {0.004} @STIFFNESS_ANGLE {30 * DEG}",
                    "give either @STIFFNESS_ANGLE or @STIFFNESS_MESH"));
}

int main(int argc, char** argv) {
    rd::start_process();
    if (argc > 1) g_tests = argv[1];
    if (argc > 2) g_out = argv[2];
    const auto t0 = std::chrono::steady_clock::now();
    std::printf("t_shaft: tests in %s, result files in %s\n", g_tests.c_str(), g_out.c_str());
    try {
        const Reference ref(g_tests + "/ref_shaft.txt");
        case_rules();
        case_wheel(ref);
        case_cone();
        case_rule(ref);
        case_given();
        case_path(ref);
        case_solid(ref);
        case_deck();
        case_moment();
        case_errors();
    } catch (const std::exception& e) {
        std::printf("exception: %s\n", e.what());
        all_ok = false;
    }
    std::printf("%.1f s\n%s\n", std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(),
                all_ok ? "ALL CHECKS PASSED" : "SOME CHECKS FAILED");
    return all_ok ? 0 : 1;
}
