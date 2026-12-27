/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * shaft_geometry.cpp - segments and disks of a shaft from its geometry (shaft_geometry.hpp).
 */
#include "lat/shaft_geometry.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>

#include "geom/load_path.hpp"
#include "geom/solid_bending.hpp"

namespace rd {
namespace lat {

namespace {

const double kPi = 3.141592653589793238463;
const double kNaN = std::numeric_limits<double>::quiet_NaN();

[[noreturn]] void fail(const std::string& msg) { throw std::runtime_error(msg); }

std::string g(double v) {
    char buf[40];
    std::snprintf(buf, sizeof buf, "%.6g", v);
    return buf;
}
// x rounded to a number of decimal places
double rounded(double x, int places) {
    char buf[64];
    std::snprintf(buf, sizeof buf, "%.*f", places, x);
    return std::strtod(buf, nullptr);
}

// stations and weights of the integrals over one interval: Gauss points in x, or in t with x = a + (b - a)
// (1 - cos(pi t)) / 2 where the surface can be normal to the axis at an end of the interval
struct Rule {
    std::vector<double> x, w;
    Rule(double a, double b, bool round) {
        static const struct Points {
            std::vector<double> x8, w8, x16, w16;
            Points() {
                geom::gauss_legendre(8, x8, w8);
                geom::gauss_legendre(16, x16, w16);
            }
        } p;
        const std::vector<double>&u = round ? p.x16 : p.x8, &v = round ? p.w16 : p.w8;
        const double L = b - a;
        for (size_t i = 0; i < u.size(); ++i) {
            const double t = 0.5 * (1.0 + u[i]);
            x.push_back(round ? a + 0.5 * L * (1.0 - std::cos(kPi * t)) : a + L * t);
            w.push_back(round ? 0.25 * L * kPi * std::sin(kPi * t) * v[i] : 0.5 * L * v[i]);
        }
    }
};

bool same(double a, double b, double tol) { return std::fabs(a - b) <= tol * std::max(std::fabs(a), std::fabs(b)); }

// mass, first and second moment about the axis and along it, of metal added slice by slice; the positions are
// measured from a point near the body
struct Sums {
    double at = 0.0, m = 0.0, mx = 0.0, mxx = 0.0, i = 0.0;
    void add(double x, double dm, double di) {
        const double u = x - at;
        m += dm;
        mx += dm * u;
        mxx += dm * u * u;
        i += di;
    }
    double center() const { return at + mx / m; }
    double It() const { return i + mxx - mx * mx / m; }
    double Ip() const { return 2.0 * i; }
};

}  // namespace

double cowper(double nu, double m) {
    const double a = (1.0 + m * m) * (1.0 + m * m);
    return 6.0 * (1.0 + nu) * a / ((7.0 + 6.0 * nu) * a + (20.0 + 12.0 * nu) * m * m);
}

void equivalent_ring(double A, double I, double& r_out, double& r_in) {
    // I / A = (ro^2 + ri^2) / 4 and A / pi = ro^2 - ri^2
    const double sum = 4.0 * I / A, dif = A / kPi;
    r_out = std::sqrt(std::max(0.5 * (sum + dif), 0.0));
    r_in = std::sqrt(std::max(0.5 * (sum - dif), 0.0));
}

double cowper_ring(double nu, double A, double I) {
    double ro, ri;
    equivalent_ring(A, I, ro, ri);
    return cowper(nu, ri / ro);
}

double cowper_rectangle(double nu) { return 10.0 * (1.0 + nu) / (12.0 + 11.0 * nu); }

double torsion_rectangle(double a, double b) {
    const double s = std::min(a, b), l = std::max(a, b);
    double sum = 0.0;  // the terms fall with n^-5
    for (int n = 99; n > 0; n -= 2) sum += std::tanh(n * kPi * l / (2.0 * s)) / std::pow(double(n), 5);
    return l * s * s * s / 3.0 * (1.0 - 192.0 / std::pow(kPi, 5) * s / l * sum);
}

ShaftGeometry shaft_geometry(const geom::ShaftSections& s, const std::vector<Material>& materials,
                             const GeometryOptions& o) {
    ShaftGeometry out;
    if (s.empty() || !(o.taper > 0.0)) fail("the geometry of a shaft needs sections and a length of its segments");
    // breakpoints of the geometry; points nearer to each other than tol are one
    std::vector<double> xs;
    const double xa = s.breakpoints().front(), xb = s.breakpoints().back(), tol = 1e-9 * (xb - xa);
    for (double x : s.breakpoints())
        if (xs.empty() || x - xs.back() > tol) xs.push_back(x);
    if (xs.size() < 2) fail("the shaft has no length");
    xs.back() = xb;
    // ends of the disks: taken from the breakpoints or given
    struct Disk {
        double x0, x1, r_core;
        std::string name;
    };
    std::vector<Disk> disks;
    auto least = [&](double a, double b, double rc) {  // smallest area of the core
        double A = std::numeric_limits<double>::infinity();
        for (size_t k = 0; k + 1 < xs.size(); ++k) {
            const double p = std::max(a, xs[k]), q = std::min(b, xs[k + 1]);
            if (q - p <= tol) continue;
            for (double x : Rule(p, q, s.rounded(xs[k], xs[k + 1])).x) A = std::min(A, s.at(x, rc).A);
        }
        return A;
    };
    if (o.detect) {
        std::vector<geom::Surface> surface;
        for (size_t k = 0; k + 1 < xs.size(); ++k) surface.push_back(s.outer(xs[k], xs[k + 1]));
        for (const geom::Feature& f : geom::detect_features(xs, surface, o.radius_ratio, o.max_aspect)) {
            const Disk d{xs[f.first], xs[f.last + 1], f.r_core, std::string()};
            if (least(d.x0, d.x1, d.r_core) > 0.0)
                disks.push_back(d);
            else
                out.notes.push_back("the thick part from x = " + g(d.x0) + " to " + g(d.x1) + " has no metal inside "
                                    "the radius " + g(d.r_core) + " of the shaft beside it: it belongs to the shaft");
        }
        if (disks.empty()) out.notes.push_back("no disk was found");
    }
    auto station = [&](double x) {  // the station of the list at x; a new one if there is none
        const auto it = std::lower_bound(xs.begin(), xs.end(), x - tol);
        if (it != xs.end() && std::fabs(*it - x) <= tol) return *it;
        return *xs.insert(it, x);
    };
    for (const GeometryOptions::Core& c : o.cores) {
        const std::string where = "the disk from x = " + g(c.x0) + " to " + g(c.x1);
        if (!(c.x1 - c.x0 > tol) || c.x0 < xa - tol || c.x1 > xb + tol)
            fail(where + " does not lie on the shaft (" + g(xa) + " to " + g(xb) + ")");
        if (!(c.r_core > 0.0)) fail(where + " needs a positive core radius");
        Disk d{station(c.x0), station(c.x1), c.r_core, c.name};
        if (!(least(d.x0, d.x1, d.r_core) > 0.0))
            fail("the core radius " + g(c.r_core) + " leaves no metal in " + where);
        disks.push_back(d);
    }
    std::stable_sort(disks.begin(), disks.end(), [](const Disk& a, const Disk& b) { return a.x0 < b.x0; });
    for (size_t i = 0; i + 1 < disks.size(); ++i)
        if (disks[i].x1 - disks[i + 1].x0 > tol)
            fail("two disks overlap at x = " + g(disks[i + 1].x0));
    if (o.names.size() > disks.size())
        fail(std::to_string(o.names.size()) + " names are given for " + std::to_string(disks.size()) + " disks");
    for (size_t i = 0; i < disks.size(); ++i)
        if (disks[i].name.empty())
            disks[i].name = i < o.names.size() ? o.names[i] : o.prefix + std::to_string(i + 1);
    for (const GeometryOptions::Span& z : o.spans) {
        if (!(z.x1 - z.x0 > tol) || !(z.x1 > xa + tol) || !(z.x0 < xb - tol))
            fail("the material from x = " + g(z.x0) + " to " + g(z.x1) + " does not lie on the shaft (" + g(xa) +
                 " to " + g(xb) + ")");
        if (z.x0 > xa + tol) station(z.x0);
        if (z.x1 < xb - tol) station(z.x1);
    }

    // limits of the metal that takes part in the bending; a station at which a limit has a corner divides the shaft if
    // it is not near another one
    geom::LoadPath path;
    if (!std::isnan(o.angle)) {
        if (!(o.angle > 0.0) || !(o.angle < 0.5 * kPi)) fail("the angle of the load path lies between 0 and pi / 2");
        path = geom::LoadPath(s, std::tan(o.angle));
        for (double v : path.stations()) {
            const double x = rounded(v, 9);
            const auto it = std::lower_bound(xs.begin(), xs.end(), x);
            if (it != xs.begin() && it != xs.end() && std::min(*it - x, x - *(it - 1)) > 1e-3 * o.taper)
                xs.insert(it, x);
        }
    }
    bool beam = true;  // the last station had metal between its limits
    auto stiff = [&](double x, double rc) {  // section whose stiffness the shaft has at x
        double lo, hi;
        if (path.empty()) return s.at(x, rc);
        beam = path.limits(x, lo, hi);
        return s.at(x, hi, lo);
    };
    std::vector<std::pair<double, double>> webs;  // lengths with the full section
    auto material_at = [&](double x) {
        int k = o.material;
        for (const GeometryOptions::Span& z : o.spans)
            if (z.x0 < x && x < z.x1) k = z.material;
        return k;
    };
    geom::SolidBending solid;
    if (o.mesh > 0.0) {
        if (s.outline().empty()) fail("a mesh of the solid needs an outline (the profile is a table of sections)");
        solid = geom::SolidBending(geom::mesh_profile(s.outline(), o.mesh), [&](double x, double& E, double& nu) {
            const Material& M = materials.at(material_at(x));
            E = M.E;
            nu = M.nu;
        });
        out.notes.push_back("bending stiffness from the solid: " + std::to_string(solid.unknowns()) +
                            " unknowns, rotation of the ends " + g(solid.flexibility(xa, xb)) + " per unit moment");
    }
    auto bending = [&](double x0, double x1, int k) {  // second moment of area with the flexibility of the solid
        return (x1 - x0) / (materials.at(k).E * solid.flexibility(x0, x1));
    };

    Sums body;
    body.at = 0.5 * (xa + xb);
    bool plain = false;  // the segment before has a constant section
    std::vector<Sums> lump(disks.size());
    std::vector<double> peak(disks.size(), 0.0);
    for (size_t i = 0; i < disks.size(); ++i) lump[i].at = 0.5 * (disks[i].x0 + disks[i].x1);
    for (size_t k = 0; k + 1 < xs.size(); ++k) {
        const double a = xs[k], b = xs[k + 1], xm = 0.5 * (a + b);
        const bool round = s.rounded(a, b);
        const int mat = material_at(xm);
        int idisk = -1;
        for (size_t i = 0; i < disks.size(); ++i)
            if (disks[i].x0 < xm && xm < disks[i].x1) idisk = int(i);
        const Material& M = materials.at(mat);
        const double rc = idisk < 0 ? kNaN : disks[idisk].r_core;
        // the body and, in a disk, the metal outside the core
        const Rule rule(a, b, round);
        bool uniform = true;
        const geom::Section first = s.at(rule.x[0], rc), bends = stiff(rule.x[0], rc);
        for (size_t i = 0; i < rule.x.size(); ++i) {
            const double x = rule.x[i], w = rule.w[i] * M.rho;
            const geom::Section all = s.at(x), core = idisk < 0 ? all : s.at(x, rc);
            if (!(core.A > 0.0) || !(core.I > 0.0)) fail("the shaft has no metal at x = " + g(x));
            body.add(x, w * all.A, w * all.I);
            if (idisk >= 0) lump[idisk].add(x, w * (all.A - core.A), w * (all.I - core.I));
            uniform = uniform && same(core.A, first.A, 1e-10) && same(core.I, first.I, 1e-10);
            if (path.empty()) continue;
            const geom::Section k1 = stiff(x, rc);
            if (!(k1.A > 0.0) || !(k1.I > 0.0)) fail("no metal of the shaft takes part in its bending at x = " + g(x));
            uniform = uniform && same(k1.A, bends.A, 1e-10) && same(k1.I, bends.I, 1e-10);
        }
        if (!beam) {
            if (!webs.empty() && a - webs.back().second <= tol)
                webs.back().second = b;
            else
                webs.emplace_back(a, b);
        }
        if (idisk >= 0) peak[idisk] = std::max(peak[idisk], s.outer(a, b).r_max);
        // segments of the shaft
        const int n = uniform && solid.empty() ? 1 : std::max(1, int(std::ceil((b - a) / o.taper - 1e-9)));
        for (int i = 0; i < n; ++i) {
            Segment q;
            q.x0 = i == 0 ? a : rounded(a + (b - a) * i / n, 12);
            q.x1 = i == n - 1 ? b : rounded(a + (b - a) * (i + 1) / n, 12);
            q.material = mat;
            const double xc = 0.5 * (q.x0 + q.x1);
            const geom::Section mid = s.at(xc, rc), kid = stiff(xc, rc);
            if (uniform) {
                q.A = mid.A;
                q.I = mid.I;
                if (!same(kid.A, mid.A, 1e-10) || !same(kid.I, mid.I, 1e-10)) {
                    q.Ak = kid.A;
                    q.Ik = kid.I;
                }
            } else {
                const Rule part(q.x0, q.x1, round);
                const double L = q.x1 - q.x0;
                double iA = 0.0, iI = 0.0;
                for (size_t j = 0; j < part.x.size(); ++j) {
                    const geom::Section c = s.at(part.x[j], rc), k1 = path.empty() ? c : stiff(part.x[j], rc);
                    q.A += part.w[j] / L * c.A;
                    q.I += part.w[j] / L * c.I;
                    iA += part.w[j] / L / k1.A;
                    iI += part.w[j] / L / k1.I;
                }
                q.Ak = 1.0 / iA;
                q.Ik = 1.0 / iI;
            }
            q.kappa = std::isnan(o.kappa) ? cowper(M.nu, kid.r_in / kid.r_out) : o.kappa;
            if (!solid.empty()) q.Ik = bending(q.x0, q.x1, mat);
            // joined to the segment before it if nothing changes
            Segment* p = out.segments.empty() ? nullptr : &out.segments.back();
            auto alike = [](double u, double v) { return (std::isnan(u) && std::isnan(v)) || same(u, v, 1e-12); };
            if (p && uniform && plain && p->material == q.material && same(p->A, q.A, 1e-12) &&
                same(p->I, q.I, 1e-12) && alike(p->Ak, q.Ak) && same(p->kappa, q.kappa, 1e-12) &&
                (solid.empty() ? alike(p->Ik, q.Ik) : same(p->Ik, q.Ik, 1e-3))) {
                p->x1 = q.x1;
                if (!solid.empty()) p->Ik = bending(p->x0, p->x1, mat);
            } else {
                out.segments.push_back(q);
            }
            plain = uniform;
        }
    }
    if (solid.empty())
        for (const auto& w : webs)
            out.notes.push_back("a web joins two shafts of different radii at x = " + g(w.first) + " to " +
                                g(w.second) + ": the model is too stiff there (it lacks the bending of the web as a "
                                "plate, which a mesh of the solid has)");
    out.mass = body.m;
    out.x = body.center();
    out.It = body.It();
    out.Ip = body.Ip();
    for (size_t i = 0; i < disks.size(); ++i) {
        if (!(lump[i].m > 0.0))
            fail("the disk " + disks[i].name + " has no metal outside its core radius " + g(disks[i].r_core));
        GeometryDisk d;
        d.name = disks[i].name;
        d.x0 = disks[i].x0, d.x1 = disks[i].x1, d.r_core = disks[i].r_core, d.r_peak = peak[i];
        d.x = rounded(lump[i].center(), 10);
        d.m = lump[i].m, d.It = lump[i].It(), d.Ip = lump[i].Ip();
        out.disks.push_back(d);
        out.mass_disks += d.m;
    }
    for (const Segment& q : out.segments) out.mass_segments += materials.at(q.material).rho * q.A * (q.x1 - q.x0);
    return out;
}

}  // namespace lat
}  // namespace rd
