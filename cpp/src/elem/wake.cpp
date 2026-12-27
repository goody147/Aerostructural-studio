/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * wake.cpp - vortex wakes of lifting lines (wake.hpp).
 */
#include "elem/wake.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#if defined(__SSE2__)
#include <emmintrin.h>
#endif

#include "core/parallel.hpp"
#include "core/rotation.hpp"

namespace rd {

namespace {

const double kTwoPi = 6.28318530717958647693;
const double k4PiInv = 1.0 / (2.0 * kTwoPi);
const double kTiny = 1e-60;               // square of a length: a point on a node of a vortex
const double kSub[5] = {0.0, 0.05, 0.2, 0.5, 1.0};  // division of the first cell for the velocities at the points
const int kFarWing = 8;                   // cells of the far wake of a wing: lengths 1, 2, 4, .. times the wake
enum { BLOCK = 128 };

// polynomial that is one at the node i of 0, 1, 2, 3 and zero at the others
double lagrange(int i, double z) {
    double v = 1.0;
    for (int j = 0; j < 4; ++j)
        if (j != i) v *= (z - j) / double(i - j);
    return v;
}

// velocities at p of the straight vortices of unit circulation between the nodes k and k + 1, k < n <= BLOCK, of a
// polygon, rc2 the square of the core radius of each
void segments(const double* X, const double* Y, const double* Z, const double* rc2, int n, const double* p,
              double* wx, double* wy, double* wz) {
    double dx[BLOCK + 2], dy[BLOCK + 2], dz[BLOCK + 2], ux[BLOCK + 2], uy[BLOCK + 2], uz[BLOCK + 2];
    const double px = p[0], py = p[1], pz = p[2];
    for (int k = 0; k <= n; ++k) {
        dx[k] = px - X[k];
        dy[k] = py - Y[k];
        dz[k] = pz - Z[k];
    }
    int k = 0;
#if defined(__SSE2__)  // two nodes at a time with the operations of the loop below
    const __m128d one = _mm_set1_pd(1.0), tiny = _mm_set1_pd(kTiny);
    for (; k + 1 <= n; k += 2) {
        const __m128d x = _mm_loadu_pd(dx + k), y = _mm_loadu_pd(dy + k), z = _mm_loadu_pd(dz + k);
        const __m128d r2 =
            _mm_add_pd(_mm_add_pd(_mm_add_pd(_mm_mul_pd(x, x), _mm_mul_pd(y, y)), _mm_mul_pd(z, z)), tiny);
        const __m128d ri = _mm_div_pd(one, _mm_sqrt_pd(r2));
        _mm_storeu_pd(ux + k, _mm_mul_pd(x, ri));
        _mm_storeu_pd(uy + k, _mm_mul_pd(y, ri));
        _mm_storeu_pd(uz + k, _mm_mul_pd(z, ri));
    }
#endif
    for (; k <= n; ++k) {
        const double ri = 1.0 / std::sqrt(dx[k] * dx[k] + dy[k] * dy[k] + dz[k] * dz[k] + kTiny);
        ux[k] = dx[k] * ri;
        uy[k] = dy[k] * ri;
        uz[k] = dz[k] * ri;
    }
    for (k = 0; k < n; ++k) {
        const double cx = dy[k] * dz[k + 1] - dz[k] * dy[k + 1];
        const double cy = dz[k] * dx[k + 1] - dx[k] * dz[k + 1];
        const double cz = dx[k] * dy[k + 1] - dy[k] * dx[k + 1];
        const double ex = dx[k] - dx[k + 1], ey = dy[k] - dy[k + 1], ez = dz[k] - dz[k + 1];
        const double t = ex * (ux[k] - ux[k + 1]) + ey * (uy[k] - uy[k + 1]) + ez * (uz[k] - uz[k + 1]);
        const double f =
            k4PiInv * t / (cx * cx + cy * cy + cz * cz + rc2[k] * (ex * ex + ey * ey + ez * ez) + kTiny);
        wx[k] = f * cx;
        wy[k] = f * cy;
        wz[k] = f * cz;
    }
}

// s += sum of q[k] w[k], in two interleaved sums per component
inline void add_products(const double* q, const double* wx, const double* wy, const double* wz, int n, double* s) {
    double a[2] = {0.0, 0.0}, b[2] = {0.0, 0.0}, c[2] = {0.0, 0.0};
    int k = 0;
    for (; k + 2 <= n; k += 2)
        for (int l = 0; l < 2; ++l) {
            a[l] += q[k + l] * wx[k + l];
            b[l] += q[k + l] * wy[k + l];
            c[l] += q[k + l] * wz[k + l];
        }
    for (; k < n; ++k) {
        a[0] += q[k] * wx[k];
        b[0] += q[k] * wy[k];
        c[0] += q[k] * wz[k];
    }
    s[0] += a[0] + a[1];
    s[1] += b[0] + b[1];
    s[2] += c[0] + c[1];
}

inline Vec3d get(const double* q) { return Vec3d(q[0], q[1], q[2]); }
inline void put(double* q, const Vec3d& v) {
    q[0] = v[0];
    q[1] = v[1];
    q[2] = v[2];
}

}  // namespace

// position after the time t of a point at x with the velocity v that belongs to a group with the motion m. The center
// of a rotor moves straight on with v0, the blades turn about it, and a velocity that differs from the common motion
// stays; wings and tail surfaces move as a body whose velocities are constant in its own axes (screw motion)
struct WakeSystem::Path {
    double t, s, c, d;
    Motion m;
    Path(const Motion& m_, double t_) : t(t_), m(m_) {
        const double o = m.w.norm(), a = o * t;
        if (std::fabs(a) < 1e-3) {
            const double a2 = a * a;
            s = t * (1.0 - a2 / 6.0 * (1.0 - a2 / 20.0));
            c = 0.5 * t * t * (1.0 - a2 / 12.0 * (1.0 - a2 / 30.0));
            d = t * t * t / 6.0 * (1.0 - a2 / 20.0);
        } else {
            s = std::sin(a) / o;
            c = (1.0 - std::cos(a)) / (o * o);
            d = (t - s) / (o * o);
        }
    }
    Vec3d operator()(const Vec3d& x, const Vec3d& v) const {
        if (!m.rotor) return x + s * v + c * m.w.cross(v) + (d * m.w.dot(v)) * m.w;
        const Vec3d q = m.w.cross(x - m.x0);
        return x + t * (v - q) + s * q + c * m.w.cross(q);
    }
};

Vec3d WakeSystem::Tail::velocity(const Vec3d& at, int e) const {
    const Vec3d r = at - x;
    const double D2 = r.squaredNorm() + 0.5 * r2[e];
    return (r2[e] / D2) * ((a / std::sqrt(D2)) * r + b);
}

Vec3d vortex_segment(const Vec3d& x, const Vec3d& a, const Vec3d& b, double rc2) {
    const double X[2] = {a[0], b[0]}, Y[2] = {a[1], b[1]}, Z[2] = {a[2], b[2]};
    double wx[1], wy[1], wz[1];
    segments(X, Y, Z, &rc2, 1, x.data(), wx, wy, wz);
    return Vec3d(wx[0], wy[0], wz[0]);
}

void WakeSystem::clear(int np) {
    lines.clear();
    line_.assign(np, -1);
    strip_.assign(np, -1);
    p_.clear();
    A.setZero(3 * np, np);
    V0.setZero(3 * np);
    started = false;
    time = tu0_ = tu1_ = 0.0;
    groups_ = 0;
    evaluations = 0;
}

void WakeSystem::add(const WakeLine& d) {
    WakeLine l = d;
    auto fail = [&](const std::string& w) { throw std::runtime_error("wake of " + l.name + ": " + w); };
    const int n = l.n = int(l.pts.size());
    if (n < 2) fail("a lifting line with a wake needs two aerodynamic points or more");
    if (int(l.s.size()) != n || int(l.weight.size()) != n || int(l.chord.size()) != n)
        fail("one position, weight and chord per point expected");
    const double L = l.length;
    for (int j = 0; j < n; ++j)
        if (!(l.s[j] > (j ? l.s[j - 1] : 0.0) && l.s[j] < L))
            fail("the positions of the points must increase inside the length of the line");
    double wsum = 0.0, cm = 0.0;
    for (int j = 0; j < n; ++j) {
        wsum += l.weight[j];
        cm += l.weight[j] * l.chord[j];
    }
    cm /= wsum;
    // trailing vortices halfway between the points in the angle th
    std::vector<double> th(n + 2);
    th[0] = 0.0;
    th[n + 1] = 0.5 * kTwoPi;
    for (int j = 0; j < n; ++j) th[j + 1] = std::acos(1.0 - 2.0 * l.s[j] / L);
    l.edge.resize(n + 1);
    l.ej.resize(n + 1);
    l.ew.resize(n + 1);
    for (int e = 0; e <= n; ++e) {
        l.edge[e] = 0.5 * L * (1.0 - std::cos(0.5 * (th[e] + th[e + 1])));
        l.ej[e] = std::min(std::max(e - 1, 0), n - 2);
        l.ew[e] = (l.edge[e] - l.s[l.ej[e]]) / (l.s[l.ej[e] + 1] - l.s[l.ej[e]]);
    }
    l.lg.assign(3 * n, 0.0);
    for (int j = 0; j < n; ++j) {
        const double hl = th[j + 1] - th[j], hr = th[j + 2] - th[j + 1];
        const double a = -hr / (hl * (hl + hr)), b = hl / (hr * (hl + hr));  // dG/dth = a Gl - (a + b) G + b Gr
        const double k = std::log(hr / hl) * k4PiInv / (0.5 * L * std::sin(th[j + 1]));
        l.lg[3 * j] = k * a;
        l.lg[3 * j + 1] = -k * (a + b);
        l.lg[3 * j + 2] = k * b;
    }
    const double core = l.opt.core > 0.0 ? l.opt.core : 0.5 * cm;
    l.core2 = core * core;
    for (int j = 0; j < n; ++j) {
        const int i = l.pts[j];
        if (i < 0 || i >= npoints() || line_[i] >= 0) fail("point outside the system or in two lines");
        line_[i] = int(lines.size());
        strip_[i] = j;
    }
    groups_ = std::max(groups_, l.group + 1);
    lines.push_back(l);
}

std::vector<WakeSystem::Motion> WakeSystem::motions(const std::vector<WakePoint>& p) const {
    if (int(p.size()) != npoints() + groups_)
        throw std::logic_error("wakes: one entry per point and one per group of lines expected");
    std::vector<Motion> m(groups_);
    std::vector<double> W(groups_, 0.0);
    for (const WakeLine& l : lines)
        for (int j = 0; j < l.n; ++j) {
            const WakePoint& q = p[l.pts[j]];
            const double w = l.weight[j];
            Motion& g = m[l.group];
            g.x0 += w * q.x;
            g.v0 += w * (q.v - v_air);
            g.w += w * q.w;
            g.rotor = l.rotor;
            W[l.group] += w;
        }
    for (int i = 0; i < groups_; ++i) {
        if (W[i] == 0.0) continue;
        m[i].x0 /= W[i];
        m[i].v0 /= W[i];
        m[i].w /= W[i];
        if (!m[i].rotor) continue;
        const Vec3d c = p[npoints() + i].x;
        m[i].v0 = m[i].at(c);
        m[i].x0 = c;
    }
    return m;
}

WakeSystem::Motion WakeSystem::relative(const Motion& m) const {
    Motion r = m;
    r.v0 = m.v0 + v_air - va - wa.cross(m.x0);
    r.w = m.w - wa;
    return r;
}

void WakeSystem::edges(const WakeLine& l, const std::vector<WakePoint>& p, std::vector<Vec3d>& xe,
                       std::vector<Vec3d>& ve) const {
    xe.resize(l.n + 1);
    ve.resize(l.n + 1);
    for (int e = 0; e <= l.n; ++e) {
        const WakePoint &a = p[l.pts[l.ej[e]]], &b = p[l.pts[l.ej[e] + 1]];
        xe[e] = (1.0 - l.ew[e]) * a.x + l.ew[e] * b.x;
        ve[e] = (1.0 - l.ew[e]) * a.v + l.ew[e] * b.v;
    }
}

void WakeSystem::start(const std::vector<WakePoint>& p, double t, const std::vector<Vec3d>& drift) {
    const std::vector<Motion> mo = motions(p);
    for (WakeLine& l : lines) {
        const Motion& m = mo[l.group];
        const double now = l.rotor ? m.w.norm() : m.v0.norm(), ref = l.opt.speed > 0.0 ? l.opt.speed : now;
        if (!(ref > 0.0))
            throw std::runtime_error("wake of " + l.name + ": " +
                                     (l.rotor ? "the rotor does not turn" : "the wing is at rest in the air") +
                                     " at the start of the wake, and no reference speed is given "
                                     "(@WAKE_REFERENCE_SPEED)");
        if (l.rotor) {
            l.dtau = kTwoPi / (ref * l.opt.steps_per_revolution);
            l.K = int(std::lround(l.opt.revolutions * l.opt.steps_per_revolution));
        } else {
            const double len = l.opt.length > 0.0 ? l.opt.length : 2.0 * l.length;
            l.dtau = len / (l.opt.steps * ref);
            l.K = l.opt.steps;
        }
        if (l.K < 5) throw std::runtime_error("wake of " + l.name + ": five age steps or more are required");
        const int ne = l.n + 1;
        std::vector<Vec3d> xe, ve;
        edges(l, p, xe, ve);
        const Vec3d u = l.opt.free_geometry && l.group < int(drift.size()) ? drift[l.group] : Vec3d::Zero().eval();
        l.x.resize(3 * size_t(l.K + 1) * ne);
        for (int k = 0; k <= l.K; ++k) {
            const Path path(m, -l.age(k));
            for (int e = 0; e < ne; ++e) put(&l.x[3 * (size_t(k) * ne + e)], path(xe[e], m.at(xe[e])) + l.age(k) * u);
        }
        l.g.assign(size_t(l.K + 1) * l.n, 0.0);
        l.gdot.assign(l.n, 0.0);
        l.u1.resize(l.x.size());
        for (size_t i = 0; i < l.u1.size(); i += 3) put(&l.u1[i], u);
        l.u0 = l.u1;
    }
    p_ = p;
    time = tu0_ = tu1_ = t;
    started = true;
}

void WakeSystem::stop() {
    A.setZero();
    V0.setZero();
    started = false;
}

bool WakeSystem::take(const WakeSystem& o) {
    if (!started || !o.started || lines.size() != o.lines.size() || line_ != o.line_ || strip_ != o.strip_)
        return false;
    for (size_t i = 0; i < lines.size(); ++i)
        if (lines[i].K != o.lines[i].K || lines[i].x.size() != o.lines[i].x.size()) return false;
    for (size_t i = 0; i < lines.size(); ++i) {
        lines[i].x = o.lines[i].x;
        lines[i].g = o.lines[i].g;
        lines[i].u0 = o.lines[i].u0;
        lines[i].u1 = o.lines[i].u1;
    }
    return true;
}

double WakeSystem::trailing_strength(const WakeLine& l, int k, int e) {
    const double* a = l.g.data() + size_t(k) * l.n;
    const double* b = a + l.n;
    return (e > 0 ? 0.5 * (a[e - 1] + b[e - 1]) : 0.0) - (e < l.n ? 0.5 * (a[e] + b[e]) : 0.0);
}

std::vector<WakeSystem::End> WakeSystem::ends(const std::vector<Motion>& mo, const std::vector<const double*>& x,
                                              const std::vector<const double*>& g) const {
    std::vector<Vec3d> c(groups_, Vec3d::Zero()), d = c;  // last layers, their distances from the layers 0
    std::vector<double> s(groups_, 0.0), r2 = s;  // strengths times squares of the radii, the largest square
    std::vector<int> blades(groups_, 0);
    for (size_t il = 0; il < lines.size(); ++il) {
        const WakeLine& l = lines[il];
        const Motion& m = mo[l.group];
        const int ne = l.n + 1;
        const double* gk = g[il] + size_t(l.K) * l.n;
        for (int e = 0; e < ne; ++e) {
            const Vec3d a = get(x[il] + 3 * (size_t(l.K) * ne + e)), b = get(x[il] + 3 * size_t(e));
            const double r = m.w.cross(b - m.x0).squaredNorm();  // times the square of w
            c[l.group] += a / double(ne);
            d[l.group] += (a - b) / double(ne);
            s[l.group] += ((e > 0 ? gk[e - 1] : 0.0) - (e < l.n ? gk[e] : 0.0)) * r;
            r2[l.group] = std::max(r2[l.group], r);
        }
        ++blades[l.group];
    }
    std::vector<End> out;
    for (const WakeLine& l : lines) {
        const Motion& m = mo[l.group];
        const int i = l.group;
        const double o = m.w.norm();
        End q;
        q.x = blades[i] > 1 ? Vec3d(c[i] / blades[i]) : Vec3d(m.x0 - l.age(l.K) * m.v0);
        if (l.rotor && l.opt.free_geometry && r2[i] > 0.0) {
            const Vec3d a = m.w / o;
            const double V = a.dot(m.v0);
            double u = a.dot(d[i]) / (blades[i] * l.age(l.K));  // axial velocity relative to the rotor
            const double least = o * std::fabs(s[i]) / (2.0 * kTwoPi * r2[i]) - (m.v0 - V * a).squaredNorm();
            if (u * u < least) u = (u > 0.0 || (u == 0.0 && s[i] < 0.0) ? 1.0 : -1.0) * std::sqrt(least);
            q.u = (u + V) * a;
        }
        out.push_back(q);
    }
    return out;
}

int WakeSystem::far_nodes(const WakeLine& l, const Motion& m, const End& end, const double* x, std::vector<double>& f,
                          Tail& tail) const {
    const int ne = l.n + 1;
    const double* xk = x + 3 * size_t(l.K) * ne;
    tail.r2.clear();
    if (l.rotor) {
        const double o2 = m.w.squaredNorm();
        const Vec3d &c = end.x, &um = end.u;
        const int F = (2 * l.K + 2) / 3;
        f.resize(3 * size_t(F) * ne);
        Motion q = m;
        q.x0 = c;
        for (int j = 1; j <= F; ++j) {
            const double t = 3.0 * j * l.dtau;
            const Path path(q, -t);
            for (int e = 0; e < ne; ++e) {
                const Vec3d a = get(xk + 3 * e);
                put(&f[3 * (size_t(e) * F + j - 1)], path(a, q.at(a)) + t * um);
            }
        }
        const Vec3d u = um - m.v0;
        const double u2 = u.squaredNorm();
        if (u2 * o2 * o2 == 0.0) return F;
        tail.x = c + (3.0 * F * l.dtau) * u;
        tail.a = m.w.dot(u) / (4.0 * kTwoPi * u2);
        tail.b = (m.w - (m.w.dot(u) / u2) * u) / (8.0 * kTwoPi * std::sqrt(u2));
        for (int e = 0; e < ne; ++e)
            tail.r2.push_back(m.w.cross(get(&f[3 * (size_t(e) * F + F - 1)]) - tail.x).squaredNorm() / o2);
        return F;
    }
    Vec3d um = Vec3d::Zero();  // mean induced velocity of the last layer
    for (int e = 0; e < ne; ++e) um += get(l.u1.data() + 3 * (size_t(l.K) * ne + e)) / double(ne);
    f.resize(3 * size_t(kFarWing) * ne);
    for (int e = 0; e < ne; ++e) {
        const Vec3d a = get(xk + 3 * e), d = (l.K * l.dtau) * (um - m.at(a));
        for (int j = 1; j <= kFarWing; ++j)
            put(&f[3 * (size_t(e) * kFarWing + j - 1)], a + (std::ldexp(1.0, j) - 1.0) * d);
    }
    return kFarWing;
}

// ------------------------------------------------------------------------------------------ velocities at the points

void WakeSystem::influence(const std::vector<WakePoint>& p, const std::vector<Motion>& mo,
                           const std::vector<std::vector<double>>& x, const std::vector<std::vector<double>>& g,
                           bool steady, int threads) {
    // one wake as polygons: the trailing vortices along the age, with the divided first cell, the layers and the far
    // wake, and the vortices along the line direction at the divisions of the first cell and at the layers. The
    // circulation of the line has the share h in the strength of the first four cells and hl in that of the first
    // five layers; q and lump hold the strengths that the older circulations give
    struct Mesh {
        int nc = 0, nl = 1;
        std::vector<double> X, Y, Z, q, rc, rcown;
        std::vector<double> LX, LY, LZ, lump, lrc;
        double h[4], hl[5] = {1.0, 0.0, 0.0, 0.0, 0.0};
        Tail tail;
    };
    std::vector<Mesh> mesh(lines.size());
    std::vector<const double*> X, Gl;
    for (const std::vector<double>& q : x) X.push_back(q.data());
    for (const std::vector<double>& q : g) Gl.push_back(q.data());
    const std::vector<End> end = ends(mo, X, Gl);
    double b[5][4];
    for (int i = 0; i < 5; ++i)
        for (int k = 0; k < 4; ++k) b[i][k] = lagrange(k, kSub[i]);
    for (size_t il = 0; il < lines.size(); ++il) {
        const WakeLine& l = lines[il];
        Mesh& M = mesh[il];
        const int n = l.n, ne = n + 1, K = l.K, nn = K + 4;  // nn: divisions 0 .. 4 (the layer 1), layers 2 .. K
        std::vector<double> far;
        const int F = far_nodes(l, mo[l.group], end[il], X[il], far, M.tail);
        M.nc = nn - 1 + F;
        // nodes by layers
        M.LX.resize(size_t(nn) * ne);
        M.LY.resize(size_t(nn) * ne);
        M.LZ.resize(size_t(nn) * ne);
        for (int i = 0; i < nn; ++i)
            for (int e = 0; e < ne; ++e) {
                double r[3];
                for (int c = 0; c < 3; ++c) {
                    if (i < 5) {
                        r[c] = 0.0;
                        for (int k = 0; k < 4; ++k) r[c] += b[i][k] * x[il][3 * (size_t(k) * ne + e) + c];
                    } else {
                        r[c] = x[il][3 * (size_t(i - 3) * ne + e) + c];
                    }
                }
                M.LX[size_t(i) * ne + e] = r[0];
                M.LY[size_t(i) * ne + e] = r[1];
                M.LZ[size_t(i) * ne + e] = r[2];
            }
        const int nv = M.nc + 1;
        M.X.resize(size_t(ne) * nv);
        M.Y.resize(size_t(ne) * nv);
        M.Z.resize(size_t(ne) * nv);
        for (int e = 0; e < ne; ++e)
            for (int i = 0; i < nv; ++i) {
                const size_t to = size_t(e) * nv + i;
                if (i < nn) {
                    M.X[to] = M.LX[size_t(i) * ne + e];
                    M.Y[to] = M.LY[size_t(i) * ne + e];
                    M.Z[to] = M.LZ[size_t(i) * ne + e];
                } else {
                    const double* f = &far[3 * (size_t(e) * F + i - nn)];
                    M.X[to] = f[0];
                    M.Y[to] = f[1];
                    M.Z[to] = f[2];
                }
            }
        // core radii: at the points of other lines and, for the trailing vortices, at those of the line itself
        auto age = [&](int i) { return i < 5 ? kSub[i] * l.dtau : l.age(std::min(i - 3, K)); };
        const double none = 1e-12 * l.length * l.length;
        const double own_age = l.rotor ? 0.5 * l.opt.steps_per_revolution * l.dtau : 1e300;
        M.rc.resize(M.nc);
        M.rcown.resize(M.nc);
        for (int c = 0; c < M.nc; ++c) {
            const double t = 0.5 * (age(c) + age(c + 1));
            M.rc[c] = l.core2 + l.opt.growth * t;
            M.rcown[c] = t < own_age ? none : M.rc[c];
        }
        M.lrc.resize(nn);
        for (int i = 0; i < nn; ++i) M.lrc[i] = l.core2 + l.opt.growth * age(i);
        if (steady) continue;
        // strengths of a time step
        for (int c = 0; c < 4; ++c) M.h[c] = 0.5 * (b[c][0] + b[c + 1][0]);
        std::vector<double> G(size_t(nn) * n);  // circulation of the rings, the share of the line left out
        auto old = [&](int i, int j) {
            if (i >= 5) return g[il][size_t(i - 3) * n + j];
            double v = 0.0;
            for (int k = 1; k < 4; ++k) v += b[i][k] * g[il][size_t(k) * n + j];
            return v;
        };
        for (int j = 0; j < n; ++j) {
            for (int c = 0; c + 1 < nn; ++c) G[size_t(c) * n + j] = 0.5 * (old(c, j) + old(c + 1, j));
            G[size_t(nn - 1) * n + j] = old(nn - 1, j);  // far wake
        }
        M.q.resize(size_t(ne) * M.nc);
        for (int e = 0; e < ne; ++e)
            for (int c = 0; c < M.nc; ++c) {
                const double* r = &G[size_t(std::min(c, nn - 1)) * n];
                M.q[size_t(e) * M.nc + c] = (e > 0 ? r[e - 1] : 0.0) - (e < n ? r[e] : 0.0);
            }
        if (!l.opt.shed) continue;
        M.nl = nn;
        M.lump.resize(size_t(nn) * n);
        for (int i = 0; i < nn; ++i)
            for (int j = 0; j < n; ++j)
                M.lump[size_t(i) * n + j] = G[size_t(i) * n + j] - (i > 0 ? G[size_t(i - 1) * n + j] : 0.0);
        M.hl[0] = M.h[0];
        for (int i = 1; i < 5; ++i) M.hl[i] = (i < 4 ? M.h[i] : 0.0) - M.h[i - 1];
    }
    const int np = npoints();
    A.setZero(3 * np, np);
    V0.setZero(3 * np);
    parallel_for(np, threads, [&](int ip) {
        const Vec3d xp = p[ip].x;
        double wx[BLOCK], wy[BLOCK], wz[BLOCK];
        double* row[3] = {A.data() + size_t(3 * ip) * np, A.data() + size_t(3 * ip + 1) * np,
                          A.data() + size_t(3 * ip + 2) * np};
        double v0[3] = {0.0, 0.0, 0.0};
        for (size_t il = 0; il < lines.size(); ++il) {
            const WakeLine& l = lines[il];
            const Mesh& M = mesh[il];
            const bool own = line_[ip] == int(il);
            const int n = l.n, ne = n + 1, nv = M.nc + 1;
            const double* rc = own ? M.rcown.data() : M.rc.data();
            for (int e = 0; e < ne; ++e) {
                double T[3] = {0.0, 0.0, 0.0};  // velocity per unit strength of the share of the line
                const size_t at = size_t(e) * nv;
                for (int c0 = 0; c0 < M.nc; c0 += BLOCK) {
                    const int nb = std::min<int>(BLOCK, M.nc - c0);
                    segments(&M.X[at + c0], &M.Y[at + c0], &M.Z[at + c0], rc + c0, nb, xp.data(), wx, wy, wz);
                    if (steady) {
                        for (int k = 0; k < nb; ++k) {
                            T[0] += wx[k];
                            T[1] += wy[k];
                            T[2] += wz[k];
                        }
                        continue;
                    }
                    add_products(&M.q[size_t(e) * M.nc + c0], wx, wy, wz, nb, v0);
                    if (c0 == 0) add_products(M.h, wx, wy, wz, 4, T);
                }
                if (!M.tail.r2.empty()) {
                    const Vec3d w = M.tail.velocity(xp, e);
                    const double q = steady ? 1.0 : M.q[size_t(e + 1) * M.nc - 1];
                    for (int c = 0; c < 3; ++c) (steady ? T : v0)[c] += q * w[c];
                }
                for (int c = 0; c < 3; ++c) {
                    if (e > 0) row[c][l.pts[e - 1]] += T[c];
                    if (e < n) row[c][l.pts[e]] -= T[c];
                }
            }
            double rcl[BLOCK];
            for (int i = 0; i < M.nl; ++i) {
                double r2 = M.lrc[i];
                if (own && i > 0) {
                    const double c = l.chord[strip_[ip]];
                    r2 = 0.0625 * c * c;
                }
                const size_t at = size_t(i) * ne;
                for (int c0 = 0; c0 < n; c0 += BLOCK) {
                    const int nb = std::min<int>(BLOCK, n - c0);
                    std::fill(rcl, rcl + nb, r2);
                    segments(&M.LX[at + c0], &M.LY[at + c0], &M.LZ[at + c0], rcl, nb, xp.data(), wx, wy, wz);
                    if (own && i == 0 && strip_[ip] >= c0 && strip_[ip] < c0 + nb)
                        wx[strip_[ip] - c0] = wy[strip_[ip] - c0] = wz[strip_[ip] - c0] = 0.0;
                    if (!M.lump.empty()) add_products(&M.lump[size_t(i) * n + c0], wx, wy, wz, nb, v0);
                    if (i < 5)
                        for (int k = 0; k < nb; ++k) {
                            const int col = l.pts[c0 + k];
                            row[0][col] += M.hl[i] * wx[k];
                            row[1][col] += M.hl[i] * wy[k];
                            row[2][col] += M.hl[i] * wz[k];
                        }
                }
            }
        }
        for (int c = 0; c < 3; ++c) V0[3 * ip + c] = v0[c];
        // logarithmic term
        const WakeLine& l = lines[line_[ip]];
        const int j = strip_[ip];
        const Vec3d t = v_air - p[ip].v;
        const Vec3d s = p[l.pts[std::min(j + 1, l.n - 1)]].x - p[l.pts[std::max(j - 1, 0)]].x;
        const double tn = t.norm(), sn = s.norm();
        if (tn > 0.0 && sn > 0.0) {
            const Vec3d ts = t.cross(s) / (tn * sn);
            const double q = ts.squaredNorm();
            if (q > 1e-6)
                for (int c = 0; c < 3; ++c)
                    for (int k = -1; k <= 1; ++k)
                        if (j + k >= 0 && j + k < l.n) row[c][l.pts[j + k]] += l.lg[3 * j + k + 1] * ts[c] / q;
        }
    });
}

void WakeSystem::steady_influence(const std::vector<WakePoint>& p, int threads) {
    std::vector<std::vector<double>> x, g;
    for (const WakeLine& l : lines) {
        x.push_back(l.x);
        g.push_back(l.g);
    }
    influence(p, motions(p), x, g, true, threads);
}

// ------------------------------------------------------------------------------------------- velocities at the nodes

// one wake and its line as polygons with strengths: trailing vortices with the far wake, and the layers
struct WakeSystem::Sources {
    int n = 0, nc = 0, nl = 1;
    std::vector<double> X, Y, Z, q, rc;
    std::vector<double> LX, LY, LZ, lump, lrc;
    Tail tail;
};

void WakeSystem::sources(const std::vector<Motion>& mo, bool steady, std::vector<Sources>& src) const {
    src.assign(lines.size(), Sources());
    std::vector<const double*> X, Gl;
    for (const WakeLine& l : lines) {
        X.push_back(l.x.data());
        Gl.push_back(l.g.data());
    }
    const std::vector<End> end = ends(mo, X, Gl);
    for (size_t il = 0; il < lines.size(); ++il) {
        const WakeLine& l = lines[il];
        Sources& S = src[il];
        const int n = S.n = l.n, ne = n + 1, K = l.K;
        std::vector<double> far;
        const int F = far_nodes(l, mo[l.group], end[il], X[il], far, S.tail);
        const int nc = S.nc = K + F, nv = nc + 1;
        S.X.resize(size_t(ne) * nv);
        S.Y.resize(size_t(ne) * nv);
        S.Z.resize(size_t(ne) * nv);
        S.q.resize(size_t(ne) * nc);
        for (int e = 0; e < ne; ++e) {
            for (int i = 0; i < nv; ++i) {
                const double* r = i <= K ? l.node(i, e) : &far[3 * (size_t(e) * F + i - K - 1)];
                S.X[size_t(e) * nv + i] = r[0];
                S.Y[size_t(e) * nv + i] = r[1];
                S.Z[size_t(e) * nv + i] = r[2];
            }
            const double* gk = l.g.data() + size_t(K) * n;
            const double last = (e > 0 ? gk[e - 1] : 0.0) - (e < n ? gk[e] : 0.0);
            for (int c = 0; c < nc; ++c) S.q[size_t(e) * nc + c] = c < K ? trailing_strength(l, c, e) : last;
        }
        S.rc.resize(nc);
        for (int c = 0; c < nc; ++c) S.rc[c] = l.core2 + l.opt.growth * std::min(l.dtau * (c + 0.5), l.age(K));
        S.nl = !steady && l.opt.shed ? K + 1 : 1;
        S.LX.resize(size_t(S.nl) * ne);
        S.LY.resize(size_t(S.nl) * ne);
        S.LZ.resize(size_t(S.nl) * ne);
        S.lump.resize(size_t(S.nl) * n);
        S.lrc.resize(S.nl);
        for (int i = 0; i < S.nl; ++i) {
            S.lrc[i] = l.core2 + l.opt.growth * l.age(i);
            for (int e = 0; e < ne; ++e) {
                const double* r = l.node(i, e);
                S.LX[size_t(i) * ne + e] = r[0];
                S.LY[size_t(i) * ne + e] = r[1];
                S.LZ[size_t(i) * ne + e] = r[2];
            }
            for (int j = 0; j < n; ++j) {
                auto g = [&](int k) { return l.g[size_t(k) * n + j]; };
                double v = 0.0;
                if (S.nl == 1) v = g(0);
                else if (i == 0) v = 0.5 * (g(0) + g(1));
                else v = 0.5 * (g(std::min(i + 1, K)) - g(i - 1));
                S.lump[size_t(i) * n + j] = v;
            }
        }
    }
}

Vec3d WakeSystem::source_velocity(const std::vector<Sources>& src, const Vec3d& x) {
    double wx[BLOCK], wy[BLOCK], wz[BLOCK], rcl[BLOCK], v[3] = {0.0, 0.0, 0.0};
    for (const Sources& S : src) {
        const int ne = S.n + 1, nv = S.nc + 1;
        for (int e = 0; e < ne; ++e)
            for (int c0 = 0; c0 < S.nc; c0 += BLOCK) {
                const int nb = std::min<int>(BLOCK, S.nc - c0);
                const size_t at = size_t(e) * nv + c0;
                segments(&S.X[at], &S.Y[at], &S.Z[at], &S.rc[c0], nb, x.data(), wx, wy, wz);
                add_products(&S.q[size_t(e) * S.nc + c0], wx, wy, wz, nb, v);
            }
        for (int e = 0; e < int(S.tail.r2.size()); ++e) {
            const Vec3d w = S.tail.velocity(x, e);
            for (int c = 0; c < 3; ++c) v[c] += S.q[size_t(e + 1) * S.nc - 1] * w[c];
        }
        for (int i = 0; i < S.nl; ++i)
            for (int c0 = 0; c0 < S.n; c0 += BLOCK) {
                const int nb = std::min<int>(BLOCK, S.n - c0);
                std::fill(rcl, rcl + nb, S.lrc[i]);
                const size_t at = size_t(i) * ne + c0;
                segments(&S.LX[at], &S.LY[at], &S.LZ[at], rcl, nb, x.data(), wx, wy, wz);
                add_products(&S.lump[size_t(i) * S.n + c0], wx, wy, wz, nb, v);
            }
    }
    return Vec3d(v[0], v[1], v[2]);
}

std::vector<Vec3d> WakeSystem::velocities(const std::vector<Vec3d>& x, int threads) const {
    std::vector<Vec3d> v(x.size(), Vec3d::Zero());
    if (!started) return v;
    std::vector<Sources> src;
    sources(motions(p_), false, src);
    parallel_for(int(x.size()), threads, [&](int i) { v[i] = source_velocity(src, x[i]); });
    return v;
}

void WakeSystem::node_velocities(const std::vector<Motion>& mo, bool steady, int threads,
                                 std::vector<std::vector<double>>& u) const {
    std::vector<Sources> src;
    sources(mo, steady, src);
    u.resize(lines.size());
    std::vector<std::pair<int, int>> task;  // line and layer
    for (size_t il = 0; il < lines.size(); ++il) {
        u[il].assign(lines[il].x.size(), 0.0);
        if (!lines[il].opt.free_geometry) continue;
        for (int k = 0; k <= lines[il].K; ++k) task.emplace_back(int(il), k);
    }
    parallel_for(int(task.size()), threads, [&](int i) {
        const WakeLine& l = lines[task[i].first];
        for (int e = 0; e <= l.n; ++e)
            put(&u[task[i].first][3 * (size_t(task[i].second) * (l.n + 1) + e)],
                source_velocity(src, get(l.node(task[i].second, e))));
    });
}

double WakeSystem::steady_step(const std::vector<WakePoint>& p, const Eigen::VectorXd& G, double relax, double limit,
                               int threads) {
    const std::vector<Motion> mo = motions(p);
    bool any = false;
    std::vector<std::vector<Vec3d>> xe(lines.size());
    std::vector<Vec3d> ve;
    for (size_t il = 0; il < lines.size(); ++il) {
        WakeLine& l = lines[il];
        for (int k = 0; k <= l.K; ++k)
            for (int j = 0; j < l.n; ++j) l.g[size_t(k) * l.n + j] = G[l.pts[j]];
        std::fill(l.gdot.begin(), l.gdot.end(), 0.0);
        edges(l, p, xe[il], ve);
        any = any || l.opt.free_geometry;
    }
    for (size_t il = 0; il < lines.size(); ++il)
        for (int e = 0; e <= lines[il].n; ++e) put(&lines[il].x[3 * size_t(e)], xe[il][e]);
    std::vector<std::vector<double>> u;
    if (any) {
        node_velocities(mo, true, threads, u);
        ++evaluations;
    }
    // paths of the air in these velocities (a wake that is not free: in the undisturbed air)
    double change = 0.0;
    std::vector<std::vector<double>> to(lines.size());
    for (size_t il = 0; il < lines.size(); ++il) {
        WakeLine& l = lines[il];
        const Motion& m = mo[l.group];
        const int ne = l.n + 1;
        to[il] = l.x;
        const Eigen::Matrix3d R = rotmat(Vec3d(-l.dtau * m.w));
        std::vector<Vec3d> r = xe[il];
        for (int k = 1; k <= l.K; ++k) {
            Motion q = m;  // of the line when it left the layer k - 1: the center of a rotor was elsewhere
            if (m.rotor) q.x0 -= l.age(k - 1) * m.v0;
            const Path path(q, -l.dtau), whole(m, -l.age(k));
            for (int e = 0; e < ne; ++e) {
                const size_t i = 3 * (size_t(k) * ne + e);
                if (l.opt.free_geometry) {
                    const Vec3d a = get(&u[il][i - 3 * ne]), b = get(&u[il][i]);
                    r[e] = path(r[e], q.at(r[e])) + (0.5 * l.dtau) * (R * a + b);
                } else {
                    r[e] = whole(xe[il][e], m.at(xe[il][e]));
                }
                put(&to[il][i], r[e]);
                change = std::max(change, (r[e] - get(&l.x[i])).norm() / l.length);
            }
        }
    }
    const double part = change * relax > limit ? limit / change : relax;
    for (size_t il = 0; il < lines.size(); ++il) {
        WakeLine& l = lines[il];
        const double f = l.opt.free_geometry ? part : 1.0;
        for (size_t i = 0; i < l.x.size(); ++i) l.x[i] = f == 1.0 ? to[il][i] : l.x[i] + f * (to[il][i] - l.x[i]);
        if (l.opt.free_geometry) l.u1 = u[il];
        else std::fill(l.u1.begin(), l.u1.end(), 0.0);
        l.u0 = l.u1;
    }
    tu0_ = tu1_ = time;
    p_ = p;
    return change;
}

// --------------------------------------------------------------------------------------------------------- transport

void WakeSystem::advance(const WakeLine& l, const Motion& m, double h, const std::vector<Vec3d>& x1,
                         const std::vector<double>& G1, std::vector<double>& x, std::vector<double>& g) const {
    const int n = l.n, ne = n + 1, K = l.K, nx = 3 * ne;
    const Motion mr = relative(m);
    const Vec3d wr = mr.w;  // angular velocity of the line in the a frame
    std::vector<Vec3d> xe, ve;
    edges(l, p_, xe, ve);
    for (int e = 0; e < ne; ++e) ve[e] -= va + wa.cross(xe[e]);
    // position of the layer 0 at the time t of the step: the motion of the group plus the share of what that leaves
    // at the end
    std::vector<Vec3d> dx(ne);
    {
        const Path path(mr, h);
        for (int e = 0; e < ne; ++e) dx[e] = x1[e] - path(xe[e], ve[e]);
    }
    const bool moving = l.opt.free_geometry;
    // induced velocities: their change over the last interval in axes that turn with the line
    std::vector<double> du;
    const double dtu = tu1_ - tu0_;
    if (moving && dtu > 0.0) {
        du.resize(l.x.size());
        const Eigen::Matrix3d R = rotmat(Vec3d(dtu * wr));
        for (size_t i = 0; i < du.size(); i += 3) put(&du[i], get(&l.u1[i]) - R * get(&l.u0[i]));
    }
    std::vector<double> ui;
    double t_ui = -1.0;
    auto induced = [&](double t) {  // at the time t after the start of the step
        if (t == t_ui) return;
        t_ui = t;
        const double since = time + t - tu1_;
        const Eigen::Matrix3d R = rotmat(Vec3d(since * wr));
        const double f = du.empty() ? 0.0 : std::min(since / dtu, 1.0);
        ui.resize(l.x.size());
        for (size_t i = 0; i < ui.size(); i += 3) {
            Vec3d u = get(&l.u1[i]);
            if (f != 0.0) u += f * get(&du[i]);
            put(&ui[i], R * u);
        }
    };
    const Vec3d ua = v_air - va;
    const double c12 = 1.0 / (12.0 * l.dtau);
    // rates of the layers 1 .. K of an array with m values per layer (differences with respect to the age)
    auto transport = [&](const std::vector<double>& y, int nv, std::vector<double>& r) {
        const double* Y = y.data();
        for (int k = 1; k <= K; ++k) {
            double* q = r.data() + size_t(k) * nv;
            const double* c = Y + size_t(k) * nv;
            if (k == 1) {
                for (int i = 0; i < nv; ++i)
                    q[i] = -c12 * (-3.0 * c[i - nv] - 10.0 * c[i] + 18.0 * c[i + nv] - 6.0 * c[i + 2 * nv] +
                                   c[i + 3 * nv]);
            } else if (k == 2) {
                for (int i = 0; i < nv; ++i)
                    q[i] = -c12 * (c[i - 2 * nv] - 8.0 * c[i - nv] + 8.0 * c[i + nv] - c[i + 2 * nv]);
            } else if (k < K) {
                for (int i = 0; i < nv; ++i)
                    q[i] = -c12 * (-c[i - 3 * nv] + 6.0 * c[i - 2 * nv] - 18.0 * c[i - nv] + 10.0 * c[i] +
                                   3.0 * c[i + nv]);
            } else {
                for (int i = 0; i < nv; ++i)
                    q[i] = -c12 * (3.0 * c[i - 4 * nv] - 16.0 * c[i - 3 * nv] + 36.0 * c[i - 2 * nv] -
                                   48.0 * c[i - nv] + 25.0 * c[i]);
            }
        }
    };
    const double* G0 = l.g.data();
    auto first_layer = [&](double t, std::vector<double>& xs, std::vector<double>& gs) {
        const Path path(mr, t);
        for (int e = 0; e < ne; ++e) put(&xs[3 * size_t(e)], path(xe[e], ve[e]) + (t / h) * dx[e]);
        for (int j = 0; j < n; ++j) gs[j] = G0[j] + (t / h) * (G1[j] - G0[j]);
    };
    auto rates = [&](double t, const std::vector<double>& xs, const std::vector<double>& gs, std::vector<double>& rx,
                     std::vector<double>& rg) {
        transport(xs, nx, rx);
        transport(gs, n, rg);
        for (size_t i = size_t(nx); i < rx.size(); i += 3) {
            rx[i] += ua[0] - (wa[1] * xs[i + 2] - wa[2] * xs[i + 1]);
            rx[i + 1] += ua[1] - (wa[2] * xs[i] - wa[0] * xs[i + 2]);
            rx[i + 2] += ua[2] - (wa[0] * xs[i + 1] - wa[1] * xs[i]);
        }
        if (moving) {
            induced(t);
            for (size_t i = size_t(nx); i < rx.size(); ++i) rx[i] += ui[i];
        }
    };
    x = l.x;
    g = l.g;
    const int nsub = std::max(1, int(std::ceil(h / l.dtau - 1e-9)));
    const double hs = h / nsub;
    std::vector<double> kx[4], kg[4], xs(x.size()), gs(g.size());
    for (int i = 0; i < 4; ++i) {
        kx[i].assign(x.size(), 0.0);
        kg[i].assign(g.size(), 0.0);
    }
    for (int s = 0; s < nsub; ++s) {
        const double t = s * hs;
        first_layer(t, x, g);
        rates(t, x, g, kx[0], kg[0]);
        for (int i = 1; i < 4; ++i) {
            const double a = i < 3 ? 0.5 * hs : hs;
            for (size_t j = 0; j < x.size(); ++j) xs[j] = x[j] + a * kx[i - 1][j];
            for (size_t j = 0; j < g.size(); ++j) gs[j] = g[j] + a * kg[i - 1][j];
            first_layer(t + a, xs, gs);
            rates(t + a, xs, gs, kx[i], kg[i]);
        }
        for (size_t j = 0; j < x.size(); ++j)
            x[j] += hs / 6.0 * (kx[0][j] + 2.0 * (kx[1][j] + kx[2][j]) + kx[3][j]);
        for (size_t j = 0; j < g.size(); ++j)
            g[j] += hs / 6.0 * (kg[0][j] + 2.0 * (kg[1][j] + kg[2][j]) + kg[3][j]);
    }
    for (int e = 0; e < ne; ++e) put(&x[3 * size_t(e)], x1[e]);
    std::copy(G1.begin(), G1.end(), g.begin());
}

void WakeSystem::predict(double h, int threads) {
    const std::vector<Motion> mo = motions(p_);
    std::vector<std::vector<double>> x(lines.size()), g(lines.size());
    parallel_for(int(lines.size()), threads, [&](int il) {
        const WakeLine& l = lines[il];
        const Motion& m = mo[l.group];
        const Path path(relative(m), h);
        std::vector<Vec3d> xe, ve;
        edges(l, p_, xe, ve);
        for (int e = 0; e <= l.n; ++e) xe[e] = path(xe[e], Vec3d(ve[e] - va - wa.cross(xe[e])));
        std::vector<double> G1(l.n);
        for (int j = 0; j < l.n; ++j) G1[j] = l.g[j] + h * l.gdot[j];
        advance(l, m, h, xe, G1, x[il], g[il]);
    });
    // points and motions at the end of the step; a velocity that is not that of the common motion of the line stays
    std::vector<Motion> m1 = mo;
    for (int i = 0; i < groups_; ++i) {
        const Motion mr = relative(mo[i]);
        m1[i].x0 = Path(mr, h)(mr.x0, mr.v0);
    }
    std::vector<WakePoint> p = p_;
    for (const WakeLine& l : lines) {
        const Motion &a = mo[l.group], &c = m1[l.group];
        const Path path(relative(a), h);
        for (int i : l.pts) {
            const WakePoint& q = p_[i];
            p[i].x = path(q.x, Vec3d(q.v - va - wa.cross(q.x)));
            p[i].v = q.v - a.at(q.x) + c.at(p[i].x);
        }
    }
    influence(p, m1, x, g, false, threads);
}

void WakeSystem::accept(const std::vector<WakePoint>& p, const Eigen::VectorXd& G, double h, int threads) {
    const std::vector<Motion> mo = motions(p_);
    std::vector<std::vector<double>> x(lines.size()), g(lines.size()), G1(lines.size());
    parallel_for(int(lines.size()), threads, [&](int il) {
        const WakeLine& l = lines[il];
        std::vector<Vec3d> xe, ve;
        edges(l, p, xe, ve);
        for (int j : l.pts) G1[il].push_back(G[j]);
        advance(l, mo[l.group], h, xe, G1[il], x[il], g[il]);
    });
    double dt = 0.0;
    for (size_t il = 0; il < lines.size(); ++il) {
        WakeLine& l = lines[il];
        for (int j = 0; j < l.n; ++j) l.gdot[j] = (G1[il][j] - l.g[j]) / h;
        l.x.swap(x[il]);
        l.g.swap(g[il]);
        if (l.opt.free_geometry) dt = dt > 0.0 ? std::min(dt, l.dtau) : l.dtau;
    }
    p_ = p;
    time += h;
    if (dt > 0.0 && time - tu1_ >= dt * (1.0 - 1e-6)) {
        std::vector<std::vector<double>> u;
        node_velocities(motions(p_), false, threads, u);
        ++evaluations;
        for (size_t il = 0; il < lines.size(); ++il) {
            lines[il].u0.swap(lines[il].u1);
            lines[il].u1.swap(u[il]);
        }
        tu0_ = tu1_;
        tu1_ = time;
    }
}

}  // namespace rd
