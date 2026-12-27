/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * bearing_law.hpp - local force laws of a bearing or a damper in the plane normal to the shaft: squeeze film, radial
 * contact, linear law. The links of the lateral model and the springs of the multibody model use the same functions.
 *
 * d = (dy, dz) is the position of the journal relative to the housing and v its rate; the functions give the force
 * (fy, fz) on the journal, and the housing receives the opposite force. A law is a kind and a list of parameters p:
 *   FILM     [cy, cz, c, K0, ecap, ew, kc, cc, wd, wf, vreg]: pi film of a short bearing with open ends (no supply
 *            pressure, no fluid inertia), K0 = viscosity x radius x length^3 / clearance^3; the eccentricity ratio of
 *            the film is limited smoothly to ecap (width ew), and beyond the clearance c the bore acts as in CONTACT
 *   CONTACT  [cy, cz, c, kc, cc, wd, wf, mu, r_surface, spin_ratio, v_friction]: radial contact beyond the clearance
 *            c with the normal force kc a (1 + cc da/dt) of the penetration a, smoothed over wd (length) and wf
 *            (force); Coulomb friction mu with the surface speed spin_ratio x om x r_surface of the journal,
 *            regularized by tanh(v / v_friction)
 *   LINEAR   [kyy, kyz, kzy, kzz, cyy, cyz, czy, czz]: F = -(k d + c v)
 * (cy, cz) is the bore center relative to the housing point.
 *
 * The functions are templates over the scalar type, so that the multibody model obtains the derivatives of the forces
 * from dual numbers. The force of a film is not smooth at zero velocity: there the function returns zero force with
 * zero derivatives. The force of a contact is smooth, also at the center of the bore (see contact).
 */
#pragma once

#include <cmath>

#include "core/dual.hpp"

namespace rd {
namespace blaw {

const int kNpar = 16;
enum Kind { NONE = 0, FILM = 1, CONTACT = 2, LINEAR = 3 };

const double kPi = 3.141592653589793238463;

// square root of a sum of squares; zero, with zero derivatives, at zero
template <class T>
inline T root(const T& x) {
    using std::sqrt;
    return value(x) > 0.0 ? T(sqrt(x)) : T(0.0);
}

// angle of the film integrals: 2 atan(k tan(psi / 2)), continuous over the turns of psi
template <class T>
inline T film_angle(const T& psi, const T& k) {
    using std::atan;
    using std::tan;
    const double n = std::floor((value(psi) + kPi) / (2.0 * kPi));
    const T p = psi - 2.0 * kPi * n;
    return 2.0 * atan(k * tan(0.5 * p)) + 2.0 * kPi * n;
}

// force of a pi film of a short bearing on the journal; d and v relative to the bore center, K0 = mu R L^3 / c^3
template <class T>
void film(const T& dy, const T& dz, const T& vy, const T& vz, double c, double K0, double ecap, double ew,
          double vreg, T& fy, T& fz) {
    using std::atan2;
    using std::cos;
    using std::exp;
    using std::log1p;
    using std::pow;
    using std::sin;
    using std::sqrt;
    const T e = root(T(dy * dy + dz * dz));
    T r0 = T(1.0), r1 = T(0.0);
    if (e > 1e-12 * c) {
        r0 = dy / e;
        r1 = dz / e;
    }
    const T t0 = -r1, t1 = r0;
    const T Vr = vy * r0 + vz * r1, Vt = vy * t0 + vz * t1;
    if (value(Vr) == 0.0 && value(Vt) == 0.0) {
        fy = fz = T(0.0);
        return;
    }
    // eccentricity ratio limited smoothly to ecap
    const T eps = e / c, x = (eps - ecap) / ew;
    const T sp = x > 0.0 ? T(x + log1p(exp(-x))) : T(log1p(exp(x)));
    T epsf = eps - ew * sp;
    if (epsf < 0.0) epsf = T(0.0);
    const T al = atan2(Vt, Vr);
    const T k = sqrt((1.0 + epsf) / (1.0 - epsf));
    const T g1 = film_angle(T(al - 0.5 * kPi), k), g2 = film_angle(T(al + 0.5 * kPi), k);
    const T s = 1.0 - epsf * epsf;
    const T a20 = (0.5 * g2 + 0.25 * sin(2.0 * g2) + 2.0 * epsf * sin(g2) + epsf * epsf * g2) -
                  (0.5 * g1 + 0.25 * sin(2.0 * g1) + 2.0 * epsf * sin(g1) + epsf * epsf * g1);
    const T a11 = (0.5 * sin(g2) * sin(g2) - epsf * cos(g2)) - (0.5 * sin(g1) * sin(g1) - epsf * cos(g1));
    const T a02 = (0.5 * g2 - 0.25 * sin(2.0 * g2)) - (0.5 * g1 - 0.25 * sin(2.0 * g1));
    const T I20 = a20 * pow(s, -2.5), I11 = a11 * pow(s, -2.0), I02 = a02 * pow(s, -1.5);
    const T V2 = Vr * Vr + Vt * Vt;
    const T reg = vreg > 0.0 ? T(sqrt(V2 / (V2 + vreg * vreg))) : T(1.0);
    const T Fr = -K0 * reg * (Vr * I20 + Vt * I11), Ft = -K0 * reg * (Vr * I11 + Vt * I02);
    fy = Fr * r0 + Ft * t0;
    fz = Fr * r1 + Ft * t1;
}

// radial contact beyond the clearance c: normal force kc a (1 + cc da/dt) of the smoothed penetration a. The smoothing
// leaves a force of wf / 2 within the clearance, and its direction changes sign at the center of the bore. Within the
// distance wd of the center the normal force is therefore multiplied by s (3 - s^2) / 2, s = e / wd, which takes it to
// zero there with a continuous slope: a journal that starts at the center has a solution that Newton's method finds.
template <class T>
void contact(const T& dy, const T& dz, const T& vy, const T& vz, double c, double kc, double cc, double wd,
             double wf, T& fy, T& fz, T& fn) {
    const T e2 = dy * dy + dz * dz;
    const T e = root(e2);
    T r0, r1, near = T(0.0);  // direction of the eccentricity, times the factor s (3 - s^2) / 2 near the center
    const bool center = e < wd;
    if (center) {
        const T q = (1.5 - 0.5 * e2 / (wd * wd)) / wd;
        r0 = dy * q;
        r1 = dz * q;
        near = e * q;
    } else if (e < 1e-15) {
        fy = fz = fn = T(0.0);
        return;
    } else {
        r0 = dy / e;
        r1 = dz / e;
    }
    const T dl = e - c;
    const T sq = root(T(dl * dl + wd * wd));
    const T ds = 0.5 * (dl + sq);
    fn = kc * ds * (1.0 + cc * (vy * r0 + vz * r1));
    fn = 0.5 * (fn + root(T(fn * fn + wf * wf)));
    fy = -fn * r0;
    fz = -fn * r1;
    if (center) fn = fn * near;
}

// Force (fy, fz) of a law on the journal and the normal force fn of its contact; d and v relative to the housing
// point, om the reference speed of the surface speed of the friction. With ft, the friction force along the tangent
// (-ez, ey) / e of the eccentricity e (zero without friction): it acts at the surface of the journal.
template <class T>
void force(int kind, const double* p, const T& dy, const T& dz, const T& vy, const T& vz, const T& om, T& fy, T& fz,
           T& fn, T* ft = nullptr) {
    using std::tanh;
    if (ft) *ft = T(0.0);
    if (kind == FILM) {
        const T ey = dy - p[0], ez = dz - p[1];
        T ffy, ffz, cy, cz;
        film(ey, ez, vy, vz, p[2], p[3], p[4], p[5], p[10], ffy, ffz);
        contact(ey, ez, vy, vz, p[2], p[6], p[7], p[8], p[9], cy, cz, fn);
        fy = ffy + cy;
        fz = ffz + cz;
        return;
    }
    if (kind == CONTACT) {
        const T ey = dy - p[0], ez = dz - p[1];
        T cy, cz;
        contact(ey, ez, vy, vz, p[2], p[3], p[4], p[5], p[6], cy, cz, fn);
        if (p[7] != 0.0 && fn > 0.0) {
            const T e = root(T(ey * ey + ez * ez));
            const T t0 = -ez / e, t1 = ey / e;
            const T vt = vy * t0 + vz * t1 + p[9] * om * p[8];
            const T ff = -p[7] * fn * tanh(vt / p[10]);
            cy += ff * t0;
            cz += ff * t1;
            if (ft) *ft = ff;
        }
        fy = cy;
        fz = cz;
        return;
    }
    if (kind == LINEAR) {
        fy = -(p[0] * dy + p[1] * dz + p[4] * vy + p[5] * vz);
        fz = -(p[2] * dy + p[3] * dz + p[6] * vy + p[7] * vz);
        fn = T(0.0);
        return;
    }
    fy = fz = fn = T(0.0);
}

}  // namespace blaw
}  // namespace rd
