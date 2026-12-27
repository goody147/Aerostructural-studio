/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * aero.hpp - aerodynamic lifting line on beam elements and momentum inflow of rotors and propellers.
 *
 * Airfoil tables (C81 format, aero.cpp): cl, cd and cm against the angle of attack and the Mach number, each
 * coefficient on its own grid. The lookup is linear in the Mach number (|M|, held at the ends of the table) and then
 * linear in the angle of attack (degrees, wrapped to [-180, 180), held at the ends), with the arithmetic of
 * numpy.interp.
 *
 * Aerodynamic points. A point lies on the reference line of a beam element at xi (-1 left node, 1 right node) and has
 * an integration weight w (length), a chord c, a twist tau about the section axis b1 (plus the collective pitch of the
 * rotor, the output of a governor if one is given), an offset d of the aerodynamic center along the chord and an
 * airfoil table. Its kinematics come from the values at the element center (u, the
 * rotation R, the strains gamma and curvatures kappa from S [F; M], the velocities V and Omega from Minv [P; H]):
 *     s = xi dL / 2,  x = rc + u + s R (e1 + gamma),  R_p = R exp(s kappa) Rx(tau),
 *     omega = R Omega,  v = R V + omega x (x - rc - u).
 * The columns of R_p are b1 (span), b2 (chord, toward the leading edge) and b3 (normal; positive lift points along
 * b3 at zero angle of attack). The aerodynamic center x_ac = x + d b2 moves with v_ac = v + omega x (d b2). With the
 * air velocity U = v_air + v_i - v_ac relative to the section (v_air far field, v_i induced) and its components
 * u2 = b2.U, u3 = b3.U in the section plane,
 *     W = sqrt(u2^2 + u3^2),  alpha = atan2(u3, -u2),  M = W / a,  q = rho W^2 / 2,
 *     f = q c [cl (u3 b2 - u2 b3) + cd (u2 b2 + u3 b3)] / W,   m = q c^2 cm b1 + (d b2) x f,
 * force and moment per unit length (m about x).
 *
 * Unsteady airloads (Rotor::unsteady, the airloads of thin-airfoil theory for a moving section without a lag of the
 * circulation). The circulation is set by the flow at the 3/4 chord, and the circulatory
 * loads act at the aerodynamic center with the direction of the flow there: alpha, M and q of the coefficients are
 * those of the air velocity relative to the 3/4 chord, half a chord aft of the aerodynamic center
 * (x_ac - (c/2) b2), whereas lift and drag are normal to and along the air velocity relative to x_ac,
 *     f = q c [cl (u3 b2 - u2 b3) + cd (u2 b2 + u3 b3)] / sqrt(u2^2 + u3^2)   (q of the 3/4 chord, u3 of x_ac;
 * u2 is the same at both points). The noncirculatory lift and moment (b = c/2, a0 = Rotor::lift_slope)
 *     L_nc = (a0 / 2) rho b^2 dw/dt,   M_nc = -(b / 2) L_nc - (a0 / 4) rho b^3 Uc W1 - (a0 / 16) rho b^4 X1
 * are added along b3 at x_ac and about b1 (M_nc about the aerodynamic center, positive nose-up). w = U_mid.b3 is the
 * normal speed of the air relative to the mid-chord (x_ac - (c/4) b2) without the induced velocity, dw/dt its rate
 * in the axes of the section, Uc = -u2 the chordwise speed of the air, W1 = Omega.b1 and X1 = dOmega/dt.b1 the pitch
 * rate and acceleration. In the body axes of the element middle, with the rates Vd, Omd = Minv [Pd; Hd] and the arm
 * r_mid of the mid-chord,
 *     dw/dt = -(Omega_rel x v_air + Vd + Omd x r_mid).b3,   Omega_rel = Omega - R^T w_a,
 * the air velocity being constant in the a frame (w_a its angular velocity); the rates of the strains and of the
 * pitch from a governor are not included.
 *
 * In a pitch rate the moments of the circulation about x_ac, M_c = q c^2 cm - (a0 / 4) rho b^3 Uc W1, do the work
 * M_c W1 per unit time, whereas the airloads of a steady plane flow without drag do none. The force
 *     f_w = M_c W1 (u2 b2 + u3 b3) / (u2^2 + u3^2)   (u3 of x_ac)
 * along the air velocity relative to x_ac, whose work cancels that of M_c, is therefore added with the
 * noncirculatory loads. The resultant of the loads without drag is then normal to the air velocity at the center of
 * pressure, the result of thin-airfoil theory for a section with camber at a steady pitch rate, and the chordwise
 * force of a flat plate is the leading-edge suction 2 pi rho b w_mid^2 of that theory (without f_w it is
 * 2 pi rho b w1 w3 with the normal air speeds w1 and w3 at the 1/4 and 3/4 chord, smaller by
 * (pi / 2) rho b^3 W1^2).
 *
 * For a flat plate in a uniform stream (a0 = 2 pi) these are Theodorsen's loads with C(k) = 1. A rigid blade in
 * steady rotation about an axis normal to its span has dw/dt = W1 = X1 = 0 and the same loads as without the
 * unsteady terms. The inflow equations of the momentum models use the loads f of the coefficients only; the
 * Peters-He wake is forced by the total loads.
 *
 * Lift-curve slope from the tables (Rotor::slope_table). The slope a0 of the noncirculatory loads of a point is then
 * the secant of the lift coefficient of its table between the angles of attack slope_lo and slope_hi at the Mach
 * number M of the section,
 *     a0 = [cl(slope_hi, M) - cl(slope_lo, M)] / (slope_hi - slope_lo),
 * in place of the number lift_slope.
 *
 * Drag of the flow along the span (Rotor::span_drag). The loads above are those of the flow in the plane of the
 * section. The friction on a section in a flow with the component u1 = b1.U_ac along the span (U_ac: air velocity
 * relative to the aerodynamic center) acts along the air velocity in the plane of the planform, of speed
 * Vp = sqrt(u1^2 + u2^2). With cd0 = cd(0, Vp / a), the drag coefficient of the table at zero angle of attack,
 *     f_s = (rho c / 2) cd0 [Vp (u1 b1 + u2 b2) - |u2| u2 b2]
 * is added at x_ac: the friction along that velocity less its chordwise part without flow along the span, which
 * the drag of the section contains. f_s is zero without flow along the span and (rho c / 2) cd0 |u1| u1 b1 in a
 * flow along the span alone. f_s belongs to the loads of the coefficients.
 *
 * Dynamic stall (Rotor::stall; the ONERA model of Petot and the model of Snel, as states of each point). Both start
 * from attached-flow coefficients C_lin, least-squares fits to each Mach column of the table over the angles
 * [fit_lo, fit_hi] (Rotor::fits: p0 + p1 sin(alpha) for lift and moment, p0 + p1 sin(alpha) + p2 sin^2(alpha) for
 * drag, interpolated in the Mach number as the table), and from the stall deviations dC = C_lin - C_table (lift
 * lost in stall: dC_l > 0). With the speed W, the chord c and b = c / 2:
 *   onera  Petot's equations (La Recherche Aerospatiale, 1989): unknowns c_k, lambda_k, mu_k for lift, drag and
 *          moment, c_k = dC_k at the end of the step and
 *              b dlambda_k/dt - W mu_k = 0,
 *              b dmu_k/dt + W (eta mu_k + w^2 (lambda_k + c_k)) + w^2 e b dc_k/dt = 0,
 *          w = w0 + w1 c_l^2, eta = eta0 + eta1 c_l^2, e = e0 + e1 c_l^2 (Rotor::onera, one set per coefficient),
 *          that is lambda'' + eta lambda' + w^2 lambda = -w^2 (dC + e dC') in the time s = W t / b. The section
 *          coefficients are C_lin + lambda_k; in a steady state lambda_k = -dC_k and they are the table values.
 *   snel   Snel's model with the modifications of Adema et al. (Wind Energy Science 5, 2020): unknowns a, c, c1, c2,
 *          d2, a = alpha and c = dC_l at the end of the step, tau = c / (2 W) and ad = da/dt:
 *              tau dc1/dt + f10 c1 = tau dc/dt,   f10 = (1 + C1 c) / (8 (1 + k tau |ad|)), k = 60 for ad c <= 0, 80,
 *              tau dc2/dt = d2,
 *              tau dd2/dt + f21 d2 + f20 c2 = 0.01 ks (-0.04 c + C2 tau dc/dt),
 *              f20 = ks^2 (1 + 3 c2^2) (1 + 280^2 tau^2 ad^2),
 *              f21 = 60 ks (-0.01 (c - 0.5) + 2 c2^2) for ad > 0; for ad <= 0 the same with 14 c2^2 if
 *                    alpha >= alpha_c, else 2 ks.
 *          The lift coefficient is C_l + c1 + c2; drag and moment are the table values.
 * The state equations hold at the generalized-alpha point; they are multiplied by b (ONERA) or by 2 W (Snel), which
 * makes them finite for a section at rest. With a varying speed both models are integrated in the time s.
 *
 * The loads are lumped to the element nodes. With the conjugate node loads (Rotor::conjugate_loads, the default) each
 * node receives half the force, w f / 2, and half the moment about the element middle, w (m + (x - rc - u) x f) / 2.
 * The velocities v and omega above are those of the rigid motion of the element middle and do not contain the rates
 * of the strains. The conjugate loads do the same work on this rigid motion as the point loads and none on the
 * deformation (the middle moves with the mean of the node displacements and, to first order in the relative rotation
 * of the nodes, turns with the mean of their rotations).
 * With conjugate_loads false the loads are lumped with the shape functions (1 -/+ xi) / 2 instead, which preserves the
 * resultant force. The lumped moment about a point equals that of the point load when x is the interpolated node
 * position (1 - xi) / 2 x_l + (1 + xi) / 2 x_r, and differs from it by (x - x_interp) x f otherwise. The resultant
 * force and moment on the element are those of the conjugate loads. The two sets differ by loads in equilibrium on
 * the element, the forces -/+ xi w f / 2 and the moments -/+ xi w m / 2 - (x - rc - u) x w f / 2 at the left and right
 * node, which do work only when the element deforms. With the shape functions, a load that opposes the velocity of
 * the point can do positive work on a motion in which the element shears, and the modes in which single elements
 * shear (frequencies set by the element length) can then have eigenvalues with positive real parts in a MODES
 * analysis and grow in a time analysis with little numerical damping.
 *
 * Rotor. NB blades with npb points each (blade-major order; point j of every blade belongs to annulus j). The thrust
 * axis a and the center c turn and move with a hub node (or are fixed in the a frame). For a point, r is the distance
 * of x_ac from the axis, e_r the radial direction and e_rot = s (a x e_r) the direction of rotation (s = +1 for a
 * rotor turning right-handed about a). Moment of the loads about the center, thrust and absorbed torque per unit
 * length: m_c = (x - c) x f + m, dT = f.a, dQ = -s m_c.a.
 * V = -a.(v_air - v_ac) is the axial speed of the air through the disc relative to the section and
 * Vt = e_rot.(v_ac - v_air) the speed of the section in the direction of rotation relative to the air (Omega r for a
 * rigid rotor in axial flow), both without induced velocity. Inflow models:
 *   none     v_i = 0
 *   uniform  v_i = -vi a, one unknown:  T - 2 rho pi R^2 vi |V + vi| = 0 (axial momentum; the momentum term of each
 *            point has the share w / sum w)
 *   annulus  v_i = -va_j a + vt_j e_rot, two unknowns per annulus (Glauert annulus momentum with the Prandtl factor):
 *              sum dT - 4 pi r rho F g(va) = 0,   g = va |V + va|, for V > 0 and va < -V/2: -V^2/4 - (va + V/2)^2
 *              sum dQ - 4 pi r^2 rho |V + va| vt F = 0    (vt = 0 without swirl)
 *              F = (2/pi) acos(exp(-NB (R - r) / (2 r |sin phi|))) [x the root factor], phi = atan2(V + va, Vt - vt)
 *            each blade with 1/NB of the momentum terms, so that the balance holds for the mean over the blades.
 *   At a section without air speed (at rest in still air, or in air that turns with it) the equations of both models
 *   have neither a value nor a derivative. They give way to vi = 0, va = 0 and vt = 0.
 * The momentum relations are algebraic equations evaluated at the end of a time step, like the joint constraints;
 * the loads enter the node balance at the generalized-alpha point. The load factor scales the aerodynamic loads in
 * both.
 *   peters_he  finite-state wake of Peters and He (Journal of the American Helicopter Society 34 (4), 1989):
 *            v_i = -v a with v(r, psi) = sum_k a_k phi_k(r / R) h_k(psi), states a_k [m/s] obeying first-order
 *            equations at the generalized-alpha point (PetersHeWake below)
 *   wake     velocities induced by the vortex wakes of the blades and of all other rotors and wings with this model
 *            (wake.hpp): four unknowns per point, the three components of v_i in the axes of the a frame and the
 *            circulation G, with G = W c cl / 2 at the end of a time step (the load factor scales cl as the loads)
 *
 * Wing (Rotor::wing). The lifting line of a wing, a tail surface or a body is a rotor of one blade without hub node,
 * with the inflow model none or wake. Without the wake the loads of its points are those of the sections in the
 * far-field air velocity (strip theory with the airfoil tables, with the unsteady airloads and the dynamic stall
 * models as options). The center c is the reference point of the resultant moment; the axis, the radius of a point
 * and the direction of rotation have no meaning and are not evaluated.
 */
#pragma once

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include <Eigen/Core>

#include "core/dual.hpp"
#include "core/rotation.hpp"
#include "elem/geb_beam.hpp"
#include "elem/wake.hpp"

namespace rd {

// C81 table: c[k][i * nm + j] = coefficient k (0 cl, 1 cd, 2 cm) at the angle alpha[k][i] [deg] and Mach mach[k][j]
struct AirfoilTable {
    std::string name;
    std::vector<double> mach[3], alpha[3], c[3];
};

// read a C81 file: the free format of MBDyn (first line "# FREE FORMAT", then the title, a semicolon and NML NAL NMD
// NAD NMM NAM, then the Mach row and the angle rows of cl, cd and cm, whitespace separated) or the fixed format
// (title in columns 1-30, the six counts in I2 fields, values in fields of 7 columns, 9 per line after a 7-column
// first field, continuation lines). Throws std::runtime_error with the file name.
AirfoilTable read_c81(const std::string& path);
// entries (1 - w) a + w b of two tables on the same grids (throws if the grids differ)
AirfoilTable blend_tables(const AirfoilTable& a, const AirfoilTable& b, double w);
// table of the thickness ratio tc from a family of tables at the ascending thickness ratios tcs: every entry linear in
// tc between the two neighbouring tables, the end tables outside the range
AirfoilTable family_table(const std::vector<AirfoilTable>& tabs, const std::vector<double>& tcs, double tc);

inline void set_value(double& x, double v) { x = v; }
template <int N> inline void set_value(Dual<N>& x, double v) { x.v = v; }
// a / b with the value of the division of doubles (Dual / double multiplies by 1 / b), so that the residual has the
// same value with and without derivatives
inline double quot(double a, double b) { return a / b; }
template <int N> inline Dual<N> quot(Dual<N> a, double b) {
    a.v /= b;
    const double ib = 1.0 / b;
    for (int i = 0; i < N; ++i) a.d[i] *= ib;
    return a;
}

// coefficient k at the angle of attack alpha [rad] and the Mach number
template <class T>
T airfoil_coef(const AirfoilTable& A, int k, const T& alpha, const T& mach) {
    const std::vector<double>& M = A.mach[k];
    const std::vector<double>& al = A.alpha[k];
    const std::vector<double>& c = A.c[k];
    const int nm = int(M.size()), na = int(al.size());
    using std::abs;
    T m = abs(mach);
    if (value(m) < M[0]) m = T(M[0]);
    if (value(m) > M[nm - 1]) m = T(M[nm - 1]);
    int j = 0;
    T w = T(0.0);
    if (nm > 1) {
        j = int(std::upper_bound(M.begin(), M.end(), value(m)) - M.begin()) - 1;
        j = std::min(std::max(j, 0), nm - 2);
        w = quot(m - M[j], M[j + 1] - M[j]);
    }
    auto col = [&](int i) -> T {
        if (nm == 1) return T(c[i]);
        return (1.0 - w) * c[i * nm + j] + w * c[i * nm + j + 1];
    };
    // degrees wrapped to [-180, 180) as (x + 180) % 360 - 180 with the remainder of Python (sign of the divisor)
    T ad = alpha * (180.0 / kPi) + 180.0;
    double rv = std::fmod(value(ad), 360.0);
    if (rv != 0.0 && rv < 0.0) rv += 360.0;
    set_value(ad, rv - 180.0);
    const double x = value(ad);
    if (!(x >= al[0])) return col(0);
    if (x >= al[na - 1]) return col(na - 1);
    const int i = int(std::upper_bound(al.begin(), al.end(), x) - al.begin()) - 1;
    if (al[i] == x) return col(i);
    const T slope = quot(col(i + 1) - col(i), al[i + 1] - al[i]);
    return slope * (ad - al[i]) + col(i);
}

// lift-curve slope per radian of table A at the Mach number: the secant of the lift coefficient between the angles
// lo and hi [rad]
template <class T>
T table_lift_slope(const AirfoilTable& A, double lo, double hi, const T& mach) {
    return quot(airfoil_coef(A, 0, T(hi), mach) - airfoil_coef(A, 0, T(lo), mach), hi - lo);
}

// dynamic stall: attached-flow fits p[k][i][j] of coefficient k (0 cl, 1 cd, 2 cm), term i (1, sin alpha,
// sin^2 alpha) at the Mach number A.mach[k][j]
struct StallFit {
    std::vector<double> p[3][3];
};

// fit the attached-flow coefficients of table A over the angles [lo, hi] (radians): least squares on 201 equally
// spaced angles of each Mach column
void stall_fit(const AirfoilTable& A, double lo, double hi, StallFit& F);

// attached-flow coefficient k at alpha [rad] and the Mach number (Mach interpolation as airfoil_coef)
template <class T>
T stall_linear(const AirfoilTable& A, const StallFit& F, int k, const T& alpha, const T& mach) {
    const std::vector<double>& M = A.mach[k];
    const int nm = int(M.size());
    using std::abs;
    using std::sin;
    T m = abs(mach);
    if (value(m) < M[0]) m = T(M[0]);
    if (value(m) > M[nm - 1]) m = T(M[nm - 1]);
    int j = 0;
    T w = T(0.0);
    if (nm > 1) {
        j = int(std::upper_bound(M.begin(), M.end(), value(m)) - M.begin()) - 1;
        j = std::min(std::max(j, 0), nm - 2);
        w = quot(m - M[j], M[j + 1] - M[j]);
    }
    auto coef = [&](int i) -> T {
        if (nm == 1) return T(F.p[k][i][0]);
        return (1.0 - w) * F.p[k][i][j] + w * F.p[k][i][j + 1];
    };
    const T s = sin(alpha);
    T v = coef(0) + coef(1) * s;
    if (k == 1) v = v + coef(2) * (s * s);
    return v;
}

struct AeroPoint {
    int elem = -1;             // beam element
    double xi = 0.0;           // position on the element, -1 (left node) to 1 (right node)
    double weight = 0.0;       // integration weight [m]
    double chord = 0.0;
    double twist = 0.0;        // [rad] about b1, collective pitch included
    double ac = 0.0;           // offset of the aerodynamic center along b2 [m]
    int table = -1;            // airfoil table of the rotor
    int blade = 0, station = 0;
};

enum InflowType { INFLOW_NONE = 0, INFLOW_UNIFORM = 1, INFLOW_ANNULUS = 2, INFLOW_PETERS_HE = 3, INFLOW_WAKE = 4 };
enum StallModel { STALL_NONE = 0, STALL_ONERA = 1, STALL_SNEL = 2 };

/*
 * Peters-He finite-state wake. The states are ncos cosine states (m, n), m = 0..nmode, n = m + 1, m + 3, ... up to
 * nmode + 1, then nsin sine states, one for each cosine state with m > 0 (sine state s belongs to cosine state
 * s + off, off = number of states with m = 0). With the azimuth psi of a point (from the reference direction of the
 * rotor, increasing in the direction of rotation) the basis of state k is h_k = phi_k(r / R) cos(m psi) for cosine
 * states (phi_k for m = 0) and phi_k(r / R) sin(m psi) for sine states; phi^m_n is the normalized radial function
 *     phi^m_n(x) = ((2n + 1) H^m_n)^(1/2) sum_{q = m, m + 2, .., n - 1} x^q (-1)^((q - m)/2) (n + q)!! /
 *                  ((q - m)!! (q + m)!! (n - q - 1)!!),   H^m_n = (n + m - 1)!! (n - m - 1)!! / ((n + m)!! (n - m)!!).
 * The state equations in dimensional form (the rotor speed cancels from the nondimensional equations of the
 * publication, so they hold for a varying or zero rotor speed):
 *     R M_k (da_k/dt + Omega_f (K a)_k) + 2 (L^-1 V a)_k = tau_k,
 *     tau_k = sum over the points of lam w dT h_k / (c_k rho R^2),
 * (with Rotor::wake_normal the normal force dN of the section, f.b3 with the sign of b3.a, takes the place of dT:
 * the loading of rotor codes written for small pitch angles, which exceeds the thrust loading of a propeller at high
 * pitch)
 * M_k = (4 / pi) H^m_n, c_k = 2 pi (m = 0) or pi, V = diag(Vm, Vbar, .., Vbar) with the mass-flow parameters
 *     Vm = (Vip^2 + Vz^2)^(1/2),  Vbar = (Vip^2 + Vz (Vz + vm)) / Vm,  Vz = V + vm,  vm = 3^(1/2) a_0,
 * V the axial and Vip the in-plane speed of the air relative to the rotor center (the far-field air velocity minus
 * the velocity of the a frame at the center; translation of the hub relative to the a frame is not included). L is
 * the influence matrix of the skew angle chi = atan(Vip / |Vz|), formed in the azimuth frame of the rotor with the
 * complex skew parameter zeta = tan(chi / 2) e^(i beta) = (Vx + i Vy) / (Vm + |Vz|), (Vx, Vy) the in-plane air
 * velocity in the azimuth frame, beta its azimuth: between the harmonics r (rows) and m (columns), r, m > 0,
 *     Gamma [X^|m - r| Rot((r - m) beta) + (-1)^min(r, m) X^(m + r) Ref((r + m) beta)],   X = |zeta|,
 * Rot the rotation and Ref the reflection [cos, sin; sin, -cos], whose entries are the real and imaginary parts of
 * powers of zeta; Gamma X^m [cos m beta, sin m beta] for r = 0 and 2 Gamma X^r [cos r beta; sin r beta] for m = 0.
 * With beta = 0 these are the cosine and sine matrices of the publication (wake skewed toward psi = 0).
 * The equations hold in a non-rotating azimuth frame. When the a frame turns about the rotor axis (a rotor analysed
 * in a frame turning with it), the reference direction turns at Omega_f = sense (w_a . a), and the term Omega_f K a,
 * (K a)_cos = -m a_sin and (K a)_sin = m a_cos for each harmonic m > 0, restores the rates of the non-rotating
 * states. The turning of the reference direction by the motion of the rotor axis itself is not included.
 */
struct PetersHeWake {
    int nmode = -1;                        // highest power of r
    int ncos = 0, nsin = 0, ntot = 0, off = 0;
    std::vector<int> m, n;                 // harmonic and radial index of each cosine state
    std::vector<double> mass;              // M_k of each cosine state
    std::vector<double> gamma;             // Gamma (ncos x ncos, row-major): row (r, j), column (m, n)
    std::vector<std::vector<double>> phi;  // coefficients of x^q, q = 0..n - 1, of each cosine state
    int harmonic(int k) const { return k < ncos ? m[k] : m[k - ncos + off]; }
    int cosine(int k) const { return k < ncos ? k : k - ncos + off; }  // cosine state of the same (m, n)
};

// set up the wake of highest power nmode (0..12); throws std::runtime_error
void peters_he_init(PetersHeWake& w, int nmode);

// basis h_k(r / R, psi) of all states (ntot values)
template <class T>
void peters_he_basis(const PetersHeWake& w, const T& x, const T& psi, T* h) {
    using std::cos;
    using std::sin;
    for (int k = 0; k < w.ncos; ++k) {
        const std::vector<double>& c = w.phi[k];
        T p = T(c.back());
        for (int q = int(c.size()) - 2; q >= 0; --q) p = p * x + c[q];
        h[k] = w.m[k] == 0 ? p : p * cos(double(w.m[k]) * psi);
        if (w.m[k] > 0) h[w.ncos + k - w.off] = p * sin(double(w.m[k]) * psi);
    }
}

// influence matrix L (ntot x ntot, row-major) at the skew parameter zeta = zx + i zy
template <class T>
void peters_he_L(const PetersHeWake& w, const T& zx, const T& zy, T* L) {
    const int nt = w.ntot, mx = 2 * w.nmode;
    std::vector<T> re(mx + 1), im(mx + 1);  // powers of zeta
    re[0] = T(1.0);
    im[0] = T(0.0);
    for (int k = 1; k <= mx; ++k) {
        re[k] = re[k - 1] * zx - im[k - 1] * zy;
        im[k] = re[k - 1] * zy + im[k - 1] * zx;
    }
    for (int i = 0; i < nt * nt; ++i) L[i] = T(0.0);
    for (int i = 0; i < w.ncos; ++i) {
        const int r = w.m[i], is = r > 0 ? w.ncos + i - w.off : -1;
        for (int k = 0; k < w.ncos; ++k) {
            const double g = w.gamma[i * w.ncos + k];
            if (g == 0.0) continue;
            const int m = w.m[k], ks = m > 0 ? w.ncos + k - w.off : -1;
            if (r == 0 && m == 0) {
                L[i * nt + k] = T(g);
            } else if (r == 0) {
                L[i * nt + k] = g * re[m];
                L[i * nt + ks] = g * im[m];
            } else if (m == 0) {
                L[i * nt + k] = (2.0 * g) * re[r];
                L[is * nt + k] = (2.0 * g) * im[r];
            } else {
                const int d = r >= m ? r - m : m - r, s = r + m;
                const double sg = (std::min(r, m) % 2 == 0) ? 1.0 : -1.0, si = r >= m ? 1.0 : -1.0;
                L[i * nt + k] = g * (re[d] + sg * re[s]);
                L[i * nt + ks] = g * (-si * im[d] + sg * im[s]);
                L[is * nt + k] = g * (si * im[d] + sg * im[s]);
                L[is * nt + ks] = g * (re[d] - sg * re[s]);
            }
        }
    }
}

struct Rotor {
    int hub = -1;                                     // node of the rotor axis (-1: fixed in the a frame)
    Eigen::Vector3d a0 = Eigen::Vector3d::UnitX();    // unit thrust axis (initial global axes, turning with the hub)
    Eigen::Vector3d c0 = Eigen::Vector3d::Zero();     // center: offset from the hub node (initial global axes) or,
                                                      // without hub node, the point in the a frame
    double sense = 1.0;                               // +1 right-handed rotation about a0, -1 left-handed
    bool wing = false;                                // lifting line of a wing (header comment)
    int NB = 0, npb = 0;
    double R = 0.0, r_root = 0.0;                     // tip and root radius (loss factors, uniform disc area)
    double rho = 1.225, a_sound = 340.0;
    Eigen::Vector3d v_air = Eigen::Vector3d::Zero();  // far-field air velocity, a-frame axes
    int inflow = INFLOW_NONE;
    bool tip_loss = true, hub_loss = false, swirl = true;
    bool conjugate_loads = true;                      // node loads conjugate to the rigid motion of the element;
                                                      // false: the shape functions (header comment)
    std::vector<AirfoilTable> tables;
    std::vector<AeroPoint> points;                    // NB * npb, blade-major
    double wsum = 0.0;                                // sum of the weights of all points
    int dof = -1;                                     // first inflow unknown
    // collective pitch from a governor: its output state (Model::number), with the output limits of the governor
    int pitch_gov = -1, pitch_dof = -1;
    bool pitch_clip = false;
    double pitch_lo = 0.0, pitch_hi = 0.0;
    // Peters-He wake: highest power of r (input), azimuth reference direction (a frame; zero: set by add_rotor to
    // the in-plane direction of the far-field air velocity relative to the a frame, or without one to the coordinate
    // axis least aligned with a0) and the wake data (add_rotor)
    int ph_order = -1;
    Eigen::Vector3d e_ref = Eigen::Vector3d::Zero();
    PetersHeWake wake;
    bool wake_normal = false;                         // wake forced by the section normal force (header comment)
    // vortex wake: options, first point of the rotor in the wake system of the model (Model::number) and, for a wing,
    // the nodes at the start and the end of its chain of beams (-1: unknown; wings whose chains join end to start
    // form one lifting line)
    WakeOptions vortex;
    int wake_point = -1;
    int line_first = -1, line_last = -1;
    std::string name;                                 // in messages and in the output of the wakes
    bool off = false;                                 // the airloads are left out (Model::leave_out_airloads)
    bool has_wake() const { return inflow == INFLOW_WAKE && !off; }
    // unsteady airloads: circulatory loads at the 3/4 chord and the noncirculatory loads with the lift-curve slope
    // lift_slope (header comment)
    bool unsteady = false;
    double lift_slope = 2.0 * kPi;
    // slope from the tables (header comment): the secant of the lift coefficient between the angles slope_lo and
    // slope_hi [rad] at the Mach number of the section, in place of lift_slope
    bool slope_table = false;
    double slope_lo = -2.0 * kPi / 180.0, slope_hi = 2.0 * kPi / 180.0;
    bool span_drag = false;                           // drag of the flow along the span (header comment)
    // dynamic stall (header comment): model, fit range of the attached-flow coefficients [rad], ONERA coefficients
    // {w0, w1, eta0, eta1, e0, e1} of lift, drag and moment, Snel constants C1, C2, the Strouhal number ks and the
    // angle alpha_c [rad]; fits of each table (add_rotor) and the first stall unknown
    int stall = STALL_NONE;
    double fit_lo = -8.0 * kPi / 180.0, fit_hi = 8.0 * kPi / 180.0;
    double onera[3][6] = {{0.2, 0.2, 0.3, 0.2, 0.0, -0.05},
                          {0.2, 0.2, 0.25, 0.0, 0.0, -0.015},
                          {0.2, 0.2, 0.25, 0.1, 0.0, 0.01}};
    double snel_c1 = 0.2, snel_c2 = 1.0, snel_ks = 0.2, snel_alpha_c = 12.0 * kPi / 180.0;
    std::vector<StallFit> fits;
    int sdof = -1;
    // stall unknowns per point (ONERA c_l, c_d, c_m, lambda_l, mu_l, lambda_d, mu_d, lambda_m, mu_m; Snel a, c, c1,
    // c2, d2) and the first one of point k
    int nstall() const { return stall == STALL_ONERA ? 9 : stall == STALL_SNEL ? 5 : 0; }
    int stall_dof(int k) const { return sdof + k * nstall(); }
    int ninflow() const {
        return inflow == INFLOW_UNIFORM ? 1 : inflow == INFLOW_ANNULUS ? 2 * npb
                                              : inflow == INFLOW_PETERS_HE ? wake.ntot
                                              : inflow == INFLOW_WAKE ? 4 * int(points.size()) : 0;
    }
    // index of the first inflow unknown of point k (-1: none, and for the Peters-He wake, whose states belong to the
    // rotor)
    int inflow_dof(int k) const {
        if (inflow == INFLOW_UNIFORM) return dof;
        if (inflow == INFLOW_ANNULUS) return dof + 2 * points[k].station;
        if (inflow == INFLOW_WAKE) return dof + 4 * k;  // three velocities and the circulation
        return -1;
    }
};

// Prandtl tip (and root) factor
template <class T>
T prandtl(const Rotor& rt, const T& r, const T& phi) {
    using std::abs;
    using std::acos;
    using std::exp;
    using std::sin;
    const T s = abs(sin(phi));
    T F = T(1.0);
    if (value(s) < 1e-300 || value(r) <= 0.0) return F;
    if (rt.tip_loss) {
        const T e = exp(-(0.5 * rt.NB * (rt.R - r) / (r * s)));
        F = value(e) < 1.0 ? F * (2.0 / kPi * acos(e)) : T(0.0);
    }
    if (rt.hub_loss) {
        const T e = exp(-(0.5 * rt.NB * (r - rt.r_root) / (r * s)));
        F = value(e) < 1.0 ? F * (2.0 / kPi * acos(e)) : T(0.0);
    }
    return value(F) > 1e-9 ? F : T(1e-9);
}

template <class T>
struct AeroEval {
    V3<T> f, m, mc;               // force and moment per unit length (a-frame axes; m about the reference point x,
                                  // mc about the rotor center)
    V3<T> x_ac, v_ac;             // aerodynamic center and its velocity
    V3<T> v, om;                  // velocity of the reference point x and angular velocity of the section
    V3<T> arm;                    // reference point x relative to the element middle
    T dT, dQ, V, Vt, r;           // thrust, absorbed torque per length; axial and in-plane speeds; radius
    T dN;                         // force per length along b3, with the sign of b3.a (Rotor::wake_normal)
    T alpha, mach, W, cl, cd, cm;
    T psi, lam;                   // Peters-He wake: azimuth and induced velocity (along -a)
    std::vector<T> h;             // Peters-He wake: basis of the states at the point
    T Lnc, Mnc, wdot, W1, X1;     // unsteady airloads: noncirculatory lift and moment, normal acceleration of the
                                  // air relative to the mid-chord, pitch rate and acceleration (zero otherwise)
    T cls, cds, cms;              // dynamic stall: table coefficients (cl, cd, cm hold the coefficients of the loads)
    T dcl, dcd, dcm;              // dynamic stall: deviations C_lin - C_table (zero for a section at rest)
    T Ws;                         // dynamic stall: speed (W^2 + (1e-9 a)^2)^(1/2), regular for a section at rest
};

// dynamic stall: table coefficients and deviations of point p at o.alpha, o.mach (o.cl, o.cd, o.cm hold the table
// values on entry); with the stall unknowns zs of the point, the coefficients of the loads replace o.cl, o.cd, o.cm
template <class T>
void stall_coefficients(const Rotor& rt, const AeroPoint& p, AeroEval<T>& o, const T* zs) {
    const AirfoilTable& A = rt.tables[p.table];
    const StallFit& F = rt.fits[p.table];
    o.cls = o.cl;
    o.cds = o.cd;
    o.cms = o.cm;
    const T ll = stall_linear(A, F, 0, o.alpha, o.mach);
    o.dcl = ll - o.cls;
    if (rt.stall == STALL_ONERA) {
        const T ld = stall_linear(A, F, 1, o.alpha, o.mach), lm = stall_linear(A, F, 2, o.alpha, o.mach);
        o.dcd = ld - o.cds;
        o.dcm = lm - o.cms;
        if (zs) {
            o.cl = ll + zs[3];
            o.cd = ld + zs[5];
            o.cm = lm + zs[7];
        }
    } else {
        o.dcd = o.dcm = T(0.0);
        if (zs) o.cl = o.cls + zs[2] + zs[3];
    }
}

// collective pitch of the rotor from the governor output state y (zero without governor)
template <class T>
T rotor_pitch(const Rotor& rt, const T& y) {
    if (rt.pitch_gov < 0) return T(0.0);
    if (rt.pitch_clip) {
        if (value(y) < rt.pitch_lo) return T(rt.pitch_lo);
        if (value(y) > rt.pitch_hi) return T(rt.pitch_hi);
    }
    return y;
}

// loads of point p from the element unknowns ze[18], the inflow unknowns zi of the point (va, vt or vi; the three
// components of the induced velocity with a vortex wake), the hub
// node unknowns zh[6] (ignored without hub node) and the governor output zp[0] (ignored without governor). For the
// Peters-He wake aw holds the states of the rotor and the induced velocity is sum h_k aw_k + zi[0]. With unsteady
// airloads, zde holds the rates of the element unknowns (only those of P and H are used) and wa the angular velocity
// of the a frame (zero if null); without zde the noncirculatory loads are zero (the circulatory loads still use the
// 3/4 chord). With dynamic stall, the deviations are evaluated (stall_coefficients) and, with the stall unknowns zs of
// the point, the coefficients of the loads are those of the stall model.
template <class T>
void aero_eval(const Rotor& rt, const AeroPoint& p, const GebElement& e, const Eigen::Matrix3d& Cref_hub,
               const Eigen::Vector3d& xhub0, const T* ze, const T* zi, const T* zh, const T* zp, AeroEval<T>& o,
               const double* aw = nullptr, const T* zde = nullptr, const double* wa = nullptr,
               const T* zs = nullptr) {
    typedef V3<T> V;
    typedef M3<T> M;
    typedef Eigen::Matrix<T, 6, 1> V6;
    using std::atan2;
    using std::cos;
    using std::sin;
    using std::sqrt;
    const V u = geb_v3(ze), dth = geb_v3(ze + 3), F = geb_v3(ze + 6), Mo = geb_v3(ze + 9), P = geb_v3(ze + 12),
            H = geb_v3(ze + 15);
    const M C = rotmat(dth) * e.Cref.cast<T>();
    const M R = C * e.R0.cast<T>();
    V6 FM, PH;
    FM << F, Mo;
    PH << P, H;
    const V6 st = e.S.cast<T>() * FM;
    const V6 ve = e.Minv.cast<T>() * PH;
    const V gam = st.template head<3>(), kap = st.template tail<3>();
    const V Vb = ve.template head<3>(), Ob = ve.template tail<3>();
    const V e1(T(1.0), T(0.0), T(0.0));
    const T s = T(0.5 * p.xi * e.dL);
    const V arm = s * (R * (e1 + gam));
    const V x = e.rc.cast<T>() + u + arm;
    const V om = o.om = R * Ob;
    const V v = o.v = R * Vb + om.cross(arm);
    const V sk = s * kap;
    const T tw = p.twist + rotor_pitch(rt, zp[0]);
    const T cth = cos(tw), sth = sin(tw);
    M Rx = M::Zero();
    Rx(0, 0) = T(1.0);
    Rx(1, 1) = cth;
    Rx(1, 2) = -sth;
    Rx(2, 1) = sth;
    Rx(2, 2) = cth;
    const M Rp = R * rotmat(sk) * Rx;
    const V b1 = Rp.col(0), b2 = Rp.col(1), b3 = Rp.col(2);
    const V dac = p.ac * b2;
    o.x_ac = x + dac;
    o.v_ac = v + om.cross(dac);
    o.arm = arm;
    V a, c;
    if (rt.hub >= 0) {
        const M Ch = rotmat(geb_v3(zh + 3)) * Cref_hub.cast<T>();
        a = Ch * rt.a0.cast<T>();
        c = xhub0.cast<T>() + geb_v3(zh) + Ch * rt.c0.cast<T>();
    } else {
        a = rt.a0.cast<T>();
        c = rt.c0.cast<T>();
    }
    const V d = o.x_ac - c;
    const V dp = d - d.dot(a) * a;
    V erot = V::Zero();
    if (rt.wing) {
        o.r = T(0.0);
    } else {
        o.r = sqrt(dp.squaredNorm());
        erot = (rt.sense / o.r) * a.cross(dp);
    }
    V vind = V::Zero();
    if (rt.inflow == INFLOW_UNIFORM) vind = -zi[0] * a;
    if (rt.inflow == INFLOW_ANNULUS) vind = zi[1] * erot - zi[0] * a;
    if (rt.inflow == INFLOW_WAKE) vind = geb_v3(zi);
    if (rt.inflow == INFLOW_PETERS_HE) {
        V ex = rt.e_ref.cast<T>();
        ex = ex - ex.dot(a) * a;
        ex = ex / sqrt(ex.squaredNorm());
        const V ey = rt.sense * a.cross(ex);
        o.psi = atan2(dp.dot(ey), dp.dot(ex));
        o.h.resize(rt.wake.ntot);
        peters_he_basis(rt.wake, quot(o.r, rt.R), o.psi, o.h.data());
        o.lam = zi[0];
        for (int k = 0; k < rt.wake.ntot; ++k) o.lam = o.lam + o.h[k] * aw[k];
        vind = -o.lam * a;
    }
    const V vair = rt.v_air.cast<T>();
    // air velocity that sets the circulatory loads: relative to the aerodynamic center, or to the 3/4 chord
    const V U = vair + vind - (rt.unsteady ? V(v + om.cross(dac - (0.5 * p.chord) * b2)) : o.v_ac);
    const T u2 = b2.dot(U), u3 = b3.dot(U);
    const T W2 = u2 * u2 + u3 * u3;
    // a section at rest in still air (the first iterate of a static solution of a moving aircraft): speed and Mach
    // number zero without derivatives, which the square root does not have there
    o.W = value(W2) == 0.0 ? T(0.0) : sqrt(W2);
    o.mach = quot(o.W, rt.a_sound);
    o.V = -a.dot(vair - o.v_ac);
    o.Vt = erot.dot(o.v_ac - vair);
    o.Lnc = o.Mnc = o.wdot = o.W1 = o.X1 = T(0.0);
    if (rt.stall != STALL_NONE) {
        const double w0 = 1e-9 * rt.a_sound;
        o.Ws = sqrt(W2 + w0 * w0);
    }
    T d3 = u3, Wd = o.W;  // normal air speed and speed that give the direction of lift and drag
    T mcm = T(0.0);       // moment of the coefficient cm about the aerodynamic center, per unit length
    if (value(W2) == 0.0) {  // section at rest in still air
        o.alpha = o.cl = o.cd = o.cm = T(0.0);
        o.f = o.m = o.mc = V::Zero();
        o.dT = o.dQ = T(0.0);
        if (rt.stall != STALL_NONE) o.cls = o.cds = o.cms = o.dcl = o.dcd = o.dcm = T(0.0);
    } else {
        o.alpha = atan2(u3, -u2);
        const AirfoilTable& A = rt.tables[p.table];
        o.cl = airfoil_coef(A, 0, o.alpha, o.mach);
        o.cd = airfoil_coef(A, 1, o.alpha, o.mach);
        o.cm = airfoil_coef(A, 2, o.alpha, o.mach);
        if (rt.stall != STALL_NONE) stall_coefficients(rt, p, o, zs);
        const T qc = (0.5 * rt.rho) * W2 * p.chord;
        // lift normal to and drag along the air velocity relative to the aerodynamic center (u2 is the same at the
        // 3/4 chord; a section whose aerodynamic center is at rest in the air has the direction of the 3/4 chord)
        if (rt.unsteady) {
            const T a3 = b3.dot(vair + vind - o.v_ac);
            const T Wa2 = u2 * u2 + a3 * a3;
            if (value(Wa2) != 0.0) {
                d3 = a3;
                Wd = sqrt(Wa2);
            }
        }
        o.f = (qc / Wd) * (o.cl * (d3 * b2 - u2 * b3) + o.cd * (u2 * b2 + d3 * b3));
        mcm = qc * p.chord * o.cm;
        const V mp = mcm * b1;
        o.m = mp + dac.cross(o.f);
        o.mc = d.cross(o.f) + mp;
        o.dT = o.f.dot(a);
        o.dQ = -rt.sense * o.mc.dot(a);
    }
    if (rt.span_drag) {  // drag of the flow along the span (header comment)
        using std::abs;
        const T u1 = b1.dot(vair + vind - o.v_ac);
        const T Vp2 = u1 * u1 + u2 * u2;
        if (value(Vp2) != 0.0) {
            const T Vp = sqrt(Vp2);
            const T cd0 = airfoil_coef(rt.tables[p.table], 1, T(0.0), quot(Vp, rt.a_sound));
            // Vp - |u2| as u1^2 / (Vp + |u2|), which is zero without flow along the span
            const V fs = ((0.5 * rt.rho * p.chord) * cd0) *
                         ((Vp * u1) * b1 + ((u1 * u1 / (Vp + abs(u2))) * u2) * b2);
            o.f = o.f + fs;
            o.m = o.m + dac.cross(fs);
            o.mc = o.mc + d.cross(fs);
            o.dT = o.f.dot(a);
            o.dQ = -rt.sense * o.mc.dot(a);
        }
    }
    const double sn = value(b3.dot(a)) < 0.0 ? -1.0 : 1.0;
    o.dN = sn * o.f.dot(b3);
    if (!(rt.unsteady && zde)) return;
    // noncirculatory loads, in the body axes of the element middle
    V6 PHd;
    PHd << geb_v3(zde + 12), geb_v3(zde + 15);
    const V6 ved = e.Minv.cast<T>() * PHd;
    const V Vbd = ved.template head<3>(), Obd = ved.template tail<3>();
    const M Rs = rotmat(sk) * Rx;  // section axes in the body axes
    const V s1 = Rs.col(0), s3 = Rs.col(2);
    const V rmid = s * (e1 + gam) + (p.ac - 0.25 * p.chord) * Rs.col(1);
    V Orel = Ob;
    if (wa) Orel = Ob - R.transpose() * Eigen::Vector3d(wa[0], wa[1], wa[2]).cast<T>();
    o.wdot = -(Orel.cross(R.transpose() * vair) + Vbd + Obd.cross(rmid)).dot(s3);
    o.W1 = Ob.dot(s1);
    o.X1 = Obd.dot(s1);
    const double b = 0.5 * p.chord;
    T Mq;  // moment of the circulation in the pitch rate
    // k: lift-curve slope times the air density, a number or, with the slope of the table, a function of the Mach
    // number of the section
    auto noncirculatory = [&](const auto& k) {
        o.Lnc = (0.5 * k * b * b) * o.wdot;
        Mq = (0.25 * k * b * b * b) * u2 * o.W1;
        o.Mnc = -(0.5 * b) * o.Lnc + Mq - (k * b * b * b * b / 16.0) * o.X1;
    };
    if (rt.slope_table)
        noncirculatory(table_lift_slope(rt.tables[p.table], rt.slope_lo, rt.slope_hi, o.mach) * rt.rho);
    else
        noncirculatory(rt.lift_slope * rt.rho);
    V fn = o.Lnc * b3;
    // force along the air velocity relative to the aerodynamic center whose work cancels that of the moments of the
    // circulation in the pitch rate (header comment)
    if (value(Wd) != 0.0) fn = fn + ((mcm + Mq) * o.W1 / (Wd * Wd)) * (u2 * b2 + d3 * b3);
    const V mn = o.Mnc * b1;
    o.f = o.f + fn;
    o.m = o.m + mn + dac.cross(fn);
    o.mc = o.mc + d.cross(fn) + mn;
    o.dT = o.f.dot(a);
    o.dQ = -rt.sense * o.mc.dot(a);
    o.dN = sn * o.f.dot(b3);
}

// inputs of a point: [element 18 | inflow 2 | hub node 6 | governor output 1]; residual rows: [left node 6 | right
// node 6 | inflow 2]. With dynamic stall the stall unknowns of the point come after the inputs and their rows after
// the rows.
enum { AERO_NI = 27, AERO_NO = 14 };

// node rows of point p from its loads o (residual = internal - applied): with conjugate half the force and half the
// moment about the element middle at each node, else the shape functions (1 -/+ xi) / 2 (header comment)
template <class T>
void aero_node_rows(const AeroPoint& p, const AeroEval<T>& o, double lam, T* out, bool conjugate) {
    if (conjugate) {
        const double h = lam * 0.5 * p.weight;
        const V3<T> mm = o.m + o.arm.cross(o.f);
        for (int i = 0; i < 3; ++i) {
            out[i] = -h * o.f(i);
            out[3 + i] = -h * mm(i);
            out[6 + i] = -h * o.f(i);
            out[9 + i] = -h * mm(i);
        }
        return;
    }
    const double nl = lam * 0.5 * (1.0 - p.xi) * p.weight, nr = lam * 0.5 * (1.0 + p.xi) * p.weight;
    for (int i = 0; i < 3; ++i) {
        out[i] = -nl * o.f(i);
        out[3 + i] = -nl * o.m(i);
        out[6 + i] = -nr * o.f(i);
        out[9 + i] = -nr * o.m(i);
    }
}

// share of point p in the momentum equations of its inflow unknowns (uniform or annulus inflow; rows 12 and 13) from
// its loads q at the end of the step z1
template <class T>
void aero_momentum_rows(const Rotor& rt, const AeroPoint& p, const AeroEval<T>& q, double lam, const T* z1, T* out) {
    using std::abs;
    using std::atan2;
    if (value(q.W) == 0.0) {
        const double c = p.weight / rt.wsum * 2.0 * rt.rho * kPi * rt.R * rt.R * rt.a_sound;  // size of the row
        out[12] = c * z1[18];
        if (rt.inflow == INFLOW_ANNULUS) out[13] = c * rt.R * z1[19];
        return;
    }
    if (rt.inflow == INFLOW_UNIFORM) {
        const T vi = z1[18];
        out[12] = (lam * p.weight) * q.dT -
                  (p.weight / rt.wsum * 2.0 * rt.rho * kPi * rt.R * rt.R) * vi * abs(q.V + vi);
        return;
    }
    const T va = z1[18], vt = z1[19];
    const T Fp = prandtl(rt, q.r, atan2(q.V + va, q.Vt - vt));
    T g;
    if (value(q.V) < 0.0 || value(va) >= -0.5 * value(q.V)) {
        g = va * abs(q.V + va);
    } else {
        const T h = va + 0.5 * q.V;
        g = -0.25 * q.V * q.V - h * h;
    }
    const double k = 4.0 * kPi * rt.rho / rt.NB;
    out[12] = lam * q.dT - k * q.r * Fp * g;
    out[13] = rt.swirl ? lam * q.dQ - k * q.r * q.r * abs(q.V + va) * vt * Fp : vt * (1.0 / rt.NB);
}

// residual rows of point p: node balance (residual = internal - applied, loads at the generalized-alpha point za and,
// with unsteady airloads, the rates zda there; wa: angular velocity of the a frame) and its share of the momentum
// equations of its inflow unknowns (at the end of the step z1, circulatory loads)
template <class T>
void aero_point_residual(const Rotor& rt, const AeroPoint& p, const GebElement& e, const Eigen::Matrix3d& Cref_hub,
                         const Eigen::Vector3d& xhub0, double lam, const T* z1, const T* za, T* out,
                         const T* zda = nullptr, const double* wa = nullptr) {
    for (int i = 0; i < AERO_NO; ++i) out[i] = T(0.0);
    AeroEval<T> o;
    aero_eval<T>(rt, p, e, Cref_hub, xhub0, za, za + 18, za + 20, za + 26, o, nullptr, zda, wa);
    aero_node_rows(p, o, lam, out, rt.conjugate_loads);
    if (rt.inflow == INFLOW_NONE) return;
    AeroEval<T> q;
    aero_eval<T>(rt, p, e, Cref_hub, xhub0, z1, z1 + 18, z1 + 20, z1 + 26, q);
    aero_momentum_rows(rt, p, q, lam, z1, out);
}

// vortex wake: inputs of a point: [element 18 | induced velocity 3 | hub node 6 | governor output 1 | stall unknowns],
// residual rows: [left node 6 | right node 6 | circulation 1 | stall rows]. The row of the circulation holds
// -lam W c cl / 2 with the values at the end of the step z1; the circulation itself is added by the assembly.
enum { VORTEX_NI = 28, VORTEX_NO = 13 };
template <class T>
void aero_point_residual_wake(const Rotor& rt, const AeroPoint& p, const GebElement& e,
                              const Eigen::Matrix3d& Cref_hub, const Eigen::Vector3d& xhub0, double lam, const T* z1,
                              const T* za, const T* zda, T* out, const double* wa = nullptr) {
    const bool stall = rt.stall != STALL_NONE;
    AeroEval<T> o, q;
    aero_eval<T>(rt, p, e, Cref_hub, xhub0, za, za + 18, za + 21, za + 27, o, nullptr, rt.unsteady ? zda : nullptr, wa,
                 stall ? za + VORTEX_NI : nullptr);
    aero_node_rows(p, o, lam, out, rt.conjugate_loads);
    aero_eval<T>(rt, p, e, Cref_hub, xhub0, z1, z1 + 18, z1 + 21, z1 + 27, q, nullptr, nullptr, nullptr,
                 stall ? z1 + VORTEX_NI : nullptr);
    out[12] = -(0.5 * lam * p.chord) * q.W * q.cl;
    if (stall) stall_rows(rt, p, q, o, z1 + VORTEX_NI, za + VORTEX_NI, zda + VORTEX_NI, out + VORTEX_NO);
}

// Peters-He wake: node rows and the share -lam w dT h_k / (c_k rho R^2) of point p in the state equations (rows 12 to
// 12 + ntot) from its loads o; hv receives the values of the basis
template <class T>
void aero_ph_rows(const Rotor& rt, const AeroPoint& p, const AeroEval<T>& o, double lam, T* out, double* hv) {
    aero_node_rows(p, o, lam, out, rt.conjugate_loads);
    const PetersHeWake& w = rt.wake;
    const T F = (lam * p.weight / (rt.rho * rt.R * rt.R)) * (rt.wake_normal ? o.dN : o.dT);
    for (int k = 0; k < w.ntot; ++k) {
        const double c = w.harmonic(k) == 0 ? 2.0 * kPi : kPi;
        out[12 + k] = -(F * o.h[k]) * (1.0 / c);
        hv[k] = value(o.h[k]);
    }
}

// Peters-He wake: rows of point p at the generalized-alpha point za (inputs as aero_point_residual; za[18] is added to
// the induced velocity, so that the derivative with respect to state k is d/dza[18] times hv[k]; zda and wa as in
// aero_point_residual): node balance (12) and the point's share -lam w dT h_k / (c_k rho R^2) of the state equations
// (ntot, total loads); aw are the states at za, hv receives the values of the basis
template <class T>
void aero_point_residual_ph(const Rotor& rt, const AeroPoint& p, const GebElement& e, const Eigen::Matrix3d& Cref_hub,
                            const Eigen::Vector3d& xhub0, double lam, const double* aw, const T* za, T* out,
                            double* hv, const T* zda = nullptr, const double* wa = nullptr) {
    AeroEval<T> o;
    aero_eval<T>(rt, p, e, Cref_hub, xhub0, za, za + 18, za + 20, za + 26, o, aw, zda, wa);
    aero_ph_rows(rt, p, o, lam, out, hv);
}

// dynamic stall: rows of the stall unknowns of point p (header comment; ONERA rows multiplied by b, Snel rows by 2 W):
// the algebraic rows from o1 (aero_eval at the end of the step) and the unknowns s1 there, the state equations from oa
// (aero_eval at the generalized-alpha point), the unknowns sa and their rates sda there. The Snel row of the angle
// is wrapped to [-pi, pi], so that the unknown a passes +-180 deg together with the angle of attack.
template <class T>
void stall_rows(const Rotor& rt, const AeroPoint& p, const AeroEval<T>& o1, const AeroEval<T>& oa, const T* s1,
                const T* sa, const T* sda, T* out) {
    using std::abs;
    if (rt.stall == STALL_ONERA) {
        const double b = 0.5 * p.chord;
        const T dc[3] = {o1.dcl, o1.dcd, o1.dcm};
        const T cl2 = sa[0] * sa[0];
        for (int k = 0; k < 3; ++k) {
            const double* f = rt.onera[k];
            const T w = f[0] + f[1] * cl2, eta = f[2] + f[3] * cl2, ec = f[4] + f[5] * cl2, w2 = w * w;
            const T lm = sa[3 + 2 * k], mu = sa[4 + 2 * k];
            out[k] = s1[k] - dc[k];
            out[3 + 2 * k] = b * sda[3 + 2 * k] - oa.Ws * mu;
            out[4 + 2 * k] = b * sda[4 + 2 * k] + oa.Ws * (eta * mu + w2 * (lm + sa[k])) + (b * w2 * ec) * sda[k];
        }
        return;
    }
    const double ch = p.chord, ks = rt.snel_ks;
    const T W = oa.Ws, ad = sda[0], c = sa[1], cd = sda[1], c2 = sa[3], d2 = sa[4];
    const T da = s1[0] - o1.alpha;
    out[0] = da - 2.0 * kPi * std::round(value(da) / (2.0 * kPi));
    out[1] = s1[1] - o1.dcl;
    // 2 W f10 = W^2 (1 + C1 c) / (2 (2 W + k ch |da/dt|))
    const double kk = value(ad) * value(c) <= 0.0 ? 60.0 : 80.0;
    out[2] = ch * (sda[2] - cd) + ((W * W) * (1.0 + rt.snel_c1 * c) / (2.0 * (2.0 * W + (kk * ch) * abs(ad)))) * sa[2];
    out[3] = ch * sda[3] - 2.0 * W * d2;
    const T ta = (0.5 * ch) * ad / W;  // tau da/dt
    const T q2 = c2 * c2;
    const T f20 = (ks * ks) * (1.0 + 3.0 * q2) * (1.0 + (280.0 * 280.0) * (ta * ta));
    T f21;
    if (value(ad) > 0.0)
        f21 = (60.0 * ks) * (-0.01 * (c - 0.5) + 2.0 * q2);
    else if (value(oa.alpha) >= rt.snel_alpha_c)
        f21 = (60.0 * ks) * (-0.01 * (c - 0.5) + 14.0 * q2);
    else
        f21 = T(2.0 * ks);
    out[4] = ch * sda[4] + 2.0 * W * (f21 * d2 + f20 * c2) - (0.01 * ks) * (-0.08 * W * c + rt.snel_c2 * ch * cd);
}

// as aero_point_residual with dynamic stall: inputs [AERO_NI | stall unknowns of the point], rows [AERO_NO | stall
// rows]; the rates zda are required (stall states; the element rates enter only with unsteady airloads). The momentum
// equations use the loads of the stall model at the end of the step.
template <class T>
void aero_point_residual_stall(const Rotor& rt, const AeroPoint& p, const GebElement& e,
                               const Eigen::Matrix3d& Cref_hub, const Eigen::Vector3d& xhub0, double lam, const T* z1,
                               const T* za, const T* zda, T* out, const double* wa = nullptr) {
    for (int i = 0; i < AERO_NO + rt.nstall(); ++i) out[i] = T(0.0);
    AeroEval<T> o, q;
    aero_eval<T>(rt, p, e, Cref_hub, xhub0, za, za + 18, za + 20, za + 26, o, nullptr, rt.unsteady ? zda : nullptr, wa,
                 za + AERO_NI);
    aero_node_rows(p, o, lam, out, rt.conjugate_loads);
    aero_eval<T>(rt, p, e, Cref_hub, xhub0, z1, z1 + 18, z1 + 20, z1 + 26, q, nullptr, nullptr, nullptr, z1 + AERO_NI);
    stall_rows(rt, p, q, o, z1 + AERO_NI, za + AERO_NI, zda + AERO_NI, out + AERO_NO);
    if (rt.inflow != INFLOW_NONE) aero_momentum_rows(rt, p, q, lam, z1, out);
}

// as aero_point_residual_ph with dynamic stall: inputs [AERO_NI | stall unknowns of the point], rows [node 12 | wake
// ntot | stall]. za[18] and z1[19] are added to the induced velocity at za and at the end of the step z1, so that the
// derivative with respect to wake state k is d/dza[18] hv[k] + d/dz1[19] hv1[k]; aw and aw1 are the states at za and
// z1.
template <class T>
void aero_point_residual_ph_stall(const Rotor& rt, const AeroPoint& p, const GebElement& e,
                                  const Eigen::Matrix3d& Cref_hub, const Eigen::Vector3d& xhub0, double lam,
                                  const double* aw, const double* aw1, const T* z1, const T* za, const T* zda, T* out,
                                  double* hv, double* hv1, const double* wa = nullptr) {
    AeroEval<T> o, q;
    aero_eval<T>(rt, p, e, Cref_hub, xhub0, za, za + 18, za + 20, za + 26, o, aw, rt.unsteady ? zda : nullptr, wa,
                 za + AERO_NI);
    aero_ph_rows(rt, p, o, lam, out, hv);
    const T zi1[2] = {z1[19], T(0.0)};
    aero_eval<T>(rt, p, e, Cref_hub, xhub0, z1, zi1, z1 + 20, z1 + 26, q, aw1, nullptr, nullptr, z1 + AERO_NI);
    for (int k = 0; k < rt.wake.ntot; ++k) hv1[k] = value(q.h[k]);
    stall_rows(rt, p, q, o, z1 + AERO_NI, za + AERO_NI, zda + AERO_NI, out + 12 + rt.wake.ntot);
}

}  // namespace rd
