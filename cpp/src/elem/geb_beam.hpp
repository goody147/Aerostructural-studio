/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * geb_beam.hpp - geometrically exact beam element in Hodges' mixed form.
 *
 * Unknowns of element i (values at the element center): displacement u, incremental rotation dth, internal force F
 * and moment M (section frame b), linear and angular momenta P and H (frame b). Unknowns of a node: displacement
 * uhat and incremental rotation dthhat. Rotations are deformation rotations C (initial value I): the section frame of
 * the element is R = C R0, and C = C(dth) Cref, where Cref is the converged rotation of the previous step. A node
 * rotation is Chat = C(dthhat) Chat_ref. Every step therefore starts from dth = 0, so the parameterization never meets
 * its singularity at 2 pi, however far a section turns.
 *
 * Compatibility equations (geb_compat; h = dL/2, gamma and kappa from S [F; M]):
 *   displacement   u - uhat_l - h t = 0,  u - uhat_r + h t = 0,  t = R (e1 + gamma) - R0 e1
 *   rotation       log(C^T Chat_l) + h R0 kappa = 0,  log(C^T Chat_r) - h R0 kappa = 0
 * Kinematic relations and the element's share of the node balance (geb_dynamic; V and Omega from Minv [P; H]):
 *   R V - (va + wa x (rc + u)) - u' = 0,   Omega - R^T wa - Rref^T J_r(dth) dth' = 0
 *   node force    -/+ R F + h R (Omega x P + P') - h mu g
 *   node moment   -/+ R M + h R (-(e1 + gamma) x F + V x P + Omega x H + H') - h (R xi) x (mu g)
 * va and wa are the velocity and angular velocity of the a frame (zero for an inertial frame); g is the gravity
 * vector (a-frame axes) times the load factor, mu the mass per length and xi the section mass center (frame b). The
 * external node loads are subtracted in the assembly. The rotation compatibility uses the relative rotation between the
 * element center and the node; it is exact for constant curvature and reduces to theta' = J_r^-1 R0 kappa for small
 * relative rotations. The two groups are separate functions because the time integrator evaluates them at different
 * instants: the compatibility equations at the end of the step, the others at the generalized-alpha point.
 *
 * Structural damping (damp > 0): the section forces of the balance equations are F + damp F' and M + damp M', with
 * the rates of the components in the section frame. The strains come from F and M alone, so the added forces are
 * damp K [gamma'; kappa']: a damping proportional to the stiffness that acts on the strain rates seen in the section
 * frame. A rigid motion of the beam, a spin about its axis included, causes none.
 *
 * Momenta in a-frame axes (spatial = true): the unknowns of the element are p = R P and h = R H, with
 *   [V; Omega] = Minv [R^T p; R^T h],   R (Omega - R^T wa - Rref^T J_r(dth) dth') = 0  (the relation in a-frame axes)
 *   node force    -/+ R F + h (p' + wa x p) - h mu g
 *   node moment   -/+ R M + h (h' + wa x h + (R V) x p - R ((e1 + gamma) x F)) - h (R xi) x (mu g).
 * For a shaft that is symmetric about its axis and spins about it, these momenta do not vary with the spin angle. The
 * momenta in the section frame do: the part of P that comes from a velocity across the axis, such as the motion of
 * the analysis frame, turns in the section frame at the spin speed, and the time integration then leaves a force
 * across the axis of the order of (spin dt)^2 times the mass, that velocity and the spin speed
 * (tests/t_mb_rigid.cpp). Airloads read the velocities from the momenta in the section frame.
 *
 * Local unknown vector z (30) and rates zd: [u, dth, F, M, P, H, uhat_l, dthhat_l, uhat_r, dthhat_r].
 */
#pragma once

#include <Eigen/Core>
#include <Eigen/Geometry>

#include "core/rotation.hpp"

namespace rd {

typedef Eigen::Matrix<double, 6, 6> Mat6;
typedef Eigen::Matrix<double, 6, 1> Vec6;

struct GebElement {
    int n1 = -1, n2 = -1;   // left and right node
    double dL = 0.0;        // length
    Eigen::Matrix3d R0 = Eigen::Matrix3d::Identity();    // initial section frame: columns b1 (tangent), b2, b3
    Eigen::Vector3d rc = Eigen::Vector3d::Zero();         // initial position of the element center
    Mat6 S = Mat6::Identity();                            // compliance: [gamma; kappa] = S [F; M]
    Mat6 Minv = Mat6::Identity();                         // inverse section mass: [V; Omega] = Minv [P; H]
    double mu = 0.0;                                      // mass per length (gravity)
    Eigen::Vector3d xi = Eigen::Vector3d::Zero();         // section mass center, frame b (gravity)
    double damp = 0.0;                                    // structural damping time: forces F + damp F' (above)
    bool spatial = false;  // momenta in a-frame axes (p = R P, h = R H), not in the section frame (above)
    Eigen::Matrix3d Cref = Eigen::Matrix3d::Identity();  // converged deformation rotation of the previous step
    int dof = -1;  // first of the 18 element unknowns; the 18 element equations use the same indices
};

enum { GEB_NZ = 30 };

template <class T>
inline V3<T> geb_v3(const T* p) { return V3<T>(p[0], p[1], p[2]); }

// out[12] = [h_l, g_l, h_r, g_r]
template <class T>
void geb_compat(const GebElement& e, const Eigen::Matrix3d& Cref_l, const Eigen::Matrix3d& Cref_r, const T* z, T* out)
{
    typedef V3<T> V;
    typedef M3<T> M;
    typedef Eigen::Matrix<T, 6, 1> V6;
    const V u = geb_v3(z), dth = geb_v3(z + 3), F = geb_v3(z + 6), Mo = geb_v3(z + 9);
    const V ul = geb_v3(z + 18), dthl = geb_v3(z + 21), ur = geb_v3(z + 24), dthr = geb_v3(z + 27);
    const M R0 = e.R0.cast<T>();
    const M C = rotmat(dth) * e.Cref.cast<T>();
    const M R = C * R0;
    V6 FM;
    FM << F, Mo;
    const V6 st = e.S.cast<T>() * FM;
    const V gam = st.template head<3>(), kap = st.template tail<3>();
    const V e1(T(1.0), T(0.0), T(0.0));
    const T h = T(0.5 * e.dL);
    const V t = R * (e1 + gam) - R0.col(0);
    const V hl = u - ul - h * t;
    const V hr = u - ur + h * t;
    const M Cl = rotmat(dthl) * Cref_l.cast<T>();
    const M Cr = rotmat(dthr) * Cref_r.cast<T>();
    const V Rk = R0 * kap;
    const V gl = logmap(M(C.transpose() * Cl)) + h * Rk;
    const V gr = logmap(M(C.transpose() * Cr)) - h * Rk;
    const V* blocks[4] = {&hl, &gl, &hr, &gr};
    for (int b = 0; b < 4; ++b)
        for (int i = 0; i < 3; ++i) out[3 * b + i] = (*blocks[b])(i);
}

// out[18] = [f_P, f_H, force_l, moment_l, force_r, moment_r]; uses only the element part z[0..17]; glam is the
// gravity vector times the load factor
template <class T>
void geb_dynamic(const GebElement& e, const Eigen::Vector3d& va, const Eigen::Vector3d& wa, const T* z, const T* zd,
                 T* out, const Eigen::Vector3d& glam = Eigen::Vector3d::Zero())
{
    typedef V3<T> V;
    typedef M3<T> M;
    typedef Eigen::Matrix<T, 6, 1> V6;
    const V u = geb_v3(z), dth = geb_v3(z + 3), F = geb_v3(z + 6), Mo = geb_v3(z + 9), P = geb_v3(z + 12),
            H = geb_v3(z + 15);
    const V ud = geb_v3(zd), dthd = geb_v3(zd + 3), Pd = geb_v3(zd + 12), Hd = geb_v3(zd + 15);
    const M R0 = e.R0.cast<T>();
    const M C = rotmat(dth) * e.Cref.cast<T>();
    const M R = C * R0;
    const M Rref = e.Cref.cast<T>() * R0;
    V6 FM, PH;
    FM << F, Mo;
    if (e.spatial)
        PH << R.transpose() * P, R.transpose() * H;
    else
        PH << P, H;
    const V6 st = e.S.cast<T>() * FM;
    const V6 ve = e.Minv.cast<T>() * PH;
    const V gam = st.template head<3>();
    const V Vb = ve.template head<3>(), Ob = ve.template tail<3>();
    const V e1(T(1.0), T(0.0), T(0.0));
    const T h = T(0.5 * e.dL);
    const V wat = wa.cast<T>();
    const V fP = R * Vb - (va.cast<T>() + wat.cross(e.rc.cast<T>() + u)) - ud;
    // in the axes of the momenta: with momenta in a-frame axes the derivatives of this relation, like those of the
    // others, then do not vary with the spin angle of a shaft that is symmetric about its axis
    const V fHb = Ob - R.transpose() * wat - Rref.transpose() * (jac_right(dth) * dthd);
    const V fH = e.spatial ? V(R * fHb) : fHb;
    V Ft = F, Mt = Mo;  // section forces of the balance equations
    if (e.damp != 0.0) {
        Ft += T(e.damp) * geb_v3(zd + 6);
        Mt += T(e.damp) * geb_v3(zd + 9);
    }
    // rates of the momenta in an inertial sense; for a-frame components x' + wa x x
    const V inF = e.spatial ? V(Pd + wat.cross(P)) : V(R * (Ob.cross(P) + Pd));
    const V inM = e.spatial ? V(Hd + wat.cross(H) + (R * Vb).cross(P) - R * (e1 + gam).cross(Ft))
                            : V(R * (Vb.cross(P) + Ob.cross(H) + Hd - (e1 + gam).cross(Ft)));
    const V RF = R * Ft, RM = R * Mt;
    V fl = -RF + h * inF, fr = RF + h * inF;
    V ml = -RM + h * inM, mr = RM + h * inM;
    if (glam.squaredNorm() > 0.0 && e.mu != 0.0) {  // weight per length at the section mass center, half to each node
        const V G = (e.mu * glam).cast<T>();
        const V hG = h * G, hmG = h * (R * e.xi.cast<T>()).cross(G);
        fl -= hG;
        fr -= hG;
        ml -= hmG;
        mr -= hmG;
    }
    const V* blocks[6] = {&fP, &fH, &fl, &ml, &fr, &mr};
    for (int b = 0; b < 6; ++b)
        for (int i = 0; i < 3; ++i) out[3 * b + i] = (*blocks[b])(i);
}

// both groups at the same instant: out[30] = [compatibility 12 | dynamic 18]
template <class T>
void geb_residual(const GebElement& e, const Eigen::Matrix3d& Cref_l, const Eigen::Matrix3d& Cref_r,
                  const Eigen::Vector3d& va, const Eigen::Vector3d& wa, const T* z, const T* zd, T* out,
                  const Eigen::Vector3d& glam = Eigen::Vector3d::Zero())
{
    geb_compat<T>(e, Cref_l, Cref_r, z, out);
    geb_dynamic<T>(e, va, wa, z, zd, out + 12, glam);
}

}  // namespace rd
