/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * rigid_body.hpp - rigid body attached to a node.
 *
 * The body axes are the initial global axes turned by the node rotation Chat = C(dthhat) Chat_ref, so the mass
 * properties are given in initial global axes. With m the mass, c the offset of the mass center from the node and J
 * the inertia tensor about the mass center, the momenta about the node in body axes are
 *   [P_b; H_b] = Mass [V; Omega],  Mass = [m I, -m c~; m c~, J - m c~ c~],
 * where V is the velocity of the node and Omega the angular velocity, both inertial and in body axes. R = Chat.
 *
 * Default (spatial = true): the unknowns are the momenta in a-frame axes, p = R P_b and h = R H_b. Equations (all at
 * the generalized-alpha point):
 *   R V - (va + wa x (x0 + uhat)) - uhat' = 0,   Omega - R^T wa - Chat_ref^T J_r(dthhat) dthhat' = 0,
 *     with [V; Omega] = Mass^-1 [R^T p; R^T h]
 *   node force    p' + wa x p - m g
 *   node moment   h' + wa x h + (R V) x p - (R c) x (m g)
 * The moment balance is taken about the node, which moves (hence (R V) x p). g is the gravity vector (a-frame axes)
 * times the load factor. With these unknowns the midpoint rule conserves the linear and angular momentum of a free
 * body exactly. For a body symmetric about its spin axis the inertia in a-frame axes, R J R^T, does not vary with the
 * spin angle, so a fast spin does not add the errors of order (spin dt)^2 of the body-axis variant.
 *
 * Variant (spatial = false): the unknowns are P_b and H_b, as in the beam, and the balances read
 *   node force    R (Omega x P_b + P_b') - m g
 *   node moment   R (V x P_b + Omega x H_b + H_b') - (R c) x (m g).
 * The midpoint rule then conserves the kinetic energy of a free body exactly, but the momentum of a body whose node is
 * off the mass center drifts, and a fast spin adds errors of order (spin dt)^2 (tests/t_mb_rigid.cpp --body).
 *
 * The mass matrix of a point mass or of a thin rod (J singular) has no inverse. The first two equations are then
 *   [P_b; H_b] - Mass [V; Omega] = 0,  with V and Omega of the node.
 *
 * Local unknowns z (12): [p, h, uhat, dthhat] (or [P_b, H_b, ...]); the residual rows use the same order.
 */
#pragma once

#include "elem/geb_beam.hpp"

namespace rd {

struct RigidBody {
    int node = -1;
    double mass = 0.0;
    Eigen::Vector3d c = Eigen::Vector3d::Zero();  // mass center offset from the node, initial global axes
    Mat6 Mass = Mat6::Identity();                 // about the node, body axes
    Mat6 Minv = Mat6::Identity();                 // a generalized inverse if invertible is false
    bool invertible = true;                       // false: point mass or thin rod
    bool spatial = true;  // momenta in a-frame axes (p = R P, h = R H) instead of body axes
    int dof = -1;  // first of the 6 unknowns P, H
};

// mass matrix about a point at offset -c from the mass center (c: mass center relative to the point)
inline Mat6 rigid_mass_matrix(double m, const Eigen::Vector3d& c, const Eigen::Matrix3d& Jc) {
    const Eigen::Matrix3d S = skew(c);
    Mat6 M;
    M << m * Eigen::Matrix3d::Identity(), -m * S, m * S, Jc - m * S * S;
    return M;
}

template <class T>
void rb_residual(const RigidBody& b, const Eigen::Vector3d& x0, const Eigen::Matrix3d& Cref,
                 const Eigen::Vector3d& va, const Eigen::Vector3d& wa, const Eigen::Vector3d& glam, const T* z,
                 const T* zd, T* out)
{
    typedef V3<T> V;
    typedef M3<T> M;
    typedef Eigen::Matrix<T, 6, 1> V6;
    const V P = geb_v3(z), H = geb_v3(z + 3), u = geb_v3(z + 6), dth = geb_v3(z + 9);
    const V Pd = geb_v3(zd), Hd = geb_v3(zd + 3), ud = geb_v3(zd + 6), dthd = geb_v3(zd + 9);
    const M Cr = Cref.cast<T>();
    const M R = rotmat(dth) * Cr;
    V6 PH;
    if (b.spatial)
        PH << R.transpose() * P, R.transpose() * H;
    else
        PH << P, H;
    const V wat = wa.cast<T>();
    V Vb, Ob, fP, fH;
    if (b.invertible) {
        const V6 ve = b.Minv.cast<T>() * PH;
        Vb = ve.template head<3>();
        Ob = ve.template tail<3>();
        fP = R * Vb - (va.cast<T>() + wat.cross(x0.cast<T>() + u)) - ud;
        fH = Ob - R.transpose() * wat - Cr.transpose() * (jac_right(dth) * dthd);
    } else {
        Vb = R.transpose() * (va.cast<T>() + wat.cross(x0.cast<T>() + u) + ud);
        Ob = R.transpose() * wat + Cr.transpose() * (jac_right(dth) * dthd);
        V6 ve;
        ve << Vb, Ob;
        const V6 d = PH - b.Mass.cast<T>() * ve;
        fP = d.template head<3>();
        fH = d.template tail<3>();
    }
    V f, mo;
    if (b.spatial) {  // d/dt of a-frame components in an inertial sense: x' + wa x x
        f = Pd + wat.cross(P);
        mo = Hd + wat.cross(H) + (R * Vb).cross(P);
    } else {
        f = R * (Ob.cross(P) + Pd);
        mo = R * (Vb.cross(P) + Ob.cross(H) + Hd);
    }
    if (glam.squaredNorm() > 0.0) {
        const V W = (b.mass * glam).cast<T>();
        f -= W;
        mo -= (R * b.c.cast<T>()).cross(W);
    }
    const V* blocks[4] = {&fP, &fH, &f, &mo};
    for (int k = 0; k < 4; ++k)
        for (int i = 0; i < 3; ++i) out[3 * k + i] = (*blocks[k])(i);
}

}  // namespace rd
