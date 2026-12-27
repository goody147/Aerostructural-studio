/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * joint.hpp - kinematic joints between two nodes, or between a node and the ground, with Lagrange multipliers.
 *
 * Node a holds the joint: the attachment point of node b at the offset r0 = x_b0 - x_a0, the axis n0 and two unit
 * normals t10, t20 (initial global axes). Constraint equations, enforced at the end of the step like the beam
 * compatibility equations:
 *   position (all types)       x_b - x_a - Ca r0 = 0
 *   clamp                      log(Ca^T Cb) = 0
 *   revolute                   (Ca n0) . (Cb t10) = 0,  (Ca n0) . (Cb t20) = 0
 *   driven revolute, also      phi_ref + n0 . log(Qref^T Ca^T Cb) - angle(t) - y_g = 0
 * Qref and phi_ref are the relative rotation Ca^T Cb and the accumulated relative angle about the axis at the last
 * converged step (Model::commit), so the angle is tracked through any number of turns; angle(t) is measured from the
 * initial configuration. y_g is the output of a governor (Joint::gov, with the output limits of the governor), taken
 * at the end of the step like the other terms of the constraint; a joint is driven by angle(t), by a governor, or by
 * their sum. A joint driven by angle(t) alone can have a release time, from which it turns freely: when the time of
 * the balance equations has reached Joint::release, the angle equation is replaced by tau = 0, with tau the drive
 * torque that enters the balance equations (Model: assemble).
 * The multipliers are the reactions on node b in a-frame axes, evaluated with the node balances at the
 * generalized-alpha point: the force lambda; for the clamp the moment mu; for the revolute the moment
 * mu1 (n_a x t1_b) + mu2 (n_a x t2_b), normal to the axis n_a = Ca n0, and for the drive the torque tau n_a.
 * The node balance gains minus the reaction at node b and, at node a, the reaction force and the reaction moment
 * plus (Ca r0) x lambda.
 *
 * Local unknowns z (18): [multipliers (6, the first nc used), uhat_a, dthhat_a, uhat_b, dthhat_b]; rows likewise,
 * with the constraint equations in the multiplier rows.
 */
#pragma once

#include <functional>
#include <limits>

#include "elem/geb_beam.hpp"

namespace rd {

enum JointType { JOINT_CLAMP = 0, JOINT_SPHERICAL = 1, JOINT_REVOLUTE = 2 };

struct Joint {
    JointType type = JOINT_CLAMP;
    int na = -1, nb = -1;                                    // na < 0: ground
    Eigen::Vector3d r0 = Eigen::Vector3d::Zero();            // initial offset of node b from node a
    Eigen::Vector3d n0 = Eigen::Vector3d::UnitZ();           // revolute axis
    Eigen::Vector3d t10 = Eigen::Vector3d::UnitX(), t20 = Eigen::Vector3d::UnitY();  // normals, t20 = n0 x t10
    std::function<double(double)> angle;                     // revolute: prescribed relative angle (empty: free)
    double release = std::numeric_limits<double>::infinity();  // driven revolute: time from which it turns freely
    // revolute: governor whose output is added to the relative angle (-1: none); its output state and its output
    // limits (Model::number)
    int gov = -1, gov_dof = -1;
    bool gov_clip = false;
    double gov_lo = 0.0, gov_hi = 0.0;
    Eigen::Matrix3d Qref = Eigen::Matrix3d::Identity();      // Ca^T Cb at the last converged step
    double phi_ref = 0.0;                                    // relative angle about n0 at the last converged step
    int nc = 0, dof = -1;                                    // number of constraints, first multiplier
    bool driven() const { return bool(angle) || gov >= 0; }  // the relative angle is prescribed
    // at the time t of the balance equations; a joint driven by a governor is not released
    bool released(double t) const { return bool(angle) && gov < 0 && t >= release; }
};

inline int joint_constraint_count(const Joint& j) {
    if (j.type == JOINT_CLAMP) return 6;
    if (j.type == JOINT_SPHERICAL) return 3;
    return j.driven() ? 6 : 5;
}

// angle added to a joint by its governor from the output state y of the governor
template <class T>
T joint_governor_angle(const Joint& j, const T& y) {
    if (j.gov_clip) {
        if (value(y) < j.gov_lo) return T(j.gov_lo);
        if (value(y) > j.gov_hi) return T(j.gov_hi);
    }
    return y;
}

// constraint values out[0..nc-1] at the time t; xa0 is the initial position of node a (ground: x_b0 - r0); zg[0] is
// the output state of the governor of the joint (null without governor)
template <class T>
void joint_constraints(const Joint& j, const Eigen::Vector3d& xa0, const Eigen::Vector3d& xb0,
                       const Eigen::Matrix3d& Crefa, const Eigen::Matrix3d& Crefb, double t, const T* z, T* out,
                       const T* zg = nullptr)
{
    typedef V3<T> V;
    typedef M3<T> M;
    const V ua = geb_v3(z + 6), tha = geb_v3(z + 9), ub = geb_v3(z + 12), thb = geb_v3(z + 15);
    const M Ca = rotmat(tha) * Crefa.cast<T>(), Cb = rotmat(thb) * Crefb.cast<T>();
    const V g = (xb0 - xa0).cast<T>() + ub - ua - Ca * j.r0.cast<T>();
    for (int i = 0; i < 3; ++i) out[i] = g(i);
    if (j.type == JOINT_CLAMP) {
        const V gr = logmap(M(Ca.transpose() * Cb));
        for (int i = 0; i < 3; ++i) out[3 + i] = gr(i);
    } else if (j.type == JOINT_REVOLUTE) {
        const V n = Ca * j.n0.cast<T>();
        out[3] = n.dot(Cb * j.t10.cast<T>());
        out[4] = n.dot(Cb * j.t20.cast<T>());
        if (j.driven()) {
            const M dQ = j.Qref.transpose().cast<T>() * (Ca.transpose() * Cb);
            T g = j.phi_ref + j.n0.cast<T>().dot(logmap(dQ));
            if (j.angle) g = g - j.angle(t);
            if (zg) g = g - joint_governor_angle(j, zg[0]);
            out[5] = g;
        }
    }
}

// reaction force F and moment Mb on node b (a-frame axes) from the multipliers in z
template <class T>
void joint_reactions(const Joint& j, const Eigen::Matrix3d& Crefa, const Eigen::Matrix3d& Crefb, const T* z,
                     V3<T>& F, V3<T>& Mb)
{
    typedef V3<T> V;
    typedef M3<T> M;
    F = geb_v3(z);
    Mb = V(T(0.0), T(0.0), T(0.0));
    if (j.type == JOINT_CLAMP) {
        Mb = geb_v3(z + 3);
    } else if (j.type == JOINT_REVOLUTE) {
        const M Ca = rotmat(V(geb_v3(z + 9))) * Crefa.cast<T>(), Cb = rotmat(V(geb_v3(z + 15))) * Crefb.cast<T>();
        const V n = Ca * j.n0.cast<T>();
        Mb = z[3] * n.cross(Cb * j.t10.cast<T>()) + z[4] * n.cross(Cb * j.t20.cast<T>());
        if (j.driven()) Mb += z[5] * n;
    }
}

// node balance rows out[6..17]
template <class T>
void joint_balance(const Joint& j, const Eigen::Matrix3d& Crefa, const Eigen::Matrix3d& Crefb, const T* z, T* out)
{
    typedef V3<T> V;
    typedef M3<T> M;
    V F, Mb;
    joint_reactions(j, Crefa, Crefb, z, F, Mb);
    const M Ca = rotmat(V(geb_v3(z + 9))) * Crefa.cast<T>();
    const V ma = Mb + (Ca * j.r0.cast<T>()).cross(F);
    for (int i = 0; i < 3; ++i) {
        out[6 + i] = F(i);
        out[9 + i] = ma(i);
        out[12 + i] = -F(i);
        out[15 + i] = -Mb(i);
    }
}

}  // namespace rd
