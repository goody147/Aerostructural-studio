/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * rotary_load.hpp - speed-dependent torque about an axis between two nodes (or a node and the a frame): a
 * dynamometer, a propeller or rotor torque, a viscous bearing or windage drag, and a torque given against time.
 *
 *     Omega = n . (w_b - w_a),   T = lam T0(t) - (c1 Omega + c2 Omega |Omega|),   n = C_a n0,
 *
 * with w the angular velocities of the nodes relative to the a frame, T0 the applied torque (lam: load factor) and n0
 * the axis in the initial global axes, turning with node a (fixed in the a frame when node a is the a frame). The
 * moment T n acts on node b and -T n on
 * node a. Only angular velocities enter, so the relative rotation of the nodes is unlimited; a spring-damper whose
 * rotation is the logarithm of the relative rotation (spring.hpp) cannot be used between a spinning node and the
 * ground beyond half a revolution. The equations are balance-type equations, evaluated at the generalized-alpha point.
 */
#pragma once

#include <functional>

#include <Eigen/Core>

#include "core/rotation.hpp"
#include "elem/geb_beam.hpp"

namespace rd {

struct RotaryLoad {
    int na = -1, nb = -1;                              // na < 0: the a frame
    Eigen::Vector3d n0 = Eigen::Vector3d::UnitX();     // unit axis, initial global axes
    double c1 = 0.0, c2 = 0.0;                         // speed-dependent part -(c1 Omega + c2 Omega |Omega|)
    std::function<double(double)> torque;              // applied torque T0 against time (none by default)
};

// residual rows (12): node a [force, moment], node b [force, moment] (balance residual = internal - applied);
// z, zd: [uhat_a, dthhat_a, uhat_b, dthhat_b] and their rates at the generalized-alpha point. T0: applied torque at the
// time of the equations, times the load factor. Om and Tq receive the relative speed and the torque, if given.
template <class T>
void rotary_load_residual(const RotaryLoad& L, const Eigen::Matrix3d& Crefa, const T* z, const T* zd, double T0, T* out,
                          T* Om = nullptr, T* Tq = nullptr)
{
    typedef V3<T> V;
    const V tha = geb_v3(z + 3), thb = geb_v3(z + 9), thad = geb_v3(zd + 3), thbd = geb_v3(zd + 9);
    const V n = rotmat(tha) * (Crefa * L.n0).cast<T>();
    const V wan = jac_left(tha) * thad, wbn = jac_left(thb) * thbd;
    const T W = n.dot(wbn - wan);
    using std::abs;
    T Tl = -(L.c1 * W + L.c2 * W * abs(W));
    if (T0 != 0.0) Tl = Tl + T0;
    for (int i = 0; i < 3; ++i) {
        out[i] = out[i + 6] = T(0.0);
        out[i + 3] = Tl * n(i);
        out[i + 9] = -Tl * n(i);
    }
    if (Om) *Om = W;
    if (Tq) *Tq = Tl;
}

}  // namespace rd
