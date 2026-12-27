/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * rotation.hpp - finite rotations parameterized by the rotation vector theta (angle phi = |theta|), written as
 * templates on the scalar type so that the same code gives values (double) and exact derivatives (Dual<N>).
 *
 *   C(theta)      = I + a S + b S^2                    rotation matrix, S = skew(theta)
 *   J_l(theta)    = I + b S + c S^2                    spatial angular velocity w_s = J_l theta'
 *   J_r(theta)    = I - b S + c S^2 = C^T J_l          material angular velocity w_m = J_r theta'
 *   J_l^-1        = I - S/2 + e S^2,  J_r^-1 = I + S/2 + e S^2
 *   a = sin(phi)/phi, b = (1-cos(phi))/phi^2, c = (phi-sin(phi))/phi^3, e = (1-(phi/2)cot(phi/2))/phi^2
 *
 * The coefficients are evaluated from phi^2 with series below phi = 0.1, so that values and derivatives stay smooth at
 * theta = 0, where incremental rotations start in every step. logmap returns the rotation vector of a rotation matrix
 * and is used only for relative rotations well below pi.
 */
#pragma once

#include <cmath>
#include <stdexcept>

#include <Eigen/Core>

#include "core/dual.hpp"

namespace rd {

constexpr double kPi = 3.14159265358979323846;

template <class T> using V3 = Eigen::Matrix<T, 3, 1>;
template <class T> using M3 = Eigen::Matrix<T, 3, 3>;

template <class T>
inline M3<T> skew(const V3<T>& a) {
    M3<T> s;
    s << T(0.0), -a(2), a(1),
         a(2), T(0.0), -a(0),
        -a(1), a(0), T(0.0);
    return s;
}

// axial vector of the skew-symmetric part of A
template <class T>
inline V3<T> vee_skew(const M3<T>& A) {
    return V3<T>(0.5 * (A(2, 1) - A(1, 2)), 0.5 * (A(0, 2) - A(2, 0)), 0.5 * (A(1, 0) - A(0, 1)));
}

template <class T>
struct RotCoefs {
    T a, b, c, e;
};

template <class T>
inline RotCoefs<T> rot_coefs(const T& p2) {
    using std::cos;
    using std::sin;
    using std::sqrt;
    RotCoefs<T> k;
    if (value(p2) < 1.0e-2) {
        const T& q = p2;
        k.a = 1.0 - q * (1.0 / 6.0 - q * (1.0 / 120.0 - q * (1.0 / 5040.0 - q * (1.0 / 362880.0))));
        k.b = 0.5 - q * (1.0 / 24.0 - q * (1.0 / 720.0 - q * (1.0 / 40320.0 - q * (1.0 / 3628800.0))));
        k.c = 1.0 / 6.0 - q * (1.0 / 120.0 - q * (1.0 / 5040.0 - q * (1.0 / 362880.0 - q * (1.0 / 39916800.0))));
        k.e = 1.0 / 12.0 + q * (1.0 / 720.0 + q * (1.0 / 30240.0 + q * (1.0 / 1209600.0 + q * (1.0 / 47900160.0))));
    } else {
        const T phi = sqrt(p2);
        const T s = sin(phi), sh = sin(0.5 * phi);
        k.a = s / phi;
        k.b = 2.0 * sh * sh / p2;
        k.c = (phi - s) / (p2 * phi);
        k.e = (1.0 - 0.25 * phi * s / (sh * sh)) / p2;
    }
    return k;
}

template <class T>
inline M3<T> rotmat(const V3<T>& th) {
    const RotCoefs<T> k = rot_coefs(T(th.dot(th)));
    const M3<T> S = skew(th);
    return M3<T>::Identity() + k.a * S + k.b * (S * S);
}

template <class T>
inline M3<T> jac_left(const V3<T>& th) {
    const RotCoefs<T> k = rot_coefs(T(th.dot(th)));
    const M3<T> S = skew(th);
    return M3<T>::Identity() + k.b * S + k.c * (S * S);
}

template <class T>
inline M3<T> jac_right(const V3<T>& th) {
    const RotCoefs<T> k = rot_coefs(T(th.dot(th)));
    const M3<T> S = skew(th);
    return M3<T>::Identity() - k.b * S + k.c * (S * S);
}

template <class T>
inline M3<T> jac_left_inv(const V3<T>& th) {
    const RotCoefs<T> k = rot_coefs(T(th.dot(th)));
    const M3<T> S = skew(th);
    return M3<T>::Identity() - 0.5 * S + k.e * (S * S);
}

template <class T>
inline M3<T> jac_right_inv(const V3<T>& th) {
    const RotCoefs<T> k = rot_coefs(T(th.dot(th)));
    const M3<T> S = skew(th);
    return M3<T>::Identity() + 0.5 * S + k.e * (S * S);
}

// rotation vector of R (angle below pi)
template <class T>
inline V3<T> logmap(const M3<T>& R) {
    using std::atan2;
    using std::sqrt;
    const V3<T> v = vee_skew(R);                                 // sin(phi) n
    const T c = 0.5 * (R(0, 0) + R(1, 1) + R(2, 2) - 1.0);       // cos(phi)
    const T s2 = v.dot(v);
    if (value(c) > 0.0 && value(s2) < 1.0e-4) {                  // asin(s)/s series, phi < 0.01
        const T f = 1.0 + s2 * (1.0 / 6.0 + s2 * (3.0 / 40.0 + s2 * (5.0 / 112.0 + s2 * (35.0 / 1152.0))));
        return f * v;
    }
    if (value(c) < -0.99) throw std::runtime_error("logmap: rotation angle too close to pi");
    const T s = sqrt(s2);
    return (atan2(s, c) / s) * v;
}

}  // namespace rd
