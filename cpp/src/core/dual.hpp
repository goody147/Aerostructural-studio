/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * dual.hpp - forward-mode dual numbers with a fixed number N of derivative directions. An element residual written
 * once as a template on its scalar type returns its exact Jacobian when evaluated with Dual<N>: the value part is the
 * residual and the derivative parts are the columns of the Jacobian for the seeded unknowns. The binary operators
 * write their result directly (no copy of an operand) with the same floating-point operations as the compound
 * assignments, so both forms give identical bits.
 */
#pragma once

#include <array>
#include <cmath>
#include <limits>

#include <Eigen/Core>

namespace rd {

template <int N>
struct Dual {
    double v;
    std::array<double, N> d;

    struct NoInit {};
    explicit Dual(NoInit) {}  // uninitialized, for results that set every part
    Dual() : v(0.0) { d.fill(0.0); }
    Dual(double x) : v(x) { d.fill(0.0); }  // implicit: constants mix freely with duals
    Dual(double x, int k, double seed = 1.0) : v(x) {
        d.fill(0.0);
        d[k] = seed;
    }

    Dual& operator+=(const Dual& b) {
        v += b.v;
        for (int i = 0; i < N; ++i) d[i] += b.d[i];
        return *this;
    }
    Dual& operator-=(const Dual& b) {
        v -= b.v;
        for (int i = 0; i < N; ++i) d[i] -= b.d[i];
        return *this;
    }
    Dual& operator*=(const Dual& b) {
        for (int i = 0; i < N; ++i) d[i] = d[i] * b.v + v * b.d[i];
        v *= b.v;
        return *this;
    }
    Dual& operator/=(const Dual& b) {
        const double inv = 1.0 / b.v, q = v * inv;
        for (int i = 0; i < N; ++i) d[i] = (d[i] - q * b.d[i]) * inv;
        v = q;
        return *this;
    }
};

template <int N> inline Dual<N> operator+(const Dual<N>& a, const Dual<N>& b) {
    Dual<N> r{typename Dual<N>::NoInit{}};
    r.v = a.v + b.v;
    for (int i = 0; i < N; ++i) r.d[i] = a.d[i] + b.d[i];
    return r;
}
template <int N> inline Dual<N> operator-(const Dual<N>& a, const Dual<N>& b) {
    Dual<N> r{typename Dual<N>::NoInit{}};
    r.v = a.v - b.v;
    for (int i = 0; i < N; ++i) r.d[i] = a.d[i] - b.d[i];
    return r;
}
template <int N> inline Dual<N> operator*(const Dual<N>& a, const Dual<N>& b) {
    Dual<N> r{typename Dual<N>::NoInit{}};
    for (int i = 0; i < N; ++i) r.d[i] = a.d[i] * b.v + a.v * b.d[i];
    r.v = a.v * b.v;
    return r;
}
template <int N> inline Dual<N> operator/(const Dual<N>& a, const Dual<N>& b) {
    Dual<N> r{typename Dual<N>::NoInit{}};
    const double inv = 1.0 / b.v, q = a.v * inv;
    for (int i = 0; i < N; ++i) r.d[i] = (a.d[i] - q * b.d[i]) * inv;
    r.v = q;
    return r;
}
template <int N> inline Dual<N> operator+(Dual<N> a, double b) { a.v += b; return a; }
template <int N> inline Dual<N> operator+(double b, Dual<N> a) { a.v += b; return a; }
template <int N> inline Dual<N> operator-(Dual<N> a, double b) { a.v -= b; return a; }
template <int N> inline Dual<N> operator-(double b, const Dual<N>& a) {
    Dual<N> r{typename Dual<N>::NoInit{}};
    r.v = b - a.v;
    for (int i = 0; i < N; ++i) r.d[i] = -a.d[i];
    return r;
}
template <int N> inline Dual<N> operator*(const Dual<N>& a, double b) {
    Dual<N> r{typename Dual<N>::NoInit{}};
    r.v = a.v * b;
    for (int i = 0; i < N; ++i) r.d[i] = a.d[i] * b;
    return r;
}
template <int N> inline Dual<N> operator*(double b, const Dual<N>& a) { return a * b; }
template <int N> inline Dual<N> operator/(const Dual<N>& a, double b) { return a * (1.0 / b); }
template <int N> inline Dual<N> operator/(double b, const Dual<N>& a) {
    Dual<N> r{typename Dual<N>::NoInit{}};
    r.v = b / a.v;
    const double f = -r.v / a.v;
    for (int i = 0; i < N; ++i) r.d[i] = f * a.d[i];
    return r;
}
template <int N> inline Dual<N> operator-(const Dual<N>& a) {
    Dual<N> r{typename Dual<N>::NoInit{}};
    r.v = -a.v;
    for (int i = 0; i < N; ++i) r.d[i] = -a.d[i];
    return r;
}
template <int N> inline Dual<N> operator+(const Dual<N>& a) { return a; }

template <int N> inline bool operator<(const Dual<N>& a, const Dual<N>& b) { return a.v < b.v; }
template <int N> inline bool operator>(const Dual<N>& a, const Dual<N>& b) { return a.v > b.v; }
template <int N> inline bool operator<=(const Dual<N>& a, const Dual<N>& b) { return a.v <= b.v; }
template <int N> inline bool operator>=(const Dual<N>& a, const Dual<N>& b) { return a.v >= b.v; }
template <int N> inline bool operator==(const Dual<N>& a, const Dual<N>& b) { return a.v == b.v; }
template <int N> inline bool operator!=(const Dual<N>& a, const Dual<N>& b) { return a.v != b.v; }
template <int N> inline bool operator<(const Dual<N>& a, double b) { return a.v < b; }
template <int N> inline bool operator>(const Dual<N>& a, double b) { return a.v > b; }
template <int N> inline bool operator<(double a, const Dual<N>& b) { return a < b.v; }
template <int N> inline bool operator>(double a, const Dual<N>& b) { return a > b.v; }

// chain rule helper: f(a) with f'(a) = df
template <int N> inline Dual<N> chain(const Dual<N>& a, double f, double df) {
    Dual<N> r{typename Dual<N>::NoInit{}};
    r.v = f;
    for (int i = 0; i < N; ++i) r.d[i] = df * a.d[i];
    return r;
}
template <int N> inline Dual<N> sqrt(const Dual<N>& a) {
    const double s = std::sqrt(a.v);
    return chain(a, s, 0.5 / s);
}
template <int N> inline Dual<N> sin(const Dual<N>& a) { return chain(a, std::sin(a.v), std::cos(a.v)); }
template <int N> inline Dual<N> cos(const Dual<N>& a) { return chain(a, std::cos(a.v), -std::sin(a.v)); }
template <int N> inline Dual<N> tan(const Dual<N>& a) {
    const double t = std::tan(a.v);
    return chain(a, t, 1.0 + t * t);
}
template <int N> inline Dual<N> exp(const Dual<N>& a) {
    const double e = std::exp(a.v);
    return chain(a, e, e);
}
template <int N> inline Dual<N> log(const Dual<N>& a) { return chain(a, std::log(a.v), 1.0 / a.v); }
template <int N> inline Dual<N> acos(const Dual<N>& a) {
    return chain(a, std::acos(a.v), -1.0 / std::sqrt(1.0 - a.v * a.v));
}
template <int N> inline Dual<N> atan(const Dual<N>& a) {
    return chain(a, std::atan(a.v), 1.0 / (1.0 + a.v * a.v));
}
template <int N> inline Dual<N> tanh(const Dual<N>& a) {
    const double t = std::tanh(a.v);
    return chain(a, t, 1.0 - t * t);
}
template <int N> inline Dual<N> log1p(const Dual<N>& a) { return chain(a, std::log1p(a.v), 1.0 / (1.0 + a.v)); }
template <int N> inline Dual<N> pow(const Dual<N>& a, double p) {
    const double f = std::pow(a.v, p);
    return chain(a, f, p * f / a.v);
}
template <int N> inline Dual<N> abs(const Dual<N>& a) { return a.v < 0.0 ? -a : a; }
template <int N> inline Dual<N> fabs(const Dual<N>& a) { return abs(a); }
template <int N> inline Dual<N> atan2(const Dual<N>& y, const Dual<N>& x) {
    Dual<N> r{typename Dual<N>::NoInit{}};
    r.v = std::atan2(y.v, x.v);
    const double q = 1.0 / (x.v * x.v + y.v * y.v);
    for (int i = 0; i < N; ++i) r.d[i] = (x.v * y.d[i] - y.v * x.d[i]) * q;
    return r;
}

// value of a scalar, for double and Dual alike
inline double value(double x) { return x; }
template <int N> inline double value(const Dual<N>& x) { return x.v; }

}  // namespace rd

namespace Eigen {
template <int N>
struct NumTraits<rd::Dual<N>> {
    typedef rd::Dual<N> Real;
    typedef rd::Dual<N> NonInteger;
    typedef rd::Dual<N> Nested;
    typedef rd::Dual<N> Literal;
    enum {
        IsComplex = 0,
        IsInteger = 0,
        IsSigned = 1,
        RequireInitialization = 1,
        ReadCost = 1,
        AddCost = N + 1,
        MulCost = 2 * N + 1
    };
    static inline Real epsilon() { return Real(std::numeric_limits<double>::epsilon()); }
    static inline Real dummy_precision() { return Real(1e-12); }
    static inline Real highest() { return Real(std::numeric_limits<double>::max()); }
    static inline Real lowest() { return Real(-std::numeric_limits<double>::max()); }
    static inline int digits10() { return 15; }
    static inline int digits() { return 53; }
};
}  // namespace Eigen
