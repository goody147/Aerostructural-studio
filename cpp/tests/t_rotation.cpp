// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026 RotorDyn Studio contributors
//
// t_rotation.cpp - checks of the rotation library: orthogonality, log(exp) = identity, the tangent operators against
// central differences, their inverses, and the dual-number derivatives of C(theta) on both sides of the series switch.
#include <cstdio>
#include <random>

#include <Eigen/Dense>

#include "core/process.hpp"
#include "core/rotation.hpp"

using namespace rd;
typedef Eigen::Vector3d V;
typedef Eigen::Matrix3d M;

static double worst = 0.0;
static void check(const char* what, double err, double tol) {
    std::printf("%-60s %10.2e  %s\n", what, err, err <= tol ? "ok" : "FAIL");
    if (err > tol) worst = 1.0;
}

int main() {
    rd::start_process();
    std::mt19937 gen(7);
    std::uniform_real_distribution<double> U(-1.0, 1.0);
    const double angles[] = {0.0, 1e-9, 1e-4, 0.0999, 0.1001, 0.5, 1.5, 2.5, 3.0};
    double e_orth = 0, e_log = 0, e_jl = 0, e_jr = 0, e_inv = 0, e_dual = 0;
    for (double ang : angles) {
        for (int k = 0; k < 20; ++k) {
            V n(U(gen), U(gen), U(gen));
            n.normalize();
            const V th = ang * n;
            const M C = rotmat(th);
            e_orth = std::max(e_orth, (C.transpose() * C - M::Identity()).norm() + std::fabs(C.determinant() - 1.0));
            if (ang < 3.0) e_log = std::max(e_log, (logmap(C) - th).norm());
            // J_l: C(th + eps d) C(th)^T = I + eps skew(J_l d)
            const double eps = 1e-6;
            for (int j = 0; j < 3; ++j) {
                V d = V::Zero();
                d(j) = 1.0;
                const M Dp = rotmat(V(th + eps * d)), Dm = rotmat(V(th - eps * d));
                const M Ws = (Dp - Dm) / (2 * eps) * C.transpose();   // skew(J_l d)
                const M Wm = C.transpose() * (Dp - Dm) / (2 * eps);   // skew(J_r d)
                e_jl = std::max(e_jl, (vee_skew(Ws) - jac_left(th) * d).norm());
                e_jr = std::max(e_jr, (vee_skew(Wm) - jac_right(th) * d).norm());
            }
            if (ang < 3.0)
                e_inv = std::max(e_inv, (jac_left(th) * jac_left_inv(th) - M::Identity()).norm() +
                                            (jac_right(th) * jac_right_inv(th) - M::Identity()).norm());
            // dual derivative of C(theta) against central differences
            typedef Dual<3> D3;
            V3<D3> thd;
            for (int j = 0; j < 3; ++j) thd(j) = D3(th(j), j);
            const M3<D3> Cd = rotmat(thd);
            for (int j = 0; j < 3; ++j) {
                V d = V::Zero();
                d(j) = 1.0;
                const M fd = (rotmat(V(th + eps * d)) - rotmat(V(th - eps * d))) / (2 * eps);
                for (int a = 0; a < 3; ++a)
                    for (int b = 0; b < 3; ++b) e_dual = std::max(e_dual, std::fabs(Cd(a, b).d[j] - fd(a, b)));
            }
        }
    }
    check("C^T C = I and det C = 1", e_orth, 1e-14);
    check("log(C(theta)) = theta for |theta| < 3", e_log, 1e-12);
    check("J_l against central differences", e_jl, 1e-8);
    check("J_r against central differences", e_jr, 1e-8);
    check("J_l J_l^-1 = I and J_r J_r^-1 = I", e_inv, 1e-12);
    check("dual derivative of C against central differences", e_dual, 1e-8);
    // log of a dual rotation: d/deps log(C(theta) C(eps d)) at eps = 0 equals J_r^-1(theta) d
    double e_logd = 0.0;
    for (int k = 0; k < 20; ++k) {
        V th(U(gen), U(gen), U(gen));
        th *= 1.2;
        typedef Dual<3> D3;
        V3<D3> ed;
        for (int j = 0; j < 3; ++j) ed(j) = D3(0.0, j);
        const M3<D3> Q = rotmat(V(th)).cast<D3>() * rotmat(ed);
        const V3<D3> lg = logmap(Q);
        const M Jinv = jac_right_inv(th);
        for (int a = 0; a < 3; ++a)
            for (int j = 0; j < 3; ++j) e_logd = std::max(e_logd, std::fabs(lg(a).d[j] - Jinv(a, j)));
    }
    check("dual derivative of log(C(theta) C(eps)) = J_r^-1(theta)", e_logd, 1e-12);
    std::printf("%s\n", worst == 0.0 ? "ALL OK" : "SOME CHECKS FAILED");
    return worst == 0.0 ? 0 : 1;
}
