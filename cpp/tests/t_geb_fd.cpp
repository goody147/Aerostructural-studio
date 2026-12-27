// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026 RotorDyn Studio contributors
//
// t_geb_fd.cpp - the dual-number Jacobian of the beam element against central differences of its residual, for
// random states with rotation increments up to 1.5 rad, rotated references, a moving a frame, a fully populated
// section, and nonzero rates. Checks dr/dz (values) and dr/dzd (rates) separately.
#include <cstdio>
#include <random>

#include <Eigen/Dense>

#include "core/process.hpp"
#include "mb/model.hpp"

using namespace rd;
typedef Eigen::Vector3d V;
typedef Eigen::Matrix3d M;
typedef Dual<GEB_NZ> D;

int main() {
    rd::start_process();
    std::mt19937 gen(11);
    std::uniform_real_distribution<double> U(-1.0, 1.0);
    auto rv = [&](double s) { return V(s * U(gen), s * U(gen), s * U(gen)); };
    double worstK = 0.0, worstD = 0.0, worstV = 0.0;
    for (int trial = 0; trial < 12; ++trial) {
        GebElement e;
        e.dL = 0.2 + 0.5 * std::fabs(U(gen));
        e.R0 = rotmat(rv(1.0));
        e.rc = rv(1.0);
        Mat6 A, B;
        for (int i = 0; i < 6; ++i)
            for (int j = 0; j < 6; ++j) {
                A(i, j) = U(gen);
                B(i, j) = U(gen);
            }
        e.S = A * A.transpose() + 0.5 * Mat6::Identity();
        e.Minv = B * B.transpose() + 0.5 * Mat6::Identity();
        e.Cref = rotmat(rv(2.0));
        double z[GEB_NZ], zd[GEB_NZ];
        for (int k = 0; k < GEB_NZ; ++k) {
            z[k] = U(gen);
            zd[k] = U(gen);
        }
        const V dth = rv(trial < 6 ? 0.9 : 1.5 / std::sqrt(3.0));
        for (int i = 0; i < 3; ++i) z[3 + i] = dth(i);
        const M C = rotmat(dth) * e.Cref;
        // node references so that the node rotations differ from C by about 0.2 rad
        const V dl = rv(0.6), dr = rv(0.6);
        for (int i = 0; i < 3; ++i) {
            z[21 + i] = dl(i);
            z[27 + i] = dr(i);
        }
        const M Crl = rotmat(dl).transpose() * C * rotmat(rv(0.12));
        const M Crr = rotmat(dr).transpose() * C * rotmat(rv(0.12));
        const V va = rv(2.0), wa = rv(3.0);

        double r0[GEB_NZ];
        geb_residual<double>(e, Crl, Crr, va, wa, z, zd, r0);
        D zK[GEB_NZ], zdK[GEB_NZ], zD[GEB_NZ], zdD[GEB_NZ], oK[GEB_NZ], oD[GEB_NZ];
        for (int k = 0; k < GEB_NZ; ++k) {
            zK[k] = D(z[k], k);
            zdK[k] = D(zd[k]);
            zD[k] = D(z[k]);
            zdD[k] = D(zd[k], k);
        }
        geb_residual<D>(e, Crl, Crr, va, wa, zK, zdK, oK);
        geb_residual<D>(e, Crl, Crr, va, wa, zD, zdD, oD);
        double maxK = 0.0, maxD = 0.0, errK = 0.0, errD = 0.0;
        for (int i = 0; i < GEB_NZ; ++i) worstV = std::max(worstV, std::fabs(oK[i].v - r0[i]));
        const double h = 1e-6;
        for (int k = 0; k < GEB_NZ; ++k) {
            double zp[GEB_NZ], zm[GEB_NZ], rp[GEB_NZ], rm[GEB_NZ];
            std::copy(z, z + GEB_NZ, zp);
            std::copy(z, z + GEB_NZ, zm);
            zp[k] += h;
            zm[k] -= h;
            geb_residual<double>(e, Crl, Crr, va, wa, zp, zd, rp);
            geb_residual<double>(e, Crl, Crr, va, wa, zm, zd, rm);
            for (int i = 0; i < GEB_NZ; ++i) {
                const double fd = (rp[i] - rm[i]) / (2 * h);
                maxK = std::max(maxK, std::fabs(oK[i].d[k]));
                errK = std::max(errK, std::fabs(oK[i].d[k] - fd));
            }
            std::copy(zd, zd + GEB_NZ, zp);
            std::copy(zd, zd + GEB_NZ, zm);
            zp[k] += h;
            zm[k] -= h;
            geb_residual<double>(e, Crl, Crr, va, wa, z, zp, rp);
            geb_residual<double>(e, Crl, Crr, va, wa, z, zm, rm);
            for (int i = 0; i < GEB_NZ; ++i) {
                const double fd = (rp[i] - rm[i]) / (2 * h);
                maxD = std::max(maxD, std::fabs(oD[i].d[k]));
                errD = std::max(errD, std::fabs(oD[i].d[k] - fd));
            }
        }
        std::printf("trial %2d |dth| %.3f  dr/dz rel.err %.2e   dr/dzd rel.err %.2e\n", trial, dth.norm(), errK / maxK,
                    errD / maxD);
        worstK = std::max(worstK, errK / maxK);
        worstD = std::max(worstD, errD / maxD);
    }
    std::printf("dual value = double residual: max difference %.2e\n", worstV);
    const bool ok = worstK < 1e-7 && worstD < 1e-7 && worstV < 1e-13;
    std::printf("worst relative error: dr/dz %.2e, dr/dzd %.2e  %s\n", worstK, worstD, ok ? "ALL OK" : "FAIL");
    return ok ? 0 : 1;
}
