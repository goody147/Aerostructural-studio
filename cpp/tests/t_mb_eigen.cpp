// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026 RotorDyn Studio contributors
//
// t_mb_eigen.cpp - sparse shift-invert eigen solution (modes_sparse) against the dense solution (modes).
//
//   A  clamped beam (flap, lag, torsion and axial modes), shift 0
//   B  rotating beam about its steady state (centrifugal stiffening, Coriolis coupling), shift 0
//   C  shaft with an overhung disk on damped bearings in the frame turning with it (gyroscopic, damped), shift 0
//      and a complex shift between the whirl modes
//   D  beam on a clamp joint with a tip body (joint multipliers among the unknowns), shift 0
//   E  size and time: the shaft of C with 40 to 320 elements
//   F  rigid bodies in a turning frame against closed solutions, both solvers with nine shifts: a blade on a flap or a
//      lag hinge (the list holds its two eigenvalues only, none of the constraints) and a mass on springs, whose
//      frequencies the Coriolis force separates
// For the cases A to E: each sparse eigenvalue against the nearest dense one, no dense eigenvalue nearer to the shift
// than the farthest sparse one is absent, and the eigenvector residual |(K + s D) phi| / (|K phi| + |s D phi|) of the
// full vector rebuilt from the eigenvector, for both solutions. The residual approximates half the relative error of
// a well-conditioned eigenvalue; it shows which solution is accurate when the two differ (case C).
#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdio>
#include <vector>

#include <Eigen/Dense>
#include <Eigen/SparseLU>

#include "core/process.hpp"
#include "mb/dynamics.hpp"

using namespace rd;
typedef std::complex<double> cplx;

static bool all_ok = true;
static void check(const char* what, bool ok) {
    std::printf("  %-78s %s\n", what, ok ? "OK" : "FAIL");
    all_ok = all_ok && ok;
}

static double seconds_since(std::chrono::steady_clock::time_point t0) {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

struct Compare {
    double eig = 0.0;          // largest relative difference to the nearest dense eigenvalue
    int absent = 0;            // dense eigenvalues inside the radius of the sparse set without a sparse match
    double resid = 0.0;        // largest eigenvector residual of the sparse solution
    double resid_dense = 0.0;  // the same for the dense eigenpairs inside the radius
};

// residual of the eigenpair (s, x), x at the rate unknowns
static double residual(const Model& m, const Eigen::SparseMatrix<cplx>& Kc, const Eigen::SparseMatrix<cplx>& Dc,
                       const Eigen::SparseLU<Eigen::SparseMatrix<cplx>, Eigen::COLAMDOrdering<int>>& lu, cplx sigma,
                       const std::vector<int>& rate_dofs, const Eigen::VectorXcd& x, cplx s) {
    Eigen::VectorXcd xe = Eigen::VectorXcd::Zero(m.ndof);
    for (size_t j = 0; j < rate_dofs.size(); ++j) xe[rate_dofs[j]] = x[j];
    const Eigen::VectorXcd rhs = Dc * xe;
    const Eigen::VectorXcd phi = (sigma - s) * lu.solve(rhs);
    const Eigen::VectorXcd Kp = Kc * phi, Dp = s * (Dc * phi);
    return (Kp + Dp).norm() / (Kp.norm() + Dp.norm());
}

// full eigenvector phi from the components x at the rate unknowns: phi = (sigma - s) (K + sigma D)^-1 D E x
static Compare compare(const Model& m, const Vec& y, const Vec& yd, double lam, const Modes& sp, const Modes& dn,
                       cplx sigma, double match = 1e-8) {
    Compare c;
    double radius = 0.0;
    for (const cplx& s : sp.s) radius = std::max(radius, std::abs(s - sigma));
    std::vector<char> used(sp.s.size(), 0);
    for (const cplx& s : sp.s) {
        double d = 1e300;
        for (const cplx& t : dn.s) d = std::min(d, std::abs(s - t));
        c.eig = std::max(c.eig, d / std::abs(s));
    }
    for (const cplx& t : dn.s) {
        if (std::abs(t - sigma) > radius * (1.0 - 1e-8)) continue;
        double d = 1e300;
        for (const cplx& s : sp.s) d = std::min(d, std::abs(s - t));
        if (d > match * std::abs(t)) ++c.absent;
    }
    Eigen::SparseMatrix<double> K, D;
    linearize(m, y, yd, lam, K, D);
    typedef Eigen::SparseMatrix<cplx> SpC;
    SpC A = K.cast<cplx>() + sigma * D.cast<cplx>();
    A.makeCompressed();
    Eigen::SparseLU<SpC, Eigen::COLAMDOrdering<int>> lu(A);
    const SpC Kc = K.cast<cplx>(), Dc = D.cast<cplx>();
    for (size_t k = 0; k < sp.s.size(); ++k)
        c.resid = std::max(c.resid, residual(m, Kc, Dc, lu, sigma, sp.rate_dofs, sp.shape.col(k), sp.s[k]));
    for (size_t k = 0; k < dn.s.size(); ++k)
        if (std::abs(dn.s[k] - sigma) <= radius * (1.0 - 1e-8))
            c.resid_dense =
                std::max(c.resid_dense, residual(m, Kc, Dc, lu, sigma, dn.rate_dofs, dn.shape.col(k), dn.s[k]));
    return c;
}

static void report(const char* name, const Modes& sp, const Compare& c, double t_sparse, double t_dense) {
    std::printf("   %-20s %3zu modes, %3d converged, %4d operator applications, %.3f s (dense %.2f s); difference "
                "to dense %.1e, absent %d; eigenvector residual sparse %.1e, dense %.1e\n",
                name, sp.s.size(), sp.nconv, sp.nops, t_sparse, t_dense, c.eig, c.absent, c.resid, c.resid_dense);
}

// tol: limit of the difference to dense and of the residual of the sparse solution
static bool good(const Modes& sp, const Compare& c, int nev, double tol) {
    return sp.nconv == nev && c.eig < tol && c.absent == 0 && c.resid < tol;
}

// run both solvers on one state and compare
static bool case_run(const char* name, const Model& m, const Vec& y, const Vec& yd, double lam, int nev, cplx sigma,
                     double tol = 1e-10, double* resid = nullptr, double* resid_dense = nullptr) {
    auto t0 = std::chrono::steady_clock::now();
    const Modes dn = modes(m, y, yd, lam, sigma.real());
    const double td = seconds_since(t0);
    t0 = std::chrono::steady_clock::now();
    const Modes sp = modes_sparse(m, y, yd, lam, nev, sigma);
    const double ts = seconds_since(t0);
    // a complex shift: the dense set was computed with its real part; the nearest eigenvalues are the same values
    const Compare c = compare(m, y, yd, lam, sp, dn, sigma, std::max(tol, 1e-8));
    report(name, sp, c, ts, td);
    if (resid) *resid = c.resid;
    if (resid_dense) *resid_dense = c.resid_dense;
    return good(sp, c, nev, tol);
}

static Model cantilever(int n, const Section& s) {
    Model m;
    const int root = m.add_node(Eigen::Vector3d::Zero()), tip = m.add_node(Eigen::Vector3d(1, 0, 0));
    m.nodes[root].fixed = true;
    m.add_beam(root, tip, n, Eigen::Vector3d::UnitY(), s);
    m.number();
    return m;
}

static Model rotor(double W, int n) {
    const double L = 1.0, EI = 6.44e4, mu = 15.4, id = 2.41e-3, md = 20.0, Jp = 0.4, Jd = 0.2, kb = 1e7, cb = 1e3;
    Model m;
    const int a = m.add_node(Eigen::Vector3d::Zero()), b = m.add_node(Eigen::Vector3d(L, 0.0, 0.0));
    const std::vector<int> ids =
        m.add_beam(a, b, n, Eigen::Vector3d::UnitY(), Section::diagonal(4.1e8, 1e12, 1e12, 5e4, EI, EI, mu, id, id));
    m.add_rigid_body(ids[3 * n / 10], md, Eigen::Vector3d::Zero(), Eigen::Vector3d(Jp, Jd, Jd).asDiagonal());
    Mat6 K0 = Mat6::Zero(), K1 = Mat6::Zero(), C = Mat6::Zero();
    K0.diagonal() << 1e9, kb, kb, 1e5, 0.0, 0.0;
    K1.diagonal() << 0.0, kb, kb, 0.0, 0.0, 0.0;
    C.diagonal() << 0.0, cb, cb, 0.0, 0.0, 0.0;
    m.add_spring(-1, a, K0, C, Eigen::Matrix3d::Identity(), true);
    m.add_spring(-1, b, K1, C, Eigen::Matrix3d::Identity(), true);
    m.wa = Eigen::Vector3d(W, 0.0, 0.0);
    m.number();
    return m;
}

int main() {
    rd::start_process();
    const auto t_start = std::chrono::steady_clock::now();
    std::printf("A  clamped beam, 40 elements, EI 100 / 400, GJ 100, EA 1e9\n");
    {
        const Model m = cantilever(40, Section::diagonal(1e9, 1e9, 1e9, 100.0, 100.0, 400.0, 1.0, 1e-6, 1e-6));
        const Vec y = Vec::Zero(m.ndof);
        check("24 modes nearest to 0 equal the dense ones (1e-10), eigenvectors (1e-10)",
              case_run("shift 0", m, y, y, 0.0, 24, 0.0));
    }
    std::printf("B  rotating beam (Omega 50 rad/s about its steady state), 40 elements\n");
    {
        Model m = cantilever(40, Section::diagonal(1e9, 1e9, 1e9, 100.0, 100.0, 100.0, 1.0, 1e-6, 1e-6));
        m.wa = Eigen::Vector3d(0, 0, 50.0);
        Vec y = Vec::Zero(m.ndof);
        Newton nw;
        nw.solve_static(m, y, 0.0);
        check("24 modes nearest to 0 equal the dense ones, eigenvectors",
              case_run("shift 0", m, y, Vec::Zero(m.ndof), 0.0, 24, 0.0));
    }
    std::printf("C  shaft with an overhung disk on damped bearings, frame turning at 1000 rad/s, 40 elements\n");
    {
        const Model m = rotor(1000.0, 40);
        Vec y = Vec::Zero(m.ndof);
        Newton nw;
        nw.solve_static(m, y, 1.0);
        const Vec z = Vec::Zero(m.ndof);
        // the dense solution loses accuracy on this non-normal, gyroscopic and damped operator: compared within 1e-6,
        // and the residuals decide which solution is accurate
        double r0, rd0, r1, rd1, r2, rd2;
        check("40 modes nearest to 0: dense ones within 1e-6, sparse residual below 1e-6",
              case_run("shift 0", m, y, z, 1.0, 40, 0.0, 1e-6, &r0, &rd0));
        check("8 modes nearest to 2000i rad/s: the same",
              case_run("shift 2000i", m, y, z, 1.0, 8, cplx(0.0, 2000.0), 1e-6, &r1, &rd1));
        check("8 modes nearest to -300 + 4000i rad/s: the same",
              case_run("shift -300 + 4000i", m, y, z, 1.0, 8, cplx(-300.0, 4000.0), 1e-6, &r2, &rd2));
        check("sparse residuals below 1e-8 and below the dense residuals",
              std::max({r0, r1, r2}) < 1e-8 && r0 < rd0 && r1 < rd1 && r2 < rd2);
    }
    std::printf("D  beam on a clamp joint (20 elements) with a tip body, joint multipliers among the unknowns\n");
    {
        Model m;
        const int a = m.add_node(Eigen::Vector3d::Zero()), b = m.add_node(Eigen::Vector3d(1, 0, 0));
        m.add_beam(a, b, 20, Eigen::Vector3d::UnitY(),
                   Section::diagonal(1e7, 1e7, 1e7, 1e3, 1e3, 2e3, 2.0, 1e-4, 1e-4));
        m.add_rigid_body(b, 0.5, Eigen::Vector3d(0.05, 0.02, 0.0), Eigen::Vector3d(1e-3, 2e-3, 3e-3).asDiagonal());
        m.add_joint(JOINT_CLAMP, -1, a);
        m.number();
        const Vec y = Vec::Zero(m.ndof);
        check("20 modes nearest to 0 equal the dense ones, eigenvectors", case_run("shift 0", m, y, y, 0.0, 20, 0.0));
    }
    std::printf("E  size and time: shaft of C at 1000 rad/s, 40 modes nearest to 0\n");
    {
        double worst = 0.0;
        for (int n : {40, 80, 160, 320}) {
            const Model m = rotor(1000.0, n);
            Vec y = Vec::Zero(m.ndof);
            Newton nw;
            nw.solve_static(m, y, 1.0);
            const Vec z = Vec::Zero(m.ndof);
            auto t0 = std::chrono::steady_clock::now();
            const Modes sp = modes_sparse(m, y, z, 1.0, 40, 0.0);
            const double ts = seconds_since(t0);
            double td = -1.0;
            Compare c;
            if (n <= 80) {
                t0 = std::chrono::steady_clock::now();
                const Modes dn = modes(m, y, z, 1.0);
                td = seconds_since(t0);
                c = compare(m, y, z, 1.0, sp, dn, 0.0, 1e-6);
                worst = std::max(worst, c.eig);
                if (!good(sp, c, 40, 1e-6)) worst = 1.0;
            }
            std::printf("   %3d elements, %5d unknowns, %4zu rate unknowns: sparse %.3f s, %d converged, %d operator "
                        "applications",
                        n, m.ndof, sp.rate_dofs.size(), ts, sp.nconv, sp.nops);
            if (td >= 0.0)
                std::printf("; dense %.2f s, difference %.1e; residual sparse %.1e, dense %.1e\n", td, c.eig, c.resid,
                            c.resid_dense);
            else
                std::printf("\n");
            if (sp.nconv != 40) worst = 1.0;
        }
        check("all sizes converged; dense comparisons within 1e-6", worst < 1e-6);
    }
    std::printf("F  rigid bodies in a turning frame, closed solutions\n");
    {
        // a uniform blade of the length L on a hinge at the radius e: flap W sqrt(1 + 3 e / 2 L), lag W sqrt(3 e / 2 L)
        const double e = 0.2, L = 3.8, M = 19.0, W = 36.65;
        double off = 0.0;
        int extra = 0, least = 100;
        for (bool flap : {true, false})
            for (double shift : {0.0, 1.0, 10.0, 30.0, 1000.0, -1.0, -100.0, -1e4, -5e5})
                for (bool sparse : {false, true}) {
                    Model m;
                    const int n = m.add_node(Eigen::Vector3d(e, 0, 0));
                    m.add_rigid_body(n, M, Eigen::Vector3d(L / 2, 0, 0),
                                     Eigen::Vector3d(0.0, M * L * L / 12, M * L * L / 12).asDiagonal());
                    m.add_joint(JOINT_REVOLUTE, -1, n, flap ? Eigen::Vector3d::UnitY() : Eigen::Vector3d::UnitZ());
                    m.wa = Eigen::Vector3d(0, 0, W);
                    m.number();
                    Vec y = Vec::Zero(m.ndof);
                    Newton nw;
                    nw.solve_static(m, y, 1.0);
                    const Vec z = Vec::Zero(m.ndof);
                    const Modes md = sparse ? modes_sparse(m, y, z, 1.0, 10, shift) : modes(m, y, z, 1.0, shift);
                    const double w = W * std::sqrt((flap ? 1.0 : 0.0) + 1.5 * e / L);
                    int found = 0;
                    for (const cplx& s : md.s) {
                        const double d = std::min(std::abs(s - cplx(0, w)), std::abs(s + cplx(0, w)));
                        if (d < 1e-2 * w) {
                            ++found;
                            off = std::max(off, d / std::max(w, std::fabs(shift)));  // the errors grow with the shift
                        } else {
                            ++extra;
                        }
                    }
                    least = std::min(least, found);
                }
        std::printf("   blade on a hinge: largest difference %.1e of the eigenvalue or the shift, %d values of the "
                    "constraints\n", off, extra);
        check("flap and lag of a blade on a hinge, and no value of the constraints",
              off < 1e-6 && extra == 0 && least == 2);
        // a mass on equal springs, W0 at rest: in the frame |W0 - W| and W0 + W, along the axis W0
        const double W0 = 60.0, Wf = 20.0;
        off = 0.0;
        for (double shift : {0.0, -10.0})
            for (bool sparse : {false, true}) {
                Model m;
                const int n = m.add_node(Eigen::Vector3d::Zero());
                m.add_rigid_body(n, 2.0, Eigen::Vector3d::Zero(), Eigen::Vector3d(0.01, 0.01, 0.01).asDiagonal());
                Mat6 K0 = Mat6::Zero();
                K0.diagonal() << 2 * W0 * W0, 2 * W0 * W0, 2 * W0 * W0, 1e4, 1e4, 1e4;
                m.add_spring(-1, n, K0, Mat6::Zero(), Eigen::Matrix3d::Identity(), false);
                m.wa = Eigen::Vector3d(0, 0, Wf);
                m.number();
                const Vec y = Vec::Zero(m.ndof);
                const Modes md = sparse ? modes_sparse(m, y, y, 1.0, 6, shift) : modes(m, y, y, 1.0, shift);
                for (double w : {W0 - Wf, W0, W0 + Wf}) {
                    double d = 1e300;
                    for (const cplx& s : md.s) d = std::min(d, std::abs(s - cplx(0, w)) / w);
                    off = std::max(off, d);
                }
            }
        std::printf("   mass on springs: largest relative difference %.1e\n", off);
        check("a mass on springs: the frequencies differ by twice the speed of the frame", off < 1e-9);
    }
    std::printf("total %.1f s\n%s\n", seconds_since(t_start), all_ok ? "ALL OK" : "SOME CHECKS FAILED");
    return all_ok ? 0 : 1;
}
