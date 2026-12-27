// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026 RotorDyn Studio contributors
//
// t_mb_rigid.cpp - rigid bodies, springs and joints against analytic and independent solutions.
//
//   A  torque-free asymmetric body: period of the body angular velocity against Jacobi's elliptic solution; energy and
//      angular momentum
//   B  the same body on a node away from its mass center: uniform motion of the mass center
//   C  two bodies on springs and dampers (offsets, rotated axes, full 6x6 matrices): eigenvalues against an
//      independent small-motion model
//   D  compound pendulum on a revolute joint under gravity: large-amplitude period (complete elliptic integral) and the
//      pivot reaction force and moment along the motion
//   E  heavy symmetric top on a spherical joint: steady precession
//   F  clamp joint between two beams against one continuous beam (static solution, reaction, modes)
//   G  beam spun up by a driven revolute joint in an inertial frame against the steady solution in a turning frame;
//      drive torque against the rate of angular momentum
//   H  shaft with an overhung disk on isotropic damped bearings, solved in the frame turning with it: whirl
//      eigenvalues (sparse eigen solution) against an independent inertial-frame rotordynamics model
//      (tests/ref_rotor_whirl.py)
//   I  rotors spinning in an inertial frame on bearing springs with free relative rotation: a rigid rotor on a ground
//      bearing through 40 turns (the relative rotation passes pi every turn) has constant spin and angular momentum and
//      oscillates laterally at sqrt(k / m); a flexible shaft with two disks on two bearings in a casing beam gives the
//      same time steps from the consistent rates of the sparse solve as from those of the dense solve
//   J  the rotor of H spinning in the inertial frame on bearings with free relative rotation: the eigenvalues of the
//      linearization about the steady spin against those of the turning frame, with both forms of the rigid-body
//      momenta and with the beam momenta in a-frame axes; the measure of asymmetry of the turning parts
//   K  structural damping of beams: a cantilever at rest has the eigenvalues of a damping proportional to the
//      stiffness; the spinning rotor of J with a damped shaft against the turning frame
//   L  beam momenta in a-frame axes: the equations of an element against those of the section-frame form at the same
//      motion; a spinning shaft on two bearings in a frame that moves across its axis (the section-frame form adds a
//      constant force of second order in the step, the a-frame form none); both forms approach one response
//   M  bodies without a rotary inertia: a point mass on a string of no mass (pendulum of large amplitude), a thin rod,
//      and a point mass on a beam against bodies with a vanishing inertia
//
//   t_mb_rigid [reference file of H] [--body]   (--body: comparison run with rigid-body momenta in body axes)
#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdio>
#include <string>
#include <vector>

#include <Eigen/Dense>
#include <Eigen/Eigenvalues>

#include "core/process.hpp"
#include "mb/dynamics.hpp"

using namespace rd;

static bool all_ok = true;
static bool g_spatial = true;  // rigid-body momenta in a-frame axes (default); false: body axes, for comparison
static void check(const char* what, bool ok) {
    if (!g_spatial) {  // comparison run with body-axis momenta: report only
        std::printf("  %-74s %s\n", what, ok ? "(met)" : "(not met)");
        return;
    }
    std::printf("  %-74s %s\n", what, ok ? "OK" : "FAIL");
    all_ok = all_ok && ok;
}

// complete elliptic integral of the first kind, modulus k, by the arithmetic-geometric mean
static double ellipk(double k) {
    double a = 1.0, b = std::sqrt(1.0 - k * k);
    for (int i = 0; i < 60 && std::fabs(a - b) > 1e-16 * a; ++i) {
        const double an = 0.5 * (a + b);
        b = std::sqrt(a * b);
        a = an;
    }
    return kPi / (2.0 * a);
}

static Eigen::Matrix3d Rz(double t) {
    Eigen::Matrix3d R;
    R << std::cos(t), -std::sin(t), 0.0, std::sin(t), std::cos(t), 0.0, 0.0, 0.0, 1.0;
    return R;
}

static Eigen::Vector3d node_pos(const Model& m, const Vec& y, int n) {
    return m.nodes[n].x0 + y.segment<3>(m.nodes[n].dof);
}

// ---------------------------------------------------------------------------------------------------------------- A, B
static const Eigen::Vector3d kIp(1.0, 2.0, 3.0);  // principal inertia about the mass center
static const Eigen::Vector3d kW0(1.0, 0.3, 2.0);  // initial angular velocity, principal axes

static double jacobi_period() {
    const double I1 = kIp[0], I2 = kIp[1], I3 = kIp[2];
    const double E2 = (kIp.array() * kW0.array().square()).sum();            // 2 E
    const double M2 = (kIp.array().square() * kW0.array().square()).sum();   // M^2
    if (M2 <= E2 * I2) throw std::runtime_error("jacobi_period: case not covered");
    const double rate = std::sqrt((I3 - I2) * (M2 - E2 * I1) / (I1 * I2 * I3));
    const double k2 = (I2 - I1) * (E2 * I3 - M2) / ((I3 - I2) * (M2 - E2 * I1));
    return 4.0 * ellipk(std::sqrt(k2)) / rate;
}

struct FreeBody {
    double period = 0, dE = 0, dL = 0, dp = 0, dxcg = 0, its = 0;
};

static FreeBody free_body(int steps_per_period, const Eigen::Vector3d& c, const Eigen::Vector3d& vcg) {
    const double T = jacobi_period();
    Model m;
    const int n = m.add_node(Eigen::Vector3d::Zero());
    const double mass = 2.0;
    const Eigen::Matrix3d Q = rotmat(Eigen::Vector3d(0.4, -0.3, 0.5));
    m.add_rigid_body(n, mass, c, Q * kIp.asDiagonal() * Q.transpose());
    m.bodies[0].spatial = g_spatial;
    m.number();
    const RigidBody& b = m.bodies[0];
    const Eigen::Vector3d w = Q * kW0, vO = vcg - w.cross(c);
    Vec y = Vec::Zero(m.ndof), yd = Vec::Zero(m.ndof);
    Vec6 VW;
    VW << vO, w;
    y.segment<6>(b.dof) = b.Mass * VW;
    consistent_rates(m, y, 1.0, yd);
    const double E0 = kinetic_energy(m, y);
    const Eigen::Vector3d L0 = angular_momentum(m, y), p0 = linear_momentum(m, y), xcg0 = c;
    GenAlpha ga(T / steps_per_period, 1.0);
    const int nsteps = int(5.5 * steps_per_period);
    std::vector<double> up;
    double w1_prev = kW0[0];
    FreeBody r;
    long its = 0;
    for (int s = 1; s <= nsteps; ++s) {
        const NewtonResult nr = ga.step(m, y, yd, 1.0);
        if (!nr.converged) throw std::runtime_error("free_body: no convergence");
        its += nr.iters;
        Vec6 Z = y.segment<6>(b.dof);
        if (b.spatial) {
            const Eigen::Matrix3d Rt = node_rotation(m, y, n).transpose();
            Z << Rt * Z.head<3>(), Rt * Z.tail<3>();
        }
        const Vec6 ve = b.Minv * Z;
        const double w1 = (Q.transpose() * ve.tail<3>())[0];
        if (w1_prev < 0.0 && w1 >= 0.0) up.push_back(m.time - ga.dt * w1 / (w1 - w1_prev));
        w1_prev = w1;
        r.dE = std::max(r.dE, std::fabs(kinetic_energy(m, y) / E0 - 1.0));
        r.dL = std::max(r.dL, (angular_momentum(m, y) - L0).norm() / L0.norm());
        r.dp = std::max(r.dp, (linear_momentum(m, y) - p0).norm() / std::max(p0.norm(), 1e-300));
        const Eigen::Vector3d xcg = node_pos(m, y, n) + node_rotation(m, y, n) * c;
        r.dxcg = std::max(r.dxcg, (xcg - xcg0 - vcg * m.time).norm());
    }
    if (up.size() < 3) throw std::runtime_error("free_body: too few crossings");
    r.period = (up.back() - up.front()) / double(up.size() - 1);
    r.its = double(its) / nsteps;
    return r;
}

static void part_ab() {
    std::printf("A  torque-free body, principal inertia (1, 2, 3) kg m^2, axes turned, w0 = (1, 0.3, 2) rad/s\n");
    const double T = jacobi_period();
    std::printf("   Jacobi period of the body angular velocity: %.12f s\n", T);
    const int Ns[3] = {50, 100, 200};
    double err[3], dE[3];
    for (int i = 0; i < 3; ++i) {
        const FreeBody r = free_body(Ns[i], Eigen::Vector3d::Zero(), Eigen::Vector3d::Zero());
        err[i] = r.period / T - 1.0;
        dE[i] = r.dE;
        std::printf("   %3d steps/period: period error %+.3e, max |E/E0-1| %.1e, max |L-L0|/|L0| %.1e, "
                    "Newton %.1f it/step\n", Ns[i], err[i], r.dE, r.dL, r.its);
        if (i == 2) check("angular momentum vector conserved to 1e-12", r.dL < 1e-12);
    }
    const double ord1 = std::log2(err[0] / err[1]), ord2 = std::log2(err[1] / err[2]);
    std::printf("   order: period %.3f, %.3f; energy error %.3f, %.3f\n", ord1, ord2, std::log2(dE[0] / dE[1]),
                std::log2(dE[1] / dE[2]));
    check("period error second order (order > 1.9), below 2e-3 at 100 steps/period",
          ord1 > 1.9 && ord2 > 1.9 && std::fabs(err[1]) < 2e-3);
    check("energy error second order, below 2e-5 at 200 steps/period",
          std::log2(dE[1] / dE[2]) > 1.9 && dE[2] < 2e-5);

    std::printf("B  same body on a node at -c from the mass center, c = (0.2, -0.1, 0.15) m, v_cg = (0.3, -0.2, "
                "0.5)\n");
    const Eigen::Vector3d c(0.2, -0.1, 0.15), vcg(0.3, -0.2, 0.5);
    double dx[2], dEb[2];
    for (int i = 0; i < 2; ++i) {
        const FreeBody r = free_body(Ns[i + 1], c, vcg);
        dx[i] = r.dxcg;
        dEb[i] = r.dE;
        std::printf("   %3d steps/period: period error %+.3e, max |x_cg - (x0 + v t)| %.2e m, max |p-p0|/|p0| %.1e, "
                    "max |E/E0-1| %.1e, max |L-L0|/|L0| %.1e\n", Ns[i + 1], r.period / T - 1.0, r.dxcg, r.dp, r.dE,
                    r.dL);
        if (i == 1) {
            check("period equals the centered-node value within 1e-3", std::fabs(r.period / T - 1.0) < 1e-3);
            check("linear and angular momentum conserved to 1e-12", r.dp < 1e-12 && r.dL < 1e-12);
        }
    }
    std::printf("   a step half as long divides the mass-center deviation by %.2f and the energy error by %.2f\n",
                dx[0] / std::max(dx[1], 1e-300), dEb[0] / std::max(dEb[1], 1e-300));
    check("mass center moves uniformly (deviation below 1e-4 m at 200 steps/period)", dx[1] < 1e-4);
    check("energy error below 1e-4 at 200 steps/period", dEb[1] < 1e-4);
}

// ---------------------------------------------------------------------------------------------------------------- C
static Mat6 spd(const Mat6& A, double s, double d) { return s * (A.transpose() * A) + d * Mat6::Identity(); }

static void part_c() {
    std::printf("C  two bodies on a ground spring and a connecting spring (offsets, rotated axes, full K and C)\n");
    Model m;
    const int A = m.add_node(Eigen::Vector3d(0.0, 0.0, 0.0));
    const int B = m.add_node(Eigen::Vector3d(0.5, 0.1, -0.2));
    Eigen::Matrix3d J1, J2;
    J1 << 0.30, 0.02, -0.01, 0.02, 0.25, 0.03, -0.01, 0.03, 0.40;
    J2 << 0.10, -0.01, 0.02, -0.01, 0.15, 0.00, 0.02, 0.00, 0.12;
    const double m1 = 2.0, m2 = 1.2;
    const Eigen::Vector3d c1(0.1, -0.05, 0.07), c2(-0.04, 0.06, 0.02);
    m.add_rigid_body(A, m1, c1, J1);
    m.add_rigid_body(B, m2, c2, J2);
    Mat6 G1, G2;
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j) {
            G1(i, j) = std::sin(1.0 + 3.0 * i + 7.0 * j);
            G2(i, j) = std::cos(2.0 + 5.0 * i - 3.0 * j);
        }
    const Mat6 K1 = spd(G1, 200.0, 300.0), K2 = spd(G2, 150.0, 200.0);
    const Mat6 C1 = spd(G2, 0.5, 0.8), C2 = spd(G1, 0.4, 0.5);
    const Eigen::Matrix3d Q1 = rotmat(Eigen::Vector3d(0.2, 0.4, -0.3)), Q2 = rotmat(Eigen::Vector3d(-0.5, 0.1, 0.6));
    m.add_spring(-1, A, K1, C1, Q1);
    m.add_spring(A, B, K2, C2, Q2);
    m.number();
    const Vec z = Vec::Zero(m.ndof);
    const Modes md = modes(m, z, z, 1.0);

    // independent small-motion model, coordinates [u_A, th_A, u_B, th_B]
    auto Mnode = [](double mass, const Eigen::Vector3d& c, const Eigen::Matrix3d& J) {
        Eigen::Matrix3d S;
        S << 0, -c.z(), c.y(), c.z(), 0, -c.x(), -c.y(), c.x(), 0;
        Mat6 M;
        M << mass * Eigen::Matrix3d::Identity(), -mass * S, mass * S, J - mass * S * S;
        return M;
    };
    Eigen::MatrixXd M = Eigen::MatrixXd::Zero(12, 12), K = M, C = M;
    M.block<6, 6>(0, 0) = Mnode(m1, c1, J1);
    M.block<6, 6>(6, 6) = Mnode(m2, c2, J2);
    Eigen::MatrixXd B1 = Eigen::MatrixXd::Zero(6, 12), B2 = Eigen::MatrixXd::Zero(6, 12);
    B1.block<3, 3>(0, 0) = Q1.transpose();
    B1.block<3, 3>(3, 3) = Q1.transpose();
    const Eigen::Vector3d r0 = m.nodes[B].x0 - m.nodes[A].x0;
    Eigen::Matrix3d R0x;
    R0x << 0, -r0.z(), r0.y(), r0.z(), 0, -r0.x(), -r0.y(), r0.x(), 0;
    B2.block<3, 3>(0, 0) = -Q2.transpose();
    B2.block<3, 3>(0, 3) = Q2.transpose() * R0x;  // -th_A x r0 = r0~ th_A
    B2.block<3, 3>(0, 6) = Q2.transpose();
    B2.block<3, 3>(3, 3) = -Q2.transpose();
    B2.block<3, 3>(3, 9) = Q2.transpose();
    K = B1.transpose() * K1 * B1 + B2.transpose() * K2 * B2;
    C = B1.transpose() * C1 * B1 + B2.transpose() * C2 * B2;
    Eigen::MatrixXd Acomp = Eigen::MatrixXd::Zero(24, 24);
    const Eigen::MatrixXd Mi = M.inverse();
    Acomp.block(0, 12, 12, 12) = Eigen::MatrixXd::Identity(12, 12);
    Acomp.block(12, 0, 12, 12) = -Mi * K;
    Acomp.block(12, 12, 12, 12) = -Mi * C;
    Eigen::EigenSolver<Eigen::MatrixXd> es(Acomp);
    std::vector<std::complex<double>> ref(es.eigenvalues().data(), es.eigenvalues().data() + 24);
    std::sort(ref.begin(), ref.end(), [](const std::complex<double>& a, const std::complex<double>& b) {
        if (std::fabs(a.imag()) != std::fabs(b.imag())) return std::fabs(a.imag()) < std::fabs(b.imag());
        return a.real() < b.real();
    });
    double worst = 0.0;
    const bool same_count = md.s.size() == ref.size();
    if (same_count) {
        // pair conjugates consistently: compare sorted lists of (|Im|, Re)
        for (size_t k = 0; k < ref.size(); ++k) {
            const std::complex<double> a(md.s[k].real(), std::fabs(md.s[k].imag()));
            const std::complex<double> b(ref[k].real(), std::fabs(ref[k].imag()));
            worst = std::max(worst, std::abs(a - b) / std::abs(b));
        }
    }
    std::printf("   %zu eigenvalues (reference %zu); lowest %.6f%+.6fi, highest %.4f%+.4fi rad/s\n", md.s.size(),
                ref.size(), ref[0].real(), std::fabs(ref[0].imag()), ref.back().real(),
                std::fabs(ref.back().imag()));
    std::printf("   worst relative eigenvalue difference %.2e\n", worst);
    check("eigenvalues equal the independent model within 1e-9", same_count && worst < 1e-9);
}

// ---------------------------------------------------------------------------------------------------------------- D
struct PendulumResult {
    double period = 0, dE = 0, dF = 0, dM = 0, gcon = 0, Mz = 0, its = 0;
};

// shape: 0 general body, 1 point mass, 2 thin rod along the pendulum
static PendulumResult pendulum(int steps_per_period, bool report, int shape = 0) {
    const double mass = 1.5, l = 0.4, g = 9.81, th0 = 2.0;
    Eigen::Matrix3d Jref;  // about the mass center, hanging position
    Jref << 0.020, 0.003, 0.004, 0.003, 0.010, -0.005, 0.004, -0.005, 0.025;
    if (shape == 1) Jref.setZero();
    if (shape == 2) Jref = Eigen::Vector3d(0.02, 0.0, 0.02).asDiagonal();
    const Eigen::Vector3d cref(0.0, -l, 0.0);
    const double IO = Jref(2, 2) + mass * l * l;
    const double T = 4.0 * std::sqrt(IO / (mass * g * l)) * ellipk(std::sin(0.5 * th0));
    Model m;
    const int n = m.add_node(Eigen::Vector3d::Zero());
    m.add_rigid_body(n, mass, Rz(th0) * cref, Rz(th0) * Jref * Rz(th0).transpose());
    m.bodies[0].spatial = g_spatial;
    m.add_joint(JOINT_REVOLUTE, -1, n, Eigen::Vector3d::UnitZ());
    m.gravity = Eigen::Vector3d(0.0, -g, 0.0);
    m.number();
    Vec y = Vec::Zero(m.ndof), yd = Vec::Zero(m.ndof);
    consistent_rates(m, y, 1.0, yd);
    const double E0 = kinetic_energy(m, y) + gravity_energy(m, y);
    // pivot reaction on the body at angle th (energy gives th'^2), about the pivot
    Eigen::Matrix3d S;
    S << 0, -cref.z(), cref.y(), cref.z(), 0, -cref.x(), -cref.y(), cref.x(), 0;
    const Eigen::Matrix3d JOref = Jref - mass * S * S;
    auto reaction = [&](double th, Eigen::Vector3d& F, Eigen::Vector3d& M) {
        const double wd2 = 2.0 * mass * g * l * (std::cos(th) - std::cos(th0)) / IO;
        const double acc = -mass * g * l * std::sin(th) / IO;
        const Eigen::Vector3d r = Rz(th) * cref, zh = Eigen::Vector3d::UnitZ();
        const Eigen::Vector3d a = acc * zh.cross(r) - wd2 * r;
        const Eigen::Vector3d gv(0.0, -g, 0.0);
        F = mass * (a - gv);
        const Eigen::Vector3d JOz = Rz(th) * JOref * Rz(th).transpose() * zh;
        M = acc * JOz + wd2 * zh.cross(JOz) - r.cross(mass * gv);
    };
    GenAlpha ga(T / steps_per_period, 1.0);
    const int nsteps = int(2.3 * steps_per_period);
    std::vector<double> up;
    double th_prev = th0;
    PendulumResult res;
    long its = 0;
    for (int s = 1; s <= nsteps; ++s) {
        const NewtonResult nr = ga.step(m, y, yd, 1.0);
        if (!nr.converged) throw std::runtime_error("pendulum: no convergence");
        its += nr.iters;
        const Eigen::Matrix3d R = node_rotation(m, y, n);
        const Eigen::Vector3d rc = R * (Rz(th0) * cref);
        const double th = std::atan2(rc.x(), -rc.y());  // from the downward vertical, |th| <= th0 < pi
        // alpha point (midpoint for rho = 1): mean angle of the step
        const double tha = th_prev + 0.5 * (th - th_prev);
        Eigen::Vector3d F, M;
        reaction(tha, F, M);
        res.dF = std::max(res.dF, (ga.joint_alpha[0].head<3>() - F).norm() / (mass * g));
        res.dM = std::max(res.dM, (ga.joint_alpha[0].tail<3>() - M).norm() / (mass * g * l));
        res.Mz = std::max(res.Mz, std::fabs(ga.joint_alpha[0][5]) / (mass * g * l));
        if (th_prev < 0.0 && th >= 0.0) up.push_back(m.time - ga.dt * th / (th - th_prev));
        th_prev = th;
        res.dE = std::max(res.dE, std::fabs((kinetic_energy(m, y) + gravity_energy(m, y) - E0) / E0));
        res.gcon = std::max(res.gcon, (node_pos(m, y, n)).norm());
        const Eigen::Vector3d nz = R * Eigen::Vector3d::UnitZ();
        res.gcon = std::max(res.gcon, std::hypot(nz.x(), nz.y()));
    }
    if (up.size() < 2) throw std::runtime_error("pendulum: too few crossings");
    res.period = (up.back() - up.front()) / double(up.size() - 1) / T - 1.0;
    res.its = double(its) / nsteps;
    if (report) std::printf("   reference period %.10f s (I_O %.4f kg m^2)\n", T, IO);
    return res;
}

static void part_d() {
    std::printf("D  compound pendulum on a revolute joint, released from 2.0 rad, inertia with products about the "
                "axis\n");
    const int Ns[3] = {100, 200, 400};
    PendulumResult r[3];
    for (int i = 0; i < 3; ++i) {
        r[i] = pendulum(Ns[i], i == 0);
        std::printf("   %3d steps/period: period error %+.3e, max |E/E0-1| %.1e, reaction error force %.2e, "
                    "moment %.2e (of m g, m g l), constraint %.1e, Newton %.1f it/step\n", Ns[i], r[i].period,
                    r[i].dE, r[i].dF, r[i].dM, r[i].gcon, r[i].its);
    }
    const double o1 = std::log2(r[0].period / r[1].period), o2 = std::log2(r[1].period / r[2].period);
    const double f1 = std::log2(r[0].dF / r[1].dF), f2 = std::log2(r[1].dF / r[2].dF);
    const double m1 = std::log2(r[0].dM / r[1].dM), m2 = std::log2(r[1].dM / r[2].dM);
    std::printf("   orders: period %.2f %.2f, reaction force %.2f %.2f, reaction moment %.2f %.2f\n", o1, o2, f1, f2,
                m1, m2);
    check("period error second order, below 1e-3 at 200 steps/period",
          o1 > 1.9 && o2 > 1.9 && std::fabs(r[1].period) < 1e-3);
    check("pivot reaction force and moment second order, below 1e-2 at 200 steps/period",
          f1 > 1.8 && f2 > 1.8 && m1 > 1.8 && m2 > 1.8 && r[1].dF < 1e-2 && r[1].dM < 1e-2);
    check("no reaction moment about the joint axis (below 1e-10 m g l)", r[2].Mz < 1e-10);
    check("constraint satisfied at every step end (below 1e-10)", r[2].gcon < 1e-10);
    check("energy error below 1e-3 at 200 steps/period", r[1].dE < 1e-3);
}

// ---------------------------------------------------------------------------------------------------------------- E
struct TopResult {
    double dbeta = 0, prate = 0, dF = 0, dFmean = 0, its = 0;
};

static TopResult top(int steps_per_precession, double& Wp_out, double rho = 1.0) {
    const double mass = 1.0, l = 0.1, g = 9.81, I1 = 0.002, I3 = 0.004, beta = 0.5, w3 = 100.0;
    const double A = I1 + mass * l * l, C = I3;
    const double disc = C * C * w3 * w3 - 4.0 * A * std::cos(beta) * mass * g * l;
    const double Wp = (C * w3 - std::sqrt(disc)) / (2.0 * A * std::cos(beta));  // slow precession
    Wp_out = Wp;
    const Eigen::Vector3d e3(std::sin(beta), 0.0, std::cos(beta)), zh = Eigen::Vector3d::UnitZ();
    const Eigen::Matrix3d Jc = I1 * (Eigen::Matrix3d::Identity() - e3 * e3.transpose()) + I3 * e3 * e3.transpose();
    Model m;
    const int n = m.add_node(Eigen::Vector3d::Zero());
    m.add_rigid_body(n, mass, l * e3, Jc);
    m.bodies[0].spatial = g_spatial;
    m.add_joint(JOINT_SPHERICAL, -1, n);
    m.gravity = Eigen::Vector3d(0.0, 0.0, -g);
    m.number();
    const RigidBody& b = m.bodies[0];
    const Eigen::Vector3d w = Wp * zh + (w3 - Wp * std::cos(beta)) * e3;
    Vec y = Vec::Zero(m.ndof), yd = Vec::Zero(m.ndof);
    Vec6 VW;
    VW << Eigen::Vector3d::Zero(), w;
    y.segment<6>(b.dof) = b.Mass * VW;
    consistent_rates(m, y, 1.0, yd);  // with zero multipliers: momentum rates of free fall
    const double Tp = 2.0 * kPi / Wp;
    GenAlpha ga(Tp / steps_per_precession, rho);
    if (!ga.start(m, y, yd, 1.0)) throw std::runtime_error("top: start step failed");
    TopResult r;
    double az_prev = 0.0, az_total = 0.0, ta_prev = 0.0;
    Eigen::Vector3d lam_prev = Eigen::Vector3d::Zero();
    long its = 0;
    for (int s = 1; s <= steps_per_precession; ++s) {
        const NewtonResult nr = ga.step(m, y, yd, 1.0);
        if (!nr.converged) throw std::runtime_error("top: no convergence");
        its += nr.iters;
        const Eigen::Vector3d a = node_rotation(m, y, n) * e3;
        r.dbeta = std::max(r.dbeta, std::fabs(std::acos(std::max(-1.0, std::min(1.0, a.z()))) - beta));
        double az = std::atan2(a.y(), a.x()), d = az - az_prev;
        while (d > kPi) d -= 2.0 * kPi;
        while (d < -kPi) d += 2.0 * kPi;
        az_total += d;
        az_prev = az;
        // reaction: the mass center turns on a horizontal circle at the precession rate
        auto exact = [&](double t) {
            const Eigen::Vector3d horiz = l * std::sin(beta) * Eigen::Vector3d(std::cos(Wp * t), std::sin(Wp * t), 0);
            return Eigen::Vector3d(mass * (-Wp * Wp * horiz) - mass * Eigen::Vector3d(0.0, 0.0, -g));
        };
        const Eigen::Vector3d lam = ga.joint_alpha[0].head<3>();
        r.dF = std::max(r.dF, (lam - exact(ga.t_alpha)).norm() / (mass * g));
        if (s > 1)  // mean of two consecutive alpha-point values, at the end of the previous step
            r.dFmean = std::max(r.dFmean, (0.5 * (lam + lam_prev) - exact(0.5 * (ga.t_alpha + ta_prev))).norm() /
                                              (mass * g));
        lam_prev = lam;
        ta_prev = ga.t_alpha;
    }
    r.prate = az_total / m.time / Wp - 1.0;
    r.its = double(its) / steps_per_precession;
    return r;
}

static void part_e() {
    std::printf("E  heavy symmetric top on a spherical joint, tilt 0.5 rad, spin 100 rad/s, steady slow precession\n");
    const int Ns[3] = {400, 800, 1600};
    TopResult r[3];
    double Wp = 0.0;
    for (int i = 0; i < 3; ++i) {
        r[i] = top(Ns[i], Wp);
        if (i == 0) std::printf("   precession rate from the steady-precession condition %.10f rad/s\n", Wp);
        std::printf("   %4d steps/precession: max |beta - beta0| %.2e rad, precession rate error %+.2e, reaction "
                    "error %.2e m g (alpha point), %.2e m g (two-step mean), Newton %.1f it/step\n", Ns[i], r[i].dbeta,
                    r[i].prate, r[i].dF, r[i].dFmean, r[i].its);
    }
    const double ob = std::log2(r[1].dbeta / r[2].dbeta), op = std::log2(r[1].prate / r[2].prate);
    std::printf("   orders (800 -> 1600): tilt %.2f, precession rate %.2f\n", ob, op);
    check("tilt and precession rate converge at second order to the steady precession",
          ob > 1.8 && op > 1.8 && r[2].dbeta < 1e-4 && std::fabs(r[2].prate) < 1e-4);
    std::printf("   orders of the two-step mean reaction: %.2f, %.2f\n", std::log2(r[0].dFmean / r[1].dFmean),
                std::log2(r[1].dFmean / r[2].dFmean));
    check("two-step mean pivot reaction second order, within 1e-4 m g at 1600 steps",
          std::log2(r[1].dFmean / r[2].dFmean) > 1.8 && r[2].dFmean < 1e-4);
    // rho_inf < 1: start() sets the multipliers and corrects the momentum rates computed with zero multipliers
    const TopResult q = top(800, Wp, 0.9);
    std::printf("   rho_inf 0.9 with start(), 800 steps: reaction error %.2e m g (alpha point), %.2e m g (two-step "
                "mean), tilt %.2e rad\n", q.dF, q.dFmean, q.dbeta);
    check("rho_inf 0.9 start: no reaction transient beyond the rho_inf = 1 values (factor 1.1, two-step 2e-3)",
          q.dF < 1.1 * r[1].dF && q.dFmean < 2e-3);
}

// ---------------------------------------------------------------------------------------------------------------- F
static void part_f() {
    std::printf("F  clamp joint between two beams against one continuous beam (L 1 m, 10 elements, tip load)\n");
    const Section s = Section::diagonal(1e6, 1e6, 1e6, 100.0, 100.0, 100.0, 1.0, 1e-3, 1e-3);
    const Eigen::Vector3d ftip(0.0, -30.0, 12.0), mtip(5.0, 0.0, -8.0);
    // continuous beam
    Model m1;
    const int a1 = m1.add_node(Eigen::Vector3d::Zero()), b1 = m1.add_node(Eigen::Vector3d(1.0, 0.0, 0.0));
    m1.nodes[a1].fixed = true;
    m1.add_beam(a1, b1, 10, Eigen::Vector3d::UnitY(), s);
    m1.nodes[b1].load << ftip, mtip;
    m1.number();
    // two beams joined by a clamp at x = 0.5
    Model m2;
    const int a2 = m2.add_node(Eigen::Vector3d::Zero()), j1 = m2.add_node(Eigen::Vector3d(0.5, 0.0, 0.0));
    const int j2 = m2.add_node(Eigen::Vector3d(0.5, 0.0, 0.0)), b2 = m2.add_node(Eigen::Vector3d(1.0, 0.0, 0.0));
    m2.nodes[a2].fixed = true;
    m2.add_beam(a2, j1, 5, Eigen::Vector3d::UnitY(), s);
    m2.add_beam(j2, b2, 5, Eigen::Vector3d::UnitY(), s);
    m2.add_joint(JOINT_CLAMP, j1, j2);
    m2.nodes[b2].load << ftip, mtip;
    m2.number();
    Vec y1 = Vec::Zero(m1.ndof), y2 = Vec::Zero(m2.ndof);
    Newton nw1, nw2;
    int it1 = 0, it2 = 0;
    for (int k = 1; k <= 10; ++k) {
        it1 += nw1.solve_static(m1, y1, 0.1 * k).iters;
        it2 += nw2.solve_static(m2, y2, 0.1 * k).iters;
    }
    const Eigen::Vector3d u1 = y1.segment<3>(m1.nodes[b1].dof), u2 = y2.segment<3>(m2.nodes[b2].dof);
    const Eigen::Matrix3d R1 = node_rotation(m1, y1, b1), R2 = node_rotation(m2, y2, b2);
    const double du = (u1 - u2).norm(), dR = (R1 - R2).norm();
    std::printf("   tip displacement (%.6f, %.6f, %.6f) m; difference %.2e m, rotation difference %.2e; Newton %d and "
                "%d iterations\n", u1.x(), u1.y(), u1.z(), du, dR, it1, it2);
    check("same deformed shape (tip difference below 1e-12)", du < 1e-12 && dR < 1e-12);
    // reaction on the outer beam balances the tip load about the joint
    const Vec6 rj = joint_reaction(m2, y2, 0);
    const Eigen::Vector3d xj = node_pos(m2, y2, j2), xt = node_pos(m2, y2, b2);
    const double dF = (rj.head<3>() + ftip).norm(), dM = (rj.tail<3>() + mtip + (xt - xj).cross(ftip)).norm();
    std::printf("   clamp reaction (%.4f, %.4f, %.4f) N; balance error force %.1e N, moment %.1e N m\n", rj[0], rj[1],
                rj[2], dF, dM);
    check("clamp reaction balances the tip load (below 1e-9)", dF < 1e-9 && dM < 1e-9);
    // modes about the unloaded state
    const Vec z1 = Vec::Zero(m1.ndof), z2 = Vec::Zero(m2.ndof);
    const Modes md1 = modes(m1, z1, z1, 0.0), md2 = modes(m2, z2, z2, 0.0);
    double worst = 0.0;
    const size_t nm = std::min<size_t>(12, std::min(md1.s.size(), md2.s.size()));
    for (size_t k = 0; k < nm; ++k) {
        const std::complex<double> a(md1.s[k].real(), std::fabs(md1.s[k].imag()));
        const std::complex<double> b(md2.s[k].real(), std::fabs(md2.s[k].imag()));
        worst = std::max(worst, std::abs(a - b) / std::abs(a));
    }
    std::printf("   %zu and %zu eigenvalues; lowest 12 differ by at most %.2e (lowest %.6f rad/s)\n", md1.s.size(),
                md2.s.size(), worst, std::fabs(md1.s[0].imag()));
    check("same eigenvalues (count and lowest 12 within 1e-9)", md1.s.size() == md2.s.size() && worst < 1e-9);
}

// ---------------------------------------------------------------------------------------------------------------- G
static void part_g() {
    std::printf("G  beam spun up by a driven revolute joint (inertial frame) against the steady solution in a turning "
                "frame\n");
    const double W = 10.0, Tup = 2.0, Thold = 1.0;
    const Section s = Section::diagonal(1e6, 1e6, 1e6, 100.0, 100.0, 400.0, 1.0, 1e-4, 1e-4);
    auto angle = [=](double t) {
        if (t <= Tup) return 0.5 * W * (t - Tup / kPi * std::sin(kPi * t / Tup));
        return 0.5 * W * Tup + W * (t - Tup);
    };
    auto accel = [=](double t) { return t <= Tup ? 0.5 * W * kPi / Tup * std::sin(kPi * t / Tup) : 0.0; };
    // inertial model: free root node on a driven revolute joint about z
    Model m;
    const int r = m.add_node(Eigen::Vector3d::Zero()), tip = m.add_node(Eigen::Vector3d(1.0, 0.0, 0.0));
    m.add_beam(r, tip, 20, Eigen::Vector3d::UnitY(), s);
    m.add_joint(JOINT_REVOLUTE, -1, r, Eigen::Vector3d::UnitZ(), angle);
    m.number();
    // steady model in the frame turning at W: clamped root
    Model ms;
    const int rs = ms.add_node(Eigen::Vector3d::Zero()), ts = ms.add_node(Eigen::Vector3d(1.0, 0.0, 0.0));
    ms.nodes[rs].fixed = true;
    ms.add_beam(rs, ts, 20, Eigen::Vector3d::UnitY(), s);
    ms.wa = Eigen::Vector3d(0.0, 0.0, W);
    ms.number();
    Vec ys = Vec::Zero(ms.ndof);
    Newton nws;
    nws.solve_static(ms, ys, 1.0);

    Vec y = Vec::Zero(m.ndof), yd = Vec::Zero(m.ndof);
    const double dt = 2.0 * kPi / W / 128.0;
    GenAlpha ga(dt, 1.0);
    const int nsteps = int(std::ceil((Tup + Thold) / dt));
    double Lz_prev = angular_momentum(m, y).z(), worst_bal = 0.0, tau_max = 0.0, worst_rigid = 0.0;
    const double Izz = 1.0 / 3.0;  // m L^3 / 3
    double worst_F = 0.0, worst_angle = 0.0;
    long its = 0;
    for (int k = 1; k <= nsteps; ++k) {
        const NewtonResult nr = ga.step(m, y, yd, 1.0);
        if (!nr.converged) throw std::runtime_error("spin-up: no convergence");
        its += nr.iters;
        const double tau = ga.joint_alpha[0][5];
        const double Lz = angular_momentum(m, y).z();
        worst_bal = std::max(worst_bal, std::fabs(Lz - Lz_prev - dt * tau));
        Lz_prev = Lz;
        tau_max = std::max(tau_max, std::fabs(tau));
        worst_rigid = std::max(worst_rigid, std::fabs(tau - Izz * accel(ga.t_alpha)));
        worst_angle = std::max(worst_angle, (node_rotation(m, y, r) - Rz(angle(m.time))).norm());
        if (m.time > Tup + 0.5 * Thold)  // last half second: axial forces against the steady solution
            for (size_t e = 0; e < m.elems.size(); ++e)
                worst_F = std::max(worst_F, std::fabs(y[m.elems[e].dof + 6] - ys[ms.elems[e].dof + 6]) /
                                                ys[ms.elems[0].dof + 6]);
    }
    std::printf("   steady root-element axial force %.6f N (lumped centrifugal load outboard of its center: %.4f N)\n",
                ys[ms.elems[0].dof + 6], W * W * 0.05 * (10.0 - 0.0125));
    std::printf("   %d steps (128 per revolution), Newton %.1f it/step; drive torque peak %.4f N m (rigid I_zz "
                "theta'' peak %.4f)\n", nsteps, double(its) / nsteps, tau_max, Izz * 0.5 * W * kPi / Tup);
    std::printf("   angular momentum balance |dL_z - dt tau_alpha| max %.2e N m s; torque minus rigid estimate max "
                "%.2e N m (lag-mode response)\n", worst_bal, worst_rigid);
    std::printf("   root rotation against Rz(angle(t)) over %.1f rad: max difference %.1e\n", angle(Tup + Thold),
                worst_angle);
    std::printf("   axial force over the last 0.5 s against the steady solution: max relative difference %.2e\n",
                worst_F);
    check("drive torque balances the rate of angular momentum (below 1e-10 N m s per step)", worst_bal < 1e-10);
    check("prescribed angle tracked through several turns (below 1e-12)", worst_angle < 1e-12);
    check("axial forces after spin-up within 1e-3 of the steady turning-frame solution", worst_F < 1e-3);
}


// ---------------------------------------------------------------------------------------------------------------- H
static std::string g_ref_rotor = "tests/ref_rotor_whirl.txt";

// the 40 eigenvalues nearest to 0 of the rotor in the frame turning with it (beam with n elements; sparse solution)
static int g_rotor_nconv = 0;
static double g_rotor_radius = 1e300;
static std::vector<std::complex<double>> rotor_modes(double W, int n, double damp = 0.0) {
    const double L = 1.0, EI = 6.44e4, mu = 15.4, id = 2.41e-3, md = 20.0, Jp = 0.4, Jd = 0.2, kb = 1e7, cb = 1e3;
    Model m;
    const int a = m.add_node(Eigen::Vector3d::Zero()), b = m.add_node(Eigen::Vector3d(L, 0.0, 0.0));
    Section sec = Section::diagonal(4.1e8, 1e12, 1e12, 5e4, EI, EI, mu, id, id);
    sec.damping = damp;
    const std::vector<int> ids = m.add_beam(a, b, n, Eigen::Vector3d::UnitY(), sec);
    m.add_rigid_body(ids[3 * n / 10], md, Eigen::Vector3d::Zero(), Eigen::Vector3d(Jp, Jd, Jd).asDiagonal());
    Mat6 K0 = Mat6::Zero(), K1 = Mat6::Zero(), C = Mat6::Zero();
    K0.diagonal() << 1e9, kb, kb, 1e5, 0.0, 0.0;  // axial and torsional restraint at the first bearing
    K1.diagonal() << 0.0, kb, kb, 0.0, 0.0, 0.0;
    C.diagonal() << 0.0, cb, cb, 0.0, 0.0, 0.0;
    m.add_spring(-1, a, K0, C, Eigen::Matrix3d::Identity(), true);
    m.add_spring(-1, b, K1, C, Eigen::Matrix3d::Identity(), true);
    m.wa = Eigen::Vector3d(W, 0.0, 0.0);
    m.number();
    Vec y = Vec::Zero(m.ndof);
    Newton nw;
    if (!nw.solve_static(m, y, 1.0).converged) throw std::runtime_error("rotor: steady state not converged");
    const Modes ev = modes_sparse(m, y, Vec::Zero(m.ndof), 1.0, 40);
    g_rotor_nconv = std::min(g_rotor_nconv, ev.nconv - 40);
    double r = 0.0;
    for (const auto& s : ev.s) r = std::max(r, std::abs(s));
    g_rotor_radius = std::min(g_rotor_radius, r);
    return ev.s;
}

static std::complex<double> nearest(const std::vector<std::complex<double>>& v, std::complex<double> z) {
    const std::complex<double> zz(z.real(), std::fabs(z.imag()));
    std::complex<double> best;
    double d = 1e300;
    for (const auto& s : v) {
        const std::complex<double> ss(s.real(), std::fabs(s.imag()));
        if (std::abs(ss - zz) < d) {
            d = std::abs(ss - zz);
            best = ss;
        }
    }
    return best;
}

static void part_h() {
    std::printf("H  shaft (1 m, 50 mm) with an overhung disk on isotropic damped bearings, solved in the frame turning "
                "with it,\n   against an inertial-frame Euler-Bernoulli rotordynamics model (%s)\n",
                g_ref_rotor.c_str());
    FILE* f = std::fopen(g_ref_rotor.c_str(), "r");
    if (!f) throw std::runtime_error("rotor reference file not found: " + g_ref_rotor);
    std::vector<double> Ws;
    std::vector<std::vector<std::complex<double>>> ref, inert;
    char line[512];
    while (std::fgets(line, sizeof line, f)) {
        if (line[0] == '#') continue;
        double W, k, re, im, rei, imi;
        if (std::sscanf(line, "%lf %lf %lf %lf %lf %lf", &W, &k, &re, &im, &rei, &imi) != 6) continue;
        if (Ws.empty() || Ws.back() != W) {
            Ws.push_back(W);
            ref.emplace_back();
            inert.emplace_back();
        }
        ref.back().emplace_back(re, im);
        inert.back().emplace_back(rei, imi);
    }
    std::fclose(f);
    double worst_all = 0.0, worst_re = 0.0, ref_max = 0.0;
    for (size_t i = 0; i < Ws.size(); ++i) {
        for (const auto& z : ref[i]) ref_max = std::max(ref_max, std::abs(z));
        const auto s40 = rotor_modes(Ws[i], 40), s80 = rotor_modes(Ws[i], 80);
        double worst = 0.0, w80 = 0.0;
        for (size_t k = 0; k < ref[i].size(); ++k) {
            const std::complex<double> a = nearest(s40, ref[i][k]), b = nearest(s80, ref[i][k]);
            const std::complex<double> rich = (4.0 * b - a) / 3.0;
            const std::complex<double> zr(ref[i][k].real(), std::fabs(ref[i][k].imag()));
            worst = std::max(worst, std::abs(rich - zr) / std::abs(zr));
            w80 = std::max(w80, std::abs(b - zr) / std::abs(zr));
            worst_re = std::max(worst_re, std::fabs(rich.real() - zr.real()) / std::fabs(zr.real()));
        }
        std::printf("   Omega %6.0f rad/s: inertial whirl", Ws[i]);
        for (size_t k = 0; k < std::min<size_t>(4, inert[i].size()); ++k)
            std::printf(" %s%.1f", inert[i][k].imag() > 0 ? "F" : "B", std::fabs(inert[i][k].imag()));
        std::printf(" rad/s; lowest 8: 80 elements %.1e, Richardson 40/80 %.1e\n", w80, worst);
        worst_all = std::max(worst_all, worst);
    }
    std::printf("   damping (Re s) relative difference after extrapolation: max %.1e\n", worst_re);
    std::printf("   sparse eigen solution: 40 modes nearest to 0, all converged: %s; smallest radius of the sets "
                "%.0f rad/s against the largest reference |s| %.0f rad/s\n",
                g_rotor_nconv == 0 ? "yes" : "no", g_rotor_radius, ref_max);
    check("sparse eigen solutions converged, reference eigenvalues inside half their radius",
          g_rotor_nconv == 0 && ref_max < 0.5 * g_rotor_radius);
    check("whirl eigenvalues (forward, backward, damping) within 1e-4 of the reference at all speeds",
          worst_all < 1e-4 && worst_re < 1e-3);
}

// ---------------------------------------------------------------------------------------------------------------- I
static void part_i() {
    std::printf("I  rotors on bearing springs with free relative rotation, inertial frame\n");
    const double mass = 2.0, k = 2e4, Om = 500.0, u0 = 1e-3, J1 = 0.02;
    const double T = 2.0 * kPi / std::sqrt(k / mass);
    const int spp[2] = {100, 200};
    double perr[2] = {0.0, 0.0}, dL = 0.0;
    for (int c = 0; c < 2; ++c) {
        Model m;
        const int n = m.add_node(Eigen::Vector3d::Zero());
        m.add_rigid_body(n, mass, Eigen::Vector3d::Zero(), Eigen::Vector3d(J1, 0.01, 0.01).asDiagonal());
        Mat6 K = Mat6::Zero();
        K.diagonal() << 4e4, k, k, 0.0, 0.0, 0.0;
        m.add_spring(-1, n, K, Mat6::Zero(), Eigen::Matrix3d::Identity(), false, true);
        m.number();
        const RigidBody& b = m.bodies[0];
        Vec y = Vec::Zero(m.ndof), yd = Vec::Zero(m.ndof);
        y[m.nodes[n].dof + 1] = u0;
        Vec6 VW;
        VW << 0.0, 0.0, 0.0, Om, 0.0, 0.0;
        y.segment<6>(b.dof) = b.Mass * VW;
        consistent_rates(m, y, 1.0, yd);
        const Eigen::Vector3d L0 = angular_momentum(m, y);
        GenAlpha ga(T / spp[c], 1.0);
        std::vector<double> up;
        double u_prev = u0;
        for (int s = 1; s <= 8 * spp[c]; ++s) {
            if (!ga.step(m, y, yd, 1.0).converged) throw std::runtime_error("part I: no convergence");
            const double u = y[m.nodes[n].dof + 1];
            if (u_prev < 0.0 && u >= 0.0) up.push_back(m.time - ga.dt * u / (u - u_prev));
            u_prev = u;
            dL = std::max(dL, (angular_momentum(m, y) - L0).norm() / L0.norm());
        }
        perr[c] = (up.back() - up.front()) / double(up.size() - 1) / T - 1.0;
        std::printf("     rigid rotor, %d steps per lateral period (%.1f deg of spin per step), %.0f turns: period "
                    "error %+.3e\n", spp[c], Om * T / spp[c] * 180.0 / kPi, Om * m.time / (2.0 * kPi), perr[c]);
    }
    std::printf("       angular momentum change %.1e\n", dL);
    check("rigid rotor: angular momentum constant through 40 turns (1e-12)", dL < 1e-12);
    check("rigid rotor: lateral period second order, error below 1e-4 at 200 steps per period",
          perr[0] / perr[1] > 3.8 && perr[0] / perr[1] < 4.2 && std::fabs(perr[1]) < 1e-4);

    // flexible shaft (12 elements, disks at a quarter and three quarters) on bearings at its ends in a casing beam (6
    // elements) held at its center by a ground spring; spin 1,000 rad/s, a lateral velocity of the disks
    Model m;
    const double Ls = 0.3, d = 0.02, E = 2.1e11, G = 8.1e10, rho = 7850.0, A = kPi * d * d / 4.0,
                 I = kPi * std::pow(d, 4) / 64.0;
    const Section ss = Section::diagonal(E * A, 0.886 * G * A, 0.886 * G * A, 2.0 * G * I, E * I, E * I, rho * A,
                                         rho * I, rho * I);
    const double Do = 0.12, Di = 0.116, Ac = kPi * (Do * Do - Di * Di) / 4.0,
                 Ic = kPi * (std::pow(Do, 4) - std::pow(Di, 4)) / 64.0;
    const Section sc = Section::diagonal(E * Ac, 0.5 * G * Ac, 0.5 * G * Ac, 2.0 * G * Ic, E * Ic, E * Ic, rho * Ac,
                                         rho * Ic, rho * Ic);
    const int s0 = m.add_node(Eigen::Vector3d::Zero()), s1 = m.add_node(Eigen::Vector3d(Ls, 0.0, 0.0));
    const int c0 = m.add_node(Eigen::Vector3d::Zero()), c1 = m.add_node(Eigen::Vector3d(Ls, 0.0, 0.0));
    const std::vector<int> sn = m.add_beam(s0, s1, 12, Eigen::Vector3d(0.0, 1.0, 0.0), ss);
    const std::vector<int> cn = m.add_beam(c0, c1, 6, Eigen::Vector3d(0.0, 1.0, 0.0), sc);
    const int nb0 = int(m.bodies.size());
    m.add_rigid_body(sn[3], 1.0, Eigen::Vector3d::Zero(), Eigen::Vector3d(2e-3, 1e-3, 1e-3).asDiagonal());
    m.add_rigid_body(sn[9], 1.5, Eigen::Vector3d::Zero(), Eigen::Vector3d(3e-3, 1.5e-3, 1.5e-3).asDiagonal());
    Mat6 Kb = Mat6::Zero(), Cb = Mat6::Zero(), Km = Mat6::Zero(), Cm = Mat6::Zero();
    Kb.diagonal() << 5e6, 2e6, 2e6, 0.0, 0.0, 0.0;
    Cb.diagonal() << 0.0, 100.0, 100.0, 0.0, 0.0, 0.0;
    Km.diagonal() << 1e7, 1e7, 1e7, 1e5, 1e5, 1e5;
    Cm.diagonal() << 0.0, 50.0, 50.0, 0.0, 0.0, 0.0;
    m.add_spring(c0, s0, Kb, Cb, Eigen::Matrix3d::Identity(), false, true);
    Kb(0, 0) = 0.0;
    m.add_spring(c1, s1, Kb, Cb, Eigen::Matrix3d::Identity(), false, true);
    m.add_spring(-1, cn[3], Km, Cm);
    m.number();
    Vec y0 = Vec::Zero(m.ndof);
    const Eigen::Vector3d W(1000.0, 0.0, 0.0);
    for (size_t e = 0; e < 12; ++e) {  // shaft elements: the first 12
        const GebElement& el = m.elems[e];
        Vec6 VW;
        VW << Eigen::Vector3d::Zero(), el.R0.transpose() * W;
        y0.segment<6>(el.dof + 12) = ss.Mass * VW;
    }
    for (int k = nb0; k < nb0 + 2; ++k) {
        Vec6 VW;
        VW << 0.0, 0.05 * (k - nb0 + 1), -0.03, W;
        y0.segment<6>(m.bodies[k].dof) = m.bodies[k].Mass * VW;
    }
    Vec ys[2] = {y0, y0}, yds[2];
    const double res_d = consistent_rates(m, ys[0], 1.0, yds[0], 1 << 30);
    const double res_s = consistent_rates(m, ys[1], 1.0, yds[1], 0);
    const double drate = (yds[1] - yds[0]).cwiseAbs().maxCoeff();
    for (int c = 0; c < 2; ++c) {
        Model mc = m;
        GenAlpha ga(2.0 * kPi / 1000.0 / 180.0, 0.6);  // 2 deg of spin per step
        if (!ga.start(mc, ys[c], yds[c], 1.0)) throw std::runtime_error("part I: start failed");
        for (int s = 1; s <= 360; ++s)
            if (!ga.step(mc, ys[c], yds[c], 1.0).converged) throw std::runtime_error("part I: no convergence");
    }
    const double dy = (ys[1] - ys[0]).cwiseAbs().maxCoeff() / ys[0].cwiseAbs().maxCoeff();
    std::printf("     flexible shaft in a casing, %d unknowns: rate residual dense %.1e, sparse %.1e; largest rate "
                "difference %.2e; after 2 turns (360 steps) state difference %.1e of the largest state\n", m.ndof,
                res_d, res_s, drate, dy);
    check("flexible shaft: the sparse rate solve satisfies the rate equations (1e-9 of the largest rate)",
          res_s < 1e-9 * yds[0].cwiseAbs().maxCoeff());
    check("flexible shaft: time steps from the sparse and dense rate solves agree (1e-8)", dy < 1e-8);
}

// ---------------------------------------------------------------------------------------------------------------- J
// the rotor of part H with n elements, spinning at W in the inertial frame on bearings with free relative rotation:
// the 40 eigenvalues nearest to 50i of the linearization about the steady spin. jd3 and ei3 are the transverse
// inertia of the disk and the bending stiffness of the shaft about the third axis (0.2 and 6.44e4: symmetric rotor)
struct SpinRotor {
    Model m;
    Vec y, yd;
    std::vector<std::complex<double>> s;
    int nconv = 0;
};
static SpinRotor spin_rotor(double W, int n, bool spatial, double jd3 = 0.2, double ei3 = 6.44e4,
                            double damp = 0.0, bool beam_spatial = false) {
    const double L = 1.0, EI = 6.44e4, mu = 15.4, id = 2.41e-3, md = 20.0, Jp = 0.4, Jd = 0.2, kb = 1e7, cb = 1e3;
    SpinRotor r;
    Model& m = r.m;
    const int a = m.add_node(Eigen::Vector3d::Zero()), b = m.add_node(Eigen::Vector3d(L, 0.0, 0.0));
    Section sec = Section::diagonal(4.1e8, 1e12, 1e12, 5e4, EI, ei3, mu, id, id);
    sec.damping = damp;
    const std::vector<int> ids = m.add_beam(a, b, n, Eigen::Vector3d::UnitY(), sec);
    m.add_rigid_body(ids[3 * n / 10], md, Eigen::Vector3d::Zero(), Eigen::Vector3d(Jp, Jd, jd3).asDiagonal());
    m.bodies[0].spatial = spatial;
    for (GebElement& el : m.elems) el.spatial = beam_spatial;
    Mat6 K0 = Mat6::Zero(), K1 = Mat6::Zero(), C = Mat6::Zero();
    K0.diagonal() << 1e9, kb, kb, 0.0, 0.0, 0.0;  // axial restraint at the first bearing
    K1.diagonal() << 0.0, kb, kb, 0.0, 0.0, 0.0;
    C.diagonal() << 0.0, cb, cb, 0.0, 0.0, 0.0;
    m.add_spring(-1, a, K0, C, Eigen::Matrix3d::Identity(), false, true);
    m.add_spring(-1, b, K1, C, Eigen::Matrix3d::Identity(), false, true);
    m.number();
    r.y = Vec::Zero(m.ndof);
    const Eigen::Vector3d Wv(W, 0.0, 0.0);
    for (const GebElement& el : m.elems) {
        Vec6 VW;
        VW << Eigen::Vector3d::Zero(), el.R0.transpose() * Wv;
        const Vec6 PH = sec.Mass * VW;
        if (el.spatial)
            r.y.segment<6>(el.dof + 12) << el.R0 * PH.head<3>(), el.R0 * PH.tail<3>();
        else
            r.y.segment<6>(el.dof + 12) = PH;
    }
    Vec6 VW;
    VW << Eigen::Vector3d::Zero(), Wv;
    r.y.segment<6>(m.bodies[0].dof) = m.bodies[0].Mass * VW;  // body axes are the a-frame axes at the start
    consistent_rates(m, r.y, 1.0, r.yd);
    const Modes ev = modes_sparse(m, r.y, r.yd, 1.0, 40, std::complex<double>(0.0, 50.0), 0, 1e-12, 300, true);
    r.s = ev.s;
    r.nconv = ev.nconv;
    return r;
}

static void part_j() {
    std::printf("J  the rotor of H spinning in the inertial frame: eigenvalues about the steady spin\n");
    const double Ws[4] = {0.0, 300.0, 1000.0, 3000.0};
    double worst = 0.0, worst_body = 0.0, worst_beam = 0.0, speed_err = 0.0, asym = 0.0;
    int compared = 0;
    bool converged = true;
    for (double W : Ws) {
        const SpinRotor a = spin_rotor(W, 40, true), b = spin_rotor(W, 40, false);
        const SpinRotor c = spin_rotor(W, 40, true, 0.2, 6.44e4, 0.0, true);
        const auto rot = rotor_modes(W, 40);
        converged = converged && a.nconv == 40 && b.nconv == 40 && c.nconv == 40;
        double w1 = 0.0;
        int n1 = 0;
        for (const auto& z : a.s) {
            // bending modes, which the bearings damp, inside half the radius of the set of the turning frame; in
            // that frame a whirl of the frequency w has the frequency w - W or w + W
            if (std::abs(z) > 8000.0 || std::abs(z) < 1.0) continue;  // 1: the free rotation about the axis
            if (std::fabs(z.real()) < 1e-6 * std::abs(z)) continue;
            double d = 1e300;
            for (const auto& s : rot)
                d = std::min({d, std::abs(s + std::complex<double>(0.0, W) - z),
                              std::abs(s - std::complex<double>(0.0, W) - z)});
            w1 = std::max(w1, d / std::abs(z));
            ++n1;
        }
        double w2 = 0.0;
        for (const auto& z : a.s) {
            if (std::abs(z) > 8000.0 || std::abs(z) < 1.0) continue;
            double d = 1e300;
            for (const auto& s : b.s) d = std::min(d, std::abs(s - z));
            w2 = std::max(w2, d / std::abs(z));
        }
        const SpinState st = spin_state(a.m, a.yd);
        speed_err = std::max(speed_err, std::fabs(st.speed - W));
        asym = std::max(asym, st.asymmetry);
        double w3 = 0.0;
        for (const auto& z : a.s) {
            if (std::abs(z) > 8000.0 || std::abs(z) < 1.0) continue;
            double d = 1e300;
            for (const auto& s : c.s) d = std::min(d, std::abs(s - z));
            w3 = std::max(w3, d / std::abs(z));
        }
        std::printf("   Omega %6.0f rad/s: %d bending eigenvalues below 8000 rad/s within %.1e of those of the turning "
                    "frame shifted by the speed; momenta in body axes within %.1e; beam momenta in a-frame axes "
                    "within %.1e\n", W, n1, w1, w2, w3);
        worst = std::max(worst, w1);
        worst_body = std::max(worst_body, w2);
        worst_beam = std::max(worst_beam, w3);
        compared += n1;
    }
    check("eigenvalues about the steady spin in the inertial frame equal those of the turning frame shifted by the "
          "speed (1e-8): 20 bending eigenvalues at each of four speeds",
          converged && compared == 4 * 20 && worst < 1e-8);
    check("rigid-body momenta in body axes give the same eigenvalues (1e-8)", worst_body < 1e-8);
    check("beam momenta in a-frame axes give the same eigenvalues (1e-8)", worst_beam < 1e-8);
    // the frozen linearization of the same state: its lowest forward and backward whirl are not those of the rotor
    {
        const SpinRotor a = spin_rotor(1000.0, 40, true);
        const Modes fr = modes_sparse(a.m, a.y, a.yd, 1.0, 40, std::complex<double>(0.0, 50.0));
        double lo_spin = 1e300, lo_frozen = 1e300;
        for (const auto& z : a.s)
            if (std::abs(z) > 1.0) lo_spin = std::min(lo_spin, std::abs(z));
        for (const auto& z : fr.s)
            if (std::abs(z) > 1.0) lo_frozen = std::min(lo_frozen, std::abs(z));
        std::printf("   1000 rad/s: lowest whirl %.1f rad/s about the steady spin, %.1f rad/s from the equations "
                    "frozen at the state\n", lo_spin, lo_frozen);
        check("the equations frozen at the spinning state give another lowest whirl (more than 10 % off)",
              std::fabs(lo_frozen / lo_spin - 1.0) > 0.1);
    }
    // measure of asymmetry: a disk whose transverse inertias differ by 1 %, a shaft whose bending stiffnesses differ
    // by 2 %
    const SpinRotor d = spin_rotor(1000.0, 40, true, 0.202), e = spin_rotor(1000.0, 40, true, 0.2, 1.02 * 6.44e4);
    const SpinState sd = spin_state(d.m, d.yd), se = spin_state(e.m, e.yd);
    std::printf("   symmetric rotor: asymmetry %.1e, speed error %.1e rad/s; disk inertias 1 %% apart: %.2e (body %d); "
                "bending stiffnesses 2 %% apart: %.2e (element %d)\n", asym, speed_err, sd.asymmetry, sd.body,
                se.asymmetry, se.elem);
    check("the state of a symmetric rotor: its speed (1e-9 rad/s) and no asymmetry (1e-12)",
          speed_err < 1e-9 && asym < 1e-12);
    check("a disk with unequal transverse inertias and a shaft with unequal bending stiffnesses are found, with "
          "measures between a tenth of and the relative difference",
          sd.body == 0 && sd.elem < 0 && sd.asymmetry > 1e-3 && sd.asymmetry < 1e-2 && se.elem >= 0 && se.body < 0 &&
              se.asymmetry > 2e-3 && se.asymmetry < 2e-2);
    // a state with rotation increments is refused
    bool refused = false;
    {
        const SpinRotor a = spin_rotor(300.0, 10, true);
        Vec y = a.y;
        y[a.m.elems[0].dof + 3] = 1e-3;
        Eigen::SparseMatrix<double> K, D;
        try {
            linearize(a.m, y, a.yd, 1.0, K, D, true);
        } catch (const std::runtime_error&) {
            refused = true;
        }
    }
    check("a state that holds rotation increments is refused", refused);
}

// ------------------------------------------------------------------------------------------------- K
// all eigenvalues of a cantilever with unequal section stiffnesses and a tip body (6 elements; dense solution)
static std::vector<std::complex<double>> cantilever_modes(double damp) {
    Model m;
    const int a = m.add_node(Eigen::Vector3d::Zero()), b = m.add_node(Eigen::Vector3d(0.8, 0.0, 0.0));
    m.nodes[a].fixed = true;
    Section sec = Section::diagonal(4.1e8, 1.2e8, 0.9e8, 5e4, 6.44e4, 9e4, 15.4, 2.41e-3, 3.2e-3);
    sec.damping = damp;
    m.add_beam(a, b, 6, Eigen::Vector3d::UnitY(), sec);
    m.add_rigid_body(b, 3.0, Eigen::Vector3d::Zero(), Eigen::Vector3d(0.02, 0.012, 0.015).asDiagonal());
    m.number();
    const Vec y = Vec::Zero(m.ndof);
    return modes(m, y, y, 1.0).s;
}

static void part_k() {
    std::printf("K  structural damping of beams\n");
    typedef std::complex<double> cplx;
    // at rest the damping matrix is the damping time times the stiffness matrix: a mode of the undamped frequency w
    // has the eigenvalues of s^2 + mu w^2 s + w^2 = 0
    const std::vector<cplx> s0 = cantilever_modes(0.0);
    double worst = 0.0;
    int nroots = 0, nreal = 0;
    for (double mu : {2e-5, 1e-3}) {
        const std::vector<cplx> s = cantilever_modes(mu);
        double w1 = 0.0;
        int n1 = 0, real1 = 0;
        for (const cplx& z : s0) {
            const double w = z.imag();
            if (!(w > 1.0 && w < 2e4)) continue;
            const cplx root = std::sqrt(cplx(mu * mu * w * w * w * w - 4.0 * w * w, 0.0));
            for (const cplx& r : {0.5 * (-mu * w * w + root), 0.5 * (-mu * w * w - root)}) {
                double d = 1e300;
                for (const cplx& x : s) d = std::min(d, std::abs(x - r));
                w1 = std::max(w1, d / std::abs(r));
                ++n1;
                if (r.imag() == 0.0) ++real1;
            }
        }
        std::printf("   cantilever, damping time %.0e s: %d roots of the modes below 20000 rad/s (%d real) within %.1e "
                    "of the eigenvalues (%d against %d without damping)\n", mu, n1, real1, w1, int(s.size()),
                    int(s0.size()));
        worst = std::max(worst, w1);
        nroots += n1;
        nreal += real1;
        if (s.size() != s0.size()) worst = 1.0;
    }
    check("a cantilever at rest: the eigenvalues are the roots of s^2 + mu w^2 s + w^2 for every mode below 20000 "
          "rad/s, with two damping times (1e-6)", nroots == 2 * 2 * 11 && nreal == 14 && worst < 1e-6);
    // a spinning shaft: the strain rates are those seen in the turning section. The eigenvalues about the steady spin
    // in the inertial frame against those of the frame turning with the rotor, where the shaft is at rest
    double worst_spin = 0.0;
    int compared = 0;
    bool converged = true, unstable = true;
    for (double W : {300.0, 1000.0, 3000.0}) {
        const SpinRotor a = spin_rotor(W, 40, true, 0.2, 6.44e4, 2e-5), u = spin_rotor(W, 40, true);
        const auto rot = rotor_modes(W, 40, 2e-5);
        converged = converged && a.nconv == 40 && u.nconv == 40;
        // torsion and axial modes: without the damping of the shaft, the bearings leave them undamped. The model of
        // the turning frame has a torsional restraint, so they are left out
        std::vector<double> other;
        for (const auto& z : u.s)
            if (std::abs(z) > 1.0 && std::fabs(z.real()) < 1e-6 * std::abs(z)) other.push_back(std::fabs(z.imag()));
        double w1 = 0.0, growth = -1e300;
        int n1 = 0;
        for (const auto& z : a.s) {
            if (std::abs(z) > 8000.0 || std::abs(z) < 1.0) continue;
            bool bending = true;
            for (double wo : other) bending = bending && std::fabs(std::fabs(z.imag()) - wo) > 0.01 * wo;
            if (!bending) continue;
            double d = 1e300;
            for (const auto& s : rot)
                d = std::min({d, std::abs(s + cplx(0.0, W) - z), std::abs(s - cplx(0.0, W) - z)});
            w1 = std::max(w1, d / std::abs(z));
            growth = std::max(growth, z.real());
            ++n1;
        }
        std::printf("   Omega %6.0f rad/s, damping time 2e-5 s: %d bending eigenvalues below 8000 rad/s within %.1e of "
                    "those of the turning frame; largest real part %.3f 1/s\n", W, n1, w1, growth);
        worst_spin = std::max(worst_spin, w1);
        compared += n1;
        unstable = unstable && (growth > 0.0) == (W > 500.0);
    }
    check("a spinning damped shaft: eigenvalues about the steady spin equal those of the turning frame shifted by the "
          "speed (1e-9), 20 at each of three speeds", converged && compared == 3 * 20 && worst_spin < 1e-9);
    check("with the bearing damping of this rotor the whirl is stable at 300 rad/s and grows at 1000 and 3000 rad/s",
          unstable);
}

// ---------------------------------------------------------------------------------------------------------------- L
// A steel shaft (0.4 m long, 30 mm, 8 elements, structural damping) on a damped bearing spring at each end spins at W
// about its axis under gravity along -z, in an analysis frame that moves at the constant velocity va. The run starts
// with the shaft straight and takes `turns` turns of `steps` time steps each; v_kick is an initial velocity of the
// shaft along y relative to the frame, rho the spectral radius of the time integration.
struct ShaftRun {
    Eigen::Vector2d mean = Eigen::Vector2d::Zero();  // mean force of the bearings on the shaft across the axis (y, z)
    std::vector<Eigen::Vector2d> mid;                // displacement of the middle node across the axis, every step
    double mass = 0.0;
    double coef = 0.0;  // |1/24 + B/2|, B = am (1 - am) - af (1 - af) - gm (1 - gm), of the time integration
};
static ShaftRun shaft_run(bool spatial, const Eigen::Vector3d& va, double W, int steps, int turns, int mean_turns,
                          double v_kick = 0.0, double rho = 0.6) {
    const double L = 0.4, d = 0.03, E = 2.1e11, G = 8.1e10, dens = 7850.0, A = kPi * d * d / 4.0,
                 I = kPi * std::pow(d, 4) / 64.0, kb = 2e7, cb = 2e3;
    const int n = 8;
    Model m;
    const int a = m.add_node(Eigen::Vector3d::Zero()), b = m.add_node(Eigen::Vector3d(L, 0.0, 0.0));
    Section sec = Section::diagonal(E * A, 0.886 * G * A, 0.886 * G * A, 2.0 * G * I, E * I, E * I, dens * A,
                                    dens * I, dens * I);
    sec.damping = 2e-5;
    const std::vector<int> ids = m.add_beam(a, b, n, Eigen::Vector3d::UnitY(), sec);
    for (GebElement& el : m.elems) el.spatial = spatial;
    Mat6 K0 = Mat6::Zero(), K1 = Mat6::Zero(), C = Mat6::Zero();
    K0.diagonal() << 1e9, kb, kb, 0.0, 0.0, 0.0;  // axial restraint at the first bearing
    K1.diagonal() << 0.0, kb, kb, 0.0, 0.0, 0.0;
    C.diagonal() << 0.0, cb, cb, 0.0, 0.0, 0.0;
    m.add_spring(-1, a, K0, C, Eigen::Matrix3d::Identity(), false, true);
    m.add_spring(-1, b, K1, C, Eigen::Matrix3d::Identity(), false, true);
    m.va = va;
    m.gravity = Eigen::Vector3d(0.0, 0.0, -9.81);
    m.number();
    Vec y = Vec::Zero(m.ndof), yd = Vec::Zero(m.ndof);
    const Eigen::Vector3d v0 = va + Eigen::Vector3d(0.0, v_kick, 0.0), w0(W, 0.0, 0.0);
    for (const GebElement& el : m.elems) {
        Vec6 VW;
        VW << el.R0.transpose() * v0, el.R0.transpose() * w0;
        const Vec6 PH = sec.Mass * VW;
        if (spatial)
            y.segment<6>(el.dof + 12) << el.R0 * PH.head<3>(), el.R0 * PH.tail<3>();
        else
            y.segment<6>(el.dof + 12) = PH;
    }
    consistent_rates(m, y, 1.0, yd);
    GenAlpha ga(2.0 * kPi / W / steps, rho);
    if (!ga.start(m, y, yd, 1.0)) throw std::runtime_error("part L: start failed");
    ShaftRun r;
    r.mass = dens * A * L;
    r.coef = std::fabs(1.0 / 24.0 + 0.5 * (ga.am * (1.0 - ga.am) - ga.af * (1.0 - ga.af) - ga.gm * (1.0 - ga.gm)));
    const int da = m.nodes[a].dof, db = m.nodes[b].dof, dm = m.nodes[ids[n / 2]].dof;
    Eigen::Vector2d sum = Eigen::Vector2d::Zero();
    for (int s = 1; s <= turns * steps; ++s) {
        if (!ga.step(m, y, yd, 1.0).converged) throw std::runtime_error("part L: no convergence");
        r.mid.push_back(Eigen::Vector2d(y[dm + 1], y[dm + 2]));
        if (s > (turns - mean_turns) * steps) sum += Eigen::Vector2d(y[da + 1] + y[db + 1], y[da + 2] + y[db + 2]);
    }
    r.mean = -kb * sum / double(mean_turns * steps);
    return r;
}

static void part_l() {
    std::printf("L  beam momenta in a-frame axes\n");
    // one element at an arbitrary state: the equations with momenta in a-frame axes against those with momenta in the
    // section frame at the same motion, p = R P and p' = R (P' + O x P) with O the angular velocity of the section
    // relative to the a frame, in section axes. The rate of the rotation increment is the one that the momenta give
    // (the row of the angular velocity is zero): the balances of the two forms differ by that row times the momenta.
    double dres = 0.0, dsum = 0.0;
    {
        GebElement e;
        e.dL = 0.25;
        e.R0 = rotmat(Eigen::Vector3d(0.2, -0.4, 0.3));
        e.Cref = rotmat(Eigen::Vector3d(0.5, 0.1, -0.7));
        e.rc = Eigen::Vector3d(0.3, -0.2, 0.5);
        e.S = Section::diagonal(4e6, 1e6, 2e6, 300.0, 100.0, 400.0, 1.0, 1e-3, 1e-3).K.inverse();
        e.mu = 2.0;
        e.xi = Eigen::Vector3d(0.0, 0.01, -0.02);
        e.Minv = rigid_mass_matrix(e.mu, e.xi, Eigen::Vector3d(4e-3, 1e-3, 3e-3).asDiagonal()).inverse();
        e.damp = 1e-3;
        const Eigen::Vector3d va(3.0, -2.0, 5.0), wa(0.4, -0.3, 0.2), g(0.5, -9.0, 2.0);
        double z[GEB_NZ], zd[GEB_NZ], z2[GEB_NZ], zd2[GEB_NZ], r1[18], r2[18];
        for (int i = 0; i < GEB_NZ; ++i) {
            z[i] = std::sin(1.7 * i + 0.3);
            zd[i] = 2.0 * std::cos(2.3 * i - 0.4);
        }
        for (int i = 3; i < 6; ++i) z[i] *= 0.5;  // rotation increment
        const Eigen::Vector3d dth(z[3], z[4], z[5]);
        const Eigen::Matrix3d Rref = e.Cref * e.R0, R = rotmat(dth) * Rref;
        Vec6 PH0;
        PH0 << z[12], z[13], z[14], z[15], z[16], z[17];
        const Eigen::Vector3d O = Vec6(e.Minv * PH0).tail<3>() - R.transpose() * wa;
        const Eigen::Vector3d dthd = Eigen::Matrix3d(jac_right(dth)).inverse() * (Rref * O);
        for (int i = 0; i < 3; ++i) zd[3 + i] = dthd[i];
        std::copy(z, z + GEB_NZ, z2);
        std::copy(zd, zd + GEB_NZ, zd2);
        for (int k = 12; k < 18; k += 3) {
            const Eigen::Vector3d P(z[k], z[k + 1], z[k + 2]), Pd(zd[k], zd[k + 1], zd[k + 2]);
            const Eigen::Vector3d p = R * P, pd = R * (Pd + O.cross(P));
            for (int i = 0; i < 3; ++i) {
                z2[k + i] = p[i];
                zd2[k + i] = pd[i];
            }
        }
        geb_dynamic<double>(e, va, wa, z, zd, r1, g);
        e.spatial = true;
        geb_dynamic<double>(e, va, wa, z2, zd2, r2, g);
        double big = 0.0;
        for (int i = 0; i < 18; ++i) {
            big = std::max(big, std::fabs(r1[i]));
            dres = std::max(dres, std::fabs(r1[i] - r2[i]));
        }
        dres /= big;
        // energy and momenta of a model of this element at the same state
        Model ms[2];
        double Ek[2];
        Eigen::Vector3d pl[2], hl[2];
        for (int c = 0; c < 2; ++c) {
            Model& m = ms[c];
            const int a = m.add_node(Eigen::Vector3d::Zero()), b = m.add_node(Eigen::Vector3d(0.25, 0.0, 0.0));
            Section s = Section::diagonal(4e6, 1e6, 2e6, 300.0, 100.0, 400.0, 1.0, 1e-3, 1e-3);
            s.Mass = rigid_mass_matrix(e.mu, e.xi, Eigen::Vector3d(4e-3, 1e-3, 3e-3).asDiagonal());
            m.add_beam(a, b, 1, Eigen::Vector3d::UnitY(), s);
            m.elems[0].spatial = c == 1;
            m.elems[0].Cref = e.Cref;
            m.number();
            Vec y = Vec::Zero(m.ndof);
            const GebElement& el = m.elems[0];
            const Eigen::Matrix3d Re = rotmat(dth) * el.Cref * el.R0;
            y.segment<3>(el.dof) << z[0], z[1], z[2];
            y.segment<3>(el.dof + 3) = dth;
            Vec6 PH;
            PH << z[12], z[13], z[14], z[15], z[16], z[17];
            if (c == 1) {
                const Vec6 B = PH;
                PH << Re * B.head<3>(), Re * B.tail<3>();
            }
            y.segment<6>(el.dof + 12) = PH;
            Ek[c] = kinetic_energy(m, y);
            pl[c] = linear_momentum(m, y);
            hl[c] = angular_momentum(m, y);
        }
        dsum = std::max({std::fabs(Ek[1] / Ek[0] - 1.0), (pl[1] - pl[0]).norm() / pl[0].norm(),
                         (hl[1] - hl[0]).norm() / hl[0].norm()});
    }
    std::printf("   one element at an arbitrary state in a moving and turning frame: the 18 rows of the two forms "
                "differ by %.1e of the largest row; kinetic energy and momenta by %.1e\n", dres, dsum);
    check("the equations with momenta in a-frame axes are those of the section-frame form at the same motion (1e-13), "
          "and the energy and the momenta of the model are the same (1e-14)", dres < 1e-13 && dsum < 1e-14);

    // spinning shaft in a frame that moves across its axis
    const double W = 1000.0, V = 5.0;
    const Eigen::Vector3d va(0.0, 0.0, V), rest = Eigen::Vector3d::Zero();
    const ShaftRun s0 = shaft_run(false, rest, W, 90, 40, 8), s1 = shaft_run(false, va, W, 90, 40, 8),
                   s2 = shaft_run(false, va, W, 180, 40, 8);
    const ShaftRun p0 = shaft_run(true, rest, W, 90, 40, 8), p1 = shaft_run(true, va, W, 90, 40, 8);
    const ShaftRun q0 = shaft_run(false, rest, W, 90, 40, 8, 0.0, 0.9),
                   q1 = shaft_run(false, va, W, 90, 40, 8, 0.0, 0.9);
    const double weight = s0.mass * 9.81, x = 2.0 * kPi / 90.0;
    const double predicted = s0.coef * s0.mass * V * W * x * x;
    const double f1 = (s1.mean - s0.mean).norm(), f2 = (s2.mean - s0.mean).norm();
    const double f9 = (q1.mean - q0.mean).norm(), predicted9 = q0.coef * q0.mass * V * W * x * x;
    double dmid = 0.0, sag = 0.0;
    for (size_t k = 0; k < p0.mid.size(); ++k) {
        dmid = std::max(dmid, (p1.mid[k] - p0.mid[k]).norm());
        sag = std::max(sag, p0.mid[k].norm());
    }
    const double fp = (p1.mean - p0.mean).norm();
    std::printf("   shaft of %.3f kg at %.0f rad/s, 90 steps per turn, frame velocity %.0f m/s across the axis, mean "
                "over the last 8 of 40 turns\n   at rest: bearing force (%.2e, %.6f) N, weight %.6f N\n"
                "   momenta in the section frame: the frame velocity adds (%.4f, %.4f) N; predicted magnitude "
                "c m V W (W dt)^2 = %.4f N with c = %.5f; ratio %.4f; with half the step %.4f N, ratio of the two "
                "%.3f; with the spectral radius 0.9 %.4f N, c = %.5f, ratio %.4f\n   momenta in a-frame axes: "
                "the frame velocity changes the mean force by %.1e N and the displacement of the middle by %.1e of "
                "its largest value\n",
                s0.mass, W, V, s0.mean[0], s0.mean[1], weight, s1.mean[0] - s0.mean[0], s1.mean[1] - s0.mean[1],
                predicted, s0.coef, f1 / predicted, f2, f1 / f2, f9, q0.coef, f9 / predicted9, fp, dmid / sag);
    check("at rest the two bearings hold the weight of the spinning shaft (1e-6), with both forms",
          std::fabs(s0.mean[1] / weight - 1.0) < 1e-6 && std::fabs(s0.mean[0]) < 1e-6 * weight &&
              std::fabs(p0.mean[1] / weight - 1.0) < 1e-6 && std::fabs(p0.mean[0]) < 1e-6 * weight);
    check("momenta in the section frame: a frame velocity across the axis adds a constant force across both, "
          "c m V W (W dt)^2 within 0.5 % at the spectral radii 0.6 and 0.9, second order in the step (ratio 3.9 "
          "to 4.1)",
          std::fabs(f1 / predicted - 1.0) < 0.005 && std::fabs(f9 / predicted9 - 1.0) < 0.005 && f1 / f2 > 3.9 &&
              f1 / f2 < 4.1 &&
              std::fabs(s1.mean[0] - s0.mean[0]) > 0.99 * f1);
    check("momenta in a-frame axes: the frame velocity changes neither the mean bearing force (1e-12 of the weight) "
          "nor the motion (1e-11 of the largest displacement)", fp < 1e-12 * weight && dmid < 1e-11 * sag);

    // the two forms converge to one solution: response to an initial velocity across the axis, first 3 turns
    double e[2] = {0.0, 0.0};
    for (int c = 0; c < 2; ++c) {
        const int steps = c == 0 ? 90 : 180;
        const ShaftRun a = shaft_run(false, rest, W, steps, 3, 1, 0.01),
                       b = shaft_run(true, rest, W, steps, 3, 1, 0.01);
        double big = 0.0;
        for (size_t k = 0; k < a.mid.size(); ++k) {
            e[c] = std::max(e[c], (a.mid[k] - b.mid[k]).norm());
            big = std::max(big, a.mid[k].norm());
        }
        e[c] /= big;
    }
    std::printf("   response to an initial velocity across the axis, 3 turns: the two forms differ by %.2e of the "
                "largest displacement at 90 steps per turn and %.2e at 180 (ratio %.2f)\n", e[0], e[1], e[0] / e[1]);
    check("the responses of the two forms approach each other at second order in the step (ratio 3.5 to 4.5), within "
          "1e-2 at 180 steps per turn", e[0] / e[1] > 3.5 && e[0] / e[1] < 4.5 && e[1] < 1e-2);
}

// ------------------------------------------------------------------------------------------------- M
static void part_m() {
    std::printf("M  bodies without a rotary inertia\n");
    for (int shape : {1, 2}) {
        const PendulumResult a = pendulum(200, false, shape), b = pendulum(400, false, shape);
        std::printf("   %s: period error %+.3e and %+.3e with 200 and 400 steps/period, max |E/E0-1| %.1e and %.1e, "
                    "reaction error %.1e and %.1e, Newton %.1f it/step\n", shape == 1 ? "point mass" : "thin rod",
                    a.period, b.period, a.dE, b.dE, a.dF, b.dF, b.its);
        check(shape == 1 ? "point mass: period, pivot force and energy of second order"
                         : "thin rod: period, pivot force and energy of second order",
              std::log2(a.period / b.period) > 1.9 && std::fabs(a.period) < 1e-3 && std::log2(a.dF / b.dF) > 1.8 &&
                  std::log2(a.dE / b.dE) > 1.8 && b.dE < 2e-3);
    }
    auto beam = [](const Eigen::Vector3d& J, const Eigen::Vector3d& c) {
        Model m;
        const int a = m.add_node(Eigen::Vector3d::Zero()), b = m.add_node(Eigen::Vector3d(0.8, 0.0, 0.0));
        m.nodes[a].fixed = true;
        m.add_beam(a, b, 6, Eigen::Vector3d::UnitY(),
                   Section::diagonal(4.1e8, 1.2e8, 0.9e8, 5e4, 6.44e4, 9e4, 15.4, 2.41e-3, 3.2e-3));
        m.add_rigid_body(b, 3.0, c, J.asDiagonal());
        m.number();
        const Vec y = Vec::Zero(m.ndof);
        std::vector<double> w;
        for (const std::complex<double>& s : modes(m, y, y, 1.0).s)
            if (s.imag() > 1.0 && s.imag() < 5e4) w.push_back(s.imag());
        std::sort(w.begin(), w.end());
        return w;
    };
    double worst = 0.0;
    size_t least = 100;
    for (const Eigen::Vector3d& c : {Eigen::Vector3d(0, 0, 0), Eigen::Vector3d(0.05, 0.02, 0.0)}) {
        const std::vector<double> w = beam(Eigen::Vector3d::Zero(), c), v = beam(Eigen::Vector3d::Constant(1e-11), c);
        least = std::min({least, w.size(), v.size()});
        for (size_t i = 0; i < 8 && i < w.size() && i < v.size(); ++i)
            worst = std::max(worst, std::fabs(w[i] / v[i] - 1.0));
    }
    std::printf("   beam with a point mass, on the node and beside it: largest difference of 8 frequencies %.1e\n",
                worst);
    check("frequencies of a beam with a point mass equal those with an inertia of 1e-11 kg m^2 within 1e-7",
          least >= 8 && worst < 1e-7);
    auto refused = [](double mass, const Eigen::Vector3d& J) {
        Model m;
        m.add_node(Eigen::Vector3d::Zero());
        try {
            m.add_rigid_body(0, mass, Eigen::Vector3d::Zero(), J.asDiagonal());
        } catch (const std::exception&) {
            return true;
        }
        return false;
    };
    check("a mass of zero and a negative inertia are refused",
          refused(0.0, Eigen::Vector3d::Ones()) && refused(1.0, Eigen::Vector3d(1.0, -0.1, 1.0)));
}

int main(int argc, char** argv) {
    rd::start_process();
    const auto t0 = std::chrono::steady_clock::now();
    for (int i = 1; i < argc; ++i) {
        if (std::string(argv[i]) == "--body")
            g_spatial = false;
        else
            g_ref_rotor = argv[i];
    }
    if (!g_spatial) std::printf("comparison run: rigid-body momenta in body axes (A, B, D, E)\n");
    try {
        part_ab();
        if (g_spatial) part_c();
        part_d();
        part_e();
        if (g_spatial) {
            part_f();
            part_g();
            part_h();
            part_i();
            part_j();
            part_k();
            part_l();
            part_m();
        }
    } catch (const std::exception& e) {
        std::printf("EXCEPTION: %s\n", e.what());
        all_ok = false;
    }
    const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    if (!g_spatial)
        std::printf("comparison run finished, checks reported only (%.1f s)\n", sec);
    else
        std::printf("%s (%.1f s)\n", all_ok ? "ALL CHECKS PASSED" : "SOME CHECKS FAILED", sec);
    return all_ok ? 0 : 1;
}
