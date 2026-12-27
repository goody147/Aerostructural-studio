// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026 RotorDyn Studio contributors
//
// t_mb_fd.cpp - tangents and potentials of the rigid body, spring, joint and gravity terms.
//
// 1. The assembled Jacobian ce dr/dy1 + cy dr/dya + cyd dr/dyda of a model holding every element type (a beam with a
//    mass-center offset under gravity, rigid bodies with offsets, node-node and ground springs with full 6x6 matrices
//    in rotated axes, the stationary ground damper in a turning a frame, and clamp, spherical, revolute and driven
//    revolute joints) is compared with central differences at random states.
// 2. Conservative terms: with zero momenta and rates, the node balance rows of springs (no damping) and of the
//    weight of rigid bodies must be the gradient of strain_energy + gravity_energy with respect to the node
//    displacements and spatial virtual rotations, i.e. dV/d(dthhat) = J_l(dthhat)^T (moment row).
// 3. Gear meshes: the Jacobian of a model with an external helical mesh (smooth backlash in forward contact, back
//    contact and separation; damping, Fourier stiffness, transmission error) and an internal spur mesh against a
//    fixed ring gear (linear law, flank -1, table stiffness) is compared with central differences. The gear axes are
//    tilted, the reference orientations have large spins and tilts of 1e-3 rad, and the rotation increments are
//    parallel to the gear axes (the mesh tangent treats them so; see elem/gear_mesh.hpp).
// 4. Engine and governors: the Jacobian of a two-spool engine (test file of the gas-path library) on a turning and
//    tilted casing node, with an internal spool on a quill shaft to an output node and a geared spool, its fuel flow
//    taken from a PID fuel governor that reads the geared node relative to the casing, a second governor on one
//    node with limits at the output, and two rotary loads (output shaft against the casing, geared node against the
//    a frame), is compared with central differences at random states near the design speed.
//    (Check 8 repeats it with the net thrust on the casing node and in a turning a frame.)
// 5. Rotary loads alone: Jacobian against central differences at random rotations and rates.
// 6. Springs with free rotation (translations only): the Jacobian of a node-node spring and a ground spring (full 3x3
//    translational matrices in rotated axes; the stationary ground damper in a turning a frame) against central
//    differences at relative rotations of 4 rad, beyond pi; their node rows against the gradient of the strain energy
//    (inertial frame, zero rates); and, below pi, their residual against that of an ordinary spring with the same
//    translational matrices.
// 7. Consistent rates: the sparse solve (models above the dense limit) satisfies the rate equations of the models of
//    checks 1, 4 and 6 at random states as well as the dense solve does (least-squares residual), and gives the
//    dense rates where the rate equations
//    determine every rate (check 6; with beams, rates alternating from element to element can be free, and the two
//    solves then choose differently: t_mb_rigid I compares the time steps instead). For beams that turn without section
//    forces and with reactions at their roots the rate equations have no solution; the sparse solve must then give the
//    rates of least norm among those of least residual of the scaled equations, from a complete orthogonal
//    decomposition.
// 9. Springs with tilt terms, laws and friction. The Jacobian against central differences for springs with free
//    rotation whose matrices hold tilt terms, with a squeeze film or a contact with friction, and for ordinary springs
//    with the same laws, at relative rotations of 4 rad (free rotation) and 1 rad. The node rows of springs with
//    tilt stiffness against the gradient of the strain energy. The power of the friction: the forces and moments
//    that the friction adds at the two nodes, times the velocities of the nodes, take energy out at every state.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <string>
#include <vector>

#include <Eigen/Dense>

#include "core/process.hpp"
#include "lat/nonlinear.hpp"
#include "mb/dynamics.hpp"

using namespace rd;

static std::mt19937 rng(12345);
static double urand(double a, double b) { return std::uniform_real_distribution<double>(a, b)(rng); }
static Eigen::Vector3d rvec(double s) { return Eigen::Vector3d(urand(-s, s), urand(-s, s), urand(-s, s)); }
static Mat6 rmat6(double s) {
    Mat6 A;
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j) A(i, j) = urand(-s, s);
    return A;
}
static Mat6 spd6(double s) {
    const Mat6 A = rmat6(1.0);
    return s * (A.transpose() * A + 2.0 * Mat6::Identity());
}

static Model build(bool damping, bool frame, bool beam = true) {
    Model m;
    const int A = m.add_node(Eigen::Vector3d(0.0, 0.0, 0.0));
    const int B = m.add_node(Eigen::Vector3d(0.3, 0.1, -0.2));
    const int Cf = m.add_node(Eigen::Vector3d(-0.5, 0.2, 0.1));
    const int D = m.add_node(Eigen::Vector3d(0.8, -0.3, 0.4));
    m.nodes[Cf].fixed = true;
    Section s;
    s.K = spd6(50.0);
    s.Mass = rigid_mass_matrix(1.3, Eigen::Vector3d(0.0, 0.02, -0.01),
                               Eigen::Vector3d(0.004, 0.001, 0.003).asDiagonal());
    if (beam) m.add_beam(B, D, 2, Eigen::Vector3d(0.0, 0.0, 1.0), s);
    Eigen::Matrix3d J1;
    J1 << 0.30, 0.02, -0.01, 0.02, 0.25, 0.03, -0.01, 0.03, 0.40;
    m.add_rigid_body(A, 2.0, Eigen::Vector3d(0.10, -0.05, 0.07), J1);
    m.add_rigid_body(B, 1.5, Eigen::Vector3d(-0.04, 0.06, 0.02), 0.5 * J1);
    const Eigen::Matrix3d Q = rotmat(Eigen::Vector3d(0.3, -0.5, 0.2));
    m.add_spring(A, B, spd6(20.0), damping ? spd6(0.7) : Mat6::Zero().eval(), Q);
    m.add_spring(Cf, A, spd6(15.0), damping ? spd6(0.4) : Mat6::Zero().eval(), Q.transpose());
    Mat6 Kd = Mat6::Zero(), Cd = Mat6::Zero();
    Kd.diagonal() << 40.0, 40.0, 60.0, 5.0, 5.0, 3.0;
    Cd.diagonal() << 0.8, 0.8, 1.1, 0.0, 0.0, 0.0;
    m.add_spring(-1, D, Kd, damping ? Cd : Mat6::Zero().eval(), Eigen::Matrix3d::Identity(), damping && frame);
    m.add_joint(JOINT_CLAMP, A, D);
    m.add_joint(JOINT_SPHERICAL, -1, A);
    m.add_joint(JOINT_REVOLUTE, B, D, Eigen::Vector3d(0.2, 0.9, -0.3));
    m.add_joint(JOINT_REVOLUTE, Cf, B, Eigen::Vector3d(1.0, 0.1, 0.4),
                [](double t) { return 0.3 + 0.7 * t + 0.2 * std::sin(3.0 * t); });
    m.add_joint(JOINT_REVOLUTE, -1, D, Eigen::Vector3d(-0.4, 0.3, 1.0), [](double t) { return 1.1 * t; });
    if (frame) {
        m.va = Eigen::Vector3d(0.4, -0.2, 0.1);
        m.wa = Eigen::Vector3d(0.3, 0.5, -0.7);
    }
    m.gravity = Eigen::Vector3d(0.5, -9.81, 1.2);
    m.time = 0.37;
    m.number();
    for (Node& n : m.nodes)
        if (!n.fixed) n.Cref = rotmat(rvec(0.6));
    for (GebElement& e : m.elems) e.Cref = rotmat(rvec(0.6));
    for (Joint& j : m.joints) {
        j.Qref = rotmat(rvec(0.5));
        j.phi_ref = urand(-3.0, 3.0);
    }
    return m;
}

static Vec random_state(const Model& m, double rot, double other) {
    Vec y(m.ndof);
    for (int i = 0; i < m.ndof; ++i) y[i] = urand(-other, other);
    for (const GebElement& e : m.elems) y.segment<3>(e.dof + 3) = rvec(rot);
    for (const Node& n : m.nodes)
        if (!n.fixed) y.segment<3>(n.dof + 3) = rvec(rot);
    return y;
}

// model of check 7: twisted and tapered beams of eight elements on a hub node that turns about the z axis, with a rigid
// body at the hub if body is set
static Model turning_beams(int blades, bool body) {
    Model m;
    const int hub = m.add_node(Eigen::Vector3d::Zero());
    std::vector<Section> s(8);
    std::vector<double> twist(8);
    for (int e = 0; e < 8; ++e) {
        const double c = 1.0 - 0.07 * e;  // taper
        twist[e] = 0.9 - 0.08 * e;
        s[e].K = (Vec6() << 4e7 * c, 1e7 * c, 1e7 * c, 2e3 * c, 4e3 * c, 9e4 * c).finished().asDiagonal();
        s[e].Mass = rigid_mass_matrix(2.1 * c, Eigen::Vector3d(0.0, 0.004 * c, 0.0),
                                      c * c * Eigen::Vector3d(1.1e-3, 1e-4, 1e-3).asDiagonal());
    }
    for (int k = 0; k < blades; ++k) {
        const double a = 0.4 + 2.0 * 3.14159265358979323846 * k / blades;
        const Eigen::Vector3d r(std::cos(a), std::sin(a), 0.0);
        const int root = m.add_node(0.1 * r), tip = m.add_node(1.2 * r);
        m.add_joint(JOINT_CLAMP, hub, root);
        m.add_beam(root, tip, 8, Eigen::Vector3d(0.0, 0.0, 1.0), s, twist);
    }
    m.add_joint(JOINT_REVOLUTE, -1, hub, Eigen::Vector3d::UnitZ(), [](double t) { return 200.0 * t; });
    if (body) m.add_rigid_body(hub, 5.0, Eigen::Vector3d::Zero(), 0.02 * Eigen::Matrix3d::Identity());
    m.number();
    return m;
}

// solution of least norm among those of least residual of the rate equations, scaled to largest entries of 1 (first the
// equations, then the unknowns), from a complete orthogonal decomposition; res is the largest residual
static Vec least_norm_rates(const Model& m, const Vec& y, double& res) {
    const Vec zero = Vec::Zero(m.ndof);
    Eigen::SparseMatrix<double> K, Ds;
    Vec r0;
    linearize(m, y, zero, 1.0, K, Ds);
    assemble(m, y, y, zero, 1.0, 1.0, 0.0, 1.0, r0, nullptr);
    const Eigen::MatrixXd D(Ds);
    std::vector<int> rows, cols;
    for (int i = 0; i < m.ndof; ++i) {
        if (D.row(i).cwiseAbs().maxCoeff() > 0.0) rows.push_back(i);
        if (D.col(i).cwiseAbs().maxCoeff() > 0.0) cols.push_back(i);
    }
    Eigen::MatrixXd A(rows.size(), cols.size());
    Vec b(rows.size());
    for (size_t i = 0; i < rows.size(); ++i) {
        const double scale = D.row(rows[i]).cwiseAbs().maxCoeff();
        b[i] = -r0[rows[i]] / scale;
        for (size_t j = 0; j < cols.size(); ++j) A(i, j) = D(rows[i], cols[j]) / scale;
    }
    const Vec S = A.cwiseAbs().colwise().maxCoeff().transpose();
    A = (A * S.cwiseInverse().asDiagonal()).eval();
    Eigen::CompleteOrthogonalDecomposition<Eigen::MatrixXd> cod;
    cod.setThreshold(1e-10);
    cod.compute(A);
    const Vec x = cod.solve(b);
    Vec yd = zero;
    for (size_t j = 0; j < cols.size(); ++j) yd[cols[j]] = x[j] / S[j];
    Vec r;
    assemble(m, y, y, yd, 1.0, 1.0, 0.0, 1.0, r, nullptr);
    res = 0.0;
    for (int i : rows) res = std::max(res, std::fabs(r[i]));
    return yd;
}

// model of check 6: two bodies on a node-node spring and a ground spring, free rotation unless ordinary is set; the
// reference rotation of node B is that of node A turned by rel rad about a random axis
static Model build_free(bool frame, bool ordinary, double rel) {
    Model m;
    const int A = m.add_node(Eigen::Vector3d(0.1, 0.2, -0.1)), B = m.add_node(Eigen::Vector3d(0.5, -0.1, 0.3));
    Eigen::Matrix3d J1;
    J1 << 0.30, 0.02, -0.01, 0.02, 0.25, 0.03, -0.01, 0.03, 0.40;
    m.add_rigid_body(A, 2.0, Eigen::Vector3d(0.10, -0.05, 0.07), J1);
    m.add_rigid_body(B, 1.5, Eigen::Vector3d(-0.04, 0.06, 0.02), 0.5 * J1);
    const Eigen::Matrix3d Q = rotmat(Eigen::Vector3d(0.3, -0.5, 0.2));
    Mat6 K1 = Mat6::Zero(), C1 = Mat6::Zero(), K2 = Mat6::Zero(), C2 = Mat6::Zero();
    K1.topLeftCorner<3, 3>() = spd6(20.0).topLeftCorner<3, 3>();
    C1.topLeftCorner<3, 3>() = spd6(0.7).topLeftCorner<3, 3>();
    K2.diagonal().head<3>() << 40.0, 40.0, 60.0;
    C2.diagonal().head<3>() << 0.8, 0.8, 1.1;
    m.add_spring(A, B, K1, C1, Q, false, !ordinary);
    m.add_spring(-1, B, K2, C2, Eigen::Matrix3d::Identity(), frame, !ordinary);
    if (frame) {
        m.va = Eigen::Vector3d(0.4, -0.2, 0.1);
        m.wa = Eigen::Vector3d(0.3, 0.5, -0.7);
    }
    m.time = 0.37;
    m.number();
    m.nodes[A].Cref = rotmat(rvec(0.6));
    m.nodes[B].Cref = rotmat(Eigen::Vector3d(rel * rvec(1.0).normalized())) * m.nodes[A].Cref;
    return m;
}

// model of check 9: two bodies on a node-node spring (the first) and a ground spring
//   0: node-node with free rotation, full matrices on [d, phi2, phi3] and a contact with friction; ground spring
//      with free rotation and a squeeze film
//   1: ordinary node-node spring with a squeeze film; ground spring with free rotation, tilt stiffness and a contact
//      with friction
//   2: both with free rotation and stiffness on [d, phi2, phi3] alone (conservative)
//   3: ordinary node-node spring with a contact with friction; ground spring with free rotation and a law alone
static Model build_law(int variant, bool frame, double rel) {
    Model m;
    const int A = m.add_node(Eigen::Vector3d(0.1, 0.2, -0.1)), B = m.add_node(Eigen::Vector3d(0.5, -0.1, 0.3));
    Eigen::Matrix3d J1;
    J1 << 0.30, 0.02, -0.01, 0.02, 0.25, 0.03, -0.01, 0.03, 0.40;
    m.add_rigid_body(A, 2.0, Eigen::Vector3d(0.10, -0.05, 0.07), J1);
    m.add_rigid_body(B, 1.5, Eigen::Vector3d(-0.04, 0.06, 0.02), 0.5 * J1);
    const Eigen::Matrix3d Q = rotmat(Eigen::Vector3d(0.3, -0.5, 0.2));
    // matrix on [d1, d2, d3, phi2, phi3]: no entries for the rotation about axis 1
    auto tilt_matrix = [&](double s, bool symmetric) {
        Mat6 M = spd6(s);
        if (!symmetric) M += 0.3 * s * rmat6(1.0);
        M.row(3).setZero();
        M.col(3).setZero();
        return M;
    };
    lat::Law film, rub;
    film.type = lat::Law::SQUEEZE_FILM;
    film.clearance = 3.0;
    film.radius = 0.5;
    film.length = 0.4;
    film.viscosity = 0.05;
    film.center[0] = 0.1;
    film.center[1] = -0.2;
    film.eps_limit = 0.9;
    film.eps_width = 0.05;
    film.v_reg = 0.01;
    film.k_contact = 30.0;
    film.c_contact = 0.4;
    film.w_pen = 0.05;
    film.w_force = 0.05;
    rub.type = lat::Law::CONTACT;
    rub.clearance = 0.4;
    rub.center[0] = -0.1;
    rub.center[1] = 0.15;
    rub.k_contact = 50.0;
    rub.c_contact = 0.5;
    rub.w_pen = 0.05;
    rub.w_force = 0.05;
    rub.friction = 0.3;
    rub.r_surface = 0.2;
    rub.v_friction = 0.3;
    auto law = [&](int k, const lat::Law& w) {
        int kind = 0;
        double p[blaw::kNpar], length = 0.0;
        lat::law_parameters(w, "spring", kind, p, length);
        m.set_spring_law(k, kind, p);
    };
    const Mat6 none = Mat6::Zero();
    Mat6 Kg = Mat6::Zero();
    Kg.diagonal().head<3>() << 40.0, 40.0, 60.0;
    if (variant == 0) {
        m.add_spring(A, B, tilt_matrix(20.0, true), tilt_matrix(0.7, false), Q, false, true);
        law(0, rub);
        m.add_spring(-1, B, Kg, none, Eigen::Matrix3d::Identity(), false, true);
        law(1, film);
    } else if (variant == 1) {
        m.add_spring(A, B, spd6(20.0), spd6(0.7), Q);
        law(0, film);
        m.add_spring(-1, B, tilt_matrix(30.0, true), none, Q.transpose(), false, true);
        law(1, rub);
    } else if (variant == 2) {
        m.add_spring(A, B, tilt_matrix(20.0, true), none, Q, false, true);
        m.add_spring(-1, B, tilt_matrix(30.0, true), none, Q.transpose(), false, true);
    } else {
        m.add_spring(A, B, spd6(20.0), spd6(0.7), Q);
        law(0, rub);
        m.add_spring(-1, B, none, none, Eigen::Matrix3d::Identity(), false, true);
        law(1, film);
    }
    if (frame) {
        m.va = Eigen::Vector3d(0.4, -0.2, 0.1);
        m.wa = Eigen::Vector3d(0.3, 0.5, -0.7);
    }
    m.time = 0.37;
    m.number();
    m.nodes[A].Cref = rotmat(rvec(0.6));
    m.nodes[B].Cref = rotmat(Eigen::Vector3d(rel * rvec(1.0).normalized())) * m.nodes[A].Cref;
    return m;
}

// gear model of check 3; e1 is the reference gear axis
static Model build_gears(Eigen::Vector3d& e1) {
    Model m;
    const Eigen::Matrix3d Rb = rotmat(Eigen::Vector3d(0.2, -0.3, 0.1));
    e1 = Rb.col(0);
    const Eigen::Vector3d e2 = Rb.col(1);
    const double al = 0.36;
    rdgear::Params A, B;
    A.rb1 = 0.040;
    A.rb2 = 0.065;
    A.z1 = 23;
    A.z2 = 37;
    A.beta_b = 0.25;
    A.hand = -1;
    A.set_contact_ratio(1.62, 2.0e8, 12);
    A.kb.assign(12, 0.0);
    A.kb[0] = 0.05;
    A.kb[1] = -0.02;
    A.theta0 = 0.3;
    A.c = 850.0;
    A.e0 = 2e-6;
    A.ea = {1.5e-6, -0.4e-6};
    A.eb = {0.7e-6};
    A.btype = 2;
    A.backlash = 40e-6;
    A.eps = 3e-6;
    B.rb1 = 0.025;
    B.rb2 = 0.090;
    B.z1 = 17;
    B.z2 = 61;
    B.internal = true;
    B.flank = -1;
    B.ktype = 1;
    for (int i = 0; i < 9; ++i) {
        B.tab_th.push_back(2.0 * kPi * i / 9 + 0.1);
        B.tab_k.push_back(3e8 * (1.0 + 0.3 * std::sin(1.7 * i)));
    }
    B.c = 400.0;
    B.e0 = -1e-6;
    B.ea = {0.8e-6};
    const Eigen::Vector3d p1(0.1, 0.2, 0.3), p3(-0.4, 0.1, 0.2);
    const int g1 = m.add_node(p1), g2 = m.add_node(p1 + (A.rb1 + A.rb2) / std::cos(al) * e2);
    const int g3 = m.add_node(p3), g4 = m.add_node(p3 - (B.rb2 - B.rb1) / std::cos(al) * e2);
    for (Node& n : m.nodes) n.Cref = Rb;
    m.nodes[g4].fixed = true;
    Eigen::Matrix3d J;
    J << 0.03, 0.002, -0.001, 0.002, 0.02, 0.001, -0.001, 0.001, 0.025;
    for (int n : {g1, g2, g3}) {
        m.add_rigid_body(n, 1.2, Eigen::Vector3d(0.001, -0.002, 0.0005), J);
        Mat6 K = Mat6::Zero(), C = Mat6::Zero();
        K.diagonal() << 3e7, 4e7, 5e7, 1e5, 2e5, 3e5;
        C.diagonal() << 30.0, 40.0, 50.0, 0.1, 0.2, 0.3;
        m.add_spring(-1, n, K, C);
    }
    m.add_gear(g1, g2, A);
    m.add_gear(g3, g4, B);
    m.number();
    // previous converged orientations: large spins about the axis (in the ratio of the external mesh; the pinion of
    // the fixed ring at rest) and tilts of 1e-3 rad, committed
    const double spin[3] = {2.3, -2.3 * A.rb1 / A.rb2, 0.0};
    for (int n : {g1, g2, g3})
        m.nodes[n].Cref = rotmat(Eigen::Vector3d(spin[n] * e1)) * rotmat(rvec(1e-3)) * Rb;
    Vec y = Vec::Zero(m.ndof), yd = Vec::Zero(m.ndof);
    for (int n : {g1, g2, g3}) y.segment<3>(m.nodes[n].dof) = rvec(2e-5);
    m.commit(y, yd);
    return m;
}

// random state for check 3: displacements of 2e-5 m and rotation increments about e1 (up to 0.07 rad for the
// external pair in the ratio of its mesh, 1e-5 rad otherwise); rates: 0.02 m/s, spins up to 200 rad/s in the same
// ratio and tilt rates of 30 rad/s; other unknowns random
// engine and governors (item 4)
static Model build_engine(Eigen::Vector3d& a_glob, bool thrust_frame = false) {
    Model m;
    if (thrust_frame) m.wa = Eigen::Vector3d(0.3, -0.2, 0.5);
    const Eigen::Matrix3d Rb = rotmat(Eigen::Vector3d(0.3, -0.2, 0.25));
    const int C = m.add_node(Eigen::Vector3d(0.1, 0.0, 0.0)), O = m.add_node(Eigen::Vector3d(0.4, 0.1, 0.0)),
              G = m.add_node(Eigen::Vector3d(0.3, -0.1, 0.05));
    for (int n : {C, O, G}) {
        m.nodes[n].Cref = Rb;
        m.add_rigid_body(n, 2.0, rvec(0.02), Eigen::Vector3d(0.3, 0.2, 0.25).asDiagonal());
    }
    rdengine::Params P;
    P.nspool = 2;
    P.casing = 0;
    const Eigen::Vector3d a0 = Eigen::Vector3d(1.0, 0.2, -0.1).normalized();
    for (int i = 0; i < 3; ++i) P.a0[i] = a0[i];
    P.sp[0].mode = 1;  // internal spool on a quill shaft to O
    P.sp[0].out = 1;
    P.sp[0].J = 0.08;
    P.sp[0].ratio = 3.0;
    P.sp[0].k = 2e3;
    P.sp[0].c = 0.5;
    P.sp[1].mode = 2;  // geared spool on G
    P.sp[1].node = 2;
    P.sp[1].ratio = 2.5;
    P.sp[1].J = 0.05;
    if (thrust_frame) {
        P.thrust = 1;
        P.t0[0] = 0.3;
        P.t0[1] = -0.5;
        P.t0[2] = 0.8;
    }
    const char* d = std::getenv("RD_GASPATH_DATA");
    m.add_engine(std::string(d ? d : "../gaspath/data") + "/tpe331qp5_2spool_test.gpe", P, {C, O, G});
    EngineElem& e = m.engines[0];
    e.mach = [](double t) { return 0.1 + 0.01 * t; };
    e.alt = [](double) { return 500.0; };
    e.Qacc[1] = [](double) { return 3.0; };
    rdgovernor::Params g;  // fuel governor on G relative to the casing
    g.sense = -1;
    g.kp = 3e-5;
    g.ki = 2e-4;
    g.kd = 1e-6;
    g.tau_d = 0.02;
    g.offset = 0.06;
    g.tau = 0.1;
    g.has_limits = 1;
    g.lo = 0.0;
    g.hi = 1.0;
    for (int i = 0; i < 3; ++i) g.a0[i] = a0[i];
    m.add_governor(g, {G, C}, [](double t) { return 1650.0 + 10.0 * t; });
    rdgovernor::Params h;  // second governor on O, limits at the output (active: output below its lower limit)
    h.sense = 1;
    h.kp = 0.01;
    h.ki = 0.05;
    h.offset = 0.6;
    h.tau = 0.05;
    h.has_limits = 1;
    h.lo = 0.5;
    h.hi = 0.9;
    h.limit_at_output = 1;
    h.a0[0] = 0.0;
    h.a0[1] = 0.0;
    h.a0[2] = 1.0;
    m.add_governor(h, {O}, [](double) { return 20.0; });
    e.fuel_gov = 0;
    m.add_rotary_load(C, O, a0, 0.02, 1e-5);   // drag of the output shaft in the casing (axis turning with C)
    m.add_rotary_load(-1, G, a0, 0.01, 2e-6);  // load on the geared node
    m.time = 0.3;
    m.number();
    a_glob = Rb * a0;
    return m;
}

// random state near the design speed: casing turning slowly with a tilt, spool speeds near 90 % of 41,730 rpm
static void random_engine_state(const Model& m, const Eigen::Vector3d& a_glob, Vec& y, Vec& yd) {
    y = Vec::Zero(m.ndof);
    yd = Vec::Zero(m.ndof);
    const double W = 0.9 * 41730.0 * 3.14159265358979 / 30.0;
    const Eigen::Vector3d wC = rvec(5.0);
    const Eigen::Vector3d w[3] = {wC, wC + a_glob * (W / 3.0 * urand(0.95, 1.05)) + rvec(2.0),
                                  wC + a_glob * (W / 2.5 * urand(0.95, 1.05)) + rvec(2.0)};
    for (int n = 0; n < 3; ++n) {
        const Node& nd = m.nodes[n];
        const Eigen::Vector3d th = rvec(0.3);
        y.segment<3>(nd.dof) = rvec(0.01);
        y.segment<3>(nd.dof + 3) = th;
        yd.segment<3>(nd.dof) = rvec(1.0);
        yd.segment<3>(nd.dof + 3) = jac_left(th).inverse() * w[n];
    }
    for (const RigidBody& b : m.bodies) {
        y.segment<6>(b.dof) = Eigen::Matrix<double, 6, 1>::Random();
        yd.segment<6>(b.dof) = Eigen::Matrix<double, 6, 1>::Random();
    }
    const EngineElem& e = m.engines[0];
    y[e.dof + 0] = W * urand(0.95, 1.05);  // spool 0 speed
    y[e.dof + 1] = urand(-0.02, 0.02);     // quill twist
    yd[e.dof + 0] = urand(-50.0, 50.0);
    yd[e.dof + 1] = urand(-1.0, 1.0);
    const GovernorElem& g = m.governors[0];
    y[g.dof + g.core.P.iI] = urand(-0.5, 0.5);
    y[g.dof + g.core.P.iD] = urand(-5.0, 5.0);
    y[g.dof + g.core.P.iY] = urand(0.05, 0.07);
    const GovernorElem& h = m.governors[1];
    y[h.dof + h.core.P.iI] = urand(-0.5, 0.5);
    y[h.dof + h.core.P.iY] = urand(0.3, 0.4);
    for (const GovernorElem& gv : m.governors)
        for (int j = 0; j < gv.core.P.ndof; ++j) yd[gv.dof + j] = urand(-1.0, 1.0);
}

static Vec random_gear_state(const Model& m, const Eigen::Vector3d& e1, bool rates) {
    const double ratio[3] = {1.0, -m.gears[0].mesh.P.rb1 / m.gears[0].mesh.P.rb2, 0.0};
    const double s = rates ? urand(-200.0, 200.0) : urand(-0.07, 0.07);
    Vec y(m.ndof);
    for (int i = 0; i < m.ndof; ++i) y[i] = urand(-1.0, 1.0);
    for (int k = 0; k < 3; ++k) {
        const Node& n = m.nodes[k];
        y.segment<3>(n.dof) = rates ? rvec(0.02) : rvec(2e-5);
        y.segment<3>(n.dof + 3) = rates ? Eigen::Vector3d(rvec(30.0) + (ratio[k] * s + urand(-1.0, 1.0)) * e1)
                                        : Eigen::Vector3d((ratio[k] * s + urand(-1e-5, 1e-5)) * e1);
    }
    return y;
}

// engine and governors (checks 4 and 8): worst relative column error of the Jacobian against central differences
// over the trials; columns of the node rotations and of the spool speed with steps of 1e-3 (the gas path converges
// to 1e-11), the others 1e-6
static double engine_fd(int trials, bool thrust_frame) {
    double worst_e = 0.0;
    for (int trial = 0; trial < trials; ++trial) {
        Eigen::Vector3d a_glob;
        Model m = build_engine(a_glob, thrust_frame);
        Vec ya, yda;
        random_engine_state(m, a_glob, ya, yda);
        const Vec y1 = ya;
        const double cy = urand(0.5, 1.0), cyd = urand(1.0, 5.0);
        Vec r;
        Triplets trip;
        assemble(m, y1, ya, yda, 1.0, cy, cyd, 1.0, r, &trip);
        Eigen::SparseMatrix<double> Js(m.ndof, m.ndof);
        Js.setFromTriplets(trip.begin(), trip.end());
        const Eigen::MatrixXd J(Js);
        std::vector<double> step(m.ndof, 1e-6);
        for (const Node& n : m.nodes)
            for (int i = 3; i < 6; ++i) step[n.dof + i] = 1e-3;
        step[m.engines[0].dof] = 1e-3;
        double tw = 0.0;
        int kw = -1;
        for (int k = 0; k < m.ndof; ++k) {
            const double h = step[k];
            Vec p1 = y1, pa = ya, pd = yda, q1 = y1, qa = ya, qd = yda;
            p1[k] += h;
            pa[k] += cy * h;
            pd[k] += cyd * h;
            q1[k] -= h;
            qa[k] -= cy * h;
            qd[k] -= cyd * h;
            Vec rp, rm;
            assemble(m, p1, pa, pd, 1.0, cy, cyd, 1.0, rp, nullptr);
            assemble(m, q1, qa, qd, 1.0, cy, cyd, 1.0, rm, nullptr);
            const Vec fd = (rp - rm) / (2.0 * h);
            const double scale = std::max(J.col(k).cwiseAbs().maxCoeff(), 1e-3);
            const double e = (J.col(k) - fd).cwiseAbs().maxCoeff() / scale;
            if (std::getenv("RD_FD_VERBOSE") && e > 1e-6) {
                int row;
                (J.col(k) - fd).cwiseAbs().maxCoeff(&row);
                std::printf("   column %d (row %d): J %.6e  fd %.6e  scale %.3e\n", k, row, J(row, k), fd[row], scale);
            }
            if (e > tw) {
                tw = e;
                kw = k;
            }
        }
        const rdengine::Output o = engine_output(m, ya, yda, 0, m.time - m.alpha_shift);
        std::printf("engine trial %d: %d unknowns, spool speeds %.0f / %.0f rpm, gas-path status %d, worst relative "
                    "column error %.2e (column %d)\n", trial, m.ndof, o.N[0], o.N[1], o.gas_status, tw, kw);
        worst_e = std::max(worst_e, tw);
    }
    return worst_e;
}

int main() {
    rd::start_process();
    bool ok = true;
    // 1. Jacobian against central differences
    double worst = 0.0;
    for (int trial = 0; trial < 6; ++trial) {
        const bool frame = trial % 2 == 1;
        Model m = build(true, frame);
        const Vec y1 = random_state(m, 0.3, 1.0), ya = random_state(m, 0.3, 1.0), yda = random_state(m, 0.5, 1.0);
        const double cy = urand(0.5, 1.0), cyd = urand(1.0, 5.0);
        Vec r;
        Triplets trip;
        assemble(m, y1, ya, yda, 1.0, cy, cyd, 0.8, r, &trip);
        Eigen::SparseMatrix<double> Js(m.ndof, m.ndof);
        Js.setFromTriplets(trip.begin(), trip.end());
        const Eigen::MatrixXd J(Js);
        double tw = 0.0;
        for (int k = 0; k < m.ndof; ++k) {
            const double h = 1e-6;
            Vec p1 = y1, pa = ya, pd = yda, q1 = y1, qa = ya, qd = yda;
            p1[k] += h;
            pa[k] += cy * h;
            pd[k] += cyd * h;
            q1[k] -= h;
            qa[k] -= cy * h;
            qd[k] -= cyd * h;
            Vec rp, rm;
            assemble(m, p1, pa, pd, 1.0, cy, cyd, 0.8, rp, nullptr);
            assemble(m, q1, qa, qd, 1.0, cy, cyd, 0.8, rm, nullptr);
            const Vec fd = (rp - rm) / (2.0 * h);
            const double scale = std::max(J.col(k).cwiseAbs().maxCoeff(), 1e-3);
            tw = std::max(tw, (J.col(k) - fd).cwiseAbs().maxCoeff() / scale);
        }
        std::printf("trial %d (%s): %d unknowns, worst relative column error %.2e\n", trial,
                    frame ? "turning a frame" : "inertial frame", m.ndof, tw);
        worst = std::max(worst, tw);
    }
    std::printf("Jacobian vs central differences: worst %.2e  %s\n", worst, worst < 1e-6 ? "OK" : "FAIL");
    ok = ok && worst < 1e-6;

    // 2. springs and body weight are conservative
    double worst_g = 0.0;
    for (int trial = 0; trial < 4; ++trial) {
        Model m = build(false, false, false);
        m.joints.clear();
        m.number();
        Vec y = random_state(m, 0.4, 0.3);
        for (const RigidBody& b : m.bodies) y.segment<6>(b.dof).setZero();
        const Vec zero = Vec::Zero(m.ndof);
        Vec r;
        assemble(m, y, y, zero, 1.0, 1.0, 0.0, 1.0, r, nullptr);
        double tw = 0.0;
        for (const Node& n : m.nodes) {
            if (n.fixed) continue;
            Eigen::Matrix<double, 6, 1> grad;
            for (int i = 0; i < 6; ++i) {
                const double h = 1e-6;
                Vec yp = y, ym = y;
                yp[n.dof + i] += h;
                ym[n.dof + i] -= h;
                grad[i] = (strain_energy(m, yp) + gravity_energy(m, yp) - strain_energy(m, ym) - gravity_energy(m, ym))
                          / (2.0 * h);
            }
            Eigen::Matrix<double, 6, 1> pred;
            pred.head<3>() = r.segment<3>(n.dof);
            pred.tail<3>() = jac_left(Eigen::Vector3d(y.segment<3>(n.dof + 3))).transpose() * r.segment<3>(n.dof + 3);
            tw = std::max(tw, (pred - grad).cwiseAbs().maxCoeff() / grad.cwiseAbs().maxCoeff());
        }
        std::printf("potential trial %d: node rows vs energy gradient, worst relative error %.2e\n", trial, tw);
        worst_g = std::max(worst_g, tw);
    }
    std::printf("springs and weight conservative: worst %.2e  %s\n", worst_g, worst_g < 1e-7 ? "OK" : "FAIL");
    ok = ok && worst_g < 1e-7;

    // 3. gear meshes; node columns (displacements, rotations: the mesh unknowns) separately from the others
    double worst_m = 0.0, worst_n = 0.0;
    const char* states[3] = {"forward contact", "back contact", "separated"};
    for (int trial = 0; trial < 6; ++trial) {
        Eigen::Vector3d e1;
        Model m = build_gears(e1);
        const Vec y1 = random_gear_state(m, e1, false), ya = random_gear_state(m, e1, false),
                  yda = random_gear_state(m, e1, true);
        // place the helical mesh in the contact state of the trial (forward flank D+ = 2 eps, back flank
        // D- = -2 eps, or D+ = -b/2) and the internal mesh at 2e-6 m by shifting the tracked angles of gear 2
        {
            const rdgear::Output o = gear_output(m, ya, yda, 0);
            const rdgear::GearMesh& g = m.gears[0].mesh;
            const int t = trial % 3;
            const double D = t == 1 ? o.Delta[1] : o.Delta[0];
            const double target = t == 0 ? 2.0 * g.P.eps : (t == 1 ? -2.0 * g.P.eps : -0.5 * g.P.backlash);
            m.gears[0].mesh.phi2p += (target - D) / (g.P.rb2 * std::cos(g.P.beta_b));
            const rdgear::Output ob = gear_output(m, ya, yda, 1);
            m.gears[1].mesh.phi2p += (2e-6 - ob.Delta[0]) / (-m.gears[1].mesh.P.rb2);
        }
        const double cy = urand(0.5, 1.0), cyd = urand(1.0, 5.0);
        Vec r;
        Triplets trip;
        assemble(m, y1, ya, yda, 1.0, cy, cyd, 1.0, r, &trip);
        Eigen::SparseMatrix<double> Js(m.ndof, m.ndof);
        Js.setFromTriplets(trip.begin(), trip.end());
        const Eigen::MatrixXd J(Js);
        std::vector<double> step(m.ndof, 1e-6);
        for (const Node& n : m.nodes)
            if (!n.fixed)
                for (int i = 0; i < 6; ++i) step[n.dof + i] = i < 3 ? 1e-8 : 1e-7;
        double tw = 0.0, tn = 0.0;
        for (int k = 0; k < m.ndof; ++k) {
            const double h = step[k];
            Vec p1 = y1, pa = ya, pd = yda, q1 = y1, qa = ya, qd = yda;
            p1[k] += h;
            pa[k] += cy * h;
            pd[k] += cyd * h;
            q1[k] -= h;
            qa[k] -= cy * h;
            qd[k] -= cyd * h;
            Vec rp, rm;
            assemble(m, p1, pa, pd, 1.0, cy, cyd, 1.0, rp, nullptr);
            assemble(m, q1, qa, qd, 1.0, cy, cyd, 1.0, rm, nullptr);
            const Vec fd = (rp - rm) / (2.0 * h);
            const double scale = std::max(J.col(k).cwiseAbs().maxCoeff(), 1e-3);
            const double e = (J.col(k) - fd).cwiseAbs().maxCoeff() / scale;
            if (std::getenv("RD_FD_VERBOSE") && e > 1e-6) {
                int row;
                (J.col(k) - fd).cwiseAbs().maxCoeff(&row);
                std::printf("   column %d (row %d): J %.6e  fd %.6e  scale %.3e  |J|max %.3e\n", k, row, J(row, k),
                            fd[row], scale, J.cwiseAbs().maxCoeff());
            }
            tw = std::max(tw, e);
            if (k < 18) tn = std::max(tn, e);
        }
        const rdgear::Output o = gear_output(m, ya, yda, 0);
        std::printf("gear trial %d (%s, contact state %+d, tooth force %.3e N): %d unknowns, worst relative column "
                    "error: node columns %.2e, all %.2e\n", trial, states[trial % 3], o.state, o.Ftot, m.ndof, tn, tw);
        worst_m = std::max(worst_m, tw);
        worst_n = std::max(worst_n, tn);
    }
    std::printf("gear meshes, Jacobian vs central differences: node columns worst %.2e, all columns %.2e  %s\n",
                worst_n, worst_m, worst_n < 1e-6 && worst_m < 1e-5 ? "OK" : "FAIL");
    ok = ok && worst_n < 1e-6 && worst_m < 1e-5;

    // 4. engine and governors
    const double worst_e = engine_fd(4, false);
    std::printf("engine and governors, Jacobian vs central differences: worst %.2e  %s\n", worst_e,
                worst_e < 1e-5 ? "OK" : "FAIL");
    ok = ok && worst_e < 1e-5;

    // 5. rotary loads alone: two nodes with random reference rotations, a load between them (axis turning with the
    // first) and a load on the second against the a frame, at random rotations and rates, in every second trial with
    // an applied torque on the first; steps 1e-6
    double worst_r = 0.0;
    for (int trial = 0; trial < 6; ++trial) {
        Model m;
        const int A = m.add_node(Eigen::Vector3d(0.0, 0.0, 0.0)), B = m.add_node(Eigen::Vector3d(0.3, 0.1, -0.2));
        m.nodes[A].Cref = rotmat(rvec(1.0));
        m.nodes[B].Cref = rotmat(rvec(1.0));
        m.add_rotary_load(A, B, rvec(1.0), urand(0.5, 2.0), urand(0.01, 0.1));
        m.add_rotary_load(-1, B, rvec(1.0), urand(0.5, 2.0), urand(0.01, 0.1));
        if (trial % 2 == 1) m.rotary_loads[0].torque = [](double) { return 7.0; };
        m.number();
        Vec ya = Vec::Zero(m.ndof), yda = Vec::Zero(m.ndof);
        for (const Node& n : m.nodes) {
            ya.segment<3>(n.dof + 3) = rvec(0.8);
            yda.segment<3>(n.dof + 3) = rvec(20.0);
        }
        const Vec y1 = ya;
        const double cy = urand(0.5, 1.0), cyd = urand(1.0, 5.0);
        Vec r;
        Triplets trip;
        assemble(m, y1, ya, yda, 1.0, cy, cyd, 1.0, r, &trip);
        Eigen::SparseMatrix<double> Js(m.ndof, m.ndof);
        Js.setFromTriplets(trip.begin(), trip.end());
        const Eigen::MatrixXd J(Js);
        double tw = 0.0;
        for (int k = 0; k < m.ndof; ++k) {
            const double h = 1e-6;
            Vec p1 = y1, pa = ya, pd = yda, q1 = y1, qa = ya, qd = yda;
            p1[k] += h;
            pa[k] += cy * h;
            pd[k] += cyd * h;
            q1[k] -= h;
            qa[k] -= cy * h;
            qd[k] -= cyd * h;
            Vec rp, rm;
            assemble(m, p1, pa, pd, 1.0, cy, cyd, 1.0, rp, nullptr);
            assemble(m, q1, qa, qd, 1.0, cy, cyd, 1.0, rm, nullptr);
            const Vec fd = (rp - rm) / (2.0 * h);
            const double scale = std::max(J.col(k).cwiseAbs().maxCoeff(), 1e-3);
            tw = std::max(tw, (J.col(k) - fd).cwiseAbs().maxCoeff() / scale);
        }
        double Om0, T0, Om1, T1;
        rotary_load_output(m, ya, yda, 0, 0.0, 1.0, Om0, T0);
        rotary_load_output(m, ya, yda, 1, 0.0, 1.0, Om1, T1);
        std::printf("rotary-load trial %d: relative speeds %+.3f / %+.3f rad/s, torques %+.3f / %+.3f N m, worst "
                    "relative column error %.2e\n", trial, Om0, Om1, T0, T1, tw);
        worst_r = std::max(worst_r, tw);
    }
    std::printf("rotary loads, Jacobian vs central differences: worst %.2e  %s\n", worst_r,
                worst_r < 1e-7 ? "OK" : "FAIL");
    ok = ok && worst_r < 1e-7;

    // 6. springs with free rotation
    double worst_f = 0.0, worst_fg = 0.0, worst_fo = 0.0;
    for (int trial = 0; trial < 6; ++trial) {
        const bool frame = trial % 2 == 1;
        std::mt19937 saved = rng;
        Model m = build_free(frame, false, 4.0);
        const Vec y1 = random_state(m, 0.3, 1.0), ya = random_state(m, 0.3, 1.0), yda = random_state(m, 0.5, 1.0);
        const double cy = urand(0.5, 1.0), cyd = urand(1.0, 5.0);
        Vec r;
        Triplets trip;
        assemble(m, y1, ya, yda, 1.0, cy, cyd, 1.0, r, &trip);
        Eigen::SparseMatrix<double> Js(m.ndof, m.ndof);
        Js.setFromTriplets(trip.begin(), trip.end());
        const Eigen::MatrixXd J(Js);
        double tw = 0.0;
        for (int k = 0; k < m.ndof; ++k) {
            const double h = 1e-6;
            Vec p1 = y1, pa = ya, pd = yda, q1 = y1, qa = ya, qd = yda;
            p1[k] += h;
            pa[k] += cy * h;
            pd[k] += cyd * h;
            q1[k] -= h;
            qa[k] -= cy * h;
            qd[k] -= cyd * h;
            Vec rp, rm;
            assemble(m, p1, pa, pd, 1.0, cy, cyd, 1.0, rp, nullptr);
            assemble(m, q1, qa, qd, 1.0, cy, cyd, 1.0, rm, nullptr);
            const Vec fd = (rp - rm) / (2.0 * h);
            const double scale = std::max(J.col(k).cwiseAbs().maxCoeff(), 1e-3);
            tw = std::max(tw, (J.col(k) - fd).cwiseAbs().maxCoeff() / scale);
        }
        // conservative rows: zero momenta and rates (inertial frame: in the turning frame the stationary damper acts
        // on the frame velocity at zero rates)
        Vec y = random_state(m, 0.4, 0.3);
        for (const RigidBody& b : m.bodies) y.segment<6>(b.dof).setZero();
        const Vec zero = Vec::Zero(m.ndof);
        Vec r0;
        assemble(m, y, y, zero, 1.0, 1.0, 0.0, 1.0, r0, nullptr);
        double tg = 0.0;
        for (const Node& n : m.nodes) {
            Eigen::Matrix<double, 6, 1> grad, pred;
            for (int i = 0; i < 6; ++i) {
                const double h = 1e-6;
                Vec yp = y, ym = y;
                yp[n.dof + i] += h;
                ym[n.dof + i] -= h;
                grad[i] = (strain_energy(m, yp) - strain_energy(m, ym)) / (2.0 * h);
            }
            pred.head<3>() = r0.segment<3>(n.dof);
            pred.tail<3>() = jac_left(Eigen::Vector3d(y.segment<3>(n.dof + 3))).transpose() * r0.segment<3>(n.dof + 3);
            tg = std::max(tg, (pred - grad).cwiseAbs().maxCoeff() / grad.cwiseAbs().maxCoeff());
        }
        // below pi: the same residual as ordinary springs with the same matrices
        rng = saved;
        Model mf = build_free(frame, false, 1.0);
        rng = saved;
        Model mo = build_free(frame, true, 1.0);
        Vec rf, ro;
        assemble(mf, y1, ya, yda, 1.0, cy, cyd, 1.0, rf, nullptr);
        assemble(mo, y1, ya, yda, 1.0, cy, cyd, 1.0, ro, nullptr);
        const double to = (rf - ro).cwiseAbs().maxCoeff() / ro.cwiseAbs().maxCoeff();
        char tgs[32];
        std::snprintf(tgs, sizeof tgs, "%.2e", tg);
        std::printf("free-rotation trial %d (%s): %d unknowns, Jacobian worst relative column error %.2e; node rows vs "
                    "energy gradient %s; against ordinary springs below pi %.1e\n", trial,
                    frame ? "turning a frame" : "inertial frame", m.ndof, tw, frame ? "(not conservative)" : tgs, to);
        worst_f = std::max(worst_f, tw);
        if (!frame) worst_fg = std::max(worst_fg, tg);
        worst_fo = std::max(worst_fo, to);
    }
    const bool okf = worst_f < 1e-6 && worst_fg < 1e-7 && worst_fo < 1e-14;
    std::printf("springs with free rotation: Jacobian worst %.2e, conservative %.2e, ordinary-spring residual %.1e  "
                "%s\n", worst_f, worst_fg, worst_fo, okf ? "OK" : "FAIL");
    ok = ok && okf;

    // 7. consistent rates, sparse against dense
    double worst_res = 0.0, worst_s = 0.0;
    for (int trial = 0; trial < 4; ++trial) {
        Model m;
        Vec y, yd0;
        if (trial < 2) {
            m = build(true, trial == 1);
            y = random_state(m, 0.3, 1.0);
        } else if (trial == 2) {
            Eigen::Vector3d a_glob;
            m = build_engine(a_glob);
            random_engine_state(m, a_glob, y, yd0);
        } else {
            m = build_free(true, false, 4.0);
            y = random_state(m, 0.3, 1.0);
        }
        Vec yd_dense, yd_sparse;
        const double rd = consistent_rates(m, y, 0.8, yd_dense, 1 << 30);
        const double rs = consistent_rates(m, y, 0.8, yd_sparse, 0);
        const double scale = yd_dense.cwiseAbs().maxCoeff();
        const double d = (yd_sparse - yd_dense).cwiseAbs().maxCoeff() / scale;
        std::printf("rates trial %d: %d unknowns, residual dense %.1e, sparse %.1e (largest rate %.2e); sparse vs "
                    "dense rates %.1e\n", trial, m.ndof, rd, rs, scale, d);
        worst_res = std::max(worst_res, (rs - rd) / scale);
        if (trial == 3) worst_s = d;
    }
    const bool oks = worst_res < 1e-10 && worst_s < 1e-10;
    std::printf("consistent rates, sparse solve: residual above the dense one by at most %.1e of the largest rate, "
                "free-rotation model rates vs dense %.1e  %s\n", worst_res, worst_s, oks ? "OK" : "FAIL");
    ok = ok && oks;
    double worst_u = 0.0, least_res = 1e300;
    for (int trial = 0; trial < 3; ++trial) {
        const int blades = trial == 0 ? 1 : 3;
        const Eigen::Vector3d W(0.0, 0.0, 200.0);
        const Model m = turning_beams(blades, trial == 2);
        Vec y = Vec::Zero(m.ndof), rates;
        for (const GebElement& e : m.elems) {  // momenta of the rotation, no deformation
            const Eigen::Matrix3d Rt = e.R0.transpose();
            Vec6 VW;
            VW << Rt * W.cross(e.rc), Rt * W;
            y.segment<6>(e.dof + 12) = e.Minv.inverse() * VW;
        }
        for (const RigidBody& b : m.bodies) {
            Vec6 VW;
            VW << W.cross(m.nodes[b.node].x0), W;
            y.segment<6>(b.dof) = b.Mass * VW;
        }
        for (const Joint& j : m.joints)  // reactions to the centrifugal forces, not balanced by section forces of zero
            if (j.type == JOINT_CLAMP) y.segment<3>(j.dof) = 4.6e4 * m.nodes[j.nb].x0.normalized();
        consistent_rates(m, y, 1.0, rates, 0);
        double res = 0.0;
        const Vec ref = least_norm_rates(m, y, res);
        const double d = (rates - ref).cwiseAbs().maxCoeff() / ref.cwiseAbs().maxCoeff();
        std::printf("rates of %d turning beam%s%s without section forces: %d unknowns, unbalanced force %.2e N, "
                    "largest rate %.2e, sparse solve against the decomposition %.1e\n", blades, blades > 1 ? "s" : "",
                    trial == 2 ? " with a body" : "", m.ndof, res, ref.cwiseAbs().maxCoeff(), d);
        worst_u = std::max(worst_u, d);
        least_res = std::min(least_res, res);
    }
    const bool oku = worst_u < 1e-11 && least_res > 1e3;
    std::printf("consistent rates without a solution of the equations: sparse solve %.1e of the largest rate from the "
                "least-norm solution of least residual  %s\n", worst_u, oku ? "OK" : "FAIL");
    ok = ok && oku;

    // 8. engine with the net thrust on the casing node, in a turning a frame
    const double worst_t = engine_fd(3, true);
    std::printf("engine with thrust in a turning a frame, Jacobian vs central differences: worst %.2e  %s\n", worst_t,
                worst_t < 1e-5 ? "OK" : "FAIL");
    ok = ok && worst_t < 1e-5;

    // 9. springs with tilt terms, laws and friction
    double worst_l = 0.0, worst_lg = 0.0, least_power = 1e300, most_power = 0.0;
    int in_contact = 0, power_trials = 0;
    for (int trial = 0; trial < 12; ++trial) {
        const int variant = trial % 4;
        const bool frame = trial >= 8;
        const bool free_first = variant == 0 || variant == 2;
        Model m = build_law(variant, frame, free_first ? 4.0 : 1.0);
        const Vec y1 = random_state(m, 0.3, 1.0), ya = random_state(m, 0.3, 1.0), yda = random_state(m, 0.5, 1.0);
        const double cy = urand(0.5, 1.0), cyd = urand(1.0, 5.0);
        Vec r;
        Triplets trip;
        assemble(m, y1, ya, yda, 1.0, cy, cyd, 1.0, r, &trip);
        Eigen::SparseMatrix<double> Js(m.ndof, m.ndof);
        Js.setFromTriplets(trip.begin(), trip.end());
        const Eigen::MatrixXd J(Js);
        double tw = 0.0;
        for (int k = 0; k < m.ndof; ++k) {
            const double h = 1e-6;
            Vec p1 = y1, pa = ya, pd = yda, q1 = y1, qa = ya, qd = yda;
            p1[k] += h;
            pa[k] += cy * h;
            pd[k] += cyd * h;
            q1[k] -= h;
            qa[k] -= cy * h;
            qd[k] -= cyd * h;
            Vec rp, rm;
            assemble(m, p1, pa, pd, 1.0, cy, cyd, 1.0, rp, nullptr);
            assemble(m, q1, qa, qd, 1.0, cy, cyd, 1.0, rm, nullptr);
            const Vec fd = (rp - rm) / (2.0 * h);
            const double scale = std::max(J.col(k).cwiseAbs().maxCoeff(), 1e-3);
            tw = std::max(tw, (J.col(k) - fd).cwiseAbs().maxCoeff() / scale);
        }
        worst_l = std::max(worst_l, tw);
        double tg = -1.0;
        if (variant == 2 && !frame) {  // conservative rows: zero momenta and rates
            Vec y = random_state(m, 0.4, 0.3);
            for (const RigidBody& b : m.bodies) y.segment<6>(b.dof).setZero();
            const Vec zero = Vec::Zero(m.ndof);
            Vec r0;
            assemble(m, y, y, zero, 1.0, 1.0, 0.0, 1.0, r0, nullptr);
            tg = 0.0;
            for (const Node& n : m.nodes) {
                Eigen::Matrix<double, 6, 1> grad, pred;
                for (int i = 0; i < 6; ++i) {
                    const double h = 1e-6;
                    Vec yp = y, ym = y;
                    yp[n.dof + i] += h;
                    ym[n.dof + i] -= h;
                    grad[i] = (strain_energy(m, yp) - strain_energy(m, ym)) / (2.0 * h);
                }
                pred.head<3>() = r0.segment<3>(n.dof);
                pred.tail<3>() =
                    jac_left(Eigen::Vector3d(y.segment<3>(n.dof + 3))).transpose() * r0.segment<3>(n.dof + 3);
                tg = std::max(tg, (pred - grad).cwiseAbs().maxCoeff() / grad.cwiseAbs().maxCoeff());
            }
            worst_lg = std::max(worst_lg, tg);
        }
        // power of the friction of the node-node contact: what the friction adds to the rows, times the velocities
        double pw = 0.0;
        if ((variant == 0 || variant == 3) && !frame) {
            const Spring& s = m.springs[0];
            Spring s0 = s;
            s0.lawp[7] = 0.0;
            const Node &na = m.nodes[s.na], &nb = m.nodes[s.nb];
            for (int k = 0; k < 40; ++k) {
                double z[12], zd[12], out[12], out0[12], aux[kSpringAux];
                for (int i = 0; i < 12; ++i) {
                    z[i] = (i % 6 < 3) ? urand(-0.6, 0.6) : urand(-0.3, 0.3);
                    zd[i] = urand(-1.0, 1.0);
                }
                spring_residual<double>(s, na.x0, nb.x0, na.Cref, nb.Cref, m.va, m.wa, z, zd, out, nullptr, aux);
                spring_residual<double>(s0, na.x0, nb.x0, na.Cref, nb.Cref, m.va, m.wa, z, zd, out0);
                double p = 0.0;
                for (int side = 0; side < 2; ++side) {
                    const Eigen::Vector3d th(z[6 * side + 3], z[6 * side + 4], z[6 * side + 5]);
                    const Eigen::Vector3d thd(zd[6 * side + 3], zd[6 * side + 4], zd[6 * side + 5]);
                    const Eigen::Vector3d w = jac_left(th) * thd;
                    for (int i = 0; i < 3; ++i) {
                        p += (out[6 * side + i] - out0[6 * side + i]) * zd[6 * side + i];
                        p += (out[6 * side + 3 + i] - out0[6 * side + 3 + i]) * w[i];
                    }
                }
                ++power_trials;
                if (aux[8] > 1.0) ++in_contact;  // normal force of the contact
                least_power = std::min(least_power, p);
                most_power = std::max(most_power, p);
                pw = std::max(pw, p);
            }
        }
        std::printf("spring law trial %d (variant %d, %s): %d unknowns, Jacobian worst relative column error %.2e",
                    trial, variant, frame ? "turning a frame" : "inertial frame", m.ndof, tw);
        if (tg >= 0.0) std::printf("; node rows vs energy gradient %.2e", tg);
        if (pw > 0.0) std::printf("; largest friction power %.3g", pw);
        std::printf("\n");
    }
    const bool okl = worst_l < 1e-6 && worst_lg < 1e-7 && least_power >= 0.0 && in_contact >= power_trials / 4;
    std::printf("springs with tilt terms, laws and friction: Jacobian worst %.2e, conservative %.2e; friction power "
                "in %d states (%d in contact) from %.3g to %.3g  %s\n", worst_l, worst_lg, power_trials, in_contact,
                least_power, most_power, okl ? "OK" : "FAIL");
    ok = ok && okl;
    std::printf("%s\n", ok ? "ALL OK" : "FAILURES");
    return ok ? 0 : 1;
}
