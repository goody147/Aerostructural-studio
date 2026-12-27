// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026 RotorDyn Studio contributors
//
// t_mb_gear.cpp - gear meshes (elem/gear_mesh.hpp) against closed forms and independent models.
//
//   A  torsional mesh mode on rigid bearings (spur and helical external, spur internal; at rest and with gear 1
//      spinning at 300 rad/s): omega^2 = k_n cos^2(beta_b) (rb1^2/J1 + rb2^2/J2)
//   B  coupled lateral-torsional modes on elastic bearings (external and internal, at rest and spinning) against an
//      independent 6-dof model M q'' + k_n G G^T q + K_b q = 0 with the textbook line of action
//   C  static couple on gear 1 held by a torsional spring on gear 2 (spur, helical, internal): normal tooth force,
//      spring torque, helical axial force and bearing reactions against the tooth-force geometry
//   D  planetary set (sun 24, three planets 18 on carrier pins, ring 60 fixed): sun driven at 100 rad/s, carrier
//      loaded by 30 N m; speed ratios against the closed form, mesh forces and load sharing (static and dynamic)
//   E  planetary set with four planets on bearings: in-plane natural frequencies against an independent lumped
//      model, and the modal structure of Lin and Parker (1999): rotational modes (central members only rotate),
//      translational mode pairs (central members only translate) and planet modes (central members at rest)
#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdio>
#include <vector>

#include <Eigen/Dense>
#include <Eigen/Eigenvalues>

#include "core/process.hpp"
#include "mb/dynamics.hpp"

using namespace rd;
typedef std::complex<double> cplx;
typedef Eigen::Vector3d Vec3;

static bool all_ok = true;
static void check(const char* what, bool ok) {
    std::printf("  %-86s %s\n", what, ok ? "OK" : "FAIL");
    all_ok = all_ok && ok;
}

static const double kAlpha = 20.0 * kPi / 180.0;

// ------------------------------------------------------------------------------------------------- gear pair
struct PairSpec {
    double rb1, rb2, z1, z2;
    bool internal;
    double beta_b;
    double km, c;
};

static rdgear::Params params(const PairSpec& g) {
    rdgear::Params P;
    P.rb1 = g.rb1;
    P.rb2 = g.rb2;
    P.z1 = g.z1;
    P.z2 = g.z2;
    P.internal = g.internal;
    P.beta_b = g.beta_b;
    P.hand = 1;
    P.km = g.km;
    P.c = g.c;
    P.alpha_in = kAlpha;
    return P;
}

struct Pair {
    Model m;
    int g1, g2;
    Vec3 x1, x2;
};

// gear 1 and gear 2 (bodies m_i, polar inertia J_i, transverse J_i / 2) with axes along x; external: gear 1 at the
// origin and gear 2 at (0, d, 0); internal: the ring (gear 2) at the origin and gear 1 at (0, d, 0). Rigid bearings:
// revolute joints to ground. Elastic bearings: massless bearing nodes on revolute joints, held by ground springs
// (lateral kb, axial and tilt 1e10, torsion of the bearing node 1e4).
static Pair pair_model(const PairSpec& g, double m1, double m2, double J1, double J2, bool elastic, double kb) {
    Pair p;
    Model& m = p.m;
    const double d = (g.internal ? g.rb2 - g.rb1 : g.rb1 + g.rb2) / std::cos(kAlpha);
    p.x1 = g.internal ? Vec3(0, d, 0) : Vec3::Zero();
    p.x2 = g.internal ? Vec3::Zero() : Vec3(0, d, 0);
    p.g1 = m.add_node(p.x1);
    p.g2 = m.add_node(p.x2);
    m.add_rigid_body(p.g1, m1, Vec3::Zero(), Vec3(J1, J1 / 2, J1 / 2).asDiagonal());
    m.add_rigid_body(p.g2, m2, Vec3::Zero(), Vec3(J2, J2 / 2, J2 / 2).asDiagonal());
    for (int n : {p.g1, p.g2}) {
        if (!elastic) {
            m.add_joint(JOINT_REVOLUTE, -1, n, Vec3::UnitX());
            continue;
        }
        const int a = m.add_node(m.nodes[n].x0);
        m.add_joint(JOINT_REVOLUTE, a, n, Vec3::UnitX());
        Mat6 K = Mat6::Zero();
        K.diagonal() << 1e10, kb, kb, 1e4, 1e10, 1e10;
        m.add_spring(-1, a, K, Mat6::Zero());
    }
    std::string note;
    m.add_gear(p.g1, p.g2, params(g), Vec3::UnitX(), Vec3::UnitX(), &note);
    if (!note.empty()) std::printf("    note: %s\n", note.c_str());
    m.number();
    return p;
}

// spin gear 1 at Om1 (gear 2 at the kinematic speed) and integrate 10 steps of 1e-6 s; returns the state
static void spin_up(Pair& p, const PairSpec& g, double Om1, Vec& y, Vec& yd) {
    Model& m = p.m;
    y = Vec::Zero(m.ndof);
    yd = Vec::Zero(m.ndof);
    const double Om2 = Om1 * g.rb1 / g.rb2 * (g.internal ? 1.0 : -1.0);
    for (const RigidBody& b : m.bodies) {
        const double w = b.node == p.g1 ? Om1 : Om2;
        Vec6 VW;
        VW << Vec3::Zero(), w * Vec3::UnitX();
        y.segment<6>(b.dof) = b.Mass * VW;
    }
    consistent_rates(m, y, 0.0, yd);
    if (Om1 == 0.0) return;
    GenAlpha ga(1e-6, 1.0);
    if (!ga.start(m, y, yd, 0.0)) throw std::runtime_error("spin_up: start failed");
    for (int s = 0; s < 10; ++s)
        if (!ga.step(m, y, yd, 0.0).converged) throw std::runtime_error("spin_up: step failed");
}

// natural frequency nearest to w, from the sparse solver with the shift 1.01 i w (the rigid rotation of a gear pair
// on rigid bearings makes K singular, so the shift is not zero; nor is it at w, which may be an eigenvalue)
static double nearest_freq(const Model& m, const Vec& y, const Vec& yd, double w) {
    const Modes md = modes_sparse(m, y, yd, 0.0, 4, cplx(0.0, 1.01 * w));
    double best = 0.0, d = 1e300;
    for (const cplx& s : md.s)
        if (s.imag() > 0.0 && std::fabs(s.imag() - w) < d) {
            d = std::fabs(s.imag() - w);
            best = s.imag();
        }
    return best;
}

static const double RB1 = 0.030, RB2 = 0.050, J1 = 2e-3, J2 = 8e-3, KN = 2e8;

static void part_a() {
    std::printf("A  torsional mesh mode, rigid bearings (rb1 30 mm, rb2 50 / 90 mm, J1 2e-3, J2 8e-3 kg m^2, "
                "k_n 2e8 N/m)\n");
    const PairSpec cases[3] = {{RB1, RB2, 24, 40, false, 0.0, KN, 0.0},
                               {RB1, RB2, 24, 40, false, 15.0 * kPi / 180.0, KN, 0.0},
                               {RB1, 0.090, 24, 72, true, 0.0, KN, 0.0}};
    const char* names[3] = {"spur external", "helical external", "spur internal"};
    double worst = 0.0;
    for (int c = 0; c < 3; ++c) {
        const PairSpec& g = cases[c];
        const double cb = std::cos(g.beta_b);
        const double wcf = std::sqrt(KN * cb * cb * (g.rb1 * g.rb1 / J1 + g.rb2 * g.rb2 / J2));
        for (double Om : {0.0, 300.0}) {
            Pair p = pair_model(g, 1.0, 1.0, J1, J2, false, 0.0);
            Vec y, yd;
            spin_up(p, g, Om, y, yd);
            const double w = nearest_freq(p.m, y, yd, wcf);
            std::printf("   %-17s gear 1 at %3.0f rad/s: closed form %.6f Hz, model %.6f Hz (%+.1e)\n", names[c], Om,
                        wcf / (2 * kPi), w / (2 * kPi), w / wcf - 1.0);
            worst = std::max(worst, std::fabs(w / wcf - 1.0));
        }
    }
    check("torsional mesh mode within 1e-9 of the closed form (6 cases)", worst < 1e-9);
}

// ------------------------------------------------------------------------------------------------- B
static void part_b() {
    std::printf("B  coupled lateral-torsional modes on elastic bearings (k_b 5e7 N/m, m 2 / 5 kg)\n");
    const double kb = 5e7, m1 = 2.0, m2 = 5.0;
    double worst = 0.0;
    for (int c = 0; c < 2; ++c) {
        const bool internal = c == 1;
        const PairSpec g = {RB1, internal ? 0.090 : RB2, 24, internal ? 72.0 : 40.0, internal, 0.0, KN, 0.0};
        // independent model, q = (y1, z1, phi1, y2, z2, phi2); c = +y (center line), t = x cross c = +z, flank +1:
        // line of action n = (sin alpha, cos alpha) in (y, z); delta = G^T q
        const double ny = std::sin(kAlpha), nz = std::cos(kAlpha);
        Eigen::Matrix<double, 6, 1> G;
        G << ny, nz, g.rb1, -ny, -nz, internal ? -g.rb2 : g.rb2;
        Eigen::Matrix<double, 6, 6> K = KN * G * G.transpose(), M = Eigen::Matrix<double, 6, 6>::Zero();
        K(0, 0) += kb;
        K(1, 1) += kb;
        K(3, 3) += kb;
        K(4, 4) += kb;
        M.diagonal() << m1, m1, J1, m2, m2, J2;
        Eigen::GeneralizedSelfAdjointEigenSolver<Eigen::Matrix<double, 6, 6>> es(K, M);
        std::vector<double> ref;
        for (int i = 0; i < 6; ++i)
            if (es.eigenvalues()[i] > 1.0) ref.push_back(std::sqrt(es.eigenvalues()[i]));
        for (double Om : {0.0, 300.0}) {
            Pair p = pair_model(g, m1, m2, J1, J2, true, kb);
            Vec y, yd;
            spin_up(p, g, Om, y, yd);
            double w = 0.0;
            std::printf("   %-8s gear 1 at %3.0f rad/s, Hz: model / independent", internal ? "internal" : "external",
                        Om);
            for (double r : ref) {
                const double f = nearest_freq(p.m, y, yd, r);
                std::printf("  %.4f / %.4f", f / (2 * kPi), r / (2 * kPi));
                w = std::max(w, std::fabs(f / r - 1.0));
            }
            std::printf("  (max %.1e)\n", w);
            worst = std::max(worst, w);
        }
    }
    check("all 5 coupled modes within 1e-9 of the independent model (4 cases)", worst < 1e-9);
}

// ------------------------------------------------------------------------------------------------- C
static void part_c() {
    std::printf("C  static: couple 50 N m on gear 1, torsional spring 2e4 N m/rad on gear 2, rigid bearings\n");
    const double T1 = 50.0, kt = 2e4;
    const PairSpec cases[3] = {{0.03, 0.05, 24, 40, false, 0.0, 2e8, 0.0},
                               {0.03, 0.05, 24, 40, false, 15.0 * kPi / 180.0, 2e8, 0.0},
                               {0.03, 0.09, 24, 72, true, 0.0, 2e8, 0.0}};
    const char* names[3] = {"spur external", "helical external", "spur internal"};
    double wF = 0.0, wT = 0.0, wR = 0.0;
    bool flank = true;
    for (int c = 0; c < 3; ++c) {
        const PairSpec& g = cases[c];
        Pair p = pair_model(g, 1.0, 1.0, J1, J2, false, 0.0);
        Model& m = p.m;
        Mat6 K = Mat6::Zero();
        K(3, 3) = kt;
        m.add_spring(-1, p.g2, K, Mat6::Zero());
        m.nodes[p.g1].load << 0, 0, 0, T1, 0, 0;
        m.number();
        Vec y = Vec::Zero(m.ndof);
        Newton nw;
        const NewtonResult res = nw.solve_static(m, y, 1.0);
        const rdgear::Output o = gear_output(m, y, Vec::Zero(m.ndof), 0);
        // expected: tooth force F_n n_n on gear 2 at the pitch point P
        const double cb = std::cos(g.beta_b), sb = std::sin(g.beta_b);
        const double Fn = T1 / (g.rb1 * cb);
        const Vec3 cl = Vec3::UnitY(), t = Vec3::UnitX().cross(cl);  // center line (gear 1 -> 2, or ring -> gear 1)
        const Vec3 nn = cb * (std::cos(kAlpha) * t + std::sin(kAlpha) * cl) + sb * Vec3::UnitX();
        const double r1 = g.rb1 / std::cos(kAlpha);
        const Vec3 P = p.x1 + r1 * cl;
        const Vec3 F2 = Fn * nn;
        const Vec6 R1 = joint_reaction(m, y, 0), R2 = joint_reaction(m, y, 1);
        const Vec3 M2 = (P - p.x2).cross(F2), M1 = (P - p.x1).cross(-F2);
        double eR = std::max((R2.head<3>() + F2).norm(), (R1.head<3>() - F2).norm()) / Fn;
        eR = std::max(eR, std::max(std::hypot(R2[4] + M2[1], R2[5] + M2[2]), std::hypot(R1[4] + M1[1], R1[5] + M1[2])) /
                              (Fn * 0.05));
        const double phi2 = spring_deformation(m, y, 0)[3];
        const double Tspring = -kt * phi2, Tex = (g.internal ? -1.0 : 1.0) * T1 * g.rb2 / g.rb1;
        std::printf("   %-17s %d iterations: F_n %.6f N (expected %.6f, %+.1e); spring torque %.6f N m (%+.1e); "
                    "axial force on gear 2 %.4f N (expected %.4f); bearing moment about t on gear 2 %.4f N m "
                    "(expected %.4f); reactions %.1e\n",
                    names[c], res.iters, o.Ftot, Fn, o.Ftot / Fn - 1.0, Tspring, Tspring / Tex - 1.0, o.Faxial,
                    F2.x(), R2.tail<3>().dot(t), -M2.dot(t), eR);
        wF = std::max(wF, std::fabs(o.Faxial - F2.x()) / Fn);
        wF = std::max(wF, std::fabs(o.Ftot / Fn - 1.0));
        wT = std::max(wT, std::fabs(Tspring / Tex - 1.0));
        wR = std::max(wR, eR);
        m.nodes[p.g1].load *= -1.0;  // the linear mesh pulls: the other sign of the deflection
        y.setZero();
        nw.solve_static(m, y, 1.0);
        const rdgear::Output r = gear_output(m, y, Vec::Zero(m.ndof), 0);
        flank = flank && o.state == 1 && r.state == -1 && std::fabs(r.Ftot / o.Ftot + 1.0) < 1e-3;
    }
    check("the flank of the linear mesh is the sign of its deflection, for the torque and the reversed torque", flank);
    check("normal tooth force T1 / (rb1 cos beta_b) and helical axial force within 1e-6", wF < 1e-6);
    check("spring torque T1 rb2 / rb1 within 1e-6", wT < 1e-6);
    check("bearing reactions balance the tooth force and its moment within 1e-6", wR < 1e-6);
}

// ------------------------------------------------------------------------------------------------- planetary
struct Planetary {
    Model m;
    int sun = -1, ring = -1, carrier = -1;
    std::vector<int> planets;
    double rs, rp, rr, a;
};

static const double kModule = 0.002, kZs = 24, kZp = 18, kZr = 60;

static double disk_mass(double r) { return 7850.0 * kPi * r * r * 0.02; }

// simple planetary set, gear axes along x, planets at equal spacing. Driven: sun on a revolute joint with the angle
// 100 t, carrier on a revolute joint, planets on revolute joints of the carrier, ring fixed. Bearings: sun, ring and
// carrier on ground springs (lateral kb, torsion kt), planets on springs of the carrier pins (lateral kp, free
// rotation); axial and tilt stiffness 1e11 / 1e9.
static Planetary planetary(int N, bool bearings, double ksp, double krp, double cm) {
    Planetary p;
    Model& m = p.m;
    p.rs = kModule * kZs / 2;
    p.rp = kModule * kZp / 2;
    p.rr = kModule * kZr / 2;
    p.a = p.rs + p.rp;
    p.sun = m.add_node(Vec3::Zero());
    p.ring = m.add_node(Vec3::Zero());
    p.carrier = m.add_node(Vec3::Zero());
    for (int n = 0; n < N; ++n) {
        const double psi = 2.0 * kPi * n / N;
        p.planets.push_back(m.add_node(Vec3(0.0, p.a * std::cos(psi), p.a * std::sin(psi))));
    }
    auto body = [&](int node, double r) {
        const double mass = disk_mass(r), J = 0.5 * mass * r * r;
        m.add_rigid_body(node, mass, Vec3::Zero(), Vec3(J, J / 2, J / 2).asDiagonal());
    };
    body(p.sun, p.rs);
    body(p.carrier, 0.05);
    for (int pl : p.planets) body(pl, p.rp);
    if (bearings) {
        body(p.ring, p.rr);
        const double kb[3] = {1e8, 2e8, 1.5e8}, kt[3] = {1e5, 1e7, 3e5};
        const int central[3] = {p.sun, p.ring, p.carrier};
        for (int i = 0; i < 3; ++i) {
            Mat6 K = Mat6::Zero();
            K.diagonal() << 1e11, kb[i], kb[i], kt[i], 1e9, 1e9;
            m.add_spring(-1, central[i], K, Mat6::Zero());
        }
        for (int pl : p.planets) {
            Mat6 K = Mat6::Zero();
            K.diagonal() << 1e11, 1.2e8, 1.2e8, 0.0, 1e9, 1e9;
            m.add_spring(p.carrier, pl, K, Mat6::Zero());
        }
    } else {
        m.nodes[p.ring].fixed = true;
        m.add_joint(JOINT_REVOLUTE, -1, p.sun, Vec3::UnitX(), [](double t) { return 100.0 * t; });
        m.add_joint(JOINT_REVOLUTE, -1, p.carrier, Vec3::UnitX());
        for (int pl : p.planets) m.add_joint(JOINT_REVOLUTE, p.carrier, pl, Vec3::UnitX());
    }
    const double ca = std::cos(kAlpha);
    for (int pl : p.planets) {
        rdgear::Params sp, pr;
        sp.rb1 = p.rs * ca;
        sp.rb2 = p.rp * ca;
        sp.z1 = kZs;
        sp.z2 = kZp;
        sp.km = ksp;
        sp.c = cm;
        sp.alpha_in = kAlpha;
        pr.rb1 = p.rp * ca;
        pr.rb2 = p.rr * ca;
        pr.z1 = kZp;
        pr.z2 = kZr;
        pr.internal = true;
        pr.flank = -1;  // the planet-ring mesh transmits negative deflection with the sun driving
        pr.km = krp;
        pr.c = cm;
        pr.alpha_in = kAlpha;
        m.add_gear(p.sun, pl, sp);
        m.add_gear(pl, p.ring, pr);
    }
    m.number();
    return p;
}

static void part_d() {
    std::printf("D  planetary set: sun 24, three planets 18, ring 60 fixed (module 2 mm); sun driven at 100 rad/s, "
                "carrier loaded by -30 N m\n");
    const double Ws = 100.0, Tc = -30.0;
    const double ratio_cf = kZs / (kZs + kZr), Wc = Ws * ratio_cf, Wp = Wc - kZs / kZp * (Ws - Wc);
    Planetary p = planetary(3, false, 2e8, 2e8, 500.0);
    Model& m = p.m;
    m.nodes[p.carrier].load << 0, 0, 0, Tc, 0, 0;
    const double Ts = std::fabs(Tc) * kZs / (kZs + kZr), Fcf = Ts / (3.0 * p.rs * std::cos(kAlpha));
    // static: equal load sharing and the closed-form mesh forces
    {
        Vec y = Vec::Zero(m.ndof);
        Newton nw;
        const NewtonResult r = nw.solve_static(m, y, 1.0);
        double eF = 0.0, Fmin = 1e300, Fmax = -1e300;
        for (size_t k = 0; k < m.gears.size(); ++k) {
            const double F = gear_output(m, y, Vec::Zero(m.ndof), int(k)).Ftot;
            const double Fs = k % 2 == 0 ? F : -F;  // the planet-ring meshes transmit negative deflection
            eF = std::max(eF, std::fabs(Fs / Fcf - 1.0));
            Fmin = std::min(Fmin, Fs);
            Fmax = std::max(Fmax, Fs);
        }
        const double Tsun = joint_reaction(m, y, 0)[3];
        std::printf("   static (%d iterations): mesh forces %.6f to %.6f N, closed form T_s / (3 rb_s) = %.6f N "
                    "(max %.1e); load-sharing spread %.1e; sun reaction torque %.6f N m (T_s %.6f)\n",
                    r.iters, Fmin, Fmax, Fcf, eF, (Fmax - Fmin) / Fcf, Tsun, Ts);
        check("static mesh forces within 1e-6 of T_s / (3 rb_s), sharing spread below 1e-9",
              eF < 1e-6 && (Fmax - Fmin) / Fcf < 1e-9);
    }
    // dynamic: 0.4 s at dt 2e-5 s (rho_inf 0.6), carrier torque ramped over 0.05 s, steady speeds from the start
    Vec y = Vec::Zero(m.ndof), yd = Vec::Zero(m.ndof);
    for (Joint& j : m.joints) j.phi_ref = 0.0;
    for (const RigidBody& b : m.bodies) {
        const Vec3 x = m.nodes[b.node].x0;
        Vec3 w = Vec3::Zero(), v = Vec3::Zero();
        if (b.node == p.sun) w = Ws * Vec3::UnitX();
        if (b.node == p.carrier) w = Wc * Vec3::UnitX();
        for (int pl : p.planets)
            if (b.node == pl) {
                w = Wp * Vec3::UnitX();
                v = (Wc * Vec3::UnitX()).cross(x);
            }
        Vec6 VW;
        VW << v, w;
        y.segment<6>(b.dof) = b.Mass * VW;
    }
    consistent_rates(m, y, 0.0, yd);
    const double dt = 2e-5;
    GenAlpha ga(dt, 0.6);
    auto lam = [](double t) { return std::min(t / 0.05, 1.0); };
    if (!ga.start(m, y, yd, 0.0)) throw std::runtime_error("planetary: start failed");
    const auto t0 = std::chrono::steady_clock::now();
    const int steps = 20000;
    long its = 0;
    // mean speeds over [0.3, 0.4] s from the angles of the revolute joints (sun and carrier against the ground, planets
    // against the carrier; phi_ref holds the accumulated angle of a committed step)
    double t_avg0 = -1.0, as0 = 0.0, ac0 = 0.0;
    std::vector<double> ap0(p.planets.size(), 0.0), Fa(m.gears.size(), 0.0), Fe(m.gears.size(), 0.0);
    int nfloor = 0;
    int navg = 0;
    for (int s = 1; s <= steps; ++s) {
        const double ta = m.time + ga.af * dt;
        const NewtonResult r = ga.step(m, y, yd, lam(ta));
        if (!r.converged) throw std::runtime_error("planetary: step failed");
        its += r.iters;
        nfloor += r.at_floor;
        if (m.time >= 0.3 - 1e-12) {
            if (t_avg0 < 0.0) {
                t_avg0 = m.time;
                as0 = m.joints[0].phi_ref;
                ac0 = m.joints[1].phi_ref;
                for (size_t k = 0; k < p.planets.size(); ++k) ap0[k] = ac0 + m.joints[2 + k].phi_ref;
            } else {
                for (size_t k = 0; k < m.gears.size(); ++k) {
                    Fa[k] += ga.gear_alpha[k].Ftot;
                    Fe[k] += gear_output(m, y, yd, int(k)).Ftot;
                }
                ++navg;
            }
        }
    }
    const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    const double T = m.time - t_avg0;
    const double ws = (m.joints[0].phi_ref - as0) / T, wc = (m.joints[1].phi_ref - ac0) / T;
    double wpl = 0.0;
    for (size_t k = 0; k < p.planets.size(); ++k)
        wpl = std::max(wpl, std::fabs((m.joints[1].phi_ref + m.joints[2 + k].phi_ref - ap0[k]) / T / Wp - 1.0));
    const double wc_end = wc;
    // end-of-step offset predicted from the generalized-alpha point: the planet center lies on the chord, a radial
    // offset e = a af (1 - af) (Wc dt)^2 / 2 inside its circle (mesh deflection e sin(alpha)), and the end-of-step
    // planet velocity is turned by (am - af) Wc dt (radial velocity Wc a (am - af) Wc dt, damping term). The offset
    // lowers the sun-planet force and raises the planet-ring force.
    const double sa = std::sin(kAlpha), e = p.a * ga.af * (1.0 - ga.af) * std::pow(Wc * dt, 2) / 2.0;
    const double dF_pred = 2e8 * e * sa + 500.0 * Wc * p.a * sa * (ga.am - ga.af) * Wc * dt;
    double eF = 0.0, Fmin = 1e300, Fmax = -1e300, eOff = 0.0, off_min = 1e300, off_max = -1e300;
    for (size_t k = 0; k < m.gears.size(); ++k) {
        const double sg = k % 2 == 0 ? 1.0 : -1.0;
        const double F = sg * Fa[k] / navg, off = sg * (Fe[k] - Fa[k]) / navg;
        eF = std::max(eF, std::fabs(F / Fcf - 1.0));
        Fmin = std::min(Fmin, F);
        Fmax = std::max(Fmax, F);
        eOff = std::max(eOff, std::fabs(off + (k % 2 == 0 ? 1.0 : -1.0) * dF_pred) / dF_pred);
        off_min = std::min(off_min, std::fabs(off));
        off_max = std::max(off_max, std::fabs(off));
    }
    std::printf("   dynamic, %d steps of %.0e s in %.1f s (%.2f Newton iterations per step, %d at the roundoff floor); "
                "mean speeds over [0.3, 0.4] s: sun %.9f rad/s, carrier / sun %.9f (closed form %.9f, %+.1e), planets "
                "%+.1e of %.6f rad/s\n",
                steps, dt, secs, double(its) / steps, nfloor, ws, wc_end / Ws, ratio_cf, wc_end / Ws / ratio_cf - 1.0,
                wpl, Wp);
    std::printf("   mean mesh forces at the generalized-alpha point %.6f to %.6f N (closed form %.6f, max %.1e); "
                "end-of-step forces offset by %.6f to %.6f N, predicted %.6f N (max difference %.1e of the offset)\n",
                Fmin, Fmax, Fcf, eF, off_min, off_max, dF_pred, eOff);
    check("speed ratios within 1e-6 of the closed form (carrier, planets), sun at 100 rad/s",
          std::fabs(wc_end / Ws / ratio_cf - 1.0) < 1e-6 && wpl < 1e-6 && std::fabs(ws / Ws - 1.0) < 1e-9);
    check("mean mesh forces at the alpha point over [0.3, 0.4] s within 1e-6 of T_s / (3 rb_s)", eF < 1e-6);
    check("end-of-step forces offset from them as predicted by the chord and rate shift (within 1 %)", eOff < 1e-2);
}

// ------------------------------------------------------------------------------------------------- E
static void part_e() {
    const int N = 4;
    std::printf("E  planetary set with %d planets on bearings: in-plane modes against an independent lumped model, and "
                "the modal structure of Lin and Parker\n", N);
    const double ksp = 2e8, krp = 3e8;
    Planetary p = planetary(N, true, ksp, krp, 0.0);
    Model& m = p.m;
    // independent lumped model: bodies sun, ring, carrier, planets; dofs (y, z, theta) each
    const int nb = 3 + N, nq = 3 * nb;
    Eigen::MatrixXd K = Eigen::MatrixXd::Zero(nq, nq), M = Eigen::MatrixXd::Zero(nq, nq);
    const double rad[3] = {p.rs, p.rr, 0.05};
    for (int b = 0; b < nb; ++b) {
        const double r = b < 3 ? rad[b] : p.rp, mass = disk_mass(r), J = 0.5 * mass * r * r;
        M(3 * b, 3 * b) = M(3 * b + 1, 3 * b + 1) = mass;
        M(3 * b + 2, 3 * b + 2) = J;
    }
    const double kb[3] = {1e8, 2e8, 1.5e8}, kt[3] = {1e5, 1e7, 3e5}, kp = 1.2e8;
    for (int b = 0; b < 3; ++b) {
        K(3 * b, 3 * b) += kb[b];
        K(3 * b + 1, 3 * b + 1) += kb[b];
        K(3 * b + 2, 3 * b + 2) += kt[b];
    }
    const double ca = std::cos(kAlpha), sa = std::sin(kAlpha);
    const double rbs = p.rs * ca, rbp = p.rp * ca, rbr = p.rr * ca;
    for (int n = 0; n < N; ++n) {
        const double psi = 2.0 * kPi * n / N;
        const Eigen::Vector2d c(std::cos(psi), std::sin(psi)), t(-std::sin(psi), std::cos(psi));  // t = x cross c
        const int P = 3 + n;
        // planet bearing: planet center against the carrier pin, pin motion u_c + theta_c (x cross r)
        for (int i = 0; i < 2; ++i) {
            Eigen::VectorXd g = Eigen::VectorXd::Zero(nq);
            g[3 * P + i] = 1.0;
            g[3 * 2 + i] = -1.0;
            g[3 * 2 + 2] = -p.a * t[i];
            K += kp * g * g.transpose();
        }
        // sun-planet mesh (gear 1 sun, gear 2 planet, flank +1): delta = rbs th_s + rbp th_p - n . (u_p - u_s)
        {
            const Eigen::Vector2d nv = ca * t + sa * c;
            Eigen::VectorXd g = Eigen::VectorXd::Zero(nq);
            g[2] = rbs;
            g[3 * P + 2] = rbp;
            for (int i = 0; i < 2; ++i) {
                g[3 * P + i] -= nv[i];
                g[i] += nv[i];
            }
            K += ksp * g * g.transpose();
        }
        // planet-ring mesh (gear 1 planet, gear 2 ring internal, flank -1; c from the ring center to the planet):
        // delta = rbp th_p - rbr th_r + n . (u_p - u_r)
        {
            const Eigen::Vector2d nv = ca * t - sa * c;
            Eigen::VectorXd g = Eigen::VectorXd::Zero(nq);
            g[3 * P + 2] = rbp;
            g[3 + 2] = -rbr;
            for (int i = 0; i < 2; ++i) {
                g[3 * P + i] += nv[i];
                g[3 + i] -= nv[i];
            }
            K += krp * g * g.transpose();
        }
    }
    Eigen::GeneralizedSelfAdjointEigenSolver<Eigen::MatrixXd> es(K, M);
    std::vector<double> ref;
    for (int i = 0; i < nq; ++i) ref.push_back(std::sqrt(es.eigenvalues()[i]));
    // our model: the lowest modes from the sparse solver (shift 0; the axial and tilt modes lie above the in-plane
    // ones), in-plane modes identified by their eigenvectors (u = r theta for the rotations)
    Vec y = Vec::Zero(m.ndof);
    const Modes md = modes_sparse(m, y, y, 0.0, 2 * nq + 12);
    std::vector<int> pos(m.ndof, -1);
    for (size_t j = 0; j < md.rate_dofs.size(); ++j) pos[md.rate_dofs[j]] = int(j);
    std::vector<int> all_nodes = {p.sun, p.ring, p.carrier};
    for (int pl : p.planets) all_nodes.push_back(pl);
    auto radius = [&](int node) {
        return node == p.sun ? p.rs : node == p.ring ? p.rr : node == p.carrier ? 0.05 : p.rp;
    };
    std::vector<int> inplane;
    for (size_t k = 0; k < md.s.size(); ++k) {
        if (md.s[k].imag() <= 0.0) continue;
        double in = 0.0, out = 0.0;
        for (int n : all_nodes) {
            auto c = [&](int i) {
                const int j = pos[m.nodes[n].dof + i];
                return j >= 0 ? std::norm(md.shape(j, int(k))) : 0.0;
            };
            const double r2 = radius(n) * radius(n);
            in += c(1) + c(2) + r2 * c(3);
            out += c(0) + r2 * (c(4) + c(5));
        }
        if (out < 1e-12 * (in + out)) inplane.push_back(int(k));
    }
    std::sort(inplane.begin(), inplane.end(), [&](int a, int b) { return md.s[a].imag() < md.s[b].imag(); });
    double worst = 0.0;
    for (size_t i = 0; i < ref.size() && i < inplane.size(); ++i)
        worst = std::max(worst, std::fabs(md.s[inplane[i]].imag() / ref[i] - 1.0));
    std::printf("   %zu in-plane modes (reference %d), %.0f to %.0f Hz; largest difference to the lumped model %.1e\n",
                inplane.size(), nq, ref.front() / (2 * kPi), ref.back() / (2 * kPi), worst);
    check("in-plane natural frequencies within 1e-9 of the independent lumped model", inplane.size() == size_t(nq) &&
                                                                                          worst < 1e-9);
    // modal structure
    int n_rot = 0, n_tra = 0, n_pla = 0, n_other = 0;
    std::vector<double> w_tra;
    for (int k : inplane) {
        auto comp = [&](int node, int i) -> cplx {
            const int j = pos[m.nodes[node].dof + i];
            return j >= 0 ? md.shape(j, k) : cplx(0.0);
        };
        const int central[3] = {p.sun, p.ring, p.carrier};
        double trans = 0.0, rot = 0.0, plan = 0.0;
        for (int b = 0; b < 3; ++b) {
            trans += std::norm(comp(central[b], 1)) + std::norm(comp(central[b], 2));
            rot += std::norm(rad[b] * comp(central[b], 3));
        }
        for (int pl : p.planets)
            plan += std::norm(comp(pl, 1)) + std::norm(comp(pl, 2)) + std::norm(p.rp * comp(pl, 3));
        const double tot = trans + rot + plan, tol = 1e-12;
        if (trans < tol * tot && rot < tol * tot)
            ++n_pla;
        else if (trans < tol * tot)
            ++n_rot;
        else if (rot < tol * tot) {
            ++n_tra;
            w_tra.push_back(md.s[k].imag());
        } else
            ++n_other;
    }
    // translational modes come in equal pairs
    std::sort(w_tra.begin(), w_tra.end());
    double pair_err = 0.0;
    for (size_t i = 0; i + 1 < w_tra.size(); i += 2) pair_err = std::max(pair_err, w_tra[i + 1] / w_tra[i] - 1.0);
    std::printf("   rotational modes %d, translational modes %d (pairs equal within %.1e), planet modes %d, other %d "
                "(Lin and Parker for %d planets: 6, 12, %d, 0)\n",
                n_rot, n_tra, pair_err, n_pla, n_other, N, 3 * (N - 3));
    check("modal structure: 6 rotational, 6 translational pairs, 3 (N - 3) planet modes, none other",
          n_rot == 6 && n_tra == 12 && n_pla == 3 * (N - 3) && n_other == 0 && pair_err < 1e-9);
}

int main() {
    rd::start_process();
    const auto t0 = std::chrono::steady_clock::now();
    part_a();
    part_b();
    part_c();
    part_d();
    part_e();
    const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::printf("%s (%.1f s)\n", all_ok ? "ALL CHECKS PASSED" : "SOME CHECKS FAILED", secs);
    return all_ok ? 0 : 1;
}
