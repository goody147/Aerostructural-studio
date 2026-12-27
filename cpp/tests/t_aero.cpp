// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026 RotorDyn Studio contributors
//
// t_aero.cpp - aerodynamic points on beams, momentum inflow and finite-state wake of rotors (elem/aero.hpp).
//
// 1. Airfoil tables: the lookup in the C81 family of the MQ-9A-class propeller v2 (tests/data/mq9_prop_v2, entries
//    interpolated in t/c) against the numpy arithmetic of ref_propeller_bem.py (tests/ref_propeller_bem.txt), and the
//    derivatives of the dual-number lookup against central differences.
// 2. Jacobian: three rotors on the flexible blades of a free hub node in a turning a frame (annulus inflow with tip
//    and root factors and swirl about the turning hub axis, collective pitch from a governor on the hub node; uniform
//    inflow about a fixed axis, left-handed; annulus inflow without swirl and loss factors), with aerodynamic-center
//    offsets, against central differences at random states.
// 3. Rigid propeller in axial flight: STATIC solution in a frame turning with the propeller, every blade node fixed,
//    against the blade-element / momentum reference for the three operating points (trim at 1,591 rpm and two
//    windmilling points) and the three inflow models (annulus with swirl and tip factor, uniform, none): thrust,
//    torque, and the induced velocities, angles of attack and lift coefficients of the stations. With the blade nodes
//    clamped to a hub node clamped to the ground instead, the joint reaction balances the resultant aerodynamic force
//    and moment.
// 4. Flexible blades (sections of the propeller file, root clamped at the pitch of 0.75 R, the twist turning the
//    section inertia), STATIC in the turning frame with annulus inflow, at the three operating points: the elastic
//    changes of thrust and torque for 8, 16 and 32 elements per blade, and their convergence with the number of
//    elements.
// 5. Time domain in an inertial frame: the hub node turned at constant speed by a driven revolute joint, the blade
//    roots clamped to it (rigid propeller: every blade node clamped), started from the steady solution of check 3 or 4
//    at the trim point (4 elements per blade). Means of thrust and torque over the first revolution at 2, 4 and 8 deg
//    of rotation per step: second-order convergence to the steady values, and the Richardson extrapolation from 2 and
//    4 deg against them.
// 6. Input deck: tests/decks/propeller.rdk (written by make_propeller_deck.py) against the flexible propeller of check
//    4 with 4 elements per blade built in code: the same unknowns, residuals and Jacobians equal to roundoff at
//    perturbed states, the sensors of the STATIC analysis run by the deck driver against the code solution and its
//    rotor output, and the eigenvalues of the MODES analysis against those of the code model.
// 7. Peters-He wake set-up: the number and order of the states for N = 0 to 12; the mass, the radial functions, Gamma
//    and the influence matrices at skew angles of 0 to 81 deg against the published formulas evaluated with 60 digits
//    by ref_peters_he_wake.py (tests/ref_peters_he_wake.txt); the influence matrix of a wake skewed toward any
//    azimuth against the turned matrix.
// 8. Jacobian of three rotors with the Peters-He wake (N = 4 on the hub node with the governor, N = 3 left-handed
//    without hub node, N = 0 on the hub node) in the turning frame against central differences; the wake rows also
//    relative to the largest entry of each row.
// 9. Residuals with the azimuth reference turned about each rotor axis, the states turned with it.
// A. Rigid propeller with the Peters-He wake (N = 0, 2, 4, 6), STATIC in the turning frame, against ref_peters_he.py
//    (tests/ref_peters_he.txt): thrust, torque, states and station values; for N = 0 the relation
//    v (V + v) = (9/8) T / (2 rho pi R^2).
// B. The steady solution of A (N = 4) started in the inertial frame (driven hub), one revolution at 2 and 1 deg per
//    step: the states against the steady states turned by Omega t, which holds only with the rates of the turning
//    reference direction (second order in the step).
// C. Collective step of 1 deg in the turning frame (N = 4), one revolution, against the Runge-Kutta solution of
//    ref_peters_he.py (second order in the step).
// D. tests/decks/propeller.rdk with @INFLOW {PETERS_HE}, @NUMBER_OF_MODES and @AZIMUTH_REFERENCE against the code
//    model, and rejected inputs.
// E. Unsteady airloads at a point: the rate of the normal speed of the air relative to the mid-chord and the pitch
//    acceleration against central differences along a trajectory of the element (turning a frame, point off the
//    element center, curved and twisted section); the loads of a flat plate (cl = 2 pi alpha) at small plunge and
//    pitch against Theodorsen's loads with C(k) = 1 (the loads of the symmetric plate are odd in the motion, so the
//    difference falls with the cube of the amplitude); a rigid blade
//    turning about an axis normal to its span in axial flow: no noncirculatory loads and the loads of the steady model.
// F. Jacobians of the rotors of checks 2 and 8 with unsteady airloads against central differences (rate columns
//    included).
// G. Typical section (a beam element of unit span on plunge and pitch springs, flat plate in a uniform stream) with
//    unsteady airloads: MODES eigenvalues at 0 to 30 m/s and the flutter speed against ref_typical_section.py
//    (tests/ref_typical_section.txt, Theodorsen with C(k) = 1).
// H. The typical section in the time domain at 0.8 of the flutter speed, free response to an initial plunge rate,
//    against the exact solution of ref_typical_section.py at 1, 0.5 and 0.25 ms per step (second order).
// I. tests/decks/propeller.rdk with @UNSTEADY_AIRLOADS and @LIFT_CURVE_SLOPE against the code model, and rejected
//    inputs.
// J. Dynamic stall: the attached-flow fits of tables sampled from p0 + p1 sin(alpha) (+ p2 sin^2(alpha)); steady
//    states of a section at fixed angles of attack (a stall table with two Mach columns): the ONERA coefficients equal
//    the table, the Snel lift the table plus the steady second-order state; a section at rest in still air.
// K. Jacobians of the rotors of checks 2 and 8 with dynamic stall (ONERA on the first and third rotor, Snel on the
//    second), with and without unsteady airloads, against central differences (rate columns included); the stall rows
//    also relative to the largest entry of each row.
// L. Section pitching through stall (ONERA, rho_inf = 1): the states equal those of the trapezoidal rule applied to
//    Petot's equations with the deviations of the solution.
// M. The pitching section against the Runge-Kutta solution of the stall equations (own table and fit interpolation,
//    integrated in pieces between the table angles, alpha_c and the turning points): ONERA through stall and Snel on
//    an upstroke converge at second order (five step sizes); Snel over a period, with the switches of f21 (top and
//    bottom of the motion, alpha_c) a third of a step inside the steps, has differences a dt + b dt^2 (four step
//    sizes falling by 4): the steps that contain a switch add a first-order error.
// N. MODES of the section at fixed angles: the eigenvalues of the linearized stall states, and no spurious eigenvalues
//    of the algebraic stall unknowns whose rates enter the state equations.
// O. tests/decks/propeller.rdk with @DYNAMIC_STALL and the parameters of both models against the code models; dense
//    MODES of the deck with both models (the eigenvalues of the stall states added, none spurious); rejected inputs.
// P. Jacobian assembly on several threads (Model::threads): the rotors of checks 2 and 8 with every combination of the
//    Peters-He wake, unsteady airloads and dynamic stall give residuals and triplets identical to one thread, also
//    when four threads assemble their own models at the same time, each on three threads.
// Q. Node loads (Rotor::conjugate_loads, @NODE_LOADS): the conjugate loads (default) and the shape functions
//    (@NODE_LOADS {LINEAR}). Resultant and work of the node loads of a point; Jacobians of the rotors of checks 2 and
//    8 with the shape functions against central differences (momentum inflow, dynamic stall, Peters-He wake; the
//    other checks use the default); the flexible propeller of check 6: steady thrust, torque and tip displacement
//    of the two sets, the eigenvalues of the modes in which single elements shear (positive real parts with the
//    shape functions, negative with the conjugate loads), the largest real part of all eigenvalues and the lowest
//    modes; the deck keyword against the code model, the default of a deck, and a rejected input.
// R. Drag of the flow along the span (Rotor::span_drag, @SPANWISE_DRAG) and lift-curve slope of the tables
//    (Rotor::slope_table, @LIFT_CURVE_SLOPE {TABLE}, @LIFT_SLOPE_ANGLES). The added force, moment and thrust of a
//    point against the formula at random states; no flow along the span, flow along the span alone and reverse flow;
//    the loads with the slope of a table against those with the same number, for three pairs of angles and both Mach
//    intervals; rejected rotors; the deck keywords against the code model and rejected inputs; Jacobians of the
//    rotors of checks 2 and 8 with both options against central differences.
#include <cstring>
#include <thread>
#include <array>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdio>
#include <fstream>
#include <limits>
#include <random>
#include <sstream>
#include <string>
#include <vector>

#include <Eigen/Dense>

#include "core/fpmode.hpp"
#include "core/parallel.hpp"
#include "core/process.hpp"
#include "deck/run.hpp"
#include "mb/dynamics.hpp"

using namespace rd;

static std::mt19937 rng(20261215);
static double urand(double a, double b) { return std::uniform_real_distribution<double>(a, b)(rng); }
static Eigen::Vector3d rvec(double s) { return Eigen::Vector3d(urand(-s, s), urand(-s, s), urand(-s, s)); }

static bool g_ok = true;
static void check(const char* what, bool pass) {
    std::printf("  %-100s %s\n", what, pass ? "OK" : "FAIL");
    g_ok = g_ok && pass;
}

// ------------------------------------------------------------------------------------------------ reference data
static const double RHO = 0.5489454393872284, A_SOUND = 309.6695361252056, V_FLIGHT = 122.9593454785688;
static const int NB = 3;
static const double R_TIP = 1.4, R_ROOT = 0.21;

struct RefCase {
    std::string name, inflow;
    double rpm = 0.0, theta = 0.0, T = 0.0, Q = 0.0, V = V_FLIGHT;
    std::vector<std::array<double, 13>> st;  // r w chord beta tcb vi vt F alpha cl cd dT dQ
};
struct Ref {
    std::vector<std::array<double, 10>> sections;  // s EA GA EI2 EI3 GJ m i11 i22 i33 (s: radius)
    std::vector<std::array<double, 4>> geometry;   // r chord twist_deg_rel_75 tc_percent
    std::vector<std::array<double, 6>> lookup;     // tc alpha mach cl cd cm
    std::vector<RefCase> cases;
};

template <size_t N>
static void read_rows(std::ifstream& f, int n, std::vector<std::array<double, N>>& out) {
    std::string line;
    for (int i = 0; i < n; ++i) {
        std::getline(f, line);
        std::istringstream ls(line);
        std::array<double, N> a;
        for (double& v : a) ls >> v;
        out.push_back(a);
    }
}

// numpy.interp: linear, end values held outside
template <size_t N>
static double interp(const std::vector<std::array<double, N>>& t, int col, double x) {
    if (x <= t.front()[0]) return t.front()[col];
    if (x >= t.back()[0]) return t.back()[col];
    size_t i = 0;
    while (t[i + 1][0] <= x) ++i;
    const double sl = (t[i + 1][col] - t[i][col]) / (t[i + 1][0] - t[i][0]);
    return sl * (x - t[i][0]) + t[i][col];
}

static Ref read_ref(const std::string& path) {
    std::ifstream f(path);
    if (!f) throw std::runtime_error("cannot open " + path);
    Ref R;
    std::string line;
    while (std::getline(f, line)) {
        std::istringstream is(line);
        std::string key;
        if (!(is >> key) || key[0] == '#') continue;
        int n = 0;
        if (key == "sections") {
            is >> n;
            read_rows(f, n, R.sections);
        } else if (key == "geometry") {
            is >> n;
            read_rows(f, n, R.geometry);
        } else if (key == "lookup") {
            is >> n;
            read_rows(f, n, R.lookup);
        } else if (key == "case") {
            RefCase c;
            is >> c.name >> c.inflow >> c.rpm >> c.theta >> n;
            double v;
            if (is >> v) c.V = v;  // cases with an air speed of their own
            std::getline(f, line);
            std::istringstream ts(line);
            ts >> key >> c.T >> c.Q;
            for (int i = 0; i < n; ++i) {
                std::getline(f, line);
                std::istringstream ls(line);
                ls >> key;
                std::array<double, 13> a;
                for (double& v : a) ls >> v;
                c.st.push_back(a);
            }
            R.cases.push_back(c);
        }
    }
    return R;
}

static const std::vector<double> TCS = {6.0, 9.0, 12.0, 15.0, 21.0};
static std::vector<AirfoilTable> read_family() {
    std::vector<AirfoilTable> f;
    for (double tc : TCS) {
        char p[128];
        std::snprintf(p, sizeof p, "tests/data/mq9_prop_v2/c81/naca16_3%02d.c81", int(tc));
        f.push_back(read_c81(p));
    }
    return f;
}

static RefCase find_case(const Ref& ref, const std::string& name, const std::string& inflow) {
    for (const RefCase& c : ref.cases)
        if (c.name == name && c.inflow == inflow) return c;
    throw std::runtime_error("no reference case " + name + " " + inflow);
}

// ------------------------------------------------------------------------------------------------ propeller model
struct PropSpec {
    int nel = 4;            // beam elements per blade
    bool fixed = true;      // every blade node fixed (rigid propeller); otherwise the root node only
    bool flexible = false;  // sections of the propeller file, beam frame at the pitch of 0.75 R
    bool inertial = false;  // inertial frame: hub node on a driven revolute joint, blade nodes clamped to it
    bool hub_clamp = false; // turning frame: hub node clamped to the ground, blade nodes clamped to it
    int inflow = INFLOW_ANNULUS;
    int ph_order = -1;      // Peters-He wake: highest power of r
    Eigen::Vector3d e_ref = Eigen::Vector3d::Zero();  // Peters-He wake: azimuth reference (zero: default)
};

// propeller turning right-handed about +x at the speed of the case, in a frame turning with it (or, inertial, on a
// driven hub node at the origin, added after the blade nodes); the air flows along -x at the flight speed. Blade b
// lies along e_r = (0, cos psi_b, sin psi_b) from R_ROOT to R_TIP.
static Model build_prop(const RefCase& c, const std::vector<AirfoilTable>& fam, const PropSpec& sp,
                        const Ref* ref = nullptr) {
    Model m;
    const double om = c.rpm * kPi / 30.0;
    const double Le = (R_TIP - R_ROOT) / sp.nel;
    const double theta0 = sp.flexible ? c.theta : 0.0;
    Section s = Section::diagonal(1.12e8, 5.6e7, 5.6e7, 6.272e5, 6.272e5, 6.272e5, 6.72, 1.4336e-3, 7.168e-3);
    std::vector<int> clamped;
    Rotor rt;
    rt.a0 = Eigen::Vector3d::UnitX();
    rt.NB = NB;
    rt.npb = int(c.st.size());
    rt.R = R_TIP;
    rt.r_root = R_ROOT;
    rt.rho = RHO;
    rt.a_sound = A_SOUND;
    rt.v_air = Eigen::Vector3d(-c.V, 0.0, 0.0);
    rt.inflow = sp.inflow;
    rt.ph_order = sp.ph_order;
    rt.e_ref = sp.e_ref;
    for (const auto& st : c.st) rt.tables.push_back(family_table(fam, TCS, st[4]));
    for (int b = 0; b < NB; ++b) {
        const double psi = 2.0 * kPi * b / NB;
        const Eigen::Vector3d er(0.0, std::cos(psi), std::sin(psi)), erot(0.0, -std::sin(psi), std::cos(psi));
        const Eigen::Vector3d b2 = std::cos(theta0) * erot + std::sin(theta0) * Eigen::Vector3d::UnitX();
        std::vector<int> nodes;
        for (int k = 0; k <= sp.nel; ++k) nodes.push_back(m.add_node((R_ROOT + k * Le) * er));
        const int e0 = int(m.elems.size());
        for (int k = 0; k < sp.nel; ++k) {
            if (sp.flexible) {  // section at the element center; inertia turned by the twist there
                const double rc = R_ROOT + (k + 0.5) * Le;
                double v[10];
                for (int q = 1; q < 10; ++q) v[q] = interp(ref->sections, q, rc);
                const double tw = interp(ref->geometry, 2, rc) * kPi / 180.0;
                Eigen::Matrix3d Rx;
                Rx << 1.0, 0.0, 0.0, 0.0, std::cos(tw), -std::sin(tw), 0.0, std::sin(tw), std::cos(tw);
                const Eigen::Matrix3d J = Rx * Eigen::Vector3d(v[7], v[8], v[9]).asDiagonal() * Rx.transpose();
                s = Section::diagonal(v[1], v[2], v[2], v[5], v[3], v[4], v[6], v[8], v[9]);
                s.Mass = rigid_mass_matrix(v[6], Eigen::Vector3d::Zero(), J);
            }
            m.add_beam(nodes[k], nodes[k + 1], 1, b2, s);
        }
        for (int k = 0; k <= sp.nel; ++k) {
            if (!sp.fixed && k > 0) continue;
            if (sp.inertial || sp.hub_clamp)
                clamped.push_back(nodes[k]);
            else
                m.nodes[nodes[k]].fixed = true;
        }
        for (int j = 0; j < rt.npb; ++j) {
            const auto& st = c.st[j];
            AeroPoint p;
            const int k = std::min(int((st[0] - R_ROOT) / Le), sp.nel - 1);
            p.elem = e0 + k;
            p.xi = 2.0 * (st[0] - (R_ROOT + k * Le)) / Le - 1.0;
            p.weight = st[1];
            p.chord = st[2];
            p.twist = st[3] - theta0;
            p.table = j;
            p.blade = b;
            p.station = j;
            rt.points.push_back(p);
        }
    }
    if (sp.inertial || sp.hub_clamp) {
        const int hub = m.add_node(Eigen::Vector3d::Zero());
        if (sp.inertial)
            m.add_joint(JOINT_REVOLUTE, -1, hub, Eigen::Vector3d::UnitX(), [om](double t) { return om * t; });
        else
            m.add_joint(JOINT_CLAMP, -1, hub);
        for (int n : clamped) m.add_joint(JOINT_CLAMP, hub, n);
        rt.hub = hub;
    }
    if (!sp.inertial) m.wa = Eigen::Vector3d(om, 0.0, 0.0);
    m.add_rotor(rt);
    m.number();
    return m;
}

// ------------------------------------------------------------------------------------------------ 1. tables
static void test_tables(const Ref& ref, const std::vector<AirfoilTable>& fam) {
    std::printf("1. airfoil tables\n");
    double worst = 0.0;
    int nexact = 0;
    for (const auto& L : ref.lookup) {
        const AirfoilTable A = family_table(fam, TCS, L[0]);
        for (int k = 0; k < 3; ++k) {
            const double v = airfoil_coef(A, k, L[1], L[2]);
            const double e = std::fabs(v - L[3 + k]);
            worst = std::max(worst, e / std::max(1.0, std::fabs(L[3 + k])));
            nexact += v == L[3 + k];
        }
    }
    std::printf("     %d lookups x 3 coefficients: %d identical, largest difference %.2e\n", int(ref.lookup.size()),
                nexact, worst);
    check("cl, cd, cm equal the numpy lookup (to roundoff)", worst < 1e-14);
    // derivatives of the dual-number lookup (points away from the table nodes)
    double wd = 0.0;
    const AirfoilTable A = family_table(fam, TCS, 10.7);
    for (int i = 0; i < 200; ++i) {
        const double al = urand(-3.5, 3.5), ma = urand(0.0, 1.0);
        for (int k = 0; k < 3; ++k) {
            const Dual<2> d = airfoil_coef(A, k, Dual<2>(al, 0, 1.0), Dual<2>(ma, 1, 1.0));
            const double h = 1e-7;
            const double fa = (airfoil_coef(A, k, al + h, ma) - airfoil_coef(A, k, al - h, ma)) / (2 * h);
            const double fm = (airfoil_coef(A, k, al, ma + h) - airfoil_coef(A, k, al, ma - h)) / (2 * h);
            wd = std::max(wd, std::max(std::fabs(d.d[0] - fa), std::fabs(d.d[1] - fm)) /
                                  std::max(1.0, std::max(std::fabs(fa), std::fabs(fm))));
            if (d.v != airfoil_coef(A, k, al, ma)) wd = 1.0;
        }
    }
    std::printf("     dual lookup: derivatives vs central differences, largest difference %.2e\n", wd);
    check("dual-number lookup: same value, derivatives equal central differences", wd < 1e-6);
}

// ------------------------------------------------------------------------------------------------ 2. Jacobian
// ph: rotors with the Peters-He wake instead (N = 4 on the hub node with the governor, default azimuth reference;
// N = 3 without hub node, left-handed, given reference; N = 0 on the hub node); us: unsteady airloads on every rotor
// (lift-curve slopes 5.7, 2 pi and 6.0)
static Model build_jac(const std::vector<AirfoilTable>& fam, bool ph = false, bool us = false, bool st = false,
                       bool lin = false, bool sd = false) {
    Model m;
    const int hub = m.add_node(Eigen::Vector3d(0.05, -0.02, 0.03));
    Section s;
    s.K = Section::diagonal(2e7, 8e6, 6e6, 3e3, 5e3, 9e3, 1.0, 1.0, 1.0).K;
    s.Mass = rigid_mass_matrix(3.2, Eigen::Vector3d(0.0, 0.01, -0.004),
                               Eigen::Vector3d(0.003, 0.0007, 0.0023).asDiagonal());
    const Eigen::Vector3d ax = Eigen::Vector3d(1.0, 0.15, -0.1).normalized();
    std::vector<std::vector<int>> belem(2);
    for (int b = 0; b < 2; ++b) {
        const Eigen::Vector3d er = (b == 0 ? Eigen::Vector3d(0.1, 1.0, 0.2) : Eigen::Vector3d(-0.1, -0.9, -0.3))
                                       .normalized();
        const int n1 = m.add_node(m.nodes[hub].x0 + 0.45 * er), n2 = m.add_node(m.nodes[hub].x0 + 1.0 * er);
        const Eigen::Vector3d b2 = ax.cross(er).normalized();
        const int e0 = int(m.elems.size());
        m.add_beam(hub, n1, 1, b2, s);
        m.add_beam(n1, n2, 1, b2, s);
        belem[b] = {e0, e0 + 1};
    }
    std::vector<AirfoilTable> tabs = {family_table(fam, TCS, 7.5), family_table(fam, TCS, 13.0)};
    rdgovernor::Params g;  // pitch governor on the hub node, limits at the output
    g.kp = 0.01;
    g.ki = 0.05;
    g.offset = 0.1;
    g.tau = 0.05;
    g.has_limits = 1;
    g.lo = -0.2;
    g.hi = 0.5;
    g.limit_at_output = 1;
    for (int i = 0; i < 3; ++i) g.a0[i] = ax[i];
    m.add_governor(g, {hub}, [](double) { return 120.0; });
    auto make = [&](int inflow, int hubn, double sense, bool swirl, bool tip, bool root, int gov, int N = -1,
                    Eigen::Vector3d eref = Eigen::Vector3d::Zero()) {
        Rotor rt;
        rt.ph_order = N;
        rt.e_ref = eref;
        rt.hub = hubn;
        rt.pitch_gov = gov;
        rt.a0 = ax;
        rt.c0 = hubn >= 0 ? Eigen::Vector3d(0.01, 0.02, -0.01) : Eigen::Vector3d(0.06, -0.01, 0.02);
        rt.sense = sense;
        rt.NB = 2;
        rt.npb = 3;
        rt.R = 1.25;
        rt.r_root = 0.2;
        rt.rho = 1.1;
        rt.a_sound = 335.0;
        rt.v_air = Eigen::Vector3d(-35.0, 4.0, -2.0);
        rt.inflow = inflow;
        rt.swirl = swirl;
        rt.tip_loss = tip;
        rt.hub_loss = root;
        rt.tables = tabs;
        rt.unsteady = us;
        if (lin) rt.conjugate_loads = false;  // check Q: node loads by the shape functions on every rotor
        if (sd) {  // check R: drag of the flow along the span on every rotor, slope of the tables on two of them
            rt.span_drag = true;
            rt.slope_table = m.rotors.size() != 1;
            if (m.rotors.size() == 2) {
                rt.slope_lo = -0.05;
                rt.slope_hi = 0.03;
            }
        }
        if (st) {  // dynamic stall: ONERA on the first and third rotor, Snel on the second
            rt.stall = m.rotors.size() == 1 ? STALL_SNEL : STALL_ONERA;
            if (m.rotors.size() == 2) {
                rt.fit_lo = -0.12;
                rt.fit_hi = 0.1;
            }
            rt.snel_alpha_c = 0.15;
        }
        const double slopes[3] = {5.7, 2.0 * kPi, 6.0};
        rt.lift_slope = slopes[m.rotors.size() % 3];
        const double xi[3] = {0.3, -0.6, 0.55};
        const int el[3] = {0, 1, 1};
        for (int b = 0; b < 2; ++b)
            for (int j = 0; j < 3; ++j) {
                AeroPoint p;
                p.elem = belem[b][el[j]];
                p.xi = xi[j];
                p.weight = 0.1 + 0.05 * j;
                p.chord = 0.12 - 0.02 * j;
                p.twist = 0.5 - 0.15 * j;
                p.ac = 0.01 * (j - 1);
                p.table = j % 2;
                p.blade = b;
                p.station = j;
                rt.points.push_back(p);
            }
        m.add_rotor(rt);
    };
    if (!ph) {
        make(INFLOW_ANNULUS, hub, 1.0, true, true, true, 0);
        make(INFLOW_UNIFORM, -1, -1.0, false, false, false, -1);
        make(INFLOW_ANNULUS, hub, 1.0, false, false, false, -1);
    } else {
        make(INFLOW_PETERS_HE, hub, 1.0, false, false, false, 0, 4);
        make(INFLOW_PETERS_HE, -1, -1.0, false, false, false, -1, 3, Eigen::Vector3d(0.2, -0.3, 1.0));
        make(INFLOW_PETERS_HE, hub, 1.0, false, false, false, -1, 0);
    }
    m.va = Eigen::Vector3d(0.4, -0.2, 0.1);
    m.wa = Eigen::Vector3d(30.0, 4.0, -2.0);
    m.number();
    for (Node& n : m.nodes) n.Cref = rotmat(rvec(0.3));
    for (GebElement& e : m.elems) e.Cref = rotmat(rvec(0.3));
    return m;
}

// state near a turning rotor: element momenta of a rigid rotation about the axis plus random parts
static Vec jac_state(const Model& m) {
    Vec y = Vec::Zero(m.ndof);
    const Eigen::Vector3d W = 120.0 * Eigen::Vector3d(1.0, 0.15, -0.1).normalized();
    for (const GebElement& e : m.elems) {
        y.segment<3>(e.dof) = rvec(0.01);
        y.segment<3>(e.dof + 3) = rvec(0.05);
        y.segment<3>(e.dof + 6) = rvec(1e3);
        y.segment<3>(e.dof + 9) = rvec(20.0);
        Vec6 VW;
        VW << e.R0.transpose() * (W.cross(e.rc) + rvec(5.0)), e.R0.transpose() * (W + rvec(3.0));
        y.segment<6>(e.dof + 12) = e.Minv.inverse() * VW;
    }
    for (const Node& n : m.nodes)
        if (!n.fixed) {
            y.segment<3>(n.dof) = rvec(0.01);
            y.segment<3>(n.dof + 3) = rvec(0.05);
        }
    for (const Rotor& rt : m.rotors)
        for (int i = 0; i < rt.ninflow(); ++i) y[rt.dof + i] = urand(-4.0, 8.0);
    for (const Rotor& rt : m.rotors)
        for (int k = 0; k < int(rt.points.size()); ++k)
            for (int i = 0; i < rt.nstall(); ++i)
                y[rt.stall_dof(k) + i] = rt.stall == STALL_SNEL && i == 0 ? urand(-3.0, 3.0) : urand(-0.8, 0.8);
    for (const GovernorElem& g : m.governors) {
        for (int i = 0; i < g.core.P.ndof; ++i) y[g.dof + i] = urand(-0.1, 0.1);
        y[g.dof + g.core.P.iY] = urand(0.1, 0.4);  // pitch inside the output limits
    }
    return y;
}

static void test_jacobian(const std::vector<AirfoilTable>& fam, bool ph = false, bool us = false, bool st = false,
                          bool lin = false, bool sd = false) {
    if (sd)
        std::printf("R. Jacobian of rotors with the drag of the flow along the span%s (%s) against central "
                    "differences\n", us ? " and the slope of the tables in the unsteady airloads" : "",
                    ph ? "Peters-He wake" : "momentum inflow");
    else if (lin)
        std::printf("Q. Jacobian of rotors with node loads by the shape functions (%s%s%s) against central "
                    "differences\n",
                    ph ? "Peters-He wake" : "momentum inflow", us ? ", unsteady airloads" : "",
                    st ? ", dynamic stall" : "");
    else if (st)
        std::printf("K. Jacobian of rotors with dynamic stall (%s%s) against central differences\n",
                    ph ? "Peters-He wake" : "momentum inflow", us ? ", unsteady airloads" : "");
    else if (us)
        std::printf("F. Jacobian of rotors with unsteady airloads (%s) against central differences\n",
                    ph ? "Peters-He wake" : "momentum inflow");
    else if (ph)
        std::printf("8. Jacobian of rotors with the Peters-He wake against central differences\n");
    else
        std::printf("2. Jacobian of rotors against central differences\n");
    double worst = 0.0, worst_w = 0.0, worst_s = 0.0;
    for (int trial = 0; trial < 4; ++trial) {
        Model m = build_jac(fam, ph, us, st, lin, sd);
        const Vec y1 = jac_state(m);
        Vec ya = y1, yda = Vec::Zero(m.ndof);
        for (int i = 0; i < m.ndof; ++i) {
            ya[i] += 1e-3 * urand(-1.0, 1.0) * (std::fabs(y1[i]) + 1e-3);
            yda[i] = urand(-1.0, 1.0);
        }
        const double cy = urand(0.5, 1.0), cyd = urand(1.0, 5.0), lam = 0.8;
        Vec r;
        Triplets trip;
        assemble(m, y1, ya, yda, 1.0, cy, cyd, lam, r, &trip);
        Eigen::SparseMatrix<double> Js(m.ndof, m.ndof);
        Js.setFromTriplets(trip.begin(), trip.end());
        const Eigen::MatrixXd J(Js);
        // wake rows (Peters-He states), each with the largest entry of its row as scale
        std::vector<int> wrows;
        for (const Rotor& rt : m.rotors)
            if (rt.inflow == INFLOW_PETERS_HE)
                for (int i = 0; i < rt.ninflow(); ++i) wrows.push_back(rt.dof + i);
        // stall rows, likewise (their entries are small beside the structural entries of the element columns)
        std::vector<int> srows;
        for (const Rotor& rt : m.rotors)
            for (int i = 0; i < rt.nstall() * int(rt.points.size()); ++i) srows.push_back(rt.sdof + i);
        // central differences at three step sizes; the smallest error of a column (truncation error falls with
        // h^2 and roundoff grows with 1/h, while an error of the Jacobian is the same at every step size)
        double tw = 0.0, tww = 0.0, tws = 0.0;
        for (int k = 0; k < m.ndof; ++k) {
            double bestw = 1e300, bests = 1e300;
            const double scale = std::max(J.col(k).cwiseAbs().maxCoeff(), 1e-3);
            double best = 1e300;
            for (double hr : {1e-5, 1e-6, 1e-7}) {
                const double h = hr * std::max(1.0, std::fabs(y1[k]));
                Vec p1 = y1, pa = ya, pd = yda, q1 = y1, qa = ya, qd = yda;
                p1[k] += h;
                pa[k] += cy * h;
                pd[k] += cyd * h;
                q1[k] -= h;
                qa[k] -= cy * h;
                qd[k] -= cyd * h;
                Vec rp, rm;
                assemble(m, p1, pa, pd, 1.0, cy, cyd, lam, rp, nullptr);
                assemble(m, q1, qa, qd, 1.0, cy, cyd, lam, rm, nullptr);
                const Vec fd = (rp - rm) / (2.0 * h);
                best = std::min(best, (J.col(k) - fd).cwiseAbs().maxCoeff() / scale);
                double ew = 0.0;
                for (int i : wrows) ew = std::max(ew, std::fabs(J(i, k) - fd[i]) / J.row(i).cwiseAbs().maxCoeff());
                bestw = std::min(bestw, ew);
                double es = 0.0;
                for (int i : srows) es = std::max(es, std::fabs(J(i, k) - fd[i]) / J.row(i).cwiseAbs().maxCoeff());
                bests = std::min(bests, es);
            }
            tw = std::max(tw, best);
            if (!wrows.empty()) tww = std::max(tww, bestw);
            if (!srows.empty()) tws = std::max(tws, bests);
        }
        if (st && ph)
            std::printf("     trial %d: %d unknowns, worst relative column error %.2e; wake rows %.2e and stall rows "
                        "%.2e, relative to the largest entry of the row\n", trial, m.ndof, tw, tww, tws);
        else if (st)
            std::printf("     trial %d: %d unknowns, worst relative column error %.2e; stall rows, relative to the "
                        "largest entry of the row, %.2e\n", trial, m.ndof, tw, tws);
        else if (ph)
            std::printf("     trial %d: %d unknowns, worst relative column error %.2e; wake rows, relative to the "
                        "largest entry of the row, %.2e\n", trial, m.ndof, tw, tww);
        else
            std::printf("     trial %d: %d unknowns, worst relative column error %.2e\n", trial, m.ndof, tw);
        worst = std::max(worst, tw);
        worst_w = std::max(worst_w, tww);
        worst_s = std::max(worst_s, tws);
    }
    const char* what = ph ? (us ? "unsteady airloads: Jacobian of the points and wake equations equals central "
                                  "differences"
                                : "Jacobian of the aerodynamic points and wake equations equals central differences")
                          : (us ? "unsteady airloads: Jacobian of the points and momentum equations equals central "
                                  "differences"
                                : "Jacobian of the aerodynamic points and momentum equations equals central "
                                  "differences");
    if (st)
        what = ph ? (us ? "dynamic stall with unsteady airloads: Jacobian of the points, wake and stall equations "
                          "equals central differences"
                        : "dynamic stall: Jacobian of the points, wake and stall equations equals central differences")
                  : (us ? "dynamic stall with unsteady airloads: Jacobian of the points, momentum and stall equations "
                          "equals central differences"
                        : "dynamic stall: Jacobian of the points, momentum and stall equations equals central "
                          "differences");
    const std::string what_lin = std::string("node loads by the shape functions, ") + what;
    const std::string what_sd = std::string("drag of the flow along the span") +
                                (us ? " and slope of the tables: " : ": ") + what;
    check(sd ? what_sd.c_str() : lin ? what_lin.c_str() : what, worst < 1e-6 && worst_w < 1e-6 && worst_s < 1e-6);
}

// ------------------------------------------------------------------------------------------------ P. threads
static void test_threads(const std::vector<AirfoilTable>& fam) {
    std::printf("P. Jacobian assembly on 2, 3 and 8 threads against one thread\n");
    bool all = true;
    for (int v = 0; v < 8; ++v) {
        const bool ph = v & 1, us = (v >> 1) & 1, st = (v >> 2) & 1;
        Model m = build_jac(fam, ph, us, st);
        const Vec y1 = jac_state(m);
        Vec ya = y1, yda = Vec::Zero(m.ndof);
        for (int i = 0; i < m.ndof; ++i) {
            ya[i] += 1e-3 * urand(-1.0, 1.0) * (std::fabs(y1[i]) + 1e-3);
            yda[i] = urand(-1.0, 1.0);
        }
        const double cy = urand(0.5, 1.0), cyd = urand(1.0, 5.0), lam = 0.8;
        Vec r1;
        Triplets t1;
        m.threads = 1;
        assemble(m, y1, ya, yda, 1.0, cy, cyd, lam, r1, &t1);
        bool same = true;
        for (int nt : {2, 3, 8}) {
            Vec r;
            Triplets t;
            m.threads = nt;
            assemble(m, y1, ya, yda, 1.0, cy, cyd, lam, r, &t);
            same = same && r.size() == r1.size() && std::memcmp(r.data(), r1.data(), sizeof(double) * r.size()) == 0 &&
                   t.size() == t1.size();
            for (size_t k = 0; same && k < t.size(); ++k) {
                const double a = t[k].value(), b = t1[k].value();
                same = t[k].row() == t1[k].row() && t[k].col() == t1[k].col() && std::memcmp(&a, &b, sizeof a) == 0;
            }
        }
        std::printf("     %s%s%s: %d unknowns, %zu triplets, %s\n", ph ? "Peters-He wake" : "momentum inflow",
                    us ? ", unsteady airloads" : "", st ? ", dynamic stall" : "", m.ndof, t1.size(),
                    same ? "identical bits" : "DIFFERENT");
        all = all && same;
    }
    check("threads: residuals and triplets identical to one thread", all);

    // four callers at once, each with its own two models, each assembly on three threads (the worker pool runs one
    // loop at a time; the buffers belong to the calling thread)
    struct Case {
        Model m;
        Vec y1, ya, yda, r1;
        Triplets t1;
        double cy, cyd;
    };
    std::vector<Case> cs;
    for (int v = 0; v < 8; ++v) {
        Case c{build_jac(fam, v & 1, (v >> 1) & 1, (v >> 2) & 1), Vec(), Vec(), Vec(), Vec(), Triplets(), 0.0, 0.0};
        c.y1 = jac_state(c.m);
        c.ya = c.y1;
        c.yda = Vec::Zero(c.m.ndof);
        for (int i = 0; i < c.m.ndof; ++i) {
            c.ya[i] += 1e-3 * urand(-1.0, 1.0) * (std::fabs(c.y1[i]) + 1e-3);
            c.yda[i] = urand(-1.0, 1.0);
        }
        c.cy = urand(0.5, 1.0);
        c.cyd = urand(1.0, 5.0);
        c.m.threads = 1;
        assemble(c.m, c.y1, c.ya, c.yda, 1.0, c.cy, c.cyd, 0.8, c.r1, &c.t1);
        cs.push_back(std::move(c));
    }
    std::vector<int> ok(4, 1), runs(4, 0);
    std::vector<std::thread> callers;
    for (int c = 0; c < 4; ++c)
        callers.emplace_back([&cs, &ok, &runs, c] {
            for (int rep = 0; rep < 10; ++rep)
                for (int v = c; v < 8; v += 4) {
                    Case& k = cs[v];
                    Vec r;
                    Triplets t;
                    k.m.threads = 3;
                    assemble(k.m, k.y1, k.ya, k.yda, 1.0, k.cy, k.cyd, 0.8, r, &t);
                    bool same = r.size() == k.r1.size() &&
                                std::memcmp(r.data(), k.r1.data(), sizeof(double) * r.size()) == 0 &&
                                t.size() == k.t1.size();
                    for (size_t j = 0; same && j < t.size(); ++j) {
                        const double a = t[j].value(), b = k.t1[j].value();
                        same = t[j].row() == k.t1[j].row() && t[j].col() == k.t1[j].col() &&
                               std::memcmp(&a, &b, sizeof a) == 0;
                    }
                    ok[c] = ok[c] && same;
                    ++runs[c];
                }
        });
    for (std::thread& t : callers) t.join();
    bool conc = true;
    int nrun = 0;
    for (int c = 0; c < 4; ++c) {
        conc = conc && ok[c];
        nrun += runs[c];
    }
    std::printf("     4 callers at once, %d assemblies on 3 threads each: %s\n", nrun,
                conc ? "identical bits" : "DIFFERENT");
    check("threads: concurrent callers with their own models give the same bits", conc && nrun == 80);

#ifdef RD_HAVE_MXCSR
    // the workers take the floating-point modes of the caller for each loop: with flush-to-zero set by the caller
    // (the rotordyn default) a product below the smallest normal number is zero on every thread, and subnormal again in
    // the next loop after the caller has restored its modes
    {
        const std::thread::id caller = std::this_thread::get_id();
        volatile double a = 1e-300, b = 1e-10;  // product 1e-310
        std::vector<double> flushed(64, -1.0), normal(64, -1.0);
        std::vector<int> on_worker(64, 0);
        {
            const FlushSubnormals fz(true);
            parallel_for(64, 4, [&](int i) {
                std::this_thread::sleep_for(std::chrono::milliseconds(1));  // spread the items over the threads
                flushed[i] = a * b;
                on_worker[i] = std::this_thread::get_id() != caller;
            });
        }
        parallel_for(64, 4, [&](int i) {
            std::this_thread::sleep_for(std::chrono::milliseconds(1));
            normal[i] = a * b;
        });
        int nw = 0;
        bool zero = true, sub = true;
        for (int i = 0; i < 64; ++i) {
            nw += on_worker[i];
            zero = zero && flushed[i] == 0.0;
            sub = sub && normal[i] > 0.0 && normal[i] < std::numeric_limits<double>::min();
        }
        std::printf("     flush-to-zero set by the caller: %d of 64 items on workers, products %s; after it %s\n", nw,
                    zero ? "all zero" : "NOT ALL ZERO", sub ? "subnormal" : "NOT SUBNORMAL");
        check("threads: workers take the flush-to-zero mode of the caller, and the default mode after it",
              nw > 0 && zero && sub);
    }
#endif
}

// ------------------------------------------------------------------------------------------------ 3. rigid propeller
static void test_rigid(const Ref& ref, const std::vector<AirfoilTable>& fam) {
    std::printf("3. rigid propeller, STATIC in the turning frame, against the blade-element / momentum reference\n");
    double wT = 0.0, wst = 0.0, wstart = 0.0;
    for (const RefCase& c : ref.cases) {
        PropSpec sp;
        sp.inflow = c.inflow == "annulus" ? INFLOW_ANNULUS : c.inflow == "uniform" ? INFLOW_UNIFORM : INFLOW_NONE;
        Model m = build_prop(c, fam, sp);
        Vec y = Vec::Zero(m.ndof);
        Newton nw;
        nw.rtol = 1e-12;
        const NewtonResult res = nw.solve_static(m, y, 1.0);
        const RotorOutput o = rotor_output(m, y, 0);
        const double eT = std::fabs(o.T / c.T - 1.0), eQ = std::fabs(o.Q / c.Q - 1.0);
        double evi = 0.0, evt = 0.0, eal = 0.0, ecl = 0.0, vmax = 0.0, tmax = 0.0, eF = 0.0;
        for (const auto& st : c.st) {
            vmax = std::max(vmax, std::fabs(st[5]));
            tmax = std::max(tmax, std::fabs(st[6]));
        }
        for (int b = 0; b < NB; ++b)
            for (int j = 0; j < int(c.st.size()); ++j) {
                const RotorPointOutput& p = o.points[b * c.st.size() + j];
                const auto& st = c.st[j];
                evi = std::max(evi, std::fabs(p.va - st[5]) / std::max(vmax, 1e-30));
                if (tmax > 0.0) evt = std::max(evt, std::fabs(p.vt - st[6]) / tmax);
                eF = std::max(eF, std::fabs(p.F - st[7]));
                eal = std::max(eal, std::fabs(p.alpha - st[8]));
                ecl = std::max(ecl, std::fabs(p.cl - st[9]));
            }
        std::printf("     %-6s %-7s %2d it  T %13.6f (ref %13.6f, %.1e)  Q %12.6f (%.1e)  vi %.1e vt %.1e F %.1e "
                    "alpha %.1e cl %.1e\n",
                    c.name.c_str(), c.inflow.c_str(), res.iters, o.T, c.T, eT, o.Q, eQ, evi, evt, eF, eal, ecl);
        if (!res.converged) wT = 1.0;
        wT = std::max(wT, std::max(eT, eQ));
        Vec y0 = y;  // the inflow alone, from zero, at the velocities of the blades
        clear_inflow(m, y0);
        if (!solve_inflow(m, y0, 1.0)) wstart = 1.0;
        wstart = std::max(wstart, (y0 - y).cwiseAbs().maxCoeff() / y.cwiseAbs().maxCoeff());
        wst = std::max(wst, std::max(std::max(evi, evt), std::max(std::max(eal, ecl), eF)));
    }
    char msg[160];
    std::snprintf(msg, sizeof msg, "thrust and torque equal the reference (largest relative difference %.1e)", wT);
    check(msg, wT < 1e-9);
    std::snprintf(msg, sizeof msg, "station inflow, loss factor, angle of attack and lift equal the reference (%.1e)",
                  wst);
    check(msg, wst < 1e-8);
    std::snprintf(msg, sizeof msg, "the inflow solved alone from zero is that of the static solution (%.1e)", wstart);
    check(msg, wstart < 1e-12);
    // load transfer: blade nodes clamped to a hub node clamped to the ground
    PropSpec sp;
    sp.hub_clamp = true;
    const RefCase c = find_case(ref, "trim", "annulus");
    Model m = build_prop(c, fam, sp);
    Vec y = Vec::Zero(m.ndof);
    Newton nw;
    nw.rtol = 1e-12;
    const NewtonResult res = nw.solve_static(m, y, 1.0);
    const RotorOutput o = rotor_output(m, y, 0);
    const Vec6 R = joint_reaction(m, y, 0);
    const double eF = (R.head<3>() + o.force).norm() / o.force.norm();
    const double eM = (R.tail<3>() + o.moment).norm() / o.moment.norm();
    std::printf("     hub clamped: T %.6f N (%.1e from the fixed blades), reaction + aerodynamic resultant: force "
                "%.1e, moment %.1e (relative)\n", o.T, std::fabs(o.T / c.T - 1.0), eF, eM);
    check("joint reaction of the hub balances the resultant aerodynamic force and moment",
          res.converged && eF < 1e-10 && eM < 1e-10 && std::fabs(o.T / c.T - 1.0) < 1e-12);
}

// ------------------------------------------------------------------------------------------------ 4. flexible blades
static double seconds() {
    using namespace std::chrono;
    return duration<double>(steady_clock::now().time_since_epoch()).count();
}

// steady solution of a propeller in the turning frame
static Vec solve_prop(const Model& m) {
    Vec y = Vec::Zero(m.ndof);
    Newton nw;
    nw.rtol = 1e-12;
    const double t0 = seconds();
    const NewtonResult res = nw.solve_static(m, y, 1.0);
    std::printf("       [steady solve: %d unknowns, %d iterations, %.2f s]\n", m.ndof, res.iters, seconds() - t0);
    if (!res.converged) throw std::runtime_error("steady propeller: no convergence");
    return y;
}

static void test_flexible(const Ref& ref, const std::vector<AirfoilTable>& fam) {
    std::printf("4. flexible blades, STATIC in the turning frame (annulus inflow): elastic change of thrust and "
                "torque\n");
    double worst_mesh = 0.0;
    for (const char* name : {"trim", "hold", "govern"}) {
        const RefCase c = find_case(ref, name, "annulus");
        double dT_prev = 0.0, dT = 0.0, dQ = 0.0;
        for (int nel : {8, 16, 32}) {
            PropSpec sp;
            sp.nel = nel;
            sp.fixed = false;
            sp.flexible = true;
            const Model m = build_prop(c, fam, sp, &ref);
            const Vec y = solve_prop(m);
            const RotorOutput o = rotor_output(m, y, 0);
            dT = o.T / c.T - 1.0;
            dQ = o.Q / c.Q - 1.0;
            // tip deflection of blade 0 (last free node of the blade)
            const Node& tip = m.nodes[nel];
            std::printf("     %-6s %2d elements: T %12.6f N (%+.4e)  Q %12.6f N m (%+.4e)  tip deflection "
                        "(%.2e, %.2e, %.2e) m\n", name, nel, o.T, dT, o.Q, dQ, y[tip.dof], y[tip.dof + 1],
                        y[tip.dof + 2]);
            if (nel == 32) worst_mesh = std::max(worst_mesh, std::fabs(dT - dT_prev) / std::fabs(dT));
            dT_prev = dT;
        }
    }
    char msg[200];
    std::snprintf(msg, sizeof msg, "elastic thrust change converged in the mesh (16 to 32 elements: %.1e of the "
                                   "change)",
                  worst_mesh);
    check(msg, worst_mesh < 0.02);
}

// ------------------------------------------------------------------------------------------------ 5. time domain
struct TimeResult {
    double T = 0.0, Q = 0.0, half = 0.0;
    int steps = 0;
    double iters = 0.0;
};

// inertial propeller started from the steady solution ys of the turning-frame model ms; means over the last nrev
// whole revolutions of nrun
static TimeResult run_time(const RefCase& c, const std::vector<AirfoilTable>& fam, PropSpec sp, const Ref& ref,
                           const Model& ms, const Vec& ys, double deg_per_step, int nrun, int nrev) {
    sp.inertial = true;
    Model m = build_prop(c, fam, sp, &ref);
    Vec y = Vec::Zero(m.ndof), yd = Vec::Zero(m.ndof);
    for (size_t e = 0; e < m.elems.size(); ++e) y.segment<18>(m.elems[e].dof) = ys.segment<18>(ms.elems[e].dof);
    for (size_t n = 0; n < ms.nodes.size(); ++n)
        if (!ms.nodes[n].fixed) y.segment<6>(m.nodes[n].dof) = ys.segment<6>(ms.nodes[n].dof);
    const int ni = m.rotors[0].ninflow();
    y.segment(m.rotors[0].dof, ni) = ys.segment(ms.rotors[0].dof, ni);
    consistent_rates(m, y, 1.0, yd);
    const double om = c.rpm * kPi / 30.0, dt = deg_per_step * kPi / 180.0 / om;
    GenAlpha ga(dt, 0.6);
    if (!ga.start(m, y, yd, 1.0)) throw std::runtime_error("time domain: start failed");
    const int spr = int(std::lround(360.0 / deg_per_step)), nsteps = nrun * spr, n0 = (nrun - nrev) * spr;
    TimeResult r;
    std::vector<double> T;
    long its = 0;
    for (int k = 1; k <= nsteps; ++k) {
        const NewtonResult nr = ga.step(m, y, yd, 1.0);
        if (!nr.converged) throw std::runtime_error("time domain: no convergence");
        its += nr.iters;
        if (k <= n0) continue;
        const RotorOutput o = rotor_output(m, y, 0);
        T.push_back(o.T);
        r.Q += o.Q;
    }
    const int n = int(T.size());
    for (double t : T) r.T += t;
    r.T /= n;
    r.Q /= n;
    double a = 0.0, b = 0.0;
    for (int i = 0; i < n / 2; ++i) a += T[i];
    for (int i = n / 2; i < n; ++i) b += T[i];
    r.half = b / (n - n / 2) - a / (n / 2);
    r.steps = nsteps;
    r.iters = double(its) / nsteps;
    return r;
}

static void test_time(const Ref& ref, const std::vector<AirfoilTable>& fam) {
    std::printf("5. time domain, inertial frame, driven hub, trim point (annulus inflow)\n");
    const RefCase c = find_case(ref, "trim", "annulus");
    char msg[200];
    for (int flex = 0; flex < 2; ++flex) {
        PropSpec sp;
        sp.nel = 4;
        sp.fixed = !flex;
        sp.flexible = flex;
        const Model ms = build_prop(c, fam, sp, &ref);
        const Vec ys = solve_prop(ms);
        const RotorOutput os = rotor_output(ms, ys, 0);
        std::printf("     %s propeller, steady: T %.6f N  Q %.6f N m\n", flex ? "flexible" : "rigid", os.T, os.Q);
        double e[3] = {0.0, 0.0, 0.0}, eq[3] = {0.0, 0.0, 0.0};
        const double dps[3] = {2.0, 4.0, 8.0};
        for (int i = 0; i < 3; ++i) {
            const double t1 = seconds();
            const TimeResult r = run_time(c, fam, sp, ref, ms, ys, dps[i], 1, 1);
            e[i] = r.T / os.T - 1.0;
            eq[i] = r.Q / os.Q - 1.0;
            std::printf("       %g deg/step (%d steps, %.2f it/step, %.1f s): T %.6f (%+.3e)  Q %.6f (%+.3e)  "
                        "half-window change %.1e N\n",
                        dps[i], r.steps, r.iters, seconds() - t1, r.T, e[i], r.Q, eq[i], r.half);
        }
        const double ratio = (e[2] - e[1]) / (e[1] - e[0]), ratio_q = (eq[2] - eq[1]) / (eq[1] - eq[0]);
        const double rich = std::max(std::fabs(e[0] - (e[1] - e[0]) / 3.0), std::fabs(eq[0] - (eq[1] - eq[0]) / 3.0));
        std::printf("       error ratios (8 - 4 deg) / (4 - 2 deg): thrust %.3f, torque %.3f (second order: 4); "
                    "Richardson extrapolation from 2 and 4 deg: %.1e of the steady values\n", ratio, ratio_q, rich);
        std::snprintf(msg, sizeof msg, "%s: thrust and torque converge at second order in the time step",
                      flex ? "flexible" : "rigid");
        check(msg, ratio > 3.5 && ratio < 4.5 && ratio_q > 3.5 && ratio_q < 4.5);
        std::snprintf(msg, sizeof msg, "%s: extrapolated thrust and torque equal the steady values (%.1e)",
                      flex ? "flexible" : "rigid", rich);
        check(msg, rich < 1e-5);
    }
}

// ------------------------------------------------------------------------------------------------ 6. input deck
struct DeckRecorder : deck::Observer {
    Vec y_static;
    std::vector<std::vector<double>> sensors;  // sensor values at the last static load step
    std::vector<std::complex<double>> eig;
    void point(const deck::BuiltModel& b, const deck::Analysis& a, const Vec& y, const Vec& yd, double lam,
               const GenAlpha* ga) override {
        if (a.type != "STATIC") return;
        y_static = y;
        sensors.clear();
        for (const deck::Sensor& s : b.sensors) sensors.push_back(deck::sensor_values(b, s, y, yd, 0.0, lam, ga));
    }
    void modes(const deck::BuiltModel&, const deck::Analysis&, const Modes& md) override { eig = md.s; }
};

static double rel_diff(double a, double b, double floor) { return std::fabs(a - b) / std::max(std::fabs(b), floor); }

static void test_deck(const Ref& ref, const std::vector<AirfoilTable>& fam) {
    std::printf("6. input deck tests/decks/propeller.rdk against the flexible propeller built in code (4 elements)\n");
    const std::vector<deck::Block> blocks = deck::parse_file("tests/decks/propeller.rdk");
    const deck::BuiltModel b = deck::build_model(blocks);
    const Model& md = b.m;
    const RefCase c = find_case(ref, "trim", "annulus");
    PropSpec sp;
    sp.nel = 4;
    sp.fixed = false;
    sp.flexible = true;
    const Model mc = build_prop(c, fam, sp, &ref);
    const bool layout = md.ndof == mc.ndof && md.elems.size() == mc.elems.size() &&
        md.nodes.size() == mc.nodes.size() &&
                        md.rotors.size() == 1 && md.rotors[0].points.size() == mc.rotors[0].points.size() &&
                        md.rotors[0].dof == mc.rotors[0].dof;
    std::printf("     deck: %d unknowns, %zu elements, %zu aerodynamic points; code: %d unknowns\n", md.ndof,
                md.elems.size(), md.rotors.empty() ? size_t(0) : md.rotors[0].points.size(), mc.ndof);
    check("deck and code models have the same unknowns", layout);
    if (!layout) return;
    // residuals and Jacobians at perturbed states about the steady solution
    const Vec ys = solve_prop(mc);
    double wr = 0.0, wj = 0.0;
    for (int trial = 0; trial < 3; ++trial) {
        Vec y = ys, yd(mc.ndof);
        for (int i = 0; i < mc.ndof; ++i) {
            y[i] += 1e-3 * urand(-1.0, 1.0) * std::max(1.0, std::fabs(ys[i]));
            yd[i] = urand(-1.0, 1.0);
        }
        Vec r_deck, r_code;
        Triplets t_deck, t_code;
        assemble(md, y, y, yd, 1.0, 0.8, 3.0, 1.0, r_deck, &t_deck);
        assemble(mc, y, y, yd, 1.0, 0.8, 3.0, 1.0, r_code, &t_code);
        Eigen::SparseMatrix<double> J_deck(mc.ndof, mc.ndof), J_code(mc.ndof, mc.ndof);
        J_deck.setFromTriplets(t_deck.begin(), t_deck.end());
        J_code.setFromTriplets(t_code.begin(), t_code.end());
        const Eigen::SparseMatrix<double> dJ = J_deck - J_code;
        wr = std::max(wr, (r_deck - r_code).lpNorm<Eigen::Infinity>() / r_code.lpNorm<Eigen::Infinity>());
        wj = std::max(wj, Eigen::Map<const Vec>(dJ.valuePtr(), dJ.nonZeros()).lpNorm<Eigen::Infinity>() /
                              Eigen::Map<const Vec>(J_code.valuePtr(), J_code.nonZeros()).lpNorm<Eigen::Infinity>());
    }
    char msg[200];
    std::snprintf(msg, sizeof msg, "residuals and Jacobians equal at perturbed states (%.1e, %.1e of the largest "
                                   "entry)",
                  wr, wj);
    check(msg, wr < 1e-12 && wj < 1e-12);
    // analyses of the deck, run by the deck driver
    DeckRecorder rec;
    deck::RunOptions opt;
    opt.verbose = false;
    deck::run_blocks(blocks, "propeller.rdk", opt, &rec);
    // sensors of the deck solution against the same sensors at the code solution (components near zero compared with
    // 1e-6 of the largest component of their sensor)
    double ws = 0.0;
    std::string ws_at;
    for (size_t k = 0; k < b.sensors.size(); ++k) {
        const std::vector<double> v = deck::sensor_values(b, b.sensors[k], ys, Vec::Zero(mc.ndof), 0.0, 1.0, nullptr);
        const std::vector<std::string> cols = deck::sensor_columns(b.sensors[k]);
        double scale = 0.0;
        for (double x : v) scale = std::max(scale, std::fabs(x));
        for (size_t i = 0; i < v.size(); ++i) {
            const double e = rel_diff(rec.sensors[k][i], v[i], 1e-6 * scale);
            if (e > ws) {
                ws = e;
                ws_at = cols[i];
            }
        }
    }
    const RotorOutput o = rotor_output(mc, ys, 0);
    const std::vector<double>& sr = rec.sensors[0];
    const double ref_rotor[10] = {o.T, o.Q, o.P, o.vi, o.force[0], o.force[1], o.force[2],
                                  o.moment[0], o.moment[1], o.moment[2]};
    double wo = 0.0;
    for (int i = 0; i < 10; ++i) wo = std::max(wo, rel_diff(sr[i], ref_rotor[i], 1e-6 * o.T));
    for (int k = 0; k < 2; ++k) {
        const RotorPointOutput& q = o.points[k == 0 ? 11 : 2 * 24 + 23];
        const double vq[11] = {q.r, q.alpha, q.mach, q.cl, q.cd, q.cm, q.va, q.vt, q.F, q.dT, q.dQ};
        for (int i = 0; i < 11; ++i) wo = std::max(wo, rel_diff(rec.sensors[1 + k][i], vq[i], 1e-6));
    }
    std::printf("     deck STATIC: T %.9f N  Q %.9f N m  tip displacement %.4e %.4e %.4e m\n", sr[0], sr[1],
                rec.sensors[3][0], rec.sensors[3][1], rec.sensors[3][2]);
    std::snprintf(msg, sizeof msg, "steady sensors of the deck equal those of the code solution (%.1e, %s)", ws,
                  ws_at.c_str());
    check(msg, ws < 1e-9);
    std::snprintf(msg, sizeof msg, "rotor and station sensors equal the rotor output of the code model (%.1e)", wo);
    check(msg, wo < 1e-8);
    // eigenvalues of the MODES analysis against the code model linearized about its steady state
    const Modes mo = modes(mc, ys, Vec::Zero(mc.ndof), 1.0);
    double we = 0.0;
    for (const std::complex<double>& s : rec.eig) {
        double best = 1e300;
        for (const std::complex<double>& z : mo.s) best = std::min(best, std::abs(s - z));
        we = std::max(we, best / std::abs(s));
    }
    std::printf("     lowest eigenvalues of the deck (rotating frame, annulus inflow):\n");
    for (const std::complex<double>& z : rec.eig)
        if (z.imag() >= 0.0)
            std::printf("       s = %11.4f %+11.4fi  f = %8.3f Hz  damping ratio %.4f\n", z.real(), z.imag(),
                        z.imag() / (2.0 * kPi), -z.real() / std::abs(z));
    std::snprintf(msg, sizeof msg, "%zu eigenvalues of the deck equal those of the code model (%.1e)", rec.eig.size(),
                  we);
    check(msg, !rec.eig.empty() && we < 1e-8);
}

// ------------------------------------------------------------------------------------------------ Peters-He wake
struct PhSteady {
    int N = 0, nt = 0;
    double T = 0.0, Q = 0.0;
    std::vector<double> a;
    std::vector<std::array<double, 4>> st;  // r lam alpha cl of the stations of blade 0
};
struct PhRef {
    double rpm = 0.0, theta = 0.0, step = 0.0;
    std::vector<PhSteady> steady;
    int trN = 0, trnt = 0;
    std::vector<double> trt, trT, afinal;
    std::vector<std::vector<double>> tra;
};

static PhRef read_ph_ref(const std::string& path) {
    std::ifstream f(path);
    if (!f) throw std::runtime_error("cannot open " + path);
    PhRef R;
    std::string line, key;
    auto values = [](const std::string& l, int n) {
        std::istringstream ls(l);
        std::string k;
        ls >> k;
        std::vector<double> v(n);
        for (double& x : v) ls >> x;
        return v;
    };
    while (std::getline(f, line)) {
        std::istringstream is(line);
        if (!(is >> key)) continue;
        if (key == "#") {
            std::string w;
            while (is >> w) {
                if (w == "rpm") is >> R.rpm;
                if (w == "theta75") is >> R.theta;
                if (w == "step") is >> R.step;
            }
        } else if (key == "steady") {
            PhSteady s;
            int nst = 0;
            is >> s.N >> s.nt >> nst;
            std::getline(f, line);
            const std::vector<double> tq = values(line, 2);
            s.T = tq[0];
            s.Q = tq[1];
            std::getline(f, line);
            s.a = values(line, s.nt);
            for (int i = 0; i < nst; ++i) {
                std::getline(f, line);
                const std::vector<double> v = values(line, 4);
                s.st.push_back({v[0], v[1], v[2], v[3]});
            }
            R.steady.push_back(s);
        } else if (key == "transient") {
            int nout = 0;
            is >> R.trN >> R.trnt >> nout;
            for (int i = 0; i < nout; ++i) {
                std::getline(f, line);
                const std::vector<double> v = values(line, 2 + R.trnt);
                R.trt.push_back(v[0]);
                R.trT.push_back(v[1]);
                R.tra.emplace_back(v.begin() + 2, v.end());
            }
            std::getline(f, line);
            R.afinal = values(line, R.trnt);
        }
    }
    if (R.steady.empty() || R.tra.empty()) throw std::runtime_error("incomplete " + path);
    return R;
}

// values of the published formulas for the cosine states up to the harmonic 12, written by ref_peters_he_wake.py
struct WakeRef {
    struct Radius {
        double x;
        std::vector<double> value, magnitude;  // radial functions and the sums of the magnitudes of their terms
    };
    struct Sums {
        std::string matrix;  // gamma, cos or sin
        double X;            // tan(chi / 2) of the skew angle chi
        int power;           // sum over the columns k = 1, 2, .. with the weights k^power
        std::vector<double> row;
    };
    std::vector<int> m, n;
    std::vector<double> mass;
    std::vector<Radius> radii;
    std::vector<Sums> sums;
};
static WakeRef read_wake_ref(const std::string& path) {
    std::ifstream f(path);
    if (!f) throw std::runtime_error("cannot open " + path);
    WakeRef R;
    std::string line, key;
    while (std::getline(f, line)) {
        std::istringstream is(line);
        if (!(is >> key) || key[0] == '#') continue;
        if (key == "state") {
            int m = 0, n = 0;
            double M = 0.0;
            is >> m >> n >> M;
            R.m.push_back(m);
            R.n.push_back(n);
            R.mass.push_back(M);
        } else if (key == "phi") {
            WakeRef::Radius r;
            is >> r.x;
            for (double v = 0.0, g = 0.0; is >> v >> g;) {
                r.value.push_back(v);
                r.magnitude.push_back(g);
            }
            R.radii.push_back(r);
        } else {
            WakeRef::Sums s{key, 0.0, 0, {}};
            if (key != "gamma") is >> s.X;
            is >> s.power;
            for (double v = 0.0; is >> v;) s.row.push_back(v);
            R.sums.push_back(s);
        }
    }
    if (R.m.size() != 49 || R.radii.empty() || R.sums.empty()) throw std::runtime_error("incomplete " + path);
    return R;
}

// rotation Q(beta) of the states: the cosine and sine states of harmonic m turned by m beta
static Eigen::MatrixXd ph_rotation(const PetersHeWake& w, double beta) {
    Eigen::MatrixXd Q = Eigen::MatrixXd::Identity(w.ntot, w.ntot);
    for (int k = w.off; k < w.ncos; ++k) {
        const int ks = w.ncos + k - w.off;
        const double c = std::cos(w.m[k] * beta), s = std::sin(w.m[k] * beta);
        Q(k, k) = c;
        Q(k, ks) = -s;
        Q(ks, k) = s;
        Q(ks, ks) = c;
    }
    return Q;
}
static Eigen::MatrixXd ph_L(const PetersHeWake& w, double zx, double zy) {
    std::vector<double> L(w.ntot * w.ntot);
    peters_he_L(w, zx, zy, L.data());
    Eigen::MatrixXd out(w.ntot, w.ntot);
    for (int i = 0; i < w.ntot; ++i)
        for (int k = 0; k < w.ntot; ++k) out(i, k) = L[i * w.ntot + k];
    return out;
}

// ------------------------------------------------------------------------------------------------ 7. wake set-up
static void test_ph_setup(const WakeRef& ref) {
    std::printf("7. Peters-He wake: states, coefficients and influence matrices\n");
    const int counts[13] = {1, 3, 6, 10, 15, 21, 28, 36, 45, 55, 66, 78, 91};
    bool cnt = true;
    double em = 0.0, ephi = 0.0, eg = 0.0, eL = 0.0, esub = 0.0, erot = 0.0, ebas = 0.0;
    typedef Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> RowMat;
    PetersHeWake full;
    peters_he_init(full, 12);
    // rows of Gamma and of the influence matrices (wake skewed toward psi = 0) against the sums of the reference
    cnt = cnt && full.ncos == 49 && full.nsin == 42;
    for (const WakeRef::Sums& s : ref.sums) {
        const int nc = full.ncos, o = s.matrix == "sin" ? nc : 0, size = int(s.row.size());
        Eigen::MatrixXd M = s.matrix == "gamma" ? Eigen::MatrixXd(Eigen::Map<const RowMat>(full.gamma.data(), nc, nc))
                                                : ph_L(full, s.X, 0.0);
        double e = 0.0, scale = 0.0;
        for (int i = 0; i < size; ++i) {
            double sum = 0.0;
            for (int k = 0; k < size; ++k) sum += M(o + i, o + k) * std::pow(k + 1.0, s.power);
            e = std::max(e, std::fabs(sum - s.row[i]));
            scale = std::max(scale, std::fabs(s.row[i]));
        }
        cnt = cnt && size == (s.matrix == "sin" ? full.nsin : nc);
        double& worst = s.matrix == "gamma" ? eg : eL;
        worst = std::max(worst, e / scale);
        if (s.matrix != "gamma")  // no coupling between cosine and sine states
            worst = std::max({worst, M.topRightCorner(nc, full.nsin).cwiseAbs().maxCoeff(),
                              M.bottomLeftCorner(full.nsin, nc).cwiseAbs().maxCoeff()});
    }
    for (int N = 0; N <= 12; ++N) {
        PetersHeWake w;
        peters_he_init(w, N);
        std::vector<int> at;  // the cosine states of N among those of N = 12: n <= N + 1, in the same order
        for (int i = 0; i < int(ref.m.size()); ++i)
            if (ref.n[i] <= N + 1) at.push_back(i);
        const int nc = int(at.size()), off = N / 2 + 1;
        cnt = cnt && w.ntot == counts[N] && w.ncos == nc && w.nsin == nc - off && w.off == off;
        if (w.ncos != nc) continue;
        for (int i = 0; i < nc; ++i) {
            cnt = cnt && w.m[i] == ref.m[at[i]] && w.n[i] == ref.n[at[i]];
            em = std::max(em, std::fabs(w.mass[i] / ref.mass[at[i]] - 1.0));
        }
        // radial functions: the basis at psi = 0 (cosine states), relative to the magnitudes of the terms
        for (const WakeRef::Radius& r : ref.radii) {
            std::vector<double> h(w.ntot);
            peters_he_basis(w, r.x, 0.0, h.data());
            for (int k = 0; k < nc; ++k)
                ephi = std::max(ephi, std::fabs(h[k] - r.value[at[k]]) / std::max(r.magnitude[at[k]], 1e-300));
        }
        // the influence matrices of N are parts of those of N = 12 (the sine states of N: the states with m > 0)
        std::vector<int> of(at);
        for (int i = off; i < nc; ++i) of.push_back(full.ncos + at[i] - full.off);
        for (double X : {0.0, 0.5}) {
            const Eigen::MatrixXd L = ph_L(w, X, 0.3 * X), F = ph_L(full, X, 0.3 * X);
            for (int i = 0; i < w.ntot; ++i)
                for (int k = 0; k < w.ntot; ++k) esub = std::max(esub, std::fabs(L(i, k) - F(of[i], of[k])));
        }
        // wake skewed toward the azimuth beta: L(X e^(i beta)) = Q(beta) L(X) Q(beta)^T, and the basis turns with the
        // states: Q(beta)^T h(psi) = h(psi - beta)
        for (int trial = 0; trial < 3; ++trial) {
            const double X = urand(0.0, 0.95), beta = urand(-kPi, kPi);
            const Eigen::MatrixXd Lw = ph_L(w, X, 0.0), Lf = ph_L(w, X * std::cos(beta), X * std::sin(beta));
            const Eigen::MatrixXd Q = ph_rotation(w, beta);
            erot = std::max(erot, (Lf - Q * Lw * Q.transpose()).cwiseAbs().maxCoeff() / Lw.cwiseAbs().maxCoeff());
            const double x = urand(0.2, 1.0), psi = urand(-kPi, kPi);
            Eigen::VectorXd h1(w.ntot), h2(w.ntot);
            peters_he_basis(w, x, psi, h1.data());
            peters_he_basis(w, x, psi - beta, h2.data());
            ebas = std::max(ebas, (Q.transpose() * h1 - h2).cwiseAbs().maxCoeff() / h2.cwiseAbs().maxCoeff());
        }
    }
    std::printf("     against the published formulas: mass %.1e, radial functions %.1e (of the magnitudes of the "
                "terms), Gamma %.1e, influence matrices %.1e\n", em, ephi, eg, eL);
    std::printf("     influence matrices of N < 12 as parts of that of N = 12: %.1e\n", esub);
    std::printf("     wake skewed toward an azimuth: L(X e^(i beta)) - Q L(X) Q^T %.1e, turned basis %.1e\n", erot,
                ebas);
    check("number of states 1, 3, 6, .., 91 for N = 0 to 12, in the order of the reference", cnt);
    check("mass, radial functions, Gamma and influence matrices equal the published formulas (to roundoff)",
          em < 1e-14 && ephi < 1e-14 && eg < 1e-14 && eL < 1e-14 && esub == 0.0);
    check("influence matrix of a wake skewed toward any azimuth equals the turned matrix (to roundoff)",
          erot < 1e-13 && ebas < 1e-13);
}

// ------------------------------------------------------------------------------------------------ 9. invariance
// the residual with the azimuth reference turned by gamma about each rotor axis, at the states turned by -gamma,
// equals the residual of the original reference (the wake rows turned by gamma)
static void test_ph_invariance(const std::vector<AirfoilTable>& fam) {
    std::printf("9. Peters-He wake: azimuth reference turned about the rotor axis\n");
    double worst = 0.0;
    for (int trial = 0; trial < 3; ++trial) {
        const Model m1 = build_jac(fam, true);
        Model m2 = m1;
        const Vec y1 = jac_state(m1);
        Vec yd1(m1.ndof);
        for (int i = 0; i < m1.ndof; ++i) yd1[i] = urand(-1.0, 1.0);
        Vec y2 = y1, yd2 = yd1;
        std::vector<Eigen::MatrixXd> Qs;
        for (size_t k = 0; k < m1.rotors.size(); ++k) {
            const Rotor& r1 = m1.rotors[k];
            const Eigen::Vector3d a = node_rotation(m1, y1, r1.hub) * r1.a0;
            const Eigen::Vector3d ex = (r1.e_ref - r1.e_ref.dot(a) * a).normalized(), ey = r1.sense * a.cross(ex);
            const double g = urand(-kPi, kPi);
            m2.rotors[k].e_ref = std::cos(g) * ex + std::sin(g) * ey;
            const Eigen::MatrixXd Q = ph_rotation(r1.wake, g);
            const int nt = r1.wake.ntot;
            y2.segment(r1.dof, nt) = Q.transpose() * y1.segment(r1.dof, nt);
            yd2.segment(r1.dof, nt) = Q.transpose() * yd1.segment(r1.dof, nt);
            Qs.push_back(Q);
        }
        Vec r1v, r2v;
        assemble(m1, y1, y1, yd1, 1.0, 1.0, 1.0, 0.9, r1v, nullptr);
        assemble(m2, y2, y2, yd2, 1.0, 1.0, 1.0, 0.9, r2v, nullptr);
        for (size_t k = 0; k < m1.rotors.size(); ++k) {
            const Rotor& r = m1.rotors[k];
            r2v.segment(r.dof, r.wake.ntot) = Qs[k] * r2v.segment(r.dof, r.wake.ntot).eval();
        }
        const double e = (r1v - r2v).cwiseAbs().maxCoeff() / r1v.cwiseAbs().maxCoeff();
        std::printf("     trial %d: largest difference of the residuals %.1e (relative to the largest entry)\n", trial,
                    e);
        worst = std::max(worst, e);
    }
    check("residuals do not depend on the azimuth reference (states and wake rows turned with it)", worst < 1e-12);
}

// ------------------------------------------------------------------------------------------------ A. steady
static void test_ph_steady(const Ref& ref, const PhRef& ph, const std::vector<AirfoilTable>& fam) {
    std::printf("A. rigid propeller with the Peters-He wake, STATIC in the turning frame, against ref_peters_he.py\n");
    const RefCase c = find_case(ref, "trim", "none");
    double wT = 0.0, wa = 0.0, wst = 0.0, eid = 1.0;
    for (const PhSteady& s : ph.steady) {
        PropSpec sp;
        sp.inflow = INFLOW_PETERS_HE;
        sp.ph_order = s.N;
        const Model m = build_prop(c, fam, sp);
        Vec y = Vec::Zero(m.ndof);
        Newton nw;
        nw.rtol = 1e-12;
        const NewtonResult res = nw.solve_static(m, y, 1.0);
        const RotorOutput o = rotor_output(m, y, 0);
        const Rotor& rt = m.rotors[0];
        double amax = 0.0, ea = 0.0, el = 0.0, eal = 0.0, ecl = 0.0, lmax = 0.0;
        for (int k = 0; k < s.nt; ++k) amax = std::max(amax, std::fabs(s.a[k]));
        for (int k = 0; k < s.nt; ++k) ea = std::max(ea, std::fabs(y[rt.dof + k] - s.a[k]) / amax);
        for (const auto& st : s.st) lmax = std::max(lmax, std::fabs(st[1]));
        for (int b = 0; b < NB; ++b)
            for (int j = 0; j < int(s.st.size()); ++j) {
                const RotorPointOutput& p = o.points[b * s.st.size() + j];
                el = std::max(el, std::fabs(p.va - s.st[j][1]) / lmax);
                eal = std::max(eal, std::fabs(p.alpha - s.st[j][2]));
                ecl = std::max(ecl, std::fabs(p.cl - s.st[j][3]));
            }
        const double eT = std::fabs(o.T / s.T - 1.0), eQ = std::fabs(o.Q / s.Q - 1.0);
        std::printf("     N = %d (%2d states) %2d it: T %12.6f N (%.1e)  Q %12.6f N m (%.1e)  states %.1e  station "
                    "inflow %.1e alpha %.1e cl %.1e\n", s.N, s.nt, res.iters, o.T, eT, o.Q, eQ, ea, el, eal, ecl);
        if (!res.converged) wT = 1.0;
        wT = std::max(wT, std::max(eT, eQ));
        wa = std::max(wa, std::max(ea, el));
        wst = std::max(wst, std::max(eal, ecl));
        if (s.N == 0) {
            // uniform state: v (V + v) = (9/8) T / (2 rho pi R^2), v = 3^(1/2) a_0
            const double v = std::sqrt(3.0) * y[rt.dof], lhs = v * (V_FLIGHT + v);
            const double rhs = 9.0 / 8.0 * o.T / (2.0 * RHO * kPi * R_TIP * R_TIP);
            eid = std::fabs(lhs / rhs - 1.0);
            std::printf("     N = 0: v (V + v) = %.9f m^2/s^2, (9/8) T / (2 rho A) = %.9f (%.1e); momentum theory "
                        "without the factor 9/8 gives %.4f m/s for v = %.4f m/s\n", lhs, rhs, eid,
                        -0.5 * V_FLIGHT + std::sqrt(0.25 * V_FLIGHT * V_FLIGHT + rhs * 8.0 / 9.0), v);
        }
    }
    char msg[200];
    std::snprintf(msg, sizeof msg, "thrust and torque equal the reference for N = 0, 2, 4, 6 (%.1e)", wT);
    check(msg, wT < 1e-9);
    std::snprintf(msg, sizeof msg, "wake states and station inflow equal the reference (%.1e of the largest)", wa);
    check(msg, wa < 1e-9);
    std::snprintf(msg, sizeof msg, "station angle of attack and lift equal the reference (%.1e)", wst);
    check(msg, wst < 1e-9);
    std::snprintf(msg, sizeof msg, "N = 0: v (V + v) = (9/8) T / (2 rho A) (%.1e)", eid);
    check(msg, eid < 1e-12);
}

// ------------------------------------------------------------------------------------------------ B. inertial frame
// the steady solution of the turning frame, in which the reference direction of the states turns with the
// propeller, is a periodic solution of the inertial frame with the states turned by Q(Omega t)
static void test_ph_inertial(const Ref& ref, const std::vector<AirfoilTable>& fam) {
    std::printf("B. Peters-He wake (N = 4): the steady solution of the turning frame in the inertial frame, one "
                "revolution\n");
    const RefCase c = find_case(ref, "trim", "none");
    PropSpec sp;
    sp.inflow = INFLOW_PETERS_HE;
    sp.ph_order = 4;
    const Model ms = build_prop(c, fam, sp);
    const Vec ys = solve_prop(ms);
    const RotorOutput os = rotor_output(ms, ys, 0);
    const Rotor& rs = ms.rotors[0];
    const int nt = rs.wake.ntot;
    const Eigen::VectorXd as = ys.segment(rs.dof, nt);
    const double om = c.rpm * kPi / 30.0;
    double eT[2], ea[2];
    const double dps[2] = {2.0, 1.0};
    for (int i = 0; i < 2; ++i) {
        PropSpec si = sp;
        si.inertial = true;
        Model m = build_prop(c, fam, si);
        Vec y = Vec::Zero(m.ndof), yd = Vec::Zero(m.ndof);
        for (size_t e = 0; e < m.elems.size(); ++e) y.segment<18>(m.elems[e].dof) = ys.segment<18>(ms.elems[e].dof);
        y.segment(m.rotors[0].dof, nt) = as;
        consistent_rates(m, y, 1.0, yd);
        const double dt = dps[i] * kPi / 180.0 / om;
        GenAlpha ga(dt, 0.6);
        if (!ga.start(m, y, yd, 1.0)) throw std::runtime_error("inertial frame: start failed");
        const int spr = int(std::lround(360.0 / dps[i]));
        eT[i] = ea[i] = 0.0;
        for (int k = 1; k <= spr; ++k) {
            if (!ga.step(m, y, yd, 1.0).converged) throw std::runtime_error("inertial frame: no convergence");
            const RotorOutput o = rotor_output(m, y, 0);
            const Eigen::VectorXd ae = ph_rotation(rs.wake, om * k * dt) * as;
            eT[i] = std::max(eT[i], std::fabs(o.T / os.T - 1.0));
            ea[i] = std::max(ea[i], (y.segment(m.rotors[0].dof, nt) - ae).cwiseAbs().maxCoeff() /
                                        as.cwiseAbs().maxCoeff());
        }
        std::printf("     %g deg/step: thrust within %.1e of the steady value, states within %.1e of the turned steady "
                    "states\n", dps[i], eT[i], ea[i]);
    }
    std::printf("     error ratios 2 deg / 1 deg: thrust %.2f, states %.2f\n", eT[0] / eT[1], ea[0] / ea[1]);
    check("inertial frame: the turned steady states are a periodic solution (errors of second order in the time step)",
          ea[0] / ea[1] > 3.5 && ea[0] / ea[1] < 4.5 && ea[1] < 1e-3 && eT[1] < 1e-4);
}

// ------------------------------------------------------------------------------------------------ C. step
static void test_ph_step(const Ref& ref, const PhRef& ph, const std::vector<AirfoilTable>& fam) {
    std::printf("C. Peters-He wake (N = %d): collective step of %.0f deg in the turning frame, one revolution, against "
                "the Runge-Kutta solution of ref_peters_he.py\n", ph.trN, ph.step * 180.0 / kPi);
    const RefCase c = find_case(ref, "trim", "none");
    PropSpec sp;
    sp.inflow = INFLOW_PETERS_HE;
    sp.ph_order = ph.trN;
    const double om = c.rpm * kPi / 30.0;
    double eT[2], ea[2], e0 = 0.0;
    const double dps[2] = {2.0, 1.0};
    double amax = 0.0;
    for (const auto& a : ph.tra)
        for (double v : a) amax = std::max(amax, std::fabs(v));
    for (int i = 0; i < 2; ++i) {
        Model m = build_prop(c, fam, sp);
        Vec y = solve_prop(m), yd = Vec::Zero(m.ndof);
        for (AeroPoint& p : m.rotors[0].points) p.twist += ph.step;
        consistent_rates(m, y, 1.0, yd);
        const int dof = m.rotors[0].dof, nt = m.rotors[0].ninflow();
        e0 = std::max(e0, std::fabs(rotor_output(m, y, 0).T / ph.trT[0] - 1.0));
        const double dt = dps[i] * kPi / 180.0 / om;
        GenAlpha ga(dt, 0.6);
        if (!ga.start(m, y, yd, 1.0)) throw std::runtime_error("step: start failed");
        const int every = int(std::lround(10.0 / dps[i]));
        eT[i] = ea[i] = 0.0;
        for (int k = 1; k <= 36 * every; ++k) {
            if (!ga.step(m, y, yd, 1.0).converged) throw std::runtime_error("step: no convergence");
            if (k % every) continue;
            const int j = k / every;
            eT[i] = std::max(eT[i], std::fabs(rotor_output(m, y, 0).T / ph.trT[j] - 1.0));
            for (int q = 0; q < nt; ++q) ea[i] = std::max(ea[i], std::fabs(y[dof + q] - ph.tra[j][q]) / amax);
        }
        std::printf("     %g deg/step: thrust within %.1e, states within %.1e of the reference every 10 deg\n", dps[i],
                    eT[i], ea[i]);
    }
    std::printf("     thrust at t = 0 (new pitch, steady wake of the old pitch) %.1e; error ratios 2 deg / 1 deg: "
                "thrust %.2f, states %.2f\n", e0, eT[0] / eT[1], ea[0] / ea[1]);
    check("collective step: thrust and states converge at second order to the reference",
          e0 < 1e-9 && ea[0] / ea[1] > 3.5 && ea[0] / ea[1] < 4.5 && eT[0] / eT[1] > 3.5 && eT[0] / eT[1] < 4.5);
}

// ------------------------------------------------------------------------------------------------ D. deck keywords
// tests/decks/propeller.rdk with the inflow line replaced, against the code model; rejected inputs
static void test_ph_deck(const Ref& ref, const std::vector<AirfoilTable>& fam) {
    std::printf("D. input deck with the Peters-He wake (propeller.rdk, @INFLOW {PETERS_HE}) against the code model\n");
    std::ifstream f("tests/decks/propeller.rdk");
    if (!f) throw std::runtime_error("cannot open tests/decks/propeller.rdk");
    std::stringstream ss;
    ss << f.rdbuf();
    const std::string text = ss.str(), line = "@INFLOW {ANNULUS} @TIP_LOSS {YES} @SWIRL {YES}";
    const size_t at = text.find(line);
    if (at == std::string::npos) throw std::runtime_error("propeller.rdk: inflow line not found");
    auto variant = [&](const std::string& s) {
        std::string t = text;
        t.replace(at, line.size(), s);
        return t;
    };
    const std::string ph = variant("@INFLOW {PETERS_HE} @NUMBER_OF_MODES {4} @AZIMUTH_REFERENCE {0.2, 0.3, 1}");
    const deck::BuiltModel b = deck::build_model(deck::parse_text(ph, "tests/decks/propeller_ph.rdk", "tests/decks"));
    const RefCase c = find_case(ref, "trim", "annulus");
    PropSpec sp;
    sp.nel = 4;
    sp.fixed = false;
    sp.flexible = true;
    sp.inflow = INFLOW_PETERS_HE;
    sp.ph_order = 4;
    sp.e_ref = Eigen::Vector3d(0.2, 0.3, 1.0);
    const Model mc = build_prop(c, fam, sp, &ref);
    const Model& md = b.m;
    const bool layout = md.ndof == mc.ndof && md.rotors.size() == 1 && md.rotors[0].dof == mc.rotors[0].dof &&
                        md.rotors[0].ninflow() == 15 && (md.rotors[0].e_ref - mc.rotors[0].e_ref).norm() < 1e-15;
    double wr = 1.0, wj = 1.0;
    if (layout) {
        const Vec ys = solve_prop(mc);
        wr = wj = 0.0;
        for (int trial = 0; trial < 2; ++trial) {
            Vec y = ys, yd(mc.ndof);
            for (int i = 0; i < mc.ndof; ++i) {
                y[i] += 1e-3 * urand(-1.0, 1.0) * std::max(1.0, std::fabs(ys[i]));
                yd[i] = urand(-1.0, 1.0);
            }
            Vec r_deck, r_code;
            Triplets t_deck, t_code;
            assemble(md, y, y, yd, 1.0, 0.8, 3.0, 1.0, r_deck, &t_deck);
            assemble(mc, y, y, yd, 1.0, 0.8, 3.0, 1.0, r_code, &t_code);
            Eigen::SparseMatrix<double> J_deck(mc.ndof, mc.ndof), J_code(mc.ndof, mc.ndof);
            J_deck.setFromTriplets(t_deck.begin(), t_deck.end());
            J_code.setFromTriplets(t_code.begin(), t_code.end());
            const Eigen::SparseMatrix<double> dJ = J_deck - J_code;
            wr = std::max(wr, (r_deck - r_code).lpNorm<Eigen::Infinity>() / r_code.lpNorm<Eigen::Infinity>());
            wj = std::max(wj, Eigen::Map<const Vec>(dJ.valuePtr(), dJ.nonZeros()).lpNorm<Eigen::Infinity>() /
                                  Eigen::Map<const Vec>(J_code.valuePtr(),
                                                        J_code.nonZeros()).lpNorm<Eigen::Infinity>());
        }
    }
    std::printf("     deck: %d unknowns, %d wake states; residuals and Jacobians at perturbed states equal to %.1e, "
                "%.1e of the largest entry\n",
                md.ndof, md.rotors.empty() ? 0 : md.rotors[0].ninflow(), wr, wj);
    check("deck with @INFLOW {PETERS_HE}, @NUMBER_OF_MODES and @AZIMUTH_REFERENCE equals the code model",
          layout && wr < 1e-12 && wj < 1e-12);
    // rejected inputs
    const char* bad[4] = {"@INFLOW {PETERS_HE}", "@INFLOW {PETERS_HE} @NUMBER_OF_MODES {13}",
                          "@INFLOW {ANNULUS} @NUMBER_OF_MODES {4}",
                          "@INFLOW {PETERS_HE} @NUMBER_OF_MODES {2} @AZIMUTH_REFERENCE {-2, 0, 0}"};
    int nrej = 0;
    for (const char* s : bad) {
        try {
            deck::build_model(deck::parse_text(variant(s), "tests/decks/propeller_bad.rdk", "tests/decks"));
            std::printf("     accepted: %s\n", s);
        } catch (const std::exception& e) {
            ++nrej;
            std::printf("     rejected: %s -> %s\n", s, e.what());
        }
    }
    check("no or out-of-range number of modes, modes without the wake, reference along the axis rejected",
          nrej == 4);
}

// ------------------------------------------------------------------------------------------------ E. unsteady airloads
// flat plate: cl = 2 pi alpha between -20 and 20 deg (zero at +-180 deg), cd = cm = 0, two equal Mach columns
static AirfoilTable flat_plate() {
    AirfoilTable A;
    A.name = "flat plate";
    const double c20 = 2.0 * kPi * 20.0 * kPi / 180.0;
    const double cl[4] = {0.0, -c20, c20, 0.0};
    for (int k = 0; k < 3; ++k) {
        A.mach[k] = {0.0, 1.0};
        A.alpha[k] = {-180.0, -20.0, 20.0, 180.0};
        A.c[k].assign(8, 0.0);
    }
    for (int i = 0; i < 4; ++i) A.c[0][2 * i] = A.c[0][2 * i + 1] = cl[i];
    return A;
}

static Eigen::Matrix3d rot_x(double t) {
    Eigen::Matrix3d R;
    R << 1.0, 0.0, 0.0, 0.0, std::cos(t), -std::sin(t), 0.0, std::sin(t), std::cos(t);
    return R;
}

// typical section of ref_typical_section.py
struct TsRef {
    double b = 0.0, rho = 0.0, m = 0.0, e = 0.0, xa = 0.0, ra2 = 0.0, wh = 0.0, wa = 0.0, UF = 0.0, Ut = 0.0,
           hd0 = 0.0;
    std::vector<double> U;
    std::vector<std::array<std::complex<double>, 4>> s;
    std::vector<std::array<double, 3>> resp;  // t, h, alpha
    double I() const { return m * ra2 * b * b; }
    double kh() const { return m * wh * wh; }
    double ka() const { return I() * wa * wa; }
};

static TsRef read_ts_ref(const std::string& path) {
    std::ifstream f(path);
    if (!f) throw std::runtime_error("cannot open " + path);
    TsRef t;
    std::string key;
    while (f >> key) {
        if (key[0] == '#') {
            std::getline(f, key);
        } else if (key == "params") {
            f >> t.b >> t.rho >> t.m >> t.e >> t.xa >> t.ra2 >> t.wh >> t.wa;
        } else if (key == "eigen") {
            int n = 0;
            f >> n;
            for (int i = 0; i < n; ++i) {
                double U = 0.0;
                std::array<std::complex<double>, 4> s;
                f >> U;
                for (auto& z : s) {
                    double re = 0.0, im = 0.0;
                    f >> re >> im;
                    z = std::complex<double>(re, im);
                }
                t.U.push_back(U);
                t.s.push_back(s);
            }
        } else if (key == "flutter") {
            f >> t.UF;
        } else if (key == "response") {
            int n = 0;
            f >> t.Ut >> t.hd0 >> n;
            t.resp.resize(n);
            for (auto& r : t.resp) f >> r[0] >> r[1] >> r[2];
        } else {
            throw std::runtime_error(path + ": unknown entry " + key);
        }
        if (!f && !f.eof()) throw std::runtime_error(path + ": read error after " + key);
    }
    if (t.U.empty() || t.resp.empty() || !(t.UF > 0.0)) throw std::runtime_error(path + ": incomplete");
    return t;
}

// the typical section as a model: a beam element of unit span along x (b2 = y toward the leading edge, b3 = z) on the
// elastic axis, mass center x_alpha b aft of it, the plunge and pitch springs split over its two nodes and stiff
// springs in the other directions; one aerodynamic point at the element center with the quarter chord b (e + 1/2)
// ahead of the elastic axis, the flat plate, the air velocity -U along y and unsteady airloads (lift-curve slope 2 pi)
static Model build_section(const TsRef& t, double U) {
    Model m;
    const int n1 = m.add_node(Eigen::Vector3d(-0.5, 0.0, 0.0)), n2 = m.add_node(Eigen::Vector3d(0.5, 0.0, 0.0));
    Section s;
    s.K = Section::diagonal(1e13, 1e13, 1e13, 1e11, 1e11, 1e11, 1.0, 1.0, 1.0).K;
    const double xc = t.xa * t.b;
    s.Mass = rigid_mass_matrix(t.m, Eigen::Vector3d(0.0, -xc, 0.0),
                               Eigen::Vector3d(t.I() - t.m * xc * xc, 1e-3, 1e-3).asDiagonal());
    m.add_beam(n1, n2, 1, Eigen::Vector3d::UnitY(), s);
    Mat6 K = Mat6::Zero();
    K.diagonal() << 1e9, 1e9, 0.5 * t.kh(), 0.5 * t.ka(), 1e7, 1e7;
    m.add_spring(-1, n1, K, Mat6::Zero());
    m.add_spring(-1, n2, K, Mat6::Zero());
    Rotor rt;
    rt.a0 = Eigen::Vector3d::UnitZ();
    rt.c0 = Eigen::Vector3d(-1.0, 0.0, 0.0);
    rt.NB = rt.npb = 1;
    rt.R = 2.0;
    rt.rho = t.rho;
    rt.v_air = Eigen::Vector3d(0.0, -U, 0.0);
    rt.inflow = INFLOW_NONE;
    rt.unsteady = true;
    rt.tables = {flat_plate()};
    AeroPoint p;
    p.elem = 0;
    p.weight = 1.0;
    p.chord = 2.0 * t.b;
    p.ac = t.b * (t.e + 0.5);
    p.table = 0;
    rt.points.push_back(p);
    m.add_rotor(rt);
    m.number();
    return m;
}

// normal speed of the air relative to the mid-chord of point p without induced velocity, w = (v_air - v_mid).b3, and
// the pitch rate W1 = Omega.b1, written from the kinematics of the header comment of aero.hpp: element unknowns z,
// element rotation R (a-frame axes), collective pitch
static double mid_normal_speed(const Rotor& rt, const AeroPoint& p, const GebElement& e, const Eigen::Matrix3d& R,
                               const double* z, double pitch, double& W1) {
    Vec6 FM, PH;
    for (int i = 0; i < 6; ++i) {
        FM[i] = z[6 + i];
        PH[i] = z[12 + i];
    }
    const Vec6 st = e.S * FM, ve = e.Minv * PH;
    const double s = 0.5 * p.xi * e.dL;
    const Eigen::Matrix3d Rs = rotmat(Eigen::Vector3d(s * st.tail<3>())) * rot_x(p.twist + pitch);
    const Eigen::Vector3d rmid =
        s * (Eigen::Vector3d::UnitX() + st.head<3>()) + (p.ac - 0.25 * p.chord) * Rs.col(1);
    const Eigen::Vector3d vmid = R * (ve.head<3>() + ve.tail<3>().cross(rmid));
    W1 = ve.tail<3>().dot(Rs.col(0));
    return (rt.v_air - vmid).dot(R * Rs.col(2));
}

static void test_unsteady_point(const TsRef& ts, const std::vector<AirfoilTable>& fam) {
    std::printf("E. unsteady airloads at a point\n");
    // (1) rates along a trajectory: R(t) = R(0) exp(t Omega_rel), P and H linear in t, everything else held
    double ew = 0.0, ex = 0.0, wmax = 0.0, xmax = 0.0;
    int npts = 0;
    for (int trial = 0; trial < 3; ++trial) {
        const Model m = build_jac(fam, false, true);
        const Vec y = jac_state(m);
        Vec yd(m.ndof);
        for (int i = 0; i < m.ndof; ++i) yd[i] = urand(-1.0, 1.0);
        for (const Rotor& rt : m.rotors) {
            double zh[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
            if (rt.hub >= 0 && !m.nodes[rt.hub].fixed)
                for (int i = 0; i < 6; ++i) zh[i] = y[m.nodes[rt.hub].dof + i];
            const Eigen::Matrix3d Ch = rt.hub >= 0 ? m.nodes[rt.hub].Cref : Eigen::Matrix3d::Identity().eval();
            const Eigen::Vector3d xh = rt.hub >= 0 ? m.nodes[rt.hub].x0 : Eigen::Vector3d::Zero().eval();
            const double zp = rt.pitch_dof >= 0 ? y[rt.pitch_dof] : 0.0;
            const double pitch = rotor_pitch(rt, zp);
            for (const AeroPoint& p : rt.points) {
                const GebElement& e = m.elems[p.elem];
                double z[18], zde[18], zi[2] = {1.0, 0.5};
                for (int i = 0; i < 18; ++i) {
                    z[i] = y[e.dof + i];
                    zde[i] = yd[e.dof + i];
                }
                AeroEval<double> o;
                aero_eval<double>(rt, p, e, Ch, xh, z, zi, zh, &zp, o, nullptr, zde, m.wa.data());
                const Eigen::Matrix3d R0 = rotmat(Eigen::Vector3d(z[3], z[4], z[5])) * e.Cref * e.R0;
                Vec6 PH;
                for (int i = 0; i < 6; ++i) PH[i] = z[12 + i];
                const Eigen::Vector3d Orel = (e.Minv * PH).tail<3>() - R0.transpose() * m.wa;
                double best_w = 1e300, best_x = 1e300;
                for (double h : {1e-5, 1e-6}) {
                    double w[2], W1[2];
                    for (int k = 0; k < 2; ++k) {
                        const double t = k == 0 ? h : -h;
                        double zt[18];
                        for (int i = 0; i < 18; ++i) zt[i] = z[i] + (i >= 12 ? t * zde[i] : 0.0);
                        w[k] = mid_normal_speed(rt, p, e, R0 * rotmat(Eigen::Vector3d(t * Orel)), zt, pitch, W1[k]);
                    }
                    best_w = std::min(best_w, std::fabs((w[0] - w[1]) / (2.0 * h) - o.wdot));
                    best_x = std::min(best_x, std::fabs((W1[0] - W1[1]) / (2.0 * h) - o.X1));
                }
                ew = std::max(ew, best_w);
                ex = std::max(ex, best_x);
                wmax = std::max(wmax, std::fabs(o.wdot));
                xmax = std::max(xmax, std::fabs(o.X1));
                ++npts;
            }
        }
    }
    std::printf("     %d points: rate of the mid-chord normal speed (largest %.3e m/s^2) and pitch acceleration "
                "(largest %.3e rad/s^2) against central differences: differences %.1e, %.1e\n",
                npts, wmax, xmax, ew, ex);
    check("unsteady airloads: normal acceleration and pitch acceleration equal the rates along a trajectory",
          ew < 1e-7 * wmax && ex < 1e-7 * xmax);

    // (2) flat plate at small plunge and pitch against Theodorsen with C(k) = 1
    const double U = 10.0;
    const Model ms = build_section(ts, U);
    const Rotor& rt = ms.rotors[0];
    auto plate = [&](double eps, double& eL, double& eM, double& L0, double& M0, double& eS, double& S0,
                     double& S2) {
        const double z = 0.01 * eps, al = eps, zv = 0.5 * eps, av = 20.0 * eps, za = 30.0 * eps, aa = 900.0 * eps;
        GebElement e = ms.elems[0];
        e.Cref = rot_x(al);  // R0 = I: the section frame is rot_x(alpha)
        const Eigen::Matrix3d R = e.Cref;
        const Eigen::Vector3d Vb = R.transpose() * Eigen::Vector3d(0.0, 0.0, zv), Ob(av, 0.0, 0.0);
        Vec6 VW, VWd;
        VW << Vb, Ob;
        VWd << R.transpose() * Eigen::Vector3d(0.0, 0.0, za) - Ob.cross(Vb), Eigen::Vector3d(aa, 0.0, 0.0);
        const Mat6 Ms = e.Minv.inverse();
        const Vec6 PH = Ms * VW, PHd = Ms * VWd;
        double ze[18] = {}, zde[18] = {}, zi[2] = {}, zh[6] = {}, zp = 0.0;
        ze[2] = z;
        for (int i = 0; i < 6; ++i) {
            ze[12 + i] = PH[i];
            zde[12 + i] = PHd[i];
        }
        AeroEval<double> o;
        aero_eval<double>(rt, rt.points[0], e, Eigen::Matrix3d::Identity(), Eigen::Vector3d::Zero(), ze, zi, zh, &zp,
                          o, nullptr, zde, ms.wa.data());
        // Theodorsen, h positive down, moment about the elastic axis positive nose up
        const double b = ts.b, a = ts.e, rho = ts.rho, h1 = -zv, h2 = -za;
        const double w = h1 + U * al + b * (0.5 - a) * av;
        L0 = kPi * rho * b * b * (h2 + U * av - b * a * aa) + 2.0 * kPi * rho * U * b * w;
        M0 = kPi * rho * b * b * (b * a * h2 - U * b * (0.5 - a) * av - b * b * (0.125 + a * a) * aa) +
             2.0 * kPi * rho * U * b * b * (a + 0.5) * w;
        eL = o.f.z() - L0;
        eM = o.m.x() - M0;
        // chordwise force toward the leading edge: the leading-edge suction of thin-airfoil theory (Garrick's
        // propulsive force with C = 1), pi rho b (2 w - b alpha')^2 / 2; S2 = (pi / 2) rho b^3 alpha'^2 is the
        // part of it that the force along the air velocity gives
        S0 = 0.5 * kPi * rho * b * (2.0 * w - b * av) * (2.0 * w - b * av);
        S2 = 0.5 * kPi * rho * b * b * b * av * av;
        eS = o.f.dot(R.col(1)) - S0;
    };
    double eL1, eM1, L1, M1, eL2, eM2, L2, M2, eS1, S1, T1, eS2, S2, T2;
    plate(1e-3, eL1, eM1, L1, M1, eS1, S1, T1);
    plate(5e-4, eL2, eM2, L2, M2, eS2, S2, T2);
    std::printf("     flat plate, U = %g m/s: lift %.6e N/m, moment %.6e N m/m at amplitude 1e-3; differences from "
                "Theodorsen with C = 1: %.2e, %.2e (relative), ratios at half the amplitude %.3f, %.3f (third "
                "order: 8)\n",
                U, L1, M1, std::fabs(eL1 / L1), std::fabs(eM1 / M1), eL1 / eL2, eM1 / eM2);
    check("unsteady airloads of a flat plate equal Theodorsen's loads with C = 1 (difference of third order)",
          std::fabs(eL1 / L1) < 1e-5 && std::fabs(eM1 / M1) < 1e-5 && std::fabs(eL1 / eL2 - 8.0) < 0.2 &&
              std::fabs(eM1 / eM2 - 8.0) < 0.2);
    std::printf("     chordwise force %.6e N/m at amplitude 1e-3; difference from the leading-edge suction of "
                "thin-airfoil theory (the force along the air velocity gives %.3f of it): %.2e (relative), ratio "
                "at half the amplitude %.3f (fourth order: 16)\n",
                S1, T1 / S1, std::fabs(eS1 / S1), eS1 / eS2);
    check("chordwise force of a flat plate with unsteady airloads equals the leading-edge suction of thin-airfoil "
          "theory (difference of fourth order)",
          S1 > 0.0 && std::fabs(eS1 / S1) < 1e-5 && std::fabs(eS1 / eS2 - 16.0) < 0.4);

    // (2b) section with a parabolic camber line of height h c (cl = 2 pi (alpha + 2 h), cm = -pi h, no drag) at a
    // steady pitch rate in still air. Thin-airfoil theory gives the chordwise force 2 pi rho b w_mid (w_mid + 2 h U)
    // toward the leading edge (suction 2 pi rho b w_mid^2 and the pressure on the camber slope), and the loads do
    // no work on the section.
    auto camber = [&](double eps, double& F0, double& eF, double& power, double& Mw, double& part) {
        const double h = 0.8 * eps, b = ts.b, w0 = 1.5 * eps * U, W1 = 2.0 * eps * U / b;
        Rotor rc = rt;
        rc.v_air.setZero();
        AirfoilTable A = flat_plate();
        A.name = "parabolic camber";
        for (int i = 1; i < 3; ++i)
            for (int j = 0; j < 2; ++j) A.c[0][2 * i + j] += 4.0 * kPi * h;
        A.c[2].assign(8, -kPi * h);
        rc.tables = {A};
        const GebElement& e = ms.elems[0];  // R = I: b2 = y toward the leading edge, b3 = z
        const Eigen::Vector3d Vb(0.0, U, -w0), Ob(W1, 0.0, 0.0);
        Vec6 VW;
        VW << Vb, Ob;
        const Vec6 PH = e.Minv.inverse() * VW;
        double ze[18] = {}, zde[18] = {}, zi[2] = {}, zh[6] = {}, zp = 0.0;
        for (int i = 0; i < 6; ++i) ze[12 + i] = PH[i];
        AeroEval<double> o;
        aero_eval<double>(rc, rc.points[0], e, Eigen::Matrix3d::Identity(), Eigen::Vector3d::Zero(), ze, zi, zh, &zp,
                          o, nullptr, zde, ms.wa.data());
        const double wm = w0 - W1 * b * ts.e;  // normal air speed at the mid-chord, b e ahead of the elastic axis
        F0 = 2.0 * kPi * ts.rho * b * wm * (wm + 2.0 * h * U);
        eF = o.f.y() - F0;
        power = o.f.dot(Vb) + o.m.dot(Ob);
        // moments of the circulation about the quarter chord and the part of the chordwise force that their
        // work gives
        const double Mc = -kPi * h * 2.0 * ts.rho * U * U * b * b - 0.5 * kPi * ts.rho * b * b * b * U * W1;
        Mw = std::fabs(Mc * W1);
        part = -Mc * W1 / U / F0;
    };
    double F1, eF1, P1, Mw1, part1, F2, eF2, P2, Mw2, part2;
    camber(1e-3, F1, eF1, P1, Mw1, part1);
    camber(5e-4, F2, eF2, P2, Mw2, part2);
    std::printf("     parabolic camber at a steady pitch rate, U = %g m/s: chordwise force %.6e N/m at amplitude "
                "1e-3 (the force along the air velocity gives %.3f of it); difference from thin-airfoil theory "
                "%.2e (relative), ratio at half the amplitude %.3f (fourth order: 16); work of the loads per "
                "unit time %.1e of that of the moment\n",
                U, F1, part1, std::fabs(eF1 / F1), eF1 / eF2,
                std::max(std::fabs(P1 / Mw1), std::fabs(P2 / Mw2)));
    check("chordwise force of a section with parabolic camber at a steady pitch rate equals that of thin-airfoil "
          "theory (difference of fourth order)",
          F1 > 0.0 && std::fabs(eF1 / F1) < 1e-5 && std::fabs(eF1 / eF2 - 16.0) < 0.4);
    check("unsteady airloads without drag do no work on a section at a steady pitch rate",
          std::fabs(P1) < 1e-10 * Mw1 && std::fabs(P2) < 1e-10 * Mw2);

    // (3) rigid blade turning about z in axial flow
    Model mb;
    const int b1 = mb.add_node(Eigen::Vector3d(0.3, 0.0, 0.0)), b2 = mb.add_node(Eigen::Vector3d(1.0, 0.0, 0.0));
    Section sb;
    sb.Mass = rigid_mass_matrix(2.0, Eigen::Vector3d(0.0, 0.005, 0.001),
                                Eigen::Vector3d(0.002, 0.001, 0.001).asDiagonal());
    mb.add_beam(b1, b2, 1, Eigen::Vector3d::UnitY(), sb);
    Rotor rb;
    rb.a0 = Eigen::Vector3d::UnitZ();
    rb.NB = rb.npb = 1;
    rb.R = 1.0;
    rb.v_air = Eigen::Vector3d(0.0, 0.0, -20.0);
    rb.tables = {family_table(fam, TCS, 12.0)};
    AeroPoint pb;
    pb.elem = 0;
    pb.xi = 0.3;
    pb.weight = 0.2;
    pb.chord = 0.1;
    pb.twist = 0.2;
    pb.ac = 0.02;
    pb.table = 0;
    rb.points.push_back(pb);
    mb.add_rotor(rb);
    mb.number();
    const GebElement& eb = mb.elems[0];
    const double Om = 100.0;
    Vec6 VW;
    VW << Eigen::Vector3d(0.0, Om * eb.rc.x(), 0.0), Eigen::Vector3d(0.0, 0.0, Om);
    const Vec6 PHb = eb.Minv.inverse() * VW;
    double zb[18] = {}, zdb[18] = {}, zi[2] = {}, zh[6] = {}, zp = 0.0;
    for (int i = 0; i < 6; ++i) zb[12 + i] = PHb[i];
    AeroEval<double> os, ou;
    Rotor rq = mb.rotors[0];
    aero_eval<double>(rq, rq.points[0], eb, Eigen::Matrix3d::Identity(), Eigen::Vector3d::Zero(), zb, zi, zh, &zp, ou,
                      nullptr, zdb, mb.wa.data());
    rq.unsteady = false;
    aero_eval<double>(rq, rq.points[0], eb, Eigen::Matrix3d::Identity(), Eigen::Vector3d::Zero(), zb, zi, zh, &zp, os);
    const double df = (ou.f - os.f).norm() / os.f.norm(), dm = (ou.m - os.m).norm() / os.m.norm();
    std::printf("     rigid blade at %g rad/s in axial flow: noncirculatory lift %.1e N/m, moment %.1e N m/m; loads "
                "against the steady model %.1e, %.1e (relative)\n", Om, ou.Lnc, ou.Mnc, df, dm);
    check("steady rotation about an axis normal to the span: no noncirculatory loads, loads of the steady model",
          ou.Lnc == 0.0 && ou.Mnc == 0.0 && df < 1e-14 && dm < 1e-14);
}

// ------------------------------------------------------------------------------------------------ G. typical section
// the four eigenvalues of smallest magnitude (the stiff springs and the beam give the others)
static std::vector<std::complex<double>> section_eigs(const TsRef& t, double U) {
    const Model m = build_section(t, U);
    const Vec y = Vec::Zero(m.ndof);
    const Modes md = modes(m, y, y, 1.0);
    std::vector<std::complex<double>> s = md.s;
    std::sort(s.begin(), s.end(), [](const std::complex<double>& a, const std::complex<double>& b) {
        return std::abs(a) < std::abs(b);
    });
    s.resize(4);
    return s;
}

static void test_section_modes(const TsRef& t) {
    std::printf("G. typical section with unsteady airloads: MODES against Theodorsen with C = 1 "
                "(ref_typical_section.py)\n");
    double worst = 0.0;
    for (size_t i = 0; i < t.U.size(); ++i) {
        const std::vector<std::complex<double>> s = section_eigs(t, t.U[i]);
        double e = 0.0;
        for (const std::complex<double>& r : t.s[i]) {
            double best = 1e300;
            for (const std::complex<double>& z : s) best = std::min(best, std::abs(z - r) / std::abs(r));
            e = std::max(e, best);
        }
        std::printf("     U %4.1f m/s: %9.4f%+9.4fi  %9.4f%+9.4fi 1/s; largest relative difference %.1e\n", t.U[i],
                    t.s[i][1].real(), t.s[i][1].imag(), t.s[i][3].real(), t.s[i][3].imag(), e);
        worst = std::max(worst, e);
    }
    // flutter speed: largest real part zero, bisection
    auto growth = [&](double U) {
        double g = -1e300;
        for (const std::complex<double>& z : section_eigs(t, U)) g = std::max(g, z.real());
        return g;
    };
    double lo = 0.5 * t.UF, hi = 1.5 * t.UF;
    for (int it = 0; it < 60 && hi - lo > 1e-12 * hi; ++it) (growth(0.5 * (lo + hi)) < 0.0 ? lo : hi) = 0.5 * (lo + hi);
    const double UF = 0.5 * (lo + hi);
    std::printf("     flutter speed %.9f m/s (reference %.9f m/s, relative difference %.1e)\n", UF, t.UF,
                std::fabs(UF / t.UF - 1.0));
    check("typical section: eigenvalues equal those of Theodorsen's loads with C = 1", worst < 1e-8);
    check("typical section: flutter speed equals the reference", std::fabs(UF / t.UF - 1.0) < 1e-8);
}

// ------------------------------------------------------------------------------------------------ H. time domain
static void test_section_time(const TsRef& t) {
    std::printf("H. typical section in the time domain at %.4f m/s (0.8 of the flutter speed), initial plunge rate\n",
                t.Ut);
    const double dts[3] = {1e-3, 5e-4, 2.5e-4};
    std::vector<std::vector<std::array<double, 2>>> res(3);
    double hmax = 0.0, amax = 0.0;
    for (const auto& r : t.resp) {
        hmax = std::max(hmax, std::fabs(r[1]));
        amax = std::max(amax, std::fabs(r[2]));
    }
    double err[3][2] = {};
    for (int k = 0; k < 3; ++k) {
        Model m = build_section(t, t.Ut);
        Vec y = Vec::Zero(m.ndof), yd = Vec::Zero(m.ndof);
        const GebElement& e = m.elems[0];
        Vec6 VW;
        VW << 0.0, 0.0, -t.hd0, 0.0, 0.0, 0.0;
        y.segment<6>(e.dof + 12) = e.Minv.inverse() * VW;
        const double rres = consistent_rates(m, y, 1.0, yd);
        GenAlpha ga(dts[k], 1.0);
        int n = 0;
        for (const auto& r : t.resp) {
            const int nk = int(std::lround(r[0] / dts[k]));
            for (; n < nk; ++n)
                if (!ga.step(m, y, yd, 1.0).converged) throw std::runtime_error("typical section: no convergence");
            const Eigen::Matrix3d& C = m.elems[0].Cref;
            const double h = -y[e.dof + 2], al = std::atan2(C(2, 1), C(1, 1));
            res[k].push_back({h, al});
            err[k][0] = std::max(err[k][0], std::fabs(h - r[1]) / hmax);
            err[k][1] = std::max(err[k][1], std::fabs(al - r[2]) / amax);
        }
        std::printf("     %.2e s per step (start rate residual %.1e): largest differences from the exact solution over "
                    "0.5 s, plunge %.2e, pitch %.2e (of the largest values %.3e m, %.3e rad)\n",
                    dts[k], rres, err[k][0], err[k][1], hmax, amax);
    }
    // Richardson extrapolation from the two smallest steps
    double rich = 0.0;
    for (size_t i = 0; i < t.resp.size(); ++i) {
        const double h = res[2][i][0] + (res[2][i][0] - res[1][i][0]) / 3.0;
        const double a = res[2][i][1] + (res[2][i][1] - res[1][i][1]) / 3.0;
        rich = std::max(rich, std::max(std::fabs(h - t.resp[i][1]) / hmax, std::fabs(a - t.resp[i][2]) / amax));
    }
    const double q0 = err[0][0] / err[1][0], q1 = err[1][0] / err[2][0], qa = err[1][1] / err[2][1];
    std::printf("     error ratios of a step to half of it: plunge %.3f, %.3f, pitch %.3f (second order: 4); "
                "Richardson extrapolation %.1e\n", q0, q1, qa, rich);
    check("typical section: time response converges at second order to the exact solution",
          q1 > 3.6 && q1 < 4.4 && qa > 3.6 && qa < 4.4 && rich < 2e-4);
}

// ------------------------------------------------------------------------------------------------ I. input deck
static void test_unsteady_deck() {
    std::printf("I. input deck with unsteady airloads (propeller.rdk, @UNSTEADY_AIRLOADS, @LIFT_CURVE_SLOPE)\n");
    std::ifstream f("tests/decks/propeller.rdk");
    if (!f) throw std::runtime_error("cannot open tests/decks/propeller.rdk");
    std::stringstream ss;
    ss << f.rdbuf();
    const std::string text = ss.str(), line = "@INFLOW {ANNULUS} @TIP_LOSS {YES} @SWIRL {YES}";
    const size_t at = text.find(line);
    if (at == std::string::npos) throw std::runtime_error("propeller.rdk: inflow line not found");
    auto variant = [&](const std::string& s) {
        std::string t = text;
        t.replace(at, line.size(), line + " " + s);
        return t;
    };
    const deck::BuiltModel bu =
        deck::build_model(deck::parse_text(variant("@UNSTEADY_AIRLOADS {YES} @LIFT_CURVE_SLOPE {5.8}"),
                                           "tests/decks/propeller_us.rdk", "tests/decks"));
    const deck::BuiltModel b2 = deck::build_model(deck::parse_text(variant("@UNSTEADY_AIRLOADS {YES}"),
                                                                   "tests/decks/propeller_us2.rdk", "tests/decks"));
    deck::BuiltModel bs = deck::build_model(deck::parse_text(text, "tests/decks/propeller.rdk", "tests/decks"));
    const bool flags = bu.m.rotors.size() == 1 && bu.m.rotors[0].unsteady && bu.m.rotors[0].lift_slope == 5.8 &&
                       b2.m.rotors[0].unsteady && b2.m.rotors[0].lift_slope == 2.0 * kPi &&
                       !bs.m.rotors[0].unsteady && bu.m.ndof == bs.m.ndof;
    double wr = 1.0, wj = 1.0, du = 0.0;
    if (flags) {
        Model mc = bs.m;
        mc.rotors[0].unsteady = true;
        mc.rotors[0].lift_slope = 5.8;
        Vec y(mc.ndof), yd(mc.ndof);
        for (int i = 0; i < mc.ndof; ++i) {
            y[i] = 1e-3 * urand(-1.0, 1.0);
            yd[i] = urand(-1.0, 1.0);
        }
        Vec r_deck, r_code, r_steady;
        Triplets t_deck, t_code;
        assemble(bu.m, y, y, yd, 1.0, 0.8, 3.0, 1.0, r_deck, &t_deck);
        assemble(mc, y, y, yd, 1.0, 0.8, 3.0, 1.0, r_code, &t_code);
        assemble(bs.m, y, y, yd, 1.0, 0.8, 3.0, 1.0, r_steady, nullptr);
        Eigen::SparseMatrix<double> J_deck(mc.ndof, mc.ndof), J_code(mc.ndof, mc.ndof);
        J_deck.setFromTriplets(t_deck.begin(), t_deck.end());
        J_code.setFromTriplets(t_code.begin(), t_code.end());
        const Eigen::SparseMatrix<double> dJ = J_deck - J_code;
        wr = (r_deck - r_code).lpNorm<Eigen::Infinity>();
        wj = Eigen::Map<const Vec>(dJ.valuePtr(), dJ.nonZeros()).lpNorm<Eigen::Infinity>();
        du = (r_deck - r_steady).lpNorm<Eigen::Infinity>() / r_steady.lpNorm<Eigen::Infinity>();
    }
    std::printf("     deck against the code model with the same flags: residuals %.1e, Jacobians %.1e; residuals "
                "against the steady model differ by %.1e of the largest entry\n", wr, wj, du);
    check("deck with @UNSTEADY_AIRLOADS and @LIFT_CURVE_SLOPE equals the code model (default slope 2 pi)",
          flags && wr == 0.0 && wj == 0.0 && du > 1e-8);
    const char* bad[3] = {"@LIFT_CURVE_SLOPE {5.8}", "@UNSTEADY_AIRLOADS {YES} @LIFT_CURVE_SLOPE {0}",
                          "@UNSTEADY_AIRLOADS {MAYBE}"};
    int nrej = 0;
    for (const char* s : bad) {
        try {
            deck::build_model(deck::parse_text(variant(s), "tests/decks/propeller_bad.rdk", "tests/decks"));
            std::printf("     accepted: %s\n", s);
        } catch (const std::exception& e) {
            ++nrej;
            std::printf("     rejected: %s -> %s\n", s, e.what());
        }
    }
    check("lift-curve slope without unsteady airloads, zero slope and a bad flag rejected", nrej == 3);
}

// ------------------------------------------------------------------------------------------------ J-O. dynamic stall
// section with a stall near 13 deg at Mach 0 and 11 deg at Mach 0.6: attached coefficients blended into flat-plate
// coefficients (sigmoid of |alpha| - alpha_s over 1 deg), at 1 deg from -30 to 30 deg and 10 deg outside
static AirfoilTable stall_table() {
    AirfoilTable A;
    A.name = "stall test section";
    std::vector<double> ad;
    for (int x = -180; x < -30; x += 10) ad.push_back(x);
    for (int x = -30; x <= 30; ++x) ad.push_back(x);
    for (int x = 40; x <= 180; x += 10) ad.push_back(x);
    const int na = int(ad.size());
    for (int k = 0; k < 3; ++k) {
        A.mach[k] = {0.0, 0.6};
        A.alpha[k] = ad;
        A.c[k].assign(2 * na, 0.0);
    }
    for (int j = 0; j < 2; ++j) {
        const double a0 = j == 0 ? 6.0 : 7.0, as = j == 0 ? 14.0 : 12.0;
        for (int i = 0; i < na; ++i) {
            const double r = ad[i] * kPi / 180.0, s = std::sin(r), f = 1.0 / (1.0 + std::exp(std::fabs(ad[i]) - as));
            A.c[0][2 * i + j] = f * (0.15 + a0 * s) + (1.0 - f) * 1.1 * std::sin(2.0 * r);
            A.c[1][2 * i + j] = f * (0.008 + 0.4 * s * s) + (1.0 - f) * (0.02 + 1.8 * s * s);
            A.c[2][2 * i + j] = f * (-0.02 - 0.05 * s) + (1.0 - f) * (-0.02 - 0.4 * s);
        }
    }
    return A;
}

// pitching section: a stiff beam element of unit span along x (b2 = y toward the leading edge) on a revolute joint
// about x at its left node driven by angle(t), one aerodynamic point at the element center on the pitch axis (twist
// mean, the chord, the stall table) and the air velocity -U along y, so that alpha = mean + angle(t) and W = U for the
// rigid section. The air density is so small that the loads do not deform the section; the stall states do not depend
// on it.
static Model build_pitching(int stall, double U, double chord, double mean, std::function<double(double)> angle) {
    Model m;
    const int n1 = m.add_node(Eigen::Vector3d(-0.5, 0.0, 0.0)), n2 = m.add_node(Eigen::Vector3d(0.5, 0.0, 0.0));
    Section s;
    s.K = Section::diagonal(1e13, 1e13, 1e13, 1e11, 1e11, 1e11, 1.0, 1.0, 1.0).K;
    s.Mass = rigid_mass_matrix(1.0, Eigen::Vector3d::Zero(), Eigen::Vector3d(2e-3, 1e-3, 1e-3).asDiagonal());
    m.add_beam(n1, n2, 1, Eigen::Vector3d::UnitY(), s);
    m.add_joint(JOINT_REVOLUTE, -1, n1, Eigen::Vector3d::UnitX(), angle);
    Rotor rt;
    rt.a0 = Eigen::Vector3d::UnitZ();
    rt.c0 = Eigen::Vector3d(-1.0, 0.0, 0.0);
    rt.NB = rt.npb = 1;
    rt.R = 2.0;
    rt.rho = 1e-6;
    rt.a_sound = 340.0;
    rt.v_air = Eigen::Vector3d(0.0, -U, 0.0);
    rt.inflow = INFLOW_NONE;
    rt.stall = stall;
    rt.tables = {stall_table()};
    AeroPoint p;
    p.elem = 0;
    p.weight = 1.0;
    p.chord = chord;
    p.twist = mean;
    p.table = 0;
    rt.points.push_back(p);
    m.add_rotor(rt);
    m.number();
    return m;
}

static double deg(double x) { return x * kPi / 180.0; }

static void test_stall_steady() {
    std::printf("J. dynamic stall: attached-flow fits and steady states\n");
    // tables sampled at 0.01 deg from -10 to 10 deg from p0 + p1 sin(alpha) (lift, moment) and p0 + p1 sin(alpha) +
    // p2 sin^2(alpha) (drag) at two Mach numbers
    const double P[3][3][2] = {{{0.12, -0.05}, {5.9, 7.1}, {0.0, 0.0}},
                               {{0.009, 0.012}, {-0.002, 0.004}, {0.35, 0.6}},
                               {{-0.021, -0.03}, {-0.04, 0.02}, {0.0, 0.0}}};
    AirfoilTable A;
    std::vector<double> ad;
    for (int i = -1000; i <= 1000; ++i) ad.push_back(0.01 * i);
    for (int k = 0; k < 3; ++k) {
        A.mach[k] = {0.1, 0.5};
        A.alpha[k] = ad;
        A.c[k].resize(2 * ad.size());
        for (size_t i = 0; i < ad.size(); ++i)
            for (int j = 0; j < 2; ++j) {
                const double s = std::sin(deg(ad[i]));
                A.c[k][2 * i + j] = P[k][0][j] + P[k][1][j] * s + P[k][2][j] * s * s;
            }
    }
    StallFit F;
    stall_fit(A, deg(-8.0), deg(8.0), F);
    double wf = 0.0;
    for (int k = 0; k < 3; ++k)
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 2; ++j) wf = std::max(wf, std::fabs(F.p[k][i][j] - P[k][i][j]));
    std::printf("     largest difference of the fit coefficients from those of the sampled functions %.1e\n", wf);
    check("fits of tables sampled from p0 + p1 sin(alpha) (+ p2 sin^2(alpha)) return their coefficients", wf < 1e-6);
    // steady states at fixed angles of attack
    const double angles[5] = {-20.0, 4.0, 13.0, 18.0, 35.0};
    double wo = 0.0, ws = 0.0, wr = 0.0;
    bool conv = true;
    for (int model : {int(STALL_ONERA), int(STALL_SNEL)})
        for (double a0 : angles) {
            Model m = build_pitching(model, 60.0, 0.3, deg(a0), [](double) { return 0.0; });
            Vec y = Vec::Zero(m.ndof);
            Newton nw;
            conv = conv && nw.solve_static(m, y, 1.0).converged;
            const Rotor& rt = m.rotors[0];
            const RotorPointOutput q = rotor_output(m, y, 0).points[0];
            const AirfoilTable& T = rt.tables[0];
            const double cl = airfoil_coef<double>(T, 0, q.alpha, q.mach),
                         cd = airfoil_coef<double>(T, 1, q.alpha, q.mach),
                         cm = airfoil_coef<double>(T, 2, q.alpha, q.mach);
            const int s0 = rt.stall_dof(0);
            if (model == STALL_ONERA) {
                wo = std::max({wo, std::fabs(q.cl - cl), std::fabs(q.cd - cd), std::fabs(q.cm - cm)});
            } else {
                const double dc = stall_linear<double>(T, rt.fits[0], 0, q.alpha, q.mach) - cl, ks = rt.snel_ks;
                double c2 = 0.0;  // c2 (1 + 3 c2^2) = -0.0004 dc / ks
                for (int it = 0; it < 50; ++it)
                    c2 -= (c2 * (1.0 + 3.0 * c2 * c2) + 0.0004 * dc / ks) / (1.0 + 9.0 * c2 * c2);
                ws = std::max({ws, std::fabs(q.cl - (cl + c2)), std::fabs(q.cd - cd), std::fabs(q.cm - cm),
                               std::fabs(y[s0] - q.alpha), std::fabs(y[s0 + 1] - dc), std::fabs(y[s0 + 2]),
                               std::fabs(y[s0 + 4])});
            }
            std::printf("     %s, alpha %6.1f deg: cl %.6f (table %.6f), cd %.6f, cm %.6f\n",
                        model == STALL_ONERA ? "ONERA" : "Snel ", q.alpha * 180.0 / kPi, q.cl, cl, q.cd, q.cm);
        }
    bool rest = true;
    for (int model : {int(STALL_ONERA), int(STALL_SNEL)}) {
        Model m = build_pitching(model, 0.0, 0.3, deg(10.0), [](double) { return 0.0; });
        Vec y = Vec::Zero(m.ndof);
        Newton nw;
        rest = rest && nw.solve_static(m, y, 1.0).converged && y.allFinite();
        const Rotor& rt = m.rotors[0];
        for (int i = 0; i < rt.nstall(); ++i) wr = std::max(wr, std::fabs(y[rt.stall_dof(0) + i]));
    }
    std::printf("     largest differences: ONERA %.1e, Snel %.1e; at rest, largest stall state %.1e\n", wo, ws, wr);
    check("ONERA: steady coefficients equal the table", conv && wo < 1e-13);
    check("Snel: steady lift equals the table plus c2 (c2 (1 + 3 c2^2) = -0.04 c / (100 ks)), c1 = d2 = 0",
          conv && ws < 1e-13);
    check("section at rest in still air: regular steady solution, stall states zero", rest && wr == 0.0);
}

// pitch motion alpha(t) = mean + A (1 - cos(w t)) of build_pitching at the speed U
struct PitchCase {
    int model;
    double U, chord, mean, A, w;
    double al(double t) const { return mean + A * (1.0 - std::cos(w * t)); }
    double ad(double t) const { return A * w * std::sin(w * t); }
};

static Model pitching_model(const PitchCase& c) {
    const double A = c.A, w = c.w;
    return build_pitching(c.model, c.U, c.chord, c.mean, [A, w](double t) { return A * (1.0 - std::cos(w * t)); });
}

// time response of build_pitching from the steady state at t = 0 (rho_inf = 1, n steps of dt): the stall unknowns of
// the point after each step (row 0: the initial state)
static std::vector<std::vector<double>> run_pitching(Model& m, double dt, int n) {
    Vec y = Vec::Zero(m.ndof), yd;
    Newton nw;
    if (!nw.solve_static(m, y, 1.0).converged) throw std::runtime_error("pitching section: no steady state");
    consistent_rates(m, y, 1.0, yd);
    const Rotor& rt = m.rotors[0];
    const int s0 = rt.stall_dof(0), ns = rt.nstall();
    std::vector<std::vector<double>> out;
    out.emplace_back(y.data() + s0, y.data() + s0 + ns);
    GenAlpha ga(dt, 1.0);
    for (int k = 0; k < n; ++k) {
        if (!ga.step(m, y, yd, 1.0).converged) throw std::runtime_error("pitching section: no convergence");
        out.emplace_back(y.data() + s0, y.data() + s0 + ns);
    }
    return out;
}

static void test_stall_update() {
    std::printf("L. ONERA model at rho_inf = 1 against the trapezoidal rule\n");
    const PitchCase c{STALL_ONERA, 60.0, 0.3, deg(8.0), deg(6.0), 8.0 * kPi};
    Model m = pitching_model(c);
    const Rotor& rt = m.rotors[0];
    const double dt = 1e-3, r = c.U * dt / c.chord;  // half a step in the time s = U t / b, b = chord / 2
    const std::vector<std::vector<double>> s = run_pitching(m, dt, 500);
    // lambda' = mu and mu' = -eta mu - w^2 (lambda + c) - w^2 e c' for each coefficient, with w, eta and e at the mean
    // of the lift deviations of the step: a pair of linear equations for the values at its end
    double worst = 0.0, big = 0.0;
    std::vector<double> x = s[0];
    for (size_t n = 1; n < s.size(); ++n) {
        const double cl = 0.5 * (s[n - 1][0] + s[n][0]), q = cl * cl;
        for (int k = 0; k < 3; ++k) {
            const double* o = rt.onera[k];
            const double w = o[0] + o[1] * q, eta = o[2] + o[3] * q, e = o[4] + o[5] * q;
            const double c0 = s[n - 1][k], c1 = s[n][k];
            double &la = x[3 + 2 * k], &mu = x[4 + 2 * k];
            Eigen::Matrix2d A;
            A << 1.0, -r, r * w * w, 1.0 + r * eta;
            const Eigen::Vector2d b(la + r * mu, mu - r * (eta * mu + w * w * (la + c0 + c1)) - w * w * e * (c1 - c0));
            const Eigen::Vector2d v = A.partialPivLu().solve(b);
            la = v[0];
            mu = v[1];
            worst = std::max({worst, std::fabs(la - s[n][3 + 2 * k]), std::fabs(mu - s[n][4 + 2 * k])});
            big = std::max({big, std::fabs(la), std::fabs(mu)});
        }
    }
    std::printf("     pitch 8 to 20 deg at 4 Hz, 500 steps of 1 ms: largest difference of lambda and mu %.1e (largest "
                "value %.2f)\n", worst, big);
    check("ONERA states at rho_inf = 1 equal the trapezoidal rule for the same deviations (to roundoff)",
          worst < 1e-14);
}

// reference for a pitching section: the stall equations of the header comment of aero.hpp written out with their own
// table and fit interpolation at the Mach number U / a, integrated by the 4th-order Runge-Kutta method in pieces whose
// ends are the times where alpha crosses a table angle or alpha_c and the turning points of the motion (the equations
// and their switches are smooth inside a piece)
class StallRef {
public:
    StallRef(const Rotor& rt, const PitchCase& c) : rt_(rt), c_(c) {
        const AirfoilTable& T = rt.tables[0];
        const StallFit& F = rt.fits[0];
        const double M = c.U / rt.a_sound;
        Ws_ = std::sqrt(c.U * c.U + std::pow(1e-9 * rt.a_sound, 2));
        for (int k = 0; k < 3; ++k) {
            const std::vector<double>& Ms = T.mach[k];
            const int nm = int(Ms.size());
            int j = 0;
            double w = 0.0;
            if (nm > 1) {
                while (j + 2 < nm && M >= Ms[j + 1]) ++j;
                w = (M - Ms[j]) / (Ms[j + 1] - Ms[j]);
            }
            al_[k] = T.alpha[k];
            tab_[k].resize(al_[k].size());
            for (size_t i = 0; i < al_[k].size(); ++i)
                tab_[k][i] = nm > 1 ? (1.0 - w) * T.c[k][i * nm + j] + w * T.c[k][i * nm + j + 1] : T.c[k][i];
            for (int i = 0; i < 3; ++i)
                p_[k][i] = nm > 1 ? (1.0 - w) * F.p[k][i][j] + w * F.p[k][i][j + 1] : F.p[k][i][0];
        }
    }
    int nstate() const { return c_.model == STALL_ONERA ? 6 : 3; }
    // states at the times n dto, n = 0..N, from x0 at t = 0 (Runge-Kutta steps of at most h)
    std::vector<std::vector<double>> solve(const std::vector<double>& x0, double dto, int N, double h) const {
        const double T = N * dto;
        std::vector<double> tb;
        for (int n = 0; n <= N; ++n) tb.push_back(n * dto);
        // turning points and crossings of the table angles and of alpha_c
        for (int q = 1; q * kPi / c_.w < T; ++q) tb.push_back(q * kPi / c_.w);
        std::vector<double> crit;
        for (int k = 0; k < 3; ++k)
            for (double x : al_[k]) crit.push_back(deg(x));
        if (c_.model == STALL_SNEL) crit.push_back(rt_.snel_alpha_c);
        for (double ac : crit) {
            const double z = 1.0 - (ac - c_.mean) / c_.A;
            if (z < -1.0 || z > 1.0) continue;
            const double t0 = std::acos(z) / c_.w, P = 2.0 * kPi / c_.w;
            for (int q = 0; q * P <= T + P; ++q)
                for (double t : {t0 + q * P, q * P - t0})
                    if (t > 0.0 && t < T) tb.push_back(t);
        }
        std::sort(tb.begin(), tb.end());
        std::vector<std::vector<double>> out(N + 1);
        std::vector<double> x = x0;
        out[0] = x;
        const int ns = nstate();
        for (size_t i = 0; i + 1 < tb.size(); ++i) {
            const double ta = tb[i], te = tb[i + 1];
            if (te - ta > 1e-14) {
                const Flags f = flags(0.5 * (ta + te));
                const int nsub = int(std::ceil((te - ta) / h));
                const double hs = (te - ta) / nsub;
                std::vector<double> k1(ns), k2(ns), k3(ns), k4(ns), xt(ns);
                for (int q = 0; q < nsub; ++q) {
                    const double t = ta + q * hs;
                    rhs(t, x.data(), f, k1.data());
                    for (int j = 0; j < ns; ++j) xt[j] = x[j] + 0.5 * hs * k1[j];
                    rhs(t + 0.5 * hs, xt.data(), f, k2.data());
                    for (int j = 0; j < ns; ++j) xt[j] = x[j] + 0.5 * hs * k2[j];
                    rhs(t + 0.5 * hs, xt.data(), f, k3.data());
                    for (int j = 0; j < ns; ++j) xt[j] = x[j] + hs * k3[j];
                    rhs(t + hs, xt.data(), f, k4.data());
                    for (int j = 0; j < ns; ++j) x[j] += hs / 6.0 * (k1[j] + 2.0 * k2[j] + 2.0 * k3[j] + k4[j]);
                }
            }
            const double nr = te / dto;
            const long n = std::lround(nr);
            if (std::fabs(nr - n) < 1e-9 && n >= 1 && n <= N) out[n] = x;
        }
        return out;
    }
    int dev_sign_changes(double T) const {  // sign changes of the lift deviation (switch times not resolved)
        int ch = 0;
        double prev = 0.0;
        for (int i = 0; i <= 20000; ++i) {
            const double t = T * i / 20000.0, a = c_.al(t);
            double d, dd;
            dev(0, a, segment(0, a), d, dd);
            if (i > 0 && d * prev < 0.0) ++ch;
            prev = d;
        }
        return ch;
    }

private:
    struct Flags {
        int seg[3];
        bool up, above;
        double kk;
    };
    const Rotor& rt_;
    PitchCase c_;
    double Ws_ = 0.0;
    std::vector<double> al_[3], tab_[3];
    double p_[3][3];
    int segment(int k, double a) const {
        const double x = a * 180.0 / kPi;
        const std::vector<double>& A = al_[k];
        const int i = int(std::upper_bound(A.begin(), A.end(), x) - A.begin()) - 1;
        return std::min(std::max(i, 0), int(A.size()) - 2);
    }
    // deviation C_lin - C_table of coefficient k on table segment i and its derivative with respect to alpha
    void dev(int k, double a, int i, double& d, double& dd) const {
        const double s = std::sin(a), co = std::cos(a), x = a * 180.0 / kPi;
        const std::vector<double>& A = al_[k];
        const double sl = (tab_[k][i + 1] - tab_[k][i]) / (A[i + 1] - A[i]);
        d = p_[k][0] + p_[k][1] * s + p_[k][2] * s * s - (tab_[k][i] + sl * (x - A[i]));
        dd = p_[k][1] * co + 2.0 * p_[k][2] * s * co - sl * 180.0 / kPi;
    }
    Flags flags(double t) const {
        Flags f;
        const double a = c_.al(t), ad = c_.ad(t);
        for (int k = 0; k < 3; ++k) f.seg[k] = segment(k, a);
        double d, dd;
        dev(0, a, f.seg[0], d, dd);
        f.up = ad > 0.0;
        f.above = a >= rt_.snel_alpha_c;
        f.kk = ad * d <= 0.0 ? 60.0 : 80.0;
        return f;
    }
    void rhs(double t, const double* x, const Flags& f, double* dx) const {
        const double a = c_.al(t), ad = c_.ad(t), W = Ws_;
        if (c_.model == STALL_ONERA) {
            const double b = 0.5 * c_.chord;
            double d[3], dd[3];
            for (int k = 0; k < 3; ++k) dev(k, a, f.seg[k], d[k], dd[k]);
            const double cl2 = d[0] * d[0];
            for (int k = 0; k < 3; ++k) {
                const double* o = rt_.onera[k];
                const double w = o[0] + o[1] * cl2, eta = o[2] + o[3] * cl2, e = o[4] + o[5] * cl2;
                dx[2 * k] = W / b * x[2 * k + 1];
                dx[2 * k + 1] = -(W / b) * (eta * x[2 * k + 1] + w * w * (x[2 * k] + d[k])) - w * w * e * dd[k] * ad;
            }
            return;
        }
        const double tau = c_.chord / (2.0 * W), ks = rt_.snel_ks;
        double d, dd;
        dev(0, a, f.seg[0], d, dd);
        const double cdot = dd * ad;
        const double f10 = (1.0 + rt_.snel_c1 * d) / (8.0 * (1.0 + f.kk * tau * std::fabs(ad)));
        dx[0] = cdot - f10 * x[0] / tau;
        dx[1] = x[2] / tau;
        const double f20 = ks * ks * (1.0 + 3.0 * x[1] * x[1]) * (1.0 + 280.0 * 280.0 * tau * tau * ad * ad);
        const double f21 = f.up      ? 60.0 * ks * (-0.01 * (d - 0.5) + 2.0 * x[1] * x[1])
                           : f.above ? 60.0 * ks * (-0.01 * (d - 0.5) + 14.0 * x[1] * x[1])
                                     : 2.0 * ks;
        const double ft2 = 0.01 * ks * (-0.04 * d + rt_.snel_c2 * tau * cdot);
        dx[2] = (ft2 - f21 * x[2] - f20 * x[1]) / tau;
    }
};

// largest difference of the dynamic states (ONERA lambda and mu, Snel c1, c2, d2) from the reference at the step
// times; every element of s is one step of dt = q dto
static double stall_error(const PitchCase& c, const std::vector<std::vector<double>>& s,
                          const std::vector<std::vector<double>>& ref, int q) {
    double e = 0.0;
    for (size_t n = 0; n < s.size(); ++n) {
        const std::vector<double>& r = ref[n * q];
        if (c.model == STALL_ONERA)
            for (int j = 0; j < 6; ++j) e = std::max(e, std::fabs(s[n][3 + j] - r[j]));
        else
            for (int j = 0; j < 3; ++j) e = std::max(e, std::fabs(s[n][2 + j] - r[j]));
    }
    return e;
}

static void test_stall_time() {
    std::printf("M. pitching section with dynamic stall against the Runge-Kutta solution of the stall equations\n");
    struct Case {
        const char* what;
        PitchCase c;
        double T, alpha_c;
        int n0;
    };
    // Snel over a period: the switches of f21 at the top, at alpha_c on the downstroke and at the bottom lie a third of
    // a step from the nearest step end at every step size (top at 61 1/3 steps of 2 ms, alpha_c crossed at 91 1/3)
    const double dt0 = 0.002, ws = kPi / ((61.0 + 1.0 / 3.0) * dt0),
                 acs = deg(13.0) + deg(6.0) * (1.0 - std::cos(ws * (91.0 + 1.0 / 3.0) * dt0));
    const Case cases[3] = {
        {"ONERA, 8 to 20 deg at 4 Hz, one period", {STALL_ONERA, 60.0, 0.3, deg(8.0), deg(6.0), 8.0 * kPi}, 0.25,
         deg(12.0), 125},
        {"Snel, 15 to 25 deg upstroke at 4 Hz (no switch)", {STALL_SNEL, 60.0, 0.3, deg(15.0), deg(5.0), 8.0 * kPi},
         0.1125, deg(12.0), 50},
        {"Snel, 13 to 25 deg at 4.08 Hz over 0.25 s, alpha_c 19.2 deg (switches inside the steps)",
         {STALL_SNEL, 60.0, 0.3, deg(13.0), deg(6.0), ws}, 0.25, acs, 125}};
    // cases without switches: order from the least-squares slope of log(error) over log(steps) at five step sizes
    // (the table angles fall at different places inside the steps at every step size, so single ratios scatter about
    // 4). With the switches a third of a step from the nearest step end, the step sizes fall by 4, which leaves that
    // fraction unchanged (a factor of 2 moves the switch from 1/3 to 2/3 of a step and turns the sign of its error);
    // the differences E are then fitted by a dt + b dt^2
    double order[2] = {}, fit_res = 1.0, fit_ratio = 0.0, last_order = 0.0;
    for (int ic = 0; ic < 3; ++ic) {
        const Case& C = cases[ic];
        const int rf = ic == 2 ? 4 : 2, NL = ic == 2 ? 4 : 5;
        int nf = C.n0;
        for (int lv = 1; lv < NL; ++lv) nf *= rf;
        std::vector<double> err(NL), h(NL);
        std::vector<std::vector<double>> ref;
        int chg = 0, n = C.n0;
        for (int lv = 0; lv < NL; ++lv, n *= rf) {
            Model m = pitching_model(C.c);
            m.rotors[0].snel_alpha_c = C.alpha_c;
            h[lv] = C.T / n;
            const std::vector<std::vector<double>> s = run_pitching(m, h[lv], n);
            if (lv == 0) {
                const StallRef R(m.rotors[0], C.c);
                const int ns = R.nstate(), off = C.c.model == STALL_ONERA ? 3 : 2;
                const std::vector<double> x0(s[0].begin() + off, s[0].begin() + off + ns);
                ref = R.solve(x0, C.T / nf, nf, C.T / nf / 16.0);
                chg = R.dev_sign_changes(C.T);
            }
            err[lv] = stall_error(C.c, s, ref, nf / n);
        }
        std::printf("     %s (lift deviation sign changes %d)\n       largest differences at %d to %d steps:", C.what,
                    chg, C.n0, nf);
        for (int lv = 0; lv < NL; ++lv) std::printf(" %.2e", err[lv]);
        if (ic < 2) {
            double sx = 0.0, sy = 0.0, sxx = 0.0, sxy = 0.0;
            for (int lv = 0; lv < NL; ++lv) {
                const double x = -std::log(h[lv]), y = -std::log(err[lv]);
                sx += x;
                sy += y;
                sxx += x * x;
                sxy += x * y;
            }
            order[ic] = (NL * sxy - sx * sy) / (NL * sxx - sx * sx);
            std::printf("; order %.2f\n", order[ic]);
            continue;
        }
        Eigen::MatrixXd A(NL, 2);
        Eigen::VectorXd rhs = Eigen::VectorXd::Ones(NL);
        for (int lv = 0; lv < NL; ++lv) {
            A(lv, 0) = h[lv] / err[lv];
            A(lv, 1) = h[lv] * h[lv] / err[lv];
        }
        const Eigen::Vector2d ab = A.colPivHouseholderQr().solve(rhs);
        fit_res = (A * ab - rhs).cwiseAbs().maxCoeff();
        fit_ratio = ab[0] / std::fabs(ab[1] * h[NL - 1]);
        last_order = std::log(err[NL - 2] / err[NL - 1]) / std::log(double(rf));
        std::printf("; orders per step factor 4:");
        for (int lv = 0; lv + 1 < NL; ++lv) std::printf(" %.2f", std::log(err[lv] / err[lv + 1]) / std::log(4.0));
        std::printf("\n       fit a dt + b dt^2: largest relative residual %.3f; at %d steps a dt %.2e, b dt^2 %.2e\n",
                    fit_res, nf, ab[0] * h[NL - 1], ab[1] * h[NL - 1] * h[NL - 1]);
    }
    check("ONERA and Snel without switches converge at second order to the reference",
          order[0] > 1.8 && order[0] < 2.2 && order[1] > 1.8 && order[1] < 2.2);
    check("Snel with the switches of f21 inside the steps: differences a dt + b dt^2, first order at small steps",
          fit_res < 0.15 && fit_ratio > 1.0 && last_order > 0.9 && last_order < 1.5);
}

static void test_stall_modes() {
    std::printf("N. MODES of the pitching section held at fixed angles: eigenvalues of the stall states\n");
    double worst = 0.0, smax = 0.0;
    int nfound = 0, nexp = 0;
    for (int model : {int(STALL_ONERA), int(STALL_SNEL)})
        for (double a0 : {10.0, 18.0}) {
            Model m = build_pitching(model, 60.0, 0.3, deg(a0), [](double) { return 0.0; });
            Vec y = Vec::Zero(m.ndof), yd = Vec::Zero(m.ndof);
            Newton nw;
            if (!nw.solve_static(m, y, 1.0).converged) throw std::runtime_error("stall modes: no steady state");
            const Modes md = modes(m, y, yd, 1.0);
            for (const std::complex<double>& e : md.s) smax = std::max(smax, std::abs(e));
            const Rotor& rt = m.rotors[0];
            const int s0 = rt.stall_dof(0);
            const double W = std::sqrt(60.0 * 60.0 + std::pow(1e-9 * rt.a_sound, 2)), ch = 0.3;
            std::vector<std::complex<double>> ex;
            auto roots = [&](double scale, double p, double q) {  // scale x (roots of x^2 + p x + q)
                const std::complex<double> d = std::sqrt(std::complex<double>(0.25 * p * p - q, 0.0));
                ex.push_back(scale * (-0.5 * p + d));
                ex.push_back(scale * (-0.5 * p - d));
            };
            if (model == STALL_ONERA) {
                const double cl2 = y[s0] * y[s0];
                for (int k = 0; k < 3; ++k) {
                    const double* o = rt.onera[k];
                    const double w = o[0] + o[1] * cl2, eta = o[2] + o[3] * cl2;
                    roots(W / (0.5 * ch), eta, w * w);
                }
            } else {
                const double c = y[s0 + 1], c2 = y[s0 + 3], ks = rt.snel_ks;
                ex.push_back(-(2.0 * W / ch) * (1.0 + rt.snel_c1 * c) / 8.0);
                const double f21 =
                    y[s0] >= rt.snel_alpha_c ? 60.0 * ks * (-0.01 * (c - 0.5) + 14.0 * c2 * c2) : 2.0 * ks;
                roots(2.0 * W / ch, f21, ks * ks * (1.0 + 9.0 * c2 * c2));
            }
            for (const std::complex<double>& e : ex) {
                double best = 1e300;
                for (const std::complex<double>& s : md.s) best = std::min(best, std::abs(s - e) / std::abs(e));
                worst = std::max(worst, best);
                ++nexp;
                if (best < 1e-6) ++nfound;
            }
            std::printf("     %s at %4.1f deg: %zu eigenvalues; stall states", model == STALL_ONERA ? "ONERA" : "Snel ",
                        a0, md.s.size());
            for (const std::complex<double>& e : ex) std::printf(" (%.2f, %.2f)", e.real(), e.imag());
            std::printf("\n");
        }
    std::printf("     %d of %d expected eigenvalues found; largest relative difference %.1e; largest |s| %.2e\n",
                nfound, nexp, worst, smax);
    check("linearized stall states: eigenvalues of the state equations at the steady state", nfound == nexp &&
          worst < 1e-8);
    check("no spurious eigenvalues from the rates of the algebraic stall unknowns (|s| < 1e9)", smax < 1e9);
}

static void test_stall_deck() {
    std::printf("O. input deck with dynamic stall (propeller.rdk, @DYNAMIC_STALL and the model parameters)\n");
    std::ifstream f("tests/decks/propeller.rdk");
    if (!f) throw std::runtime_error("cannot open tests/decks/propeller.rdk");
    std::stringstream ss;
    ss << f.rdbuf();
    const std::string text = ss.str(), line = "@INFLOW {ANNULUS} @TIP_LOSS {YES} @SWIRL {YES}";
    const size_t at = text.find(line);
    if (at == std::string::npos) throw std::runtime_error("propeller.rdk: inflow line not found");
    auto variant = [&](const std::string& s) {
        std::string t = text;
        t.replace(at, line.size(), line + " " + s);
        return t;
    };
    const deck::BuiltModel bs = deck::build_model(deck::parse_text(text, "tests/decks/propeller.rdk", "tests/decks"));
    const char* vs[2] = {
        "@DYNAMIC_STALL {ONERA} @STALL_FIT_RANGE {-6 * DEG, 7 * DEG} @ONERA_LIFT_COEFFICIENTS {0.25, 0.1, 0.3, 0.2, "
        "0.01, -0.05} @ONERA_DRAG_COEFFICIENTS {0.2, 0.2, 0.2, 0.0, 0.0, -0.02} @ONERA_MOMENT_COEFFICIENTS {0.2, 0.15, "
        "0.25, 0.1, 0.0, 0.02}",
        "@DYNAMIC_STALL {SNEL} @SNEL_COEFFICIENTS {0.5, 1.5} @STROUHAL_NUMBER {0.18} "
        "@SNEL_DOWNSTROKE_ANGLE {10 * DEG}"};
    bool ok = true;
    double wr = 0.0, wj = 0.0;
    for (int v = 0; v < 2; ++v) {
        const deck::BuiltModel bu = deck::build_model(deck::parse_text(variant(vs[v]), "tests/decks/propeller_ds.rdk",
                                                                       "tests/decks"));
        Model mc = bs.m;
        Rotor r = mc.rotors[0];
        mc.rotors.clear();
        if (v == 0) {
            r.stall = STALL_ONERA;
            r.fit_lo = -6.0 * (kPi / 180.0);
            r.fit_hi = 7.0 * (kPi / 180.0);
            const double o[3][6] = {{0.25, 0.1, 0.3, 0.2, 0.01, -0.05},
                                    {0.2, 0.2, 0.2, 0.0, 0.0, -0.02},
                                    {0.2, 0.15, 0.25, 0.1, 0.0, 0.02}};
            for (int k = 0; k < 3; ++k)
                for (int i = 0; i < 6; ++i) r.onera[k][i] = o[k][i];
        } else {
            r.stall = STALL_SNEL;
            r.snel_c1 = 0.5;
            r.snel_c2 = 1.5;
            r.snel_ks = 0.18;
            r.snel_alpha_c = 10.0 * (kPi / 180.0);
        }
        mc.add_rotor(r);
        mc.number();
        ok = ok && bu.m.ndof == mc.ndof && bu.m.ndof > bs.m.ndof && bu.m.rotors[0].stall == r.stall &&
             bu.m.rotors[0].sdof == mc.rotors[0].sdof;
        if (!ok) break;
        Vec y(mc.ndof), yd(mc.ndof);
        for (int i = 0; i < mc.ndof; ++i) {
            y[i] = 1e-3 * urand(-1.0, 1.0);
            yd[i] = urand(-1.0, 1.0);
        }
        Vec r_deck, r_code;
        Triplets t_deck, t_code;
        assemble(bu.m, y, y, yd, 1.0, 0.8, 3.0, 1.0, r_deck, &t_deck);
        assemble(mc, y, y, yd, 1.0, 0.8, 3.0, 1.0, r_code, &t_code);
        Eigen::SparseMatrix<double> J_deck(mc.ndof, mc.ndof), J_code(mc.ndof, mc.ndof);
        J_deck.setFromTriplets(t_deck.begin(), t_deck.end());
        J_code.setFromTriplets(t_code.begin(), t_code.end());
        const Eigen::SparseMatrix<double> dJ = J_deck - J_code;
        wr = std::max(wr, (r_deck - r_code).lpNorm<Eigen::Infinity>());
        wj = std::max(wj, Eigen::Map<const Vec>(dJ.valuePtr(), dJ.nonZeros()).lpNorm<Eigen::Infinity>());
    }
    std::printf("     deck against the code models (ONERA, Snel) with the same parameters: residuals %.1e, Jacobians "
                "%.1e\n", wr, wj);
    check("deck with @DYNAMIC_STALL and the parameters of both models equals the code models", ok && wr == 0.0 &&
          wj == 0.0);
    // dense MODES of the deck at its steady state: the eigenvalues of the model without stall and two (ONERA: per
    // coefficient) or three (Snel) per station and blade, without spurious ones from the deviations, whose rates enter
    // the state equations
    int ne[3] = {0, 0, 0};
    double smax = 0.0;
    for (int v = 0; v < 3; ++v) {
        const deck::BuiltModel b = v == 0 ? bs : deck::build_model(deck::parse_text(
            variant(v == 1 ? "@DYNAMIC_STALL {ONERA}" : "@DYNAMIC_STALL {SNEL}"), "tests/decks/propeller_ds.rdk",
            "tests/decks"));
        Vec y = Vec::Zero(b.m.ndof), yd = Vec::Zero(b.m.ndof);
        Newton nw;
        if (!nw.solve_static(b.m, y, 1.0).converged) throw std::runtime_error("propeller.rdk: no steady state");
        const Modes md = modes(b.m, y, yd, 1.0);
        ne[v] = int(md.s.size());
        for (const std::complex<double>& e : md.s) smax = std::max(smax, std::abs(e));
    }
    const int np = int(bs.m.rotors[0].points.size());
    std::printf("     MODES: %d eigenvalues without stall, %d with ONERA, %d with Snel (%d stations); largest |s| "
                "%.2e\n", ne[0], ne[1], ne[2], np, smax);
    check("MODES with stall: the eigenvalues without stall and those of 6 (ONERA) or 3 (Snel) states per station, "
          "none spurious", ne[1] == ne[0] + 6 * np && ne[2] == ne[0] + 3 * np && smax < 1e9);
    const char* bad[7] = {"@DYNAMIC_STALL {BEDDOES}",
                          "@STALL_FIT_RANGE {-8 * DEG, 8 * DEG}",
                          "@ONERA_LIFT_COEFFICIENTS {0.2, 0.2, 0.3, 0.2, 0, -0.05}",
                          "@DYNAMIC_STALL {ONERA} @SNEL_COEFFICIENTS {0.5, 1}",
                          "@DYNAMIC_STALL {ONERA} @ONERA_DRAG_COEFFICIENTS {1, 2, 3}",
                          "@DYNAMIC_STALL {SNEL} @STROUHAL_NUMBER {0}",
                          "@DYNAMIC_STALL {SNEL} @STALL_FIT_RANGE {8 * DEG, -8 * DEG}"};
    int nrej = 0;
    for (const char* s : bad) {
        try {
            deck::build_model(deck::parse_text(variant(s), "tests/decks/propeller_bad.rdk", "tests/decks"));
            std::printf("     accepted: %s\n", s);
        } catch (const std::exception& e) {
            ++nrej;
            std::printf("     rejected: %s -> %s\n", s, e.what());
        }
    }
    check("unknown model, parameters without their model, wrong counts, zero Strouhal number, empty range rejected",
          nrej == 7);
}

// ------------------------------------------------------------------------------------------------ Q. node loads
static void test_conjugate(const Ref& ref, const std::vector<AirfoilTable>& fam) {
    std::printf("Q. node loads: conjugate (default) and shape functions (Rotor::conjugate_loads, @NODE_LOADS)\n");
    char msg[400];
    // node rows of a point with random loads, on an element whose nodes lie at -/+ h t from its middle
    double wres = 0.0, wdef = 0.0, wlin = 0.0;
    for (int trial = 0; trial < 20; ++trial) {
        AeroPoint p;
        p.xi = urand(-1.0, 1.0);
        p.weight = urand(0.05, 0.3);
        const double h = urand(0.05, 0.4), lam = urand(0.5, 1.0);
        const Eigen::Vector3d t = rvec(1.0).normalized();
        AeroEval<double> o;
        o.f = rvec(100.0);
        o.m = rvec(10.0);
        o.arm = (p.xi * h) * t;
        double rows[2][12];
        aero_node_rows(p, o, lam, rows[0], false);
        aero_node_rows(p, o, lam, rows[1], true);
        const Eigen::Vector3d F0 = (lam * p.weight) * o.f, M0 = (lam * p.weight) * (o.m + o.arm.cross(o.f));
        const Eigen::Vector3d d = rvec(1.0), phi = rvec(1.0);
        const double wscale = F0.norm() * d.norm() + lam * p.weight * o.m.norm() * phi.norm();
        for (int k = 0; k < 2; ++k) {
            // loads applied to the left and right node (the rows hold their negative)
            const double* r = rows[k];
            auto v3 = [&](int i) { return Eigen::Vector3d(-r[i], -r[i + 1], -r[i + 2]); };
            const Eigen::Vector3d fl = v3(0), ml = v3(3), fr = v3(6), mr = v3(9);
            const Eigen::Vector3d F = fl + fr, M = ml + mr + (h * t).cross(fr - fl);
            wres = std::max({wres, (F - F0).norm() / F0.norm(), (M - M0).norm() / M0.norm()});
            // work on a deformation of the element: the nodes move by -/+ d and turn by -/+ phi, the middle at rest
            const double w = (fr - fl).dot(d) + (mr - ml).dot(phi);
            if (k == 1)
                wdef = std::max(wdef, std::fabs(w) / wscale);
            else
                wlin = std::max(wlin, std::fabs(w - lam * p.weight * p.xi * (o.f.dot(d) + o.m.dot(phi))) / wscale);
        }
    }
    std::snprintf(msg, sizeof msg, "both sets of node loads have the resultant force and the moment about the element "
                  "middle of the point load (%.1e)", wres);
    check(msg, wres < 1e-13);
    std::snprintf(msg, sizeof msg, "work on a deformation of the element: none with the conjugate loads (%.1e), "
                  "xi w (f.d + m.phi) with the shape functions (%.1e)", wdef, wlin);
    check(msg, wdef < 1e-13 && wlin < 1e-13);
    // Jacobians with the shape functions: the three assembly paths of the node rows (momentum inflow, dynamic stall,
    // Peters-He wake); checks 2, 8, F and K hold those of the default
    test_jacobian(fam, false, true, false, true);
    test_jacobian(fam, false, true, true, true);
    test_jacobian(fam, true, true, true, true);
    // flexible propeller of check 6 (trim point, annulus inflow, 4 elements per blade) with both sets
    std::printf("Q. flexible propeller (4 elements per blade): shape-function loads and conjugate loads\n");
    const RefCase c = find_case(ref, "trim", "annulus");
    PropSpec sp;
    sp.nel = 4;
    sp.fixed = false;
    sp.flexible = true;
    const Model mc = build_prop(c, fam, sp, &ref);
    check("a rotor has the conjugate node loads unless told otherwise", mc.rotors[0].conjugate_loads);
    Model ml = mc;
    ml.rotors[0].conjugate_loads = false;
    const Vec yl = solve_prop(ml), yc = solve_prop(mc);
    const RotorOutput ol = rotor_output(ml, yl, 0), oc = rotor_output(mc, yc, 0);
    const int tip = ml.nodes[sp.nel].dof;
    const double dT = oc.T / ol.T - 1.0, dQ = oc.Q / ol.Q - 1.0,
                 du = (yc.segment<3>(tip) - yl.segment<3>(tip)).norm() / yl.segment<3>(tip).norm();
    std::printf("     steady state: thrust %.6f and %.6f N (%+.1e), torque %.6f and %.6f N m (%+.1e), tip "
                "displacement %+.1e\n", ol.T, oc.T, dT, ol.Q, oc.Q, dQ, du);
    check("steady thrust and torque within 2e-6 and tip displacement within 1e-3 of those of the shape functions",
          std::fabs(dT) < 2e-6 && std::fabs(dQ) < 2e-6 && du < 1e-3 && du > 0.0);
    // the three modes in which single elements shear (1.698e5 rad/s), from the sparse solver with a shift near them
    const Vec z0 = Vec::Zero(ml.ndof);
    const std::complex<double> sigma(0.0, 1.715e5);
    const Modes el = modes_sparse(ml, yl, z0, 1.0, 3, sigma), ec = modes_sparse(mc, yc, z0, 1.0, 3, sigma);
    bool found = el.nconv == 3 && ec.nconv == 3 && el.s.size() == 3 && ec.s.size() == 3;
    double rl_min = 1e300, rc_max = -1e300;
    for (int k = 0; found && k < 3; ++k) {
        found = std::fabs(std::fabs(el.s[k].imag()) - 1.698e5) < 1e3 &&
                std::fabs(std::fabs(ec.s[k].imag()) - 1.698e5) < 1e3;
        rl_min = std::min(rl_min, el.s[k].real());
        rc_max = std::max(rc_max, ec.s[k].real());
    }
    if (found)
        std::printf("     modes at 1.698e5 rad/s: real parts %+.2f %+.2f %+.2f 1/s with the shape functions, "
                    "%+.2f %+.2f %+.2f 1/s with the conjugate loads\n", el.s[0].real(), el.s[1].real(), el.s[2].real(),
                    ec.s[0].real(), ec.s[1].real(), ec.s[2].real());
    check("modes in which single elements shear: positive real parts with the shape functions (above 10 1/s), negative "
          "with the conjugate loads (below -50 1/s)", found && rl_min > 10.0 && rc_max < -50.0);
    // all eigenvalues (dense solver) and the lowest modes
    const Modes dl = modes(ml, yl, z0, 1.0), dc = modes(mc, yc, z0, 1.0);
    double top_l = -1e300, top_c = -1e300, wlow = 0.0;
    int nlow = 0;
    for (const std::complex<double>& s : dl.s) top_l = std::max(top_l, s.real());
    for (const std::complex<double>& s : dc.s) top_c = std::max(top_c, s.real());
    for (const std::complex<double>& s : dl.s) {
        if (!(s.imag() > 0.0 && s.imag() < 1e3)) continue;
        double best = 1e300;
        for (const std::complex<double>& z : dc.s) best = std::min(best, std::abs(s - z));
        wlow = std::max(wlow, best / std::abs(s));
        ++nlow;
    }
    std::snprintf(msg, sizeof msg, "largest real part of the %zu eigenvalues: %+.2f 1/s with the shape functions, "
                  "%+.3f 1/s with the conjugate loads (below 0.5 1/s)", dl.s.size(), top_l, top_c);
    check(msg, dl.s.size() == dc.s.size() && top_l > 10.0 && top_c < 0.5);
    std::snprintf(msg, sizeof msg, "the %d lowest modes (below 1e3 rad/s) within 1e-5 of those of the shape functions "
                  "(%.1e)", nlow, wlow);
    check(msg, nlow == 6 && wlow < 1e-5);
    // deck keyword
    std::ifstream f("tests/decks/propeller.rdk");
    if (!f) throw std::runtime_error("cannot open tests/decks/propeller.rdk");
    std::stringstream ss;
    ss << f.rdbuf();
    const std::string text = ss.str(), line = "@INFLOW {ANNULUS} @TIP_LOSS {YES} @SWIRL {YES}";
    const size_t at = text.find(line);
    if (at == std::string::npos) throw std::runtime_error("propeller.rdk: inflow line not found");
    auto variant = [&](const std::string& s) {
        std::string t = text;
        t.replace(at, line.size(), line + " " + s);
        return t;
    };
    const deck::BuiltModel bc = deck::build_model(deck::parse_text(variant("@NODE_LOADS {CONJUGATE}"),
                                                                   "tests/decks/propeller_cj.rdk", "tests/decks"));
    const deck::BuiltModel bl = deck::build_model(deck::parse_text(variant("@NODE_LOADS {LINEAR}"),
                                                                   "tests/decks/propeller_ln.rdk", "tests/decks"));
    const deck::BuiltModel bs = deck::build_model(deck::parse_text(text, "tests/decks/propeller.rdk", "tests/decks"));
    const bool flags = bc.m.rotors.size() == 1 && bc.m.rotors[0].conjugate_loads && !bl.m.rotors[0].conjugate_loads &&
                       bs.m.rotors[0].conjugate_loads && bc.m.ndof == bs.m.ndof;
    double wr = 1.0, wj = 1.0, wd = 1.0, du2 = 0.0;
    if (flags) {
        Model mk = bs.m;
        mk.rotors[0].conjugate_loads = false;
        Vec y(mk.ndof), yd(mk.ndof);
        for (int i = 0; i < mk.ndof; ++i) {
            y[i] = 1e-3 * urand(-1.0, 1.0);
            yd[i] = urand(-1.0, 1.0);
        }
        Vec r_deck, r_code, r_cnj, r_def;
        Triplets t_deck, t_code;
        assemble(bl.m, y, y, yd, 1.0, 0.8, 3.0, 1.0, r_deck, &t_deck);
        assemble(mk, y, y, yd, 1.0, 0.8, 3.0, 1.0, r_code, &t_code);
        assemble(bc.m, y, y, yd, 1.0, 0.8, 3.0, 1.0, r_cnj, nullptr);
        assemble(bs.m, y, y, yd, 1.0, 0.8, 3.0, 1.0, r_def, nullptr);
        Eigen::SparseMatrix<double> J_deck(mk.ndof, mk.ndof), J_code(mk.ndof, mk.ndof);
        J_deck.setFromTriplets(t_deck.begin(), t_deck.end());
        J_code.setFromTriplets(t_code.begin(), t_code.end());
        const Eigen::SparseMatrix<double> dJ = J_deck - J_code;
        wr = (r_deck - r_code).lpNorm<Eigen::Infinity>();
        wj = Eigen::Map<const Vec>(dJ.valuePtr(), dJ.nonZeros()).lpNorm<Eigen::Infinity>();
        wd = (r_cnj - r_def).lpNorm<Eigen::Infinity>();
        du2 = (r_deck - r_def).lpNorm<Eigen::Infinity>() / r_def.lpNorm<Eigen::Infinity>();
    }
    std::printf("     deck with @NODE_LOADS {LINEAR} against the code model with the flag off: residuals %.1e, "
                "Jacobians %.1e; @NODE_LOADS {CONJUGATE} against the deck without the keyword: %.1e; shape-function "
                "against conjugate residuals: %.1e of the largest entry\n", wr, wj, wd, du2);
    check("deck with @NODE_LOADS {LINEAR} equals the code model with the flag off, {CONJUGATE} equals the default",
          flags && wr == 0.0 && wj == 0.0 && wd == 0.0 && du2 > 1e-8);
    bool rejected = false;
    try {
        deck::build_model(deck::parse_text(variant("@NODE_LOADS {RIGID}"), "tests/decks/propeller_bad.rdk",
                                           "tests/decks"));
        std::printf("     accepted: @NODE_LOADS {RIGID}\n");
    } catch (const std::exception& e) {
        rejected = true;
        std::printf("     rejected: @NODE_LOADS {RIGID} -> %s\n", e.what());
    }
    check("unknown option of @NODE_LOADS rejected", rejected);
}

// ------------------------------------------------------------------------------------------------ R. span, slope
// section table of check R: lift linear between -2 and 2 deg with the slopes 5.5, 7 and 9 per radian at the Mach
// numbers 0, 0.6 and 1 and 0.8 of these slopes from there to +-20 deg; drag 0.008, 0.012 and 0.03 at zero angle and
// the Mach numbers 0, 0.5 and 1, larger by 0.2 at +-20 deg and beyond; moment coefficient -0.02
static const double RS_ML[3] = {0.0, 0.6, 1.0}, RS_SLOPE[3] = {5.5, 7.0, 9.0};
static const double RS_MD[3] = {0.0, 0.5, 1.0}, RS_CD0[3] = {0.008, 0.012, 0.03};

static AirfoilTable span_table() {
    AirfoilTable A;
    A.name = "span and slope";
    const double d2 = 2.0 * kPi / 180.0, d20 = 20.0 * kPi / 180.0;
    A.mach[0].assign(RS_ML, RS_ML + 3);
    A.alpha[0] = {-180.0, -20.0, -2.0, 2.0, 20.0, 180.0};
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 3; ++j) {
            const double c2 = RS_SLOPE[j] * d2, c20 = RS_SLOPE[j] * (d2 + 0.8 * (d20 - d2));
            const double cl[6] = {0.0, -c20, -c2, c2, c20, 0.0};
            A.c[0].push_back(cl[i]);
        }
    A.mach[1].assign(RS_MD, RS_MD + 3);
    A.alpha[1] = {-180.0, -20.0, 0.0, 20.0, 180.0};
    for (int i = 0; i < 5; ++i)
        for (int j = 0; j < 3; ++j) A.c[1].push_back(RS_CD0[j] + (i == 2 ? 0.0 : 0.2));
    A.mach[2] = {0.0, 1.0};
    A.alpha[2] = {-180.0, 180.0};
    A.c[2].assign(4, -0.02);
    return A;
}

// value at v of three entries (x, f), linear between them, end values outside
static double lin3(const double* x, const double* f, double v) {
    if (v <= x[0]) return f[0];
    if (v >= x[2]) return f[2];
    const int j = v < x[1] ? 0 : 1;
    return f[j] + (f[j + 1] - f[j]) * (v - x[j]) / (x[j + 1] - x[j]);
}

static void test_span_slope() {
    std::printf("R. drag of the flow along the span and lift-curve slope of the tables\n");
    // one beam element along x (b2 = y toward the leading edge, b3 = z) with one point of a wing
    Model m;
    const int n1 = m.add_node(Eigen::Vector3d(0.3, 0.0, 0.0)), n2 = m.add_node(Eigen::Vector3d(1.0, 0.0, 0.0));
    Section sc;
    sc.Mass = rigid_mass_matrix(2.0, Eigen::Vector3d(0.0, 0.005, 0.001),
                                Eigen::Vector3d(0.002, 0.001, 0.001).asDiagonal());
    m.add_beam(n1, n2, 1, Eigen::Vector3d::UnitY(), sc);
    Rotor rt;
    rt.wing = true;
    rt.a0 = Eigen::Vector3d::UnitZ();
    rt.NB = rt.npb = 1;
    rt.R = 1.0;
    rt.rho = 1.1;
    rt.a_sound = 300.0;
    rt.tables = {span_table()};
    AeroPoint pt;
    pt.elem = 0;
    pt.weight = 0.7;
    pt.chord = 0.3;
    pt.twist = 0.15;
    pt.ac = 0.02;
    pt.table = 0;
    rt.points.push_back(pt);
    m.add_rotor(rt);
    m.number();
    const Rotor base = m.rotors[0];
    // loads of the point of rotor r on element e moving with the velocity Vb and the angular velocity Ob (body axes
    // of the element middle) and their rates VWd
    auto eval = [&](const Rotor& r, const GebElement& e, const Eigen::Vector3d& Vb, const Eigen::Vector3d& Ob,
                    const Vec6& VWd, AeroEval<double>& o) {
        Vec6 VW;
        VW << Vb, Ob;
        const Mat6 Ms = e.Minv.inverse();
        const Vec6 PH = Ms * VW, PHd = Ms * VWd;
        double ze[18] = {}, zde[18] = {}, zi[2] = {}, zh[6] = {}, zp = 0.0;
        for (int i = 0; i < 6; ++i) {
            ze[12 + i] = PH[i];
            zde[12 + i] = PHd[i];
        }
        aero_eval<double>(r, r.points[0], e, Eigen::Matrix3d::Identity(), Eigen::Vector3d::Zero(), ze, zi, zh, &zp, o,
                          nullptr, r.unsteady ? zde : nullptr, m.wa.data());
    };
    // force of the flow along the span and its moment about the reference line, written from the header comment of
    // aero.hpp with the kinematics of a rigid element; returns the Mach number of the flow in the planform plane
    auto span_force = [&](const Rotor& r, const GebElement& e, const Eigen::Vector3d& Vb, const Eigen::Vector3d& Ob,
                          Eigen::Vector3d& fs, Eigen::Vector3d& mo) {
        const AeroPoint& q = r.points[0];
        const Eigen::Matrix3d R = e.Cref * e.R0, B = R * rot_x(q.twist);
        const Eigen::Vector3d dac = q.ac * B.col(1);
        const Eigen::Vector3d v_ac = R * Vb + (R * Ob).cross((0.5 * q.xi * e.dL) * R.col(0) + dac);
        const Eigen::Vector3d U = r.v_air - v_ac;
        const double u1 = B.col(0).dot(U), u2 = B.col(1).dot(U), Vp = std::hypot(u1, u2);
        const double cd0 = lin3(RS_MD, RS_CD0, Vp / r.a_sound);
        fs = (0.5 * r.rho * q.chord * cd0) * (Vp * (u1 * B.col(0) + u2 * B.col(1)) - std::fabs(u2) * u2 * B.col(1));
        mo = dac.cross(fs);
        return Vp / r.a_sound;
    };
    const Vec6 norate = Vec6::Zero();

    // (1) the added loads at random states, steady and unsteady airloads, both Mach intervals of the drag table
    double ef = 0.0, em = 0.0, et = 0.0, share = 0.0, mlo = 1.0, mhi = 0.0;
    for (int k = 0; k < 8; ++k) {
        Rotor r = base;
        r.span_drag = true;
        r.unsteady = k % 2 == 1;
        r.points[0].xi = k % 4 < 2 ? 0.4 : -0.6;
        const double scale = k < 4 ? 1.0 : 2.2;
        r.v_air = scale * rvec(40.0);
        GebElement e = m.elems[0];
        e.Cref = rotmat(rvec(0.5));
        const Eigen::Vector3d Vb = scale * Eigen::Vector3d(urand(-50.0, 50.0), urand(60.0, 100.0), urand(-10.0, 10.0));
        const Eigen::Vector3d Ob = rvec(3.0);
        Rotor r0 = r;
        r0.span_drag = false;
        AeroEval<double> o1, o0;
        eval(r, e, Vb, Ob, norate, o1);
        eval(r0, e, Vb, Ob, norate, o0);
        Eigen::Vector3d fs, mo;
        const double mp = span_force(r, e, Vb, Ob, fs, mo);
        ef = std::max(ef, ((o1.f - o0.f) - fs).norm() / fs.norm());
        em = std::max(em, ((o1.m - o0.m) - mo).norm() / mo.norm());
        et = std::max(et, std::fabs((o1.dT - o0.dT) - fs.dot(r.a0)) / fs.norm());
        share = std::max(share, fs.norm() / o0.f.norm());
        mlo = std::min(mlo, mp);
        mhi = std::max(mhi, mp);
    }
    std::printf("     8 states (Mach number in the planform plane %.2f to %.2f, force up to %.1e of the section "
                "loads): added force %.1e, moment %.1e and thrust %.1e from the formula (relative)\n",
                mlo, mhi, share, ef, em, et);
    check("drag of the flow along the span: added force, moment and thrust equal the formula", ef < 3e-11 &&
          em < 3e-11 && et < 3e-11 && mlo < 0.5 && mhi > 0.5);

    // (2) no flow along the span: the same loads; flow along the span alone: (rho c / 2) cd0 |u1| u1 b1; reverse flow:
    // the chordwise part changes sign with u2 and the spanwise part does not
    {
        Rotor r = base, r0 = base;
        r.span_drag = true;
        const GebElement& e = m.elems[0];
        const Eigen::Vector3d zero = Eigen::Vector3d::Zero();
        AeroEval<double> o1, o0;
        r.v_air = r0.v_air = Eigen::Vector3d(0.0, -70.0, 4.0);
        eval(r, e, Eigen::Vector3d(0.0, 20.0, -3.0), zero, norate, o1);
        eval(r0, e, Eigen::Vector3d(0.0, 20.0, -3.0), zero, norate, o0);
        const bool same = (o1.f - o0.f).norm() == 0.0 && (o1.m - o0.m).norm() == 0.0 && o0.f.norm() > 100.0;
        double ea = 0.0, fa[2] = {0.0, 0.0};
        for (int k = 0; k < 2; ++k) {
            const double u = k == 0 ? 60.0 : -60.0;
            r.v_air = Eigen::Vector3d(u, 0.0, 0.0);
            eval(r, e, zero, zero, norate, o1);
            const double cd0 = lin3(RS_MD, RS_CD0, 60.0 / r.a_sound);
            const double f1 = 0.5 * r.rho * r.points[0].chord * cd0 * std::fabs(u) * u;
            ea = std::max(ea, (o1.f - f1 * Eigen::Vector3d::UnitX()).norm() / std::fabs(f1));
            fa[k] = o1.f.x();
        }
        Eigen::Vector3d fr[2];
        for (int k = 0; k < 2; ++k) {
            r.v_air = r0.v_air = Eigen::Vector3d(30.0, k == 0 ? -50.0 : 50.0, 0.0);
            eval(r, e, zero, zero, norate, o1);
            eval(r0, e, zero, zero, norate, o0);
            fr[k] = rot_x(r.points[0].twist).transpose() * (o1.f - o0.f);  // section axes
        }
        const double er = std::max(std::fabs(fr[0].x() - fr[1].x()), std::fabs(fr[0].y() + fr[1].y())) / fr[0].norm();
        std::printf("     no flow along the span: loads %s; flow along the span alone: %.4f and %.4f N/m, %.1e from "
                    "(rho c / 2) cd0 |u1| u1; forward and reverse flow: spanwise %.4f and %.4f, chordwise %.4f and "
                    "%.4f N/m\n", same ? "identical" : "differ", fa[0], fa[1], ea, fr[0].x(), fr[1].x(), fr[0].y(),
                    fr[1].y());
        check("no flow along the span: the loads without the option; flow along the span alone and reverse flow as the "
              "formula", same && ea < 1e-14 && fa[0] > 0.0 && fa[1] == -fa[0] && er < 1e-13 && fr[0].y() < 0.0);
    }

    // (3) slope of the table against the same number: default angles (-2 to 2 deg), angles inside that segment, and
    // -10 to 10 deg (0.84 of the slope near zero), in both Mach intervals of the lift table
    double es = 0.0, slo = 1e9, shi = 0.0, lmin = 1e300;
    for (int k = 0; k < 6; ++k) {
        Rotor r = base;
        r.unsteady = true;
        r.slope_table = true;
        double factor = 1.0;
        if (k % 3 == 1) {
            r.slope_lo = -1.0 * kPi / 180.0;
            r.slope_hi = 1.5 * kPi / 180.0;
        }
        if (k % 3 == 2) {
            r.slope_lo = -10.0 * kPi / 180.0;
            r.slope_hi = 10.0 * kPi / 180.0;
            factor = 0.84;
        }
        const double scale = k < 3 ? 1.0 : 2.4;
        r.v_air = scale * Eigen::Vector3d(urand(-5.0, 5.0), -urand(80.0, 110.0), urand(-8.0, 8.0));
        GebElement e = m.elems[0];
        e.Cref = rotmat(rvec(0.1));
        const Eigen::Vector3d Vb = scale * rvec(5.0), Ob = rvec(2.0);
        Vec6 VWd;
        VWd << rvec(300.0), rvec(200.0);
        AeroEval<double> ot, on;
        eval(r, e, Vb, Ob, VWd, ot);
        Rotor rn = r;
        rn.slope_table = false;
        rn.lift_slope = factor * lin3(RS_ML, RS_SLOPE, ot.mach);
        eval(rn, e, Vb, Ob, VWd, on);
        es = std::max(es, std::max((ot.f - on.f).norm() / on.f.norm(), (ot.m - on.m).norm() / on.m.norm()));
        es = std::max(es, std::max(std::fabs(ot.Lnc - on.Lnc) / std::fabs(on.Lnc),
                                   std::fabs(ot.Mnc - on.Mnc) / std::fabs(on.Mnc)));
        slo = std::min(slo, rn.lift_slope);
        shi = std::max(shi, rn.lift_slope);
        lmin = std::min(lmin, std::fabs(on.Lnc) * r.points[0].chord / on.f.norm());
    }
    std::printf("     6 states: slopes %.3f to %.3f per radian from the table; loads against those with the same "
                "number: %.1e (relative; noncirculatory lift at least %.1e of the section force)\n",
                slo, shi, es, lmin);
    check("lift-curve slope of the table: the loads of the slope given as a number", es < 1e-14 && slo < 6.0 &&
          shi > 7.0 && lmin > 1e-4);

    // a section at rest in still air, as in the first iterate of a static solution: residual and Jacobian finite and
    // equal to those of the slope at the Mach number zero given as a number, in the static and the dynamic form
    {
        bool finite = true;
        double ej = 0.0, jn[2] = {0.0, 0.0};
        for (int form = 0; form < 2; ++form) {
            Eigen::MatrixXd J[3];
            for (int k = 0; k < 3; ++k) {  // slope of the table, the same number, quasi-steady airloads
                Model mm = m;
                Rotor& r = mm.rotors[0];
                r.unsteady = k < 2;
                r.slope_table = k == 0;
                r.lift_slope = RS_SLOPE[0];
                const Vec y = Vec::Zero(mm.ndof);
                Vec res(mm.ndof);
                Triplets trip;
                assemble(mm, y, y, y, 1.0, 1.0, form == 0 ? 0.0 : 4000.0, 1.0, res, &trip);
                J[k] = Eigen::MatrixXd::Zero(mm.ndof, mm.ndof);
                for (const auto& t : trip) J[k](t.row(), t.col()) += t.value();
                finite = finite && res.allFinite() && J[k].allFinite();
            }
            ej = std::max(ej, (J[0] - J[1]).cwiseAbs().maxCoeff());
            jn[form] = (J[1] - J[2]).cwiseAbs().maxCoeff();
        }
        std::printf("     section at rest in still air: residual and Jacobian %s; Jacobian of the slope of the table "
                    "less that of the number %.1e; terms of the unsteady airloads in the Jacobian %.1e (static form) "
                    "and %.1e (dynamic form)\n", finite ? "finite" : "not finite", ej, jn[0], jn[1]);
        check("lift-curve slope of the table at a section at rest in still air: finite, as the slope given as a "
              "number", finite && ej == 0.0 && jn[0] == 0.0 && jn[1] > 1e-3);
    }

    // (4) rejected rotors
    int nrej = 0;
    for (int k = 0; k < 2; ++k) {
        Rotor r = base;
        r.unsteady = true;
        r.slope_table = true;
        if (k == 0) r.slope_hi = r.slope_lo;
        if (k == 1)
            for (double& c : r.tables[0].c[0]) c = -c;
        Model mc = m;
        try {
            mc.add_rotor(r);
            std::printf("     accepted: %s\n", k == 0 ? "empty angle range" : "table with a negative slope");
        } catch (const std::exception& e) {
            ++nrej;
            std::printf("     rejected: %s\n", e.what());
        }
    }
    check("empty angle range and a table with a negative lift-curve slope rejected", nrej == 2);

    // (5) deck keywords
    std::ifstream f("tests/decks/propeller.rdk");
    if (!f) throw std::runtime_error("cannot open tests/decks/propeller.rdk");
    std::stringstream ss;
    ss << f.rdbuf();
    const std::string text = ss.str(), line = "@INFLOW {ANNULUS} @TIP_LOSS {YES} @SWIRL {YES}";
    const size_t at = text.find(line);
    if (at == std::string::npos) throw std::runtime_error("propeller.rdk: inflow line not found");
    auto variant = [&](const std::string& s) {
        std::string t = text;
        t.replace(at, line.size(), line + " " + s);
        return t;
    };
    const char* opts = "@SPANWISE_DRAG {YES} @UNSTEADY_AIRLOADS {YES} @LIFT_CURVE_SLOPE {TABLE} "
                       "@LIFT_SLOPE_ANGLES {-0.03, 0.04}";
    const deck::BuiltModel bd = deck::build_model(deck::parse_text(variant(opts), "tests/decks/propeller_sd.rdk",
                                                                   "tests/decks"));
    const deck::BuiltModel bt = deck::build_model(deck::parse_text(
        variant("@UNSTEADY_AIRLOADS {YES} @LIFT_CURVE_SLOPE {TABLE}"), "tests/decks/propeller_st.rdk", "tests/decks"));
    const deck::BuiltModel bs = deck::build_model(deck::parse_text(text, "tests/decks/propeller.rdk", "tests/decks"));
    const Rotor &ra = bd.m.rotors[0], &rs = bs.m.rotors[0], &rb = bt.m.rotors[0];
    const bool flags = ra.span_drag && ra.slope_table && ra.slope_lo == -0.03 && ra.slope_hi == 0.04 &&
                       !rs.span_drag && !rs.slope_table && rb.slope_table && !rb.span_drag &&
                       rb.slope_lo == -2.0 * kPi / 180.0 && rb.slope_hi == 2.0 * kPi / 180.0;
    double wr = 1.0, wj = 1.0, dd = 0.0, dt = 0.0;
    if (flags) {
        Model mc = bs.m, mu = bs.m, md = bs.m;
        mc.rotors[0].unsteady = mu.rotors[0].unsteady = true;
        mc.rotors[0].span_drag = md.rotors[0].span_drag = true;
        mc.rotors[0].slope_table = true;
        mc.rotors[0].slope_lo = -0.03;
        mc.rotors[0].slope_hi = 0.04;
        Vec y(mc.ndof), yd(mc.ndof);
        for (int i = 0; i < mc.ndof; ++i) {
            y[i] = 1e-3 * urand(-1.0, 1.0);
            yd[i] = urand(-1.0, 1.0);
        }
        Vec r_deck, r_code, r_un, r_tab, r_st, r_dr;
        Triplets t_deck, t_code;
        assemble(bd.m, y, y, yd, 1.0, 0.8, 3.0, 1.0, r_deck, &t_deck);
        assemble(mc, y, y, yd, 1.0, 0.8, 3.0, 1.0, r_code, &t_code);
        assemble(mu, y, y, yd, 1.0, 0.8, 3.0, 1.0, r_un, nullptr);
        assemble(bt.m, y, y, yd, 1.0, 0.8, 3.0, 1.0, r_tab, nullptr);
        assemble(bs.m, y, y, yd, 1.0, 0.8, 3.0, 1.0, r_st, nullptr);
        assemble(md, y, y, yd, 1.0, 0.8, 3.0, 1.0, r_dr, nullptr);
        Eigen::SparseMatrix<double> J_deck(mc.ndof, mc.ndof), J_code(mc.ndof, mc.ndof);
        J_deck.setFromTriplets(t_deck.begin(), t_deck.end());
        J_code.setFromTriplets(t_code.begin(), t_code.end());
        const Eigen::SparseMatrix<double> dJ = J_deck - J_code;
        wr = (r_deck - r_code).lpNorm<Eigen::Infinity>();
        wj = Eigen::Map<const Vec>(dJ.valuePtr(), dJ.nonZeros()).lpNorm<Eigen::Infinity>();
        dd = (r_dr - r_st).lpNorm<Eigen::Infinity>() / r_st.lpNorm<Eigen::Infinity>();
        dt = (r_tab - r_un).lpNorm<Eigen::Infinity>() / r_un.lpNorm<Eigen::Infinity>();
    }
    std::printf("     deck against the code model with the same flags: residuals %.1e, Jacobians %.1e; the drag of "
                "the flow along the span changes the residuals by %.1e and the slope of the tables by %.1e of the "
                "largest entry\n", wr, wj, dd, dt);
    check("deck with @SPANWISE_DRAG, @LIFT_CURVE_SLOPE {TABLE} and @LIFT_SLOPE_ANGLES equals the code model",
          flags && wr == 0.0 && wj == 0.0 && dd > 0.0 && dt > 0.0);
    const char* bad[4] = {"@LIFT_CURVE_SLOPE {TABLE}", "@UNSTEADY_AIRLOADS {YES} @LIFT_SLOPE_ANGLES {-0.03, 0.04}",
                          "@UNSTEADY_AIRLOADS {YES} @LIFT_CURVE_SLOPE {TABLE} @LIFT_SLOPE_ANGLES {0.04, -0.03}",
                          "@SPANWISE_DRAG {MAYBE}"};
    int nbad = 0;
    for (const char* s : bad) {
        try {
            deck::build_model(deck::parse_text(variant(s), "tests/decks/propeller_bad.rdk", "tests/decks"));
            std::printf("     accepted: %s\n", s);
        } catch (const std::exception& e) {
            ++nbad;
            std::printf("     rejected: %s -> %s\n", s, e.what());
        }
    }
    check("slope of the tables without unsteady airloads, angles without it or in the wrong order and a bad flag "
          "rejected", nbad == 4);
}

// time of one assembly with and without the Jacobian, and of one time step (not part of the checks)
static void profile(const Ref& ref, const std::vector<AirfoilTable>& fam) {
    const RefCase c = find_case(ref, "trim", "annulus");
    PropSpec sp;
    sp.nel = 8;
    sp.fixed = false;
    sp.flexible = true;
    const Model ms = build_prop(c, fam, sp, &ref);
    const Vec ys = solve_prop(ms);
    sp.inertial = true;
    Model m = build_prop(c, fam, sp, &ref);
    Vec y = Vec::Zero(m.ndof), yd = Vec::Zero(m.ndof), r;
    Triplets trip;
    double t0 = seconds();
    for (int i = 0; i < 20; ++i) assemble(m, y, y, yd, 1.0, 0.8, 3.0, 1.0, r, &trip);
    const double tj = (seconds() - t0) / 20;
    t0 = seconds();
    for (int i = 0; i < 20; ++i) assemble(m, y, y, yd, 1.0, 0.8, 3.0, 1.0, r, nullptr);
    const double tr = (seconds() - t0) / 20;
    Model m0 = m;
    m0.rotors.clear();
    m0.number();
    Vec y0 = Vec::Zero(m0.ndof), yd0 = Vec::Zero(m0.ndof);
    t0 = seconds();
    for (int i = 0; i < 20; ++i) assemble(m0, y0, y0, yd0, 1.0, 0.8, 3.0, 1.0, r, &trip);
    const double tj0 = (seconds() - t0) / 20;
    std::printf("profile: %d unknowns, %zu triplets; assembly with Jacobian %.2f ms (without rotor %.2f ms), residual "
                "only %.2f ms\n", m.ndof, trip.size(), 1e3 * tj, 1e3 * tj0, 1e3 * tr);
    // time steps from the steady state
    for (size_t e = 0; e < m.elems.size(); ++e) y.segment<18>(m.elems[e].dof) = ys.segment<18>(ms.elems[e].dof);
    for (size_t n = 0; n < ms.nodes.size(); ++n)
        if (!ms.nodes[n].fixed) y.segment<6>(m.nodes[n].dof) = ys.segment<6>(ms.nodes[n].dof);
    y.segment(m.rotors[0].dof, m.rotors[0].ninflow()) = ys.segment(ms.rotors[0].dof, ms.rotors[0].ninflow());
    consistent_rates(m, y, 1.0, yd);
    GenAlpha ga(kPi / 180.0 / (c.rpm * kPi / 30.0), 0.6);
    t0 = seconds();
    ga.start(m, y, yd, 1.0);
    const double ts = seconds() - t0;
    t0 = seconds();
    long its = 0;
    for (int k = 0; k < 50; ++k) its += ga.step(m, y, yd, 1.0).iters;
    std::printf("profile: start %.3f s; 50 steps %.3f s (%.1f ms per step, %.2f iterations per step)\n", ts,
                seconds() - t0, 1e3 * (seconds() - t0) / 50, its / 50.0);
}

int main(int argc, char** argv) {
    rd::start_process();
    std::setvbuf(stdout, nullptr, _IONBF, 0);
    const std::string parts = argc > 1 ? argv[1] : "123456789ABCDEFGHIJKLMNOPQR";  // checks to run
    auto has = [&](char k) { return parts.find(k) != std::string::npos; };
    try {
        const Ref ref = read_ref("tests/ref_propeller_bem.txt");
        const std::vector<AirfoilTable> fam = read_family();
        const double t0 = seconds();
        if (has('1')) test_tables(ref, fam);
        if (has('2')) test_jacobian(fam);
        if (has('3')) test_rigid(ref, fam);
        if (has('4')) test_flexible(ref, fam);
        if (has('5')) test_time(ref, fam);
        if (has('6')) test_deck(ref, fam);
        if (has('7')) test_ph_setup(read_wake_ref("tests/ref_peters_he_wake.txt"));
        if (has('8')) test_jacobian(fam, true);
        if (has('9')) test_ph_invariance(fam);
        if (has('A') || has('B') || has('C')) {
            const PhRef ph = read_ph_ref("tests/ref_peters_he.txt");
            if (has('A')) test_ph_steady(ref, ph, fam);
            if (has('B')) test_ph_inertial(ref, fam);
            if (has('C')) test_ph_step(ref, ph, fam);
        }
        if (has('D')) test_ph_deck(ref, fam);
        if (has('E') || has('G') || has('H')) {
            const TsRef ts = read_ts_ref("tests/ref_typical_section.txt");
            if (has('E')) test_unsteady_point(ts, fam);
            if (has('G')) test_section_modes(ts);
            if (has('H')) test_section_time(ts);
        }
        if (has('F')) {
            test_jacobian(fam, false, true);
            test_jacobian(fam, true, true);
        }
        if (has('I')) test_unsteady_deck();
        if (has('J')) test_stall_steady();
        if (has('K')) {
            test_jacobian(fam, false, false, true);
            test_jacobian(fam, true, false, true);
            test_jacobian(fam, false, true, true);
            test_jacobian(fam, true, true, true);
        }
        if (has('L')) test_stall_update();
        if (has('M')) test_stall_time();
        if (has('N')) test_stall_modes();
        if (has('O')) test_stall_deck();
        if (has('P')) test_threads(fam);
        if (has('Q')) test_conjugate(ref, fam);
        if (has('R')) {
            test_span_slope();
            test_jacobian(fam, false, false, false, false, true);
            test_jacobian(fam, false, true, false, false, true);
            test_jacobian(fam, true, true, false, false, true);
        }
        if (parts.find('p') != std::string::npos) profile(ref, fam);
        std::printf("(%.1f s)\n", seconds() - t0);
    } catch (const std::exception& e) {
        std::printf("error: %s\n", e.what());
        return 1;
    }
    std::printf("%s\n", g_ok ? "ALL CHECKS PASSED" : "SOME CHECKS FAILED");
    return g_ok ? 0 : 1;
}
