// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026 RotorDyn Studio contributors
//
// t_geb_dynamics.cpp - linearized modes and time integration of the beam element.
//  (A) Cantilever modes, nonrotating, against the Euler-Bernoulli values (beta L)^2 sqrt(EI / (m L^4)), with stiff
//      shear and extension and small rotary inertia; flap and lag stiffnesses differ by 4 so the planes separate.
//      Convergence order, and the Richardson extrapolation of 40 and 80 elements against the exact values.
//  (B) Rotating cantilever (root on the axis, a frame spinning about z): flap frequencies against an independent
//      Hermite-cubic solution (tests/ref_rotating_beam.txt, from ref_rotating_beam.py) and the relation
//      w_lag^2 = w_flap^2 - Omega^2 that holds for equal flap and lag stiffness.
//  (C) Small-amplitude free vibration in the first mode, integrated with rho_inf = 1: the measured frequency against
//      the midpoint-rule value (2 / dt) atan(w1 dt / 2) of the linearized first mode.
//  (D) Large-amplitude free vibration released from a static tip deflection: total energy for rho_inf = 1, 0.9, 0.5.
//  (E) Free beam spinning about a transverse axis in an inertial frame, started from the steady state of the
//      rotating-frame solution: phase error against the chord-arc prediction, energy, angular momentum, axial force.
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdio>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <Eigen/Dense>

#include "core/process.hpp"
#include "mb/dynamics.hpp"

using namespace rd;
typedef Eigen::Vector3d V3d;

static bool failed = false;
static void check(const char* what, double val, double tol) {
    std::printf("    check: %-62s %10.2e  %s\n", what, val, val <= tol ? "ok" : "FAIL");
    if (!(val <= tol)) failed = true;
}

static double seconds_since(std::chrono::steady_clock::time_point t0) {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

static Model cantilever(int n, const Section& s, int* tip) {
    Model m;
    const int root = m.add_node(V3d(0, 0, 0));
    *tip = m.add_node(V3d(1, 0, 0));
    m.nodes[root].fixed = true;
    m.add_beam(root, *tip, n, V3d(0, 1, 0), s);
    m.number();
    return m;
}

// dominant motion of mode k: 0 axial (u_x), 1 lag (u_y), 2 flap (u_z), 3 torsion (theta_x times the length)
static int classify(const Model& m, const Modes& md, int k) {
    double a[4] = {0, 0, 0, 0};
    for (size_t j = 0; j < md.rate_dofs.size(); ++j) {
        const int loc = md.rate_dofs[j] % 18;
        const double v = std::norm(md.shape(j, k));
        if (loc < 3) a[loc] += v;
        if (loc == 3) a[3] += v * m.Lc * m.Lc;
    }
    int best = 0;
    for (int i = 1; i < 4; ++i)
        if (a[i] > a[best]) best = i;
    return best;
}

// first n frequencies (positive imaginary parts) of a kind
static std::vector<double> freqs(const Model& m, const Modes& md, int kind, int n) {
    std::vector<double> w;
    for (size_t k = 0; k < md.s.size() && int(w.size()) < n; ++k)
        if (md.s[k].imag() > 1e-9 && classify(m, md, int(k)) == kind) w.push_back(md.s[k].imag());
    return w;
}

static double max_real_part(const Modes& md, double wmax) {
    double r = 0.0;
    for (const auto& s : md.s)
        if (std::fabs(s.imag()) < wmax) r = std::max(r, std::fabs(s.real()));
    return r;
}

// ---------------------------------------------------------------------------------------------------------------
static void part_a() {
    std::printf("(A) nonrotating cantilever, EI_flap 100, EI_lag 400, m 1, L 1, EA = GA = 1e9, i22 = i33 = 1e-6\n");
    const double bl[3] = {1.8751040687, 4.6940911330, 7.8547574382};
    const double wt_ex = 0.5 * kPi * std::sqrt(100.0 / 2e-6);
    const Section s = Section::diagonal(1e9, 1e9, 1e9, 100.0, 100.0, 400.0, 1.0, 1e-6, 1e-6);
    std::map<int, std::vector<double>> err;  // n -> [flap 1-3, lag 1-3, torsion 1]
    for (int n : {10, 20, 40, 80}) {
        int tip;
        Model m = cantilever(n, s, &tip);
        Vec y = Vec::Zero(m.ndof);
        const Modes md = modes(m, y, y, 0.0);
        const std::vector<double> wf = freqs(m, md, 2, 3), wl = freqs(m, md, 1, 3), wt = freqs(m, md, 3, 1);
        std::vector<double>& e = err[n];
        for (int k = 0; k < 3; ++k) e.push_back(wf[k] / (bl[k] * bl[k] * 10.0) - 1.0);
        for (int k = 0; k < 3; ++k) e.push_back(wl[k] / (bl[k] * bl[k] * 20.0) - 1.0);
        e.push_back(wt[0] / wt_ex - 1.0);
        std::printf("  n %2d  relative error  flap: %9.2e %9.2e %9.2e   lag: %9.2e %9.2e %9.2e   torsion 1: %9.2e\n", n,
                    e[0], e[1], e[2], e[3], e[4], e[5], e[6]);
        if (n == 80) check("largest |Re s| below 1000 rad/s (undamped system)", max_real_part(md, 1000.0), 1e-6);
    }
    double order_min = 9.0, rich = 0.0;
    for (int i = 0; i < 7; ++i) {
        order_min = std::min(order_min, std::log2(std::fabs(err[40][i] / err[80][i])));
        rich = std::max(rich, std::fabs((4.0 * err[80][i] - err[40][i]) / 3.0));
    }
    std::printf("    convergence order between 40 and 80 elements: smallest %.3f\n", order_min);
    check("convergence order >= 1.95 (shortfall)", std::max(0.0, 1.95 - order_min), 0.0);
    check("Richardson (40, 80) against exact, flap/lag 1-3, torsion 1", rich, 1e-4);
}

// ---------------------------------------------------------------------------------------------------------------
static std::map<std::pair<int, int>, double> read_ref(const char* path) {
    std::map<std::pair<int, int>, double> ref;
    std::ifstream f(path);
    std::string line;
    while (std::getline(f, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream s(line);
        double W, w;
        int k;
        if (s >> W >> k >> w) ref[{int(std::lround(W * 10)), k}] = w;
    }
    return ref;
}

static void part_b(const char* refpath) {
    std::printf("(B) rotating cantilever, EI 100 (flap = lag), m 1, L 1, EA = GA = 1e9, i22 = i33 = 1e-6\n");
    const auto ref = read_ref(refpath);
    if (ref.empty()) {
        std::printf("    reference file %s not found\n", refpath);
        failed = true;
        return;
    }
    const Section s = Section::diagonal(1e9, 1e9, 1e9, 100.0, 100.0, 100.0, 1.0, 1e-6, 1e-6);
    double rich = 0.0, worst_lag = 0.0;
    for (double Wbar : {2.0, 5.0, 10.0}) {
        const double W = 10.0 * Wbar;  // sqrt(EI / (m L^4)) = 10
        std::map<int, std::vector<double>> err;
        for (int n : {20, 40, 80}) {
            int tip;
            Model m = cantilever(n, s, &tip);
            m.wa = V3d(0, 0, W);
            Vec y = Vec::Zero(m.ndof);
            Newton nw;
            const NewtonResult res = nw.solve_static(m, y, 0.0);
            const Modes md = modes(m, y, Vec::Zero(m.ndof), 0.0);
            const std::vector<double> wf = freqs(m, md, 2, 3), wl = freqs(m, md, 1, 3);
            std::printf("  Omega_bar %4.1f n %2d (steady state: %d iterations)  flap error:", Wbar, n, res.iters);
            for (int k = 0; k < 3; ++k) {
                err[n].push_back(wf[k] / 10.0 / ref.at({int(std::lround(Wbar * 10)), k + 1}) - 1.0);
                std::printf(" %9.2e", err[n][k]);
            }
            std::printf("   (w_lag^2 + Omega^2) / w_flap^2 - 1:");
            for (int k = 0; k < 3; ++k) {
                const double d = (wl[k] * wl[k] + W * W) / (wf[k] * wf[k]) - 1.0;
                std::printf(" %9.2e", d);
                worst_lag = std::max(worst_lag, std::fabs(d));
            }
            std::printf("\n");
        }
        for (int k = 0; k < 3; ++k) rich = std::max(rich, std::fabs((4.0 * err[80][k] - err[40][k]) / 3.0));
    }
    check("Richardson (40, 80) flap 1-3 against reference, all speeds", rich, 1e-4);
    check("lag relation, all cases", worst_lag, 1e-5);
}

// ---------------------------------------------------------------------------------------------------------------
static void part_c() {
    std::printf("(C) first-mode free vibration, 20 elements, EA = GA = 1e6, EI = GJ = 100, m 1, i22 = i33 = 1e-3\n");
    const Section s = Section::diagonal(1e6, 1e6, 1e6, 100.0, 100.0, 100.0, 1.0, 1e-3, 1e-3);
    int tip;
    Model m = cantilever(20, s, &tip);
    Vec y = Vec::Zero(m.ndof), yd = y;
    // linearized modes and the full eigenvector of the first flap mode by inverse iteration on (K + s D)
    const Modes md = modes(m, y, y, 0.0);
    int k1 = -1;
    for (size_t k = 0; k < md.s.size(); ++k)
        if (md.s[k].imag() > 1e-9 && classify(m, md, int(k)) == 2) {
            k1 = int(k);
            break;
        }
    const std::complex<double> s1 = md.s[k1];
    const double w1 = s1.imag();
    Eigen::SparseMatrix<double> K, D;
    linearize(m, y, y, 0.0, K, D);
    const Eigen::MatrixXcd Dc = Eigen::MatrixXd(D).cast<std::complex<double>>();
    const Eigen::MatrixXcd A = Eigen::MatrixXd(K).cast<std::complex<double>>() + (s1 * (1.0 + 1e-10)) * Dc;
    Eigen::PartialPivLU<Eigen::MatrixXcd> lu(A);
    Eigen::VectorXcd phi = Eigen::VectorXcd::Ones(m.ndof);
    for (int it = 0; it < 3; ++it) phi = lu.solve(Eigen::VectorXcd(Dc * phi)).normalized();
    const int iz = m.nodes[tip].dof + 2;
    phi *= std::conj(phi[iz]) / std::abs(phi[iz]);  // tip flap displacement real and positive
    const double amp = 1e-4 / phi[iz].real();        // tip amplitude 1e-4 L
    y = amp * phi.real();
    yd = -amp * w1 * phi.imag();
    std::printf("  linearized first flap mode: s = %.3e %+.10f i rad/s\n", s1.real(), w1);
    for (int nper : {25, 50, 100}) {
        Model mm = m;
        Vec yy = y, yyd = yd;
        const double T1 = 2.0 * kPi / w1, dt = T1 / nper;
        GenAlpha ga(dt, 1.0);
        std::vector<double> ups;
        double zprev = yy[iz];
        const int nsteps = 20 * nper;
        for (int k = 1; k <= nsteps; ++k) {
            if (!ga.step(mm, yy, yyd, 0.0).converged) {
                std::printf("  no convergence at step %d\n", k);
                failed = true;
                return;
            }
            const double z = yy[iz];
            if (zprev < 0.0 && z >= 0.0) ups.push_back((k - 1 + zprev / (zprev - z)) * dt);
            zprev = z;
        }
        const double wnum = 2.0 * kPi * (ups.size() - 1) / (ups.back() - ups.front());
        const double wmid = 2.0 / dt * std::atan(0.5 * w1 * dt);
        std::printf("  %3d steps per period: w_measured / w1 - 1 = %9.2e, midpoint-rule prediction %9.2e, "
                    "difference %9.2e\n", nper, wnum / w1 - 1.0, wmid / w1 - 1.0, wnum / wmid - 1.0);
        if (nper == 50) check("measured against midpoint-rule frequency, 50 steps/period", std::fabs(wnum / wmid - 1.0),
                              1e-6);
    }
}

// ---------------------------------------------------------------------------------------------------------------
static void part_d() {
    std::printf("(D) large-amplitude free vibration from a static tip force of 60 N (z), 20 elements, 10 periods\n");
    const Section s = Section::diagonal(1e6, 1e6, 1e6, 100.0, 100.0, 100.0, 1.0, 1e-3, 1e-3);
    int tip;
    Model m0 = cantilever(20, s, &tip);
    m0.nodes[tip].load(2) = 60.0;
    Vec y0 = Vec::Zero(m0.ndof), yd0 = y0;
    Newton nw;
    for (int k = 1; k <= 10; ++k) {
        nw.solve_static(m0, y0, 0.1 * k);
        m0.commit(y0, yd0);
    }
    const V3d u_tip = y0.segment<3>(m0.nodes[tip].dof);
    std::printf("  static tip displacement (x, z): (%.4f, %.4f) m\n", u_tip(0), u_tip(2));
    m0.nodes[tip].load.setZero();
    const double cres = consistent_rates(m0, y0, 0.0, yd0);
    std::printf("  consistent initial rates: least-squares residual %.1e\n", cres);
    const double E0 = strain_energy(m0, y0);
    const double T1 = 2.0 * kPi / 35.16, dt = T1 / 100.0;
    for (double rho : {1.0, 0.9, 0.5}) {
        Model m = m0;
        Vec y = y0, yd = yd0;
        GenAlpha ga(dt, rho);
        if (!ga.start(m, y, yd, 0.0)) failed = true;
        double dEmax = 0.0;
        int itmax = 0, ittot = 0;
        const int nsteps = 1000;
        const auto t0 = std::chrono::steady_clock::now();
        for (int k = 1; k <= nsteps; ++k) {
            const NewtonResult res = ga.step(m, y, yd, 0.0);
            if (!res.converged) {
                std::printf("  rho %.1f: no convergence at step %d\n", rho, k);
                failed = true;
                return;
            }
            itmax = std::max(itmax, res.iters);
            ittot += res.iters;
            dEmax = std::max(dEmax, std::fabs((strain_energy(m, y) + kinetic_energy(m, y)) / E0 - 1.0));
        }
        const double Eend = strain_energy(m, y) + kinetic_energy(m, y);
        std::printf("  rho_inf %.1f: max |E/E0 - 1| %9.2e, E/E0 at the end %.6f, Newton iterations mean %.2f "
                    "max %d, %.2f s\n", rho, dEmax, Eend / E0, double(ittot) / nsteps, itmax, seconds_since(t0));
        if (rho == 1.0) check("energy deviation with rho_inf = 1 over 10 periods", dEmax, 1e-4);
    }
}

// ---------------------------------------------------------------------------------------------------------------
struct SpinResult {
    double phase, dE, dL, dF0, dFmax1, dFmaxN;
};

// free beam of length 2 m (20 elements) spinning about z at w = 10 rad/s; started from the steady state of the
// rotating-frame solution, integrated in an inertial frame
static SpinResult spin(int steps_per_rev, int nrev, double rho, bool use_start, bool verbose) {
    const Section s = Section::diagonal(1e6, 1e6, 1e6, 100.0, 100.0, 100.0, 1.0, 1e-3, 1e-3);
    const double w = 10.0;
    Model m;
    const int a = m.add_node(V3d(-1, 0, 0)), b = m.add_node(V3d(1, 0, 0));
    const std::vector<int> ids = m.add_beam(a, b, 20, V3d(0, 1, 0), s);
    const int c = ids[10];
    m.nodes[c].fixed = true;
    m.wa = V3d(0, 0, w);
    m.number();
    Vec y = Vec::Zero(m.ndof), yd = y;
    Newton nw;
    if (!nw.solve_static(m, y, 0.0).converged) throw std::runtime_error("spin: no steady state");
    m.commit(y, yd);
    Model f = m;
    f.nodes[c].fixed = false;
    f.wa.setZero();
    f.number();
    Vec z = Vec::Zero(f.ndof), zd = z;
    const V3d W(0, 0, w);
    for (size_t i = 0; i < f.elems.size(); ++i) {
        const GebElement& e = f.elems[i];
        z.segment<18>(e.dof) = y.segment<18>(m.elems[i].dof);
        zd.segment<3>(e.dof) = W.cross(e.rc + z.segment<3>(e.dof));
        zd.segment<3>(e.dof + 3) = W;
    }
    for (size_t j = 0; j < f.nodes.size(); ++j) {
        const Node& n = f.nodes[j];
        if (!m.nodes[j].fixed) z.segment<6>(n.dof) = y.segment<6>(m.nodes[j].dof);
        zd.segment<3>(n.dof) = W.cross(n.x0 + z.segment<3>(n.dof));
        zd.segment<3>(n.dof + 3) = W;
    }
    const int itip = f.nodes[b].dof, ifx = f.elems[10].dof + 6;
    const V3d x0 = f.nodes[b].x0 + z.segment<3>(itip);
    const double F0 = z[ifx], E0 = strain_energy(f, z) + kinetic_energy(f, z), L0 = angular_momentum(f, z)(2);
    if (verbose) {
        Vec r;
        assemble(f, z, z, zd, 1.0, 1.0, 0.0, 0.0, r, nullptr);
        std::printf("  steady state: tip radius %.9f m, axial force next to the center %.6f N; residual of the "
                    "initial state in the inertial frame %.1e\n", x0.norm(), F0, r.cwiseAbs().maxCoeff());
    }
    GenAlpha ga(2.0 * kPi / w / steps_per_rev, rho);
    if (use_start && !ga.start(f, z, zd, 0.0)) throw std::runtime_error("spin: start step failed");
    double ang = 0.0, aprev = std::atan2(x0(1), x0(0));
    SpinResult sr{0, 0, 0, 0, 0, 0};
    for (int k = 1; k <= steps_per_rev * nrev; ++k) {
        if (!ga.step(f, z, zd, 0.0).converged) throw std::runtime_error("spin: no convergence");
        const V3d x = f.nodes[b].x0 + z.segment<3>(itip);
        const double an = std::atan2(x(1), x(0));
        double d = an - aprev;
        while (d > kPi) d -= 2.0 * kPi;
        while (d < -kPi) d += 2.0 * kPi;
        ang += d;
        aprev = an;
        const double dF = std::fabs(z[ifx] - F0) / F0;
        if (k <= steps_per_rev) sr.dFmax1 = std::max(sr.dFmax1, dF);
        if (k > steps_per_rev * (nrev - 1)) sr.dFmaxN = std::max(sr.dFmaxN, dF);
    }
    sr.phase = ang - 2.0 * kPi * nrev;
    sr.dE = (strain_energy(f, z) + kinetic_energy(f, z)) / E0 - 1.0;
    sr.dL = angular_momentum(f, z)(2) / L0 - 1.0;
    sr.dF0 = (z[ifx] - F0) / F0;
    return sr;
}

static void print_spin(const char* tag, int spr, int nrev, const SpinResult& r, double secs) {
    std::printf("  %-22s %3d steps/rev, %3d rev: phase %9.2e rad, E/E0-1 %9.2e, Lz/Lz0-1 %9.2e, axial force "
                "deviation in rev 1 %8.2e, in the last rev %8.2e (relative), %.1f s\n",
                tag, spr, nrev, r.phase, r.dE, r.dL, r.dFmax1, r.dFmaxN, secs);
}

static void part_e() {
    std::printf("(E) free beam, length 2 m, 20 elements, spinning about z at 10 rad/s\n");
    // phase error: the kinematic relation sets the chord of a step equal to V dt, so a point at radius r turns by
    // 2 asin(w dt / 2) per step instead of w dt: relative phase lead (w dt)^2 / 24
    double ph[3];
    int i = 0;
    for (int spr : {32, 64, 128}) {
        const auto t0 = std::chrono::steady_clock::now();
        const SpinResult r = spin(spr, 20, 1.0, false, spr == 32);
        ph[i++] = r.phase;
        print_spin("rho_inf 1.0", spr, 20, r, seconds_since(t0));
        const double wdt = 2.0 * kPi / spr, pred = 20.0 * spr * (2.0 * std::asin(0.5 * wdt) - wdt);
        std::printf("      chord-arc prediction of the phase %9.2e rad (ratio %.4f)\n", pred, r.phase / pred);
        if (spr == 128) check("phase against chord-arc prediction, 128 steps/rev", std::fabs(r.phase / pred - 1.0),
                              0.02);
    }
    std::printf("    phase error ratios for half the step: %.3f, %.3f (4 for second order)\n", ph[0] / ph[1],
                ph[1] / ph[2]);
    check("phase error order: shortfall of the ratio below 3.8", std::max(0.0, 3.8 - ph[1] / ph[2]), 0.0);
    {
        const auto t0 = std::chrono::steady_clock::now();
        const SpinResult r = spin(64, 100, 1.0, false, false);
        print_spin("rho_inf 1.0", 64, 100, r, seconds_since(t0));
        check("energy, 100 revolutions, rho_inf = 1", std::fabs(r.dE), 1e-8);
        check("angular momentum, 100 revolutions, rho_inf = 1", std::fabs(r.dL), 1e-9);
    }
    // rho_inf < 1: start-up with exact rates against generalized-alpha rates; drift of the angular momentum
    for (double rho : {0.9, 0.5}) {
        for (bool st : {false, true}) {
            const auto t0 = std::chrono::steady_clock::now();
            const SpinResult r = spin(64, 20, rho, st, false);
            char tag[64];
            std::snprintf(tag, sizeof tag, "rho_inf %.1f %s", rho, st ? "start()" : "exact rates");
            print_spin(tag, 64, 20, r, seconds_since(t0));
        }
    }
    {
        const auto t0 = std::chrono::steady_clock::now();
        const SpinResult r = spin(128, 20, 0.9, true, false);
        print_spin("rho_inf 0.9 start()", 128, 20, r, seconds_since(t0));
    }
}

int main(int argc, char** argv) {
    rd::start_process();
    const char* ref = argc > 1 ? argv[1] : "tests/ref_rotating_beam.txt";
    const auto t0 = std::chrono::steady_clock::now();
    part_a();
    part_b(ref);
    part_c();
    part_d();
    part_e();
    std::printf("%s (%.1f s)\n", failed ? "SOME CHECKS FAILED" : "ALL CHECKS PASSED", seconds_since(t0));
    return failed ? 1 : 0;
}
