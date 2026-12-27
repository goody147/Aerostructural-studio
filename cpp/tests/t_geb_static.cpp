// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026 RotorDyn Studio contributors
//
// t_geb_static.cpp - static checks of the beam element (L = 1, EI = 100, EA = GA = 1e6).
//  (1) Tip moment, planar: circular arc of radius EI/M, compared with the closed form up to a full circle, for 10, 20
//      and 40 elements; Newton iterations per load step; residual history of one step.
//  (2) Torsion beyond 2 pi: GJ = 1, dead tip torque 3 pi (twist 1.5 turns) and dead lateral force 0.1 N, 20 elements,
//      60 load steps; Newton iterations per step; same end state with 15 load steps. If the tip records of the
//      original mixed-form code for the same case are given as the first argument (lines "GEBTIP step iter u1 u2 u3
//      t1 t2 t3"), the tip states are compared at every step that code converged.
#include <cmath>
#include <cstdio>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include "core/process.hpp"
#include "mb/model.hpp"

using namespace rd;
typedef Eigen::Vector3d V;

struct Cantilever {
    Model m;
    int tip = -1;
};

static Cantilever make_cantilever(int n, double GJ, const Vec6& load) {
    Cantilever c;
    const int root = c.m.add_node(V(0, 0, 0));
    c.tip = c.m.add_node(V(1, 0, 0));
    c.m.nodes[root].fixed = true;
    c.m.add_beam(root, c.tip, n, V(0, 1, 0), Section::diagonal(1e6, 1e6, 1e6, GJ, 100.0, 100.0, 1.0, 1e-3, 1e-3));
    c.m.nodes[c.tip].load = load;
    c.m.number();
    return c;
}

static bool failed = false;

static void arc_case(int n, int nsteps, bool print_history) {
    const double EI = 100.0, Mmax = 2.0 * kPi * EI;
    Vec6 load = Vec6::Zero();
    load(5) = Mmax;
    Cantilever c = make_cantilever(n, 100.0, load);
    Eigen::VectorXd y = Eigen::VectorXd::Zero(c.m.ndof), yd = y;
    Newton nw;
    double phi_tip = 0.0;
    int itmax = 0, ittot = 0;
    for (int k = 1; k <= nsteps; ++k) {
        const double lam = double(k) / nsteps;
        NewtonResult res = nw.solve_static(c.m, y, lam);
        if (!res.converged) {
            std::printf("  n %d: no convergence at step %d\n", n, k);
            failed = true;
            return;
        }
        itmax = std::max(itmax, res.iters);
        ittot += res.iters;
        if (print_history && k == nsteps / 2) {
            std::printf("  residual max-norm in step %d (n %d):", k, n);
            for (double r : res.rnorm) std::printf(" %.1e", r);
            std::printf("\n");
        }
        const Node& t = c.m.nodes[c.tip];
        phi_tip += y(t.dof + 5);
        const Eigen::Vector3d u = y.segment<3>(t.dof);
        c.m.commit(y, yd);
        if (k % (nsteps / 4) == 0) {
            const double phi = lam * Mmax / EI, R = EI / (lam * Mmax);
            const V ue(R * std::sin(phi) - 1.0, R * (1.0 - std::cos(phi)), 0.0);
            std::printf("  n %2d  steps %2d  phi/pi %.2f  |u - exact| %.2e  tip angle error %.1e\n", n, nsteps,
                        phi / kPi, (u - ue).norm(), phi_tip - phi);
        }
    }
    std::printf("  n %2d  steps %2d  Newton iterations per step: mean %.2f, largest %d\n", n, nsteps,
                double(ittot) / nsteps, itmax);
}

struct TipRec {
    int iters;
    V u, th;
};

static std::map<int, TipRec> read_reference(const char* path) {
    std::map<int, TipRec> ref;
    std::ifstream f(path);
    std::string line;
    while (std::getline(f, line)) {
        if (line.rfind("GEBTIP", 0) != 0) continue;
        std::istringstream s(line.substr(6));
        int step;
        TipRec r;
        s >> step >> r.iters >> r.u(0) >> r.u(1) >> r.u(2) >> r.th(0) >> r.th(1) >> r.th(2);
        if (s) ref[step] = r;
    }
    return ref;
}

static void twist_case(int nsteps, const std::map<int, TipRec>* ref, V* u_end, Eigen::Matrix3d* C_end) {
    Vec6 load = Vec6::Zero();
    load(2) = 0.1;
    load(3) = 3.0 * kPi;
    Cantilever c = make_cantilever(20, 1.0, load);
    Eigen::VectorXd y = Eigen::VectorXd::Zero(c.m.ndof), yd = y;
    Newton nw;
    double du = 0.0, drot = 0.0;
    int ncmp = 0;
    std::vector<int> its;
    for (int k = 1; k <= nsteps; ++k) {
        const double lam = double(k) / nsteps;
        NewtonResult res = nw.solve_static(c.m, y, lam);
        if (!res.converged) {
            std::printf("  twist: no convergence at step %d\n", k);
            failed = true;
            return;
        }
        its.push_back(res.iters);
        c.m.commit(y, yd);
        const Node& t = c.m.nodes[c.tip];
        const V u = y.segment<3>(t.dof);
        if (ref && ref->count(k) && ref->at(k).iters < 200) {
            const TipRec& r = ref->at(k);
            du = std::max(du, (u - r.u).norm());
            drot = std::max(drot, logmap(Eigen::Matrix3d(t.Cref.transpose() * rotmat(r.th))).norm());
            ++ncmp;
        }
        if (k == nsteps) {
            *u_end = u;
            *C_end = t.Cref;
        }
    }
    std::printf("  steps %d: Newton iterations per step:", nsteps);
    for (size_t i = 0; i < its.size(); ++i) std::printf("%s%d", i % 20 ? " " : "\n    ", its[i]);
    std::printf("\n");
    if (ref)
        std::printf("  against the original code at its %d converged steps: max |du| %.2e m, max rotation "
                    "difference %.2e rad\n", ncmp, du, drot);
}

// tip displacement of the torsion case with n elements after kstop of nsteps load steps
static V twist_state(int n, int nsteps, int kstop) {
    Vec6 load = Vec6::Zero();
    load(2) = 0.1;
    load(3) = 3.0 * kPi;
    Cantilever c = make_cantilever(n, 1.0, load);
    Eigen::VectorXd y = Eigen::VectorXd::Zero(c.m.ndof), yd = y;
    Newton nw;
    for (int k = 1; k <= kstop; ++k) {
        if (!nw.solve_static(c.m, y, double(k) / nsteps).converged) {
            failed = true;
            break;
        }
        c.m.commit(y, yd);
    }
    return y.segment<3>(c.m.nodes[c.tip].dof);
}

static void twist_mesh_study(const std::map<int, TipRec>& ref) {
    const int k = 38;  // twist 1.9 pi, the last step the original code converged
    const V u160 = twist_state(160, 60, k);
    std::printf("(3) mesh study of the torsion case at twist 1.9 pi; reference: 160 elements, u = (%.4e, %.4e, %.4e)\n",
                u160(0), u160(1), u160(2));
    for (int n : {20, 40, 80})
        std::printf("  this element, %3d elements: |u - u_ref| %.2e m\n", n, (twist_state(n, 60, k) - u160).norm());
    if (ref.count(k)) std::printf("  original code, 20 elements: |u - u_ref| %.2e m\n", (ref.at(k).u - u160).norm());
}

int main(int argc, char** argv) {
    rd::start_process();
    std::printf("(1) tip moment, planar arc up to a full circle\n");
    arc_case(10, 40, false);
    arc_case(20, 40, true);
    arc_case(40, 40, false);
    arc_case(20, 4, false);
    std::printf("(2) torsion to 3 pi with a lateral tip force\n");
    std::map<int, TipRec> ref;
    if (argc > 1) ref = read_reference(argv[1]);
    V u60, u15;
    Eigen::Matrix3d C60, C15;
    twist_case(60, argc > 1 ? &ref : nullptr, &u60, &C60);
    twist_case(15, nullptr, &u15, &C15);
    const double ang = logmap(Eigen::Matrix3d(C60.transpose() * C15)).norm();
    std::printf("  end state, 60 vs 15 load steps: |du| %.2e m, rotation difference %.2e rad\n", (u60 - u15).norm(),
                ang);
    std::printf("  tip displacement at 3 pi: (%.6e, %.6e, %.6e); twist about x from C: %.6f rad mod 2 pi\n", u60(0),
                u60(1), u60(2), std::atan2(C60(2, 1), C60(1, 1)));
    twist_mesh_study(ref);
    std::printf("%s\n", failed ? "SOME CHECKS FAILED" : "ALL CASES CONVERGED");
    return failed ? 1 : 0;
}
