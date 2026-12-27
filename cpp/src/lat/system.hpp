/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * system.hpp - mesh and global matrices of a lateral model.
 *
 * Equation of motion in the fixed frame at the reference spin speed Omega:
 *   M q'' + (C(Omega) + Omega G) q' + K(Omega) q = f.
 * G is skew-symmetric and holds the polar inertia of each turning body times its speed ratio. A body with a spin table
 * adds its own gyroscopic matrix times its spin speed at Omega (damping()). K and C depend on Omega only through links
 * with speed tables or power laws.
 *
 * Shaft element: Timoshenko bending stiffness with the shear parameter phi = 12 EI / (kappa G A L^2), consistent
 * Euler-Bernoulli translational mass, and the rotary inertia rho I L / 2 and the polar inertia rho Ip L / 2 lumped at
 * each end node. The two bending planes (v, tz) and (w, b) have the same element matrices.
 */
#pragma once

#include <complex>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

#include <Eigen/Sparse>

#include "lat/model.hpp"

namespace rd {
namespace lat {

typedef Eigen::SparseMatrix<double> SpMat;
typedef Eigen::SparseMatrix<std::complex<double>> SpMatC;

// matrix entries summed in the order of the calls
class Accumulator {
public:
    explicit Accumulator(int n = 0) : cols_(n) {}
    void add(int i, int j, double v) {
        if (v != 0.0) cols_[j][i] += v;
    }
    SpMat sparse() const;

private:
    std::vector<std::map<int, double>> cols_;
};

// element matrices of one bending plane on (v1, t1, v2, t2)
void beam_element(double EI, double kGA, double m, double rI, double L, Mat4& K, Mat4& M);

// node positions from x0 to x1: all stations and, in each interval between them, max(1, round(length / h)) equal
// elements. Positions are rounded to 1e-10.
std::vector<double> grid(double x0, double x1, double h, const std::vector<double>& stations);

// error of a harmonic solution at the resonance of a mode without damping, where the response has no limit
struct NoLimit : std::runtime_error {
    using std::runtime_error::runtime_error;
};

class System {
public:
    // The model must stay alive and unchanged while the system is used. Throws std::runtime_error for an invalid
    // model (Model::validate) and for a point that has no node.
    explicit System(const Model& model, double tol_station = 1e-9);

    const Model& model;
    int nnode = 0, n = 0;  // n = 4 nnode
    // bodies: the shafts in model order, then the point bodies
    std::vector<std::string> body_name, body_role;
    std::vector<double> body_spin;            // speed ratio; not a number for a body with a spin table
    std::vector<SpinTable> body_table;        // empty for a body with a speed ratio
    std::vector<std::vector<int>> body_nodes;  // global node numbers
    std::vector<std::vector<double>> body_x;
    std::vector<int> node_body;
    std::vector<double> node_x;
    // constant parts: K0 and C0 without the links whose coefficients depend on the speed, G of the bodies with a
    // speed ratio
    SpMat M, K0, C0, G;
    std::vector<int> table_bodies;  // bodies with a spin table
    std::vector<SpMat> Gt;          // and their gyroscopic matrices for a unit spin speed

    int body(const std::string& name) const;
    int node(const Ref& r) const;
    int dof(const Ref& r, int a) const { return NDOF * node(r) + a; }
    bool speed_dependent() const { return !dyn_links_.empty(); }
    // true if the body has a speed ratio that is not zero or a spin table
    bool turns(int body) const { return !body_table[body].empty() || body_spin[body] != 0.0; }
    // spin speed of a body at the reference speed
    double spin(int body, double speed) const;
    // stiffness and damping matrices at the reference speed; without with_power the coefficients that power laws of
    // links give are left out
    void KC(double speed, SpMat& K, SpMat& C, bool with_power = true) const;
    // C plus the gyroscopic matrices of all turning bodies at the reference speed
    SpMat damping(const SpMat& C, double speed) const;
    // solution of (K + i w (C + speed G) - w^2 M) Q = f; throws NoLimit at the resonance of a mode without damping
    Eigen::VectorXcd solve_harmonic(double w, double speed, const Eigen::VectorXcd& f) const;
    // u_a - u_b of a link in [v, w, tz, b] at the point where the link acts
    Eigen::Vector4cd link_rel(const Link& l, const Eigen::VectorXcd& Q) const;

private:
    double tol_;
    Accumulator K0acc_, C0acc_;
    std::vector<int> dyn_links_;
    void link4(Accumulator& K, Accumulator& C, const Link& l, double speed, bool with_power = true) const;
};

}  // namespace lat
}  // namespace rd
