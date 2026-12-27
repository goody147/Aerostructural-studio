/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * nonlinear.hpp - run-up of a lateral model with local nonlinear laws on links (squeeze-film dampers, contact).
 *
 * Equation in the fixed frame with the prescribed speed Omega(t) of the reference rotor:
 *   M q'' + (C + Omega G) q' + K q = f_g + f_u(t) + sum_j B_j F_j(d_j, d_j', t, Omega).
 * d_j = B_j^T q holds the lateral coordinates (y, z) of point a of link j relative to its point b, at the point where
 * the link acts; F_j is the force of the law on point a. M, C, G and K belong to the linear part: the model in which
 * every link with a law has the linear coefficients that the law names (its own, none, or others). f_g is the weight
 * and f_u the unbalance force (lat/runup.hpp). Bodies with a spin table add their gyroscopic matrices times their spin
 * speeds, and links with a power law add their coefficients at the current speed; both are projected on the basis.
 *
 * Reduction. The unknowns are reduced to the undamped modes of the linear part at standstill below a cut-off
 * frequency (FREE), or to the modes with the unknowns of the laws held, together with one constraint mode per held
 * unknown (FIXED, Craig-Bampton). To these are added the static deflections K^-1 f under the force pairs of the laws,
 * under the weight and under unit forces at the unbalance stations (or at given points), made orthogonal to the modes.
 * The basis is orthonormal with respect to M, and K is diagonal in it. FULL takes every mode. C and G are projected in
 * full. When the lowest eigenvalue of the linear part lies below 1e-9 of its largest (a part that no link holds to
 * the ground has rigid-body modes; very stiff parts give the same ratio), the static deflections are computed with
 * K + (2 pi x 1 Hz)^2 M. In the basis FREE they are made orthogonal to the modes of the basis, so that this changes
 * them by less than (1 Hz / cut-off frequency)^2.
 *
 * Time integration. Newmark's method with average acceleration on the reduced model. In every step the forces of the
 * laws are solved by Newton's method on the 2 m link coordinates, condensed through the inverse of the step matrix
 * S = I / (beta dt^2) + gamma / (beta dt) (C + Omega G) + K, with a Jacobian from finite differences (increment scaled
 * to 1e-4 of the relative velocity, because the force of a pi film has a kink at zero squeeze velocity), an increment
 * of at most 0.05 of the length scale of each law per iteration and a line search on the norm of the residual. The
 * tolerance is newton_tol times the smallest length scale. S is inverted again when the speed has changed by
 * refactor_domega since the last inversion.
 *
 * Checks of every run: the energy balance (kinetic and strain energy against the work of the external forces, of the
 * linear damping and of the laws; exact without links whose coefficients depend on speed and with a symmetric
 * stiffness matrix), and the number of steps in which Newton's method did not converge.
 */
#pragma once

#include <memory>
#include <string>
#include <vector>

#include "lat/runup.hpp"

namespace rd {
namespace lat {

struct NonlinearOptions {
    enum Reduction { FREE = 0, FIXED, FULL };
    Reduction reduction = FREE;
    double w_cut = 6.283185307179586476925 * 5000.0;  // modes below this frequency [rad/s] enter the basis
    double gravity[2] = {0.0, -9.81};                 // acceleration along y and z
    bool has_static_refs = false;                     // false: the unbalance stations
    std::vector<Ref> static_refs;                     // points of the unit forces of the static deflections
    double speed_ref = 0.0;                           // reference speed at which K and C of the basis are taken
    double newton_tol = 1e-9;
    int newton_maxit = 60;
    double refactor_domega = 0.05;  // [rad/s]; 0: at every step in which the speed has changed
    double dt = 0.0;
    int every = 1;                  // a sample every so many steps
    std::vector<int> angle_bodies;  // bodies of the system whose angles are recorded
};

struct NonlinearResult {
    std::vector<double> t, speed, angle;
    std::vector<std::vector<double>> body_angle;  // per body of NonlinearOptions::angle_bodies
    Eigen::MatrixXd Q, V, A;  // samples x reduced unknowns
    Eigen::MatrixXd F;        // samples x 3 m: per law the force (y, z) on point a and the normal force of the contact
    // samples x 4: kinetic and strain energy minus its value at the start, work of the external forces, energy
    // dissipated by the linear damping, work of the laws
    Eigen::MatrixXd E;
    Eigen::VectorXd Nf;       // per sample interval, the largest residual of the steps without convergence
    long nstep = 0;
    int nit_max = 0, nfail = 0;
    double newton_residual_fail_max = 0.0;
    double energy_residual = 0.0;  // largest imbalance relative to the largest of the three works
    bool energy_exact = true;
};

class NonlinearModel {
public:
    // unbalances: indices into model.unbalances; scale multiplies their values. Throws std::runtime_error for an
    // invalid model and for a mass matrix that is not positive definite.
    NonlinearModel(const Model& model, const std::vector<int>& unbalances, double scale, const NonlinearOptions& o);
    NonlinearModel(const NonlinearModel&) = delete;
    NonlinearModel& operator=(const NonlinearModel&) = delete;

    const NonlinearOptions opts;
    Model lin;                    // the linear part
    std::unique_ptr<System> sys;  // of lin
    int m = 0, nr = 0, n_modes = 0;
    std::vector<int> nl_links;    // index of the model link of each law
    std::vector<int> kinds;       // 1 squeeze film, 2 contact, 3 linear
    Eigen::MatrixXd P;            // m x 16: parameters of the laws
    Eigen::VectorXd lsc;          // length scales
    Eigen::MatrixXd T;            // unknowns of the model x reduced unknowns
    Eigen::MatrixXd Kr, Cr, Gr, Br, Pu;  // Kr and Cr without the coefficients of the power laws
    Eigen::VectorXd fg, U, ph;
    std::vector<int> ub;          // body of each unbalance
    std::vector<double> rg;       // speeds of the tables of the linear part
    std::vector<Eigen::MatrixXd> KrT, CrT;
    std::vector<Eigen::MatrixXd> GrT;       // reduced gyroscopic matrices of the bodies with a spin table
    std::vector<int> pw_links;              // links of the linear part with a power law
    std::vector<Eigen::MatrixXd> KrP, CrP;  // and their reduced coefficients for the scale 1
    bool symmetric = true;        // false: K has a skew part (cross-coupled stiffness)
    std::vector<std::string> notes;

    // equilibrium at rest under the weight: reduced unknowns, link coordinates (2 m) and, per law, the force (y, z)
    // on point a and the normal force of the contact. A film gives no force at rest; a journal that reaches its bore
    // rests on it. Throws std::runtime_error if the linear part has rigid-body modes or the iteration fails.
    struct Static {
        Eigen::VectorXd q, x;
        Eigen::MatrixXd f;  // m x 3
    };
    Static static_state() const;
    // link coordinates (m x 2) at rest under the weight with the forces of all laws off
    Eigen::MatrixXd link_free_displacement() const;
    // eccentricity ratio of law j for the link coordinates (y, z); NaN for a law without a clearance
    double eccentricity(int j, double y, double z) const;

    // Integrates from 0 to T (NaN: the last time of the schedule). The start is q0 and v0 if given, else the
    // equilibrium at rest (start_static) or zero.
    NonlinearResult run(const SpinProfile& p, double T, bool start_static, const Eigen::VectorXd* q0 = nullptr,
                        const Eigen::VectorXd* v0 = nullptr, const Progress& progress = nullptr) const;

    // F:<link> of a link with a law is the force on its point b of the linear part and of the law together
    Records records(const NonlinearResult& r, const std::vector<Output>& outputs) const;
    // the outputs of lat::default_outputs and, per law, R:, L: and (with a clearance) N: and E:
    std::vector<Output> default_outputs() const;
    int law_of_link(int link) const;  // -1 if the link has no law
};

// force (fy, fz) of a law on point a and the normal force of its contact; d and v relative to point b
void law_force(int kind, const double* p, double dy, double dz, double vy, double vz, double om, double& fy,
               double& fz, double& fn);

// kind and parameter list (16 values) of a law for law_force and elem/bearing_law.hpp, and the length scale of its
// coordinates; what names the link in the error message. Throws std::runtime_error for a squeeze film without a
// positive clearance, radius, length and viscosity.
void law_parameters(const Law& w, const std::string& what, int& kind, double* p, double& length);

}  // namespace lat
}  // namespace rd
