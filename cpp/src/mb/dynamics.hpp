/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * dynamics.hpp - linearized modes, consistent initial rates, generalized-alpha time integration and energy.
 *
 * Linearized modes. About a static or steady state the equations read D y' + K y = 0 with K = dr/dy and D = dr/dy'.
 * D is singular (compatibility equations and node unknowns have no rates), so the finite eigenvalues s of
 * (K + s D) phi = 0 are obtained from the eigenvalues nu of E^T (K + sigma D)^-1 D E, where E selects the unknowns
 * whose rates appear in the equations: s = sigma - 1/nu. modes() forms this matrix and computes all its eigenvalues;
 * modes_sparse() applies it to vectors and computes the eigenvalues nearest to the shift.
 *
 * Steady spin. A rotor that turns in the analysis frame is not at rest: its rotation increments grow and the
 * components of its momenta in section axes turn. For parts that are symmetric about their spin axes the equations
 * are constant in time in perturbations that do not turn with the parts: the virtual rotation dpsi in a-frame axes and
 * the vectors of the section in a-frame axes. A perturbation that is constant in this sense has, at a state with zero
 * rotation increments, the rates
 *   d(dth)' = -(1/2) w x d(dth),   dP' = -w_m x dP,   dH' = -w_m x dH,
 * with w the angular velocity of the element or node relative to the a frame and w_m = R^T w its components in
 * section axes (dth = J_l^-1(dth) dpsi and P = R^T p turn against the spin). With the matrix A of these rates the
 * perturbation equations read D z' + (K + D A) z = 0 with constant matrices, and the eigenvalues of this pair are those
 * of the whirl in the analysis frame (steady_spin = true below). Momenta in a-frame axes (those of rigid bodies, and
 * those of beams that have them) need no term, and those of rigid bodies in body axes turn as P and H. The section
 * forces F and M of a beam with structural damping turn as P and H in the section frame
 * (their rates enter the equations only with that damping). A part that is not symmetric about its spin axis
 * has equations that vary with its angle, and the pair then holds the equations at the current angle; spin_state()
 * measures the asymmetry.
 *
 * Time integration. Generalized-alpha for first-order systems (Jansen, Whiting and Hulbert 2000):
 *   y1 = y0 + dt y0' + gamma dt (y1' - y0'),  ya = y0 + alpha_f (y1 - y0),  ya' = y0' + alpha_m (y1' - y0'),
 *   alpha_m = (3 - rho) / (2 (1 + rho)),  alpha_f = 1 / (1 + rho),  gamma = 1/2 + alpha_m - alpha_f.
 * The compatibility equations are enforced at the end of the step (y1) and the other equations at (ya, ya'), so the
 * internal forces in the balance equations are averages of end-of-step values. Evaluating the compatibility at ya
 * would place the displacements of a spinning beam, interpolated along chords, inside their circle and create a strain
 * of order (omega dt)^2 / 8. Rotation increments restart from zero every step (Model::commit).
 */
#pragma once

#include <complex>
#include <vector>

#include "mb/inflow.hpp"
#include "mb/model.hpp"

namespace rd {

struct Modes {
    std::vector<std::complex<double>> s;  // finite eigenvalues, sorted by |Im s| and then Re s
    Eigen::MatrixXcd shape;               // eigenvectors, components at the unknowns listed in rate_dofs
    std::vector<int> rate_dofs;
    int nconv = -1;  // modes_sparse: number of converged eigenpairs (equal to the number requested on success)
    int nops = 0;    // modes_sparse: applications of the operator (one sparse forward and back substitution each)
    int free_motions = 0;  // modes_range: motions with eigenvalues at zero, which are left out of the list
    std::vector<double> growing;  // modes_range: positive real eigenvalues, also left out: motions that grow
};

// sparse K = dr/dy and D = dr/dy' at (y, yd); with steady_spin, K + D A for perturbations that do not turn with
// spinning parts (above). That form needs zero rotation increments in y (a committed state) and throws
// std::runtime_error otherwise.
void linearize(const Model& m, const Vec& y, const Vec& yd, double lam, Eigen::SparseMatrix<double>& K,
               Eigen::SparseMatrix<double>& D, bool steady_spin = false);

// the turning parts of a state with the rates yd: beam elements and rigid bodies whose angular velocity relative to
// the a frame exceeds 1e-6 of the largest one
struct SpinState {
    double speed = 0.0;      // largest angular velocity of an element or a node relative to the a frame
    double asymmetry = 0.0;  // largest relative change of a section or body matrix by a rotation about the spin axis
    int elem = -1, body = -1;  // the beam element or the rigid body with that asymmetry (one of them, or neither)
};
SpinState spin_state(const Model& m, const Vec& yd);
// condition number of K + sigma D with its rows and columns scaled to largest entries of 1: an estimate, infinity if
// the matrix cannot be factorized. Its product with the rounding unit is the order of the relative errors that the
// eigenvalues below have from the shift. Near 1e16 the shift is at an eigenvalue to working precision, as the shift
// zero for a model with a part that turns freely, and the eigenvalues are wrong by percents or more.
double shift_condition(const Model& m, const Vec& y, const Vec& yd, double lam, std::complex<double> sigma,
                       bool steady_spin = false);
// shift for the eigenvalues below: zero if the condition number at zero is below 1e10, otherwise the first of
// -10^(k/2), k = 0 to 8, with a condition number below 1e8, or the one with the least. condition returns the number
// at this shift.
double regular_shift(const Model& m, const Vec& y, const Vec& yd, double lam, bool steady_spin, double& condition);
// all finite eigenvalues from the dense matrix E^T (K + sigma D)^-1 D E (run time of order n^3; small models); with
// linearly dependent rate columns of D, on the column space of D (no spurious eigenvalues of infinite ones). The values
// that roundoff makes of the infinite eigenvalues of joints are recognized with one step of the inverse iteration each
// and left out, here and in modes_sparse.
Modes modes(const Model& m, const Vec& y, const Vec& yd, double lam, double sigma = 0.0, bool steady_spin = false);
// the nev eigenvalues s nearest to the shift sigma (complex shifts allowed): the nev eigenvalues nu of largest
// magnitude of the operator E^T (K + sigma D)^-1 D E, from a Krylov-Schur iteration (Stewart 2002) in complex
// arithmetic with ncv basis vectors (0: max(2 nev + 20, 40), at most the number of rate unknowns). K + sigma D is
// factorized once by a sparse LU; every operator application is one sparse mat-vec and one forward and back
// substitution. A Ritz pair (nu, x) is accepted when its residual |A x - nu x| is below tol |nu|. The result has the
// form of modes() for these eigenvalues; nconv < nev reports an iteration that did not converge in maxit restarts.
Modes modes_sparse(const Model& m, const Vec& y, const Vec& yd, double lam, int nev,
                   std::complex<double> sigma = 0.0, int ncv = 0, double tol = 1e-12, int maxit = 300,
                   bool steady_spin = false);
// the eigenvalues with imaginary parts between w0 and w1 (0 <= w0 < w1; those that are real up to rounding are left
// out), sorted by frequency, one of each conjugate pair. Up to dense_max rate unknowns they are taken from all
// eigenvalues; above, from the nearest to a shift at the middle of the range, whose number is doubled until the circle
// around the shift through the farthest one has 1.25 times the half width of the range as its radius (modes whose decay
// rate or growth rate exceeds 0.75 of that half width can lie outside it). sigma returns the shift, computed the number
// of eigenvalues from which the modes are taken and dense the solver. The real eigenvalues that are positive are those
// of growing motions: with the dense solver all of them up to 1000 w1, otherwise those inside the circle.
Modes modes_range(const Model& m, const Vec& y, const Vec& yd, double lam, double w0, double w1, bool steady_spin,
                  std::complex<double>& sigma, int& computed, bool& dense, int dense_max = 400);

// rates that satisfy the equations with rate terms at (y, lam), in the least-squares sense; returns the residual
// norm of that solve (zero for a consistent state). One linear solve from zero rates; models with engines, governors
// or rotary loads, whose residuals depend nonlinearly on node angular velocities, add Newton iterations on the rates.
// Up to dense_max rate unknowns the solves are column-pivoting QR of the dense rate matrix; above, a sparse LU of an
// augmented system that gives the rates of least norm. Where the rate system is rank-deficient (rates alternating from
// element to element in beams), the two solves return different rates that both satisfy it; GenAlpha::start takes the
// free part from two short steps.
// The rates of the section forces of beams with structural damping are left at zero: the equations that contain
// rates do not determine them, and they are zero at rest and in a rigid motion of each connected part.
// free_rates, if given, holds rates that the equations can leave free (the angular velocity of a beam node whose
// only rate terms are those of a spring that reads it from the state): the solve starts from them in place of zero
// and adds its correction, so the part that the equations do not determine stays as given.
// The rates of the unknowns listed in fixed, if given, are not solved and stay as free_rates gives them (zero without
// free_rates), and the equations of these unknowns are left out of the solve: the velocities of a beam node without a
// rigid body that a spring reads from the state, and the equilibrium of that node. The equations with rates contain
// such a velocity in the forces of the spring alone, so a solve would give it the value that balances the node at the
// initial time, whatever the motion of the beam. An unbalanced force at the node is taken by the section forces of
// the beam in the first step; in the least-squares solve it would change the rates of other parts.
double consistent_rates(const Model& m, const Vec& y, double lam, Vec& yd, int dense_max = 1000,
                        const Vec* free_rates = nullptr, const std::vector<int>* fixed = nullptr);

class GenAlpha {
public:
    GenAlpha(double dt, double rho_inf);
    double dt, rho, am, af, gm;
    Newton newton;
    // joint reactions (force, moment on node b) at the generalized-alpha point of the last converged step, at the
    // time t_alpha. The multipliers enter the balance equations only there; their end-of-step values are given by
    // lambda_1 = lambda_0 + (lambda_a - lambda_0) / alpha_f and retain any error of the initial multipliers as an
    // oscillation of ratio 1 - 1/alpha_f (undamped for rho_inf = 1), so these are the values to report. With
    // rho_inf = 1 and a start from a moving state, the alpha-point values can still alternate from step to step with
    // an amplitude proportional to dt (rigid bodies with momenta in a-frame axes); the mean of two consecutive values
    // removes the alternation and converges at second order.
    std::vector<Vec6> joint_alpha;
    double t_alpha = 0.0;
    // gear mesh outputs at the same point: the tooth forces that enter the balance equations. The end-of-step values
    // (gear_output at y, yd) differ from them at second order in dt, which matters for a stiff mesh whose center
    // moves on a circle (planet on a carrier): the alpha point lies on the chord, a radial offset of
    // r alpha_f (1 - alpha_f) (Omega dt)^2 / 2 inside the circle, and this offset times sin(alpha) changes the mesh
    // deflection. With rho_inf < 1 the end-of-step rates approximate the rates at t + (alpha_f - alpha_m) dt (see
    // start), which turns the velocity of an orbiting gear by (alpha_m - alpha_f) Omega dt and changes the
    // damping force at first order.
    std::vector<rdgear::Output> gear_alpha;
    // yd + rate_shift: the rates at the end of the last step, or at the state given to start(), at second order in dt
    // (the rates yd of the method belong to the time shifted by (alpha_f - alpha_m) dt); those of the rotations are
    // spatial angular velocities. Empty before the first step or start.
    Vec rate_shift;
    // advance (y, yd) and m.time by one step at the load factor lam_a of the generalized-alpha point; the rotations
    // are committed at the end, so y holds zero rotation increments on return
    NewtonResult step(Model& m, Vec& y, Vec& yd, double lam_a);
    // convert exact initial rates into generalized-alpha rates. The rates of the method approximate the exact rates
    // at t + (alpha_f - alpha_m) dt (Arnold and Bruls 2007); exact rates at t0 excite the stiff modes when rho_inf < 1.
    // The second derivative is taken from one trapezoidal step of length dt |alpha_f - alpha_m| on a copy of the
    // model. With joints, the multipliers in y are first set to values consistent with the initial state (from the
    // same short step) and the rates are corrected for them; otherwise y is unchanged. y must hold zero rotation
    // increments (a committed state). No change for rho_inf = 1. Returns false if a step does not converge.
    // The given rates satisfy the equations, but the equations can leave momentum rates free that alternate from
    // element to element: in a beam with two rigid bodies or more, and in a beam with a damper on a node without a
    // body, whose rate is held (consistent_rates). The motion determines them through the velocities, which the
    // equations contain without their rates. The momentum rates are therefore taken from the chords c of two steps of
    // rho_inf = 1, which do not depend on the given rates: 2 c(dt / 4) - c(dt / 2), at second order in dt, corrected to
    // the solution of the rate equations. They replace the given rates if the difference changes the state of a step by
    // more than the tolerance of the iteration; rates that the equations determine stay as given. Without this a
    // rotor that starts to fall under its weight has an error of first order in dt.
    // fixed, if given, lists the unknowns whose given rates the correction for the multipliers does not change (see
    // consistent_rates).
    bool start(const Model& m, Vec& y, Vec& yd, double lam, const std::vector<int>* fixed = nullptr);
};

// strain energy of the beams and springs, kinetic energy of the beams and rigid bodies (absolute: V and Omega are
// inertial velocities), and potential energy of gravity at the load factor lam (zero at the origin of the a frame)
double strain_energy(const Model& m, const Vec& y);
double kinetic_energy(const Model& m, const Vec& y);
double gravity_energy(const Model& m, const Vec& y, double lam = 1.0);
// linear and angular momentum (about the origin of the a frame) of the beams and rigid bodies, in a-frame components
Eigen::Vector3d linear_momentum(const Model& m, const Vec& y);
Eigen::Vector3d angular_momentum(const Model& m, const Vec& y);

}  // namespace rd
