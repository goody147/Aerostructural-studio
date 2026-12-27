/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * bow.hpp - shaft bow of the lateral model: a thermal or residual curvature as an equivalent load, the static bow on
 * the supports, and the synchronous response of a bowed rotor.
 *
 * Curvature load. A beam element whose stress-free shape has the curvature kappa (v'' = kappa in the plane considered,
 * constant over the element) has the equivalent nodal load
 *
 *   f_e = EI kappa [0, -1, 0, +1]   on (v1, t1, v2, t2).
 *
 * The bending curvature of the element integrates to t2 - t1, so that the load does not depend on the shear
 * parameter, and the stress-free parabola solves K_e q = f_e. For a temperature field T(y, z) on the section,
 * kappa_y = -(integral of alpha E T y dA) / (integral of E y^2 dA): a section hotter at +y bends convex toward +y.
 *
 * Static bow on the supports: K q_b = f. On two supports the stress-free shape is placed on the bearing line; with
 * more supports the bearings have reactions.
 *
 * Bowed rotor in rotation. The shaft stiffness acts on the deflection measured from the stress-free bowed shape
 * q_free, which is fixed in the rotor and turns with it. Because K_shaft q_free = f,
 *
 *   M q'' + (C + Omega G) q' + K q = Re(F exp(i w t)),  w = |ratio| Omega,  s = sign of the speed ratio,
 *   F = c on the y-plane unknowns and -i s c on the z-plane ones,  c = f_y + i s f_z:
 *
 * the bow acts as a rotating force of constant amplitude, which does not grow with Omega^2. The response at a
 * vanishing speed is the static bow; far above the critical speed it tends to zero. For the deflection relative to
 * the slowly rotated bow the same equation is the response to the unbalance distribution m(x) q_b(x).
 */
#pragma once

#include <complex>
#include <memory>
#include <string>
#include <vector>

#include "lat/analysis.hpp"
#include "lat/system.hpp"

namespace rd {
namespace lat {

// bending stiffness EI of every element of a shaft (the segment at the middle of the element, as in the assembly)
std::vector<double> element_EI(const System& s, int body);

// Equivalent nodal load of a stress-free curvature of a shaft, one value per element: v'' = kappa_y in the x-y plane
// (unknowns v, tz), w'' = kappa_z in the x-z plane (unknowns w, b). An empty vector is no curvature in that plane.
Eigen::VectorXd curvature_load(const System& s, int body, const std::vector<double>& kappa_y,
                               const std::vector<double>& kappa_z);

// Static deflections K q = f at the reference speed with one factorization for all loads. The constructor throws
// std::runtime_error when K is singular (a body without a path to the ground).
class StaticSolver {
public:
    explicit StaticSolver(const System& s, double speed = 0.0);
    Eigen::VectorXd solve(const Eigen::VectorXd& f) const;

private:
    struct Data;
    std::shared_ptr<Data> d_;
};
// one static deflection
Eigen::VectorXd static_solve(const System& s, const Eigen::VectorXd& f, double speed = 0.0);

// lateral mass attributed to each node of a body: row sums of the y block of M
std::vector<double> lumped_masses(const System& s, int body);

// unbalance distribution equivalent to the bow q for the response relative to the bowed line: U_i = m_i (v_i + i w_i)
struct EquivalentUnbalance {
    std::vector<double> x, m;
    std::vector<std::complex<double>> U;
    std::complex<double> U_total;
    double U_abs_sum = 0.0;
};
EquivalentUnbalance equivalent_unbalance(const System& s, const Eigen::VectorXd& q, int body);

// Complex synchronous force of a rotor-fixed curvature load f. Its y-plane and z-plane parts are the components of the
// bow along the rotor axes that lie along y and z at the time 0 and turn with the body, forward for a positive speed
// ratio and backward for a negative one. With the phase 0 the bow therefore has, at the time 0, the position it has
// at rest. The phase [rad] turns the bow about the axis in the direction in which the body turns, as the phase of an
// unbalance does. The bowed bodies must have one common speed ratio that is not zero, which ratio receives.
Eigen::VectorXcd bow_force(const System& s, const Eigen::VectorXd& f, double phase, double& ratio);

// Steady synchronous response of the bowed rotor at the given reference speeds: the rotating force K q_free = f and
// the listed mass unbalances. The result is the absolute whirl amplitude, which equals the static bow at rest.
Response bow_response(const System& s, const std::vector<double>& speeds, const Eigen::VectorXd& f,
                      double phase = 0.0, const std::vector<int>& unbalances = {});

// response relative to the rotating static bow q_bow: what a proximity probe shows after the compensation of the
// slow-roll signal. ratio is the speed ratio of the bowed bodies; its sign gives the direction in which the bow
// turns. At rest the relative response of a bow alone vanishes if the supports are isotropic and the rotor has no
// more than two of them; other supports deform a bowed rotor differently in each angular position.
Eigen::MatrixXcd relative_response(const Response& r, const Eigen::VectorXd& q_bow, double phase = 0.0,
                                   double ratio = 1.0);

struct Clearance {
    std::string name;
    double x = 0.0, clearance = 0.0;
};
struct Margin {
    std::string name;
    double x = 0.0, bow = 0.0, clearance = 0.0, margin = 0.0, ratio = 0.0;
};
// remaining radial clearance at the given positions for the bow (v, w) at the stations x, smallest margin first
std::vector<Margin> clearance_margins(const std::vector<double>& x, const std::vector<double>& v,
                                      const std::vector<double>& w, const std::vector<Clearance>& clearances);

}  // namespace lat
}  // namespace rd
