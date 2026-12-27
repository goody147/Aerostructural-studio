/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * balance.hpp - static equilibria of parts that only the loads hold, and the stability of an equilibrium.
 *
 * A pendulum or a hinged blade has no stiffness in the position in which it is drawn. In an equilibrium its weight or
 * the motion of the frame gives it one. Newton's method does not see this stiffness at the start: it can turn such a
 * part by several radians in one iteration and then end on the wrong side of the hinge, or in an equilibrium that is
 * not stable, such as a pendulum above its hinge. stable_balance() finds the equilibrium that the model reaches when it
 * is released at rest and creeps under the loads. Each step solves the equations of motion with the rates
 * (y1 - y0) s from a state at rest in the frame,
 *   (K + s D) dy = -r,   which is (K_x + s^2 M) dx = f(x0) for the displacements x with the forces f,
 * and starts the next one at rest again. The model thus moves along the forces, which reduces the potential of the
 * loads in each step. The rate s limits the rotation of a step and becomes small near the equilibrium, where the step
 * is one of Newton's method.
 */
#pragma once

#include "mb/model.hpp"

namespace rd {

// motions without oscillation that grow from the state of rest y: the positive real eigenvalues of the equations of
// motion, the largest first, among the `low` eigenvalues nearest to zero and, with up to 2000 unknowns that have rates,
// up to four times the largest magnitude of these. y must be an equilibrium with a regular static matrix. Empty as well
// if the eigenvalue iteration fails
struct Growth {
    std::vector<double> rates;  // [1/s]
    Eigen::MatrixXd shapes;     // one column for each rate: change of the state
};
Growth growing_motions(const Model& m, const Vec& y, double lam, int low = 6);

// largest rotation of a node between two states [rad], or displacement divided by the size of the model
double largest_move(const Model& m, const Vec& a, const Vec& b);

// the stable equilibrium that the model reaches from the state `start` (above), with its iterations added to res.
// false, with y and res unchanged, if there is none: the model does not come to rest, or a motion remains that nothing
// holds. A state that is an equilibrium already is not left, also if it is not stable. low: see growing_motions
bool stable_balance(Newton& nw, const Model& m, const Vec& start, Vec& y, double lam, int low, NewtonResult& res);

}  // namespace rd
