// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026 RotorDyn Studio contributors
/*
 * inflow.hpp - induced velocities of the rotors with a momentum model or with the finite-state wake of Peters and He
 * at the start of an analysis.
 */
#pragma once

#include "mb/model.hpp"

namespace rd {

// Start values for the rotors whose inflow unknowns are all zero, from the loads at the state y and the load factor
// lam. The equations of the momentum models also have solutions without a physical meaning, such as an annulus whose
// air turns with the blades and does not pass through the disk, and they have no derivative at zero induced velocity
// in still air. Newton's method from zero can end in such a solution, or fail, when the air speed is small. The start
// values are close to the solution that is nearest to zero:
//   uniform    root of the momentum equation of the disk
//   annulus    root of the axial equation of each annulus without swirl, then swirl and axial velocity by turns
//   Peters-He  the uniform state from axial momentum theory for the thrust at zero induced velocity
// With dynamic stall the loads are those of the airfoil tables. at_rest: the blades are at rest in the a frame, and
// the momenta of their beams get the values of this motion where they are zero. in_step: the state is the start of the
// iteration of a time step, and the states of a wake of Peters and He, which have rates, are left as they are.
void start_inflow(const Model& m, Vec& y, double lam, bool at_rest, bool in_step = false);

// inflow unknowns of the rotors that satisfy their equations at the state y, the other unknowns held (start_inflow,
// then a Newton iteration on the inflow unknowns alone); for a time analysis that starts from initial conditions.
// Dynamic stall states are solved with them, at zero rates: the steady values at the state y. The states of a wake of
// Peters and He are steady, too, but those whose harmonic is a multiple of the number of blades are steady in axes
// that turn with the rotor: the loads of equal blades have only these harmonics, and they turn with the blades.
// Returns false if the iteration does not converge (y then holds the last iterate). No change without rotors.
bool solve_inflow(const Model& m, Vec& y, double lam);

// Induced velocities of the momentum models after an update dy of Newton's method. The first update of a step can
// change the velocities of stiff blades by more than their motion in the step, and the induced velocities that belong
// to such an iterate can lead to the solution without throughflow. An annulus, or the disk of the uniform model, whose
// induced velocities have changed by more than 2 percent of the largest air speed of its blade sections (without the
// induced velocities, at the state y after the update) gets the solution of its own equations at the state y, sought
// from the values of the state y0 at the start of the iteration, then from zero; without a solution it stays as it is.
// The changes are added to y and returned in d. Returns false if there are none.
bool correct_inflow(const Model& m, const Vec& y0, const Vec& dy, double lam, Vec& y, Vec& d);

// sets the inflow unknowns of the momentum models and of the wakes of Peters and He to zero, so that the next solution
// begins with start_inflow
void clear_inflow(const Model& m, Vec& y);

}  // namespace rd
