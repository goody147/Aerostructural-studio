/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * steady.hpp - states of a model whose rotors or wings have vortex wakes (elem/wake.hpp): the steady state, and the
 * wakes at the start of a time analysis.
 *
 * The nodes of a steady wake lie on the paths of the air relative to its line, which contain the velocities that all
 * wakes and lines induce. The paths and the state of the model are found in turn: the state with the wakes at their
 * places (the induced velocities are linear in the circulations, so the lift and the velocities it induces are solved
 * together by Newton's method), and then the paths in the velocities of these wakes. The iteration ends when no node
 * moves by more than tol times the length of its line, or when the largest change of a circulation has been below
 * load_tol for five iterations: the trailing vortices far from the lines can wind around each other without an end
 * state (a long wake, a small core radius) and then change the velocities at the lines very little. When the largest
 * change of five iterations is not below nine tenths of that of the five before, the nodes move by a smaller part of
 * the way (down to a tenth), and the change of a circulation is divided by that part. No node moves by more than 0.3
 * of the length of its line in one iteration.
 */
#pragma once

#include "mb/dynamics.hpp"
#include "mb/model.hpp"

namespace rd {

struct WakeIteration {
    double tol = 1e-8;         // input: largest change of a node of the wakes, relative to the length of its line
    double load_tol = 1e-5;    // input: largest change of a circulation, relative to the largest circulation
    int maxit = 300;           // input
    int iterations = 0;
    double change = 0.0, load_change = 0.0;  // of the last iteration
    bool converged = true;
    bool inflow = true;        // at the start of a time analysis: the inflow equations of the rotors are satisfied
};

// Newton::solve_static with the steady wakes of the rotors and wings, whose lines are at rest in the a frame. Wakes
// that exist (an earlier load step) are the starting point; without lifting lines with a wake the function is
// solve_static. The iterations of the result are those of all solutions; it has not converged when the wakes have not
NewtonResult solve_steady(Newton& nw, Model& m, Vec& y, double lam, WakeIteration* info = nullptr);

// wakes and inflow unknowns at the start of a time analysis from the motion in y, with the other unknowns held
// (solve_inflow): the wakes of lines that have moved with their present velocities for all time, steady in the axes
// of each line. When lines move relative to each other no such state exists, and the iteration, which then takes the
// wakes in their present positions, need not converge. Returns false if solve_inflow fails
bool start_wakes(Model& m, Vec& y, double lam, WakeIteration* info = nullptr);

}  // namespace rd
