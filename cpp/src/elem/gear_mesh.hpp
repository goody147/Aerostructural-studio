/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * gear_mesh.hpp - gear mesh between two nodes (equations and options: elem/rdgear_core.h).
 *
 * The mesh core works in global node coordinates: positions x, orientation matrices R, velocities v and angular
 * velocities w, and returns the applied forces and moments Q on both nodes with the Jacobians dQ/d[x, psi] (psi:
 * incremental rotation, delta R = [delta psi x] R) and dQ/d[v, w]. Model::assemble (mb/model.cpp) evaluates it at the
 * generalized-alpha point from the node unknowns of the a frame, x = x0 + uhat, R = C(dthhat) Cref, v = uhat',
 * w = J_l(dthhat) dthhat', and applies the chain rule
 *     dQ/d dthhat = dQ/dpsi J_l(dthhat) + dQ/dw d(J_l(dthhat) dthhat')/d dthhat,   dQ/d dthhat' = dQ/dw J_l(dthhat).
 * The node balance rows receive -Q. The mesh tracks the gear rotation angles and the angle of the center line; they
 * are committed with the node rotations (Model::commit), so the reference orientation of the tracking equals the
 * reference rotation Cref of the node and the increment of a step is the rotation vector dthhat. The core's
 * Jacobian treats the rotation increment as parallel to the gear axis; tilts of the gear within one step enter the
 * tangent with an error of half the tilt increment, which affects only the Newton convergence rate.
 *
 * The a frame is the global frame of the core. The reference axis of the mesh is fixed in the a frame (a turning a
 * frame turns the housing with it); the mesh deformation and its rate are invariant to the motion of the frame.
 * A fixed node is a gear fixed in the a frame (a stationary ring gear, for example).
 */
#pragma once

#include <Eigen/Core>

#include "elem/rdgear_core.h"

namespace rd {

struct GearPair {
    int n1 = -1, n2 = -1;                                    // gear 1 and gear 2 (gear 2 may be the internal gear)
    Eigen::Vector3d axis1 = Eigen::Vector3d::UnitX();       // gear axes in the initial node frames
    Eigen::Vector3d axis2 = Eigen::Vector3d::UnitX();
    rdgear::GearMesh mesh;                                   // parameters (mesh.P), reference and tracked angles
};

}  // namespace rd
