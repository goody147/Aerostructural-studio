/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * loose.hpp - parts that nothing holds, and joints that hold the same motion.
 *
 * A static solution needs a regular matrix K = dr/dy. K is singular if a part can move without a stiffness or a joint
 * that resists it, and if two joints hold the same motion of a part, because the share of each joint is then not
 * determined. loose_parts() finds the null space of K, separates its vectors into motions of the nodes and into
 * reactions without a motion, and writes each motion with as few nodes as possible: a basis in echelon form with
 * respect to the node unknowns, so that two shafts that turn freely give two motions with the nodes of one shaft each.
 * change_to_balance() finds from the same matrix the state near a given one in which the loads are in balance.
 */
#pragma once

#include <vector>

#include "mb/model.hpp"

namespace rd {

struct LooseMotion {
    std::vector<int> nodes;                          // nodes that move, in the order of the model
    bool turns = false;                              // they turn (about axis) or move without turning (along axis)
    bool same_axis = true;                           // the axis holds for all nodes, apart from its sign
    Eigen::Vector3d axis = Eigen::Vector3d::Zero();  // unit vector with a positive largest component
    std::vector<double> speeds;                      // of turning nodes about their common axis, 1 for the fastest
};

struct Loose {
    std::vector<LooseMotion> motions;
    std::vector<std::vector<int>> joints;  // sets of joints whose reactions are not determined
};

// null space of the static equations at the state y with the load factor lam; empty for a regular matrix and for a
// model with more than max_unknowns unknowns (0.2 s for 17,000 unknowns)
Loose loose_parts(const Model& m, const Vec& y, double lam, int max_unknowns = 200000);

// change of the state y, a state at rest, that brings the loads into balance according to the equations linearized at
// y; empty without loads, and if no change balances them, because they turn or move a part that nothing holds
Vec change_to_balance(const Model& m, const Vec& y, double lam);

}  // namespace rd
