/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * mbdeck.hpp - a lateral model written as the blocks of a multibody deck (analysis MULTIBODY_DECK of a lateral deck;
 * doc/INPUT.md).
 *
 * The shafts become beams along the rotor axis, the disks and point bodies rigid bodies, the links springs and the
 * unbalances offsets of mass centers. The file holds parameters, sections, nodes, beams, rigid bodies, springs,
 * initial motions and sensors, and no environment and no analyses: these belong to the deck that includes it.
 *
 *   shaft      one beam per element of the lateral mesh, divided into a number of beam elements; a section per
 *              segment with E Ak, kappa G Ak, G 2 Ik, E Ik, rho A, rho I and rho Ip
 *   link       a spring with the lateral and tilt coefficients at the reference speed, an axial stiffness and, between
 *              two parts that do not turn, a roll stiffness; the relative rotation about the rotor axis is free when
 *              a part turns, and the spring axes then belong to the part that does not turn. A link with an offset
 *              takes the coefficients transferred to its points. With laws, a squeeze film or a contact becomes the
 *              law of the spring beside the linear part that the law names, and a linear law adds its coefficients.
 *   unbalance  U / m of the disk or point body at its station, as the offset of the mass center, times a parameter
 *   spin       an initial motion per turning part: its speed ratio times the parameter of the reference speed, or the
 *              spin speed of its table at the reference speed
 *   drive      optional: per turning part a node on a revolute joint with the prescribed angle of the part, joined to
 *              the first station of the part by a torsional spring; with a spin-up time the parts start at rest
 *              and the joints turn them up to their speeds
 */
#pragma once

#include <string>
#include <vector>

#include "lat/system.hpp"

namespace rd {
namespace deck {

struct MbDeckOptions {
    double speed = 0.0;      // reference speed
    int subdivisions = 1;    // beam elements per element of the lateral mesh
    bool laws = false;       // nonlinear laws of the links in place of their linear coefficients
    double k_axial = 1e9;    // axial stiffness of every link
    double k_roll = 1e6;     // roll stiffness of a link between two parts that do not turn
    std::string prefix;      // put before every name
    Eigen::Vector3d origin = Eigen::Vector3d::Zero();        // position of x = 0
    Eigen::Matrix3d axes = Eigen::Matrix3d::Identity();      // columns: the x, y and z axes of the lateral model
    std::string ground_node;  // node of the including deck in place of the ground
    bool drive = false;
    double k_drive = 1e5;     // torsional stiffness between a drive and its part
    double spin_up = 0.0;     // with a drive: time in which the parts are turned up from rest; 0: they start turning
    bool spatial = false;     // the beams have their momenta in the axes of the analysis frame (@MOMENTA {SPATIAL})
};

// Text of the blocks. notes receives remarks for the log. Throws std::runtime_error for a model that the multibody
// deck cannot hold.
std::string multibody_deck(const lat::System& s, const MbDeckOptions& o, const std::string& title,
                           std::vector<std::string>& notes);

}  // namespace deck
}  // namespace rd
