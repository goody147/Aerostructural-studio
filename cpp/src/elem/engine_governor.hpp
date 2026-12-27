/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * engine_governor.hpp - engine elements (rdengine_core with the gas-path library) and speed governors
 * (rdgovernor_core) in the multibody core. The assembly is in mb/model.cpp.
 *
 * Both cores work with the angular velocities w and spatial rotation increments psi (dR = [dpsi x] R) of their
 * attached nodes and with their own states q (spool speeds and shaft twists of an engine; integral, filter and
 * actuator states of a governor). The model holds the states as unknowns after the joint multipliers; their equations
 * share their indices and read r = q' - rhs (the cores return R = rhs - q', so r = -R). Engine moments on the nodes
 * enter the node balance as applied moments (r -= R). Node columns use the chain rule of the gear meshes:
 * dR/d dthhat = JQ J_l(dthhat) + JV dW and dR/d dthhat' = JV J_l(dthhat), with w = J_l(dthhat) dthhat'.
 *
 * All equations of both elements are balance-type equations: they are evaluated at the generalized-alpha point, and
 * their time inputs (fuel flow, flight state, accessory torques, reference speed) at its time t_alpha. The a frame is
 * the reference of the "global" quantities of the cores; the engine core receives its angular velocity (Model::wa)
 * for the gyroscopic moments of geared and internal spools on the casing.
 *
 * An engine with a start time applies no loads before it and holds its states (EngineElem::start, compared with
 * t_alpha). In a static solution (Model::hold_states) engines and governors hold their states and engines apply no
 * loads: their equations have no solution at rest (a governor reaches its reference speed only in motion).
 *
 * Coupling: an engine may take its fuel flow from the output of a governor (fuel_gov). The Jacobian then holds
 * dR/dy = dR/dT dT/dWf dWf/dy, with dT/dWf from the gas-path tangent (gp_tangent) and dWf/dy = 1 (0 when the
 * governor's output limit acts).
 *
 * Copies of a model share the loaded engine file and copy the warm start of the gas-path iteration.
 */
#pragma once

#include <array>
#include <functional>
#include <limits>
#include <memory>
#include <string>
#include <vector>

#include "elem/rdengine_core.h"
#include "elem/rdgovernor_core.h"

namespace rd {

struct EngineElem {
    mutable rdengine::Engine core;           // spool specification (core.P), engine file and gas-path warm start
    std::shared_ptr<gp_engine> gp;           // owner of core.gp, shared by copies
    std::string path;                        // engine file
    std::vector<int> nodes;                  // model node of each attached-node slot of core.P (casing included)
    std::function<double(double)> Wf;        // fuel flow [kg/s] against time (null: zero)
    std::function<double(double)> alt;      // pressure altitude [m] (null: sea level)
    std::function<double(double)> mach;     // flight Mach number (null: zero)
    std::function<double(double)> dT;       // temperature offset from the standard day [K] (null: zero)
    std::array<std::function<double(double)>, GP_MAXSPOOL> Qacc;  // accessory torque per spool [N m]
    int fuel_gov = -1;                       // governor whose output is the fuel flow (replaces Wf)
    double start = -std::numeric_limits<double>::infinity();  // time from which the element acts
    int dof = -1;

    EngineElem() = default;
    EngineElem(const EngineElem&) = default;
    EngineElem& operator=(const EngineElem&) = default;
    ~EngineElem() { core.gp = nullptr; }     // the shared pointer frees the engine file
};

struct GovernorElem {
    rdgovernor::Governor core;
    std::vector<int> nodes;                  // speed node, and the reference node if core.P.nnode == 2
    std::function<double(double)> om_ref;   // reference speed [rad/s] against time (null: zero)
    int dof = -1;
};

}  // namespace rd
