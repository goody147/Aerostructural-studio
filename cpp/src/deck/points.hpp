/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * points.hpp - operating points that define parameters of an input deck: a flight condition
 * (@FLIGHT_POINT_DEFINITION), a steady state of a gas-turbine engine (@ENGINE_POINT_DEFINITION) and a steady state of
 * a propeller (@PROPELLER_POINT_DEFINITION, multibody decks). Every quantity of a point is the parameter
 * <point>_<quantity> of the expressions below its block. The keywords are described in doc/INPUT.md.
 *
 * Propeller point. The propeller of the deck (its sections, airfoils, blades and air) is built alone, on the ground of
 * a frame that turns with it at the given speed, and solved as a STATIC analysis in axial flow. With a target of the
 * thrust, the torque or the power, the pitch is searched from the pitch at which the section at 0.75 R has no angle
 * of attack without induced velocity: in steps of 2 degrees until the quantity passes the target, and then by the
 * secant method inside that interval (Illinois form of the false position), with a model built at every pitch.
 * A run builds its model more than once, so the steady states of a point are stored for the next build with the same
 * propeller, parameters and operating point.
 */
#pragma once

#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "deck/engine.hpp"
#include "deck/internal.hpp"

namespace rd {
namespace deck {

class Points {
public:
    // P: parameters of the deck, to which the points add theirs; values: the quantities of the points in the order of
    // their definition (result file points.csv); notes: notes of the model
    Points(detail::Params& P, std::vector<std::pair<std::string, double>>& values, std::vector<std::string>& notes,
           int threads = 1)
        : P_(P), values_(values), notes_(notes), threads_(threads) {}
    void flight(const Block& definition);
    // models: engine models of the deck that stand above the block
    void engine(const Block& definition, const std::map<std::string, EngineModelText>& models);
    // blocks: the whole deck, with the sections, the airfoils and the propeller of the point
    void propeller(const Block& definition, const std::vector<Block>& blocks);

private:
    void check_name(const detail::Named& n, const char* what);
    void define(const Block& where, const std::string& name, double value);
    detail::Params& P_;
    std::vector<std::pair<std::string, double>>& values_;
    std::vector<std::string>& notes_;
    std::set<std::string> names_;
    int threads_;
};

}  // namespace deck
}  // namespace rd
