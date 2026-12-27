/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * engine.hpp - engine models of an input deck (@ENGINE_MODEL_DEFINITION) and the analyses of an engine alone
 * (analysis types ENGINE_FILE and ENGINE_PERFORMANCE). The keywords are described in doc/INPUT.md.
 *
 * An engine model describes the components of a gas-turbine engine with maps of the efficiency form
 * (gas/engine_model.hpp). The engine element of the multibody model (@ENGINE_DEFINITION) and the engine analyses use
 * it by its name through the engine file text written from it, so both give the results of the same engine written
 * to a file by an ENGINE_FILE analysis and read from there. The one exception is a power taken off a spool: the file
 * holds its torque at the reference speed, and ENGINE_PERFORMANCE takes the power at the speed of each state.
 *
 * ENGINE_PERFORMANCE finds steady states of an engine at flight conditions (every altitude with every Mach number):
 * at given fuel flows, at the fuel flow at which the first of a set of limits is met and at fractions of that fuel
 * flow, or at the fuel flow at which a spool with a given speed has no net torque. The speed of each spool is given,
 * or found from zero net torque (a free spool). The corrected fuel flow range of the two searches refers to sea level
 * static on a standard day and is scaled with delta sqrt(theta) of the total state of the free stream (ratio of
 * specific heats 1.4).
 */
#pragma once

#include <functional>
#include <map>
#include <memory>
#include <string>
#include <vector>

#include "deck/internal.hpp"
#include "gas/engine_model.hpp"

namespace rd {
namespace deck {

// engine model of the deck: the engine file text written from it, the names of its spools and the powers [W] taken off
// them at the speed of each steady state (0: none)
struct EngineModelText {
    std::string text;
    std::vector<std::string> spools;
    std::vector<double> offtake_power;
};

// analysis of an engine alone
struct EngineStudy {
    std::string label;                 // source of the engine in messages
    std::string text;                  // engine file text of an engine model (empty: the engine is read from a file)
    gas::EnginePtr engine;
    std::vector<std::string> spools;   // names (engine file: 1, 2, ...)
    // ENGINE_PERFORMANCE
    std::vector<double> omega;         // spool speeds [rad/s]; of a free spool: first value of the iteration
    std::vector<bool> free_spool;
    std::vector<double> offtake_power;  // powers [W] taken off the spools of an engine model (empty: engine file)
    std::vector<gas::Flight> flights;
    std::vector<double> fuel_flows;    // given fuel flows [kg/s]; empty: limits, or a balanced spool
    int balanced = -1;                 // spool with a given speed whose net torque is zero (-1: none)
    std::vector<gas::Limit> limits;
    std::vector<std::string> limit_names;
    double wf_lo = 0.0, wf_hi = 0.0;   // corrected fuel flow range of the search [kg/s]
    bool auto_range = false;           // range from the compressor map: it starts at the first steady state in it
    std::vector<double> fractions;     // fractions of the limiting fuel flow, in decreasing order
    int scan = 16;                     // steps of the scan of the range
};

// Steady states of a gas path against the maps of its compressors and turbines, which are continued linearly outside
class MapUse {
public:
    explicit MapUse(const gp_engine* e);
    void add(const gp_result& g);  // a steady state
    int states() const { return states_; }
    struct Exit {
        std::string component, where;  // where: the farthest states, in words
        int states = 0;                // states outside the map
        bool always = false;           // no state has a corrected speed of the map
        std::string hint;              // for a speed below half of the lowest or above twice the highest of the map
    };
    std::vector<Exit> exits() const;  // the maps with states outside

private:
    struct Map {
        int comp, states = 0, speeds = 0;  // states outside, and those of them outside in the speed
        double nc[2], be[2], low = 0.0, high = 0.0;  // corrected speeds [rpm]: ends of the map, farthest states
        bool ends = false;
        std::string name;
    };
    std::vector<Map> maps_;
    int states_ = 0;
};

// engine model of one @ENGINE_MODEL_NAME item
gas::EngineModel read_engine_model(const detail::Named& n, const detail::Params& P);

// options of an analysis of type ENGINE_FILE or ENGINE_PERFORMANCE from its properties
std::shared_ptr<const EngineStudy> read_engine_study(detail::Props& p, const Block& owner, const std::string& type,
                                                     const detail::Params& P,
                                                     const std::map<std::string, EngineModelText>& models);

// ENGINE_PERFORMANCE: column names; the text column (name of the limit) stands before column text_at (-1: none)
std::vector<std::string> engine_columns(const EngineStudy& s, int& text_at);
// runs the analysis: row receives the values of each result row and the text of its text column; returns the number
// of rows whose status is not zero
int engine_performance(const EngineStudy& s, detail::Log& log,
                       const std::function<void(const std::vector<double>&, const std::string&)>& row);

}  // namespace deck
}  // namespace rd
