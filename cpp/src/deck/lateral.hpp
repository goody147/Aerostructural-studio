/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * lateral.hpp - lateral model and its analyses from the blocks of an input deck, and their result files.
 *
 * A deck defines a lateral model when it holds one of the keywords of that model (materials, profiles, shafts, point
 * bodies, disks, links, unbalances); the keywords of the multibody model are then not allowed. Parameters, sensors,
 * analyses and the parameter study use the common keywords. The keywords are described in doc/INPUT.md.
 *
 * Result folder: log.txt and, per analysis,
 *   CAMPBELL            <name>_campbell.csv (one row per speed and mode) and, with orders, <name>_crossings.csv; with
 *                       orders of the spin speed of a body, <name>_shaft_crossings.csv
 *   MODE_SHAPES         <name>_modes.csv and <name>_shapes.csv
 *   UNBALANCE_RESPONSE  <name>.csv (one row per speed); with unbalances whose forces have several frequencies,
 *                       <name>_1x_<body>.csv per frequency and <name>_total.csv in its place
 *   FREQUENCY_RESPONSE  <name>.csv (one row per frequency)
 *   CRITICAL_SPEEDS     <name>_critical_speeds.csv, <name>_peaks.csv and <name>_maxima.csv
 *   RUNUP               <name>_history.csv (one row per sample), <name>_curves.csv (one row per speed bin) and
 *                       <name>_run.csv (one row of numbers of the run)
 *   NONLINEAR_RUNUP     the files of RUNUP and <name>_static.csv (one row per link with a nonlinear law)
 *   THERMAL_BOW, THERMAL_STEADY   the files listed in deck/thermal.hpp
 *   MULTIBODY_DECK      <name>.rdk: the model as blocks of a multibody deck (deck/mbdeck.hpp)
 *   MODEL_DATA          <name>_bodies.csv, <name>_nodes.csv, <name>_segments.csv, <name>_disks.csv and
 *                       <name>_links.csv: masses, mesh and coefficients of the model
 * With a parameter study, every row starts with the parameter value.
 */
#pragma once

#include <limits>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "deck/mbdeck.hpp"
#include "deck/run.hpp"
#include "deck/study.hpp"
#include "deck/thermal.hpp"
#include "lat/analysis.hpp"
#include "lat/nonlinear.hpp"

namespace rd {
namespace deck {

// true if the blocks hold a keyword of the lateral model
bool is_lateral(const std::vector<Block>& blocks);

struct LatAnalysis {
    enum Type { CAMPBELL = 0, MODE_SHAPES, UNBALANCE_RESPONSE, FREQUENCY_RESPONSE, CRITICAL_SPEEDS, RUNUP,
                NONLINEAR_RUNUP, THERMAL_BOW, THERMAL_STEADY, MULTIBODY_DECK, THERMAL_STUDY, MODEL_DATA };
    std::string name, where;
    Type type = CAMPBELL;
    std::vector<double> speeds;  // CAMPBELL, UNBALANCE_RESPONSE, CRITICAL_SPEEDS; thermal: bowed rotor (optional)
    double speed = 0.0;          // MODE_SHAPES, FREQUENCY_RESPONSE, MODEL_DATA
    lat::EigenOptions eigen;     // CAMPBELL, MODE_SHAPES
    double wmax = std::numeric_limits<double>::infinity();
    bool shares = false;
    // CAMPBELL: crossings of the forward branches with the order lines
    std::vector<double> orders;
    // and with the lines order x |spin speed of a body|: body name and orders
    std::vector<std::pair<std::string, std::vector<double>>> shaft_orders;
    bool refine = true;
    double min_fwd = 0.5, xtol = 0.0;  // xtol also CRITICAL_SPEEDS (refined peaks)
    // MODE_SHAPES: with whirl (+1 or -1), only the mode of that direction nearest to order x speed
    int whirl = 0;
    double order = 1.0;
    // responses
    std::vector<int> unbalances;  // UNBALANCE_RESPONSE and the run-ups
    bool refine_peaks = false;    // UNBALANCE_RESPONSE: further speeds at the peaks
    // UNBALANCE_RESPONSE: the unbalances grouped by the frequency of their forces, and the body of the first
    // unbalance of each group
    std::vector<std::vector<int>> components;
    std::vector<std::string> component_names;
    std::vector<double> freqs;    // FREQUENCY_RESPONSE: excitation frequencies
    lat::Ref at;
    lat::Direction dir = lat::DIR_Y;
    std::vector<lat::Output> outputs;  // responses, CRITICAL_SPEEDS and the run-ups
    // CRITICAL_SPEEDS
    std::vector<lat::CriticalCase> cases;
    lat::CriticalOptions crit;
    // RUNUP and NONLINEAR_RUNUP (time step, samples and end time of both in nonlinear.dt, nonlinear.every and end)
    lat::SpinProfile profile;
    double end = std::numeric_limits<double>::quiet_NaN();  // NaN: the last time of the schedule
    lat::NonlinearOptions nonlinear;
    double unbalance_scale = 1.0;
    bool start_static = true;  // NONLINEAR_RUNUP: start from the equilibrium at rest
    lat::CurveOptions curves;
    std::vector<std::string> curve_shafts;  // bodies with a synchronous curve of their own
    int history_every = 1;     // rows of the history file: every so many samples (0: no file)
    ThermalOptions thermal;    // THERMAL_BOW, THERMAL_STEADY and THERMAL_STUDY
    StudyOptions study;        // THERMAL_STUDY
    MbDeckOptions mbdeck;      // MULTIBODY_DECK
};

struct LatDeck {
    lat::Model model;
    Profiles profiles;
    std::map<std::string, lat::ShaftGeometry> geometry;  // of the shafts whose segments come from a profile
    ThermalDeck thermal;  // thermal model of the rotor at rest (optional)
    std::vector<LatAnalysis> analyses;
    std::vector<std::pair<std::string, double>> params;  // in the order of definition
    std::vector<std::pair<std::string, double>> points;  // quantities of the operating points (deck/points.hpp)
    std::string study_param;                             // parameter study: name and values
    std::vector<double> study_values;
    std::vector<std::string> notes;                      // remarks on the model for the log
};

// line of a remark for the log and the screen: "note: ..." or "warning: ..."
inline std::string remark(const std::string& note) {
    return note.compare(0, 9, "warning: ") == 0 ? note : "note: " + note;
}

// throws Error with the location in the deck. overrides replace the values of parameters defined in the deck;
// expressions replace their expressions and may use the parameters that the deck defines above the one replaced.
LatDeck build_lateral(const std::vector<Block>& blocks, const std::map<std::string, double>& overrides = {},
                      const std::map<std::string, std::string>& expressions = {});

// runs the analyses of a lateral deck (called by run_blocks)
RunSummary run_lateral(const std::vector<Block>& blocks, const std::string& deck_name, const RunOptions& opt);

}  // namespace deck
}  // namespace rd
