/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * run.hpp - analyses of an input deck and their result files.
 *
 * A deck that defines a lateral model is passed on to run_lateral (deck/lateral.hpp); the text below describes the
 * multibody model.
 *
 * The analyses run in the order of the deck on one model. Each starts from the state left by the previous one unless
 * it asks for the initial conditions (the model is then built again) or is the first. The initial conditions are the
 * initial motions, the engine and governor states and consistent rates; a static analysis that starts from them
 * leaves out the initial motions (it starts from rest). A static analysis applies its
 * load factor in equal steps and commits the rotations between steps (large rotations); its last state is left as
 * solved, so a later modal analysis is taken about it. A time analysis that starts from rest or from a static state
 * takes consistent initial rates and, unless switched off, the start procedure of GenAlpha; one that continues a time
 * analysis continues from its rates and its time.
 *
 * Selection (RunOptions::analyses). Only the named analyses run, with the analyses that leave the state from which a
 * named one starts: those before it, back to the last one that starts from the initial conditions. Of these, a modal
 * analysis that continues from another analysis leaves the state as it is and does not run, and neither do the
 * analyses of an engine alone, which do not use the state.
 *
 * Result folder: log.txt (model summary, convergence, eigenvalues) and, per analysis, <name>.csv (sensor values at
 * each load step or output time), <name>_nodes.csv (static analyses: node positions, displacements and rotation
 * vectors), <name>_eigenvalues.csv and <name>_shapes.csv (modes). With a parameter study, every row starts with the
 * parameter value and the rows of all values are collected in the same files.
 *
 * Trim (@TRIM, builder.hpp Trim). The listed parameters x are adjusted until the listed sensor values v of one
 * analysis meet their targets within the tolerances. A value is that of the last load step of a static analysis, that
 * of the last output point of a time analysis or, with an averaging time T, the mean over the output points of the
 * last T seconds (the points after t_end - T, so that a window of a whole number of periods of a periodic response
 * holds whole periods of equally spaced points). Every evaluation of v(x) builds the model with the parameter values
 * and runs all analyses of the deck. The iteration is Newton's method on the parameters scaled by their steps: the
 * sensitivities are forward differences with the steps (one run per parameter) and are then updated from the runs of
 * the iteration (Broyden's update); they are formed again by differences when an iteration lowers the largest ratio of
 * error to tolerance by less than half. A step that raises this ratio is cut in half, up to three times. The result
 * files are those of the last run of the iteration; trim.csv lists the parameters, the sensor values and the largest
 * ratio of error to tolerance of every iteration. With a parameter study the trim is repeated for every value,
 * starting from the trimmed parameters of the value before it. With more than one thread (RunOptions::threads) and no
 * observer, the runs of the sensitivities go on at the same time, those of the first iteration together with the first
 * run; the results and the order of the log are those of one thread.
 */
#pragma once

#include <map>
#include <memory>
#include <string>
#include <vector>

#include "deck/builder.hpp"
#include "mb/dynamics.hpp"

namespace rd {
namespace deck {

struct RunOptions {
    std::string outdir;                       // results folder (empty: no files)
    std::map<std::string, double> overrides;  // parameter values replacing those of the deck
    // expressions replacing those of deck parameters (rotordyn -p); each may use the parameters that the deck defines
    // above the one it replaces
    std::map<std::string, std::string> expressions;
    // analyses to run (rotordyn -a); empty: all. Analyses of the multibody model that leave the state from which a
    // named one starts run as well
    std::vector<std::string> analyses;
    bool verbose = true;                      // progress on standard output
    // threads (Jacobian assembly, runs of a trim, speeds of the lateral analyses, runs of a study)
    int threads = 1;
    bool flush_subnormals = false;            // flush-to-zero during the run (core/fpmode.hpp); rotordyn sets it
                                              // unless --subnormals is given
};

struct DeckView;

// receives every output point (tests compare states through it)
struct Observer {
    virtual ~Observer() = default;
    // static load step (lam), output point of a time analysis (ga set; ga->t_alpha is zero at the start of the
    // analysis) or the state about which modes are taken
    virtual void point(const BuiltModel&, const Analysis&, const Vec& /*y*/, const Vec& /*yd*/, double /*lam*/,
                       const GenAlpha* /*ga*/) {}
    virtual void modes(const BuiltModel&, const Analysis&, const Modes&) {}
};

// summary of a run (for the caller's report)
struct RunSummary {
    int analyses = 0, time_steps = 0, newton_max = 0, at_floor = 0;
    double newton_mean = 0.0, wall = 0.0;
    // trim (of the last value of a parameter study): iterations, runs of the deck, trimmed parameters, sensor values
    int trim_iterations = 0, trim_runs = 0;
    std::vector<double> trim_params, trim_values;
    std::shared_ptr<const DeckView> view;  // what a report shows of the model (deck/describe.hpp)
};

RunSummary run_deck(const std::string& path, const RunOptions& opt, Observer* obs = nullptr);
RunSummary run_blocks(const std::vector<Block>& blocks, const std::string& deck_name, const RunOptions& opt,
                      Observer* obs = nullptr);

// values of the selected components of sensor s at the state (y, yd), time t and load factor lam; ga (may be null)
// supplies the generalized-alpha values of joint reactions and gear meshes after a time step
std::vector<double> sensor_values(const BuiltModel& b, const Sensor& s, const Vec& y, const Vec& yd, double t,
                                  double lam, const GenAlpha* ga);
// column names of a sensor: <sensor>.<component>
std::vector<std::string> sensor_columns(const Sensor& s);

}  // namespace deck
}  // namespace rd
