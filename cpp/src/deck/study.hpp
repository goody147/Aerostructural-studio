/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * study.hpp - films of the regions of a thermal deck, and the study of the thermal bow over the flow forms and the
 * ranges of the uncertain inputs (analysis type THERMAL_STUDY). The keywords are described in doc/INPUT.md.
 *
 * Inputs and ranges. The natural convection around a rotor at rest is known within ranges only. Each region has, for
 * every input that applies to it, a value and the two ends of a range: the low end gives the weaker and the high end
 * the stronger effect of that input. A position u of an input places all regions inside their ranges at once:
 * u = -1 at the low ends, 0 at the values, +1 at the high ends, linear on each side of the value.
 *
 *   FIRST_HARMONIC          h1 / h0 of the film on the rotor: recommended value and range of the flow form, unless
 *                           the region gives a number, which is then fixed
 *   DEPOSIT_HARMONIC        first harmonic of the heat deposited on the casing ring: the value of the region between
 *                           the recommended ends
 *   AMBIENT_FIRST_HARMONIC  first harmonic of the loss coefficient outside a casing in still air: -0.30 to -0.40
 *   EMISSIVITY              rotor emissivity +- 0.15 inside 0.05 to 0.95; the casing emissivity moves by the same
 *                           amount
 *   SCALE                   factor on the mean convection: 0.75 to 1.30 times the value of the region
 *   AMBIENT_COEFFICIENT     loss coefficient of the casing to the surroundings: 0.5 to 1.5 times the value
 *   CASING_RATIO            casing temperature at the start as a ratio of the rotor excess: +- 0.2 inside 0 to 1
 *                           (regions without a given casing temperature)
 *   DRAFT, DRAFT_GAIN       open gas path: share of the exchange that goes to drawn-in air, from min(0.5, value) to 1,
 *                           and its coefficient factor, from min(1, value) to max(2, value)
 *   CAVITY_EMISSIVITY       emissivity of the closed cavities +- 0.15 inside 0.05 to 0.95
 *
 * Flow forms. A cased rotor (regions with a casing ring) is studied for two film distributions: CELLULAR, the flow in
 * cells in the top sector that measurements and flow solutions show, and STAGNANT_CAP, the upper estimate of a layer
 * of hot gas at rest below the top of the casing. A region may fix one of them. Rotors whose regions have no casing
 * ring have a single form (GAS_NODE or STILL_AIR).
 *
 * Runs of a study, for every form: the run with all inputs at their values (CENTER); two runs per input with that
 * input at its low and at its high end (<input>:LOW, <input>:HIGH); and two runs with every input at the end that
 * gave the smaller or the larger bow in those runs (CORNER:LOW, CORNER:HIGH). The band of the study is the range of
 * the bow over all these runs at each time. With speeds, the synchronous response of the bowed rotor is computed for
 * the run of the largest bow and for the center run of every form, all at the same restart time.
 *
 * Samples. A Latin hypercube sample (core/sample.hpp) places every input with a range at a random position, and
 * chooses the flow form at random when the study has two forms. The largest bow and its time of every sample give
 * the percentiles of the bow and, for every input, two measures of its effect: the rank correlation, and the share
 * of the variance explained by the input alone. One more column of the sample, which no run uses, gives the level
 * of both measures for an input without effect. The samples do not enter the band.
 */
#pragma once

#include <array>
#include <functional>
#include <string>
#include <vector>

#include "deck/thermal.hpp"

namespace rd {
namespace deck {

// value and ends of an input of one region (on false: the input does not apply to the region)
struct StudyRange {
    bool on = false;
    double low = 0.0, value = 0.0, high = 0.0;
    double at(double u) const { return u >= 0.0 ? value + (high - value) * u : value + (value - low) * u; }
};
typedef std::array<StudyRange, N_STUDY_INPUTS> StudyRanges;

// flow forms of the deck, in the order of the runs
std::vector<int> study_forms(const ThermalDeck& t);
// ranges of the inputs of a region for a form of the study, and of a cavity
StudyRanges region_ranges(const ThermalRegion& r, int form);
StudyRange cavity_range(const ThermalCavity& c);
// inputs with a range that is not a single value in a region or a cavity, for any of the forms
std::vector<int> study_inputs(const ThermalDeck& t, const std::vector<int>& forms);

// start temperatures on the spans of the regions and the checks of the regions (called once the deck is read); the
// models of all forms are built once, so that errors stop the run before any analysis
void prepare_study(ThermalDeck& t);
// the deck with the films of its regions and cavities for a form and a point added to its own films
ThermalDeck study_deck(const ThermalDeck& t, int form, const StudyPoint& u);
// remarks on the validity of the film data of the regions at the start temperatures
std::vector<std::string> study_warnings(const ThermalDeck& t);

struct StudyOptions {
    enum Runs { CENTER = 0, ONE_AT_A_TIME, CORNERS };
    Runs runs = CORNERS;
    int samples = 0;             // size of the Latin hypercube sample (0: none)
    unsigned long long seed = 1;
};

struct StudyRun {
    int form = 0;
    std::string label;
    StudyPoint u{};
    ThermalRun r;
};

// one sample: the position of every sampled input, the flow form, and the result of its run
struct StudySample {
    int form = 0;
    StudyPoint u{};
    std::vector<double> uu;  // the sample in [0, 1): one value per sampled input, the flow form (two forms), the dummy
    double peak = 0.0, t_peak = 0.0;
};

// effect of one column of the sample on the largest bow and on its time
struct StudyStatistic {
    std::string name;  // input, FLOW_FORM, or DUMMY (the column without effect)
    double spearman_bow = 0.0, first_order_bow = 0.0, spearman_time = 0.0, first_order_time = 0.0;
};

struct StudyResult {
    std::vector<int> forms, inputs;
    std::vector<StudyRun> runs;         // per form the center and the one-at-a-time runs, then the corners of the forms
    std::vector<int> center;            // run of the center of each form
    // one-at-a-time runs of each form and input (low, high) and corner runs of each form (low, high); -1: not run
    std::vector<std::vector<std::array<int, 2>>> single;
    std::vector<std::array<int, 2>> corner;
    int i_low = 0, i_high = 0;          // runs with the smallest and with the largest bow
    double t_peak_min = 0.0, t_peak_max = 0.0;
    Eigen::VectorXd band_low, band_high;               // range of the bow over all runs at each stored time
    std::vector<Eigen::VectorXd> form_low, form_high;  // and over the runs of each form
    bool has_runup = false;
    double t_restart = 0.0;
    std::vector<int> runup_runs;        // runs with the response of the bowed rotor: i_high, then the centers
    // Latin hypercube sample
    std::vector<int> sample_inputs;
    std::vector<StudySample> samples;
    std::vector<StudyStatistic> statistics;
    std::vector<double> percent, percentile;  // 0, 5, 25, 50, 75, 95 and 100 % of the largest bow of the samples
};

// runs the study; progress receives the number of finished runs and the total (called from one thread at a time)
StudyResult run_study(const lat::System& s, const ThermalDeck& t, const ThermalOptions& o, const StudyOptions& so,
                      const std::vector<double>& speeds, const std::vector<int>& unbalances, int threads,
                      const std::function<void(int, int)>& progress = {});

}  // namespace deck
}  // namespace rd
