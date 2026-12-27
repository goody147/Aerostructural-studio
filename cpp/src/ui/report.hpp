/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * report.hpp - report of a run: one HTML file with the key results, a picture of the model, graphs and tables. The
 * file holds its data, style and script, so it opens in any browser without the program and without a network.
 *
 * The graphs and results that the deck defines (@GRAPH_DEFINITION, @RESULT_DEFINITION) come first. For every analysis
 * the report chooses further graphs from the type of the analysis and of the sensors: a Campbell diagram with its
 * order lines, the response of each kind of output against the speed, the curves of a run-up, the bow against time,
 * and the sensors of a time analysis grouped by unit. Lengths are shown in m, mm or micrometers after their size,
 * angles in degrees and speeds in rpm. Long curves are reduced for the display to the smallest and largest value of
 * each interval; the result files keep every point.
 */
#pragma once

#include <memory>
#include <string>
#include <vector>

#include "deck/describe.hpp"

namespace rd {
namespace ui {

struct ReportInput {
    std::shared_ptr<const deck::DeckView> view;
    std::string deck;         // file name of the deck
    std::string folder;       // results folder
    double seconds = 0.0;     // duration of the run
    bool model_only = false;  // a report of the model without results
};

// value of a result that the deck defines; ok is false if its file, column or rows do not exist
struct ResultValue {
    double value = 0.0;
    bool ok = false;
    // the reason, or a remark on a value: an extreme that belongs to the start of a time analysis, a factor that does
    // not fit the unit
    std::string message;
    // in a parameter study, without @STUDY_VALUE: the values of the parameter and the result for each (nan: none)
    std::vector<double> parameter, values;
};
// with a parameter study, the numbers of @SCALE, @RANGE and the other keywords are those of each value of the parameter
std::vector<ResultValue> result_values(const deck::DeckView& view, const std::string& folder);

std::string report_json(const ReportInput& in);  // data of the report
// writes <folder>/report.html, and <folder>/results.csv with the results that the deck defines. Return value: the
// messages of these results
std::vector<std::string> write_report(const ReportInput& in);

}  // namespace ui
}  // namespace rd
