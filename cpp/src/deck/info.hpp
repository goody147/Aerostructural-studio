/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * info.hpp - what a deck tells about itself: its title and description, the inputs that a user may change, and the
 * results and graphs that show its outcome (@INFORMATION, @RESULT_DEFINITION, @GRAPH_DEFINITION in doc/INPUT.md).
 * These blocks are optional and do not change the analyses. The report of a run (ui/report.hpp) and the page of the
 * program (ui/server.hpp) show them.
 *
 * A text can be given in several languages: @TITLE holds the text for all languages, and @TITLE_KO its Korean version.
 */
#pragma once

#include <map>
#include <string>
#include <vector>

#include "deck/deck.hpp"

namespace rd {
namespace deck {

// text by its language: "" for the text without a language, "ko", "de", ...
typedef std::map<std::string, std::string> Texts;

// parameter of the deck that a user is invited to change
struct InputInfo {
    std::string name, unit;
    Texts label;
};

// one number taken from a column of a result file
struct ResultInfo {
    enum Kind { LAST, FIRST, MAXIMUM, MINIMUM, MEAN, AMPLITUDE };
    std::string name, where, file, column, unit;
    Texts label;
    Kind kind = LAST;
    double scale = 1.0;
    // rows whose first column lies in this range (no range: all rows); with last > 0 the rows of the last part of it
    bool ranged = false;
    double x0 = 0.0, x1 = 0.0, last = 0.0;
    int row = 0;  // the value of this row, counted from 1 (0: not given)
    bool reaching = false;  // the result is the value of the first column where the column first reaches this level
    double level = 0.0;
    // the value of the parameter of a parameter study for which the result is given; not given: one result for each
    // value. The rows above are those of one value, and their first column is that behind the parameter
    bool of_study_value = false;
    double study_value = 0.0;
    // published or measured value to compare with, in the unit of the result
    bool compared = false;
    double reference = 0.0;
    Texts source;
};

struct PointsInfo {
    Texts label;
    std::vector<double> x, y;
};
struct CurveInfo {
    std::vector<PointsInfo> points;  // published or measured points of the curve, in the units of the axes
    std::string file;  // "": the file of the graph
    std::string column;
    Texts label;
    double scale = 1.0;
};
// curves of the columns of one result file against another of its columns
struct GraphInfo {
    std::string name, where, file, x;
    Texts title, xlabel, ylabel;
    double xscale = 1.0;
    std::vector<CurveInfo> curves;
    bool xlog = false, ylog = false, xranged = false, yranged = false;
    double x0 = 0.0, x1 = 0.0, y0 = 0.0, y1 = 0.0;
};

struct DeckInfo {
    Texts title, description;
    double run_time = 0.0;  // approximate duration of a run [s], 0: not given
    int threads = 0;        // number of threads that the deck suggests, 0: not given
    std::vector<InputInfo> inputs;
    std::vector<ResultInfo> results;
    std::vector<GraphInfo> graphs;
};

// the information blocks among the top-level blocks of a deck; params are its parameters, which the numbers of these
// blocks may use. Throws Error with the location in the deck
bool is_info(const std::string& key);  // keyword of an information block
DeckInfo read_info(const std::vector<Block>& blocks, const std::map<std::string, double>& params);

}  // namespace deck
}  // namespace rd
