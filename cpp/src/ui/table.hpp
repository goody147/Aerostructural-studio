/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * table.hpp - result file (CSV with a header row) in memory, by columns.
 */
#pragma once

#include <string>
#include <vector>

namespace rd {
namespace ui {

struct Table {
    struct Column {
        std::string name;
        bool numeric = true;            // every entry is a number (nan for an empty one)
        std::vector<double> values;     // of a numeric column
        std::vector<std::string> text;  // of another column
    };
    std::string name;  // name of the file without its extension
    size_t rows = 0;
    std::vector<Column> columns;
    int find(const std::string& column) const;  // index of the column, -1 if there is none
    // values of a numeric column, nullptr if there is none with this name
    const std::vector<double>* numbers(const std::string& column) const;
    std::string cell(size_t row, size_t column, int digits = 6) const;
};

// throws std::runtime_error if the file cannot be read or its rows do not have the length of the header
Table read_table(const std::string& path);

// The files of a parameter study begin with the column of the parameter: the rows of each of its values, without this
// column. Empty if the first column is another one
struct StudyPart {
    double value = 0.0;
    Table table;
};
std::vector<StudyPart> study_parts(const Table& t, const std::string& parameter);
bool starts_with(const std::string& s, const std::string& head);
bool ends_with(const std::string& s, const std::string& tail);

}  // namespace ui
}  // namespace rd
