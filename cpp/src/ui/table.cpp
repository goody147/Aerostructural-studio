/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * table.cpp - result files in memory (table.hpp).
 */
#include "ui/table.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <stdexcept>

#include "ui/folders.hpp"

namespace rd {
namespace ui {

bool starts_with(const std::string& s, const std::string& head) { return s.compare(0, head.size(), head) == 0; }
bool ends_with(const std::string& s, const std::string& tail) {
    return s.size() >= tail.size() && s.compare(s.size() - tail.size(), tail.size(), tail) == 0;
}

int Table::find(const std::string& column) const {
    for (size_t i = 0; i < columns.size(); ++i)
        if (columns[i].name == column) return int(i);
    return -1;
}
const std::vector<double>* Table::numbers(const std::string& column) const {
    const int i = find(column);
    return i < 0 || !columns[size_t(i)].numeric ? nullptr : &columns[size_t(i)].values;
}
std::string Table::cell(size_t row, size_t column, int digits) const {
    const Column& c = columns[column];
    if (!c.numeric) return c.text[row];
    if (!std::isfinite(c.values[row])) return "";
    char b[40];
    std::snprintf(b, sizeof b, "%.*g", digits, c.values[row]);
    return b;
}

std::vector<StudyPart> study_parts(const Table& t, const std::string& parameter) {
    std::vector<StudyPart> parts;
    if (parameter.empty() || t.columns.size() < 2 || !t.columns[0].numeric || t.columns[0].name != parameter)
        return parts;
    for (size_t i = 0, e; i < t.rows; i = e) {
        const double v = t.columns[0].values[i];
        for (e = i + 1; e < t.rows && t.columns[0].values[e] == v; ++e) {}
        StudyPart p;
        p.value = v;
        p.table.name = t.name;
        p.table.rows = e - i;
        for (size_t j = 1; j < t.columns.size(); ++j) {
            const Table::Column& c = t.columns[j];
            Table::Column q;
            q.name = c.name;
            q.numeric = c.numeric;
            if (c.numeric) q.values.assign(c.values.begin() + long(i), c.values.begin() + long(e));
            else q.text.assign(c.text.begin() + long(i), c.text.begin() + long(e));
            p.table.columns.push_back(q);
        }
        parts.push_back(p);
    }
    return parts;
}

Table read_table(const std::string& path) {
    const std::string s = file_text(path);
    Table t;
    t.name = stem(path);
    std::vector<std::string> cells;
    size_t k = 0;
    int line = 0;
    while (k < s.size()) {
        ++line;
        cells.clear();
        std::string c;
        bool quoted = false;
        for (; k < s.size() && (quoted || s[k] != '\n'); ++k) {
            if (s[k] == '"') quoted = !quoted;
            else if (s[k] == ',' && !quoted) cells.push_back(c), c.clear();
            else if (s[k] != '\r') c += s[k];
        }
        ++k;
        cells.push_back(c);
        if (cells.size() == 1 && cells[0].empty()) continue;
        if (t.columns.empty()) {
            t.columns.resize(cells.size());
            for (size_t i = 0; i < cells.size(); ++i) t.columns[i].name = cells[i];
            continue;
        }
        if (cells.size() != t.columns.size())
            throw std::runtime_error(path + ":" + std::to_string(line) + ": expected " +
                                     std::to_string(t.columns.size()) + " values, found " +
                                         std::to_string(cells.size()));
        for (size_t i = 0; i < cells.size(); ++i) t.columns[i].text.push_back(cells[i]);
        ++t.rows;
    }
    for (Table::Column& c : t.columns) {
        bool any = false;
        for (const std::string& x : c.text) {
            if (x.empty()) {
                c.values.push_back(std::numeric_limits<double>::quiet_NaN());
                continue;
            }
            char* end = nullptr;
            c.values.push_back(std::strtod(x.c_str(), &end));
            if (*end != '\0') {
                c.numeric = false;
                break;
            }
            any = true;
        }
        if (c.numeric && !any && t.rows > 0) c.numeric = false;
        if (c.numeric) c.text.clear();
        else c.values.clear();
    }
    return t;
}

}  // namespace ui
}  // namespace rd
