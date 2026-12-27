/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * info.cpp - title, inputs, results and graphs that a deck defines for its users (info.hpp).
 */
#include "deck/info.hpp"

#include "deck/internal.hpp"

#include <algorithm>

namespace rd {
namespace deck {

using namespace detail;

namespace {

// text of one string in quotes, or of several strings one after another, which a single space then separates
std::string joined(const Block& b) {
    std::string s;
    bool space = false;
    for (const std::string& v : values(b)) {
        for (char c : v) {
            if (c == '"' || std::isspace(static_cast<unsigned char>(c))) {
                space = true;
            } else {
                if (space && !s.empty()) s += ' ';
                space = false;
                s += c;
            }
        }
        space = true;
    }
    return s;
}

// takes the texts of the keyword key and those with a language, key_KO, out of the blocks
Texts texts(Props& p, const Group* g, const std::string& key) {
    Texts t;
    if (const Block* b = p.get(key)) t[""] = joined(*b);
    if (!g) return t;
    for (const Block& b : g->children) {
        const size_t n = key.size();
        if (b.key.size() != n + 3 || b.key.compare(0, n, key) != 0 || b.key[n] != '_') continue;
        std::string lang;
        for (size_t i = n + 1; i < b.key.size(); ++i)
            lang += char(std::tolower(static_cast<unsigned char>(b.key[i])));
        t[lang] = joined(*p.get(b.key));
    }
    return t;
}

double finite(const Block& b, const Params& P) {
    const double v = num(b, P);
    if (!std::isfinite(v)) fail(b, "expected a finite value");
    return v;
}

std::string file_name(const Block& b) {  // result file: a name without a folder, with or without .csv
    std::string s = word(b);
    if (s.size() > 4 && upper(s.substr(s.size() - 4)) == ".CSV") s.resize(s.size() - 4);
    if (!valid_name(s)) fail(b, "expected the name of a result file");
    return s;
}

struct Reader {
    const Params& P;
    DeckInfo& d;
    bool study;  // the deck has a parameter study

    // a deck and the files that it includes may each have such a block: the last title, description, run time and
    // number of threads apply, and the inputs of all blocks are kept in their order
    void information(const Block& blk) {
        if (blk.groups.size() != 1 || (!blk.groups[0].has_blocks && !blk.groups[0].values.empty()))
            fail(blk, "expected { @TITLE {text} ... }");
        Props p(blk, &blk.groups[0], {"INPUT"});
        const Texts title = texts(p, &blk.groups[0], "TITLE");
        const Texts description = texts(p, &blk.groups[0], "DESCRIPTION");
        if (!title.empty()) d.title = title;
        if (!description.empty()) d.description = description;
        if (const Block* b = p.get("RUN_TIME")) {
            d.run_time = finite(*b, P);
            if (!(d.run_time >= 0.0)) fail(*b, "expected a time in seconds");
        }
        if (const Block* b = p.get("THREADS")) {
            d.threads = integer(*b, P);
            if (d.threads < 1 || d.threads > 256) fail(*b, "expected a number from 1 to 256");
        }
        for (const Block* b : p.all("INPUT")) {
            if (b->groups.empty() || b->groups.size() > 2 || b->groups[0].has_blocks || b->groups[0].values.size() != 1)
                fail(*b, "expected {parameter} { @LABEL {text} ... }");
            const Group* g = b->groups.size() == 2 && b->groups[1].has_blocks ? &b->groups[1] : nullptr;
            InputInfo x;
            x.name = b->groups[0].values[0];
            if (!P.count(x.name)) fail(*b, "the deck has no parameter '" + x.name + "'");
            for (const InputInfo& other : d.inputs)
                if (other.name == x.name) fail(*b, "'" + x.name + "' is given twice");
            Props q(*b, g);
            x.label = texts(q, g, "LABEL");
            if (const Block* u = q.get("UNIT")) x.unit = joined(*u);
            q.done();
            d.inputs.push_back(x);
        }
        p.done();
    }

    void results(const Block& blk) {
        for (const Named& n : named_items(blk, "RESULT_NAME")) {
            Props p(*n.block, n.props);
            ResultInfo r;
            r.name = n.name;
            r.where = n.block->where();
            for (const ResultInfo& other : d.results)
                if (other.name == r.name) fail(*n.block, "result defined twice");
            r.file = file_name(p.need("FILE_NAME"));
            r.column = joined(p.need("COLUMN"));
            r.label = texts(p, n.props, "LABEL");
            if (const Block* b = p.get("UNIT")) r.unit = joined(*b);
            if (const Block* b = p.get("SCALE")) r.scale = finite(*b, P);
            if (const Block* b = p.get("VALUE")) {
                const std::string k = upper(word(*b));
                bool known = false;
                for (const char* a : {"LAST", "FIRST", "MAXIMUM", "MINIMUM", "MEAN", "AMPLITUDE"})
                    known = known || k == a;
                if (!known)
                    fail(*b, "expected one of LAST, FIRST, MAXIMUM, MINIMUM, MEAN, AMPLITUDE, found '" + word(*b) +
                                 "'. The time at which the column first reaches a value is a result with "
                                 "@REACHED {value} instead of @VALUE");
                r.kind = k == "FIRST"     ? ResultInfo::FIRST
                         : k == "MAXIMUM" ? ResultInfo::MAXIMUM
                         : k == "MINIMUM" ? ResultInfo::MINIMUM
                         : k == "MEAN"    ? ResultInfo::MEAN
                         : k == "AMPLITUDE" ? ResultInfo::AMPLITUDE
                                            : ResultInfo::LAST;
            }
            if (const Block* b = p.get("REACHED")) {
                if (p.get("VALUE")) fail(*b, "give either @VALUE or @REACHED");
                r.reaching = true;
                r.level = finite(*b, P);
            }
            const Block *range = p.get("RANGE"), *last = p.get("LAST_PART");
            if (range && last) fail(*last, "give either @RANGE or @LAST_PART");
            if (range) {
                const std::vector<double> v = nums(*range, P, 2, 2);
                if (!(v[1] >= v[0])) fail(*range, "expected two increasing values");
                r.ranged = true;
                r.x0 = v[0];
                r.x1 = v[1];
            }
            if (last) {
                r.last = finite(*last, P);
                if (!(r.last > 0.0)) fail(*last, "expected a positive length");
            }
            if (const Block* b = p.get("ROW")) {
                if (range || last || r.reaching || p.get("VALUE"))
                    fail(*b, "@ROW takes no @VALUE, @REACHED, @RANGE or @LAST_PART");
                const std::string hint = ". Without @ROW a result is the last value of the column (@VALUE {LAST})";
                if (upper(joined(*b)) == "LAST") fail(*b, "expected the number of a row" + hint);
                r.row = integer(*b, P);
                if (r.row < 1) fail(*b, "the rows are counted from 1" + hint);
            }
            if (const Block* b = p.get("STUDY_VALUE")) {
                if (!study) fail(*b, "the deck has no @PARAMETER_STUDY");
                r.of_study_value = true;
                r.study_value = finite(*b, P);
            }
            if (const Block* b = p.get("REFERENCE")) {
                r.compared = true;
                r.reference = finite(*b, P);
            }
            r.source = texts(p, n.props, "SOURCE");
            if (!r.source.empty() && !r.compared) fail(*n.block, "@SOURCE needs a @REFERENCE");
            p.done();
            d.results.push_back(r);
        }
    }

    PointsInfo points(const Block& b) const {
        if (b.groups.size() != 1 || !b.groups[0].has_blocks)
            fail(b, "expected { @X {values} @Y {values} @LABEL {text} }");
        Props p(b, &b.groups[0]);
        PointsInfo s;
        s.x = nums(p.need("X"), P, 1, 1000);
        s.y = nums(p.need("Y"), P, 1, 1000);
        if (s.x.size() != s.y.size())
            fail(b, std::to_string(s.x.size()) + " values of @X and " + std::to_string(s.y.size()) + " of @Y");
        for (size_t i = 0; i < s.x.size(); ++i)
            if (!std::isfinite(s.x[i]) || !std::isfinite(s.y[i])) fail(b, "expected finite values");
        s.label = texts(p, &b.groups[0], "LABEL");
        p.done();
        return s;
    }

    void graphs(const Block& blk) {
        for (const Named& n : named_items(blk, "GRAPH_NAME")) {
            Props p(*n.block, n.props, {"CURVE"});
            GraphInfo g;
            g.name = n.name;
            g.where = n.block->where();
            for (const GraphInfo& other : d.graphs)
                if (other.name == g.name) fail(*n.block, "graph defined twice");
            g.file = file_name(p.need("FILE_NAME"));
            g.title = texts(p, n.props, "TITLE");
            if (const Block* b = p.get("X")) g.x = joined(*b);
            g.xlabel = texts(p, n.props, "X_LABEL");
            g.ylabel = texts(p, n.props, "Y_LABEL");
            if (const Block* b = p.get("X_SCALE")) g.xscale = finite(*b, P);
            double yscale = 1.0;
            if (const Block* b = p.get("Y_SCALE")) yscale = finite(*b, P);
            if (const Block* b = p.get("LOGARITHMIC")) {
                const std::string k = option(*b, {"X", "Y", "BOTH"});
                g.xlog = k != "Y";
                g.ylog = k != "X";
            }
            if (const Block* b = p.get("X_RANGE")) range(*b, g.x0, g.x1, g.xranged);
            if (const Block* b = p.get("Y_RANGE")) range(*b, g.y0, g.y1, g.yranged);
            const std::vector<const Block*> curves = p.all("CURVE");
            if (curves.empty()) fail(*n.block, "at least one @CURVE is required");
            for (const Block* b : curves) {
                if (b->groups.empty() || b->groups.size() > 2 || b->groups[0].has_blocks ||
                    b->groups[0].values.size() != 1)
                    fail(*b, "expected {column} { @LABEL {text} @SCALE {factor} @FILE_NAME {file} @POINTS {...} }");
                const Group* q = b->groups.size() == 2 && b->groups[1].has_blocks ? &b->groups[1] : nullptr;
                CurveInfo c;
                c.column = b->groups[0].values[0];
                c.scale = yscale;
                Props cp(*b, q, {"POINTS"});
                c.label = texts(cp, q, "LABEL");
                if (const Block* s = cp.get("SCALE")) c.scale = finite(*s, P);
                if (const Block* f = cp.get("FILE_NAME")) c.file = file_name(*f);
                for (const Block* s : cp.all("POINTS")) c.points.push_back(points(*s));
                cp.done();
                g.curves.push_back(c);
            }
            p.done();
            d.graphs.push_back(g);
        }
    }

    void range(const Block& b, double& a, double& e, bool& set) const {
        const std::vector<double> v = nums(b, P, 2, 2);
        if (!(v[1] > v[0])) fail(b, "expected two increasing values");
        a = v[0];
        e = v[1];
        set = true;
    }
};

}  // namespace

bool is_info(const std::string& key) {
    return key == "INFORMATION" || key == "RESULT_DEFINITION" || key == "GRAPH_DEFINITION";
}

DeckInfo read_info(const std::vector<Block>& blocks, const std::map<std::string, double>& params) {
    DeckInfo d;
    bool study = false;
    for (const Block& b : blocks) study = study || b.key == "PARAMETER_STUDY";
    Reader r{params, d, study};
    for (const Block& b : blocks) {
        if (b.key == "INFORMATION") r.information(b);
        if (b.key == "RESULT_DEFINITION") r.results(b);
        if (b.key == "GRAPH_DEFINITION") r.graphs(b);
    }
    return d;
}

}  // namespace deck
}  // namespace rd
