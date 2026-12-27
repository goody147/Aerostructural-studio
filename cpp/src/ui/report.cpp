/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * report.cpp - report of a run (report.hpp).
 */
#include "ui/report.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>

#include "core/version.hpp"
#include "ui/assets.hpp"
#include "ui/folders.hpp"
#include "ui/json.hpp"
#include "ui/reading.hpp"
#include "ui/table.hpp"

namespace rd {
namespace ui {

using deck::DeckInfo;
using deck::DeckView;
using deck::GraphInfo;
using deck::ResultInfo;
using deck::Texts;

namespace {

const double RPM = 3.14159265358979323846 / 30.0;
const double NaN = std::numeric_limits<double>::quiet_NaN();
const size_t MOST_ROWS = 1200;     // rows of a graph
const size_t MOST_CURVES = 8;      // curves of a graph with a color each
const size_t MOST_GRAPHS = 80;     // graphs of a report
const size_t MOST_TABLE_ROWS = 60;  // a file with more rows is not shown as a table

Texts tx(const std::string& en, const std::string& ko) { return Texts{{"", en}, {"ko", ko}}; }
Texts name_text(const std::string& s) { return Texts{{"", s}}; }

struct Curve {
    Texts label;
    std::vector<double> y;
    int group = -1;     // curves of a group share a color and one entry of the legend
    bool line = false;  // reference line (order line of a Campbell diagram)
    bool points = false;  // published or measured points, drawn without a line
    int of = -1;          // curve to which the points belong, with whose color they are drawn; -1: none
};
struct Mark {
    double x, y;
    std::string unit;
    bool warning = false;  // a point from which a mode is unstable
};
struct Graph {
    std::string id, file;
    Texts title, xlabel, ylabel;
    std::vector<double> x;
    std::vector<Curve> curves;
    std::vector<Mark> marks;
    std::vector<Texts> groups;
    bool xlog = false, ylog = false, xranged = false, yranged = false, reduced = false;
    bool join = false;  // a row without a value does not interrupt the line of a curve
    double x0 = 0.0, x1 = 0.0, y0 = 0.0, y1 = 0.0;
};
struct Sheet {
    std::string id, file;
    Texts title;
    std::vector<Texts> columns;
    std::vector<std::vector<std::string>> rows;
};
struct Wake {  // vortex wakes at the end of an analysis: trailing vortices with their strengths from -1 to 1
    std::string file;
    Texts title;
    std::vector<std::vector<std::array<double, 4>>> lines;
};
struct Section {
    std::string name, type;
    std::vector<Graph> graphs;
    std::vector<Sheet> tables;
};

// quantity shown on an axis: the values of a file are multiplied by scale
struct Unit {
    std::string id, unit;
    double scale = 1.0;
    Texts name;
    bool length = false;  // unit chosen after the size of the values
};

std::string with_unit(const std::string& name, const std::string& unit) {
    return unit.empty() ? name : name + " [" + unit + "]";
}
Texts axis(const Unit& u) {
    Texts t = u.name;
    for (auto& kv : t) kv.second = with_unit(kv.second, u.unit);
    return t;
}
double largest(const std::vector<const std::vector<double>*>& v) {
    double m = 0.0;
    for (const auto* c : v)
        for (double x : *c)
            if (std::isfinite(x)) m = std::max(m, std::fabs(x));
    return m;
}
void choose_length(Unit& u, double size) {
    if (!u.length || !(size > 0.0)) return;
    if (size < 5e-4) u.unit = "µm", u.scale = 1e6;
    else if (size < 0.5) u.unit = "mm", u.scale = 1e3;
    else u.unit = "m", u.scale = 1.0;
}
const Texts SPEED = tx("Speed [rpm]", "회전수 [rpm]"), TIME = tx("Time [s]", "시간 [s]"),
            FREQUENCY = tx("Frequency [Hz]", "주파수 [Hz]"), POSITION = tx("Position along the shaft [mm]",
                "축 방향 위치 [mm]");

std::vector<double> scaled(const std::vector<double>& v, double f) {
    std::vector<double> o(v);
    for (double& x : o) x *= f;
    return o;
}

// keeps, of every interval of rows, those with the smallest and the largest value of each curve
void reduce(Graph& g) {
    const size_t n = g.x.size();
    if (n <= MOST_ROWS || g.curves.empty()) return;
    const size_t bins = std::max<size_t>(MOST_ROWS / (2 * std::min<size_t>(g.curves.size(), 6)), 60);
    std::set<size_t> keep = {0, n - 1};
    for (size_t b = 0; b < bins; ++b) {
        const size_t i0 = b * n / bins, i1 = (b + 1) * n / bins;
        for (const Curve& c : g.curves) {
            size_t lo = i0, hi = i0;
            for (size_t i = i0; i < i1; ++i) {
                if (c.y[i] < c.y[lo] || !std::isfinite(c.y[lo])) lo = i;
                if (c.y[i] > c.y[hi] || !std::isfinite(c.y[hi])) hi = i;
            }
            keep.insert(lo);
            keep.insert(hi);
        }
    }
    auto pick = [&](std::vector<double>& v) {
        std::vector<double> o;
        for (size_t i : keep) o.push_back(v[i]);
        v.swap(o);
    };
    pick(g.x);
    for (Curve& c : g.curves) pick(c.y);
    g.reduced = true;
}

// --------------------------------------------------------------------------------------- units of the sensors
struct Quantity {
    const char *unit, *en, *ko;
    double scale;
    bool length;
};
// quantity of a component of a sensor of the multibody model
Quantity quantity(const std::string& type, const std::string& c) {
    static const Quantity force = {"N", "Force", "하중", 1.0, false}, moment = {"N m", "Moment", "모멘트", 1.0, false},
                          angle = {"deg", "Angle", "각도", 1.0 / (6.0 * RPM), false},
                          length = {"m", "Displacement", "변위", 1.0, true},
                          speed = {"rpm", "Speed", "회전수", 1.0 / RPM, false},
                          torque = {"N m", "Torque", "토크", 1.0, false}, velocity = {"m/s", "Velocity",
                              "속도", 1.0, false},
                          none = {"", "Value", "값", 1.0, false};
    const char a = c.empty() ? ' ' : c[0];
    if (type == "DISPLACEMENT") return length;
    if (type == "POSITION") return {"m", "Position", "위치", 1.0, true};
    if (type == "ROTATION" || type == "JOINT_ANGLE") return angle;
    if (type == "VELOCITY" || type == "WAKE_VELOCITY") return velocity;
    if (type == "ANGULAR_VELOCITY") return speed;
    if (type == "SECTION_FORCES" || type == "REACTION" || type == "WING") return a == 'F' ? force : moment;
    if (type == "FORCE") return a == 'f' ? force : moment;
    if (type == "DEFORMATION") return a == 'd' ? length : angle;
    if (type == "LAW") return c == "eccentricity" ? Quantity{"", "Eccentricity ratio", "편심률", 1.0, false} : force;
    if (type == "SPEED_AND_TORQUE") return c == "speed" ? speed : torque;
    if (type == "MOMENTUM") return a == 'p' ? Quantity{"kg m/s", "Momentum", "운동량", 1.0, false}
                                            : Quantity{"kg m^2/s", "Angular momentum", "각운동량", 1.0, false};
    if (type == "TOTAL_MOMENTUM") return a == 'L' ? Quantity{"kg m/s", "Momentum", "운동량", 1.0, false}
                                                  : Quantity{"kg m^2/s", "Angular momentum", "각운동량", 1.0, false};
    if (type == "ENERGY") return {"J", "Energy", "에너지", 1.0, false};
    if (type == "MESH")
        return c == "force" || c == "axial_force" ? force
               : starts_with(c, "delta")          ? Quantity{"m", "Mesh deflection", "물림 변형", 1.0, true}
               : c == "theta_m"                   ? Quantity{"rad", "Mesh angle", "물림 각", 1.0, false}
                                                  : none;
    if (type == "ENGINE" || type == "ENGINE_GAS_PATH") {
        if (starts_with(c, "rpm_")) return {"rpm", "Speed", "회전수", 1.0, false};
        if (starts_with(c, "speed_")) return speed;
        if (starts_with(c, "torque_") || starts_with(c, "coupling_")) return torque;
        if (c == "fuel_flow") return {"kg/h", "Fuel flow", "연료 유량", 3600.0, false};
        if (starts_with(c, "power_")) return {"kW", "Power", "동력", 1e-3, false};
        if (c == "air_flow") return {"kg/s", "Air flow", "공기 유량", 1.0, false};
        if (ends_with(c, "thrust")) return {"N", "Thrust", "추력", 1.0, false};
        return none;
    }
    if (type == "GOVERNOR") return c == "speed" ? speed : c == "error" ? Quantity{"rad/s", "Speed error",
        "회전수 편차", 1.0, false}
                                                        : Quantity{"", "Governor output", "조속기 출력", 1.0, false};
    if (type == "ROTOR") {
        if (c == "thrust") return {"N", "Thrust", "추력", 1.0, false};
        if (c == "torque") return torque;
        if (c == "power") return {"kW", "Power", "동력", 1e-3, false};
        if (c == "inflow") return {"m/s", "Induced velocity", "유도 속도", 1.0, false};
        return a == 'F' ? force : moment;
    }
    if (type == "ROTOR_STATION" || type == "WING_STATION") {
        if (c == "alpha") return {"deg", "Angle of attack", "받음각", 1.0 / (6.0 * RPM), false};
        if (c == "va" || c == "vt" || c == "speed") return velocity;
        if (c == "r") return {"m", "Radius", "반경", 1.0, false};
        return none;
    }
    if (type == "ROTOR_STATION_WAKE" || type == "WING_STATION_WAKE")
        return a == 'c' ? Quantity{"m^2/s", "Circulation", "순환", 1.0, false} : velocity;
    return none;
}

// a message if the folder has results of analyses that this run left out
std::string earlier_results(const ReportInput& in) {
    std::string names;
    for (const std::string& left_out : in.view->not_run) {
        bool found = false;
        for (const std::string& f : files_of(in.folder, ".csv")) {
            const std::string name = stem(f);
            std::string of;  // the analysis that writes this file: <analysis>.csv or <analysis>_<table>.csv
            for (const DeckView::Named& a : in.view->analyses)
                if ((name == a.name || name.compare(0, a.name.size() + 1, a.name + "_") == 0) &&
                    a.name.size() > of.size())
                    of = a.name;
            found = found || of == left_out;
        }
        if (found) names += (names.empty() ? "" : ", ") + left_out;
    }
    if (names.empty()) return "";
    return "the results of " + names + " are those of an earlier run in this folder: this run did not compute them "
           "(option -a)";
}

// for the message on an absent column: the columns that begin like it (speed_HP for speed_1), or those of a small file
std::string present_columns(const Table& t, const std::string& absent) {
    const size_t MOST = 12, cut = absent.find_last_of("._");
    std::vector<std::string> names;
    for (const Table::Column& c : t.columns)
        if (c.numeric && cut != std::string::npos && starts_with(c.name, absent.substr(0, cut + 1)))
            names.push_back(c.name);
    if (names.empty() && t.columns.size() <= MOST)
        for (const Table::Column& c : t.columns)
            if (c.numeric) names.push_back(c.name);
    std::string o;
    for (size_t i = 0; i < std::min(names.size(), MOST); ++i) o += (i ? ", " : "; the file has ") + names[i];
    return o + (names.size() > MOST ? ", ..." : "");
}

// ---------------------------------------------------------------------------------------------- the report
class Builder {
public:
    explicit Builder(const ReportInput& in) : in_(in), v_(*in.view) {
        if (in.model_only) return;
        for (const std::string& f : files_of(in.folder, ".csv")) paths_[stem(f)] = f;
        paths_.erase("results");
        const std::string earlier = earlier_results(in);
        if (!earlier.empty()) remarks_.push_back(earlier);
    }

    const Table* table(const std::string& name) {
        const auto it = tables_.find(name);
        if (it != tables_.end()) return &it->second;
        const auto p = paths_.find(name);
        if (p == paths_.end()) return nullptr;
        return &(tables_[name] = read_table(p->second));
    }

    std::string json() {
        std::vector<Graph> own;
        for (size_t i = 0; i < v_.info.graphs.size(); ++i) {
            std::string why;
            if (!deck_graph(i, own, why)) remarks_.push_back(v_.info.graphs[i].name + ": " + why);
        }
        for (const DeckView::Named& a : v_.analyses) analysis(a);
        // a deck without graphs of its own shows the first graphs of every analysis at the top
        std::vector<Graph> top, first;
        std::vector<Sheet> top_tables;
        for (Section& s : sections_) {
            if (s.type == "MODEL_DATA") continue;  // mass and stiffness data, of use in the files
            size_t n = 0;
            for (auto it = s.graphs.begin(); it != s.graphs.end();) {
                const bool campbell = !it->groups.empty();
                if (campbell || (top.size() < 12 && own.empty() && n < 4)) {
                    (campbell ? first : top).push_back(*it);
                    it = s.graphs.erase(it);
                    ++n;
                } else {
                    ++it;
                }
            }
            for (auto it = s.tables.begin(); it != s.tables.end();) {
                if (s.type == "CRITICAL_SPEEDS" || (own.empty() && v_.info.results.empty() && top_tables.size() < 4)) {
                    top_tables.push_back(*it);
                    it = s.tables.erase(it);
                } else {
                    ++it;
                }
            }
        }
        own.insert(own.begin(), first.begin(), first.end());
        own.insert(own.end(), top.begin(), top.end());
        const std::vector<ResultValue> values =
            in_.model_only ? std::vector<ResultValue>() : result_values(v_, in_.folder);
        over_study(values, own, top_tables);

        JsonWriter w;
        w.begin_object();
        w.key("program").value(std::string("rotordyn ") + RD_VERSION).key("deck").value(base_name(in_.deck));
        w.key("lateral").value(v_.lateral).key("model_only").value(in_.model_only);
        w.key("seconds").value(in_.seconds, 4).key("summary").value(v_.summary);
        w.key("title");
        texts(w, v_.info.title);
        w.key("description");
        texts(w, v_.info.description);
        const std::map<std::string, double> P(v_.params.begin(), v_.params.end());
        w.key("inputs").begin_array();
        for (const deck::InputInfo& x : v_.info.inputs) {
            w.begin_object().key("name").value(x.name).key("unit").value(x.unit).key("label");
            texts(w, x.label);
            w.key("value").value(P.at(x.name)).end_object();
        }
        w.end_array();
        w.key("results").begin_array();
        for (size_t i = 0; i < values.size(); ++i) {
            if (!values[i].message.empty()) remarks_.push_back(v_.info.results[i].name + ": " + values[i].message);
            if (!values[i].values.empty() && values[i].ok) continue;  // in the table of the parameter study
            const bool of = v_.info.results[i].of_study_value;
            const ResultInfo& r = (of ? v_.info_at(v_.info.results[i].study_value) : v_.info).results[i];
            w.begin_object().key("name").value(r.name).key("unit").value(r.unit).key("label");
            texts(w, r.label);
            w.key("value").value(values[i].ok ? values[i].value : NaN);
            if (r.compared) {
                w.key("reference").value(r.reference).key("source");
                texts(w, r.source);
            }
            w.end_object();
        }
        w.end_array();
        w.key("picture");
        picture(w);
        w.key("graphs").begin_array();
        for (const Graph& g : own) graph(w, g);
        w.end_array();
        w.key("wakes").begin_array();
        for (const Wake& k : wakes_) {
            w.begin_object().key("file").value(k.file + ".csv").key("title");
            texts(w, k.title);
            w.key("lines").begin_array();
            for (const auto& l : k.lines) {
                std::vector<double> v;
                for (const auto& x : l) v.insert(v.end(), x.begin(), x.end());
                w.values(v, 4);
            }
            w.end_array().end_object();
        }
        w.end_array();
        w.key("tables").begin_array();
        for (const Sheet& s : top_tables) sheet(w, s);
        w.end_array();
        w.key("sections").begin_array();
        for (const Section& s : sections_) {
            if (s.graphs.empty() && s.tables.empty()) continue;
            w.begin_object().key("name").value(s.name).key("type").value(s.type).key("graphs").begin_array();
            for (const Graph& g : s.graphs) graph(w, g);
            w.end_array().key("tables").begin_array();
            for (const Sheet& t : s.tables) sheet(w, t);
            w.end_array().end_object();
        }
        w.end_array();
        for (const char* k : {"params", "points"}) {
            w.key(k).begin_array();
            for (const auto& kv : k[1] == 'a' ? v_.params : v_.points)
                w.begin_array().value(kv.first).value(kv.second).end_array();
            w.end_array();
        }
        std::string log;
        if (!in_.model_only && exists(in_.folder + "/log.txt")) log = file_text(in_.folder + "/log.txt");
        w.key("notes").begin_array();
        std::vector<std::string> folders = deck::library();
        folders.insert(folders.begin(), {in_.folder, deck::dir_of(in_.deck)});
        for (const std::string& s : v_.notes)
            if (log.empty() || s.compare(0, 9, "warning: ") != 0) w.value(without_folders(s, folders));
        if (!in_.model_only)
            for (const std::string& s : remarks_) w.value(s);
        else
            for (const ResultInfo& r : v_.info.results) {
                const std::string wrong = wrong_scale(r);
                if (!wrong.empty()) w.value("warning: " + r.name + ": " + wrong);
            }
        int warnings = 0;
        for (size_t k = 0, e; k < log.size() && warnings < 20; k = e + 1) {  // of the model and the analyses
            e = std::min(log.find('\n', k), log.size());
            const size_t p = std::min(log.find_first_not_of(' ', k), e);
            const std::string line = log.substr(p, e - p);
            const bool zeros = p > k && line.compare(0, 6, "note: ") == 0 &&
                               line.find("eigenvalues at zero") != std::string::npos;  // a support may be missing
            if (!zeros && line.compare(0, 9, "warning: ") != 0) continue;
            w.value(without_folders(line.substr(zeros ? 6 : 9), folders));
            ++warnings;
        }
        w.end_array();
        w.key("files").begin_array();
        if (!in_.model_only) {
            std::error_code ec;
            for (const auto& kv : paths_)
                w.begin_array().value(kv.first + ".csv").value(
                    size_t(std::filesystem::file_size(kv.second, ec))).end_array();
        }
        w.end_array();
        if (log.size() > 200000) log = log.substr(0, 100000) + "\n...\n" + log.substr(log.size() - 100000);
        w.key("log").value(without_folders(log, folders));
        w.end_object();
        return w.text();
    }

private:
    const ReportInput& in_;
    const DeckView& v_;
    std::map<std::string, std::string> paths_;
    std::map<std::string, Table> tables_;
    std::vector<Section> sections_;
    std::vector<Wake> wakes_;
    std::vector<std::string> remarks_;
    size_t ngraph_ = 0;

    // ------------------------------------------------------------------------------------- writing
    static void texts(JsonWriter& w, const Texts& t) {
        w.begin_object();
        for (const auto& kv : t) w.key(kv.first.empty() ? "en" : kv.first).value(kv.second);
        w.end_object();
    }
    static void graph(JsonWriter& w, const Graph& g) {
        w.begin_object().key("id").value(g.id).key("file").value(g.file + ".csv").key("title");
        texts(w, g.title);
        w.key("xlabel");
        texts(w, g.xlabel);
        w.key("ylabel");
        texts(w, g.ylabel);
        w.key("x").values(g.x, 7);
        w.key("curves").begin_array();
        for (const Curve& c : g.curves) {
            w.begin_object().key("label");
            texts(w, c.label);
            if (c.group >= 0) w.key("group").value(c.group);
            if (c.line) w.key("line").value(true);
            if (c.points) w.key("points").value(true);
            if (c.of >= 0) w.key("of").value(c.of);
            w.key("y").values(c.y).end_object();
        }
        w.end_array();
        if (!g.groups.empty()) {
            w.key("groups").begin_array();
            for (const Texts& t : g.groups) texts(w, t);
            w.end_array();
        }
        if (!g.marks.empty()) {
            w.key("marks").begin_array();
            for (const Mark& m : g.marks) {
                w.begin_array().value(m.x).value(m.y).value(m.unit);
                if (m.warning) w.value("warning");
                w.end_array();
            }
            w.end_array();
        }
        if (g.xlog) w.key("xlog").value(true);
        if (g.ylog) w.key("ylog").value(true);
        if (g.xranged) w.key("xrange").values({g.x0, g.x1});
        if (g.yranged) w.key("yrange").values({g.y0, g.y1});
        if (g.reduced) w.key("reduced").value(true);
        if (g.join) w.key("join").value(true);
        w.end_object();
    }
    static void sheet(JsonWriter& w, const Sheet& s) {
        w.begin_object().key("id").value(s.id).key("file").value(s.file + ".csv").key("title");
        texts(w, s.title);
        w.key("columns").begin_array();
        for (const Texts& c : s.columns) texts(w, c);
        w.end_array().key("rows").begin_array();
        for (const auto& r : s.rows) {
            w.begin_array();
            for (const std::string& c : r) w.value(c);
            w.end_array();
        }
        w.end_array().end_object();
    }
    void picture(JsonWriter& w) const {
        const deck::Picture& p = v_.picture;
        if (p.empty()) {
            w.value(NaN);
            return;
        }
        w.begin_object();
        if (v_.lateral) {
            w.key("bodies").begin_array();
            for (const auto& b : p.bodies) {
                w.begin_object().key("name").value(b.name).key("turns").value(b.turns).key("segments").begin_array();
                for (const auto& s : b.segments) w.values({s.x0, s.x1, s.outer, s.inner});
                w.end_array().end_object();
            }
            w.end_array().key("disks").begin_array();
            for (const auto& d : p.disks)
                w.begin_array().value(d.name).value(d.x, 6).value(d.radius, 6).value(d.width,
                    6).value(d.turns).end_array();
            w.end_array().key("links").begin_array();
            for (const auto& l : p.links)
                w.begin_array().value(l.name).value(l.x, 6).value(l.r0, 6).value(l.r1, 6).value(l.ground).end_array();
            w.end_array();
        } else {
            w.key("up").values({p.up[0], p.up[1], p.up[2]}).key("lines").begin_array();
            for (const auto& l : p.lines) {
                w.begin_object().key("name").value(l.name).key("kind").value(int(l.kind));
                if (l.outer > 0.0) w.key("radius").value(l.outer, 5).key("inner").value(l.inner, 5);
                w.key("points").begin_array();
                for (const auto& x : l.points) w.values({x[0], x[1], x[2]});
                w.end_array().end_object();
            }
            w.end_array();
        }
        w.end_object();
    }

    // --------------------------------------------------------------------------- graphs that the deck defines
    // graph number n; labels of curves without a label of their own: the names of their columns
    bool deck_graph(size_t n, std::vector<Graph>& out, std::string& why) {
        const GraphInfo& d = v_.info.graphs[n];
        // a column times its factor: in a parameter study, the factor with the parameters of the value of each row
        const auto times = [&](const Table& q, const std::vector<double>& v, double (*of)(const GraphInfo&, size_t),
                               size_t curve) {
            const std::vector<double> p = study_of(q);
            double f = of(d, curve), at = NaN;
            std::vector<double> y;
            for (size_t i = 0; i < v.size(); ++i) {
                if (std::isfinite(p[i]) && p[i] != at) f = of(v_.info_at(at = p[i]).graphs[n], curve);
                y.push_back(f * v[i]);
            }
            return y;
        };
        const auto xscale = [](const GraphInfo& g, size_t) { return g.xscale; };
        const auto yscale = [](const GraphInfo& g, size_t k) { return g.curves[k].scale; };
        const Table* t = table(d.file);
        if (!t) return why = "no result file " + d.file + ".csv", false;
        const std::string xname = d.x.empty() ? first_column(*t) : d.x;
        const std::vector<double>* x = t->numbers(xname);
        if (!x) return why = "no column '" + xname + "' in " + d.file + ".csv" + present_columns(*t, xname), false;
        Graph g;
        g.id = d.name;
        g.file = d.file;
        g.title = d.title.empty() ? name_text(d.name) : d.title;
        g.xlabel = d.xlabel.empty() ? name_text(xname) : d.xlabel;
        g.ylabel = d.ylabel;
        g.xlog = d.xlog;
        g.ylog = d.ylog;
        g.xranged = d.xranged;
        g.yranged = d.yranged;
        g.x0 = d.x0, g.x1 = d.x1, g.y0 = d.y0, g.y1 = d.y1;
        g.x = times(*t, *x, xscale, 0);
        // first row of each file: the rows stand one after another
        std::map<std::string, size_t> start = {{d.file, 0}};
        std::vector<double> study = study_of(*t);
        for (size_t k = 0; k < d.curves.size(); ++k) {
            const deck::CurveInfo& c = d.curves[k];
            const std::string file = c.file.empty() ? d.file : c.file;
            const Table* q = table(file);
            if (!q) return why = "no result file " + file + ".csv", false;
            const std::vector<double>*y = q->numbers(c.column), *xq = q->numbers(xname);
            if (!y || !xq) {
                const std::string absent = y ? xname : c.column;
                return why = "no column '" + absent + "' in " + file + ".csv" + present_columns(*q, absent), false;
            }
            if (!start.count(file)) {
                start[file] = g.x.size();
                for (double v : times(*q, *xq, xscale, 0)) g.x.push_back(v);
                for (double v : study_of(*q)) study.push_back(v);
            }
            Curve u{c.label.empty() ? name_text(c.column) : c.label, std::vector<double>(start[file], NaN), -1, false};
            for (double v : times(*q, *y, yscale, k)) u.y.push_back(v);
            g.curves.push_back(u);
        }
        for (Curve& c : g.curves) c.y.resize(g.x.size(), NaN);
        split_study(study, g, d.x);
        if (start.size() > 1 && !g.join) sort_rows(g);
        reduce(g);
        add_points(d, g);
        out.push_back(g);
        return true;
    }
    // published or measured points: rows of their own, which the reduction of the curves does not touch
    static void add_points(const GraphInfo& d, Graph& g) {
        const bool whole = g.curves.size() == d.curves.size();  // no curve was divided by a parameter study
        const size_t before = g.curves.size();
        for (size_t i = 0; i < d.curves.size(); ++i)
            for (const deck::PointsInfo& p : d.curves[i].points) {
                Curve k{p.label.empty() ? tx("published", "문헌 값") : p.label, std::vector<double>(g.x.size(), NaN),
                        -1, false};
                k.points = true;
                k.of = whole ? int(i) : -1;
                k.y.insert(k.y.end(), p.y.begin(), p.y.end());
                g.x.insert(g.x.end(), p.x.begin(), p.x.end());
                g.curves.push_back(k);
                for (Curve& c : g.curves) c.y.resize(g.x.size(), NaN);
            }
        if (g.curves.size() > before) sort_rows(g);
    }
    std::string first_column(const Table& t) const {  // that of the rows, after the value of a parameter study
        const size_t k = !v_.study.empty() && t.columns.size() > 1 ? 1 : 0;
        return t.columns.empty() ? std::string() : t.columns[k].name;
    }
    // values of the parameter of a parameter study in the rows of a table, nan without them
    std::vector<double> study_of(const Table& t) const {
        if (!v_.study.empty() && !t.columns.empty() && t.columns[0].numeric && t.columns[0].name == v_.study)
            return t.columns[0].values;
        return std::vector<double>(t.rows, NaN);
    }
    // parameter study: the rows of all values stand one after another in a file, p is the value of each row. The
    // curves of each value become curves of their own, up to the number that a graph can hold. Curves with one point
    // for each value are drawn against the parameter if the deck names no other column (xname) for the axis
    void split_study(const std::vector<double>& p, Graph& g, const std::string& xname = "") {
        std::vector<double> values;
        for (double v : p)
            if (std::isfinite(v) && std::find(values.begin(), values.end(), v) == values.end()) values.push_back(v);
        if (values.empty()) return;
        bool single = true;
        for (const Curve& c : g.curves) {
            std::vector<double> with;
            for (size_t i = 0; i < p.size() && single; ++i) {
                if (!std::isfinite(c.y[i])) continue;
                single = std::isfinite(p[i]) && std::find(with.begin(), with.end(), p[i]) == with.end();
                with.push_back(p[i]);
            }
        }
        if (single) {
            if (xname.empty()) {
                g.x = p;
                g.xlabel = name_text(v_.study);
            }
            if (xname.empty() || xname == v_.study) sort_rows(g);
            return;
        }
        std::vector<Curve> all;
        for (const Curve& c : g.curves)
            for (double v : values) {
                if (all.size() >= MOST_CURVES) break;
                Curve q = c;
                char b[80];
                std::snprintf(b, sizeof b, " (%s = %.4g)", v_.study.c_str(), v);
                for (auto& kv : q.label) kv.second += b;
                for (size_t i = 0; i < p.size(); ++i)
                    if (p[i] != v) q.y[i] = NaN;
                all.push_back(q);
            }
        g.curves.swap(all);
        sort_rows(g);
    }
    // rows of several files or of several values of a parameter: sorted by x, and the line of each curve passes from
    // one of its own points to the next
    static void sort_rows(Graph& g) {
        g.join = true;
        std::vector<size_t> k(g.x.size());
        for (size_t i = 0; i < k.size(); ++i) k[i] = i;
        std::stable_sort(k.begin(), k.end(), [&](size_t a, size_t b) { return g.x[a] < g.x[b]; });
        auto order = [&](std::vector<double>& y) {
            std::vector<double> o;
            for (size_t i : k) o.push_back(y[i]);
            y.swap(o);
        };
        order(g.x);
        for (Curve& c : g.curves) order(c.y);
    }

    // ------------------------------------------------------------------------------- graphs of an analysis
    void add(Section& s, Graph g) {
        if (g.x.empty() || g.curves.empty() || ngraph_ >= MOST_GRAPHS) return;
        size_t same = 0;  // the name of the analysis tells the graphs of several analyses of a kind apart
        for (const DeckView::Named& a : v_.analyses) same += a.type == s.type ? 1 : 0;
        if (same > 1)
            for (auto& kv : g.title) kv.second = s.name + ": " + kv.second;
        reduce(g);
        s.graphs.push_back(std::move(g));
        ++ngraph_;
    }
    // graphs of the columns cols of a table against x, at most MOST_CURVES in each; the labels are given for each
    void add_curves(Section& s, const Table& t, const std::vector<double>& x, const Texts& xlabel, const Texts& title,
                    Unit u, const std::vector<std::pair<std::string, std::string>>& cols, const std::string& id) {
        std::vector<const std::vector<double>*> v;
        std::vector<std::string> label;
        for (const auto& c : cols)
            if (const std::vector<double>* y = t.numbers(c.first)) {
                if (largest({y}) == 0.0 && cols.size() > MOST_CURVES) continue;  // zero throughout
                v.push_back(y);
                label.push_back(c.second);
            }
        choose_length(u, largest(v));
        const size_t parts = (v.size() + MOST_CURVES - 1) / MOST_CURVES;
        for (size_t k = 0; k < parts; ++k) {
            Graph g;
            g.id = id + (parts > 1 ? "_" + std::to_string(k + 1) : "");
            g.file = t.name;
            g.title = title;
            if (parts > 1)
                for (auto& kv : g.title) kv.second += " (" + std::to_string(k + 1) + "/" + std::to_string(parts) + ")";
            g.xlabel = xlabel;
            g.ylabel = axis(u);
            g.x = x;
            for (size_t i = k * MOST_CURVES; i < std::min((k + 1) * MOST_CURVES, v.size()); ++i)
                g.curves.push_back({name_text(label[i]), scaled(*v[i], u.scale), -1, false});
            split_study(study_of(t), g);
            add(s, g);
        }
    }
    // results that have a value for each value of a parameter study: a table, and a graph of each against the parameter
    void over_study(const std::vector<ResultValue>& values, std::vector<Graph>& graphs, std::vector<Sheet>& sheets) {
        const size_t MOST = 6;  // graphs
        const auto shown = [](double v) {
            char b[40];
            std::snprintf(b, sizeof b, "%.10g", v);
            return std::isfinite(v) ? std::string(b) : std::string();
        };
        Texts name = name_text(v_.study);
        for (const deck::InputInfo& x : v_.info.inputs)
            if (x.name == v_.study) {
                if (!x.label.empty()) name = x.label;
                for (auto& kv : name) kv.second = with_unit(kv.second, x.unit);
            }
        Sheet s;
        s.id = "study_results";
        s.file = "results";
        s.title = tx("Results for each value of " + v_.study, v_.study + " 값별 결과");
        s.columns.push_back(name);
        std::vector<double> at;  // values of the parameter
        for (const ResultValue& r : values)
            for (double v : r.parameter)
                if (std::find(at.begin(), at.end(), v) == at.end()) at.push_back(v);
        for (double v : at) s.rows.push_back({shown(v)});
        const auto ends = std::minmax_element(at.begin(), at.end());
        std::vector<Graph> all;
        for (size_t i = 0; i < values.size(); ++i) {
            if (values[i].values.empty() || !values[i].ok) continue;
            const ResultInfo& r = v_.info.results[i];
            Texts label = r.label.empty() ? name_text(r.name) : r.label;
            Graph g;
            g.id = "study_" + r.name;
            g.file = "results";
            g.title = label;
            for (auto& kv : label) kv.second = with_unit(kv.second, r.unit);
            s.columns.push_back(label);
            std::vector<std::string> cells(at.size());
            std::vector<std::pair<double, double>> p;
            for (size_t k = 0; k < values[i].values.size(); ++k) {
                const double x = values[i].parameter[k];
                cells[size_t(std::find(at.begin(), at.end(), x) - at.begin())] = shown(values[i].values[k]);
                p.push_back({x, values[i].values[k]});
            }
            for (size_t k = 0; k < at.size(); ++k) s.rows[k].push_back(cells[k]);
            std::stable_sort(p.begin(), p.end(), [](const std::pair<double, double>& a,
                                                    const std::pair<double, double>& b) { return a.first < b.first; });
            Curve c;
            c.label = label;
            for (const auto& q : p) g.x.push_back(q.first), c.y.push_back(q.second);
            g.xlabel = name;
            g.ylabel = label;
            g.xlog = *ends.first > 0.0 && *ends.second > 100.0 * *ends.first;
            g.curves.push_back(c);
            if (r.compared) {  // the published or measured value for each value of the parameter
                Curve d;
                d.points = true;
                d.of = 0;
                d.label = tx("published", "문헌 값");
                for (double x : g.x) d.y.push_back(v_.info_at(x).results[i].reference);
                g.curves.push_back(d);
                Texts column = label;
                for (auto& kv : column) kv.second += ": " + (kv.first == "ko" ? d.label.at("ko") : d.label.at(""));
                s.columns.push_back(column);
                for (size_t k = 0; k < at.size(); ++k)
                    s.rows[k].push_back(shown(v_.info_at(at[k]).results[i].reference));
            }
            if (at.size() > 2 && all.size() < MOST) all.push_back(g);
        }
        if (s.columns.size() < 2) return;
        graphs.insert(graphs.begin(), all.begin(), all.end());
        sheets.insert(sheets.begin(), s);
    }
    void add_table(Section& s, const Table* t, const Texts& title, const std::vector<std::string>& speeds = {}) {
        if (!t || t->rows == 0 || t->rows > MOST_TABLE_ROWS || t->columns.size() > 16) return;
        Sheet q;
        q.id = q.file = t->name;
        q.title = title;
        for (size_t j = 0; j < t->columns.size(); ++j) {
            const std::string& c = t->columns[j].name;
            const bool rpm = std::find(speeds.begin(), speeds.end(), c) != speeds.end();
            q.columns.push_back(name_text(rpm ? c + " [rpm]" : c));
        }
        for (size_t i = 0; i < t->rows; ++i) {
            std::vector<std::string> r;
            for (size_t j = 0; j < t->columns.size(); ++j) {
                const bool rpm = std::find(speeds.begin(), speeds.end(), t->columns[j].name) != speeds.end();
                if (rpm && t->columns[j].numeric) {
                    char b[40];
                    std::snprintf(b, sizeof b, "%.6g", t->columns[j].values[i] / RPM);
                    r.push_back(b);
                } else {
                    r.push_back(t->cell(i, j, 5));
                }
            }
            q.rows.push_back(r);
        }
        s.tables.push_back(q);
    }

    void analysis(const DeckView::Named& a) {
        if (in_.model_only) return;
        Section s;
        s.name = a.name;
        s.type = a.type;
        try {
            if (a.type == "CAMPBELL") campbell(s);
            else if (a.type == "UNBALANCE_RESPONSE" || a.type == "FREQUENCY_RESPONSE") response(s, a.name);
            else if (a.type == "CRITICAL_SPEEDS") critical(s);
            else if (a.type == "MODE_SHAPES") shapes(s);
            else if (a.type == "RUNUP" || a.type == "NONLINEAR_RUNUP") runup(s);
            else if (a.type == "THERMAL_BOW" || a.type == "THERMAL_STEADY") bow(s);
            else if (a.type == "THERMAL_STUDY") study(s);
            else if (a.type == "TIME" || a.type == "STATIC") march(s);
            else others(s);
        } catch (const std::exception& e) {
            remarks_.push_back(a.name + ": " + e.what());
        }
        sections_.push_back(std::move(s));
    }

    void campbell(Section& s) {
        const Table* t = table(s.name + "_campbell");
        if (!t) return;
        const auto *speed = t->numbers("speed"), *hz = t->numbers("frequency_hz"), *branch = t->numbers("branch"),
                   *share = t->numbers("forward_fraction"), *damping = t->numbers("damping_ratio");
        if (!speed || !hz || !branch || !v_.study.empty()) return others(s);
        Graph g;
        g.id = s.name;
        g.file = t->name;
        g.title = tx("Campbell diagram", "캠벨 선도");
        g.xlabel = SPEED;
        g.ylabel = FREQUENCY;
        g.groups = {tx("Forward whirl", "전방 휘돌림"), tx("Backward whirl", "후방 휘돌림"), tx("Plane motion", "평면 진동")};
        std::map<double, size_t> column;
        for (double w : *speed) column[w] = 0;
        size_t n = 0;
        for (auto& kv : column) {
            kv.second = n++;
            g.x.push_back(kv.first / RPM);
        }
        std::map<int, std::vector<double>> f;
        std::map<int, std::pair<double, double>> mean;
        double top = 0.0;
        for (size_t i = 0; i < t->rows; ++i) {
            // a mode that hardly oscillates is no resonance; its curve near zero would hide the others
            if (damping && (*damping)[i] > 0.95) continue;
            top = std::max(top, (*hz)[i]);
            const int b = int((*branch)[i]);
            auto& y = f[b];
            y.resize(n, NaN);
            y[column[(*speed)[i]]] = (*hz)[i];
            if (share && (*speed)[i] > 0.0) mean[b].first += (*share)[i], mean[b].second += 1.0;
        }
        for (const auto& kv : f) {
            const auto& m = mean[kv.first];
            const double q = m.second > 0.0 ? m.first / m.second : 0.5;
            g.curves.push_back({name_text(""), kv.second, q > 0.6 ? 0 : q < 0.4 ? 1 : 2, false});
        }
        if (f.empty()) return others(s);
        const Table* c = table(s.name + "_crossings");
        std::vector<double> orders;
        if (c && c->numbers("order") && c->numbers("speed") && c->numbers("frequency_hz"))
            for (size_t i = 0; i < c->rows; ++i) {
                const double o = (*c->numbers("order"))[i];
                if (std::find(orders.begin(), orders.end(), o) == orders.end()) orders.push_back(o);
                g.marks.push_back({(*c->numbers("speed"))[i] / RPM, (*c->numbers("frequency_hz"))[i], "rpm"});
            }
        const Table* u = table(s.name + "_stability");
        if (u && u->numbers("change") && u->numbers("speed") && u->numbers("frequency_hz"))
            for (size_t i = 0; i < u->rows; ++i)
                if ((*u->numbers("change"))[i] >= 0.0 &&
                    !(u->numbers("almost_undamped") && (*u->numbers("almost_undamped"))[i] > 0.0))
                    g.marks.push_back({(*u->numbers("speed"))[i] / RPM, (*u->numbers("frequency_hz"))[i], "rpm", true});
        if (orders.empty()) orders.push_back(1.0);
        for (double o : orders) {
            Curve q;
            char b[24];
            std::snprintf(b, sizeof b, "%.3gx", o);
            q.label = name_text(b);
            q.line = true;
            for (double w : g.x) q.y.push_back(o * w / 60.0 <= 1.02 * top ? o * w / 60.0 : NaN);
            g.curves.push_back(q);
        }
        // the graph opens with the modes near the order lines; its button shows all of them
        std::vector<double> highest;
        for (const auto& kv : f) {
            double h = 0.0;
            for (double y : kv.second) h = std::isfinite(y) ? std::max(h, y) : h;
            highest.push_back(h);
        }
        std::sort(highest.begin(), highest.end());
        const double line = g.x.back() / 60.0 * *std::max_element(orders.begin(), orders.end());
        const double y1 = std::max(2.0 * line, 1.15 * highest[std::min<size_t>(highest.size(), 4) - 1]);
        if (y1 < top) g.yranged = true, g.y0 = 0.0, g.y1 = y1;
        add(s, g);
        if (c && c->rows > 0)
            add_table(s, c, tx("Speeds at which a forward mode has the frequency of an order",
                               "차수선과 전방 모드의 교차 회전수"), {"speed"});
        if (u && u->rows > 0)
            add_table(s, u, tx("Stability limits (change 1: a mode is unstable above the speed, -1: stable again above "
                               "it, 0: unstable from the first speed on, 2: unstable from the first speed on at which "
                               "the list has the mode; almost_undamped 1: a very weak instability)",
                               "안정 한계 (change 1: 이 회전수부터 불안정, -1: 다시 안정, 0: 첫 회전수부터 불안정, "
                               "2: 모드가 목록에 처음 나타나는 회전수부터 불안정; almost_undamped 1: 매우 약한 불안정)"),
                      {"speed"});
    }

    // outputs of a file by their kind (F:, D:, S: ...), the ones of one unit together
    struct Kind {
        std::string id;
        Unit unit;
        Texts title;
        std::vector<std::string> names;
    };
    std::vector<Kind> kinds(const Table& t, const std::string& tail) {
        std::vector<Kind> out;
        auto put = [&](const std::string& id, const Unit& u, const Texts& title, const std::string& name) {
            for (Kind& k : out)
                if (k.id == id) {
                    k.names.push_back(name);
                    return;
                }
            out.push_back({id, u, title, {name}});
        };
        const Unit force{"N", "N", 1.0, tx("Force", "하중"), false}, length{"m", "m", 1.0,
            tx("Displacement", "변위"), true};
        for (const Table::Column& c : t.columns) {
            if (!c.numeric || c.name.size() < 3 || c.name[1] != ':' || !ends_with(c.name, tail)) continue;
            const std::string name = c.name.substr(0, c.name.size() - tail.size()), bare = name.substr(2);
            if (tail.empty() && bare.find('.') != std::string::npos) continue;
            switch (name[0]) {
                case 'F': put("F", force, tx("Forces of the bearings and links", "베어링과 연결부의 하중"), name); break;
                case 'M': put("M", {"N m", "N m", 1.0, tx("Moment", "모멘트"), false},
                    tx("Moments of the bearings and links", "베어링과 연결부의 모멘트"), name); break;
                case 'D': put("D", length, tx("Whirl radius of the disks", "원판의 휘돌림 반경"), name); break;
                case 'R': put("R", length, tx("Relative displacement in the links", "연결부의 상대 변위"), name); break;
                case 'L': put("L", force, tx("Forces of the nonlinear laws", "비선형 요소의 하중"), name); break;
                case 'N': put("N", force, tx("Contact forces", "접촉 하중"), name); break;
                case 'E': put("E", {"", "", 1.0, tx("Eccentricity ratio", "편심률"), false},
                    tx("Eccentricity of the dampers", "댐퍼의 편심률"), name); break;
                case 'S': {
                    std::string unit = "m";
                    for (const DeckView::Named& q : v_.sensors)
                        if (q.name == bare) unit = q.detail;
                    if (unit == "m") put("S", length, tx("Displacement at the sensors", "센서 위치의 변위"), name);
                    else if (unit == "m/s") put("SV", {"mm/s", "mm/s", 1e3, tx("Velocity", "속도"), false},
                        tx("Velocity at the sensors", "센서 위치의 속도"), name);
                    else put("SA", {"g", "g", 1.0 / 9.80665, tx("Acceleration", "가속도"), false},
                        tx("Acceleration at the sensors", "센서 위치의 가속도"), name);
                    break;
                }
                default: break;
            }
        }
        return out;
    }
    void outputs(Section& s, const Table& t, const std::vector<double>& x, const Texts& xlabel, const std::string& tail,
                 const Texts& after = {}) {
        for (const Kind& k : kinds(t, tail)) {
            std::vector<std::pair<std::string, std::string>> cols;
            for (const std::string& n : k.names) cols.emplace_back(n + tail, n.substr(2));
            Texts title = k.title;
            for (auto& kv : title) {
                const auto it = after.find(kv.first);
                if (it != after.end()) kv.second += it->second;
            }
            add_curves(s, t, x, xlabel, title, k.unit, cols, s.name + "_" + k.id + tail);
        }
    }

    void response(Section& s, const std::string& name) {
        for (const auto& kv : paths_) {
            const bool own = kv.first == name;
            if (!own && !starts_with(kv.first, name + "_1x_") && kv.first != name + "_total") continue;
            const Table* t = table(kv.first);
            const auto *w = t->numbers("speed"), *f = t->numbers("frequency");
            if (!w) continue;
            if (s.type == "FREQUENCY_RESPONSE" && f) outputs(s, *t, scaled(*f, 1.0 / (60.0 * RPM)),
                FREQUENCY, ".major");
            else outputs(s, *t, scaled(*w, 1.0 / RPM), SPEED, t->find("speed") >= 0 && has_tail(*t, ".major")
                ? ".major" : ".max");
        }
    }
    static bool has_tail(const Table& t, const std::string& tail) {
        for (const Table::Column& c : t.columns)
            if (ends_with(c.name, tail)) return true;
        return false;
    }

    void critical(Section& s) {
        const Table *t = table(s.name + "_critical_speeds"), *p = table(s.name + "_peaks");
        if (!t || !t->numbers("critical_speed")) return;
        Sheet q;
        q.id = q.file = t->name;
        q.title = tx("Critical speeds: peaks of the unbalance response", "위험속도: 불평형 응답의 정점");
        q.columns = {tx("Speed [rpm]", "회전수 [rpm]"), tx("Lowest peak [rpm]", "가장 낮은 정점 [rpm]"),
                     tx("Highest peak [rpm]", "가장 높은 정점 [rpm]"), tx("Outputs with a peak", "정점이 나타나는 출력")};
        const auto &w = *t->numbers("critical_speed"), &lo = *t->numbers("lowest"), &hi = *t->numbers("highest");
        for (size_t i = 0; i < t->rows; ++i) {
            double mean = 0.0, low = hi[i], high = lo[i];
            size_t count = 0;
            std::vector<std::string> names;
            const int k = p ? p->find("output") : -1;
            const std::vector<double>* ps = p ? p->numbers("speed") : nullptr;
            const std::vector<double>* pr = p ? p->numbers("refined_speed") : nullptr;
            if (k >= 0 && ps)
                for (size_t j = 0; j < p->rows; ++j) {
                    const double x = pr && std::isfinite((*pr)[j]) ? (*pr)[j] : (*ps)[j];
                    if (x < lo[i] * (1.0 - 1e-6) || x > hi[i] * (1.0 + 1e-6)) continue;
                    const std::string& n = p->columns[size_t(k)].text[j];
                    mean += x;
                    low = count ? std::min(low, x) : x;
                    high = count ? std::max(high, x) : x;
                    ++count;
                    if (std::find(names.begin(), names.end(), n) == names.end()) names.push_back(n);
                }
            char a[40], b[40], d[40];
            std::snprintf(a, sizeof a, "%.0f", (count ? mean / double(count) : w[i]) / RPM);
            std::snprintf(b, sizeof b, "%.0f", low / RPM);
            std::snprintf(d, sizeof d, "%.0f", high / RPM);
            std::string list;
            for (size_t j = 0; j < names.size() && j < 6; ++j) list += (j ? ", " : "") + names[j];
            if (names.size() > 6) list += ", +" + std::to_string(names.size() - 6);
            q.rows.push_back({a, b, d, list});
        }
        s.tables.push_back(q);
    }

    void shapes(Section& s) {
        const Table *m = table(s.name + "_modes"), *t = table(s.name + "_shapes");
        add_table(s, m, tx("Modes", "모드"));
        if (!t || !t->numbers("mode") || !t->numbers("x") || t->find("body") < 0) return;
        const auto &mode = *t->numbers("mode"), &x = *t->numbers("x");
        const auto& body = t->columns[size_t(t->find("body"))].text;
        if (body.empty()) return;
        std::vector<double> list;
        for (double k : mode)
            if (std::find(list.begin(), list.end(), k) == list.end()) list.push_back(k);
        for (size_t q = 0; q < list.size() && q < 8; ++q) {
            // the amplitude of the lateral displacement along each body, with the sign of its part in phase with the
            // largest displacement
            Graph g;
            char title[80];
            std::snprintf(title, sizeof title, " %.0f", list[q]);
            g.id = s.name + "_shape" + std::to_string(q + 1);
            g.file = t->name;
            g.title = tx(std::string("Shape of mode") + title, std::string("모드 형상") + title);
            g.xlabel = POSITION;
            g.ylabel = tx("Displacement (largest = 1)", "변위 (최댓값 = 1)");
            g.join = true;
            const char* part = "y";
            double big = 0.0, ph = 0.0;
            for (const char* c : {"y", "z"})
                for (size_t i = 0; i < t->rows; ++i) {
                    if (mode[i] != list[q]) continue;
                    const double re = (*t->numbers(std::string(c) + "_re"))[i],
                        im = (*t->numbers(std::string(c) + "_im"))[i];
                    if (std::hypot(re, im) > big * (1.0 + 1e-9)) big = std::hypot(re, im),
                        ph = std::atan2(im, re), part = c;
                }
            std::vector<std::string> names;
            std::vector<size_t> rows;
            for (size_t i = 0; i < t->rows; ++i)
                if (mode[i] == list[q]) {
                    rows.push_back(i);
                    if (std::find(names.begin(), names.end(), body[i]) == names.end()) names.push_back(body[i]);
                }
            std::stable_sort(rows.begin(), rows.end(), [&](size_t a, size_t b) { return x[a] < x[b]; });
            for (const std::string& n : names)
                if (g.curves.size() < MOST_CURVES) g.curves.push_back({name_text(n), {}, -1, false});
            const auto &re = *t->numbers(std::string(part) + "_re"), &im = *t->numbers(std::string(part) + "_im");
            for (size_t i : rows) {
                g.x.push_back(1e3 * x[i]);
                for (Curve& c : g.curves)
                    c.y.push_back(c.label.at("") == body[i] ? re[i] * std::cos(ph) + im[i] * std::sin(ph) : NaN);
            }
            add(s, g);
        }
    }

    void runup(Section& s) {
        if (const Table* t = table(s.name + "_curves"))
            if (const auto* w = t->numbers("speed")) {
                const std::vector<double> x = scaled(*w, 1.0 / RPM);
                outputs(s, *t, x, SPEED, ".max", tx(", largest value", ", 최댓값"));
                outputs(s, *t, x, SPEED, ".1x", tx(", part at the speed (1x)", ", 1x 성분"));
            }
        if (const Table* t = table(s.name + "_history"))
            if (const auto* x = t->numbers("time")) {
                add_curves(s, *t, *x, TIME, tx("Speed", "회전수"), {"rpm", "rpm", 1.0 / RPM, tx("Speed", "회전수"), false},
                           {{"speed", "speed"}}, s.name + "_speed");
                outputs(s, *t, *x, TIME, "", tx(" against time", " (시간)"));
                outputs(s, *t, *x, TIME, ".y", tx(", y direction, against time", ", y 방향 (시간)"));
            }
    }

    void bow(Section& s) {
        const Table* t = table(s.name + "_history");
        if (t && t->numbers("time") && t->rows > 1) {
            std::vector<double> x = *t->numbers("time");
            Texts label = TIME;
            if (x.back() > 600.0) x = scaled(x, 1.0 / 60.0), label = tx("Time [min]", "시간 [분]");
            const Unit length{"m", "m", 1.0, tx("Bow", "열굽힘"), true}, K{"K", "K", 1.0,
                tx("Temperature difference", "온도차"), false},
                C{"C", "°C", 1.0, tx("Temperature", "온도"), false};
            add_curves(s, *t, x, label, tx("Largest bow of the shaft", "축의 최대 열굽힘"), length, {{"bow_peak", "bow"}},
                s.name + "_bow");
            add_curves(s, *t, x, label, tx("Largest temperature difference between top and bottom", "상하 최대 온도차"), K,
                {{"top_bottom_max", "difference"}}, s.name + "_dT");
            add_curves(s, *t, x, label, tx("Mean temperature of the rotor", "회전자 평균 온도"), C,
                {{"mean_temperature", "rotor"}}, s.name + "_T");
        }
        const Table* b = table(s.name + "_bow");
        if (b && b->numbers("time") && b->numbers("x") && b->numbers("bow")) {  // shapes at up to 6 times
            const auto &time = *b->numbers("time"), &x = *b->numbers("x"), &y = *b->numbers("bow");
            std::vector<double> times;
            std::map<double, double> peak;
            for (size_t i = 0; i < b->rows; ++i) {
                if (times.empty() || time[i] != times.back()) times.push_back(time[i]);
                peak[time[i]] = std::max(peak[time[i]], std::fabs(y[i]));
            }
            std::vector<double> chosen;
            if (times.size() <= 6) chosen = times;
            else for (int k = 1; k <= 6; ++k) chosen.push_back(times[(times.size() - 1) * size_t(k) / 6]);
            Graph g;
            g.id = s.name + "_shape";
            g.file = b->name;
            g.title = tx("Shape of the bowed shaft", "휜 축의 형상");
            g.xlabel = POSITION;
            Unit u{"m", "m", 1.0, tx("Bow", "열굽힘"), true};
            choose_length(u, largest({&y}));
            g.ylabel = axis(u);
            for (size_t i = 0; i < b->rows && time[i] == times[0]; ++i) g.x.push_back(1e3 * x[i]);
            for (double c : chosen) {
                char label[40];
                if (times.back() > 600.0) std::snprintf(label, sizeof label, "%.0f min", c / 60.0);
                else std::snprintf(label, sizeof label, "%.4g s", c);
                Curve q{name_text(label), {}, -1, false};
                for (size_t i = 0; i < b->rows; ++i)
                    if (time[i] == c) q.y.push_back(u.scale * y[i]);
                if (q.y.size() == g.x.size()) g.curves.push_back(q);
            }
            add(s, g);
        }
        bowed(s, table(s.name + "_runup"), "amplitude_max");
        add_table(s, table(s.name + "_margins"), tx("Clearances", "간극 여유"));
        add_table(s, table(s.name + "_restart"), tx("Start with the bow", "휜 상태의 재기동"), {"speed"});
        add_table(s, table(s.name + "_summary"), tx("Largest bow", "최대 열굽힘"));
    }
    void bowed(Section& s, const Table* t, const std::string& column) {
        if (!t || !t->numbers("speed")) return;
        std::vector<std::pair<std::string, std::string>> cols;
        for (const Table::Column& c : t->columns)
            if (c.name == column) cols.emplace_back(c.name, "shaft");
            else if (ends_with(c.name, "." + column)) cols.emplace_back(c.name, c.name.substr(0, c.name.size() -
                column.size() - 1));
        add_curves(s, *t, scaled(*t->numbers("speed"), 1.0 / RPM), SPEED,
                   tx("Whirl of the bowed shaft when it starts again", "휜 축의 재기동 시 휘돌림"),
                   {"m", "m", 1.0, tx("Largest whirl radius", "최대 휘돌림 반경"), true}, cols, s.name + "_runup");
    }

    void study(Section& s) {
        const Table* t = table(s.name + "_band");
        if (t && t->numbers("time")) {
            std::vector<std::pair<std::string, std::string>> cols = {{"band_low", "lowest of all runs"},
                {"band_high", "highest of all runs"}};
            for (const Table::Column& c : t->columns)
                if (ends_with(c.name, ".center")) cols.emplace_back(c.name, c.name);
            add_curves(s, *t, scaled(*t->numbers("time"), 1.0 / 60.0), tx("Time [min]", "시간 [분]"),
                       tx("Range of the bow", "열굽힘의 범위"), {"m", "m", 1.0, tx("Bow", "열굽힘"), true}, cols,
                           s.name + "_band");
        }
        const Table* b = table(s.name + "_bow");
        if (b && b->numbers("x")) {
            std::vector<std::pair<std::string, std::string>> cols;
            for (size_t j = 1; j < b->columns.size(); ++j) cols.emplace_back(b->columns[j].name, b->columns[j].name);
            add_curves(s, *b, scaled(*b->numbers("x"), 1e3), POSITION, tx("Shape of the bowed shaft", "휜 축의 형상"),
                       {"m", "m", 1.0, tx("Bow", "열굽힘"), true}, cols, s.name + "_shape");
        }
        bowed(s, table(s.name + "_runup"), "amplitude_max");
        add_table(s, table(s.name + "_sensitivity"), tx("Bow at both ends of the range of each input",
            "각 입력의 범위 양 끝에서의 열굽힘"));
        add_table(s, table(s.name + "_restart"), tx("Start with the bow", "휜 상태의 재기동"), {"speed"});
        add_table(s, table(s.name + "_runs"), tx("Runs", "해석 목록"));
    }

    // STATIC and TIME of the multibody model: the components of each sensor by unit
    void march(Section& s) {
        const Table* t = table(s.name);
        if (!t || t->rows == 0) return;
        if (t->rows == 1) return add_table(s, t, tx("Values at the end", "최종 값"));
        const std::string first = first_column(*t);
        const auto* x = t->numbers(first);
        if (!x) return;
        const Texts xlabel = first == "time" ? TIME : name_text(first);
        for (const DeckView::Named& q : v_.sensors) {
            std::vector<std::string> done;
            for (const Table::Column& c : t->columns) {
                if (!starts_with(c.name, q.name + ".") || !c.numeric) continue;
                const std::string part = c.name.substr(q.name.size() + 1);
                if (q.type == "ENGINE" && (starts_with(part, "speed_") || (part == "status" &&
                    largest({&c.values}) == 0.0))) continue;
                const Quantity u = quantity(q.type, part);
                const std::string id = std::string(u.en) + u.unit;
                if (std::find(done.begin(), done.end(), id) != done.end()) continue;
                done.push_back(id);
                std::vector<std::pair<std::string, std::string>> cols;
                for (const Table::Column& d : t->columns) {
                    if (!starts_with(d.name, q.name + ".") || !d.numeric) continue;
                    const std::string p = d.name.substr(q.name.size() + 1);
                    if (q.type == "ENGINE" && starts_with(p, "speed_")) continue;
                    const Quantity w = quantity(q.type, p);
                    if (std::string(w.en) + w.unit == id) cols.emplace_back(d.name, p);
                }
                add_curves(s, *t, *x, xlabel, tx(q.name + ": " + u.en, q.name + ": " + u.ko),
                           {id, u.unit, u.scale, tx(u.en, u.ko), u.length}, cols, s.name + "_" + q.name + "_" + part);
            }
        }
        if (const Table* c = table(s.name + "_curves")) generic(s, *c);
        if (const Table* k = table(s.name + "_wake")) wake(s, *k);
    }
    void wake(const Section& s, const Table& t) {
        const auto *layer = t.numbers("layer"), *edge = t.numbers("edge"), *g = t.numbers("strength"),
                   *x1 = t.numbers("x1"), *x2 = t.numbers("x2"), *x3 = t.numbers("x3");
        const int k = t.find("line");
        if (k < 0 || !layer || !edge || !g || !x1 || !x2 || !x3 || wakes_.size() >= 3) return;
        const auto& line = t.columns[size_t(k)].text;
        const double big = largest({g});
        if (line.empty() || !(big > 0.0)) return;
        const size_t step = t.rows / 20000 + 1;  // layers of large wakes that are left out
        Wake q;
        q.file = t.name;
        q.title = tx(s.name + ": vortex wakes at the end", s.name + ": 해석 끝의 후류 와류");
        std::map<std::pair<std::string, int>, std::vector<std::array<double, 4>>> lines;
        for (size_t i = 0; i < t.rows; ++i)
            if (size_t((*layer)[i]) % step == 0)
                lines[{line[i], int((*edge)[i])}].push_back({(*x1)[i], (*x2)[i], (*x3)[i], (*g)[i] / big});
        for (const auto& kv : lines)
            if (kv.second.size() > 1) q.lines.push_back(kv.second);
        if (!q.lines.empty()) wakes_.push_back(q);
    }

    // any other analysis: small files as tables, long ones as curves against their first column
    void others(Section& s) {
        for (const auto& kv : paths_)
            if (kv.first == s.name || starts_with(kv.first, s.name + "_")) {
                bool other = false;  // a file of an analysis with a longer name
                for (const DeckView::Named& a : v_.analyses)
                    other = other || (a.name.size() > s.name.size() && starts_with(kv.first, a.name));
                if (other) continue;
                const Table* t = table(kv.first);
                if (t->rows <= MOST_TABLE_ROWS) add_table(s, t, name_text(kv.first));
                else if (s.type != "MODEL_DATA") generic(s, *t);
            }
    }
    void generic(Section& s, const Table& t) {
        const std::string first = first_column(t);
        const auto* x = t.numbers(first);
        if (!x) return;
        std::vector<std::pair<std::string, std::string>> cols;
        for (const Table::Column& c : t.columns)
            if (c.name != first && c.name != v_.study) cols.emplace_back(c.name, c.name);
        if (cols.size() > 4 * MOST_CURVES) cols.resize(4 * MOST_CURVES);
        const bool speed = first == "speed";
        add_curves(s, t, speed ? scaled(*x, 1.0 / RPM) : *x, speed ? SPEED : first == "time" ? TIME : name_text(first),
                   name_text(t.name), {"", "", 1.0, tx("Value", "값"), false}, cols, t.name);
    }
};

std::string replaced(std::string s, const std::string& what, const std::string& by) {
    const size_t k = s.find(what);
    if (k == std::string::npos) throw std::runtime_error("report page without " + what);
    return s.replace(k, what.size(), by);
}

}  // namespace

// value of a result from the rows of its file; throws std::runtime_error if there is none
static double result_value(const ResultInfo& r, const Table& t) {
    const std::vector<double>* v = t.numbers(r.column);
    if (!v)
        throw std::runtime_error("no column '" + r.column + "' with numbers in " + r.file + ".csv" +
                                 present_columns(t, r.column));
    if (r.row) {
        if (size_t(r.row) > v->size())
            throw std::runtime_error("no row " + std::to_string(r.row) + " in " + r.file + ".csv");
        const double y = r.scale * (*v)[size_t(r.row) - 1];
        if (!std::isfinite(y))
            throw std::runtime_error("no value in row " + std::to_string(r.row) + " of " + r.file + ".csv");
        return y;
    }
    const std::vector<double>* x = t.columns[0].numeric ? &t.columns[0].values : nullptr;
    if ((r.ranged || r.last > 0.0 || r.reaching) && !x)
        throw std::runtime_error("the first column of " + r.file + ".csv holds no numbers");
    const double end = x && !x->empty() ? x->back() : 0.0;
    double before = 0.0;  // the first column of the row before
    std::vector<double> use;
    for (size_t i = 0; i < v->size(); ++i) {
        if (!std::isfinite((*v)[i])) continue;
        if (r.ranged && ((*x)[i] < r.x0 * (1.0 - 1e-12) || (*x)[i] > r.x1 * (1.0 + 1e-12))) continue;
        if (r.last > 0.0 && (*x)[i] < end - r.last) continue;
        if (r.reaching) {
            const double d = (*v)[i] - r.level, d0 = use.empty() ? 0.0 : use.back() - r.level;
            if (d == 0.0) return r.scale * (*x)[i];
            if (!use.empty() && (d > 0.0) != (d0 > 0.0))  // linear between the two rows
                return r.scale * (before + d0 / (d0 - d) * ((*x)[i] - before));
            before = (*x)[i];
        }
        use.push_back((*v)[i]);
    }
    if (use.empty())
        throw std::runtime_error("no value of '" + r.column + "' in " + r.file + ".csv" +
                                 (r.ranged ? " for the @RANGE of the column '" + t.columns[0].name + "'" : ""));
    const auto mm = std::minmax_element(use.begin(), use.end());
    if (r.reaching) {
        char b[120];
        std::snprintf(b, sizeof b, " does not reach %.6g; its values lie between %.6g and %.6g", r.level, *mm.first,
                      *mm.second);
        throw std::runtime_error("the column '" + r.column + "' of " + r.file + ".csv" + b);
    }
    double y = use.back();
    switch (r.kind) {
        case ResultInfo::LAST: break;
        case ResultInfo::FIRST: y = use.front(); break;
        case ResultInfo::MAXIMUM: y = *mm.second; break;
        case ResultInfo::MINIMUM: y = *mm.first; break;
        case ResultInfo::AMPLITUDE: y = 0.5 * (*mm.second - *mm.first); break;
        case ResultInfo::MEAN:
            y = 0.0;
            for (double u : use) y += u;
            y /= double(use.size());
            break;
    }
    return r.scale * y;
}

// a remark if the largest or the smallest value of a time analysis lies in the first tenth of the time and that of the
// last fifth differs by more than 5 %: the start is often not what is asked for
static std::string start_remark(const ResultInfo& r, const Table& t, double value) {
    const std::string kind = r.kind == ResultInfo::MAXIMUM ? "largest value"
                             : r.kind == ResultInfo::MINIMUM ? "smallest value"
                             : r.kind == ResultInfo::AMPLITUDE ? "largest or smallest value" : "";
    const Table::Column& x = t.columns[0];
    if (kind.empty() || r.row || r.ranged || r.last > 0.0 || x.name != "time" || !x.numeric || t.rows < 20) return "";
    const std::vector<double>& v = *t.numbers(r.column);
    size_t high = 0, low = 0;
    for (size_t i = 1; i < t.rows; ++i) {
        if (v[i] > v[high] || !std::isfinite(v[high])) high = i;
        if (v[i] < v[low] || !std::isfinite(v[low])) low = i;
    }
    const double first = x.values.front(), span = x.values.back() - first;
    const double at = r.kind == ResultInfo::MAXIMUM ? x.values[high] : r.kind == ResultInfo::MINIMUM ? x.values[low]
                                                    : std::min(x.values[high], x.values[low]);
    ResultInfo end = r;
    end.last = 0.2 * span;
    const double late = result_value(end, t);
    if (at - first > 0.1 * span ||
        std::fabs(late - value) <= 0.05 * std::max(std::fabs(late), std::fabs(value))) return "";
    char b[300];
    std::snprintf(b, sizeof b, "the %s lies at the start of the analysis, at %.4g s. The result of the last 20 %% of "
                               "the time is %.6g%s: for the state after the start add @LAST_PART {%.4g}",
                  kind.c_str(), at, late, (r.unit.empty() ? "" : " " + r.unit).c_str(), end.last);
    return b;
}

std::vector<ResultValue> result_values(const DeckView& view, const std::string& folder) {
    const std::string& study = view.study;
    const auto number = [](double v) {
        char b[40];
        std::snprintf(b, sizeof b, "%.7g", v);
        return std::string(b);
    };
    std::map<std::string, Table> tables;
    std::map<std::string, std::vector<StudyPart>> parts;
    std::vector<ResultValue> out;
    for (size_t i = 0; i < view.info.results.size(); ++i) {
        const ResultInfo& r = view.info.results[i];
        ResultValue q;
        try {
            if (!tables.count(r.file)) {
                if (!exists(folder + "/" + r.file + ".csv"))
                    throw std::runtime_error("no result file " + r.file + ".csv");
                tables[r.file] = read_table(folder + "/" + r.file + ".csv");
                parts[r.file] = study_parts(tables[r.file], study);
            }
            bool found = false;
            // the first message of a value of the parameter, and the other values with a message of this kind
            struct Message {
                std::string first, others;
            } none, start;
            const auto add = [&](Message& m, double value, const std::string& text) {
                if (text.empty()) return;
                if (m.first.empty()) m.first = "for " + study + " = " + number(value) + ", " + text;
                else m.others += (m.others.empty() ? "" : ", ") + number(value);
            };
            for (const StudyPart& p : parts[r.file]) {
                const bool one = r.of_study_value;
                if (one && std::fabs(p.value - r.study_value) > 1e-9 * std::fabs(p.value)) continue;
                const ResultInfo& at = view.info_at(p.value).results[i];  // with the parameters of this value
                if (!one) q.parameter.push_back(p.value), q.values.push_back(NaN);
                try {
                    q.value = result_value(at, p.table);
                    if (!one) q.values.back() = q.value;
                    add(start, p.value, start_remark(at, p.table, q.value));
                    found = true;
                } catch (const std::exception& e) {
                    add(none, p.value, e.what());
                }
                if (one) break;
            }
            for (const Message& m : {none, start})
                if (!m.first.empty())
                    q.message += (q.message.empty() ? "" : "; ") + m.first +
                                 (m.others.empty() ? "" : " (also for " + study + " = " + m.others + ")");
            if (parts[r.file].empty()) {  // no study, or a file without it
                q.value = result_value(r, tables[r.file]);
                q.message = start_remark(r, tables[r.file], q.value);
            } else if (!found && q.message.empty()) {  // no rows for the value of @STUDY_VALUE
                std::string values;
                bool studied = false;
                for (const auto& s : view.study_info) {
                    values += (values.empty() ? "" : ", ") + number(s.first);
                    studied = studied || std::fabs(s.first - r.study_value) <= 1e-9 * std::fabs(s.first);
                }
                throw std::runtime_error(studied ? "no rows for " + study + " = " + number(r.study_value) + " in " +
                                                       r.file + ".csv"
                                                 : "@STUDY_VALUE is none of the values of " + study + ": " + values);
            } else if (!found) {
                throw std::runtime_error(q.message);
            }
            const std::string factor = wrong_scale(r, &tables[r.file]);
            if (!factor.empty()) q.message += (q.message.empty() ? "" : "; ") + factor;
            q.ok = true;
        } catch (const std::exception& e) {
            q.message = e.what();
        }
        out.push_back(q);
    }
    return out;
}

std::string report_json(const ReportInput& in) { return Builder(in).json(); }

std::vector<std::string> write_report(const ReportInput& in) {
    std::vector<std::string> messages;
    std::error_code ec;
    std::filesystem::create_directories(in.folder, ec);
    if (ec) throw std::runtime_error("cannot create the folder '" + in.folder + "': " + ec.message());
    if (!in.model_only) {
        const std::string earlier = earlier_results(in);
        if (!earlier.empty()) messages.push_back(earlier);
    }
    if (!in.model_only && !in.view->info.results.empty()) {
        const std::string& study = in.view->study;
        const std::vector<ResultValue> v = result_values(*in.view, in.folder);
        FILE* f = std::fopen((in.folder + "/results.csv").c_str(), "wb");
        if (!f) throw std::runtime_error("cannot write '" + in.folder + "/results.csv'");
        const auto plain = [](const Texts& t) {  // text without a language as a value of the file
            const auto it = t.find("");
            std::string s = it == t.end() ? "" : it->second;
            s.erase(std::remove(s.begin(), s.end(), '"'), s.end());
            return s;
        };
        std::fprintf(f, "%sname,value,unit,label,reference,source\n", study.empty() ? "" : (study + ",").c_str());
        for (size_t i = 0; i < v.size(); ++i) {
            const ResultInfo& r = in.view->info.results[i];
            if (!v[i].message.empty()) messages.push_back(r.name + ": " + v[i].message);
            for (size_t k = 0; k < std::max<size_t>(v[i].values.size(), 1); ++k) {
                const bool each = !v[i].values.empty();  // a value for each value of the parameter
                const double reference =
                    (each ? in.view->info_at(v[i].parameter[k]) : r.of_study_value ? in.view->info_at(r.study_value)
                                                                                   : in.view->info)
                        .results[i].reference;
                if (each) std::fprintf(f, "%.17g,", v[i].parameter[k]);
                else if (r.of_study_value) std::fprintf(f, "%.17g,", r.study_value);
                else if (!study.empty()) std::fprintf(f, ",");
                std::fprintf(f, "%s,%.10g,%s,\"%s\",", r.name.c_str(), each ? v[i].values[k] : v[i].ok ? v[i].value
                    : NaN, r.unit.c_str(), plain(r.label).c_str());
                if (r.compared) std::fprintf(f, "%.10g", reference);
                std::fprintf(f, ",\"%s\"\n", plain(r.source).c_str());
            }
        }
        std::fclose(f);
    }
    std::string page = asset("report.html");
    page = replaced(page, "/*STYLE*/", asset("style.css"));
    page = replaced(page, "/*SCRIPT*/", asset("viewer.js"));
    page = replaced(page, "/*DATA*/null", report_json(in));
    const std::string path = in.folder + "/report.html";
    FILE* f = std::fopen(path.c_str(), "wb");
    if (!f) throw std::runtime_error("cannot write '" + path + "'");
    const bool ok = std::fwrite(page.data(), 1, page.size(), f) == page.size();
    if (std::fclose(f) != 0 || !ok) throw std::runtime_error("cannot write '" + path + "'");
    return messages;
}

}  // namespace ui
}  // namespace rd
