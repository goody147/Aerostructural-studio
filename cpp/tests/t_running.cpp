// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026 RotorDyn Studio contributors
//
// t_running.cpp - the state of a running engine as the start of the cooling of its rotor: films of a rotor that
// turns, steady points of an engine in a lateral deck and disks added to the sections of a shaft
// (thermal/correlations, gas/engine_model, deck/engine, deck/lateral, deck/thermal).
//
//   (1) the film coefficients of a free disk, of a rotating cylinder and of a rim against the reference package
//       (tests/ref_running.txt), their powers of the speed, and the same functions in the expressions of a deck;
//   (2) the fuel flow at zero net torque of a spool with a given speed: the sign change of the net torque at the
//       returned fuel flow, the ranges without such a fuel flow, the time of a state that does not exist, and the
//       result file of the analysis ENGINE_PERFORMANCE;
//   (3) engine points of a lateral deck: the idle points of the two engine examples against the points of the
//       reference package, the order of parameters and engine points, and input errors;
//   (4) a layout of disks: sections, material zones and core radii against the reference package, and the deck
//       with formulas (tests/decks/thermal_layout.rdk) against the same case with numbers
//       (tests/decks/thermal_layout_values.rdk), down to the bow after the shutdown;
//   (5) the thermal models of two engines (tests/decks/t700_thermal_study.rdk and p400_thermal_study.rdk, the examples
//       of these names with exact numbers) against the cases of the reference package: point of the gas path,
//       sections, disks, films of the running engine, start temperature and film regions;
//   (6) input errors of layouts;
//   (7) an engine whose fuel flow leaves the range of its gas path and returns: the warning with the time and the
//       state, the torques in between, the return at the fuel flow at which the range was left, the warning of a
//       modal analysis, and the run time.
//
// Each comparison prints the difference it measured. The tolerances are about 10 times the differences measured when
// the test was written.
//
//   t_running [folder of the tests] [folder for result files]
//   (defaults tests and build/t_running; run from the folder cpp; engine files from RD_GASPATH_DATA or
//   ../gaspath/data)
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include "core/process.hpp"
#include "deck/deck.hpp"
#include "deck/lateral.hpp"
#include "deck/run.hpp"
#include "deck/study.hpp"
#include "gas/engine_model.hpp"
#include "thermal/correlations.hpp"

using namespace rd;
typedef std::vector<double> Vd;

static bool all_ok = true;
static std::string g_tests = "tests", g_out = "build/t_running";
static const double PI = 3.14159265358979323846;

static void check(const std::string& what, bool ok) {
    std::printf("  %-110s %s\n", what.c_str(), ok ? "OK" : "FAIL");
    all_ok = all_ok && ok;
}
// a measured difference against its limit
static void within(const std::string& what, double d, double tol) {
    char buf[64];
    std::snprintf(buf, sizeof buf, ": %.1e (limit %.0e)", d, tol);
    check(what + buf, d <= tol);
}
static double num(const std::string& s) { return std::strtod(s.c_str(), nullptr); }
static std::string g17(double v) {
    char buf[40];
    std::snprintf(buf, sizeof buf, "%.17g", v);
    return buf;
}
static std::string data_file(const char* name) {
    const char* d = std::getenv("RD_GASPATH_DATA");
    return std::string(d ? d : "../gaspath/data") + "/" + name;
}

struct Reference {
    std::map<std::string, Vd> v;
    explicit Reference(const std::string& path) {
        std::ifstream f(path);
        if (!f) throw std::runtime_error("cannot open " + path);
        for (std::string l; std::getline(f, l);) {
            if (l.empty() || l[0] == '#') continue;
            std::istringstream is(l);
            std::string name;
            size_t n = 0;
            is >> name >> n;
            Vd& x = v[name];
            x.reserve(n);
            for (std::string w; is >> w;) x.push_back(num(w));
            if (x.size() != n) throw std::runtime_error("reference file: wrong count of " + name);
        }
    }
    const Vd& operator()(const std::string& name) const {
        const auto it = v.find(name);
        if (it == v.end()) throw std::runtime_error("reference file: no values named " + name);
        return it->second;
    }
};
static std::string read_text(const std::string& path) {
    std::ifstream f(path, std::ios::binary);
    if (!f) throw std::runtime_error("cannot open " + path);
    std::ostringstream os;
    os << f.rdbuf();
    return os.str();
}
static std::string replaced(std::string text, const std::string& a, const std::string& b) {
    const size_t at = text.find(a);
    if (at == std::string::npos) throw std::runtime_error("the text of the test has no '" + a + "'");
    return text.replace(at, a.size(), b);
}
// largest difference of a value from its reference over the magnitude of the reference (differences for references
// below floor_ are taken over floor_); values without a reference (NaN) are left out; 1e300 for a different count
static double diff(const Vd& a, const Vd& ref, double floor_ = 1e-300) {
    if (a.size() != ref.size()) return 1e300;
    double d = 0.0;
    for (size_t i = 0; i < a.size(); ++i)
        if (ref[i] == ref[i]) d = std::max(d, std::fabs(a[i] - ref[i]) / std::max(std::fabs(ref[i]), floor_));
    return d;
}
static Vd flat(const Eigen::MatrixXd& m) {
    Vd v;
    for (int i = 0; i < m.rows(); ++i)
        for (int j = 0; j < m.cols(); ++j) v.push_back(m(i, j));
    return v;
}
// largest difference of two runs over the largest value of each result
static double run_diff(const deck::ThermalRun& a, const deck::ThermalRun& b) {
    auto part = [](const Vd& x, const Vd& y) {
        if (x.size() != y.size()) return 1e300;
        double d = 0.0, s = 1e-300;
        for (size_t i = 0; i < x.size(); ++i) {
            d = std::max(d, std::fabs(x[i] - y[i]));
            s = std::max(s, std::fabs(y[i]));
        }
        return d / s;
    };
    return std::max({part(a.peak, b.peak), part(flat(a.kap), flat(b.kap)), part(flat(a.dT), flat(b.dT)),
                     part(a.T_mean, b.T_mean), part(flat(a.node_T), flat(b.node_T))});
}
static bool throws(const std::function<void()>& f, const std::string& part) {
    try {
        f();
    } catch (const std::exception& e) {
        const bool ok = std::string(e.what()).find(part) != std::string::npos;
        if (!ok) std::printf("   other message: %s\n", e.what());
        return ok;
    }
    return false;
}
static double param(const deck::LatDeck& d, const std::string& name) {
    for (const auto& kv : d.params)
        if (kv.first == name) return kv.second;
    throw std::runtime_error("the deck has no parameter " + name);
}
static bool noted(const std::vector<std::string>& notes, const std::string& part) {
    for (const std::string& n : notes)
        if (n.find(part) != std::string::npos) return true;
    return false;
}
// a limit that is not given (NaN or infinite) as the value sub
static double given(double v, double sub) { return std::isfinite(v) ? v : sub; }

// ------------------------------------------------------------------------------------------------- (1) films
static void case_films(const Reference& ref) {
    std::printf("films of a rotor that turns\n");
    namespace cor = thermal::cor;
    const Vd& c = ref("film_cases");  // speed, radius, chord, temperature [K], pressure, factor
    Vd disk, cyl, rim;
    bool same = true;
    double p_disk = 0.0, p_cyl = 0.0, p_rim = 0.0;
    for (size_t i = 0; i + 5 < c.size(); i += 6) {
        const double om = c[i], r = c[i + 1], chord = c[i + 2], T = c[i + 3], p = c[i + 4], f = c[i + 5];
        disk.push_back(cor::free_disk_h(om, r, T, p, f));
        cyl.push_back(cor::rotating_cylinder_h(om, 2.0 * r, T, p));
        rim.push_back(cor::rim_h(om, r, chord, T, p));
        const std::map<std::string, double> P = {{"OM", om}, {"R", r}, {"CHORD", chord}, {"T", T}, {"P", p}, {"F", f}};
        same = same && deck::eval_number("h_free_disk(OM, R, T, P, F)", P, "test") == disk.back() &&
               deck::eval_number("h_rotating_cylinder(OM, 2 * R, T, P)", P, "test") == cyl.back() &&
               deck::eval_number("h_rim(OM, R, CHORD, T, P)", P, "test") == rim.back() &&
               deck::eval_number("2 * h_free_disk(OM, R, T, P) + 1", P, "test") ==
                   2.0 * cor::free_disk_h(om, r, T, p) + 1.0;
        p_disk = std::max(p_disk, std::fabs(cor::free_disk_h(2.0 * om, r, T, p, f) / disk.back() /
                                            std::pow(2.0, 0.8) - 1.0));
        p_cyl = std::max(p_cyl, std::fabs(cor::rotating_cylinder_h(2.0 * om, 2.0 * r, T, p) / cyl.back() /
                                          std::pow(2.0, 2.0 / 3.0) - 1.0));
        p_rim = std::max(p_rim, std::fabs(cor::rim_h(2.0 * om, r, chord, T, p) / rim.back() /
                                          std::pow(2.0, 0.8) - 1.0));
    }
    check("12 cases of speed, radius, chord, temperature, pressure and factor", disk.size() == 12);
    within("free disk: coefficient against the reference package", diff(disk, ref("film_free_disk")), 1e-13);
    within("rotating cylinder: coefficient against the reference package", diff(cyl, ref("film_cylinder")), 1e-13);
    within("rim: coefficient against the reference package", diff(rim, ref("film_rim")), 1e-13);
    within("free disk: twice the speed gives 2^0.8 times the coefficient", p_disk, 1e-13);
    within("rotating cylinder: twice the speed gives 2^(2/3) times the coefficient", p_cyl, 1e-13);
    within("rim: twice the speed gives 2^0.8 times the coefficient", p_rim, 1e-13);
    check("the functions in expressions of a deck give the same values; the factor of a free disk is 1 if not given",
          same);
    const std::map<std::string, double> none;
    check("a function with too few or too many values is an error",
          throws([&] { deck::eval_number("h_rim(1, 2)", none, "test"); }, "wrong number of arguments") &&
              throws([&] { deck::eval_number("h_free_disk(1, 2, 3, 4, 5, 6)", none, "test"); },
                     "wrong number of arguments") &&
              throws([&] { deck::eval_number("h_rotating_cylinder(1, 2, 3)", none, "test"); },
                     "wrong number of arguments"));
}

// ------------------------------------------------------------------------------------------------- (2) balance
static void case_balanced(const Reference& ref) {
    std::printf("fuel flow at zero net torque of a spool with a given speed\n");
    const gas::EnginePtr e = gas::load_engine_file(data_file("p400_inferred.gpe"));
    const gas::SteadySolver s(e, {30000.0 * PI / 30.0}, {false});
    const gas::Flight f;
    const gas::SteadyState b = s.balanced(f, 0, 1e-4, 0.02);
    const gas::SteadyState lo = s.solve(f, b.fuel_flow * (1.0 - 1e-6)), hi = s.solve(f, b.fuel_flow * (1.0 + 1e-6));
    check("jet engine at 30,000 rpm: a fuel flow of the range gives zero net torque (status 0)",
          b.status == 0 && lo.status == 0 && hi.status == 0);
    check("the net torque rises with the fuel flow and changes its sign at the returned fuel flow",
          lo.gas.Qnet[0] < 0.0 && hi.gas.Qnet[0] > 0.0);
    within("net torque at the returned fuel flow, as a relative change of the fuel flow",
           2e-6 * std::fabs(b.gas.Qnet[0]) / std::fabs(hi.gas.Qnet[0] - lo.gas.Qnet[0]), 5e-11);
    within("fuel flow against the idle point of the reference package",
           std::fabs(b.fuel_flow / ref("p400_point")[1] - 1.0), 1e-9);
    const gas::SteadyState low = s.balanced(f, 0, 1e-4, 1e-3), high = s.balanced(f, 0, 5e-3, 0.02);
    check("a range below it or above it: status 6 and the state of the end with the smaller net torque",
          low.status == 6 && high.status == 6 && low.fuel_flow == 1e-3 && high.fuel_flow == 5e-3 &&
              low.gas.Qnet[0] < 0.0 && high.gas.Qnet[0] > 0.0);

    // turboshaft: the gas generator is found at each fuel flow, and the power turbine turns without load at one of
    // them; above it the power turbine delivers torque, and below the range the gas generator has no steady state
    const gas::EnginePtr t = gas::load_engine_file(data_file("t700_ballin.gpe"));
    const gas::SteadySolver s2(t, {3000.0, 20900.0 * PI / 30.0}, {true, false});
    const gas::SteadyState idle2 = s2.balanced(f, 1, 0.014, 0.02);
    const gas::SteadyState lo2 = s2.solve(f, idle2.fuel_flow * (1.0 - 1e-6), &idle2),
                           hi2 = s2.solve(f, idle2.fuel_flow * (1.0 + 1e-6), &idle2);
    check("turboshaft with a free gas generator: the power turbine turns without load at a fuel flow of the range",
          idle2.status == 0 && idle2.fuel_flow > 0.014 && idle2.fuel_flow < 0.02 && lo2.gas.Qnet[1] < 0.0 &&
              hi2.gas.Qnet[1] > 0.0);
    within("net torque of the power turbine there, as a relative change of the fuel flow",
           2e-6 * std::fabs(idle2.gas.Qnet[1]) / std::fabs(hi2.gas.Qnet[1] - lo2.gas.Qnet[1]), 1e-10);
    within("net torque of the gas generator there [N m]", std::fabs(idle2.gas.Qnet[0]), 1e-9);
    const gas::SteadyState loaded = s2.balanced(f, 1, 0.018, 0.02);
    check("a range in which the power turbine delivers torque: status 6 and the state of the lower end",
          loaded.status == 6 && loaded.fuel_flow == 0.018 && loaded.gas.Qnet[1] > 0.0);
    const auto t0 = std::chrono::steady_clock::now();
    const gas::SteadyState absent = s2.solve(f, 0.012);
    const gas::SteadyState ends = s2.balanced(f, 1, 0.012, 0.02);
    const double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    char line[160];
    std::snprintf(line, sizeof line, "a fuel flow without a steady state of the gas generator is reported (status %d, "
                                     "%d) in %.2f s", absent.status, ends.status, wall);
    check(line, absent.status != 0 && ends.status != 0 && ends.status != 6 && wall < 5.0);

    // analysis of a deck: one row for each flight condition
    std::filesystem::create_directories(g_out);
    for (const char* name : {"IDLE.csv", "NONE.csv", "log.txt"}) std::remove((g_out + "/" + name).c_str());
    const std::string text =
        "@ANALYSIS_DEFINITION {\n"
        "    @ANALYSIS_NAME {IDLE} {\n"
        "        @ANALYSIS_TYPE {ENGINE_PERFORMANCE} @ENGINE_FILE {" + data_file("p400_inferred.gpe") + "}\n"
        "        @SPOOL_SPEEDS {30000 * RPM} @ALTITUDES {0, 2000} @MACH_NUMBERS {0, 0.2}\n"
        "        @BALANCED_SPOOL {1} @CORRECTED_FUEL_FLOW_RANGE {1e-4, 0.02}\n"
        "    }\n"
        "    @ANALYSIS_NAME {NONE} {\n"
        "        @ANALYSIS_TYPE {ENGINE_PERFORMANCE} @ENGINE_FILE {" + data_file("p400_inferred.gpe") + "}\n"
        "        @SPOOL_SPEEDS {30000 * RPM} @BALANCED_SPOOL {1} @CORRECTED_FUEL_FLOW_RANGE {1e-4, 1e-3}\n"
        "    }\n"
        "}\n";
    deck::RunOptions o;
    o.outdir = g_out;
    o.verbose = false;
    deck::run_blocks(deck::parse_text(text, "balanced.rdk"), "balanced.rdk", o);
    auto table = [&](const std::string& name, std::vector<std::string>& cols) {
        std::ifstream in(g_out + "/" + name);
        std::string l;
        std::getline(in, l);
        cols.clear();
        std::istringstream h(l);
        for (std::string w; std::getline(h, w, ',');) cols.push_back(w);
        std::vector<Vd> rows;
        while (std::getline(in, l)) {
            std::istringstream is(l);
            Vd r;
            for (std::string w; std::getline(is, w, ',');) r.push_back(num(w));
            rows.push_back(r);
        }
        return rows;
    };
    std::vector<std::string> cols;
    const std::vector<Vd> idle = table("IDLE.csv", cols);
    auto col = [&](const std::string& name) {
        return size_t(std::find(cols.begin(), cols.end(), name) - cols.begin());
    };
    bool rows = idle.size() == 4 && col("net_thrust") < cols.size();
    double q = 0.0;
    for (size_t i = 0; i < idle.size() && rows; ++i) {
        rows = rows && idle[i].size() == cols.size() && idle[i][col("status")] == 0.0 &&
               idle[i][col("speed_1")] == 30000.0 * (PI / 30.0);
        q = std::max(q, std::fabs(idle[i][col("torque_1")]));
    }
    check("ENGINE_PERFORMANCE: one row for each of the 4 flight conditions, all found, at the given speed", rows);
    within("largest net torque of the rows [N m]", q, 1e-10);
    check("the row at sea level and rest has the fuel flow of the function, which falls with the altitude",
          rows && idle[0][col("fuel_flow")] == b.fuel_flow && idle[2][col("fuel_flow")] < idle[0][col("fuel_flow")]);
    const std::vector<Vd> none = table("NONE.csv", cols);
    check("a range without such a fuel flow gives a row with the status 6",
          none.size() == 1 && none[0][col("status")] == 6.0);
}

// ------------------------------------------------------------------------------------------------- (3) points
static void case_points(const Reference& ref) {
    std::printf("engine points of a lateral deck\n");
    using namespace deck;
    const std::string model = read_text(g_tests + "/decks/thermal_regions.rdk");
    const std::string t700 = data_file("t700_ballin.gpe"), p400 = data_file("p400_inferred.gpe");
    auto build = [&](const std::string& head) { return build_lateral(parse_text(head + model, "points.rdk")); };
    // parameters from the values of the point IDLE, in the order of the reference: speed of the first spool [rpm],
    // fuel flow, net thrust, then the total temperature [deg C] and the total pressure behind the inlet, the
    // compressor, the burner and the turbine of the first spool
    auto values = [](const std::string& turbine) {
        std::string t =
            "@PARAMETERS { @N1 {IDLE_speed_1 * 30 / PI} @WF {IDLE_fuel_flow} @FN {IDLE_net_thrust}\n"
            "    @T_INL {IDLE_INL_total_temperature - 273.15} @P_INL {IDLE_INL_total_pressure}\n"
            "    @T_CMP {IDLE_CMP_total_temperature - 273.15} @P_CMP {IDLE_CMP_total_pressure}\n"
            "    @T_BRN {IDLE_BRN_total_temperature - 273.15} @P_BRN {IDLE_BRN_total_pressure}\n"
            "    @T_EXP {IDLE_EXP_total_temperature - 273.15} @P_EXP {IDLE_EXP_total_pressure} @Q1 {IDLE_torque_1} }\n";
        for (size_t at; (at = t.find("IDLE_EXP")) != std::string::npos;) t.replace(at + 5, 3, turbine);
        return t;
    };
    auto point = [](const LatDeck& d) {
        Vd v;
        for (const char* n : {"N1", "WF", "FN", "T_INL", "P_INL", "T_CMP", "P_CMP", "T_BRN", "P_BRN", "T_EXP", "P_EXP"})
            v.push_back(param(d, n));
        return v;
    };
    const Vd &rt = ref("t700_point"), &rp = ref("p400_point");
    // turboshaft at ground idle: the gas generator is free
    const std::string free_head =
        "@PARAMETERS { @NP {20900} }\n"
        "@ENGINE_POINT_DEFINITION { @ENGINE_POINT_NAME {IDLE} { @ENGINE_FILE {" + t700 + "}\n"
        "    @SPOOL_SPEEDS {FREE, NP * RPM} @FUEL_FLOWS {125.0 * 0.45359237 / 3600.0} } }\n";
    const LatDeck a = build(free_head + values("GGT"));
    within("turboshaft, free gas generator: speed, thrust and stations against the reference point",
           diff(point(a), rt), 8e-8);
    within("net torque of the free gas generator [N m]", std::fabs(param(a, "Q1")), 1e-9);
    bool hidden = true;
    for (const auto& kv : a.params) hidden = hidden && kv.first.compare(0, 5, "IDLE_") != 0;
    check("a note of the model names the point; its values are no parameters of the deck for a study",
          noted(a.notes, "engine point IDLE of the engine file") && noted(a.notes, "parameters IDLE_...") && hidden);
    // the same point with the speed of the reference given
    const LatDeck g = build("@ENGINE_POINT_DEFINITION { @ENGINE_POINT_NAME {IDLE} { @ENGINE_FILE {" + t700 + "}\n"
                            "    @SPOOL_SPEEDS {" + g17(rt[0]) + " * PI / 30, 20900 * RPM}\n"
                            "    @FUEL_FLOWS {125.0 * 0.45359237 / 3600.0} } }\n" + values("GGT"));
    within("turboshaft, speed of the reference point given: the same values", diff(point(g), rt), 1e-11);
    // jet engine at a given speed
    const std::string jet = "@ENGINE_POINT_DEFINITION { @ENGINE_POINT_NAME {IDLE} { @ENGINE_FILE {" + p400 + "}\n"
                            "    @SPOOL_SPEEDS {30000.0 * PI / 30} @BALANCED_SPOOL {1}\n"
                            "    @CORRECTED_FUEL_FLOW_RANGE {LOW, HIGH} } }\n";
    const std::string jet_ok = replaced(jet, "LOW, HIGH", "1e-4, 0.02");
    const LatDeck j = build(jet_ok + values("TRB"));
    within("jet engine at 30,000 rpm, fuel flow from zero net torque: values against the reference point",
           diff(point(j), rp), 1e-9);
    const LatDeck w = build(replaced(jet, "\n    @CORRECTED_FUEL_FLOW_RANGE {LOW, HIGH}", "") + values("TRB"));
    within("the same point with the range of the fuel flow from the compressor map", diff(point(w), rp), 1e-9);
    // a point at a limit, and a second point that uses the first
    const LatDeck l = build(
        "@ENGINE_POINT_DEFINITION {\n"
        "    @ENGINE_POINT_NAME {HOT} { @ENGINE_FILE {" + t700 + "} @SPOOL_SPEEDS {FREE, 20900 * RPM}\n"
        "        @LIMIT {TEMPERATURE, BRN, 1300} @CORRECTED_FUEL_FLOW_RANGE {0.014, 0.08} }\n"
        "    @ENGINE_POINT_NAME {SAME} { @ENGINE_FILE {" + t700 + "} @SPOOL_SPEEDS {FREE, 20900 * RPM}\n"
        "        @FUEL_FLOWS {HOT_fuel_flow} }\n"
        "}\n"
        "@PARAMETERS { @T4 {HOT_BRN_total_temperature} @WF {HOT_fuel_flow} @WF2 {SAME_fuel_flow}\n"
        "    @DT {SAME_BRN_total_temperature - HOT_BRN_total_temperature} @DN {SAME_speed_1 / HOT_speed_1 - 1} }\n");
    within("a point at a limit: temperature behind the burner over the limit, minus 1",
           std::fabs(param(l, "T4") / 1300.0 - 1.0), 1e-12);
    check("the note names the limit; a second point takes the fuel flow of the first",
          noted(l.notes, "at the limit") && param(l, "WF") == param(l, "WF2"));
    within("the second point against the first: temperature behind the burner [K] and relative speed",
           std::max(std::fabs(param(l, "DT")), std::fabs(param(l, "DN"))), 5e-9);
    // errors
    const std::string one = "@ENGINE_POINT_DEFINITION { @ENGINE_POINT_NAME {IDLE} { @ENGINE_FILE {" + t700 + "}\n"
                            "    @SPOOL_SPEEDS {FREE, 20900 * RPM} @FUEL_FLOWS {0.0157} } }\n";
    auto fails = [&](const std::string& head, const std::string& part) {
        return throws([&] { build(head); }, part);
    };
    check("the parameters above an engine point do not know its values",
          fails("@PARAMETERS { @WF {IDLE_fuel_flow} }\n" + one, "unknown name 'IDLE_fuel_flow'"));
    check("a point is one steady state: two fuel flows, two altitudes and fuel fractions are errors",
          fails(replaced(one, "{0.0157}", "{0.0157, 0.02}"), "an engine point is one steady state") &&
              fails(replaced(one, "@FUEL_FLOWS", "@ALTITUDES {0, 1000} @FUEL_FLOWS"),
                    "an engine point is one steady state") &&
              fails(replaced(one, "@FUEL_FLOWS {0.0157}",
                             "@LIMIT {TEMPERATURE, BRN, 1300} @CORRECTED_FUEL_FLOW_RANGE {0.014, 0.08} "
                             "@FUEL_FRACTIONS {0.5}"),
                    "an engine point is one steady state"));
    check("names: a digit at the start, a point given twice, a parameter of the point defined already",
          fails(replaced(one, "{IDLE}", "{1A}"), "the name of an engine point starts the names of parameters") &&
              fails(replaced(one, "@ENGINE_POINT_NAME {IDLE} {", "@ENGINE_POINT_NAME {IDLE} { @ENGINE_FILE {" + t700 +
                                      "} @SPOOL_SPEEDS {FREE, 2000} @FUEL_FLOWS {0.02} } @ENGINE_POINT_NAME {IDLE} {"),
                    "defined twice") &&
              fails("@PARAMETERS { @IDLE_fuel_flow {1} }\n" + one, "the parameter IDLE_fuel_flow is defined already"));
    check("a point without a steady state is an error with the status of the analysis",
          fails(replaced(one, "{0.0157}", "{0.004}"), "has no such steady state (status ") &&
              fails(replaced(jet, "LOW, HIGH", "1e-4, 1e-3"), "has no such steady state (status 6 "));
    check("balanced spool: a free spool, a fuel flow beside it, a spool that the engine does not have",
          fails(replaced(jet_ok, "{30000.0 * PI / 30}", "{FREE}"), "the balanced spool needs a given speed") &&
              fails(replaced(jet_ok, "@BALANCED_SPOOL", "@FUEL_FLOWS {0.002} @BALANCED_SPOOL"),
                    "give one of @FUEL_FLOWS, @LIMIT blocks and @BALANCED_SPOOL") &&
              fails(replaced(jet_ok, "@BALANCED_SPOOL {1}", "@BALANCED_SPOOL {2}"), "spool"));
    check("a range of the fuel flow with given fuel flows is an error",
          fails(replaced(one, "@FUEL_FLOWS", "@CORRECTED_FUEL_FLOW_RANGE {0.01, 0.02} @FUEL_FLOWS"),
                "only with @LIMIT blocks or @BALANCED_SPOOL"));
}

// ------------------------------------------------------------------------------------------------- (4) layout
// numbers of a thermal model that the layout, the films of the running rotor and the regions define
static Vd model_values(const deck::ThermalDeck& t) {
    Vd v;
    for (const auto& s : t.sections) v.insert(v.end(), {s.x0, s.x1, s.ro, s.ri, s.A, s.I});
    for (const auto& z : t.zones) v.insert(v.end(), {z.x0, z.x1, z.r0, z.r1, double(z.material)});
    for (const auto& c : t.core) v.insert(v.end(), {c.x0, c.x1, c.rc});
    for (const auto& f : t.running)
        v.insert(v.end(), {double(f.on.surface), given(f.on.x0, -1e30), given(f.on.x1, 1e30), f.h, f.T,
                           given(f.on.r_min, -1e30), given(f.on.r_max, 1e30)});
    v.insert(v.end(), {t.running_start, t.T_amb, double(t.running_iterations)});
    for (const auto& r : t.regions)
        v.insert(v.end(), {double(r.situation), given(r.on.x0, -1e30), given(r.on.x1, 1e30), given(r.on.r_min, -1e30),
                           given(r.on.r_max, 1e30), r.Di, r.Do, given(r.T_casing, -1.0), r.draft});
    return v;
}
static void case_layout(const Reference& ref) {
    std::printf("disks added to the sections of a shaft\n");
    using namespace deck;
    const std::string text = read_text(g_tests + "/decks/thermal_layout.rdk");
    const LatDeck d = build_lateral(parse_text(text, "thermal_layout.rdk"));
    const LatDeck v = build_lateral(parse_file(g_tests + "/decks/thermal_layout_values.rdk"));
    const ThermalDeck& t = d.thermal;
    Vd iv, disks;
    for (const auto& s : t.sections) iv.insert(iv.end(), {s.x0, s.x1, s.ro, s.ri});
    for (size_t i = 0; i < t.zones.size() && i < t.core.size(); ++i) {
        // the inner radius of the reference: that of the section under the disk for the first disk, the core radius
        // for the second, and the given value for the third
        const double r_in = i == 0 ? t.sections[1].ri : i == 1 ? t.core[i].rc : 0.010;
        disks.insert(disks.end(), {t.zones[i].x0, t.zones[i].x1, t.zones[i].x1 - t.zones[i].x0, r_in, t.core[i].rc});
    }
    check("three disks on four segments give 8 sections (a face near a limit moved onto it, near radii joined)",
          t.sections.size() == 8 && t.zones.size() == 3 && t.core.size() == 3);
    within("sections of the layout (limits and radii) against the reference package", diff(iv, ref("layout_intervals")),
           1e-14);
    within("faces, widths, inner radii and core radii of the disks against the reference package",
           diff(disks, ref("layout_disks")), 1e-14);
    bool zones = t.zones.size() == 3;
    for (size_t i = 0; i < t.zones.size() && zones; ++i)
        zones = t.zones[i].r1 == 1e30 && std::fabs(t.zones[i].r0 - (t.core[i].rc - 1e-9)) < 1e-15 &&
                t.zones[i].x0 == t.core[i].x0 && t.zones[i].x1 == t.core[i].x1;
    check("each disk is a zone of its material above its core radius, on the span of its core radius", zones);
    check("notes of the model: the layout with its sections, and each disk",
          noted(t.notes, "layout of the shaft ROT with 3 disks: 8 sections") && noted(t.notes, "disk FAN: x = ") &&
              noted(t.notes, "disk MID: x = ") && noted(t.notes, "disk TURB: x = "));
    check("the deck with numbers holds the same counts of sections, zones, films and regions",
          v.thermal.sections.size() == 8 && v.thermal.zones.size() == 3 && v.thermal.running.size() == 8 &&
              t.running.size() == 8 && v.thermal.regions.size() == 4 && t.regions.size() == 4);
    within("deck with formulas against the deck with numbers: all values of the thermal model",
           diff(model_values(t), model_values(v.thermal), 1e-30), 1e-14);
    const lat::System s(d.model);
    ThermalOptions o;
    o.t_end = 600.0, o.dt = 30.0, o.out_every = 2;
    const StudyPoint u{};
    const ThermalRun r1 = run_thermal(s, study_deck(t, FORM_STAGNANT_CAP, u), o, {}, {});
    const ThermalRun r2 = run_thermal(s, study_deck(v.thermal, FORM_STAGNANT_CAP, u), o, {}, {});
    char line[200];
    std::snprintf(line, sizeof line, "cooling from the field of the running rotor (mean temperature %.0f to %.0f "
                                     "deg C): bow %.2e m",
                  *std::min_element(r1.T_mean.begin(), r1.T_mean.end()),
                  *std::max_element(r1.T_mean.begin(), r1.T_mean.end()), r1.peak_max);
    check(line, r1.peak_max > 1e-7 && *std::max_element(r1.T_mean.begin(), r1.T_mean.end()) > 100.0);
    within("bow, curvature and temperatures of the two decks over 600 s", run_diff(r1, r2), 1e-12);
    // the same layout on a Delaunay mesh
    const LatDeck m = build_lateral(parse_text(replaced(text, "@BODY {ROT} @LEVEL {2}", "@MESH {DELAUNAY} @BODY {ROT} "
                                                                                         "@LEVEL {2}"),
                                               "thermal_layout_mesh.rdk"));
    const ThermalRun r3 = run_thermal(s, study_deck(m.thermal, FORM_STAGNANT_CAP, u), o, {}, {});
    std::snprintf(line, sizeof line, "@MESH {DELAUNAY} with a layout: mesh of %d nodes and %d triangles",
                  int(m.thermal.mesh_nodes.rows()), int(m.thermal.mesh_tris.rows()));
    check(line, m.thermal.mesh_nodes.rows() > 100 && t.mesh_nodes.rows() == 0 &&
                    noted(m.thermal.notes, "Delaunay mesh of") && noted(t.notes, "stepped mesh"));
    within("largest bow on the Delaunay mesh against the stepped mesh", std::fabs(r3.peak_max / r1.peak_max - 1.0),
           2e-2);
}

// ------------------------------------------------------------------------------------------------- (5) examples
static void case_example(const Reference& ref, const std::string& engine, const std::vector<const char*>& names,
                         double tol_point) {
    using namespace deck;
    const LatDeck d = build_lateral(parse_file(g_tests + "/decks/" + engine + "_thermal_study.rdk"));
    const ThermalDeck& t = d.thermal;
    const Vd& rp = ref(engine + "_point");  // speed [rpm], fuel flow, thrust, then Tt [deg C] and Pt of four stations
    // parameters of the deck: speed [rad/s], inlet temperature, delivery temperature and pressure, temperatures
    // behind the burner and behind the turbine
    Vd point, want = {rp[0] * PI / 30.0, rp[3], rp[5], rp[6], rp[7], rp[9]};
    for (const char* n : names) point.push_back(param(d, n));
    within(engine + ": point of the gas path against the reference case", diff(point, want), tol_point);
    Vd sec, zones, core, disks, films, regions;
    for (const auto& s : t.sections) sec.insert(sec.end(), {s.x0, s.x1, s.ro, s.ri, s.A, s.I});
    for (const auto& z : t.zones) zones.insert(zones.end(), {z.x0, z.x1, z.r0, z.r1 == 1e30 ? 1e9 : z.r1});
    for (const auto& c : t.core) core.insert(core.end(), {c.x0, c.x1, c.rc});
    const Vd& rd = ref(engine + "_disks");  // faces, width and inner radius of each disk
    for (size_t i = 0; i < t.zones.size(); ++i)
        disks.insert(disks.end(), {t.zones[i].x0, t.zones[i].x1, t.zones[i].x1 - t.zones[i].x0, std::nan("")});
    Vd rd_faces = rd;
    for (size_t i = 3; i < rd_faces.size(); i += 4) rd_faces[i] = std::nan("");
    for (const auto& f : t.running)
        films.insert(films.end(), {given(f.on.x0, -1e30), given(f.on.x1, 1e30), f.h, f.T, given(f.on.r_min, -1e30),
                                   given(f.on.r_max, 1e30)});
    for (const auto& r : t.regions) regions.insert(regions.end(), {r.on.x0, r.on.x1, r.Di, r.Do, r.T_casing});
    char line[200];
    std::snprintf(line, sizeof line, "%s: %d sections, %d disks, %d films of the running engine, %d regions",
                  engine.c_str(), int(t.sections.size()), int(t.zones.size()), int(t.running.size()),
                  int(t.regions.size()));
    check(line, sec.size() == ref(engine + "_sections").size() && zones.size() == ref(engine + "_zones").size() &&
                    films.size() == ref(engine + "_films").size() &&
                    regions.size() == ref(engine + "_regions").size());
    within(engine + ": sections (limits, radii, area, second moment)", diff(sec, ref(engine + "_sections")), 1e-14);
    within(engine + ": faces and widths of the disks", diff(disks, rd_faces), 1e-14);
    within(engine + ": material zones of the disks", diff(zones, ref(engine + "_zones")), 1e-14);
    within(engine + ": core radii", diff(core, ref(engine + "_core")), 1e-14);
    within(engine + ": films of the running engine (span, coefficient, temperature, radial limits)",
           diff(films, ref(engine + "_films")), tol_point);
    within(engine + ": temperature at the start of the iteration on the field of the running engine",
           std::fabs(t.running_start / ref(engine + "_start")[0] - 1.0), tol_point);
    within(engine + ": regions (span, rotor diameter, casing diameter, casing temperature)",
           diff(regions, ref(engine + "_regions")), tol_point);
}
static void case_examples(const Reference& ref) {
    std::printf("thermal models of the two engine examples\n");
    // the reference finds the speed of the gas generator of the turboshaft within 1e-3 rpm (3e-8 of the speed)
    case_example(ref, "t700", {"OM", "T2", "T3", "P3", "T41", "T45"}, 7e-8);
    case_example(ref, "p400", {"OM", "T1", "T2", "P2", "T4", "T5"}, 1e-9);
}

// ------------------------------------------------------------------------------------------------- (6) errors
static void case_errors() {
    std::printf("input errors of layouts\n");
    using namespace deck;
    const std::string text = read_text(g_tests + "/decks/thermal_layout.rdk");
    auto fails = [&](const std::string& a, const std::string& b, const std::string& part) {
        return throws([&] { build_lateral(parse_text(replaced(text, a, b), "layout_error.rdk")); }, part);
    };
    const std::string fan = "@DISK_LAYOUT {FAN, 0.05, ti, BORE, 0.012}";
    const std::string mid = "@DISK_LAYOUT {MID, 0.04, steel, SHAFT, INNER}";
    check("a disk of the layout: five values, a disk of the shaft, given once",
          fails(fan, "@DISK_LAYOUT {FAN, 0.05, ti, BORE}", "expected {disk, rim radius, thermal material") &&
              fails(fan, "@DISK_LAYOUT {NONE, 0.05, ti, BORE, INNER}", "no disk named 'NONE' on the shaft ROT") &&
              fails(mid, "@DISK_LAYOUT {FAN, 0.04, steel, SHAFT, INNER}", "disk given twice"));
    check("radii: the rim above the inner radius, the core radius below the rim and above the bore",
          fails(fan, "@DISK_LAYOUT {FAN, 0.005, ti, BORE, INNER}", "expected a rim radius above the inner") &&
              fails(fan, "@DISK_LAYOUT {FAN, 0.05, ti, -0.01, INNER}", "expected a rim radius above the inner") &&
              fails(fan, "@DISK_LAYOUT {FAN, 0.05, ti, BORE, 0.06}", "expected a core radius above 0 and below") &&
              fails(fan, "@DISK_LAYOUT {FAN, 0.05, ti, 0, INNER}", "expected a core radius above 0 and below") &&
              fails(fan, "@DISK_LAYOUT {FAN, 0.05, ti, BORE, INNER}", "the core radius 0.006 leaves no metal on x = "));
    check("a disk without mass, a disk beyond the end of the shaft, an unknown thermal material",
          fails("@DISK_NAME {FAN} { @LOCATION {ROT, 0.05} @MASS {0.6824131370980381}",
                "@DISK_NAME {FAN} { @LOCATION {ROT, 0.05} @MASS {0.0}", "the disk has no mass") &&
              fails("@DISK_NAME {FAN} { @LOCATION {ROT, 0.05}", "@DISK_NAME {FAN} { @LOCATION {ROT, 0.005}",
                    "a disk of the layout reaches beyond the end of the shaft ROT") &&
              fails(fan, "@DISK_LAYOUT {FAN, 0.05, brass, BORE, INNER}", "brass"));
    check("a layout needs level 2 and takes neither sections, a profile, a mesh of nodes nor a detection of cores",
          fails("@LEVEL {2}", "@LEVEL {1}", "a layout of disks needs level 2") &&
              fails(fan, fan + " @SECTION {0.0, 0.3, 0.02, 0.0}",
                    "the disks of a layout are added to the shaft: @SECTION is not given") &&
              fails(fan, fan + " @CORE_DETECTION {1.5, 0.5}",
                    "the disks of the layout have their core radii: no @CORE_DETECTION") &&
              fails(fan, fan + " @MESH_NODES {0, 0, 1, 0, 0, 1} @MESH_TRIANGLES {1, 2, 3}",
                    "give either @DISK_LAYOUT or a mesh of nodes and triangles") &&
              throws([&] {
                  std::string t = replaced(text, fan, fan + " @PROFILE {STEPS}");
                  build_lateral(parse_text("@PROFILE_DEFINITION { @PROFILE_NAME {STEPS} { @OUTER {0, 0.02, 0.3, 0.02} "
                                           "} }\n" + t, "layout_error.rdk"));
              }, "the disks of a layout are added to the shaft: @PROFILE is not given"));
    // which disks have their metal in the thermal model
    auto remark = [&](const std::string& deck) {
        const LatDeck d = build_lateral(parse_text(deck, "layout_remark.rdk"));
        return d.notes.empty() ? std::string() : d.notes.back();
    };
    auto ends = [](const std::string& s, const std::string& part) {
        return s.size() >= part.size() && s.compare(s.size() - part.size(), part.size(), part) == 0;
    };
    const std::string all = remark(text),
                      extra = remark(replaced(text, "@DISK_DEFINITION {",
                                              "@DISK_DEFINITION {\n    @DISK_NAME {EXTRA} { @LOCATION {ROT, 0.2} "
                                              "@MASS {0.1} }"));
    std::printf("   %s\n", all.c_str());
    check("the check of a deck names the disks with metal in the thermal model, with their radii and widths",
          all.find("the metal of the disks FAN (radii 0.006 and 0.05 m, width ") == 0 &&
              all.find("), MID (radii ") != std::string::npos && all.find("), TURB (radii 0.01 and ") !=
              std::string::npos && ends(all, ") takes part in the heat transfer (@DISK_LAYOUT)"));
    check("and the disks without metal there",
          ends(extra, " takes part in the heat transfer (@DISK_LAYOUT); that of the disk EXTRA does not take part in "
                      "it"));
    const std::string plain =
        "@MATERIAL_DEFINITION { @MATERIAL_NAME {S} { @YOUNG_MODULUS {2e11} @POISSON_RATIO {0.3} @DENSITY {7850} } }\n"
        "@SHAFT_DEFINITION { @SHAFT_NAME {R} { @SPEED_RATIO {1} @ELEMENT_LENGTH {0.05} @MATERIAL_NAME {S}\n"
        "    @SEGMENT { @X {0, 1} @OUTER_DIAMETER {0.08} } } }\n"
        "@LINK_DEFINITION { @LINK_NAME {A} { @POINT_A {R, 0} @STIFFNESS {1e7} }\n"
        "                   @LINK_NAME {B} { @POINT_A {R, 1} @STIFFNESS {1e7} } }\n"
        "@THERMAL_MODEL_DEFINITION { @BODY {R} @INITIAL_TEMPERATURE {300} }\n"
        "@FILM_DEFINITION { @FILM_NAME {F} { @FILM_TYPE {CONSTANT} @SURFACE {OUTER} @COEFFICIENT {12, -3} } }\n"
        "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {C} { @ANALYSIS_TYPE {THERMAL_BOW} @END_TIME {60} @TIME_STEP {30} } }\n";
    check("a thermal model made from the segments of the shaft has no metal of the disks; without disks no remark",
          remark(plain + "@DISK_DEFINITION { @DISK_NAME {D1} { @LOCATION {R, 0.4} @MASS {5} }\n"
                         "    @DISK_NAME {D2} { @LOCATION {R, 0.6} @MASS {5} } }\n") ==
                  "the metal of the disks D1, D2 does not take part in the heat transfer: the thermal model has the "
                  "segments of the shaft only (@DISK_LAYOUT adds a disk whose dimensions are given)" &&
              remark(plain).empty());
    check("names of the disks: a parameter of the deck with the name of a limit of a disk is an error",
          fails("@T_AMB {20.0} }", "@T_AMB {20.0} @FAN_X0 {0.04} }", "the parameter FAN_X0 is defined already"));
    check("@MESH without a profile or a layout is an error",
          throws([&] {
              std::string t = text;
              for (const char* k : {"FAN", "MID", "TURB"}) {
                  const size_t a = t.find(std::string("    @DISK_LAYOUT {") + k);
                  t.erase(a, t.find('\n', a) - a + 1);
              }
              t = replaced(t, "@BODY {ROT} @LEVEL {2}", "@MESH {STEPPED} @BODY {ROT} @LEVEL {2}");
              build_lateral(parse_text(t, "layout_error.rdk"));
          }, "@MESH chooses the mesh of a profile (@PROFILE or @DISK_LAYOUT)"));
}

// ------------------------------------------------------------------------------------ (7) no steady state of an engine
static void case_lost_engine() {
    std::printf("an engine without a steady state of its gas path\n");
    using namespace deck;
    const std::string dir = g_out + "/lost_engine";
    std::filesystem::create_directories(dir);
    // spools of constant speed; the fuel flow is 0.051 kg/s and more than the gas path takes in between
    const auto run = [&](const std::string& fuel, double end, const std::string& more, double& seconds) {
        const std::string text =
            "@ENGINE_DEFINITION { @ENGINE_NAME {ENG} { @ENGINE_FILE {" + data_file("t700_ballin.gpe") + "}\n"
            "    @SPOOL_NAME {GG} { @SPOOL_MODE {INTERNAL} @INERTIA {1e4} @INITIAL_SPEED {40682 * RPM} }\n"
            "    @SPOOL_NAME {PT} { @SPOOL_MODE {INTERNAL} @INERTIA {1e4} @INITIAL_SPEED {20900 * RPM} }\n"
            "    @FUEL_FLOW {" + fuel + "} } }\n"
            "@SENSOR_DEFINITION { @SENSOR_NAME {E} { @SENSOR_TYPE {ENGINE} @OBJECT_NAME {ENG} } }\n"
            "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {RUN} { @ANALYSIS_TYPE {TIME} @TIME_STEP {1e-3} @FINAL_TIME {" +
            g17(end) + "} }" + more + " }\n";
        RunOptions o;
        o.outdir = dir;
        o.verbose = false;
        const auto t0 = std::chrono::steady_clock::now();
        run_blocks(parse_text(text, "lost_engine.rdk"), "lost_engine.rdk", o);
        seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        std::vector<Vd> rows;
        std::ifstream f(dir + "/RUN.csv");
        std::string line;
        for (std::getline(f, line); std::getline(f, line);) {
            Vd r;
            std::istringstream is(line);
            for (std::string x; std::getline(is, x, ',');) r.push_back(num(x));
            rows.push_back(r);
        }
        return rows;  // time, then speed, rpm, torque, coupling of the two spools, fuel flow, status, powers
    };
    double s1 = 0.0, s2 = 0.0, s3 = 0.0;
    const std::vector<Vd> a = run("0.051 + 0.449 * (step(t, 0.1) - step(t, 0.3))", 0.4, "", s1);
    const std::string log = read_text(dir + "/log.txt");
    double held = 0.0, back = 0.0;
    int lost = 0;
    bool status = a.size() == 401;
    for (size_t i = 1; i < a.size(); ++i) {
        const bool out = a[i][9] > 0.4;
        lost += a[i][10] != 0.0;
        status = status && (a[i][10] != 0.0) == out;
        if (out) held = std::max(held, std::abs(a[i][3] - a[100][3]));
        else if (a[i][0] > 0.3) back = std::max(back, std::abs(a[i][3] - a[0][3]));
    }
    check("fuel flow above the range from 0.1 to 0.3 s: " + std::to_string(lost) + " of 400 steps without a steady "
          "state, the others with one", status && lost == 200);
    within("    torque of the gas generator [N m]: change while there is none", held, 1e-3);
    within("    torque after the return against the start (the spools turn on with constant speed)", back, 1e-3);
    check("    warning with the number of steps, the time and the state",
          log.find("warning: engine ENG: the gas path has no steady state in 200 of 400 steps, from t = 0.101 s (40682 "
                   "and 20900 rpm, fuel flow 0.5 kg/s) to t = 0.3 s") != std::string::npos);
    const std::vector<Vd> b = run("0.051 + 0.449 * (ramp(t, 0, 0.2) - ramp(t, 0.2, 0.2))", 0.4, "", s2);
    double out = 0.0, in = 0.0;
    for (size_t i = 1; i < b.size(); ++i) {
        if (b[i][10] != 0.0 && b[i - 1][10] == 0.0) out = b[i][9];
        if (b[i][10] == 0.0 && b[i - 1][10] != 0.0) in = b[i][9];
    }
    char text[160];
    std::snprintf(text, sizeof text, "slowly out of the range and back: lost at %.4f kg/s, found again at %.4f kg/s "
                  "(steps of 0.0022 kg/s)", out, in);
    check(text, out > 0.1 && std::abs(out - in) < 0.005);
    run("0.051 + 0.449 * step(t, 0.01)", 0.02, " @ANALYSIS_NAME {M} { @ANALYSIS_TYPE {MODES} }", s3);
    check("a modal analysis there: warning",
          read_text(dir + "/log.txt").find("warning: engine ENG: the gas path has no steady state here (40682 and "
                                           "20900 rpm, fuel flow 0.5 kg/s)") != std::string::npos);
    std::snprintf(text, sizeof text, "run times %.1f, %.1f and %.1f s (limit 60 s; a search of the gas path from all "
                  "its starts takes 0.1 to 0.4 s)", s1, s2, s3);
    check(text, s1 < 60.0 && s2 < 60.0 && s3 < 60.0);
}

int main(int argc, char** argv) {
    rd::start_process();
    if (argc > 1) g_tests = argv[1];
    if (argc > 2) g_out = argv[2];
    const auto t0 = std::chrono::steady_clock::now();
    std::printf("t_running: tests in %s, result files in %s\n", g_tests.c_str(), g_out.c_str());
    try {
        const Reference ref(g_tests + "/ref_running.txt");
        case_films(ref);
        case_balanced(ref);
        case_points(ref);
        case_layout(ref);
        case_examples(ref);
        case_errors();
        case_lost_engine();
    } catch (const std::exception& e) {
        std::printf("exception: %s\n", e.what());
        all_ok = false;
    }
    std::printf("%.1f s\n%s\n", std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(),
                all_ok ? "ALL CHECKS PASSED" : "SOME CHECKS FAILED");
    return all_ok ? 0 : 1;
}
