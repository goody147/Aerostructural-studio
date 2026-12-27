// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026 RotorDyn Studio contributors
//
// t_ui.cpp - information blocks of a deck, short input forms (materials, round sections, disks from dimensions, common
// properties of a shaft), report of a run and page of the program (deck/info, deck/builder, deck/lateral,
// deck/describe, ui/*).
//
//   (1) JSON texts: writer, parser and the messages for wrong texts;
//   (2) tables of result files, and the values that a deck takes from them, against hand calculations;
//   (3) information blocks: texts in several parts and languages, input fields, input errors with their location;
//   (4) short input forms against the same models with numbers, and against the formulas of the round section and disk;
//   (5) report of a lateral, a multibody and a parameter-study deck: data against the result files;
//   (6) every example deck: title and labels in both languages, input fields, a model that can be built;
//   (7) folders of the program and files that a deck finds in the library;
//   (8) programs started by this one: arguments, output, exit code, end of a running program;
//   (9) HTTP server: requests, limits, the connection that a page holds open;
//   (10) functions of the page: list, check, save, run, stop, report, and names that lead out of the folders;
//   (11) requests to a program of this computer: answers with a length, in chunks, without an end, and none;
//   (12) texts for the language model: marks of the values, numbers, language, results, manual, and its instructions;
//   (13) requests in words, with this program in the place of the language model: errors in a deck and their
//   correction,
//        runs, results, copies of an example, a conversation that is continued later, the end of a work, other devices.
//
//   t_ui [folder of the tests] [folder for result files] [program rotordyn]
//   (defaults tests, build/t_ui and build/rotordyn.exe; run from the folder cpp)
#include <algorithm>
#include <atomic>
#include <cctype>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <functional>
#include <map>
#include <string>
#include <thread>
#include <vector>

#include "core/process.hpp"
#include "deck/deck.hpp"
#include "deck/describe.hpp"
#include "deck/run.hpp"
#include "lat/shaft_geometry.hpp"
#include "ui/app.hpp"
#include "ui/assets.hpp"
#include "ui/catalog.hpp"
#include "ui/child.hpp"
#include "ui/folders.hpp"
#include "ui/http.hpp"
#include "ui/json.hpp"
#include "ui/language_model.hpp"
#include "ui/reading.hpp"
#include "ui/report.hpp"
#include "ui/table.hpp"
#include "ui/units.hpp"

#ifdef _WIN32  // after the other headers: the headers of Windows define words such as near
#define WIN32_LEAN_AND_MEAN
#include <winsock2.h>
#include <ws2tcpip.h>
typedef SOCKET Socket;
#else
#include <arpa/inet.h>
#include <netinet/in.h>
#include <sys/socket.h>
#include <unistd.h>
typedef int Socket;
static int closesocket(Socket s) { return close(s); }
#endif

using namespace rd;
using ui::Json;
namespace fs = std::filesystem;

static bool all_ok = true;
static std::string g_tests = "tests", g_out = "build/t_ui", g_program = "build/rotordyn.exe", g_self;
static const double PI = 3.14159265358979323846;

static void check(const std::string& what, bool ok) {
    std::printf("  %-110s %s\n", what.c_str(), ok ? "OK" : "FAIL");
    all_ok = all_ok && ok;
}
static void within(const std::string& what, double d, double tol) {
    char buf[64];
    std::snprintf(buf, sizeof buf, ": %.1e (limit %.0e)", d, tol);
    check(what + buf, d <= tol);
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
static double rel(double a, double b) { return std::fabs(a - b) / std::max(std::fabs(b), 1e-300); }
static void write(const std::string& path, const std::string& text) {
    fs::create_directories(fs::path(path).parent_path());
    std::ofstream f(path, std::ios::binary);
    f << text;
    if (!f) throw std::runtime_error("cannot write " + path);
}
static std::string replaced(std::string text, const std::string& a, const std::string& b) {
    const size_t at = text.find(a);
    if (at == std::string::npos) throw std::runtime_error("the text of the test has no '" + a + "'");
    return text.replace(at, a.size(), b);
}
static const Json* member(const Json& list, const std::string& key, const std::string& value) {
    for (const Json& x : list.array)
        if (x[key].text() == value) return &x;
    return nullptr;
}

// --------------------------------------------------------------------------------------------------- (1) JSON
static void case_json() {
    std::printf("JSON texts\n");
    const std::string odd = "a \"b\" \\ </script>\n\t\xED\x9A\x8C\xEC\xA0\x84 \xC2\xB5m";
    ui::JsonWriter w;
    w.begin_object().key("text").value(odd).key("number").value(1234.5678901234, 12).key("none").value(0.0 / 0.0);
    w.key("yes").value(true).key("list").values({1.0, 2.5e-7, -3e20}).key("empty").begin_array().end_array();
    w.key("in").begin_object().key("count").value(size_t(123456789012)).end_object().end_object();
    const Json j = Json::parse(w.text());
    check("a written text is read back: characters, numbers, words, lists, objects",
          j["text"].text() == odd && j["number"].number == 1234.56789012 && j["none"].type == Json::NUL && j["yes"].b &&
              j["list"].array.size() == 3 && j["list"].array[1].number == 2.5e-7 && j["empty"].type == Json::ARRAY &&
              j["in"]["count"].number == 123456789012.0 && j["absent"]["below"].type == Json::NUL);
    check("a text cannot end a script element of a page", w.text().find('<') == std::string::npos);
    check("character codes, also those in two parts",
          Json::parse("\"\\u00b5\\uD68C \\uD83D\\uDE00\\/\"").text() == "\xC2\xB5\xED\x9A\x8C \xF0\x9F\x98\x80/");
    bool ok = true;
    for (const char* bad : {"", "{", "[1,]", "{\"a\" 1}", "{\"a\":1", "\"abc", "tru", "1 2", "{a:1}",
        "\"\\u12\"", "[1 2]"})
        ok = ok && throws([&] { Json::parse(bad); }, "JSON text: ");
    check("wrong texts are refused with a position", ok && throws([] { Json::parse("[1, x]"); }, "character 5"));
    check("a text of 100,000 opening brackets is refused",
          throws([] { Json::parse(std::string(100000, '[')); }, "too many levels"));
}

// ------------------------------------------------------------------------------------------- (2) result files
// values of the results of a deck without a parameter study
static std::vector<ui::ResultValue> values_of(const deck::DeckInfo& info, const std::string& folder) {
    deck::DeckView v;
    v.info = info;
    return ui::result_values(v, folder);
}

static void case_tables() {
    std::printf("result files and the values taken from them\n");
    const std::string dir = g_out + "/tables";
    write(dir + "/R.csv", "time,y,name,\"z, 1\"\n0,1,a,nan\n1,-3,b,\n2,5,\"c, d\",2\n3,4,e,8\n");
    write(dir + "/BAD.csv", "a,b\n1,2\n3\n");
    const ui::Table t = ui::read_table(dir + "/R.csv");
    check("columns of numbers and of texts, quoted texts, empty entries",
          t.rows == 4 && t.columns.size() == 4 && t.find("z, 1") == 3 && t.numbers("z, 1") && !t.numbers("name") &&
              t.columns[2].text[2] == "c, d" && std::isnan(t.columns[3].values[1]) && t.cell(3, 3) == "8" &&
              t.cell(0, 3).empty());
    check("a row of another length is refused with its line",
        throws([&] { ui::read_table(dir + "/BAD.csv"); }, "BAD.csv:3"));
    const std::string head = "@RESULT_DEFINITION {\n";
    auto value = [&](const std::string& more) {
        const std::vector<deck::Block> b =
            deck::parse_text(head + "@RESULT_NAME {A} { @FILE_NAME {R} @COLUMN {y} " + more + " } }\n",
                "test.rdk", ".");
        const std::vector<ui::ResultValue> v = values_of(deck::read_info(b, {{"T", 1.0}}), dir);
        return v[0].ok ? v[0].value : 0.0 / 0.0;
    };
    check("last, first, largest, smallest and mean value, half of the range",
          value("") == 4.0 && value("@VALUE {FIRST}") == 1.0 && value("@VALUE {MAXIMUM}") == 5.0 &&
              value("@VALUE {MINIMUM}") == -3.0 && value("@VALUE {MEAN}") == 1.75 &&
                  value("@VALUE {AMPLITUDE}") == 4.0);
    check("a range of the first column, its last part, and a factor",
          value("@VALUE {MEAN} @RANGE {T, 2 * T}") == 1.0 && value("@VALUE {MEAN} @LAST_PART {T}") == 4.5 &&
              value("@VALUE {MAXIMUM} @SCALE {-2}") == -10.0);
    check("the value of one row, and no value for a row that does not exist",
          value("@ROW {1}") == 1.0 && value("@ROW {4} @SCALE {2}") == 8.0 && std::isnan(value("@ROW {5}")));
    // y = 1, -3, 5, 4 at the times 0, 1, 2, 3
    check("the time at which a column first reaches a value, from above and from below, linear between the rows",
          std::fabs(value("@REACHED {-1}") - 0.5) < 1e-14 && value("@REACHED {1}") == 0.0 &&
              value("@REACHED {-3}") == 1.0 && std::fabs(value("@REACHED {3} @SCALE {60}") - 105.0) < 1e-12 &&
              std::fabs(value("@REACHED {4.5} @RANGE {2, 3}") - 2.5) < 1e-14 &&
              std::fabs(value("@REACHED {4.5} @LAST_PART {T}") - 2.5) < 1e-14);
    const auto reached = [&](const std::string& more) {
        const std::string text = head + "@RESULT_NAME {A} { @FILE_NAME {R} @COLUMN {y} " + more + " } }\n";
        return values_of(deck::read_info(deck::parse_text(text, "t", "."), {}), dir)[0];
    };
    check("a value that the column does not reach: no result, and the message names the range of the column",
          !reached("@REACHED {5.5}").ok && reached("@REACHED {5.5}").message ==
              "the column 'y' of R.csv does not reach 5.5; its values lie between -3 and 5" &&
              reached("@REACHED {1} @RANGE {2, 3}").message.find("between 4 and 5") != std::string::npos);
    check("no value for a range without rows, for a column of texts and for a missing file",
          std::isnan(value("@RANGE {7, 8}")) &&
              !values_of(deck::read_info(deck::parse_text(head + "@RESULT_NAME {A} { @FILE_NAME {R} @COLUMN "
                                                                 "{name} } }", "t", "."), {}), dir)[0].ok &&
              values_of(deck::read_info(deck::parse_text(head + "@RESULT_NAME {A} { @FILE_NAME {Q} @COLUMN "
                                                                "{y} } }", "t", "."), {}), dir)[0]
                      .message.find("Q.csv") != std::string::npos);
    // the message on an absent column names the columns that begin like it, or all of a small file
    write(dir + "/P.csv", "time,speed_HP,speed_LP,torque_HP\n0,1,2,3\n1,2,3,4\n");
    const auto absent = [&](const std::string& column) {
        const std::string text = head + "@RESULT_NAME {A} { @FILE_NAME {P} @COLUMN {" + column + "} } }\n";
        return values_of(deck::read_info(deck::parse_text(text, "t", "."), {}), dir)[0].message;
    };
    const std::string w1 = absent("speed_1"), w2 = absent("thrust");
    check("an absent column: the message names the columns that begin like it, or all of a small file",
          w1.find("no column 'speed_1' with numbers in P.csv; the file has speed_HP, speed_LP") != std::string::npos &&
              w1.find("torque_HP") == std::string::npos &&
              w2.find("; the file has time, speed_HP, speed_LP, torque_HP") != std::string::npos);

    // an extreme at the start of a time analysis: x = 1 + 9 exp(-t / 0.05) cos(100 t), and its counterpart
    std::string s = "time,x,y\n";
    for (int i = 0; i <= 1000; ++i) {
        const double time = 1e-3 * i, x = 1.0 + 9.0 * std::exp(-time / 0.05) * std::cos(100.0 * time);
        s += std::to_string(time) + "," + std::to_string(x) + "," + std::to_string(time * time) + "\n";
    }
    write(dir + "/S.csv", s);
    const auto message = [&](const std::string& column, const std::string& more) {
        const std::string text = head + "@RESULT_NAME {A} { @FILE_NAME {S} @UNIT {\"mm\"} @COLUMN {" + column + "} " +
                                 more + " } }\n";
        return values_of(deck::read_info(deck::parse_text(text, "t", "."), {}), dir)[0].message;
    };
    check("a remark on a largest value that belongs to the start",
          message("x", "@VALUE {MAXIMUM}") == "the largest value lies at the start of the analysis, at 0 s. The result "
              "of the last 20 % of the time is 1 mm: for the state after the start add @LAST_PART {0.2}" &&
              message("x", "@VALUE {MINIMUM}").find("the smallest value lies at the start") == 0 &&
              message("x", "@VALUE {AMPLITUDE}").find("the largest or smallest value lies at the start") == 0);
    check("no remark for the last part, for a range, for the last value and for a value that grows",
          message("x", "@VALUE {MAXIMUM} @LAST_PART {0.2}").empty() && message("x", "").empty() &&
              message("x", "@VALUE {MAXIMUM} @RANGE {0, 0.1}").empty() && message("y", "@VALUE {MAXIMUM}").empty());
}

// ----------------------------------------------------------------------------------- (2b) parameter studies
static void case_study() {
    std::printf("results of a parameter study\n");
    const std::string dir = g_out + "/study";
    fs::remove_all(fs::path(dir));
    // a mass on a spring under a load that is applied at once: three stiffnesses, 0.5 s of motion with damping
    const std::string head =
        "@PARAMETERS {\n@K {1000} ! [N/m] USER: Stiffness\n@M {2} ! [kg] USER: Mass\n}\n"
        "@INFORMATION { @TITLE {\"Mass\"} @INPUT {K} { @LABEL {\"Stiffness\"} @LABEL_KO {\"강성\"} @UNIT {\"N/m\"} } }\n"
        "@NODE_DEFINITION { @NODE_NAME {A} { @POSITION {0, 0, 0} } }\n"
        "@RIGID_BODY_DEFINITION { @RIGID_BODY_NAME {A} { @NODE_NAME {A} @MASS {M} @INERTIA {1, 1, 1} } }\n"
        "@SPRING_DEFINITION { @SPRING_NAME {S} { @NODES {GROUND, A} @STIFFNESS {K, K, K, K, K, K}\n"
        "    @DAMPING {40, 40, 40, 40, 40, 40} } }\n"
        "@NODE_LOAD_DEFINITION { @NODE_LOAD_NAME {P} { @NODE_NAME {A} @FORCE {50, 0, 0} } }\n"
        "@SENSOR_DEFINITION { @SENSOR_NAME {A} { @SENSOR_TYPE {DISPLACEMENT} @OBJECT_NAME {A} } }\n"
        "@ANALYSIS_DEFINITION {\n@ANALYSIS_NAME {RUN} { @ANALYSIS_TYPE {TIME} @FINAL_TIME {0.5} @TIME_STEP {1e-3} }\n"
        "@ANALYSIS_NAME {MODES} { @ANALYSIS_TYPE {MODES} } }\n";
    const std::string results =
        "@RESULT_DEFINITION {\n"
        "@RESULT_NAME {PEAK} { @FILE_NAME {RUN} @COLUMN {A.u1} @VALUE {MAXIMUM} @SCALE {1000} @UNIT {\"mm\"}\n"
        "    @LABEL {\"Largest displacement\"} }\n"
        "@RESULT_NAME {END} { @FILE_NAME {RUN} @COLUMN {A.u1} @VALUE {MEAN} @LAST_PART {0.1005} @UNIT {\"m\"} }\n"
        "@RESULT_NAME {SOFT} { @FILE_NAME {RUN} @COLUMN {A.u1} @VALUE {MAXIMUM} @RANGE {0, 0.02} @STUDY_VALUE {K1} }\n"
        "@RESULT_NAME {NONE} { @FILE_NAME {RUN} @COLUMN {A.u1} @STUDY_VALUE {K1 + 1} }\n}\n";
    const std::string study = "@PARAMETER_STUDY { @PARAMETER {K} @VALUES {500, 1000, 8000} }\n";
    write(dir + "/S.rdk", head + replaced(replaced(results, "{K1}", "{500}"), "{K1 + 1}", "{501}") + study);
    ui::Child c;
    c.start(g_program, {dir + "/S.rdk", "-o", dir + "/run", "-q"}, dir + "/out.txt");
    const int code = c.exit_code();
    const ui::Table t = ui::read_table(dir + "/run/RUN.csv"), r = ui::read_table(dir + "/run/results.csv");
    const std::vector<ui::StudyPart> parts = ui::study_parts(t, "K");
    double peak[3] = {0.0, 0.0, 0.0}, mean[3] = {0.0, 0.0, 0.0}, soft = 0.0;
    for (size_t k = 0; k < parts.size() && k < 3; ++k) {
        const std::vector<double>&time = *parts[k].table.numbers("time"), &u = *parts[k].table.numbers("A.u1");
        int n = 0;
        for (size_t i = 0; i < u.size(); ++i) {
            peak[k] = std::max(peak[k], u[i]);
            if (time[i] >= 0.3995) mean[k] += u[i], ++n;
            if (k == 0 && time[i] <= 0.02 + 1e-9) soft = std::max(soft, u[i]);
        }
        mean[k] /= n;
    }
    check("the rows of each value of the parameter", code == 0 && parts.size() == 3 && parts[1].value == 1000.0 &&
              parts[2].table.rows == 501 && parts[0].table.columns[0].name == "time" &&
              ui::study_parts(t, "time").empty() && ui::study_parts(t, "").empty());
    const auto at = [&](size_t i) { return (*r.numbers("value"))[i]; };
    check("a result has a value for each value of the parameter, from its rows alone",
          r.rows == 8 && r.columns[0].name == "K" && at(0) > 1.2 * at(1) && at(1) > 2.0 * at(2) &&
              rel(at(0), 1000.0 * peak[0]) < 1e-9 && rel(at(1), 1000.0 * peak[1]) < 1e-9 &&
              rel(at(2), 1000.0 * peak[2]) < 1e-9 && rel(at(3), mean[0]) < 1e-9 && rel(at(5), mean[2]) < 1e-9);
    check("a result for one value of the parameter, and none for another number",
          rel(at(6), soft) < 1e-9 && (*r.numbers("K"))[6] == 500.0 && std::isnan(at(7)));
    const Json rep = Json::parse(ui::report_data(ui::file_text(dir + "/run/report.html")));
    const Json* sheet = member(rep["tables"], "file", "results.csv");
    const Json* graph = member(rep["graphs"], "id", "study_PEAK");
    std::string notes;
    for (const Json& s : rep["notes"].array) notes += s.text() + "\n";
    check("the report: a table and graphs against the parameter, and a note on the value without results",
          rep["results"].array.size() == 2 && sheet && (*sheet)["rows"].array.size() == 3 &&
              (*sheet)["columns"].array.size() == 3 && (*sheet)["columns"].array[0]["en"].text() == "Stiffness [N/m]" &&
              graph && (*graph)["x"].array.size() == 3 &&
              (*graph)["ylabel"]["en"].text() == "Largest displacement [mm]" &&
              notes.find("NONE: @STUDY_VALUE is none of the values of K: 500, 1000, 8000") != std::string::npos);
    const std::string all = ui::results_overview(dir + "/run", 6000);
    char row[80];
    std::snprintf(row, sizeof row, "\n1000 | %.6g | %.6g\n", at(1), at(4));
    check("overview for the language model: the values of the parameter stand apart",
          all.find("K | PEAK [mm] | END [m]\n500 | ") != std::string::npos && all.find(row) != std::string::npos &&
              all.find("SOFT = ") != std::string::npos && all.find(", K = 500)\n") != std::string::npos &&
              all.find("K = 8000:\n501 rows, time 0 s to 0.5 s\n") != std::string::npos);
    ui::ResultQuery q;
    q.file = "RUN";
    q.columns = {"A.u1"};
    q.has_at = true, q.at = 0.1;
    const std::string time = ui::result_rows(dir + "/run", q);
    q.at = 8000.0;
    const std::string value = ui::result_rows(dir + "/run", q);
    check("rows at a time for each value of the parameter, and those of one value",
          time.find("RUN.csv, 0.1 taken for the column time [s], since it is no value of K\nK = 500: ") == 0 &&
              std::count(time.begin(), time.end(), '\n') == 10 &&
              value.find("RUN.csv, the rows nearest to 8000") == 0);
    // results and graphs that use the parameter of the study, or a parameter that a trim changes
    const std::string mass = head.substr(0, head.find("@ANALYSIS_DEFINITION")) +
                             "@ANALYSIS_DEFINITION {\n"
                             "@ANALYSIS_NAME {RUN} { @ANALYSIS_TYPE {TIME} @FINAL_TIME {3} @TIME_STEP {1e-3} }\n"
                             "@ANALYSIS_NAME {REST} { @ANALYSIS_TYPE {STATIC} } }\n";
    const std::string uses =
        "@RESULT_DEFINITION {\n"
        "@RESULT_NAME {RATIO} { @FILE_NAME {REST} @COLUMN {A.u1} @SCALE {K / 50} }\n"
        "@RESULT_NAME {EXACT} { @FILE_NAME {REST} @COLUMN {A.u1} @REFERENCE {50 / K} @SOURCE {\"F / K\"} }\n"
        "@RESULT_NAME {LARGE} { @FILE_NAME {RUN} @COLUMN {A.u1} @VALUE {MAXIMUM} }\n@MORE\n}\n"
        "@GRAPH_DEFINITION {\n"
        "@GRAPH_NAME {OF_K} { @FILE_NAME {REST} @X {K} @X_SCALE {1e-3} @X_LABEL {\"Stiffness [N/mm]\"}\n"
        "    @CURVE {A.u1} { @SCALE {1000 * K} } }\n"
        "@GRAPH_NAME {OF_ANY} { @FILE_NAME {REST} @CURVE {A.u1} }\n"
        "@GRAPH_NAME {OF_TIME} { @FILE_NAME {RUN} @X_SCALE {sqrt(K / M)} @CURVE {A.u1} { @SCALE {K / 50} } }\n"
        "@GRAPH_NAME {OF_TWO} { @FILE_NAME {REST} @X {K} @CURVE {A.u1} @CURVE {A.u1} { @FILE_NAME {REST_B} } }\n}\n";
    const std::string second = "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {REST_B} { @ANALYSIS_TYPE {STATIC}\n"
                               "    @LOAD_FACTOR {2} } }\n";
    write(dir + "/U.rdk", mass + second + replaced(uses, "@MORE", "@RESULT_NAME {STIFF} { @FILE_NAME {REST} @COLUMN "
                          "{A.u1}\n    @STUDY_VALUE {8000} @SCALE {K} @REFERENCE {K / 160} }") +
                              "@PARAMETER_STUDY { @PARAMETER {K} @VALUES {8000, 500, 1000} }\n");
    c.start(g_program, {dir + "/U.rdk", "-o", dir + "/uses", "-q"}, dir + "/out.txt");
    const int code_u = c.exit_code();
    const ui::Table u = ui::read_table(dir + "/uses/results.csv");
    const std::vector<double>&v = *u.numbers("value"), &ref = *u.numbers("reference");
    check("a result that uses the parameter of the study has the parameters of each of its values",
          code_u == 0 && u.rows == 10 && rel(v[0], 1.0) < 1e-9 && rel(v[1], 1.0) < 1e-9 && rel(v[2], 1.0) < 1e-9 &&
              rel(ref[3], 50.0 / 8000) < 1e-9 && rel(ref[4], 0.1) < 1e-9 && rel(v[4], 0.1) < 1e-9 &&
              rel(ref[5], 0.05) < 1e-9 && rel(v[9], 50.0) < 1e-9 && rel(ref[9], 50.0) < 1e-9);
    const Json page = Json::parse(ui::report_data(ui::file_text(dir + "/uses/report.html")));
    const auto of = [&](const char* id) { return member(page["graphs"], "id", id); };
    const auto num = [](const Json& a, size_t i) { return a.array.at(i).number; };
    const Json *k1 = of("OF_K"), *k2 = of("OF_ANY"), *k3 = of("OF_TIME"), *k4 = of("OF_TWO"), *k5 = of("study_EXACT");
    check("a graph against the parameter with its own factor and label, sorted",
          k1 && (*k1)["x"].array.size() == 3 && num((*k1)["x"], 0) == 0.5 && num((*k1)["x"], 2) == 8.0 &&
              (*k1)["xlabel"]["en"].text() == "Stiffness [N/mm]" &&
              rel(num((*k1)["curves"].array.at(0)["y"], 0), 5e4) < 1e-6 &&
              rel(num((*k1)["curves"].array.at(0)["y"], 2), 5e4) < 1e-6);
    check("a graph without a column of its axis, against the parameter; factors with the parameters of each value",
          k2 && (*k2)["xlabel"]["en"].text() == "K" && num((*k2)["x"], 0) == 500.0 && k3 &&
              (*k3)["curves"].array.size() == 3 && rel((*k3)["x"].array.back().number, 3.0 * std::sqrt(4000.0)) < 1e-6);
    check("a graph of two files with one row for each value",
          k4 && (*k4)["curves"].array.size() == 2 && (*k4)["x"].array.size() == 6 &&
              (*k4)["curves"].array.at(1)["label"]["en"].text() == "A.u1");
    std::string remarks;
    for (const Json& s : page["notes"].array) remarks += s.text() + "\n";
    check("the values to compare with as points of the graph, and a remark on a value that belongs to the start",
          k5 && (*k5)["curves"].array.size() == 2 && rel(num((*k5)["curves"].array.at(1)["y"], 0), 0.1) < 1e-6 &&
              remarks.find("LARGE: for K = 8000, the largest value lies at the start of the analysis") !=
                  std::string::npos && remarks.find("(also for K = 500, 1000)") != std::string::npos);
    write(dir + "/T.rdk", mass + replaced(uses, "@MORE", "") +
                              "@TRIM { @PARAMETERS {K} @STEPS {1} @ANALYSIS_NAME {REST} @SENSOR_VALUES {A.u1}\n"
                              "    @TARGETS {0.02} @TOLERANCES {1e-10} }\n");
    c.start(g_program, {dir + "/T.rdk", "-o", dir + "/trim", "-q"}, dir + "/out.txt");
    const int code_t = c.exit_code();
    const ui::Table w = ui::read_table(dir + "/trim/results.csv");
    check("results with the trimmed parameters",
          code_t == 0 && rel((*w.numbers("value"))[0], 1.0) < 1e-7 && rel((*w.numbers("reference"))[1], 0.02) < 1e-7);
    write(dir + "/L.rdk",
          "@PARAMETERS { @KX {1e6} @C {0} }\n"
          "@MATERIAL_DEFINITION { @MATERIAL_NAME {S} { @YOUNG_MODULUS {2e11} @POISSON_RATIO {0.3} @DENSITY {7800} } }\n"
          "@SHAFT_DEFINITION { @SHAFT_NAME {R} { @SPEED_RATIO {1} @ELEMENT_LENGTH {0.1} @MATERIAL_NAME {S}\n"
          "    @SEGMENT { @X {0, 1} @OUTER_DIAMETER {0.05} } } }\n"
          "@LINK_DEFINITION { @LINK_NAME {A} { @POINT_A {R, 0} @STIFFNESS {1e6, C, -C, 1e6} }\n"
          "    @LINK_NAME {B} { @POINT_A {R, 1} @STIFFNESS {1e6, 0, 0, 1e6} } }\n"
          "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {CAMP} { @ANALYSIS_TYPE {CAMPBELL} @SPEED_RANGE {0, 100, 5}\n"
          "    @NUMBER_OF_MODES {4} } }\n"
          "@PARAMETER_STUDY { @PARAMETER {C} @VALUES {0, 1e5} }\n"
          "@RESULT_DEFINITION {\n"
          "@RESULT_NAME {STABLE} { @FILE_NAME {CAMP_stability} @COLUMN {speed} @VALUE {MINIMUM} @STUDY_VALUE {0} }\n"
          "@RESULT_NAME {ONSET} { @FILE_NAME {CAMP_stability} @COLUMN {speed} @VALUE {MINIMUM} @STUDY_VALUE {1e5} }\n"
          "@RESULT_NAME {OTHER} { @FILE_NAME {CAMP_stability} @COLUMN {speed} @STUDY_VALUE {2e5} }\n}\n");
    c.start(g_program, {dir + "/L.rdk", "-o", dir + "/lateral", "-q"}, dir + "/out.txt");
    const int code_l = c.exit_code();
    const ui::Table z = ui::read_table(dir + "/lateral/results.csv");
    const std::string said = ui::file_text(dir + "/lateral/report.html");
    check("a value of the study without rows is told from a number that the study does not have",
          code_l == 0 && std::isnan((*z.numbers("value"))[0]) && std::isfinite((*z.numbers("value"))[1]) &&
              said.find("STABLE: no rows for C = 0 in CAMP_stability.csv") != std::string::npos &&
              said.find("OTHER: @STUDY_VALUE is none of the values of C: 0, 100000") != std::string::npos);
    check("@STUDY_VALUE needs a parameter study",
          throws([&] { deck::read_info(deck::parse_text(replaced(replaced(results, "{K1}", "{500}"), "{K1 + 1}",
                                                                 "{501}"), "t.rdk", "."), {}); },
                 "the deck has no @PARAMETER_STUDY"));
}

// ------------------------------------------------------------------------------------- (3) information blocks
static void case_information() {
    std::printf("information blocks\n");
    const std::string text =
        "@PARAMETERS { @L {12.5} @D {2 * L} @N {3} }\n"
        "@INFORMATION {\n"
        "  @TITLE {\"A rotor, with\" \"two parts\"} @TITLE_KO {\"\xED\x9A\x8C\xEC\xA0\x84\xEC\x9E\x90\"}\n"
        "  @DESCRIPTION {\"One line; and\"\n   \"another: 1x\"} @RUN_TIME {4 * N} @THREADS {2}\n"
        "  @INPUT {L} { @LABEL {\"Length, total\"} @LABEL_KO {\"\xEA\xB8\xB8\xEC\x9D\xB4\"} @UNIT {\"mm\"} }\n"
        "  @INPUT {D}\n"
        "}\n";
    const ui::DeckCard c = ui::read_card(text, "a.rdk", ".");
    check("texts in several parts and in two languages",
          c.error.empty() && c.title.at("") == "A rotor, with two parts" && c.title.at("ko").size() == 9 &&
              c.description.at("") == "One line; and another: 1x");
    check("run time, threads, input fields with label, unit and value",
          c.run_time == 12.0 && c.threads == 2 && c.inputs.size() == 2 && c.inputs[0].info.unit == "mm" &&
              c.inputs[0].info.label.at("") == "Length, total" && c.inputs[0].value == "12.5" &&
                  c.inputs[1].value == "2 * L" &&
              c.parameters.size() == 3);
    auto error = [](const std::string& body) { return ui::read_card("@PARAMETERS { @L {1} }\n" + body,
        "a.rdk", ".").error; };
    auto has = [](const std::string& s, const std::string& part) {
        if (s.find(part) == std::string::npos) std::printf("   other message: %s\n", s.c_str());
        return s.find(part) != std::string::npos;
    };
    check("errors name the line: unknown parameter, input given twice, unknown keyword, run time, threads",
          has(error("@INFORMATION { @INPUT {Q} }"), "a.rdk:2: @INPUT: the deck has no parameter 'Q'") &&
              has(error("@INFORMATION { @INPUT {L} @INPUT {L} }"), "given twice") &&
              has(error("@INFORMATION {\n @TITEL {x} }"), "a.rdk:3") &&
              has(error("@INFORMATION { @RUN_TIME {-1} }"), "expected a time") &&
              has(error("@INFORMATION { @THREADS {0} }"), "from 1 to 256"));
    auto info = [](const std::string& s) { deck::read_info(deck::parse_text(s, "a.rdk", "."), {}); };
    check("errors of results and graphs: no file, folder in a file name, two ranges, no curve, names given twice",
          throws([&] { info("@RESULT_DEFINITION { @RESULT_NAME {A} { @COLUMN {x} } }"); }, "FILE_NAME") &&
              throws([&] { info("@RESULT_DEFINITION { @RESULT_NAME {A} { @FILE_NAME {../x} @COLUMN {x} } }"); },
                     "name of a result file") &&
              throws([&] { info("@RESULT_DEFINITION { @RESULT_NAME {A} { @FILE_NAME {x} @COLUMN {x} @RANGE {0, 1} "
                                "@LAST_PART {1} } }"); }, "either @RANGE or @LAST_PART") &&
              throws([&] { info("@RESULT_DEFINITION { @RESULT_NAME {A} { @FILE_NAME {x} @COLUMN {x} @ROW {1} "
                                "@VALUE {MEAN} } }"); }, "@ROW takes no @VALUE") &&
              throws([&] { info("@RESULT_DEFINITION { @RESULT_NAME {A} { @FILE_NAME {x} @COLUMN {x} @REACHED {1} "
                                "@VALUE {MEAN} } }"); }, "either @VALUE or @REACHED") &&
              throws([&] { info("@RESULT_DEFINITION { @RESULT_NAME {A} { @FILE_NAME {x} @COLUMN {x} "
                                "@VALUE {FIRST_ABOVE} } }"); }, "found 'FIRST_ABOVE'. The time at which") &&
              throws([&] { info("@RESULT_DEFINITION { @RESULT_NAME {A} { @FILE_NAME {x} @COLUMN {x} @ROW {LAST} } "
                                "}"); }, "Without @ROW a result is the last value of the column") &&
              throws([&] { info("@RESULT_DEFINITION { @RESULT_NAME {A} { @FILE_NAME {x} @COLUMN {x} @ROW {-1} } }"); },
                     "the rows are counted from 1. Without @ROW") &&
              throws([&] { info("@RESULT_DEFINITION { @RESULT_NAME {A} { @FILE_NAME {x} @COLUMN {x} "
                                "@SOURCE {\"a report\"} } }"); }, "@SOURCE needs a @REFERENCE") &&
              throws([&] { info("@GRAPH_DEFINITION { @GRAPH_NAME {A} { @FILE_NAME {x} @CURVE {y} { @POINTS { "
                                "@X {1, 2} @Y {3} } } } }"); }, "2 values of @X and 1 of @Y") &&
              throws([&] { info("@GRAPH_DEFINITION { @GRAPH_NAME {A} { @FILE_NAME {x} } }"); }, "@CURVE") &&
              throws([&] { info("@GRAPH_DEFINITION { @GRAPH_NAME {A} { @FILE_NAME {x} @CURVE {y} } @GRAPH_NAME {A} { "
                                "@FILE_NAME {x} @CURVE {y} } }"); }, "defined twice"));
}

// --------------------------------------------------------------------------------------- (4) short input forms
static std::string number(double v) {
    char b[40];
    std::snprintf(b, sizeof b, "%.17g", v);
    return b;
}
static void case_forms() {
    std::printf("materials, round sections, disks from dimensions and common properties of a shaft\n");
    const double D = 0.03, d = 0.01, E = 2.1e11, nu = 0.29, rho = 7800.0, Dd = 0.2, dd = 0.03, w = 0.02;
    const std::string mat = "@MATERIAL_DEFINITION { @MATERIAL_NAME {S} { @YOUNG_MODULUS {2.1e11} @POISSON_RATIO {0.29} "
                            "@DENSITY {7800} } }\n";
    const std::string rest = "@LINK_DEFINITION { @LINK_NAME {A} { @POINT_A {R, 0.05} @STIFFNESS {1e7} } "
                             "@LINK_NAME {B} { @POINT_A {R, 0.5} @STIFFNESS {1e7} } }\n"
                             "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {C} { @ANALYSIS_TYPE {CAMPBELL} "
                             "@SPEED_RANGE {0, 1000, 3}"
                             " @NUMBER_OF_MODES {4} } }\n";
    const std::string brief = mat +
        "@SHAFT_DEFINITION { @SHAFT_NAME {R} { @SPEED_RATIO {1} @ELEMENT_LENGTH {0.05} @MATERIAL_NAME {S} "
        "@SHEAR_COEFFICIENT {COWPER}\n @SEGMENT { @X {0, 0.3} @OUTER_DIAMETER {0.03} @INNER_DIAMETER {0.01} }\n"
        " @SEGMENT { @X {0.3, 0.6} @OUTER_DIAMETER {0.04} @SHEAR_COEFFICIENT {0.8} } } }\n"
        "@DISK_DEFINITION { @DISK_NAME {K} { @LOCATION {R, 0.2} @MATERIAL_NAME {S} @OUTER_DIAMETER {0.2} "
        "@INNER_DIAMETER {0.03} @WIDTH {0.02} } }\n" + rest;
    const deck::LatDeck a = deck::build_lateral(deck::parse_text(brief, "a.rdk", "."), {}, {});
    const lat::Segment &s0 = a.model.shafts[0].segments[0], &s1 = a.model.shafts[0].segments[1];
    const double A0 = PI / 4 * (D * D - d * d), I0 = PI / 64 * (std::pow(D, 4) - std::pow(d, 4));
    within("area and inertia of a hollow round segment", std::max(rel(s0.A, A0), rel(s0.I, I0)), 1e-14);
    // G. R. Cowper (1966): 6 (1 + nu) (1 + m^2)^2 / ((7 + 6 nu) (1 + m^2)^2 + (20 + 12 nu) m^2), m = d / D
    const double m2 = d * d / (D * D), q = (1 + m2) * (1 + m2),
                 kappa = 6 * (1 + nu) * q / ((7 + 6 * nu) * q + (20 + 12 * nu) * m2);
    within("shear coefficient of the shaft for a hollow circle", rel(s0.kappa, kappa), 1e-12);
    check("a segment replaces the shear coefficient of its shaft, and has its material",
          s1.kappa == 0.8 && s0.material == 0 && s1.material == 0);
    const lat::Disk& k = a.model.disks[0];
    const double m = rho * PI / 4 * (Dd * Dd - dd * dd) * w;
    within("mass and inertias of a disk with a bore",
           std::max({rel(k.m, m), rel(k.Ip, m / 8 * (Dd * Dd + dd * dd)),
                     rel(k.It, m / 16 * (Dd * Dd + dd * dd) + m * w * w / 12)}), 1e-14);
    const std::string plain = mat +
        "@SHAFT_DEFINITION { @SHAFT_NAME {R} { @SPEED_RATIO {1} @ELEMENT_LENGTH {0.05}\n "
        "@SEGMENT { @X {0, 0.3} @AREA {" +
        number(A0) + "} @INERTIA {" + number(I0) + "} @MATERIAL_NAME {S} @SHEAR_COEFFICIENT {" + number(kappa) +
        "} }\n @SEGMENT { @X {0.3, 0.6} @OUTER_DIAMETER {0.04} @MATERIAL_NAME {S} @SHEAR_COEFFICIENT {0.8} } } }\n"
        "@DISK_DEFINITION { @DISK_NAME {K} { @LOCATION {R, 0.2} @MASS {" + number(k.m) + "} @POLAR_INERTIA {" +
        number(k.Ip) + "} @TRANSVERSE_INERTIA {" + number(k.It) + "} } }\n" + rest;
    write(g_out + "/forms/brief.rdk", brief);
    write(g_out + "/forms/plain.rdk", plain);
    deck::RunOptions opt;
    opt.verbose = false;
    double diff = 0.0;
    std::vector<double> f[2];
    for (int i = 0; i < 2; ++i) {
        opt.outdir = g_out + "/forms/" + (i ? "plain" : "brief");
        deck::run_deck(opt.outdir + ".rdk", opt);
        f[i] = *ui::read_table(opt.outdir + "/C_campbell.csv").numbers("frequency_hz");
    }
    check("both forms of the deck give modes", !f[0].empty() && f[0].size() == f[1].size());
    for (size_t i = 0; i < f[0].size() && i < f[1].size(); ++i) diff = std::max(diff, rel(f[0][i], f[1][i]));
    within("whirl frequencies of the short deck against the deck with numbers", diff, 1e-9);
    auto lateral = [&](const std::string& from, const std::string& to) {
        deck::build_lateral(deck::parse_text(replaced(brief, from, to), "a.rdk", "."), {}, {});
    };
    check("errors: bore larger than the disk, disk without a width, mass and dimensions, unknown material",
          throws([&] { lateral("@INNER_DIAMETER {0.03} @WIDTH", "@INNER_DIAMETER {0.3} @WIDTH"); }, "inner diameter") &&
              throws([&] { lateral("@WIDTH {0.02}", ""); }, "WIDTH") &&
              throws([&] { lateral("@WIDTH {0.02}", "@WIDTH {0.02} @MASS {1}"); }, "either @MATERIAL_NAME") &&
              throws([&] { lateral("@ELEMENT_LENGTH {0.05} @MATERIAL_NAME {S}",
                  "@ELEMENT_LENGTH {0.05} @MATERIAL_NAME {T}"); },
                     "no material named 'T'"));

    // the same for the beams of the multibody model
    auto beam = [&](const std::string& section) {
        return "@MATERIAL_DEFINITION { @MATERIAL_NAME {S} { @YOUNG_MODULUS {2.1e11} @POISSON_RATIO {0.29} "
               "@DENSITY {7800} } }\n"
               "@SECTION_DEFINITION { @SECTION_NAME {P} { " + section + " } }\n"
               "@NODE_DEFINITION { @NODE_NAME {N0} { @POSITION {0, 0, 0} @FIXED {YES} } "
               "@NODE_NAME {N1} { @POSITION {1, 0, 0} } }\n"
               "@BEAM_DEFINITION { @BEAM_NAME {B} { @NODES {N0, N1} @SECTION_NAME {P} @NUMBER_OF_ELEMENTS {4} } }\n"
               "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {M} { @ANALYSIS_TYPE {MODES} @NUMBER_OF_MODES {6} } }\n";
    };
    const std::string round = "@MATERIAL_NAME {S} @OUTER_DIAMETER {0.03} @INNER_DIAMETER {0.01}";
    std::string message;
    try {
        const deck::BuiltModel b = deck::build_model(deck::parse_text(beam(round), "b.rdk", "."), {}, {});
        const GebElement& e = b.m.elems.front();  // it holds the inverse matrices
        const double G = E / (2 * (1 + nu));
        within("stiffness and mass of a round beam section",
               std::max({rel(e.S(0, 0), 1 / (E * A0)), rel(e.S(1, 1), 1 / (kappa * G * A0)),
                         rel(e.S(3, 3), 1 / (2 * G * I0)), rel(e.S(4, 4), 1 / (E * I0)),
                         rel(e.Minv(0, 0), 1 / (rho * A0)), rel(e.Minv(4, 4), 1 / (rho * I0)),
                         rel(e.Minv(3, 3), 1 / (2 * rho * I0))}), 1e-12);
    } catch (const std::exception& e) {
        message = e.what();
    }
    check("a multibody deck with a round section can be built" + (message.empty() ? "" : ": " + message),
        message.empty());
    check("errors: a round section with a stiffness, without a material",
          throws([&] { deck::build_model(deck::parse_text(beam(round + " @AXIAL_STIFFNESS {1}"), "b.rdk",
              "."), {}, {}); },
                 "takes no stiffness") &&
              throws([&] { deck::build_model(deck::parse_text(beam("@OUTER_DIAMETER {0.03}"), "b.rdk", "."), {}, {}); },
                     "needs @MATERIAL_NAME"));

    // rectangle: torsion constants J / (a b^3) of Timoshenko and Goodier, Theory of Elasticity, for a / b = 1, 2, 10
    within("torsion constant of a square and of the rectangles 2:1 and 10:1",
           std::max({rel(lat::torsion_rectangle(1, 1), 0.1406), rel(lat::torsion_rectangle(2, 1) / 2, 0.229),
                     rel(lat::torsion_rectangle(1, 10) / 10, 0.312)}), 2e-3);
    const std::string bar = "@MATERIAL_NAME {S} @WIDTH {0.1} @HEIGHT {0.01}";
    const deck::BuiltModel b = deck::build_model(deck::parse_text(beam(bar), "b.rdk", "."), {}, {});
    const GebElement& e = b.m.elems.front();
    const double b0 = 0.1, h0 = 0.01, G = E / (2 * (1 + nu)), ks = 10 * (1 + nu) / (12 + 11 * nu);
    const double I2 = b0 * std::pow(h0, 3) / 12, I3 = h0 * std::pow(b0, 3) / 12;
    within("stiffness and mass of a rectangular beam section",
           std::max({rel(e.S(0, 0), 1 / (E * b0 * h0)), rel(e.S(2, 2), 1 / (ks * G * b0 * h0)),
                     rel(e.S(3, 3), 1 / (G * lat::torsion_rectangle(b0, h0))), rel(e.S(4, 4), 1 / (E * I2)),
                     rel(e.S(5, 5), 1 / (E * I3)), rel(e.Minv(0, 0), 1 / (rho * b0 * h0)),
                     rel(e.Minv(4, 4), 1 / (rho * I2)), rel(e.Minv(5, 5), 1 / (rho * I3)),
                     rel(e.Minv(3, 3), 1 / (rho * (I2 + I3)))}), 1e-12);
    check("errors: a rectangle without a height, with a diameter, with a stiffness, with a side of zero",
          throws([&] { deck::build_model(deck::parse_text(beam("@MATERIAL_NAME {S} @WIDTH {0.1}"), "b.rdk", "."), {},
                                         {}); }, "@WIDTH and @HEIGHT") &&
              throws([&] { deck::build_model(deck::parse_text(beam(bar + " @OUTER_DIAMETER {0.1}"), "b.rdk", "."), {},
                                             {}); }, "either the diameters") &&
              throws([&] { deck::build_model(deck::parse_text(beam(bar + " @TORSIONAL_STIFFNESS {1}"), "b.rdk", "."),
                                             {}, {}); }, "takes no stiffness") &&
              throws([&] { deck::build_model(deck::parse_text(beam("@MATERIAL_NAME {S} @WIDTH {0.1} @HEIGHT {0}"),
                                                              "b.rdk", "."), {}, {}); }, "must be positive"));

    // a strip of aluminum clamped at one end: bending in both planes, exact solution for a slender beam
    opt.outdir = g_out + "/forms/strip";
    const std::string strip =
        "@MATERIAL_DEFINITION { @MATERIAL_NAME {A} { @YOUNG_MODULUS {7e10} @POISSON_RATIO {0.33} @DENSITY {2700} } }\n"
        "@SECTION_DEFINITION { @SECTION_NAME {P} { @MATERIAL_NAME {A} @WIDTH {0.1} @HEIGHT {0.01} } }\n"
        "@NODE_DEFINITION { @NODE_NAME {N0} { @POSITION {0, 0, 0} @FIXED {YES} } "
        "@NODE_NAME {N1} { @POSITION {2, 0, 0} } }\n"
        "@BEAM_DEFINITION { @BEAM_NAME {B} { @NODES {N0, N1} @SECTION_NAME {P} @NUMBER_OF_ELEMENTS {60} } }\n"
        "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {STRIP} { @ANALYSIS_TYPE {MODES} @LOAD_FACTOR {0} "
        "@FREQUENCY_RANGE {0, 2 * PI * 60} } }\n";
    write(opt.outdir + ".rdk", strip);
    deck::run_deck(opt.outdir + ".rdk", opt);
    const std::vector<double> got = *ui::read_table(opt.outdir + "/STRIP_eigenvalues.csv").numbers("frequency_hz");
    const double c = std::sqrt(7e10 / 2700 / 12) / (2 * PI * 4);  // times the side and the square of the root
    const double want[] = {c * 0.01 * std::pow(1.8751041, 2), c * 0.01 * std::pow(4.6940911, 2),
                           c * 0.1 * std::pow(1.8751041, 2), c * 0.01 * std::pow(7.8547574, 2)};
    double diff_strip = got.size() < 4 ? 1.0 : 0.0;
    for (size_t i = 0; i < 4 && i < got.size(); ++i) diff_strip = std::max(diff_strip, rel(got[i], want[i]));
    within("natural frequencies of a clamped rectangular strip against the exact solution", diff_strip, 4e-3);
}

// --------------------------------------------------------------------------------------------------- (5) report
static ui::ReportInput run(const std::string& path, const std::string& out,
                           const std::map<std::string, std::string>& ex = {},
                           const std::vector<std::string>& analyses = {}) {
    deck::RunOptions opt;
    opt.outdir = out;
    opt.verbose = false;
    opt.expressions = ex;
    opt.analyses = analyses;
    ui::ReportInput in;
    in.view = deck::run_deck(path, opt).view;
    in.deck = path;
    in.folder = out;
    in.seconds = 1.5;
    return in;
}
static void case_report() {
    std::printf("report of a run\n");
    const std::string deck = g_tests + "/../examples/simple_rotor.rdk", out = g_out + "/report/simple";
    const ui::ReportInput in = run(deck, out);
    ui::write_report(in);
    const std::string page = ui::file_text(out + "/report.html"), data = ui::report_data(page);
    const Json j = Json::parse(data);
    check("the page holds its style, its program and the data",
          page.find("/*STYLE*/") == std::string::npos && page.find("/*SCRIPT*/") == std::string::npos &&
              page.find("const RD") != std::string::npos && data == ui::report_json(in));
    check("the page loads nothing from other places",
          page.find("src=") == std::string::npos && page.find("@import") == std::string::npos &&
              page.find("<link") == std::string::npos);
    const ui::Table t = ui::read_table(out + "/UNBALANCE.csv");
    const std::vector<double>&x = *t.numbers("speed"), &y = *t.numbers("F:BEARING_1.major");
    const Json* f = member(j["results"], "name", "BEARING_FORCE");
    within("largest force of bearing 1 against the result file",
           f ? rel((*f)["value"].number, *std::max_element(y.begin(), y.end())) : 1.0, 1e-9);
    const ui::Table r = ui::read_table(out + "/results.csv");
    check("results.csv: name, value, unit and label of each result",
          r.rows == j["results"].array.size() && f && rel((*r.numbers("value"))[1], (*f)["value"].number) < 1e-9 &&
              r.columns[2].text[1] == "N");
    const Json* g = nullptr;
    for (const Json& q : j["graphs"].array)
        if (q["file"].text() == "UNBALANCE.csv" && q["ylabel"]["en"].text().find("[N]") != std::string::npos) g = &q;
    double dx = 1.0, dy = 1.0;
    if (g && (*g)["x"].array.size() == x.size() && !(*g)["curves"].array.empty()) {
        dx = dy = 0.0;
        for (size_t i = 0; i < x.size(); ++i) {
            dx = std::max(dx, rel((*g)["x"].array[i].number, x[i] * 30.0 / PI));
            dy = std::max(dy, rel((*g)["curves"].array[0]["y"].array[i].number, y[i]));
        }
    }
    within("graph of the bearing forces: speeds in rpm", dx, 1e-5);
    within("graph of the bearing forces: forces of the result file", dy, 1e-5);
    check("the Campbell diagram is the first graph; the picture has a shaft, a disk and two links",
          !j["graphs"].array.empty() && !j["graphs"].array[0]["groups"].array.empty() &&
              j["picture"]["bodies"].array.size() == 1 && j["picture"]["disks"].array.size() == 1 &&
              j["picture"]["links"].array.size() == 2);
    ui::ReportInput model = in;
    model.model_only = true;
    model.folder = g_out + "/report/model";
    ui::write_report(model);
    const Json only = Json::parse(ui::report_data(ui::file_text(model.folder + "/report.html")));
    check("a report of the model alone has the picture and the inputs, and no results or notes",
          only["model_only"].b && only["picture"]["bodies"].array.size() == 1 && only["inputs"].array.size() == 9 &&
              only["graphs"].array.empty() && only["results"].array.empty() && only["notes"].array.empty() &&
              !fs::exists(model.folder + "/results.csv"));

    // too few modes for the line of an order: a note of the report
    const std::string few = replaced(ui::file_text(deck), "@NUMBER_OF_MODES {8} @ORDERS {1}",
                                     "@NUMBER_OF_MODES {8} @ORDERS {1, 8}");
    write(g_out + "/report/few.rdk", few);
    ui::Child program;
    program.start(g_program, {g_out + "/report/few.rdk", "-o", g_out + "/report/few", "-q"}, g_out + "/report/few.txt");
    program.exit_code();
    const Json notes = Json::parse(ui::report_data(ui::file_text(g_out + "/report/few/report.html")))["notes"];
    check("a line of an order above the modes of the list is a note of the report",
          j["notes"].array.empty() && notes.array.size() == 1 &&
              notes.array[0].text().find("order 8 lies above the 8 modes") != std::string::npos);

    // a rotor on bearings that are soft in one direction: the response has a small peak near 2,450 rpm beside the
    // critical speed at 2,770 rpm; a beam on one hinge turns freely about two axes
    const std::string steel = "@MATERIAL_DEFINITION { @MATERIAL_NAME {S} { @YOUNG_MODULUS {2.06e11} "
                              "@POISSON_RATIO {0.3} @DENSITY {7850} } }\n";
    auto notes_of = [&](const std::string& name, const std::string& text) {
        const std::string base = g_out + "/report/" + name;
        write(base + ".rdk", steel + text);
        ui::Child c;
        c.start(g_program, {base + ".rdk", "-o", base, "-q"}, base + ".txt");
        c.exit_code();
        return Json::parse(ui::report_data(ui::file_text(base + "/report.html")))["notes"];
    };
    // the same rotor under a harmonic force along z, in the units of the program: read against the frequency, with the
    // amplitudes along the two axes, which differ from the longest axis of the orbit
    notes_of("force",
        "@SHAFT_DEFINITION { @SHAFT_NAME {R} { @SPEED_RATIO {1} @ELEMENT_LENGTH {0.02} @MATERIAL_NAME {S} "
        "@SEGMENT { @X {0, 1.1} @OUTER_DIAMETER {0.045} } } }\n"
        "@DISK_DEFINITION { @DISK_NAME {D} { @LOCATION {R, 0.42} @MASS {22} @POLAR_INERTIA {0.5} "
        "@TRANSVERSE_INERTIA {0.27} } }\n"
        "@LINK_DEFINITION { @LINK_NAME {A} { @POINT_A {R, 0.08} @STIFFNESS {1e7, 8e6} @DAMPING {4000} }\n"
        "@LINK_NAME {B} { @POINT_A {R, 1.02} @STIFFNESS {1e7, 8e6} @DAMPING {4000} } }\n"
        "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {F} { @ANALYSIS_TYPE {FREQUENCY_RESPONSE} @LOCATION {R, 0.42} "
        "@DIRECTION {Z} @SPEED {6000 * RPM} @FREQUENCY_RANGE {2 * PI * 20, 2 * PI * 80, 601} @OUTPUTS {D:D} } }\n");
    const std::string force = ui::results_overview(g_out + "/report/force", 6000);
    const ui::Table response = ui::read_table(g_out + "/report/force/F.csv");
    double top[2] = {0.0, 0.0}, place[2] = {0.0, 0.0};  // along y and z: amplitude and frequency
    for (size_t i = 0; i < response.rows; ++i)
        for (int k = 0; k < 2; ++k) {
            const std::string c = k ? "D:D.z" : "D:D.y";
            const double a = std::hypot((*response.numbers(c + "_re"))[i], (*response.numbers(c + "_im"))[i]);
            if (a > top[k]) top[k] = a, place[k] = (*response.numbers("frequency"))[i] / (2.0 * kPi);
        }
    char axes[160];
    std::snprintf(axes, sizeof axes, "; along y %.6g um at %.6g Hz, along z %.6g um at %.6g Hz\n", 1e6 * top[0],
                  place[0], 1e6 * top[1], place[1]);
    if (force.find(axes) == std::string::npos) std::printf("  wanted: %s  overview: %s\n", axes, force.c_str());
    check("overview of a frequency response: against the frequency, amplitudes along the two axes",
          force.find("601 rows, speed 6000 rpm, frequency 20 Hz to 80 Hz\n") != std::string::npos &&
              force.find(axes) != std::string::npos && top[0] > 0.1 * top[1]);
    ui::ResultQuery along;
    along.file = "F";
    along.columns = {"D:D.z_amplitude"};
    const std::string amplitude = ui::result_rows(g_out + "/report/force", along);
    check("rows with the amplitude along one axis", amplitude.find("D:D.z_amplitude [um]") != std::string::npos);
    const std::string units = g_out + "/report/units";
    fs::create_directories(units);
    write(units + "/U.csv", "fuel_flow,speed_1,torque_2,power_2,CMP.total_pressure,CMP.pressure_ratio,mode,x1,u3_re\n"
                            "0.05,4000,10,20,30,40,1,2,3\n");
    write(units + "/V.csv", "time,TIP.u3,TIP.w1,ROOT.F3,ROOT.M12,E.speed_GG,E.rpm_GG,E.power_GG\n1,2,3,4,5,6,7,8\n");
    ui::ResultQuery all;
    all.file = "U";
    const std::string engine = ui::result_rows(units, all);
    all.file = "V";
    const std::string sensors = ui::result_rows(units, all);
    write(units + "/N.csv", "fuel_flow,speed_MAIN,torque_MAIN,power_MAIN,speed_ratio,CMP.corrected_speed,"
                            "CMP.corrected_flow\n0.05,4000,10,20,2,3000,3\n");
    all.file = "N";
    check("units of a spool that the engine model names",
          ui::result_rows(units, all).find("fuel_flow [kg/s] | speed_MAIN [rpm] | torque_MAIN [N m] | power_MAIN [W] "
                                           "| speed_ratio | CMP.corrected_speed [rpm] | CMP.corrected_flow [kg/s]\n"
                                           "0.05 | 38197.2 | 10 | 20 | 2 | 28647.9 | 3") != std::string::npos);
    write(units + "/W.csv", "time,M.force,M.delta_t,PIN.angle,ST.dQ,ST.F,B.p1,B.h2\n1,2,3,4,5,6,7,8\n");
    all.file = "W";
    check("units of a mesh, of a joint, of a station and of a body",
          ui::result_rows(units, all).find("time [s] | M.force [N] | M.delta_t [m] | PIN.angle [rad] | ST.dQ [N m] | "
                                           "ST.F | B.p1 [kg m/s] | B.h2 [kg m^2/s]\n") != std::string::npos);
    write(units + "/S.csv", "time,DYNO.speed,DYNO.torque,GOV.speed,GOV.error,GOV.command,W.speed,W.mach,ONE.speed\n"
                            "1,100,2,100,-1,3,50,0.1,7\n");
    all.file = "S";
    check("units of the speeds of a load, of a governor and of the air at a wing",
          ui::result_rows(units, all).find("time [s] | DYNO.speed [rpm] | DYNO.torque [N m] | GOV.speed [rpm] | "
                                           "GOV.error [rpm] | GOV.command | W.speed [m/s] | W.mach | ONE.speed\n"
                                           "1 | 954.93 | 2 | 954.93 | -9.5493 | 3 | 50 | 0.1 | 7\n") !=
              std::string::npos);
    const std::string point = g_out + "/report/point";
    fs::create_directories(point);
    write(point + "/points.csv", "GO_mach,GO_fuel_flow,GO_speed_1,GO_CMP_corrected_speed,GO_CMP_total_pressure,"
                                 "P_1_pitch,P_1_speed,P_1_flight_speed,P_1_power_coefficient\n"
                                 "0,0.05,100,900,2e5,0.5,200,60,0.1\n");
    all.file = "points";
    const std::string of_point = "GO_mach = 0, GO_fuel_flow = 0.05 kg/s, GO_speed_1 = 100 rad/s (954.93 rpm), "
                                 "GO_CMP_corrected_speed = 900 rad/s (8594.37 rpm), GO_CMP_total_pressure = 200000 Pa, "
                                 "P_1_pitch = 0.5 rad (28.6479 deg), P_1_speed = 200 rad/s (1909.86 rpm), "
                                 "P_1_flight_speed = 60 m/s, P_1_power_coefficient = 0.1\n";
    check("quantities of the operating points with their units",
          ui::results_overview(point, 6000).find("points.csv\n" + of_point) == 0 &&
              ui::result_rows(point, all) == "points.csv\n" + of_point);
    write(point + "/points.csv", "GO_speed_HP,GO_torque_HP,GO_power_HP,GO_speed_ratio\n100,2,200,3\n");
    check("quantities of a spool that the engine model names, at an operating point",
          ui::result_rows(point, all) == "points.csv\nGO_speed_HP = 100 rad/s (954.93 rpm), GO_torque_HP = 2 N m, "
                                         "GO_power_HP = 200 W, GO_speed_ratio = 3\n");
    write(point + "/log.txt", "== parameter study: ALT = 0\n");
    write(point + "/points.csv", "ALT,GO_altitude,GO_mach,GO_speed_1\n0,0,0.2,100\n1000,1000,0.2,110\n");
    const std::string of_study = ui::results_overview(point, 6000);
    write(point + "/points.csv", "ALT,GO_altitude,GO_mach,GO_speed_1\n1,0,0.2,100\n2,0,0.2,100\n");
    check("operating points of a parameter study: the quantities that change, against the parameter",
          of_study.find("for the last value of ALT: ALT = 1000, GO_altitude = 1000 m, GO_mach = 0.2, GO_speed_1 = 110 "
                        "rad/s (1050.42 rpm)\n2 quantities change with ALT:\nALT | GO_altitude [m] | GO_speed_1 "
                        "[rad/s]\n0 | 0 | 100\n1000 | 1000 | 110\n") != std::string::npos &&
              ui::results_overview(point, 6000).find("for all values of ALT: GO_altitude = 0 m, GO_mach = 0.2, "
                                                     "GO_speed_1 = 100 rad/s (954.93 rpm)\n") != std::string::npos);
    check("units of engine results and of sensors",
          engine.find("fuel_flow [kg/s] | speed_1 [rpm] | torque_2 [N m] | power_2 [W] | CMP.total_pressure [Pa] | "
                      "CMP.pressure_ratio | mode | x1 | u3_re\n0.05 | 38197.2 | 10 | 20 | 30 | 40 | 1 | 2 | 3") !=
                  std::string::npos &&
              sensors.find("time [s] | TIP.u3 [m] | TIP.w1 [rpm] | ROOT.F3 [N] | ROOT.M12 | E.speed_GG [rad/s] | "
                           "E.rpm_GG [rpm] | E.power_GG [W]\n") != std::string::npos);

    // an oscillation of 1000 Hz with a part that decays; single rows at equal distances would show another period
    std::string history = "time,MESH.force\n";
    for (int i = 0; i <= 5000; ++i) {
        char row[80];
        const double time = 1e-5 * i;
        std::snprintf(row, sizeof row, "%.10g,%.10g\n", time,
                      2500.0 + 400.0 * std::cos(2000.0 * kPi * time) + 3000.0 * std::exp(-time / 0.003));
        history += row;
    }
    fs::create_directories(g_out + "/report/history");
    write(g_out + "/report/history/RUN.csv", history);
    ui::ResultQuery long_part;
    long_part.file = "RUN";
    ui::ResultQuery short_part = long_part;
    short_part.has_range = true, short_part.from = 0.01, short_part.to = 0.0104;
    const std::string parts = ui::result_rows(g_out + "/report/history", long_part);
    const std::string rows = ui::result_rows(g_out + "/report/history", short_part);
    check("a long time history: ranges in 20 parts of the time; a short part of it: its rows",
          parts.find("RUN.csv, 5001 of 5001 rows, smallest and largest values in 20 parts of the time:\n"
                     "time [s] | MESH.force [N]\n0 to 0.00249 | ") == 0 &&
              parts.find("\n0.0475 to 0.05 | 2100 to 2900\n") != std::string::npos &&
              std::count(parts.begin(), parts.end(), '\n') == 22 &&
              rows.find("RUN.csv, 40 of 5001 rows\n") == 0 &&
              ui::results_overview(g_out + "/report/history", 6000).find(
                  ", in the last quarter of the time 2100 to 290") != std::string::npos);

    const Json peaks = notes_of("peaks",
        "@SHAFT_DEFINITION { @SHAFT_NAME {R} { @SPEED_RATIO {1} @ELEMENT_LENGTH {0.02} @MATERIAL_NAME {S} "
        "@SEGMENT { @X {0, 1.1} @OUTER_DIAMETER {0.045} } } }\n"
        "@DISK_DEFINITION { @DISK_NAME {D} { @LOCATION {R, 0.42} @MASS {22} @POLAR_INERTIA {0.25} "
        "@TRANSVERSE_INERTIA {0.14} } }\n"
        "@LINK_DEFINITION { @LINK_NAME {A} { @POINT_A {R, 0.08} @STIFFNESS {1e7, 3e6} @DAMPING {4000} }\n"
        "@LINK_NAME {B} { @POINT_A {R, 1.02} @STIFFNESS {1e7, 3e6} @DAMPING {4000} } }\n"
        "@UNBALANCE_DEFINITION { @UNBALANCE_NAME {U} { @LOCATION {R, 0.42} @UNBALANCE {2e-4} } }\n"
        "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {C} { @ANALYSIS_TYPE {CRITICAL_SPEEDS} "
        "@SPEED_RANGE {500 * RPM, 8000 * RPM, 751} @OUTPUTS {D:D} } }\n");
    const std::string small = peaks.array.size() == 1 ? peaks.array[0].text() : "";
    check("orbits that are circles have no further amplitudes",
          ui::results_overview(g_out + "/report/peaks", 6000).find("along y") == std::string::npos);

    // the unstable speeds in words, for each value of a parameter study: one mode that becomes stable again, and two
    // modes of which the second one stays unstable
    write(g_out + "/report/stability/C_stability.csv",
          "K,speed,frequency_hz,whirl,forward_fraction,change\n70000,0,73.38,1,1,0\n70000,732.5,73.4,1,1,-1\n"
          "90000,0,73.38,1,1,0\n90000,900,73.5,1,1,-1\n90000,500,20,-1,0,1\n");
    write(g_out + "/report/stable/C_stability.csv", "speed,frequency_hz,whirl,forward_fraction,change\n");
    ui::ResultQuery limits;
    limits.file = "C_stability";
    limits.columns = {"change"};
    const std::string unstable = ui::results_overview(g_out + "/report/stability", 6000);
    check("unstable speeds in words",
          unstable.find("K = 70000: the rotor is unstable from 0 rpm (the first speed) to 6994.86 rpm, stable at "
                        "the other speeds. Unstable modes: 73.38 Hz forward\n"
                        "K = 90000: the rotor is unstable at all speeds of the analysis. Unstable modes: 73.38 Hz "
                        "forward, 20 Hz backward\n"
                        "A value of the study without a line has no unstable mode") != std::string::npos &&
              ui::result_rows(g_out + "/report/stability", limits).find("to 6994.86 rpm") != std::string::npos &&
              ui::result_rows(g_out + "/report/stable", limits).find("no mode is unstable") != std::string::npos);
    // a very weak instability is told apart, and the rotor counts as unstable from the other mode on
    write(g_out + "/report/weak/C_stability.csv",
          "K,speed,frequency_hz,whirl,forward_fraction,change,lowest_damping_ratio,almost_undamped\n"
          "1,14.3,3213.12,1,1,1,-0.00038,1\n1,850.44,75.07,1,1,1,-0.0187,0\n2,14.3,3213.12,1,1,1,-0.00038,1\n");
    const std::string weak = ui::results_overview(g_out + "/report/weak", 6000);
    check("a very weak instability is not the onset of the instability",
          weak.find("K = 1: the rotor is unstable from 8121.1 rpm up to the last speed of the analysis, stable at the "
                    "other speeds. Unstable modes: 75.07 Hz forward (lowest damping ratio -0.019). Not counted: 3213.1 "
                    "Hz forward from 136.555 rpm (lowest damping ratio -0.00038). This instability is very weak") !=
                  std::string::npos &&
              weak.find("K = 2: the rotor is stable at all speeds of the analysis. Not counted: 3213.1 Hz") !=
                  std::string::npos);
    check("a small peak that is not among the critical speeds is a note of the report",
          small.find("small peaks") != std::string::npos && small.find(": 2450 rpm (D:D)") != std::string::npos &&
              small.find("rpm") == small.rfind("rpm"));
    const Json freely = notes_of("free",
        "@SECTION_DEFINITION { @SECTION_NAME {P} { @MATERIAL_NAME {S} @WIDTH {0.1} @HEIGHT {0.01} } }\n"
        "@NODE_DEFINITION { @NODE_NAME {N0} { @POSITION {0, 0, 0} } @NODE_NAME {N1} { @POSITION {2, 0, 0} } }\n"
        "@BEAM_DEFINITION { @BEAM_NAME {B} { @NODES {N0, N1} @SECTION_NAME {P} @NUMBER_OF_ELEMENTS {60} } }\n"
        "@SPRING_DEFINITION { @SPRING_NAME {H} { @NODES {GROUND, N0} @STIFFNESS {1e10, 1e10, 1e10, 1e6, 0, 0} } }\n"
        "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {M} { @ANALYSIS_TYPE {MODES} @LOAD_FACTOR {0} "
        "@FREQUENCY_RANGE {0, 6000} } }\n");
    check("motions without a restoring force are a note of the report",
          freely.array.size() == 1 &&
              freely.array[0].text().find("2 motions without a restoring force") != std::string::npos);

    // graphs of columns of several files, a wrong column, and the folder names of this computer
    std::string text = ui::file_text(deck);
    text += "\n@GRAPH_DEFINITION {\n @GRAPH_NAME {TWO} { @FILE_NAME {UNBALANCE} @TITLE {\"Two\"} @X_SCALE {30 / PI}\n"
            "  @CURVE {F:BEARING_1.major} { @LABEL {\"first\"} }\n"
            "  @CURVE {F:BEARING_2.major} { @LABEL {\"second\"} @FILE_NAME {UNBALANCE} @SCALE {2} } }\n"
            " @GRAPH_NAME {WRONG} { @FILE_NAME {UNBALANCE} @CURVE {no_such_column} }\n"
            " @GRAPH_NAME {POINTS} { @FILE_NAME {UNBALANCE} @TITLE {\"Points\"} @X_SCALE {30 / PI}\n"
            "  @CURVE {F:BEARING_1.major} @CURVE {F:BEARING_2.major} { @POINTS { @X {900, 300} @Y {7, 8} } } } }\n"
            "@RESULT_DEFINITION { @RESULT_NAME {COMPARED} { @FILE_NAME {UNBALANCE} @COLUMN {speed} @ROW {3}\n"
            "  @SCALE {30 / PI} @REFERENCE {1200 / 2} @SOURCE {\"Report 5, Table 1\"} } }\n";
    write(g_out + "/report/two.rdk", text);
    const ui::ReportInput two = run(g_out + "/report/two.rdk", g_out + "/report/two");
    const Json k = Json::parse(ui::report_json(two));
    bool found = false;
    const std::vector<double>& b2 = *t.numbers("F:BEARING_2.major");
    for (const Json& q : k["graphs"].array)
        if (q["title"]["en"].text() == "Two" && q["curves"].array.size() == 2)
            found = rel(q["curves"].array[1]["y"].array[100].number, 2.0 * b2[100]) < 1e-5 &&
                    q["curves"].array[1]["label"]["en"].text() == "second";
    check("a graph of the deck compares columns of two files", found);
    found = false;
    for (const Json& q : k["graphs"].array)
        if (q["title"]["en"].text() == "Points" && q["curves"].array.size() == 3) {
            // the two points are rows of their own between those of the curves, and belong to the second curve
            const Json& p = q["curves"].array[2];
            std::vector<std::pair<double, double>> at;
            for (size_t i = 0; i < p["y"].array.size(); ++i)
                if (p["y"].array[i].type == Json::NUMBER)
                    at.push_back({q["x"].array[i].number, p["y"].array[i].number});
            found = p["points"].b && p["of"].number == 1.0 && at.size() == 2 && at[0].first == 300.0 &&
                    at[0].second == 8.0 && at[1].first == 900.0 && at[1].second == 7.0 &&
                    q["x"].array.size() == x.size() + 2;
        }
    check("published points of a graph: in the order of the axis, with the curve to which they belong", found);
    const Json* c = member(k["results"], "name", "COMPARED");
    ui::write_report(two);
    const ui::Table with = ui::read_table(two.folder + "/results.csv");
    const std::vector<double>* published = with.numbers("reference");
    check("a result with its published value and source, in the report and in results.csv",
          c && rel((*c)["value"].number, x[2] * 30.0 / PI) < 1e-9 && (*c)["reference"].number == 600.0 &&
              (*c)["source"]["en"].text() == "Report 5, Table 1" && published && published->back() == 600.0 &&
              std::isnan((*published)[0]) && with.columns.back().text.back() == "Report 5, Table 1");
    // a run of selected analyses in the folder of an earlier run: the results of the others are not those of this run
    const auto remarks = [](const ui::ReportInput& in) {
        const Json page = Json::parse(ui::report_json(in));
        std::string s;
        for (const Json& n : page["notes"].array) s += n.text() + "\n";
        return s;
    };
    const std::string older = " are those of an earlier run in this folder: this run did not compute them (option -a)";
    const ui::ReportInput again = run(two.deck, two.folder, {}, {"UNBALANCE"});
    const std::vector<std::string> messages = ui::write_report(again);
    write(g_out + "/report/pair.rdk",
          "@NODE_DEFINITION { @NODE_NAME {A} { @POSITION {0, 0, 0} } }\n"
          "@RIGID_BODY_DEFINITION { @RIGID_BODY_NAME {W} { @NODE_NAME {A} @MASS {1} @INERTIA {0.02, 0.01, 0.01} } }\n"
          "@SPRING_DEFINITION { @SPRING_NAME {S} { @NODES {GROUND, A} @STIFFNESS {1e3, 1e3, 1e3, 10, 10, 10} } }\n"
          "@NODE_LOAD_DEFINITION { @NODE_LOAD_NAME {F} { @NODE_NAME {A} @FORCE {10, 0, 0} } }\n"
          "@SENSOR_DEFINITION { @SENSOR_NAME {U} { @SENSOR_TYPE {DISPLACEMENT} @OBJECT_NAME {A} } }\n"
          "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {ONE} { @ANALYSIS_TYPE {STATIC} }\n"
          " @ANALYSIS_NAME {ONE_B} { @ANALYSIS_TYPE {STATIC} @INITIAL_STATE {INITIAL_CONDITIONS} } }\n");
    const std::string pair = g_out + "/report/pair";
    std::filesystem::remove_all(pair);
    const std::string first = remarks(run(pair + ".rdk", pair, {}, {"ONE_B"})),
                      second = remarks(run(pair + ".rdk", pair)),
                      third = remarks(run(pair + ".rdk", pair, {}, {"ONE_B"})),
                      fourth = remarks(run(pair + ".rdk", pair, {}, {"ONE"}));
    check("results of an earlier run in the same folder are named: lateral and multibody model",
          messages.size() == 1 && messages[0].find("the results of CAMPBELL, ") == 0 &&
              messages[0].find(older) != std::string::npos && remarks(again).find(messages[0]) != std::string::npos &&
              first.find(older) == std::string::npos && second.find(older) == std::string::npos &&
              third.find("the results of ONE" + older) != std::string::npos &&
              fourth.find("the results of ONE_B" + older) != std::string::npos);
    bool told = false;
    for (const Json& n : k["notes"].array) told = told || n.text().find("no_such_column") != std::string::npos;
    check("a graph with a wrong column is named in the notes", told);
    check("texts without the names of the folders of this computer",
          ui::without_folders("C:/a b/x/file.csv, C:/a b/x\\y and C:/a b/z", {"C:/a b/x", "", "."}) ==
              "file.csv, y and C:/a b/z");

    // parameter study: one curve for each value
    std::string study = ui::file_text(deck);
    study += "\n@PARAMETER_STUDY { @PARAMETER {K_BEARING} @VALUES {1e7, 2e7, 4e7} }\n";
    write(g_out + "/report/study.rdk", study);
    std::string message;
    try {
        const ui::ReportInput s = run(g_out + "/report/study.rdk", g_out + "/report/study");
        const Json q = Json::parse(ui::report_json(s));
        size_t curves = 0;
        for (const Json& h : q["graphs"].array) curves = std::max(curves, h["curves"].array.size());
        check("a parameter study gives curves for each of its values", curves >= 3 && !q["graphs"].array.empty());
    } catch (const std::exception& e) {
        message = e.what();
    }
    check("the parameter study runs" + (message.empty() ? "" : ": " + message), message.empty());
}

// ------------------------------------------------------------------------------------------------- (6) examples
static std::string dump(const std::vector<deck::Block>& blocks) {  // keywords and values, without the places in files
    std::string o;
    for (const deck::Block& b : blocks) {
        o += "@" + b.key;
        for (const deck::Group& g : b.groups) {
            o += "{" + dump(g.children);
            for (const std::string& v : g.values) o += v + ",";
            o += "}";
        }
    }
    return o;
}

static void case_examples() {
    std::printf("example decks\n");
    const std::string dir = g_tests + "/../examples";
    const char* data = std::getenv("RD_GASPATH_DATA");
    const std::vector<std::string> before = deck::library();
    deck::set_library({dir, data ? data : g_tests + "/../../gaspath/data", g_tests + "/data/mq9_prop_v2/c81",
                       g_tests + "/data"});
    const std::vector<std::string> decks = ui::files_of(dir, ".rdk");
    check(std::to_string(decks.size()) + " decks", decks.size() >= 30);
    for (const std::string& path : decks) {
        const std::string text = ui::file_text(path), name = ui::stem(path);
        const ui::DeckCard c = ui::read_card(text, ui::base_name(path), deck::dir_of(path));
        bool texts = c.error.empty() && c.title.count("") && c.title.count("ko") && c.description.count("") &&
                     c.description.count("ko") && c.run_time > 0.0 && !c.inputs.empty();
        for (const ui::DeckCard::Input& x : c.inputs) texts = texts && x.info.label.count("") &&
            x.info.label.count("ko");
        size_t longest = 0, at = 0;
        for (size_t e; at < text.size(); at = e + 1) {
            e = std::min(text.find('\n', at), text.size());
            size_t n = 0;
            for (size_t i = at; i < e; ++i) n += text[i] != '\r' &&
                (static_cast<unsigned char>(text[i]) & 0xC0) != 0x80;
            longest = std::max(longest, n);
        }
        std::string message;
        try {
            const std::vector<deck::Block> b = deck::parse_file(path);
            std::shared_ptr<const deck::DeckView> v;
            if (deck::is_lateral(b)) v = deck::describe(b, deck::build_lateral(b, {}, {}), 1, 4);
            else v = deck::describe(b, deck::build_model(b, {}, {}));
            const bool shape = name != "t700_fuel_step" && name != "t700_reference_step" &&  // inertias without a shape
                               name != "compare_t700_gas_path" && name != "compare_p400_gas_path" &&  // gas path alone
                               name != "basic_engine_performance";
            if (v->picture.empty() == shape) message = "no picture";
            if (name == "basic_mechanism") {  // two bodies, and the arm between the pivot and the hook
                const std::vector<deck::Picture::Line>& l = v->picture.lines;
                if (l.size() != 3 || l[0].kind != deck::Picture::Line::BODY || l[0].points.size() != 2 ||
                    l[0].points[0][0] != 1.0 || l[2].kind != deck::Picture::Line::ARM || l[2].points[1][0] != 2.0)
                    message = "picture of the bodies";
            }
            if (v->info.results.empty()) message = "no results";
        } catch (const std::exception& e) {
            message = e.what();
        }
        check(name + ": texts and labels in both languages, lines up to 120 characters, model, picture" +
                  (c.error.empty() ? "" : " " + c.error) + (message.empty() ? "" : " " + message),
              texts && longest <= 120 && message.empty());
        if (text.find("\n@INCLUDE") != std::string::npos) {
            const std::string whole = ui::with_included_files(text, dir);
            check(name + ": one text with the files that it includes holds the same blocks",
                  whole.find("\n@INCLUDE") == std::string::npos && whole.size() > text.size() + 1000 &&
                      dump(deck::parse_text(whole, name, dir)) == dump(deck::parse_file(path)));
        }
        if (name.compare(0, 6, "basic_") != 0) continue;
        // the language model reads these decks before it writes one: they meet its rules
        const std::vector<ui::DeckValue> values = ui::deck_values(text);
        std::string numbers;
        for (const ui::DeckValue& v : values) numbers += " " + v.value;
        ui::Places own;
        ui::add_places(own, text, name);
        std::vector<std::string> taken;  // data without a mark: sections and tables of blades, bodies that only turn
        const std::string body = ui::without_information(text), problems = ui::check_marks(values, numbers) +
            ui::check_data(text, numbers, own, &taken) + ui::check_units(text) + ui::check_dimensions(text);
        std::string others;
        for (const std::string& s : taken)
            if (s != "@MASS {1}" && s.find("_STIFFNESS {") == std::string::npos && s.find("@CHORD {") != 0 &&
                s.find("@TWIST {") != 0 && s.find("@MASS_PER_LENGTH {") != 0 &&
                s.find("@MASS_MOMENTS_OF_INERTIA {") != 0)
                others += " " + s;
        check(name + ": marks of the values, units, text without the blocks for the page" +
                  (problems.empty() ? "" : " " + problems) + others,
              problems.empty() && others.empty() && values.size() >= 6 &&
                  body.find("@INFORMATION") == std::string::npos &&
                  body.find("@GRAPH") == std::string::npos && body.find("\n@PARAMETERS {") != std::string::npos &&
                  body.find("\n@ANALYSIS_DEFINITION {") != std::string::npos && ui::without_information(body) == body &&
                  body.size() < 6000);
    }
    deck::set_library(before);
}

// values that the user gives on the page or that the model writes: into the text of a deck
static void case_values() {
    std::printf("values of the parameters in the text of a deck\n");
    const std::string text =
        "! deck with @PARAMETERS { @NO {0} } in a comment\r\n"
        "@TITLE {\"a { brace @PARAMETERS\"}\r\n"
        "@PARAMETERS {\r\n"
        "    @D {30}      ! diameter {mm}\r\n"
        "    @AREA { PI / 4 * (D / 1000)^2 }\r\n"
        "}\r\n"
        "@INCLUDE {models/tpe331_drive_train.rdk}\r\n"
        "@PARAMETERS { @E {2.06e11} @D {40} }";
    const std::vector<ui::ParameterText> p = ui::parameter_texts(text);
    std::string all;
    for (const ui::ParameterText& x : p)
        all += x.name + "=" + x.value + "(" + x.comment + ")" + std::to_string(x.line) + ";";
    check("names, values, comments and lines: " + all,
          all == "D=30(diameter {mm})4;AREA=PI / 4 * (D / 1000)^2()5;E=2.06e11()8;D=40()8;");
    check("own parameters get their value in their place; the last block with the name counts",
          ui::with_values(text, {{"E", "7e10"}, {"AREA", "1e-3"}}) ==
              replaced(replaced(text, "{2.06e11}", "{7e10}"), "{ PI / 4 * (D / 1000)^2 }", "{1e-3}") &&
              ui::with_values(text, {{"D", "50"}}) == replaced(text, "@D {40}", "@D {50}"));
    const std::string set = ui::with_values(text, {{"K_BLADE", "2e5"}, {"E", "7e10"}});
    check("parameters of the included files get a block of their own before the first file",
          set.find("}\r\n@SET_PARAMETERS {") != std::string::npos &&
              set.find("    @K_BLADE {2e5}\n}\n@INCLUDE {models/") != std::string::npos &&
              set.find("@E {7e10}") != std::string::npos);
    const std::string whole = ui::with_included_files(
        ui::with_values(text, {{"J_SPOOL", "0.1"}, {"E", "7e10"}}), g_tests + "/../examples");
    std::map<std::string, std::string> last;
    for (const ui::ParameterText& x : ui::parameter_texts(whole)) last[x.name] = x.value;
    check("one text with the included files: their parameters have the values that the deck sets",
          last["J_SPOOL"] == "0.1" && last["GEAR"] == "26.2287" && last["E"] == "7e10" &&
              whole.find("\n@SET_PARAMETERS") == std::string::npos && whole.find("\n@INCLUDE") == std::string::npos &&
              whole.find("@PROPELLER_DEFINITION {") != std::string::npos);
    // the block @SET_PARAMETERS of the deck itself, which counts more than the values of the file
    const std::string place = g_out + "/values";
    write(place + "/m.rdk", "@PARAMETERS { @K {1000} @M {2} }\n! end of the model");
    const std::string sets = "@INCLUDE {m.rdk}\n@SET_PARAMETERS {\n    @K {2000 +   ! first part\n        500}\n}\n";
    const std::string changed = ui::with_values(sets, {{"K", "3000"}, {"M", "4"}});
    std::map<std::string, std::string> result;
    for (const ui::ParameterText& x : ui::parameter_texts(ui::with_included_files(changed, place)))
        result[x.name] = x.value;
    check("a value that the deck sets with @SET_PARAMETERS is changed in its place: " +
              result["K"] + ", " + result["M"],
          changed.find("@INCLUDE {m.rdk}\n@SET_PARAMETERS {\n    @K {3000}\n}\n") != std::string::npos &&
              result["K"] == "3000" && result["M"] == "4");
    result.clear();
    const std::string joined = ui::with_included_files(
        "@INCLUDE {m.rdk} @TITLE {\"behind\"}\n" + sets.substr(sets.find("@SET")), place);
    for (const ui::ParameterText& x : ui::parameter_texts(joined)) result[x.name] = x.value;
    check("one text: an expression on two lines, a file that ends with a comment",
          result["K"] == "2000 + 500" && joined.find("! end of the model\n @TITLE {\"behind\"}") != std::string::npos);
    bool refused = true;
    for (const char* bad : {"", "1} @X {2", "@A", "1 ! 2", "a\nb", "\"a\""}) {
        bool thrown = false;
        try {
            ui::with_values(text, {{"E", bad}});
        } catch (const std::exception&) {
            thrown = true;
        }
        refused = refused && thrown;
    }
    check("a text that is no expression is refused", refused);
}

// -------------------------------------------------------------------------------------------------- (7) folders
static void case_folders() {
    std::printf("folders of the program\n");
    const std::string root = fs::absolute(g_out + "/package \xED\x95\x9C").lexically_normal().generic_string();
    write(root + "/gaspath/data/engine.gpe", "x");
    write(root + "/cpp/examples/models/part.rdk", "@PARAMETERS { @FROM_PART {7} }\n");
    const ui::Folders f = ui::find_folders(root + "/bin/rotordyn.exe", "C:/local");
    check("package around the program in bin: examples, own decks, runs, library",
          f.root == root && f.examples == root + "/cpp/examples" && f.decks == root + "/my_decks" &&
              f.runs == root + "/runs" && f.library.size() == 3);
    check("package around the program in cpp/build", ui::find_folders(root + "/cpp/build/rotordyn.exe",
        "").root == root);
    check("a program that stands alone keeps the files of the user in the folder of the system",
          ui::find_folders(root + "/bin/other/deep/rotordyn.exe", "C:/local").runs == "C:/local/RotorDynStudio/runs");
    write(root + "/rotordyn_write_test.tmp", "left by a program that was ended");
    std::atomic<int> refused{0};
    std::vector<std::thread> starts;
    for (int i = 0; i < 8; ++i)
        starts.emplace_back([&] {
            for (int k = 0; k < 40; ++k)
                refused += ui::find_folders(root + "/bin/rotordyn.exe", "C:/local").decks != root + "/my_decks";
        });
    for (std::thread& s : starts) s.join();
    std::error_code ec;
    fs::remove(fs::path(root + "/rotordyn_write_test.tmp"), ec);
    check("programs that start at the same time, and a file of the test that was left, do not change the folder of the "
          "user", refused == 0 && ui::files_of(root, ".tmp").empty());
    write(root + "/old.json", "old");
    write(root + "/old.json.part", "new");
    std::atomic<bool> open{false};
    std::thread reader([&] {  // as a virus scanner does
        std::ifstream held(root + "/old.json");
        open = true;
        std::this_thread::sleep_for(std::chrono::milliseconds(60));
    });
    while (!open) std::this_thread::yield();
    const bool replaced = ui::replace_file(root + "/old.json.part", root + "/old.json");
    reader.join();
    check("a file that another program reads for a moment is replaced",
          replaced && ui::file_text(root + "/old.json") == "new" && !ui::exists(root + "/old.json.part"));
    const std::vector<std::string> before = deck::library();
    write(g_out + "/elsewhere/own.rdk", "@INCLUDE {models/part.rdk}\n@INFORMATION { @INPUT {FROM_PART} }\n");
    check("without a library the deck does not find a file of the examples",
          !ui::read_card(ui::file_text(g_out + "/elsewhere/own.rdk"), "own.rdk", g_out + "/elsewhere").error.empty());
    deck::set_library(f.library);
    const ui::DeckCard c = ui::read_card(ui::file_text(g_out + "/elsewhere/own.rdk"), "own.rdk", g_out + "/elsewhere");
    check("with the library it does: " + c.error, c.error.empty() && c.inputs.size() == 1 && c.inputs[0].value == "7");
    deck::set_library(before);
}

// ------------------------------------------------------------------------------------------ (8) started programs
static int child_part(int argc, char** argv) {  // this program, started by the test
    for (int i = 2; i < argc; ++i) std::printf("[%s]\n", argv[i]);
    std::fflush(stdout);
    if (argc > 2 && !std::strcmp(argv[2], "wait")) std::this_thread::sleep_for(std::chrono::seconds(60));
    std::fprintf(stderr, "end\n");
    return 7;
}
static void case_child() {
    std::printf("programs started by this one\n");
    fs::create_directories(g_out);
    const std::string file = g_out + "/child.txt";
    const std::vector<std::string> odd = {"a b", "", "quote \" inside", "back\\slash\\", "x\\\"y",
        "\xED\x95\x9C\xEA\xB8\x80 [1]",
                                          "100%", "-p", "A=2 * (B + 1)"};
    std::vector<std::string> arguments = {"--child"};
    arguments.insert(arguments.end(), odd.begin(), odd.end());
    ui::Child c;
    c.start(g_self, arguments, file);
    const int code = c.exit_code();
    std::string expected;
    for (const std::string& a : odd) expected += "[" + a + "]\n";
    std::string got = ui::file_text(file);
    got.erase(std::remove(got.begin(), got.end(), '\r'), got.end());
    check("arguments with spaces, quotes, backslashes and Korean letters, output and exit code",
          code == 7 && got == expected + "end\n" && !c.running() && !c.stopped());
    ui::Child w;
    w.start(g_self, {"--child", "wait"}, file);
    std::this_thread::sleep_for(std::chrono::milliseconds(300));
    const bool active = w.running();
    const auto t0 = std::chrono::steady_clock::now();
    w.stop();
    const double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    check("a running program is ended at once", active && !w.running() && w.stopped() && w.exit_code() != 0 && s < 5.0);
    check("its output up to then is in the file", ui::file_text(file).find("[wait]") != std::string::npos);
    bool refused = false;
    try {
        ui::Child n;
        n.start(g_out + "/no such program.exe", {}, file);
        refused = n.exit_code() != 0;
    } catch (const std::exception& e) {
        refused = std::string(e.what()).find("no such program") != std::string::npos;
    }
    check("a program that does not exist is reported", refused);
    check("address of a file for the browser: spaces, Korean letters, signs with a meaning, network folder",
          ui::file_address("C:\\a b/\xED\x95\x9C#1%.html") == "file:///C:/a%20b/%ED%95%9C%231%25.html" &&
              ui::file_address("//server/a b.html") == "file://server/a%20b.html" &&
              ui::file_address("/home/a.html") == "file:///home/a.html");
}

// ------------------------------------------------------------------------------------------------ (9) HTTP server
static Socket connect_to(int port) {
    const Socket s = socket(AF_INET, SOCK_STREAM, 0);
    sockaddr_in a = {};
    a.sin_family = AF_INET;
    a.sin_addr.s_addr = htonl(INADDR_LOOPBACK);
    a.sin_port = htons(static_cast<unsigned short>(port));
    if (connect(s, reinterpret_cast<sockaddr*>(&a), sizeof a) != 0) throw std::runtime_error("no connection");
    return s;
}
static std::string ask(int port, const std::string& text) {  // sends a request and returns the whole answer
    const Socket s = connect_to(port);
    for (size_t k = 0; k < text.size();) {
        const int n = send(s, text.data() + k, int(text.size() - k), 0);
        if (n <= 0) break;
        k += size_t(n);
    }
    std::string out;
    char b[4096];
    for (int n; (n = recv(s, b, sizeof b, 0)) > 0;) out.append(b, size_t(n));
    closesocket(s);
    return out;
}
static std::string request(const std::string& method, const std::string& target, const std::string& body = "",
                           const std::string& more = "") {
    return method + " " + target + " HTTP/1.1\r\nHost: test\r\n" + more + "Content-Length: " +
        std::to_string(body.size()) +
           "\r\n\r\n" + body;
}
static void case_http() {
    std::printf("HTTP server\n");
    write(g_out + "/file.txt", std::string(3000000, 'x') + "end");
    ui::HttpServer server([](const ui::Request& q) {
        ui::Response r;
        r.type = "text/plain";
        if (q.path == "/echo") {
            r.body = q.method + "|" + q.path + "|";
            for (const auto& kv : q.query) r.body += kv.first + "=" + kv.second + ";";
            r.body += "|" + q.body;
        } else if (q.path == "/file") {
            r.file = g_out + "/file.txt";
        } else if (q.path == "/nofile") {
            r.file = g_out + "/no file";
        } else if (q.path == "/hold") {
            r.hold = true;
        } else if (q.path == "/fail") {
            throw std::runtime_error("the reason");
        } else {
            r.status = 404;
        }
        return r;
    });
    bool go_on = true;
    std::thread t([&] { server.serve([&] { return go_on; }); });
    const int p = server.port();
    std::string a = ask(p, request("GET", "/echo?a=1%202&b=%ED%95%9C&c+d"));
    check("path and query are decoded", a.find("GET|/echo|a=1 2;b=\xED\x95\x9C;c d=;|") != std::string::npos &&
                                            a.compare(0, 15, "HTTP/1.1 200 OK") == 0);
    check("headers: no storage, no other sources", a.find("Cache-Control: no-store") != std::string::npos &&
                                                       a.find("default-src 'none'") != std::string::npos);
    const std::string body(200000, 'q');
    a = ask(p, request("POST", "/echo", body));
    check("a body of 200 kB arrives whole", a.size() > body.size() && a.substr(a.size() - body.size()) == body);
    a = ask(p, request("GET", "/file"));
    check("a file of 3 MB is sent whole", a.find("Content-Length: 3000003") != std::string::npos &&
                                              a.substr(a.size() - 3) == "end" && a.size() > 3000003);
    check("missing page, missing file, failure of a function",
          ask(p, request("GET", "/other")).find(" 404 ") != std::string::npos &&
              ask(p, request("GET", "/nofile")).find(" 404 ") != std::string::npos &&
              ask(p, request("GET", "/fail")).find(" 500 ") != std::string::npos);
    check("wrong first line, too long a head, too long a body",
          ask(p, "nonsense\r\n\r\n").find(" 400 ") != std::string::npos &&
              ask(p, "POST /echo HTTP/1.1\r\nContent-Length: 99999999999\r\n\r\n").find(" 413 ") != std::string::npos &&
              ask(p, "GET /echo HTTP/1.1\r\nX: " + std::string(70000, 'y')).find(" 413 ") != std::string::npos);
    const Socket h = connect_to(p);
    const std::string q = request("GET", "/hold");
    send(h, q.data(), int(q.size()), 0);
    auto wait = [&](int n) {
        for (int k = 0; k < 100 && server.held() != n; ++k) std::this_thread::sleep_for(std::chrono::milliseconds(50));
        return server.held() == n;
    };
    const bool open = wait(1);
    closesocket(h);
    check("the server knows whether a page is open", open && wait(0));
    go_on = false;
    t.join();
}

// ----------------------------------------------------------------------------------------- (10) functions of the page
static void case_app() {
    std::printf("functions of the page\n");
    ui::Folders f = ui::find_folders(fs::absolute(g_program).generic_string(), "");
    const std::string home = fs::absolute(g_out).lexically_normal().generic_string() + "/user \xED\x95\x9C\xEA\xB8\x80";
    fs::remove_all(fs::path(home));  // results of an earlier run of this test
    f.examples = fs::absolute(g_tests + "/../examples").lexically_normal().generic_string();
    f.decks = home + "/my_decks";
    f.runs = home + "/runs";
    f.library.insert(f.library.begin(), {f.examples, f.decks});
    // the folders of the checks are made in this folder
    const std::string temp = fs::absolute(g_out).lexically_normal().generic_string() + "/temp";
    fs::remove_all(fs::path(temp));
    fs::create_directories(fs::path(temp));
#ifdef _WIN32
    const char* place = std::getenv("TEMP");
    const std::string usual = place ? place : "";
    _putenv_s("TEMP", temp.c_str());
#endif
    ui::App app(f, fs::absolute(g_program).generic_string());
    auto get = [&](const std::string& path, const std::map<std::string, std::string>& query = {}) {
        ui::Request q;
        q.method = "GET";
        q.path = path;
        q.query = query;
        return app.handle(q);
    };
    auto post = [&](const std::string& path, const std::string& body) {
        ui::Request q;
        q.method = "POST";
        q.path = path;
        q.body = body;
        return app.handle(q);
    };
    auto deck_body = [](const std::string& name, const std::string& text, const std::string& more) {
        return "{\"name\":" + ui::json_string(name) + ",\"text\":" + ui::json_string(text) + more + "}";
    };
    const ui::Response page = get("/");
    check("the page holds its parts", page.type.find("text/html") == 0 &&
        page.body.find("/*app.js*/") == std::string::npos &&
                                          page.body.find("/*viewer.js*/") == std::string::npos &&
                                          page.body.find("const RD") != std::string::npos);
    Json l = Json::parse(get("/api/list").body);
    check("list of the examples; no decks and runs yet",
          l["examples"].array.size() >= 16 && l["decks"].array.empty() && l["runs"].array.empty() &&
              member(l["examples"], "name", "simple_rotor"));
    const Json d = Json::parse(get("/api/deck", {{"id", "examples/simple_rotor.rdk"}}).body);
    const std::string text = d["text"].text();
    check("a deck with its input fields", d["inputs"].array.size() == 9 && !text.empty());
    Json r = Json::parse(post("/api/check", deck_body("a", text, ",\"params\":{\"DISK_D\":\"100 + 20\"}")).body);
    check("check: picture of the model with a changed input",
          std::fabs(r["report"]["picture"]["disks"].array.at(0).array.at(2).number - 0.06) < 1e-9);
    r = Json::parse(post("/api/check", deck_body("a", replaced(text, "@OUTER_DIAMETER", "@OUTER"), "")).body);
    check("check: message with file and line, without folders",
          r["error"].text().find("a.rdk:") != std::string::npos && r["error"].text().find('/') == std::string::npos);
    r = Json::parse(post("/api/check", deck_body("a", text, ",\"params\":{\"A B\":\"1\"}")).body);
    check("check: a name that no parameter can have is refused", !r["error"].text().empty());

    const std::string name = "\xEB\x82\xB4 \xED\x9A\x8C\xEC\xA0\x84\xEC\x9E\x90 [1]";
    const Json s1 = Json::parse(post("/api/save", deck_body(name, text, "")).body),
               s2 = Json::parse(post("/api/save", deck_body(name, text + "\n", "")).body),
               s3 = Json::parse(post("/api/save", deck_body(name, text + "\n", ",\"replace\":true")).body);
    check("save: a new deck with Korean letters, a question before it is replaced",
          s1["id"].text() == "decks/" + name + ".rdk" && s2["exists"].b && s3["id"].text() == s1["id"].text() &&
              ui::file_text(f.decks + "/" + name + ".rdk") == text + "\n");
    // an input that a file of the library defines
    const std::string flight =
        Json::parse(get("/api/deck", {{"id", "examples/tpe331_flight.rdk"}}).body)["text"].text();
    const Json s4 = Json::parse(post("/api/save", deck_body("flight", flight,
        ",\"params\":{\"ALTITUDE_FT\":\"20000\"}")).body);
    const Json again = Json::parse(get("/api/deck", {{"id", s4["id"].text()}}).body);
    const Json c4 = Json::parse(post("/api/check", deck_body("flight", again["text"].text(), "")).body);
    const Json* altitude = member(c4["report"]["inputs"], "name", "ALTITUDE_FT");
    check("save: the value of a parameter of an included file is in the saved deck, and the deck can be read",
          again["text"].text().find("@SET_PARAMETERS") != std::string::npos && c4["error"].text().empty() &&
              altitude && (*altitude)["value"].number == 20000.0);
    bool refused = true;
    for (const char* bad : {"../x", "a/b", "a\\\\b", "c:x", "", ".x", "x.", "a*", "a\\u0001b"})
        refused = refused && post("/api/save", "{\"name\":\"" + std::string(bad) + "\",\"text\":\"x\"}").status == 400;
    for (const char* bad : {"examples/../../build.sh", "examples/no.rdk", "other/x.rdk", "runs/..", "runs/none", ""})
        refused = refused && get("/api/deck", {{"id", bad}}).status == 400;
    refused = refused && get("/runs/../build.sh").status == 400 && get("/runs/none/log.txt").status == 400 &&
              get("/api/run").status == 404 && get("/x").status == 404;
    check("names that lead out of the folders are refused", refused);

    const Json started = Json::parse(post("/api/run", deck_body(name, text,
        ",\"params\":{\"RPM_MAX\":\"6000\"}")).body);
    const std::string run = started["run"].text();
    Json st;
    for (int k = 0; k < 600; ++k) {
        st = Json::parse(get("/api/status", {{"run", run}}).body);
        if (st["state"].text() != "running") break;
        std::this_thread::sleep_for(std::chrono::milliseconds(50));
    }
    check("a run ends with its report", st["state"].text() == "done" && !app.busy());
    const Json rep = Json::parse(get("/api/report", {{"run", run}}).body);
    const Json* rpm = member(rep["inputs"], "name", "RPM_MAX");
    check("the report has the results of the changed input",
          rpm && (*rpm)["value"].number == 6000.0 && !rep["graphs"].array.empty() && rep["results"].array.size() == 2);
    check("result files are served", get("/runs/" + run + "/UNBALANCE.csv").file == f.runs + "/" + run +
        "/UNBALANCE.csv" &&
                                         get("/runs/" + run + "/report.html").type.find("text/html") == 0);
    l = Json::parse(get("/api/list").body);
    check("the list has the two decks and the run", l["decks"].array.size() == 2 && l["runs"].array.size() == 1 &&
                                                   l["runs"].array[0]["state"].text() == "done" &&
                                                   l["runs"].array[0]["info"]["params"]["RPM_MAX"].text() == "6000");
    check("the deck of a run can be opened again",
          Json::parse(get("/api/deck", {{"id", "runs/" + run}}).body)["text"].text() == text);

    // a long run is ended by the user
    const std::string longer = replaced(text, "@SPEED_RANGE {100 * RPM, RPM_MAX * RPM, 477}",
                                        "@SPEED_RANGE {100 * RPM, RPM_MAX * RPM, 400000}");
    const std::string second = Json::parse(post("/api/run", deck_body("long", longer, "")).body)["run"].text();
    const bool busy = app.busy();
    post("/api/stop", "{\"run\":" + ui::json_string(second) + "}");
    check("a running analysis is stopped", busy && !app.busy() &&
              Json::parse(get("/api/status", {{"run", second}}).body)["state"].text() == "stopped");
    const std::string third =
        Json::parse(post("/api/run", deck_body("wrong", replaced(text, "@SHAFT_NAME", "@SHAFT"),
            "")).body)["run"].text();
    for (int k = 0; k < 200 && app.busy(); ++k) std::this_thread::sleep_for(std::chrono::milliseconds(50));
    st = Json::parse(get("/api/status", {{"run", third}}).body);
    check("a run that fails shows the message of the program",
          st["state"].text() == "failed" && st["output"].text().find("wrong.rdk:") != std::string::npos);
    ui::App next(f, g_program);  // the program is started again
    ui::Request q;
    q.method = "GET";
    q.path = "/api/list";
    const Json runs = Json::parse(next.handle(q).body)["runs"];
    auto state = [&](const std::string& name) {
        const Json* r = member(runs, "run", name);
        return r ? (*r)["state"].text() : std::string();
    };
    check("states of the runs after a new start of the program",
          state(run) == "done" && state(second) == "stopped" && state(third) == "failed");
    post("/api/settings", "{\"language\":\"ko\"}");
    check("choices of the user are kept", Json::parse(get("/api/list").body)["settings"]["language"].text() == "ko");
#ifdef _WIN32
    _putenv_s("TEMP", usual.c_str());
#endif
    check("the checks leave no folder, also after a wrong request", fs::is_empty(fs::path(temp)));
}

// --------------------------------------------------------------------------- (11) requests to programs of this
// computer a program that listens on a port, sends these parts with a pause between them, and ends the connection
static ui::LocalAnswer answer_of(const std::vector<std::string>& parts, std::vector<std::string>* got = nullptr,
                                 double timeout = 5.0, const std::function<bool()>& go_on = nullptr,
                                 const std::function<void(const std::string&)>& receiver = nullptr) {
    ui::HttpServer unused([](const ui::Request&) { return ui::Response(); });  // starts the network functions
    const Socket s = socket(AF_INET, SOCK_STREAM, 0);
    sockaddr_in a = {};
    a.sin_family = AF_INET;
    a.sin_addr.s_addr = htonl(INADDR_LOOPBACK);
    socklen_t n = sizeof a;
    if (bind(s, reinterpret_cast<sockaddr*>(&a), sizeof a) != 0 || listen(s, 1) != 0 ||
        getsockname(s, reinterpret_cast<sockaddr*>(&a), &n) != 0) throw std::runtime_error("no port");
    std::thread t([&] {
        const Socket c = accept(s, nullptr, nullptr);
        char b[4096];
        std::string in;
        while (in.find("\r\n\r\n{}") == std::string::npos) {
            const int k = recv(c, b, sizeof b, 0);
            if (k <= 0) break;
            in.append(b, size_t(k));
        }
        for (const std::string& p : parts) {
            if (p == "wait") {  // until the other side ends the connection
                recv(c, b, sizeof b, 0);
                break;
            }
            send(c, p.data(), int(p.size()), 0);
            std::this_thread::sleep_for(std::chrono::milliseconds(15));
        }
        closesocket(c);
    });
    ui::LocalRequest q;
    q.port = ntohs(a.sin_port);
    q.method = "POST";
    q.body = "{}";
    q.timeout = timeout;
    q.go_on = go_on;
    if (got) q.part = [&](const std::string& p) { got->push_back(p); };
    if (receiver) q.part = receiver;
    ui::LocalAnswer r;
    try {
        r = ui::ask_local(q);
    } catch (const std::exception& e) {
        r.message = std::string("thrown: ") + e.what();
    }
    t.join();  // ends only if the other side of the connection is closed
    closesocket(s);
    return r;
}
static void case_client() {
    std::printf("requests to programs of this computer\n");
    const std::string ok = "HTTP/1.1 200 OK\r\n";
    ui::LocalAnswer r = answer_of({ok + "Content-Le", "ngth: 7\r\n\r\nabc", "defg"});
    check("answer with a length, in three parts", r.status == 200 && r.body == "abcdefg" && r.message.empty());
    std::vector<std::string> got;
    r = answer_of(
        {ok + "Transfer-Encoding: chunked\r\n\r\n5\r\nda", "ta:\r", "\n1", "0\r\n0123456789abcdef\r\n", "0\r\n\r\n"},
        &got);
    std::string all;
    for (const std::string& p : got) all += p;
    check("answer in chunks that are cut at any place", r.status == 200 && all == "data:0123456789abcdef" &&
                                                            r.message.empty() && got.size() >= 3 && r.body.empty());
    r = answer_of({"HTTP/1.1 400 Bad Request\r\nContent-Length: 3\r\n\r\nbad"}, &got);
    check("the text of an answer with an error is not taken for its content", r.status == 400 && r.body == "bad");
    r = answer_of({ok + "\r\nto the end"});
    check("answer without a length", r.body == "to the end" && r.message.empty());
    check("answers that end too early", !answer_of({ok + "Content-Length: 9\r\n\r\nabc"}).message.empty() &&
              !answer_of({ok + "Transfer-Encoding: chunked\r\n\r\n5\r\nabc"}).message.empty() &&
              !answer_of({"HTTP/1.1 200"}).message.empty());
    check("no answer within the time", answer_of({"wait"}, nullptr, 0.3).message.find("no answer") == 0);
    int asked = 0;
    r = answer_of({ok + "Transfer-Encoding: chunked\r\n\r\n", "wait"}, nullptr, 30.0, [&] { return ++asked < 4; });
    check("a request is ended by this program", r.ended && !r.message.empty());
    r = answer_of({ok + "Content-Length: 9\r\n\r\nabc", "wait"}, nullptr, 30.0, nullptr,
                  [](const std::string&) { throw std::runtime_error("no memory"); });
    check("the connection is closed if the receiver of an answer throws", r.message == "thrown: no memory");
    ui::LocalRequest none;
    none.port = ui::free_port();
    check("no program on the port", none.port > 0 && ui::ask_local(none).message.find("no program") == 0);
}

// ----------------------------------------------------------------------------------- (12) texts for the language model
static void case_reading() {
    std::printf("texts for the language model\n");
    typedef ui::DeckValue V;
    const std::string deck =
        "! A rotor\n@PARAMETERS {\n    @SPAN {540}  ! [mm] USER: Distance of the bearings\n    @KB {2e7}  ! [N/m] "
        "ASSUMED: "
        "Stiffness; typical\n    @N {61}  ! [-] SETTING: Number\n    @M {SPAN * 2}  ! computed\n    @X {3}\n}\n";
    std::vector<V> v = ui::deck_values(deck);
    check("values of a deck with their marks", v.size() == 5 && v[0].kind == V::USER && v[0].unit == "mm" &&
              v[0].label == "Distance of the bearings" && v[0].line == 3 && v[1].kind == V::ASSUMED &&
              v[1].label == "Stiffness" && v[1].reason == "typical" && v[2].kind == V::SETTING && !v[3].plain &&
              v[4].kind == V::NONE && v[4].plain);
    const std::string m = ui::check_marks(v, "the span is 0.54 m");
    check("a value without a mark is reported, a value in another unit is accepted",
          m.find("X") != std::string::npos && m.find("SPAN") == std::string::npos && m.find("KB") == std::string::npos);
    v.pop_back();
    check("a value that the user has not given is reported",
          ui::check_marks(v, "the span is 0.54 m").empty() &&
              ui::check_marks(v, "the span is 0.55 m").find("SPAN") != std::string::npos);
    const std::string data =
        "@PARAMETERS {\n    @D {1.5}  ! [in] USER: Diameter\n    @LENGTH {30}  ! [mm] ASSUMED: Length; a guess\n    @A "
        "{D * "
        "25.4 / 1000}\n    @B {7850 * A^2 / 4}\n}\n@X_DEFINITION { @X_NAME {S} { @STIFFNESS {2e7} @DAMPING {1e3} @MASS "
        "{12.5}  ! @WIDTH {77}\n    @X {0, A} @TILT_STIFFNESS {1e6} @RADIUS {A * 1e-3} @LOCATION {S, 45 * DEG} @LENGTH "
        "{31} "
        "} }\n";
    const std::string loose = ui::check_data(data, "1.5 in, 12.5 kg");
    check("data without a mark are reported: not those of the user, factors of units, angles and comments",
          loose.find("numbers: @B {7850 * A^2 / 4}, @STIFFNESS {2e7}, @DAMPING {1e3}, @TILT_STIFFNESS {1e6}, @LENGTH "
                     "{31}. ") != std::string::npos &&
              ui::check_data(deck, "").empty());
    ui::Places examples;
    ui::add_places(examples, "@STIFFNESS{ 2e7 }  @damping {1e3} @TILT_STIFFNESS {2e6}", "bearing");
    std::vector<std::string> taken;
    check("data that stand in an example that the model has read come back on their own",
          ui::check_data(data, "1.5 in, 12.5 kg", examples, &taken)
                      .find("numbers: @B {7850 * A^2 / 4}, @TILT_STIFFNESS {1e6}, @LENGTH {31}. ") !=
                  std::string::npos &&
              taken == std::vector<std::string>({"@STIFFNESS {2e7}", "@DAMPING {1e3}"}) &&
              examples[ui::place_of("STIFFNESS", "2e7")] == "bearing");
    // values that are computed: with a mark they are shown, and numerical settings need none
    std::vector<ui::DeckValue> computed = ui::deck_values(
        "@PARAMETERS {\n @L {900} ! [mm] USER: Length\n @X_2 {L - 50} ! [mm] USER: Position\n @EL {L / 40}\n"
        " @D_I {0.7 * L / 18} ! [mm] ASSUMED: Bore; a guess\n @IN {0.0254}\n @N {Q + 1} ! [-] USER: wrong\n}\n");
    const std::string more = "@PARAMETERS {\n @L {900}\n @EL {L / 40}\n @D_I {L / 47} ! [mm] ASSUMED: Bore; a guess\n"
                             " @D_O {L / 23}\n @W {L / 29} ! Width\n}\n@A { @ELEMENT_LENGTH {EL} @OUTER_DIAMETER {D_O} "
                             "@WIDTH {2 * W} @ELEMENT_LENGTH {W} }\n";
    const std::string hidden = ui::check_data(more, "900 mm");
    check("computed values without a mark are reported if they are not numerical settings",
          hidden.find("numbers: @D_O {L / 23}, @W {L / 29}. ") != std::string::npos);
    check("halves and quarters in a formula are no data, other factors and lone numbers are",
          ui::check_data("@PARAMETERS {\n @J {0.5 * K}\n @R {0.75 * T}\n @C {0.35 * K}\n}\n@A { @INERTIA {J, K} "
                         "@RADIUS {R} @DAMPING {C} @MASS {0.5} }\n", "")
                  .find("numbers: @C {0.35 * K}, @MASS {0.5}. ") != std::string::npos);
    check("the constant of a unit needs no mark", ui::check_marks(computed, "900 mm, 50 mm").empty());
    std::vector<ui::DeckValue> gain(1);
    gain[0].name = "KP";
    gain[0].kind = ui::DeckValue::USER;
    gain[0].label = "gain";
    gain[0].unit = "kg/s per rad/s";
    const ui::EarlierValues first = {{"KP", "1.6e-3"}, {"KI", "4e-4"}};
    const auto user = [&](const char* value, const char* words, const ui::EarlierValues& earlier) {
        gain[0].value = value;
        return ui::check_marks(gain, words, earlier).empty();
    };
    check("a value that a message gives by its ratio to the earlier one is a value of the user",
          user("3.2e-3", "Double the gain", first) && user("3.2e-3", "\xEB\x91\x90 \xEB\xB0\xB0", first) &&
              user("3.2e-3", "\xEB\x91\x90\xEB\xB0\xB0\xEB\xA1\x9C", first) && user("3.2e-3", "2x the gain", first) &&
              user("2 * 1.6e-3", "twice the gain", first) && user("0.0008", "half the gain", first) &&
              user("0.0008", "\xEC\xA0\x88\xEB\xB0\x98", first) && user("0.00192", "a gain 20 % higher", first) &&
              user("0.00128", "20 % less gain", first) && user("0.00128", "80 % of the gain", first) &&
              user("0.004", "a gain 2.5 times as high", first) && user("0.0048", "three times the gain", first));
    check("and any other value is not",
          !user("3.2e-3", "Double the gain", ui::EarlierValues()) && !user("3.3e-3", "Double the gain", first) &&
              !user("3.2e-3", "a higher gain", first) && !user("0.0048", "Double the gain", first) &&
              !user("1.6e-3", "Double the gain", first) && !user("-3.2e-3", "Double the gain", first) &&
              !user("0.00208", "a gain 20 % higher", first));
    const auto reported = [](const std::string& blocks, const std::string& words) {  // the data that are reported
        const std::string s = ui::check_data("@PARAMETERS {\n @M {3} ! [kg] USER: m\n}\n" + blocks + "\n", words);
        const size_t a = s.find("numbers: ");
        return a == std::string::npos ? s : s.substr(a + 9, s.find(". The page") - a - 9);
    };
    check("small whole numbers, sizes of bodies and beams, and values of a study are data too",
          reported("@A { @MASS {8} @WIDTH {0.2} @INERTIA {1, 2, 2} @MASS_PER_LENGTH {4.2} @SPIN {0, 105} }", "") ==
                  "@MASS {8}, @WIDTH {0.2}, @INERTIA {1, 2, 2}, @MASS_PER_LENGTH {4.2}, @SPIN {0, 105}" &&
              reported("@A { @MASS {8} @NUMBER_OF_ELEMENTS {8} @FORCE {0, 0, -M} }", "eight kilograms").empty() &&
              reported("@A { @MASS {8} }", "여덟 kg").empty() && reported("@A { @MASS {8} }", "nine kg") == "@MASS {8}");
    check("files that a deck names: those of the library, those of the user, others",
          ui::check_files("@INCLUDE {models/p400_shafts.rdk}\n@A { @ENGINE_FILE {t700.eng} }", "").empty() &&
              ui::check_files("@INCLUDE {D:/rig/part.rdk}", "Take D:\\rig\\part.rdk").empty() &&
              ui::check_files("@INCLUDE {D:/rig/part.rdk}", "", "@INCLUDE {D:/rig/part.rdk}").empty() &&
              ui::check_files("@INCLUDE {D:/rig/part.rdk}", "Take the part").find("D:/rig/part.rdk") !=
                  std::string::npos &&
              !ui::check_files("@INCLUDE {../../secret.txt}", "").empty() &&
              !ui::check_files("@INCLUDE {/etc/passwd}", "").empty());
    ui::compute_values(computed);
    check("computed values with a mark get their number",
          computed[1].plain && computed[1].value == "850" && !computed[2].plain && computed[2].value == "L / 40" &&
              computed[3].value == "35" && computed[5].value == "Q + 1");
    std::vector<ui::DeckValue> derived = ui::deck_values(
        "@PARAMETERS {\n @M {30} ! [kg] USER: Mass\n @J {0.34} ! [kg m2] USER: Inertia\n"
        " @R {sqrt(2 * J / M)} ! [m] Rim of a uniform disk; fits the inertia\n"
        " @W {900 * RPM} ! COMPUTED: Speed [rad/s]\n"
        " @V {W * R} ! COMPUTED: Speed of the rim [m/s]\n @T {2 * M}\n}\n");
    ui::compute_values(derived);
    check("without a mark, but with a comment, they get a kind of their own and their expression as the reason",
          derived[2].kind == ui::DeckValue::COMPUTED && derived[2].value == "0.150555" && derived[2].unit == "m" &&
              derived[2].label == "Rim of a uniform disk" &&
              derived[2].reason == "sqrt(2 * J / M); fits the inertia" && derived[4].label == "Speed of the rim" &&
              derived[4].unit == "m/s" && derived[4].reason == "W * R" && derived[5].kind == ui::DeckValue::NONE &&
              derived[0].kind == ui::DeckValue::USER && derived[0].reason.empty());
    // kinds of the values: N in place of N/m
    const auto kinds = [](const std::string& parameters, const std::string& blocks) {
        return ui::check_dimensions("@PARAMETERS {\n" + parameters + "\n}\n" + blocks + "\n");
    };
    const std::string bearing = "@K_R {60} ! [N/um] USER: k\n@K_C {1.5e6} ! [N] USER: k\n@K_T {80} ! [kN m/rad] "
                                "USER: k",
                      coupled = kinds(bearing, "@LINK_DEFINITION {\n@LINK_NAME {B} { @POINT_A {R, 0}\n"
                                               "@STIFFNESS {K_R * 1e6, K_C, -K_C, K_R * 1e6} } }");
    check("a coefficient in N in place of a stiffness is reported with its line, its unit and the right keyword",
          coupled.find("line 8: @STIFFNESS {K_R * 1e6, K_C, -K_C, K_R * 1e6} needs N/m, but K_C has the unit N (a "
                       "coefficient between displacement and slope: it stands in @STIFFNESS_MATRIX)\n") !=
              std::string::npos);
    check("a torque from a power and a speed, a power as a torque",
          kinds("@P {30} ! [kW] USER: P\n@N {6000} ! [rpm] USER: N",
                "@ROTARY_LOAD_DEFINITION { @ROTARY_LOAD_NAME {A} { @TORQUE {P * 1000 / (N * RPM)} } }")
                  .empty() &&
              kinds("@P {30} ! [kW] USER: P",
                    "@ROTARY_LOAD_DEFINITION { @ROTARY_LOAD_NAME {A} { @TORQUE {P * 1000} } }")
                      .find("@TORQUE {P * 1000} needs N m, but P * 1000 has the unit W") !=
                  std::string::npos);
    check("values of the right kind: speeds, a mass from a density, tilt stiffness, one number for all stiffnesses",
          kinds("@N_MAX {15000} ! [rpm] USER: N\n@D {200} ! [mm] USER: d\n@W {30} ! [mm] USER: w\n@E {20} ! [um] "
                "ASSUMED: e, G 6.3\n@M {7850 * PI / 4 * (D / 1000)^2 * W / 1000}\n@H {1e10} ! [N/m] SETTING: h\n" +
                    bearing,
                "@UNBALANCE_DEFINITION { @UNBALANCE_NAME {U} { @UNBALANCE {M * E * 1e-6} } }\n"
                "@LINK_DEFINITION { @LINK_NAME {B} { @TILT_STIFFNESS {K_T * 1000} @STIFFNESS {K_R * 1e6} } }\n"
                "@SPRING_DEFINITION { @SPRING_NAME {S} { @STIFFNESS {H, H, H, H, H, 0} } }\n"
                "@NODE_DEFINITION { @NODE_NAME {A} { @POSITION {0.3, 0.25 / cos(20 * DEG), 0} } }\n"
                "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {C} { @SPEED_RANGE {100 * RPM, N_MAX * RPM, 477} } }")
              .empty());
    const std::string weight = "@W {25} ! [kgf] USER: weight\n@K {5000} ! [kgf/mm] USER: k\n",
                      massive = "@DISK_DEFINITION { @DISK_NAME {D} { @MASS {M} } }\n",
                      heavy = kinds(weight + "@M {W * 9.80665} ! [kg] mass", massive);
    check("a weight in kgf that is multiplied by 9.80665 is no mass",
          heavy.find("line 4: @M {W * 9.80665} has the mark [kg], but the unit of the formula is N\n") !=
                  std::string::npos &&
              heavy.find("A weight of 25 kgf is a mass of 25 kg;") != std::string::npos &&
              kinds(weight, "@DISK_DEFINITION { @DISK_NAME {D} { @MASS {W * 9.81} } }").find("needs kg, but") !=
                  std::string::npos);
    check("a weight in kgf as a mass, forces and stiffnesses from kgf, a weight from a mass",
          kinds(weight + "@M {W} ! [kg] mass\n@Q {W / (PI / 4 * 0.3^2 * 0.05)} ! [kg/m3] density", massive).empty() &&
              kinds(weight, "@DISK_DEFINITION { @DISK_NAME {D} { @MASS {W} } }").empty() &&
              kinds(weight + "@M {W / 9.80665 * 9.80665} ! [kg] mass", massive).empty() &&
              kinds(weight + "@A {K * 9.80665 / 1e-3} ! [N/m] k\n@B {K * 9.80665e3} ! [N/m] k\n@C {K * 9807} ! [N/m] k"
                             "\n@F {W * 9.80665} ! [N] force\n@M_2 {3} ! [kg] USER: m\n@G {M_2 * 9.81 / 2} ! [N] load",
                    "@LINK_DEFINITION { @LINK_NAME {B} { @STIFFNESS {A, 0, 0, B} } }\n"
                    "@NODE_LOAD_DEFINITION { @NODE_LOAD_NAME {L} { @FORCE {0, F, -G} } }")
                  .empty());
    check("a parameter whose formula has another unit than its mark",
          kinds("@EI {3e5} ! [N m2] USER: EI\n@M {6} ! [kg/m] USER: m\n@EA {1000 * EI / M^2} ! [N] ASSUMED: EA", "")
                      .find("@EA {1000 * EI / M^2} has the mark [N], but the unit of the formula is kg^-1 m^5 s^-2") !=
                  std::string::npos &&
              kinds("@EI {3e5} ! [N m2] USER: EI\n@L {5} ! [m] USER: L\n@EA {1e4 * EI / L^2} ! [N] ASSUMED: EA", "")
                  .empty());
    // units: each line of blocks with the parameters above it, "" if nothing is wrong
    const auto units = [](const std::string& parameters, const std::string& blocks) {
        return ui::check_units("@PARAMETERS {\n" + parameters + "\n}\n" + blocks + "\n");
    };
    const std::string rpm = "@N_1 {1000} ! [rpm] USER: Speed\n@N_2 {6000} ! [rpm] USER: Speed",
                      in = "@D {1.5} ! [in] USER: d",
                      mm = "@L {900} ! [mm] USER: Length\n@A {L - 100} ! at 100 mm from the end\n@B {A / 1000}";
    const std::string wrong = units(rpm, "@SPEED {N_1, N_2}");
    check("speeds in rpm without a conversion are reported with their line and the conversion",
          wrong.find("line 5: @SPEED {N_1, N_2}: N_1 [rpm], N_2 [rpm]\n") != std::string::npos &&
              wrong.find("N_1 * RPM") != std::string::npos);
    const std::string bent =
        units("@L {2.5} ! [m] USER: L\n@ANG {45} ! [deg] USER: a\n@X_2 {L * sin(ANG)}\n@X_3 {2 * X_2}",
              "@POSITION {X_2, 0, X_3}");
    check("a computed value names the parameter in the other unit and its conversion",
          bent.find("X_2 [computed from ANG in deg], X_3 [computed from ANG in deg]\n") != std::string::npos &&
              bent.find("where it is used: ANG * DEG.") != std::string::npos);
    check("speeds with their conversion", units(rpm,
                                                "@SPEED {N_1 * RPM, N_2 * PI / 30} @SPEED_RANGE {0, 1.2 * N_2 * RPM, "
                                                "61} @TIME_STEP {60 / N_2 / 60} "
                                                "@REFERENCE_SPEED {2 * PI * N_1 / 60}")
                                              .empty());
    const auto given = [](const std::string& value, const std::string& unit, const std::string& words) {
        std::string deck = "@PARAMETERS {\n    @X_1 {" + value + "} ! [" + unit + "] USER: x\n}\n";
        return ui::check_given_units(ui::deck_values(deck), words, deck) + deck;
    };
    const auto same = [&](const char* value, const char* unit, const char* words) {
        return given(value, unit, words).find("the user gives") == std::string::npos;
    };
    check("units of the message: the same, another decimal unit, signs, words behind a unit, and no unit",
          same("40", "mm", "a shaft of 40 mm diameter") && same("0.04", "m", "a shaft of 40 mm diameter") &&
              same("2000", "N s/m", "감쇠 2000 N\xC2\xB7s/m인 베어링") &&
              same("0.12", "kg m2", "극관성 0.12 kg\xC2\xB7m\xC2\xB2, 지름관성") &&
              same("20", "um", "편심 20 \xC2\xB5m") && same("-1.5e6", "N", "오른쪽은 -1.5e6 N이야") &&
              same("6000", "rev/min", "up to 6000 rpm") && same("10", "N", "a load of 10 N in the middle") &&
              same("1.5", "in", "a shaft of 1.5 in diameter") && same("300", "N m", "300 N m presses the pinion") &&
              same("40", "m", "diameter 40, length 900 mm") && same("3.8", "-", "a load factor of 3.8 g") &&
              same("5", "deg", "5\xC2\xB0 pitch") && same("40", "K", "40 \xC2\xB0""C") &&
              same("250", "lbf/in", "a spring of 250 lb/in") && same("50", "kgf", "a load of 50 kg") &&
              same("8e4", "N m/rad", "8e4 N m/rad가") && same("2 * 40", "m", "40 mm"));
    check("units of the message: digits of other numbers, units with parentheses, rates in words, and weights",
          same("500", "mm", "50 mm from each end of a shaft of 1000 mm, the disk in the middle") &&
              same("40", "W/(m K)", "열전도율 40 W/(m K)") && same("20", "W/(m^2 K)", "20 W/(m2\xC2\xB7K), 80") &&
              same("42", "W/(m K)", "열전도율 42 W/mK, 비열") && same("480", "J/(kg K)", "비열 480 J/kgK이고") &&
              same("15", "W/(m2 K)", "맨 아래에서 15 W/m2K야") && !same("40", "W/(m2 K)", "열전도율 40 W/m K, 비열") &&
              same("400", "rpm/s", "초당 400 rpm씩 가속") && same("400", "rpm/s", "by 400 rpm every second") &&
              same("400", "rpm/s", "at 400 rpm per second") && same("25", "kg", "무게 25 kgf인 원판") &&
              !same("40", "W/(m2 K)", "열전도율 40 W/(m K)") && !same("400", "rpm/s", "at 400 rpm the disk"));
    check("units of the message: another scale, another kind, rpm and Hz",
          !same("40", "m", "a shaft of 40 mm diameter") &&
              !same("1.5e6", "N/m", "연성 강성 1.5e6 N이야") && !same("6000", "rad/s", "up to 6000 rpm") &&
              !same("50", "rpm", "an excitation of 50 Hz") && !same("4500", "ft", "고도 4500 m에서") &&
              given("1.5e6", "N/m", "연성 강성 1.5e6 N이야").find("the user gives 1.5e6 N\n") != std::string::npos &&
              given("1.5e6", "N/m", "연성 강성 1.5e6 N이야").find("@X_1 {1.5e6} ! [N] USER") != std::string::npos);
    check("flight speeds in knots and km/h, and forces in kgf",
          units("@V {120} ! [knots] USER: speed", "@FRAME_VELOCITY {V, 0, 0}").find("V * 0.514444") !=
                  std::string::npos &&
              units("@V {120} ! [knots] USER: speed", "@FRAME_VELOCITY {V * 0.514444, 0, 0}").empty() &&
              units("@V {200} ! [km/h] USER: speed", "@FRAME_VELOCITY {V, 0, 0}").find("V * (1 / 3.6)") !=
                  std::string::npos &&
              units("@V {200} ! [km/h] USER: speed", "@FRAME_VELOCITY {V / 3.6, 0, 0}").empty() &&
              units("@V {200} ! [km/h] USER: speed", "@FRAME_VELOCITY {V * (1 / 3.6), 0, 0}").empty() &&
              units("@V {200} ! [km/h] USER: speed", "@FRAME_VELOCITY {V * 1000 / 3600, 0, 0}").empty() &&
              units("@W {25} ! [kgf] USER: weight", "@MASS {W}").empty() &&
              !units("@F {50} ! [kgf] USER: load", "@FORCE {0, 0, -F}").empty() &&
              units("@F {50} ! [kgf] USER: load", "@FORCE {0, 0, -F * 9.80665}").empty());
    check("angles of gears, load factors in g and fuel flows",
          !units("@B {15} ! [deg] USER: helix", "@BASE_HELIX_ANGLE {B}").empty() &&
              units("@B {15} ! [deg] USER: helix", "@BASE_HELIX_ANGLE {B * DEG}").empty() &&
              units("@N_Z {3.8} ! [g] USER: load factor", "@GRAVITY {0, 0, -9.81 * N_Z}").empty() &&
              !units("@F {30} ! [kg/h] USER: fuel", "@FUEL_FLOWS {F}").empty() &&
              units("@F {30} ! [kg/h] USER: fuel", "@FUEL_FLOWS {F / 3600}").empty());
    check("lengths in mm: used as they are, in a difference, computed before, and converted",
          !units(mm, "@X {0, L}").empty() && !units(mm, "@POINT_A {R, L - 50}").empty() &&
              !units(mm, "@X {A, 1}").empty() && !units(mm, "@X {0, L / 1000 - A}").empty() &&
              !units(mm, "@RADIUS {L / 2}").empty() &&
              units(mm,
                    "@X {0, L / 1000} @POINT_A {R, (L - 50) / 1000} @LOCATION {L, A * 1e-3} @WIDTH {B} @RADIUS {L / "
                    "2000} "
                    "@X {B, L * 0.5e-3} @ELEMENT_LENGTH {L / 1000 / 100} @DISK_NAME {L}")
                  .empty());
    const std::string disk =
        "@M {30} ! [kg] USER: m\n@E {20} ! [\xC2\xB5m] USER: e\n@D {250} ! [mm] USER: d\n@W {30} ! [mm] "
        "USER: w\n@R {7850} ! [kg/m\xC2\xB3] ASSUMED: r; steel\n@V {R * PI / 4 * D^2 * W * 1e-9}";
    check("products need the power of ten of all their units",
          !units(disk, "@UNBALANCE {M * E}").empty() && !units(disk, "@MASS {R * PI / 4 * D^2 * W * 1e-6}").empty() &&
              units(disk, "@UNBALANCE {V * E * 1e-6} @MASS {V} @MASS {R * PI / 4 * D^2 * W / 1e9}").empty());
    const std::string torsion =
        "@G {80} ! [GPa] USER: G\n@D {60} ! [mm] USER: d\n@L {500} ! [mm] USER: l\n@F {2000} ! [Hz] "
        "SETTING: f\n@K {30} ! [N/mm] USER: k\n@P {90} ! [deg] USER: p\n@T {400} ! [N m/deg] USER: t";
    check("moduli, frequencies, stiffnesses and angles",
          !units(torsion, "@STIFFNESS {0, 0, 0, G * PI * (D / 1000)^4 / 32 / (L / 1000)}").empty() &&
              !units(torsion, "@FREQUENCY_RANGE {0, F}").empty() && !units(torsion, "@STIFFNESS {K}").empty() &&
              !units(torsion, "@PHASE {P}").empty() && !units(torsion, "@STIFFNESS {T}").empty() &&
              units(torsion,
                    "@STIFFNESS {0, 0, 0, G * 1e9 * PI * (D / 1000)^4 / 32 / (L / 1000)} @FREQUENCY_RANGE {0, 2 * PI * "
                    "F} @STIFFNESS {G * PI * D^4 / 32 / L} @STIFFNESS {K * 1000} @PHASE {P * DEG} @STIFFNESS {T / DEG} "
                    "@X {L / 1000 * cos(P * DEG)} @TIME_STEP {1 / F / 20}")
                  .empty() &&
              !units(torsion, "@X {L / 1000 * cos(P)}").empty());
    check(
        "inches, also with a factor of their own, and marks that say nothing",
        !units(in, "@OUTER_DIAMETER {D}").empty() && !units(in, "@RADIUS {D / 2}").empty() &&
            units(in + "\n@INCH {0.0254} ! [m/in] SETTING: inch", "@OUTER_DIAMETER {D * INCH} @WIDTH {D * 25.4 / 1000}")
                .empty() &&
            units("@D {1.5} ! USER: d\n@E {3} ! [furlong] USER: e\n@Q {4} ! [-] USER: q\n@S {1000 * RPM} ! [rpm] USER: "
                  "s",
                  "@WIDTH {D} @LENGTH {E} @X {Q, 1} @SPEED {S}")
                .empty());
    const std::string drive = "@P {30} ! [kW] USER: P\n@Z {2} ! [%] USER: damping\n@T_1 {5} ! [N m] USER: t\n" + rpm;
    check("factors of a torque from a power and a speed, percentages, and speeds of other shafts",
          units(drive, "@MOMENT {9550 * P / N_1, 0, 0} @TORQUE {9.549 * P * 1000 / N_1}").empty() &&
              !units(drive, "@MOMENT {9550 * P * 1000 / N_1, 0, 0}").empty() &&
              !units(drive, "@TORQUE {9.549 * P / N_1}").empty() &&
              units(drive, "@TORQUE {P * 1000 / (N_1 * RPM)}").empty() &&
              !units(drive, "@DAMPING {2 * Z * sqrt(4000 * 3)}").empty() &&
              units(drive, "@DAMPING {2 * Z / 100 * sqrt(4000 * 3)}").empty() &&
              !units(drive, "@SPIN {0, N_2}").empty() && units(drive, "@SPIN {0, N_2 * RPM}").empty());
    const auto unknown_units = [](const std::string& unit) {
        return ui::check_marked_units(ui::deck_values("@PARAMETERS {\n@A {3} ! " + unit + " USER: a\n}\n"));
    };
    check("units of the marks: common ones are known, others and marks without a unit are named",
          unknown_units("[thou]").empty() && unknown_units("[kNmm]").empty() && unknown_units("[%]").empty() &&
              unknown_units("[W/(m^2 K)]").empty() && unknown_units("[-]").empty() &&
              unknown_units("[furlong]").find("[furlong]") != std::string::npos && !unknown_units("").empty());
    const std::string with = ui::with_information(deck, "Rotor \"A\"");
    const std::vector<deck::Block> blocks = deck::parse_text(with, "a.rdk");
    check("information block from the title and the marks", with.find("@THREADS {8}") != std::string::npos &&
              with.compare(0, 9, "! A rotor") == 0 && ui::with_information(with, "B") == with && blocks.size() == 2);

    const auto numbers = [](const std::string& s) {
        std::string o;
        char b[40];
        for (const ui::TextNumber& n : ui::numbers_of(s)) {
            std::snprintf(b, sizeof b, "%.10g ", n.value);
            o += b;
        }
        return o;
    };
    check("numbers as people write them",
          numbers("10,000 rpm, 2e6, 2\xC3\x97"
                  "10^6, 1.5 x 10\xE2\x81\xB6, x2, 0.3 and 5.") == "10000 2000000 2000000 1500000 0.3 5 ");
    check("groups of digits with a space that does not break the line between them",
          numbers("16\xC2\xA0" "500 rpm, 89\xE2\x80\xAF" "509.5, 1\xE2\x80\x89" "234\xE2\x80\x89" "567, 5 000") ==
              "16500 89509.5 1234567 5 0 ");
    const std::string spaced = "@N {16500} @L {1.25} @M {2 * 300}";
    check("groups of digits with common spaces, where the deck has the whole number",
          ui::join_digits("up to 16 500 rpm, 1 250 mm, 2 300 N, item 7 16 500 300 mm", spaced) ==
                  "up to 16500 rpm, 1250 mm, 2 300 N, item 7 16500 300 mm" &&
              ui::unused_numbers(ui::join_digits("16 500 rpm and 1 250 mm", spaced), spaced).empty() &&
              ui::unused_numbers(ui::join_digits("17 500 rpm", spaced), spaced) ==
                  std::vector<std::string>{"17", "500"});
    check("numbers of a request that a deck leaves out",
          ui::unused_numbers("540 mm, 2e7 N/m, 75 kg", deck) == std::vector<std::string>{"75"});
    check("a ratio of a changed value is not left out",
          ui::unused_numbers("540 mm, a stiffness 1.5 times as high, 35 % more damping", deck, {1.5, 1.35}).empty() &&
              ui::unused_numbers("540 mm, a stiffness 1.5 times as high", deck, {2.0}) ==
                  std::vector<std::string>{"1.5"});
    check("an assumed value does not stand for a number of the user",
          ui::unused_numbers("300 mm, 250 mm", "@V {0.3} ! [-] ASSUMED: ratio; steel\n@L {250} ! [mm] USER: L\n") ==
                  std::vector<std::string>{"300"} &&
              ui::unused_numbers("300 mm", "@L {0.3} ! [m] USER: L\n").empty());
    const std::vector<std::string> u =
        ui::unknown_numbers("2,325 rpm, 38.7 Hz, 176 um, 99.9 N", "2324.6 rpm; 175.98 um");
    check("numbers of an answer that no source has", u.size() == 1 && u[0] == "99.9");
    const std::string apart = "2009.55 | 2565.21 | 11.1 | 12.2 | 13.3 | 14.4 | 15.5 | 16.6 | 17.7 | 18.8";
    check("a computed number counts only near its numbers: in their line, in their column, or next to them",
          ui::unknown_numbers("2009.6 N and 2565.2 N, together 4574.8 N", apart).empty() &&
              ui::unknown_numbers("| A | 2009.6 |\n| B | 2565.2 |\n| Sum | 4574.8 |", apart).empty() &&
              ui::unknown_numbers("2009.6 N\n\n11.1, 12.2, 13.3\n14.4, 15.5, 16.6, 17.7, 18.8\n\n4574.8 N\n\n"
                                  "11.1, 12.2, 13.3, 14.4\n2565.2 N", apart) == std::vector<std::string>{"4574.8"});
    check("numbers of a text of the manual count only as they are written",
          ui::unknown_numbers("0.35 m and 210 GPa", "1", true, "0.35 | 210e9").size() == 1 &&
              ui::unknown_numbers("0.35 m and 0.70 m", "1", true, "0.35") == std::vector<std::string>{"0.70"});
    const auto given_text = [](const std::string& s) {
        std::string o;
        char b[40];
        for (const ui::TextNumber& x : ui::given_numbers(s)) {
            std::snprintf(b, sizeof b, "%.10g ", x.value);
            o += b;
        }
        return " " + o;
    };
    const std::string forms = given_text("Welle D40, G2.5, 1 1/2 in, 2\xC2\xBD in, 60x20 mm, 37,5 mm, 1.234,5 kg");
    check("numbers of a request in other notations: behind letters, fractions, products, decimal commas",
          forms.find(" 40 ") != std::string::npos && forms.find(" 1.5 ") != std::string::npos &&
              forms.find(" 2.5 ") != std::string::npos && forms.find(" 60 20 ") != std::string::npos &&
              forms.find(" 37.5 ") != std::string::npos && forms.find(" 1234.5 ") != std::string::npos);
    const std::string si = "4314.85 | 0.000497006 | 288.15 | 0.0555556 | 1.0472";
    check("numbers in units that the answer names",
          ui::unknown_numbers("| Speed [rpm] | Fuel (kg/h) |\n| 41,204 | 200.0 |\nSag 0.01957 in, 15.0 \xC2\xB0"
                              "C, angle 60.00\xC2\xB0", si).empty() &&
              ui::unknown_numbers("The speed is 41,204 in the end.", si) == std::vector<std::string>{"41,204"});
    check("groups of digits with common spaces in an answer",
          ui::unknown_numbers("The spool turns at 4314.9 rad/s (\xE2\x89\x88 41 204 rpm).", si).empty() &&
              ui::unknown_numbers("41 205.5 rpm", si) == std::vector<std::string>({"41", "205.5"}));
    const auto off = [](const std::string& answer) { return ui::wrong_conversions(answer); };
    check("a wrong conversion in an answer: another unit, a power of ten, a value behind an equals sign",
          off("Fuel flow 0.009004 kg/s (32.4 g/s)") == std::vector<std::string>{"0.009004 kg/s (32.4 g/s)"} &&
              off("**77,784 rpm** (81,455 rad/s... in the end)").size() == 1 &&
              off("0.5 mm = 50 \xC2\xB5m").size() == 1 &&
              off("| Force | 35.2 kN (35.2 N) |\n| Speed | 3,391 rpm (565.2 Hz) |").size() == 2);
    check("right and rounded conversions and other quantities are not reported",
          off("0.009004 kg/s (32.4 kg/h), 77,784 rpm (8,145.5 rad/s), 1 kN (225 lbf)").empty() &&
              off("5\xC2\xB0 (0.087 rad), 20 \xC2\xB0" "C (293 K)").empty() &&
              off("0.5 mm = 500 \xC2\xB5m, 1.2\xC3\x97" "10\xE2\x81\xBB\xC2\xB3 m (1.2 mm)").empty() &&
              off("50 m/s (\xEC\x95\xBD 100 kt), 256 Hz \xE2\x89\x88 15000 rpm, 30 N (35 N)").empty() &&
              off("7248.5 rpm (3624.2 Hz \xC3\x97 60 / 30), 120 rpm (40 Hz mesh frequency)").empty() &&
              off("40 mm (length 0.5 m), 40 mm \xEC\xB6\x95 (0.5 m), 9.81 m/s\xC2\xB2 (1 g)").empty() &&
              off("10 mm (0.4\xE2\x80\x93" "0.8 in), 83 238 rpm (8716.6 rad/s)").empty());
    const auto scale_of = [](const char* column, double scale, const char* unit) {
        deck::ResultInfo r;
        r.column = column;
        r.scale = scale;
        r.unit = unit;
        return ui::wrong_scale(r);
    };
    check("a result whose factor does not fit its unit: none, that of another unit, its inverse",
          scale_of("speed_1", 1.0, "rpm") ==
                  "the column speed_1 is in rad/s: @SCALE {1 / RPM} gives it in rpm, not {1}" &&
              scale_of("D:DISK.major", 1e3, "um") ==
                  "the column D:DISK.major is in m: @SCALE {1e6} gives it in um, not {1000}" &&
              scale_of("RUB.F1", -1e3, "kN").find("@SCALE {-1e-3} gives it in kN, not {-1000}") != std::string::npos &&
              scale_of("HUB.r1", PI / 180.0, "\xC2\xB0").find("is in rad: @SCALE {1 / DEG} gives it in \xC2\xB0, not "
                                                             "{0.0174533}") != std::string::npos &&
              scale_of("frequency_hz", 1.0, "rpm").find("is in Hz: @SCALE {60} gives it in rpm") != std::string::npos &&
              scale_of("fuel_flow", 1.0, "kg/h").find("@SCALE {3600} gives it in kg/h, not {1}") != std::string::npos);
    check("right factors, a gear ratio, a load, other quantities and unknown units are not reported",
          scale_of("speed_1", 30.0 / PI, "rpm").empty() && scale_of("speed_1", 9.55, "rev/min").empty() &&
              scale_of("speed_1", 30.0 / PI / 26.2287, "rpm").empty() && scale_of("D:DISK.major", 5e7, "um").empty() &&
              scale_of("frequency_hz", 60.0 / 23.0, "rpm").empty() && scale_of("frequency_hz", 1.0, "1/s").empty() &&
              scale_of("torque_2", 314.159, "kW").empty() && scale_of("speed_1", 1.0, "").empty() &&
              scale_of("speed_1", 1.0, "rad/s").empty() && scale_of("real", 1.0, "1/s").empty());

    const std::string force = "2009.55 | 2565.21 | 7047.69 | 20772.5 | 20785.5";
    check("numbers that the answer computes from its other numbers",
          ui::unknown_numbers("2009.6, 2565.2 and 7047.7 N give 7764.6 N; 20,772.5 and 20,785.5 rpm differ by 13.0 rpm "
                              "or 0.0626 %", force).empty() &&
              ui::unknown_numbers("The resultant is 7764.6 N.", force) == std::vector<std::string>{"7764.6"} &&
              ui::unknown_numbers("2009.6 N and 7764.6 N", force) == std::vector<std::string>{"7764.6"});
    check("percentages, if they are to be left out", ui::unknown_numbers("37 %, 38%, 39", "1").size() == 3 &&
                                                         ui::unknown_numbers("37 %, 38%, 39", "1", false) ==
                                                             std::vector<std::string>{"39"});

    const std::string ko = "\xEC\xB6\x95\xEC\x9D\x98 \xEC\x9C\x84\xED\x97\x98\xEC\x86\x8D\xEB\x8F\x84\xEB\xA5\xBC "
                           "\xEA\xB5\xAC\xED\x95\xB4\xEC\xA4\x98";  // Korean request
    check("language of an answer: that of the user, with Greek letters, units and names",
          ui::check_language("\xEC\x9C\x84\xED\x97\x98\xEC\x86\x8D\xEB\x8F\x84 2325 rpm, \xCF\x89 = 243 rad/s, 176 "
                             "\xC2\xB5m, TPE331",
                             ko)
                  .empty() &&
              ui::check_language("The speed is 2325 rpm \xE2\x80\x93 176 \xC2\xB5m", "Compute the speed.").empty());
    check("language of an answer: Chinese and Vietnamese words in a Korean text, an English answer to a Korean request",
          ui::check_language("1x \xE5\x8A\xB1\xE7\xA3\x81\xEC\x84\xA0\xEA\xB3\xBC ch\xE1\xBB\x8Dn\xED\x95\x9C", ko)
                      .find("\xE5\x8A\xB1\xE7\xA3\x81\xEC\x84\xA0\xEA\xB3\xBC, ch\xE1\xBB\x8Dn\xED\x95\x9C") !=
                  std::string::npos &&
              !ui::check_language("\xEB\x8F\x8C\xEC\xB6\x9C\xEB\xA1\x9CMounted " + ko, ko).empty() &&
              ui::check_language(
                  "\xEB\x8F\x8C\xEC\xB6\x9C\xEB\xA1\x9CRPM, \xEB\x8F\x8C\xEC\xB6\x9C\xEB\xA1\x9Cmm " + ko, ko)
                  .empty() &&
              !ui::check_language("The speed is 2325 rpm.", ko).empty() &&
              !ui::check_language(ko, "Compute the speed.").empty());
    const std::string asked = "How much shaft power does the engine deliver at sea level, with the turbine at 2e4 rpm?";
    check("language of an answer: German to an English request, and the other way round",
          ui::check_language("Bei Meeresspiegel, Turbine mit 20 000/min:\n\n| Brennstoff | Leistung |\n|---|---|\n"
                             "| 120 kg/h | 232605 W |",
                             asked) == "is in German, and the user writes English" &&
              ui::check_language("At sea level the engine delivers 232605 W.", "Wie viel Leistung gibt das Triebwerk "
                                 "bei 2e4 1/min ab, und wie schnell ist der Gaserzeuger?") ==
                  "is in English, and the user writes German" &&
              ui::check_language("Kragarm mit Masse am freien Ende", asked).find("is in German") == 0);
    check("language of an answer: that of the last message, of a wish in words, and names in a text",
          ui::check_language("The speed is 2325 rpm.", ko + " Now in detail, please.", "Now in detail, please.")
                  .empty() &&
              ui::check_language("The speed is 2325 rpm.", ko + " Answer in English.").empty() &&
              ui::check_language(ko, "Compute the speed. And now \xEC\x9C\x84\xED\x97\x98\xEC\x86\x8D\xEB\x8F\x84?",
                                 "\xEC\x9C\x84\xED\x97\x98\xEC\x86\x8D\xEB\x8F\x84\xEB\x8A\x94?")
                  .empty() &&
              !ui::check_language("The speed is 2325 rpm.", ko + " T700", "T700").empty() &&
              ui::check_language("| 1 | 2325 |\n| 2 | 4650 |", ko).empty() &&
              ui::check_language("The rotor of Kov\xC3\xA1""cs runs at 2325 rpm.", "The rotor of Kov\xC3\xA1""cs?")
                  .empty());
    check("labels: English function words beside Korean words, not in parentheses or in an English label",
          ui::check_labels("\xEC\xB6\x95\xEC\x9D\x98 mass of the motor\n", ko) ==
                  "has words of another language: of, the" &&
              ui::check_labels("\xEC\xB6\x95\xEC\x9D\x98 \xEC\x9C\x84\xED\x97\x98 (speed of the shaft)\nT700\n", ko)
                  .empty() &&
              ui::check_labels("Mass of the motor\nLength of the shaft\n", asked).empty());
    check("a title: one word shows another language, English titles and those of a German request are right",
          ui::check_title("Starres Fluegel: Auftrieb und Induzierter Widerstand", asked) ==
                  "is in German, and the user writes English" &&
              ui::check_title("Kragtraeger mit Masse am Ende", asked).find("is in German") == 0 &&
              ui::check_title("Rigid wing: lift and induced drag", asked).empty() &&
              ui::check_title("T700: 200 kg/h, 20000 rpm", asked).empty() &&
              ui::check_title("Welle mit zwei Scheiben", "Wie hoch ist die kritische Drehzahl der Welle?").empty() &&
              ui::check_title(ko, ko).empty());
    check("language of an answer: names, symbols and tables are no other language",
          ui::check_language("| Fuel flow | Shaft power |\n|---|---|\n| 3e-5 | 232605 W |", asked).empty() &&
              ui::check_language("Laval rotor (de Laval), x, y and z: 2325 rpm", asked).empty() &&
              ui::check_language("Speed of the T700: 41204 rpm", "T700, 200 kg/h?").empty());

    const std::string text = ui::file_text(g_tests + "/../doc/INPUT.md");
    const ui::Manual manual(text);
    const std::string s = manual.section("@SHAFT_DEFINITION", 1, 9000);
    check("a section of the manual by its keyword, limited in length",
          s.find("@SEGMENT") != std::string::npos && s.size() < 9500 &&
              manual.section("shaft definition", 1, 400).size() < 900);
    check("search in the manual",
          manual.search("squeeze film clearance", 3000).find("@CLEARANCE") != std::string::npos &&
              manual.search("squeeze film clearance", 3000).size() < 3500);
    std::string table = "# Manual\n\n## Sensors\n\n| Type | Components |\n|---|---|\n";
    for (int i = 0; i < 40; ++i)
        table += "| `KIND_" + std::to_string(i) + "` | values of a sensor of this kind, in the axes of the model |\n";
    const std::string rows =
        ui::Manual(table + "| `MESH` | force of the gear mesh |\n\nText\n").search("gear mesh force", 6000);
    check("of a long table the search gives the head and first the rows with the words",
          rows.find("| Type | Components |\n|---|---|\n| `KIND_0` |") != std::string::npos &&
              rows.find("| `MESH` | force of the gear mesh |\n(some rows") != std::string::npos && rows.size() < 1700 &&
              manual.search("gear mesh force sensor", 6000).find("| `MESH` | gear mesh |") != std::string::npos);

    // the instructions: every keyword is one of the manual, and the decks in them can be built
    const std::string md = ui::asset("assistant.md");
    std::string unknown;
    for (size_t k = 0; (k = md.find('@', k)) != std::string::npos;) {
        size_t e = ++k;
        while (e < md.size() && (std::isupper(static_cast<unsigned char>(md[e])) || md[e] == '_' ||
                                 std::isdigit(static_cast<unsigned char>(md[e])))) ++e;
        const std::string name = md.substr(k, e - k);
        // parameters of the decks stand at the beginning of a line with four spaces and a number
        const size_t line = md.rfind('\n', k) + 1;
        const bool parameter =
            md.find('{', e) != std::string::npos && line + 5 == k && md.compare(line, 5, "    @") == 0 &&
            (std::isdigit(static_cast<unsigned char>(md[md.find('{', e) + 1])) || md[md.find('{', e) + 1] == 'R');
        if (!parameter && name.size() > 2 && text.find("@" + name) == std::string::npos) unknown += " " + name;
    }
    check("the instructions use only keywords of the manual" + unknown, unknown.empty());
    int decks = 0;
    for (size_t k = 0; (k = md.find("```rdk\n", k)) != std::string::npos; ++decks) {
        k += 7;
        const std::string t = md.substr(k, md.find("```", k) - k),
                          file = g_out + "/instructions_" + std::to_string(decks) + ".rdk";
        write(file, ui::with_information(t, "Test"));
        ui::Child c;
        c.start(g_program, {file, "--check", "-q"}, g_out + "/instructions.txt");
        const int code = c.exit_code();
        check("deck " + std::to_string(decks + 1) + " of the instructions: marks, model" +
                  (code == 0 ? "" : ui::file_text(g_out + "/instructions.txt")),
              code == 0 && ui::check_marks(ui::deck_values(t), t).empty() &&
                  ui::check_data(t, "", {{ui::place_of("MASS", "1"), ""}}).empty() &&  // of bodies that only turn
                  ui::check_units(t).empty() && ui::check_dimensions(t).empty() && ui::deck_values(t).size() >= 8);
    }
    check("the instructions have three decks", decks == 3);
    const Json tools = Json::parse(ui::asset("assistant_tools.json"));
    bool described = tools.array.size() == 8;
    for (const Json& x : tools.array)
        described = described && !x["function"]["name"].text().empty() &&
                    !x["function"]["description"].text().empty() &&
                    x["function"]["parameters"]["type"].text() == "object";
    check("descriptions of the tools", described);

    // devices on which a model can run
    ui::ModelFiles f;
    f.gigabytes = 20.0;
    const std::string list =
        "Available devices:\n  CUDA0: Card (12281 MiB, 11056 MiB free)\n  Vulkan0: Card (11994 MiB, "
        "11056 MiB free)\n  Vulkan1: Card (11994 MiB, 11056 MiB free)\n";
    const auto names = [&](const std::string& l, double free) {
        std::string o;
        for (const ui::ModelStart& x : ui::model_starts(l, free, f)) {
            o += "[" + x.device;
            for (const std::string& a : x.options) o += " " + a;
            o += "]";
        }
        return o;
    };
    check("order of the devices: CUDA, Vulkan, processor",
          names(list, 64.0) ==
                  "[CUDA --device CUDA0 --fit-target 2048 --moe-cache-fit][CUDA --device CUDA0 --fit-target "
                  "2048][Vulkan --device Vulkan0 --fit-target 2048 --load-mode none][ --device none]" &&
              names("Available devices:\n  (none)\n", 64.0) == "[ --device none]");
    f.options = {"--threads", "8"};
    check("options of the user, a computer with little memory",
          names("  Vulkan0: Card (8000 MiB, 7000 MiB free)\n", 8.0) ==
              "[Vulkan --device Vulkan0 --fit-target 2048 --load-mode mmap --threads 8][ --device none --threads 8]");
    f.options = {"--device", "none"};
    check("a device that the user has chosen", names(list, 64.0) == "[llm/options.txt --device none]");
}

// -------------------------------------------------------------------------------------------- (13) requests in words
// This program in the place of llama-server: <root>/llm/bin/llama-server.exe is a copy of it. The answers are the files
// <root>/llm/answer_<n>.txt; the requests are written to asked_<n>.json. The numbers begin behind that in offset.txt.
static int model_part(int argc, char** argv) {
    const std::string llm = fs::path(program_path()).parent_path().parent_path().generic_string();
    std::map<std::string, std::string> options;
    for (int i = 1; i + 1 < argc; ++i) options[argv[i]] = argv[i + 1];
    if (!std::strcmp(argv[1], "--list-devices")) {
        if (fs::exists(fs::path(llm + "/slow.txt"))) std::this_thread::sleep_for(std::chrono::seconds(5));
        std::printf("Available devices:\n%s", ui::file_text(llm + "/devices.txt").c_str());
        return 0;
    }
    if (options["--device"] == "CUDA0") {  // a card whose memory is too small
        std::fprintf(stderr, "error: failed to allocate the buffer\n");
        return 1;
    }
    const auto port_taken = [] {
        std::fprintf(stderr, "srv start: couldn't bind HTTP server socket, hostname: 127.0.0.1\n");
        return 1;
    };
    if (fs::remove(fs::path(llm + "/taken.txt"))) return port_taken();
    std::string all;
    for (int i = 1; i < argc; ++i) all += std::string(argv[i]) + "\n";
    write(llm + "/arguments.txt", all);
    std::atomic<int> count{0};
    const std::string counted = llm + "/count.txt";
    if (fs::exists(fs::path(counted))) {  // this program has ended in the middle of a request
        count = std::atoi(ui::file_text(counted).c_str());
        fs::remove(fs::path(counted));
    }
    const auto answer = [&](const ui::Request& q) {
        ui::Response r;
        if (q.path == "/health") return r;
        const auto key = q.headers.find("authorization");
        if (q.path != "/v1/chat/completions" || key == q.headers.end() ||
            key->second != "Bearer " + options["--api-key"]) {
            r.status = 403;
            return r;
        }
        if (!Json::parse(q.body)["stream"].b) {  // the instructions are read
            write(llm + "/first.json", q.body);
            r.body = "{}";
            return r;
        }
        const int n = ++count + (fs::exists(llm + "/offset.txt") ? std::stoi(ui::file_text(llm + "/offset.txt")) : 0);
        write(llm + "/asked_" + std::to_string(n) + ".json", q.body);
        const std::string text = ui::file_text(llm + "/answer_" + std::to_string(n) + ".txt");
        if (text == "wait") {
            std::this_thread::sleep_for(std::chrono::seconds(20));
        } else if (text == "end") {
            write(counted, std::to_string(count));
            std::_Exit(3);
        } else if (text.compare(0, 5, "error") == 0) {
            r.status = 400;
            r.body = "{\"error\":{\"code\":400,\"message\":" + ui::json_string(text.substr(6)) + "}}";
        } else {
            r.type = "text/event-stream";
            r.body = text;
        }
        return r;
    };
    std::unique_ptr<ui::HttpServer> server;
    try {
        server.reset(new ui::HttpServer(answer, std::atoi(options["--port"].c_str())));
    } catch (const std::exception&) {  // several of these tests run at the same time
        return port_taken();
    }
    const auto t0 = std::chrono::steady_clock::now();  // it is ended by the program that has started it
    server->serve([&] { return std::chrono::steady_clock::now() - t0 < std::chrono::minutes(3); });
    return 0;
}

// events of an answer; the arguments of a call are sent in two parts
static std::string answer_text(const std::string& thought, const std::string& content, const std::string& tool = "",
                               const std::string& arguments = "") {
    std::string o;
    const auto send = [&](const std::string& delta, const std::string& finish) {
        o += "data: {\"choices\":[{\"index\":0,\"finish_reason\":" + (finish.empty() ? "null" : "\"" + finish + "\"") +
             ",\"delta\":" + delta + "}]}\n\n";
    };
    o += "data: {\"choices\":[],\"prompt_progress\":{\"total\":100,\"cache\":0,\"processed\":50,\"time_ms\":1}}\n\n";
    if (!thought.empty()) send("{\"reasoning_content\":" + ui::json_string(thought) + "}", "");
    if (!content.empty()) send("{\"content\":" + ui::json_string(content) + "}", "");
    if (!tool.empty()) {
        const std::string half = arguments.substr(0, arguments.size() / 2),
                          rest = arguments.substr(arguments.size() / 2);
        send("{\"tool_calls\":[{\"index\":0,\"id\":\"c1\",\"type\":\"function\",\"function\":{\"name\":\"" + tool +
             "\",\"arguments\":" + ui::json_string(half) + "}}]}", "");
        send("{\"tool_calls\":[{\"index\":0,\"function\":{\"arguments\":" + ui::json_string(rest) + "}}]}", "");
    }
    send("{}", tool.empty() ? "stop" : "tool_calls");
    return o + "data: {\"choices\":[],\"usage\":{\"total_tokens\":1000},\"timings\":{\"prompt_n\":10,\"prompt_ms\":20,"
               "\"predicted_n\":30,\"predicted_ms\":40}}\n\ndata: [DONE]\n\n";
}

static void case_assistant() {
    std::printf("requests in words\n");
    const std::string root = fs::absolute(g_out).lexically_normal().generic_string() + "/words "
                                                                                       "\xED\x95\x9C\xEA\xB8\x80",
                      llm = root + "/llm";
    fs::remove_all(fs::path(root));  // results of an earlier run of this test
    for (const char* d : {"/llm/bin", "/llm/model", "/cpp/doc"}) fs::create_directories(fs::path(root + d));
#ifdef _WIN32
    const std::string server = llm + "/bin/llama-server.exe";
#else
    const std::string server = llm + "/bin/llama-server";
#endif
    ui::Folders f = ui::find_folders(fs::absolute(g_program).generic_string(), "");
    f.root = root;
    f.examples = fs::absolute(g_tests + "/../examples").lexically_normal().generic_string();
    f.decks = root + "/my_decks";
    f.runs = root + "/runs";
    f.library.insert(f.library.begin(), {f.examples, f.decks});
    const std::string program = fs::absolute(g_program).generic_string();
    {
        ui::App none(f, program);
        ui::Request q;
        q.method = "GET";
        q.path = "/api/list";
        const Json l = Json::parse(none.handle(q).body);
        q.method = "POST";
        q.path = "/api/talk";
        q.body = "{\"text\":\"x\"}";
        check("without a language model: no requests in words",
              l["assistant"].type == Json::BOOL && !l["assistant"].b && none.handle(q).status == 400);
    }
    fs::copy_file(fs::path(g_self), fs::path(server));
    fs::copy_file(fs::path(g_tests + "/../doc/INPUT.md"), fs::path(root + "/cpp/doc/INPUT.md"));
    write(llm + "/model/Test-1B-00001-of-00002.gguf", std::string(1000, 'x'));
    write(llm + "/model/Test-1B-00002-of-00002.gguf", std::string(1000, 'x'));
    write(llm + "/devices.txt", "  CUDA0: Card (8000 MiB, 7000 MiB free)\n  Vulkan0: Card (8000 MiB, 7000 MiB free)\n");
    write(llm + "/options.txt", "--threads 2  # of the test\n");

    {
        write(llm + "/slow.txt", "");
        const auto t0 = std::chrono::steady_clock::now();
        std::string state;
        {
            ui::App slow(f, program);
            ui::Request q;
            q.method = "POST";
            q.path = "/api/model";
            q.body = "{}";
            slow.handle(q);
            std::this_thread::sleep_for(std::chrono::milliseconds(300));
            q.method = "GET";
            state = Json::parse(slow.handle(q).body)["state"].text();
        }
        const double t = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        if (t >= 2.0) std::printf("  closed after %.1f s\n", t);
        check("devices that are listed slowly: the page is answered and can be closed", state == "loading" && t < 2.0);

        ui::App slow(f, program);
        const auto send = [&](const std::string& path, const std::string& body) {
            ui::Request q;
            q.method = "POST";
            q.path = path;
            q.body = body;
            return Json::parse(slow.handle(q).body);
        };
        send("/api/model", "{}");
        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        const std::string id = send("/api/talk", "{\"text\":\"A mass\"}")["id"].text();
        std::this_thread::sleep_for(std::chrono::milliseconds(200));
        send("/api/talk/stop", "{\"id\":\"" + id + "\"}");
        const auto t1 = std::chrono::steady_clock::now();
        const auto waited = [&] {
            return std::chrono::duration<double>(std::chrono::steady_clock::now() - t1).count();
        };
        while (slow.busy() && waited() < 20.0) std::this_thread::sleep_for(std::chrono::milliseconds(20));
        const double end = waited();
        if (end >= 1.0) std::printf("  ended after %.1f s\n", end);
        check("a request can be ended while the page still loads the model", end < 1.0);
        fs::remove(fs::path(llm + "/slow.txt"));
    }

    auto app = std::make_shared<ui::App>(f, program);
    const auto get = [&](const std::string& path, const std::map<std::string, std::string>& query = {}) {
        ui::Request q;
        q.method = "GET";
        q.path = path;
        q.query = query;
        return Json::parse(app->handle(q).body);
    };
    const auto post = [&](const std::string& path, const std::string& body) {
        ui::Request q;
        q.method = "POST";
        q.path = path;
        q.body = body;
        return Json::parse(app->handle(q).body);
    };
    const auto finished = [&](const std::string& id) {
        for (int k = 0; k < 600 && app->busy(); ++k) std::this_thread::sleep_for(std::chrono::milliseconds(50));
        return get("/api/talk", {{"id", id}, {"after", "0"}});
    };
    const auto events = [](const Json& t, const std::string& type) {
        std::vector<Json> o;
        for (const Json& e : t["events"].array)
            if (e["type"].text() == type) o.push_back(e);
        return o;
    };
    const auto last_message = [&](int n) {  // that the model has got with the n-th request
        const Json j = Json::parse(ui::file_text(llm + "/asked_" + std::to_string(n) + ".json"));
        return j["messages"].array.back()["content"].text();
    };
    int n = 0;
    const auto next = [&](const std::string& text) { write(llm + "/answer_" + std::to_string(++n) + ".txt", text); };

    // a deck with an error, a value that the user has not given, a run, rows of a result, an answer with wrong words
    const std::string md = ui::asset("assistant.md");
    const size_t first = md.find("```rdk\n") + 7;
    const std::string deck = md.substr(first, md.find("```", first) - first);
    const std::string request =
        "Shaft 40 mm x 900 mm, bearings at 50 mm and 850 mm (5e7 N/m, 2000 N s/m), disk 250 mm x 30 mm "
        "at 350 mm, eccentricity 20 um, up to 12,000 rpm: critical speeds?";
    const std::string wrong =
        replaced(replaced(deck, "@SEGMENT {", "@SEGMENTS {"), "@C_B     {2000}", "@C_B     {2001}");
    next(answer_text("a deck", "", "write_deck", "{\"name\":\"first rotor\",\"title\":\"First rotor\",\"text\":" +
                                                     ui::json_string(wrong) + "}"));
    next(answer_text("", "The \xE4\xB8\xB4\xE7\x95\x8C speed.", "change_deck",
                     "{\"changes\":[{\"old\":\"@SEGMENTS {\",\"new\":\"@SEGMENT {\"}]}"));
    next(answer_text("", "", "change_deck", "{\"changes\":[{\"old\":\"@C_B   {2001}\",\"new\":\"@C_B {2000}\"}]}"));
    next(answer_text("", "One more value.", "read_results",
                     "{\"file\":\"UNBALANCE\",\"at\":3000,\"columns\":[\"BEARING_1.major\"]}"));
    next(answer_text("", "The first speed is \xE4\xB8\xB4\xE7\x95\x8C."));
    next(answer_text("", "The first speed is 3209 rpm, 7 % higher."));
    next(answer_text("", "The first speed is **3210 rpm**, up to 12,000 rpm."));
    write(llm + "/taken.txt", "");  // at the first start with the second device
    const Json empty = post("/api/talk", "{\"text\":\"  \"}");
    const std::string id = post("/api/talk", "{\"text\":" + ui::json_string(request) + "}")["id"].text();
    const Json second = post("/api/talk", "{\"text\":\"y\"}");
    Json t = finished(id);
    check("a request without a text, and a second one during the work, are refused",
          !empty["error"].text().empty() && second["error"].text().find("still working") != std::string::npos);
    const Json model = get("/api/model");
    check("the next device computes if the start with the first one fails, also after a start with a port in use",
          model["state"].text() == "ready" && model["device"].text() == "Vulkan" &&
              model["name"].text() == "Test-1B" && !fs::exists(fs::path(llm + "/taken.txt")));
    const std::string arguments = ui::file_text(llm + "/arguments.txt");
    check("options of the server: this computer alone, no network, a limit for the reasoning, options of the user",
          arguments.find("--host\n127.0.0.1\n") != std::string::npos &&
              arguments.find("--offline\n") != std::string::npos &&
              arguments.find("\n--reasoning-budget\n6000\n") != std::string::npos &&
              arguments.find("reports its errors.\n") != std::string::npos &&
              arguments.find("--threads\n2\n") != std::string::npos);
    const Json start = Json::parse(ui::file_text(llm + "/first.json"));
    const std::string instructions = start["messages"].array.at(0)["content"].text();
    check("instructions with the examples and the sections of the manual",
          instructions.find("- `tpe331_flight`: ") != std::string::npos &&
              instructions.find("- `basic_wing`: Wing in steady flight") != std::string::npos &&
              instructions.find("SPAN [m]") == std::string::npos &&
              instructions.find("{{") == std::string::npos &&
              instructions.find("LINK_DEFINITION") != std::string::npos && start["tools"].array.size() == 8);
    check("the work ends with an answer", t["state"].text() == "done" && events(t, "answer").size() == 1 &&
                                              t["heading"].text() == "First rotor");
    const std::vector<Json> steps = events(t, "step"), runs = events(t, "run");
    int wrong_line = 0;  // of the shaft, which has no segment
    for (size_t k = 0; k < wrong.find("@SHAFT_NAME"); ++k) wrong_line += wrong[k] == '\n';
    check("an error is reported with the line of the text that the model has written",
          steps.size() == 4 && !steps[0]["good"].b &&
              steps[0]["text"].text().find("first_rotor.rdk:" + std::to_string(wrong_line + 1) + ":") !=
                  std::string::npos &&
              last_message(2).find("Line " + std::to_string(wrong_line + 1) + ": @SHAFT_NAME {ROTOR} {") !=
                  std::string::npos);
    check("a value that the user has not given stops the run", !steps[1]["good"].b &&
              last_message(3).find("not run") != std::string::npos && last_message(3).find("C_B") != std::string::npos);
    check("the corrected deck runs, also if the spaces of the text are not the same", steps[2]["good"].b &&
              runs.size() == 1 && runs[0]["state"].text() == "done" && runs[0]["values"].array.size() == 14 &&
              runs[0]["values"].array[0]["kind"].text() == "user" &&
              last_message(4).find("DISK_AMPLITUDE") != std::string::npos);
    const std::string own = ui::file_text(root + "/runs/" + runs.at(0)["run"].text() + "/first_rotor.rdk");
    check(
        "the deck of the run names the request and has a title",
        own.find("!   " + request.substr(0, 40)) != std::string::npos && own.find("First rotor") != std::string::npos);
    check("rows of a result file", last_message(5).find("3000 | ") != std::string::npos && steps[3]["good"].b);
    check("a remark with words of another language is not shown",
          events(t, "note").size() == 1 && events(t, "note")[0]["text"].text() == "One more value.");
    check("an answer with words of another language is written again",
          last_message(6).find("\xE4\xB8\xB4\xE7\x95\x8C") != std::string::npos);
    check("an answer with a number that is not in the results is written again, once",
          last_message(7).find("nor in the results: 3209. Write") != std::string::npos &&
              events(t, "answer")[0]["text"].text().find("3210") != std::string::npos);
    check("a number of the answer that is not in the results is named",
          events(t, "answer")[0]["unknown"].array.size() == 1 &&
              events(t, "answer")[0]["unknown"].array[0].text() == "3210" && events(t, "answer")[0]["computed"].b);

    // the program of the model ends twice: the next device computes
    next("end");
    next("end");
    next(answer_text("", "Done."));
    Json other = finished(post("/api/talk", "{\"text\":\"A mass on a spring\"}")["id"].text());
    check("a program of the model that ends twice in a request is started with the next device",
          other["state"].text() == "done" && events(other, "restart").size() == 2 &&
              get("/api/model")["device"].text().empty() &&
              ui::file_text(llm + "/arguments.txt").find("--device\nnone\n") != std::string::npos);

    // several requests at the same moment, for example of a key that is held down
    next(answer_text("", "Done."));
    {
        std::atomic<int> ready{0}, taken{0};
        std::vector<std::thread> pages;
        for (int k = 0; k < 8; ++k)
            pages.emplace_back([&] {
                ++ready;
                while (ready < 8) {
                }
                if (post("/api/talk", "{\"text\":\"A mass on two springs\"}")["error"].text().empty()) ++taken;
            });
        for (std::thread& x : pages) x.join();
        for (int k = 0; k < 600 && app->busy(); ++k) std::this_thread::sleep_for(std::chrono::milliseconds(50));
        const Json list = get("/api/list");
        int listed = 0;
        for (const Json& x : list["talks"].array) listed += x["heading"].text() == "A mass on two springs";
        check("of several requests at the same moment one is taken, and the others leave nothing",
              taken == 1 && listed == 1 && !app->busy());
    }

    // a closed page: the program lives until the check of a deck has ended
    {
        std::atomic<bool> checked{false};
        std::thread page([&] {
            post("/api/check", "{\"name\":\"x\",\"params\":{},\"text\":" + ui::json_string(deck) + "}");
            checked = true;
        });
        bool busy = false;
        while (!checked) {
            busy = busy || app->busy();
            std::this_thread::sleep_for(std::chrono::milliseconds(1));
        }
        page.join();
        check("the program is at work while it checks a deck", busy && !app->busy());
    }

    // the program is started again, and the conversation goes on with another value
    const std::string before = ui::json_string(t["events"].array.back()["text"].text());
    app.reset();
    app = std::make_shared<ui::App>(f, program);
    const Json list = get("/api/list");
    write(llm + "/devices.txt", "  (none)\n");
    write(llm + "/offset.txt", "100");
    n = 100;
    next(answer_text("", "", "run_deck", "{\"values\":[{\"name\":\"K_B\",\"value\":\"1e7\",\"mark\":\"USER\"}]}"));
    next(answer_text("", "Done."));
    t = get("/api/talk", {{"id", id}, {"after", "0"}});
    check("conversations of an earlier start of the program", list["talks"].array.size() == 4 &&
              member(list["talks"], "heading", "First rotor") && t["state"].text() == "done" &&
              ui::json_string(t["events"].array.back()["text"].text()) == before);
    post("/api/talk", "{\"id\":\"" + id + "\",\"text\":\"And with a stiffness of 1e7 N/m?\"}");
    t = finished(id);
    const std::vector<Json> two = events(t, "run");
    check("the conversation goes on with another value", t["state"].text() == "done" && two.size() == 2 &&
              ui::file_text(root + "/runs/" + two.back()["run"].text() + "/first_rotor.rdk").find("@K_B     {1e7}") !=
                  std::string::npos &&
              get("/api/model")["device"].text().empty());

    // copy of an example, a wrong name and a wrong text before it
    next(answer_text("", "", "start_from_example",
                     "{\"example\":\"rotor\",\"name\":\"b\",\"title\":\"B\",\"values\":[]}"));
    next(answer_text("", "", "start_from_example",
                     "{\"example\":\"simple_rotor\",\"name\":\"b\",\"title\":\"B\",\"values\":[{\"name\":\"RPM_MAX\","
                     "\"value\":9000,"
                     "\"mark\":\"USER\"},{\"name\":\"DISK_D\",\"value\":\"150\",\"mark\":\"ASSUMED\",\"reason\":\"a "
                     "guess\"}]}"));
    next(answer_text("", "", "change_deck", "{\"changes\":[{\"old\":\"@DISK_D {151}\",\"new\":\"\"}]}"));
    next(answer_text("", "", "no_tool", "{}"));
    next(answer_text("", "Done."));
    const std::string copy = post("/api/talk", "{\"text\":\"The simple rotor up to 9000 rpm\"}")["id"].text();
    t = finished(copy);
    const std::vector<Json> copies = events(t, "run");
    const Json* disk = copies.empty() ? nullptr : member(copies[0]["values"], "name", "DISK_D");
    const Json* speed = copies.empty() ? nullptr : member(copies[0]["values"], "name", "RPM_MAX");
    check("copy of an example with other values, labels in two languages",
          copies.size() == 1 && copies[0]["example"].text() == "simple_rotor" && disk && speed &&
              (*disk)["kind"].text() == "assumed" && (*disk)["reason"].text() == "a guess" &&
              (*disk)["label"].object.size() == 2 && (*speed)["value"].text() == "9000" &&
              (*speed)["kind"].text() == "user" && copies[0]["values"].array.size() == 9);
    check("messages for a wrong example, a text that is not in the deck, and a tool that does not exist",
          last_message(104).find("there is no example 'rotor'; there are ") != std::string::npos &&
              last_message(106).find("nowhere") != std::string::npos &&
              last_message(106).find("The nearest line of the present deck is:\n    @DISK_D ") != std::string::npos &&
              last_message(107).find("no tool") != std::string::npos);

    // a deck that the user has opened; the conversation is too long for the model; the user stops the work
    next("error the request exceeds the available context size");
    next(answer_text("", "Yes."));
    next("wait");
    const std::string opened = post("/api/talk",
                                    "{\"text\":\"Is it a rotor?\",\"deck\":{\"name\":\"simple_rotor\",\"title\":\"S\","
                                    "\"text\":" +
                                        ui::json_string(ui::file_text(f.examples + "/simple_rotor.rdk")) +
                                        ",\"params\":{\"DISK_D\":\"99\"}}}")["id"]
                                   .text();
    t = finished(opened);
    check("a request about an opened deck with its changed values",
          t["state"].text() == "done" && last_message(108).find("@DISK_D") != std::string::npos &&
              last_message(108).find("{99}") != std::string::npos);
    check("a conversation that is too long is shortened",
          events(t, "answer").size() == 1 && events(t, "error").empty());
    post("/api/talk", "{\"id\":\"" + opened + "\",\"text\":\"Wait\"}");
    for (int k = 0; k < 100 && !fs::exists(llm + "/asked_110.json"); ++k)
        std::this_thread::sleep_for(std::chrono::milliseconds(50));
    const auto t0 = std::chrono::steady_clock::now();
    post("/api/talk/stop", "{\"id\":\"" + opened + "\"}");
    t = finished(opened);
    check("the user stops the work", t["state"].text() == "stopped" &&
                                         std::chrono::steady_clock::now() - t0 < std::chrono::seconds(3));

    // a deck whose check gives a warning runs if the model wants it
    const std::string shaft = " @ELEMENT_LENGTH {EL / 1000} @MATERIAL_NAME {S} @SEGMENT { @X {0, L / 1000} "
                              "@OUTER_DIAMETER {D / 1000} } }\n";
    const std::string shafts =
        "@PARAMETERS {\n@L {1000} ! [mm] USER: Length\n@D {40} ! [mm] USER: Diameter\n"
        "@K {1e7} ! [N/m] USER: Stiffness\n@N {3000} ! [rpm] USER: Speed\n"
        "@E {206} ! [GPa] ASSUMED: Modulus; steel\n@V {0.3} ! [-] ASSUMED: Ratio; steel\n"
        "@R {7850} ! [kg/m3] ASSUMED: Density; steel\n@X_2 {L - 100} ! [mm] USER: Second position\n@EL {L / 40}\n"
        "@X_M {X_2 / 1000} ! Place [m]\n}\n"
        "@MATERIAL_DEFINITION { @MATERIAL_NAME {S} { @YOUNG_MODULUS {E * 1e9} @POISSON_RATIO {V} @DENSITY {R} } }\n"
        "@SHAFT_DEFINITION {\n@SHAFT_NAME {A} { @SPEED_RATIO {1}" + shaft +
        "@SHAFT_NAME {B} { @SPEED_RATIO {0}" + shaft + "}\n@LINK_DEFINITION {\n"
        "@LINK_NAME {J1} { @POINT_A {A, 0} @POINT_B {B, 0.2} @STIFFNESS {K} }\n"
        "@LINK_NAME {J2} { @POINT_A {A, X_2 / 1000} @POINT_B {B, X_M} @STIFFNESS {K} }\n"
        "@LINK_NAME {M1} { @POINT_A {B, 0} @STIFFNESS {K} }\n"
        "@LINK_NAME {M2} { @POINT_A {B, L / 1000} @STIFFNESS {K} }\n}\n"
        "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {C} { @ANALYSIS_TYPE {CAMPBELL} @SPEED_RANGE {0, N * RPM, 3} } }\n";
    next(answer_text("", "", "write_deck", "{\"name\":\"shafts\",\"title\":\"Shafts\",\"text\":" +
                                               ui::json_string(shafts) + "}"));
    next(answer_text("", "", "run_deck", "{\"values\":[]}"));
    next(answer_text("", "Done."));
    const std::string two_shafts =
        post("/api/talk", "{\"text\":\"Two shafts, 1000 mm, 40 mm, 1e7 N/m, joined at 0 and 0.2 m and 100 mm "
                          "from the end, to 3000 rpm\"}")["id"].text();
    t = finished(two_shafts);
    const std::vector<Json> shaft_runs = events(t, "run");
    const Json* place = shaft_runs.empty() ? nullptr : member(shaft_runs[0]["values"], "name", "X_2");
    const Json* meters = shaft_runs.empty() ? nullptr : member(shaft_runs[0]["values"], "name", "X_M");
    check("a link between different positions: the deck is run only when the model asks for it again",
          last_message(112).find("joins x = 0 m of A with x = 0.2 m of B") != std::string::npos &&
              last_message(112).find("It was not run because of the warning.") != std::string::npos &&
              shaft_runs.size() == 1 && shaft_runs[0]["state"].text() == "done");
    check("the page shows the number of a computed value with a mark",
          place && (*place)["value"].text() == "900" && (*place)["unit"].text() == "mm" &&
              (*place)["kind"].text() == "user" && !member(shaft_runs[0]["values"], "name", "EL"));
    check("and of a value that is computed from the others, with its expression",
          meters && (*meters)["value"].text() == "0.9" && (*meters)["unit"].text() == "m" &&
              (*meters)["kind"].text() == "computed" && (*meters)["reason"].text() == "X_2 / 1000");

    // the labels of a deck in the language of the user
    std::string korean = shafts;
    korean.replace(korean.find("Length"), 6, "축 길이点数");
    korean = "! 축을 取り付け한 모델\n" + korean;
    korean.insert(korean.find('\n', korean.find("@SHAFT_NAME")), "   ! 축 取り付け");
    next(answer_text("", "", "write_deck", "{\"name\":\"shafts\",\"title\":\"축 두 개\",\"text\":" +
                                               ui::json_string(korean) + "}"));
    next(answer_text("", "", "change_deck", "{\"changes\":[{\"old\":\"길이点数\",\"new\":\"길이\"}]}"));
    next(answer_text("", "", "run_deck", "{\"values\":[]}"));
    next(answer_text("", "끝났습니다."));
    t = finished(post("/api/talk", "{\"text\":\"축 두 개, 1000 mm, 40 mm, 1e7 N/m, 끝에서 100 mm, 0.2 m, "
                                   "3000 rpm\"}")["id"].text());
    check("a deck with a label in another language is not run",
          last_message(115).find("(the title, the labels of the results, the labels and reasons behind the "
                                 "parameters) has words of another language: 길이点数.") != std::string::npos &&
              last_message(116).find("It was not run because of the warning.") != std::string::npos &&
              last_message(116).find("another language") == std::string::npos && events(t, "run").size() == 1);
    const std::vector<Json> korean_runs = events(t, "run");
    const std::string korean_deck =
        korean_runs.empty() ? "" : ui::file_text(root + "/runs/" + korean_runs[0]["run"].text() + "/shafts.rdk");
    check("the deck of a run has no comment in another language",
          korean_deck.find("@SHAFT_NAME") != std::string::npos && korean_deck.find("한 모델") == std::string::npos &&
              korean_deck.find("取り付け") == std::string::npos && korean_deck.find("축 길이") != std::string::npos);

    // a basic example: its text as a pattern, and a copy of it with another value
    next(answer_text("", "", "read_example", "{\"name\":\"basic_static_load\"}"));
    next(answer_text("", "", "start_from_example",
                     "{\"example\":\"basic_static_load\",\"name\":\"post\",\"title\":\"Post\",\"values\":["
                     "{\"name\":\"F_END\",\"value\":\"500\",\"mark\":\"USER\"}]}"));
    next(answer_text("", "Done."));
    const std::string post_id = post("/api/talk", "{\"text\":\"The basic example of a post with 500 N\"}")["id"].text();
    t = finished(post_id);
    const std::vector<Json> posts = events(t, "run");
    const Json* load = posts.empty() ? nullptr : member(posts[0]["values"], "name", "F_END");
    const Json* height = posts.empty() ? nullptr : member(posts[0]["values"], "name", "H_POST");
    const std::string pattern = last_message(119);
    check("a basic example is read without its texts for the page",
          pattern.find("Text:\n! basic_static_load.rdk - ") == 0 &&
              pattern.find("USER: Height of the post") != std::string::npos &&
              pattern.find("@INFORMATION") == std::string::npos);
    check("a copy of it: the values that the user has not given are those of the example",
          load && (*load)["kind"].text() == "user" && (*load)["value"].text() == "500" && height &&
              (*height)["kind"].text().empty() && (*height)["label"].object.size() == 2);
    next(answer_text("", "", "read_example", "{\"name\":\"post.rdk\"}"));
    next(answer_text("", "Here it is."));
    post("/api/talk", "{\"id\":\"" + post_id + "\",\"text\":\"What is in the deck?\"}");
    t = finished(post_id);
    check("the present deck is read by its name",
          last_message(122).find("Text of the present deck:\n") == 0 &&
              last_message(122).find("@F_END   {500} ") != std::string::npos);

    // a deck in the answer
    next(answer_text("", "Run this deck:\n```\n@SHAFT_DEFINITION { @SHAFT_NAME {R} { @SPEED_RATIO {1} } }\n```"));
    next(answer_text("", "The critical speed is wanted; which stiffness have the bearings?"));
    t = finished(post("/api/talk", "{\"text\":\"A critical speed\"}")["id"].text());
    check("an answer that holds a deck is sent back",
          last_message(124).find("it holds a deck, and the user cannot run it") != std::string::npos &&
              events(t, "answer").size() == 1 &&
              events(t, "answer")[0]["text"].text().find("which stiffness") != std::string::npos);

    // a static analysis without a sensor
    const std::string mass =
        "@PARAMETERS {\n@M {3} ! [kg] USER: Mass\n@K {4000} ! [N/m] USER: Stiffness\n@F {50} ! [N] USER: Load\n}\n"
        "@NODE_DEFINITION { @NODE_NAME {A} { @POSITION {0, 0, 0} } }\n"
        "@RIGID_BODY_DEFINITION { @RIGID_BODY_NAME {A} { @NODE_NAME {A} @MASS {M} @INERTIA {1, 1, 1} } }\n"
        "@SPRING_DEFINITION { @SPRING_NAME {S} { @NODES {GROUND, A} @STIFFNESS {K, K, K, K, K, K} } }\n"
        "@NODE_LOAD_DEFINITION { @NODE_LOAD_NAME {P} { @NODE_NAME {A} @FORCE {F, 0, 0} } }\n"
        "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {S} { @ANALYSIS_TYPE {STATIC} } }\n";
    next(answer_text("", "", "write_deck",
                     "{\"name\":\"mass\",\"title\":\"Mass\",\"text\":" + ui::json_string(mass) + "}"));
    next(answer_text("", "Done."));
    t = finished(post("/api/talk", "{\"text\":\"A mass of 3 kg on a spring of 4000 N/m with 50 N\"}")["id"].text());
    check("a static analysis without a sensor: the model gets a remark",
          events(t, "run").size() == 1 &&
              last_message(126).find("The deck has no sensors; forces, reactions") != std::string::npos &&
              last_message(120).find("The deck has no sensors") == std::string::npos);

    // numbers of the user that the deck leaves out, and a value of the wrong kind: each stops the run once
    std::string moment = mass;
    moment.replace(moment.find("{1, 1, 1}"), 9, "{M, 1, 1}");
    next(answer_text("", "", "write_deck",
                     "{\"name\":\"mass\",\"title\":\"Mass\",\"text\":" + ui::json_string(moment) + "}"));
    next(answer_text("", "", "run_deck", "{}"));
    next(answer_text("", "", "run_deck", "{}"));
    next(answer_text("", "Done."));
    t = finished(post("/api/talk", "{\"text\":\"A mass of 3 kg on a spring of 4000 N/m with 50 N and 77 mm\"}")["id"]
                     .text());
    const std::string kind = last_message(128), rest = last_message(129), result = last_message(130);
    check("a value of the wrong kind and a number of the user that is left out: each stops the run once",
          kind.find("needs kg m^2, but M has the unit kg") != std::string::npos &&
              kind.find("It was not run because of the warning") != std::string::npos &&
              rest.find("It was not run. Numbers in the message of the user that do not stand in the deck: 77. If they "
                        "contradict") != std::string::npos &&
              result.find("The run is finished") != std::string::npos &&
              result.find("deck: 77; check that nothing is left out") != std::string::npos &&
              events(t, "run").size() == 1);

    // units that are not those of the user, in a deck of the model and in a copy of an example
    std::string spring = mass;
    spring.replace(spring.find("{4000}"), 6, "{4}");
    next(answer_text("", "", "write_deck",
                     "{\"name\":\"mass\",\"title\":\"Mass\",\"text\":" + ui::json_string(spring) + "}"));
    next(answer_text("", "", "change_deck",
                     "{\"changes\":[{\"old\":\"@K {4} ! [N/m]\",\"new\":\"@K {4000} ! [N/m]\"}]}"));
    next(answer_text("", "Done."));
    t = finished(post("/api/talk", "{\"text\":\"A mass of 3 kg on a spring of 4 N/mm with 50 N\"}")["id"].text());
    const std::string per_mm = last_message(132);
    check("a stiffness in N/mm with the mark N/m stops the run, and its value in N/m does not",
          per_mm.find("K {4} has the mark [N/m], but the user gives 4 N/mm\n") != std::string::npos &&
              per_mm.find("@STIFFNESS {K, K, K, K, K, K}: K [N/mm]\n") != std::string::npos &&
              per_mm.find("K * 1e3") != std::string::npos &&
              last_message(133).find("The run is finished") != std::string::npos && events(t, "run").size() == 1);
    next(answer_text("", "", "start_from_example",
                     "{\"example\":\"basic_static_load\",\"name\":\"high\",\"title\":\"A high post\","
                     "\"values\":[{\"name\":"
                     "\"H_POST\",\"value\":\"1.2\",\"mark\":\"USER\"}]}"));
    next(answer_text("", "", "run_deck",
                     "{\"values\":[{\"name\":\"H_POST\",\"value\":\"1200\",\"mark\":\"USER\"}]}"));
    next(answer_text("", "Done."));
    t = finished(post("/api/talk", "{\"text\":\"The example with a post of 1.2 m\"}")["id"].text());
    check("the same in a copy of an example, whose inputs have their own units",
          last_message(135).find("H_POST {1.2} has the mark [mm], but the user gives 1.2 m\nThe inputs of an example "
                                 "keep their units") != std::string::npos &&
              last_message(136).find("The run is finished") != std::string::npos && events(t, "run").size() == 1);

    // a part of the model that lies in a file that the example includes
    next(answer_text("", "", "start_from_example",
                     "{\"example\":\"p400_lateral\",\"name\":\"soft\",\"title\":\"P400 on a soft mount\",\"values\":[],"
                     "\"run\":false}"));
    next(answer_text("", "", "read_example", "{\"name\":\"models/p400_shafts.rdk\"}"));
    next(answer_text("", "", "change_deck",
                     "{\"changes\":[{\"old\":\"@POINT_B {GROUND} @STIFFNESS {2e7}\","
                     "\"new\":\"@POINT_B {GROUND} @STIFFNESS {1e6}\"}],\"run\":false}"));
    next(answer_text("", "", "read_example", "{\"name\":\"soft\"}"));
    next(answer_text("", "Done."));
    finished(post("/api/talk", "{\"text\":\"The P400 on a mount with a stiffness of 1e6 N/m\"}")["id"].text());
    const std::string part = last_message(139), changed = last_message(140), present = last_message(141);
    check("a part in a file that an example includes is read and changed",
          part.find("@LINK_NAME {MNT}") != std::string::npos && changed.find("The deck has no error") == 0 &&
              present.find("@POINT_B {GROUND} @STIFFNESS {1e6} @TILT_STIFFNESS {1e5}") != std::string::npos &&
              present.find("\n@INCLUDE") == std::string::npos);

    // a model that reads again and again: after a run and without one
    const std::string read = answer_text("", "", "search_manual", "{\"words\":\"spring stiffness\"}");
    const int reads = n;
    next(answer_text("", "", "write_deck",
                     "{\"name\":\"mass\",\"title\":\"Mass\",\"text\":" + ui::json_string(mass) + "}"));
    for (int k = 0; k < 7; ++k) next(read);
    next(answer_text("", "Done."));
    t = finished(post("/api/talk", "{\"text\":\"A mass of 3 kg on a spring of 4000 N/m with 50 N\"}")["id"].text());
    const std::string sixth = last_message(reads + 8), seventh = last_message(reads + 9);
    check("after a run six replies in a row may read; then the model gets the results and must decide",
          t["state"].text() == "done" && sixth.find("Not read") == std::string::npos &&
              seventh.find("Not read: you have read many texts since the last run") == 0 &&
              seventh.find("with run_deck") != std::string::npos);
    for (int k = 0; k < 17; ++k) next(read);
    t = finished(post("/api/talk", "{\"text\":\"A mass on a spring\"}")["id"].text());
    check("a model that never writes a deck: the work ends",
          t["state"].text() == "failed" && events(t, "error").size() == 1 &&
              events(t, "error")[0]["text"].text() == "steps" && events(t, "step").size() == 12 &&
              last_message(n).find("Not read: you have read many texts without a deck. Write the deck now") == 0);
    next(answer_text("", "A mass of 37.25 kg?"));
    t = finished(post("/api/talk", "{\"id\":\"" + t["id"].text() + "\",\"text\":\"Go on\"}")["id"].text());
    size_t calls = 0, results = 0;
    const Json again = Json::parse(ui::file_text(llm + "/asked_" + std::to_string(n) + ".json"));
    for (const Json& m : again["messages"].array) {
        calls += m["tool_calls"].array.size();
        results += m["role"].text() == "tool";
    }
    check("a further message goes on with this conversation, in which every call has its result",
          t["state"].text() == "done" && calls == 17 && results == 17);
    const Json proposal = events(t, "answer").back();
    check("numbers of an answer without an analysis are told apart",
          proposal["computed"].type == Json::BOOL && !proposal["computed"].b && proposal["unknown"].array.size() == 1 &&
              proposal["unknown"].array[0].text() == "37.25");

    // the program of the model ends in the middle of a request
    next("end");
    next("end");
    next(answer_text("", "Done."));
    t = finished(post("/api/talk", "{\"text\":\"A mass on a spring\"}")["id"].text());
    check("the program of the model ends by itself: it is started again, and the request goes on",
          t["state"].text() == "done" && events(t, "restart").size() == 2 && events(t, "answer").size() == 1 &&
              ui::file_text(llm + "/asked_" + std::to_string(n) + ".json") ==
                  ui::file_text(llm + "/asked_" + std::to_string(n - 2) + ".json"));
    for (int k = 0; k < 3; ++k) next("end");
    t = finished(post("/api/talk", "{\"text\":\"A mass on a spring\"}")["id"].text());
    check("a program of the model that ends at every request: an error after two new starts",
          t["state"].text() == "failed" && events(t, "restart").size() == 2 && events(t, "error").size() == 1 &&
              events(t, "error")[0]["text"].text().find("ended (code 3)") != std::string::npos);

    // an answer with a Chinese word that is still there when it is written again: it is sent back twice, not more
    const std::string question = "\xEB\xB6\x88\xEC\x95\x88\xEC\xA0\x95\xEC\x9D\x80 "
                                 "\xEB\xAC\xB4\xEC\x97\x87\xEC\x9D\xB8\xEA\xB0\x80\xEC\x9A\x94?",
                      left = "\xEB\xB6\x88\xEC\x95\x88\xEC\xA0\x95\xE6\x98\xAF";
    for (const char* tail : {" 1", " 2", " 3"}) next(answer_text("", left + tail));
    t = finished(post("/api/talk", "{\"text\":" + ui::json_string(question) + "}")["id"].text());
    check("an answer with a word of another language is sent back twice at most",
          t["state"].text() == "done" && events(t, "answer").size() == 1 &&
              events(t, "answer")[0]["text"].text() == left + " 3" &&
              last_message(n - 1).find("has words of another language") != std::string::npos &&
              last_message(n).find("has words of another language") != std::string::npos);

    // a long conversation with two decks, a change of the second one and further steps
    const std::string first_text =
        "{\"name\":\"first mass\",\"title\":\"Mass\",\"text\":" + ui::json_string(mass) + "}";
    next(answer_text("", "", "write_deck", first_text));
    next(answer_text("", "", "write_deck", replaced(first_text, "first mass", "second mass")));
    next(answer_text("", "", "change_deck", "{\"changes\":[{\"old\":\"{4000}\",\"new\":\"{4e3}\"}]}"));
    for (int k = 0; k < 4; ++k) next(read);
    next("error the request exceeds the available context size");
    next(answer_text("", "Done."));
    t = finished(post("/api/talk", "{\"text\":\"A mass of 3 kg on a spring of 4000 N/m with 50 N\"}")["id"].text());
    std::vector<std::string> decks, runs_left;
    const Json asked = Json::parse(ui::file_text(llm + "/asked_" + std::to_string(n) + ".json"));
    for (const Json& m : asked["messages"].array) {
        if (m["content"].text().find("The run is finished") != std::string::npos)
            runs_left.push_back(m["content"].text());
        for (const Json& c : m["tool_calls"].array)
            if (c["function"]["name"].text() == "write_deck") decks.push_back(c["function"]["arguments"].text());
    }
    const auto final_text = [](const std::string& s) { return s.find("write the answer now") != std::string::npos; };
    check("a shortened conversation keeps the last deck and the results of the runs",
          t["state"].text() == "done" && events(t, "run").size() == 3 && decks.size() == 2 &&
              decks[0].find("\"name\":\"first_mass\"") != std::string::npos &&
              decks[0].find("(taken out to save space; read_example gives") != std::string::npos &&
              decks[1].find("@SPRING_DEFINITION") != std::string::npos && runs_left.size() == 3 &&
              runs_left[0].find("The run is finished") == 0 && runs_left[0].find("Results:\n") != std::string::npos &&
              !final_text(runs_left[0]) && !final_text(runs_left[1]) && final_text(runs_left[2]));
    const std::string long_talk = t["id"].text();

    // values with marks: they replace those of the deck, also after a new start of the program, until the line changes
    const std::string write_mass =
        "{\"name\":\"mass\",\"title\":\"Mass\",\"text\":" + ui::json_string(mass) + "}",
                      ask_mass = "{\"text\":\"A mass of 3 kg on a spring of 4000 N/m with 50 N\"}";
    const auto value_of_run = [&](const Json& talk, const std::string& name) {  // of the last run, as the page shows it
        const std::vector<Json> all = events(talk, "run");
        const Json* v = all.empty() ? nullptr : member(all.back()["values"], "name", name);
        return v ? (*v)["value"].text() + " " + (*v)["kind"].text() + " " + (*v)["reason"].text() : "none";
    };
    next(answer_text("", "", "write_deck", write_mass));
    next(answer_text("", "Done."));
    const std::string marked = post("/api/talk", ask_mass)["id"].text();
    const std::string first_value = value_of_run(finished(marked), "K");
    next(answer_text("", "", "run_deck", "{\"values\":[{\"name\":\"K\",\"value\":\"6500\",\"mark\":\"ASSUMED\","
                                         "\"reason\":\"a soft mount\"}]}"));
    next(answer_text("", "Done."));
    const auto say = [&](const std::string& id_, const std::string& words) {
        post("/api/talk", "{\"id\":\"" + id_ + "\",\"text\":" + ui::json_string(words) + "}");
        return finished(id_);
    };
    const std::string second_value = value_of_run(say(marked, "And with a typical soft mount?"), "K");
    app.reset();
    app = std::make_shared<ui::App>(f, program);
    write(llm + "/offset.txt", "300");
    n = 300;
    next(answer_text("", "", "run_deck", "{}"));
    next(answer_text("", "Done."));
    const std::string third_value = value_of_run(say(marked, "Once more, please."), "K");
    // the first deck of the long conversation, after the new start of the program
    next(answer_text("", "", "read_example", "{\"name\":\"first_mass.rdk\"}"));
    next(answer_text("", "", "start_from_example",
                     "{\"example\":\"first_mass\",\"name\":\"first_mass\",\"title\":\"Mass\",\"values\":[{\"name\":"
                     "\"K\",\"value\":\"5000\",\"mark\":\"USER\"}]}"));
    next(answer_text("", "", "read_example", "{\"name\":\"second mass\"}"));
    next(answer_text("", "", "read_example", "{\"name\":\"third mass\"}"));
    next(answer_text("", "Done."));
    t = say(long_talk, "Back to the first mass, with 5000 N/m.");
    const std::string first_again = last_message(n - 3), second_again = last_message(n - 1);
    check("an earlier deck of the conversation can be read and run again, also after a new start",
          first_again.find("Text of the earlier deck first_mass, which is not the present deck") == 0 &&
              first_again.find(mass) != std::string::npos && events(t, "run").size() == 4 &&
              events(t, "run").back()["name"].text() == "first_mass" && value_of_run(t, "K") == "5000 user " &&
              second_again.find("Text of the earlier deck second_mass") == 0 &&
              second_again.find("@K {4e3}") != std::string::npos &&
              last_message(n).find("Error: there is no example 'third mass'") == 0);
    next(answer_text("", "", "change_deck", "{\"changes\":[{\"old\":\"@K {6500}\",\"new\":\"@K {7200}\"}]}"));
    next(answer_text("", "Done."));
    const std::string fourth_value = value_of_run(say(marked, "Our mount has 7200 N/m."), "K");
    check("the mark of a value that a run gets is shown, also after a new start, until the line of the value changes",
          first_value == "4000 user " && second_value == "6500 assumed a soft mount" && third_value == second_value &&
              fourth_value == "7200 user ");

    // names that are no parameters, and arguments of another form
    next(answer_text("", "", "run_deck", "{\"values\":[{\"name\":\"k\",\"value\":\"8000\",\"mark\":\"USER\"}]}"));
    next(answer_text("", "", "run_deck", "{\"values\":{\"K\":\"8000\"}}"));
    next(answer_text("", "", "run_deck", "{\"K\":\"8000\"}"));
    next(answer_text("", "Done."));
    const size_t runs_before = events(get("/api/talk", {{"id", marked}, {"after", "0"}}), "run").size();
    t = say(marked, "And with 8000 N/m?");
    check("a value for a name that is no parameter, and arguments of another form: an error, and no run",
          last_message(n - 2).find("Error: the deck has no parameter 'k', and nothing was changed; it has F, K, M") ==
                  0 &&
              last_message(n - 1).find("Error: 'values' must be a list of objects with mark, name, reason, value.") ==
                  0 &&
              last_message(n).find("Error: 'K' does not exist in the arguments of run_deck, which has values.") == 0 &&
              events(t, "run").size() == runs_before);

    // a line break as it is inside of the arguments, which the program of the model would refuse
    std::string raw = write_mass;
    for (size_t k = 0; (k = raw.find("\\n", k)) != std::string::npos;) raw.replace(k, 2, "\n");
    next(answer_text("", "", "write_deck", raw));
    next(answer_text("", "Done."));
    t = finished(post("/api/talk", ask_mass)["id"].text());
    const std::string repaired =
        Json::parse(ui::file_text(llm + "/asked_" + std::to_string(n) + ".json"))["messages"].array.at(
            2)["tool_calls"].array.at(0)["function"]["arguments"].text();
    check("a line break inside of the arguments of a tool is written with its sign when they are sent again",
          events(t, "run").size() == 1 && raw != write_mass && repaired.find('\n') == std::string::npos &&
              Json::parse(repaired)["text"].text() == mass);

    // data that the user would not see, in a copy of an example; files that the user has not named
    next(answer_text("", "", "start_from_example",
                     "{\"example\":\"basic_static_load\",\"name\":\"post\",\"title\":\"Post\",\"values\":[],"
                     "\"run\":false}"));
    next(answer_text("", "", "change_deck",
                     "{\"changes\":[{\"old\":\"@NODE_LOAD_DEFINITION {\",\"new\":\"@RIGID_BODY_DEFINITION { "
                     "@RIGID_BODY_NAME {PUMP} { @NODE_NAME {TIP} @MASS {8.7} @INERTIA {0.11, 0.12, 0.13} } }\\n"
                     "@NODE_LOAD_DEFINITION {\"}]}"));
    next(answer_text("", "", "write_deck",
                     "{\"name\":\"x\",\"title\":\"X\",\"text\":\"@INCLUDE {C:/Windows/win.ini}\"}"));
    next(answer_text("", "Done."));
    t = finished(post("/api/talk", "{\"text\":\"The example with a pump at the end of the arm\"}")["id"].text());
    check("data without a mark in a copy of an example stop the run, those of the example itself do not",
          last_message(n - 1).find("numbers: @MASS {8.7}, @INERTIA {0.11, 0.12, 0.13}. ") != std::string::npos &&
              last_message(n - 1).find("It was not run") != std::string::npos && events(t, "run").empty());
    check("a deck with a file that the user has not named is not taken",
          last_message(n).find("Error: ") == 0 && last_message(n).find("C:/Windows/win.ini") != std::string::npos &&
              last_message(n).find("The deck was not taken.") != std::string::npos);

    // data that the model takes from an example that it has read: the page shows them with the name of the example
    std::string stiff = mass;
    stiff.replace(stiff.find("@MASS {M}"), 9, "@MASS {M} @INERTIA {0.11, 0.12, 0.13}");
    stiff.replace(stiff.find(" @INERTIA {1, 1, 1}"), 19, "");
    write(f.decks + "/pump.rdk", replaced(ui::with_information(stiff, "Pump"), "@M {3}", "@M {5}"));
    next(answer_text("", "", "read_example", "{\"name\":\"pump\"}"));
    next(answer_text("", "", "write_deck",
                     "{\"name\":\"mass\",\"title\":\"Mass\",\"text\":" + ui::json_string(stiff) + "}"));
    next(answer_text("", "Done."));
    t = finished(post("/api/talk", "{\"text\":\"The pump with 3 kg on a spring of 4000 N/m with 50 N\"}")["id"].text());
    std::string unit;
    for (const Json& v : events(t, "run").back()["values"].array)
        if (v["name"].text() == "@INERTIA") unit = v["unit"].text();
    check("data from an example that the model has read are shown with its name and their unit",
          value_of_run(t, "@INERTIA") == "0.11, 0.12, 0.13  pump" && unit == "kg m^2");

    // a wrong conversion is sent back once; the page names the one that stays
    next(answer_text("", "", "write_deck",
                     "{\"name\":\"mass\",\"title\":\"Mass\",\"text\":" + ui::json_string(mass) + "}"));
    next(answer_text("", "The load is 50 N (0.5 kN)."));
    next(answer_text("", "The load is 50 N (0.05 kN)."));
    t = finished(post("/api/talk", "{\"text\":\"A mass of 3 kg on a spring of 4000 N/m with 50 N\"}")["id"].text());
    check("an answer with a wrong conversion is written again",
          last_message(n).find("these conversions are wrong: 50 N (0.5 kN). Write the answer again") !=
                  std::string::npos && events(t, "answer").size() == 1 &&
              events(t, "answer")[0]["text"].text() == "The load is 50 N (0.05 kN)." &&
              events(t, "answer")[0]["conversions"].array.empty());
    next(answer_text("", "The load is 50 N (0.5 kN)."));
    next(answer_text("", "The load is 50 N (0.5 kN)."));
    t = finished(post("/api/talk", "{\"id\":\"" + t["id"].text() + "\",\"text\":\"Once more\"}")["id"].text());
    check("the page shows a wrong conversion that the model writes a second time",
          events(t, "answer").size() == 2 && events(t, "answer")[1]["unknown"].array.empty() &&
              events(t, "answer")[1]["conversions"].array.size() == 1 &&
              events(t, "answer")[1]["conversions"].array[0].text() == "50 N (0.5 kN)");

    next(answer_text("", "", "start_from_example",
                     "{\"example\":\"basic_planetary_gear\",\"name\":\"stage\",\"title\":\"Stage\",\"values\":[]}"));
    next(answer_text("", "Done."));
    finished(post("/api/talk", "{\"text\":\"The planetary gear of the example\"}")["id"].text());
    check("the model reads that the list of the modes leaves out the free rotation of a gear train",
          last_message(n).find("the model has eigenvalues at zero, which are not in the list: 1 motion without a "
                               "restoring force (SUN, CARRIER, P1, P2, P3 and P4 turn about (1, 0, 0) at speeds in the "
                               "ratio 1 : 0.294 : -0.714 : -0.714 : -0.714 : -0.714). In this motion the gears roll on "
                               "each other as in operation, and no mesh is strained") != std::string::npos &&
              last_message(n).find("The run is finished") != std::string::npos);

    // a result in rpm of a column in rad/s
    std::string scaled = shafts;
    scaled += "@RESULT_DEFINITION { @RESULT_NAME {FIRST} { @FILE_NAME {C_campbell} @COLUMN {speed} @VALUE {MAXIMUM} "
              "@UNIT {\"rpm\"} @LABEL {\"Largest speed\"} } }\n";
    const size_t apart = scaled.find("{B, 0.2}");
    if (apart != std::string::npos) scaled.replace(apart, 8, "{B, 0}");
    next(answer_text("", "", "write_deck", "{\"name\":\"shafts\",\"title\":\"Shafts\",\"text\":" +
                                               ui::json_string(scaled) + "}"));
    next(answer_text("", "", "change_deck", "{\"changes\":[{\"old\":\"@UNIT {\\\"rpm\\\"}\",\"new\":\"@SCALE "
                                            "{1 / RPM} @UNIT {\\\"rpm\\\"}\"}]}"));
    next(answer_text("", "Done."));
    t = finished(post("/api/talk", "{\"text\":\"Two shafts, 1000 mm, 40 mm, 1e7 N/m, joined at 0 and 100 mm from the "
                                   "end, to 3000 rpm\"}")["id"].text());
    check("a result without the factor of its unit: the deck is not run, and the model reads the right factor",
          last_message(n - 1).find("warning: FIRST: the column speed is in rad/s: @SCALE {1 / RPM} gives it in rpm, "
                                   "not {1}") != std::string::npos &&
              last_message(n - 1).find("It was not run because of the warning") != std::string::npos &&
              last_message(n).find("FIRST = 3000 rpm") != std::string::npos && events(t, "run").size() == 1);

    // a reasoning that has turned in circles does not go back to the model
    const std::string circles(16500, 'x');
    next(answer_text("A short thought.", "", "read_manual", "{\"section\":\"Syntax\"}"));
    next(answer_text(circles, "", "read_manual", "{\"section\":\"Sensors\"}"));
    next(answer_text("", "Done."));
    t = finished(post("/api/talk", "{\"text\":\"A mass on a spring\"}")["id"].text());
    const Json sent = Json::parse(ui::file_text(llm + "/asked_" + std::to_string(n) + ".json"))["messages"];
    check("a very long reasoning does not go back to the model, a short one does",
          t["state"].text() == "done" && sent.array.size() == 6 &&
              sent.array[2]["reasoning_content"].text() == "A short thought." &&
              sent.array[4]["tool_calls"].array.size() == 1 && sent.array[4]["reasoning_content"].text().empty());

    // a value on the page that is no number leaves no conversation; the work is stored from its start on
    const size_t talks = get("/api/list")["talks"].array.size();
    const Json ghost =
        post("/api/talk", "{\"text\":\"Run it\",\"deck\":{\"name\":\"mass\",\"title\":\"Mass\",\"text\":" +
                              ui::json_string(mass) + ",\"params\":{\"K\":\"99 }\"}}}");
    check("a wrong value of an opened deck: an error, and no conversation that cannot be read",
          ghost["error"].text().find("K") != std::string::npos && get("/api/list")["talks"].array.size() == talks);
    next(answer_text("", "", "write_deck", write_mass));
    next("wait");
    const std::string closed = post("/api/talk", ask_mass)["id"].text();
    for (int k = 0; k < 200 && !fs::exists(llm + "/asked_" + std::to_string(n) + ".json"); ++k)
        std::this_thread::sleep_for(std::chrono::milliseconds(50));
    const Json kept = Json::parse(ui::file_text(root + "/requests/" + closed + ".json"));
    const auto t2 = std::chrono::steady_clock::now();
    app->stop_requests();
    t = finished(closed);
    check("a conversation is stored while the model works, and ends when no page is open any more",
          kept["state"].text() == "stopped" && kept["events"].array.size() == 3 && t["state"].text() == "stopped" &&
              std::chrono::steady_clock::now() - t2 < std::chrono::seconds(3));
    ui::Request bad;
    bad.method = "GET";
    bad.path = "/api/talk";
    bad.query = {{"id", "../words"}};
    check("a name that leads out of the folder is refused", app->handle(bad).status == 400);
}

int main(int argc, char** argv) {
    start_process();
    if (argc > 1 && !std::strcmp(argv[1], "--child")) return child_part(argc, argv);
    if (argc > 1 && (!std::strcmp(argv[1], "--list-devices") || !std::strcmp(argv[1], "--model")))
        return model_part(argc, argv);
    std::setvbuf(stdout, nullptr, _IONBF, 0);  // the last line of a log then shows where the test stopped
    g_self = program_path();
    if (argc > 1) g_tests = argv[1];
    if (argc > 2) g_out = argv[2];
    if (argc > 3) g_program = argv[3];
    const std::vector<std::pair<const char*, void (*)()>> cases = {
        {"json", case_json}, {"tables", case_tables}, {"study", case_study}, {"information", case_information},
        {"forms", case_forms}, {"report", case_report}, {"examples", case_examples}, {"values", case_values},
        {"folders", case_folders},
        {"child", case_child}, {"http", case_http}, {"app", case_app}, {"client", case_client},
        {"reading", case_reading}, {"assistant", case_assistant}};
    for (const auto& c : cases) {
        const auto t0 = std::chrono::steady_clock::now();
        try {
            c.second();
        } catch (const std::exception& e) {
            check(std::string(c.first) + ": " + e.what(), false);
        }
        std::printf("  (%.1f s)\n", std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
    }
    std::printf("%s\n", all_ok ? "t_ui: all checks passed" : "t_ui: FAILED");
    return all_ok ? 0 : 1;
}
