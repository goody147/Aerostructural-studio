/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * rotordyn.cpp - command-line program: runs the analyses of an input deck (doc/INPUT.md). The deck defines a
 * multibody model or a lateral model of rotors and casings.
 *
 *   rotordyn <deck> [-o <folder>] [-p NAME=value ...] [-a NAME ...] [-j N] [--subnormals] [--check] [--no-report] [-q]
 *   rotordyn --gui [--no-window]
 *   rotordyn --version
 *
 *   --gui         page with the examples, input fields, runs and results in a browser window (ui/app.hpp). A double
 *                 click on the program does the same, and a deck dropped on the program is run and its report shown
 *   --no-window   print the address of the page and open no window
 *   -o            results folder (default: <deck path without its extension>_results)
 *   -p            replace the value of a parameter of the deck (repeatable)
 *   -a            run only the named analysis and those whose state it starts from (repeatable)
 *   -j            threads (default 1; the results do not depend on it)
 *   --subnormals  compute with subnormal numbers (magnitude below 2.2e-308) as IEEE 754 defines them. Without it the
 *                 run flushes them to zero (core/fpmode.hpp), which is much faster when a model produces them;
 *                 values that are zero in theory can differ
 *   --check       read the deck and build the model, then stop. With -o the folder receives the report of the model
 *   --no-report   write the result files and the log without the report (report.html, results.csv)
 *   -q            no progress output (the log file is written)
 */
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <map>
#include <string>
#include <vector>

#include "core/process.hpp"
#include "core/version.hpp"
#include "deck/describe.hpp"
#include "deck/lateral.hpp"
#include "deck/run.hpp"
#include "ui/app.hpp"
#include "ui/child.hpp"
#include "ui/folders.hpp"
#include "ui/reading.hpp"
#include "ui/report.hpp"

using namespace rd;

static void usage() {
    std::printf("usage: rotordyn <deck> [-o <folder>] [-p NAME=value ...] [-a NAME ...] [-j N] [--subnormals]\n"
                "                [--check] [--no-report] [-q]\n"
                "       rotordyn --gui [--no-window]\n"
                "       rotordyn --version\n"
                "  --gui         page with the examples, input fields, runs and results in a browser window;\n"
                "                --no-window prints its address alone\n"
                "  -o            results folder (default: <deck without extension>_results)\n"
                "  -p            replace the value of a deck parameter (repeatable); the value is a number or an\n"
                "                expression, which may use the parameters that the deck defines above NAME\n"
                "  -a            run only the analysis NAME (repeatable), and the analyses whose state it\n"
                "                starts from\n"
                "  -j            threads (default 1; the results do not depend on it)\n"
                "  --subnormals  compute with subnormal numbers (below 2.2e-308) instead of flushing them to zero;\n"
                "                slower for some models\n"
                "  --check       read the deck and build the model only; with -o, write a report of the model\n"
                "  --no-report   do not write the report (report.html and results.csv) to the results folder\n"
                "  -q            no progress output\n");
}

int main(int argc, char** argv) {
    start_process();
    std::string deck, out;
    std::map<std::string, std::string> ex;  // -p: expressions, evaluated where the deck defines the parameters
    std::vector<std::string> only;          // -a
    bool check = false, quiet = false, flush = true, report = true, gui = false, window = true;
    int threads = 1;
    const bool clicked = own_console();  // started by a double click, or by a deck dropped on the program
    if (argc == 1 && clicked) return ui::run_app(program_path(), true);
    const bool dropped = argc == 2 && clicked && argv[1][0] != '-';
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        if ((a == "-o" || a == "-p" || a == "-a" || a == "-j") && i + 1 == argc) {
            std::fprintf(stderr, "error: %s needs a value\n", a.c_str());
            usage();
            return 2;
        }
        if (a == "-o" && i + 1 < argc) {
            out = argv[++i];
        } else if (a == "-p" && i + 1 < argc) {
            const std::string kv = argv[++i];
            const size_t eq = kv.find('=');
            if (eq == std::string::npos || eq == 0) {
                std::fprintf(stderr, "error: -p expects NAME=value, found '%s'\n", kv.c_str());
                return 2;
            }
            ex[kv.substr(0, eq)] = kv.substr(eq + 1);
        } else if (a == "-a" && i + 1 < argc) {
            only.push_back(argv[++i]);
        } else if (a == "-j" && i + 1 < argc) {
            const std::string v = argv[++i];
            char* end = nullptr;
            const long n = std::strtol(v.c_str(), &end, 10);
            if (end == v.c_str() || *end != '\0' || n < 1 || n > 256) {
                std::fprintf(stderr, "error: -j expects a thread count from 1 to 256, found '%s'\n", v.c_str());
                return 2;
            }
            threads = int(n);
        } else if (a == "--subnormals") {
            flush = false;
        } else if (a == "--check") {
            check = true;
        } else if (a == "--gui") {
            gui = true;
        } else if (a == "--no-window") {
            window = false;
        } else if (a == "--no-report") {
            report = false;
        } else if (a == "-q") {
            quiet = true;
        } else if (a == "-h" || a == "--help") {
            usage();
            return 0;
        } else if (a == "--version") {
            std::printf("rotordyn %s\nCopyright (c) 2026 RotorDyn Studio contributors, BSD-3-Clause license.\n"
                        "Contains Eigen %d.%d.%d (Mozilla Public License 2.0, eigen.tuxfamily.org).\n", RD_VERSION,
                        EIGEN_WORLD_VERSION, EIGEN_MAJOR_VERSION, EIGEN_MINOR_VERSION);
            return 0;
        } else if (!a.empty() && a[0] == '-') {
            std::fprintf(stderr, "error: unknown option '%s'\n", a.c_str());
            usage();
            return 2;
        } else if (deck.empty()) {
            deck = a;
        } else {
            std::fprintf(stderr, "error: more than one deck given\n");
            return 2;
        }
    }
    if (gui) {
        try {
            return ui::run_app(program_path(), window);
        } catch (const std::exception& e) {
            std::fprintf(stderr, "error: %s\n", e.what());
            return 1;
        }
    }
    if (deck.empty()) {
        usage();
        return 2;
    }
    try {
        deck::set_library(ui::program_folders().library);
        ui::ReportInput page;
        page.deck = deck;
        page.folder = out;
        page.model_only = check;
        if (check) {
            const std::vector<deck::Block> blocks = deck::parse_file(deck);
            const std::string unused = deck::unused_parameters(blocks, deck);
            const auto print_scales = [&page] {
                for (const deck::ResultInfo& r : page.view->info.results) {
                    const std::string wrong = ui::wrong_scale(r);
                    if (!wrong.empty()) std::printf("warning: %s: %s\n", r.name.c_str(), wrong.c_str());
                }
            };
            if (deck::is_lateral(blocks)) {
                deck::LatDeck d = deck::build_lateral(blocks, {}, ex);
                if (!unused.empty()) d.notes.push_back(unused);
                const lat::System s(d.model);
                std::printf("deck %s: lateral model, %zu shafts, %zu point bodies, %zu disks, %zu links, "
                            "%zu unbalances; %d nodes, %d unknowns; %zu sensors, %zu analyses\n", deck.c_str(),
                            d.model.shafts.size(), d.model.points.size(), d.model.disks.size(),
                            d.model.links.size(), d.model.unbalances.size(), s.nnode, s.n, d.model.sensors.size(),
                            d.analyses.size());
                for (const std::string& note : d.notes) std::printf("%s\n", deck::remark(note).c_str());
                page.view = deck::describe(blocks, d, s.nnode, s.n);
                print_scales();
                if (!out.empty()) ui::write_report(page);
                return 0;
            }
            deck::BuiltModel b = deck::build_model(blocks, {}, ex);
            if (!unused.empty()) b.notes.push_back(unused);
            for (const std::string& n : deck::start_warnings(b)) b.notes.push_back(n);
            const Model& m = b.m;
            std::printf("deck %s: %zu nodes, %zu beam elements, %zu rigid bodies, %zu springs, %zu rotary loads, "
                        "%zu joints, %zu gear meshes, %zu engines, %zu governors; %d unknowns; %zu sensors, "
                        "%zu analyses\n", deck.c_str(), m.nodes.size(), m.elems.size(), m.bodies.size(),
                        m.springs.size(), m.rotary_loads.size(), m.joints.size(), m.gears.size(), m.engines.size(),
                        m.governors.size(), m.ndof, b.sensors.size(), b.analyses.size());
            for (const std::string& n : b.notes) std::printf("%s\n", deck::remark(n).c_str());
            page.view = deck::describe(blocks, b);
            print_scales();
            if (!out.empty()) ui::write_report(page);
            return 0;
        }
        if (out.empty()) {
            const size_t slash = deck.find_last_of("/\\"), dot = deck.find_last_of('.');
            const bool ext = dot != std::string::npos && (slash == std::string::npos || dot > slash);
            out = (ext ? deck.substr(0, dot) : deck) + "_results";
        }
        deck::RunOptions opt;
        opt.outdir = out;
        opt.expressions = ex;
        opt.analyses = only;
        opt.verbose = !quiet;
        opt.threads = threads;
        opt.flush_subnormals = flush;
        const deck::RunSummary sum = deck::run_deck(deck, opt);
        if (report) {
            page.folder = out;
            page.view = sum.view;
            page.seconds = sum.wall;
            const std::vector<std::string> messages = ui::write_report(page);
            if (!quiet)
                for (const std::string& s : messages) std::printf("warning: %s\n", s.c_str());
        }
        if (!quiet) std::printf("results in %s%s\n", out.c_str(), report ? ", report in report.html" : "");
        if (dropped) {
            ui::open_window(ui::file_address(std::filesystem::absolute(out + "/report.html").generic_string()));
        }
    } catch (const std::exception& e) {
        std::fprintf(stderr, "error: %s\n", e.what());
        if (dropped) {
            std::printf("\nPress Enter to close this window.\n");
            std::getchar();
        }
        return 1;
    }
    return 0;
}
