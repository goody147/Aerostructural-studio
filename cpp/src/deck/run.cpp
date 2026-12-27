/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * run.cpp - analyses of an input deck and their result files (run.hpp).
 */
#include "deck/describe.hpp"
#include "deck/run.hpp"

#include "core/fpmode.hpp"
#include "core/parallel.hpp"
#include "core/version.hpp"
#include "deck/engine.hpp"
#include "deck/internal.hpp"
#include "deck/lateral.hpp"
#include "mb/balance.hpp"
#include "mb/loose.hpp"

#include <algorithm>
#include <atomic>
#include <cfenv>
#include <chrono>
#include <cmath>
#include <condition_variable>
#include <cstdarg>
#include <cstdio>
#include <cstring>
#include <exception>
#include <filesystem>
#include <functional>
#include <memory>
#include <mutex>
#include <thread>

#include <Eigen/LU>
#include <Eigen/SparseLU>

namespace rd {
namespace deck {

using namespace detail;

namespace {

typedef Eigen::Vector3d V3;
typedef std::complex<double> cplx;
const double kTwoPi = 6.283185307179586476925;

// rotation vector (angle in [0, pi] times the axis) of a rotation matrix, for output: unlike logmap, also near and at
// pi (the sign of the axis is then arbitrary)
V3 rotation_vector(const Eigen::Matrix3d& R) {
    const V3 w(R(2, 1) - R(1, 2), R(0, 2) - R(2, 0), R(1, 0) - R(0, 1));  // 2 sin(angle) axis
    const double s = 0.5 * w.norm(), c = 0.5 * (R.trace() - 1.0), th = std::atan2(s, c);
    if (c > 0.0 && s < 1e-12) return 0.5 * w;
    if (c > -0.9) return (th / (2.0 * s)) * w;
    const Eigen::Matrix3d B = 0.5 * (R + R.transpose()) - c * Eigen::Matrix3d::Identity();  // (1 - c) a a^T
    int k = 0;
    B.diagonal().maxCoeff(&k);
    V3 a = B.col(k).normalized();
    if (a.dot(w) < 0.0) a = -a;
    return th * a;
}

// ------------------------------------------------------------------------------------------ runs at the same time
// leaves a run whose result is not needed any more
struct Stopped {};

// Runs that go on at the same time. Each works on data of its own, on a thread of its own with the floating-point modes
// of the caller, and with a share of the threads of the program for the loops of its model. The runs start in their
// order; when there are more of them than threads, the later ones wait for the end of others.
class RunGroup {
public:
    typedef std::function<void(int)> Task;  // of the number of threads for the run
    std::atomic<bool> stop{false};          // the runs end as soon as they can

    RunGroup() = default;
    RunGroup(const RunGroup&) = delete;
    RunGroup& operator=(const RunGroup&) = delete;
    ~RunGroup() {
        stop = true;
        for (std::thread& t : th_) t.join();
    }
    void start(std::vector<Task> tasks, int threads) {
        tasks_ = std::move(tasks);
        done_.assign(tasks_.size(), 0);
        err_.assign(tasks_.size(), nullptr);
        std::fegetenv(&env_);
        const int slots = std::min(threads, int(tasks_.size()));
        for (int s = 0; s < slots; ++s) {
            const int share = threads / slots + (s < threads % slots ? 1 : 0);
            th_.emplace_back([this, share] { work(share); });
        }
    }
    // waits for the end of run k and throws what stopped it
    void wait(int k) {
        std::unique_lock<std::mutex> lk(mu_);
        cv_.wait(lk, [&] { return done_[k] != 0; });
        if (err_[k]) std::rethrow_exception(err_[k]);
    }

private:
    void work(int share) {
        std::fesetenv(&env_);
        const OwnPool pool;
        for (;;) {
            const int k = next_.fetch_add(1);
            if (k >= int(tasks_.size())) return;
            std::exception_ptr e;
            try {
                if (stop) throw Stopped();
                tasks_[k](share);
            } catch (...) {
                e = std::current_exception();
            }
            {
                std::lock_guard<std::mutex> lk(mu_);
                done_[k] = 1;
                err_[k] = e;
            }
            cv_.notify_all();
        }
    }

    std::vector<Task> tasks_;
    std::vector<std::thread> th_;
    std::atomic<int> next_{0};
    std::fenv_t env_;
    std::mutex mu_;  // of the members below
    std::condition_variable cv_;
    std::vector<char> done_;
    std::vector<std::exception_ptr> err_;
};

// ------------------------------------------------------------------------------------------------- run state
struct Runner {
    const std::vector<Block>& blocks;
    const RunOptions& opt;
    Observer* obs;
    Log& log;
    int threads;                              // of the models
    const std::atomic<bool>* stop = nullptr;  // of the group of runs to which this one belongs
    std::map<std::string, std::unique_ptr<Csv>> files;
    bool study = false;
    std::string study_name;
    double study_value = 0.0;
    RunSummary sum;
    long newton_iters = 0;
    // trim: its definition while a trim runs, the sum of the result rows of its analysis that enter the sensor values
    // and their number; no_files: the runs write no result files
    const Trim* trim = nullptr;
    std::vector<double> cap;
    int cap_n = 0;
    bool no_files = false;
    std::unique_ptr<Csv> trim_file;
    std::vector<char> left_out;  // per analysis of the deck: not run (empty: all run)
    DeckInfo info;               // results and graphs with the parameters of the last run that wrote files

    Runner(const std::vector<Block>& b, const RunOptions& o, Observer* ob, Log& l)
        : blocks(b), opt(o), obs(ob), log(l), threads(o.threads) {}

    void check_stop() const {
        if (stop && stop->load(std::memory_order_relaxed)) throw Stopped();
    }

    std::string path(const std::string& name) const { return opt.outdir + "/" + name; }
    // file of the given name, created with the header cols at its first use (study: parameter column first)
    Csv* file(const std::string& name, const std::vector<std::string>& cols) {
        if (opt.outdir.empty() || no_files) return nullptr;
        auto it = files.find(name);
        if (it != files.end()) return it->second.get();
        std::vector<std::string> c = cols;
        if (study) c.insert(c.begin(), study_name);
        Csv* f = new Csv(path(name), c);
        files[name].reset(f);
        return f;
    }
    void put(Csv* f, std::vector<double> v, const std::string& text = std::string(), int text_at = -1) {
        if (!f) return;
        if (study) {
            v.insert(v.begin(), study_value);
            if (text_at >= 0) ++text_at;
        }
        f->row(v, text, text_at);
    }

    std::vector<std::string> sensor_header(const BuiltModel& b, const char* first) const {
        std::vector<std::string> c{first};
        for (const Sensor& s : b.sensors)
            for (const std::string& x : sensor_columns(s)) c.push_back(x);
        return c;
    }
    std::vector<double> sensor_row(const BuiltModel& b, double first, const Vec& y, const Vec& yd, double t,
                                   double lam, const GenAlpha* ga) const {
        std::vector<double> v{first};
        for (const Sensor& s : b.sensors)
            for (double x : sensor_values(b, s, y, yd, t, lam, ga)) v.push_back(x);
        return v;
    }

    // result row of analysis a at the time t; grid: a regular output point (not the added final state)
    void capture(const Analysis& a, const std::vector<double>& row, double t, bool grid) {
        if (!trim || a.name != trim->analysis) return;
        if (a.type == "TIME" && trim->window > 0.0) {
            if (!grid || !(t > a.t_end - trim->window + 0.5 * a.dt)) return;
            if (cap_n == 0) cap.assign(row.size(), 0.0);
            for (size_t i = 0; i < row.size(); ++i) cap[i] += row[i];
            ++cap_n;
        } else {
            cap = row;
            cap_n = 1;
        }
    }

    void run_all(const std::map<std::string, double>& ov);
    void run_trim(const std::map<std::string, double>& ov, std::vector<double>& x);
    void run_static(BuiltModel& b, const Analysis& a, Vec& y, Vec& yd, bool& committed);
    void run_modes(BuiltModel& b, const Analysis& a, const Vec& y, const Vec& yd, bool balance);
    void run_time(BuiltModel& b, const Analysis& a, Vec& y, Vec& yd, bool& committed, bool fresh);
    void speed_curves(const Analysis& a, const std::vector<std::vector<double>>& rows);
    void run_engine(const Analysis& a);
    void log_wakes(const BuiltModel& b, const WakeIteration& w, bool start);
    void wake_file(const BuiltModel& b, const Analysis& a);
};

void Runner::run_all(const std::map<std::string, double>& ov) {
    std::unique_ptr<BuiltModel> b(new BuiltModel(build_model(blocks, ov, opt.expressions, threads)));
    if (!no_files) info = info_of(blocks, b->params, b->points);
    for (const std::string& n : b->notes) log("%s\n", remark(n).c_str());
    if (!b->points.empty()) {
        std::vector<std::string> cols;
        std::vector<double> v;
        for (const auto& kv : b->points) {
            cols.push_back(kv.first);
            v.push_back(kv.second);
        }
        put(file("points.csv", cols), v);
    }
    Vec y, yd;
    bool have = false, committed = true, after_time = false;
    double balanced = std::nan("");  // the state is the equilibrium under the loads times this factor
    bool air = true;  // the state holds the induced velocities and the wakes of all rotors and wings
    for (size_t k = 0; k < b->analyses.size(); ++k) {
        if (k < left_out.size() && left_out[k]) continue;
        const Analysis a = b->analyses[k];
        if (a.engine) {  // an engine alone: the state of the model is not used and not changed
            if (no_files) continue;  // runs of a trim that write no files
            log("\nanalysis %s (%s)\n", a.name.c_str(), a.type.c_str());
            const auto t0 = std::chrono::steady_clock::now();
            run_engine(a);
            log("   wall time %.2f s\n", seconds_since(t0));
            ++sum.analyses;
            continue;
        }
        check_stop();
        if (have && a.from_initial) {
            b.reset(new BuiltModel(build_model(blocks, ov, opt.expressions, threads)));
            have = false;
        }
        bool fresh = false;
        WakeIteration wi;  // of the wakes that start with the analysis
        wi.tol = 1e-6;
        wi.maxit = 60;
        if (!have) {  // a static analysis starts from rest (no initial motions) and finds the wakes itself
            const double lam0 = a.type == "TIME" ? a.load(0.0) : a.lam;
            try {
                initial_state(*b, y, yd, lam0, a.type != "STATIC" && a.motions != 0, a.type != "STATIC", &wi);
            } catch (const std::runtime_error& e) {
                throw Error(a.where + ": analysis '" + a.name + "': " + e.what());
            }
            have = true;
            committed = true;
            after_time = false;
            balanced = std::nan("");
            fresh = true;
            air = true;
        }
        const bool add = !fresh && a.motions == 1 && a.type != "STATIC";  // the state is that of a static analysis
        log("\nanalysis %s (%s)%s%s\n", a.name.c_str(), a.type.c_str(),
            fresh ? (k == 0 ? "" : ", from the initial conditions") : ", from the state of the previous analysis",
            add ? " with the initial motions" : "");
        if ((fresh && a.type != "STATIC" && a.motions != 0) || add) {
            const std::vector<std::string> notes = motion_notes(*b, add);
            for (size_t i = 0; i < notes.size() && i < 6; ++i) log("   warning: %s\n", notes[i].c_str());
            if (notes.size() > 6) log("   warning: %zu more objects with different velocities\n", notes.size() - 6);
        }
        const auto t0 = std::chrono::steady_clock::now();
        if (fresh && a.type != "STATIC") log_wakes(*b, wi, true);
        if (!air && !add && a.type != "STATIC") {
            start_wakes(b->m, y, a.type == "TIME" ? a.load(b->m.time) : a.lam, &wi);
            log_wakes(*b, wi, true);
            air = true;
        }
        if (a.type == "STATIC") {
            run_static(*b, a, y, yd, committed);
            after_time = false;
            balanced = a.lam;
            air = a.no_airloads.empty();
        } else if (a.type == "MODES" && add) {  // on a copy: the analysis leaves the state as it is
            BuiltModel copy = *b;
            Vec y1 = y, yd1 = Vec::Zero(copy.m.ndof);
            if (!committed) copy.m.commit(y1, yd1);
            add_motions(copy, y1, yd1, a.lam, &wi);
            log_wakes(copy, wi, true);
            run_modes(copy, a, y1, yd1, false);
        } else if (a.type == "MODES") {
            run_modes(*b, a, y, yd, !after_time && balanced != a.lam);
        } else {
            if (add) {
                yd.setZero();
                if (!committed) b->m.commit(y, yd);
                committed = true;
                add_motions(*b, y, yd, a.load(b->m.time), &wi);
                log_wakes(*b, wi, true);
                air = true;
            }
            run_time(*b, a, y, yd, committed, !after_time);
            after_time = true;
        }
        log("   wall time %.2f s\n", seconds_since(t0));
        ++sum.analyses;
    }
}

// iterations of the vortex wakes at the start of an analysis or at a static state
void Runner::log_wakes(const BuiltModel& b, const WakeIteration& w, bool start) {
    if (start && !w.inflow)
        log("   warning: no solution of the equations of the induced velocities at the start; the last iterate is "
            "used\n");
    if (b.m.wake.lines.empty()) return;
    log("   wakes%s: %d iterations, last changes %.1e of the circulation and %.1e of the length of a line%s\n",
        start ? " at the start" : "", w.iterations, w.load_change, w.change,
        w.converged ? "" : ": not steady in the axes of the lines; they develop in the analysis");
}

// layers of the vortex wakes from the lines (layer 0) to their ends: positions of the trailing vortices at the edges of
// the strips and their strengths from each layer to the next one
void Runner::wake_file(const BuiltModel& b, const Analysis& a) {
    if (!a.wake_file) return;
    Csv* f = file(a.name + "_wake.csv", {"line", "layer", "age", "edge", "x1", "x2", "x3", "strength"});
    if (!f) return;
    for (const WakeLine& l : b.m.wake.lines)
        for (int k = 0; k <= l.K; ++k)
            for (int e = 0; e <= l.n; ++e) {
                const double* x = l.node(k, e);
                put(f, {double(k), l.age(k), double(e), x[0], x[1], x[2],
                        WakeSystem::trailing_strength(l, std::min(k, l.K - 1), e)}, l.name, 0);
            }
}

void Runner::run_engine(const Analysis& a) {
    const EngineStudy& s = *a.engine;
    if (a.type == "ENGINE_FILE") {
        if (opt.outdir.empty()) return;
        const std::string name = a.name + ".gpe";
        FILE* f = std::fopen(path(name).c_str(), "wb");
        if (!f) throw Error("cannot write '" + path(name) + "'");
        std::fwrite(s.text.data(), 1, s.text.size(), f);
        std::fclose(f);
        log("   file %s written from the %s\n", name.c_str(), s.label.c_str());
        return;
    }
    int text_at = -1;
    const std::vector<std::string> cols = engine_columns(s, text_at);
    Csv* f = file(a.name + ".csv", cols);
    log("   %s: %zu flight conditions, %s\n", s.label.c_str(), s.flights.size(),
        s.balanced >= 0 ? "fuel flow at zero net torque of a spool"
                        : s.limits.empty() ? "given fuel flows" : "fuel flow at the first limit");
    const int bad = engine_performance(
        s, log, [&](const std::vector<double>& v, const std::string& text) { put(f, v, text, text_at); });
    if (bad > 0) log("   warning: %d rows without a steady state or without a limit point (column status)\n", bad);
}

// names for a message: "A", "A and B" or "A, B and C", at most six
static std::string some_names(std::vector<std::string> names) {
    if (names.size() > 6) {
        const size_t more = names.size() - 5;
        names.resize(5);
        names.push_back(std::to_string(more) + " more");
    }
    std::string s;
    for (size_t i = 0; i < names.size(); ++i) s += (i == 0 ? "" : i + 1 == names.size() ? " and " : ", ") + names[i];
    return s;
}

// motions of a model without a restoring force: their nodes, with a beam in place of its inner nodes, their axes and,
// if they turn at different speeds as gears do, the ratio of these
static std::string motion_list(const BuiltModel& b, const Loose& l) {
    std::string s;
    for (size_t k = 0; k < l.motions.size(); ++k) {
        if (k == 4 && l.motions.size() > 5) return s + "; and " + std::to_string(l.motions.size() - k) + " more";
        const LooseMotion& a = l.motions[k];
        std::vector<std::string> names;
        std::string ratio;
        bool differ = false;
        for (size_t i = 0; i < a.nodes.size(); ++i) {
            const std::string& full = b.names[OBJ_NODE][a.nodes[i]];
            const std::string name = full.substr(0, full.find(':'));
            if (std::find(names.begin(), names.end(), name) != names.end()) continue;
            names.push_back(name);
            if (a.speeds.empty()) continue;
            differ = differ || std::fabs(a.speeds[i] - a.speeds[0]) > 1e-3;
            if (names.size() <= 6)
                ratio += (names.size() > 1 ? " : " : "") + fmt_g(std::round(a.speeds[i] * 1e3) / 1e3 + 0.0);
        }
        s += (k > 0 ? "; " : "") + some_names(names) + (a.turns ? " turn" : " move") + (names.size() == 1 ? "s" : "");
        if (!a.same_axis) continue;
        s += a.turns ? " about (" : " along (";
        for (int i = 0; i < 3; ++i) s += (i > 0 ? ", " : "") + fmt_g(std::round(a.axis[i] * 1e3) / 1e3 + 0.0);
        s += ")";
        if (differ) s += " at speeds in the ratio " + ratio + (names.size() > 6 ? " and so on" : "");
    }
    return s;
}

// sentence on those of the motions in which gears turn together, empty if there is none
static std::string rolling_gears(const BuiltModel& b, const Loose& l) {
    size_t n = 0;
    for (const LooseMotion& a : l.motions) {
        const auto moves = [&](int node) { return std::find(a.nodes.begin(), a.nodes.end(), node) != a.nodes.end(); };
        bool rolls = false;
        for (const GearPair& g : b.m.gears) rolls = rolls || (a.turns && moves(g.n1) && moves(g.n2));
        n += rolls;
    }
    if (n == 0) return "";
    return std::string(". In ") +
           (n < l.motions.size() ? std::to_string(n) + " of them" : n > 1 ? "these motions" : "this motion") +
           " the gears roll on each other as in operation, and no mesh is strained";
}

static std::string shared_joints(const BuiltModel& b, const Loose& l) {
    std::string s;
    for (const std::vector<int>& set : l.joints) {
        std::vector<std::string> names;
        for (int k : set) names.push_back(b.names[OBJ_JOINT][k]);
        s += s.empty() ? "" : "; ";
        s += names.size() == 1 ? "the joint " + names[0] + " holds a motion that is held already"
                               : "the joints " + some_names(names) + " hold the same motion of a part";
    }
    return s + ", and the reactions are not determined: leave a joint out, let one hold less (SPHERICAL instead of "
               "REVOLUTE), or give a part of the load path a stiffness";
}

// the springs without @FREE_ROTATION whose nodes have turned relative to each other by more than a quarter of a turn,
// as a message; empty if there is none
static std::string wound_springs(const BuiltModel& b, const Vec& y) {
    const Model& m = b.m;
    std::vector<std::string> names;
    double most = 0.0;
    for (size_t i = 0; i < m.springs.size(); ++i) {
        const Spring& s = m.springs[i];
        if (s.free_rotation) continue;
        const Eigen::Matrix3d Q = node_rotation(m, y, s.na).transpose() * node_rotation(m, y, s.nb);
        const double angle = std::acos(std::min(std::max(0.5 * (Q.trace() - 1.0), -1.0), 1.0));
        if (angle < 0.5 * kPi) continue;
        names.push_back("'" + b.names[OBJ_SPRING][i] + "'");
        most = std::max(most, angle);
    }
    if (names.empty()) return "";
    char turned[80];
    std::snprintf(turned, sizeof turned, " %s turned by %.0f deg",
                  names.size() > 1 ? "have" : "has", most * 180.0 / kPi);
    return (names.size() > 1 ? "the springs " : "the spring ") + some_names(names) + turned +
           ", and a spring measures the rotation of its nodes relative to each other only up to half a turn. A bearing "
           "of a turning shaft needs @FREE_ROTATION {YES} with spring axis 1 (@AXES) along the shaft";
}

// what a static solution at the state y lacks, as the end of a message; empty if every motion is held once
static std::string loose_text(const BuiltModel& b, const Vec& y, double lam) {
    Loose l = loose_parts(b.m, y, 0.0);
    const Vec change = l.motions.empty() ? Vec() : change_to_balance(b.m, y, lam);
    if (change.size() > 0) l = loose_parts(b.m, y + change, lam);  // the motions that the loads do not hold either
    std::string s;
    if (!l.motions.empty())
        s = std::string(change.size() > 0 ? "nothing holds " : "nothing but the loads holds ") +
            std::to_string(l.motions.size()) +
            (l.motions.size() > 1 ? " motions" : " motion") + " of the model: " + motion_list(b, l) +
            ". A static analysis needs a joint, a spring or @PRESCRIBED_ROTATION against each motion "
            "(@HOLD_ROTATIONS holds the rotation of the parts with an initial motion)" +
            (b.m.wa.norm() > 0.0 ? "; for motions that the loads of the turning frame hold, more @LOAD_STEPS can help"
                                 : "");
    if (!l.joints.empty()) s += (s.empty() ? "" : "; ") + shared_joints(b, l);
    return s;
}

void Runner::run_static(BuiltModel& b, const Analysis& a, Vec& y, Vec& yd, bool& committed) {
    Model& m = b.m;
    struct Hold {  // engines and governors hold their states, also in the outputs of the analysis
        Model& m;
        const bool was, air;
        Hold(Model& m_, const std::vector<int>& no_airloads)
            : m(m_), was(m_.hold_states), air(no_airloads.empty()) {
            m.hold_states = true;
            if (!air) m.leave_out_airloads(no_airloads);
        }
        ~Hold() {
            m.hold_states = was;
            m.holds.clear();
            if (!air) m.leave_out_airloads({});
        }
    } hold(m, a.no_airloads);
    if (!a.no_airloads.empty()) {
        std::string names;
        for (int k : a.no_airloads) names += (names.empty() ? "" : ", ") + m.rotors[k].name;
        log("   without the airloads of %s\n", names.c_str());
    }
    if (a.hold_rotations) {
        m.holds = rotation_holds(b);
        if (m.holds.empty())
            log("   note: @HOLD_ROTATIONS: no object of an initial motion turns in the analysis frame\n");
    }
    Newton nw;
    nw.maxit = a.maxit;
    nw.rtol = a.rtol;
    Csv* f = file(a.name + ".csv", sensor_header(b, "load_factor"));
    yd.setZero();
    std::vector<Eigen::Matrix3d> first;  // rotations of the nodes before the analysis
    for (size_t n = 0; n < m.nodes.size(); ++n) first.push_back(node_rotation(m, y, int(n)));
    std::shared_ptr<const Loose> load_held;
    for (int k = 1; k <= a.load_steps; ++k) {
        if (!committed) {
            m.commit(y, yd);
            committed = true;
        }
        const double lam = a.lam * double(k) / a.load_steps;
        const Vec before = y;
        NewtonResult r;
        WakeIteration w;
        try {
            r = solve_steady(nw, m, y, lam, &w);
        } catch (const std::runtime_error& e) {
            const bool wakes = !m.wake.lines.empty() && !m.wake.started;  // the wakes have no start
            const std::string loose = wakes ? "" : loose_text(b, before, lam);
            throw Error(a.where + ": analysis '" + a.name + "': load step " + std::to_string(k) + ": " +
                        (wakes ? e.what() + std::string(" (a static analysis has the lines at rest in the analysis "
                                                        "frame)")
                               : loose.empty() ? e.what() + std::string("; a part that nothing holds against a "
                                                                        "rotation or a displacement has no static "
                                                                        "equilibrium")
                                               : loose));
        }
        committed = false;
        if (!load_held) load_held = r.load_held;
        if (!r.converged && !w.converged && w.iterations == w.maxit)
            throw Error(a.where + ": analysis '" + a.name + "': load step " + std::to_string(k) + " (load factor " +
                        fmt_g(lam) + "): the wakes did not become steady in " + std::to_string(w.maxit) +
                        " iterations; last changes: " + fmt_g(w.load_change) + " of the circulation, " +
                        fmt_g(w.change) + " of the length of a line (a larger @CORE_RADIUS or a shorter wake can "
                        "help; a rotor in hover needs a TIME analysis)");
        if (!r.converged) {
            const std::string at = a.where + ": analysis '" + a.name + "': load step " + std::to_string(k) +
                                   " (load factor " + fmt_g(lam) + ") did not converge in " +
                                   std::to_string(r.iters) + " iterations";
            const std::string loose = loose_text(b, before, lam);
            if (!loose.empty()) throw Error(at + ": " + loose);
            std::string h;
            for (double x : r.rnorm) h += " " + fmt_g(x);
            throw Error(at + "; for large deflections more @LOAD_STEPS can help; residual norms:" + h);
        }
        log("   load step %d of %d, load factor %s: %d Newton iterations%s\n", k, a.load_steps, fmt_g(lam).c_str(),
            r.iters, r.at_floor ? " (roundoff floor)" : "");
        log_wakes(b, w, false);
        const std::vector<double> row = sensor_row(b, lam, y, yd, m.time, lam, nullptr);
        put(f, row);
        capture(a, row, m.time, true);
        if (obs) obs->point(b, a, y, yd, lam, nullptr);
    }
    if (!m.holds.empty()) {  // torques that hold the parts: the moment balance without the holds
        std::vector<RotationHold> holds;
        holds.swap(m.holds);
        Vec r;
        assemble(m, y, y, Vec::Zero(m.ndof), 1.0, 1.0, 0.0, a.lam, r, nullptr);
        double torque = 0.0;
        int node = holds[0].node;
        for (const RotationHold& h : holds) {
            const double t = std::fabs(h.axis.dot(r.segment<3>(m.nodes[h.node].dof + 3)));
            if (t > torque) {
                torque = t;
                node = h.node;
            }
        }
        log("   %zu part%s held against rotation about the axis of the initial motion; largest torque %.4g (node %s)\n",
            holds.size(), holds.size() > 1 ? "s" : "", torque, b.names[OBJ_NODE][node].c_str());
        m.holds.swap(holds);
    }
    if (!no_files) {
        double turn = 0.0;
        for (size_t n = 0; n < m.nodes.size() && load_held; ++n) {  // |R1 - R0| = 2 sqrt(2) sin(angle / 2)
            const double chord = (node_rotation(m, y, int(n)) - first[n]).norm() / std::sqrt(8.0);
            turn = std::max(turn, 2.0 * std::asin(std::min(chord, 1.0)));
        }
        if (turn > 20.0 * kPi / 180.0) {
            const bool spins = !a.hold_rotations && !rotation_holds(b).empty();
            log("   %s only the loads hold these parts: %s; in this analysis they turn by up to %.4g deg%s\n",
                spins ? ("warning: " + a.name + ":").c_str() : "note:", motion_list(b, *load_held).c_str(),
                turn * 180.0 / kPi,
                spins ? ". @HOLD_ROTATIONS {YES} holds the rotation of the parts with an initial motion" : "");
        }
        const Growth g = m.ndof <= 50000 ? growing_motions(m, y, a.lam, 12) : Growth();
        if (!g.rates.empty())
            log("   warning: %s: this equilibrium is not stable: a small disturbance grows as exp(%.4g t), t in s\n",
                a.name.c_str(), g.rates[0]);
    }
    wake_file(b, a);
    // node table at the last load step
    if (Csv* g = file(a.name + "_nodes.csv", {"node", "x1", "x2", "x3", "u1", "u2", "u3", "r1", "r2", "r3"})) {
        for (size_t n = 0; n < m.nodes.size(); ++n) {
            const Node& nd = m.nodes[n];
            const V3 u = nd.fixed ? V3::Zero().eval() : V3(y.segment<3>(nd.dof));
            const V3 r = rotation_vector(node_rotation(m, y, int(n)));
            put(g, {nd.x0[0], nd.x0[1], nd.x0[2], u[0], u[1], u[2], r[0], r[1], r[2]}, b.names[OBJ_NODE][n], 0);
        }
    }
}

// warning about the modes md of a model at rest whose state y is not the equilibrium under its loads, if a frequency
// differs by more than 1 % from that in the equilibrium or, if no equilibrium is found, from that without the loads;
// "" otherwise
static std::string missing_loads(const BuiltModel& b, const Analysis& a, const Vec& y, const Vec& yd,
                                 const Modes& md) {
    const Model& m = b.m;
    if (!m.rotors.empty() || !m.wake.lines.empty() || m.ndof > 20000) return "";
    for (const Node& nd : m.nodes)
        if (!nd.fixed && yd.segment<6>(nd.dof).cwiseAbs().maxCoeff() > 1e-9) return "";
    const auto frequencies = [&](const Modes& q, size_t free) {  // the free motions have the frequency zero
        std::vector<double> f(a.w_lo > 0.0 ? 0 : free, 0.0);
        for (const cplx& s : q.s) f.push_back(std::fabs(s.imag()) / kTwoPi);
        return f;
    };
    const std::vector<double> f = frequencies(md, md.free_motions);
    const auto change = [](double p, double q) { return p == q ? 0.0 : std::fabs(p - q) / std::max(p, q); };
    const auto other_frequency = [&](const Vec& at, double lam) -> std::string {  // the first one that differs
        cplx sigma;
        int computed = 0;
        bool dense = true;
        // A mode at a limit of the range can lie on the other side of it in the other state. The other list has a wider
        // range, and its modes belong to those of this analysis with the shift of the index that changes them least.
        const Modes q = modes_range(m, at, Vec::Zero(m.ndof), lam, 0.8 * a.w_lo, 1.25 * a.w_hi, false, sigma, computed,
                                    dense);
        const std::vector<double> g = frequencies(q, q.free_motions > 0 ? loose_parts(m, at, lam).motions.size() : 0);
        const int nf = int(f.size()), ng = int(g.size());
        double least = std::numeric_limits<double>::infinity();
        int shift = 0;
        for (int k = 0; k <= std::max(ng - 1, 0); ++k) {
            double sum = 0.0;
            for (int i = 0; i < nf; ++i) sum += i + k < ng ? change(f[i], g[i + k]) : 1.0;
            if (sum < least) least = sum, shift = k;
            if (a.w_lo <= 0.0) break;  // both lists start at the frequency zero
        }
        for (int i = 0; i < nf && i + shift < ng; ++i)
            if (change(f[i], g[i + shift]) > 0.01) {
                char text[80];
                std::snprintf(text, sizeof text, "%.4g Hz in place of %.4g Hz", g[i + shift], f[i]);
                return text;
            }
        return "";
    };
    const std::string state = "the state of this analysis is not the equilibrium under the loads of the model, and ";
    try {
        Vec e = y;
        bool found = false;
        try {
            found = Newton().solve_static(m, e, a.lam).converged;
        } catch (const std::runtime_error&) {
        }
        const std::string text = found ? other_frequency(e, a.lam) : other_frequency(y, 0.0);
        if (text.empty()) return "";
        if (found)
            return state + "their effect on the frequencies is missing: in equilibrium, a mode has " + text +
                   ". Put an analysis of the type STATIC before this one";
        const std::string loose = loose_text(b, y, a.lam);
        return state + "its frequencies are not those of an oscillation about it. A static analysis finds no "
                       "equilibrium" + (loose.empty() ? "" : ": " + loose);
    } catch (const std::exception&) {
        return "";
    }
}

// speeds and fuel flow of the latest solution of the gas path of an engine
static std::string engine_state_text(const EngineElem& e) {
    std::string o;
    char s[48];
    for (int k = 0; k < e.core.P.nspool; ++k) {
        std::snprintf(s, sizeof s, "%s%.0f", k ? " and " : "", e.core.tried.N[k]);
        o += s;
    }
    std::snprintf(s, sizeof s, " rpm, fuel flow %.4g kg/s", e.core.tried.Wf);
    return o + s;
}

void Runner::run_modes(BuiltModel& b, const Analysis& a, const Vec& y, const Vec& yd, bool balance) {
    // the circulations of an eigenvector are taken as constant along the wakes in their present positions, also after
    // a time analysis, whose equations hold the older vorticity
    if (b.m.wake.started) b.m.wake.steady_influence(wake_points(b.m, y, false), b.m.threads);
    const Model& m = b.m;
    const bool range = a.w_hi > 0.0;
    cplx sigma = a.shift;
    if (!range) {
        const std::string where = a.where + ": analysis '" + a.name + "': ";
        double c = 0.0;
        if (a.shift_given) {
            c = shift_condition(m, y, yd, a.lam, a.shift, a.steady_spin);
            if (!(c < 1e13))
                throw Error(where + "the shift is at an eigenvalue. A model with a part that turns or moves freely has "
                                    "eigenvalues at zero: give another shift, or none");
            if (c > 1e10)
                log("   warning: the shift is close to an eigenvalue; relative errors of the eigenvalues up to "
                    "approximately %.0e\n", 1e-16 * c);
        } else {
            sigma = regular_shift(m, y, yd, a.lam, a.steady_spin, c);
            if (!(c < 1e13))
                throw Error(where + "the equations are singular with every shift: a coordinate of the model has "
                                    "neither mass nor stiffness, or a part is far stiffer than the others");
            if (sigma != 0.0)
                log("   note: the model has eigenvalues at zero (a part turns or moves freely); shift %s\n",
                    fmt_g(sigma.real()).c_str());
        }
    }
    int computed = 0;
    bool dense = !a.sparse;
    Modes md;
    try {
        md = range ? modes_range(m, y, yd, a.lam, a.w_lo, a.w_hi, a.steady_spin, sigma, computed, dense)
             : a.sparse ? modes_sparse(m, y, yd, a.lam, a.nev, sigma, a.ncv, a.tol, a.eig_maxit, a.steady_spin)
                        : modes(m, y, yd, a.lam, sigma.real(), a.steady_spin);
    } catch (const std::runtime_error& e) {
        if (!range || !std::strstr(e.what(), "singular")) throw;
        const Loose l = loose_parts(m, y, a.lam);
        throw Error(a.where + ": analysis '" + a.name + "': the equations are singular: a motion has neither inertia "
                    "nor stiffness" +
                    (l.motions.empty() ? "" : ". The motions that nothing holds: " + motion_list(b, l)));
    }
    if (a.sparse && md.nconv < a.nev)
        log("   warning: %d of %d eigenpairs converged\n", std::max(md.nconv, 0), a.nev);
    for (size_t k = 0; k < m.engines.size(); ++k)
        if (m.engines[k].core.lost)
            log("   warning: engine %s: the gas path has no steady state here (%s); the modes hold for the derivatives "
                "of its last torques\n",
                b.names[OBJ_ENGINE][k].c_str(), engine_state_text(m.engines[k]).c_str());
    if (!range && !a.sparse && a.nev > 0 && int(md.s.size()) > a.nev) {
        md.s.resize(a.nev);
        md.shape.conservativeResize(Eigen::NoChange, a.nev);
    }
    if (obs) {
        obs->point(b, a, y, yd, a.lam, nullptr);
        obs->modes(b, a, md);
    }
    if (range)
        log("   %zu modes between %s and %s Hz (%s solver, %d eigenvalues)%s\n", md.s.size(),
            fmt_g(a.w_lo / kTwoPi).c_str(), fmt_g(a.w_hi / kTwoPi).c_str(), dense ? "dense" : "sparse", computed,
            a.steady_spin ? " about a steady spin" : "");
    bool rest = range && !a.steady_spin;  // the state of the analysis is one at rest
    for (const Node& nd : m.nodes)
        rest = rest && (nd.fixed || yd.segment<6>(nd.dof).cwiseAbs().maxCoeff() <= 1e-9);
    const bool zeros = md.free_motions > 0;
    if (zeros) {
        // At rest these are the motions without a stiffness: with a damper, one eigenvalue of such a motion is not
        // zero.
        Loose l;
        if (!a.steady_spin) l = loose_parts(m, y, a.lam);
        const bool known = !l.motions.empty() || (rest && m.ndof <= 200000);
        if (known) md.free_motions = int(l.motions.size());
        const std::string what = known ? motion_list(b, l) : "a part or the whole model turns or moves freely";
        if (md.free_motions > 0)
            log("   note: %s: the model has eigenvalues at zero, which are not in the list: %d %s without a restoring "
                "force (%s)%s\n", a.name.c_str(), md.free_motions, md.free_motions > 1 ? "motions" : "motion",
                what.c_str(), rolling_gears(b, l).c_str());
    }
    // also growing motions outside the circle of the solver, or so slow for the range that they look like free motions
    if (rest && md.free_motions == 0 && (!dense || zeros) && m.ndof <= 50000)
        for (double rate : growing_motions(m, y, a.lam, 12).rates) {
            bool listed = false;
            for (double r : md.growing) listed = listed || std::fabs(r - rate) < 1e-3 * rate;
            if (!listed) md.growing.push_back(rate);
        }
    std::sort(md.growing.begin(), md.growing.end());
    if (!md.growing.empty()) {
        const size_t n = md.growing.size();
        const std::string what = n > 1 ? "the fastest of " + std::to_string(n) + " motions" : std::string("a motion");
        log("   warning: %s: the state is not stable: %s without oscillation grows as exp(%.4g t), t in s\n",
            a.name.c_str(), what.c_str(), md.growing.back());
    }
    if (range && balance && !a.steady_spin) {
        const std::string text = missing_loads(b, a, y, yd, md);
        if (!text.empty()) log("   warning: %s: %s\n", a.name.c_str(), text.c_str());
    }
    if (range && md.s.empty())
        log("   warning: %s: no mode has a frequency between %s and %s rad/s (%s and %s Hz)\n", a.name.c_str(),
            fmt_g(a.w_lo).c_str(), fmt_g(a.w_hi).c_str(), fmt_g(a.w_lo / kTwoPi).c_str(),
            fmt_g(a.w_hi / kTwoPi).c_str());
    if (!range)
        log("   %zu eigenvalues (%s solver, shift %s%+gi)%s\n", md.s.size(), a.sparse ? "sparse" : "dense",
            fmt_g(sigma.real()).c_str(), sigma.imag(), a.steady_spin ? " about a steady spin" : "");
    const SpinState sp = spin_state(m, yd);
    if (a.steady_spin) {
        std::string part = "no part turns";
        if (sp.body >= 0) part = "rigid body " + b.names[OBJ_BODY][sp.body];
        for (const BeamInfo& bi : b.beams)
            if (sp.elem >= bi.elem0 && sp.elem < bi.elem0 + bi.nelem)
                part = "element " + std::to_string(sp.elem - bi.elem0 + 1) + " of beam " + bi.name;
        log("   steady spin: angular velocities up to %s rad/s in the analysis frame; largest relative asymmetry of a "
            "turning part about its spin axis %.1e%s\n", fmt_g(sp.speed).c_str(), sp.asymmetry,
            sp.asymmetry > 1e-9 ? (" (" + part + ")").c_str() : "");
        if (sp.asymmetry > 1e-3)
            log("   warning: %s is not symmetric about its spin axis; the eigenvalues are those of the equations at "
                "the current angle of the parts\n", part.c_str());
    } else if (sp.speed > 1e-6) {
        log("   note: parts turn in the analysis frame (up to %s rad/s); the eigenvalues are those of the equations "
            "frozen at this state. @STEADY_SPIN {YES} gives the whirl about a steady spin\n",
            fmt_g(sp.speed).c_str());
    }
    const int nshow = std::min<int>(int(md.s.size()), 12);
    for (int i = 0; i < nshow; ++i) {
        const cplx s = md.s[i];
        log("   %3d  s = %14.6e %+14.6ei   f = %12.6g Hz   damping ratio %10.3e\n", i + 1, s.real(), s.imag(),
            std::fabs(s.imag()) / kTwoPi, std::abs(s) > 0.0 ? -s.real() / std::abs(s) : 0.0);
    }
    if (Csv* f = file(a.name + "_eigenvalues.csv", {"mode", "real", "imag", "frequency_hz", "damping_ratio"}))
        for (size_t i = 0; i < md.s.size(); ++i) {
            const cplx s = md.s[i];
            put(f, {double(i + 1), s.real(), s.imag(), std::fabs(s.imag()) / kTwoPi,
                    std::abs(s) > 0.0 ? -s.real() / std::abs(s) : 0.0});
        }
    if (a.nshapes <= 0 || opt.outdir.empty()) return;
    // full eigenvectors phi = (sigma - s) (K + sigma D)^-1 D E x at the nodes
    Eigen::SparseMatrix<double> K, D;
    linearize(m, y, yd, a.lam, K, D, a.steady_spin);
    typedef Eigen::SparseMatrix<cplx> SpC;
    const SpC Dc = D.cast<cplx>();
    SpC A = K.cast<cplx>() + sigma * Dc;
    A.makeCompressed();
    Eigen::SparseLU<SpC, Eigen::COLAMDOrdering<int>> lu;
    lu.compute(A);
    if (lu.info() != Eigen::Success) {
        log("   warning: K + sigma D is singular; mode shapes not written\n");
        return;
    }
    std::vector<std::string> cols{"mode", "node", "x1", "x2", "x3"};
    for (const char* c : {"u1", "u2", "u3", "r1", "r2", "r3"}) {
        cols.push_back(std::string(c) + "_re");
        cols.push_back(std::string(c) + "_im");
    }
    Csv* f = file(a.name + "_shapes.csv", cols);
    // model size: diagonal of the box around the node positions (1 m for a model at one point)
    V3 lo = m.nodes.empty() ? V3::Zero().eval() : m.nodes[0].x0, hi = lo;
    for (const Node& nd : m.nodes) {
        lo = lo.cwiseMin(nd.x0);
        hi = hi.cwiseMax(nd.x0);
    }
    const double size = (hi - lo).norm() > 0.0 ? (hi - lo).norm() : 1.0;
    int written = 0;
    for (size_t i = 0; i < md.s.size() && written < a.nshapes; ++i) {
        const cplx s = md.s[i];
        if (s.imag() < 0.0) continue;  // one of each conjugate pair
        Eigen::VectorXcd xe = Eigen::VectorXcd::Zero(m.ndof);
        for (size_t j = 0; j < md.rate_dofs.size(); ++j) xe[md.rate_dofs[j]] = md.shape(j, i);
        const Eigen::VectorXcd rhs = Dc * xe;
        const Eigen::VectorXcd phi = (sigma - s) * lu.solve(rhs);
        // scale: the largest node displacement component becomes 1; in a mode whose displacements are below 1e-6 of
        // the largest rotation times the model size (torsion, free rotation: the displacements are roundoff), the
        // largest rotation component becomes 1
        cplx ub = 0.0, rb = 0.0;
        for (const Node& nd : m.nodes)
            if (!nd.fixed)
                for (int c = 0; c < 3; ++c) {
                    if (std::abs(phi[nd.dof + c]) > std::abs(ub)) ub = phi[nd.dof + c];
                    if (std::abs(phi[nd.dof + 3 + c]) > std::abs(rb)) rb = phi[nd.dof + 3 + c];
                }
        cplx big = std::abs(ub) > 1e-6 * size * std::abs(rb) ? ub : rb;
        if (std::abs(big) == 0.0) big = 1.0;
        for (size_t n = 0; n < m.nodes.size(); ++n) {
            const Node& nd = m.nodes[n];
            std::vector<double> v{double(i + 1), nd.x0[0], nd.x0[1], nd.x0[2]};
            for (int c = 0; c < 6; ++c) {
                const cplx z = nd.fixed ? cplx(0.0) : phi[nd.dof + c] / big;
                v.push_back(z.real());
                v.push_back(z.imag());
            }
            put(f, v, b.names[OBJ_NODE][n], 1);
        }
        ++written;
    }
}

void Runner::run_time(BuiltModel& b, const Analysis& a, Vec& y, Vec& yd, bool& committed, bool fresh) {
    Model& m = b.m;
    if (!committed) {  // static state: fold the rotations, rates from the equations
        yd.setZero();
        m.commit(y, yd);
        committed = true;
        // the model is at rest in the analysis frame: so are the nodes whose rates the equations do not determine
        consistent_rates(m, y, a.load(m.time), yd, 1000, nullptr, b.held_rates.empty() ? nullptr : &b.held_rates);
    }
    GenAlpha ga(a.dt, a.rho);
    ga.newton.maxit = a.maxit;
    ga.newton.rtol = a.rtol;
    ga.newton.update = a.jacobian;
    ga.newton.reuse_rate = a.reuse_rate;
    // a time step has no unique solution if joints hold the same motion of a part
    const auto shared = [&]() {
        const Loose l = loose_parts(m, y, 0.0);
        return l.joints.empty() ? std::string() : "; " + shared_joints(b, l);
    };
    if (fresh && a.start) {
        bool started = false;
        try {
            started = ga.start(m, y, yd, a.load(m.time), b.held_rates.empty() ? nullptr : &b.held_rates);
        } catch (const std::runtime_error& e) {
            throw Error(a.where + ": analysis '" + a.name + "': the start procedure: " + e.what() + shared());
        }
        if (!started)
            throw Error(a.where + ": analysis '" + a.name + "': the start procedure did not converge" + shared());
    }
    Csv* f = file(a.name + ".csv", sensor_header(b, "time"));
    std::vector<std::vector<double>> samples;  // rows of the output points at equal intervals, for the speed curves
    {
        const std::vector<double> row = sensor_row(b, m.time, y, yd, m.time, a.load(m.time), &ga);
        put(f, row);
        if (a.curves) samples.push_back(row);
    }
    if (obs) obs->point(b, a, y, yd, a.load(m.time), &ga);
    const double t0 = m.time;
    const int steps = int(std::lround((a.t_end - t0) / a.dt));
    if (steps < 1) {
        char times[160];
        std::snprintf(times, sizeof times, "the final time %.6g s is not after the start time %.6g s%s", a.t_end, t0,
                      t0 > 0.0 ? "; the time runs on from the analysis before" : "");
        throw Error(a.where + ": analysis '" + a.name + "': " + times);
    }
    log("   %d steps of %s s from t = %s s, spectral radius %s%s\n", steps, fmt_g(a.dt).c_str(), fmt_g(t0).c_str(),
        fmt_g(a.rho).c_str(), fresh ? (a.start ? ", start procedure" : "") : ", rates of the previous analysis");
    long its = 0;
    int itmax = 0, floors = 0;
    const auto w0 = std::chrono::steady_clock::now();
    double t_report = 0.0;  // progress: after each 5 percent of the steps, at most once per second, and every 10 s
    int s_report = 0;
    struct Lost {  // steps at the end of which an engine has no steady state of its gas path
        int steps = 0;
        double first = 0.0, last = 0.0;
        std::string state;
    };
    std::vector<Lost> lost(m.engines.size());
    std::vector<MapUse> maps;
    for (const EngineElem& e : m.engines) maps.emplace_back(e.core.gp);
    for (int s = 1; s <= steps; ++s) {
        check_stop();
        const double ta = m.time + ga.af * a.dt;
        NewtonResult r;
        try {
            r = ga.step(m, y, yd, a.load(ta));
        } catch (const std::runtime_error& e) {
            if (f) f->flush();
            const bool turn = std::string(e.what()).find("rotation angle") != std::string::npos;
            const std::string wound = turn ? wound_springs(b, y) : "";
            throw Error(a.where + ": analysis '" + a.name + "': the step to t = " + fmt_g(m.time + a.dt) + " s: " +
                        (!wound.empty() ? wound :
                         turn ? "a joint, a spring or a beam turns by half a turn or more in one step; a smaller "
                                "@TIME_STEP is needed, at most 1/20 of the time of one turn at the largest speed"
                              : e.what() + shared()));
        }
        if (!r.converged) {
            if (f) f->flush();
            std::string h;
            for (double x : r.rnorm) h += " " + fmt_g(x);
            throw Error(a.where + ": analysis '" + a.name + "': the step to t = " + fmt_g(m.time + a.dt) +
                        " s did not converge in " + std::to_string(r.iters) + " iterations; residual norms:" + h);
        }
        its += r.iters;
        itmax = std::max(itmax, r.iters);
        floors += r.at_floor;
        for (size_t k = 0; k < m.engines.size(); ++k) {
            const EngineElem& e = m.engines[k];
            if (!e.core.lost) {
                if (e.core.have_last) maps[k].add(e.core.last);
                continue;
            }
            Lost& l = lost[k];
            if (l.steps++ == 0) {
                l.first = m.time;
                l.state = engine_state_text(e);
                log("   note: engine %s: no steady state of the gas path at t = %s s (%s); its last torques stay\n",
                    b.names[OBJ_ENGINE][k].c_str(), fmt_g(m.time).c_str(), l.state.c_str());
            }
            l.last = m.time;
        }
        if (s % a.every == 0 || s == steps) {  // output points, and the final state
            const double lam = a.load(m.time);
            const std::vector<double> row = sensor_row(b, m.time, y, yd, m.time, lam, &ga);
            put(f, row);
            capture(a, row, m.time, s % a.every == 0);
            if (a.curves && s % a.every == 0) samples.push_back(row);
            if (obs) obs->point(b, a, y, yd, lam, &ga);
        }
        if (opt.verbose) {
            const double since = seconds_since(w0) - t_report;
            if (since > 10.0 || (since > 1.0 && 20.0 * (s - s_report) >= steps)) {
                log.console("   t = %s s (%d of %d steps)\n", fmt_g(m.time).c_str(), s, steps);
                t_report += since;
                s_report = s;
            }
        }
    }
    log("   Newton iterations per step: mean %.2f, max %d; %d steps stopped at the roundoff floor\n",
        double(its) / steps, itmax, floors);
    if (a.jacobian != Newton::EVERY_ITERATION)
        log("   Jacobians formed: %ld (one per %.2f steps); %ld steps repeated by Newton's method\n",
            ga.newton.jacobians,
            ga.newton.jacobians > 0 ? double(steps) / ga.newton.jacobians : 0.0, ga.newton.repeats);
    for (size_t k = 0; k < lost.size(); ++k)
        if (lost[k].steps > 0)
            log("   warning: engine %s: the gas path has no steady state in %d of %d steps, from t = %s s (%s) to "
                "t = %s s. The last torques before them act in these steps, so the results from that time on do not "
                "describe the engine. Possible causes: a load torque or a governor with the wrong sign, a fuel flow "
                "that is too small or too large, speeds outside the maps\n",
                b.names[OBJ_ENGINE][k].c_str(), lost[k].steps, steps, fmt_g(lost[k].first).c_str(),
                lost[k].state.c_str(), fmt_g(lost[k].last).c_str());
    for (size_t k = 0; k < maps.size(); ++k)
        for (const MapUse::Exit& x : maps[k].exits())
            if (x.always)
                log("   warning: engine %s: the speed of %s stays outside its map (%s), which is continued linearly "
                    "there%s\n", b.names[OBJ_ENGINE][k].c_str(), x.component.c_str(), x.where.c_str(), x.hint.c_str());
    if (!m.wake.lines.empty()) log("   wakes: %ld evaluations of the velocities of their nodes\n", m.wake.evaluations);
    wake_file(b, a);
    sum.time_steps += steps;
    newton_iters += its;
    sum.newton_max = std::max(sum.newton_max, itmax);
    sum.at_floor += floors;
    if (a.curves) speed_curves(a, samples);
}

// curves against speed of a time analysis from the rows of its output points (time, then the sensor values)
void Runner::speed_curves(const Analysis& a, const std::vector<std::vector<double>>& rows) {
    const SpeedCurves& c = *a.curves;
    const int n = int(rows.size());
    if (n < 3) throw Error(a.where + ": analysis '" + a.name + "': the speed curves need three output points or more");
    lat::Records r;
    r.body = c.bodies;
    r.body_angle.assign(c.bodies.size(), std::vector<double>(n));
    r.x.resize(n, c.records.size());
    for (int k = 0; k < n; ++k) {
        r.t.push_back(rows[k][0]);
        r.angle.push_back(rows[k][1 + c.angle] / c.ratio);
        for (size_t i = 0; i < c.bodies.size(); ++i) r.body_angle[i][k] = rows[k][1 + c.body_angle[i]];
        for (size_t j = 0; j < c.records.size(); ++j) {
            const SpeedCurves::Record& q = c.records[j];
            r.x(k, j) = std::complex<double>(rows[k][1 + q.y], q.z >= 0 ? rows[k][1 + q.z] : 0.0);
        }
    }
    for (const SpeedCurves::Record& q : c.records) {
        r.label.push_back(q.label);
        r.role.push_back(q.role);
    }
    // reference speed: the rate of the angle by differences of second order (exact for a constant acceleration)
    const double h = r.t[1] - r.t[0];
    r.speed.resize(n);
    for (int k = 1; k + 1 < n; ++k) r.speed[k] = (r.angle[k + 1] - r.angle[k - 1]) / (2.0 * h);
    r.speed[0] = (-3.0 * r.angle[0] + 4.0 * r.angle[1] - r.angle[2]) / (2.0 * h);
    r.speed[n - 1] = (3.0 * r.angle[n - 1] - 4.0 * r.angle[n - 2] + r.angle[n - 3]) / (2.0 * h);
    lat::Curves cv;
    try {
        if (c.options.method == lat::CurveOptions::DEMODULATION) {
            if (n < 16) throw std::runtime_error("the demodulation needs more than 15 output points; use @CURVE_METHOD "
                                                 "{FIT} or a longer run");
            if (!(c.options.w_lowpass / kPi * h < 1.0))
                throw std::runtime_error("@LOWPASS_FREQUENCY must be below half the rate of the output points");
        }
        cv = lat::summarize(r, c.options);
    } catch (const std::exception& e) {
        throw Error(a.where + ": analysis '" + a.name + "': speed curves: " + e.what());
    }
    std::vector<std::string> cols = {"speed", "speed_from", "speed_to"};
    cols.insert(cols.end(), cv.name.begin(), cv.name.end());
    Csv* f = file(a.name + "_curves.csv", cols);
    auto cell = [](double v) {
        if (std::isnan(v)) return std::string("nan");
        char s[40];
        std::snprintf(s, sizeof s, "%.17g", v);
        return std::string(s);
    };
    for (int k = 0; f && k + 1 < int(cv.edges.size()); ++k) {
        std::vector<std::string> cells;
        if (study) cells.push_back(cell(study_value));
        cells.push_back(cell(0.5 * (cv.edges[k] + cv.edges[k + 1])));
        cells.push_back(cell(cv.edges[k]));
        cells.push_back(cell(cv.edges[k + 1]));
        for (int j = 0; j < int(cv.name.size()); ++j) cells.push_back(cell(cv.y(k, j)));
        f->line(cells);
    }
    const double lowest = *std::min_element(r.speed.begin(), r.speed.end());
    const double highest = *std::max_element(r.speed.begin(), r.speed.end());
    log("   speed curves: %d samples of %zu records in %zu speed bins of %s, speeds %s to %s\n", n, c.records.size(),
        cv.edges.size() - 1, fmt_g(c.options.bin).c_str(), fmt_g(lowest).c_str(), fmt_g(highest).c_str());
}

void Runner::run_trim(const std::map<std::string, double>& ov, std::vector<double>& xstart) {
    const BuiltModel base = build_model(blocks, ov, opt.expressions, threads);
    const Trim t = base.trim;
    const int n = int(t.params.size());
    typedef Eigen::VectorXd VecX;
    VecX x(n), step(n), target(n), tol(n);
    for (int j = 0; j < n; ++j) {
        for (const auto& kv : base.params)
            if (kv.first == t.params[j]) x[j] = kv.second;
        if (int(xstart.size()) == n) x[j] = xstart[j];
        step[j] = t.steps[j];
        target[j] = t.targets[j];
        tol[j] = t.tolerances[j];
    }
    trim = &t;
    struct Reset {  // leaves the runner as it was, also when a run throws
        Runner& r;
        ~Reset() {
            r.trim = nullptr;
            r.no_files = false;
            r.threads = r.opt.threads;
            r.stop = nullptr;
        }
    } reset{*this};
    int runs = 0;
    // sensor values of a run of r at the parameters xv; with files, the result files of the run replace those of the
    // run before
    auto run_at = [&](Runner& r, const VecX& xv, bool with_files) {
        std::map<std::string, double> o = ov;
        for (int j = 0; j < n; ++j) o[t.params[j]] = xv[j];
        r.cap_n = 0;
        r.no_files = !with_files;
        if (with_files) r.files.clear();
        r.run_all(o);
        r.no_files = false;
        if (r.cap_n == 0)
            throw Error(t.where + ": @TRIM: analysis '" + t.analysis + "' has no output point" +
                        (t.window > 0.0 ? " in the averaging time" : ""));
        VecX v(n);
        for (int i = 0; i < n; ++i) v[i] = r.cap[1 + t.column[i]] / r.cap_n;
        return v;
    };
    auto evaluate = [&](const VecX& xv, bool with_files) {
        ++runs;
        return run_at(*this, xv, with_files);
    };
    auto perturbed = [&](const VecX& xv, int j) {
        VecX xp = xv;
        xp[j] += step[j];
        return xp;
    };
    // With more than one thread, the runs for the sensitivities go on at the same time. Those of the first iteration
    // start together with the first run, whose sensor values then show whether they are needed. The log receives the
    // text of the runs in the order in which one thread computes them. An observer sees one run after the other.
    struct Side {  // the run for the sensitivities to one parameter
        Log log;
        Runner r;
        VecX v;
        explicit Side(Runner& of) : log(&of.log), r(of.blocks, of.opt, nullptr, log) {
            r.trim = of.trim;
            r.left_out = of.left_out;
        }
    };
    const bool together = opt.threads > 1 && !obs;
    std::vector<std::unique_ptr<Side>> side;
    std::unique_ptr<RunGroup> group;  // destroyed, and its runs ended, before their data
    auto start_group = [&](const VecX& xv, VecX* first) {  // first: takes the values of the run at xv, with files
        group.reset(new RunGroup);
        side.clear();
        std::vector<RunGroup::Task> tasks;
        if (first) {
            stop = &group->stop;
            tasks.push_back([&, xv, first](int nt) {
                threads = nt;
                *first = run_at(*this, xv, !study);
            });
        }
        for (int j = 0; j < n; ++j) {
            side.emplace_back(new Side(*this));
            Side* s = side.back().get();
            s->r.stop = &group->stop;
            const VecX xp = perturbed(xv, j);
            tasks.push_back([&run_at, s, xp](int nt) {
                s->r.threads = nt;
                s->v = run_at(s->r, xp, false);
            });
        }
        group->start(std::move(tasks), opt.threads);
    };
    auto ratio = [&](const VecX& v) { return ((v - target).cwiseAbs().array() / tol.array()).maxCoeff(); };
    std::vector<std::string> cols{"iteration"};
    for (const std::string& s : t.params) cols.push_back(s);
    for (const std::string& s : t.columns) cols.push_back(s);
    cols.push_back("error_ratio");
    if (!opt.outdir.empty() && !trim_file) {
        std::vector<std::string> c = cols;
        if (study) c.insert(c.begin(), study_name);
        trim_file.reset(new Csv(path("trim.csv"), c));
    }
    auto report = [&](int it, const VecX& xv, const VecX& v, double err) {
        std::string s = "trim iteration " + std::to_string(it) + ":";
        for (int j = 0; j < n; ++j) s += " " + t.params[j] + " = " + fmt_g(xv[j]);
        s += ";";
        for (int j = 0; j < n; ++j) s += " " + t.columns[j] + " = " + fmt_g(v[j]);
        log("\n== %s; largest ratio of error to tolerance %s\n", s.c_str(), fmt_g(err).c_str());
        std::vector<double> row{double(it)};
        for (int j = 0; j < n; ++j) row.push_back(xv[j]);
        for (int j = 0; j < n; ++j) row.push_back(v[j]);
        row.push_back(err);
        put(trim_file.get(), row);
        if (trim_file) trim_file->flush();
    };
    // in a parameter study the files collect the rows of all values, so the runs of the iteration write none and the
    // trimmed state is run once more
    const bool files_in_loop = !study;
    log("\n== trim: %d parameters, sensor values of analysis '%s'\n", n, t.analysis.c_str());
    VecX v(n);
    if (together) {
        log("   up to %d runs at the same time: the first one and those of the sensitivities\n",
            std::min(opt.threads, n + 1));
        start_group(x, &v);
        group->wait(0);
        ++runs;
        threads = opt.threads;
        stop = nullptr;
    } else {
        v = evaluate(x, files_in_loop);
    }
    double err = ratio(v);
    report(0, x, v, err);
    if (err <= 1.0) group.reset();
    Eigen::MatrixXd J(n, n);  // d v / d (x / step)
    bool differences = true;
    int it = 0;
    while (err > 1.0) {
        if (it == t.maxit)
            throw Error(t.where + ": @TRIM: not converged in " + std::to_string(t.maxit) +
                        " iterations; largest ratio of error to tolerance " + fmt_g(err));
        ++it;
        if (differences) {
            const int before = group ? 1 : 0;  // runs of the group before those of the sensitivities
            if (together && !group) start_group(x, nullptr);
            for (int j = 0; j < n; ++j) {
                const VecX xp = perturbed(x, j);
                log("\n== trim: sensitivities to %s (%s)\n", t.params[j].c_str(), fmt_g(xp[j]).c_str());
                if (!group) {
                    J.col(j) = evaluate(xp, false) - v;
                    continue;
                }
                side[j]->log.release();
                group->wait(before + j);
                ++runs;
                J.col(j) = side[j]->v - v;
                const Runner& r = side[j]->r;
                sum.analyses += r.sum.analyses;
                sum.time_steps += r.sum.time_steps;
                sum.newton_max = std::max(sum.newton_max, r.sum.newton_max);
                sum.at_floor += r.sum.at_floor;
                newton_iters += r.newton_iters;
            }
            group.reset();
        }
        Eigen::FullPivLU<Eigen::MatrixXd> lu(J);
        if (lu.rank() < n)
            throw Error(t.where + ": @TRIM: the sensitivities of the sensor values to the parameters are singular");
        VecX ds = lu.solve(target - v);  // change of x / step
        if (!t.max_change.empty()) {
            double f = 1.0;
            for (int j = 0; j < n; ++j) {
                const double d = std::fabs(ds[j] * step[j]);
                if (d > t.max_change[j]) f = std::min(f, t.max_change[j] / d);
            }
            ds *= f;
        }
        VecX xn, vn;
        double errn = 0.0;
        for (int cut = 0;; ++cut) {
            xn = x + ds.cwiseProduct(step);
            vn = evaluate(xn, files_in_loop);
            errn = ratio(vn);
            if (errn < err || cut == 3) break;
            log("\n== trim: the step raised the error ratio to %s and is cut in half\n", fmt_g(errn).c_str());
            ds *= 0.5;
        }
        differences = !(errn <= 0.5 * err);
        if (!differences) {
            const VecX dv = (vn - v) - J * ds;
            J += dv * (ds.transpose() / ds.squaredNorm());
        }
        x = xn;
        v = vn;
        err = errn;
        report(it, x, v, err);
    }
    trim = nullptr;  // the run of the trimmed state is not part of the iteration
    if (!files_in_loop) {
        std::map<std::string, double> o = ov;
        for (int j = 0; j < n; ++j) o[t.params[j]] = x[j];
        run_all(o);
        ++runs;
    }
    std::string s;
    for (int j = 0; j < n; ++j) s += std::string(j ? ", " : "") + t.params[j] + " = " + fmt_g(x[j]);
    log("\n== trim converged in %d iterations and %d runs: %s\n", it, runs, s.c_str());
    xstart.assign(x.data(), x.data() + n);
    sum.trim_iterations = it;
    sum.trim_runs = runs;
    sum.trim_params = xstart;
    sum.trim_values.assign(v.data(), v.data() + n);
}

}  // namespace

// ------------------------------------------------------------------------------------------------- sensors
std::vector<std::string> sensor_columns(const Sensor& s) {
    std::vector<std::string> c;
    for (int i : s.comps) c.push_back(s.name + "." + s.labels[i]);
    return c;
}

std::vector<double> sensor_values(const BuiltModel& b, const Sensor& s, const Vec& y, const Vec& yd, double t,
                                  double lam, const GenAlpha* ga) {
    const Model& m = b.m;
    std::vector<double> all;
    auto add3 = [&](const V3& v) { all.insert(all.end(), {v[0], v[1], v[2]}); };
    const std::string& T = s.type;
    // rates at the time of the state: those of the time integrator belong to a time shifted by a part of the step
    const bool shift = ga && ga->rate_shift.size() == yd.size();
    Vec at_state;
    auto rates = [&]() -> const Vec& {
        if (!shift) return yd;
        at_state = yd + ga->rate_shift;
        return at_state;
    };
    if (s.kind == OBJ_NODE) {
        const Node& nd = m.nodes[s.index];
        const V3 u = nd.fixed ? V3::Zero().eval() : V3(y.segment<3>(nd.dof));
        if (T == "DISPLACEMENT") {
            add3(u);
        } else if (T == "POSITION") {
            add3(nd.x0 + u);
        } else if (T == "ROTATION") {
            add3(rotation_vector(node_rotation(m, y, s.index)));
        } else if (T == "WAKE_VELOCITY") {
            add3(m.wake.velocities({V3(nd.x0 + u)})[0]);
        } else {
            V3 v, w;
            node_velocity(m, y, rates(), s.index, v, w);
            add3(T == "VELOCITY" ? v : w);
        }
    } else if (s.kind == OBJ_BODY) {
        const RigidBody& rb = m.bodies[s.index];
        const Eigen::Matrix3d R = node_rotation(m, y, rb.node);
        const V3 p = y.segment<3>(rb.dof), h = y.segment<3>(rb.dof + 3);
        Vec6 Pb;
        if (rb.spatial) Pb << R.transpose() * p, R.transpose() * h;
        else Pb << p, h;
        if (T == "MOMENTUM") {
            add3(rb.spatial ? p : V3(R * p));
            add3(rb.spatial ? h : V3(R * h));
        } else if (!rb.invertible) {  // the momenta do not hold the rotation of a point mass
            V3 v, w;
            node_velocity(m, y, rates(), rb.node, v, w);
            add3(T == "VELOCITY" ? v : w);
        } else {
            const Vec6 VW = rb.Minv * Pb;
            add3(R * (T == "VELOCITY" ? VW.head<3>() : VW.tail<3>()));
        }
    } else if (s.kind == OBJ_BEAM) {
        const GebElement& e = m.elems[b.beams[s.index].elem0 + s.sub];
        // with structural damping, the forces of the strains and of their rates
        for (int i = 0; i < 6; ++i) {
            const int k = e.dof + 6 + i;
            all.push_back(e.damp != 0.0 ? y[k] + e.damp * (yd[k] + (shift ? ga->rate_shift[k] : 0.0)) : y[k]);
        }
    } else if (s.kind == OBJ_JOINT) {
        const Joint& j = m.joints[s.index];
        if (T == "REACTION") {
            const Vec6 r = ga && ga->joint_alpha.size() == m.joints.size() ? ga->joint_alpha[s.index]
                                                                            : joint_reaction(m, y, s.index);
            for (int i = 0; i < 6; ++i) all.push_back(r[i]);
        } else {
            const Eigen::Matrix3d Q = node_rotation(m, y, j.na).transpose() * node_rotation(m, y, j.nb);
            all.push_back(j.phi_ref + j.n0.dot(rotation_vector(Eigen::Matrix3d(j.Qref.transpose() * Q))));
        }
    } else if (s.kind == OBJ_SPRING && T == "DEFORMATION") {
        const Vec6 q = spring_deformation(m, y, s.index);
        for (int i = 0; i < 6; ++i) all.push_back(q[i]);
    } else if (s.kind == OBJ_SPRING) {
        // forces of the deformations and of their rates
        const Eigen::Matrix<double, kSpringAux, 1> v = spring_output(m, y, rates(), s.index);
        for (int i = 0; i < (T == "FORCE" ? 6 : 5); ++i) all.push_back(v[(T == "FORCE" ? 0 : 6) + i]);
    } else if (s.kind == OBJ_ROTARY_LOAD) {
        double Om = 0.0, Tq = 0.0;
        rotary_load_output(m, y, rates(), s.index, t, lam, Om, Tq);
        all = {Om, Tq};
    } else if (s.kind == OBJ_GEAR) {
        const rdgear::Output o = ga && ga->gear_alpha.size() == m.gears.size() ? ga->gear_alpha[s.index]
                                                                               : gear_output(m, y, rates(), s.index);
        all = {o.theta_m, o.delta_t, o.delta_n[0], o.delta_n[1], o.Ftot, o.Faxial, double(o.state)};
    } else if (s.kind == OBJ_ENGINE && T == "ENGINE_GAS_PATH") {
        const EngineElem& e = m.engines[s.index];
        const rdengine::Output o = engine_output(m, y, rates(), s.index, t);
        const bool ok = o.gas_status == 0;  // zeros without a gas-path solution
        auto val = [&](double x) { return ok ? x : 0.0; };
        all = {val(o.gas.W), val(o.gas.far4), val(o.gas.Fn), val(o.gas.Fg)};
        for (int c = 0; c < gp_ncomp(e.core.gp); ++c)
            all.insert(all.end(), {val(o.gas.st[c].Pt), val(o.gas.st[c].Tt)});
    } else if (s.kind == OBJ_ENGINE) {
        const EngineElem& e = m.engines[s.index];
        const rdengine::Output o = engine_output(m, y, rates(), s.index, t);
        for (int k = 0; k < e.core.P.nspool; ++k) all.insert(all.end(), {o.Omega[k], o.N[k], o.T[k], o.Tc[k]});
        double wf = e.Wf ? e.Wf(t) : 0.0;
        if (e.fuel_gov >= 0) {
            const GovernorElem& g = m.governors[e.fuel_gov];
            wf = g.core.output_value(y[g.dof + g.core.P.iY]);
        }
        all.push_back(wf);
        all.push_back(double(o.gas_status));
        // power that a spool gives to its shaft: through the coupling of an internal spool, else to its node
        for (int k = 0; k < e.core.P.nspool; ++k)
            all.push_back((e.core.P.sp[k].mode == 1 ? o.Tc[k] : o.T[k]) * o.Omega[k]);
    } else if (s.kind == OBJ_GOVERNOR) {
        const rdgovernor::Output o = governor_output(m, y, rates(), s.index, t);
        all = {o.Om, o.e, o.uc, o.y, o.yout, o.xI};
    } else if (s.kind == OBJ_ROTOR) {
        const RotorOutput o = rotor_output(m, y, s.index, lam, &rates());
        if (T == "ROTOR") {
            all = {o.T, o.Q, o.P, o.vi};
            add3(o.force);
            add3(o.moment);
        } else if (T == "ROTOR_STATION_WAKE") {
            all = {o.points[s.sub].G};
            add3(o.points[s.sub].v);
        } else {
            const RotorPointOutput& q = o.points[s.sub];
            all = {q.r, q.alpha, q.mach, q.cl, q.cd, q.cm, q.va, q.vt, q.F, q.dT, q.dQ};
        }
    } else if (s.kind == OBJ_WING) {
        const RotorOutput o = rotor_output(m, y, s.index, lam, &rates());
        if (T == "WING") {
            add3(o.force);
            add3(o.moment);
        } else if (T == "WING_STATION_WAKE") {
            all = {o.points[s.sub].G};
            add3(o.points[s.sub].v);
        } else {
            const RotorPointOutput& q = o.points[s.sub];
            all = {q.alpha, q.mach, q.W, q.cl, q.cd, q.cm};
        }
    } else if (T == "ENERGY") {
        const double K = kinetic_energy(m, y), U = strain_energy(m, y), G = gravity_energy(m, y, lam);
        all = {K, U, G, K + U + G};
    } else {
        add3(linear_momentum(m, y));
        add3(angular_momentum(m, y));
    }
    std::vector<double> out;
    for (int i : s.comps) out.push_back(all[i]);
    return out;
}

// ------------------------------------------------------------------------------------------------- driver
namespace {

// Analyses that do not run when only the named ones are asked for (empty: all run). An analysis of the model that
// continues from another one needs the analyses before it, back to the last one that starts from the initial
// conditions, for its starting state; of those, a modal analysis that itself continues leaves the state as it is and
// is left out. also receives the names of the analyses that run without being named.
std::vector<char> analyses_left_out(const std::vector<Analysis>& an, const std::vector<std::string>& named,
                                    std::vector<std::string>& also) {
    if (named.empty()) return std::vector<char>();
    const size_t n = an.size();
    std::vector<std::string> names;
    for (const Analysis& a : an) names.push_back(a.name);
    check_selected(named, names);
    std::vector<char> is_named(n, 0), fresh(n, 0);
    bool first = true;
    for (size_t k = 0; k < n; ++k) {
        is_named[k] = std::find(named.begin(), named.end(), an[k].name) != named.end();
        if (an[k].engine) continue;
        fresh[k] = first || an[k].from_initial;  // starts from the initial conditions
        first = false;
    }
    std::vector<char> run = is_named;
    for (size_t k = 0; k < n; ++k) {
        if (!is_named[k] || an[k].engine || fresh[k]) continue;
        for (size_t j = k; j-- > 0;) {
            if (an[j].engine) continue;
            if (fresh[j] || an[j].type != "MODES") run[j] = 1;
            if (fresh[j]) break;
        }
    }
    std::vector<char> out(n, 0);
    for (size_t k = 0; k < n; ++k) {
        out[k] = !run[k];
        if (run[k] && !is_named[k]) also.push_back(an[k].name);
    }
    return out;
}

}  // namespace

RunSummary run_blocks(const std::vector<Block>& blocks, const std::string& deck_name, const RunOptions& opt,
                      Observer* obs) {
    if (is_lateral(blocks)) return run_lateral(blocks, deck_name, opt);  // lateral model (deck/lateral.hpp)
    const FlushSubnormals flush(opt.flush_subnormals);  // for the whole run, restored at its end
    const auto t0 = std::chrono::steady_clock::now();
    // errors of the deck stop the run before any file
    const BuiltModel base = build_model(blocks, opt.overrides, opt.expressions, opt.threads);
    if (!base.study_param.empty() && (opt.overrides.count(base.study_param) || opt.expressions.count(base.study_param)))
        throw Error("parameter '" + base.study_param + "' is varied by the parameter study of the deck and cannot be "
                    "set on the command line");
    const std::shared_ptr<DeckView> view = std::make_shared<DeckView>(*describe(blocks, base));
    std::vector<std::string> also;
    const std::vector<char> left_out = analyses_left_out(base.analyses, opt.analyses, also);
    if (base.trim.active())
        for (size_t k = 0; k < left_out.size(); ++k)
            if (left_out[k] && base.analyses[k].name == base.trim.analysis)
                throw Error(base.trim.where + ": @TRIM: analysis '" + base.trim.analysis +
                            "' is not among the analyses selected on the command line");
    for (size_t k = 0; k < left_out.size(); ++k)
        if (left_out[k]) view->not_run.push_back(base.analyses[k].name);
    if (!opt.outdir.empty()) {
        std::error_code ec;
        std::filesystem::create_directories(opt.outdir, ec);
        if (ec) throw Error("cannot create the results folder '" + opt.outdir + "': " + ec.message());
    }
    Log log(opt.outdir.empty() ? std::string() : opt.outdir + "/log.txt", opt.verbose);
    const Model& m = base.m;
    log("rotordyn %s\ndeck %s\n", RD_VERSION, deck_name.c_str());
    log("model: %zu nodes, %zu beam elements in %zu beams, %zu rigid bodies, %zu springs, %zu rotary loads, %zu "
        "joints, %zu gear meshes, %zu engines, %zu governors; %d unknowns\n", m.nodes.size(), m.elems.size(),
        base.beams.size(), m.bodies.size(), m.springs.size(), m.rotary_loads.size(), m.joints.size(), m.gears.size(),
        m.engines.size(), m.governors.size(), m.ndof);
    if (!m.wake.lines.empty())
        log("wakes: %zu lifting lines with %d points\n", m.wake.lines.size(), m.wake.npoints());
    if (!base.params.empty()) {
        log("parameters:");
        for (const auto& kv : base.params) log(" %s = %s", kv.first.c_str(), fmt_g(kv.second).c_str());
        log("\n");
    }
    log_overrides(log, opt.overrides, opt.expressions, base.params);
    log("%zu sensors, %zu analyses\n", base.sensors.size(), base.analyses.size());
    if (!left_out.empty()) {
        std::vector<std::string> sel;
        for (size_t k = 0; k < left_out.size(); ++k)
            if (!left_out[k] && std::find(also.begin(), also.end(), base.analyses[k].name) == also.end())
                sel.push_back(base.analyses[k].name);
        log("analyses selected on the command line: %s\n", name_list(sel).c_str());
        if (!also.empty())
            log("analyses that run as well, for the state from which the selected ones start: %s\n",
                name_list(also).c_str());
    }
    if (opt.threads > 1) log("Jacobian assembly on %d threads\n", opt.threads);
    if (opt.flush_subnormals)
        log(FlushSubnormals::supported() ? "subnormal numbers flushed to zero\n"
                                         : "subnormal numbers not flushed to zero: not available on this processor\n");
    if (base.analyses.empty()) log("warning: the deck defines no analysis\n");
    const std::string unused = unused_parameters(blocks, deck_name);
    if (!unused.empty()) log("%s\n", unused.c_str());
    Runner R(blocks, opt, obs, log);
    R.left_out = left_out;
    try {
        std::vector<double> xtrim;  // trimmed parameters: the starting values of the next trim of a study
        if (base.study_param.empty()) {
            if (base.trim.active()) R.run_trim(opt.overrides, xtrim);
            else R.run_all(opt.overrides);
            view->info = R.info;  // with the trimmed parameters
        } else {
            R.study = true;
            R.study_name = base.study_param;
            for (double v : base.study_values) {
                std::map<std::string, double> ov = opt.overrides;
                ov[base.study_param] = v;
                R.study_value = v;
                log("\n== parameter study: %s = %s\n", base.study_param.c_str(), fmt_g(v).c_str());
                if (base.trim.active()) R.run_trim(ov, xtrim);
                else R.run_all(ov);
                view->study_info.emplace_back(v, R.info);
            }
        }
    } catch (const std::exception& e) {  // the log file ends with the error (the caller reports it)
        log.file_only("\nerror: %s\n", e.what());
        throw;
    }
    R.sum.newton_mean = R.sum.time_steps ? double(R.newton_iters) / R.sum.time_steps : 0.0;
    R.sum.wall = seconds_since(t0);
    R.sum.view = view;
    log("\nfinished: %d analyses in %.2f s\n", R.sum.analyses, R.sum.wall);
    return R.sum;
}

RunSummary run_deck(const std::string& path, const RunOptions& opt, Observer* obs) {
    return run_blocks(parse_file(path), path, opt, obs);
}

}  // namespace deck
}  // namespace rd
