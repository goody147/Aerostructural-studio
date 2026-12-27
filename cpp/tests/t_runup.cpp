// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026 RotorDyn Studio contributors
//
// t_runup.cpp - run-ups of the lateral model in the time domain (src/lat/runup, src/lat/nonlinear) and their decks.
//
//   (1) routines against values of SciPy and of a separate Python implementation of the lateral model, which is not
//       part of this distribution (tests/ref_runup.txt; below: the Python model): the speed schedule, the forces of the
//       three laws, the low-pass filter, and the curves against speed of records given by formulas; the rule for
//       samples on the edge of a speed bin;
//   (2) the deck tests/decks/runup_feature.rdk: linear run-up, dwell and run-down of a model with two rotors that turn
//       in opposite directions, speed tables and cross-coupled links, against the time integration of the Python model;
//   (3) the deck tests/decks/runup_laws.rdk, the same layout with a squeeze film, a contact with friction and a linear
//       law: linear run-up from a ramp; equilibrium at rest; nonlinear run-ups with the three reductions against the
//       Python model; the bore of the contact centered on the position of the journal at rest;
//   (4) a cross-coupled bearing stiffness in the nonlinear path, with every mode, against the linear run-up;
//   (5) the result files of the deck driver hold the numbers of the functions;
//   (6) errors of run-up decks and of models that cannot be run;
//   (7) bodies with a spin table or a constant spin speed and links with a power law of the speed in both run-ups,
//       against the same model with a speed ratio, against the linear run-up, against closed forms and a numerical
//       integration; the synchronous curves of other bodies against records given by a formula.
//
// Each comparison prints the difference it measured. The tolerances are 10 to 50 times the differences measured when
// the test was written.
//
//   t_runup [folder of the tests] [folder for result files]
//   (defaults tests and build/t_runup; run from the folder cpp)
#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include "core/process.hpp"
#include "deck/lateral.hpp"

using namespace rd;
typedef std::complex<double> cplx;

static bool all_ok = true;
static std::string g_tests = "tests", g_out = "build/t_runup";
static const double kRpm = rd::kPi / 30.0;
static const double kNaN = std::numeric_limits<double>::quiet_NaN();

static void check(const std::string& what, bool ok) {
    std::printf("  %-110s %s\n", what.c_str(), ok ? "OK" : "FAIL");
    all_ok = all_ok && ok;
}

static double num(const std::string& s) { return std::strtod(s.c_str(), nullptr); }
static int integer(const std::string& s) { return std::atoi(s.c_str()); }

// ------------------------------------------------------------------------------------------------- files
// lines of a reference file as tokens; comment lines are skipped
struct RefFile {
    std::vector<std::vector<std::string>> lines;
    size_t at = 0;
    explicit RefFile(const std::string& path) {
        std::ifstream f(path);
        if (!f) throw std::runtime_error("cannot open " + path);
        for (std::string l; std::getline(f, l);) {
            if (l.empty() || l[0] == '#') continue;
            std::istringstream is(l);
            std::vector<std::string> t;
            for (std::string w; is >> w;) t.push_back(w);
            if (!t.empty()) lines.push_back(t);
        }
    }
    const std::vector<std::string>& next(const char* key = nullptr) {
        if (at >= lines.size()) throw std::runtime_error("reference file: unexpected end");
        const std::vector<std::string>& t = lines[at++];
        if (key && t[0] != key)
            throw std::runtime_error(std::string("reference file: expected ") + key + ", found " + t[0]);
        return t;
    }
    std::vector<double> numbers() {
        std::vector<double> v;
        for (const std::string& w : next()) v.push_back(num(w));
        return v;
    }
};

struct Table {
    std::vector<std::string> cols;
    std::vector<std::vector<std::string>> rows;
    int col(const std::string& name) const {
        for (size_t i = 0; i < cols.size(); ++i)
            if (cols[i] == name) return int(i);
        throw std::runtime_error("no column " + name);
    }
    double value(size_t r, const std::string& name) const { return num(rows[r][col(name)]); }
};
static Table read_csv(const std::string& path) {
    std::ifstream f(path);
    if (!f) throw std::runtime_error("cannot open " + path);
    Table t;
    bool first = true;
    for (std::string l; std::getline(f, l);) {
        if (!l.empty() && l.back() == '\r') l.pop_back();
        if (l.empty()) continue;
        std::vector<std::string> cells;
        std::istringstream is(l);
        for (std::string c; std::getline(is, c, ',');) cells.push_back(c);
        if (first) t.cols = cells;
        else t.rows.push_back(cells);
        first = false;
    }
    return t;
}
static bool exists(const std::string& path) { return bool(std::ifstream(path)); }
static std::string read_text(const std::string& path) {
    std::ifstream f(path, std::ios::binary);
    if (!f) throw std::runtime_error("cannot open " + path);
    std::ostringstream s;
    s << f.rdbuf();
    return s.str();
}

static const deck::LatAnalysis& find(const deck::LatDeck& d, const char* name) {
    for (const deck::LatAnalysis& a : d.analyses)
        if (a.name == name) return a;
    throw std::runtime_error(std::string("the deck has no analysis ") + name);
}
static int link_index(const lat::Model& m, const char* name) {
    for (size_t i = 0; i < m.links.size(); ++i)
        if (m.links[i].name == name) return int(i);
    throw std::runtime_error(std::string("no link ") + name);
}

// records of the reference file: time, speed [rpm], angle and one complex column per label
struct RefRecords {
    std::vector<double> t, rpm, phi;
    std::vector<std::string> label;
    Eigen::MatrixXcd x;
};
static RefRecords read_records(RefFile& ref, const char* tag) {
    const std::vector<std::string> h = ref.next("records");
    if (h[1] != tag) throw std::runtime_error(std::string("reference file: expected the records ") + tag);
    RefRecords r;
    const int ns = integer(h[2]), nr = integer(h[3]);
    for (int j = 0; j < nr; ++j) r.label.push_back(h[4 + j]);
    r.x.resize(ns, nr);
    for (int i = 0; i < ns; ++i) {
        const std::vector<double> v = ref.numbers();
        r.t.push_back(v[0]);
        r.rpm.push_back(v[1]);
        r.phi.push_back(v[2]);
        for (int j = 0; j < nr; ++j) r.x(i, j) = cplx(v[3 + 2 * j], v[4 + 2 * j]);
    }
    return r;
}

// largest difference of the records relative to the largest magnitude of each reference record; also the largest
// differences of time, speed (relative to the largest speed) and angle
struct RecordDiff {
    double worst = 0.0, time = 0.0, speed = 0.0, angle = 0.0;
    std::string label;
    bool complete = true;
};
static RecordDiff compare(const RefRecords& ref, const lat::Records& rec) {
    RecordDiff d;
    d.complete = rec.samples() == int(ref.t.size());
    if (!d.complete) return d;
    double smax = 1e-300;
    for (double v : ref.rpm) smax = std::max(smax, std::fabs(v) * kRpm);
    for (size_t i = 0; i < ref.t.size(); ++i) {
        d.time = std::max(d.time, std::fabs(rec.t[i] - ref.t[i]));
        d.speed = std::max(d.speed, std::fabs(rec.speed[i] - ref.rpm[i] * kRpm) / smax);
        d.angle = std::max(d.angle, std::fabs(rec.angle[i] - ref.phi[i]));
    }
    for (size_t j = 0; j < ref.label.size(); ++j) {
        const int k = rec.find(ref.label[j]);
        if (k < 0) {
            d.complete = false;
            continue;
        }
        const double peak = ref.x.col(j).cwiseAbs().maxCoeff();
        if (peak == 0.0) {
            if (rec.x.col(k).cwiseAbs().maxCoeff() != 0.0) d.complete = false;
            continue;
        }
        const double e = (rec.x.col(k) - ref.x.col(j)).cwiseAbs().maxCoeff() / peak;
        if (e > d.worst) {
            d.worst = e;
            d.label = ref.label[j];
        }
    }
    return d;
}

// curves of the reference file against those of the program in the bins that both have: largest difference relative
// to the peak of each curve; empty bins must be the same
struct CurveDiff {
    double worst = 0.0;
    std::string name;
    bool complete = true, same_empty = true;
    int bins = 0, curves = 0;
};
static CurveDiff compare_curves(RefFile& ref, const char* tag, const lat::Curves& c) {
    const std::vector<std::string> h = ref.next("curves");
    if (h[1] != tag) throw std::runtime_error(std::string("reference file: expected the curves ") + tag);
    CurveDiff d;
    d.bins = integer(h[2]);
    d.curves = integer(h[3]);
    for (int j = 0; j < d.curves; ++j) {
        const std::vector<std::string> t = ref.next();
        const int k = c.find(t[0]);
        if (k < 0 || int(c.edges.size()) - 1 < d.bins) {
            d.complete = false;
            continue;
        }
        double peak = 0.0, e = 0.0;
        for (int b = 0; b < d.bins; ++b) {
            const double want = num(t[1 + b]), have = c.y(b, k);
            if (std::isnan(want) != std::isnan(have)) d.same_empty = false;
            if (std::isnan(want) || std::isnan(have)) continue;
            peak = std::max(peak, std::fabs(want));
            e = std::max(e, std::fabs(have - want));
        }
        if (peak > 0.0 && e / peak > d.worst) {
            d.worst = e / peak;
            d.name = t[0];
        }
    }
    return d;
}

static lat::SpinProfile profile(const std::vector<double>& t, const std::vector<double>& rpm, double phi0 = 0.0) {
    lat::SpinProfile p;
    p.t = t;
    for (double v : rpm) p.speed.push_back(v * kRpm);
    p.phi0 = phi0;
    p.prepare();
    return p;
}

// ------------------------------------------------------------------------------------------------- (1) routines
static void case_routines(RefFile& ref, const deck::LatDeck& laws) {
    std::printf("routines against values of the Python model and of SciPy\n");
    // speed schedule
    const std::vector<std::string> ts = ref.next("schedule");
    const int np = integer(ts[1]);
    std::vector<double> tk, rk;
    for (int i = 0; i < np; ++i) tk.push_back(num(ts[2 + i]));
    for (int i = 0; i < np; ++i) rk.push_back(num(ts[2 + np + i]));
    const lat::SpinProfile p = profile(tk, rk, num(ts[2 + 2 * np]));
    const int nt = integer(ref.next("spin")[1]);
    double worst = 0.0;
    for (int i = 0; i < nt; ++i) {
        const std::vector<double> v = ref.numbers();
        double om, al, phi;
        p.at(v[0], om, al, phi);
        worst = std::max({worst, std::fabs(om - v[1]) / 1000.0, std::fabs(al - v[2]) / 8000.0,
                          std::fabs(phi - v[3]) / 100.0});
    }
    std::printf("   schedule of %d points at %d times: largest difference %.1e of the scales 1000 rad/s, 8000 rad/s^2, "
                "100 rad\n", np, nt, worst);
    bool refused = false;
    try {
        profile({0.0, 1.0, 1.0}, {0.0, 100.0, 200.0});
    } catch (const std::exception&) {
        refused = true;
    }
    check("speed, acceleration and angle of a schedule with rest, ramp, dwell and descent (1e-15); "
          "times that do not increase are refused", worst <= 1e-15 && refused && p.end() == 0.25 &&
          std::fabs(p.top_speed() - 9000.0 * kRpm) <= 1e-12);
    // laws: parameters that the model builds from the deck, and forces at given states
    const deck::LatAnalysis& a = find(laws, "NL_FREE");
    const lat::NonlinearModel nm(laws.model, a.unbalances, a.unbalance_scale, a.nonlinear);
    double wp = 0.0, wf = 0.0;
    bool kinds_ok = nm.m == 3;
    int points = 0;
    for (int k = 0; k < 3; ++k) {
        const std::vector<std::string> t = ref.next("law");
        const int j = nm.law_of_link(link_index(laws.model, t[1].c_str()));
        const int kind = integer(t[2]), npts = integer(t[20]);
        double prm[16];
        for (int i = 0; i < 16; ++i) prm[i] = num(t[3 + i]);
        kinds_ok = kinds_ok && j >= 0 && nm.kinds[j] == kind && nm.lsc[j] == num(t[19]);
        for (int i = 0; i < 16 && j >= 0; ++i)
            wp = std::max(wp, std::fabs(nm.P(j, i) - prm[i]) / std::max(std::fabs(prm[i]), 1e-300));
        for (int i = 0; i < npts; ++i, ++points) {
            const std::vector<double> v = ref.numbers();
            double fy, fz, fn;
            lat::law_force(kind, prm, v[0], v[1], v[2], v[3], v[4], fy, fz, fn);
            const double scale = std::max(std::hypot(v[5], v[6]), 1e-3);
            wf = std::max({wf, std::hypot(fy - v[5], fz - v[6]) / scale, std::fabs(fn - v[7]) / std::max(v[7], 1e-3)});
        }
    }
    std::printf("   3 laws: parameters within %.1e; forces at %d states within %.1e\n", wp, points, wf);
    check("parameters of the squeeze film, the contact and the linear law built from the deck (1e-14)",
          kinds_ok && wp <= 1e-14);
    check("forces of the three laws (film beyond its limit, contact on and off, friction on a spinning surface) "
          "(1e-13)", wf <= 1e-13);
    // low-pass filter
    const std::vector<std::string> tl = ref.next("lowpass");
    const int n = integer(tl[1]);
    Eigen::VectorXcd x(n), ys(n), yb(n);
    for (int i = 0; i < n; ++i) {
        const std::vector<double> v = ref.numbers();
        x[i] = cplx(v[0], v[1]);
        ys[i] = cplx(v[2], v[3]);
        yb[i] = cplx(v[4], v[5]);
    }
    const Eigen::VectorXcd y = lat::lowpass(x, num(tl[2]), num(tl[3]));
    const double es = (y - ys).cwiseAbs().maxCoeff() / ys.cwiseAbs().maxCoeff();
    const double eb = (y - yb).cwiseAbs().maxCoeff() / ys.cwiseAbs().maxCoeff();
    bool short_refused = false, corner_refused = false;
    try {
        lat::lowpass(x.head(15), num(tl[2]), num(tl[3]));
    } catch (const std::exception&) {
        short_refused = true;
    }
    try {
        lat::lowpass(x, num(tl[2]), 0.5 / num(tl[2]));
    } catch (const std::exception&) {
        corner_refused = true;
    }
    std::printf("   low-pass filter of %d samples: %.1e against SciPy's second-order sections, %.1e against its "
                "transfer-function form\n", n, es, eb);
    check("zero-phase Butterworth filter equal to scipy.signal.sosfiltfilt (1e-12) and filtfilt (5e-10); a record "
          "of 15 samples and a corner at half the sampling rate are refused",
          es <= 1e-12 && eb <= 5e-10 && short_refused && corner_refused);
    // curves of records given by formulas
    const int ns = 4001;
    lat::Records r;
    r.label = {"V", "E", "N"};
    r.role = {lat::Records::VECTOR, lat::Records::ECCENTRICITY, lat::Records::CONTACT};
    r.x.resize(ns, 3);
    const double om0 = 310.7 * kRpm, al = 1493.3 * kRpm;
    for (int i = 0; i < ns; ++i) {
        const double t = i * 5.0e-4;
        const double phi = 0.2 + om0 * t + 0.5 * al * t * t;
        r.t.push_back(t);
        r.speed.push_back((310.7 + 1493.3 * t) * kRpm);
        r.angle.push_back(phi);
        r.x(i, 0) = (2.0 + 0.5 * t) * cplx(1.0, 0.1) * std::exp(cplx(0.0, phi)) + 0.3 * std::exp(cplx(0.0, -phi)) +
                    cplx(0.7, -0.2) * (1.0 + 0.05 * std::sin(2.0 * kPi * 0.8 * t)) +
                    0.05 * std::exp(cplx(0.0, 2.5 * phi));
        r.x(i, 1) = 0.5 + 0.4 * std::sin(phi / 3.0) * std::cos(1.7 * t);
        r.x(i, 2) = std::max(0.0, 50.0 * std::sin(2.0 * kPi * 1.5 * t) - 10.0);
    }
    lat::CurveOptions co;
    co.bin = 100.0 * kRpm;
    co.w_lowpass = 2.0 * kPi * 6.0;
    co.speed_1x_min = 900.0 * kRpm;
    co.edge_time = 0.15;
    const lat::Curves cd = lat::summarize(r, co);
    const CurveDiff dd = compare_curves(ref, "DEMODULATION", cd);
    co.method = lat::CurveOptions::FIT;
    const lat::Curves cf = lat::summarize(r, co);
    const CurveDiff df = compare_curves(ref, "FIT", cf);
    std::printf("   curves of three records in %d bins: demodulation within %.1e (%s), fit within %.1e (%s)\n", dd.bins,
                dd.worst, dd.name.c_str(), df.worst, df.name.c_str());
    check("largest, synchronous and slow parts by demodulation (3e-8, the rounding of the filter of the Python model); "
          "same empty bins", dd.complete && dd.same_empty && dd.curves == 7 && cd.name.size() == 7 &&
          int(cd.edges.size()) - 1 == dd.bins && dd.worst <= 3e-8);
    check("synchronous amplitude by a fit in every bin (1e-13); no slow part; same empty bins",
          df.complete && df.same_empty && df.curves == 6 && cf.name.size() == 6 && df.worst <= 1e-13);
    // samples on the edge of a bin, and at the largest speed
    lat::Records e;
    e.label = {"V"};
    e.role = {lat::Records::VECTOR};
    const double bin = 50.0;
    const std::vector<double> sp = {0.0, 49.0, 50.0 * (1.0 - 1e-12), 50.0, 99.0, 100.0, 150.0, 150.0, 150.0};
    const std::vector<double> mag = {1.0, 2.0, 7.0, 3.0, 4.0, 5.0, 6.0, 9.0, 8.0};
    e.x.resize(int(sp.size()), 1);
    for (size_t i = 0; i < sp.size(); ++i) {
        e.t.push_back(0.1 * double(i));
        e.speed.push_back(sp[i]);
        e.angle.push_back(0.0);
        e.x(int(i), 0) = mag[i];
    }
    lat::CurveOptions ce;
    ce.method = lat::CurveOptions::FIT;
    ce.bin = bin;
    const lat::Curves c1 = lat::summarize(e, ce);
    const int km = c1.find("V.max");
    const bool edges_ok = c1.edges.size() == 5 && km >= 0 && c1.y(0, km) == 2.0 && c1.y(1, km) == 7.0 &&
                          c1.y(2, km) == 5.0 && c1.y(3, km) == 9.0;
    ce.t_from = 0.65;
    const lat::Curves c2 = lat::summarize(e, ce);
    ce.t_from = -std::numeric_limits<double>::infinity();
    ce.speed_max = 120.0;
    const lat::Curves c3 = lat::summarize(e, ce);
    check("a sample on a bin edge belongs to the bin above it, also when it lies below the edge by rounding; the "
          "largest speed has a bin; samples before a given time and above a given speed are left out",
          edges_ok && std::isnan(c2.y(0, km)) && std::isnan(c2.y(2, km)) && c2.y(3, km) == 9.0 &&
              c3.edges.size() == 4 && c3.y(2, km) == 5.0);
}

// ------------------------------------------------------------------------------------------------- (2) linear run-up
static lat::Records linear(const lat::System& s, const deck::LatAnalysis& a) {
    lat::RunupOptions ro;
    ro.dt = a.nonlinear.dt;
    ro.every = a.nonlinear.every;
    ro.T = a.end;
    return lat::runup(s, a.profile, a.unbalances, a.outputs, ro);
}

static void case_feature(RefFile& ref) {
    std::printf("deck runup_feature.rdk: linear run-up, dwell and run-down against the Python model\n");
    const deck::LatDeck d = deck::build_lateral(deck::parse_file(g_tests + "/decks/runup_feature.rdk"));
    const lat::System s(d.model);
    const std::vector<std::string>& tm = ref.next("model");
    const deck::LatAnalysis& a = find(d, "RUN");
    const lat::Records rec = linear(s, a);
    const RefRecords rr = read_records(ref, "RUN");
    const RecordDiff e = compare(rr, rec);
    std::printf("   %d unknowns, %d samples of %zu records: largest difference / peak %.1e (%s); speed %.1e, "
                "angle %.1e\n", s.n, rec.samples(), rr.label.size(), e.worst, e.label.c_str(), e.speed, e.angle);
    check("records of forces, relative displacements, orbits and sensors with four unbalances on two rotors (2e-9); "
          "time, speed and angle (1e-14)", s.n == integer(tm[3]) && a.type == deck::LatAnalysis::RUNUP && e.complete &&
          a.unbalances.size() == 4 && e.worst <= 2e-9 && e.time <= 1e-14 && e.speed <= 1e-14 && e.angle <= 1e-14);
    const lat::Curves c = lat::summarize(rec, a.curves);
    const CurveDiff cd = compare_curves(ref, "RUN", c);
    // the bin above the largest speed holds the dwell: the Python model has no such bin
    const int kb = c.find("F:B1.max");
    double dwell = 0.0;
    const int jb = rec.find("F:B1");
    for (int i = 0; i < rec.samples(); ++i)
        if (rec.speed[i] >= 9000.0 * kRpm * (1.0 - 1e-12)) dwell = std::max(dwell, std::abs(rec.x(i, jb)));
    std::printf("   curves in %d bins of 500 rpm: largest difference / peak %.1e (%s); bin of the dwell %.6g N\n",
                cd.bins, cd.worst, cd.name.c_str(), kb >= 0 ? c.y(cd.bins, kb) : kNaN);
    check("largest values and fitted synchronous amplitudes per bin (1e-9); one more "
          "bin for the dwell at the largest speed", cd.complete && cd.same_empty && cd.worst <= 1e-9 &&
          int(c.edges.size()) - 1 == cd.bins + 1 && kb >= 0 && c.y(cd.bins, kb) == dwell && dwell > 0.0);
}

// ------------------------------------------------------------------------------------------------- (3) laws
struct NlRun {
    lat::NonlinearResult res;
    lat::Records rec;
};
static NlRun nonlinear(const lat::Model& model, const deck::LatAnalysis& a) {
    const lat::NonlinearModel nm(model, a.unbalances, a.unbalance_scale, a.nonlinear);
    NlRun r;
    r.res = nm.run(a.profile, a.end, a.start_static);
    r.rec = nm.records(r.res, nm.default_outputs());
    return r;
}

static void case_laws(RefFile& ref, const deck::LatDeck& d, std::map<std::string, lat::Records>& runs) {
    std::printf("deck runup_laws.rdk: squeeze film, contact with friction and a linear law against the Python model\n");
    const lat::System s(d.model);
    const std::vector<std::string>& tm = ref.next("model");
    const deck::LatAnalysis& al = find(d, "LIN");
    const lat::Records rl = linear(s, al);
    const RecordDiff el = compare(read_records(ref, "LIN"), rl);
    const lat::Curves cl = lat::summarize(rl, al.curves);
    const CurveDiff cdl = compare_curves(ref, "LIN", cl);
    std::printf("   linear run-up from a ramp, %d unknowns: records within %.1e (%s); demodulated curves within "
                "%.1e (%s)\n", s.n, el.worst, el.label.c_str(), cdl.worst, cdl.name.c_str());
    check("linear run-up with the links' own coefficients, ramp from the first instant and constant speed after its "
          "end (2e-9); curves (1e-9); the only remark is that on the link between two positions",
          s.n == integer(tm[3]) && el.complete && el.worst <= 2e-9 && cdl.complete && cdl.same_empty &&
              cdl.worst <= 1e-9 && d.notes.size() == 1 &&
              d.notes[0].find("warning: the link C1 joins x = 0.33 m of CASE with x = 0.333 m of INNER") == 0);
    runs["LIN"] = rl;
    // equilibrium at rest
    const deck::LatAnalysis& af = find(d, "NL_FREE");
    const lat::NonlinearModel nm(d.model, af.unbalances, af.unbalance_scale, af.nonlinear);
    const lat::NonlinearModel::Static st = nm.static_state();
    const Eigen::MatrixXd fr = nm.link_free_displacement();
    const int nlaw = integer(ref.next("static")[1]);
    double ex = 0.0, ef = 0.0, efree = 0.0;
    for (int k = 0; k < nlaw; ++k) {
        const std::vector<std::string> t = ref.next();
        const int j = nm.law_of_link(link_index(d.model, t[0].c_str()));
        if (j < 0) throw std::runtime_error("law of the reference not found");
        const double xs = std::hypot(num(t[1]), num(t[2])), fs = std::max(std::hypot(num(t[3]), num(t[4])), 1e-2);
        ex = std::max(ex, std::hypot(st.x[2 * j] - num(t[1]), st.x[2 * j + 1] - num(t[2])) / xs);
        ef = std::max({ef, std::hypot(st.f(j, 0) - num(t[3]), st.f(j, 1) - num(t[4])) / fs,
                       std::fabs(st.f(j, 2) - num(t[5])) / fs});
        efree = std::max(efree, std::hypot(fr(j, 0) - num(t[6]), fr(j, 1) - num(t[7])) /
                                    std::hypot(num(t[6]), num(t[7])));
    }
    std::printf("   at rest under the weight: link coordinates within %.1e, forces within %.1e, coordinates with the "
                "laws off within %.1e\n", ex, ef, efree);
    check("equilibrium at rest of three laws: coordinates, forces and coordinates with the laws off (1e-11)",
          nlaw == 3 && ex <= 1e-11 && ef <= 1e-11 && efree <= 1e-11);
    // run-ups
    const struct {
        const char* tag;
        double tol;
        const char* what;
    } cases[] = {
        {"NL_FREE", 1e-7, "modes of the linear part and static deflections, from rest under the weight, unbalances "
                          "x 3, contact in a quarter of the samples (1e-7)"},
        {"NL_FIXED", 1e-10, "modes with the link points held, no weight, reference speed, given static points, a "
                            "new step matrix at every step (1e-10)"},
        {"NL_FULL", 1e-10, "every mode at constant speed with a weight in two directions (1e-10)"},
    };
    for (const auto& c : cases) {
        const deck::LatAnalysis& a = find(d, c.tag);
        const std::vector<std::string> t = ref.next("reduced");
        const lat::NonlinearModel nx(d.model, a.unbalances, a.unbalance_scale, a.nonlinear);
        const NlRun r = nonlinear(d.model, a);
        const RefRecords rr = read_records(ref, c.tag);
        const RecordDiff e = compare(rr, r.rec);
        std::printf("   %-8s %3d of %d unknowns (%d modes), Newton at most %d iterations (Python model %d), energy "
                    "%.1e "
                    "(Python model %.1e): %zu records within %.1e (%s)\n", c.tag, nx.nr, s.n, nx.n_modes, r.res.nit_max,
                    integer(t[4]), r.res.energy_residual, num(t[6]), rr.label.size(), e.worst, e.label.c_str());
        check(std::string(c.tag) + ": " + c.what, t[1] == c.tag && nx.nr == integer(t[2]) &&
              nx.n_modes == integer(t[3]) && r.res.nfail == 0 && integer(t[5]) == 0 && e.complete &&
              r.rec.label.size() == rr.label.size() && e.worst <= c.tol && e.time <= 1e-14 && e.speed <= 1e-14 &&
              e.angle <= 1e-12);
        runs[c.tag] = r.rec;
        if (std::string(c.tag) != "NL_FREE") continue;
        // bore of the contact centered on the position of the journal at rest
        lat::Model mc = d.model;
        mc.links[link_index(mc, "RUB")].law.center_static = true;
        const NlRun rc = nonlinear(mc, a);
        const RecordDiff ec = compare(read_records(ref, "NL_CENTER"), rc.rec);
        std::string text = read_text(g_tests + "/decks/runup_laws.rdk");
        const std::string from = "@CENTER {0.0, 1e-05}";
        const size_t at = text.find(from);
        bool same = at != std::string::npos;
        if (same) {
            text.replace(at, from.size(), "@CENTER {STATIC}");
            const deck::LatDeck ds = deck::build_lateral(deck::parse_text(text, "runup_laws.rdk"));
            const NlRun rs = nonlinear(ds.model, find(ds, "NL_FREE"));
            same = ds.model.links[link_index(ds.model, "RUB")].law.center_static && rs.rec.x == rc.rec.x;
        }
        const double moved = (rc.rec.x - r.rec.x).cwiseAbs().maxCoeff();
        std::printf("   contact centered on the journal at rest: records within %.1e (%s); the keyword gives the same "
                    "run: %s\n", ec.worst, ec.label.c_str(), same ? "yes" : "no");
        check("bore centered on the position at rest with the laws off, as the Python model with that center (2e-8); "
              "the deck keyword gives the same numbers", ec.complete && ec.worst <= 2e-8 && same && moved > 0.0);
    }
}

// ------------------------------------------------------------------------------------------------- (4) cross coupling
static void case_cross(const deck::LatDeck& d) {
    std::printf("cross-coupled stiffness in the nonlinear path against the linear run-up\n");
    lat::Model m = d.model;
    m.links[link_index(m, "H1")].law = lat::Law();
    m.links[link_index(m, "RUB")].law = lat::Law();
    lat::Link& c1 = m.links[link_index(m, "C1")];
    c1.law = lat::Law();
    c1.law.type = lat::Law::LINEAR;                 // the law repeats the damper, whose linear part is removed
    c1.law.c = c1.C.topLeftCorner<2, 2>();
    c1.law.linear_part = lat::Law::REMOVED;
    c1.law.length_scale = 2.0e-5;
    lat::Model sym = m;
    lat::Link& b2 = m.links[link_index(m, "B2")];
    b2.K(0, 1) += 2.0e6;
    b2.K(1, 0) -= 2.0e6;
    const lat::SpinProfile p = profile({0.0, 0.02, 0.05}, {0.0, 6000.0, 6000.0});
    std::vector<int> unb;
    for (size_t i = 0; i < m.unbalances.size(); ++i) unb.push_back(int(i));
    lat::RunupOptions ro;
    ro.dt = 1.0e-4;
    ro.every = 10;
    const lat::System s(m), s0(sym);
    const std::vector<lat::Output> outs = lat::default_outputs(s);
    const lat::Records rl = lat::runup(s, p, unb, outs, ro), r0 = lat::runup(s0, p, unb, outs, ro);
    lat::NonlinearOptions o;
    o.reduction = lat::NonlinearOptions::FULL;
    o.refactor_domega = 0.0;
    o.gravity[1] = 0.0;
    o.dt = ro.dt;
    o.every = ro.every;
    const lat::NonlinearModel nm(m, unb, 1.0, o);
    const lat::NonlinearResult res = nm.run(p, kNaN, false);
    const lat::Records rn = nm.records(res, outs);
    double worst = 0.0, effect = 0.0;
    std::string label;
    for (size_t j = 0; j < outs.size(); ++j) {
        const double peak = rl.x.col(int(j)).cwiseAbs().maxCoeff();
        if (peak == 0.0) continue;
        const double e = (rn.x.col(int(j)) - rl.x.col(int(j))).cwiseAbs().maxCoeff() / peak;
        effect = std::max(effect, (r0.x.col(int(j)) - rl.x.col(int(j))).cwiseAbs().maxCoeff() / peak);
        if (e > worst) {
            worst = e;
            label = outs[j].label;
        }
    }
    std::printf("   %zu records: nonlinear path within %.1e of the linear run-up (%s); the cross coupling changes the "
                "records by %.2g of their peaks\n", outs.size(), worst, label.c_str(), effect);
    check("a skew part of the stiffness is used as it is: every mode and a new step matrix at every step give the "
          "linear run-up (1e-9); the energy check is marked approximate, with a note",
          rn.samples() == rl.samples() && worst <= 1e-9 && effect > 1e-2 && !nm.symmetric && !res.energy_exact &&
              !nm.notes.empty() && res.nfail == 0);
}

// ------------------------------------------------------------------------------------------------- (5) result files
static bool same_history(const Table& t, const lat::Records& r, int every) {
    size_t row = 0;
    for (int i = 0; i < r.samples(); i += every, ++row) {
        if (row >= t.rows.size()) return false;
        if (num(t.rows[row][0]) != r.t[i] || num(t.rows[row][1]) != r.speed[i] || num(t.rows[row][2]) != r.angle[i])
            return false;
        size_t col = 3;
        for (size_t j = 0; j < r.label.size(); ++j) {
            if (num(t.rows[row][col++]) != r.x(i, int(j)).real()) return false;
            if (r.role[j] == lat::Records::VECTOR && num(t.rows[row][col++]) != r.x(i, int(j)).imag()) return false;
        }
        if (col != t.cols.size()) return false;
    }
    return row == t.rows.size();
}
static bool same_curves(const Table& t, const lat::Curves& c) {
    if (t.rows.size() + 1 != c.edges.size() || t.cols.size() != c.name.size() + 3) return false;
    for (size_t k = 0; k < t.rows.size(); ++k) {
        if (num(t.rows[k][1]) != c.edges[k] || num(t.rows[k][2]) != c.edges[k + 1]) return false;
        for (size_t j = 0; j < c.name.size(); ++j) {
            const double want = c.y(int(k), int(j)), have = num(t.rows[k][3 + j]);
            if (t.cols[3 + j] != c.name[j] || !(want == have || (std::isnan(want) && std::isnan(have)))) return false;
        }
    }
    return true;
}

static void case_files(const deck::LatDeck& d, const std::map<std::string, lat::Records>& runs) {
    std::printf("result files of the deck driver\n");
    deck::RunOptions opt;
    opt.outdir = g_out + "/laws";
    opt.verbose = false;
    const deck::RunSummary sum =
        deck::run_blocks(deck::parse_file(g_tests + "/decks/runup_laws.rdk"), "runup_laws.rdk", opt);
    bool hist = true, curv = true;
    for (const char* tag : {"LIN", "NL_FREE", "NL_FIXED", "NL_FULL"}) {
        const lat::Records& r = runs.at(tag);
        hist = hist && same_history(read_csv(opt.outdir + "/" + tag + "_history.csv"), r, 1);
        curv = curv && same_curves(read_csv(opt.outdir + "/" + tag + "_curves.csv"),
                                   lat::summarize(r, find(d, tag).curves));
    }
    check("the history files of the four analyses hold the records of the functions bit for bit, the nonlinear ones "
          "from the equilibrium at rest that the driver computes", sum.analyses == 4 && hist);
    check("the curve files hold the curves of the functions bit for bit, empty bins as nan", curv);
    const Table ts = read_csv(opt.outdir + "/NL_FREE_static.csv"), tr = read_csv(opt.outdir + "/NL_FREE_run.csv");
    const Table tl = read_csv(opt.outdir + "/LIN_run.csv");
    const deck::LatAnalysis& a = find(d, "NL_FREE");
    const lat::NonlinearModel nm(d.model, a.unbalances, a.unbalance_scale, a.nonlinear);
    const lat::NonlinearModel::Static st = nm.static_state();
    bool stat = ts.rows.size() == 3;
    for (size_t j = 0; j < ts.rows.size() && stat; ++j) {
        const double ecc = nm.eccentricity(int(j), st.x[2 * j], st.x[2 * j + 1]);
        stat = ts.rows[j][0] == d.model.links[nm.nl_links[j]].name && ts.value(j, "y") == st.x[2 * j] &&
               ts.value(j, "z") == st.x[2 * j + 1] && ts.value(j, "force_y") == st.f(j, 0) &&
               ts.value(j, "contact_force") == st.f(j, 2) &&
               (std::isnan(ecc) ? std::isnan(ts.value(j, "eccentricity")) : ts.value(j, "eccentricity") == ecc);
    }
    check("the file of the state at rest holds link coordinates, forces and eccentricity ratios (none for the linear "
          "law); the run files hold the sizes and the checks of the run",
          stat && tr.value(0, "steps") == 5000.0 && tr.value(0, "reduced_unknowns") == nm.nr &&
              tr.value(0, "modes") == nm.n_modes && tr.value(0, "newton_failures") == 0.0 &&
              tr.value(0, "energy_exact") == 0.0 && tl.value(0, "steps") == 1200.0 && tl.value(0, "samples") == 61.0 &&
              !exists(opt.outdir + "/LIN_static.csv"));
    // fewer rows in the history file, and none
    std::string text = read_text(g_tests + "/decks/runup_laws.rdk");
    const std::string from = "@HISTORY_EVERY {1}";
    size_t at = text.find(from);
    text.replace(at, from.size(), "@HISTORY_EVERY {7}");
    at = text.find(from);
    text.replace(at, from.size(), "@HISTORY_EVERY {0}");
    deck::RunOptions o2;
    o2.outdir = g_out + "/laws_rows";
    o2.verbose = false;
    std::remove((o2.outdir + "/NL_FREE_history.csv").c_str());
    deck::run_blocks(deck::parse_text(text, "runup_laws.rdk"), "runup_laws.rdk", o2);
    check("@HISTORY_EVERY {7} writes every seventh sample and {0} no history file; the curves do not change",
          same_history(read_csv(o2.outdir + "/LIN_history.csv"), runs.at("LIN"), 7) &&
              !exists(o2.outdir + "/NL_FREE_history.csv") &&
              same_curves(read_csv(o2.outdir + "/NL_FREE_curves.csv"),
                          lat::summarize(runs.at("NL_FREE"), find(d, "NL_FREE").curves)));
}

// ------------------------------------------------------------------------------------------------- (6) errors
static void case_errors(const deck::LatDeck& laws) {
    std::printf("errors of run-up decks and of models that cannot be run\n");
    const std::string base =
        "@MATERIAL_DEFINITION { @MATERIAL_NAME {ST} { @YOUNG_MODULUS {2e11} @POISSON_RATIO {0.3} @DENSITY {7850} } }\n"
        "@SHAFT_DEFINITION {\n"
        "    @SHAFT_NAME {R} { @SPEED_RATIO {1} @ELEMENT_LENGTH {0.1}\n"
        "        @SEGMENT { @X {0, 1} @MATERIAL_NAME {ST} @OUTER_DIAMETER {0.05} } }\n"
        "}\n"
        "@UNBALANCE_DEFINITION { @UNBALANCE_NAME {U} { @LOCATION {R, 0.5} @UNBALANCE {1e-5} } }\n";
    const std::string links =
        "@LINK_DEFINITION {\n"
        "    @LINK_NAME {B1} { @POINT_A {R, 0} @STIFFNESS {1e7} }\n"
        "    @LINK_NAME {B2} { @POINT_A {R, 1} @STIFFNESS {1e7}\n"
        "        @NONLINEAR_LAW { @LAW_TYPE {LINEAR} @STIFFNESS {1e5} @LINEAR_PART {FULL} } }\n"
        "}\n";
    const std::string run = "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {A} { @ANALYSIS_TYPE {RUNUP}\n";
    const std::string nl = "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {A} { @ANALYSIS_TYPE {NONLINEAR_RUNUP}\n";
    const std::string sched = "    @SPEED_SCHEDULE { @TIME {0, 1} @SPEED {0, 300} } @TIME_STEP {1e-3}\n";
    const std::string bad[] = {
        links + run + "    @SPEED_SCHEDULE { @TIME {0, 1} @SPEED {0, 300} } } }",
        links + run + "    @SPEED_SCHEDULE { @TIME {0.1, 1} @SPEED {0, 300} } @TIME_STEP {1e-3} } }",
        links + run + "    @SPEED_SCHEDULE { @TIME {0, 1, 1} @SPEED {0, 300, 300} } @TIME_STEP {1e-3} } }",
        links + run + "    @SPEED_SCHEDULE { @TIME {0, 1} @SPEED {0, 300, 400} } @TIME_STEP {1e-3} } }",
        links + run + sched + "    @TIME_STEP {0} } }",
        links + run + "    @SPEED_SCHEDULE { @TIME {0, 1} @SPEED {0, 300} } @TIME_STEP {0} } }",
        links + run + sched + "    @UNBALANCES {NONE} } }",
        links + run + sched + "    @OUTPUTS {L:B2} } }",
        links + nl + sched + "    @OUTPUTS {L:B1} } }",
        links + nl + sched + "    @OUTPUTS {E:B2} } }",
        links + run + sched + "    @SAMPLE_EVERY {100} } }",
        links + run + sched + "    @CURVE_METHOD {AVERAGE} } }",
        links + nl + sched + "    @REDUCTION {NONE} } }",
        links + nl + sched + "    @START {MOVING} } }",
        "@LINK_DEFINITION { @LINK_NAME {X} { @POINT_A {R, 0}\n"
        "    @NONLINEAR_LAW { @LAW_TYPE {SQUEEZE_FILM} @RADIUS {0.03} @LENGTH {0.01} @VISCOSITY {0.02} } } }",
        "@LINK_DEFINITION { @LINK_NAME {X} { @POINT_A {R, 0}\n"
        "    @NONLINEAR_LAW { @LAW_TYPE {SQUEEZE_FILM} @CLEARANCE {1e-4} @RADIUS {0.03} @LENGTH {0.01}\n"
        "        @VISCOSITY {0.02} @ECCENTRICITY_LIMIT {1.2} } } }",
        "@LINK_DEFINITION { @LINK_NAME {X} { @POINT_A {R, 0} @NONLINEAR_LAW { @LAW_TYPE {SPRING} } } }",
        "@LINK_DEFINITION { @LINK_NAME {X} { @POINT_A {R, 0}\n"
        "    @NONLINEAR_LAW { @LAW_TYPE {CONTACT} @CLEARANCE {1e-4} @LINEAR_PART {SOME} } } }",
        "@LINK_DEFINITION { @LINK_NAME {X} { @POINT_A {R, 0}\n"
        "    @NONLINEAR_LAW { @LAW_TYPE {CONTACT} @CLEARANCE {1e-4} @VISCOSITY {0.02} } } }",
        "@LINK_DEFINITION { @LINK_NAME {X} { @POINT_A {R, 0} @NONLINEAR_LAW {CONTACT} } }"};
    int errs = 0;
    const int nbad = int(sizeof bad / sizeof bad[0]);
    for (const std::string& t : bad) {
        try {
            deck::build_lateral(deck::parse_text(base + t, "bad.rdk"));
            std::printf("   no error for: %s\n", t.c_str());
        } catch (const std::exception& e) {
            errs += std::string(e.what()).rfind("bad.rdk:", 0) == 0;
            std::printf("   %s\n", e.what());
        }
    }
    check("malformed schedules, time steps, outputs, options and laws rejected, the message starting with file and "
          "line", errs == nbad);
    // a deck that is accepted: defaults of the run-up keywords
    const deck::LatDeck ok = deck::build_lateral(deck::parse_text(
        base + links + nl + "    @SPEED_SCHEDULE { @TIME {0, 2} @SPEED {0, 300 * RPM} } @TIME_STEP {1e-3} } }",
        "ok.rdk"));
    const deck::LatAnalysis& a = ok.analyses.at(0);
    const lat::Law& w = ok.model.links.at(1).law;
    check("defaults: every step sampled, all unbalances, run to the end of the schedule from the state at rest under "
          "the weight, modes below 5 kHz, curves by demodulation in bins of 100 rpm",
          a.type == deck::LatAnalysis::NONLINEAR_RUNUP && a.nonlinear.every == 1 && a.unbalances.size() == 1 &&
              std::isnan(a.end) && a.start_static && a.nonlinear.gravity[0] == 0.0 && a.nonlinear.gravity[1] == -9.81 &&
              a.nonlinear.reduction == lat::NonlinearOptions::FREE &&
              std::fabs(a.nonlinear.w_cut - 2.0 * kPi * 5000.0) <= 1e-9 && a.history_every == 1 &&
              a.curves.method == lat::CurveOptions::DEMODULATION && std::fabs(a.curves.bin - 100.0 * kRpm) <= 1e-12 &&
              w.type == lat::Law::LINEAR && w.linear_part == lat::Law::FULL && w.k(0, 0) == 1e5 && w.k(1, 1) == 1e5 &&
              std::fabs(a.profile.top_speed() - 300.0 * kRpm) <= 1e-12);
    // models that cannot be run
    int refused = 0;
    std::string msg[4];
    const deck::LatDeck feat = deck::build_lateral(deck::parse_file(g_tests + "/decks/runup_feature.rdk"));
    const deck::LatAnalysis& af = find(feat, "RUN");
    try {  // a housing without rotary inertia: the reduction needs a positive definite mass matrix
        lat::NonlinearOptions o;
        o.dt = 1e-4;
        const lat::NonlinearModel nm(feat.model, af.unbalances, 1.0, o);
    } catch (const std::exception& e) {
        msg[refused++] = e.what();
    }
    try {  // the same model in a linear run-up whose force is not zero at the start
        const lat::System s(feat.model);
        lat::RunupOptions ro;
        ro.dt = 1e-4;
        lat::runup(s, profile({0.0, 0.1}, {0.0, 6000.0}), af.unbalances, af.outputs, ro);
    } catch (const std::exception& e) {
        msg[refused++] = e.what();
    }
    try {  // a rotor that only laws hold has no equilibrium at rest from the linear part
        lat::Model m = laws.model;
        for (lat::Link& l : m.links) {
            if (l.nonlinear()) continue;
            l.law.type = lat::Law::LINEAR;
            l.law.k = l.K.topLeftCorner<2, 2>();
            l.law.linear_part = lat::Law::REMOVED;
        }
        const deck::LatAnalysis& an = find(laws, "NL_FREE");
        const lat::NonlinearModel nm(m, an.unbalances, 1.0, an.nonlinear);
        nm.static_state();
    } catch (const std::exception& e) {
        msg[refused++] = e.what();
    }
    try {  // a time step that is not positive
        const lat::System s(laws.model);
        lat::RunupOptions ro;
        lat::runup(s, profile({0.0, 0.1}, {0.0, 6000.0}), {0}, lat::default_outputs(s), ro);
    } catch (const std::exception& e) {
        msg[refused++] = e.what();
    }
    for (int i = 0; i < refused; ++i) std::printf("   %s\n", msg[i].c_str());
    check("refused with a message: a mass matrix that is not positive definite in the reduction, a singular mass "
          "matrix with a force at the start, a state at rest without a linear support, a zero time step", refused == 4);
}

// ------------------------------------------------------------------------------------------- note on the time step
// The log of a run-up gives the time steps in one period of the unbalance force at the highest speed, and by how much
// a resonance at that frequency appears lower in speed. A mass on a spring and a damper with an unbalance, at a
// constant speed: for a force of the frequency w the trapezoidal rule takes the model at the frequency
// (2 / dt) tan(w dt / 2), so the steady response at the speed wp = (2 / dt) atan(wn dt / 2) is that of the resonance
// at wn, -i U wp^2 / (c wn).
static void case_step_note() {
    std::printf("note of the log on the time step of a run-up (a mass on a spring and a damper at a constant speed)\n");
    const double K = 1e6, C = 100.0, DT = 3e-4, U = 1e-4;  // mass 1 kg
    const double wn = std::sqrt(K), wp = 2.0 / DT * std::atan(0.5 * wn * DT);
    const std::string run = "@TIME_STEP {DT} @OUTPUTS {R:SPRING} }\n";
    const std::string text =
        "@PARAMETERS { @DT {3e-4} @WN {sqrt(1e6)} @WP {2 / DT * atan(WN * DT / 2)} }\n"
        "@POINT_BODY_DEFINITION { @POINT_BODY_NAME {MASS} { @MASS {1} @TRANSVERSE_INERTIA {0.01} @SPEED_RATIO {1} } }\n"
        "@LINK_DEFINITION { @LINK_NAME {SPRING} { @POINT_A {MASS} @STIFFNESS {1e6} @DAMPING {100} "
        "@TILT_STIFFNESS {1000} } }\n"
        "@UNBALANCE_DEFINITION { @UNBALANCE_NAME {U} { @LOCATION {MASS} @UNBALANCE {1e-4} @PHASE {0} } }\n"
        "@ANALYSIS_DEFINITION {\n"
        "    @ANALYSIS_NAME {AT_P} { @ANALYSIS_TYPE {RUNUP} @SPEED_SCHEDULE { @TIME {0, 0.6} @SPEED {WP, WP} } " + run +
        "    @ANALYSIS_NAME {AT_N} { @ANALYSIS_TYPE {RUNUP} @SPEED_SCHEDULE { @TIME {0, 0.6} @SPEED {WN, WN} } " + run +
        "}\n";
    deck::RunOptions opt;
    opt.verbose = false;
    opt.outdir = g_out + "/step_note";
    deck::run_blocks(deck::parse_text(text, "step_note.rdk"), "step_note.rdk", opt);
    // complex amplitude of the displacement against the angle of the unbalance: mean of the last 200 samples and the
    // largest deviation from it, relative
    auto amplitude = [&](const char* tag, double& spread) {
        const Table h = read_csv(opt.outdir + "/" + tag + "_history.csv");
        std::vector<cplx> q;
        for (size_t r = h.rows.size() - 200; r < h.rows.size(); ++r)
            q.push_back(cplx(h.value(r, "R:SPRING.y"), h.value(r, "R:SPRING.z")) *
                        std::exp(cplx(0.0, -h.value(r, "angle"))));
        cplx mean = 0.0;
        for (const cplx& x : q) mean += x;
        mean /= double(q.size());
        spread = 0.0;
        for (const cplx& x : q) spread = std::max(spread, std::abs(x - mean) / std::abs(mean));
        return mean;
    };
    double sp = 0.0, sn = 0.0;
    const cplx qp = amplitude("AT_P", sp), qn = amplitude("AT_N", sn);
    const cplx resonance(0.0, -U * wp * wp / (C * wn));
    const cplx plain = U * wp * wp / cplx(K - wp * wp, C * wp);  // the model at the frequency wp itself
    const double wd = 2.0 / DT * std::tan(0.5 * wn * DT);
    const cplx at_wd = U * wn * wn / cplx(K - wd * wd, C * wd);
    const double e_res = std::abs(qp - resonance) / std::abs(resonance), e_wd = std::abs(qn - at_wd) / std::abs(at_wd);
    const double e_plain = std::abs(qp - plain) / std::abs(plain);
    std::printf("   speed (2 / dt) atan(wn dt / 2) = %.4f rad/s, %.4f %% below wn: amplitude %.6e m at %.6f deg, "
                "steady within %.1e\n   differences: from the resonance at wn %.1e, from the model at the speed itself "
                "%.2f; at wn, from the model at (2 / dt) tan(wn dt / 2) %.1e (steady within %.1e)\n",
                wp, 100.0 * (1.0 - wp / wn), std::abs(qp), std::arg(qp) * 180.0 / rd::kPi, sp, e_res, e_plain, e_wd,
                sn);
    check("at the speed (2 / dt) atan(wn dt / 2) the run-up gives the response of the resonance at wn, and at wn that "
          "of the model at (2 / dt) tan(wn dt / 2) (1e-11); the model at the speed itself differs by more than 0.1",
          sp < 2e-11 && sn < 2e-11 && e_res < 1e-11 && e_wd < 1e-11 && e_plain > 0.1);
    // the two notes of the log, written with three digits
    const std::string log = read_text(opt.outdir + "/log.txt");
    std::vector<std::pair<double, double>> notes;
    const std::string key = "  time step: ";
    for (size_t at = log.find(key); at != std::string::npos; at = log.find(key, at + 1)) {
        double n = 0.0, s = 0.0;
        if (std::sscanf(log.c_str() + at, "  time step: %lf steps per period of the unbalance force at the highest "
                                          "speed; a resonance at that frequency appears %lf %% lower in speed",
                        &n, &s) == 2)
            notes.push_back({n, s});
    }
    bool ok = notes.size() == 2;
    if (ok) {
        const double xp = 0.5 * wp * DT, xn = 0.5 * wn * DT;
        std::printf("   notes: %g steps and %g %% at wp (%.4f, %.4f), %g steps and %g %% at wn (%.4f, %.4f)\n",
                    notes[0].first, notes[0].second, rd::kPi / xp, 100.0 * (1.0 - std::atan(xp) / xp), notes[1].first,
                    notes[1].second, rd::kPi / xn, 100.0 * (1.0 - wp / wn));
        ok = std::fabs(notes[0].first * xp / rd::kPi - 1.0) < 5e-3 &&
             std::fabs(notes[0].second / (100.0 * (1.0 - std::atan(xp) / xp)) - 1.0) < 5e-3 &&
             std::fabs(notes[1].first * xn / rd::kPi - 1.0) < 5e-3 &&
             std::fabs(notes[1].second / (100.0 * (1.0 - wp / wn)) - 1.0) < 5e-3;
    }
    check("the log of each run-up gives the steps in one period of the unbalance force and, for the run at wn, the "
          "amount by which the resonant speed found above lies below wn (three digits)", ok);
}

// ------------------------------------------------------------------------------------------------- (7) spin laws
static std::string replace_all(std::string s, const std::string& from, const std::string& to, int& count) {
    count = 0;
    for (size_t at = s.find(from); at != std::string::npos; at = s.find(from, at + to.size())) {
        s.replace(at, from.size(), to);
        ++count;
    }
    return s;
}
// largest difference of the records of two runs relative to the peak of each record of the first
static double record_diff(const lat::Records& a, const lat::Records& b, std::string* label = nullptr) {
    if (a.samples() != b.samples() || a.x.cols() != b.x.cols()) return 1.0;
    double worst = 0.0;
    for (int j = 0; j < int(a.x.cols()); ++j) {
        const double peak = a.x.col(j).cwiseAbs().maxCoeff();
        if (peak == 0.0) continue;
        const double e = (b.x.col(j) - a.x.col(j)).cwiseAbs().maxCoeff() / peak;
        if (e > worst) {
            worst = e;
            if (label) *label = a.label[j];
        }
    }
    return worst;
}

static void case_spin_laws(const deck::LatDeck& laws) {
    std::printf("spin tables, power laws and synchronous curves of other bodies in the run-ups\n");
    // spin speed and angle of a body with a spin table along a schedule, against the table at the speed of the
    // schedule and the trapezoidal rule with 250,000 steps (exact between the points of the profile)
    const lat::SpinProfile p = profile({0.0, 0.04, 0.16, 0.2, 0.25}, {0.0, 0.0, 9000.0, 9000.0, 6000.0});
    lat::SpinTable tb;
    tb.speed = {0.0, 300.0, 700.0, 2000.0};
    tb.spin = {50.0, 400.0, 600.0, 650.0};
    const lat::SpinProfile pb = lat::body_profile(p, tb);
    auto spin_at = [&](double t) {
        double om, al, ph;
        p.at(t, om, al, ph);
        return tb.at(om);
    };
    const int nstep = 250000;
    const double h = 0.25 / nstep;
    double phi = 0.0, e_om = 0.0, e_al = 0.0, e_phi = 0.0, prev = spin_at(0.0);
    for (int i = 1; i <= nstep; ++i) {
        const double t = i * h, now = spin_at(t);
        phi += 0.5 * h * (prev + now);
        prev = now;
        if (i % 250) continue;
        double om, al, ang;
        pb.at(t, om, al, ang);
        e_om = std::max(e_om, std::fabs(om - now));
        e_phi = std::max(e_phi, std::fabs(ang - phi));
        bool near = false;
        for (double tk : pb.t) near = near || std::fabs(t - tk) < 1e-5;
        if (!near) e_al = std::max(e_al, std::fabs(al - (spin_at(t + 1e-6) - spin_at(t - 1e-6)) / 2e-6));
    }
    std::printf("   body with a spin table of 4 points along a schedule of 5 points: profile of %zu points; at 1000 "
                "times speed within %.1e rad/s, acceleration within %.1e rad/s^2, angle within %.1e rad\n",
                pb.t.size(), e_om, e_al, e_phi);
    check("spin speed of a table body along a schedule: the table at the reference speed (5e-12 rad/s), its time "
          "derivative (1e-6 rad/s^2) and its integral from zero (2e-8 rad); points at the times of the schedule and "
          "where the reference passes a speed of the table",
          pb.t.size() == 8 && e_om <= 5e-12 && e_al <= 1e-6 && e_phi <= 2e-8);
    // linear run-up: a spin table equal to -1.5 x speed against the speed ratio -1.5
    int n1 = 0, n2 = 0, n3 = 0;
    const std::string base =
        replace_all(read_text(g_tests + "/decks/runup_feature.rdk"), "@INITIAL_ANGLE {0.3}", "@INITIAL_ANGLE {0}", n1);
    const std::string spin = "@SPIN_TABLE { @SPEED {0, 400, 2000} @SPIN {0, -600, -3000} }";
    const std::string with_table = replace_all(replace_all(base, "@SPEED_RATIO {-1.5}", spin, n2),
                                               "@HISTORY_EVERY {1}", "@HISTORY_EVERY {1} @CURVE_SHAFTS {OUTER}", n3);
    const deck::LatDeck dr = deck::build_lateral(deck::parse_text(base, "runup_feature.rdk"));
    const deck::LatDeck dt = deck::build_lateral(deck::parse_text(with_table, "runup_feature.rdk"));
    const lat::System sr(dr.model), st(dt.model);
    const deck::LatAnalysis &ar = find(dr, "RUN"), &at = find(dt, "RUN");
    lat::RunupOptions ro;
    ro.dt = ar.nonlinear.dt;
    ro.every = ar.nonlinear.every;
    ro.T = ar.end;
    ro.angle_bodies = {sr.body("OUTER")};
    const lat::Records rr = lat::runup(sr, ar.profile, ar.unbalances, ar.outputs, ro);
    ro.angle_bodies = at.nonlinear.angle_bodies;
    const lat::Records rt = lat::runup(st, at.profile, at.unbalances, at.outputs, ro);
    std::string worst_label;
    const double e_run = record_diff(rr, rt, &worst_label);
    bool ratio_angle = rr.body.size() == 1 && rr.body[0] == "OUTER";
    double e_angle = 0.0;
    for (int i = 0; i < rr.samples() && ratio_angle; ++i) {
        ratio_angle = rr.body_angle[0][i] == -1.5 * rr.angle[i];
        e_angle = std::max(e_angle, std::fabs(rt.body_angle[0][i] - rr.body_angle[0][i]));
    }
    std::printf("   run-up, dwell and run-down with a spin table -1.5 x speed against the speed ratio -1.5: %zu "
                "records within %.1e (%s); angle of the body within %.1e rad\n", rr.label.size(), e_run,
                worst_label.c_str(), e_angle);
    check("linear run-up of a model whose second rotor has a spin table proportional to the speed: the records of the "
          "speed ratio (1e-9); the recorded angle of a body with a speed ratio is ratio x angle",
          n1 == 1 && n2 == 2 && n3 == 1 && st.table_bodies.size() == 2 && e_run <= 1e-9 && ratio_angle &&
              e_angle <= 1e-12);
    // result files of the deck with @CURVE_SHAFTS
    deck::RunOptions opt;
    opt.outdir = g_out + "/spin_feature";
    opt.verbose = false;
    deck::run_blocks(deck::parse_text(with_table, "runup_feature.rdk"), "runup_feature.rdk", opt);
    const Table hist = read_csv(opt.outdir + "/RUN_history.csv");
    bool files = hist.rows.size() == size_t(rt.samples()) && hist.cols.size() > 4 && hist.cols[3] == "angle.OUTER";
    for (size_t i = 0; i < hist.rows.size() && files; ++i)
        files = num(hist.rows[i][2]) == rt.angle[i] && num(hist.rows[i][3]) == rt.body_angle[0][i] &&
                num(hist.rows[i][4]) == rt.x(int(i), 0).real();
    const lat::Curves ct = lat::summarize(rt, at.curves);
    check("@CURVE_SHAFTS: the history file holds the angle of the body after the angle of the reference, and the "
          "curve file one more synchronous curve per record, bit for bit those of the functions",
          files && at.curve_shafts.size() == 1 && ct.find("F:B1.1x.OUTER") >= 0 &&
              same_curves(read_csv(opt.outdir + "/RUN_curves.csv"), ct));
    // curves of a record given by a formula: components that turn with the reference and with a body
    {
        const int ns = 4001;
        lat::Records r;
        r.label = {"V"};
        r.role = {lat::Records::VECTOR};
        r.x.resize(ns, 1);
        std::vector<double> psi(ns);
        const double om0 = 310.7 * kRpm, al = 1493.3 * kRpm;
        const cplx A1(2.0, 0.2), B1(0.3, 0.0), A2(-0.4, 1.1), B2(0.0, 0.15), c0(0.7, -0.2);
        for (int i = 0; i < ns; ++i) {
            const double t = i * 5.0e-4;
            const double ang = 0.2 + om0 * t + 0.5 * al * t * t;
            psi[i] = -(0.4 + 2.5 * ang);
            r.t.push_back(t);
            r.speed.push_back(om0 + al * t);
            r.angle.push_back(ang);
            r.x(i, 0) = A1 * std::exp(cplx(0.0, ang)) + B1 * std::exp(cplx(0.0, -ang)) +
                        A2 * std::exp(cplx(0.0, psi[i])) + B2 * std::exp(cplx(0.0, -psi[i])) + c0;
        }
        lat::CurveOptions co;
        co.bin = 100.0 * kRpm;
        co.w_lowpass = 2.0 * kPi * 6.0;
        co.speed_1x_min = 900.0 * kRpm;
        co.edge_time = 0.15;
        // demodulation: the filter of 6 Hz, run forward and backward, passes 1 / (1 + (f / 6)^8) of a component of the
        // frequency f [Hz] into the mean, which lowers the synchronous amplitude by that share: 1.1e-5 at 1500 rpm
        lat::CurveOptions cd = co;
        cd.speed_1x_min = 1500.0 * kRpm;
        cd.edge_time = 0.3;
        const lat::Curves d0 = lat::summarize(r, cd);  // without the angle of the body
        co.method = lat::CurveOptions::FIT;
        const lat::Curves f0 = lat::summarize(r, co);
        r.body = {"B"};
        r.body_angle = {psi};
        const lat::Curves f1 = lat::summarize(r, co);
        const lat::Curves d1 = lat::summarize(r, cd);
        // largest difference of a curve from a value over the bins that have one, relative
        auto off = [](const lat::Curves& c, const char* name, double want, int& bins) {
            const int k = c.find(name);
            double e = 0.0;
            bins = 0;
            for (int b = 0; k >= 0 && b < int(c.y.rows()); ++b) {
                if (std::isnan(c.y(b, k))) continue;
                e = std::max(e, std::fabs(c.y(b, k) - want) / want);
                ++bins;
            }
            return k < 0 ? 1.0 : e;
        };
        int nf = 0, nfb = 0, nd = 0, ndb = 0, n0 = 0;
        const double e_f1 = off(f1, "V.1x", std::abs(A1), nf), e_fb = off(f1, "V.1x.B", std::abs(A2), nfb);
        const double e_f0 = off(f0, "V.1x", std::abs(A1), n0);
        const double e_d1 = off(d1, "V.1x", std::abs(A1), nd), e_db = off(d1, "V.1x.B", std::abs(A2), ndb);
        bool same = d1.name.size() == 4 && d0.name.size() == 3 && f1.name.size() == 3 && f0.name.size() == 2;
        for (int k = 0; k < 3 && same; ++k)
            for (int b = 0; b < int(d0.y.rows()) && same; ++b)
                same = d0.name[k] == d1.name[k] &&
                       (d0.y(b, k) == d1.y(b, k) || (std::isnan(d0.y(b, k)) && std::isnan(d1.y(b, k))));
        std::printf("   record with components of the reference and of a body at -2.5 times its speed: fit of both in "
                    "%d bins within %.1e and %.1e (fit of the reference alone: %.1e); demodulation in %d bins within "
                    "%.1e and %.1e\n", nf, e_f1, e_fb, e_f0, nd, e_d1, e_db);
        check("fit with the angle of a body: the amplitudes of the components that turn with the reference and with "
              "the body (1e-13); the fit of the reference alone is off by more than 1e-3",
              nf > 20 && nfb == nf && e_f1 <= 1e-13 && e_fb <= 1e-13 && e_f0 > 1e-3);
        check("demodulation with the angle of a body above 1500 rpm, where the filter of 6 Hz passes 1e-5 of a "
              "synchronous component into the mean: both amplitudes (1e-4); the curves without the body do not change",
              nd > 10 && ndb == nd && e_d1 <= 1e-4 && e_db <= 1e-4 && same);
    }
    // nonlinear path with every mode against the linear run-up: a rotor with a spin table and a link with a power law
    {
        lat::Model m = laws.model;
        m.links[link_index(m, "H1")].law = lat::Law();
        m.links[link_index(m, "RUB")].law = lat::Law();
        lat::Link& c1 = m.links[link_index(m, "C1")];
        c1.law = lat::Law();
        c1.law.type = lat::Law::LINEAR;  // the law repeats the damper, whose linear part is removed
        c1.law.c = c1.C.topLeftCorner<2, 2>();
        c1.law.linear_part = lat::Law::REMOVED;
        c1.law.length_scale = 2.0e-5;
        const lat::Model plain = m;  // speed ratios and constant coefficients
        lat::SpinTable t2;
        t2.speed = {0.0, 400.0, 2000.0};
        t2.spin = {0.0, -900.0, -2500.0};
        for (lat::Shaft& s : m.shafts)
            if (s.name == "OUTER") {
                s.speed_ratio = 0.0;
                s.spin_table = t2;
            }
        for (lat::PointBody& b : m.points)
            if (b.name == "RING") {
                b.speed_ratio = 0.0;
                b.spin_table = t2;
            }
        const lat::Model tables = m;  // spin tables and constant coefficients
        lat::Link& b2 = m.links[link_index(m, "B2")];
        b2.power.speed_ref = 500.0;
        b2.power.exponent = 2.0;
        b2.power.k(0, 1) = 2.0e6;
        b2.power.k(1, 0) = -2.0e6;
        b2.power.c(0, 1) = 20.0;
        b2.power.has_k[0][1] = b2.power.has_k[1][0] = b2.power.has_c[0][1] = true;
        const lat::SpinProfile pr = profile({0.0, 0.02, 0.05}, {0.0, 6000.0, 6000.0});
        std::vector<int> unb;
        for (size_t i = 0; i < m.unbalances.size(); ++i) unb.push_back(int(i));
        const lat::System s(m), s_plain(plain), s_tab(tables);
        lat::RunupOptions rl;
        rl.dt = 1.0e-4;
        rl.every = 10;
        const std::vector<lat::Output> outs = lat::default_outputs(s);
        const lat::Records r_plain = lat::runup(s_plain, pr, unb, outs, rl);
        const lat::Records r_tab = lat::runup(s_tab, pr, unb, outs, rl);
        rl.angle_bodies = {s.body("OUTER")};
        const lat::Records r_lin = lat::runup(s, pr, unb, outs, rl);
        lat::NonlinearOptions o;
        o.reduction = lat::NonlinearOptions::FULL;
        o.refactor_domega = 0.0;
        o.gravity[1] = 0.0;
        o.dt = rl.dt;
        o.every = rl.every;
        o.angle_bodies = rl.angle_bodies;
        const lat::NonlinearModel nm(m, unb, 1.0, o);
        const lat::NonlinearResult res = nm.run(pr, kNaN, false);
        const lat::Records r_nl = nm.records(res, outs);
        std::string label;
        const double worst = record_diff(r_lin, r_nl, &label);
        const double by_table = record_diff(r_plain, r_tab), by_law = record_diff(r_tab, r_lin);
        // angle of the rotor at the end: its speed falls to -900 rad/s while the reference rises to 400 rad/s, then by
        // as much as the reference rises
        const double wt = 6000.0 * kRpm, t1 = 0.02 * 400.0 / wt, w2 = 900.0 + (wt - 400.0);
        const double angle_end = -(0.5 * 900.0 * t1 + 0.5 * (900.0 + w2) * (0.02 - t1) + w2 * 0.03);
        double e_ang = 0.0;
        const bool angles = r_lin.body_angle.size() == 1 && r_nl.body_angle.size() == 1 && r_nl.body == r_lin.body;
        for (int i = 0; i < r_lin.samples() && angles; ++i)
            e_ang = std::max(e_ang, std::fabs(r_nl.body_angle[0][i] - r_lin.body_angle[0][i]));
        const double e_end = angles ? std::fabs(r_lin.body_angle[0].back() - angle_end) : 1.0;
        bool noted = false;
        for (const std::string& n : nm.notes) noted = noted || n.find("power law") != std::string::npos;
        std::printf("   %zu records: nonlinear path within %.1e of the linear run-up (%s); the spin table changes the "
                    "records by %.2g of their peaks and the power law by %.2g; angle of the rotor within %.1e rad, at "
                    "the end %.1e rad from the closed form\n", outs.size(), worst, label.c_str(), by_table, by_law,
                    e_ang, e_end);
        check("a rotor with a spin table and a link whose cross-coupled coefficients grow with the square of the "
              "speed: every mode and a new step matrix at every step give the linear run-up (2e-10); the energy check "
              "is marked approximate, with a note", r_nl.samples() == r_lin.samples() && worst <= 2e-10 &&
              by_table > 1e-2 && by_law > 1e-2 && !nm.symmetric && !res.energy_exact && noted && res.nfail == 0);
        check("the angle of the rotor with a spin table is recorded by both run-ups (1e-13 rad) and equals the closed "
              "form at the end of the run (1e-13 rad)", angles && e_ang <= 1e-13 && e_end <= 1e-13);
    }
    // a body with a constant spin speed on a spring and a damper while the reference speed rises: its unbalance force
    // has the frequency of the spin speed, so the steady response is that of the model at (2 / dt) tan(w dt / 2)
    {
        const double K = 1e6, C = 100.0, DT = 3e-4, U = 1e-4, WS = 800.0;  // mass 1 kg
        const std::string text =
            "@POINT_BODY_DEFINITION { @POINT_BODY_NAME {MASS} { @MASS {1} @TRANSVERSE_INERTIA {0.01} "
            "@SPIN_SPEED {800} } }\n"
            "@LINK_DEFINITION { @LINK_NAME {SPRING} { @POINT_A {MASS} @STIFFNESS {1e6} @DAMPING {100} "
            "@TILT_STIFFNESS {1000} } }\n"
            "@UNBALANCE_DEFINITION { @UNBALANCE_NAME {U} { @LOCATION {MASS} @UNBALANCE {1e-4} @PHASE {0} } }\n"
            "@ANALYSIS_DEFINITION {\n"
            "    @ANALYSIS_NAME {RAMP} { @ANALYSIS_TYPE {RUNUP} @SPEED_SCHEDULE { @TIME {0, 0.6} @SPEED {100, 300} }\n"
            "        @TIME_STEP {3e-4} @OUTPUTS {R:SPRING} @CURVE_SHAFTS {MASS} }\n"
            "}\n";
        deck::RunOptions on;
        on.verbose = false;
        on.outdir = g_out + "/spin_note";
        deck::run_blocks(deck::parse_text(text, "spin_note.rdk"), "spin_note.rdk", on);
        const Table hs = read_csv(on.outdir + "/RAMP_history.csv");
        std::vector<cplx> q;
        for (size_t r = hs.rows.size() - 200; r < hs.rows.size(); ++r)
            q.push_back(cplx(hs.value(r, "R:SPRING.y"), hs.value(r, "R:SPRING.z")) *
                        std::exp(cplx(0.0, -hs.value(r, "angle.MASS"))));
        cplx mean = 0.0;
        for (const cplx& x : q) mean += x;
        mean /= double(q.size());
        double spread = 0.0;
        for (const cplx& x : q) spread = std::max(spread, std::abs(x - mean) / std::abs(mean));
        const double wd = 2.0 / DT * std::tan(0.5 * WS * DT);
        const cplx want = U * WS * WS / cplx(K - wd * wd, C * wd);
        const double e_resp = std::abs(mean - want) / std::abs(want);
        const std::string log = read_text(on.outdir + "/log.txt");
        double steps = 0.0, lower = 0.0;
        const size_t at_note = log.find("  time step: ");
        const bool note = at_note != std::string::npos &&
                          std::sscanf(log.c_str() + at_note, "  time step: %lf steps per period of the unbalance force "
                                      "at the highest speed; a resonance at that frequency appears %lf %% lower in "
                                      "speed", &steps, &lower) == 2;
        const double x = 0.5 * WS * DT;
        std::printf("   body with the constant spin speed 800 rad/s, reference from 100 to 300 rad/s: response within "
                    "%.1e of the model at (2 / dt) tan(w dt / 2), steady within %.1e; note of the log: %g steps per "
                    "period (%.4f)\n", e_resp, spread, steps, kPi / x);
        check("run-up of a body with a constant spin speed: the response to its unbalance has the frequency of the "
              "spin speed at every reference speed (1e-11); the note of the log on the time step uses that frequency",
              spread < 5e-11 && e_resp < 1e-11 && note && std::fabs(steps * x / kPi - 1.0) < 5e-3 &&
                  std::fabs(lower / (100.0 * (1.0 - std::atan(x) / x)) - 1.0) < 5e-3);
    }
}

int main(int argc, char** argv) {
    rd::start_process();
    if (argc > 1) g_tests = argv[1];
    if (argc > 2) g_out = argv[2];
    const auto t0 = std::chrono::steady_clock::now();
    std::printf("t_runup: tests in %s, result files in %s\n", g_tests.c_str(), g_out.c_str());
    try {
        RefFile ref(g_tests + "/ref_runup.txt");
        const deck::LatDeck laws = deck::build_lateral(deck::parse_file(g_tests + "/decks/runup_laws.rdk"));
        std::map<std::string, lat::Records> runs;
        case_routines(ref, laws);
        case_feature(ref);
        case_laws(ref, laws, runs);
        case_cross(laws);
        case_files(laws, runs);
        case_errors(laws);
        case_step_note();
        case_spin_laws(laws);
    } catch (const std::exception& e) {
        std::printf("exception: %s\n", e.what());
        all_ok = false;
    }
    std::printf("%.1f s\n%s\n", std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(),
                all_ok ? "ALL CHECKS PASSED" : "SOME CHECKS FAILED");
    return all_ok ? 0 : 1;
}
