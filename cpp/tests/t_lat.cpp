// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026 RotorDyn Studio contributors
//
// t_lat.cpp - lateral model (src/lat) and its input decks (src/deck/lateral).
//
//   (1) routines that the analyses use, against values of SciPy and of a separate Python implementation of the lateral
//       model, which is not part of this distribution (tests/ref_lateral.txt; below: the Python model): Brent's root
//       and minimum searches, the peak search with prominence and the mesh rule; and the assignment against a search
//       over all permutations;
//   (2) the deck tests/decks/lateral_feature.rdk, a model with every feature of the lateral model, against the Python
//       model: eigenvalues, whirl directions and energy shares with both solvers, a normalized mode shape, the
//       Campbell grid with its branches and crossings, unbalance and frequency responses, critical speeds; the result
//       files of the deck driver hold the same numbers and do not depend on the number of threads;
//   (3) the deck tests/decks/lateral_dampers.rdk, whose eigenvalues nearest to zero are real: the sparse solver
//       computes more eigenvalues until it holds the whirl modes asked for;
//   (4) the deck tests/decks/lateral_rotor_whirl.rdk, written by hand, against another reference: the whirl eigenvalues
//       of a shaft with an overhung disk from an Euler-Bernoulli model with consistent rotary inertia and gyroscopic
//       matrices (tests/ref_rotor_whirl.txt), through a parameter study and the result files;
//   (5) a shaft that no link holds to the ground: a zero shift is refused if it is asked for, both solvers agree with
//       a given shift and with the shift that they take by themselves, the free precession of the spinning shaft; the
//       modes at standstill are circular pairs, which start the branches; a coordinate without mass and stiffness is
//       refused;
//   (6) errors of lateral decks are reported with file and line; a link without coefficients is accepted with a note;
//   (7) spin speeds of the bodies given by a constant or by a table, one response of unbalances of several
//       frequencies, order lines of a body and link coefficients proportional to a power of the speed: against the
//       same models written with speed ratios and speed tables, against eigenvalues at the crossing speeds, and
//       against a search over the phases of the components;
//   (8) crossings in one interval of speeds in which two forward branches come near each other, against the critical
//       speeds of a disk on an offset spring in closed form;
//   (9) speeds at which a mode becomes unstable or stable again, against the closed solution of a mass on a damped
//       spring with cross-coupled stiffness;
//  (10) sharp peaks of the unbalance response between two speeds of the list, also two beside one local maximum, in the
//       first or last interval and without a local maximum in the list: with further speeds at the peaks, the
//       largest amplitudes against the closed solution of masses on damped springs, and the warning without them.
//
// Each comparison prints the difference it measured. The tolerances are 10 to 50 times the differences measured when
// the test was written; that of the dense solution of the damper model, whose eigenvalues are sensitive, is wider.
//
//   t_lat [folder of the tests] [folder for result files]     (defaults tests and build/t_lat; run from the folder cpp)
#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <limits>
#include <map>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <vector>

#include "core/process.hpp"
#include "deck/lateral.hpp"

using namespace rd;
typedef std::complex<double> cplx;

static bool all_ok = true;
static std::string g_tests = "tests", g_out = "build/t_lat";
static const double kRpm = rd::kPi / 30.0;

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

static const deck::LatAnalysis& find(const deck::LatDeck& d, const char* name) {
    for (const deck::LatAnalysis& a : d.analyses)
        if (a.name == name) return a;
    throw std::runtime_error(std::string("the deck has no analysis ") + name);
}

// ------------------------------------------------------------------------------------------------- (1) routines
static double f_root(double x) { return (x * x - 2.0) * x - 5.0; }
static double f_min(double x) { return (x - 1.3) * (x - 1.3) * (x + 2.0) * (x + 2.0) + 0.5 * x; }

// smallest sum of dist(i, j) over all assignments of min(rows, cols) pairs
static double brute_force(const Eigen::MatrixXd& dist) {
    const Eigen::MatrixXd a = dist.rows() > dist.cols() ? Eigen::MatrixXd(dist.transpose()) : dist;
    std::vector<int> p(a.cols());
    for (int j = 0; j < int(a.cols()); ++j) p[j] = j;
    double best = std::numeric_limits<double>::infinity();
    do {
        double s = 0.0;
        for (int i = 0; i < int(a.rows()); ++i) s += a(i, p[i]);
        best = std::min(best, s);
    } while (std::next_permutation(p.begin(), p.end()));
    return best;
}

static void case_routines(RefFile& ref) {
    std::printf("routines against values of SciPy and of the Python model\n");
    double worst = 0.0;
    for (int k = 0; k < 2; ++k) {
        const std::vector<std::string>& t = ref.next("brent_root");
        double root = 0.0;
        const bool found = lat::brent_root(f_root, 2.0, 3.0, num(t[1]), root);
        worst = std::max(worst, found ? std::fabs(root - num(t[2])) : 1.0);
    }
    double untouched = 7.0;
    const bool none = !lat::brent_root(f_root, 3.0, 4.0, 1e-9, untouched) && untouched == 7.0;
    std::printf("   root of x^3 - 2 x - 5 at the tolerances 1e-3 and 1e-12: largest difference %.1e\n", worst);
    check("Brent root equal to scipy.optimize.brentq (1e-15); no root reported without a change of sign",
          worst <= 1e-15 && none);
    worst = 0.0;
    bool calls_equal = true;
    for (int k = 0; k < 2; ++k) {
        const std::vector<std::string>& t = ref.next("brent_minimum");
        int calls = 0;
        const double x = lat::brent_minimum(
            [&](double v) {
                ++calls;
                return f_min(v);
            },
            0.0, 3.0, num(t[1]));
        worst = std::max(worst, std::fabs(x - num(t[2])));
        calls_equal = calls_equal && calls == integer(t[3]);
    }
    std::printf("   minimum of a quartic at the tolerances 1e-3 and 1e-9: largest difference %.1e\n", worst);
    check("Brent minimum equal to scipy.optimize.minimize_scalar in an interval (1e-15), with as many evaluations",
          worst <= 1e-15 && calls_equal);
    const std::vector<std::string>& ts = ref.next("series");
    std::vector<double> y;
    for (int i = 0; i < integer(ts[1]); ++i) y.push_back(num(ts[2 + i]));
    bool ok = true;
    for (int k = 0; k < 3; ++k) {
        const std::vector<std::string>& t = ref.next("peaks");
        std::vector<int> want;
        for (int i = 0; i < integer(t[2]); ++i) want.push_back(integer(t[3 + i]));
        ok = ok && lat::find_peaks(y, num(t[1])) == want;
    }
    check("peaks of a series with flat tops at three prominences equal to scipy.signal.find_peaks", ok);
    ok = true;
    for (int k = 0; k < 4; ++k) {
        const std::vector<std::string>& t = ref.next("grid");
        const int ns = integer(t[4]);
        std::vector<double> st;
        for (int i = 0; i < ns; ++i) st.push_back(num(t[5 + i]));
        const int ng = integer(t[5 + ns]);
        const std::vector<double> g = lat::grid(num(t[1]), num(t[2]), num(t[3]), st);
        bool same = int(g.size()) == ng;
        for (int i = 0; i < ng && same; ++i) same = g[i] == num(t[6 + ns + i]);
        ok = ok && same;
    }
    check("node positions of four shafts bit-identical to the Python model (number of elements rounded half to even)",
          ok);
    std::mt19937 gen(20261222u);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    std::uniform_int_distribution<int> I(0, 4);
    ok = true;
    int cases = 0;
    for (int r = 1; r <= 6; ++r)
        for (int c = 1; c <= 6; ++c)
            for (int k = 0; k < 20; ++k, ++cases) {
                Eigen::MatrixXd dist(r, c);
                for (int i = 0; i < r; ++i)
                    for (int j = 0; j < c; ++j) dist(i, j) = k % 2 ? double(I(gen)) : U(gen);  // odd k: ties
                const std::vector<std::pair<int, int>> pairs = lat::assignment(dist);
                std::set<int> rows, cols;
                double sum = 0.0;
                for (const std::pair<int, int>& ij : pairs) {
                    rows.insert(ij.first);
                    cols.insert(ij.second);
                    sum += dist(ij.first, ij.second);
                }
                const size_t np = size_t(std::min(r, c));
                ok = ok && pairs.size() == np && rows.size() == np && cols.size() == np &&
                     std::fabs(sum - brute_force(dist)) <= 1e-12;
            }
    check("assignment of " + std::to_string(cases) + " matrices up to 6 x 6 (half with ties): the sum of all "
          "permutations' smallest", ok);
}

// ------------------------------------------------------------------------------------------------- (2) feature model
// largest difference of the outputs of a response from a block of the reference file, relative to the largest value of
// each output over the block
static double response_error(RefFile& ref, const char* tag, const lat::Response& r,
                             const std::vector<lat::Output>& outs, bool& ok) {
    const std::vector<std::string> th = ref.next("response");
    const int np = integer(th[2]), no = integer(th[3]);
    ok = th[1] == tag && int(r.w.size()) == np && int(outs.size()) == no;
    std::vector<double> peak(no, 0.0), diff(no, 0.0);
    double e = 0.0;
    for (int k = 0; k < np; ++k) {
        const std::vector<double> v = ref.numbers();
        if (!ok) continue;
        e = std::max(e, std::fabs(r.w[k] - v[0]) / std::fabs(v[0]));
        for (int o = 0; o < no; ++o) {
            cplx Y, Z;
            lat::output_yz(r, outs[o], k, Y, Z);
            const cplx Yr(v[1 + 4 * o], v[2 + 4 * o]), Zr(v[3 + 4 * o], v[4 + 4 * o]);
            peak[o] = std::max(peak[o], std::max(std::abs(Yr), std::abs(Zr)));
            diff[o] = std::max(diff[o], std::max(std::abs(Y - Yr), std::abs(Z - Zr)));
        }
    }
    for (int o = 0; o < no && ok; ++o) e = std::max(e, diff[o] / peak[o]);
    return e;
}

static void case_feature(RefFile& ref) {
    std::printf("deck lateral_feature.rdk against the Python model\n");
    const std::vector<deck::Block> blocks = deck::parse_file(g_tests + "/decks/lateral_feature.rdk");
    const bool multibody = deck::is_lateral(deck::parse_file(g_tests + "/decks/rotor_whirl.rdk"));
    const deck::LatDeck d = deck::build_lateral(blocks);
    const lat::System s(d.model);
    const std::vector<std::string>& tm = ref.next("model");
    std::printf("   %d nodes, %d unknowns, %zu analyses\n", s.nnode, s.n, d.analyses.size());
    check("the deck is taken as a lateral model (a multibody deck is not); nodes and unknowns as in the Python model",
          deck::is_lateral(blocks) && !multibody && s.nnode == integer(tm[1]) && s.n == integer(tm[2]));

    // eigenvalues, whirl directions and energy shares at one speed, both solvers
    const std::vector<std::string> te = ref.next("eig");
    const int nm = integer(te[2]);
    std::vector<std::vector<double>> rows;
    for (int j = 0; j < nm; ++j) rows.push_back(ref.numbers());
    const size_t nb = s.body_name.size(), nl = d.model.links.size();
    for (const char* name : {"EIG_D", "EIG_S"}) {
        const deck::LatAnalysis& a = find(d, name);
        const lat::ModeSet md = lat::eig(s, a.speed, a.eigen);
        double el = 0.0, ef = 0.0, es = 0.0;
        bool ok = md.size() == nm && rows[0].size() == 3 + nb + nl + 1 &&
                  std::fabs(a.speed - num(te[1]) * kRpm) <= 1e-12 * a.speed &&
                  a.eigen.sparse == (std::string(name) == "EIG_S");
        for (int j = 0; j < nm && ok; ++j) {
            const cplx lr(rows[j][0], rows[j][1]);
            el = std::max(el, std::abs(md.lam[j] - lr) / std::abs(lr));
            ef = std::max(ef, std::fabs(lat::forward_fraction(s, md.vec.col(j)) - rows[j][2]));
            const lat::Shares sh = lat::energy_shares(s, md.vec.col(j), a.speed);
            for (size_t b = 0; b < nb; ++b) es = std::max(es, std::fabs(sh.kin_body[b] - rows[j][3 + b]));
            for (size_t l = 0; l < nl; ++l) es = std::max(es, std::fabs(sh.se[l] - rows[j][3 + nb + l]));
            es = std::max(es, std::fabs(sh.se_beams - rows[j][3 + nb + nl]));
        }
        std::printf("   %s: eigenvalues %.1e (relative), forward fractions %.1e, energy shares %.1e\n", name, el, ef,
                    es);
        check(std::string(name) + ": 12 eigenvalues (1e-10), their forward fractions (1e-8) and energy shares (1e-9)",
              ok && el <= 1e-10 && ef <= 1e-8 && es <= 1e-9);
    }

    // forward mode nearest to the first order and its normalized shape
    {
        const std::vector<std::string> th = ref.next("shape");
        const std::vector<double> v = ref.numbers();
        const deck::LatAnalysis& a = find(d, "NEAR");
        const lat::ModeSet md = lat::eig(s, a.speed, a.eigen);
        const int j = lat::mode_near_order(s, md, a.whirl, a.order);
        bool ok = j == integer(th[1]) && int(v.size()) == 2 * s.n && a.whirl == 1;
        double e = 0.0, second = 0.0;
        if (ok) {
            const Eigen::VectorXcd u = lat::normalized_shape(md.vec.col(j));
            for (int i = 0; i < s.n; ++i) {
                e = std::max(e, std::abs(u[i] - cplx(v[2 * i], v[2 * i + 1])));
                if (i % lat::NDOF < 2 && std::abs(u[i]) < 1.0 - 1e-12) second = std::max(second, std::abs(u[i]));
            }
        }
        std::printf("   mode %d: shape %.1e (the next largest lateral component is %.3f of the largest)\n", j + 1, e,
                    second);
        check("forward mode nearest to the first order; its shape, normalized by the largest lateral component (1e-9)",
              ok && e <= 1e-9);
    }

    // Campbell grid, branches and crossings
    const std::vector<std::string> tc = ref.next("campbell");
    const int ns = integer(tc[1]);
    const deck::LatAnalysis& ac = find(d, "CAMP");
    const lat::Campbell c = lat::campbell(s, ac.speeds, ac.eigen, ac.wmax, ac.shares);
    {
        bool ok = int(c.speeds.size()) == ns;
        double el = 0.0;
        for (int i = 0; i < ns; ++i) {
            const std::vector<double> v = ref.numbers();
            if (!ok) continue;
            const int cnt = int(v[1]);
            ok = c.modes[i].size() == cnt && std::fabs(c.speeds[i] - v[0] * kRpm) <= 1e-12 * (1.0 + c.speeds[i]);
            for (int j = 0; j < cnt && ok; ++j) {
                const cplx lr(v[2 + 2 * j], v[3 + 2 * j]);
                el = std::max(el, std::abs(c.modes[i].lam[j] - lr) / std::abs(lr));
            }
        }
        std::printf("   Campbell grid: eigenvalues %.1e\n", el);
        check("Campbell grid: 12 eigenvalues at each of 11 speeds (1e-9)", ok && el <= 1e-9);
        // branches, numbered in the order in which a scan over the speeds and the modes meets them
        ref.next("branches");
        const std::vector<std::vector<std::pair<int, int>>> br = lat::branches(c);
        std::vector<std::vector<int>> owner(ns);
        for (int i = 0; i < ns && ok; ++i) owner[i].assign(c.modes[i].size(), -1);
        for (size_t b = 0; b < br.size() && ok; ++b)
            for (const std::pair<int, int>& ij : br[b]) owner[ij.first][ij.second] = int(b);
        std::map<int, int> number;
        bool same = ok;
        for (int i = 0; i < ns; ++i) {
            const std::vector<std::string>& t = ref.next();
            if (!same) continue;
            same = int(t.size()) == c.modes[i].size();
            for (int j = 0; j < c.modes[i].size() && same; ++j) {
                const int label = number.emplace(owner[i][j], int(number.size())).first->second;
                same = owner[i][j] >= 0 && label == integer(t[j]);
            }
        }
        std::printf("   %zu branches\n", br.size());
        check("branches through the grid (modes joined by the assignment of largest MAC) equal to those of the Python "
              "model", same);
        const std::vector<std::string>& tx = ref.next("crossings");
        const std::vector<lat::Crossing> xs =
            lat::fw_crossings(s, c, ac.eigen, ac.orders.at(0), ac.refine, ac.min_fwd, ac.xtol);
        ok = ok && int(xs.size()) == integer(tx[1]);
        double ex = 0.0;
        for (size_t k = 0; k < xs.size() && ok; ++k) ex = std::max(ex, std::fabs(xs[k].speed / kRpm - num(tx[2 + k])));
        std::printf("   %zu crossings: largest difference %.1e rpm (tolerance of the search %.1e rpm)\n", xs.size(), ex,
                    ac.xtol / kRpm);
        check("crossings of the forward branches with the first-order line (1e-4 rpm)", ok && ex <= 1e-4);
    }

    // responses
    for (const char* name : {"UNB_IN", "UNB_OUT", "FRF"}) {
        const deck::LatAnalysis& a = find(d, name);
        const lat::Response r = a.type == deck::LatAnalysis::FREQUENCY_RESPONSE
                                    ? lat::frequency_response(s, a.freqs, a.at, a.dir, a.speed)
                                    : lat::unbalance_response(s, a.speeds, a.unbalances);
        bool ok = false;
        const double e = response_error(ref, name, r, a.outputs, ok);
        std::printf("   %s: %.1e of the largest value of each output\n", name, e);
        check(std::string(name) + ": link forces, disk displacements and sensors against frequency (1e-10)",
              ok && e <= 1e-10);
    }

    // critical speeds
    const std::vector<std::string>& tk = ref.next("critical");
    const deck::LatAnalysis& ak = find(d, "CRIT");
    const std::vector<lat::Output> outs = ak.outputs.empty() ? lat::default_outputs(s) : ak.outputs;
    const lat::CriticalResult res = lat::critical_speeds(s, ak.speeds, ak.cases, outs, ak.crit);
    {
        const bool ok = int(res.critical.size()) == integer(tk[1]) && int(res.peaks.size()) == integer(tk[2]);
        double e = 0.0;
        for (size_t k = 0; k < res.critical.size() && ok; ++k)
            e = std::max(e, std::fabs(res.critical[k] / kRpm - num(tk[3 + k])));
        std::printf("   %zu critical speeds from %zu peaks: largest difference %.1e rpm\n", res.critical.size(),
                    res.peaks.size(), e);
        check("critical speeds from the response peaks of one case per unbalance (1e-9 rpm; as many peaks)",
              ok && e <= 1e-9);
    }

    // the deck driver writes the same numbers
    deck::RunOptions opt;
    opt.outdir = g_out + "/feature";
    opt.verbose = false;
    const deck::RunSummary sum = deck::run_blocks(blocks, "lateral_feature.rdk", opt);
    {
        const deck::LatAnalysis& a = find(d, "EIG_S");
        const lat::ModeSet md = lat::eig(s, a.speed, a.eigen);
        const Table tmod = read_csv(opt.outdir + "/EIG_S_modes.csv");
        const std::set<std::string> roles(s.body_role.begin(), s.body_role.end());
        // mode columns, the kinetic shares by body and by role, three strain shares per link, that of the shafts
        bool same = tmod.rows.size() == size_t(md.size()) && tmod.cols.size() == 7 + nb + roles.size() + 3 * nl + 1;
        for (int j = 0; j < md.size() && same; ++j)
            same = tmod.value(j, "real") == md.lam[j].real() && tmod.value(j, "imag") == md.lam[j].imag() &&
                   tmod.value(j, "forward_fraction") == lat::forward_fraction(s, md.vec.col(j));
        size_t nmodes = 0;
        for (const lat::ModeSet& m : c.modes) nmodes += size_t(m.size());
        const Table tcrit = read_csv(opt.outdir + "/CRIT_critical_speeds.csv");
        bool crit = tcrit.rows.size() == res.critical.size();
        for (size_t k = 0; k < res.critical.size() && crit; ++k)
            crit = tcrit.value(k, "critical_speed") == res.critical[k];
        const Table tunb = read_csv(opt.outdir + "/UNB_IN.csv");
        const bool sizes = read_csv(opt.outdir + "/CAMP_campbell.csv").rows.size() == nmodes &&
                           read_csv(opt.outdir + "/CAMP_crossings.csv").rows.size() == 2 &&
                           tunb.rows.size() == find(d, "UNB_IN").speeds.size() && tunb.cols.size() == 2 + 6 * 10 &&
                           read_csv(opt.outdir + "/FRF.csv").rows.size() == find(d, "FRF").freqs.size() &&
                           read_csv(opt.outdir + "/CRIT_peaks.csv").rows.size() == res.peaks.size() &&
                           read_csv(opt.outdir + "/CRIT_maxima.csv").rows.size() == ak.cases.size() * outs.size() &&
                           read_csv(opt.outdir + "/NEAR_modes.csv").rows.size() == 1 &&
                           read_csv(opt.outdir + "/NEAR_shapes.csv").rows.size() == size_t(s.nnode) &&
                           read_csv(opt.outdir + "/EIG_D_shapes.csv").rows.size() == size_t(nm * s.nnode);
        check("deck driver: 8 analyses; its files hold eigenvalues and critical speeds to the last digit, and all rows",
              sum.analyses == 8 && same && crit && sizes);
    }
    {
        deck::RunOptions four = opt;
        four.outdir = g_out + "/feature_threads";
        four.threads = 4;
        deck::run_blocks(blocks, "lateral_feature.rdk", four);
        auto content = [](const std::string& path) {
            std::ifstream f(path, std::ios::binary);
            std::ostringstream os;
            os << f.rdbuf();
            return os.str();
        };
        int files = 0, different = 0;
        for (const auto& e : std::filesystem::directory_iterator(opt.outdir)) {
            const std::string name = e.path().filename().string();
            if (e.path().extension() != ".csv") continue;
            ++files;
            const std::string a = content(opt.outdir + "/" + name);
            different += a.empty() || a != content(four.outdir + "/" + name);
        }
        std::printf("   %d result files, %d different on 4 threads\n", files, different);
        check("deck driver: the same result files on 1 and on 4 threads", files >= 12 && different == 0);
    }
}

// ------------------------------------------------------------------------------------------- (3) real eigenvalues
static void case_dampers(RefFile& ref) {
    std::printf("deck lateral_dampers.rdk: real eigenvalues nearest to zero\n");
    const std::vector<std::string> t = ref.next("dampers");
    const std::vector<double> v = ref.numbers();
    const int nm = integer(t[2]), few = integer(t[3]);
    const deck::LatDeck d = deck::build_lateral(deck::parse_file(g_tests + "/decks/lateral_dampers.rdk"));
    const lat::System s(d.model);
    const deck::LatAnalysis &as = find(d, "EIG_S"), &ad = find(d, "EIG_D");
    lat::EigenOptions fixed = as.eigen;
    fixed.nev = 2 * as.eigen.nmodes + 8;
    const lat::ModeSet ms = lat::eig(s, as.speed, as.eigen), md = lat::eig(s, ad.speed, ad.eigen),
                       mf = lat::eig(s, as.speed, fixed);
    double es = 0.0, ed = 0.0;
    const bool ok = ms.size() == nm && md.size() == nm && int(v.size()) == 2 * nm && as.eigen.sparse &&
                    !ad.eigen.sparse;
    for (int j = 0; j < nm && ok; ++j) {
        const cplx lr(v[2 * j], v[2 * j + 1]);
        es = std::max(es, std::abs(ms.lam[j] - lr) / std::abs(lr));
        ed = std::max(ed, std::abs(md.lam[j] - lr) / std::abs(lr));
    }
    std::printf("   sparse solver: %d eigenvalues computed for %d whirl modes (%.1e from the Python model); with %d "
                "given, %d whirl modes\n", ms.nev, ms.size(), es, fixed.nev, mf.size());
    std::printf("   dense solver: %d whirl modes (%.1e from the Python model)\n", md.size(), ed);
    check("sparse solver: eigenvalues added until the 4 whirl modes of lowest frequency are found (1e-7)",
          ok && ms.nev > fixed.nev && es <= 1e-7);
    check("a given number of eigenvalues is not increased: fewer whirl modes than asked for, as in the Python model",
          mf.size() < nm && few < nm && mf.nev == fixed.nev);
    check("dense solver: the same 4 whirl modes (1e-10)", ok && ed <= 1e-10);
}

// ------------------------------------------------------------------------------------------------- (4) whirl reference
static void case_rotor_whirl() {
    std::printf("deck lateral_rotor_whirl.rdk against the Euler-Bernoulli reference, through a parameter study\n");
    const std::vector<deck::Block> blocks = deck::parse_file(g_tests + "/decks/lateral_rotor_whirl.rdk");
    deck::RunOptions opt;
    opt.outdir = g_out + "/rotor_whirl";
    opt.verbose = false;
    const deck::RunSummary sum = deck::run_blocks(blocks, "lateral_rotor_whirl.rdk", opt);
    const Table tm = read_csv(opt.outdir + "/WHIRL_modes.csv");
    RefFile ref(g_tests + "/ref_rotor_whirl.txt");
    double worst = 0.0, worst_turning = 0.0;
    int entries = 0, wrong = 0;
    std::set<double> speeds;
    for (; ref.at < ref.lines.size(); ++entries) {
        const std::vector<double> v = ref.numbers();  // Omega, k, s in the turning frame, s in the fixed frame
        const double omega = v[0], re = v[4], im = v[5];
        speeds.insert(omega);
        const cplx lr(re, std::fabs(im));
        const int dir = im > 0.0 ? 1 : -1;  // forward whirl for a positive imaginary part
        double best = std::numeric_limits<double>::infinity();
        for (size_t r = 0; r < tm.rows.size(); ++r) {
            if (tm.value(r, "OMEGA") != omega) continue;
            // at standstill the two directions have the same eigenvalue and the direction is not defined
            if (omega != 0.0 && int(tm.value(r, "whirl")) != dir) continue;
            best = std::min(best, std::abs(cplx(tm.value(r, "real"), tm.value(r, "imag")) - lr) / std::abs(lr));
        }
        if (!(best < 1e-2)) ++wrong;
        worst = std::max(worst, best);
        if (omega != 0.0) worst_turning = std::max(worst_turning, best);
    }
    std::printf("   %d eigenvalues at %zu speeds: largest relative difference %.1e (%.1e at the speeds above zero)\n",
                entries, speeds.size(), worst, worst_turning);
    check("4 runs of the study; forward and backward whirl eigenvalues at 0, 300, 1000 and 3000 rad/s (1e-5)",
          sum.analyses == 4 && entries == 32 && speeds.size() == 4 && wrong == 0 && worst <= 1e-5);
    // parameters replaced from outside
    const deck::LatDeck d = deck::build_lateral(blocks, {{"EI", 1.288e5}});
    bool refused = false, unknown = false;
    try {
        deck::RunOptions o2;
        o2.verbose = false;
        o2.overrides["OMEGA"] = 100.0;
        deck::run_blocks(blocks, "lateral_rotor_whirl.rdk", o2);
    } catch (const std::exception&) {
        refused = true;
    }
    try {
        deck::build_lateral(blocks, {{"NONE", 1.0}});
    } catch (const std::exception&) {
        unknown = true;
    }
    check("a parameter value given from outside replaces that of the deck; the study parameter and unknown names are "
          "refused", d.model.shafts.at(0).segments.at(0).Ik == 1.288e5 / 2.0e11 && refused && unknown);
    // Crossings in a speed interval that starts at standstill. On its isotropic bearings every mode of this rotor has
    // at standstill a partner with the same eigenvalue, so the modes at standstill have no whirl direction. The
    // reference is the speed list that starts at 300 rad/s, below the first crossing.
    const deck::LatDeck d0 = deck::build_lateral(blocks, {});
    const lat::System sys(d0.model);
    lat::EigenOptions eo;
    eo.nmodes = 8;
    auto forward = [&](const std::vector<double>& speeds) {
        const lat::Campbell c = lat::campbell(sys, speeds, eo, std::numeric_limits<double>::infinity(), false);
        return lat::fw_crossings(sys, c, eo, 1.0, true, 0.5, 1e-7);
    };
    const std::vector<lat::Crossing> xs = forward({0.0, 1000.0, 3000.0}), xr = forward({300.0, 1000.0, 3000.0});
    const bool same = xs.size() == xr.size() && !xs.empty();
    double dx = 0.0, fmin = 1.0;
    int below = 0;
    for (size_t k = 0; k < xs.size() && same; ++k) {
        dx = std::max(dx, std::fabs(xs[k].speed - xr[k].speed));
        fmin = std::min(fmin, xs[k].fwd_frac);
        below += xs[k].speed < 1000.0;
    }
    std::printf("   speed list from standstill: %zu forward crossings (%zu from 300 rad/s), %d below 1000 rad/s at "
                "%.6f rad/s; largest difference %.1e rad/s, smallest forward fraction %.6f\n",
                xs.size(), xr.size(), below, xs.empty() ? 0.0 : xs[0].speed, dx, fmin);
    check("a speed list from standstill gives the forward crossings of the list from 300 rad/s (1e-6 rad/s): one "
          "below 1000 rad/s, all in circular forward whirl", same && dx <= 1e-6 && below == 1 && fmin > 0.999);
}

// ------------------------------------------------------------------------------------------------- (5) free shaft
static void case_free() {
    std::printf("shaft without a link to the ground\n");
    lat::Model m;
    lat::Material steel;
    steel.name = "steel";
    steel.E = 2.0e11;
    steel.nu = 0.3;
    steel.rho = 7850.0;
    m.materials.push_back(steel);
    lat::Shaft shaft;
    shaft.name = "S";
    shaft.speed_ratio = 1.0;
    shaft.h = 0.025;
    lat::Segment sg;
    const double D = 0.05, L = 1.0;
    sg.x0 = 0.0;
    sg.x1 = L;
    sg.A = rd::kPi * D * D / 4.0;
    sg.I = rd::kPi * D * D * D * D / 64.0;
    sg.material = 0;
    shaft.segments.push_back(sg);
    m.shafts.push_back(shaft);
    const lat::System s(m);
    int refused = 0;
    lat::EigenOptions o;
    o.nmodes = 6;
    o.auto_shift = false;
    for (bool sparse : {false, true}) {
        o.sparse = sparse;
        try {
            lat::eig(s, 0.0, o);
        } catch (const std::exception& e) {
            refused += std::string(e.what()).find("shift") != std::string::npos;
        }
    }
    check("a zero shift that is asked for is refused by both solvers (eigenvalues of the rigid motions at zero)",
          refused == 2);
    o.shift = -200.0;
    o.sparse = false;
    const lat::ModeSet md = lat::eig(s, 0.0, o);
    o.sparse = true;
    const lat::ModeSet ms = lat::eig(s, 0.0, o);
    double e = 0.0, pair = 0.0;
    const bool ok = md.size() == 6 && ms.size() == 6;
    for (int j = 0; j < 6 && ok; ++j) e = std::max(e, std::abs(md.lam[j] - ms.lam[j]) / std::abs(ms.lam[j]));
    for (int j = 0; j < 6 && ok; j += 2)
        pair = std::max(pair, std::abs(ms.lam[j] - ms.lam[j + 1]) / std::abs(ms.lam[j]));
    // first bending frequency of a free-free Euler-Bernoulli beam; shear and rotary inertia lower it slightly
    const double w_eb = 22.373285448061 * std::sqrt(steel.E * sg.I / (steel.rho * sg.A)) / (L * L);
    const double ratio = ok ? ms.lam[0].imag() / w_eb : 0.0;
    std::printf("   shift -200: dense and sparse differ by %.1e; the two planes by %.1e; first frequency %.4f of the "
                "Euler-Bernoulli value\n", e, pair, ratio);
    check("with a shift: 3 pairs of bending modes from both solvers (2e-8), the first within 1 % below Euler-Bernoulli",
          ok && e <= 2e-8 && pair <= 2e-8 && ratio > 0.99 && ratio < 1.0);
    // The shift that the solvers take by themselves, at standstill and with gyroscopic moments. The spinning shaft has
    // one more frequency, the free precession Omega Ip / It of its rigid tilt, which rounding errors of the stiffness
    // matrix change by approximately 5e-8 with every solver and shift.
    double ea = 0.0, ep = 0.0, rigid = 1.0, moved[2] = {0.0, 0.0};
    bool same = true;
    const double precession = 0.5 * 0.25 * D * D / (0.0625 * D * D + L * L / 12.0);  // of the speed
    for (double speed : {0.0, 2000.0}) {
        o = lat::EigenOptions();
        o.nmodes = 6;
        o.shift = -200.0;
        o.sparse = false;
        const lat::ModeSet ref = lat::eig(s, speed, o);
        o.shift = 0.0;
        for (bool sparse : {false, true}) {
            o.sparse = sparse;
            const lat::ModeSet a = lat::eig(s, speed, o);
            same = same && a.size() == ref.size() && a.size() == 6;
            for (int j = 0; j < 6 && same; ++j) {
                double& d = std::abs(ref.lam[j]) < 100.0 ? ep : ea;
                d = std::max(d, std::abs(a.lam[j] - ref.lam[j]) / std::abs(ref.lam[j]));
            }
            moved[sparse] = a.shift.real();
            if (speed > 0.0 && same) rigid = a.lam[0].imag() / (speed * precession) - 1.0;
        }
    }
    std::printf("   shift taken by the dense and the sparse solver: %g and %g; difference to the dense one with -200: "
                "bending %.1e, free precession %.1e; free precession against Omega Ip / It: %.1e\n",
                moved[0], moved[1], ea, ep, rigid);
    check("without a shift: both solvers take the same negative one; same bending modes (2e-8), precession (5e-7)",
          same && ea <= 2e-8 && ep > 0.0 && ep <= 5e-7 && moved[0] < 0.0 && moved[0] == moved[1]);
    check("free precession of the spinning shaft (1e-4)", std::fabs(rigid) <= 1e-4);
    // At standstill each bending mode is a pair with one eigenvalue. The program gives the backward and the forward
    // circular mode of the pair, which are the modes of the slowly turning shaft.
    double direction = 0.0, similar = 1.0;
    int joined = 0;
    for (bool sparse : {false, true}) {
        o = lat::EigenOptions();
        o.nmodes = 9;  // four pairs and a half; at the second speed the free precession and four pairs
        o.sparse = sparse;
        const lat::Campbell c =
            lat::campbell(s, {0.0, 1000.0}, o, std::numeric_limits<double>::infinity(), false);
        for (int j = 0; j < 8; ++j) direction = std::max(direction, std::fabs(c.fwd_frac[0].at(j) - (j % 2)));
        for (const auto& br : lat::branches(c, 0.5)) {
            if (br.size() < 2) continue;
            const int a = br[0].second, b = br[1].second;
            ++joined;
            similar = std::min(similar, lat::mac(c.modes[0].vec.col(a), c.modes[1].vec.col(b)));
            direction = std::max(direction, std::fabs(c.fwd_frac[0][a] - c.fwd_frac[1][b]));
        }
    }
    std::printf("   standstill: forward fractions 0, 1, 0, 1, ... within %.1e; %d branches from there to 1000 rad/s, "
                "least MAC %.6f\n", direction, joined, similar);
    check("at standstill: a backward and a forward circular mode of each pair, joined to the modes at 1000 rad/s",
          direction <= 1e-8 && joined == 16 && similar > 0.999);
    // a point body without tilt inertia on a link without tilt stiffness: no shift helps
    lat::PointBody pb;
    pb.name = "P";
    pb.m = 1.0;
    m.points.push_back(pb);
    lat::Link l;
    l.name = "L";
    l.a.body = "P";
    l.K(0, 0) = l.K(1, 1) = 1e6;
    m.links.push_back(l);
    const lat::System sp(m);
    std::string text;
    try {
        lat::eig(sp, 0.0, o);
    } catch (const std::exception& e) {
        text = e.what();
    }
    check("a coordinate without mass and stiffness is refused with its reason",
          text.find("neither mass nor stiffness") != std::string::npos);
}

// ------------------------------------------------------------------------------------------------- (6) deck errors
static void case_errors() {
    std::printf("errors of lateral decks\n");
    const std::string base =
        "@MATERIAL_DEFINITION { @MATERIAL_NAME {ST} { @YOUNG_MODULUS {2e11} @POISSON_RATIO {0.3} @DENSITY {7850} } }\n"
        "@SHAFT_DEFINITION {\n"
        "    @SHAFT_NAME {R} { @SPEED_RATIO {1} @ELEMENT_LENGTH {0.1}\n"
        "        @SEGMENT { @X {0, 1} @MATERIAL_NAME {ST} @OUTER_DIAMETER {0.05} } }\n"
        "    @SHAFT_NAME {C} { @SPEED_RATIO {0} @ELEMENT_LENGTH {0.1}\n"
        "        @SEGMENT { @X {0, 1} @MATERIAL_NAME {ST} @OUTER_DIAMETER {0.2} @INNER_DIAMETER {0.19} } }\n"
        "}\n"
        "@LINK_DEFINITION {\n"
        "    @LINK_NAME {B1} { @POINT_A {R, 0} @POINT_B {C, 0} @STIFFNESS {1e7} }\n"
        "    @LINK_NAME {B2} { @POINT_A {R, 1} @POINT_B {C, 1} @STIFFNESS {1e7} }\n"
        "    @LINK_NAME {M1} { @POINT_A {C, 0.5} @STIFFNESS {1e8} @TILT_STIFFNESS {1e6} }\n"
        "}\n"
        "@UNBALANCE_DEFINITION { @UNBALANCE_NAME {U} { @LOCATION {R, 0.5} @UNBALANCE {1e-5} } }\n";
    const char* bad[] = {
        "@NODE_DEFINITION { @NODE_NAME {A} { @POSITION {0, 0, 0} } }",
        "@DISK_DEFINITION { @DISK_NAME {D} { @LOCATION {R, 1.5} @MASS {1} } }",
        "@LINK_DEFINITION { @LINK_NAME {X} { @POINT_A {R, 0.5} @POINT_B {R, 0.5} @STIFFNESS {1} } }",
        "@LINK_DEFINITION { @LINK_NAME {X} { @POINT_A {R, 0.5} @STIFFNESS {1}\n"
        "    @STIFFNESS_MATRIX {1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1} } }",
        "@UNBALANCE_DEFINITION { @UNBALANCE_NAME {V} { @LOCATION {C, 0.5} @UNBALANCE {1e-5} } }\n"
        "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {A} { @ANALYSIS_TYPE {UNBALANCE_RESPONSE} @SPEEDS {100} } }",
        "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {A} { @ANALYSIS_TYPE {UNBALANCE_RESPONSE} @SPEEDS {100}\n"
        "    @OUTPUTS {F:NONE} } }",
        "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {A} { @ANALYSIS_TYPE {MODE_SHAPES} @SPEED {0} @EIGEN_SOLVER {DENSE}\n"
        "    @SHIFT {0, 5} } }",
        "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {A} { @ANALYSIS_TYPE {CRITICAL_SPEEDS} @SPEEDS {300, 200, 100} } }",
        "@SHAFT_DEFINITION { @SHAFT_NAME {S2} { @SPEED_RATIO {1} @ELEMENT_LENGTH {0.1}\n"
        "    @SEGMENT { @X {0, 0.5} @MATERIAL_NAME {ST} @OUTER_DIAMETER {0.05} }\n"
        "    @SEGMENT { @X {0.6, 1} @MATERIAL_NAME {ST} @OUTER_DIAMETER {0.05} } } }",
        "@SHAFT_DEFINITION { @SHAFT_NAME {S3} { @SPEED_RATIO {1} @ELEMENT_LENGTH {0.1}\n"
        "    @SEGMENT { @X {0, 0.5} @MATERIAL_NAME {AL} @OUTER_DIAMETER {0.05} } } }",
        "@SHAFT_DEFINITION { @SHAFT_NAME {S4} { @SPEED_RATIO {1}\n"
        "    @SEGMENT { @X {0, 0.5} @MATERIAL_NAME {ST} @OUTER_DIAMETER {0.05} } } }",
        "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {A} { @ANALYSIS_TYPE {CAMPBELL} @SPEEDS {0, 100} @MODES {3} } }",
        "@SHAFT_DEFINITION { @SHAFT_NAME {S5} { @SPEED_RATIO {1} @SPIN_SPEED {100} @ELEMENT_LENGTH {0.1}\n"
        "    @SEGMENT { @X {0, 0.5} @MATERIAL_NAME {ST} @OUTER_DIAMETER {0.05} } } }",
        "@SHAFT_DEFINITION { @SHAFT_NAME {S6} { @ELEMENT_LENGTH {0.1}\n"
        "    @SPIN_TABLE { @SPEED {0, 100, 100} @SPIN {0, 1, 2} }\n"
        "    @SEGMENT { @X {0, 0.5} @MATERIAL_NAME {ST} @OUTER_DIAMETER {0.05} } } }",
        "@SHAFT_DEFINITION { @SHAFT_NAME {S7} { @ELEMENT_LENGTH {0.1}\n"
        "    @SEGMENT { @X {0, 0.5} @MATERIAL_NAME {ST} @OUTER_DIAMETER {0.05} } } }",
        "@POINT_BODY_DEFINITION { @POINT_BODY_NAME {P} { @MASS {1} @SPIN_SPEED {0} } }",
        "@LINK_DEFINITION { @LINK_NAME {X} { @POINT_A {R, 0.5}\n"
        "    @SPEED_TABLE { @SPEED {0, 100} @KYZ {0, 1e5} }\n"
        "    @SPEED_POWER_LAW { @REFERENCE_SPEED {100} @EXPONENT {2} @KYZ {1e5} } } }",
        "@LINK_DEFINITION { @LINK_NAME {X} { @POINT_A {R, 0.5}\n"
        "    @SPEED_POWER_LAW { @REFERENCE_SPEED {100} @EXPONENT {0} @KYZ {1e5} } } }",
        "@LINK_DEFINITION { @LINK_NAME {X} { @POINT_A {R, 0.5}\n"
        "    @SPEED_POWER_LAW { @REFERENCE_SPEED {100} @EXPONENT {2} } } }",
        "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {A} { @ANALYSIS_TYPE {CAMPBELL} @SPEEDS {0, 100}\n"
        "    @SHAFT_ORDERS {C, 1} } }",
        "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {A} { @ANALYSIS_TYPE {CAMPBELL} @SPEEDS {0, 100}\n"
        "    @SHAFT_ORDERS {R} } }",
        "@SHAFT_DEFINITION { @SHAFT_NAME {S8} { @SPEED_RATIO {2} @ELEMENT_LENGTH {0.1}\n"
        "    @SEGMENT { @X {0, 0.5} @MATERIAL_NAME {ST} @OUTER_DIAMETER {0.05} } } }\n"
        "@UNBALANCE_DEFINITION { @UNBALANCE_NAME {V} { @LOCATION {S8, 0.2} @UNBALANCE {1e-5} } }\n"
        "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {A} { @ANALYSIS_TYPE {CRITICAL_SPEEDS} @SPEEDS {100, 200, 300}\n"
        "    @CASE {BOTH, U, V} } }"};
    int errs = 0;
    for (const char* t : bad) {
        try {
            deck::build_lateral(deck::parse_text(base + t, "bad.rdk"));
            std::printf("   no error for: %s\n", t);
        } catch (const std::exception& e) {
            errs += std::string(e.what()).rfind("bad.rdk:", 0) == 0;
            std::printf("   %s\n", e.what());
        }
    }
    check("malformed lateral decks rejected, the message starting with file and line",
          errs == int(sizeof bad / sizeof bad[0]));
    // a link without coefficients (an axial mount, say) changes nothing and is noted
    const deck::LatDeck d0 = deck::build_lateral(deck::parse_text(base, "base.rdk"));
    const deck::LatDeck d1 = deck::build_lateral(
        deck::parse_text(base + "@LINK_DEFINITION { @LINK_NAME {AXIAL} { @POINT_A {C, 0.2} } }", "base.rdk"));
    const lat::System s0(d0.model), s1(d1.model);
    lat::EigenOptions o;
    o.nmodes = 6;
    const lat::ModeSet m0 = lat::eig(s0, 500.0, o), m1 = lat::eig(s1, 500.0, o);
    bool same = m0.size() == 6 && m1.size() == 6 && s0.n == s1.n + 0;
    for (int j = 0; j < 6 && same; ++j) same = m0.lam[j] == m1.lam[j];
    std::printf("   %zu note: %s\n", d1.notes.size(), d1.notes.empty() ? "" : d1.notes[0].c_str());
    check("a link without stiffness and damping is accepted with a note; the eigenvalues are bit-identical",
          d0.notes.empty() && d1.notes.size() == 1 && d1.model.links.size() == 4 && same);
}

// ------------------------------------------------------------------------------------------------- (7) options
// bytes of a file, or its text with the line ends of the platform read as \n (empty if there is no file)
static std::string read_text(const std::string& path, bool bytes = true) {
    std::ifstream f(path, bytes ? std::ios::in | std::ios::binary : std::ios::in);
    std::ostringstream s;
    s << f.rdbuf();
    return s.str();
}
static std::string error_text(const std::function<void()>& f) {
    try {
        f();
    } catch (const std::exception& e) {
        return e.what();
    }
    return std::string();
}

// RunOptions::expressions (rotordyn -p) and RunOptions::analyses (rotordyn -a) on lateral decks
static void case_options() {
    std::printf("options of a run: expressions in place of those of parameters, selected analyses\n");
    const std::vector<deck::Block> whirl = deck::parse_file(g_tests + "/decks/lateral_rotor_whirl.rdk");
    auto ik = [](const deck::LatDeck& d) { return d.model.shafts.at(0).segments.at(0).Ik; };
    const double e = 2.0e11;
    const bool values = ik(deck::build_lateral(whirl, {}, {{"EI", "2 * L * 6.44e4"}})) == 2.0 * 1.0 * 6.44e4 / e &&
                        ik(deck::build_lateral(whirl, {{"L", 2.5}}, {{"EI", "L * 6.44e4"}})) == 2.5 * 6.44e4 / e &&
                        ik(deck::build_lateral(whirl, {{"EI", 7.0e4}}, {{"EI", "L * 6.44e4"}})) == 7.0e4 / e;
    const std::string below = error_text([&] { deck::build_lateral(whirl, {}, {{"L", "2 * EI"}}); });
    const std::string none = error_text([&] { deck::build_lateral(whirl, {}, {{"NONE", "1"}}); });
    const std::string study = error_text([&] {
        deck::RunOptions o;
        o.verbose = false;
        o.expressions["OMEGA"] = "100";
        deck::run_blocks(whirl, "lateral_rotor_whirl.rdk", o);
    });
    deck::RunOptions ol;
    ol.verbose = false;
    ol.outdir = g_out + "/options";
    ol.expressions = {{"EI", "2 * L * 6.44e4"}, {"MU", "15.4"}};
    deck::run_blocks(whirl, "lateral_rotor_whirl.rdk", ol);
    const std::string log = read_text(ol.outdir + "/log.txt", false);
    std::printf("   %s\n   %s\n   %s\n", below.c_str(), none.c_str(), study.c_str());
    check("an expression given from outside replaces that of a parameter and uses the parameters above it, with the "
          "values given for them from outside; a value given for the same parameter comes first",
          values);
    check("refused with a message: a parameter that the deck defines below, a name that the deck does not define, the "
          "parameter of the study",
          below.find("unknown name 'EI'") != std::string::npos && below.find("above L") != std::string::npos &&
              none.find("'NONE' is not defined in the deck") != std::string::npos &&
              study.find("varied by the parameter study") != std::string::npos);
    check("the log names the parameters set from outside with their values, and the expression where it is not the "
          "value itself",
          log.find("parameter EI set to 128800 on the command line (2 * L * 6.44e4)\n") != std::string::npos &&
              log.find("parameter MU set to 15.4 on the command line\n") != std::string::npos);

    // selected analyses: the files of the run of all analyses are those of case_feature
    const std::vector<deck::Block> feature = deck::parse_file(g_tests + "/decks/lateral_feature.rdk");
    deck::RunOptions os;
    os.verbose = false;
    os.outdir = g_out + "/feature_selected";
    os.analyses = {"FRF", "CAMP"};
    std::remove((os.outdir + "/EIG_S_modes.csv").c_str());
    std::remove((os.outdir + "/UNB_IN.csv").c_str());
    const deck::RunSummary sum = deck::run_blocks(feature, "lateral_feature.rdk", os);
    bool same = true;
    for (const char* f : {"/CAMP_campbell.csv", "/CAMP_crossings.csv", "/FRF.csv"}) {
        const std::string t = read_text(os.outdir + f);
        same = same && !t.empty() && t == read_text(g_out + "/feature" + f);
    }
    const std::string unknown = error_text([&] {
        deck::RunOptions o = os;
        o.analyses = {"CAMP", "NONE"};
        deck::run_blocks(feature, "lateral_feature.rdk", o);
    });
    std::printf("   %s\n", unknown.c_str());
    check("two of the eight analyses selected: they alone run, and their result files equal those of the run of all "
          "analyses byte for byte",
          sum.analyses == 2 && same && read_text(os.outdir + "/EIG_S_modes.csv").empty() &&
              read_text(os.outdir + "/UNB_IN.csv").empty() &&
              read_text(os.outdir + "/log.txt", false).find("analyses selected on the command line: CAMP, FRF\n") !=
                  std::string::npos);
    check("an analysis that the deck does not define is refused with the names of the deck",
          unknown.find("analysis 'NONE' is not defined in the deck, which defines EIG_D, EIG_S, NEAR, CAMP, UNB_IN, "
                       "UNB_OUT, FRF, CRIT") != std::string::npos);
}

// ------------------------------------------------------------------------------------------------- (7) spin laws
// Two rotors and a point body in a casing. The first text is the spin of the rotor B and of the point body FAN, the
// second one more keywords of the link A2.
static std::string spin_model(const std::string& spin, const std::string& a2 = std::string()) {
    return "@MATERIAL_DEFINITION { @MATERIAL_NAME {ST} { @YOUNG_MODULUS {2e11} @POISSON_RATIO {0.3} "
           "@DENSITY {7850} } }\n"
           "@SHAFT_DEFINITION {\n"
           "    @SHAFT_NAME {A} { @SPEED_RATIO {1} @ELEMENT_LENGTH {0.05}\n"
           "        @SEGMENT { @X {0, 0.6} @MATERIAL_NAME {ST} @OUTER_DIAMETER {0.04} } }\n"
           "    @SHAFT_NAME {B} { " + spin + " @ELEMENT_LENGTH {0.05}\n"
           "        @SEGMENT { @X {0.7, 1.2} @MATERIAL_NAME {ST} @OUTER_DIAMETER {0.05} @INNER_DIAMETER {0.03} } }\n"
           "    @SHAFT_NAME {C} { @SPEED_RATIO {0} @ELEMENT_LENGTH {0.1}\n"
           "        @SEGMENT { @X {0, 1.2} @MATERIAL_NAME {ST} @OUTER_DIAMETER {0.3} @INNER_DIAMETER {0.29} } }\n"
           "}\n"
           "@POINT_BODY_DEFINITION {\n"
           "    @POINT_BODY_NAME {FAN} { @MASS {2} @TRANSVERSE_INERTIA {0.01} @POLAR_INERTIA {0.02} " + spin +
           " @X {1.25} }\n"
           "}\n"
           "@DISK_DEFINITION {\n"
           "    @DISK_NAME {DA} { @LOCATION {A, 0.45} @MASS {6} @TRANSVERSE_INERTIA {0.02} @POLAR_INERTIA {0.04} }\n"
           "    @DISK_NAME {DB} { @LOCATION {B, 0.8} @MASS {8} @TRANSVERSE_INERTIA {0.03} @POLAR_INERTIA {0.06} }\n"
           "}\n"
           "@LINK_DEFINITION {\n"
           "    @LINK_NAME {A1} { @POINT_A {A, 0} @POINT_B {C, 0} @STIFFNESS {2e7} @DAMPING {800} }\n"
           "    @LINK_NAME {A2} { @POINT_A {A, 0.6} @POINT_B {C, 0.6} @STIFFNESS {2e7} @DAMPING {800} " + a2 + " }\n"
           "    @LINK_NAME {B1} { @POINT_A {B, 0.7} @POINT_B {C, 0.7} @STIFFNESS {3e7} @DAMPING {900} }\n"
           "    @LINK_NAME {B2} { @POINT_A {B, 1.2} @POINT_B {C, 1.2} @STIFFNESS {3e7} @DAMPING {900} }\n"
           "    @LINK_NAME {FB} { @POINT_A {FAN} @POINT_B {B, 1.2} @STIFFNESS {5e7} @TILT_STIFFNESS {2e5}\n"
           "        @DAMPING {100} @TILT_DAMPING {1} }\n"
           "    @LINK_NAME {M1} { @POINT_A {C, 0.1} @STIFFNESS {8e7} @DAMPING {2000} @TILT_STIFFNESS {1e6} }\n"
           "    @LINK_NAME {M2} { @POINT_A {C, 1.1} @STIFFNESS {6e7} @DAMPING {2000} }\n"
           "}\n"
           "@UNBALANCE_DEFINITION {\n"
           "    @UNBALANCE_NAME {UA} { @LOCATION {A, 0.45} @UNBALANCE {2e-5} @PHASE {0} }\n"
           "    @UNBALANCE_NAME {UB} { @LOCATION {B, 0.8} @UNBALANCE {3e-5} @PHASE {40 * DEG} }\n"
           "    @UNBALANCE_NAME {UF} { @LOCATION {FAN} @UNBALANCE {1e-5} @PHASE {-70 * DEG} }\n"
           "}\n";
}

// largest difference of the first whirl eigenvalues of two systems at a speed, relative to each eigenvalue
static double eig_diff(const lat::System& a, const lat::System& b, double speed, int nmodes = 12) {
    lat::EigenOptions o;
    o.nmodes = nmodes;
    o.sparse = false;
    const lat::ModeSet ma = lat::eig(a, speed, o), mb = lat::eig(b, speed, o);
    if (ma.size() != nmodes || mb.size() != nmodes) return 1.0;
    double e = 0.0;
    for (int j = 0; j < nmodes; ++j) e = std::max(e, std::abs(ma.lam[j] - mb.lam[j]) / std::abs(ma.lam[j]));
    return e;
}
// largest difference of two responses relative to the largest magnitude of the first, and of their frequencies
static double response_diff(const lat::Response& a, const lat::Response& b) {
    if (a.Q.rows() != b.Q.rows() || a.Q.cols() != b.Q.cols()) return 1.0;
    double e = (a.Q - b.Q).cwiseAbs().maxCoeff() / a.Q.cwiseAbs().maxCoeff();
    for (size_t k = 0; k < a.w.size(); ++k) e = std::max(e, std::fabs(a.w[k] - b.w[k]) / std::fabs(a.w[k]));
    return e;
}
// largest magnitude and root mean square of a sum of harmonic components from a grid over the phases of all of them
static void phase_search(const std::vector<std::pair<cplx, cplx>>& yz, int n, double& largest, double& rms) {
    const size_t nc = yz.size();
    std::vector<int> at(nc, 0);
    std::vector<cplx> turn(n);
    for (int i = 0; i < n; ++i) turn[i] = std::polar(1.0, 2.0 * rd::kPi * double(i) / double(n));
    double best = 0.0, sum = 0.0;
    long count = 0;
    for (bool more = true; more;) {
        cplx y = 0.0, z = 0.0;
        for (size_t c = 0; c < nc; ++c) {
            y += yz[c].first * turn[at[c]];
            z += yz[c].second * turn[at[c]];
        }
        const double r2 = y.real() * y.real() + z.real() * z.real();
        best = std::max(best, r2);
        sum += r2;
        ++count;
        size_t c = 0;
        while (c < nc && ++at[c] == n) at[c++] = 0;
        more = c < nc;
    }
    largest = std::sqrt(best);
    rms = std::sqrt(sum / double(count));
}

static void case_spin_laws() {
    std::printf("spin speeds of the bodies, unbalances of several frequencies, power laws of the links\n");
    auto build = [](const std::string& text) { return deck::build_lateral(deck::parse_text(text, "spin.rdk")); };
    const std::vector<double> speeds = {300.0, 800.0, 1500.0};
    const std::vector<int> ub = {1, 2};  // UB and UF
    // a spin table equal to -1.5 x speed against the speed ratio -1.5
    const deck::LatDeck dr = build(spin_model("@SPEED_RATIO {-1.5}"));
    const deck::LatDeck dt = build(spin_model("@SPIN_TABLE { @SPEED {0, 500, 2000} @SPIN {0, -750, -3000} }"));
    const lat::System sr(dr.model), st(dt.model);
    double e_eig = 0.0;
    for (double w : speeds) e_eig = std::max(e_eig, eig_diff(sr, st, w));
    const lat::Response rr = lat::unbalance_response(sr, speeds, ub);
    const double e_resp = response_diff(rr, lat::unbalance_response(st, speeds, ub));
    std::printf("   spin table -1.5 x speed against the speed ratio -1.5 at 3 speeds: 12 eigenvalues within %.1e, "
                "response to the unbalances of B and FAN within %.1e\n", e_eig, e_resp);
    check("a spin table proportional to the speed gives the eigenvalues (1e-13) and the unbalance response (1e-11) of "
          "the speed ratio", st.table_bodies.size() == 2 && sr.table_bodies.empty() && e_eig <= 1e-13 &&
          e_resp <= 1e-11 && rr.w[1] == 1.5 * 800.0);
    // a constant spin speed against the speed ratio that gives it at each speed
    const deck::LatDeck dc = build(spin_model("@SPIN_SPEED {-900}"));
    const lat::System sc(dc.model);
    double e_ceig = 0.0, e_cresp = 0.0, e_w = 0.0, moved = 0.0;
    for (double w : speeds) {
        char text[64];
        std::snprintf(text, sizeof text, "@SPEED_RATIO {%.17g}", -900.0 / w);
        const deck::LatDeck dk = build(spin_model(text));
        const lat::System sk(dk.model);
        e_ceig = std::max(e_ceig, eig_diff(sc, sk, w));
        const lat::Response a = lat::unbalance_response(sc, {w}, ub);
        e_cresp = std::max(e_cresp, response_diff(a, lat::unbalance_response(sk, {w}, ub)));
        e_w = std::max(e_w, std::fabs(a.w[0] - 900.0));
        moved = std::max(moved, eig_diff(sc, sr, w));
    }
    std::printf("   constant spin speed -900 rad/s against the ratios -900 / speed: eigenvalues within %.1e, response "
                "within %.1e; the eigenvalues of the ratio -1.5 differ by %.2g\n", e_ceig, e_cresp, moved);
    check("a constant spin speed gives, at each reference speed, the model with the speed ratio spin / speed "
          "(eigenvalues 1e-13, response 1e-11); the frequency of its unbalance forces is the spin speed",
          dc.model.shafts.at(1).role == "ROTOR" && e_ceig <= 1e-13 && e_cresp <= 1e-11 && e_w == 0.0 && moved > 1e-3);
    // sum of components against a search over their phases
    {
        double large = 0.0, rms = 0.0, e = 0.0;
        const double a1 = 3.0, a2 = 1.25;
        lat::combine_components({{a1, cplx(0.0, -a1)}, {a2, cplx(0.0, a2)}}, large, rms);
        e = std::max({e, std::fabs(large - (a1 + a2)), std::fabs(rms - std::hypot(a1, a2))});
        lat::combine_components({{a1, 0.0}, {0.0, a2}}, large, rms);
        e = std::max({e, std::fabs(large - std::hypot(a1, a2)), std::fabs(rms - std::hypot(a1, a2) / std::sqrt(2.0))});
        const cplx Y(0.7, -1.9), Z(2.2, 0.4);
        lat::combine_components({{Y, Z}}, large, rms);
        e = std::max({e, std::fabs(large - lat::component_abs(Y, Z, lat::COMP_MAJOR)),
                      std::fabs(rms - std::sqrt(0.5 * (std::norm(Y) + std::norm(Z))))});
        std::mt19937 gen(20261223u);
        std::uniform_real_distribution<double> U(-1.0, 1.0);
        double e_large = 0.0, e_rms = 0.0;
        bool above = true;
        for (int k = 0; k < 20; ++k) {
            std::vector<std::pair<cplx, cplx>> yz(k % 2 ? 3 : 2);
            for (auto& c : yz) c = {cplx(U(gen), U(gen)), cplx(U(gen), U(gen))};
            double want = 0.0, want_rms = 0.0;
            phase_search(yz, k % 2 ? 90 : 720, want, want_rms);
            lat::combine_components(yz, large, rms);
            above = above && large >= want * (1.0 - 1e-12);
            e_large = std::max(e_large, std::fabs(large - want) / want);
            e_rms = std::max(e_rms, std::fabs(rms - want_rms) / want_rms);
        }
        std::printf("   sum of components: two circles, two lines and one ellipse within %.1e; 20 random sets of 2 "
                    "and 3 components against a grid of phases: largest within %.1e (never below), rms within %.1e\n",
                    e, e_large, e_rms);
        check("largest magnitude and root mean square of a sum of components of different frequencies: closed forms "
              "(1e-14) and a search over the phases (grids of 720 and 90 points per phase: 3e-3; rms 2e-13)",
              e <= 1e-14 && above && e_large <= 3e-3 && e_rms <= 2e-13);
    }
    // result files: one response of unbalances of two frequencies, and order lines of the bodies
    const std::string table = "@SPIN_TABLE { @SPEED {0, 2000} @SPIN {-600, -1800} }";
    const std::string text = spin_model(table) +
        "@ANALYSIS_DEFINITION {\n"
        "    @ANALYSIS_NAME {ALL} { @ANALYSIS_TYPE {UNBALANCE_RESPONSE} @SPEEDS {300, 800, 1500} }\n"
        "    @ANALYSIS_NAME {ONLY_A} { @ANALYSIS_TYPE {UNBALANCE_RESPONSE} @SPEEDS {300, 800, 1500}\n"
        "        @UNBALANCES {UA} }\n"
        "    @ANALYSIS_NAME {ONLY_B} { @ANALYSIS_TYPE {UNBALANCE_RESPONSE} @SPEEDS {300, 800, 1500}\n"
        "        @UNBALANCES {UB, UF} }\n"
        "    @ANALYSIS_NAME {CAMP} { @ANALYSIS_TYPE {CAMPBELL} @SPEED_RANGE {0, 2000, 21} @NUMBER_OF_MODES {12}\n"
        "        @EIGEN_SOLVER {DENSE} @ORDERS {1} @SHAFT_ORDERS {A, 1} @SHAFT_ORDERS {B, 1, 2}\n"
        "        @REFINE_CROSSINGS {YES} @CROSSING_TOLERANCE {1e-7} }\n"
        "}\n";
    deck::RunOptions opt;
    opt.verbose = false;
    opt.outdir = g_out + "/spin";
    std::remove((opt.outdir + "/ALL.csv").c_str());
    deck::run_blocks(deck::parse_text(text, "spin.rdk"), "spin.rdk", opt);
    const bool same_files = !read_text(opt.outdir + "/ONLY_A.csv").empty() &&
                            read_text(opt.outdir + "/ALL_1x_A.csv") == read_text(opt.outdir + "/ONLY_A.csv") &&
                            read_text(opt.outdir + "/ALL_1x_B.csv") == read_text(opt.outdir + "/ONLY_B.csv") &&
                            read_text(opt.outdir + "/ALL.csv").empty();
    const Table ta = read_csv(opt.outdir + "/ALL_1x_A.csv"), tb = read_csv(opt.outdir + "/ALL_1x_B.csv");
    const Table tt = read_csv(opt.outdir + "/ALL_total.csv");
    double e_large = 0.0, e_rms = 0.0, e_freq = 0.0;
    bool above = tt.rows.size() == 3 && tt.cols.size() > 1 && tt.cols.size() % 2 == 1;
    for (size_t c = 1; c + 1 < tt.cols.size() && above; c += 2) {
        const std::string label = tt.cols[c].substr(0, tt.cols[c].rfind(".largest"));
        for (size_t k = 0; k < tt.rows.size(); ++k) {
            const std::vector<std::pair<cplx, cplx>> yz = {
                {cplx(ta.value(k, label + ".y_re"), ta.value(k, label + ".y_im")),
                 cplx(ta.value(k, label + ".z_re"), ta.value(k, label + ".z_im"))},
                {cplx(tb.value(k, label + ".y_re"), tb.value(k, label + ".y_im")),
                 cplx(tb.value(k, label + ".z_re"), tb.value(k, label + ".z_im"))}};
            double want = 0.0, want_rms = 0.0;
            phase_search(yz, 360, want, want_rms);
            const double large = tt.value(k, label + ".largest"), rms = tt.value(k, label + ".rms");
            above = above && large >= want * (1.0 - 1e-12);
            e_large = std::max(e_large, std::fabs(large - want) / want);
            e_rms = std::max(e_rms, std::fabs(rms - want_rms) / want_rms);
        }
    }
    const double spin_b[3] = {600.0 + 0.6 * 300.0, 600.0 + 0.6 * 800.0, 600.0 + 0.6 * 1500.0};
    for (size_t k = 0; k < 3 && above; ++k)
        e_freq = std::max({e_freq, std::fabs(ta.value(k, "frequency") - speeds[k]),
                           std::fabs(tb.value(k, "frequency") - spin_b[k]) / spin_b[k]});
    std::printf("   response of three unbalances on bodies of two spin laws: %zu outputs; total against the phase "
                "search: largest within %.1e, rms within %.1e; frequencies within %.1e\n", (tt.cols.size() - 1) / 2,
                e_large, e_rms, e_freq);
    check("one response of unbalances of two frequencies: a file per frequency, byte for byte that of the response of "
          "its unbalances alone, and no file of one frequency", same_files);
    check("the file of the total holds the largest magnitude and the root mean square of the sum of the two "
          "components (grid of 360 points per phase: 1e-4; rms 2e-12); the frequencies are the spin speeds (1e-15)",
          above && e_large <= 1e-4 && e_rms <= 2e-12 && e_freq <= 1e-15);
    // order lines: those of the reference rotor equal the crossings of @ORDERS; those of the rotor B, which turns
    // backward, cross backward modes, and each crossing is an eigenvalue of the model at that speed
    const deck::LatDeck db = build(spin_model(table));
    const lat::System sb(db.model);
    const Table tc = read_csv(opt.outdir + "/CAMP_crossings.csv");
    const Table ts = read_csv(opt.outdir + "/CAMP_shaft_crossings.csv");
    size_t na = 0, nb = 0;
    bool same_a = true, on_line = true;
    double e_cross = 0.0, e_frac = 0.0, fmin = 1.0;
    lat::EigenOptions eo;
    eo.sparse = false;
    eo.nmodes = 40;
    for (size_t r = 0; r < ts.rows.size(); ++r) {
        if (ts.rows[r][0] == "A") {
            same_a = same_a && na < tc.rows.size() && ts.rows[r][1] == tc.rows[na][0] &&
                     ts.rows[r][2] == tc.rows[na][1] && ts.rows[r][3] == tc.rows[na][2] &&
                     ts.rows[r][4] == tc.rows[na][3];
            ++na;
            continue;
        }
        ++nb;
        const double speed = ts.value(r, "speed"), w = 2.0 * rd::kPi * ts.value(r, "frequency_hz");
        on_line = on_line && ts.rows[r][0] == "B" &&
                  std::fabs(w - ts.value(r, "order") * (600.0 + 0.6 * speed)) <= 1e-12 * w;
        const lat::ModeSet md = lat::eig(sb, speed, eo);
        int best = 0;
        for (int j = 1; j < md.size(); ++j)
            if (std::fabs(md.lam[j].imag() - w) < std::fabs(md.lam[best].imag() - w)) best = j;
        const double back = 1.0 - lat::forward_fraction(sb, md.vec.col(best));
        e_cross = std::max(e_cross, std::fabs(md.lam[best].imag() - w) / w);
        e_frac = std::max(e_frac, std::fabs(back - ts.value(r, "forward_fraction")));
        fmin = std::min(fmin, back);
    }
    std::printf("   order lines: %zu crossings of the line of A (%zu of @ORDERS), %zu of the lines 1 and 2 of B; at "
                "the speeds of B's crossings an eigenvalue lies within %.1e of the line, backward share at least %.4f "
                "(file within %.1e)\n", na, tc.rows.size(), nb, e_cross, fmin, e_frac);
    check("the order line of the reference rotor given by its name has the crossings of @ORDERS, digit for digit",
          na > 0 && na == tc.rows.size() && same_a);
    check("the order lines of a rotor that turns backward with a spin table cross backward modes: at each crossing "
          "speed the model has an eigenvalue on the line (1e-10), and the file gives the share of the whirl in the "
          "direction of that rotor (1e-9)", nb > 0 && on_line && e_cross <= 1e-10 && fmin > 0.5 && e_frac <= 1e-9);
    // coefficients proportional to a power of the speed against a table that holds them at the three speeds
    const std::string law = "@SPEED_POWER_LAW { @REFERENCE_SPEED {1000} @EXPONENT {2} @KYZ {4e6} @KZY {-4e6} "
                            "@CYY {50} }";
    const std::string tab = "@SPEED_TABLE { @SPEED {300, 800, 1500}\n"
                            "    @KYZ {4e6 * 0.3 * 0.3, 4e6 * 0.8 * 0.8, 4e6 * 1.5 * 1.5}\n"
                            "    @KZY {-4e6 * 0.3 * 0.3, -4e6 * 0.8 * 0.8, -4e6 * 1.5 * 1.5}\n"
                            "    @CYY {50 * 0.3 * 0.3, 50 * 0.8 * 0.8, 50 * 1.5 * 1.5} }";
    const deck::LatDeck dp = build(spin_model("@SPEED_RATIO {-1.5}", law));
    const deck::LatDeck dq = build(spin_model("@SPEED_RATIO {-1.5}", tab));
    const lat::System sp(dp.model), sq(dq.model);
    double e_pw = 0.0, effect = 0.0;
    for (double w : speeds) {
        e_pw = std::max(e_pw, eig_diff(sp, sq, w));
        effect = std::max(effect, eig_diff(sp, sr, w));
    }
    const double e_pr = response_diff(lat::unbalance_response(sp, speeds, {0}),
                                      lat::unbalance_response(sq, speeds, {0}));
    const lat::Link& a2 = dp.model.links.at(1);
    lat::Mat4 K, C, Kn, Cn, K0, C0, Kb, Cb;
    a2.matrices(500.0, K, C);
    a2.matrices(-500.0, Kn, Cn);
    a2.matrices(0.0, K0, C0);
    a2.matrices(500.0, Kb, Cb, false);
    const bool values = K(0, 1) == 1.0e6 && K(1, 0) == -1.0e6 && C(0, 0) == 12.5 && K(0, 0) == 2.0e7 &&
                        C(1, 1) == 800.0 && Kn == K && Cn == C && K0(0, 1) == 0.0 && C0(0, 0) == 0.0 &&
                        K0(0, 0) == 2.0e7 && Kb(0, 1) == 0.0 && Cb(0, 0) == 0.0 && Kb(1, 1) == 2.0e7;
    std::printf("   power law of the cross-coupled stiffness and of one damping coefficient against a table at 3 "
                "speeds: eigenvalues within %.1e, response within %.1e; the law changes the eigenvalues by %.2g\n",
                e_pw, e_pr, effect);
    check("coefficients proportional to the square of the speed give the eigenvalues (1e-13) and the response (3e-12) "
          "of a table that holds them at the speeds of the analysis", e_pw <= 1e-13 && e_pr <= 3e-12 && effect > 1e-4);
    check("the law gives the coefficient at the reference speed times (|speed| / reference speed)^exponent, replaces "
          "the constant coefficient of the same entry and leaves the others", values);
}

// ------------------------------------------------------------------------------------------------- (8) near branches
// A disk (mass m, moments of inertia I_t and I_p) on isotropic springs K and K_t, whose lateral spring acts at the
// distance d from the disk. Forward circular whirl at the speed of rotation has the critical speeds
//   (K - m W^2) (K_t + K d^2 - (I_t - I_p) W^2) = (K d)^2.
// The translation and the tilt of the disk are coupled by the offset; the tilt frequency rises with the speed, so the
// two forward branches come near each other, below, between or above the two critical speeds.
static void case_near_branches() {
    std::printf("two forward branches that come near each other\n");
    const double m = 1.0, It = 0.01, K = 1.0e6;
    int models = 0, right[3] = {0, 0, 0};
    double worst[3] = {0.0, 0.0, 0.0}, apart = 1.0;
    for (double ratio : {0.3, 0.4, 0.5, 0.6, 0.7})
        for (double wt : {650.0, 750.0, 850.0, 950.0, 1050.0})
            for (double d : {0.003, 0.01, 0.02, 0.03}) {
                const double Ip = ratio * It, Kt = It * wt * wt;
                const double a = m * (It - Ip), b = K * (It - Ip) + m * (Kt + K * d * d), c = K * Kt;
                const double r = std::sqrt(b * b - 4.0 * a * c);
                const double W1 = std::sqrt((b - r) / (2.0 * a)), W2 = std::sqrt((b + r) / (2.0 * a));
                apart = std::min(apart, W2 / W1 - 1.0);
                ++models;
                // (0) from half of the first critical speed, (1) from standstill, (2) the disk turns 20 times as fast
                // as the reference and the line is that of the disk
                for (int k = 0; k < 3; ++k) {
                    const double N = k == 2 ? 20.0 : 1.0;
                    std::ostringstream t;
                    t.precision(17);
                    t << "@POINT_BODY_DEFINITION { @POINT_BODY_NAME {DISK} { @MASS {" << m << "} @TRANSVERSE_INERTIA {"
                      << It << "} @POLAR_INERTIA {" << Ip << "} @SPEED_RATIO {" << N << "} } }\n"
                      << "@LINK_DEFINITION { @LINK_NAME {SPRING} { @POINT_A {DISK} @STIFFNESS {" << K
                      << "} @TILT_STIFFNESS {" << Kt << "} @OFFSET {" << d << "} } }\n";
                    const lat::System s(deck::build_lateral(deck::parse_text(t.str(), "near"), {}).model);
                    lat::EigenOptions eo;
                    eo.nmodes = 4;
                    const std::vector<double> speeds = {k == 1 ? 0.0 : 0.5 * W1 / N, 1.3 * W2 / N};
                    const lat::Campbell cb =
                        lat::campbell(s, speeds, eo, std::numeric_limits<double>::infinity(), false);
                    const std::vector<lat::Crossing> xs =
                        lat::fw_crossings(s, cb, eo, 1.0, true, 0.5, 1e-7 * speeds[1], k == 2 ? s.body("DISK") : -1);
                    if (xs.size() != 2) continue;
                    const double e = std::max(std::fabs(xs[0].speed * N / W1 - 1.0),
                                              std::fabs(xs[1].speed * N / W2 - 1.0));
                    if (e < 1e-3) ++right[k];
                    worst[k] = std::max(worst[k], e);
                }
            }
    std::printf("   %d models, critical speeds at least %.1f %% apart, one interval of speeds: both critical speeds in "
                "%d models (from standstill in %d, with a disk of speed ratio 20 in %d), largest relative difference "
                "%.1e, %.1e, %.1e\n", models, 100.0 * apart, right[0], right[1], right[2], worst[0], worst[1],
                worst[2]);
    check("each critical speed of a disk on an offset spring found once in one interval of speeds (2e-6)",
          right[0] == models && right[1] == models && right[2] == models && worst[0] <= 2e-6 && worst[1] <= 2e-6 &&
              worst[2] <= 2e-6);
}

// ------------------------------------------------------------------------------------------- (9) stability limits
// m z'' + c z' + (k - i q) z = 0 with the deflection z = y + i z: the forward mode is unstable for q > c sqrt(k/m), and
// its frequency at the limit is sqrt(k/m)
static void case_stability() {
    std::printf("stability limits of a mass with cross-coupled stiffness\n");
    const double m = 10.0, k = 4.0e6, wn = std::sqrt(k / m), c = 500.0, q0 = 2.5e5, W0 = 1000.0;
    // the coefficient of the law is that at the speed W0; it is proportional to the speed
    auto limits = [&](double damping, double cross, const std::string& law, double value, const std::string& law2,
                      double value2, const std::vector<double>& speeds, bool refine) {
        std::ostringstream t;
        t.precision(17);
        t << "@POINT_BODY_DEFINITION { @POINT_BODY_NAME {DISK} { @MASS {" << m << "} @TRANSVERSE_INERTIA {0.06} "
          << "@POLAR_INERTIA {0.1} @SPEED_RATIO {1} } }\n@LINK_DEFINITION {\n"
          << "    @LINK_NAME {BEARING} { @POINT_A {DISK} @STIFFNESS {" << k << "} @DAMPING {" << damping
          << "} @TILT_STIFFNESS {5e4} }\n    @LINK_NAME {SEAL} { @POINT_A {DISK} @STIFFNESS {0, " << cross << ", "
          << -cross << ", 0} @SPEED_POWER_LAW { @REFERENCE_SPEED {" << W0 << "} @EXPONENT {1} @" << law << " {"
          << value << "} @" << law2 << " {" << value2 << "} } }\n}\n";
        const lat::Model model = deck::build_lateral(deck::parse_text(t.str(), "stability"), {}).model;
        const lat::System s(model);
        lat::EigenOptions eo;
        eo.nmodes = 4;
        const lat::Campbell cb = lat::campbell(s, speeds, eo, std::numeric_limits<double>::infinity(), false);
        return lat::stability_limits(s, cb, eo, refine, 1e-7 * speeds.back());
    };
    const std::vector<double> list = {0.0, 500.0, 1000.0, 1500.0, 2000.0};
    const double up = c * wn / q0 * W0, down = q0 / (c * wn) * W0;  // cross stiffness or damping grows with the speed
    const auto a = limits(c, 0.0, "KYZ", q0, "KZY", -q0, list, true);
    const auto b = limits(c, 0.0, "KYZ", -q0, "KZY", q0, list, true);
    const auto d = limits(0.0, q0, "CYY", c, "CZZ", c, {200.0, 600.0, 1100.0, 2000.0}, true);
    const auto e = limits(0.0, 0.0, "KYZ", 0.0, "KZY", 0.0, list, true);
    const auto f = limits(c, 0.0, "KYZ", q0, "KZY", -q0, list, false);
    const double ea = a.size() == 1 ? std::max(std::fabs(a[0].speed / up - 1.0), std::fabs(a[0].w / wn - 1.0)) : 1e300;
    std::printf("   limit %.9g rad/s (closed solution %.9g)\n", a.empty() ? 0.0 : a[0].speed, up);
    // a growth rate of 1e-8 of the magnitude of the eigenvalue counts as none, which moves the limit by 2.5e-7
    check("the forward mode becomes unstable at the speed and the frequency of the closed solution (1e-6)",
          ea < 1e-6 && a[0].change == 1 && a[0].fwd_frac > 0.999);
    check("with the opposite cross coupling it is the backward mode",
          b.size() == 1 && std::fabs(b[0].speed / up - 1.0) < 1e-6 && b[0].fwd_frac < 0.001);
    check("a mode that is unstable at the first speed becomes stable again",
          d.size() == 2 && d[0].change == 0 && d[0].speed == 200.0 && d[1].change == -1 &&
              std::fabs(d[1].speed / down - 1.0) < 1e-6);
    check("without damping and cross coupling there is no limit", e.empty());
    // A thin disk (polar inertia 2 J) on a tilt spring kt with a cross-coupled tilt stiffness: its backward mode is
    // unstable at all speeds, and its frequency falls with the speed W as sqrt(W^2 + kt / J) - W, for small values of
    // the cross coupling. A list with an upper frequency has the mode from some speed on.
    {
        const auto log_of = [&](const std::string& options) {
            deck::RunOptions opt;
            opt.verbose = false;
            opt.outdir = g_out + "/entering_mode";
            deck::run_blocks(
                deck::parse_text("@POINT_BODY_DEFINITION { @POINT_BODY_NAME {DISK} { @MASS {1} @POLAR_INERTIA {0.02} "
                                 "@TRANSVERSE_INERTIA {0.01} @SPEED_RATIO {1} } }\n@LINK_DEFINITION { @LINK_NAME {S} { "
                                 "@POINT_A {DISK} @STIFFNESS {1e7} @DAMPING {200} @TILT_STIFFNESS {1e4, -100, 100, "
                                 "1e4} } }\n@ANALYSIS_DEFINITION { @ANALYSIS_NAME {C} { @ANALYSIS_TYPE {CAMPBELL} "
                                 "@SPEED_RANGE {0, 1000, 11} @ORDERS {1} " + options + " } }\n", "entering.rdk"),
                "entering.rdk", opt);
            return read_text(opt.outdir + "/log.txt", false);
        };
        const std::string all = log_of("@NUMBER_OF_MODES {4}"),
                          some = log_of("@NUMBER_OF_MODES {4} @MAXIMUM_FREQUENCY {800}");
        const Table t = read_csv(g_out + "/entering_mode/C_stability.csv");
        // below 800 rad/s from the speed (1e6 - 800^2) / (2 x 800) = 225 rad/s on: 300 rad/s is the first of the list
        const double w = std::sqrt(300.0 * 300.0 + 1e6) - 300.0;
        std::printf("   a mode that enters the list at %.4g rad/s with %.5g Hz (closed solution without the cross "
                    "coupling %.5g Hz)\n", t.rows.size() == 1 ? t.value(0, "speed") : 0.0,
                    t.rows.size() == 1 ? t.value(0, "frequency_hz") : 0.0, w / (2.0 * kPi));
        check("a mode that is unstable at the first speed at which the list has it",
              t.rows.size() == 1 && t.value(0, "change") == 2.0 && std::fabs(t.value(0, "speed") - 300.0) < 1e-9 &&
                  std::fabs(t.value(0, "frequency_hz") * 2.0 * kPi / w - 1.0) < 1e-3 &&
                  some.find("at the speed 300, the first one at which the list has this mode: a backward mode at ") !=
                      std::string::npos &&
                  all.find("at the first speed 0: a ") != std::string::npos);
        check("a list with all modes of the model has no warning on missing crossings",
              all.find("warning: C: from the speed") == std::string::npos);
    }
    // At the last speed of the list the mode has the eigenvalue i W with the exact damping ratio of a circular whirl. A
    // second system has 1/1000 of the damping and of the cross coupling: its instability is very weak, and the
    // frequency of its mode, 632 rad/s, is above the speeds of a list that ends at 500 rad/s.
    const cplx root = -0.5 * c / m + std::sqrt(cplx(0.25 * c * c / (m * m) - k / m, 2.0 * q0 / m));
    const double worst = -std::fabs(root.real()) / std::abs(root);
    const std::vector<double> slow = {0.0, 125.0, 250.0, 375.0, 500.0};
    const auto near0 = limits(1e-3 * c, 0.0, "KYZ", 4e-3 * q0, "KZY", -4e-3 * q0, slow, true);
    const auto fast = limits(1e-3 * c, 0.0, "KYZ", 4e-3 * q0, "KZY", -4e-3 * q0, list, true);
    std::printf("   lowest damping ratio %.6g (closed solution %.6g, difference %.2g), of the weak instability %.3g\n",
                a.empty() ? 0.0 : a[0].zeta, worst, a.empty() ? 1.0 : std::fabs(a[0].zeta / worst - 1.0),
                near0.empty() ? 0.0 : near0[0].zeta);
    check("the lowest damping ratio of the unstable mode is that of the closed solution (1e-6)",
          a.size() == 1 && std::fabs(a[0].zeta / worst - 1.0) < 1e-6 && !a[0].weak);
    check("a very weak instability of a mode above the speeds is marked, and below the speeds it is not",
          near0.size() == 1 && near0[0].weak && near0[0].zeta < 0.0 && fast.size() == 1 && !fast[0].weak);
    check("interpolated between two speeds of the list (2 %)",
          f.size() == 1 && std::fabs(f[0].speed / up - 1.0) < 2e-2);
    // A slender shaft with 4 bearings and 193 elements: the real parts of the computed eigenvalues are rounding errors.
    // With the cross coupling the growth rate of a mode is that of the exact eigenvalue.
    auto shaft = [&](double damping, double cross) {
        std::ostringstream t;
        t.precision(17);
        t << "@MATERIAL_DEFINITION { @MATERIAL_NAME {STEEL} { @YOUNG_MODULUS {2.07e11} @POISSON_RATIO {0.3} "
          << "@DENSITY {7850} } }\n@SHAFT_DEFINITION { @SHAFT_NAME {S} { @SPEED_RATIO {1} @ELEMENT_LENGTH {0.005} "
          << "@MATERIAL_NAME {STEEL} @SEGMENT { @X {0, 0.965} @OUTER_DIAMETER {0.03} @INNER_DIAMETER {0.024} } } }\n"
          << "@DISK_DEFINITION { @DISK_NAME {T1} { @LOCATION {S, 0.88} @MASS {4} @TRANSVERSE_INERTIA {0.018} "
          << "@POLAR_INERTIA {0.035} } @DISK_NAME {T2} { @LOCATION {S, 0.915} @MASS {4.5} @TRANSVERSE_INERTIA {0.03} "
          << "@POLAR_INERTIA {0.047} } }\n@LINK_DEFINITION {\n"
          << "    @LINK_NAME {B1} { @POINT_A {S, 0.035} @STIFFNESS {4e7} }\n"
          << "    @LINK_NAME {B2} { @POINT_A {S, 0.105} @STIFFNESS {4.4e6} }\n"
          << "    @LINK_NAME {B3} { @POINT_A {S, 0.855} @STIFFNESS {7.9e6, " << cross << ", " << -cross
          << ", 7.9e6} @DAMPING {" << damping << "} }\n"
          << "    @LINK_NAME {B4} { @POINT_A {S, 0.93} @STIFFNESS {1.4e7} }\n}\n";
        return deck::build_lateral(deck::parse_text(t.str(), "stability"), {}).model;
    };
    const auto t0 = std::chrono::steady_clock::now();
    std::vector<double> speeds;
    for (int i = 0; i <= 40; ++i) speeds.push_back(100.0 * i);
    lat::EigenOptions eo;
    eo.nmodes = 30;
    const lat::Model none = shaft(0.0, 0.0), coupled = shaft(300.0, 1e5);
    const lat::System s0(none), s1(coupled);
    const lat::Campbell c0 = lat::campbell(s0, speeds, eo, 2.0 * kPi * 1500.0, false);
    double computed = 0.0, rate = 0.0;
    for (const lat::ModeSet& md : c0.modes) {
        const std::vector<double> y = lat::growth_rates(s0, md);
        for (int j = 0; j < md.size(); ++j) {
            computed = std::max(computed, std::fabs(md.lam[j].real()) / std::abs(md.lam[j]));
            rate = std::max(rate, std::fabs(y[j]) / std::abs(md.lam[j]));
        }
    }
    const auto g = lat::stability_limits(s0, c0, eo, true, 1e-7 * speeds.back());
    double apart = 0.0;
    int modes = 0;
    for (double r : {500.0, 2500.0}) {
        const lat::ModeSet md = lat::eig(s1, r, eo);
        const std::vector<double> y = lat::growth_rates(s1, md);
        for (int j = 0; j < md.size(); ++j, ++modes)
            apart = std::max(apart, std::fabs(y[j] - md.lam[j].real()) / std::abs(md.lam[j]));
    }
    std::printf(
        "   shaft with 193 elements: largest real part of the computed eigenvalues without damping %.1e of their "
        "magnitude, growth rate %.1e; with damping and cross coupling %d growth rates within %.1e of the real "
        "parts; %.1f s\n",
        computed, rate, modes, apart, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
    check("a slender shaft with many elements and no damping has no growth rate (1e-12) and no limit",
          rate < 1e-12 && g.empty());
    check("with damping and cross coupling its growth rates are the real parts of the eigenvalues (1e-6)",
          modes > 20 && apart < 1e-6);
}

// ---------------------------------------------------------------------------------------------- (10) sharp peaks
// A mass m on a spring k with a damper c and the unbalance U: the amplitude U W^2 / |k - m W^2 + i c W| has its maximum
// U / (2 z sqrt(1 - z^2) m) at the speed sqrt(k / m / (1 - 2 z^2)), where z = c / (2 sqrt(k m)).
static void case_sharp_peaks() {
    std::printf("sharp peaks of the unbalance response\n");
    const double m = 10.0, k[2] = {4.0e6, 1.6e7}, z[2] = {1e-4, 0.05}, U = 1e-5;
    double top[2], at[2];
    const auto model = [&](double ratio) {  // the speed ratio of the second mass
        std::ostringstream t;
        t.precision(17);
        const char* const name[2] = {"A", "B"};
        for (int i = 0; i < 2; ++i) {
            const std::string n = name[i];
            const double r = i == 0 ? 1.0 : ratio;
            top[i] = U / (2.0 * z[i] * std::sqrt(1.0 - z[i] * z[i]) * m);
            at[i] = std::sqrt(k[i] / m / (1.0 - 2.0 * z[i] * z[i])) / r;
            t << "@POINT_BODY_DEFINITION { @POINT_BODY_NAME {" << n << "} { @MASS {" << m << "} @TRANSVERSE_INERTIA "
              << "{0.06} @POLAR_INERTIA {0.1} @SPEED_RATIO {" << r << "} } }\n@LINK_DEFINITION { @LINK_NAME {S" << n
              << "} { @POINT_A {" << n << "} @STIFFNESS {" << k[i] << "} @DAMPING {" << 2.0 * z[i] * std::sqrt(k[i] * m)
              << "} @TILT_STIFFNESS {5e4} } }\n@UNBALANCE_DEFINITION { @UNBALANCE_NAME {U" << n << "} { @LOCATION {"
              << n << "} @UNBALANCE {" << U << "} } }\n";
        }
        return t.str();
    };
    const auto run = [&](const std::string& deck, const std::string& folder) {
        deck::RunOptions opt;
        opt.verbose = false;
        opt.outdir = g_out + "/" + folder;
        deck::run_blocks(deck::parse_text(deck, "peaks.rdk"), "peaks.rdk", opt);
        return opt.outdir + "/";
    };
    const auto largest = [](const Table& t, const std::string& column, size_t& row) {
        double y = 0.0;
        for (size_t r = 0; r < t.rows.size(); ++r)
            if (t.value(r, column) > y) y = t.value(r, column), row = r;
        return y;
    };
    const std::string sweep = "@SPEED_RANGE {100, 1600, 751} @OUTPUTS {R:SA, R:SB}";
    const std::string dir = run(model(1.0) +
                                    "@ANALYSIS_DEFINITION {\n"
                                    "    @ANALYSIS_NAME {LIST} { @ANALYSIS_TYPE {UNBALANCE_RESPONSE} " +
                                    sweep +
                                    " }\n"
                                    "    @ANALYSIS_NAME {PEAKS} { @ANALYSIS_TYPE {UNBALANCE_RESPONSE} " +
                                    sweep +
                                    " @REFINE_PEAKS {YES} }\n"
                                    "    @ANALYSIS_NAME {CRIT} { @ANALYSIS_TYPE {CRITICAL_SPEEDS} " +
                                    sweep + " @REFINE_PEAKS {YES} } }\n",
                                "peaks");
    const Table list = read_csv(dir + "LIST.csv"), more = read_csv(dir + "PEAKS.csv"),
                crit = read_csv(dir + "CRIT_peaks.csv");
    size_t row = 0, same = 0;
    bool rising = true;
    for (size_t r = 0; r < more.rows.size(); ++r) {
        same += same < list.rows.size() && more.rows[r] == list.rows[same];
        rising = rising && (r == 0 || more.value(r, "speed") > more.value(r - 1, "speed"));
    }
    double height[2], place[2], refined[2] = {0.0, 0.0};
    for (int i = 0; i < 2; ++i) {
        const std::string label = i == 0 ? "R:SA" : "R:SB";
        height[i] = largest(more, label + ".major", row);
        place[i] = more.value(row, "speed");
        for (size_t r = 0; r < crit.rows.size(); ++r)
            if (crit.rows[r][size_t(crit.col("output"))] == label)
                refined[i] = std::max(refined[i], crit.value(r, "refined_amplitude"));
    }
    std::printf(
        "   list of %zu speeds: %.4g of the largest amplitude; with %zu further speeds within %.1e and %.1e of the "
        "closed solution, at speeds within %.1e and %.1e\n",
        list.rows.size(), largest(list, "R:SA.major", row) / top[0], more.rows.size() - list.rows.size(),
        std::fabs(height[0] / top[0] - 1.0), std::fabs(height[1] / top[1] - 1.0), std::fabs(place[0] / at[0] - 1.0),
        std::fabs(place[1] / at[1] - 1.0));
    check("the list alone does not show the peak, the further speeds do (1e-4, speed 1e-6)",
          largest(list, "R:SA.major", row) < 0.2 * top[0] && std::fabs(height[0] / top[0] - 1.0) < 1e-4 &&
              std::fabs(place[0] / at[0] - 1.0) < 1e-6);
    check("a wide peak has its largest amplitude too (1e-3)", std::fabs(height[1] / top[1] - 1.0) < 1e-3);
    check("the rows of the list are the same, digit for digit, and the speeds increase",
          same == list.rows.size() && more.rows.size() > list.rows.size() && rising);
    check("amplitude at the refined critical speed (1e-4)", std::fabs(refined[0] / top[0] - 1.0) < 1e-4);
    const std::string log = read_text(dir + "log.txt", false);
    const size_t warning = log.find("warning: LIST: the peak near 6040 rpm");
    check("a warning for the list alone", warning != std::string::npos &&
                                              log.find("much higher", warning) != std::string::npos &&
                                              log.find("warning: PEAKS") == std::string::npos);
    // a shaft with a small and with a large unbalance
    const auto deflected = [&](const std::string& U_shaft) {
        const std::string text =
            "@MATERIAL_DEFINITION { @MATERIAL_NAME {ST} { @YOUNG_MODULUS {2e11} @POISSON_RATIO {0.3} @DENSITY {7850} } "
            "}\n"
            "@SHAFT_DEFINITION { @SHAFT_NAME {R} { @SPEED_RATIO {1} @ELEMENT_LENGTH {0.05} @SEGMENT { @X {0, 1} "
            "@MATERIAL_NAME {ST} @OUTER_DIAMETER {0.05} } } }\n@LINK_DEFINITION { @LINK_NAME {B1} { @POINT_A {R, 0} "
            "@STIFFNESS {1e7} @DAMPING {500} } @LINK_NAME {B2} { @POINT_A {R, 1} @STIFFNESS {1e7} @DAMPING {500} } }\n"
            "@SENSOR_DEFINITION { @SENSOR_NAME {MID} { @SENSOR_TYPE {DISPLACEMENT} @LOCATION {R, 0.5} } }\n"
            "@UNBALANCE_DEFINITION { @UNBALANCE_NAME {U} { @LOCATION {R, 0.5} @UNBALANCE {" +
            U_shaft +
            "} } }\n"
            "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {U} { @ANALYSIS_TYPE {UNBALANCE_RESPONSE} "
            "@SPEED_RANGE {10, 1000, 200} @REFINE_PEAKS {YES} } }\n";
        return read_text(run(text, "peaks_shaft") + "log.txt", false)
                   .find("warning: U: the amplitude of S:MID reaches ") != std::string::npos;
    };
    check("a warning for an amplitude above 1 % of the length of the shaft", deflected("0.1") && !deflected("1e-7"));
    // two shafts joined at the same position and at different ones
    const auto joined = [&](const std::string& x) {
        const std::string shaft =
            " @ELEMENT_LENGTH {0.1} @SEGMENT { @X {0, 1} @MATERIAL_NAME {ST} @OUTER_DIAMETER {0.05} } }";
        const std::string text =
            "@MATERIAL_DEFINITION { @MATERIAL_NAME {ST} { @YOUNG_MODULUS {2e11} @POISSON_RATIO {0.3} @DENSITY {7850} } "
            "}\n@SHAFT_DEFINITION { @SHAFT_NAME {R} { @SPEED_RATIO {1}" + shaft +
            " @SHAFT_NAME {C} { @SPEED_RATIO {0}" + shaft + " }\n@LINK_DEFINITION {\n"
            "@LINK_NAME {B1} { @POINT_A {R, 0.1} @POINT_B {C, " + x + "} @STIFFNESS {1e7} }\n"
            "@LINK_NAME {B2} { @POINT_A {R, 0.9} @POINT_B {C, 0.9} @STIFFNESS {1e7} }\n"
            "@LINK_NAME {M1} { @POINT_A {C, 0} @STIFFNESS {1e7} }\n"
            "@LINK_NAME {M2} { @POINT_A {C, 1} @STIFFNESS {1e7} } }\n"
            "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {C} { @ANALYSIS_TYPE {CAMPBELL} @SPEED_RANGE {0, 100, 2} } }\n";
        const std::string log = read_text(run(text, "link_positions") + "log.txt", false);
        return log.find("warning: the link B1 joins x = 0.1 m of R with x = " + x + " m of C; ") != std::string::npos &&
               log.find("the link B2") == std::string::npos;
    };
    check("a warning for a link between different positions", joined("0.2") && !joined("0.1") && !joined("0.1005"));
    // a centering spring as a link of its own beside the link of the squeeze film, which has the stiffness as well
    const auto doubled = [&](const std::string& cage, const std::string& film, const std::string& stiffness) {
        const std::string text =
            "@MATERIAL_DEFINITION { @MATERIAL_NAME {ST} { @YOUNG_MODULUS {2e11} @POISSON_RATIO {0.3} @DENSITY {7850} } "
            "}\n@SHAFT_DEFINITION { @SHAFT_NAME {R} { @SPEED_RATIO {1} @ELEMENT_LENGTH {0.1} @SEGMENT { @X {0, 1} "
            "@MATERIAL_NAME {ST} @OUTER_DIAMETER {0.05} } } }\n@LINK_DEFINITION {\n" + cage +
            "@LINK_NAME {FILM} { @POINT_A {R, 0.1} @STIFFNESS {" + stiffness + "} " + film + " }\n"
            "@LINK_NAME {B2} { @POINT_A {R, 0.9} @STIFFNESS {1e7} } }\n"
            "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {C} { @ANALYSIS_TYPE {CAMPBELL} @SPEED_RANGE {0, 100, 2} } }\n";
        return read_text(run(text, "link_twice") + "log.txt", false)
                   .find("warning: the link CAGE and the link FILM with a nonlinear law join the same points with the "
                         "same stiffness") != std::string::npos;
    };
    const std::string cage = "@LINK_NAME {CAGE} { @POINT_A {R, 0.1} @STIFFNESS {1e7} }\n",
                      film = "@NONLINEAR_LAW { @LAW_TYPE {SQUEEZE_FILM} @CLEARANCE {1e-4} @RADIUS {0.03} "
                             "@LENGTH {0.012} @VISCOSITY {0.02} }";
    check("a warning for a centering spring that stands in two links",
          doubled(cage, film, "1e7") && !doubled(cage, film, "2e7") && !doubled(cage, "", "1e7") &&
              !doubled("", film, "1e7"));
    // an order that is the speed ratio of its shaft
    const auto ordered = [&](const std::string& orders) {
        const std::string log = read_text(run(model(1.6) + "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {C} { @ANALYSIS_TYPE "
            "{CAMPBELL} @SPEED_RANGE {0, 100, 2} @SHAFT_ORDERS {A, 1} @SHAFT_ORDERS {B, " + orders + "} } }\n",
            "shaft_order") + "log.txt", false);
        return log.find("warning: C: the order 1.6 of B in @SHAFT_ORDERS is its speed ratio; ") != std::string::npos;
    };
    check("a warning for an order that is the speed ratio of its shaft",
          ordered("1.6") && !ordered("1") && !ordered("2") && !ordered("1, 1.6"));
    // two speeds of rotation: the files of both components have the same speeds
    const std::string two = run(model(1.5) + "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {ALL} { "
        "@ANALYSIS_TYPE {UNBALANCE_RESPONSE} " + sweep + " @REFINE_PEAKS {YES} } }\n", "peaks_two");
    const Table ta = read_csv(two + "ALL_1x_A.csv"), tb = read_csv(two + "ALL_1x_B.csv"),
                tt = read_csv(two + "ALL_total.csv");
    bool speeds = ta.rows.size() == tb.rows.size() && ta.rows.size() == tt.rows.size();
    for (size_t r = 0; r < ta.rows.size() && speeds; ++r)
        speeds = ta.rows[r][0] == tb.rows[r][0] && ta.rows[r][0] == tt.rows[r][0];
    check("components of two speeds of rotation: the same speeds in all files, the largest amplitudes (1e-4 and 1e-3)",
          speeds && std::fabs(largest(ta, "R:SA.major", row) / top[0] - 1.0) < 1e-4 &&
              std::fabs(largest(tb, "R:SB.major", row) / top[1] - 1.0) < 1e-3 &&
              std::fabs(tb.value(row, "speed") / at[1] - 1.0) < 1e-2);
    check("a list of speeds that does not increase is refused",
          error_text([&] {
              deck::build_lateral(deck::parse_text(model(1.0) + "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {X} { "
                                                                "@ANALYSIS_TYPE {UNBALANCE_RESPONSE} "
                                                                "@SPEEDS {100, 300, 200} @REFINE_PEAKS {YES} } }",
                                                   "x.rdk"));
          }).find("increasing speeds") != std::string::npos);
}

// The same mass on a spring with different stiffnesses in the two planes: two resonances between the neighbors of one
// local maximum of the list, a resonance in its first and in its last interval, steps that are not equal, and a peak
// that is no local maximum of the list because a second mass vibrates more.
static void case_hidden_peaks() {
    std::printf("peaks between the speeds of the list\n");
    struct Mode {
        double at, top;
    };
    const auto mode = [](double w, double z, double U) {  // of a mass of 1 kg
        return Mode{w / std::sqrt(1.0 - 2.0 * z * z), U / (2.0 * z * std::sqrt(1.0 - z * z))};
    };
    const auto rotor = [](const std::string& name, double wy, double wz, double zy, double zz, double U) {
        std::ostringstream t;
        t.precision(17);
        t << "@POINT_BODY_DEFINITION { @POINT_BODY_NAME {" << name << "} { @MASS {1} @TRANSVERSE_INERTIA {0.02} "
          << "@POLAR_INERTIA {0.01} @SPEED_RATIO {1} } }\n@LINK_DEFINITION { @LINK_NAME {K" << name << "} { @POINT_A {"
          << name << "} @STIFFNESS {" << wy * wy << ", " << wz * wz << "} @DAMPING {" << 2.0 * zy * wy << ", "
          << 2.0 * zz * wz << "} @TILT_STIFFNESS {4500} @TILT_DAMPING {0.4} } }\n@UNBALANCE_DEFINITION { "
          << "@UNBALANCE_NAME {U" << name << "} { @LOCATION {" << name << "} @UNBALANCE {" << U << "} } }\n"
          << "@SENSOR_DEFINITION { @SENSOR_NAME {" << name << "} { @SENSOR_TYPE {DISPLACEMENT} @LOCATION {" << name
          << "} } }\n";
        return t.str();
    };
    struct Found {
        std::vector<Mode> peaks, critical;  // local maxima of the refined response, refined peaks of CRITICAL_SPEEDS
        std::vector<double> speeds;         // the critical speeds of the refined analysis
        std::string log;
    };
    const auto run = [&](const std::string& model, const std::string& speeds, const std::string& output,
                         const std::string& cases = "") {
        const std::string o = " @OUTPUTS {S:" + output + "} " + speeds;
        deck::RunOptions opt;
        opt.verbose = false;
        opt.outdir = g_out + "/hidden_peaks";
        deck::run_blocks(
            deck::parse_text(model + "@ANALYSIS_DEFINITION {\n@ANALYSIS_NAME {U} { @ANALYSIS_TYPE "
                                     "{UNBALANCE_RESPONSE}" + o +
                                 " @REFINE_PEAKS {YES} }\n@ANALYSIS_NAME {L} { @ANALYSIS_TYPE {UNBALANCE_RESPONSE}" +
                                 o +
                                 " }\n@ANALYSIS_NAME {C} { @ANALYSIS_TYPE {CRITICAL_SPEEDS}" + o + cases +
                                 " @REFINE_PEAKS {YES} }\n@ANALYSIS_NAME {D} { @ANALYSIS_TYPE {CRITICAL_SPEEDS}" + o +
                                 cases + " } }\n", "hidden.rdk"),
            "hidden.rdk", opt);
        Found f;
        const Table u = read_csv(opt.outdir + "/U.csv"), c = read_csv(opt.outdir + "/C_peaks.csv");
        const std::string col = "S:" + output + ".major";
        for (size_t r = 1; r + 1 < u.rows.size(); ++r)
            if (u.value(r, col) > u.value(r - 1, col) && u.value(r, col) > u.value(r + 1, col))
                f.peaks.push_back({u.value(r, "speed"), u.value(r, col)});
        for (size_t r = 0; r < c.rows.size(); ++r)
            f.critical.push_back({c.value(r, "refined_speed"), c.value(r, "refined_amplitude")});
        std::sort(f.critical.begin(), f.critical.end(), [](const Mode& a, const Mode& b) { return a.at < b.at; });
        const Table k = read_csv(opt.outdir + "/C_critical_speeds.csv");
        for (size_t r = 0; r < k.rows.size(); ++r) f.speeds.push_back(k.value(r, "critical_speed"));
        f.log = read_text(opt.outdir + "/log.txt", false);
        return f;
    };
    const auto off = [](const std::vector<Mode>& found, const std::vector<Mode>& exact) {
        if (found.size() != exact.size()) return 1.0;
        double e = 0.0;
        for (size_t i = 0; i < found.size(); ++i)
            e = std::max(e, std::max(std::fabs(found[i].at / exact[i].at - 1.0),
                                     std::fabs(found[i].top / exact[i].top - 1.0)));
        return e;
    };
    // two planes: the maxima of the semi-major axis of the closed solutions of both, near the resonance of each
    const auto top_near = [&](double w1, double z1, double w2, double z2, double at) {
        const auto major = [&](double w) {
            const cplx i(0.0, 1.0), Y = 1e-5 * w * w / (w1 * w1 - w * w + 2.0 * i * z1 * w1 * w),
                       Z = -i * 1e-5 * w * w / (w2 * w2 - w * w + 2.0 * i * z2 * w2 * w);
            return lat::component_abs(Y, Z, lat::COMP_MAJOR);
        };
        const double x = lat::brent_minimum([&](double w) { return -major(w); }, at - 0.1, at + 0.1, 1e-10);
        return Mode{x, major(x)};
    };
    double worst = 0.0;
    int lists = 0;
    for (const double wz : {100.7, 101.3, 102.0, 102.956, 103.6})
        for (const double start : {50.0, 50.4, 51.0, 51.6}) {
            const std::vector<Mode> exact = {top_near(100.0, 0.001, wz, 0.0015, 100.0),
                                             top_near(100.0, 0.001, wz, 0.0015, wz)};
            const Found f = run(rotor("P", 100.0, wz, 0.001, 0.0015, 1e-5),
                                "@SPEED_RANGE {" + std::to_string(start) + ", " + std::to_string(start + 100.0) +
                                ", 51}", "P");
            const double e = std::max(off(f.peaks, exact), off(f.critical, exact));
            if (e > 1e-6)
                std::printf("   resonances at 100 and %.3f rad/s, first speed %.1f rad/s: %zu and %zu peaks, %.1e\n",
                            wz, start,
                            f.peaks.size(), f.critical.size(), e);
            worst = std::max(worst, e);
            ++lists;
        }
    std::printf("   %d lists with steps of 2 rad/s, resonances 0.7 to 3.6 rad/s apart: both within %.1e\n",
                lists, worst);
    check("two resonances beside one local maximum of the list: both peaks, in the response and as critical speeds",
          worst < 1e-6);
    // the first and the last interval, and a list with unequal steps
    const std::vector<Mode> one = {mode(100.0, 0.0005, 1e-5)};
    worst = 0.0;
    std::string log;
    for (const char* speeds : {"@SPEED_RANGE {0.3, 100.3, 51}", "@SPEED_RANGE {0.05, 100.05, 51}", "@SPEED_RANGE "
                                                                                                   "{99.7, 199.7, 51}",
                               "@SPEED_RANGE {99.95, 199.95, 51}",
                               "@SPEEDS {10, 50, 51, 52, 53, 54, 55, 75, 92, 110, 130, 150}"}) {
        const Found f = run(rotor("P", 100.0, 100.0, 0.0005, 0.0005, 1e-5), speeds, "P");
        double e = std::max(off(f.peaks, one), off(f.critical, one));
        e = std::max(e, f.speeds.size() == 1 ? std::fabs(f.speeds[0] / one[0].at - 1.0) : 1.0);
        if (e > 1e-4) std::printf("   %s: %.1e\n", speeds, e);
        worst = std::max(worst, e);
        const bool known = f.log.find("warning: L: the peak near 955 rpm") != std::string::npos ||
                           f.log.find("warning: L: the peak near 1050 rpm") != std::string::npos;
        if (!known) worst = 1.0;
    }
    std::printf("   resonance in the first or last interval, and between unequal steps: within %.1e\n", worst);
    check("a resonance in the first or last interval of the list and in a list with unequal steps (1e-6)",
          worst < 1e-6);
    // a mass with a broad peak at 130 rad/s and one with a sharp peak at 100 rad/s, joined by a weak spring: at the
    // speeds of the list the first one does not show the second
    const std::string joined = rotor("P", 130.0, 130.0, 0.05, 0.05, 1e-5) + rotor("Q", 100.0, 100.0, 1e-5, 1e-5, 1e-5) +
                               "@LINK_DEFINITION { @LINK_NAME {W} { @POINT_A {P} @POINT_B {Q} @STIFFNESS {4} } }\n";
    const Found f = run(joined, "@SPEED_RANGE {51, 201, 76}", "P", " @CASE {ALL, UP, UQ}");
    const Table l = read_csv(g_out + "/hidden_peaks/L.csv");
    bool shown = false;
    for (size_t r = 1; r + 1 < l.rows.size(); ++r)
        shown = shown || (l.value(r, "speed") < 110.0 && l.value(r, "S:P.major") > l.value(r - 1, "S:P.major") &&
                          l.value(r, "S:P.major") > l.value(r + 1, "S:P.major"));
    const Found fine = run(joined, "@SPEED_RANGE {99.98, 100.06, 8001}", "P", " @CASE {ALL, UP, UQ}");
    const double height = fine.peaks.empty() ? 0.0 : fine.peaks[0].top;
    std::printf("   peak of %.3e m at %.6f rad/s, %.2f of the broad one\n", height,
                fine.peaks.empty() ? 0.0 : fine.peaks[0].at,
                f.peaks.size() == 2 ? height / f.peaks[1].top : 0.0);
    check("a peak that is no local maximum of the list: found, and named in a warning without @REFINE_PEAKS",
          !shown && f.peaks.size() == 2 && std::fabs(f.peaks[0].top / height - 1.0) < 1e-4 && f.critical.size() == 2 &&
              f.log.find("warning: L: the peak near 955 rpm is narrow") != std::string::npos &&
              f.log.find("warning: D: the response has narrow peaks between two speeds of the list, which does not "
                         "show them; they are not among the critical speeds (use @REFINE_PEAKS {YES}): 955 rpm "
                         "(S:P)") != std::string::npos);
    // a small peak at 114 rad/s of the second mass, whose own peak is at 300 rad/s: with rounded critical speeds, 120
    // and 320 rad/s, it still belongs to the first one
    const std::string pair = rotor("P", 114.0, 114.0, 0.03, 0.03, 1e-5) + rotor("Q", 300.0, 300.0, 0.01, 0.01, 1e-5) +
                             "@LINK_DEFINITION { @LINK_NAME {W} { @POINT_A {P} @POINT_B {Q} @STIFFNESS {2e3} } }\n"
                             "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {C} { @ANALYSIS_TYPE {CRITICAL_SPEEDS} "
                             "@SPEED_RANGE {20, 500, 481} @PROMINENCE {0.1} @ROUND_TO {40} } }\n";
    deck::RunOptions opt;
    opt.verbose = false;
    opt.outdir = g_out + "/rounded_peaks";
    deck::run_blocks(deck::parse_text(pair, "rounded.rdk"), "rounded.rdk", opt);
    const std::string rounded = read_text(opt.outdir + "/log.txt", false);
    check("a small peak within the rounding of a critical speed has no warning",
          rounded.find("critical speeds: 120 320\n") != std::string::npos &&
              rounded.find("warning") == std::string::npos);

    // a mass without damping (100 rad/s) beside one with damping (140 rad/s): the resonance without damping stops no
    // analysis, the response at the speeds of the list is that of the closed solution, no speeds are added at the
    // resonance, and the messages name it; the peak of the other mass is found as before
    const std::string bare = rotor("P", 100.0, 100.0, 0.0, 0.0, 1e-5) + rotor("Q", 140.0, 140.0, 0.001, 0.001, 1e-5);
    const char* names = "warning: U: the model has no damping for the resonance at 955 rpm";
    worst = 0.0;
    size_t compared = 0;
    bool named = true, kept = true;
    for (const char* speeds : {"@SPEED_RANGE {10.3, 200, 40}", "@SPEED_RANGE {51, 201, 76}",
                               "@SPEED_RANGE {99, 199, 26}", "@SPEEDS {10, 60, 99.9, 100.3, 120, 150, 180}"}) {
        const Found p = run(bare, speeds, "P");
        const Table u = read_csv(g_out + "/hidden_peaks/U.csv"), v = read_csv(g_out + "/hidden_peaks/L.csv");
        for (const Table* t : {&u, &v})
            for (size_t r = 0; r < t->rows.size(); ++r, ++compared) {
                const double w = t->value(r, "speed"), exact = 1e-5 * w * w / std::fabs(1e4 - w * w);
                worst = std::max(worst, std::fabs(t->value(r, "S:P.major") / exact - 1.0));
                kept = kept && (t == &v || std::fabs(w - 100.0) > 1e-3);
            }
        named = named && p.log.find(names) != std::string::npos &&
                p.log.find("warning: L: the model has no damping for the resonance at 955 rpm") != std::string::npos &&
                p.log.find("note: C: the model has no damping for the resonance at 955 rpm") != std::string::npos &&
                p.log.find("rpm, 955 rpm") == std::string::npos &&
                std::any_of(p.critical.begin(), p.critical.end(),
                            [](const Mode& m) { return std::fabs(m.at / 100.0 - 1.0) < 1e-6; });
        const Found q = run(bare, speeds, "Q");
        const Mode exact = mode(140.0, 0.001, 1e-5);
        kept = kept && std::any_of(q.peaks.begin(), q.peaks.end(), [&](const Mode& m) {
            return std::fabs(m.at / exact.at - 1.0) < 1e-6 && std::fabs(m.top / exact.top - 1.0) < 1e-6;
        });
    }
    std::printf("   resonance without damping: %zu values of the response within %.1e\n", compared, worst);
    check("a resonance without damping: the response of the list as the closed solution, a warning, no added speeds",
          compared > 200 && worst < 1e-9 && named && kept);
    std::string refused;
    try {
        run(bare, "@SPEED_RANGE {50, 150, 51}", "P");
    } catch (const std::exception& e) {
        refused = e.what();
    }
    check("a speed of the list at a resonance without damping is refused with the reason",
          refused.find("the response has no limit at the frequency 100 rad/s and the speed 100 rad/s, the resonance of "
                       "a mode without damping") != std::string::npos);
    // the tilt of this body has no damping and its resonance at 1000 rad/s, but the unbalance does not excite it
    const std::string tilt =
        "@POINT_BODY_DEFINITION { @POINT_BODY_NAME {P} { @MASS {1} @TRANSVERSE_INERTIA {0.02} @POLAR_INERTIA {0.01} "
        "@SPEED_RATIO {1} } }\n@LINK_DEFINITION { @LINK_NAME {K} { @POINT_A {P} @STIFFNESS {1e4} @DAMPING {10} "
        "@TILT_STIFFNESS {1e4} } }\n@UNBALANCE_DEFINITION { @UNBALANCE_NAME {U} { @LOCATION {P} @UNBALANCE {1e-5} } }\n"
        "@SENSOR_DEFINITION { @SENSOR_NAME {P} { @SENSOR_TYPE {DISPLACEMENT} @LOCATION {P} } }\n";
    run(tilt, "@SPEED_RANGE {900, 1100, 5}", "P");
    const Table t = read_csv(g_out + "/hidden_peaks/L.csv");
    worst = 0.0;
    for (size_t r = 0; r < t.rows.size(); ++r) {
        const double w = t.value(r, "speed"), exact = 1e-5 * w * w / std::abs(cplx(1e4 - w * w, 10.0 * w));
        worst = std::max(worst, std::fabs(t.value(r, "S:P.major") / exact - 1.0));
    }
    std::printf("   list with the resonance of a tilt that the unbalance does not excite: %zu speeds within %.1e\n",
                t.rows.size(), worst);
    check("a resonance without damping that the forces do not excite: the response as the closed solution (1e-8)",
          t.rows.size() == 5 && worst < 1e-8);
}

int main(int argc, char** argv) {
    rd::start_process();
    if (argc > 1) g_tests = argv[1];
    if (argc > 2) g_out = argv[2];
    const auto t0 = std::chrono::steady_clock::now();
    std::printf("t_lat: tests in %s, result files in %s\n", g_tests.c_str(), g_out.c_str());
    try {
        RefFile ref(g_tests + "/ref_lateral.txt");
        case_routines(ref);
        case_feature(ref);
        case_dampers(ref);
        case_rotor_whirl();
        case_free();
        case_errors();
        case_options();
        case_spin_laws();
        case_near_branches();
        case_stability();
        case_sharp_peaks();
        case_hidden_peaks();
    } catch (const std::exception& e) {
        std::printf("exception: %s\n", e.what());
        all_ok = false;
    }
    std::printf("%.1f s\n%s\n", std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(),
                all_ok ? "ALL CHECKS PASSED" : "SOME CHECKS FAILED");
    return all_ok ? 0 : 1;
}
