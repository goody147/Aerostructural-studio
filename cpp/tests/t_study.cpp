// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026 RotorDyn Studio contributors
//
// t_study.cpp - film regions of a thermal deck and the study of the thermal bow over the flow forms and the ranges of
// the uncertain inputs (src/deck/study, src/core/sample.hpp, src/geom/features.hpp, classes of thermal materials).
//
//   (1) the recommended values of the film inputs, the ranges of the inputs of a region and the flow forms of a deck;
//   (2) the random generator, the Latin hypercube and the rank statistics against a separate implementation
//       (tests/ref_study.txt);
//   (3) the detection of short thick features against the same file, and the class of a material;
//   (4) the films of the regions against the same films given in a deck, for both flow forms and for one point away
//       from the values;
//   (5) the runs of a study: their number and order, the rule of the corners, the band, the runs of the smallest and
//       of the largest bow, the response of the bowed rotor, and the same numbers with one and with four threads;
//   (6) the samples: one sample per interval in every column, the same sample for the same seed, the statistics of
//       the study against those of its sample;
//   (7) the thermal model taken from the shaft (sections, materials, core radius) against the same model given in
//       full;
//   (8) the result files of the deck driver hold the numbers of the functions;
//   (9) errors of decks with regions.
//
// Each comparison prints the difference it measured. The tolerances are 10 to 50 times the differences measured when
// the test was written.
//
//   t_study [folder of the tests] [folder for result files]
//   (defaults tests and build/t_study; run from the folder cpp)
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include "core/process.hpp"
#include "core/sample.hpp"
#include "deck/lateral.hpp"
#include "geom/features.hpp"

using namespace rd;
typedef std::vector<double> Vd;

static bool all_ok = true;
static std::string g_tests = "tests", g_out = "build/t_study";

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

// ------------------------------------------------------------------------------------------------- files
// reference file: lines "name count values"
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
    std::ostringstream os;
    os << f.rdbuf();
    return os.str();
}

// largest difference divided by the largest reference value (1e300 for a different count)
static double diff(const Vd& a, const Vd& ref, double floor_ = 1e-300) {
    if (a.size() != ref.size()) return 1e300;
    double d = 0.0, s = floor_;
    for (size_t i = 0; i < a.size(); ++i) {
        d = std::max(d, std::fabs(a[i] - ref[i]));
        s = std::max(s, std::fabs(ref[i]));
        if (std::isnan(a[i]) != std::isnan(ref[i])) return 1e300;
    }
    return d / s;
}
static Vd flat(const Eigen::MatrixXd& m) {
    Vd v;
    for (int i = 0; i < m.rows(); ++i)
        for (int j = 0; j < m.cols(); ++j) v.push_back(m(i, j));
    return v;
}
static Vd flat(const Eigen::VectorXd& m) { return Vd(m.data(), m.data() + m.size()); }
// differences of two runs: bow, curvature, top-to-bottom difference, mean and node temperatures
static double run_diff(const deck::ThermalRun& a, const deck::ThermalRun& b) {
    double d = diff(a.peak, b.peak);
    d = std::max(d, diff(flat(a.kap), flat(b.kap)));
    d = std::max(d, diff(flat(a.dT), flat(b.dT)));
    d = std::max(d, diff(a.T_mean, b.T_mean));
    d = std::max(d, diff(flat(a.node_T), flat(b.node_T)));
    return d;
}

using deck::FORM_CELLULAR;
using deck::FORM_GAS_NODE;
using deck::FORM_STAGNANT_CAP;
using deck::FORM_STILL_AIR;

// ------------------------------------------------------------------------------------------------- (1) ranges
// expected low end, value and high end of the inputs of the regions of thermal_regions.rdk, written from the rules
struct Expected {
    const char* region;
    int input;
    double low, value, high;
};
static std::vector<Expected> expected_ranges(int form) {
    using namespace deck;
    const bool cap = form == FORM_STAGNANT_CAP;
    const double sm = (0.09 / 0.05 - 1.4) / 1.2, sh = (0.10 / 0.06 - 1.4) / 1.2;  // MID and HOT between 1.4 and 2.6
    std::vector<Expected> e = {
        {"FRONT", IN_FIRST_HARMONIC, -0.30, -0.37, -0.40},
        {"FRONT", IN_EMISSIVITY, 0.65, 0.8, 0.95},
        {"FRONT", IN_SCALE, 0.75, 1.0, 1.30},
        {"MID", IN_FIRST_HARMONIC, cap ? -0.55 : -0.15 + sm * (-0.34 + 0.15), cap ? -0.60 : -0.20 + sm * (-0.45 + 0.20),
         cap ? -0.70 : -0.28 + sm * (-0.60 + 0.28)},
        {"MID", IN_DEPOSIT_HARMONIC, 0.85, 1.0, 1.05 + sm * 0.25},
        {"MID", IN_AMBIENT_FIRST_HARMONIC, -0.30, -0.37, -0.40},
        {"MID", IN_EMISSIVITY, 0.65, 0.8, 0.95},
        {"MID", IN_SCALE, 0.75, 1.0, 1.30},
        {"MID", IN_AMBIENT_COEFFICIENT, 5.0, 10.0, 15.0},
        {"MID", IN_CASING_RATIO, 0.6, 0.8, 1.0},
        {"HOT", IN_FIRST_HARMONIC, cap ? -0.55 : -0.15 + sh * (-0.34 + 0.15), cap ? -0.60 : -0.20 + sh * (-0.45 + 0.20),
         cap ? -0.70 : -0.28 + sh * (-0.60 + 0.28)},
        {"HOT", IN_DEPOSIT_HARMONIC, 0.85, 1.0, 1.05 + sh * 0.25},
        {"HOT", IN_AMBIENT_FIRST_HARMONIC, -0.30, -0.37, -0.40},
        {"HOT", IN_EMISSIVITY, 0.35, 0.5, 0.65},
        {"HOT", IN_SCALE, 0.75, 1.0, 1.30},
        {"HOT", IN_AMBIENT_COEFFICIENT, 5.0, 10.0, 15.0},
        {"HOT", IN_DRAFT, 0.2, 0.6, 1.0},
        {"HOT", IN_DRAFT_GAIN, 1.0, 1.5, 2.0},
    };
    return e;
}
static double at(const Expected& e, double u) {
    return u >= 0.0 ? e.value + (e.high - e.value) * u : e.value + (e.value - e.low) * u;
}
static const Expected& expected(const std::vector<Expected>& e, const std::string& region, int input) {
    for (const Expected& x : e)
        if (region == x.region && x.input == input) return x;
    throw std::runtime_error("no expected range");
}

static void case_ranges(const deck::LatDeck& d) {
    std::printf("recommended values, ranges of the inputs, flow forms\n");
    using namespace deck;
    typedef thermal::cor::Recommended Rec;
    auto three = [](const Rec& r, double v, double lo, double hi) {
        return std::max({std::fabs(r.value - v), std::fabs(r.low - lo), std::fabs(r.high - hi)});
    };
    // values of the study of the public T700 example (casing 0.2 m around a rotor of 0.105 m)
    within("h1 / h0 in an annulus of Do / Di = 1.905 against the stored values of the T700 study",
           three(thermal::cor::recommended_first_harmonic_annulus(0.2 / 0.105, false), -0.3051587301587302,
                 -0.22992063492063497, -0.41460317460317464),
           1e-15);
    double dd = three(thermal::cor::recommended_first_harmonic_annulus(1.2, false), -0.20, -0.15, -0.28);
    dd = std::max(dd, three(thermal::cor::recommended_first_harmonic_annulus(1.4, false), -0.20, -0.15, -0.28));
    dd = std::max(dd, three(thermal::cor::recommended_first_harmonic_annulus(2.6, false), -0.45, -0.34, -0.60));
    dd = std::max(dd, three(thermal::cor::recommended_first_harmonic_annulus(3.5, false), -0.45, -0.34, -0.60));
    dd = std::max(dd, three(thermal::cor::recommended_first_harmonic_annulus(2.0, false), -0.325, -0.245, -0.44));
    dd = std::max(dd, three(thermal::cor::recommended_first_harmonic_annulus(1.2, true), -0.60, -0.55, -0.70));
    dd = std::max(dd, three(thermal::cor::recommended_first_harmonic_annulus(3.0, true), -0.60, -0.55, -0.70));
    dd = std::max(dd, three(thermal::cor::recommended_first_harmonic_cylinder(), -0.37, -0.30, -0.40));
    dd = std::max(dd, three(thermal::cor::recommended_deposit_harmonic(1.25), 1.0, 0.85, 1.05));
    dd = std::max(dd, three(thermal::cor::recommended_deposit_harmonic(2.0), 1.0, 0.85, 1.175));
    dd = std::max(dd, three(thermal::cor::recommended_deposit_harmonic(3.0), 1.0, 0.85, 1.30));
    within("recommended values at the ends and inside the range of Do / Di, the upper estimate, the cylinder", dd,
           1e-15);

    const ThermalDeck& t = d.thermal;
    bool counts = t.regions.size() == 3 && t.cavities.size() == 1 && t.films.empty();
    check("three regions and one cavity read; the deck has no film of its own", counts);
    if (!counts) return;
    within("rotor diameters of the regions from the sections: 0.040, 0.050 and 0.060",
           std::max({std::fabs(t.regions[0].Di - 0.040), std::fabs(t.regions[1].Di - 0.050),
                     std::fabs(t.regions[2].Di - 0.060)}),
           1e-15);
    check("the span of the first region is limited to the rotor",
          t.regions[0].on.x0 == 0.0 && t.regions[0].on.x1 == 0.10);
    within("mean start temperatures of the spans against the table: 191.67, 325 and 460",
           std::max({std::fabs(t.regions[0].T_mean0 - (150.0 + 100.0 * 0.05 / 0.12)),
                     std::fabs(t.regions[1].T_mean0 - 325.0), std::fabs(t.regions[2].T_mean0 - 460.0)}),
           5e-13);
    check("rotor emissivities from the thermal materials of the spans: 0.8 (steel class) and 0.5 (nickel class)",
          t.regions[0].eps_rotor == 0.8 && t.regions[1].eps_rotor == 0.8 && t.regions[2].eps_rotor == 0.5);
    double dr = 0.0;
    int n_on = 0;
    for (int form : {int(FORM_CELLULAR), int(FORM_STAGNANT_CAP)}) {
        const std::vector<Expected> e = expected_ranges(form);
        for (const ThermalRegion& r : t.regions) {
            const StudyRanges b = region_ranges(r, form);
            for (int k = 0; k < N_STUDY_INPUTS; ++k) {
                if (!b[k].on) continue;
                ++n_on;
                const Expected& x = expected(e, r.name, k);
                dr = std::max({dr, std::fabs(b[k].low - x.low), std::fabs(b[k].value - x.value),
                               std::fabs(b[k].high - x.high)});
            }
        }
    }
    check("inputs that apply: 3 for still air, 7 for the sealed annulus, 8 for the open gas path with a given casing "
          "temperature", n_on == 2 * 18);
    within("low end, value and high end of every input of every region for both flow forms", dr, 1e-14);
    const StudyRange c = cavity_range(t.cavities[0]);
    within("range of the cavity emissivity: 0.45, 0.6, 0.75",
           std::max({std::fabs(c.low - 0.45), std::fabs(c.value - 0.6), std::fabs(c.high - 0.75)}), 1e-15);
    StudyRange q;
    q.on = true, q.low = 2.0, q.value = 3.0, q.high = 7.0;
    check("position inside a range: -1, 0 and 1 give the low end, the value and the high end; linear on each side",
          q.at(-1.0) == 2.0 && q.at(0.0) == 3.0 && q.at(1.0) == 7.0 && q.at(0.5) == 5.0 && q.at(-0.5) == 2.5);

    // a fixed first harmonic has no range; ends given in the deck replace those of the rule
    ThermalRegion fixed = t.regions[1];
    fixed.h1h0 = -0.5;
    fixed.ends[IN_SCALE] = {0.5, 2.0};
    const StudyRanges bf = region_ranges(fixed, FORM_CELLULAR);
    check("a first harmonic given as a number is fixed; ends of the deck replace those of the rule",
          bf[IN_FIRST_HARMONIC].low == -0.5 && bf[IN_FIRST_HARMONIC].high == -0.5 && bf[IN_SCALE].low == 0.5 &&
              bf[IN_SCALE].value == 1.0 && bf[IN_SCALE].high == 2.0);
    ThermalRegion gas = t.regions[1];
    gas.ring = false;
    const StudyRanges bg = region_ranges(gas, FORM_GAS_NODE);
    check("a region with one gas node has no range of the film distribution, of the deposit and of the outer loss",
          !bg[IN_FIRST_HARMONIC].on && !bg[IN_DEPOSIT_HARMONIC].on && !bg[IN_AMBIENT_FIRST_HARMONIC].on &&
              bg[IN_EMISSIVITY].on && bg[IN_AMBIENT_COEFFICIENT].on && bg[IN_CASING_RATIO].on);

    // flow forms
    typedef std::vector<int> Vi;
    bool forms = study_forms(t) == Vi{FORM_CELLULAR, FORM_STAGNANT_CAP};
    ThermalDeck t2 = t;
    t2.regions[1].flow = t2.regions[2].flow = ThermalRegion::CELLULAR;
    forms = forms && study_forms(t2) == Vi{FORM_CELLULAR};
    t2.regions[1].flow = t2.regions[2].flow = ThermalRegion::STAGNANT_CAP;
    forms = forms && study_forms(t2) == Vi{FORM_STAGNANT_CAP};
    t2.regions[2].flow = ThermalRegion::CELLULAR;
    forms = forms && study_forms(t2) == Vi{FORM_CELLULAR, FORM_STAGNANT_CAP};
    t2.regions[1].ring = t2.regions[2].ring = false;
    forms = forms && study_forms(t2) == Vi{FORM_GAS_NODE};
    t2.regions.resize(1);
    forms = forms && study_forms(t2) == Vi{FORM_STILL_AIR};
    check("flow forms: both for regions that leave the form open or differ, one for regions of one form, a single "
          "form without a casing ring", forms);
    const Vi all = study_inputs(t, study_forms(t));
    bool order = int(all.size()) == N_STUDY_INPUTS;
    for (int k = 0; k < int(all.size()); ++k) order = order && all[k] == k;
    t2.cavities.clear();
    order = order && study_inputs(t2, study_forms(t2)) == Vi{IN_FIRST_HARMONIC, IN_EMISSIVITY, IN_SCALE};
    check("inputs with a range in the order of the runs: all ten for the deck, three for a rotor in still air", order);
    check("names of the inputs and of the forms",
          std::string(study_input_name(IN_AMBIENT_FIRST_HARMONIC)) == "AMBIENT_FIRST_HARMONIC" &&
              study_input("CAVITY_EMISSIVITY") == IN_CAVITY_EMISSIVITY && study_input("NONE") == -1 &&
              std::string(study_form_name(FORM_STAGNANT_CAP)) == "STAGNANT_CAP");
}

// ------------------------------------------------------------------------------------------------- (2) samples
static void case_sampling(const Reference& ref) {
    std::printf("random generator, Latin hypercube and rank statistics against a separate implementation\n");
    {
        // the first word of the state is the first value of splitmix64, 6457827717110365317 for this seed
        const Vd& w = ref("state_1234567_first_word_low32");
        check("the reference implementation gives the published first value of splitmix64 for the seed 1234567",
              w[0] == double(6457827717110365317ULL & 0xffffffffULL) && w[1] == double(6457827717110365317ULL >> 32));
    }
    double du = 0.0, db = 0.0;
    for (const char* seed : {"0", "1", "20261208"}) {
        const unsigned long long sd = std::strtoull(seed, nullptr, 10);
        Random g(sd);
        Vd u;
        for (int i = 0; i < 8; ++i) u.push_back(g.uniform());
        du = std::max(du, diff(u, ref(std::string("uniform_") + seed)));
        Random g2(sd);
        Vd b;
        for (std::uint64_t n : {1ULL, 2ULL, 3ULL, 7ULL, 10ULL, 1000ULL, (1ULL << 40) + 1ULL, 3ULL})
            b.push_back(double(g2.below(n)));
        db = std::max(db, diff(b, ref(std::string("below_") + seed), 1.0));
    }
    check("uniform numbers of three seeds equal the reference to the last digit", du == 0.0);
    check("integers below a limit of three seeds equal the reference", db == 0.0);
    Random g5(5), g11(11);
    const Eigen::MatrixXd u8 = latin_hypercube(8, 3, g5), u = latin_hypercube(64, 4, g11);
    check("Latin hypercube of 8 by 3 and of 64 by 4 equal the reference to the last digit",
          diff(flat(u8), ref("lhs_8_3_seed5")) == 0.0 && diff(flat(u), ref("lhs_64_4_seed11")) == 0.0);
    bool strat = true;
    for (int c = 0; c < 4; ++c) {
        std::vector<int> seen(64, 0);
        for (int i = 0; i < 64; ++i) {
            const int k = int(std::floor(u(i, c) * 64.0));
            strat = strat && k >= 0 && k < 64 && !seen[k]++;
        }
    }
    check("every column holds one sample in each of its 64 intervals", strat);
    const Vd& y = ref("y");
    const Vd& yt = ref("yt");
    Vd sy, syt, fy, fyt, fy5;
    for (int c = 0; c < 4; ++c) {
        Vd x(64);
        for (int i = 0; i < 64; ++i) x[i] = u(i, c);
        sy.push_back(spearman(x, y));
        syt.push_back(spearman(x, yt));
        fy.push_back(first_order(x, y));
        fyt.push_back(first_order(x, yt));
        fy5.push_back(first_order(x, y, 5));
    }
    within("rank correlation of four inputs with a result", diff(sy, ref("spearman_y")), 2e-15);
    within("rank correlation with a result that has equal values (mean ranks)", diff(syt, ref("spearman_yt")), 2e-15);
    within("mean ranks of the result with equal values", diff(mean_ranks(yt), ref("mean_ranks_yt")), 1e-15);
    within("share of the variance over 8 bins", std::max(diff(fy, ref("first_order_y")),
                                                         diff(fyt, ref("first_order_yt"))), 2e-15);
    within("share of the variance over 5 bins of unequal numbers", diff(fy5, ref("first_order_y_5bins")), 2e-15);
    Vd sorted = y, pc;
    std::sort(sorted.begin(), sorted.end());
    for (double p : {0.0, 5.0, 25.0, 50.0, 75.0, 95.0, 100.0}) pc.push_back(percentile(sorted, p));
    within("percentiles 0, 5, 25, 50, 75, 95 and 100", diff(pc, ref("percentile_y")), 1e-14);
    check("an input with a strong effect, a weak one and none are told apart (rank correlation 0.94, -0.23, -0.01)",
          sy[0] > 0.9 && std::fabs(sy[1]) > 0.1 && std::fabs(sy[1]) < 0.4 && std::fabs(sy[2]) < 0.1 && fy[0] > 0.9);
}

// ------------------------------------------------------------------------------------------------- (3) features
static void case_features(const Reference& ref) {
    std::printf("short thick features and classes of materials\n");
    const Vd& xs = ref("features_xs");
    const Vd& ro = ref("features_ro");
    auto listed = [&](const std::vector<geom::Feature>& f) {
        Vd v;
        for (const geom::Feature& x : f) {
            v.push_back(x.first);
            v.push_back(x.last);
            v.push_back(x.r_core);
            v.push_back(x.r_peak);
        }
        return v;
    };
    const std::vector<geom::Feature> f = geom::detect_features(xs, ro);
    check("a disk between two shafts, a stepped wheel on its hub and a flange at the end found; a long drum is none",
          f.size() == 3 && diff(listed(f), ref("features")) == 0.0);
    check("a larger radius ratio and a smaller length ratio leave the disk only",
          diff(listed(geom::detect_features(xs, ro, 2.0, 0.2)), ref("features_ratio2_aspect02")) == 0.0);
    check("a rotor of one radius and an empty list have no feature",
          geom::detect_features({0.0, 1.0, 2.0}, Vd{0.05, 0.05}).empty() && geom::detect_features({0.0}, Vd{}).empty());
    // a disk on a shaft that becomes thinner in long steps on one side: the steps belong to the shaft
    const Vd xl = {0.0, 0.10, 0.12, 0.20, 0.30, 0.40}, rl = {0.020, 0.060, 0.030, 0.025, 0.018};
    const std::vector<geom::Feature> step = geom::detect_features(xl, rl);
    check("a disk on a shaft that becomes thinner in long steps is found without the steps",
          step.size() == 1 && step[0].first == 1 && step[0].last == 1 && step[0].r_core == 0.020 &&
              step[0].r_peak == 0.060);
    struct Case {
        const char* name;
        double E, rho;
        const char* cls;
    };
    const Case cases[] = {{"steel_gg", 2.0e11, 7850, "STEEL"},      {"gg_connector", 1.1e11, 4430, "TI64"},
                          {"gg_titanium", 1.1e11, 4430, "TI64"},    {"gg_ti_disk_block", 2.0e11, 7850, "TI64"},
                          {"gg_inconel", 2.0e11, 8200, "IN718"},    {"gg_in_disk_block", 1.0e11, 2700, "IN718"},
                          {"Al 7075", 2.0e11, 7850, "ALUMINUM"},    {"alloy", 7.0e10, 2700, "ALUMINUM"},
                          {"hot part", 2.0e11, 8200, "IN718"},      {"shaft", 2.0e11, 7800, "STEEL"},
                          {"Stainless", 1.0e11, 2700, "STEEL"},     {"Fe-1", 7.0e10, 2700, "STEEL"},
                          {"tin", 2.0e11, 7850, "STEEL"},           {"", 1.2e11, 4500, "TI64"}};
    bool ok = true;
    for (const Case& c : cases) {
        const std::string got = thermal::material_class(c.name, c.E, c.rho);
        if (got != c.cls) std::printf("   %s: %s, expected %s\n", c.name, got.c_str(), c.cls);
        ok = ok && got == c.cls;
    }
    check("class of 14 structural materials: by the name, else by the modulus and the density", ok);
    thermal::Material m;
    const bool st = thermal::class_material("STEEL", m);
    check("values of the class STEEL: conductivity 45 at 20 and 39.5 at 300, density 7850, emissivity 0.8; an unknown "
          "class is refused",
          st && m.k(20.0) == 45.0 && std::fabs(m.k(300.0) - 39.5) < 1e-13 && m.rho == 7850.0 && m.eps == 0.8 &&
              std::fabs(m.cp(500.0) - 660.0) < 1e-12 && !thermal::class_material("BRASS", m));
}

// ------------------------------------------------------------------------------------------------- (4) films
// the films of the regions of thermal_regions.rdk at a point, written from the rules as a deck block
static std::string films_text(const deck::ThermalDeck& t, int form, const deck::StudyPoint& u) {
    using namespace deck;
    const std::vector<Expected> e = expected_ranges(form);
    auto v = [&](const char* region, int k) { return at(expected(e, region, k), u[k]); };
    const double pi = 3.141592653589793238463;
    std::string s = "@FILM_DEFINITION {\n";
    // still air around the front
    s += "    @FILM_NAME {FRONT} { @FILM_TYPE {STILL_AIR} @SURFACE {OUTER} @SPAN {0, 0.10} @DIAMETER {0.040}\n"
         "        @AMBIENT_TEMPERATURE {25} @CORRELATION {KUEHN_GOLDSTEIN}\n"
         "        @SCALE {" + g17(v("FRONT", IN_SCALE)) + "} @FIRST_HARMONIC {" + g17(v("FRONT", IN_FIRST_HARMONIC)) +
         "} @EMISSIVITY {" + g17(v("FRONT", IN_EMISSIVITY)) + "} }\n";
    struct Ring {
        const char* name;
        double x0, x1, Di, Do, factor, eps_rotor;
        bool open;
    };
    for (const Ring& r : {Ring{"MID", 0.12, 0.30, 0.050, 0.09, 1.0, 0.8, false},
                          Ring{"HOT", 0.30, 0.42, 0.060, 0.10, 2.0, 0.5, true}}) {
        const double L = r.x1 - r.x0, w = 0.003;
        const double C = 4.0e6 * pi * (r.Do + w) * w * L * r.factor;
        // start temperature of the span: mean of the table at 41 stations
        double sum = 0.0;
        const double step = (r.x1 - r.x0) / 40.0;
        for (int i = 0; i <= 40; ++i) sum += t.initial(i == 40 ? r.x1 : i * step + r.x0);
        const double Tc = r.open ? 300.0 : 25.0 + v("MID", IN_CASING_RATIO) * (sum / 41.0 - 25.0);
        const double eps = v(r.name, IN_EMISSIVITY);
        s += std::string("    @FILM_NAME {") + r.name + "} { @FILM_TYPE {ANNULUS_RING} @SURFACE {OUTER} @SPAN {" +
             g17(r.x0) + ", " + g17(r.x1) + "}\n        @ROTOR_DIAMETER {" + g17(r.Di) + "} @CASING_DIAMETER {" +
             g17(r.Do) + "} @LENGTH {" + g17(L) + "} @CASING_CAPACITY {" + g17(C) + "}\n        @CASING_CONDUCTANCE {" +
             g17(15.0 * w) + "} @CASING_TEMPERATURE {" + g17(Tc) + "} @AMBIENT_TEMPERATURE {25}\n" +
             "        @AMBIENT_COEFFICIENT {" + g17(v(r.name, IN_AMBIENT_COEFFICIENT)) + "} @CASING_OUTER_DIAMETER {" +
             g17(r.Do + 2.0 * w) + "}\n        @ROTOR_EMISSIVITY {" + g17(eps) + "} @CASING_EMISSIVITY {" +
             g17(std::min(0.95, std::max(0.05, 0.8 + (eps - r.eps_rotor)))) + "}\n        @FIRST_HARMONIC {" +
             g17(v(r.name, IN_FIRST_HARMONIC)) + "} @DEPOSIT_HARMONIC {" + g17(v(r.name, IN_DEPOSIT_HARMONIC)) +
             "} @AMBIENT_FIRST_HARMONIC {" + g17(v(r.name, IN_AMBIENT_FIRST_HARMONIC)) + "}\n        @SCALE {" +
             g17(v(r.name, IN_SCALE)) + "} @DRAFT_WEIGHT {FAHY2023} @DRAFT {" +
             g17(r.open ? v("HOT", IN_DRAFT) : 0.0) + "} @DRAFT_GAIN {" + g17(r.open ? v("HOT", IN_DRAFT_GAIN) : 1.5) +
             "} }\n";
    }
    const double ec = 0.6 + 0.15 * u[IN_CAVITY_EMISSIVITY];  // the same distance to both ends
    s += "    @FILM_NAME {DRUM_cav} { @FILM_TYPE {CAVITY_RADIATION} @SURFACE {BORE} @SPAN {0.12, 0.30} @EMISSIVITY {" +
         g17(ec) + "} }\n}\n";
    return s;
}

static void case_films(const deck::LatDeck& d, const lat::System& s) {
    std::printf("films of the regions against the same films given in a deck\n");
    using namespace deck;
    const std::string text = read_text(g_tests + "/decks/thermal_regions.rdk");
    const std::string head = text.substr(0, text.find("@REGION_DEFINITION"));
    ThermalOptions o;
    o.t_end = 600.0, o.dt = 30.0;
    StudyPoint off{};
    off[IN_FIRST_HARMONIC] = 1.0, off[IN_DEPOSIT_HARMONIC] = -1.0, off[IN_AMBIENT_FIRST_HARMONIC] = 0.5;
    off[IN_EMISSIVITY] = -0.5, off[IN_SCALE] = 1.0, off[IN_AMBIENT_COEFFICIENT] = -1.0, off[IN_CASING_RATIO] = 0.25;
    off[IN_DRAFT] = -1.0, off[IN_DRAFT_GAIN] = 1.0, off[IN_CAVITY_EMISSIVITY] = -0.3;
    struct Point {
        const char* what;
        int form;
        StudyPoint u;
    };
    ThermalRun first;
    for (const Point& p : {Point{"flow in cells, every input at its value", FORM_CELLULAR, StudyPoint{}},
                           Point{"upper estimate, every input at its value", FORM_STAGNANT_CAP, StudyPoint{}},
                           Point{"upper estimate, every input away from its value", FORM_STAGNANT_CAP, off}}) {
        const LatDeck twin = build_lateral(parse_text(head + films_text(d.thermal, p.form, p.u), "twin.rdk"));
        const ThermalDeck made = study_deck(d.thermal, p.form, p.u);
        const ThermalRun a = run_thermal(s, made, o, {}, {}), b = run_thermal(s, twin.thermal, o, {}, {});
        if (p.form == FORM_CELLULAR) first = a;
        check(std::string(p.what) + ": four films, a bow and a top-to-bottom difference",
              made.films.size() == 4 && twin.thermal.films.size() == 4 && a.peak_max > 1e-7 && a.dT_max > 0.1 &&
                  a.node_names == b.node_names);
        within(std::string(p.what) + ": bow, curvature and temperatures of the two decks", run_diff(a, b), 1e-13);
    }
    const ThermalRun cap = run_thermal(s, study_deck(d.thermal, FORM_STAGNANT_CAP, StudyPoint{}), o, {}, {});
    check("the upper estimate gives the larger top-to-bottom difference and the larger bow",
          cap.dT_max > first.dT_max && cap.peak_max > first.peak_max);
    // every input moves the films: the largest bow changes at each end of each input
    int moved = 0;
    for (int k = 0; k < N_STUDY_INPUTS; ++k) {
        StudyPoint u{};
        u[k] = 1.0;
        const ThermalRun r = run_thermal(s, study_deck(d.thermal, FORM_STAGNANT_CAP, u), o, {}, {});
        moved += r.peak_max != cap.peak_max;
    }
    check("each of the ten inputs changes the bow", moved == N_STUDY_INPUTS);
    // the start field given to a run is the one the model computes itself
    const ThermalModel base = make_thermal(d.thermal);
    const ThermalRun given = run_thermal(s, study_deck(d.thermal, FORM_STAGNANT_CAP, StudyPoint{}), o, {}, {}, {},
                                         &base.start);
    check("a run from the given start field equals the run that computes it", run_diff(given, cap) == 0.0);
}

// ------------------------------------------------------------------------------------------------- (5) study
static void case_study(const deck::LatDeck& d, const lat::System& s, deck::StudyResult& out) {
    std::printf("runs of a study\n");
    using namespace deck;
    const LatAnalysis& a = d.analyses.at(0);
    const ThermalDeck& t = d.thermal;
    StudyOptions so = a.study;
    check("analysis read: corners by default, 32 samples with the seed 7, 30 speeds, two clearances",
          a.type == LatAnalysis::THERMAL_STUDY && so.runs == StudyOptions::CORNERS && so.samples == 32 &&
              so.seed == 7 && a.speeds.size() == 30 && a.thermal.clearances.size() == 2);
    so.samples = 0;
    int calls = 0, last = 0;
    const StudyResult res = run_study(s, t, a.thermal, so, a.speeds, a.unbalances, 4, [&](int done, int total) {
        ++calls;
        last = total;
        (void)done;
    });
    const StudyResult one = run_study(s, t, a.thermal, so, a.speeds, a.unbalances, 1);
    const int nf = 2, ni = N_STUDY_INPUTS, nr = int(res.runs.size());
    check("46 runs: per form the center and two per input, then two corners per form; progress reported per run",
          nr == nf * (1 + 2 * ni) + 2 * nf && calls == nr && last == nr && int(res.inputs.size()) == ni);
    if (nr != 46) return;
    bool labels = true, order = true;
    for (int f = 0; f < nf; ++f) {
        const int i0 = f * (1 + 2 * ni);
        labels = labels && res.runs[i0].label == "CENTER" && res.center[f] == i0 && res.runs[i0].form == res.forms[f];
        for (int j = 0; j < ni; ++j) {
            const StudyRun& lo = res.runs[i0 + 1 + 2 * j];
            const StudyRun& hi = res.runs[i0 + 2 + 2 * j];
            labels = labels && lo.label == std::string(study_input_name(j)) + ":LOW" &&
                     hi.label == std::string(study_input_name(j)) + ":HIGH";
            order = order && res.single[f][j][0] == i0 + 1 + 2 * j && res.single[f][j][1] == i0 + 2 + 2 * j;
            for (int k = 0; k < ni; ++k)
                order = order && lo.u[k] == (k == j ? -1.0 : 0.0) && hi.u[k] == (k == j ? 1.0 : 0.0);
        }
        const int ic = nf * (1 + 2 * ni) + 2 * f;
        labels = labels && res.runs[ic].label == "CORNER:LOW" && res.runs[ic + 1].label == "CORNER:HIGH" &&
                 res.corner[f][0] == ic && res.corner[f][1] == ic + 1 && res.runs[ic].form == res.forms[f];
    }
    check("labels and order of the runs", labels);
    check("positions of the runs with one input at an end", order);
    // rule of the corners
    bool rule = true, nested = true;
    for (int f = 0; f < nf; ++f) {
        for (int j = 0; j < ni; ++j) {
            const double lo = res.runs[res.single[f][j][0]].r.peak_max, hi = res.runs[res.single[f][j][1]].r.peak_max;
            rule = rule && res.runs[res.corner[f][0]].u[j] == (lo <= hi ? -1.0 : 1.0) &&
                   res.runs[res.corner[f][1]].u[j] == (lo <= hi ? 1.0 : -1.0);
            nested = nested && res.runs[res.corner[f][0]].r.peak_max <= std::min(lo, hi) &&
                     res.runs[res.corner[f][1]].r.peak_max >= std::max(lo, hi);
        }
    }
    check("corners: every input at the end that gave the smaller, and at the end that gave the larger bow", rule);
    check("the corner runs enclose the bow of every run with one input at an end", nested);
    // runs reproduced one by one
    double dmax = 0.0;
    for (int i : {0, 7, 30, nr - 1}) {
        const ThermalRun r = run_thermal(s, study_deck(t, res.runs[i].form, res.runs[i].u), a.thermal, {}, {});
        dmax = std::max(dmax, run_diff(r, res.runs[i].r));
    }
    check("four runs of the study equal the same runs made one by one", dmax == 0.0);
    // band and extreme runs
    const int nt = int(res.runs[0].r.t.size());
    bool band = nt == 31 && res.band_low.size() == nt, ends = true;
    int i_low = 0, i_high = 0;
    double tmin = 1e300, tmax = -1e300;
    for (int i = 0; i < nr; ++i) {
        if (res.runs[i].r.peak_max < res.runs[i_low].r.peak_max) i_low = i;
        if (res.runs[i].r.peak_max > res.runs[i_high].r.peak_max) i_high = i;
        tmin = std::min(tmin, res.runs[i].r.t_peak);
        tmax = std::max(tmax, res.runs[i].r.t_peak);
    }
    for (int k = 0; k < nt && band; ++k) {
        double lo = 1e300, hi = -1e300, flo[2] = {1e300, 1e300}, fhi[2] = {-1e300, -1e300};
        for (int i = 0; i < nr; ++i) {
            const double p = res.runs[i].r.peak[k];
            const int f = res.runs[i].form == res.forms[0] ? 0 : 1;
            lo = std::min(lo, p), hi = std::max(hi, p);
            flo[f] = std::min(flo[f], p), fhi[f] = std::max(fhi[f], p);
        }
        band = res.band_low(k) == lo && res.band_high(k) == hi && res.form_low[0](k) == flo[0] &&
               res.form_high[0](k) == fhi[0] && res.form_low[1](k) == flo[1] && res.form_high[1](k) == fhi[1];
    }
    ends = res.i_low == i_low && res.i_high == i_high && res.t_peak_min == tmin && res.t_peak_max == tmax;
    check("band: smallest and largest bow over all runs and over the runs of each form at each stored time", band);
    check("runs of the smallest and of the largest bow, range of the time of the largest bow", ends);
    check("the smallest bow is a low corner and the largest a high corner; the upper estimate holds the largest",
          res.runs[res.i_low].label == "CORNER:LOW" && res.runs[res.i_high].label == "CORNER:HIGH" &&
              res.runs[res.i_high].form == FORM_STAGNANT_CAP);
    // response of the bowed rotor
    bool ru = res.has_runup && res.t_restart == res.runs[res.i_high].r.t_peak && res.runup_runs.size() == 3 &&
              res.runup_runs[0] == res.i_high && res.runup_runs[1] == res.center[0] &&
              res.runup_runs[2] == res.center[1];
    for (int i : res.runup_runs)
        ru = ru && res.runs[i].r.has_runup && res.runs[i].r.amp.rows() == 30 &&
             res.runs[i].r.t_restart == res.t_restart && res.runs[i].r.amp.maxCoeff() > 0.0;
    for (int i = 0; i < nr && ru; ++i)
        if (std::find(res.runup_runs.begin(), res.runup_runs.end(), i) == res.runup_runs.end())
            ru = !res.runs[i].r.has_runup;
    check("response of the bowed rotor for the run of the largest bow and the two centers, all at its restart time",
          ru);
    {
        ThermalOptions o = a.thermal;
        o.restart_time = res.t_restart;
        const StudyRun& c = res.runs[res.center[1]];
        const ThermalRun r = run_thermal(s, study_deck(t, c.form, c.u), o, a.speeds, a.unbalances);
        within("response of a center run against the bowed response of a single run at the same restart time",
               std::max(diff(flat(r.amp), flat(c.r.amp)), diff(flat(r.amp_rel), flat(c.r.amp_rel))), 1e-15);
    }
    // threads
    double dt = 0.0;
    for (int i = 0; i < nr; ++i) dt = std::max(dt, run_diff(res.runs[i].r, one.runs[i].r));
    dt = std::max(dt, diff(flat(res.band_low), flat(one.band_low)));
    for (int i : res.runup_runs) dt = std::max(dt, diff(flat(res.runs[i].r.amp), flat(one.runs[i].r.amp)));
    check("four threads and one thread give the same numbers to the last digit",
          dt == 0.0 && res.i_low == one.i_low && res.i_high == one.i_high);
    // fewer runs
    so.runs = StudyOptions::ONE_AT_A_TIME;
    const StudyResult oat = run_study(s, t, a.thermal, so, {}, {}, 4);
    so.runs = StudyOptions::CENTER;
    const StudyResult cen = run_study(s, t, a.thermal, so, {}, {}, 4);
    check("without corners 42 runs; centers only: 2 runs, no input, no response without speeds",
          oat.runs.size() == 42 && oat.corner[0][0] == -1 && cen.runs.size() == 2 && cen.inputs.empty() &&
              !cen.has_runup && run_diff(cen.runs[1].r, res.runs[res.center[1]].r) == 0.0);
    out = res;
}

// ------------------------------------------------------------------------------------------------- (6) samples
static void case_samples(const deck::LatDeck& d, const lat::System& s, const deck::StudyResult& base) {
    std::printf("samples of a study\n");
    using namespace deck;
    const LatAnalysis& a = d.analyses.at(0);
    const ThermalDeck& t = d.thermal;
    const StudyResult res = run_study(s, t, a.thermal, a.study, a.speeds, a.unbalances, 4);
    const int ns = 32, nk = N_STUDY_INPUTS, nc = nk + 2;
    bool shape = int(res.samples.size()) == ns && int(res.sample_inputs.size()) == nk &&
                 int(res.statistics.size()) == nc;
    check("32 samples of ten inputs, the flow form and one column without effect", shape);
    if (!shape) return;
    bool strat = true, pos = true, form = true;
    int n_cap = 0;
    for (int c = 0; c < nc; ++c) {
        std::vector<int> seen(ns, 0);
        for (int i = 0; i < ns; ++i) {
            const int k = int(std::floor(res.samples[i].uu[c] * ns));
            strat = strat && k >= 0 && k < ns && !seen[k]++;
        }
    }
    for (int i = 0; i < ns; ++i) {
        const StudySample& sm = res.samples[i];
        for (int j = 0; j < nk; ++j) pos = pos && sm.u[j] == 2.0 * sm.uu[j] - 1.0;
        form = form && sm.form == (sm.uu[nk] >= 0.5 ? FORM_STAGNANT_CAP : FORM_CELLULAR);
        n_cap += sm.form == FORM_STAGNANT_CAP;
    }
    check("one sample in each interval of every column", strat);
    check("positions from -1 to 1 and the flow form from the sample; half of the samples in each form",
          pos && form && n_cap == ns / 2);
    double dmax = 0.0;
    for (int i : {0, 17, 31}) {
        const ThermalRun r = run_thermal(s, study_deck(t, res.samples[i].form, res.samples[i].u), a.thermal, {}, {});
        dmax = std::max({dmax, std::fabs(r.peak_max - res.samples[i].peak),
                         std::fabs(r.t_peak - res.samples[i].t_peak)});
    }
    check("three samples equal the same runs made one by one", dmax == 0.0);
    Vd peak(ns), time(ns);
    for (int i = 0; i < ns; ++i) {
        peak[i] = res.samples[i].peak;
        time[i] = res.samples[i].t_peak;
    }
    double ds = 0.0;
    bool names = res.statistics[nk].name == "FLOW_FORM" && res.statistics[nk + 1].name == "DUMMY";
    for (int c = 0; c < nc; ++c) {
        Vd x(ns);
        for (int i = 0; i < ns; ++i) x[i] = res.samples[i].uu[c];
        const StudyStatistic& st = res.statistics[c];
        if (c < nk) names = names && st.name == study_input_name(c);
        ds = std::max({ds, std::fabs(st.spearman_bow - spearman(x, peak)),
                       std::fabs(st.first_order_bow - first_order(x, peak)),
                       std::fabs(st.spearman_time - spearman(x, time)),
                       std::fabs(st.first_order_time - first_order(x, time))});
    }
    check("statistics of the study: those of its sample, named by input", names && ds == 0.0);
    Vd sorted = peak;
    std::sort(sorted.begin(), sorted.end());
    bool pc = res.percentile.size() == 7 && res.percentile[0] == sorted.front() && res.percentile[6] == sorted.back();
    for (size_t i = 1; i < res.percentile.size(); ++i) pc = pc && res.percentile[i] >= res.percentile[i - 1];
    check("percentiles in rising order from the smallest to the largest sample", pc);
    check("the samples lie inside the band of the corner runs",
          sorted.front() >= base.runs[base.i_low].r.peak_max && sorted.back() <= base.runs[base.i_high].r.peak_max);
    double db = diff(flat(res.band_low), flat(base.band_low));
    db = std::max(db, diff(flat(res.band_high), flat(base.band_high)));
    check("the samples leave the runs and the band unchanged",
          db == 0.0 && res.runs.size() == base.runs.size() && res.i_high == base.i_high);
    StudyOptions so = a.study;
    so.runs = StudyOptions::CENTER;
    const StudyResult again = run_study(s, t, a.thermal, so, {}, {}, 2);
    so.seed = 8;
    const StudyResult other = run_study(s, t, a.thermal, so, {}, {}, 2);
    bool same = again.samples.size() == res.samples.size(), differs = false;
    for (int i = 0; i < ns && same; ++i) {
        same = again.samples[i].uu == res.samples[i].uu && again.samples[i].peak == res.samples[i].peak;
        differs = differs || other.samples[i].uu != res.samples[i].uu;
    }
    check("the same seed gives the same sample, also with centers only; another seed gives another sample",
          same && differs && again.runs.size() == 2);
}

// ------------------------------------------------------------------------------------------------- (7) from the shaft
static void case_shaft(const deck::LatDeck& d, const lat::System& s) {
    std::printf("thermal model taken from the shaft\n");
    using namespace deck;
    const std::string text = read_text(g_tests + "/decks/thermal_regions.rdk");
    const size_t i0 = text.find("@THERMAL_MODEL_DEFINITION"), i1 = text.find("@REGION_DEFINITION"),
                 i2 = text.find("@ANALYSIS_DEFINITION");
    const std::string lateral = text.substr(0, i0), regions = text.substr(i1, i2 - i1);
    const std::string full =
        "@THERMAL_MATERIAL_DEFINITION {\n"
        "    @THERMAL_MATERIAL_NAME {STEEL} { @CLASS {STEEL} }\n"
        "    @THERMAL_MATERIAL_NAME {HOT_NI} { @CLASS {IN718} }\n"
        "}\n"
        "@THERMAL_MODEL_DEFINITION {\n"
        "    @BODY {ROT} @LEVEL {1} @CELL_SIZE {0.01} @PICARD_ITERATIONS {2}\n"
        "    @SECTION {0.00, 0.10, 0.020, 0.010} @SECTION {0.10, 0.12, 0.060, 0.010}\n"
        "    @SECTION {0.12, 0.30, 0.025, 0.015} @SECTION {0.30, 0.42, 0.030, 0.020}\n"
        "    @MATERIAL_SPAN {0.00, 0.10, STEEL} @MATERIAL_SPAN {0.10, 0.12, STEEL}\n"
        "    @MATERIAL_SPAN {0.12, 0.30, STEEL} @MATERIAL_SPAN {0.30, 0.42, HOT_NI}\n"
        "    @CORE_RADIUS {0.10, 0.12, 0.020}\n"
        "    @INITIAL_TEMPERATURE {0.0, 150, 0.12, 250, 0.30, 400, 0.42, 520}\n"
        "    @AMBIENT_TEMPERATURE {25}\n"
        "}\n";
    const LatDeck e = build_lateral(parse_text(lateral + full + regions, "full.rdk"));
    const ThermalDeck& t = d.thermal;
    const ThermalDeck& x = e.thermal;
    bool counts = t.sections.size() == 4 && t.materials.size() == 2 && t.spans.size() == 4 && t.core.size() == 1 &&
                  x.sections.size() == 4;
    check("four sections, two thermal materials, four spans and one core radius from the shaft", counts);
    if (!counts) return;
    double ds = 0.0;
    for (int i = 0; i < 4; ++i) {
        ds = std::max({ds, std::fabs(t.sections[i].ro / x.sections[i].ro - 1.0),
                       std::fabs(t.sections[i].ri / x.sections[i].ri - 1.0),
                       std::fabs(t.sections[i].A / x.sections[i].A - 1.0),
                       std::fabs(t.sections[i].I / x.sections[i].I - 1.0),
                       std::fabs(t.sections[i].x0 - x.sections[i].x0), std::fabs(t.sections[i].x1 - x.sections[i].x1)});
    }
    within("radii, area and second moment of the sections against the given ones", ds, 1e-14);
    check("materials: classes STEEL and IN718 by the names of the structural materials, one span per segment",
          t.material_names == std::vector<std::string>{"STEEL", "HOT_NI"} && t.materials[0].eps == 0.8 &&
              t.materials[1].eps == 0.5 && t.materials[1].k(20.0) == 11.4 && t.materials[1].rho == 8200.0 &&
              t.material_at(0.05) == 0 && t.material_at(0.35) == 1);
    within("core radius of the disk: 0.020 on 0.10 to 0.12",
           std::max({std::fabs(t.core[0].x0 - 0.10), std::fabs(t.core[0].x1 - 0.12), std::fabs(t.core[0].rc - 0.020)}),
           1e-15);
    check("the log is told what was derived: two materials, the sections, the core radius", t.notes.size() == 4 &&
                                                                                              x.notes.empty());
    ThermalOptions o;
    o.t_end = 600.0, o.dt = 30.0;
    const ThermalRun a = run_thermal(s, study_deck(t, FORM_STAGNANT_CAP, StudyPoint{}), o, {}, {});
    const lat::System sx(e.model);
    const ThermalRun b = run_thermal(sx, study_deck(x, FORM_STAGNANT_CAP, StudyPoint{}), o, {}, {});
    within("a run of the model from the shaft against the run of the model given in full", run_diff(a, b), 1e-13);
    // a disk on a shaft that becomes thinner in long steps, and a wheel whose bore is wider than the shaft beside it
    auto notes = [&](const std::string& sections) {
        const std::string mod = "@THERMAL_MATERIAL_DEFINITION { @THERMAL_MATERIAL_NAME {S} { @CLASS {STEEL} } }\n"
                                "@THERMAL_MODEL_DEFINITION { @BODY {ROT} @LEVEL {1} @CELL_SIZE {0.01}\n" + sections +
                                "    @CORE_DETECTION {1.5, 0.5} @INITIAL_TEMPERATURE {200} }\n"
                                "@REGION_DEFINITION { @REGION_NAME {A} { @SITUATION {STILL_AIR} } }\n";
        const ThermalDeck z = build_lateral(parse_text(lateral + mod, "part.rdk")).thermal;
        return std::make_pair(z.core.size(), z.notes);
    };
    const auto step = notes("    @SECTION {0.0, 0.1, 0.02, 0.01} @SECTION {0.1, 0.12, 0.06, 0.01}\n"
                            "    @SECTION {0.12, 0.2, 0.03, 0.01} @SECTION {0.2, 0.3, 0.025, 0.01}\n"
                            "    @SECTION {0.3, 0.42, 0.018, 0.01}\n");
    const auto drum = notes("    @SECTION {0.0, 0.1, 0.045, 0.04} @SECTION {0.1, 0.12, 0.07, 0.04}\n"
                            "    @SECTION {0.12, 0.42, 0.03, 0.01}\n");
    check("a disk on a shaft that becomes thinner in long steps has the core radius of the thinner side",
          step.first == 1 && step.second.size() == 1 &&
              step.second[0].find("core radius 0.02 on x = 0.1 to 0.12 (outer radius 0.06)") == 0);
    check("a wheel whose bore is wider than the shaft beside it has no core radius: there is no metal inside it",
          drum.first == 0 && drum.second.size() == 2 &&
              drum.second[0] == "no core radius on x = 0.1 to 0.12 (outer radius 0.07): the core radius 0.03 leaves no "
                                "metal on x = 0.1 to 0.12, where the bore radius is 0.04");
    for (const auto* z : {&step.second, &drum.second})
        for (const std::string& line : *z) std::printf("   log: %s\n", line.c_str());
    // a thermal material with the name of the structural material replaces the class values
    const std::string own = "@THERMAL_MATERIAL_DEFINITION {\n"
                            "    @THERMAL_MATERIAL_NAME {HOT_NI} { @CLASS {TI64} @EMISSIVITY {0.33} @DENSITY {4500}\n"
                            "        @CONDUCTIVITY {7.5} }\n}\n";
    std::string model = text.substr(i0, i1 - i0);
    model.insert(model.find("@BODY"), "@MATERIAL_FROM_SHAFT {YES} ");
    const LatDeck f = build_lateral(parse_text(lateral + own + model + regions, "own.rdk"));
    const ThermalDeck& y = f.thermal;
    check("a thermal material named as the structural material replaces the class; its own values replace those of "
          "its class; the emissivity of the region is taken from it",
          y.materials.size() == 2 && y.material_names[0] == "HOT_NI" && y.materials[0].eps == 0.33 &&
              y.materials[0].rho == 4500.0 && y.materials[0].k(300.0) == 7.5 && y.materials[0].cp(20.0) == 530.0 &&
              y.material_names[1] == "STEEL" && y.material_at(0.35) == 0 && y.material_at(0.05) == 1 &&
              y.regions[2].eps_rotor == 0.33 && y.notes.size() == 3);
    // the class of the structural material with one property replaced
    const std::string automatic = "@THERMAL_MATERIAL_DEFINITION {\n"
                                  "    @THERMAL_MATERIAL_NAME {HOT_NI} { @CLASS {AUTO} @EMISSIVITY {0.33} }\n}\n";
    const LatDeck g = build_lateral(parse_text(lateral + automatic + model + regions, "automatic.rdk"));
    const ThermalDeck& w = g.thermal;
    check("the class AUTO has the values of the class of the structural material except for the given ones",
          w.materials.size() == 2 && w.material_names[0] == "HOT_NI" && w.materials[0].eps == 0.33 &&
              w.materials[0].rho == t.materials[1].rho && w.materials[0].k(300.0) == t.materials[1].k(300.0) &&
              w.materials[0].cp(300.0) == t.materials[1].cp(300.0) &&
              w.materials[0].alpha(300.0) == t.materials[1].alpha(300.0) &&
              w.materials[0].E(300.0) == t.materials[1].E(300.0) && w.regions[2].eps_rotor == 0.33);
}

// ------------------------------------------------------------------------------------------------- (8) files
static bool same(const Table& t, size_t r, const std::string& col, double v) {
    return r < t.rows.size() && t.value(r, col) == v;
}

static void case_files(const deck::LatDeck& d, const lat::System& s, const deck::StudyResult& base) {
    std::printf("result files of the deck driver\n");
    using namespace deck;
    RunOptions opt;
    opt.outdir = g_out + "/regions";
    opt.verbose = false;
    opt.threads = 2;
    for (const char* f : {"STUDY_runs", "STUDY_ranges", "STUDY_band", "STUDY_sensitivity", "STUDY_margins", "STUDY_bow",
                          "STUDY_elements", "STUDY_nodes", "STUDY_summary", "STUDY_runup", "STUDY_restart", "STUDY",
                          "STUDY_samples", "STUDY_statistics", "STUDY_percentiles", "UPPER_summary",
                          "FIRST_summary"})
        std::remove((opt.outdir + "/" + f + ".csv").c_str());
    run_blocks(parse_file(g_tests + "/decks/thermal_regions.rdk"), "thermal_regions.rdk", opt);
    const std::string b = opt.outdir + "/STUDY";
    bool all = true;
    for (const char* f : {"_runs", "_ranges", "_band", "_sensitivity", "_margins", "_bow", "_elements", "_nodes",
                          "_summary", "_runup", "_restart", "", "_samples", "_statistics", "_percentiles"})
        all = all && exists(b + f + ".csv");
    check("15 result files of the study", all);
    if (!all) return;
    const int nr = int(base.runs.size()), nt = int(base.runs[0].r.t.size()), nn = int(base.runs[0].r.W.cols());
    const Table runs = read_csv(b + "_runs.csv");
    bool ok = int(runs.rows.size()) == nr && runs.cols.size() == 8 + N_STUDY_INPUTS;
    for (int i = 0; i < nr && ok; ++i) {
        const StudyRun& r = base.runs[i];
        ok = runs.rows[i][1] == study_form_name(r.form) && runs.rows[i][2] == r.label &&
             same(runs, i, "bow_peak", r.r.peak_max) && same(runs, i, "time", r.r.t_peak) &&
             same(runs, i, "x", r.r.x_peak_max) && same(runs, i, "unbalance", r.r.unbalance_peak) &&
             same(runs, i, "top_bottom_max", r.r.dT_max) && same(runs, i, "u.DRAFT", r.u[IN_DRAFT]);
    }
    check("runs: form, label, largest bow with its time and station, unbalance, positions", ok);
    const Table rg = read_csv(b + "_ranges.csv");
    ok = rg.rows.size() == 2 * 19;
    for (size_t i = 0; i < rg.rows.size() && ok; ++i) {
        const int form = rg.rows[i][1] == "CELLULAR" ? FORM_CELLULAR : FORM_STAGNANT_CAP;
        const int k = study_input(rg.rows[i][2]);
        if (rg.rows[i][0] == "DRUM") {
            ok = k == IN_CAVITY_EMISSIVITY && same(rg, i, "low", cavity_range(d.thermal.cavities[0]).low);
            continue;
        }
        for (const ThermalRegion& r : d.thermal.regions)
            if (r.name == rg.rows[i][0]) {
                const StudyRange q = region_ranges(r, form)[k];
                ok = q.on && same(rg, i, "low", q.low) && same(rg, i, "value", q.value) && same(rg, i, "high", q.high);
            }
    }
    check("ranges: 19 rows per form with the low end, the value and the high end", ok);
    const Table band = read_csv(b + "_band.csv");
    ok = int(band.rows.size()) == nt && band.cols.size() == 13;
    for (int k = 0; k < nt && ok; ++k) {
        const ThermalRun& c = base.runs[base.center[1]].r;
        ok = same(band, k, "time", c.t[k]) && same(band, k, "band_low", base.band_low(k)) &&
             same(band, k, "band_high", base.band_high(k)) && same(band, k, "STAGNANT_CAP.center", c.peak[k]) &&
             same(band, k, "STAGNANT_CAP.low", base.form_low[1](k)) &&
             same(band, k, "CELLULAR.high", base.form_high[0](k)) &&
             same(band, k, "STAGNANT_CAP.top_bottom", c.dT.row(k).cwiseAbs().maxCoeff()) &&
             same(band, k, "STAGNANT_CAP.mean_temperature", c.T_mean[k]);
    }
    check("band: range over all runs, and per form the center run with the range of the form", ok);
    const Table sens = read_csv(b + "_sensitivity.csv");
    ok = sens.rows.size() == 2 * N_STUDY_INPUTS;
    for (size_t i = 0; i < sens.rows.size() && ok; ++i) {
        const int f = int(i) / N_STUDY_INPUTS, j = int(i) % N_STUDY_INPUTS;
        ok = sens.rows[i][1] == study_input_name(j) &&
             same(sens, i, "bow_low", base.runs[base.single[f][j][0]].r.peak_max) &&
             same(sens, i, "bow_high", base.runs[base.single[f][j][1]].r.peak_max) &&
             same(sens, i, "time_high", base.runs[base.single[f][j][1]].r.t_peak);
    }
    check("sensitivity: largest bow and its time at the two ends of every input", ok);
    const Table mg = read_csv(b + "_margins.csv");
    ok = int(mg.rows.size()) == 2 * nr;
    for (int i = 0; i < nr && ok; ++i)
        for (int j = 0; j < 2 && ok; ++j) {
            const ThermalRun::MarginRow& m = base.runs[i].r.margins[j];
            ok = mg.rows[2 * i + j][3] == m.name && same(mg, 2 * i + j, "bow", m.bow) &&
                 same(mg, 2 * i + j, "margin", m.margin) && same(mg, 2 * i + j, "time", m.t);
        }
    check("margins: two clearances per run, the smaller margin first", ok);
    const Table bow = read_csv(b + "_bow.csv"), el = read_csv(b + "_elements.csv"), nd = read_csv(b + "_nodes.csv");
    const ThermalRun& up = base.runs[base.i_high].r;
    const ThermalRun& lo = base.runs[base.i_low].r;
    const ThermalRun& c0 = base.runs[base.center[0]].r;
    ok = int(bow.rows.size()) == nn && int(el.rows.size()) == nn - 1 && int(nd.rows.size()) == nt;
    for (int i = 0; i < nn && ok; ++i)
        ok = same(bow, i, "x", up.xs[i]) && same(bow, i, "UPPER", up.W(up.i_peak, i)) &&
             same(bow, i, "LOWER", lo.W(lo.i_peak, i)) && same(bow, i, "CELLULAR.CENTER", c0.W(c0.i_peak, i));
    for (int e = 0; e + 1 < nn && ok; ++e)
        ok = same(el, e, "UPPER", up.dT(up.i_peak, e)) && same(el, e, "CELLULAR.CENTER", c0.dT(c0.i_peak, e));
    ok = ok && nd.cols.size() == 1 + 2 * c0.node_names.size();
    for (int k = 0; k < nt && ok; ++k)
        ok = same(nd, k, "CELLULAR.MID_CAS", c0.node_T(k, int(std::find(c0.node_names.begin(), c0.node_names.end(),
                                                                         "MID_CAS") - c0.node_names.begin())));
    check("bow lines and element differences at the time of the largest bow, node temperatures of the centers", ok);
    const Table sm = read_csv(b + "_summary.csv");
    check("summary: number of runs, the two extreme runs with their bow, range of the time",
          sm.rows.size() == 1 && same(sm, 0, "runs", nr) && same(sm, 0, "run_low", base.i_low + 1) &&
              same(sm, 0, "run_high", base.i_high + 1) && same(sm, 0, "bow_low", lo.peak_max) &&
              same(sm, 0, "bow_high", up.peak_max) && same(sm, 0, "time_min", base.t_peak_min) &&
              same(sm, 0, "time_max", base.t_peak_max) && same(sm, 0, "unbalance_high", up.unbalance_peak));
    const Table ru = read_csv(b + "_runup.csv"), out = read_csv(b + ".csv");
    ok = ru.rows.size() == 30 && out.rows.size() == 30 && ru.cols.size() == 2 + 3 * 5;
    for (int k = 0; k < 30 && ok; ++k) {
        const ThermalRun& c1 = base.runs[base.center[1]].r;
        ok = same(ru, k, "speed", up.response.speed[k]) &&
             same(ru, k, "UPPER.amplitude_max", up.amp.row(k).maxCoeff()) &&
             same(ru, k, "UPPER.relative_max", up.amp_rel.row(k).maxCoeff()) &&
             same(ru, k, "STAGNANT_CAP.CENTER.amplitude_max", c1.amp.row(k).maxCoeff()) &&
             same(ru, k, "UPPER.amplitude.END", up.amp(k, nn - 1));
    }
    check("response of the bowed rotor: largest amplitude, amplitude relative to the bow and at the clearances", ok);
    const Table rt = read_csv(b + "_restart.csv");
    ok = rt.rows.size() == base.runup_runs.size() && rt.rows.size() == 3 && rt.rows[0][0] == "UPPER" &&
         rt.rows[1][0] == "CELLULAR.CENTER" && rt.rows[2][0] == "STAGNANT_CAP.CENTER";
    for (size_t i = 0; i < rt.rows.size() && ok; ++i) {
        const ThermalRun& q = base.runs[base.runup_runs[i]].r;
        int k = 0;
        const double top = q.amp.rowwise().maxCoeff().maxCoeff(&k);
        ok = same(rt, i, "time", base.t_restart) && same(rt, i, "bow", q.bow_restart) &&
             same(rt, i, "amplitude_max", top) && same(rt, i, "speed", up.response.speed[k]);
    }
    check("restart: the bow of the three runs at the restart time, their largest amplitude and its speed", ok);
    const Table sp = read_csv(b + "_samples.csv"), st = read_csv(b + "_statistics.csv"),
                pc = read_csv(b + "_percentiles.csv");
    const StudyResult full = run_study(s, d.thermal, d.analyses[0].thermal, d.analyses[0].study, {}, {}, 2);
    ok = sp.rows.size() == 32 && sp.cols.size() == 4 + N_STUDY_INPUTS + 2 && st.rows.size() == N_STUDY_INPUTS + 2 &&
         pc.rows.size() == 7;
    for (size_t i = 0; i < sp.rows.size() && ok; ++i)
        ok = sp.rows[i][1] == study_form_name(full.samples[i].form) && same(sp, i, "bow_peak", full.samples[i].peak) &&
             same(sp, i, "time", full.samples[i].t_peak) && same(sp, i, "u.SCALE", full.samples[i].u[IN_SCALE]) &&
             same(sp, i, "flow_form", full.samples[i].uu[N_STUDY_INPUTS]) &&
             same(sp, i, "dummy", full.samples[i].uu[N_STUDY_INPUTS + 1]);
    for (size_t i = 0; i < st.rows.size() && ok; ++i)
        ok = st.rows[i][0] == full.statistics[i].name && same(st, i, "spearman_bow", full.statistics[i].spearman_bow) &&
             same(st, i, "first_order_time", full.statistics[i].first_order_time);
    for (size_t i = 0; i < pc.rows.size() && ok; ++i)
        ok = same(pc, i, "percent", full.percent[i]) && same(pc, i, "bow_peak", full.percentile[i]);
    check("samples, statistics and percentiles", ok);
    // single runs with regions
    const LatAnalysis& au = d.analyses.at(1);
    const LatAnalysis& af = d.analyses.at(2);
    check("positions and form of a single run read: upper estimate with two inputs away from their values",
          au.thermal.form == FORM_STAGNANT_CAP && au.thermal.point[IN_FIRST_HARMONIC] == 1.0 &&
              au.thermal.point[IN_EMISSIVITY] == -0.5 && au.thermal.point[IN_SCALE] == 0.0 && af.thermal.form == -1);
    const ThermalRun r1 =
        run_thermal(s, study_deck(d.thermal, FORM_STAGNANT_CAP, au.thermal.point), au.thermal, {}, {});
    const ThermalRun r2 = run_thermal(s, study_deck(d.thermal, FORM_CELLULAR, StudyPoint{}), af.thermal, {}, {});
    const Table s1 = read_csv(opt.outdir + "/UPPER_summary.csv"), s2 = read_csv(opt.outdir + "/FIRST_summary.csv");
    check("single runs with regions: the given form and positions; without them the first form at the values",
          same(s1, 0, "bow_peak", r1.peak_max) && same(s2, 0, "bow_peak", r2.peak_max) && r1.peak_max != r2.peak_max);
    const std::string log = read_text(opt.outdir + "/log.txt");
    check("the log names the derived model data, the regions, the forms and the notes on the validity",
          log.find("thermal material STEEL: values of the class STEEL") != std::string::npos &&
              log.find("core radius 0.02 on x = 0.1 to 0.12") != std::string::npos &&
              log.find("film regions: 3, cavities: 1; flow forms CELLULAR, STAGNANT_CAP") != std::string::npos &&
              log.find("no film region on x = 0.1 to 0.12") != std::string::npos &&
              log.find("films of the regions for the flow form STAGNANT_CAP") != std::string::npos &&
              log.find("32 samples") != std::string::npos);
}

// ------------------------------------------------------------------------------------------------- (9) errors
static void case_errors() {
    std::printf("errors of decks with regions\n");
    const std::string text = read_text(g_tests + "/decks/thermal_regions.rdk");
    const size_t i0 = text.find("@THERMAL_MODEL_DEFINITION"), i1 = text.find("@REGION_DEFINITION");
    const std::string lateral = text.substr(0, i0), model = text.substr(i0, i1 - i0);
    const std::string m0 = model.substr(0, model.rfind('}'));  // the model without its closing brace
    std::string m1 = m0;                                       // and without the detection of the core radii
    m1.erase(m1.find("@CORE_DETECTION"), std::string("@CORE_DETECTION {1.5, 0.5}").size());
    auto reg = [](const std::string& body) { return "@REGION_DEFINITION { @REGION_NAME {A} { " + body + " } }\n"; };
    const std::string still = reg("@SITUATION {STILL_AIR}");
    const std::string ann = "@SITUATION {SEALED_ANNULUS} @CASING_DIAMETER {0.2} ";
    const std::string film = "@FILM_DEFINITION { @FILM_NAME {F} { @COEFFICIENT {20} } }\n";
    const std::string an = "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {S} { @ANALYSIS_TYPE {THERMAL_STUDY}\n"
                           "    @END_TIME {100} @TIME_STEP {10} ";
    const std::string bow = "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {S} { @ANALYSIS_TYPE {THERMAL_BOW}\n"
                            "    @END_TIME {100} @TIME_STEP {10} ";
    const std::string bad[] = {
        model + reg("@SPAN {0, 0.1}"),
        model + reg("@SITUATION {VACUUM}"),
        model + reg("@SITUATION {SEALED_ANNULUS}"),
        model + reg("@SITUATION {SEALED_ANNULUS} @CASING_DIAMETER {0.05}"),
        model + reg("@SITUATION {STILL_AIR} @SPAN {0.5, 0.6}"),
        model + reg(ann + "@DRAFT {0.5}"),
        model + reg(ann + "@DRAFT_GAIN {1.5}"),
        model + reg(ann + "@CASING_TEMPERATURE {100} @CASING_RATIO {0.5}"),
        model + reg(ann + "@CASING_RATIO {1.5}"),
        model + reg(ann + "@RANGE {SPEED, 0, 1}"),
        model + reg(ann + "@RANGE {SCALE, 0.5}"),
        model + reg(ann + "@RANGE {SCALE, 0.5, 2} @RANGE {SCALE, 0.4, 3}"),
        model + reg(ann + "@RANGE {CAVITY_EMISSIVITY, 0.2, 0.9}"),
        model + reg(ann + "@CASING_TEMPERATURE {100} @RANGE {CASING_RATIO, 0.5, 1}"),
        model + reg("@SITUATION {STILL_AIR} @RANGE {DRAFT, 0, 1}"),
        model + reg(ann + "@ROTOR_EMISSIVITY {1.2}"),
        model + reg(ann + "@FLOW_FORM {LAMINAR}"),
        model + reg(ann + "@NETWORK {MESH}"),
        model + reg("@SITUATION {STILL_AIR} @CASING_DIAMETER {0.2}"),
        model + reg("@SITUATION {CAVITY} @EMISSIVITY {0}"),
        model + "@REGION_DEFINITION { @REGION_NAME {A} { @SITUATION {STILL_AIR} }\n"
                "    @REGION_NAME {A} { @SITUATION {STILL_AIR} } }\n",
        model + "@REGION_DEFINITION { @REGION_NAME {A} { @SITUATION {CAVITY} }\n"
                "    @REGION_NAME {A} { @SITUATION {CAVITY} } }\n",
        model + "@FILM_DEFINITION { @FILM_NAME {A} { @COEFFICIENT {20} } }\n" + still,
        still,
        model,
        model + film + an + "} }",
        model + still + an + "@FIELD_TIMES {50} } }",
        model + still + an + "@RUNS {ALL} } }",
        model + still + an + "@SAMPLES {4} } }",
        model + still + an + "@SEED {3} } }",
        model + still + an + "@SAMPLES {32} @SEED {-1} } }",
        model + still + an + "@FLOW_FORM {CELLULAR} } }",
        model + film + bow + "@FLOW_FORM {CELLULAR} } }",
        model + film + bow + "@INPUT_POSITION {SCALE, 1} } }",
        model + still + bow + "@FLOW_FORM {CELLULAR} } }",
        model + reg(ann + "@FLOW_FORM {CELLULAR}") + bow + "@FLOW_FORM {STAGNANT_CAP} } }",
        model + reg(ann) + bow + "@FLOW_FORM {GAS_NODE} } }",
        model + reg(ann) + bow + "@INPUT_POSITION {SCALE, 2} } }",
        model + reg(ann) + bow + "@INPUT_POSITION {SPEED, 0} } }",
        model + reg(ann) + bow + "@INPUT_POSITION {SCALE, 0.5} @INPUT_POSITION {SCALE, 1} } }",
        model + reg(ann) + bow + "@INPUT_POSITION {SCALE} } }",
        m0 + "@CORE_RADIUS {0.10, 0.12, 0.02} }\n" + still,
        m1 + "@CORE_RADIUS {0.05, 0.12, 0.01} }\n" + still,
        m1 + "@CORE_DETECTION {0.9, 0.5} }\n" + still,
        m1 + "@CORE_DETECTION {1.5} }\n" + still,
        m1 + "@CORE_DETECTION {1.5, 0} }\n" + still,
        m0 + "@MATERIAL_FROM_SHAFT {NO} }\n" + still,
        m0 + "@MATERIAL {STEEL} }\n" + still,
        m0 + "@MATERIAL_SPAN {0, 0.42, STEEL} }\n" + still,
        "@THERMAL_MATERIAL_DEFINITION { @THERMAL_MATERIAL_NAME {S} { @CLASS {BRASS} } }\n" + model + still,
        "@THERMAL_MATERIAL_DEFINITION { @THERMAL_MATERIAL_NAME {S} { @CLASS {AUTO} } }\n" + model + still,
        "@THERMAL_MATERIAL_DEFINITION { @THERMAL_MATERIAL_NAME {S} { @CLASS {STEEL} @EMISSIVITY {0} } }\n" + model +
            still,
        "@THERMAL_MATERIAL_DEFINITION { @THERMAL_MATERIAL_NAME {S} { @CLASS {STEEL} } }\n" + m0 +
            "@MATERIAL_FROM_SHAFT {YES} @MATERIAL {S} }\n" + still};
    int errs = 0;
    const int nbad = int(sizeof bad / sizeof bad[0]);
    for (const std::string& t : bad) {
        try {
            deck::build_lateral(deck::parse_text(lateral + t, "bad.rdk"));
            std::printf("   no error for: %s\n", t.c_str());
        } catch (const std::exception& e) {
            const bool located = std::string(e.what()).rfind("bad.rdk:", 0) == 0;
            errs += located;
            std::printf("   %s%s\n", located ? "" : "NO LOCATION: ", e.what());
        }
    }
    check("malformed regions, cavities, model keywords and study analyses rejected, the message starting with file "
          "and line", errs == nbad);
    // decks that are accepted
    bool ok = true;
    try {
        const deck::LatDeck a = deck::build_lateral(deck::parse_text(lateral + model + still, "ok.rdk"));
        const deck::LatDeck b = deck::build_lateral(deck::parse_text(
            lateral + model + reg("@SITUATION {OPEN_GAS_PATH} @CASING_DIAMETER {0.2} @NETWORK {GAS_NODE}") + an + "} }",
            "ok.rdk"));
        const deck::ThermalRegion& r = b.thermal.regions.at(0);
        ok = a.thermal.regions.size() == 1 && deck::study_forms(a.thermal) == std::vector<int>{FORM_STILL_AIR} &&
             deck::study_forms(b.thermal) == std::vector<int>{FORM_GAS_NODE} && r.draft == 0.93 && r.o1 == 1.0 &&
             r.wall == 0.003 && r.casing_k == 15.0 && r.casing_rho_c == 4.0e6 && r.capacity_factor == 1.0 &&
             r.casing_ratio == 0.8 && r.h_amb == 10.0 && r.ext_h1h0 == -0.37 && r.draft_gain == 1.5 &&
             r.scale == 1.0 && r.ratio == 1.4 && r.eps_casing == 0.8 && std::isnan(r.h1h0) && r.casing_still_air &&
             b.thermal.T_amb == 25.0 && b.analyses.at(0).study.samples == 0 &&
             b.analyses.at(0).study.runs == deck::StudyOptions::CORNERS;
    } catch (const std::exception& e) {
        std::printf("   %s\n", e.what());
        ok = false;
    }
    check("defaults of a region: draft 0.93 for an open gas path, deposit 1, wall of 3 mm, casing ratio 0.8, loss "
          "coefficient 10, no samples", ok);
}

int main(int argc, char** argv) {
    rd::start_process();
    if (argc > 1) g_tests = argv[1];
    if (argc > 2) g_out = argv[2];
    const auto t0 = std::chrono::steady_clock::now();
    std::printf("t_study: tests in %s, result files in %s\n", g_tests.c_str(), g_out.c_str());
    try {
        const Reference ref(g_tests + "/ref_study.txt");
        const deck::LatDeck d = deck::build_lateral(deck::parse_file(g_tests + "/decks/thermal_regions.rdk"));
        const lat::System s(d.model);
        deck::StudyResult base;
        case_ranges(d);
        case_sampling(ref);
        case_features(ref);
        case_films(d, s);
        case_study(d, s, base);
        case_samples(d, s, base);
        case_shaft(d, s);
        case_files(d, s, base);
        case_errors();
    } catch (const std::exception& e) {
        std::printf("exception: %s\n", e.what());
        all_ok = false;
    }
    std::printf("%.1f s\n%s\n", std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(),
                all_ok ? "ALL CHECKS PASSED" : "SOME CHECKS FAILED");
    return all_ok ? 0 : 1;
}
