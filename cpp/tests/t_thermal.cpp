// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026 RotorDyn Studio contributors
//
// t_thermal.cpp - thermal model of a rotor at rest and its thermal bow (src/thermal, src/lat/bow, src/deck/thermal).
//
//   (1) routines against values of a separate Python implementation of the thermal and the lateral model, which is not
//       part of this distribution (tests/ref_thermal.txt; below: the Python model): the air model, the correlations of
//       the horizontal cylinder and of the annulus, the distributions around the circumference, the radiation factors
//       and the coupling of the harmonics;
//   (2) the bow functions of the lateral model against the Python model for two rotors that turn in opposite
//       directions: curvature load, static bow, equivalent unbalance, rotating force, response of the bowed rotor with
//       unbalances, response relative to the bow, clearance margins;
//   (3) closed forms: the cooling of the mean temperature with the implicit Euler method, the steady first harmonic
//       of a hollow shaft with its curvature and bow on two supports (levels 1 and 2), the steady radial conduction
//       of a hollow cylinder, the decay of the first harmonic of a solid cylinder, the conservation of the heat
//       content with lumped nodes and radiation, and the geometry of the stepped mesh;
//   (4) five decks against the Python model: level 1 with lumped nodes, links, a source and the response of the bowed
//       rotor; level 2 with properties that depend on temperature, three harmonics, still air, an annulus with a gas
//       node and radiation across the bore; annulus rings with end faces, a draft and linings on levels 2 and 1, with
//       the steady state; one run of a study with a mesh given node by node, two materials, a material zone and the
//       steady field of the running machine as the initial state;
//   (5) the result files of the deck driver hold the numbers of the functions;
//   (6) errors of thermal decks.
//
// Each comparison prints the difference it measured. The tolerances are 10 to 50 times the differences measured when
// the test was written.
//
//   t_thermal [folder of the tests] [folder for result files]
//   (defaults tests and build/t_thermal; run from the folder cpp)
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
#include "thermal/bow.hpp"

using namespace rd;
typedef std::complex<double> cplx;
typedef std::vector<double> Vd;
typedef thermal::Vec Vec;

static bool all_ok = true;
static std::string g_tests = "tests", g_out = "build/t_thermal";
static const double kRpm = rd::kPi / 30.0, kDeg = rd::kPi / 180.0;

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
            if (x.size() != n) throw std::runtime_error("reference file: wrong count in " + name);
        }
    }
    bool has(const std::string& name) const { return v.count(name) > 0; }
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

// ------------------------------------------------------------------------------------------------- differences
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
static Vd flat(const Eigen::MatrixXcd& m) {
    Vd v;
    for (int i = 0; i < m.rows(); ++i)
        for (int j = 0; j < m.cols(); ++j) {
            v.push_back(m(i, j).real());
            v.push_back(m(i, j).imag());
        }
    return v;
}
static Vd flat(const Eigen::VectorXd& m) { return Vd(m.data(), m.data() + m.size()); }
static Vd flat(const Eigen::VectorXcd& m) {
    Vd v;
    for (int i = 0; i < m.size(); ++i) {
        v.push_back(m(i).real());
        v.push_back(m(i).imag());
    }
    return v;
}
static void append(Vd& v, const Vd& a) { v.insert(v.end(), a.begin(), a.end()); }

// ------------------------------------------------------------------------------------------------- (1) routines
static void case_routines(const Reference& ref) {
    std::printf("routines against the Python model\n");
    using namespace thermal;
    const Air air;
    {
        const Vd& T = ref("air.T");
        Vd rho, mu, k, cp, nu, al, Pr, be, Ra;
        for (double t : T) {
            const Air::Props p = air.props(t);
            rho.push_back(p.rho), mu.push_back(p.mu), k.push_back(p.k), cp.push_back(p.cp), nu.push_back(p.nu);
            al.push_back(p.alpha), Pr.push_back(p.Pr), be.push_back(p.beta);
            Air::Props q;
            Ra.push_back(air.rayleigh(-35.0, 0.12, t, q));
        }
        double d = 0.0;
        for (const auto& kv : std::map<std::string, Vd>{{"rho", rho}, {"mu", mu}, {"k", k}, {"cp", cp}, {"nu", nu},
                                                         {"alpha", al}, {"Pr", Pr}, {"beta", be}, {"rayleigh", Ra}})
            d = std::max(d, diff(kv.second, ref("air." + kv.first)));
        within("properties of air and the Rayleigh number at five temperatures", d, 1e-13);
    }
    {
        const Vd& Ra = ref("cyl.Ra");
        Vd cc, lam, mo;
        for (double r : Ra) {
            cc.push_back(cor::churchill_chu(r, 0.71));
            lam.push_back(cor::churchill_chu_laminar(r, 0.71));
            mo.push_back(cor::morgan(r));
        }
        within("mean Nusselt numbers of a horizontal cylinder: Churchill and Chu (two forms) and Morgan",
               std::max({diff(cc, ref("cyl.churchill_chu")), diff(lam, ref("cyl.churchill_chu_laminar")),
                         diff(mo, ref("cyl.morgan"))}),
               1e-13);
        const Vd& c = ref("cylh.cases");
        double d = 0.0;
        const char* names[] = {"churchill_chu", "kuehn_goldstein", "morgan"};
        for (int ic = 0; ic < 3; ++ic) {
            Vd got;
            for (size_t i = 0; i < c.size(); i += 3) {
                cor::CylinderInfo info;
                const double h = cor::cylinder_h(c[i], c[i + 1], c[i + 2], air, cor::Correlation(ic), &info);
                append(got, {h, info.Ra, info.Nu, info.Pr, info.k});
            }
            d = std::max(d, diff(got, ref(std::string("cylh.") + names[ic])));
        }
        within("film coefficient of a cylinder in still air with three correlations, hot, cold and without a "
               "temperature difference",
               d, 1e-12);
    }
    {
        const Vd& th = ref("local.theta");
        Vd layer, pw, hs, f23, fc, f20, ev;
        Vec a(4);
        a << 1.0, -0.3, 0.2, 0.05;
        for (double t : th) {
            layer.push_back(cor::local_laminar_layer(t));
            pw.push_back(cor::local_piecewise(t, 1.4));
            hs.push_back(cor::local_half_sine(t, 2.0));
            f23.push_back(cor::draft_weight(cor::DRAFT_FAHY2023, t));
            fc.push_back(cor::draft_weight(cor::DRAFT_COS, t));
            f20.push_back(cor::draft_weight(cor::DRAFT_FAHY2020, t));
            ev.push_back(cor::eval_harmonics(a, t));
        }
        within("local distributions around the circumference (laminar layer, piecewise, half sine) and the series",
               std::max({diff(layer, ref("local.layer")), diff(pw, ref("local.piecewise")),
                         diff(hs, ref("local.half_sine")), diff(ev, ref("harmonics.eval"))}),
               1e-12);
        within("share of the exchange that goes to the draft, three forms",
               std::max({diff(f23, ref("draft.fahy2023")), diff(fc, ref("draft.cos")),
                         diff(f20, ref("draft.fahy2020"))}),
               1e-13);
        double d = 0.0;
        const char* names[] = {"uniform", "piecewise", "half_sine", "layer"};
        for (int i = 0; i < 4; ++i)
            d = std::max(d, diff(flat(cor::film_harmonics(3.0, cor::Distribution(i), 1.7, 3)),
                                 ref(std::string("harmonics.") + names[i])));
        d = std::max(d, diff(flat(cor::cos_harmonics(
                                 [](double t) {
                                     return 1.0 + 0.5 * std::cos(t) - 0.2 * std::cos(3 * t) + 0.1 * std::sin(t / 2);
                                 },
                                 4)),
                             ref("harmonics.cos")));
        d = std::max(d, diff(flat(cor::samples_to_harmonics(ref("samples.values"), 6)), ref("samples.harmonics")));
        within("harmonics of the four distributions, of a function and of samples at equal angles", d, 1e-12);
        Vd k80, ki, ko;
        for (double r : ref("kg1980.Ra")) append(k80, flat(cor::kg1980_harmonics(r, 3)));
        for (double r : ref("kg1976.Ra")) {
            append(ki, flat(cor::kg1976_inner_harmonics(r, 2)));
            append(ko, flat(cor::kg1976_inner_harmonics(r, 2, true)));
        }
        within("harmonics from the tables of local Nusselt numbers: isolated cylinder, inner and outer wall of an "
               "annulus",
               std::max({diff(k80, ref("kg1980.harmonics")), diff(ki, ref("kg1976.inner")),
                         diff(ko, ref("kg1976.outer"))}),
               1e-12);
    }
    {
        const Vd& c = ref("kg.cases");
        Vd def, nof, lit, ni, no, non;
        for (size_t i = 0; i < c.size(); i += 3) {
            for (int v = 0; v < 3; ++v) {
                const cor::KG r = cor::kuehn_goldstein(c[i], c[i + 1], c[i + 2], v != 1, 1e-12, v == 2);
                append(v == 0 ? def : v == 1 ? nof : lit, {r.Nu_i, r.Nu_o, r.phi, r.Nu_conv, r.Nu_cond, r.Nu, r.keq});
            }
            double layer = 0.0;
            const double a = cor::kg_nu_inner(c[i], c[i + 1], &layer);
            append(ni, {a, layer});
            const double b = cor::kg_nu_outer(c[i], c[i + 1], true, &layer);
            append(no, {b, layer});
            const double b2 = cor::kg_nu_outer(c[i], c[i + 1], false, &layer);
            append(non, {b2, layer});
        }
        within("correlating equations of Kuehn and Goldstein for an annulus, three variants, and the wall numbers",
               std::max({diff(def, ref("kg.default")), diff(nof, ref("kg.no_factor")), diff(lit, ref("kg.literal")),
                         diff(ni, ref("kg.nu_inner")), diff(no, ref("kg.nu_outer")),
                         diff(non, ref("kg.nu_outer_no_factor"))}),
               1e-11);
        const Vd& a = ref("annulus.cases");
        Vd films, nofac;
        for (size_t i = 0; i < a.size(); i += 4) {
            const cor::AnnulusFilms r = cor::annulus_films(a[i], a[i + 1], a[i + 2], a[i + 3], air);
            append(films, {r.h_i, r.h_o, r.T_b, r.keq, r.Ra_Di, r.q_lin, r.Nu, r.Pr});
            if (i < 8) {
                const cor::AnnulusFilms q = cor::annulus_films(a[i], a[i + 1], a[i + 2], a[i + 3], air, G0, false);
                append(nofac, {q.h_i, q.h_o, q.T_b});
            }
        }
        // each value against its own size: the heat flow of the nearly equal walls is small beside the others
        const Vd& fr = ref("annulus.films");
        double d = films.size() == fr.size() ? 0.0 : 1e300;
        for (size_t i = 0; i < fr.size() && d < 1e300; ++i)
            d = std::max(d, std::fabs(films[i] - fr[i]) / std::max(std::fabs(fr[i]), 1e-3));
        within("film coefficients of the two walls of an annulus: hot rotor, hot casing, equal and nearly equal "
               "temperatures",
               std::max(d, diff(nofac, ref("annulus.films_no_factor"))), 1e-10);
    }
    {
        Vd ce = {cor::concentric_exchange(0.9, 0.5, 0.3, 0.4), cor::concentric_exchange(0.3, 0.95, 0.1, 0.5)};
        Vd cav;
        for (double e : {1.0, 0.8, 0.3})
            for (int n = 0; n < 4; ++n) cav.push_back(cor::cavity_mode_factor(e, n));
        const Vd &g = ref("rad.geometry"), &vf = ref("rad.view"), &eps = ref("rad.eps");
        const cor::EndExchange ex = cor::annulus_end_exchange(eps[0], eps[1], eps[2], g[0], g[1], g[2], vf[0], vf[1]);
        Eigen::MatrixXd F = ex.F;
        Vec A = ex.A, e3(3);
        e3 << eps[0], eps[1], eps[2];
        const Eigen::MatrixXd S = cor::exchange_areas(A, e3, F);
        within("grey-body factors: concentric cylinders, harmonics of a cavity, enclosure of an annulus with end "
               "faces (view factors, areas, exchange areas)",
               std::max({diff(ce, ref("rad.concentric")), diff(cav, ref("rad.cavity")), diff(flat(F), ref("rad.F")),
                         diff(flat(A), ref("rad.A")), diff(flat(S), ref("rad.S")),
                         diff({ex.io, ex.ie, ex.oe}, ref("rad.end"))}),
               1e-12);
        within("closed-form view factor of coaxial cylinders of equal length",
               diff({cor::howell_cylinder_to_coaxial(g[0], g[1], g[2]), cor::howell_cylinder_to_coaxial(0.1, 0.3, 2.0)},
                    ref("rad.howell")),
               1e-12);
        // the view factors of the reference come from a count of rays; the closed form is within the error of it
        const double howell = cor::howell_cylinder_to_coaxial(g[0], g[1], g[2]) * g[1] / g[0];
        within("the counted view factor from the rotor to the casing against the closed form",
               std::fabs(vf[0] - howell) / howell, 5e-3);
    }
    {
        Vd g, w;
        for (int m = 0; m < 4; ++m)
            for (int n = 0; n < 4; ++n)
                for (int p = 0; p < 4; ++p) g.push_back(thermal::g3(m, n, p));
        for (int n = 0; n < 5; ++n) w.push_back(thermal::weight(n));
        Vec h4(4), h2(2);
        h4 << 3.0, -1.2, 0.4, 0.1;
        h2 << 3.0, -1.2;
        Vec x0(2), x1(2), val(2);
        x0 << 0, 1;
        x1 << 1, 3;
        val << 2.0, 4.0;
        within("coupling of three harmonics, blocks of a film with harmonics, means of a function constant in cells",
               std::max({diff(g, ref("net.g3")), diff(w, ref("net.weight")),
                         diff(flat(thermal::film_blocks(h4, 3)), ref("net.blocks")),
                         diff(flat(thermal::film_blocks(h2, 2)), ref("net.blocks_short")),
                         diff(flat(thermal::piecewise_means(x0, x1, val, {0, 0.5, 2, 3})), ref("bow.means"))}),
               1e-14);
        const thermal::Prop table({0.0, 100.0, 300.0}, {1.0, 3.0, 2.0});
        check("a tabulated property: linear between the entries, constant outside, and a constant one",
              table(-5.0) == 1.0 && table(50.0) == 2.0 && table(200.0) == 2.5 && table(400.0) == 2.0 &&
                  thermal::Prop(7.0)(123.0) == 7.0 && !table.constant() && thermal::Prop(7.0).constant());
    }
}

// ------------------------------------------------------------------------------------------------- (2) bow of the beam
static std::vector<int> unbalances(const lat::Model& m, std::initializer_list<const char*> names) {
    std::vector<int> out;
    for (const char* n : names) {
        int found = -1;
        for (size_t i = 0; i < m.unbalances.size(); ++i)
            if (m.unbalances[i].name == n) found = int(i);
        if (found < 0) throw std::runtime_error(std::string("no unbalance ") + n);
        out.push_back(found);
    }
    return out;
}

static void case_lateral(const Reference& ref, const deck::LatDeck& d) {
    std::printf("bow functions of the lateral model against the Python model (two rotors turning in opposite "
                "directions)\n");
    const lat::System s(d.model);
    const int in = s.body("INNER"), ou = s.body("OUTER");
    within("bending stiffness of the elements and lateral mass of the nodes of both rotors",
           std::max({diff(lat::element_EI(s, in), ref("lat.EI.INNER")),
                     diff(lat::element_EI(s, ou), ref("lat.EI.OUTER")),
                     diff(lat::lumped_masses(s, in), ref("lat.mass.INNER")),
                     diff(lat::lumped_masses(s, ou), ref("lat.mass.OUTER"))}),
           1e-13);
    const Eigen::VectorXd f = lat::curvature_load(s, in, ref("lat.kappa_y"), ref("lat.kappa_z"));
    within("load of a curvature in two planes", diff(flat(f), ref("lat.f")), 1e-14);
    const Eigen::VectorXd q0 = lat::static_solve(s, f), q1 = lat::static_solve(s, f, 6000.0 * kRpm);
    within("static bow on the supports at rest and at a speed (bearing tables)",
           std::max(diff(flat(q0), ref("lat.q_rest")), diff(flat(q1), ref("lat.q_speed"))), 1e-9);
    {
        const lat::EquivalentUnbalance eq = lat::equivalent_unbalance(s, q0, in);
        Vd got;
        for (const cplx& u : eq.U) got.push_back(u.real());
        for (const cplx& u : eq.U) got.push_back(u.imag());
        append(got, {eq.U_total.real(), eq.U_total.imag(), eq.U_abs_sum});
        within("unbalance distribution equivalent to the bow", diff(got, ref("lat.equivalent")), 1e-9);
    }
    double ratio = 0.0;
    const Eigen::VectorXcd F = lat::bow_force(s, f, 25.0 * kDeg, ratio);
    const Vd ky_none;
    const Eigen::VectorXd f2 = lat::curvature_load(s, ou, ky_none, ref("lat.kappa_outer"));
    double ratio2 = 0.0;
    const Eigen::VectorXcd F2 = lat::bow_force(s, f2, -40.0 * kDeg, ratio2);
    within("rotating force of the bow with a phase, forward and for the rotor that turns the other way",
           std::max(diff(flat(F), ref("lat.force")), diff(flat(F2), ref("lat.force_outer"))), 1e-14);
    check("speed ratios of the bowed rotors (1 and -1.5)",
          ratio == ref("lat.ratio")[0] && ratio2 == ref("lat.ratio_outer")[0]);
    Vd speeds;
    for (double r : ref("lat.rpm")) speeds.push_back(r * kRpm);
    const lat::Response resp =
        lat::bow_response(s, speeds, f, 25.0 * kDeg, unbalances(d.model, {"u_in1", "u_in2"}));
    within("response of the bowed rotor with two unbalances at rest and at two speeds",
           diff(flat(resp.Q), ref("lat.response")), 1e-9);
    const lat::Response alone = lat::bow_response(s, speeds, f), other = lat::bow_response(s, speeds, f2, -40.0 * kDeg);
    within("response to the bow alone; response of the rotor that turns the other way",
           std::max(diff(flat(alone.Q), ref("lat.response_bow_only")), diff(flat(other.Q), ref("lat.response_outer"))),
           1e-9);
    within("response relative to the rotating bow",
           diff(flat(lat::relative_response(resp, q0, 25.0 * kDeg)), ref("lat.relative")), 1e-9);
    {
        const std::vector<int>& nodes = s.body_nodes[in];
        Vd v, w;
        for (int n : nodes) {
            v.push_back(q0(lat::NDOF * n));
            w.push_back(q0(lat::NDOF * n + 1));
        }
        const Vd& c = ref("lat.clearances");
        std::vector<lat::Clearance> cl;
        const char* names[] = {"A", "B", "C"};
        for (int i = 0; i < 3; ++i) cl.push_back({names[i], c[2 * i], c[2 * i + 1]});
        Vd got;
        for (const lat::Margin& g : lat::clearance_margins(s.body_x[in], v, w, cl))
            append(got, {double(g.name[0] - 'A'), g.bow, g.margin, g.ratio});
        within("clearance margins, the smallest first; a station beyond the end of the shaft",
               diff(got, ref("lat.margins")), 1e-9);
    }
    bool refused = false;
    try {
        lat::Model m2 = d.model;
        m2.links.clear();
        lat::static_solve(lat::System(m2), Eigen::VectorXd::Zero(lat::System(m2).n));
    } catch (const std::exception&) {
        refused = true;
    }
    check("a model without supports has no static bow: the solver refuses it", refused);
}

// ------------------------------------------------------------------------------------------------- (3) closed forms
static thermal::Material steel() {
    thermal::Material m;
    m.name = "steel";
    m.k = 25.0, m.rho = 7800.0, m.cp = 500.0, m.alpha = 1.2e-5, m.E = 2.0e11;
    return m;
}
static thermal::Where on(thermal::Where::Surface s) {
    thermal::Where w;
    w.surface = s;
    return w;
}

// rotor on two stiff isotropic supports, turning forward or backward: where its bow is at the time 0 and a quarter
// period later
static void case_direction() {
    std::printf("bowed rotor on two supports, turning forward and backward\n");
    std::string text;
    {
        std::ifstream file(g_tests + "/decks/thermal_closed.rdk");
        std::stringstream ss;
        ss << file.rdbuf();
        text = ss.str();
    }
    const std::string forward = "@SPEED_RATIO {1.0}";
    const size_t at = text.find(forward);
    check("the deck of the closed forms has a rotor with the speed ratio 1", at != std::string::npos);
    if (at == std::string::npos) return;
    double rest = 0.0, quarter = 0.0, turned = 0.0, rel = 0.0;
    for (double sgn : {1.0, -1.0}) {
        std::string t = text;
        if (sgn < 0.0) t.replace(at, forward.size(), "@SPEED_RATIO {-1.0}");
        const deck::LatDeck d = deck::build_lateral(deck::parse_text(t, "closed.rdk"));
        const lat::System s(d.model);
        const int b = s.body("ROT"), ne = int(s.body_nodes[b].size()) - 1;
        Vd ky(ne), kz(ne);  // a bow in two planes
        for (int e = 0; e < ne; ++e) ky[e] = 2.0e-4 * (e + 1) / ne, kz[e] = -1.0e-3;
        const Eigen::VectorXd f = lat::curvature_load(s, b, ky, kz), q = lat::static_solve(s, f);
        const double big = q.cwiseAbs().maxCoeff(), ph = 35.0 * kDeg;
        const lat::Response r0 = lat::bow_response(s, {0.0}, f), rp = lat::bow_response(s, {0.0}, f, ph);
        // the motion is Re(Q e^(i w t)): Re Q at the time 0 and -Im Q a quarter period later
        Eigen::VectorXd q4(q.size()), qp(q.size());
        for (int i = 0; i + 1 < int(q.size()); i += 2) {  // pairs (v, w) and (slopes)
            q4(i) = -sgn * q(i + 1), q4(i + 1) = sgn * q(i);
            qp(i) = std::cos(ph) * q(i) - sgn * std::sin(ph) * q(i + 1);
            qp(i + 1) = sgn * std::sin(ph) * q(i) + std::cos(ph) * q(i + 1);
        }
        rest = std::max(rest, (r0.Q.row(0).real().transpose() - q).cwiseAbs().maxCoeff() / big);
        quarter = std::max(quarter, (-r0.Q.row(0).imag().transpose() - q4).cwiseAbs().maxCoeff() / big);
        turned = std::max(turned, (rp.Q.row(0).real().transpose() - qp).cwiseAbs().maxCoeff() / big);
        rel = std::max(rel, lat::relative_response(rp, q, ph, sgn).row(0).cwiseAbs().maxCoeff() / big);
    }
    within("at the time 0 the bow is where it is at rest", rest, 1e-9);
    within("a quarter period later it has turned by a quarter turn in the direction of rotation", quarter, 1e-9);
    within("a phase turns the bow in the direction of rotation", turned, 1e-9);
    within("at rest the response relative to the turning bow vanishes", rel, 1e-9);
}

static void case_closed() {
    std::printf("closed forms\n");
    using namespace thermal;
    const Material mat = steel();
    const double R = 0.03, Ri = 0.015, h = 50.0, Tb = 50.0, k = 25.0, alpha = 1.2e-5;
    // hollow shaft on two supports, uniform film, sink warmer at the top by Tb cos(theta)
    const double C = h * Tb / (h * (R + Ri * Ri / R) + k * (1.0 - Ri * Ri / (R * R)));
    const double T1 = C * (R + Ri * Ri / R), kap = alpha * C * (1.0 + 2.0 * Ri * Ri / (R * R + Ri * Ri));
    const std::vector<deck::Block> blocks = deck::parse_file(g_tests + "/decks/thermal_closed.rdk");
    double coarse = 0.0;  // largest error of level 2 with cells of twice the size
    for (int run = 0; run < 3; ++run) {
        const int level = run == 0 ? 1 : 2;
        std::map<std::string, double> over = {{"LEVEL", double(level)}};
        if (level == 2) over["CELL"] = run == 1 ? 0.01 : 0.005, over["RADIAL"] = run == 1 ? 0.005 : 0.0025;
        const deck::LatDeck d = deck::build_lateral(blocks, over);
        const lat::System s(d.model);
        const deck::ThermalRun r = deck::run_thermal(s, d.thermal, d.analyses.at(1).thermal, {}, {});
        double dk = 0.0, dt = 0.0;
        for (int e = 0; e < r.kap.cols(); ++e) {
            dk = std::max(dk, std::fabs(r.kap(0, e) + kap) / kap);
            dt = std::max(dt, std::fabs(r.dT(0, e) - 2.0 * T1) / (2.0 * T1));
        }
        Vd wv(r.W.cols());
        for (int i = 0; i < r.W.cols(); ++i) wv[i] = r.W(0, i);
        const double mid = lat::interpolate(0.2, r.xs, wv), end = wv[0];
        const double db = std::max(std::fabs(mid - kap * 0.3 * 0.3 / 8.0) / (kap * 0.3 * 0.3 / 8.0),
                                   std::fabs(end + kap * 0.05 * 0.35 / 2.0) / (kap * 0.05 * 0.35 / 2.0));
        if (run == 1) {
            coarse = std::max({dt, dk, db});
            continue;
        }
        const double tol = level == 1 ? 1e-9 : 4e-3;
        const std::string lv = "level " + std::to_string(level) + ", steady first harmonic of a hollow shaft: ";
        within(lv + "top-to-bottom difference", dt, tol);
        within(lv + "curvature of every beam element", dk, tol);
        within(lv + "bow between the supports and at the free end", db, tol);
        if (level == 2) {
            char buf[120];
            std::snprintf(buf, sizeof buf, "level 2: the error falls with the cell size (%.1e with cells of twice "
                          "the size, ratio %.1f)", coarse, coarse / std::max({dt, dk, db}));
            check(buf, coarse > 3.0 * std::max({dt, dk, db}));
        }
        if (level == 1) {
            // every station cools alike: the implicit Euler method gives T = Ta + (T0 - Ta) (1 + dt / tau)^-n
            const deck::ThermalRun c = deck::run_thermal(s, d.thermal, d.analyses.at(0).thermal, {}, {});
            const double tau = 7800.0 * 500.0 * kPi * (R * R - Ri * Ri) / (h * 2.0 * kPi * R);
            double dm = 0.0;
            for (size_t i = 0; i < c.t.size(); ++i)
                dm = std::max(dm, std::fabs(c.T_mean[i] - (20.0 + 380.0 * std::pow(1.0 + 50.0 / tau, -double(i)))));
            within("level 1, cooling of the mean temperature in 30 steps against the formula of the implicit Euler "
                   "method [K]",
                   dm, 1e-10);
        }
    }
    {
        // steady radial conduction of a hollow cylinder between two films
        const double ri = 0.02, ro = 0.05, hi = 400.0, ho = 60.0, Ti = 500.0, To = 20.0;
        const double q = (Ti - To) / (1.0 / (2 * kPi * ri * hi) + std::log(ro / ri) / (2 * kPi * k) +
                                      1.0 / (2 * kPi * ro * ho));
        Level2 m(Mesh::stepped({0.0, 0.01}, {ro}, {ri}, 0.005, 0.0025), {mat}, 0);
        m.add_film("in", on(Where::BORE), Vec::Constant(1, hi), Vec::Constant(1, Ti));
        m.add_film("out", on(Where::OUTER), Vec::Constant(1, ho), Vec::Constant(1, To));
        m.initialize(20.0);
        m.solve_steady();
        double si = 0.0, so = 0.0;
        int ni = 0, no = 0;
        for (int i = 0; i < m.nrot; ++i) {
            if (std::fabs(m.mesh.nodes(i, 1) - ri) < 1e-12) si += m.u(i), ++ni;
            if (std::fabs(m.mesh.nodes(i, 1) - ro) < 1e-12) so += m.u(i), ++no;
        }
        const double wi = Ti - q / (2 * kPi * ri * hi), wo = To + q / (2 * kPi * ro * ho);
        within("level 2, steady radial conduction of a hollow cylinder: temperatures of the two walls",
               std::max(std::fabs(si / ni - wi) / wi, std::fabs(so / no - wo) / wo), 1e-4);
    }
    {
        // first harmonic of a solid cylinder with an insulated surface: J1(j r / R) decays at the rate a j^2 / R^2
        const double j = 1.8411837813406593, rate = k / (7800.0 * 500.0) * j * j / (R * R);
        Level2 m(Mesh::stepped({0.0, 0.006}, {R}, {0.0}, 0.003, 0.0015), {mat}, 1, 0.5);
        m.initialize(0.0);
        Vec shape(m.nrot);
        for (int i = 0; i < m.nrot; ++i) shape(i) = std::cyl_bessel_j(1.0, j * m.mesh.nodes(i, 1) / R);
        m.u.segment(m.nrot, m.nrot) = shape;
        m.run(1.0 / rate, 1.0 / rate / 100.0);
        const double amp = m.T(1).dot(shape) / shape.dot(shape);
        double axis = 0.0;
        for (int i = 0; i < m.nrot; ++i)
            if (m.mesh.nodes(i, 1) < 1e-14) axis = std::max(axis, std::fabs(m.u(m.nrot + i)));
        within("level 2, decay of the first harmonic of a solid cylinder over one time constant (trapezoidal rule)",
               std::fabs(amp - std::exp(-1.0)) / std::exp(-1.0), 6e-4);
        check("the first harmonic is zero on the axis", axis == 0.0 && m.linear());
    }
    {
        // rotor, gas node and casing node with convection, harmonics and radiation and no path to the surroundings
        Level2 m(Mesh::stepped({0.0, 0.02}, {R}, {Ri}, 0.005, 0.005), {mat}, 1);
        const double Cg = 50.0, Cc = 400.0;
        m.add_node("GAS", Cg, 100.0);
        m.add_node("CAS", Cc, 50.0);
        Film conv, rad;
        conv.name = "conv", conv.where = on(Where::OUTER), conv.sink_node = "GAS";
        conv.h = Vec(2), conv.h << 30.0, -10.0;
        conv.sink_harm = Vec::Constant(1, 5.0);
        rad.name = "rad", rad.where = on(Where::OUTER), rad.sink_node = "CAS", rad.rad_F = 0.6;
        m.add_film(conv);
        m.add_film(rad);
        m.add_link("GAS", "CAS", 0.8);
        m.initialize(500.0);
        const double E0 = m.stored_energy(m.u) + Cg * m.node_T("GAS") + Cc * m.node_T("CAS");
        m.run(600.0, 20.0);
        const double E1 = m.stored_energy(m.u) + Cg * m.node_T("GAS") + Cc * m.node_T("CAS");
        within("heat content of rotor, gas and casing after 30 steps with radiation (relative change)",
               std::fabs(E1 - E0) / std::fabs(E0), 1e-11);
        check("the casing warms, the rotor cools and has a top-to-bottom difference; the model is not linear",
              !m.linear() && m.node_T("CAS") > 50.0 && m.T(0).mean() < 500.0 && m.T(1).cwiseAbs().maxCoeff() > 0.0);
    }
    {
        const Mesh ms = Mesh::stepped({0.0, 0.25, 0.31, 0.6}, {0.03, 0.09, 0.03}, {0.015, 0.015, 0.015}, 0.005, 0.005);
        const double vol = kPi * ((0.03 * 0.03 - 0.015 * 0.015) * 0.54 + (0.09 * 0.09 - 0.015 * 0.015) * 0.06);
        within("volume of a stepped mesh", std::fabs(ms.volume() - vol) / vol, 1e-12);
        const auto iv = ms.intervals(0.28), iv2 = ms.intervals(0.1);
        check("radial intervals of the metal at the disk and at the shaft",
              iv.size() == 1 && iv[0].first == 0.015 && iv[0].second == 0.09 && iv2.size() == 1 &&
                  iv2[0].second == 0.03);
        Vec f(ms.nodes.rows());
        for (int i = 0; i < ms.nodes.rows(); ++i) f(i) = 3.0 * ms.nodes(i, 0) - 7.0 * ms.nodes(i, 1) + 1.0;
        double d = 0.0;
        const double pts[][2] = {{0.033, 0.0171}, {0.0, 0.015}, {0.6, 0.03}, {0.28, 0.09}, {0.2731, 0.0611}};
        for (const auto& p : pts)
            d = std::max(d, std::fabs(ms.interpolate(f, p[0], p[1]) - (3.0 * p[0] - 7.0 * p[1] + 1.0)));
        within("interpolation of a linear field inside the mesh and on its surface", d, 1e-14);
        check("a point outside the metal has no value",
              std::isnan(ms.interpolate(f, 0.1, 0.05)) && std::isnan(ms.interpolate(f, 0.7, 0.02)) &&
                  std::isnan(ms.interpolate(f, 0.3, 0.01)));
    }
}

// ------------------------------------------------------------------------------------------------- (4) decks
static const deck::LatAnalysis& find(const deck::LatDeck& d, const char* name) {
    for (const deck::LatAnalysis& a : d.analyses)
        if (a.name == name) return a;
    throw std::runtime_error(std::string("the deck has no analysis ") + name);
}
static deck::ThermalRun run(const deck::LatDeck& d, const lat::System& s, const char* name) {
    const deck::LatAnalysis& a = find(d, name);
    return deck::run_thermal(s, d.thermal, a.thermal, a.speeds, a.unbalances);
}

// one thermal run against the reference values named tag.*: returns the largest of the differences
static void compare(const Reference& ref, const std::string& tag, const std::string& what, const deck::ThermalRun& r,
                    const deck::ThermalOptions& o, double tol, const std::string& casing = "") {
    const double dk = diff(flat(r.kap), ref(tag + ".kappa")), dd = diff(flat(r.dT), ref(tag + ".top_bottom"));
    const double dm = diff(r.T_mean, ref(tag + ".mean")), dw = diff(flat(r.W), ref(tag + ".bow"));
    const double ds = diff({r.peak_max, r.t_peak, r.x_peak_max, r.unbalance_peak, r.dT_max}, ref(tag + ".summary"));
    double dn = 0.0, df = 0.0, dg = 0.0, du = 0.0;
    int nn = 0;
    const std::string pre = tag + (casing.empty() ? ".node." : casing);
    for (const auto& kv : ref.v) {
        if (kv.first.compare(0, pre.size(), pre) != 0) continue;
        const std::string name = kv.first.substr(pre.size()) + (casing.empty() ? "" : "_CAS");
        const auto it = std::find(r.node_names.begin(), r.node_names.end(), name);
        if (it == r.node_names.end()) {
            dn = 1e300;
            continue;
        }
        const int j = int(it - r.node_names.begin());
        Vd col;
        for (int k = 0; k < r.node_T.rows(); ++k) col.push_back(r.node_T(k, j));
        dn = std::max(dn, diff(col, kv.second, 1.0));
        ++nn;
    }
    if (ref.has(tag + ".unbalance")) du = diff(r.unbalance, ref(tag + ".unbalance"));
    if (ref.has(tag + ".field")) df = diff(flat(Vec(r.u_end.head(r.nrot * (r.nharm + 1)))), ref(tag + ".field"));
    if (ref.has(tag + ".margins")) {
        Vd got;
        for (const deck::ThermalRun::MarginRow& g : r.margins) {
            int idx = -1;
            for (size_t i = 0; i < o.clearances.size(); ++i)
                if (o.clearances[i].name == g.name) idx = int(i);
            append(got, {double(idx), g.bow, g.t, g.margin, g.ratio});
        }
        dg = diff(got, ref(tag + ".margins"));
    }
    char buf[200];
    std::snprintf(buf, sizeof buf, " (%zu times, %d nodes; bow %.1e, field %.1e)", r.t.size(), nn, dw, df);
    check(what + ": stored times", r.t == ref(tag + ".t"));
    within(what + buf, std::max({dk, dd, dm, dw, ds, dn, df, dg, du}), tol);
}

static void compare_runup(const Reference& ref, const std::string& tag, const std::string& what,
                          const deck::ThermalRun& r, double tol) {
    Vd rpm;
    for (double w : r.response.speed) rpm.push_back(w / kRpm);
    within(what, std::max({diff({r.t_restart, r.bow_restart}, ref(tag + ".restart")), diff(rpm, ref(tag + ".rpm")),
                           diff(flat(r.amp), ref(tag + ".amplitude")), diff(flat(r.amp_rel), ref(tag + ".relative")),
                           diff(flat(r.response.Q), ref(tag + ".response"))}),
           tol);
}

static void case_decks(const Reference& ref, const deck::LatDeck& l1, std::map<std::string, deck::ThermalRun>& runs) {
    std::printf("decks against the Python model\n");
    {
        const lat::System s(l1.model);
        deck::ThermalRun cool = run(l1, s, "COOL"), peak = run(l1, s, "PEAK"), steady = run(l1, s, "STEADY");
        compare(ref, "l1", "level 1, films with harmonics, lumped nodes, links and a source, trapezoidal rule", cool,
                find(l1, "COOL").thermal, 5e-12);
        compare_runup(ref, "l1.restart", "bowed rotor at a given restart time with unbalances and a phase (backward "
                      "whirl)", cool, 2e-10);
        compare_runup(ref, "l1.peak", "bowed rotor at the time of the largest bow", peak, 2e-10);
        compare(ref, "l1.steady", "steady state of the same model", steady, find(l1, "STEADY").thermal, 5e-12);
        check("the largest bow lies between the first and the last stored time; fields at the two requested times",
              cool.i_peak > 0 && cool.i_peak + 1 < int(cool.t.size()) && cool.field_t == Vd({450.0, 900.0}) &&
                  cool.has_runup && !steady.has_runup && peak.t_restart == cool.t_peak);
        runs["COOL"] = cool, runs["PEAK"] = peak, runs["STEADY"] = steady;
    }
    {
        const deck::LatDeck d = deck::build_lateral(deck::parse_file(g_tests + "/decks/thermal_l2.rdk"));
        const lat::System s(d.model);
        compare(ref, "l2", "level 2, harmonics 0 to 2, properties from tables, still air, annulus with a gas node, "
                "cavity", run(d, s, "COOL"), find(d, "COOL").thermal, 2e-12);
    }
    for (const char* tag : {"ring", "l1law"}) {
        const deck::LatDeck d =
            deck::build_lateral(deck::parse_file(g_tests + "/decks/thermal_" + std::string(tag) + ".rdk"));
        const lat::System s(d.model);
        const std::string lv = std::string(tag) == "ring" ? "level 2" : "level 1";
        compare(ref, tag, lv + ", three annulus rings (end faces, drafts) and two linings", run(d, s, "COOL"),
                find(d, "COOL").thermal, 5e-11);
        compare(ref, std::string(tag) + ".steady", lv + ", steady state after 12 iterations", run(d, s, "STEADY"),
                find(d, "STEADY").thermal, 5e-11);
    }
    {
        const deck::LatDeck d = deck::build_lateral(deck::parse_file(g_tests + "/decks/thermal_study.rdk"));
        const lat::System s(d.model);
        const deck::ThermalModel tm = deck::make_thermal(d.thermal);
        const Vd& mesh = ref("study.mesh");
        check("study: mesh of triangles given node by node, three materials",
              tm.l2 && tm.l2->mesh.nodes.rows() == int(mesh[0]) && tm.l2->mesh.tris.rows() == int(mesh[1]) &&
                  mesh[2] == 1.0 && tm.l2->mats.size() == 3 && tm.l2->mesh.region.maxCoeff() == 2);
        within("study: steady field of the running machine as the initial state",
               diff(flat(Vec(tm.model->u.head(tm.model->nrot))), ref("study.running")), 1e-12);
        compare(ref, "study", "study: one run with a region of every kind, a cavity and clearances", run(d, s, "COOL"),
                find(d, "COOL").thermal, 5e-12, ".casing.");
    }
}

// ------------------------------------------------------------------------------------------------- (5) result files
static bool same(const Table& t, size_t row, const std::string& col, double want) {
    return row < t.rows.size() && t.value(row, col) == want;
}

static void case_files(const std::map<std::string, deck::ThermalRun>& runs) {
    std::printf("result files of the deck driver\n");
    deck::RunOptions opt;
    opt.outdir = g_out + "/l1";
    opt.verbose = false;
    deck::run_blocks(deck::parse_file(g_tests + "/decks/thermal_l1.rdk"), "thermal_l1.rdk", opt);
    bool hist = true, elem = true, bow = true, summ = true, field = true, runup = true, marg = true;
    for (const char* name : {"COOL", "PEAK", "STEADY"}) {
        const deck::ThermalRun& r = runs.at(name);
        const std::string base = opt.outdir + "/" + name;
        const Table th = read_csv(base + "_history.csv"), te = read_csv(base + "_elements.csv");
        const Table tb = read_csv(base + "_bow.csv"), ts = read_csv(base + "_summary.csv");
        const int nt = int(r.t.size()), ne = int(r.kap.cols()), nn = int(r.W.cols());
        hist = hist && int(th.rows.size()) == nt && th.cols.size() == 6 + r.node_names.size();
        for (int k = 0; k < nt && hist; ++k) {
            hist = same(th, k, "time", r.t[k]) && same(th, k, "mean_temperature", r.T_mean[k]) &&
                   same(th, k, "top_bottom_max", r.dT.row(k).cwiseAbs().maxCoeff()) &&
                   same(th, k, "bow_peak", r.peak[k]) && same(th, k, "bow_peak_x", r.x_peak[k]) &&
                   same(th, k, "unbalance", r.unbalance[k]);
            for (size_t j = 0; j < r.node_names.size(); ++j)
                hist = hist && same(th, k, "node." + r.node_names[j], r.node_T(k, int(j)));
        }
        elem = elem && int(te.rows.size()) == nt * ne;
        bow = bow && int(tb.rows.size()) == nt * nn;
        for (int k = 0; k < nt; ++k) {
            for (int e = 0; e < ne && elem; ++e)
                elem = same(te, k * ne + e, "time", r.t[k]) && same(te, k * ne + e, "element", e + 1) &&
                       same(te, k * ne + e, "x0", r.xs[e]) && same(te, k * ne + e, "x1", r.xs[e + 1]) &&
                       same(te, k * ne + e, "curvature", r.kap(k, e)) && same(te, k * ne + e, "top_bottom", r.dT(k, e));
            for (int i = 0; i < nn && bow; ++i)
                bow = same(tb, k * nn + i, "time", r.t[k]) && same(tb, k * nn + i, "x", r.xs[i]) &&
                      same(tb, k * nn + i, "bow", r.W(k, i));
        }
        summ = summ && ts.rows.size() == 1 && same(ts, 0, "bow_peak", r.peak_max) && same(ts, 0, "time", r.t_peak) &&
               same(ts, 0, "x", r.x_peak_max) && same(ts, 0, "unbalance", r.unbalance_peak) &&
               same(ts, 0, "top_bottom_max", r.dT_max);
        if (!r.margins.empty()) {
            const Table tm = read_csv(base + "_margins.csv");
            marg = marg && tm.rows.size() == r.margins.size();
            for (size_t i = 0; i < r.margins.size() && marg; ++i)
                marg = tm.rows[i][tm.col("clearance_name")] == r.margins[i].name && same(tm, i, "x", r.margins[i].x) &&
                       same(tm, i, "clearance", r.margins[i].clearance) && same(tm, i, "bow", r.margins[i].bow) &&
                       same(tm, i, "time", r.margins[i].t) && same(tm, i, "margin", r.margins[i].margin) &&
                       same(tm, i, "ratio", r.margins[i].ratio);
        } else {
            marg = marg && !exists(base + "_margins.csv");
        }
        if (!r.field_t.empty()) {
            const Table tf = read_csv(base + "_field.csv");
            field = field && tf.rows.size() == r.field_t.size() * size_t(r.nrot) && tf.cols.size() == 5;
            for (size_t k = 0; k < r.field_t.size() && field; ++k)
                for (int i = 0; i < r.nrot && field; ++i) {
                    const size_t row = k * r.nrot + i;
                    field = same(tf, row, "time", r.field_t[k]) && same(tf, row, "x", r.field_xr(i, 0)) &&
                            same(tf, row, "r", r.field_xr(i, 1)) && same(tf, row, "T0", r.field_u[k](i)) &&
                            same(tf, row, "T1", r.field_u[k](r.nrot + i));
                }
        } else {
            field = field && !exists(base + "_field.csv");
        }
        if (r.has_runup) {
            const Table tr = read_csv(base + "_runup.csv"), to = read_csv(base + ".csv");
            runup = runup && tr.rows.size() == r.response.speed.size() && to.rows.size() == tr.rows.size();
            for (size_t k = 0; k < tr.rows.size() && runup; ++k)
                runup = same(tr, k, "speed", r.response.speed[k]) && same(tr, k, "frequency", r.response.w[k]) &&
                        same(tr, k, "amplitude_max", r.amp.row(k).maxCoeff()) &&
                        same(tr, k, "relative_max", r.amp_rel.row(k).maxCoeff()) &&
                        same(to, k, "speed", r.response.speed[k]);
            const Table rs = read_csv(base + "_restart.csv");
            int k = 0;
            const double top = r.amp.rowwise().maxCoeff().maxCoeff(&k);
            runup = runup && rs.rows.size() == 1 && same(rs, 0, "time", r.t_restart) &&
                    same(rs, 0, "bow", r.bow_restart) && same(rs, 0, "amplitude_max", top) &&
                    same(rs, 0, "speed", r.response.speed[k]);
            if (std::string(name) == "COOL")
                runup = runup && tr.cols.size() == 7 && tr.cols[5] == "amplitude.SEAL1" &&
                        tr.cols[6] == "amplitude.SEAL2";
        } else {
            runup = runup && !exists(base + "_runup.csv") && !exists(base + "_restart.csv") && !exists(base + ".csv");
        }
    }
    check("history files: one row per stored time with the mean temperature, the bow and the lumped nodes", hist);
    check("element files (curvature, top-to-bottom difference) and bow files (one row per time and node)",
          elem && bow);
    check("summary files; margins only with clearances; fields only at requested times and for the steady state",
          summ && marg && field);
    check("files of the bowed rotor: one row per speed, one column per clearance, the output file of the response, and "
          "the bow at the restart time with the largest amplitude", runup);
    // the frequency of the response is 1.5 times the speed: the bowed rotor turns at that ratio
    const deck::ThermalRun& c = runs.at("COOL");
    check("the bow excites at the speed of its rotor", std::fabs(c.response.w[1] - 1.5 * c.response.speed[1]) < 1e-9);
}

// peak of the response of a bowed rotor with small damping: a coarse list of speeds with @REFINE_PEAKS against a fine
// one
static void case_peaks() {
    std::printf("narrow peak of the response of a bowed rotor\n");
    const auto analysis = [](const std::string& name, const std::string& speeds) {
        return "    @ANALYSIS_NAME {" + name + "} { @ANALYSIS_TYPE {THERMAL_BOW} @END_TIME {480} @TIME_STEP {10} "
               "@RESTART_TIME {480} @SPEED_RANGE {52, 1047, " + speeds + "} }\n";
    };
    const std::string deck_text =
        "@MATERIAL_DEFINITION { @MATERIAL_NAME {ST} { @YOUNG_MODULUS {206e9} @POISSON_RATIO {0.3} @DENSITY {7850} } }\n"
        "@SHAFT_DEFINITION { @SHAFT_NAME {R} { @SPEED_RATIO {1} @ELEMENT_LENGTH {0.05}\n"
        "    @SEGMENT { @X {0, 1} @MATERIAL_NAME {ST} @OUTER_DIAMETER {0.08} } } }\n"
        "@DISK_DEFINITION { @DISK_NAME {D} { @LOCATION {R, 0.5} @MASS {30} @POLAR_INERTIA {0.34} "
        "@TRANSVERSE_INERTIA {0.18} } }\n"
        "@LINK_DEFINITION {\n    @LINK_NAME {B1} { @POINT_A {R, 0.05} @STIFFNESS {5e7} @DAMPING {4000} }\n"
        "    @LINK_NAME {B2} { @POINT_A {R, 0.95} @STIFFNESS {5e7} @DAMPING {4000} }\n}\n"
        "@THERMAL_MATERIAL_DEFINITION { @THERMAL_MATERIAL_NAME {S} { @CONDUCTIVITY {42} @SPECIFIC_HEAT {480} "
        "@DENSITY {7850} @EXPANSION {1.2e-5} } }\n"
        "@THERMAL_MODEL_DEFINITION { @BODY {R} @MATERIAL {S} @INITIAL_TEMPERATURE {300} }\n"
        "@FILM_DEFINITION { @FILM_NAME {AIR} { @FILM_TYPE {CONSTANT} @SURFACE {OUTER} @SINK_TEMPERATURE {150} "
        "@COEFFICIENT {12, -3} } }\n@ANALYSIS_DEFINITION {\n" +
        analysis("FINE", "8001") + analysis("COARSE", "31") + analysis("PEAKS", "31} @REFINE_PEAKS {YES") + "}\n";
    deck::RunOptions opt;
    opt.outdir = g_out + "/peaks";
    opt.verbose = false;
    deck::run_blocks(deck::parse_text(deck_text, "peaks.rdk"), "peaks.rdk", opt);
    double top[3], at[3];
    size_t rows[3];
    int i = 0;
    for (const char* name : {"FINE", "COARSE", "PEAKS"}) {
        const Table t = read_csv(opt.outdir + "/" + name + "_restart.csv");
        top[i] = t.value(0, "amplitude_max");
        at[i] = t.value(0, "speed");
        rows[i++] = read_csv(opt.outdir + "/" + name + "_runup.csv").rows.size();
    }
    std::printf("   largest amplitude %.4f um at %.3f rad/s (8001 speeds), %.4f um at %.3f (31 speeds), %.4f um at "
                "%.3f (%zu speeds)\n", 1e6 * top[0], at[0], 1e6 * top[1], at[1], 1e6 * top[2], at[2], rows[2]);
    check("a coarse list misses the peak", top[1] < 0.95 * top[0]);
    check("@REFINE_PEAKS gives the peak of the fine list (1e-4) with few further speeds",
          std::fabs(top[2] / top[0] - 1.0) < 1e-4 && std::fabs(at[2] / at[0] - 1.0) < 2e-4 && rows[1] == 31 &&
              rows[2] > 31 && rows[2] < 50);
    std::ifstream f(opt.outdir + "/log.txt");
    const std::string log((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
    check("a warning for the coarse list only", log.find("warning: COARSE: the peak near ") != std::string::npos &&
                                                    log.find("warning: PEAKS") == std::string::npos &&
                                                    log.find("warning: FINE") == std::string::npos);
}

// ------------------------------------------------------------------------------------------------- (6) errors
static void case_errors() {
    std::printf("errors of thermal decks\n");
    const std::string base =
        "@MATERIAL_DEFINITION { @MATERIAL_NAME {ST} { @YOUNG_MODULUS {2e11} @POISSON_RATIO {0.3} @DENSITY {7850} } }\n"
        "@SHAFT_DEFINITION {\n"
        "    @SHAFT_NAME {R} { @SPEED_RATIO {1} @ELEMENT_LENGTH {0.1}\n"
        "        @SEGMENT { @X {0, 1} @MATERIAL_NAME {ST} @OUTER_DIAMETER {0.05} } }\n"
        "}\n"
        "@LINK_DEFINITION {\n"
        "    @LINK_NAME {B1} { @POINT_A {R, 0} @STIFFNESS {1e7} }\n"
        "    @LINK_NAME {B2} { @POINT_A {R, 1} @STIFFNESS {1e7} }\n"
        "}\n";
    const std::string mat = "@THERMAL_MATERIAL_DEFINITION { @THERMAL_MATERIAL_NAME {S} { @CONDUCTIVITY {25}\n"
                            "    @DENSITY {7800} @SPECIFIC_HEAT {500} } }\n";
    const std::string mat2 = "@THERMAL_MATERIAL_DEFINITION { @THERMAL_MATERIAL_NAME {S2} { @CONDUCTIVITY {7}\n"
                             "    @DENSITY {4430} @SPECIFIC_HEAT {560} } }\n";
    const std::string m0 = "@THERMAL_MODEL_DEFINITION { @BODY {R} @SECTION {0, 1, 0.025, 0}\n"
                           "    @INITIAL_TEMPERATURE {300}";
    const std::string film = "@FILM_DEFINITION { @FILM_NAME {F} { @COEFFICIENT {20} } }\n";
    const std::string an = "@ANALYSIS_DEFINITION { @ANALYSIS_NAME {A} { @ANALYSIS_TYPE {THERMAL_BOW}\n";
    const std::string ok = mat + m0 + " }\n" + film;
    const std::string bad[] = {
        an + "    @END_TIME {100} @TIME_STEP {10} } }",
        mat + film + an + "    @END_TIME {100} @TIME_STEP {10} } }",
        mat + m0 + " }\n",
        mat + "@THERMAL_MODEL_DEFINITION { @SECTION {0, 1, 0.025, 0} @INITIAL_TEMPERATURE {300} }\n" + film,
        mat + "@THERMAL_MODEL_DEFINITION { @BODY {X} @SECTION {0, 1, 0.025, 0} @INITIAL_TEMPERATURE {300} }\n" + film,
        mat + "@THERMAL_MODEL_DEFINITION { @BODY {R} @SECTION {0, 1, 0.025, 0} }\n" + film,
        mat + m0 + " @LEVEL {3} }\n" + film,
        mat + m0 + " @HARMONICS {2} }\n" + film,
        mat + m0 + " @THETA {0} }\n" + film,
        mat + m0 + " @SECTION {0.5, 1.5, 0.02, 0} }\n" + film,
        mat + m0 + " @SECTION {1.2, 1.5, 0.02, 0} }\n" + film,
        mat + "@THERMAL_MODEL_DEFINITION { @BODY {R} @SECTION {0, 1, 0.02, 0.03} @INITIAL_TEMPERATURE {300} }\n" + film,
        mat + m0 + " @MATERIAL {NONE} }\n" + film,
        mat + mat2 + m0 + " }\n" + film,
        mat + m0 + " @MATERIAL_ZONE {0, 1, 0, 1, S} }\n" + film,
        mat + m0 + " @LEVEL {2} @MESH_NODES {0, 0, 1, 0, 1, 0.025} }\n" + film,
        mat + m0 + " @LEVEL {2} @MESH_NODES {0, 0, 1, 0, 1, 0.025} @MESH_TRIANGLES {1, 2, 4} }\n" + film,
        mat + m0 + " @RUNNING_FILM {G, OUTER, 0, 1, 100, 500} }\n" + film,
        mat + m0 + " @INITIAL_TEMPERATURE {0, 300, 0, 400} }\n" + film,
        mat + m0 + " }\n@FILM_DEFINITION { @FILM_NAME {F} { @FILM_TYPE {FOG} } }\n",
        mat + m0 + " }\n@FILM_DEFINITION { @FILM_NAME {F} { @SPAN {2, 3} @COEFFICIENT {20} } }\n",
        mat + m0 + " }\n@FILM_DEFINITION { @FILM_NAME {F} { @SURFACE {FACE} @COEFFICIENT {20} } }\n",
        mat + m0 + " }\n@FILM_DEFINITION { @FILM_NAME {F} { @SURFACE {FACE} @FACE {0.3} @COEFFICIENT {20} } }\n",
        mat + m0 + " }\n@FILM_DEFINITION { @FILM_NAME {F} { @COEFFICIENT {20} @SINK_NODE {GAS} } }\n",
        mat + m0 + " }\n@FILM_DEFINITION { @FILM_NAME {F} { @COEFFICIENT {20} }\n"
                   "    @FILM_NAME {F} { @COEFFICIENT {5} } }\n",
        mat + m0 + " }\n@FILM_DEFINITION { @FILM_NAME {F} { @FILM_TYPE {STILL_AIR} } }\n",
        mat + m0 + " }\n@FILM_DEFINITION { @FILM_NAME {F} { @FILM_TYPE {STILL_AIR} @DIAMETER {0.05}\n"
                   "    @FIRST_HARMONIC {-0.3} @DISTRIBUTION {UNIFORM} } }\n",
        mat + m0 + " }\n@FILM_DEFINITION { @FILM_NAME {F} { @FILM_TYPE {ANNULUS} @ROTOR_DIAMETER {0.05}\n"
                   "    @CASING_DIAMETER {0.04} @LENGTH {1} @CASING_CAPACITY {100} } }\n",
        mat + m0 + " }\n@FILM_DEFINITION { @FILM_NAME {F} { @FILM_TYPE {ANNULUS} @ROTOR_DIAMETER {0.05}\n"
                   "    @CASING_DIAMETER {0.08} @LENGTH {1} @CASING_CAPACITY {100} @DISTRIBUTION {KG1980} } }\n",
        mat + m0 + " }\n@FILM_DEFINITION { @FILM_NAME {F} { @FILM_TYPE {ANNULUS_RING} @ROTOR_DIAMETER {0.05}\n"
                   "    @CASING_DIAMETER {0.08} @LENGTH {1} @CASING_CAPACITY {100}\n"
                   "    @END_FACES {0.9, 5, 1, 0, 0.9, 0.2} } }\n",
        mat + m0 + " }\n@FILM_DEFINITION { @FILM_NAME {F} { @FILM_TYPE {LINING} @CONDUCTIVITY {0.05}\n"
                   "    @THICKNESS {0.01} @HEAT_CAPACITY {2e5} @ADIABATIC {YES} } }\n",
        mat + m0 + " }\n@FILM_DEFINITION { @FILM_NAME {F} { @FILM_TYPE {CAVITY_RADIATION} @SURFACE {BORE}\n"
                   "    @EMISSIVITY {0.5} } }\n",
        ok + "@THERMAL_LINK_DEFINITION { @THERMAL_LINK_NAME {L} { @NODES {A, B} @CONDUCTANCE {1} } }\n",
        ok + "@THERMAL_NODE_DEFINITION { @THERMAL_NODE_NAME {A} { @CAPACITY {-1} } }\n",
        ok + an + "    @TIME_STEP {10} } }",
        ok + an + "    @END_TIME {100} @TIME_STEP {0} } }",
        ok + an + "    @END_TIME {5} @TIME_STEP {10} } }",
        ok + an + "    @END_TIME {100} @TIME_STEP {10} @CLEARANCE {S1, 0.5} } }",
        ok + an + "    @END_TIME {100} @TIME_STEP {10} @CLEARANCE {S1, 0.5, 1e-4} @CLEARANCE {S1, 0.6, 1e-4} } }",
        ok + an + "    @END_TIME {100} @TIME_STEP {10} @RESTART_TIME {200} } }",
        ok + an + "    @END_TIME {100} @TIME_STEP {10} @SPEEDS {100} @UNBALANCES {NONE} } }",
        ok + an + "    @END_TIME {100} @TIME_STEP {10} @SPEED {100} } }"};
    int errs = 0;
    const int nbad = int(sizeof bad / sizeof bad[0]);
    for (const std::string& t : bad) {
        try {
            deck::build_lateral(deck::parse_text(base + t, "bad.rdk"));
            std::printf("   no error for: %s\n", t.c_str());
        } catch (const std::exception& e) {
            const bool located = std::string(e.what()).rfind("bad.rdk:", 0) == 0;
            errs += located;
            std::printf("   %s%s\n", located ? "" : "NO LOCATION: ", e.what());
        }
    }
    check("malformed thermal materials, models, films, nodes, links and analyses rejected, the message starting with "
          "file and line", errs == nbad);
    // a deck that is accepted: defaults of the thermal keywords
    const deck::LatDeck d = deck::build_lateral(
        deck::parse_text(base + ok + an + "    @END_TIME {100} @TIME_STEP {10} } }", "ok.rdk"));
    const deck::LatAnalysis& a = d.analyses.at(0);
    check("defaults: level 1, harmonics 0 and 1, implicit Euler, cells of 10 mm, every step stored, no clearance, no "
          "bowed response",
          d.thermal.present && d.thermal.level == 1 && d.thermal.nharm == 1 && d.thermal.theta == 1.0 &&
              d.thermal.h == 0.01 && d.thermal.picard == 1 && d.thermal.T_offset == 273.15 &&
              a.type == deck::LatAnalysis::THERMAL_BOW && a.thermal.out_every == 1 && a.thermal.clearances.empty() &&
              a.speeds.empty() && std::isnan(a.thermal.restart_time) && a.thermal.bow_phase == 0.0 &&
              d.thermal.materials[0].alpha(0.0) == 1.2e-5 && d.thermal.materials[0].E(0.0) == 2.0e11 &&
              d.thermal.films[0].film.sink(0) == 20.0);
    const lat::System s(d.model);
    const deck::ThermalRun r = deck::run_thermal(s, d.thermal, a.thermal, {}, {});
    check("a uniform film gives no top-to-bottom difference and no bow",
          r.t.size() == 11 && r.dT_max == 0.0 && r.peak_max == 0.0 && r.T_mean.back() < 300.0);
}

int main(int argc, char** argv) {
    rd::start_process();
    if (argc > 1) g_tests = argv[1];
    if (argc > 2) g_out = argv[2];
    const auto t0 = std::chrono::steady_clock::now();
    std::printf("t_thermal: tests in %s, result files in %s\n", g_tests.c_str(), g_out.c_str());
    try {
        const Reference ref(g_tests + "/ref_thermal.txt");
        const deck::LatDeck l1 = deck::build_lateral(deck::parse_file(g_tests + "/decks/thermal_l1.rdk"));
        std::map<std::string, deck::ThermalRun> runs;
        case_routines(ref);
        case_lateral(ref, l1);
        case_direction();
        case_closed();
        case_decks(ref, l1, runs);
        case_files(runs);
        case_peaks();
        case_errors();
    } catch (const std::exception& e) {
        std::printf("exception: %s\n", e.what());
        all_ok = false;
    }
    std::printf("%.1f s\n%s\n", std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(),
                all_ok ? "ALL CHECKS PASSED" : "SOME CHECKS FAILED");
    return all_ok ? 0 : 1;
}
