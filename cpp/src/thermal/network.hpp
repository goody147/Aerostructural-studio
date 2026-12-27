/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * network.hpp - thermal model of a rotor at rest in circumferential harmonics: lumped nodes, links, films, assembly
 * and time integration common to the two levels of detail (level1.hpp: stations, level2.hpp: axisymmetric mesh).
 *
 * Circumferential harmonics. With theta measured from the top and fields symmetric about the vertical plane,
 *   T(theta) = sum_n T_n cos(n theta),  h(theta) = sum_p h_p cos(p theta),  Ts(theta) = sum_n Ts_n cos(n theta),
 * the projection of the film flux q = h (T - Ts) on cos(m theta) is
 *   int_0^2pi cos(m theta) q dtheta = pi sum_n sum_p g(m, n, p) h_p (T_n - Ts_n),
 *   g(m, n, p) = [d(m + n - p) + d(m - n + p) + d(-m + n + p) + d(m + n + p)] / 2,  d(0) = 1, else 0.
 * All equations are divided by pi, so the volume terms of harmonic n have the weight w_n = 2 (n = 0) or 1 (n > 0).
 * The harmonics are coupled only through film coefficients that vary around the circumference. A model with N
 * harmonics leaves out the flux components cos((N + 1) theta) and above.
 *
 * Radiation q = F sigma (T^4 - Ts^4) is linearized about the mean temperatures: harmonic 0 uses the secant
 * coefficient F sigma (T0^2 + Ts0^2)(T0 + Ts0), the harmonics n >= 1 the tangents 4 F sigma T0^3 (on T_n) and
 * 4 F sigma Ts0^3 (on Ts_n). Coefficients that depend on the state are evaluated at the previous iterate.
 *
 * Unknowns: [T_0 (nrot) | T_1 (nrot) | ... | T_N (nrot) | free lumped nodes], where nrot is the number of rotor
 * points of the level.
 */
#pragma once

#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <string>
#include <vector>

#include <Eigen/Dense>
#include <Eigen/Sparse>

#include "thermal/material.hpp"

namespace rd {
namespace thermal {

typedef Eigen::SparseMatrix<double> SpMat;
typedef Eigen::VectorXd Vec;

// coupling coefficient of three cosine harmonics divided by pi
double g3(int m, int n, int p);
inline double weight(int n) { return n == 0 ? 2.0 : 1.0; }
// H(m, n) = sum_p g(m, n, p) h_p for the harmonics 0..nharm
Eigen::MatrixXd film_blocks(const Vec& h, int nharm);

// what the coefficient functions see (previous iterate): the time, the node temperatures by name and the area-mean
// surface temperature of every film by name
struct State {
    double t = 0.0;
    std::map<std::string, double> nodes, surf;
    double T_offset = T_ZERO;
    double K(double T) const { return T + T_offset; }  // kelvin
    double node(const std::string& name) const;
    double surface(const std::string& film) const;
};

struct Film;
struct FilmCtx {
    double t = 0.0, T_surf = 0.0, T_sink = 0.0;  // mean surface and sink temperatures (harmonic 0)
    const State* state = nullptr;
    const Film* film = nullptr;
};
typedef std::function<Vec(const FilmCtx&)> CtxFn;
typedef std::function<double(const State&)> StateFn;
typedef std::function<double(double)> TimeFn;

// Lumped node with the heat capacity C [J/K] (0: no capacity, quasi-steady) and an initial temperature. A fixed node
// has a prescribed temperature (a number or a function of time). harmonic = n >= 1 makes the node the amplitude of the
// cos(n theta) harmonic of a thin ring of total capacity C (a casing): its capacity term is then C / 2.
struct Node {
    std::string name;
    double C = 0.0, T = 20.0;
    bool fixed = false;
    double fixed_value = 0.0;
    TimeFn fixed_fn;
    int harmonic = 0;
    double fixed_at(double t) const { return fixed_fn ? fixed_fn(t) : fixed_value; }
};

// conductance G [W/K] between two lumped nodes (a number or a function of the state); rad = F A [m^2] adds the grey
// radiation F A sigma (Ta^4 - Tb^4)
struct NodeLink {
    std::string a, b, name;
    double G = 0.0;
    StateFn G_fn;
    double rad = 0.0;
};

// one-way heat source of a lumped node: the node row receives G (T_col - T_ref) [W] with no reaction on col and ref
struct Source {
    std::string row, col, ref;
    double G = 0.0;
    StateFn G_fn;
};

// rotor surface of a film
struct Where {
    enum Surface { OUTER = 0, BORE, FACE, END, ALL };
    Surface surface = OUTER;
    double x0 = -std::numeric_limits<double>::infinity(), x1 = std::numeric_limits<double>::infinity();
    // level 1, FACE: annular step face at x between the radii ra < rb (NaN: from the two stations at x)
    double x = 0.0;
    double ra = std::numeric_limits<double>::quiet_NaN(), rb = std::numeric_limits<double>::quiet_NaN();
    // level 2: radial limits (NaN: none), or the surface edges themselves, or a test of the edge midpoint (x, r) and
    // its outward normal (nx, nr)
    double r_min = std::numeric_limits<double>::quiet_NaN(), r_max = std::numeric_limits<double>::quiet_NaN();
    std::vector<int> edges;
    std::function<bool(double, double, double, double)> test;
};

// Film, with optional radiation, between a rotor surface and a sink.
//   h          harmonics [h0, h1, ...] in W/m^2 K, or a function of the context
//   sink       a lumped node (sink_node), or harmonics [Ts0, Ts1, ...], or a function of time that returns them
//   sink_harm  harmonics n >= 1 of the sink temperature added when the sink is a node
//   rad_F      grey-body factor of the radiation between the surface and the same sink (0: none)
//   sink_nodes n >= 1 -> node: that harmonic of the sink temperature is a lumped node (Node::harmonic = n). The node
//              receives the cos(n theta) projection of the film flux unless sink_dist is given for n.
//   sink_dist  n -> o_n: the node of harmonic n receives o_n / 2 times the mean flux of the film instead, so that the
//              heat that leaves the rotor is deposited on the sink wall with the distribution 1 + sum o_n cos(n theta)
//   h_self     coefficients c_n of a flux c_n T_n on harmonic n of the surface temperature alone, with no sink
//              (exchange of the surface with itself, as across a closed cavity)
struct Film {
    std::string name;
    Where where;
    Vec h = Vec::Zero(1);
    CtxFn h_fn;
    std::string sink_node;  // empty: the sink is prescribed
    Vec sink = Vec::Constant(1, 20.0);
    std::function<Vec(double)> sink_fn;
    Vec sink_harm;  // size 0: none
    CtxFn sink_harm_fn;
    double rad_F = 0.0;
    std::map<int, std::string> sink_nodes;
    std::map<int, double> sink_dist;
    Vec h_self;  // size 0: none
    CtxFn h_self_fn;
};

class HarmonicModel {
public:
    HarmonicModel(int nharm, double theta, double T_offset);
    virtual ~HarmonicModel() {}

    int nharm, nrot = 0;
    double theta, T_offset;
    std::vector<Node> nodes;
    std::vector<NodeLink> links;
    std::vector<Film> films;
    std::vector<Source> sources;
    double t = 0.0;
    Vec u;
    int picard = 1;                  // iterations per step for coefficients that depend on the state
    bool materials_constant = true;  // set by the level
    std::vector<double> hist_t;      // states stored by run()
    std::vector<Vec> hist_u;

    Node& add_node(const std::string& name, double C = 0.0, double T = 20.0, int harmonic = 0);
    Node& add_fixed_node(const std::string& name, double T, int harmonic = 0);
    Node& add_fixed_node(const std::string& name, const TimeFn& T, int harmonic = 0);
    NodeLink& add_link(const std::string& a, const std::string& b, double G = 0.0, double rad = 0.0);
    NodeLink& add_link(const std::string& a, const std::string& b, const StateFn& G);
    Film& add_film(const Film& f);
    // film with constant harmonics h and a prescribed sink
    Film& add_film(const std::string& name, const Where& where, const Vec& h, const Vec& sink);
    void add_source(const std::string& row, const std::string& col, const std::string& ref, double G);
    void add_source(const std::string& row, const std::string& col, const std::string& ref, const StateFn& G);

    int nh() const { return nharm + 1; }
    int ndof() const { return ndof_; }
    // uniform or per-point initial harmonic-0 temperature; the harmonics n >= 1 start at zero and the free nodes at
    // their own temperatures
    void initialize(double T_init);
    void initialize(const Vec& T0);
    Eigen::Ref<const Vec> T(int n = 0) const { return u.segment(n * nrot, nrot); }
    const Node& node(const std::string& name) const;
    double node_T(const std::string& name) const;
    int node_index(const std::string& name) const;  // unknown of a free node
    State state(const Vec& uu, double tt);
    // true when no coefficient depends on the state or on time (one factorization serves all steps)
    bool linear() const;
    // global matrices and right side at the state uu and the time tt: C u' + K u = f
    void assemble(const Vec& uu, double tt, SpMat& C, SpMat& K, Vec& f);
    // one step of the theta method (1: implicit Euler, 0.5: trapezoidal rule); rows without capacity are implicit
    void step(double dt);
    // steady state K u = f; needs a path to a fixed temperature for harmonic 0
    void solve_steady(int iterations = 1);
    // integrates to t_end and stores the state every out_every steps
    void run(double t_end, double dt, int out_every = 1, const std::function<void(HarmonicModel&)>& callback = {});
    // heat content of the rotor relative to zero temperature [J] (harmonic 0)
    double stored_energy(const Vec& uu);

    // ---- interface of the levels
    // capacity and conduction matrices of the rotor unknowns per harmonic (weights and 1 / pi included)
    virtual void volume_matrices(const Vec& T0, std::vector<SpMat>& C, std::vector<SpMat>& K) = 0;
    // B = int psi_i psi_j r ds, b = int psi_i r ds and, per harmonic, a scale vector S (empty: all ones)
    virtual void film_surface(const Film& f, SpMat& B, Vec& b, std::vector<Vec>& S) = 0;
    // rotor unknowns fixed to zero for harmonic n
    virtual std::vector<int> constrained(int n) const = 0;
    // correction of the film harmonics by the level (level 1: step faces)
    virtual Vec adjust_film(const Film& f, const Vec& h, const Vec& T0);

protected:
    struct Surf {
        SpMat B;
        Vec b;
        std::vector<Vec> S;
    };
    const Surf& surf(size_t film);
    // to call after a change of the films, the nodes or the mesh
    void invalidate() {
        surf_.clear();
        lin_.reset();
    }

private:
    struct Linear;  // factorization of a model with constant coefficients
    int ndof_ = 0;
    std::vector<int> free_nodes_;          // indices into nodes
    std::map<std::string, int> node_dof_;  // unknown of each free node
    std::vector<Surf> surf_;
    std::vector<int> active_, slot_;  // unknowns that are solved for; position of each unknown among them, or -1
    std::shared_ptr<Linear> lin_;
    std::shared_ptr<Linear> work_;  // matrices and symbolic analysis of the last step of a model that is not linear
    void layout();
    void reduced(const SpMat& A, SpMat& out) const;
    Vec gather(const Vec& full) const;
    void scatter(const Vec& part, Vec& full) const;
    void solve_step(const SpMat& C, const SpMat& K, double dt, Linear& lin) const;
};

}  // namespace thermal
}  // namespace rd
