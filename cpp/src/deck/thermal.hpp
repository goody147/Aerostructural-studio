/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * thermal.hpp - thermal model of a rotor at rest from the blocks of an input deck, and the analysis of its thermal
 * bow. The thermal model belongs to a deck of the lateral model: the curvature of the temperature field loads the
 * beam elements of one shaft. The keywords are described in doc/INPUT.md.
 *
 * Result files of THERMAL_BOW and THERMAL_STEADY:
 *   <name>_history.csv   one row per stored time: mean temperature, largest top-to-bottom difference, largest bow and
 *                        its station, equivalent unbalance, and the temperatures of the lumped nodes
 *   <name>_elements.csv  one row per stored time and beam element: curvature and top-to-bottom difference
 *   <name>_bow.csv       one row per stored time and node of the shaft: bow
 *   <name>_summary.csv   the largest bow, its time and station, and the equivalent unbalance of that shape
 *   <name>_margins.csv   one row per clearance: largest bow at that station and the remaining clearance
 *   <name>_field.csv     temperature field at the requested times
 *   <name>_runup.csv     with speeds: synchronous response of the bowed rotor (one row per speed)
 *   <name>.csv           with speeds: the outputs of that response (as UNBALANCE_RESPONSE)
 *
 * Film regions (@REGION_DEFINITION) describe the surroundings of a span of the rotor instead of a film: still air, a
 * sealed annulus inside a casing, an open gas path, or a closed cavity inside the rotor. The films of a region are
 * made for one flow form and one position of every uncertain input inside its range (deck/study.hpp); THERMAL_BOW and
 * THERMAL_STEADY take the form and the positions of the analysis, THERMAL_STUDY runs a set of them.
 */
#pragma once

#include <array>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <string>
#include <vector>

#include "deck/deck.hpp"
#include "deck/profile_input.hpp"
#include "lat/analysis.hpp"
#include "lat/bow.hpp"
#include "lat/shaft_geometry.hpp"
#include "thermal/films.hpp"
#include "thermal/level1.hpp"
#include "thermal/level2.hpp"

namespace rd {
namespace deck {

namespace detail {
class Props;
}

struct ThermalFilm {
    enum Type { CONSTANT = 0, STILL_AIR, ANNULUS, ANNULUS_RING, CAVITY_RADIATION, LINING };
    std::string name, where;  // where: location in the deck
    Type type = CONSTANT;
    thermal::Where on;
    thermal::Film film;  // CONSTANT
    thermal::films::StillAir still;
    thermal::films::Annulus annulus;
    thermal::films::AnnulusRing ring;
    double cavity_eps = 0.0;
    thermal::films::Lining lining;
};

// uncertain inputs of the film regions, in the order of the runs of a study
enum StudyInput {
    IN_FIRST_HARMONIC = 0,      // h1 / h0 of the film on the rotor
    IN_DEPOSIT_HARMONIC,        // first harmonic of the heat deposited on the casing
    IN_AMBIENT_FIRST_HARMONIC,  // first harmonic of the loss coefficient on the outside of the casing
    IN_EMISSIVITY,              // emissivity of the rotor and of the casing
    IN_SCALE,                   // factor on the mean convection
    IN_AMBIENT_COEFFICIENT,     // loss coefficient of the casing to the surroundings
    IN_CASING_RATIO,            // casing temperature at the start
    IN_DRAFT,                   // share of the exchange that goes to air drawn through an open gas path
    IN_DRAFT_GAIN,              // coefficient factor of that share
    IN_CAVITY_EMISSIVITY,       // emissivity of the closed cavities
    N_STUDY_INPUTS
};
// deck name of an input; index of a name (-1: none)
const char* study_input_name(int input);
int study_input(const std::string& name);

// flow forms of a study: the two film distributions of a cased rotor, or the single form of a rotor whose regions
// have no casing ring
enum StudyForm { FORM_CELLULAR = 0, FORM_STAGNANT_CAP, FORM_GAS_NODE, FORM_STILL_AIR };
const char* study_form_name(int form);

// positions of the inputs inside their ranges: -1 at the low end, 0 at the value, +1 at the high end
typedef std::array<double, N_STUDY_INPUTS> StudyPoint;

// film region: a span of the outer surface of the rotor in still air, in a sealed annulus or in an open gas path
struct ThermalRegion {
    enum Situation { STILL_AIR = 0, SEALED_ANNULUS, OPEN_GAS_PATH };
    enum Flow { BOTH = 0, CELLULAR, STAGNANT_CAP };
    std::string name, where;  // where: location in the deck
    Situation situation = SEALED_ANNULUS;
    thermal::Where on;        // outer surface on the span, with the radial limits
    double Di = 0.0, Do = 0.0;  // rotor diameter of the correlations and inner diameter of the casing
    Flow flow = BOTH;
    bool ring = true;         // casing ring with a first harmonic of its own; false: one gas node
    double h1h0 = std::numeric_limits<double>::quiet_NaN();  // NaN: recommended value and range; a number: fixed
    double o1 = 1.0, eps_rotor = 0.8, eps_casing = 0.8;
    double wall = 0.003, casing_k = 15.0, casing_rho_c = 4.0e6, capacity_factor = 1.0;
    double casing_C = std::numeric_limits<double>::quiet_NaN();  // NaN: from the wall
    // casing temperature at the start (NaN: from the ratio (T casing - T ambient) / (T rotor - T ambient))
    double T_casing = std::numeric_limits<double>::quiet_NaN(), casing_ratio = 0.8;
    double h_amb = 10.0, ext_h1h0 = -0.37;
    bool casing_still_air = true;
    double draft = 0.0, draft_gain = 1.5, scale = 1.0, ratio = 1.4;
    thermal::cor::Correlation correlation = thermal::cor::KUEHN_GOLDSTEIN;
    std::map<int, std::pair<double, double>> ends;  // low and high end of an input given in the deck
    // radiation to the two end faces that close a sealed annulus (off: an annulus without ends); the view factors
    // are computed for the length of the enclosure
    thermal::films::EndFaces end_faces;
    double T_mean0 = 0.0;     // mean temperature of the rotor on the span at the start
    double length() const { return on.x1 - on.x0; }
};

// closed cavity inside the rotor: grey radiation across it levels the first harmonic of its wall
struct ThermalCavity {
    std::string name, where;
    thermal::Where on;
    double eps = 0.5;
};

struct ThermalDeck {
    bool present = false;
    std::string where;  // location of the model block in the deck (empty: none), for messages
    std::string body;   // shaft that receives the curvature
    int level = 1, nharm = 1, picard = 1;
    double theta = 1.0, T_offset = thermal::T_ZERO;
    double h = 0.01, hr = std::numeric_limits<double>::quiet_NaN();
    std::vector<std::string> material_names;
    std::vector<thermal::Material> materials;
    int material = 0;  // default material
    struct Section {
        double x0, x1, ro, ri, A, I;
    };
    struct Span {
        double x0, x1;
        int material;
    };
    struct Zone {
        double x0, x1, r0, r1;
        int material;
    };
    struct Core {
        double x0, x1, rc;
    };
    std::vector<Section> sections;
    std::vector<Span> spans;
    std::vector<Zone> zones;
    std::vector<Core> core;
    std::vector<double> init_x, init_T;  // initial temperature along the axis (one entry: uniform)
    // level 2: mesh given by nodes and triangles (empty: stepped mesh of the sections)
    Eigen::MatrixX2d mesh_nodes;
    Eigen::MatrixX3i mesh_tris;
    // level 2: steady field of the running machine as the initial state
    struct RunningFilm {
        std::string name;
        thermal::Where on;
        double h, T;
    };
    std::vector<RunningFilm> running;
    int running_iterations = 4;
    double running_start = 300.0;
    std::vector<thermal::Node> nodes;
    std::vector<thermal::NodeLink> links;
    std::vector<thermal::Source> sources;
    std::vector<ThermalFilm> films;
    // film regions and closed cavities (study.hpp) and the temperature of their surroundings
    std::vector<ThermalRegion> regions;
    std::vector<ThermalCavity> cavities;
    double T_amb = 20.0;
    std::vector<std::string> notes;  // what the program derived from the shaft, for the log
    std::string disk_remark;         // the disks of the shaft with and without metal in the thermal model

    double xa() const { return sections.front().x0; }
    double xb() const { return sections.back().x1; }
    // core radius at x (NaN: none), material of the section at x, outer radius at x
    double r_cut(double x) const;
    int material_at(double x) const;
    int material_at(double x, double r) const;  // with the zones
    double r_out_at(double x) const;
    double initial(double x) const;
};

// a thermal model built from the deck, initialized
struct ThermalModel {
    std::unique_ptr<thermal::HarmonicModel> model;
    thermal::Level1* l1 = nullptr;  // the same object, one of the two
    thermal::Level2* l2 = nullptr;
    std::map<std::string, thermal::films::Names> names;  // what each film law added
    thermal::Vec start;                                  // temperatures of the rotor points at the start
};
// start: temperatures of the rotor points at the start (null: the table of the deck, or the steady field of the
// running machine, which is then computed here)
ThermalModel make_thermal(const ThermalDeck& t, const thermal::Vec* start = nullptr);

struct ThermalOptions {
    bool steady = false;
    double t_end = 0.0, dt = 0.0;
    int out_every = 1, iterations = 1;
    std::vector<lat::Clearance> clearances;
    std::vector<double> field_times;
    double restart_time = std::numeric_limits<double>::quiet_NaN();  // NaN: the time of the largest bow
    double bow_phase = 0.0;                                          // rad
    // films of the regions of THERMAL_BOW and THERMAL_STEADY: flow form (-1: the first form of the deck) and positions
    // of the inputs
    int form = -1;
    StudyPoint point{};
};

struct ThermalRun {
    std::vector<double> t;   // stored times
    std::vector<double> xs;  // node positions of the shaft
    Eigen::MatrixXd kap, dT; // time x element: curvature and top-to-bottom difference
    Eigen::MatrixXd W;       // time x node: bow
    std::vector<double> T_mean, peak, x_peak, unbalance;
    std::vector<std::string> node_names;
    Eigen::MatrixXd node_T;  // time x lumped node
    int i_peak = 0;
    double peak_max = 0.0, t_peak = 0.0, x_peak_max = 0.0, unbalance_peak = 0.0, dT_max = 0.0;
    struct MarginRow {
        std::string name;
        double x = 0.0, clearance = 0.0, bow = 0.0, t = 0.0, margin = 0.0, ratio = 0.0;
    };
    std::vector<MarginRow> margins;  // smallest margin first
    // temperature fields
    std::vector<double> field_t;
    std::vector<thermal::Vec> field_u;
    Eigen::MatrixX2d field_xr;  // level 2: nodes; level 1: (station center, outer radius)
    int nrot = 0, nharm = 0;
    thermal::Vec u_end;         // state at the end
    // response of the bowed rotor
    bool has_runup = false;
    double t_restart = 0.0, bow_restart = 0.0;
    lat::Response response;
    Eigen::MatrixXd amp, amp_rel;  // speed x node: major semi-axis, absolute and relative to the rotating bow
    Eigen::VectorXd q_restart, f_restart;
    int steps = 0;
};

// runs the thermal analysis and the bow of the shaft; progress receives the fraction done. The films are those of the
// deck (the films of regions are added by study_deck before). start: as make_thermal.
ThermalRun run_thermal(const lat::System& s, const ThermalDeck& t, const ThermalOptions& o,
                       const std::vector<double>& speeds, const std::vector<int>& unbalances,
                       const std::function<void(double)>& progress = {}, const thermal::Vec* start = nullptr);
// adds to a run the synchronous response of the rotor with the bow of the time t_restart (NaN: the time of the
// largest bow of the run)
void bowed_response(const lat::System& s, const std::string& body, ThermalRun& r, double t_restart, double bow_phase,
                    const std::vector<double>& speeds, const std::vector<int>& unbalances);
// largest amplitude over the shaft at point k of a response
double bowed_amplitude(const lat::System& s, const std::string& body, const lat::Response& q, int k);
// speeds at and beside the peaks of this amplitude (lat::peak_speeds); undamped: also the resonances without damping
std::vector<double> bowed_peaks(const lat::System& s, const std::string& body, const ThermalRun& r, double bow_phase,
                                const std::vector<int>& unbalances, double prominence,
                                std::vector<double>* undamped = nullptr);

// ---- used by the builder of the lateral deck
const std::vector<std::string>& thermal_keys();
// profiles: those of the deck; geometry: segments and disks of the shafts that come from a profile, by their names
void build_thermal(const std::vector<Block>& blocks, const std::map<std::string, double>& params,
                   const lat::Model& model, const Profiles& profiles,
                   const std::map<std::string, lat::ShaftGeometry>& geometry, ThermalDeck& out);
void thermal_options(detail::Props& p, const std::map<std::string, double>& params, bool steady, ThermalOptions& o);

}  // namespace deck
}  // namespace rd
