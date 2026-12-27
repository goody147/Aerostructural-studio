/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * builder.cpp - model from the blocks of an input deck (builder.hpp; keywords in doc/INPUT.md).
 */
#include "deck/builder.hpp"

#include "deck/curve_input.hpp"
#include "deck/engine.hpp"
#include "deck/info.hpp"
#include "deck/internal.hpp"
#include "deck/law_input.hpp"
#include "deck/points.hpp"
#include "geom/sections.hpp"
#include "lat/nonlinear.hpp"
#include "lat/shaft_geometry.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <functional>
#include <initializer_list>
#include <map>
#include <set>

#include "mb/dynamics.hpp"

namespace rd {
namespace deck {

using namespace detail;

const char* kind_name(ObjectKind k) {
    static const char* n[N_OBJ] = {"node", "beam", "rigid body", "spring", "rotary load", "joint", "gear mesh",
                                   "engine", "governor", "rotor", "wing", "model"};
    return n[k];
}

namespace {

const double kPi = 3.14159265358979323846;

typedef Eigen::Vector3d V3;
V3 vec3(const Block& b, const Params& p) {
    const std::vector<double> v = nums(b, p, 3, 3);
    return V3(v[0], v[1], v[2]);
}

// ------------------------------------------------------------------------------------------------- builder
struct Builder {
    BuiltModel& bm;
    Model& m;
    Params P;
    std::map<std::string, double> overrides;
    std::map<std::string, std::string> expressions;
    std::set<std::string> overrides_used;
    std::map<std::string, TimeFunction> tfs;
    struct Material {
        double E = 0.0, nu = 0.0, rho = 0.0;
    };
    std::map<std::string, Material> materials;
    std::map<std::string, Section> sections;
    std::map<std::string, std::pair<double, double>> section_radii;  // outer and inner radius of the round sections
    std::map<std::string, Mat6> section_mass;
    struct Airfoil {
        std::vector<AirfoilTable> tables;
        std::vector<double> tc;  // thickness ratio of each table (family)
    };
    std::map<std::string, Airfoil> airfoils;
    std::map<std::string, int> sensor_names, motion_names, load_names, analysis_names;
    std::vector<std::pair<int, std::string>> fuel_links;  // engine, governor name
    std::vector<const Block*> fuel_link_blocks;
    std::vector<std::pair<int, std::string>> joint_links;  // joint, governor name
    std::vector<const Block*> joint_link_blocks;
    std::vector<double> elem_twist;  // structural twist of the beam elements, by element (beams with @TWIST)
    std::map<std::string, EngineModelText> engine_models;  // engine models by name
    std::set<const Block*> engine_models_read;
    bool spatial_momenta = true;
    bool after_time = false;  // the last static or time analysis read is a time analysis
    // Propeller: a rotor whose blades the program builds, a beam for each blade from the root to the tip radius with
    // a joint at its root. The propeller turns its blades (turn) or only their airfoils with a governed pitch. A
    // left-handed propeller is the mirror image of the right-handed one with the same data: section axis 2 points in
    // the direction of rotation as before and section axis 3 against the thrust, so the angles about the span
    // change sign, and the sections and airfoils are mirrored.
    struct Propeller {
        Named item;
        std::shared_ptr<Props> props;
        int hub = -1;  // node, -1: the ground
        V3 axis = V3::UnitX(), center = V3::Zero();
        double sense = 1.0, R = 0.0, r0 = 0.0;
        double pitch = 0.0;                      // at the start: the pitch at which the blades are built
        std::function<double(double)> schedule;  // pitch against time
        const Block* governor = nullptr;         // @PITCH_GOVERNOR
        bool turn = true;
        int elements = 0;                        // beam elements of a blade
        std::vector<int> beams;                  // beam of each blade
        std::vector<V3> span;                    // its direction
    };
    std::vector<Propeller> propellers;
    std::vector<const Block*> node_blocks;       // of @NODE_DEFINITION

    explicit Builder(BuiltModel& b) : bm(b), m(b.m) {}

    void add_name(ObjectKind k, const std::string& name, int idx, const Block& where) {
        if (bm.index[k].count(name)) fail(where, std::string("a ") + kind_name(k) + " named '" + name + "' exists");
        bm.index[k][name] = idx;
        if (int(bm.names[k].size()) <= idx) bm.names[k].resize(idx + 1);
        if (bm.names[k][idx].empty()) bm.names[k][idx] = name;
    }
    int lookup(ObjectKind k, const std::string& name, const Block& where) const {
        const auto it = bm.index[k].find(name);
        if (it == bm.index[k].end()) fail(where, std::string("no ") + kind_name(k) + " named '" + name + "'");
        return it->second;
    }
    bool has_name(ObjectKind k, const std::string& name) const { return bm.index[k].count(name) != 0; }
    int node(const std::string& name, const Block& where, bool ground_ok) const {
        if (upper(name) == "GROUND") {
            if (!ground_ok) fail(where, "GROUND is not allowed here");
            return -1;
        }
        return lookup(OBJ_NODE, name, where);
    }
    std::pair<int, int> node_pair(const Block& b) const {
        const auto& v = values(b);
        if (v.size() != 2) fail(b, "expected two node names");
        const int na = node(v[0], b, true), nb = node(v[1], b, true);
        if (nb < 0) fail(b, "the second node cannot be GROUND");
        if (na == nb) fail(b, "the two nodes are the same");
        return {na, nb};
    }

    TimeFunction tfun(const Block& b) const {
        const std::string w = word(b);
        const auto it = tfs.find(w);
        if (it != tfs.end()) return it->second;
        TimeFunction f;
        f.e = Expr::parse(w, P, true, b.where() + ": @" + b.key);
        if (f.e.uses_t()) {
            f.type = TimeFunction::EXPRESSION;
        } else {
            f.type = TimeFunction::CONSTANT;
            f.c = f.e.eval();
        }
        return f;
    }
    static std::function<double(double)> fn(const TimeFunction& f) {
        return [f](double t) { return f(t); };
    }

    // ---------------------------------------------------------------------------------------------- parameters
    void parameters(const Block& blk) {
        read_parameters(blk, P, overrides, expressions, overrides_used, bm.params);
    }

    // ---------------------------------------------------------------------------------------------- time functions
    void time_functions(const Block& blk) {
        for (const Named& n : named_items(blk, "TIME_FUNCTION_NAME")) {
            if (tfs.count(n.name)) fail(*n.block, "time function defined twice");
            if (P.count(n.name)) fail(*n.block, "a parameter has the name '" + n.name + "'");
            Props p(*n.block, n.props);
            TimeFunction f;
            const Block* type = p.get("FUNCTION_TYPE");
            const std::string t = type ? option(*type, {"CONSTANT", "TABLE", "TABLE_INTEGRAL", "EXPRESSION"}) : "";
            const Block *e = p.get("EXPRESSION"), *c = p.get("VALUE"), *T = p.get("TIMES"), *V = p.get("VALUES");
            if (t == "EXPRESSION" || (t.empty() && e)) {
                if (!e) fail(*n.block, "@EXPRESSION is required");
                f.type = TimeFunction::EXPRESSION;
                f.e = Expr::parse(word(*e), P, true, e->where() + ": @EXPRESSION");
            } else if (t == "CONSTANT" || (t.empty() && c)) {
                if (!c) fail(*n.block, "@VALUE is required");
                f.type = TimeFunction::CONSTANT;
                f.c = num(*c, P);
            } else if (t == "TABLE" || t == "TABLE_INTEGRAL" || (t.empty() && T)) {
                if (!T || !V) fail(*n.block, "@TIMES and @VALUES are required");
                f.type = t == "TABLE_INTEGRAL" ? TimeFunction::TABLE_INTEGRAL : TimeFunction::TABLE;
                f.T = nums(*T, P, 1, 1u << 20);
                f.V = nums(*V, P, f.T.size(), f.T.size());
                for (size_t i = 1; i < f.T.size(); ++i)
                    if (!(f.T[i] > f.T[i - 1])) fail(*T, "times must increase");
            } else {
                fail(*n.block, "give @EXPRESSION, @VALUE, or @TIMES and @VALUES");
            }
            p.done();
            tfs[n.name] = f;
        }
    }

    // ---------------------------------------------------------------------------------------------- environment
    void environment(const Block& blk) {
        if (blk.groups.size() != 1 || (!blk.groups[0].has_blocks && !blk.groups[0].values.empty()))
            fail(blk, "expected { properties }");
        Props p(blk, &blk.groups[0]);
        if (const Block* b = p.get("GRAVITY")) m.gravity = vec3(*b, P);
        if (const Block* b = p.get("FRAME_VELOCITY")) m.va = vec3(*b, P);
        if (const Block* b = p.get("FRAME_ANGULAR_VELOCITY")) m.wa = vec3(*b, P);
        if (const Block* b = p.get("RIGID_BODY_MOMENTA"))
            spatial_momenta = option(*b, {"SPATIAL", "BODY"}) == "SPATIAL";
        p.done();
    }

    // ---------------------------------------------------------------------------------------------- sections
    void material_defs(const Block& blk) {  // as in the lateral model
        for (const Named& n : named_items(blk, "MATERIAL_NAME")) {
            if (materials.count(n.name)) fail(*n.block, "material defined twice");
            Props p(*n.block, n.props);
            Material mat;
            mat.E = num(p.need("YOUNG_MODULUS"), P);
            mat.nu = num(p.need("POISSON_RATIO"), P);
            mat.rho = num(p.need("DENSITY"), P);
            if (!(mat.E > 0.0) || !(mat.nu > -1.0 && mat.nu <= 0.5) || !(mat.rho >= 0.0))
                fail(*n.block, "expected a positive modulus, a Poisson ratio in (-1, 0.5] and a density that is not "
                               "negative");
            p.done();
            materials[n.name] = mat;
        }
    }

    // section of one material given by its dimensions: a full or hollow circle, or a full rectangle with the width
    // along axis 2 and the height along axis 3; false if the section has none of these keywords
    bool shaped_section(const Named& n, Props& p, Section& s) {
        const Block *od = p.get("OUTER_DIAMETER"), *id = p.get("INNER_DIAMETER"), *wb = p.get("WIDTH"),
                    *hb = p.get("HEIGHT"), *mb = p.get("MATERIAL_NAME"), *kb = p.get("SHEAR_COEFFICIENT");
        if (!od && !id && !wb && !hb && !mb && !kb) return false;
        if ((od || id) && (wb || hb))
            fail(wb ? *wb : *hb, "give either the diameters of a circle or @WIDTH and @HEIGHT of a rectangle");
        if (!mb || !(od || (wb && hb)))
            fail(*n.block, "a section given by its dimensions needs @MATERIAL_NAME and @OUTER_DIAMETER, or "
                           "@MATERIAL_NAME, @WIDTH and @HEIGHT");
        const auto it = materials.find(word(*mb));
        if (it == materials.end()) fail(*mb, "no material named '" + word(*mb) + "' (@MATERIAL_DEFINITION)");
        const Material& mat = it->second;
        if (!(mat.rho > 0.0))
            fail(*mb, "the material '" + word(*mb) + "' has no mass, but the beam element uses the inverse of the mass "
                      "matrix of its section: give a positive @DENSITY, a small one if the mass does not matter");
        double A, I2, I3, J, kappa;
        if (od) {
            const double ro = num(*od, P) / 2.0, ri = id ? num(*id, P) / 2.0 : 0.0;
            if (!(ro > 0.0 && ri >= 0.0 && ri < ro)) fail(*od, "expected 0 <= inner diameter < outer diameter");
            A = kPi * (ro * ro - ri * ri);
            I2 = I3 = kPi / 4.0 * (std::pow(ro, 4) - std::pow(ri, 4));
            J = 2.0 * I2;
            kappa = lat::cowper(mat.nu, ri / ro);
            section_radii[n.name] = {ro, ri};
        } else {
            const double b = num(*wb, P), h = num(*hb, P);
            if (!(b > 0.0 && h > 0.0)) fail(*wb, "the width and the height must be positive");
            A = b * h;
            I2 = b * h * h * h / 12.0;
            I3 = h * b * b * b / 12.0;
            J = lat::torsion_rectangle(b, h);
            kappa = lat::cowper_rectangle(mat.nu);
        }
        if (kb && upper(word(*kb)) != "COWPER") {
            kappa = num(*kb, P);
            if (!(kappa > 0.0)) fail(*kb, "expected a positive value or COWPER");
        }
        for (const char* key : {"STIFFNESS_MATRIX", "MASS_MATRIX", "AXIAL_STIFFNESS", "SHEAR_STIFFNESS",
                                "TORSIONAL_STIFFNESS", "BENDING_STIFFNESS", "MASS_PER_LENGTH",
                                "MASS_MOMENTS_OF_INERTIA"})
            if (const Block* b = p.get(key))
                fail(*b, "a section with a material and dimensions takes no stiffness and no mass");
        const double G = mat.E / (2.0 * (1.0 + mat.nu));
        s = Section::diagonal(mat.E * A, kappa * G * A, kappa * G * A, G * J, mat.E * I2, mat.E * I3, mat.rho * A,
                              mat.rho * I2, mat.rho * I3);
        return true;
    }

    // The beam element uses the inverse of both matrices of its section
    static void need_positive(const Block& b, const std::string& name, const Mat6& a, bool mass) {
        static const char* const rows[2][6] = {
            {"axial stiffness", "shear stiffness along axis 2", "shear stiffness along axis 3", "torsional stiffness",
             "bending stiffness about axis 2", "bending stiffness about axis 3"},
            {"mass per length", "mass per length", "mass per length", "polar moment of inertia",
             "mass moment of inertia about axis 2", "mass moment of inertia about axis 3"}};
        const std::string hint = mass ? "; take a small value if it does not matter, and for a thin section "
                                        "m h^2 / 12 with its thickness h" : "; take a large value for a rigid beam";
        for (int i = 0; i < 6; ++i)
            if (!(a(i, i) > 0.0))
                fail(b, "the " + std::string(rows[mass][i]) + " of section '" + name + "' must be positive" + hint);
        const Vec6 d = a.diagonal().cwiseSqrt().cwiseInverse();
        if (Eigen::LLT<Mat6>(d.asDiagonal() * a * d.asDiagonal()).info() != Eigen::Success)
            fail(b, std::string("the ") + (mass ? "mass" : "stiffness") + " matrix of section '" + name +
                        "' is not positive definite: a coupling term is too large for its two diagonal terms");
    }

    void section_defs(const Block& blk) {
        for (const Named& n : named_items(blk, "SECTION_NAME")) {
            if (sections.count(n.name)) fail(*n.block, "section defined twice");
            Props p(*n.block, n.props);
            Section s;
            if (shaped_section(n, p, s)) {
                section_damping(p, s);
                p.done();
                sections[n.name] = s;
                continue;
            }
            const Block *K = p.get("STIFFNESS_MATRIX"), *M = p.get("MASS_MATRIX");
            const Block *EA = p.get("AXIAL_STIFFNESS"), *GA = p.get("SHEAR_STIFFNESS"),
                        *GJ = p.get("TORSIONAL_STIFFNESS"), *EI = p.get("BENDING_STIFFNESS"),
                        *mu = p.get("MASS_PER_LENGTH"), *ii = p.get("MASS_MOMENTS_OF_INERTIA");
            if (K && (EA || GA || GJ || EI)) fail(*K, "give either @STIFFNESS_MATRIX or the diagonal stiffnesses");
            if (M && (mu || ii)) fail(*M, "give either @MASS_MATRIX or @MASS_PER_LENGTH and @MASS_MOMENTS_OF_INERTIA");
            if (!K && !(EA && GA && GJ && EI))
                fail(*n.block, "give @MATERIAL_NAME with @OUTER_DIAMETER or with @WIDTH and @HEIGHT, or "
                               "@STIFFNESS_MATRIX, or all of @AXIAL_STIFFNESS, @SHEAR_STIFFNESS, "
                               "@TORSIONAL_STIFFNESS, @BENDING_STIFFNESS");
            if (!M && !(mu && ii)) fail(*n.block, "give @MASS_MATRIX or @MASS_PER_LENGTH and @MASS_MOMENTS_OF_INERTIA");
            // diagonal parts from Section::diagonal (zeros for the parts given as matrices)
            const std::vector<double> ga = K ? std::vector<double>{0, 0} : nums(*GA, P, 2, 2);
            const std::vector<double> ei = K ? std::vector<double>{0, 0} : nums(*EI, P, 2, 2);
            const std::vector<double> im = M ? std::vector<double>{0, 0} : nums(*ii, P, 2, 2);
            s = Section::diagonal(K ? 0.0 : num(*EA, P), ga[0], ga[1], K ? 0.0 : num(*GJ, P), ei[0], ei[1],
                                  M ? 0.0 : num(*mu, P), im[0], im[1]);
            if (K) s.K = matrix6(*K);
            if (M) s.Mass = matrix6(*M);
            need_positive(*n.block, n.name, s.K, false);
            need_positive(*n.block, n.name, s.Mass, true);
            section_damping(p, s);
            p.done();
            sections[n.name] = s;
        }
    }
    void section_damping(Props& p, Section& s) const {
        if (const Block* b = p.get("STRUCTURAL_DAMPING")) {
            s.damping = num(*b, P);
            if (!(s.damping >= 0.0)) fail(*b, "the structural damping must not be negative");
        }
    }
    // 36 values row by row, or the 21 values of the upper triangle row by row (symmetric)
    Mat6 matrix6(const Block& b) const {
        const std::vector<double> v = nums(b, P, 21, 36);
        Mat6 A;
        if (v.size() == 36) {
            for (int i = 0; i < 6; ++i)
                for (int j = 0; j < 6; ++j) A(i, j) = v[6 * i + j];
        } else if (v.size() == 21) {
            int k = 0;
            for (int i = 0; i < 6; ++i)
                for (int j = i; j < 6; ++j) A(i, j) = A(j, i) = v[k++];
        } else {
            fail(b, "expected 21 (upper triangle) or 36 values");
        }
        return A;
    }
    // 6 values (diagonal), 21 or 36
    Mat6 matrix6_or_diag(const Block& b) const {
        if (values(b).size() == 6) {
            const std::vector<double> v = nums(b, P, 6, 6);
            Mat6 A = Mat6::Zero();
            A.diagonal() << v[0], v[1], v[2], v[3], v[4], v[5];
            return A;
        }
        return matrix6(b);
    }

    // ---------------------------------------------------------------------------------------------- nodes, beams
    void node_defs(const Block& blk) {
        for (const Named& n : named_items(blk, "NODE_NAME")) {
            if (upper(n.name) == "GROUND") fail(*n.block, "GROUND is a reserved name");
            Props p(*n.block, n.props);
            const int id = m.add_node(vec3(p.need("POSITION"), P));
            if (const Block* b = p.get("FIXED")) m.nodes[id].fixed = yes(*b);
            p.done();
            add_name(OBJ_NODE, n.name, id, *n.block);
            node_blocks.push_back(n.block);
        }
    }
    // a node that no element holds has no equations of its own: the Jacobian would be singular
    void attached_nodes() const {
        std::vector<char> held(m.nodes.size(), 0);
        auto hold = [&](int n) {
            if (n >= 0) held[n] = 1;
        };
        for (const GebElement& e : m.elems) hold(e.n1), hold(e.n2);
        for (const RigidBody& b : m.bodies) hold(b.node);
        for (const Spring& s : m.springs) hold(s.na), hold(s.nb);
        for (const Joint& j : m.joints) hold(j.na), hold(j.nb);
        for (const Block* b : node_blocks) {
            const int n = lookup(OBJ_NODE, b->groups[0].values[0], *b);
            if (!held[n] && !m.nodes[n].fixed)
                fail(*b, "no beam, rigid body, spring or joint is attached to node '" + bm.names[OBJ_NODE][n] + "'");
        }
    }
    // structural twist of beam element e. The twist of the aerodynamic sections is measured from the section axes
    // without structural twist, so that it does not depend on the twist table of the beam.
    double structural_twist(int e) const { return size_t(e) < elem_twist.size() ? elem_twist[e] : 0.0; }

    // note for stations that are not centered on their elements: the conjugate node loads of a station act at the
    // middle of its element, so the loads of such stations are applied away from their positions
    void station_note(const std::string& what, const Rotor& rt) {
        if (!rt.conjugate_loads) return;
        std::map<int, std::pair<double, double>> sums;  // per element: sum of |w| and of |w| xi
        for (const AeroPoint& q : rt.points) {
            sums[q.elem].first += std::fabs(q.weight);
            sums[q.elem].second += std::fabs(q.weight) * q.xi;
        }
        int count = 0;
        double worst = 0.0;
        for (const auto& kv : sums) {
            const double off = kv.second.first > 0.0 ? 0.5 * std::fabs(kv.second.second) / kv.second.first : 0.0;
            if (off > 1e-6) ++count;
            worst = std::max(worst, off);
        }
        if (count == 0) return;
        char b[320];
        std::snprintf(b, sizeof b,
                      "%s: the stations of %d elements are not centered on them (largest offset %.3g element lengths); "
                      "the loads of a station act at the middle of its element, so their placement error is of first "
                      "order in the element length",
                      what.c_str(), count, worst);
        bm.notes.push_back(b);
    }

    // airloads read the velocities of an element from its momenta in the section frame
    void airload_beam(const BeamInfo& B, const std::string& bn, const Block& bb) const {
        if (m.elems[B.elem0].spatial)
            fail(bb, "beam '" + bn + "' has @MOMENTA {SPATIAL}: airloads need the momenta in the section frame");
    }

    const Section& named_section(const Block& b, const std::string& name) const {
        const auto it = sections.find(name);
        if (it == sections.end()) fail(b, "no section named '" + name + "'");
        return it->second;
    }
    // sections at the positions xs (increasing) from a table of (position, section name) pairs: linear, the end
    // sections outside the table; a position given twice is a step, taken from its upper side
    std::vector<Section> section_table(const Block& tb, const std::vector<double>& xs) const {
        const auto& v = values(tb);
        if (v.empty() || v.size() % 2) fail(tb, "expected pairs of position and section name");
        std::vector<double> eta;
        std::vector<const Section*> at;
        for (size_t i = 0; i < v.size(); i += 2) {
            eta.push_back(eval_number(v[i], P, tb.where() + ": @SECTIONS"));
            at.push_back(&named_section(tb, v[i + 1]));
            if (i > 0 && !(eta[i / 2] >= eta[i / 2 - 1])) fail(tb, "positions must not decrease");
        }
        std::vector<Section> secs;
        for (double x : xs) {
            const size_t i = size_t(std::upper_bound(eta.begin(), eta.end(), x) - eta.begin());
            if (i == 0) {
                secs.push_back(*at[0]);
            } else if (i == eta.size()) {
                secs.push_back(*at[i - 1]);
            } else {
                const double w = (x - eta[i - 1]) / (eta[i] - eta[i - 1]);
                Section s;
                s.K = (1.0 - w) * at[i - 1]->K + w * at[i]->K;
                s.Mass = (1.0 - w) * at[i - 1]->Mass + w * at[i]->Mass;
                s.damping = (1.0 - w) * at[i - 1]->damping + w * at[i]->damping;
                secs.push_back(s);
            }
        }
        return secs;
    }
    // values at the positions xs from a table of (position, value) pairs with increasing positions
    std::vector<double> value_table(const Block& tb, const std::vector<double>& xs, const char* value) const {
        const std::vector<double> v = pairs(tb, P, "position", value);
        std::vector<double> xv, fv;
        for (size_t i = 0; i < v.size(); i += 2) {
            xv.push_back(v[i]);
            fv.push_back(v[i + 1]);
        }
        for (size_t i = 1; i < xv.size(); ++i)
            if (!(xv[i] > xv[i - 1])) fail(tb, "positions must increase");
        std::vector<double> out;
        for (double x : xs) out.push_back(table_value(xv, fv, x));
        return out;
    }

    void beam_defs(const Block& blk) {
        for (const Named& n : named_items(blk, "BEAM_NAME")) {
            Props p(*n.block, n.props);
            const Block& nb = p.need("NODES");
            const auto& nv = values(nb);
            if (nv.size() != 2) fail(nb, "expected the two end nodes");
            const int ia = node(nv[0], nb, false), ib = node(nv[1], nb, false);
            if (ia == ib) fail(nb, "the end nodes are the same");
            const int ne = integer(p.need("NUMBER_OF_ELEMENTS"), P);
            if (ne < 1) fail(*n.block, "at least one element is required");
            const Block *sb = p.get("SECTION_NAME"), *tb = p.get("SECTIONS"), *wb = p.get("TWIST");
            if (sb && tb) fail(*tb, "give either @SECTION_NAME or @SECTIONS");
            if (!sb && !tb) fail(*n.block, "@SECTION_NAME or @SECTIONS is required");
            const Block* ob = p.get("ORIENTATION");
            const V3 b2 = ob ? vec3(*ob, P) : V3(0.0, 1.0, 0.0);
            const Block* mb = p.get("MOMENTA");
            const bool spatial = mb && option(*mb, {"SECTION", "SPATIAL"}) == "SPATIAL";
            p.done();
            BeamInfo bi;
            bi.name = n.name;
            bi.elem0 = int(m.elems.size());
            bi.nelem = ne;
            if (sb && !wb) {  // one section, no twist
                const Section& s = named_section(*sb, word(*sb));
                bi.Mass = s.Mass;
                try {
                    bi.nodes = m.add_beam(ia, ib, ne, b2, s);
                } catch (const std::exception& e) {
                    fail(*n.block, e.what());
                }
            } else {  // section and twist of each element: the values of the tables at the element middle
                std::vector<double> mid;
                for (int k = 0; k < ne; ++k) mid.push_back((k + 0.5) / ne);
                const std::vector<Section> secs =
                    sb ? std::vector<Section>(ne, named_section(*sb, word(*sb))) : section_table(*tb, mid);
                const std::vector<double> twist = wb ? value_table(*wb, mid, "angle") : std::vector<double>();
                bi.Mass = secs[0].Mass;
                for (const Section& s : secs) bi.element_mass.push_back(s.Mass);
                try {
                    bi.nodes = m.add_beam(ia, ib, ne, b2, secs, twist);
                } catch (const std::exception& e) {
                    fail(*n.block, e.what());
                }
                elem_twist.resize(m.elems.size(), 0.0);
                for (size_t k = 0; k < twist.size(); ++k) elem_twist[bi.elem0 + k] = twist[k];
            }
            const std::vector<std::string>& used = values(sb ? *sb : *tb);
            for (size_t i = sb ? 0 : 1; i < used.size(); i += 2) {
                const auto r = section_radii.find(used[i]);
                if (r != section_radii.end() && r->second.first > bi.outer)
                    bi.outer = r->second.first, bi.inner = r->second.second;
            }
            if (spatial)
                for (int e = bi.elem0; e < bi.elem0 + ne; ++e) m.elems[e].spatial = true;
            const int k = int(bm.beams.size());
            add_name(OBJ_BEAM, n.name, k, *n.block);
            bm.beams.push_back(bi);
            for (int j = 0; j <= ne; ++j) add_name(OBJ_NODE, n.name + ":" + std::to_string(j), bi.nodes[j], *n.block);
        }
    }

    void node_loads(const Block& blk) {
        for (const Named& n : named_items(blk, "NODE_LOAD_NAME")) {
            if (load_names.count(n.name)) fail(*n.block, "node load defined twice");
            load_names[n.name] = 1;
            Props p(*n.block, n.props);
            const Block& nb = p.need("NODE_NAME");
            const int id = node(word(nb), nb, false);
            const Block *F = p.get("FORCE"), *M = p.get("MOMENT");
            if (!F && !M) fail(*n.block, "give @FORCE or @MOMENT");
            if (F) m.nodes[id].load.head<3>() += vec3(*F, P);
            if (M) m.nodes[id].load.tail<3>() += vec3(*M, P);
            p.done();
        }
    }

    // ---------------------------------------------------------------------------------------------- elements
    void rigid_bodies(const Block& blk) {
        for (const Named& n : named_items(blk, "RIGID_BODY_NAME")) {
            Props p(*n.block, n.props);
            const Block& nb = p.need("NODE_NAME");
            const int id = node(word(nb), nb, false);
            const double mass = num(p.need("MASS"), P);
            const Block* cb = p.get("MASS_CENTER");
            const V3 c = cb ? vec3(*cb, P) : V3::Zero().eval();
            const Block& ib = p.need("INERTIA");
            const std::vector<double> J = nums(ib, P, 3, 6);
            if (J.size() != 3 && J.size() != 6) fail(ib, "expected Jxx, Jyy, Jzz [, Jxy, Jxz, Jyz]");
            Eigen::Matrix3d Jc = Eigen::Matrix3d::Zero();
            Jc(0, 0) = J[0];
            Jc(1, 1) = J[1];
            Jc(2, 2) = J[2];
            if (J.size() == 6) {
                Jc(0, 1) = Jc(1, 0) = J[3];
                Jc(0, 2) = Jc(2, 0) = J[4];
                Jc(1, 2) = Jc(2, 1) = J[5];
            }
            p.done();
            int k;
            try {
                k = m.add_rigid_body(id, mass, c, Jc);
            } catch (const std::exception& e) {
                fail(*n.block, e.what());
            }
            m.bodies[k].spatial = spatial_momenta;
            add_name(OBJ_BODY, n.name, k, *n.block);
        }
    }

    void springs(const Block& blk) {
        for (const Named& n : named_items(blk, "SPRING_NAME")) {
            Props p(*n.block, n.props);
            const auto nn = node_pair(p.need("NODES"));
            const Block *Kb = p.get("STIFFNESS"), *Cb = p.get("DAMPING"), *Ab = p.get("AXES");
            const Block *Sb = p.get("STATIONARY"), *Fb = p.get("FREE_ROTATION"), *Lb = p.get("NONLINEAR_LAW");
            if (!Kb && !Cb && !Lb) fail(*n.block, "give @STIFFNESS or @DAMPING");
            const Mat6 K = Kb ? matrix6_or_diag(*Kb) : Mat6::Zero().eval();
            const Mat6 C = Cb ? matrix6_or_diag(*Cb) : Mat6::Zero().eval();
            Eigen::Matrix3d A = Eigen::Matrix3d::Identity();
            if (Ab) {
                const std::vector<double> v = nums(*Ab, P, 9, 9);
                for (int j = 0; j < 3; ++j)
                    for (int i = 0; i < 3; ++i) A(i, j) = v[3 * j + i];
            }
            const bool st = Sb ? yes(*Sb) : false;
            const bool fr = Fb ? yes(*Fb) : false;
            p.done();
            int k;
            try {
                k = m.add_spring(nn.first, nn.second, K, C, A, st, fr);
            } catch (const std::exception& e) {
                fail(*n.block, e.what());
            }
            if (Lb) spring_law(*Lb, n.name, k);
            add_name(OBJ_SPRING, n.name, k, *n.block);
        }
    }

    // nonlinear law of a spring in the plane of its axes 2 and 3: a squeeze film or a contact
    void spring_law(const Block& blk, const std::string& name, int k) {
        if (blk.groups.size() != 1 || !blk.groups[0].has_blocks) fail(blk, "expected { @LAW_TYPE {...} ... }");
        Props p(blk, &blk.groups[0]);
        const std::string type = option(p.need("LAW_TYPE"), {"SQUEEZE_FILM", "CONTACT"});
        lat::Law w;
        read_film_or_contact(p, blk, P, type == "SQUEEZE_FILM", w);
        if (const Block* b = p.get("CENTER")) {
            const std::vector<double> c = nums(*b, P, 2, 2);
            w.center[0] = c[0];
            w.center[1] = c[1];
        }
        p.done();
        try {
            int kind = 0;
            double prm[blaw::kNpar], length = 0.0;
            lat::law_parameters(w, "spring '" + name + "'", kind, prm, length);
            m.set_spring_law(k, kind, prm);
        } catch (const std::exception& e) {
            fail(blk, e.what());
        }
    }

    void rotary_loads(const Block& blk) {
        for (const Named& n : named_items(blk, "ROTARY_LOAD_NAME")) {
            Props p(*n.block, n.props);
            const auto nn = node_pair(p.need("NODES"));
            const V3 axis = vec3(p.need("AXIS"), P);
            const Block *c1 = p.get("LINEAR_COEFFICIENT"), *c2 = p.get("QUADRATIC_COEFFICIENT"), *tb = p.get("TORQUE");
            if (!c1 && !c2 && !tb) fail(*n.block, "give @LINEAR_COEFFICIENT, @QUADRATIC_COEFFICIENT or @TORQUE");
            const double a = c1 ? num(*c1, P) : 0.0, b = c2 ? num(*c2, P) : 0.0;
            std::function<double(double)> torque;
            if (tb) torque = fn(tfun(*tb));
            p.done();
            int k;
            try {
                k = m.add_rotary_load(nn.first, nn.second, axis, a, b, torque);
            } catch (const std::exception& e) {
                fail(*n.block, e.what());
            }
            add_name(OBJ_ROTARY_LOAD, n.name, k, *n.block);
        }
    }

    void joints(const Block& blk) {
        for (const Named& n : named_items(blk, "JOINT_NAME")) {
            Props p(*n.block, n.props);
            const std::string t = option(p.need("JOINT_TYPE"), {"CLAMP", "SPHERICAL", "REVOLUTE"});
            const auto nn = node_pair(p.need("NODES"));
            const JointType jt = t == "CLAMP" ? JOINT_CLAMP : t == "SPHERICAL" ? JOINT_SPHERICAL : JOINT_REVOLUTE;
            V3 axis = V3::UnitZ();
            std::function<double(double)> angle;
            const Block *gb = nullptr, *rb = nullptr;
            if (jt == JOINT_REVOLUTE) {
                axis = vec3(p.need("AXIS"), P);
                if (const Block* b = p.get("PRESCRIBED_ROTATION")) angle = fn(tfun(*b));
                gb = p.get("ROTATION_GOVERNOR");
                rb = p.get("RELEASE_TIME");
                if (rb && (!angle || gb))
                    fail(*rb, "a release time belongs to a joint with @PRESCRIBED_ROTATION and without a governor");
            }
            p.done();
            int k;
            try {
                k = m.add_joint(jt, nn.first, nn.second, axis, angle);
            } catch (const std::exception& e) {
                fail(*n.block, e.what());
            }
            if (rb) m.joints[k].release = num(*rb, P);
            if (gb) {  // governors are defined after the joints
                joint_links.emplace_back(k, word(*gb));
                joint_link_blocks.push_back(gb);
            }
            add_name(OBJ_JOINT, n.name, k, *n.block);
        }
    }

    void gears(const Block& blk) {
        for (const Named& n : named_items(blk, "GEAR_NAME")) {
            Props p(*n.block, n.props);
            const Block& nb = p.need("NODES");
            const auto& nv = values(nb);
            if (nv.size() != 2) fail(nb, "expected the nodes of gear 1 and gear 2");
            const int n1 = node(nv[0], nb, false), n2 = node(nv[1], nb, false);
            rdgear::Params G;
            const std::vector<double> rb = nums(p.need("BASE_RADII"), P, 2, 2);
            G.rb1 = rb[0];
            G.rb2 = rb[1];
            if (const Block* b = p.get("NUMBER_OF_TEETH")) {
                const std::vector<double> z = nums(*b, P, 2, 2);
                G.z1 = z[0];
                G.z2 = z[1];
            }
            if (const Block* b = p.get("INTERNAL")) G.internal = yes(*b);
            if (const Block* b = p.get("PRESSURE_ANGLE")) G.alpha_in = num(*b, P);
            if (const Block* b = p.get("BASE_HELIX_ANGLE")) G.beta_b = num(*b, P);
            if (const Block* b = p.get("HELIX_HAND")) {
                G.hand = integer(*b, P);
                if (G.hand != 1 && G.hand != -1) fail(*b, "expected 1 or -1");
            }
            if (const Block* b = p.get("FLANK")) {
                G.flank = integer(*b, P);
                if (G.flank != 1 && G.flank != -1) fail(*b, "expected 1 or -1");
            }
            const Block *km = p.get("MESH_STIFFNESS"), *cr = p.get("CONTACT_RATIO"),
                        *ta = p.get("STIFFNESS_TABLE_ANGLES"), *tk = p.get("STIFFNESS_TABLE_VALUES");
            if (int(km != nullptr) + int(cr != nullptr) + int(ta != nullptr || tk != nullptr) != 1)
                fail(*n.block, "give one of @MESH_STIFFNESS, @CONTACT_RATIO, or @STIFFNESS_TABLE_ANGLES and "
                               "@STIFFNESS_TABLE_VALUES");
            if (km) {
                G.km = num(*km, P);
                if (const Block* b = p.get("STIFFNESS_COSINE_COEFFICIENTS")) G.ka = nums(*b, P, 1, 1000);
                if (const Block* b = p.get("STIFFNESS_SINE_COEFFICIENTS")) G.kb = nums(*b, P, 1, 1000);
            } else if (cr) {
                const std::vector<double> v = nums(*cr, P, 3, 3);
                if (v[2] != std::floor(v[2]) || v[2] < 1)
                    fail(*cr, "the number of harmonics must be a positive integer");
                G.set_contact_ratio(v[0], v[1], int(v[2]));
            } else {
                if (!ta || !tk) fail(*n.block, "give @STIFFNESS_TABLE_ANGLES and @STIFFNESS_TABLE_VALUES");
                G.ktype = 1;
                G.tab_th = nums(*ta, P, 2, 1u << 20);
                G.tab_k = nums(*tk, P, G.tab_th.size(), G.tab_th.size());
            }
            if (const Block* b = p.get("MESH_PHASE")) G.theta0 = num(*b, P);
            if (const Block* b = p.get("MESH_DAMPING")) G.c = num(*b, P);
            if (const Block* b = p.get("TRANSMISSION_ERROR")) G.e0 = num(*b, P);
            if (const Block* b = p.get("TRANSMISSION_ERROR_COSINE_COEFFICIENTS")) G.ea = nums(*b, P, 1, 1000);
            if (const Block* b = p.get("TRANSMISSION_ERROR_SINE_COEFFICIENTS")) G.eb = nums(*b, P, 1, 1000);
            if (const Block* b = p.get("BACKLASH")) {
                G.backlash = num(*b, P);
                G.btype = 1;
                if (const Block* c = p.get("BACKLASH_MODEL"))
                    G.btype = option(*c, {"PIECEWISE", "SMOOTH"}) == "SMOOTH" ? 2 : 1;
                if (const Block* c = p.get("SMOOTHING_WIDTH")) G.eps = num(*c, P);
                if (G.btype == 2 && !(G.eps > 0.0)) fail(*b, "the smooth model needs a positive @SMOOTHING_WIDTH");
            }
            const Block *a1 = p.get("AXIS_1"), *a2 = p.get("AXIS_2");
            const V3 ax1 = a1 ? vec3(*a1, P) : V3::UnitX().eval(), ax2 = a2 ? vec3(*a2, P) : V3::UnitX().eval();
            p.done();
            std::string note;
            int k;
            try {
                k = m.add_gear(n1, n2, G, ax1, ax2, &note);
            } catch (const std::exception& e) {
                fail(*n.block, e.what());
            }
            // more than a rounded distance of the axes: 0.1 deg
            const bool other = std::fabs(G.alpha_in - m.gears[k].mesh.alpha) > 1.75e-3;
            if (!note.empty())
                bm.notes.push_back((other ? "warning: " : "") + n.block->where() + ": gear mesh '" + n.name + "': " +
                                   note);
            add_name(OBJ_GEAR, n.name, k, *n.block);
        }
    }

    void governors(const Block& blk) {
        for (const Named& n : named_items(blk, "GOVERNOR_NAME")) {
            Props p(*n.block, n.props);
            rdgovernor::Params G;
            const Block& sb = p.need("SPEED_NODE");
            std::vector<int> nodes{node(word(sb), sb, false)};
            if (const Block* b = p.get("REFERENCE_NODE")) nodes.push_back(node(word(*b), *b, false));
            if (const Block* b = p.get("AXIS")) {
                const V3 a = vec3(*b, P);
                G.a0[0] = a[0];
                G.a0[1] = a[1];
                G.a0[2] = a[2];
            }
            if (const Block* b = p.get("SENSE")) G.sense = option(*b, {"DIRECT", "REVERSE"}) == "DIRECT" ? 1 : -1;
            if (const Block* b = p.get("PROPORTIONAL_GAIN")) G.kp = num(*b, P);
            if (const Block* b = p.get("INTEGRAL_GAIN")) G.ki = num(*b, P);
            if (const Block* b = p.get("DERIVATIVE_GAIN")) G.kd = num(*b, P);
            if (const Block* b = p.get("DERIVATIVE_FILTER_TIME")) G.tau_d = num(*b, P);
            if (const Block* b = p.get("OFFSET")) G.offset = num(*b, P);
            G.tau = num(p.need("ACTUATOR_TIME_CONSTANT"), P);
            if (const Block* b = p.get("LIMITS")) {
                const std::vector<double> v = nums(*b, P, 2, 2);
                G.has_limits = 1;
                G.lo = v[0];
                G.hi = v[1];
            }
            if (const Block* b = p.get("LIMITS_ON")) {
                if (!G.has_limits) fail(*b, "@LIMITS is required");
                G.limit_at_output = option(*b, {"COMMAND", "OUTPUT"}) == "OUTPUT" ? 1 : 0;
            }
            if (const Block* b = p.get("RATE_LIMIT")) G.rate = num(*b, P);
            if (const Block* b = p.get("ANTI_WINDUP")) G.anti_windup = yes(*b) ? 1 : 0;
            if (const Block* b = p.get("INITIAL_INTEGRAL")) G.x0 = num(*b, P);
            if (const Block* b = p.get("INITIAL_OUTPUT")) {
                G.y0 = num(*b, P);
                G.y0_given = 1;
            }
            const TimeFunction ref = tfun(p.need("REFERENCE_SPEED"));
            p.done();
            int k;
            try {
                k = m.add_governor(G, nodes, fn(ref));
            } catch (const std::exception& e) {
                fail(*n.block, e.what());
            }
            add_name(OBJ_GOVERNOR, n.name, k, *n.block);
        }
    }

    // engine models: the engine file text written from each, checked by reading it
    void engine_model_defs(const Block& blk) {
        if (!engine_models_read.insert(&blk).second) return;  // read before for an engine point
        for (const Named& n : named_items(blk, "ENGINE_MODEL_NAME")) {
            if (engine_models.count(n.name)) fail(*n.block, "engine model defined twice");
            const gas::EngineModel em = read_engine_model(n, P);
            EngineModelText t;
            try {
                t.text = em.file_text();
                gas::load_engine_text(t.text, "engine model '" + n.name + "'");
            } catch (const std::exception& e) {
                fail(*n.block, e.what());
            }
            for (const gas::SpoolSpec& sp : em.spools) {
                t.spools.push_back(sp.name);
                t.offtake_power.push_back(sp.offtake_power);
            }
            engine_models[n.name] = t;
        }
    }

    void engines(const Block& blk) {
        for (const Named& n : named_items(blk, "ENGINE_NAME")) {
            Props p(*n.block, n.props, {"SPOOL_NAME"});
            const Block *fb = p.get("ENGINE_FILE"), *mb = p.get("ENGINE_MODEL");
            if (!fb && !mb) fail(*n.block, "@ENGINE_FILE or @ENGINE_MODEL is required");
            if (fb && mb) fail(*mb, "give either @ENGINE_FILE or @ENGINE_MODEL");
            const EngineModelText* em = nullptr;
            if (mb) {
                const auto it = engine_models.find(word(*mb));
                if (it == engine_models.end()) fail(*mb, "no engine model named '" + word(*mb) + "'");
                em = &it->second;
            }
            rdengine::Params E;
            std::vector<int> slots;  // model nodes of the attached-node slots
            auto slot = [&](int nd) {
                for (size_t i = 0; i < slots.size(); ++i)
                    if (slots[i] == nd) return int(i);
                slots.push_back(nd);
                return int(slots.size()) - 1;
            };
            const std::vector<const Block*> spools = p.all("SPOOL_NAME");
            if (spools.empty()) fail(*n.block, "at least one @SPOOL_NAME block is required");
            if (spools.size() > size_t(GP_MAXSPOOL)) fail(*n.block, "too many spools");
            E.nspool = int(spools.size());
            std::vector<std::string> spool_names;
            std::vector<TimeFunction> qacc(spools.size());
            std::vector<bool> has_qacc(spools.size(), false);
            for (size_t k = 0; k < spools.size(); ++k) {
                const Block& sb = *spools[k];
                if (sb.groups.empty() || sb.groups[0].has_blocks || sb.groups[0].values.size() != 1)
                    fail(sb, "expected {name} { properties }");
                const std::string sname = sb.groups[0].values[0];
                if (!valid_name(sname)) fail(sb, "invalid spool name");
                if (std::find(spool_names.begin(), spool_names.end(), sname) != spool_names.end())
                    fail(sb, "spool name used twice");
                spool_names.push_back(sname);
                Props q(sb, sb.groups.size() == 2 && sb.groups[1].has_blocks ? &sb.groups[1] : nullptr);
                rdengine::SpoolSpec& sp = E.sp[k];
                const std::string mode = option(q.need("SPOOL_MODE"), {"NODE", "INTERNAL", "GEARED"});
                if (mode == "NODE") {
                    sp.mode = 0;
                    const Block& nb = q.need("NODE_NAME");
                    sp.node = slot(node(word(nb), nb, false));
                } else if (mode == "GEARED") {
                    sp.mode = 2;
                    const Block& nb = q.need("NODE_NAME");
                    sp.node = slot(node(word(nb), nb, false));
                    sp.ratio = num(q.need("GEAR_RATIO"), P);
                    sp.J = num(q.need("INERTIA"), P);
                } else {
                    sp.mode = 1;
                    sp.J = num(q.need("INERTIA"), P);
                    if (const Block* b = q.get("INITIAL_SPEED")) sp.omega0 = num(*b, P);
                    if (const Block* b = q.get("OUTPUT_NODE")) {
                        sp.out = slot(node(word(*b), *b, false));
                        if (const Block* r = q.get("GEAR_RATIO")) sp.ratio = num(*r, P);
                        sp.k = num(q.need("SHAFT_STIFFNESS"), P);
                        if (const Block* c = q.get("SHAFT_DAMPING")) sp.c = num(*c, P);
                        if (const Block* d = q.get("INITIAL_TWIST")) sp.delta0 = num(*d, P);
                    }
                }
                if (const Block* b = q.get("ACCESSORY_TORQUE")) {
                    qacc[k] = tfun(*b);
                    has_qacc[k] = true;
                }
                q.done();
            }
            if (const Block* b = p.get("CASING_NODE")) E.casing = slot(node(word(*b), *b, false));
            if (const Block* b = p.get("AXIS")) {
                const V3 a = vec3(*b, P);
                E.a0[0] = a[0];
                E.a0[1] = a[1];
                E.a0[2] = a[2];
            }
            if (const Block* b = p.get("THRUST_AXIS")) {
                if (E.casing < 0) fail(*b, "the thrust acts on the casing node: @CASING_NODE is required");
                const V3 t = vec3(*b, P);
                E.thrust = 1;
                E.t0[0] = t[0];
                E.t0[1] = t[1];
                E.t0[2] = t[2];
            }
            const Block *wf = p.get("FUEL_FLOW"), *fg = p.get("FUEL_GOVERNOR");
            if (wf && fg) fail(*fg, "give either @FUEL_FLOW or @FUEL_GOVERNOR");
            const Block *alt = p.get("ALTITUDE"), *mach = p.get("MACH_NUMBER"), *dT = p.get("TEMPERATURE_OFFSET");
            const Block* st = p.get("START_TIME");
            p.done();
            if (em) {  // the spools of the element are those of the engine model, in its order
                if (spool_names.size() != em->spools.size())
                    fail(*mb, "the engine model has " + std::to_string(em->spools.size()) +
                                  " spools, the element defines " + std::to_string(spool_names.size()));
                for (size_t s = 0; s < spool_names.size(); ++s)
                    if (spool_names[s] != em->spools[s])
                        fail(*spools[s], "spool " + std::to_string(s + 1) + " of the engine model is named '" +
                                             em->spools[s] + "'");
            }
            int k;
            try {
                k = em ? m.add_engine_text(em->text, "engine model '" + word(*mb) + "'", E, slots)
                       : m.add_engine(find_file(dir_of(fb->file), word(*fb)), E, slots);
            } catch (const std::exception& e) {
                fail(*n.block, e.what());
            }
            EngineElem& el = m.engines[k];
            if (wf) el.Wf = fn(tfun(*wf));
            if (alt) el.alt = fn(tfun(*alt));
            if (mach) el.mach = fn(tfun(*mach));
            if (dT) el.dT = fn(tfun(*dT));
            if (st) el.start = num(*st, P);
            for (size_t s = 0; s < spools.size(); ++s)
                if (has_qacc[s]) el.Qacc[s] = fn(qacc[s]);
            if (fg) {
                fuel_links.emplace_back(k, word(*fg));
                fuel_link_blocks.push_back(fg);
            }
            add_name(OBJ_ENGINE, n.name, k, *n.block);
            spool_labels.push_back(spool_names);
        }
    }
    std::vector<std::vector<std::string>> spool_labels;

    // ---------------------------------------------------------------------------------------------- initial motions
    void initial_motions(const Block& blk) {
        for (const Named& n : named_items(blk, "INITIAL_MOTION_NAME")) {
            if (motion_names.count(n.name)) fail(*n.block, "initial motion defined twice");
            motion_names[n.name] = 1;
            Props p(*n.block, n.props);
            InitialMotion im;
            im.name = n.name;
            im.where = n.block->where();
            const Block& ob = p.need("OBJECTS");
            for (const std::string& o : values(ob)) {
                const bool body = bm.index[OBJ_BODY].count(o) != 0, beam = bm.index[OBJ_BEAM].count(o) != 0;
                const Propeller* pr = nullptr;
                for (const Propeller& q : propellers)
                    if (q.item.name == o) pr = &q;
                if (body && beam) fail(ob, "'" + o + "' names a rigid body and a beam");
                if (pr && (body || beam)) fail(ob, "'" + o + "' names a propeller and a rigid body or beam");
                if (body) im.bodies.push_back(bm.index[OBJ_BODY][o]);
                else if (beam) im.beams.push_back(bm.index[OBJ_BEAM][o]);
                else if (pr) im.beams.insert(im.beams.end(), pr->beams.begin(), pr->beams.end());
                else fail(ob, "no rigid body, beam or propeller named '" + o + "'");
            }
            if (const Block* b = p.get("ANGULAR_VELOCITY")) im.W = vec3(*b, P);
            im.Wv = im.W;
            if (const Block* b = p.get("ORBIT_ANGULAR_VELOCITY")) im.Wv = vec3(*b, P);
            if (const Block* b = p.get("VELOCITY")) {
                im.v0 = vec3(*b, P);
                im.has_v0 = true;
            }
            if (const Block* b = p.get("CENTER")) {
                im.c = vec3(*b, P);
                im.has_c = true;
            }
            p.done();
            bm.motions.push_back(im);
        }
    }

    // ---------------------------------------------------------------------------------------------- airfoils
    void airfoil_defs(const Block& blk) {
        for (const Named& n : named_items(blk, "AIRFOIL_NAME")) {
            if (airfoils.count(n.name)) fail(*n.block, "airfoil defined twice");
            Props p(*n.block, n.props);
            const Block& fb = p.need("FILES");
            const std::vector<std::string>& files = values(fb);
            if (files.empty()) fail(fb, "expected at least one file");
            Airfoil a;
            for (const std::string& f : files) {
                try {
                    a.tables.push_back(read_c81(find_file(dir_of(fb.file), f)));
                } catch (const std::exception& e) {
                    fail(fb, e.what());
                }
            }
            if (const Block* b = p.get("THICKNESS_RATIOS")) {
                a.tc = nums(*b, P, files.size(), files.size());
                for (size_t i = 1; i < a.tc.size(); ++i)
                    if (!(a.tc[i] > a.tc[i - 1])) fail(*b, "thickness ratios must increase");
                for (size_t i = 1; i < a.tables.size(); ++i) {
                    try {
                        blend_tables(a.tables[0], a.tables[i], 0.0);
                    } catch (const std::exception& e) {
                        fail(fb, e.what());
                    }
                }
            } else if (files.size() > 1) {
                fail(*n.block, "@THICKNESS_RATIOS is required with more than one file");
            } else {
                a.tc = {0.0};
            }
            p.done();
            airfoils[n.name] = a;
        }
    }

    // ---------------------------------------------------------------------------------------------- rotors
    // value at x of a table of (x, value) pairs, x increasing: linear, end values held outside (numpy.interp)
    static double table_value(const std::vector<double>& xv, const std::vector<double>& fv, double x) {
        const size_t n = xv.size();
        if (!(x >= xv[0])) return fv[0];
        if (x >= xv[n - 1]) return fv[n - 1];
        const size_t i = size_t(std::upper_bound(xv.begin(), xv.end(), x) - xv.begin()) - 1;
        if (xv[i] == x) return fv[i];
        const double slope = (fv[i + 1] - fv[i]) / (xv[i + 1] - xv[i]);
        return slope * (x - xv[i]) + fv[i];
    }

    // unsteady airloads, dynamic stall and node loads of a rotor or wing
    void airloads_options(Props& p, Rotor& rt) {
        if (const Block* b = p.get("UNSTEADY_AIRLOADS")) rt.unsteady = yes(*b);
        if (const Block* b = p.get("LIFT_CURVE_SLOPE")) {
            if (!rt.unsteady) fail(*b, "only with @UNSTEADY_AIRLOADS {YES}");
            if (upper(word(*b)) == "TABLE") {
                rt.slope_table = true;
            } else {
                rt.lift_slope = num(*b, P);
                if (!(rt.lift_slope > 0.0)) fail(*b, "positive value expected");
            }
        }
        if (const Block* b = p.get("LIFT_SLOPE_ANGLES")) {
            if (!rt.slope_table) fail(*b, "only with @LIFT_CURVE_SLOPE {TABLE}");
            const std::vector<double> v = nums(*b, P, 2, 2);
            if (!(v[1] > v[0])) fail(*b, "expected the lower and the upper angle");
            rt.slope_lo = v[0];
            rt.slope_hi = v[1];
        }
        if (const Block* b = p.get("SPANWISE_DRAG")) rt.span_drag = yes(*b);
        if (const Block* b = p.get("DYNAMIC_STALL")) {
            const std::string t = option(*b, {"NONE", "ONERA", "SNEL"});
            rt.stall = t == "NONE" ? STALL_NONE : t == "ONERA" ? STALL_ONERA : STALL_SNEL;
        }
        // parameters of one stall model, accepted only with that model
        auto only = [&](const char* key, int model) -> const Block* {
            const Block* b = p.get(key);
            if (b && rt.stall != model)
                fail(*b, std::string("only with @DYNAMIC_STALL {") + (model == STALL_ONERA ? "ONERA" : "SNEL") + "}");
            return b;
        };
        if (const Block* b = p.get("STALL_FIT_RANGE")) {
            if (rt.stall == STALL_NONE) fail(*b, "only with @DYNAMIC_STALL {ONERA} or {SNEL}");
            const std::vector<double> v = nums(*b, P, 2, 2);
            if (!(v[1] > v[0])) fail(*b, "expected the lower and the upper angle");
            rt.fit_lo = v[0];
            rt.fit_hi = v[1];
        }
        const char* keys[3] = {"ONERA_LIFT_COEFFICIENTS", "ONERA_DRAG_COEFFICIENTS", "ONERA_MOMENT_COEFFICIENTS"};
        for (int k = 0; k < 3; ++k)
            if (const Block* b = only(keys[k], STALL_ONERA)) {
                const std::vector<double> v = nums(*b, P, 6, 6);
                for (int i = 0; i < 6; ++i) rt.onera[k][i] = v[i];
            }
        if (const Block* b = only("SNEL_COEFFICIENTS", STALL_SNEL)) {
            const std::vector<double> v = nums(*b, P, 2, 2);
            rt.snel_c1 = v[0];
            rt.snel_c2 = v[1];
        }
        if (const Block* b = only("STROUHAL_NUMBER", STALL_SNEL)) {
            rt.snel_ks = num(*b, P);
            if (!(rt.snel_ks > 0.0)) fail(*b, "positive value expected");
        }
        if (const Block* b = only("SNEL_DOWNSTROKE_ANGLE", STALL_SNEL)) rt.snel_alpha_c = num(*b, P);
        if (const Block* b = p.get("NODE_LOADS"))
            rt.conjugate_loads = option(*b, {"LINEAR", "CONJUGATE"}) == "CONJUGATE";
    }

    // vortex wake of a rotor or wing with @INFLOW {FREE_WAKE}
    void wake_options(Props& p, Rotor& rt) {
        WakeOptions& w = rt.vortex;
        auto get = [&](const char* key) -> const Block* {
            const Block* b = p.get(key);
            if (b && rt.inflow != INFLOW_WAKE) fail(*b, "only with @INFLOW {FREE_WAKE}");
            return b;
        };
        auto positive = [&](const Block& b) {
            const double v = num(b, P);
            if (!(v > 0.0)) fail(b, "positive value expected");
            return v;
        };
        if (const Block* b = get("WAKE_GEOMETRY")) w.free_geometry = option(*b, {"FREE", "RIGID"}) == "FREE";
        if (const Block* b = get("SHED_VORTICITY")) w.shed = yes(*b);
        if (const Block* b = get("CORE_RADIUS")) w.core = positive(*b);
        if (const Block* b = get("CORE_GROWTH")) {
            w.growth = num(*b, P);
            if (!(w.growth >= 0.0)) fail(*b, "the growth must not be negative");
        }
        if (const Block* b = get("WAKE_REFERENCE_SPEED")) w.speed = positive(*b);
        if (rt.wing) {
            if (const Block* b = get("WAKE_LENGTH")) w.length = positive(*b);
            if (const Block* b = get("WAKE_STEPS")) {
                w.steps = integer(*b, P);
                if (w.steps < 5) fail(*b, "at least 5 steps are required");
            }
        } else {
            if (const Block* b = get("WAKE_REVOLUTIONS")) w.revolutions = positive(*b);
            if (const Block* b = get("WAKE_STEPS_PER_REVOLUTION")) {
                w.steps_per_revolution = integer(*b, P);
                if (w.steps_per_revolution < 8) fail(*b, "at least 8 steps are required");
            }
        }
    }

    // section geometry at the stations xs: a table of (position, value) pairs under tkey or one value per station
    // under lkey; what names the position in messages ("radius" and "radii" for a rotor)
    std::vector<double> station_values(Props& p, const Block& owner, const char* tkey, const char* lkey, bool required,
                                       const std::vector<double>& xs, const char* one, const char* many) {
        const size_t ns = xs.size();
        const Block *tb = p.get(tkey), *lb = p.get(lkey);
        if (tb && lb) fail(*lb, std::string("give either @") + tkey + " or @" + lkey);
        if (lb) return nums(*lb, P, ns, ns);
        std::vector<double> out(ns, 0.0);
        if (!tb) {
            if (required) fail(owner, std::string("@") + tkey + " or @" + lkey + " is required");
            return out;
        }
        const std::vector<double> v = pairs(*tb, P, one, "value");
        std::vector<double> xv, fv;
        for (size_t i = 0; i < v.size(); i += 2) {
            xv.push_back(v[i]);
            fv.push_back(v[i + 1]);
        }
        for (size_t i = 1; i < xv.size(); ++i)
            if (!(xv[i] > xv[i - 1])) fail(*tb, std::string(many) + " must increase");
        for (size_t j = 0; j < ns; ++j) out[j] = table_value(xv, fv, xs[j]);
        return out;
    }

    // center, axis and sense of rotation of a rotor or propeller
    void rotor_frame(Props& p, int& hub, V3& axis, V3& center, double& sense) const {
        if (const Block* b = p.get("HUB_NODE")) hub = node(word(*b), *b, true);
        const Block& ab = p.need("AXIS");
        axis = vec3(ab, P);
        if (!(axis.norm() > 0.0)) fail(ab, "zero axis");
        axis.normalize();
        const V3 xh = hub >= 0 ? m.nodes[hub].x0 : V3::Zero().eval();
        center = p.get("CENTER") ? vec3(*p.get("CENTER"), P) : xh;
        if (const Block* b = p.get("ROTATION")) sense = option(*b, {"RIGHT", "LEFT"}) == "RIGHT" ? 1.0 : -1.0;
    }

    void rotor_defs(const Block& blk) {
        for (const Named& n : named_items(blk, "ROTOR_NAME")) {
            Props p(*n.block, n.props, {"BLADE"});
            rotor(n, p, nullptr);
        }
    }

    // rotor n on the beams of its @BLADE blocks or, with pr, on the blades of a propeller
    void rotor(const Named& n, Props& p, const Propeller* pr) {
        Rotor rt;
        rt.name = n.name;
        V3 c;
        rotor_frame(p, rt.hub, rt.a0, c, rt.sense);
        const V3 xh = rt.hub >= 0 ? m.nodes[rt.hub].x0 : V3::Zero().eval();
        rt.c0 = c - xh;
        rt.R = num(p.need("RADIUS"), P);
        if (const Block* b = p.get("ROOT_RADIUS")) rt.r_root = num(*b, P);
        if (!(rt.R > 0.0) || rt.r_root < 0.0 || !(rt.r_root < rt.R)) fail(*n.block, "bad @RADIUS or @ROOT_RADIUS");
        if (const Block* b = p.get("AIR_DENSITY")) rt.rho = num(*b, P);
        if (const Block* b = p.get("SPEED_OF_SOUND")) rt.a_sound = num(*b, P);
        if (const Block* b = p.get("AIR_VELOCITY")) rt.v_air = vec3(*b, P);
        if (const Block* b = p.get("INFLOW")) {
            const std::string t = option(*b, {"NONE", "UNIFORM", "ANNULUS", "PETERS_HE", "FREE_WAKE"});
            rt.inflow = t == "NONE"        ? INFLOW_NONE
                        : t == "UNIFORM"   ? INFLOW_UNIFORM
                        : t == "ANNULUS"   ? INFLOW_ANNULUS
                        : t == "PETERS_HE" ? INFLOW_PETERS_HE
                                           : INFLOW_WAKE;
        }
        wake_options(p, rt);
        {
            const Block *mb = p.get("NUMBER_OF_MODES"), *eb = p.get("AZIMUTH_REFERENCE");
            if (rt.inflow == INFLOW_PETERS_HE) {
                const Block& b = p.need("NUMBER_OF_MODES");
                rt.ph_order = integer(b, P);
                if (rt.ph_order < 0 || rt.ph_order > 12)
                    fail(b, "expected 0 to 12, found " + std::to_string(rt.ph_order));
                if (eb) {
                    rt.e_ref = vec3(*eb, P);
                    if (!(rt.e_ref.norm() > 0.0)) fail(*eb, "zero azimuth reference");
                }
            } else if (mb || eb) {
                fail(mb ? *mb : *eb, "only with @INFLOW {PETERS_HE}");
            }
            if (const Block* b = p.get("WAKE_LOADING")) {
                if (rt.inflow != INFLOW_PETERS_HE) fail(*b, "only with @INFLOW {PETERS_HE}");
                rt.wake_normal = option(*b, {"THRUST", "SECTION_NORMAL_FORCE"}) == "SECTION_NORMAL_FORCE";
            }
        }
        airloads_options(p, rt);
        if (const Block* b = p.get("TIP_LOSS")) rt.tip_loss = yes(*b);
        if (const Block* b = p.get("ROOT_LOSS")) rt.hub_loss = yes(*b);
        if (const Block* b = p.get("SWIRL")) rt.swirl = yes(*b);
        // pitch of the airfoils relative to the section axes of the beams: those of a propeller are built at its
        // pitch, so the output of a governor that turns the airfoils replaces it
        double pitch = 0.0;
        if (!pr) {
            pitch = p.get("PITCH") ? num(*p.get("PITCH"), P) : 0.0;
            if (const Block* b = p.get("PITCH_GOVERNOR")) rt.pitch_gov = lookup(OBJ_GOVERNOR, word(*b), *b);
        } else if (pr->governor && !pr->turn) {
            pitch = -pr->pitch;
            rt.pitch_gov = lookup(OBJ_GOVERNOR, word(*pr->governor), *pr->governor);
        }
        const Block& afb = p.need("AIRFOIL_NAME");
        const auto ait = airfoils.find(word(afb));
        if (ait == airfoils.end()) fail(afb, "no airfoil named '" + word(afb) + "'");
        Airfoil af = ait->second;
        if (pr && pr->sense < 0.0)
            for (AirfoilTable& t : af.tables) t = mirrored(t);
        // stations: radii and integration weights, the same on every blade
        std::vector<double> rs, ws;
        const Block *sb = p.get("STATIONS"), *wb = p.get("WEIGHTS"), *nsb = p.get("NUMBER_OF_STATIONS");
        const Block* peb = pr ? p.get("STATIONS_PER_ELEMENT") : nullptr;
        if (peb && (nsb || sb || wb))
            fail(*peb, "give one of @STATIONS_PER_ELEMENT, @NUMBER_OF_STATIONS and @STATIONS with @WEIGHTS");
        if (pr && !nsb && !sb && !wb) {  // Gauss points on every element
            const int ng = peb ? integer(*peb, P) : 4;
            if (ng < 1 || ng > 64) fail(*peb, "expected 1 to 64 stations");
            std::vector<double> x, w;
            geom::gauss_legendre(ng, x, w);
            const double h = (pr->R - pr->r0) / pr->elements;
            for (int e = 0; e < pr->elements; ++e)
                for (int j = 0; j < ng; ++j) {
                    rs.push_back(pr->r0 + (e + 0.5 + 0.5 * x[j]) * h);
                    ws.push_back(0.5 * h * w[j]);
                }
        } else if (nsb) {
            if (sb || wb) fail(*nsb, "give either @NUMBER_OF_STATIONS or @STATIONS and @WEIGHTS");
            const int ns = integer(*nsb, P);
            if (ns < 1) fail(*nsb, "at least one station is required");
            const double h = (rt.R - rt.r_root) / ns;
            for (int j = 0; j < ns; ++j) {
                rs.push_back(rt.r_root + (j + 0.5) * h);
                ws.push_back(h);
            }
        } else {
            if (!sb || !wb) fail(*n.block, "give @NUMBER_OF_STATIONS, or @STATIONS and @WEIGHTS");
            rs = nums(*sb, P, 1, 1u << 20);
            ws = nums(*wb, P, rs.size(), rs.size());
        }
        const size_t ns = rs.size();
        // section geometry at the stations: a table of (radius, value) pairs or one value per station
        auto geometry = [&](const char* tkey, const char* lkey, bool required) {
            return station_values(p, *n.block, tkey, lkey, required, rs, "radius", "radii");
        };
        const std::vector<double> chord = geometry("CHORD", "STATION_CHORDS", true);
        const std::vector<double> twist = geometry("TWIST", "STATION_TWISTS", false);
        std::vector<double> rtc = rs;  // radii at which the thickness ratio of each station is taken
        if (const Block* b = pr ? p.get("THICKNESS_BANDS") : nullptr) {
            const int nb = integer(*b, P);
            if (nb < 1) fail(*b, "positive value expected");
            const double h = (pr->R - pr->r0) / nb;
            for (double& r : rtc)
                r = pr->r0 + (std::min(std::max(std::floor((r - pr->r0) / h), 0.0), nb - 1.0) + 0.5) * h;
        }
        const std::vector<double> tc = station_values(p, *n.block, "THICKNESS_RATIO", "STATION_THICKNESS_RATIOS",
                                                      af.tables.size() > 1, rtc, "radius", "radii");
        const std::vector<double> acv = geometry("AERODYNAMIC_CENTER", "STATION_AERODYNAMIC_CENTERS", false);
        for (size_t j = 0; j < ns; ++j)
            rt.tables.push_back(af.tables.size() > 1 ? family_table(af.tables, af.tc, tc[j]) : af.tables[0]);
        // blades: beams from root to tip; stations placed by the radii of the nodes (linear along an element)
        const std::vector<const Block*> bls = pr ? std::vector<const Block*>(pr->beams.size(), n.block)
                                                 : p.all("BLADE");
        if (bls.empty()) fail(*n.block, "at least one @BLADE is required");
        rt.NB = int(bls.size());
        rt.npb = int(ns);
        const double ts = pr ? pr->sense : 1.0;  // the angles of a left-handed propeller change sign
        auto radius = [&](int nd) {
            const V3 d = m.nodes[nd].x0 - c;
            return (d - d.dot(rt.a0) * rt.a0).norm();
        };
        for (int b = 0; b < rt.NB; ++b) {
            const Block& bb = *bls[b];
            std::vector<int> elems;
            std::vector<double> rad;
            int last = -1;
            for (const std::string& bn : pr ? std::vector<std::string>{bm.beams[pr->beams[b]].name} : values(bb)) {
                const BeamInfo& B = bm.beams[lookup(OBJ_BEAM, bn, bb)];
                if (last >= 0 && B.nodes.front() != last)
                    fail(bb, "beam '" + bn + "' does not start at the last node of the previous beam");
                airload_beam(B, bn, bb);
                for (int e = 0; e < B.nelem; ++e) elems.push_back(B.elem0 + e);
                for (int k = last >= 0 ? 1 : 0; k <= B.nelem; ++k) rad.push_back(radius(B.nodes[k]));
                last = B.nodes.back();
            }
            if (elems.empty()) fail(bb, "expected the beams of the blade");
            for (size_t i = 1; i < rad.size(); ++i)
                if (!(rad[i] > rad[i - 1])) fail(bb, "the node radii must increase from the root to the tip");
            for (size_t j = 0; j < ns; ++j) {
                const double r = rs[j];
                if (!(r >= rad.front() && r <= rad.back()))
                    fail(bb, "station radius " + std::to_string(r) + " lies outside the blade (" +
                                 std::to_string(rad.front()) + " to " + std::to_string(rad.back()) + ")");
                size_t e = 0;
                while (e + 1 < elems.size() && r > rad[e + 1]) ++e;
                // a station on the node of two elements belongs to the inboard one, also when roundoff places it
                // beyond the node, so that the stations of all blades are placed alike
                if (e > 0 && r - rad[e] <= 1e-9 * rt.R) --e;
                AeroPoint q;
                q.elem = elems[e];
                q.xi = std::min(1.0, -1.0 + 2.0 * (r - rad[e]) / (rad[e + 1] - rad[e]));
                q.weight = ws[j];
                q.chord = chord[j];
                q.twist = pitch + ts * twist[j] - structural_twist(q.elem);
                q.ac = acv[j];
                q.table = int(j);
                q.blade = b;
                q.station = int(j);
                rt.points.push_back(q);
            }
        }
        p.done();
        station_note(n.block->where() + ": rotor '" + n.name + "'", rt);
        int k;
        try {
            k = m.add_rotor(rt);
        } catch (const std::exception& e) {
            fail(*n.block, e.what());
        }
        add_name(OBJ_ROTOR, n.name, k, *n.block);
    }

    // ---------------------------------------------------------------------------------------------- propellers
    // table of the airfoil turned over: c_l(-alpha) and c_m(-alpha) with the opposite sign, c_d(-alpha)
    static AirfoilTable mirrored(const AirfoilTable& a) {
        AirfoilTable t = a;
        for (int k = 0; k < 3; ++k) {
            const size_t na = a.alpha[k].size(), nm = a.mach[k].size();
            for (size_t i = 0; i < na; ++i) {
                t.alpha[k][i] = -a.alpha[k][na - 1 - i];
                for (size_t j = 0; j < nm; ++j)
                    t.c[k][i * nm + j] = (k == 1 ? 1.0 : -1.0) * a.c[k][(na - 1 - i) * nm + j];
            }
        }
        t.name = a.name + " (mirrored)";
        return t;
    }
    // section mirrored in the plane of axes 1 and 2: force and velocity change sign along axis 3, moment and angular
    // velocity (axial vectors) along axes 1 and 2
    static void mirror(Section& s) {
        Eigen::Matrix<double, 6, 1> t;
        t << 1.0, 1.0, -1.0, -1.0, -1.0, 1.0;
        s.K = (t.asDiagonal() * s.K * t.asDiagonal()).eval();
        s.Mass = (t.asDiagonal() * s.Mass * t.asDiagonal()).eval();
    }

    // blades of the propellers: nodes and beams
    void propeller_blades(const Block& blk) {
        for (const Named& n : named_items(blk, "PROPELLER_NAME")) {
            for (const Propeller& q : propellers)
                if (q.item.name == n.name) fail(*n.block, "propeller defined twice");
            Propeller q;
            q.item = n;
            q.props = std::make_shared<Props>(*n.block, n.props);
            Props& p = *q.props;
            rotor_frame(p, q.hub, q.axis, q.center, q.sense);
            q.R = num(p.need("RADIUS"), P);
            q.r0 = num(p.need("ROOT_RADIUS"), P);
            if (!(q.r0 >= 0.0 && q.R > q.r0)) fail(*n.block, "bad @RADIUS or @ROOT_RADIUS");
            const int NB = integer(p.need("NUMBER_OF_BLADES"), P);
            q.elements = p.get("ELEMENTS_PER_BLADE") ? integer(*p.get("ELEMENTS_PER_BLADE"), P) : 4;
            if (NB < 1 || q.elements < 1) fail(*n.block, "a propeller has at least one blade of one element");
            // pitch at the start and what changes it
            const Block *pb = p.get("PITCH"), *sb = p.get("PITCH_SCHEDULE"), *mb = p.get("PITCH_MOTION");
            q.governor = p.get("PITCH_GOVERNOR");
            if (sb && (pb || q.governor))
                fail(*sb, "the schedule gives the pitch at every time: @PITCH and @PITCH_GOVERNOR do not go with it");
            if (q.governor && !pb)
                fail(*q.governor, "@PITCH is required: the pitch at the start, the initial output of the governor");
            if (mb && !q.governor) fail(*mb, "only with @PITCH_GOVERNOR");
            if (mb) q.turn = option(*mb, {"BLADES", "AIRFOILS"}) == "BLADES";
            if (!q.turn && q.sense < 0.0) fail(*mb, "with @ROTATION {LEFT} the governor turns the blades");
            if (sb) {
                q.schedule = fn(tfun(*sb));
                q.pitch = q.schedule(0.0);
            } else if (pb) {
                q.pitch = num(*pb, P);
            }
            // sections and structural twist at the middles of the elements
            const Block *one = p.get("SECTION_NAME"), *tab = p.get("SECTIONS");
            if (!one == !tab) fail(*n.block, "give either @SECTION_NAME or @SECTIONS");
            const double L = q.R - q.r0;
            std::vector<double> mid;
            for (int k = 0; k < q.elements; ++k) mid.push_back(q.r0 + (k + 0.5) * L / q.elements);
            std::vector<Section> secs = one ? std::vector<Section>(q.elements, named_section(*one, word(*one)))
                                            : section_table(*tab, mid);
            std::vector<double> twist;
            if (!p.get("STRUCTURAL_TWIST") || yes(*p.get("STRUCTURAL_TWIST"))) {
                if (const Block* b = p.get("STATION_TWISTS"))
                    fail(*b, "the axes of the beam sections turn with the twist, which needs the table @TWIST "
                             "(or @STRUCTURAL_TWIST {NO})");
                if (const Block* b = p.get("TWIST")) twist = value_table(*b, mid, "angle");
            }
            if (q.sense < 0.0) {
                for (Section& s : secs) mirror(s);
                for (double& t : twist) t = -t;
            }
            // direction of the first blade, projected on the disk
            V3 e = V3::Zero();
            if (const Block* b = p.get("FIRST_BLADE")) {
                e = vec3(*b, P);
                if (!((e - e.dot(q.axis) * q.axis).norm() > 1e-6 * e.norm()))
                    fail(*b, "direction along the rotor axis");
            } else {
                int i = 0;
                for (int k = 1; k < 3; ++k)
                    if (std::fabs(q.axis[k]) < std::fabs(q.axis[i])) i = k;
                e = V3::Unit(i);
            }
            e = (e - e.dot(q.axis) * q.axis).normalized();
            const V3 f = q.sense * q.axis.cross(e);
            for (int b = 0; b < NB; ++b) {
                const double psi = 2.0 * 3.14159265358979323846 * b / NB;
                const V3 er = std::cos(psi) * e + std::sin(psi) * f, et = q.sense * q.axis.cross(er);
                const V3 b2 = std::sin(q.pitch) * q.axis + std::cos(q.pitch) * et;
                BeamInfo bi;
                bi.name = n.name + "_B" + std::to_string(b + 1);
                bi.elem0 = int(m.elems.size());
                bi.nelem = q.elements;
                bi.Mass = secs[0].Mass;
                for (const Section& s : secs) bi.element_mass.push_back(s.Mass);
                const int na = m.add_node(q.center + q.r0 * er), nb = m.add_node(q.center + q.R * er);
                try {
                    bi.nodes = m.add_beam(na, nb, q.elements, b2, secs, twist);
                } catch (const std::exception& x) {
                    fail(*n.block, x.what());
                }
                elem_twist.resize(m.elems.size(), 0.0);
                for (size_t k = 0; k < twist.size(); ++k) elem_twist[bi.elem0 + k] = twist[k];
                const int k = int(bm.beams.size());
                add_name(OBJ_BEAM, bi.name, k, *n.block);
                bm.beams.push_back(bi);
                for (int j = 0; j <= q.elements; ++j)
                    add_name(OBJ_NODE, bi.name + ":" + std::to_string(j), bi.nodes[j], *n.block);
                q.beams.push_back(k);
                q.span.push_back(er);
            }
            propellers.push_back(q);
        }
    }

    // joints at the roots of the blades: a clamp, or a revolute joint about the span driven by the schedule or the
    // governor of the pitch (positive nose up, which is about the span of a right-handed propeller and against it for
    // a left-handed one)
    void propeller_joints() {
        for (const Propeller& q : propellers) {
            const bool turning = q.schedule || (q.governor && q.turn);
            for (size_t b = 0; b < q.beams.size(); ++b) {
                const BeamInfo& B = bm.beams[q.beams[b]];
                int k = -1;
                if (turning) {
                    const std::function<double(double)> s = q.schedule;
                    const double p0 = q.pitch;
                    k = m.add_joint(JOINT_REVOLUTE, q.hub, B.nodes.front(), q.sense * q.span[b],
                                    [s, p0](double t) { return (s ? s(t) : 0.0) - p0; });
                    if (q.governor) {
                        joint_links.emplace_back(k, word(*q.governor));
                        joint_link_blocks.push_back(q.governor);
                    }
                } else {
                    k = m.add_joint(JOINT_CLAMP, q.hub, B.nodes.front());
                }
                add_name(OBJ_JOINT, B.name, k, *q.item.block);
            }
        }
    }

    // a time analysis starts with the blades as they are built, so the pitch at the start is the governor's output
    void propeller_governors() const {
        for (const Propeller& q : propellers) {
            if (!q.governor) continue;
            const double y0 = m.governors[lookup(OBJ_GOVERNOR, word(*q.governor), *q.governor)].core.P.y0;
            if (q.turn && std::fabs(y0 - q.pitch) > 1e-9)
                fail(*q.governor, "the initial output of the governor, " + fmt_g(y0) + ", is not the pitch at the "
                                  "start (@PITCH), " + fmt_g(q.pitch));
        }
    }

    void propeller_rotors() {
        for (const Propeller& q : propellers) rotor(q.item, *q.props, &q);
    }

    // ---------------------------------------------------------------------------------------------- wings
    void wing_defs(const Block& blk) {
        for (const Named& n : named_items(blk, "WING_NAME")) {
            Props p(*n.block, n.props);
            Rotor rt;
            rt.name = n.name;
            rt.wing = true;
            rt.NB = 1;
            // beams in a chain; sn: distance along the chain at its nodes
            const Block& bb = p.need("BEAMS");
            std::vector<int> elems;
            std::vector<double> sn{0.0};
            int first = -1, last = -1;
            for (const std::string& bn : values(bb)) {
                const BeamInfo& B = bm.beams[lookup(OBJ_BEAM, bn, bb)];
                if (last >= 0 && B.nodes.front() != last)
                    fail(bb, "beam '" + bn + "' does not start at the last node of the previous beam");
                airload_beam(B, bn, bb);
                if (first < 0) first = B.nodes.front();
                for (int e = 0; e < B.nelem; ++e) {
                    elems.push_back(B.elem0 + e);
                    sn.push_back(sn.back() + m.elems[B.elem0 + e].dL);
                }
                last = B.nodes.back();
            }
            if (elems.empty()) fail(bb, "expected the beams of the wing");
            const double len = sn.back();
            rt.R = len;
            {  // axis 3 of the section axes of the first element, without its structural twist
                const double t0 = structural_twist(elems[0]);
                const Eigen::Matrix3d& R0 = m.elems[elems[0]].R0;
                rt.a0 = R0.col(2);
                if (t0 != 0.0) rt.a0 = std::cos(t0) * R0.col(2) + std::sin(t0) * R0.col(1);
            }
            rt.c0 = m.nodes[first].x0;
            if (const Block* b = p.get("REFERENCE_POINT")) rt.c0 = vec3(*b, P);
            if (const Block* b = p.get("AIR_DENSITY")) rt.rho = num(*b, P);
            if (const Block* b = p.get("SPEED_OF_SOUND")) rt.a_sound = num(*b, P);
            if (const Block* b = p.get("AIR_VELOCITY")) rt.v_air = vec3(*b, P);
            if (const Block* b = p.get("INFLOW"))
                rt.inflow = option(*b, {"NONE", "FREE_WAKE"}) == "NONE" ? INFLOW_NONE : INFLOW_WAKE;
            wake_options(p, rt);
            rt.line_first = first;
            rt.line_last = last;
            airloads_options(p, rt);
            const double pitch = p.get("PITCH") ? num(*p.get("PITCH"), P) : 0.0;
            const Block& afb = p.need("AIRFOIL_NAME");
            const auto ait = airfoils.find(word(afb));
            if (ait == airfoils.end()) fail(afb, "no airfoil named '" + word(afb) + "'");
            const Airfoil& af = ait->second;
            // stations: positions and integration weights as fractions of the length of the chain
            std::vector<double> es, ws;
            const Block *sb = p.get("STATIONS"), *wb = p.get("WEIGHTS"), *nsb = p.get("NUMBER_OF_STATIONS");
            if (nsb) {
                if (sb || wb) fail(*nsb, "give either @NUMBER_OF_STATIONS or @STATIONS and @WEIGHTS");
                const int ns = integer(*nsb, P);
                if (ns < 1) fail(*nsb, "at least one station is required");
                for (int j = 0; j < ns; ++j) {
                    es.push_back((j + 0.5) / ns);
                    ws.push_back(1.0 / ns);
                }
            } else {
                if (!sb || !wb) fail(*n.block, "give @NUMBER_OF_STATIONS, or @STATIONS and @WEIGHTS");
                es = nums(*sb, P, 1, 1u << 20);
                ws = nums(*wb, P, es.size(), es.size());
                for (double e : es)
                    if (!(e >= 0.0 && e <= 1.0)) fail(*sb, "station positions must lie in [0, 1]");
            }
            const size_t ns = es.size();
            auto geometry = [&](const char* tkey, const char* lkey, bool required) {
                return station_values(p, *n.block, tkey, lkey, required, es, "position", "positions");
            };
            const std::vector<double> chord = geometry("CHORD", "STATION_CHORDS", true);
            const std::vector<double> twist = geometry("TWIST", "STATION_TWISTS", false);
            const std::vector<double> tc = geometry("THICKNESS_RATIO", "STATION_THICKNESS_RATIOS",
                                                    af.tables.size() > 1);
            const std::vector<double> acv = geometry("AERODYNAMIC_CENTER", "STATION_AERODYNAMIC_CENTERS", false);
            p.done();
            rt.npb = int(ns);
            for (size_t j = 0; j < ns; ++j) {
                rt.tables.push_back(af.tables.size() > 1 ? family_table(af.tables, af.tc, tc[j]) : af.tables[0]);
                const double s = es[j] * len;
                size_t e = 0;
                while (e + 1 < elems.size() && s > sn[e + 1]) ++e;
                {  // a station on the node of two elements belongs to the element whose middle is nearer to the
                    // reference point, so that roundoff does not decide and both sides of a wing are placed alike
                    size_t lo = e, hi = e;
                    if (e + 1 < elems.size() && sn[e + 1] - s <= 1e-9 * len) hi = e + 1;
                    else if (e > 0 && s - sn[e] <= 1e-9 * len) lo = e - 1;
                    if (lo != hi) {
                        auto far = [&](size_t k) { return (m.elems[elems[k]].rc - rt.c0).norm(); };
                        e = far(hi) < far(lo) ? hi : lo;
                    }
                }
                AeroPoint q;
                q.elem = elems[e];
                q.xi = std::min(1.0, std::max(-1.0, -1.0 + 2.0 * (s - sn[e]) / (sn[e + 1] - sn[e])));
                q.weight = ws[j] * len;
                q.chord = chord[j];
                q.twist = pitch + twist[j] - structural_twist(q.elem);
                q.ac = acv[j];
                q.table = int(j);
                q.blade = 0;
                q.station = int(j);
                rt.points.push_back(q);
            }
            station_note(n.block->where() + ": wing '" + n.name + "'", rt);
            int k;
            try {
                k = m.add_rotor(rt);
            } catch (const std::exception& e) {
                fail(*n.block, e.what());
            }
            if (bm.index[OBJ_ROTOR].count(n.name)) fail(*n.block, "a rotor named '" + n.name + "' exists");
            add_name(OBJ_WING, n.name, k, *n.block);
        }
    }

    // ---------------------------------------------------------------------------------------------- sensors
    void sensors(const Block& blk) {
        struct Type {
            const char* name;
            ObjectKind kind;
            std::vector<std::string> labels;
        };
        static const std::vector<Type> types = {
            {"DISPLACEMENT", OBJ_NODE, {"u1", "u2", "u3"}},
            {"POSITION", OBJ_NODE, {"x1", "x2", "x3"}},
            {"ROTATION", OBJ_NODE, {"r1", "r2", "r3"}},
            {"VELOCITY", OBJ_BODY, {"v1", "v2", "v3"}},
            {"ANGULAR_VELOCITY", OBJ_BODY, {"w1", "w2", "w3"}},
            {"MOMENTUM", OBJ_BODY, {"p1", "p2", "p3", "h1", "h2", "h3"}},
            {"SECTION_FORCES", OBJ_BEAM, {"F1", "F2", "F3", "M1", "M2", "M3"}},
            {"REACTION", OBJ_JOINT, {"F1", "F2", "F3", "M1", "M2", "M3"}},
            {"JOINT_ANGLE", OBJ_JOINT, {"angle"}},
            {"DEFORMATION", OBJ_SPRING, {"d1", "d2", "d3", "phi1", "phi2", "phi3"}},
            {"FORCE", OBJ_SPRING, {"f1", "f2", "f3", "m1", "m2", "m3"}},
            {"LAW", OBJ_SPRING, {"f2", "f3", "normal", "friction", "eccentricity"}},
            {"SPEED_AND_TORQUE", OBJ_ROTARY_LOAD, {"speed", "torque"}},
            {"MESH", OBJ_GEAR, {"theta_m", "delta_t", "delta_n", "delta_n_back", "force", "axial_force", "contact"}},
            {"ENGINE", OBJ_ENGINE, {}},
            {"ENGINE_GAS_PATH", OBJ_ENGINE, {"air_flow", "fuel_air_ratio", "net_thrust", "gross_thrust"}},
            {"GOVERNOR", OBJ_GOVERNOR, {"speed", "error", "command", "state", "output", "integral"}},
            {"ROTOR", OBJ_ROTOR, {"thrust", "torque", "power", "inflow", "F1", "F2", "F3", "M1", "M2", "M3"}},
            {"ROTOR_STATION", OBJ_ROTOR, {"r", "alpha", "mach", "cl", "cd", "cm", "va", "vt", "F", "dT", "dQ"}},
            {"ROTOR_STATION_WAKE", OBJ_ROTOR, {"circulation", "v1", "v2", "v3"}},
            {"WING", OBJ_WING, {"F1", "F2", "F3", "M1", "M2", "M3"}},
            {"WING_STATION", OBJ_WING, {"alpha", "mach", "speed", "cl", "cd", "cm"}},
            {"WING_STATION_WAKE", OBJ_WING, {"circulation", "v1", "v2", "v3"}},
            {"WAKE_VELOCITY", OBJ_NODE, {"v1", "v2", "v3"}},
            {"ENERGY", OBJ_MODEL, {"kinetic", "strain", "gravity", "total"}},
            {"TOTAL_MOMENTUM", OBJ_MODEL, {"L1", "L2", "L3", "H1", "H2", "H3"}},
        };
        for (const Named& n : named_items(blk, "SENSOR_NAME")) {
            if (sensor_names.count(n.name)) fail(*n.block, "sensor defined twice");
            sensor_names[n.name] = 1;
            Props p(*n.block, n.props);
            const Block& tb = p.need("SENSOR_TYPE");
            const std::string t = upper(word(tb));
            const Type* ty = nullptr;
            for (const Type& x : types)
                if (t == x.name) ty = &x;
            if (!ty) {
                std::string all;
                for (const Type& x : types) all += (all.empty() ? "" : ", ") + std::string(x.name);
                fail(tb, "unknown sensor type '" + word(tb) + "' (the types are " + all + ")");
            }
            Sensor s;
            s.name = n.name;
            s.type = ty->name;
            s.kind = ty->kind;
            s.labels = ty->labels;
            if (s.kind != OBJ_MODEL) {
                const Block& ob = p.need("OBJECT_NAME");
                // a velocity is that of a rigid body, or of a node if no rigid body has the name
                if ((t == "VELOCITY" || t == "ANGULAR_VELOCITY") && !has_name(OBJ_BODY, word(ob)) &&
                    has_name(OBJ_NODE, word(ob)))
                    s.kind = OBJ_NODE;
                if (t == "REACTION" && !has_name(OBJ_JOINT, word(ob)) && has_name(OBJ_NODE, word(ob)))
                    fail(ob, "'" + word(ob) + "' is a node, and a reaction is that of a joint: hold the node with a "
                             "joint of the type CLAMP and the nodes {GROUND, " + word(ob) + "} in place of @FIXED, "
                             "and name this joint");
                s.index = lookup(s.kind, word(ob), ob);
            }
            if (s.kind == OBJ_BEAM) {
                const Block& eb = p.need("ELEMENT");
                const int e = integer(eb, P);
                if (e < 1 || e > bm.beams[s.index].nelem)
                    fail(eb, "element number out of range 1 to " + std::to_string(bm.beams[s.index].nelem));
                s.sub = e - 1;
            }
            if (s.type == "WAKE_VELOCITY" && m.wake.lines.empty())
                fail(tb, "no rotor, propeller or wing has a wake (@INFLOW {FREE_WAKE})");
            if (s.type == "ROTOR_STATION_WAKE" || s.type == "WING_STATION_WAKE")
                if (m.rotors[s.index].inflow != INFLOW_WAKE) fail(tb, "the object has no wake (@INFLOW {FREE_WAKE})");
            if (s.type == "ROTOR_STATION" || s.type == "ROTOR_STATION_WAKE") {
                const Rotor& rt = m.rotors[s.index];
                const Block& stb = p.need("STATION");
                const int j = integer(stb, P);
                if (j < 1 || j > rt.npb) fail(stb, "station number out of range 1 to " + std::to_string(rt.npb));
                int bl = 1;
                if (const Block* b = p.get("BLADE")) {
                    bl = integer(*b, P);
                    if (bl < 1 || bl > rt.NB) fail(*b, "blade number out of range 1 to " + std::to_string(rt.NB));
                }
                s.sub = (bl - 1) * rt.npb + (j - 1);
            }
            if (s.type == "WING_STATION" || s.type == "WING_STATION_WAKE") {
                const Rotor& rt = m.rotors[s.index];
                const Block& stb = p.need("STATION");
                const int j = integer(stb, P);
                if (j < 1 || j > rt.npb) fail(stb, "station number out of range 1 to " + std::to_string(rt.npb));
                s.sub = j - 1;
            }
            if (s.kind == OBJ_JOINT && s.type == "JOINT_ANGLE" && m.joints[s.index].type != JOINT_REVOLUTE)
                fail(tb, "JOINT_ANGLE needs a revolute joint");
            if (s.type == "LAW" && m.springs[s.index].law == 0) fail(tb, "LAW needs a spring with @NONLINEAR_LAW");
            if (s.type == "ENGINE") {
                for (const std::string& sp : spool_labels[s.index])
                    for (const char* q : {"speed_", "rpm_", "torque_", "coupling_"}) s.labels.push_back(q + sp);
                s.labels.push_back("fuel_flow");
                s.labels.push_back("status");
                for (const std::string& sp : spool_labels[s.index]) s.labels.push_back("power_" + sp);
            }
            if (s.type == "ENGINE_GAS_PATH") {  // exit state of every component of the engine file
                const gp_engine* g = m.engines[s.index].core.gp;
                for (int c = 0; c < gp_ncomp(g); ++c)
                    for (const char* q : {"total_pressure_", "total_temperature_"})
                        s.labels.push_back(std::string(q) + gp_comp_name(g, c));
            }
            if (const Block* b = p.get("COMPONENTS")) {
                for (double c : nums(*b, P, 1, s.labels.size())) {
                    if (c != std::floor(c) || c < 1 || c > double(s.labels.size()))
                        fail(*b, "component out of range 1 to " + std::to_string(s.labels.size()));
                    s.comps.push_back(int(c) - 1);
                }
            } else {
                for (size_t i = 0; i < s.labels.size(); ++i) s.comps.push_back(int(i));
            }
            p.done();
            bm.sensors.push_back(s);
        }
    }

    // ---------------------------------------------------------------------------------------------- analyses
    void analyses(const Block& blk) {
        for (const Named& n : named_items(blk, "ANALYSIS_NAME")) {
            if (analysis_names.count(upper(n.name)))
                fail(*n.block, "analysis defined twice (names that differ only in the case of letters are one name)");
            analysis_names[upper(n.name)] = 1;
            Props p(*n.block, n.props, {"LIMIT"});
            Analysis a;
            a.name = n.name;
            a.where = n.block->where();
            a.type = option(p.need("ANALYSIS_TYPE"),
                            {"STATIC", "MODES", "TIME", "ENGINE_FILE", "ENGINE_PERFORMANCE"});
            if (a.type == "ENGINE_FILE" || a.type == "ENGINE_PERFORMANCE") {  // an engine alone (deck/engine.hpp)
                a.engine = read_engine_study(p, *n.block, a.type, P, engine_models);
                p.done();
                bm.analyses.push_back(a);
                continue;
            }
            if (const Block* b = p.get("INITIAL_STATE"))
                a.from_initial = option(*b, {"PREVIOUS_ANALYSIS", "INITIAL_CONDITIONS"}) == "INITIAL_CONDITIONS";
            if (a.type != "STATIC")
                if (const Block* b = p.get("INITIAL_MOTIONS")) {
                    a.motions = yes(*b) ? 1 : 0;
                    if (a.motions == 1 && !a.from_initial && after_time)
                        fail(*b, "the analysis continues from a time analysis, whose objects move already");
                }
            if (a.type == "TIME") after_time = true;
            if (a.type == "STATIC") after_time = false;
            if (const Block* b = p.get("MAXIMUM_ITERATIONS")) a.maxit = integer(*b, P);
            if (const Block* b = p.get("RELATIVE_TOLERANCE")) a.rtol = num(*b, P);
            if (a.type != "MODES")
                if (const Block* b = p.get("WAKE_FILE")) {
                    a.wake_file = yes(*b);
                    if (a.wake_file && m.wake.lines.empty())
                        fail(*b, "no rotor, propeller or wing has a wake (@INFLOW {FREE_WAKE})");
                }
            if (a.type == "STATIC") {
                if (const Block* b = p.get("LOAD_STEPS")) a.load_steps = integer(*b, P);
                if (a.load_steps < 1) fail(*n.block, "@LOAD_STEPS must be positive");
                if (const Block* b = p.get("HOLD_ROTATIONS")) a.hold_rotations = yes(*b);
                if (const Block* b = p.get("WITHOUT_AIRLOADS"))
                    for (const std::string& s : values(*b)) {
                        const ObjectKind kind = has_name(OBJ_WING, s) ? OBJ_WING : OBJ_ROTOR;
                        if (!has_name(kind, s)) fail(*b, "no rotor, propeller or wing named '" + s + "'");
                        a.no_airloads.push_back(lookup(kind, s, *b));
                    }
                if (const Block* b = p.get("LOAD_FACTOR")) a.lam = num(*b, P);
            } else if (a.type == "MODES") {
                if (const Block* b = p.get("LOAD_FACTOR")) a.lam = num(*b, P);
                if (const Block* b = p.get("EIGEN_SOLVER")) a.sparse = option(*b, {"DENSE", "SPARSE"}) == "SPARSE";
                if (const Block* b = p.get("NUMBER_OF_MODES")) a.nev = integer(*b, P);
                if (a.sparse && a.nev < 1) fail(*n.block, "the sparse solver needs @NUMBER_OF_MODES");
                if (const Block* b = p.get("SHIFT")) {
                    const std::vector<double> v = nums(*b, P, 1, 2);
                    a.shift = std::complex<double>(v[0], v.size() > 1 ? v[1] : 0.0);
                    a.shift_given = true;
                    if (!a.sparse && a.shift.imag() != 0.0) fail(*b, "the dense solver takes a real shift");
                }
                if (const Block* b = p.get("KRYLOV_VECTORS")) a.ncv = integer(*b, P);
                if (const Block* b = p.get("EIGEN_TOLERANCE")) a.tol = num(*b, P);
                if (const Block* b = p.get("EIGEN_RESTARTS")) a.eig_maxit = integer(*b, P);
                if (const Block* b = p.get("MODE_SHAPES")) a.nshapes = integer(*b, P);
                if (const Block* b = p.get("STEADY_SPIN")) a.steady_spin = yes(*b);
                if (const Block* b = p.get("FREQUENCY_RANGE")) {
                    const std::vector<double> v = nums(*b, P, 2, 2);
                    if (!(v[0] >= 0.0 && v[1] > v[0])) fail(*b, "expected two increasing values of at least zero");
                    a.w_lo = v[0];
                    a.w_hi = v[1];
                    for (const char* k : {"EIGEN_SOLVER", "NUMBER_OF_MODES", "SHIFT", "KRYLOV_VECTORS",
                                          "EIGEN_TOLERANCE", "EIGEN_RESTARTS"})
                        if (const Block* q = p.get(k)) fail(*q, "not with @FREQUENCY_RANGE");
                }
            } else {
                a.dt = num(p.need("TIME_STEP"), P);
                a.t_end = num(p.need("FINAL_TIME"), P);
                if (!(a.dt > 0.0) || !(a.t_end > 0.0)) fail(*n.block, "time step and final time must be positive");
                if (const Block* b = p.get("SPECTRAL_RADIUS")) a.rho = num(*b, P);
                if (!(a.rho >= 0.0 && a.rho <= 1.0)) fail(*n.block, "the spectral radius must lie in [0, 1]");
                if (const Block* b = p.get("START_PROCEDURE")) a.start = yes(*b);
                if (const Block* b = p.get("OUTPUT_EVERY")) a.every = integer(*b, P);
                if (a.every < 1) fail(*n.block, "@OUTPUT_EVERY must be positive");
                if (const Block* b = p.get("JACOBIAN_UPDATE")) {
                    const std::string u = option(*b, {"EVERY_ITERATION", "EVERY_STEP", "AS_NEEDED"});
                    a.jacobian = u == "EVERY_STEP" ? Newton::EVERY_STEP
                                 : u == "AS_NEEDED" ? Newton::AS_NEEDED
                                                    : Newton::EVERY_ITERATION;
                }
                if (const Block* b = p.get("JACOBIAN_RATE")) {
                    a.reuse_rate = num(*b, P);
                    if (!(a.reuse_rate > 0.0 && a.reuse_rate < 1.0)) fail(*b, "@JACOBIAN_RATE must lie in (0, 1)");
                }
                a.load.type = TimeFunction::CONSTANT;
                a.load.c = 1.0;
                if (const Block* b = p.get("LOAD_FACTOR")) a.load = tfun(*b);
                if (const Block* b = p.get("SPEED_CURVES")) a.curves = speed_curves(*b);
            }
            p.done();
            bm.analyses.push_back(a);
        }
    }

    // position of the sensor value "<sensor>.<component>" among the sensor values of a result row
    int sensor_value(const Block& b, const std::string& name) const {
        int col = 0, at = -1;
        for (const Sensor& s : bm.sensors)
            for (int i : s.comps) {
                if (s.name + "." + s.labels[i] == name) at = col;
                ++col;
            }
        if (at < 0) fail(b, "no sensor value named '" + name + "' (expected <sensor>.<component>)");
        return at;
    }

    // @SPEED_CURVES of a TIME analysis
    std::shared_ptr<const SpeedCurves> speed_curves(const Block& blk) const {
        if (blk.groups.size() != 1 || !blk.groups[0].has_blocks) fail(blk, "expected { @ANGLE {...} @RECORD {...} }");
        Props p(blk, &blk.groups[0], {"RECORD", "ECCENTRICITY", "CONTACT", "SHAFT_ANGLE"});
        auto c = std::make_shared<SpeedCurves>();
        const Block& ab = p.need("ANGLE");
        c->angle = sensor_value(ab, word(ab));
        if (const Block* b = p.get("SPEED_RATIO")) {
            c->ratio = num(*b, P);
            if (!(c->ratio != 0.0)) fail(*b, "expected a value that is not zero");
        }
        std::set<std::string> names;
        auto name = [&](const Block& b, const std::string& s) {
            if (!valid_name(s)) fail(b, "invalid name '" + s + "'");
            if (!names.insert(s).second) fail(b, "the name '" + s + "' is given twice");
        };
        auto records = [&](const char* key, lat::Records::Role role, size_t n) {
            for (const Block* b : p.all(key)) {
                const std::vector<std::string>& v = values(*b);
                if (v.size() != n + 1)
                    fail(*b, n == 2 ? "expected a name and two sensor values" : "expected a name and one sensor value");
                name(*b, v[0]);
                SpeedCurves::Record r;
                r.label = v[0];
                r.role = role;
                r.y = sensor_value(*b, v[1]);
                if (n == 2) r.z = sensor_value(*b, v[2]);
                c->records.push_back(r);
            }
        };
        records("RECORD", lat::Records::VECTOR, 2);
        records("ECCENTRICITY", lat::Records::ECCENTRICITY, 1);
        records("CONTACT", lat::Records::CONTACT, 1);
        if (c->records.empty()) fail(blk, "expected at least one @RECORD, @ECCENTRICITY or @CONTACT");
        names.clear();
        for (const Block* b : p.all("SHAFT_ANGLE")) {
            const std::vector<std::string>& v = values(*b);
            if (v.size() != 2) fail(*b, "expected a name and one sensor value");
            name(*b, v[0]);
            c->bodies.push_back(v[0]);
            c->body_angle.push_back(sensor_value(*b, v[1]));
        }
        default_curve_options(c->options);
        read_curve_options(p, P, c->options);
        p.done();
        return c;
    }

    void study(const Block& blk) {
        if (!bm.study_param.empty()) fail(blk, "only one parameter study is allowed");
        if (blk.groups.size() != 1 || !blk.groups[0].has_blocks) fail(blk, "expected { properties }");
        Props p(blk, &blk.groups[0]);
        const Block& nb = p.need("PARAMETER");
        bm.study_param = word(nb);
        bool found = false;
        for (const auto& kv : bm.params) found = found || kv.first == bm.study_param;
        if (!found) fail(nb, "no parameter named '" + bm.study_param + "'");
        bm.study_values = nums(p.need("VALUES"), P, 1, 100000);
        p.done();
    }

    void trim(const Block& blk) {
        Trim& t = bm.trim;
        if (t.active()) fail(blk, "only one trim is allowed");
        if (blk.groups.size() != 1 || !blk.groups[0].has_blocks) fail(blk, "expected { properties }");
        Props p(blk, &blk.groups[0]);
        t.where = blk.where();
        const Block& pb = p.need("PARAMETERS");
        t.params = values(pb);
        if (t.params.empty()) fail(pb, "expected at least one parameter");
        for (size_t i = 0; i < t.params.size(); ++i) {
            bool found = false;
            for (const auto& kv : bm.params) found = found || kv.first == t.params[i];
            if (!found) fail(pb, "no parameter named '" + t.params[i] + "'");
            if (t.params[i] == bm.study_param)
                fail(pb, "'" + t.params[i] + "' is the parameter of the parameter study");
            for (size_t j = 0; j < i; ++j)
                if (t.params[j] == t.params[i]) fail(pb, "parameter '" + t.params[i] + "' is listed twice");
        }
        const size_t np = t.params.size();
        const Block& sb = p.need("STEPS");
        t.steps = nums(sb, P, np, np);
        for (double s : t.steps)
            if (!(s != 0.0)) fail(sb, "a step is zero");
        if (const Block* b = p.get("MAXIMUM_CHANGES")) {
            t.max_change = nums(*b, P, np, np);
            for (double c : t.max_change)
                if (!(c > 0.0)) fail(*b, "positive values expected");
        }
        const Block& ab = p.need("ANALYSIS_NAME");
        t.analysis = word(ab);
        const Analysis* an = nullptr;
        for (const Analysis& a : bm.analyses)
            if (a.name == t.analysis) an = &a;
        if (!an) fail(ab, "no analysis named '" + t.analysis + "'");
        if (an->type != "STATIC" && an->type != "TIME") fail(ab, "a STATIC or TIME analysis is required");
        const Block& vb = p.need("SENSOR_VALUES");
        t.columns = values(vb);
        if (t.columns.size() != np) fail(vb, "expected one sensor value for each of the " + std::to_string(np) +
                                                 " parameters");
        for (const std::string& c : t.columns) {
            int col = 0, at = -1;
            for (const Sensor& s : bm.sensors)
                for (int i : s.comps) {
                    if (s.name + "." + s.labels[i] == c) at = col;
                    ++col;
                }
            if (at < 0) fail(vb, "no sensor value named '" + c + "' (expected <sensor>.<component>)");
            t.column.push_back(at);
        }
        t.targets = std::vector<double>(np, 0.0);
        if (const Block* b = p.get("TARGETS")) t.targets = nums(*b, P, np, np);
        const Block& tb = p.need("TOLERANCES");
        t.tolerances = nums(tb, P, np, np);
        for (double c : t.tolerances)
            if (!(c > 0.0)) fail(tb, "positive values expected");
        if (const Block* b = p.get("AVERAGING_TIME")) {
            if (an->type != "TIME") fail(*b, "only with a TIME analysis");
            t.window = num(*b, P);
            if (!(t.window > 0.0)) fail(*b, "positive value expected");
        }
        if (const Block* b = p.get("MAXIMUM_ITERATIONS")) {
            t.maxit = integer(*b, P);
            if (t.maxit < 1) fail(*b, "positive value expected");
        }
        p.done();
    }
};

}  // namespace

// Nodes whose velocities an element or a sensor reads from the state: calls hold(node, translation, rotation, rates),
// rates being false for a spring that reads the angular velocity to turn its axes alone. The angular velocity of node
// a of a spring turns its axes, and that of node b enters its tilt terms and its friction; with damping or a law the
// velocities of the two nodes enter the forces. Rotary loads, gear meshes, engines, governors, rotor hubs and the
// velocity sensors read the velocities of their nodes.
template <class F>
static void read_velocities(const BuiltModel& b, F hold) {
    const Model& m = b.m;
    for (const Spring& s : m.springs) {
        const bool rates = s.law != 0 || !s.C.isZero(0.0);
        hold(s.na, rates, true, rates);
        hold(s.nb, rates, s.tilt || s.friction(), rates);
    }
    for (const RotaryLoad& l : m.rotary_loads) {
        hold(l.na, false, true, true);
        hold(l.nb, false, true, true);
    }
    for (const GearPair& g : m.gears) {
        hold(g.n1, true, true, true);
        hold(g.n2, true, true, true);
    }
    for (const EngineElem& e : m.engines)
        for (int n : e.nodes) hold(n, false, true, true);
    for (const GovernorElem& g : m.governors)
        for (int n : g.nodes) hold(n, false, true, true);
    for (const Rotor& r : m.rotors) hold(r.hub, true, true, true);
    for (const Sensor& s : b.sensors)
        if (s.kind == OBJ_NODE && (s.type == "VELOCITY" || s.type == "ANGULAR_VELOCITY"))
            hold(s.index, s.type == "VELOCITY", s.type == "ANGULAR_VELOCITY", true);
}
// nodes of beams whose translation (bit 1) and rotation (bit 2) belong to no rigid body. A point mass at its node has
// no angular momentum and leaves the rotation to the beam
static std::vector<char> bare_beam_nodes(const Model& m) {
    std::vector<char> bare(m.nodes.size(), 0);
    for (const GebElement& e : m.elems) bare[e.n1] = bare[e.n2] = 3;
    for (const RigidBody& rb : m.bodies) bare[rb.node] &= rb.Mass.bottomRows<3>().isZero(0.0) ? 2 : 0;
    return bare;
}

static void prescribed_shafts(BuiltModel& b);
static void flight_order(BuiltModel& b);
BuiltModel build_model(const std::vector<Block>& blocks, const std::map<std::string, double>& overrides,
                       const std::map<std::string, std::string>& expressions, int threads) {
    BuiltModel bm;
    bm.m.threads = threads;
    Builder B(bm);
    B.overrides = overrides;
    B.expressions = expressions;
    static const std::vector<std::string> known = {
        "PARAMETERS", "TIME_FUNCTION_DEFINITION", "ENVIRONMENT", "MATERIAL_DEFINITION", "SECTION_DEFINITION",
        "NODE_DEFINITION",
        "BEAM_DEFINITION", "NODE_LOAD_DEFINITION", "RIGID_BODY_DEFINITION", "SPRING_DEFINITION",
        "ROTARY_LOAD_DEFINITION", "JOINT_DEFINITION", "GEAR_DEFINITION", "GOVERNOR_DEFINITION", "ENGINE_DEFINITION",
        "ENGINE_MODEL_DEFINITION",
        "AIRFOIL_DEFINITION", "ROTOR_DEFINITION", "PROPELLER_DEFINITION", "WING_DEFINITION",
        "FLIGHT_POINT_DEFINITION", "ENGINE_POINT_DEFINITION", "PROPELLER_POINT_DEFINITION", "INITIAL_MOTION_DEFINITION",
        "SENSOR_DEFINITION", "ANALYSIS_DEFINITION", "PARAMETER_STUDY", "TRIM"};
    for (const Block& b : blocks)
        if (std::find(known.begin(), known.end(), b.key) == known.end() && !is_info(b.key))
            throw Error(b.where() + ": unknown top-level keyword @" + b.key);
    auto each = [&](const char* key, void (Builder::*f)(const Block&)) {
        for (const Block& b : blocks)
            if (b.key == key) (B.*f)(b);
    };
    // parameters and operating points in the order of the deck: a point uses the parameters above it (an engine point
    // also the engine models above it), and the parameters below it use its values
    Points points(B.P, bm.points, bm.notes, threads);
    for (const Block& b : blocks) {
        if (b.key == "PARAMETERS") B.parameters(b);
        if (b.key == "FLIGHT_POINT_DEFINITION") points.flight(b);
        if (b.key == "ENGINE_POINT_DEFINITION") {
            for (const Block* c = blocks.data(); c != &b; ++c)
                if (c->key == "ENGINE_MODEL_DEFINITION") B.engine_model_defs(*c);
            points.engine(b, B.engine_models);
        }
        if (b.key == "PROPELLER_POINT_DEFINITION") points.propeller(b, blocks);
    }
    for (const auto& kv : overrides)
        if (!B.overrides_used.count(kv.first)) throw Error("parameter '" + kv.first + "' is not defined in the deck");
    for (const auto& kv : expressions)
        if (!B.overrides_used.count(kv.first)) throw Error("parameter '" + kv.first + "' is not defined in the deck");
    read_info(blocks, B.P);  // for its messages
    each("TIME_FUNCTION_DEFINITION", &Builder::time_functions);
    each("ENVIRONMENT", &Builder::environment);
    each("MATERIAL_DEFINITION", &Builder::material_defs);
    each("SECTION_DEFINITION", &Builder::section_defs);
    for (const Block& b : blocks) {  // all create nodes: in the order of the deck
        if (b.key == "NODE_DEFINITION") B.node_defs(b);
        if (b.key == "BEAM_DEFINITION") B.beam_defs(b);
        if (b.key == "PROPELLER_DEFINITION") B.propeller_blades(b);
    }
    each("NODE_LOAD_DEFINITION", &Builder::node_loads);
    each("RIGID_BODY_DEFINITION", &Builder::rigid_bodies);
    each("SPRING_DEFINITION", &Builder::springs);
    for (size_t i = 0; i < bm.m.springs.size(); ++i)
        for (size_t j = 0; j < bm.m.springs.size(); ++j) {
            const Spring &p = bm.m.springs[i], &q = bm.m.springs[j];
            if (p.law == 0 && q.law != 0 && !q.K.isZero(0.0) && p.K == q.K && p.Q0 == q.Q0 &&
                ((p.na == q.na && p.nb == q.nb) || (p.na == q.nb && p.nb == q.na)))
                bm.notes.push_back("warning: the spring " + bm.names[OBJ_SPRING][i] + " and the spring " +
                                   bm.names[OBJ_SPRING][j] + " with a nonlinear law join the same nodes with the same "
                                   "stiffness, and both act: together they are twice as stiff. One centering spring "
                                   "belongs into one of the two springs");
        }
    each("ROTARY_LOAD_DEFINITION", &Builder::rotary_loads);
    each("JOINT_DEFINITION", &Builder::joints);
    B.propeller_joints();
    each("GEAR_DEFINITION", &Builder::gears);
    each("GOVERNOR_DEFINITION", &Builder::governors);
    B.propeller_governors();
    for (size_t i = 0; i < B.joint_links.size(); ++i) {
        const Block& gb = *B.joint_link_blocks[i];
        const int g = B.lookup(OBJ_GOVERNOR, B.joint_links[i].second, gb);
        try {
            bm.m.set_joint_governor(B.joint_links[i].first, g);
        } catch (const std::exception& e) {
            fail(gb, e.what());
        }
    }
    each("ENGINE_MODEL_DEFINITION", &Builder::engine_model_defs);
    each("ENGINE_DEFINITION", &Builder::engines);
    for (size_t i = 0; i < B.fuel_links.size(); ++i) {
        const int g = B.lookup(OBJ_GOVERNOR, B.fuel_links[i].second, *B.fuel_link_blocks[i]);
        bm.m.engines[B.fuel_links[i].first].fuel_gov = g;
    }
    each("AIRFOIL_DEFINITION", &Builder::airfoil_defs);
    each("ROTOR_DEFINITION", &Builder::rotor_defs);
    B.propeller_rotors();
    each("WING_DEFINITION", &Builder::wing_defs);
    B.attached_nodes();
    bm.m.number();
    each("INITIAL_MOTION_DEFINITION", &Builder::initial_motions);
    {
        std::set<int> bodies, beams;
        for (const InitialMotion& im : bm.motions) {
            for (int b : im.bodies)
                if (!bodies.insert(b).second)
                    throw Error(im.where + ": rigid body '" + bm.names[OBJ_BODY][b] + "' is in two initial motions");
            for (int b : im.beams)
                if (!beams.insert(b).second)
                    throw Error(im.where + ": beam '" + bm.names[OBJ_BEAM][b] + "' is in two initial motions");
        }
    }
    each("SENSOR_DEFINITION", &Builder::sensors);
    each("ANALYSIS_DEFINITION", &Builder::analyses);
    prescribed_shafts(bm);
    flight_order(bm);
    each("PARAMETER_STUDY", &Builder::study);
    each("TRIM", &Builder::trim);
    if (bm.trim.active()) check_file_names(bm.analyses, "trim");
    if (!bm.points.empty()) check_file_names(bm.analyses, "points");
    {
        const std::vector<char> bare = bare_beam_nodes(bm.m);
        std::set<int> dofs;
        read_velocities(bm, [&](int node, bool translation, bool rotation, bool rates) {
            if (node < 0 || bm.m.nodes[node].dof < 0 || !rates) return;
            for (int i = 0; i < 3; ++i) {
                if (translation && (bare[node] & 1)) dofs.insert(bm.m.nodes[node].dof + i);
                if (rotation && (bare[node] & 2)) dofs.insert(bm.m.nodes[node].dof + 3 + i);
            }
        });
        bm.held_rates.assign(dofs.begin(), dofs.end());
    }
    return bm;
}

// A remark on each shaft whose rotation relative to the ground or to a held node a joint prescribes although a torque
// or a gear mesh acts on it. It is a warning if a torque has no effect on any result, because no sensor reads the
// reaction of the joint.
static void prescribed_shafts(BuiltModel& b) {
    const Model& m = b.m;
    std::vector<char> held(m.nodes.size());
    for (size_t i = 0; i < held.size(); ++i) held[i] = m.nodes[i].fixed;
    const auto still = [&](int node) { return node < 0 || held[node]; };
    for (bool more = true; more;) {  // nodes that clamps connect to the ground
        more = false;
        for (const Joint& j : m.joints)
            if (j.type == JOINT_CLAMP && still(j.na) != still(j.nb)) {
                held[still(j.na) ? j.nb : j.na] = 1;
                more = true;
            }
    }
    double last = 0.0;  // time at which the last analysis ends
    for (const Analysis& a : b.analyses) last = std::max(last, a.t_end);
    if (last <= 0.0) last = 1.0;
    for (size_t i = 0; i < m.joints.size(); ++i) {
        const Joint& j = m.joints[i];
        if (j.type != JOINT_REVOLUTE || !j.angle || j.gov >= 0 || std::isfinite(j.release)) continue;
        if (still(j.na) == still(j.nb)) continue;  // the rotation of one moving part relative to another one
        const int shaft = still(j.na) ? j.nb : j.na;
        const double start = j.angle(0.0);
        bool turns = false;
        for (int k = 1; k <= 200 && !turns; ++k) turns = j.angle(last * (k - 0.382) / 200.0) != start;
        if (!turns) continue;  // it holds the node
        std::string torques, meshes;
        for (size_t k = 0; k < m.rotary_loads.size(); ++k)
            if (m.rotary_loads[k].na == shaft || m.rotary_loads[k].nb == shaft)
                torques += (torques.empty() ? "'" : ", '") + b.names[OBJ_ROTARY_LOAD][k] + "'";
        for (size_t k = 0; k < m.gears.size(); ++k)
            if (m.gears[k].n1 == shaft || m.gears[k].n2 == shaft)
                meshes += (meshes.empty() ? "'" : ", '") + b.names[OBJ_GEAR][k] + "'";
        if (torques.empty() && meshes.empty()) continue;
        bool reaction = false;
        for (const Sensor& s : b.sensors)
            reaction = reaction || (s.kind == OBJ_JOINT && s.index == int(i) && s.type == "REACTION");
        b.notes.push_back(
            std::string(torques.empty() || reaction ? "" : "warning: ") + "the joint '" + b.names[OBJ_JOINT][i] +
            "' prescribes the rotation of the node '" + b.names[OBJ_NODE][shaft] + "': " +
            (torques.empty() ? "" : "the torque of " + torques + " does not change its speed" +
                                        (meshes.empty() ? "" : ", ")) +
            (meshes.empty() ? "" : "its inertia about the axis has no effect on the gear " +
                                       std::string(meshes.find(',') == std::string::npos ? "mesh " : "meshes ") +
                                           meshes) +
            ". A shaft that a given torque drives turns freely: without @PRESCRIBED_ROTATION, with a @ROTARY_LOAD "
            "for the torque and an initial motion for the speed");
    }
}

// A remark with the places of the wings and rotors along their common flight through the air, if they differ: a tail in
// front of its wing is a frequent slip of the sign
static void flight_order(BuiltModel& b) {
    const Model& m = b.m;
    struct Place {
        double s;
        std::string name;
    };
    std::vector<Place> places;
    V3 flight = V3::Zero();
    double chord = 0.0;  // the largest mean chord
    bool wings = false;
    for (const Rotor& r : m.rotors) {
        const V3 v = m.va - r.v_air;
        if (places.empty()) flight = v;
        if (!(flight.norm() > 0.0) || (v - flight).norm() > 1e-6 * flight.norm()) return;
        V3 x = V3::Zero();
        double length = 0.0, area = 0.0;
        for (const AeroPoint& q : r.points) {
            x += q.weight * m.elems[size_t(q.elem)].rc;
            length += q.weight;
            area += q.weight * q.chord;
        }
        if (!(length > 0.0)) return;
        places.push_back({(x / length).dot(flight.normalized()), r.name});
        chord = std::max(chord, area / length);
        wings = wings || r.wing;
    }
    if (!wings || places.size() > 12) return;
    for (Place& p : places) p.s = 1e-9 * std::round(1e9 * p.s);  // the halves of a wing are at the same place
    std::stable_sort(places.begin(), places.end(), [](const Place& p, const Place& q) { return p.s > q.s; });
    if (places.front().s - places.back().s < 0.1 * chord) return;
    const auto number = [](double v) {
        char s[40];
        std::snprintf(s, sizeof s, "%.4g", std::fabs(v) < 1e-9 ? 0.0 : v);  // not -0
        return std::string(s);
    };
    std::string order;
    for (const Place& p : places) order += (order.empty() ? "" : ", ") + p.name + " " + number(p.s) + " m";
    const V3 n = flight.normalized();
    b.notes.push_back("places along the flight, whose direction is (" + number(n[0]) + ", " + number(n[1]) + ", " +
                      number(n[2]) + "), from the front to the rear: " + order);
}

// velocity of the point x in an initial motion
static V3 motion_velocity(const InitialMotion& im, const V3& x) {
    V3 r = im.has_c ? V3(x - im.c) : x;
    V3 v = im.Wv.cross(r);
    if (im.has_v0) v = im.v0 + v;
    return v;
}

std::vector<std::string> motion_notes(const BuiltModel& b, bool steady) {
    const Model& m = b.m;
    struct Rate {
        bool known = false, center = true;  // center: the motion names the point about which the object turns
        bool still = false;                 // an object without an initial motion in a moving analysis frame
        V3 v = V3::Zero(), w = V3::Zero();
        std::string object;
    };
    std::vector<Rate> rate(m.nodes.size());
    std::vector<std::string> notes;
    const bool moves = m.va.norm() > 0.0, turns = m.wa.norm() > 0.0;
    std::vector<std::string> still;  // objects that the motion of the analysis frame leaves behind
    auto differ = [](const V3& p, const V3& q, double size) { return (p - q).norm() > 1e-3 * size + 1e-9; };
    auto put = [&](int node, int k, const std::string& object) {  // k: initial motion (-1: at rest)
        Rate r;
        r.known = true;
        r.object = object;
        r.still = k < 0 && (moves || turns) && !steady;
        if (r.still && (still.empty() || still.back() != object)) still.push_back(object);
        if (k < 0 && steady) {
            r.v = m.va + m.wa.cross(m.nodes[node].x0);
            r.w = m.wa;
        }
        if (k >= 0) {
            r.v = motion_velocity(b.motions[k], m.nodes[node].x0);
            r.w = b.motions[k].W;
            r.center = b.motions[k].has_c || b.motions[k].Wv.norm() == 0.0;
        }
        Rate& q = rate[node];
        if (!q.known) {
            q = r;
        } else if (differ(q.v, r.v, std::max(q.v.norm(), r.v.norm())) ||
                   differ(q.w, r.w, std::max(q.w.norm(), r.w.norm()))) {
            notes.push_back(q.object + " and " + object + " on node '" + b.names[OBJ_NODE][node] +
                            "' start with different velocities");
        }
    };
    std::vector<int> of_body(m.bodies.size(), -1), of_beam(b.beams.size(), -1);
    for (size_t k = 0; k < b.motions.size(); ++k) {
        for (int i : b.motions[k].bodies) of_body[i] = int(k);
        for (int i : b.motions[k].beams) of_beam[i] = int(k);
    }
    for (size_t i = 0; i < m.bodies.size(); ++i)
        put(m.bodies[i].node, of_body[i], "rigid body '" + b.names[OBJ_BODY][i] + "'");
    for (size_t i = 0; i < b.beams.size(); ++i)
        for (int n : b.beams[i].nodes) put(n, of_beam[i], "beam '" + b.beams[i].name + "'");
    char s[200];
    for (size_t i = 0; i < m.joints.size(); ++i) {
        const Joint& j = m.joints[i];
        Rate a, q = rate[j.nb];
        if (j.na < 0) {
            a.known = true;
            a.v = m.va;
            a.w = m.wa;
        } else {
            a = rate[j.na];
        }
        if (!a.known || !q.known || a.still || q.still) continue;
        const std::string name = "joint '" + b.names[OBJ_JOINT][i] + "': ";
        const V3 v = a.v + a.w.cross(j.r0);
        if (differ(v, q.v, std::max(v.norm(), q.v.norm()))) {
            std::snprintf(s, sizeof s, "its two sides start with velocities that differ by %.4g", (v - q.v).norm());
            notes.push_back(name + s +
                            (a.center && q.center ? "" : "; an object that turns about its own axis needs a point of "
                                                         "this axis as @CENTER of its initial motion"));
        }
        if (j.type == JOINT_SPHERICAL) continue;
        V3 w = q.w - a.w;
        const double size = std::max(q.w.norm(), a.w.norm());
        const double along = j.type == JOINT_REVOLUTE ? w.dot(j.n0) : 0.0;
        w -= along * j.n0;
        if (w.norm() > 1e-3 * size + 1e-9) {
            std::snprintf(s, sizeof s, "its two sides start with angular velocities that differ by %.4g%s", w.norm(),
                          j.type == JOINT_REVOLUTE ? " across its axis" : "");
            notes.push_back(name + s);
        }
        if (j.type == JOINT_REVOLUTE && j.angle && j.gov < 0) {
            // difference of second order: exact for a rotation that starts with a constant acceleration
            const double h = 1e-6, prescribed = (4.0 * j.angle(h) - j.angle(2.0 * h) - 3.0 * j.angle(0.0)) / (2.0 * h);
            if (std::fabs(prescribed - along) > 1e-3 * std::max(std::fabs(prescribed), std::fabs(along)) + 1e-6) {
                std::snprintf(s, sizeof s, "it starts with the angular velocity %.6g, its prescribed rotation with "
                                           "%.6g",
                              along, prescribed);
                notes.push_back(name + s + "; the parts that turn with it need an initial motion with this speed");
            }
        }
    }
    for (size_t i = 0; i < m.gears.size(); ++i) {  // velocities of the two gears at the pitch point
        const GearPair& g = m.gears[i];
        const Rate &r1 = rate[g.n1], &r2 = rate[g.n2];
        if (!r1.known || !r2.known || r1.still || r2.still) continue;
        const V3 c1 = m.nodes[g.n1].x0, c2 = m.nodes[g.n2].x0;
        V3 e = c2 - c1;
        e -= e.dot(g.axis1) * g.axis1;
        const double a = e.norm(), rb1 = g.mesh.P.rb1, rb2 = g.mesh.P.rb2;
        if (!(a > 0.0)) continue;
        e /= a;
        const V3 p = g.mesh.P.internal ? V3(c1 - e * (a * rb1 / (rb2 - rb1))) : V3(c1 + e * (a * rb1 / (rb1 + rb2)));
        const V3 t = g.axis1.cross(e);
        const double u1 = (r1.v + r1.w.cross(p - c1)).dot(t), u2 = (r2.v + r2.w.cross(p - c2)).dot(t);
        if (std::fabs(u1 - u2) > 1e-3 * std::max(std::fabs(u1), std::fabs(u2)) + 1e-9) {
            std::snprintf(s, sizeof s, "': the two gears start with the speeds %.6g and %.6g at the pitch point",
                          u1, u2);
            std::string note = "gear mesh '" + b.names[OBJ_GEAR][i] + s;
            // speed of the gear at rest, or of the second one, that fits the speed of the other gear
            const bool first = u1 == 0.0;
            const V3 arm = first ? V3(p - c1) : V3(p - c2);
            const double moves = (first ? r1.v : r2.v).dot(t), speed = first ? u2 : u1;
            const double fits = speed / g.axis1.cross(arm).dot(t);
            if (std::isfinite(fits) && std::fabs(moves) < 1e-9 * std::fabs(speed)) {
                std::snprintf(s, sizeof s, "' needs %.6g rad/s about its axis to fit the other gear", fits);
                note += "; the node '" + b.names[OBJ_NODE][first ? g.n1 : g.n2] + s;
            }
            notes.push_back(note);
        }
    }
    if (!still.empty()) {
        std::string names;
        for (size_t i = 0; i < still.size() && i < 3; ++i) names += (i ? ", " : "") + still[i];
        if (still.size() > 3) names += " and " + std::to_string(still.size() - 3) + " more";
        const char* frame = moves && turns ? "@FRAME_VELOCITY, @FRAME_ANGULAR_VELOCITY"
                            : moves        ? "@FRAME_VELOCITY"
                                           : "@FRAME_ANGULAR_VELOCITY";
        notes.insert(notes.begin(),
                     std::string("the analysis frame moves (") + frame + "), but " + names +
                         (still.size() > 1 ? " have no initial motion and start" : " has no initial motion and starts")
                         + " at rest, not with the frame; put a STATIC analysis before this one, which then starts "
                         "from the steady state in the moving frame" +
                         (b.motions.empty() ? "" : " (with @INITIAL_MOTIONS {YES} the objects of the initial motions "
                                                   "start with their velocities)"));
    }
    return notes;
}

std::vector<std::string> start_warnings(const BuiltModel& b) {
    std::vector<std::string> o;
    bool first = true;
    for (const Analysis& a : b.analyses) {
        if (a.engine) continue;
        const bool fresh = first || a.from_initial;
        first = false;
        if (a.type == "STATIC" || !(fresh ? a.motions != 0 : a.motions == 1)) continue;
        for (const std::string& n : motion_notes(b, !fresh)) o.push_back("warning: " + n);
        break;
    }
    return o;
}

void initial_state(BuiltModel& b, Vec& y, Vec& yd, double lam, bool motions, bool wakes, WakeIteration* info) {
    Model& m = b.m;
    y = Vec::Zero(m.ndof);
    yd = Vec::Zero(m.ndof);
    std::vector<int> node_motion(m.nodes.size(), -1);  // initial motion of the beam of a node
    for (size_t k = 0; k < b.motions.size() && motions; ++k)
        for (int ib : b.motions[k].beams)
            for (int e = b.beams[ib].elem0; e < b.beams[ib].elem0 + b.beams[ib].nelem; ++e)
                node_motion[m.elems[e].n1] = node_motion[m.elems[e].n2] = int(k);
    for (const InitialMotion& im : b.motions) {
        if (!motions) break;
        auto vel = [&](const V3& x) { return motion_velocity(im, x); };
        for (int k : im.bodies) {
            const RigidBody& rb = m.bodies[k];
            Vec6 VW;
            VW << vel(m.nodes[rb.node].x0), im.W;
            y.segment<6>(rb.dof) = rb.Mass * VW;
        }
        for (int k : im.beams) {
            const BeamInfo& bi = b.beams[k];
            for (int e = bi.elem0; e < bi.elem0 + bi.nelem; ++e) {
                const GebElement& el = m.elems[e];
                Vec6 VW;
                VW << el.R0.transpose() * vel(el.rc), el.R0.transpose() * im.W;
                y.segment<6>(el.dof + 12) = (bi.element_mass.empty() ? bi.Mass : bi.element_mass[e - bi.elem0]) * VW;
                if (el.spatial) {  // the section frame is R0 at the start
                    const Vec6 PH = y.segment<6>(el.dof + 12);
                    y.segment<6>(el.dof + 12) << el.R0 * PH.head<3>(), el.R0 * PH.tail<3>();
                }
            }
        }
    }
    m.init_element_states(y);
    if (wakes) start_wakes(m, y, lam, info);
    // Rates that an element reads from the state: on a beam node they are those of the initial motion of the beam;
    // without a motion the beam is at rest in inertial space. The rates read on a beam node without a rigid body
    // (BuiltModel::held_rates) are not solved with the others, and the equilibrium of the node is left out of that
    // solve (dynamics.hpp).
    Vec held = Vec::Zero(m.ndof);
    const std::vector<char> bare = bare_beam_nodes(m);
    bool any = false;
    const bool moving = !m.va.isZero(0.0) || !m.wa.isZero(0.0);  // the rates are relative to the a frame
    auto hold = [&](int node, bool translation, bool rotation, bool rates) {
        if (node < 0 || m.nodes[node].dof < 0) return;
        const int k = node_motion[node], dof = m.nodes[node].dof;
        if (rotation && (k >= 0 || (rates && (bare[node] & 2) && moving))) {
            V3 w = k >= 0 ? b.motions[k].W : V3(V3::Zero());
            if (moving) w -= m.wa;
            held.segment<3>(dof + 3) = w;
            any = any || w.squaredNorm() != 0.0;
        }
        if (translation && rates && (bare[node] & 1) && (k >= 0 || moving)) {
            V3 v = k >= 0 ? motion_velocity(b.motions[k], m.nodes[node].x0) : V3(V3::Zero());
            if (moving) v -= m.va + m.wa.cross(m.nodes[node].x0);
            held.segment<3>(dof) = v;
            any = any || v.squaredNorm() != 0.0;
        }
    };
    read_velocities(b, hold);
    // the momenta of a point mass or a thin rod leave a part of the velocities of its node free: they are those of its
    // initial motion, or zero in inertial space
    std::vector<int> body_motion(m.bodies.size(), -1);
    for (size_t k = 0; k < b.motions.size() && motions; ++k)
        for (int i : b.motions[k].bodies) body_motion[i] = int(k);
    for (size_t i = 0; i < m.bodies.size(); ++i) {
        const Node& n = m.nodes[m.bodies[i].node];
        const int k = body_motion[i];
        if (m.bodies[i].invertible || n.fixed || (k < 0 && !moving)) continue;
        Vec6 q = Vec6::Zero();
        if (k >= 0) q << motion_velocity(b.motions[k], n.x0), b.motions[k].W;
        if (moving) {
            q.head<3>() -= m.va + m.wa.cross(n.x0);
            q.tail<3>() -= m.wa;
        }
        held.segment<6>(n.dof) = q;
        any = true;
    }
    consistent_rates(m, y, lam, yd, 1000, any ? &held : nullptr, b.held_rates.empty() ? nullptr : &b.held_rates);
}

// rates of the center of a beam element (displacement and rotation) from those of its two nodes: the time derivative
// of the compatibility equations at zero rotation increments
static Vec6 element_rates(const Model& m, const GebElement& e, const Vec& y, const Vec6& left, const Vec6& right) {
    typedef Dual<GEB_NZ> D;
    const Node &n1 = m.nodes[e.n1], &n2 = m.nodes[e.n2];
    D z[GEB_NZ], out[12];
    for (int i = 0; i < 18; ++i) z[i] = D(y[e.dof + i], i);
    for (int i = 0; i < 6; ++i) {
        z[18 + i] = D(n1.fixed ? 0.0 : y[n1.dof + i], 18 + i);
        z[24 + i] = D(n2.fixed ? 0.0 : y[n2.dof + i], 24 + i);
    }
    geb_compat<D>(e, n1.Cref, n2.Cref, z, out);
    Eigen::Matrix<double, 12, 12> A, B;  // unknowns: rates of u, dth, F and M; given: rates of the nodes
    for (int i = 0; i < 12; ++i)
        for (int k = 0; k < 12; ++k) {
            A(i, k) = out[i].d[k];
            B(i, k) = out[i].d[18 + k];
        }
    for (int k = 6; k < 12; ++k) {  // the compliances are small numbers
        const double s = A.col(k).cwiseAbs().maxCoeff();
        if (s > 0.0) A.col(k) /= s;
    }
    Eigen::Matrix<double, 12, 1> q;
    q << left, right;
    const Eigen::Matrix<double, 12, 1> x = A.colPivHouseholderQr().solve(-(B * q));
    return x.head<6>();
}

void add_motions(BuiltModel& b, Vec& y, Vec& yd, double lam, WakeIteration* info) {
    Model& m = b.m;
    // rates of a node in a motion: relative to the analysis frame, turned with the node
    auto rates = [&](int node, const InitialMotion& im) {
        const Node& n = m.nodes[node];
        Vec6 q = Vec6::Zero();
        if (n.fixed) return q;
        q << n.Cref * V3(motion_velocity(im, n.x0) - m.va - m.wa.cross(n.x0)), n.Cref * V3(im.W - m.wa);
        return q;
    };
    // momenta of the section or body mass matrix M whose axes are the columns of R
    auto momenta = [&](const Mat6& M, const Eigen::Matrix3d& R, const V3& v, const V3& w, bool spatial) {
        Vec6 VW;
        VW << R.transpose() * v, R.transpose() * w;
        const Vec6 PH = M * VW;
        if (!spatial) return PH;
        Vec6 ph;
        ph << R * PH.head<3>(), R * PH.tail<3>();
        return ph;
    };
    Vec held = Vec::Zero(m.ndof), given = Vec::Zero(m.ndof);
    for (const InitialMotion& im : b.motions) {
        for (int k : im.beams) {
            const BeamInfo& bi = b.beams[k];
            for (int e = bi.elem0; e < bi.elem0 + bi.nelem; ++e) {
                const GebElement& el = m.elems[e];
                const Vec6 l = rates(el.n1, im), r = rates(el.n2, im), q = element_rates(m, el, y, l, r);
                const V3 x = el.rc + V3(y.segment<3>(el.dof));
                y.segment<6>(el.dof + 12) =
                    momenta(bi.element_mass.empty() ? bi.Mass : bi.element_mass[e - bi.elem0], el.Cref * el.R0,
                            m.va + m.wa.cross(x) + q.head<3>(), m.wa + q.tail<3>(), el.spatial);
                if (!m.nodes[el.n1].fixed) held.segment<6>(m.nodes[el.n1].dof) = l;
                if (!m.nodes[el.n2].fixed) held.segment<6>(m.nodes[el.n2].dof) = r;
            }
        }
        for (int k : im.bodies) {
            const RigidBody& rb = m.bodies[k];
            const Node& n = m.nodes[rb.node];
            const Vec6 q = rates(rb.node, im);
            const V3 x = n.fixed ? n.x0 : V3(n.x0 + y.segment<3>(n.dof));
            y.segment<6>(rb.dof) = momenta(rb.Mass, n.Cref, m.va + m.wa.cross(x) + q.head<3>(), m.wa + q.tail<3>(),
                                           rb.spatial);
            if (!rb.invertible && !n.fixed) given.segment<6>(n.dof) = q;  // see initial_state
        }
    }
    clear_inflow(m, y);  // the induced velocities of the static state are not a start for those of the motions
    start_wakes(m, y, lam, info);
    // the rates that an element reads from the state (initial_state); the other objects are at rest in the frame
    const std::vector<char> bare = bare_beam_nodes(m);
    read_velocities(b, [&](int node, bool translation, bool rotation, bool reads) {
        if (node < 0 || m.nodes[node].dof < 0) return;
        const int d = m.nodes[node].dof;
        if (rotation) given.segment<3>(d + 3) = held.segment<3>(d + 3);
        if (translation && reads && (bare[node] & 1)) given.segment<3>(d) = held.segment<3>(d);
    });
    consistent_rates(m, y, lam, yd, 1000, &given, b.held_rates.empty() ? nullptr : &b.held_rates);
}

std::vector<RotationHold> rotation_holds(const BuiltModel& b) {
    const Model& m = b.m;
    std::vector<RotationHold> out;
    for (const InitialMotion& im : b.motions) {
        const V3 w = im.W - m.wa;
        if (!(w.norm() > 1e-12 * (im.W.norm() + m.wa.norm()))) continue;
        const V3 a = w.normalized();
        // parts: nodes that the beams of the motion join
        std::map<int, int> part;
        std::function<int(int)> root = [&](int n) {
            part.emplace(n, n);
            return part[n] == n ? n : part[n] = root(part[n]);
        };
        for (int k : im.beams)
            for (int n : b.beams[k].nodes) part[root(n)] = root(b.beams[k].nodes[0]);
        for (int k : im.bodies) root(m.bodies[k].node);
        std::set<int> done;
        auto hold = [&](int n) {
            if (m.nodes[n].fixed || !done.insert(root(n)).second) return;
            out.push_back({n, a});
        };
        for (int k : im.bodies) hold(m.bodies[k].node);
        for (int k : im.beams)  // without a body: a node on the axis of the motion
            for (int n : b.beams[k].nodes) {
                const V3 r = m.nodes[n].x0 - (im.has_c ? im.c : V3(V3::Zero()));
                if ((r - r.dot(a) * a).norm() < 1e-9 * m.Lc) hold(n);
            }
    }
    return out;
}

}  // namespace deck
}  // namespace rd
