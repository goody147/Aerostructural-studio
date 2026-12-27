/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * points.cpp - operating points that define parameters of an input deck (points.hpp).
 */
#include "deck/points.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <memory>
#include <mutex>

#include "deck/builder.hpp"

namespace rd {
namespace deck {

using namespace detail;

namespace {

typedef Eigen::Vector3d V3;
const double kPi = 3.14159265358979323846;
const double kDeg = kPi / 180.0;

std::string g17(double v) {
    char b[64];
    std::snprintf(b, sizeof b, "%.17g", v);
    return b;
}

// blocks with the location of another block, so that messages name the deck of the user
Block with_values(const Block& at, const std::string& key, const std::vector<std::string>& v) {
    Block b;
    b.key = key;
    b.file = at.file;
    b.line = at.line;
    b.groups.resize(1);
    b.groups[0].values = v;
    return b;
}
Block with_blocks(const Block& at, const std::string& key, std::vector<Block> children) {
    Block b;
    b.key = key;
    b.file = at.file;
    b.line = at.line;
    b.groups.resize(1);
    b.groups[0].has_blocks = true;
    b.groups[0].children = std::move(children);
    return b;
}
std::vector<std::string> triple(const V3& v) { return {g17(v[0]), g17(v[1]), g17(v[2])}; }

// blocks of the deck that hold the named items: every @X_DEFINITION with the items of its list that are in names
void add_items(const std::vector<Block>& deck, const char* def, const char* item, const std::set<std::string>& names,
               std::vector<Block>& out) {
    for (const Block& b : deck) {
        if (b.key != def) continue;
        std::vector<Block> chosen;
        for (const Named& n : named_items(b, item))
            if (names.count(n.name)) chosen.push_back(*n.block);
        if (!chosen.empty()) out.push_back(with_blocks(b, def, chosen));
    }
}

struct PropellerState {
    double pitch = 0.0;
    RotorOutput out;
    int runs = 0;  // steady states computed for it
};

// contents of a block without its place in the deck
void content(const Block& b, std::string& s) {
    s += "@" + b.key;
    for (const Group& g : b.groups) {
        s += "{";
        for (const std::string& v : g.values) s += v + ",";
        for (const Block& c : g.children) content(c, s);
        s += "}";
    }
}

// steady states of the propeller of a deck at one speed
class SteadyPropeller {
public:
    // item: the @PROPELLER_NAME block; flight_speed: null for the air velocity of the propeller
    SteadyPropeller(const Block& at, const Named& item, const std::vector<Block>& deck, const Params& P, double speed,
                    const double* flight_speed, int threads)
        : at_(at), item_(item), threads_(threads) {
        Props p(*item.block, item.props);
        const Block& ab = p.need("AXIS");
        const std::vector<double> av = nums(ab, P, 3, 3);
        V3 a(av[0], av[1], av[2]);
        if (!(a.norm() > 0.0)) fail(ab, "zero axis");
        a.normalize();
        double sense = 1.0;
        if (const Block* b = p.get("ROTATION")) sense = option(*b, {"RIGHT", "LEFT"}) == "RIGHT" ? 1.0 : -1.0;
        radius_ = num(p.need("RADIUS"), P);
        V3 air = V3::Zero();
        if (flight_speed) {
            air = -*flight_speed * a;
        } else if (const Block* b = p.get("AIR_VELOCITY")) {
            const std::vector<double> v = nums(*b, P, 3, 3);
            air = V3(v[0], v[1], v[2]);
            if ((air - air.dot(a) * a).norm() > 1e-9 * air.norm())
                fail(at, "the air velocity of the propeller is not along its axis: a steady state in a frame that "
                         "turns with the propeller needs axial flow (@FLIGHT_SPEED of the point replaces the air "
                         "velocity)");
        }
        speed_ = speed;
        axial_ = -air.dot(a);
        // names of the sections and of the airfoil
        std::set<std::string> sections, airfoil;
        if (const Block* b = p.get("SECTION_NAME")) sections.insert(word(*b));
        if (const Block* b = p.get("SECTIONS"))
            for (size_t i = 1; i < values(*b).size(); i += 2) sections.insert(values(*b)[i]);
        airfoil.insert(word(p.need("AIRFOIL_NAME")));
        // the propeller alone, on the ground of the turning frame
        std::vector<Block> params;
        for (const auto& kv : P) params.push_back(with_values(at, kv.first, {g17(kv.second)}));
        blocks_.push_back(with_blocks(at, "PARAMETERS", params));
        blocks_.push_back(with_blocks(at, "ENVIRONMENT", {with_values(at, "FRAME_ANGULAR_VELOCITY",
                                                                      triple(sense * speed * a))}));
        add_items(deck, "SECTION_DEFINITION", "SECTION_NAME", sections, blocks_);
        add_items(deck, "AIRFOIL_DEFINITION", "AIRFOIL_NAME", airfoil, blocks_);
        std::vector<Block> prop_items;
        static const std::set<std::string> replaced = {"HUB_NODE", "CENTER", "PITCH", "PITCH_GOVERNOR",
                                                       "PITCH_SCHEDULE", "PITCH_MOTION", "AIR_VELOCITY"};
        for (const Block& b : item.props->children)
            if (!replaced.count(b.key)) prop_items.push_back(b);
        prop_items.push_back(with_values(at, "CENTER", {"0", "0", "0"}));
        prop_items.push_back(with_values(at, "AIR_VELOCITY", triple(air)));
        prop_items.push_back(with_values(at, "PITCH", {"0"}));  // replaced in solve(): the last item
        Block prop = *item.block;
        prop.groups[1].children = prop_items;
        blocks_.push_back(with_blocks(at, "PROPELLER_DEFINITION", {prop}));
        // twist of the airfoils at 0.75 R
        if (const Block* b = p.get("TWIST")) {
            const std::vector<double> v = nums(*b, P, 2, 1u << 20);
            const double r = 0.75 * radius_;
            twist_ = v.size() > 1 ? v[1] : 0.0;
            for (size_t i = 2; i + 1 < v.size(); i += 2) {
                if (r >= v[i]) twist_ = v[i + 1];
                else if (r > v[i - 2]) twist_ = v[i - 1] + (v[i + 1] - v[i - 1]) * (r - v[i - 2]) / (v[i] - v[i - 2]);
            }
        }
    }

    double radius() const { return radius_; }
    double axial_speed() const { return axial_; }
    // pitch at which the section at 0.75 R has no angle of attack in the flow without induced velocity
    double zero_incidence() const { return std::atan2(axial_, speed_ * 0.75 * radius_) - twist_; }
    // all inputs of the steady states
    std::string inputs() const {
        std::string s;
        for (const Block& b : blocks_) content(b, s);
        return s;
    }

    PropellerState solve(double pitch) {
        Block& prop = blocks_.back().groups[0].children[0];
        prop.groups[1].children.back() = with_values(at_, "PITCH", {g17(pitch)});
        BuiltModel b = build_model(blocks_, {}, {}, threads_);
        Vec y, yd;
        initial_state(b, y, yd, 1.0, false, false);
        wake_ = !b.m.wake.lines.empty();
        if (last_.size() == y.size()) {  // the state at the pitch before this one starts the iteration
            y = last_;
            clear_inflow(b.m, y);
            if (wake_) {
                b.m.wake.start(wake_points(b.m, y, true), 0.0);
                b.m.wake.take(last_wake_);
            }
        }
        Newton nw;
        nw.rtol = 1e-12;
        NewtonResult r = solve_steady(nw, b.m, y, 1.0);
        if (!r.converged && last_.size() == y.size()) {
            initial_state(b, y, yd, 1.0, false, false);
            b.m.wake.stop();
            Newton again;
            again.rtol = nw.rtol;
            r = solve_steady(again, b.m, y, 1.0);
        }
        if (!r.converged)
            fail(at_, "the steady state of the propeller '" + item_.name + "' at the pitch " + fmt_g(pitch / kDeg) +
                          " deg did not converge");
        last_ = y;
        if (wake_) last_wake_ = b.m.wake;
        PropellerState s;
        s.pitch = pitch;
        s.out = rotor_output(b.m, y, 0, 1.0);
        ++runs;
        return s;
    }

    // pitch at which value(state) is the target, inside the limits lo and hi of the pitch
    PropellerState find(const std::function<double(const RotorOutput&)>& value, const char* what, double target,
                        double lo, double hi) {
        const double step = 2.0 * kDeg;
        PropellerState a = solve(std::min(std::max(zero_incidence(), lo), hi));
        double fa = value(a.out) - target;
        if (fa == 0.0) return a;
        const double up = fa < 0.0 ? 1.0 : -1.0;
        PropellerState b = a;
        double fb = fa;
        for (int k = 0;; ++k) {
            const double next = std::min(std::max(a.pitch + up * step, lo), hi);
            const bool end = next == a.pitch;
            if (!end) {
                b = solve(next);
                fb = value(b.out) - target;
                if (fb == 0.0) return b;
                if ((fb > 0.0) != (fa > 0.0)) break;
            }
            // beyond the largest (or smallest) value of the quantity the search cannot reach the target
            if (end || std::fabs(fb) >= std::fabs(fa) || k == 60)
                fail(at_, std::string("no pitch gives the ") + what + " " + fmt_g(target) + ": it reaches " +
                              fmt_g(value(a.out)) + " at the pitch " + fmt_g(a.pitch / kDeg) + " deg");
            a = b;
            fa = fb;
        }
        // false position; an end that stays enters the next secant with half its value (Illinois)
        double ga = fa, gb = fb;
        // the iterations of a wake end at a change of the circulations of 1e-5 (WakeIteration)
        const double tol = (wake_ ? 1e-5 : 1e-12) * std::max(std::fabs(target), std::fabs(value(b.out)));
        for (int k = 0; k < 60 && std::fabs(b.pitch - a.pitch) > 1e-14; ++k) {
            const PropellerState c = solve(b.pitch - gb * (b.pitch - a.pitch) / (gb - ga));
            const double fc = value(c.out) - target;
            if (std::fabs(fc) <= tol) return c;
            if ((fc > 0.0) != (fb > 0.0)) {
                a = b;
                fa = ga = fb;
            } else {
                ga *= 0.5;
            }
            b = c;
            fb = gb = fc;
        }
        return std::fabs(fa) < std::fabs(fb) ? a : b;
    }

    int runs = 0;

private:
    const Block& at_;
    const Named& item_;
    std::vector<Block> blocks_;
    double speed_ = 0.0, axial_ = 0.0, radius_ = 0.0, twist_ = 0.0;
    int threads_ = 1;
    Vec last_;
    bool wake_ = false;
    WakeSystem last_wake_;
};

// steady states of the points of this process by their inputs
std::map<std::string, PropellerState>& stored_states() {
    static std::map<std::string, PropellerState> s;
    return s;
}
std::mutex stored_lock;

}  // namespace

void Points::check_name(const Named& n, const char* what) {
    bool id = !std::isdigit(static_cast<unsigned char>(n.name[0]));
    for (char c : n.name) id = id && (std::isalnum(static_cast<unsigned char>(c)) || c == '_');
    if (!id)
        fail(*n.block, std::string("the name of ") + what + " starts the names of parameters: letters, digits and _, "
                       "no digit at the start");
    if (!names_.insert(n.name).second) fail(*n.block, "point defined twice");
}

void Points::define(const Block& where, const std::string& name, double value) {
    if (P_.count(name)) fail(where, "the parameter " + name + " is defined already");
    P_[name] = value;
    values_.emplace_back(name, value);
}

// ------------------------------------------------------------------------------------------------- flight condition
void Points::flight(const Block& definition) {
    for (const Named& n : named_items(definition, "FLIGHT_POINT_NAME")) {
        check_name(n, "a flight point");
        Props p(*n.block, n.props);
        const double h = p.get("ALTITUDE") ? num(*p.get("ALTITUDE"), P_) : 0.0;
        const double dT = p.get("TEMPERATURE_OFFSET") ? num(*p.get("TEMPERATURE_OFFSET"), P_) : 0.0;
        const Block *tb = p.get("TRUE_AIRSPEED"), *eb = p.get("EQUIVALENT_AIRSPEED"), *mb = p.get("MACH_NUMBER");
        if (int(tb != nullptr) + int(eb != nullptr) + int(mb != nullptr) > 1)
            fail(*n.block, "give one of @TRUE_AIRSPEED, @EQUIVALENT_AIRSPEED and @MACH_NUMBER");
        p.done();
        double ps = 0.0, Ts = 0.0;
        gp_isa(h, dT, &ps, &Ts);
        if (!(Ts > 0.0)) fail(*n.block, "no positive temperature at this altitude");
        const double R = 287.05287, gamma = 1.4, rho0 = 1.225;  // standard atmosphere
        const double rho = ps / (R * Ts), a = std::sqrt(gamma * R * Ts);
        const double V = tb ? num(*tb, P_) : eb ? num(*eb, P_) * std::sqrt(rho0 / rho) : mb ? num(*mb, P_) * a : 0.0;
        if (V < 0.0) fail(*n.block, "the airspeed must not be negative");
        const std::pair<const char*, double> q[] = {
            {"altitude", h}, {"temperature_offset", dT}, {"pressure", ps}, {"temperature", Ts}, {"density", rho},
            {"speed_of_sound", a}, {"true_airspeed", V}, {"equivalent_airspeed", V * std::sqrt(rho / rho0)},
            {"mach_number", V / a}, {"dynamic_pressure", 0.5 * rho * V * V}};
        for (const auto& kv : q) define(*n.block, n.name + "_" + kv.first, kv.second);
        notes_.push_back("flight point " + n.name + ": altitude " + fmt_g(h) + " m, " + fmt_g(Ts) + " K, density " +
                         fmt_g(rho) + " kg/m^3, true airspeed " + fmt_g(V) + " m/s, Mach number " + fmt_g(V / a) +
                         "; parameters " + n.name + "_...");
    }
}

// ------------------------------------------------------------------------------------------------- engine
void Points::engine(const Block& definition, const std::map<std::string, EngineModelText>& models) {
    for (const Named& n : named_items(definition, "ENGINE_POINT_NAME")) {
        check_name(n, "an engine point");
        Props p(*n.block, n.props, {"LIMIT"});
        const std::shared_ptr<const EngineStudy> s = read_engine_study(p, *n.block, "ENGINE_PERFORMANCE", P_, models);
        p.done();
        if (s->flights.size() != 1 || s->fuel_flows.size() > 1 || !s->fractions.empty())
            fail(*n.block, "an engine point is one steady state: one altitude and one Mach number, with one fuel "
                           "flow or with limits and no fractions");
        int text_at = -1;
        const std::vector<std::string> cols = engine_columns(*s, text_at);
        std::vector<double> row;
        std::string limit;
        Log quiet(std::string(), false);
        const int bad = engine_performance(*s, quiet, [&](const std::vector<double>& v, const std::string& text) {
            row = v;
            limit = text;
        });
        if (bad > 0 || row.empty()) {
            const size_t at = size_t(std::find(cols.begin(), cols.end(), "status") - cols.begin());
            fail(*n.block, "the " + s->label + " has no such steady state (status " +
                               (row.empty() ? std::string("unknown") : fmt_g(row[at])) +
                               " of the analysis ENGINE_PERFORMANCE)");
        }
        size_t k = 0;
        for (size_t c = 0; c < cols.size(); ++c) {
            if (int(c) == text_at) continue;
            std::string name = n.name + "_" + cols[c];
            std::replace(name.begin(), name.end(), '.', '_');  // the dot of a component column
            define(*n.block, name, row[k++]);
        }
        std::string speeds;
        for (size_t i = 0; i < s->spools.size(); ++i)
            speeds += (i ? ", " : "") + fmt_g(P_[n.name + "_speed_" + s->spools[i]]);
        notes_.push_back("engine point " + n.name + " of the " + s->label + ": fuel flow " +
                         fmt_g(P_[n.name + "_fuel_flow"]) + " kg/s" +
                         (limit.empty() || limit == "NONE" ? "" : " at the limit " + limit) + ", spool speeds " +
                         speeds + " rad/s; " + std::to_string(k) + " parameters " + n.name + "_...");
    }
}

// ------------------------------------------------------------------------------------------------- propeller
void Points::propeller(const Block& definition, const std::vector<Block>& blocks) {
    for (const Named& n : named_items(definition, "PROPELLER_POINT_NAME")) {
        check_name(n, "a propeller point");
        Props p(*n.block, n.props);
        const Block& nb = p.need("PROPELLER_NAME");
        const std::string name = word(nb);
        std::vector<Named> found;
        for (const Block& b : blocks)
            if (b.key == "PROPELLER_DEFINITION")
                for (const Named& q : named_items(b, "PROPELLER_NAME"))
                    if (q.name == name && q.props) found.push_back(q);
        if (found.empty()) fail(nb, "no propeller named '" + name + "'");
        const Block& sb = p.need("SPEED");
        const double speed = num(sb, P_);
        if (!(speed > 0.0)) fail(sb, "positive value expected");
        double V = 0.0;
        const Block* vb = p.get("FLIGHT_SPEED");
        if (vb) V = num(*vb, P_);
        const Block *tb = p.get("PITCH"), *rb = p.get("PITCH_RANGE");
        const char* keys[3] = {"THRUST", "TORQUE", "POWER"};
        const char* words[3] = {"thrust", "torque", "power"};
        const Block* target = nullptr;
        int kind = -1, given = tb ? 1 : 0;
        for (int i = 0; i < 3; ++i)
            if (const Block* b = p.get(keys[i])) {
                target = b;
                kind = i;
                ++given;
            }
        if (given != 1) fail(*n.block, "give one of @PITCH, @THRUST, @TORQUE and @POWER");
        if (rb && tb) fail(*rb, "only with @THRUST, @TORQUE or @POWER");
        double lo = -90.0 * kDeg, hi = 90.0 * kDeg;
        if (rb) {
            const std::vector<double> v = nums(*rb, P_, 2, 2);
            if (!(v[1] > v[0])) fail(*rb, "expected the lower and the upper limit of the pitch");
            lo = v[0];
            hi = v[1];
        }
        p.done();
        SteadyPropeller prop(*n.block, found[0], blocks, P_, speed, vb ? &V : nullptr, threads_);
        const double goal = num(tb ? *tb : *target, P_);
        const std::string key = prop.inputs() + (tb ? "pitch" : words[kind]) + "=" + g17(goal) + "," + g17(lo) + "," +
                                g17(hi);
        PropellerState s;
        bool stored = false;
        {
            const std::lock_guard<std::mutex> lock(stored_lock);
            const auto it = stored_states().find(key);
            if ((stored = it != stored_states().end())) s = it->second;
        }
        if (!stored) {
            s = tb ? prop.solve(goal)
                   : prop.find([kind](const RotorOutput& o) { return kind == 0 ? o.T : kind == 1 ? o.Q : o.P; },
                               words[kind], goal, lo, hi);
            s.runs = prop.runs;
            const std::lock_guard<std::mutex> lock(stored_lock);
            stored_states()[key] = s;
        }
        const double Va = prop.axial_speed(), rev = speed / (2.0 * kPi), D = 2.0 * prop.radius();
        // air density of the propeller, for the coefficients
        double rho = 1.225;
        Props q(*found[0].block, found[0].props);
        if (const Block* b = q.get("AIR_DENSITY")) rho = num(*b, P_);
        const double T = s.out.T, Q = s.out.Q, W = s.out.P;
        const std::pair<const char*, double> v[] = {
            {"pitch", s.pitch}, {"speed", speed}, {"flight_speed", Va}, {"thrust", T}, {"torque", Q}, {"power", W},
            {"induced_velocity", s.out.vi}, {"advance_ratio", Va / (rev * D)},
            {"thrust_coefficient", T / (rho * rev * rev * std::pow(D, 4))},
            {"power_coefficient", W / (rho * rev * rev * rev * std::pow(D, 5))},
            {"efficiency", W != 0.0 ? T * Va / W : 0.0}};
        for (const auto& kv : v) define(*n.block, n.name + "_" + kv.first, kv.second);
        notes_.push_back("propeller point " + n.name + " of the propeller " + name + ": pitch " +
                         fmt_g(s.pitch / kDeg) + " deg at " + fmt_g(speed) + " rad/s and " + fmt_g(Va) +
                         " m/s, thrust " + fmt_g(T) + ", torque " + fmt_g(Q) + ", efficiency " +
                         fmt_g(P_[n.name + "_efficiency"]) + " (" + std::to_string(s.runs) +
                         " steady states); parameters " + n.name + "_...");
    }
}

}  // namespace deck
}  // namespace rd
