/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * engine.cpp - engine models of an input deck and the analyses of an engine alone (engine.hpp).
 */
#include "deck/engine.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace rd {
namespace deck {

using namespace detail;

namespace {

const double kRpm = 30.0 / 3.14159265358979323846;  // rad/s to rpm
const double kNaN = std::numeric_limits<double>::quiet_NaN();

// {name or value} { properties } of an item inside a definition
struct Item {
    std::string head;
    const Group* props;
};
Item item(const Block& b, const char* what) {
    if (b.groups.empty() || b.groups[0].has_blocks || b.groups[0].values.size() != 1 || b.groups.size() > 2 ||
        (b.groups.size() == 2 && !b.groups[1].has_blocks && !b.groups[1].values.empty()))
        fail(b, std::string("expected {") + what + "} { properties }");
    return {b.groups[0].values[0], b.groups.size() == 2 && b.groups[1].has_blocks ? &b.groups[1] : nullptr};
}

// map of a compressor or turbine from its speed lines
void read_map(Props& q, const Block& cb, const Params& P, gas::ComponentSpec& c) {
    const bool turb = c.type == gas::ComponentSpec::TURBINE;
    double ks = 1.0, kw = 1.0, kp = 1.0, ke = 1.0;
    if (const Block* b = q.get("SPEED_SCALE")) ks = num(*b, P);
    if (const Block* b = q.get("FLOW_SCALE")) kw = num(*b, P);
    if (const Block* b = q.get(turb ? "EXPANSION_RATIO_SCALE" : "PRESSURE_RATIO_SCALE")) kp = num(*b, P);
    if (const Block* b = q.get("EFFICIENCY_SCALE")) ke = num(*b, P);
    if (turb)
        for (double v : nums(q.need("EXPANSION_RATIOS"), P, 2, 100000)) c.er.push_back(1.0 + kp * (v - 1.0));
    const std::vector<const Block*> lines = q.all("SPEED_LINE");
    if (lines.size() < 2) fail(cb, "at least two @SPEED_LINE blocks are required");
    for (const Block* lb : lines) {
        const Item it = item(*lb, "corrected speed");
        Props r(*lb, it.props);
        c.speeds.push_back(ks * eval_number(it.head, P, lb->where() + ": @" + lb->key));
        std::vector<double> w = nums(r.need("FLOW"), P, 2, 100000), e = nums(r.need("EFFICIENCY"), P, 2, 100000);
        for (double& v : w) v *= kw;
        for (double& v : e) v *= ke;
        c.flow.push_back(w);
        c.eta.push_back(e);
        if (!turb) {
            std::vector<double> pr = nums(r.need("PRESSURE_RATIO"), P, 2, 100000);
            for (double& v : pr) v = 1.0 + kp * (v - 1.0);
            c.pr.push_back(pr);
        }
        r.done();
    }
    if (const Block* b = q.get("FIRST_LINE_PARAMETER")) c.guess = num(*b, P);
    if (const Block* b = q.get("LINE_PARAMETER_RANGE")) {
        const std::vector<double> v = nums(*b, P, 2, 2);
        c.beta_min = v[0];
        c.beta_max = v[1];
    }
}

// row of the result file at a steady state (nan: the gas-path values are written as not-a-number)
std::vector<double> result_row(const EngineStudy& s, const gas::Flight& f, double fraction, int status,
                               const gas::SteadyState& st, bool nan) {
    const gp_engine* e = s.engine.get();
    const gp_result& g = st.gas;
    std::vector<double> v{f.alt, f.mach, f.dT, st.fuel_flow};
    if (!s.limits.empty()) v.push_back(fraction);
    v.push_back(double(status));
    const size_t n0 = v.size();
    for (size_t k = 0; k < s.spools.size(); ++k) v.insert(v.end(), {st.omega[k], g.Qnet[k], g.Pnet[k]});
    v.insert(v.end(), {g.W, g.far4, g.Fn, g.Fg, g.P0, g.T0, g.V0, g.Pt2, g.Tt2});
    for (int i = 0; i < gp_ncomp(e); ++i) {
        const gp_station& a = g.st[i];
        v.insert(v.end(), {a.Pt, a.Tt});
        const int type = gp_comp_type(e, i);
        if (type != GP_COMPRESSOR && type != GP_TURBINE) continue;
        // total state before the component; the fuel-air ratio does not change in it. Bled air that returns at its
        // inlet mixes with the stream at the same total pressure. The temperature of the mixture is that of the
        // corrected speed, and where the spool stands still that of the exit, because no work is done
        const double pt1 = i > 0 ? g.st[i - 1].Pt : g.P0;
        double tt1 = i > 0 ? g.st[i - 1].Tt : g.T0;
        if (i > 0 && a.W != g.st[i - 1].W) {
            const double n = st.omega[size_t(gp_comp_spool(e, i))] * kRpm;
            tt1 = a.Nc != 0.0 ? 288.15 * (n / a.Nc) * (n / a.Nc) : a.Tt;
        }
        double nc[2], be[2];
        gp_map_axes(e, i, nc, be);
        const bool in_map = a.Nc >= nc[0] && a.Nc <= nc[1] && a.beta >= be[0] && a.beta <= be[1];
        v.insert(v.end(), {a.beta, a.Nc / kRpm, a.Wc, type == GP_TURBINE ? pt1 / a.Pt : a.Pt / pt1,
                           gas::isentropic_efficiency(type, tt1, a.Tt, a.Pt / pt1, a.fuel_air), a.Q,
                           in_map ? 1.0 : 0.0, tt1});
    }
    if (nan)
        for (size_t i = n0; i < v.size(); ++i) v[i] = kNaN;
    return v;
}

}  // namespace

MapUse::MapUse(const gp_engine* e) {
    for (int i = 0; i < gp_ncomp(e); ++i) {
        const int type = gp_comp_type(e, i);
        if (type != GP_COMPRESSOR && type != GP_TURBINE) continue;
        Map m;
        m.comp = i;
        m.name = gp_comp_name(e, i);
        gp_map_axes(e, i, m.nc, m.be);
        m.low = m.nc[0];
        m.high = m.nc[1];
        maps_.push_back(m);
    }
}

void MapUse::add(const gp_result& g) {
    ++states_;
    for (Map& m : maps_) {
        const gp_station& a = g.st[m.comp];
        const bool speed = a.Nc < m.nc[0] || a.Nc > m.nc[1], end = a.beta < m.be[0] || a.beta > m.be[1];
        if (speed || end) ++m.states;
        if (speed) ++m.speeds;
        if (end) m.ends = true;
        m.low = std::min(m.low, a.Nc);
        m.high = std::max(m.high, a.Nc);
    }
}

std::vector<MapUse::Exit> MapUse::exits() const {
    std::vector<Exit> out;
    for (const Map& m : maps_) {
        if (m.states == 0) continue;
        Exit x;
        x.component = m.name;
        x.states = m.states;
        x.always = m.speeds == states_;
        if (m.low < 0.5 * m.nc[0] || m.high > 2.0 * m.nc[1])
            x.hint = ". @SPEED_SCALE is the factor from the speeds of the lines of this map to rad/s: RPM for a map in "
                     "rpm";
        char text[160];
        if (m.low < m.nc[0]) {
            std::snprintf(text, sizeof text, "corrected speed down to %.0f rpm, the map begins at %.0f rpm", m.low,
                          m.nc[0]);
            x.where = text;
        }
        if (m.high > m.nc[1]) {
            std::snprintf(text, sizeof text, "corrected speed up to %.0f rpm, the map ends at %.0f rpm", m.high,
                          m.nc[1]);
            x.where += (x.where.empty() ? "" : ", ") + std::string(text);
        }
        if (m.ends) x.where += (x.where.empty() ? "" : ", ") + std::string("beyond the ends of the speed lines");
        out.push_back(x);
    }
    return out;
}

// ------------------------------------------------------------------------------------------------- engine model
gas::EngineModel read_engine_model(const Named& n, const Params& P) {
    using gas::ComponentSpec;
    gas::EngineModel em;
    em.name = n.name;
    Props p(*n.block, n.props, {"SPOOL_NAME", "COMPONENT_NAME"});
    std::map<std::string, int> spool_index, comp_index;
    for (const Block* sb : p.all("SPOOL_NAME")) {
        const Item it = item(*sb, "name");
        if (!valid_name(it.head)) fail(*sb, "invalid spool name");
        if (spool_index.count(it.head)) fail(*sb, "spool defined twice");
        Props q(*sb, it.props);
        gas::SpoolSpec sp;
        sp.name = it.head;
        sp.speed_ref = num(q.need("REFERENCE_SPEED"), P);
        if (const Block* b = q.get("INERTIA")) sp.inertia = num(*b, P);
        const Block *ot = q.get("OFFTAKE_TORQUE"), *op = q.get("OFFTAKE_POWER"), *os = q.get("OFFTAKE_SPEED");
        if (ot && op) fail(*op, "give either @OFFTAKE_TORQUE or @OFFTAKE_POWER");
        if (os && !op) fail(*os, "only with @OFFTAKE_POWER");
        if (ot) sp.offtake_torque = num(*ot, P);
        if (op) {
            const double w = os ? num(*os, P) : sp.speed_ref;
            if (!(w > 0.0)) fail(*op, "the speed of the power offtake must be positive");
            sp.offtake_torque = num(*op, P) / w;
            if (!os) sp.offtake_power = num(*op, P);
        }
        q.done();
        spool_index[sp.name] = int(em.spools.size());
        em.spools.push_back(sp);
    }
    if (em.spools.empty()) fail(*n.block, "at least one @SPOOL_NAME block is required");
    for (const Block* cb : p.all("COMPONENT_NAME")) {
        const Item it = item(*cb, "name");
        if (!valid_name(it.head)) fail(*cb, "invalid component name");
        if (comp_index.count(it.head)) fail(*cb, "component defined twice");
        Props q(*cb, it.props, {"SPEED_LINE"});
        ComponentSpec c;
        c.name = it.head;
        const std::string ty =
            option(q.need("COMPONENT_TYPE"), {"INLET", "DUCT", "COMPRESSOR", "BURNER", "TURBINE", "NOZZLE"});
        if (ty == "INLET") {
            c.type = ComponentSpec::INLET;
            if (const Block* b = q.get("RAM_RECOVERY")) c.ram_recovery = num(*b, P);
        } else if (ty == "DUCT") {
            c.type = ComponentSpec::DUCT;
            if (const Block* b = q.get("PRESSURE_LOSS")) c.loss = num(*b, P);
        } else if (ty == "BURNER") {
            c.type = ComponentSpec::BURNER;
            if (const Block* b = q.get("PRESSURE_LOSS")) c.loss = num(*b, P);
            if (const Block* b = q.get("EFFICIENCY")) c.efficiency = num(*b, P);
            if (const Block* b = q.get("HEATING_VALUE")) c.heating_value = num(*b, P);
            if (const Block* b = q.get("REFERENCE_TEMPERATURE")) c.t_ref = num(*b, P);
        } else if (ty == "NOZZLE") {
            c.type = ComponentSpec::NOZZLE;
            c.area = num(q.need("AREA"), P);
            if (const Block* b = q.get("DISCHARGE_COEFFICIENT")) c.cd = num(*b, P);
            if (const Block* b = q.get("VELOCITY_COEFFICIENT")) c.cv = num(*b, P);
        } else {
            c.type = ty == "TURBINE" ? ComponentSpec::TURBINE : ComponentSpec::COMPRESSOR;
            const Block& sb = q.need("SPOOL");
            const auto sp = spool_index.find(word(sb));
            if (sp == spool_index.end()) fail(sb, "no spool named '" + word(sb) + "' in this engine model");
            c.spool = sp->second;
            read_map(q, *cb, P, c);
        }
        q.done();
        comp_index[c.name] = int(em.comps.size());
        em.comps.push_back(c);
    }
    p.done();
    try {
        em.check();
    } catch (const std::exception& e) {
        fail(*n.block, e.what());
    }
    return em;
}

// ------------------------------------------------------------------------------------------------- analyses
std::shared_ptr<const EngineStudy> read_engine_study(Props& p, const Block& owner, const std::string& type,
                                                     const Params& P,
                                                     const std::map<std::string, EngineModelText>& models) {
    auto s = std::make_shared<EngineStudy>();
    const Block *mb = p.get("ENGINE_MODEL"), *fb = p.get("ENGINE_FILE");
    const bool file_only = type == "ENGINE_FILE";
    if (file_only && (fb || !mb)) fail(owner, "@ENGINE_MODEL is required (the engine model whose file is written)");
    if (!mb == !fb) fail(owner, "give either @ENGINE_MODEL or @ENGINE_FILE");
    std::string path;
    if (mb) {
        const auto it = models.find(word(*mb));
        if (it == models.end()) fail(*mb, "no engine model named '" + word(*mb) + "'");
        s->label = "engine model '" + it->first + "'";
        s->text = it->second.text;
        s->spools = it->second.spools;
        s->offtake_power = it->second.offtake_power;
    } else {
        path = find_file(dir_of(fb->file), word(*fb));
        s->label = "engine file " + path;
    }
    try {
        s->engine = mb ? gas::load_engine_text(s->text, s->label) : gas::load_engine_file(path);
    } catch (const std::exception& e) {
        fail(mb ? *mb : *fb, e.what());
    }
    if (file_only) return s;
    const gp_engine* e = s->engine.get();
    const int ns = gp_nspool(e), nc = gp_ncomp(e);
    if (!mb)
        for (int k = 0; k < ns; ++k) s->spools.push_back(std::to_string(k + 1));
    auto spool = [&](const std::string& name, const Block& b) {
        for (int k = 0; k < ns; ++k)
            if (s->spools[k] == name) return k;
        fail(b, "no spool named '" + name + "' in the engine");
    };
    auto comp = [&](const std::string& name, const Block& b) {
        for (int i = 0; i < nc; ++i)
            if (name == gp_comp_name(e, i)) return i;
        fail(b, "no component named '" + name + "' in the engine");
    };
    // spool speeds
    const Block& sb = p.need("SPOOL_SPEEDS");
    const std::vector<std::string>& sv = values(sb);
    if (int(sv.size()) != ns) fail(sb, "expected one value for each of the " + std::to_string(ns) + " spools");
    for (int k = 0; k < ns; ++k) {
        const bool fr = upper(sv[k]) == "FREE";
        const double w = fr ? gp_spool_rpm_ref(e, k) / kRpm : eval_number(sv[k], P, sb.where() + ": @" + sb.key);
        if (fr && !(w > 0.0)) fail(sb, "the free spool " + s->spools[k] + " has no reference speed in the engine");
        s->omega.push_back(w);
        s->free_spool.push_back(fr);
    }
    // flight conditions: every altitude with every Mach number
    std::vector<double> alts{0.0}, machs{0.0};
    double dT = 0.0;
    if (const Block* b = p.get("ALTITUDES")) alts = nums(*b, P, 1, 100000);
    if (const Block* b = p.get("MACH_NUMBERS")) machs = nums(*b, P, 1, 100000);
    if (const Block* b = p.get("TEMPERATURE_OFFSET")) dT = num(*b, P);
    for (double a : alts)
        for (double m : machs) {
            if (m < 0.0) fail(owner, "negative Mach number");
            gas::Flight f;
            f.alt = a;
            f.mach = m;
            f.dT = dT;
            s->flights.push_back(f);
        }
    // fuel flows, or limits
    const Block *ff = p.get("FUEL_FLOWS"), *bs = p.get("BALANCED_SPOOL");
    const std::vector<const Block*> lims = p.all("LIMIT");
    if (int(ff != nullptr) + int(!lims.empty()) + int(bs != nullptr) != 1)
        fail(owner, "give one of @FUEL_FLOWS, @LIMIT blocks and @BALANCED_SPOOL");
    const Block *rb = p.get("CORRECTED_FUEL_FLOW_RANGE"), *qb = p.get("FUEL_FRACTIONS"), *nb = p.get("SCAN_STEPS");
    auto range = [&](const char* with) {
        if (!rb) {  // 0.2 to 4 percent of the largest air flow of the first compressor at the speed of reference
            double w = 0.0;
            for (int c = 0; c < gp_ncomp(e) && w == 0.0; ++c) {
                double nc[2], beta[2], out[3];
                if (gp_comp_type(e, c) != GP_COMPRESSOR || gp_map_axes(e, c, nc, beta) != 0) continue;
                const double n = std::min(std::max(gp_spool_rpm_ref(e, gp_comp_spool(e, c)), nc[0]), nc[1]);
                for (int j = 0; j <= 20; ++j)
                    if (gp_map_lookup(e, c, n, beta[0] + (beta[1] - beta[0]) * j / 20.0, 288.15, out) == 0)
                        w = std::max(w, out[0]);
            }
            if (!(w > 0.0)) fail(owner, std::string("@CORRECTED_FUEL_FLOW_RANGE is required with ") + with +
                                            " for an engine without a compressor map");
            s->wf_lo = 0.002 * w;
            s->wf_hi = 0.04 * w;
            s->auto_range = true;
            s->scan = 19;
            return;
        }
        const std::vector<double> r = nums(*rb, P, 2, 2);
        if (!(r[0] > 0.0 && r[1] > r[0])) fail(*rb, "expected two increasing positive values");
        s->wf_lo = r[0];
        s->wf_hi = r[1];
    };
    if (bs) {
        for (const Block* b : {qb, nb})
            if (b) fail(*b, "only with @LIMIT blocks");
        s->balanced = spool(word(*bs), *bs);
        if (s->free_spool[size_t(s->balanced)])
            fail(*bs, "the balanced spool needs a given speed in @SPOOL_SPEEDS; the net torque of a free spool is "
                      "zero at every fuel flow");
        range("@BALANCED_SPOOL");
        return s;
    }
    if (ff) {
        if (rb) fail(*rb, "only with @LIMIT blocks or @BALANCED_SPOOL");
        for (const Block* b : {qb, nb})
            if (b) fail(*b, "only with @LIMIT blocks");
        s->fuel_flows = nums(*ff, P, 1, 100000);
        for (double w : s->fuel_flows)
            if (w < 0.0) fail(*ff, "negative fuel flow");
        return s;
    }
    for (const Block* lb : lims) {
        const std::vector<std::string>& v = values(*lb);
        if (v.size() != 3) fail(*lb, "expected {kind, component or spool, value}");
        static const char* kinds[] = {"TEMPERATURE", "PRESSURE", "SPEED", "CORRECTED_SPEED", "POWER", "TORQUE"};
        gas::Limit l;
        int kind = -1;
        for (int i = 0; i < 6; ++i)
            if (upper(v[0]) == kinds[i]) kind = i;
        if (kind < 0)
            fail(*lb, "expected TEMPERATURE, PRESSURE, SPEED, CORRECTED_SPEED, POWER or TORQUE, found '" + v[0] + "'");
        l.kind = gas::Limit::Kind(kind);
        const bool of_comp = l.kind == gas::Limit::TEMPERATURE || l.kind == gas::Limit::PRESSURE ||
                             l.kind == gas::Limit::CORRECTED_SPEED;
        l.index = of_comp ? comp(v[1], *lb) : spool(v[1], *lb);
        if (l.kind == gas::Limit::CORRECTED_SPEED && gp_comp_spool(e, l.index) < 0)
            fail(*lb, "'" + v[1] + "' is not a compressor or turbine");
        l.value = eval_number(v[2], P, lb->where() + ": @" + lb->key);
        if (!(l.value > 0.0)) fail(*lb, "the limit must be positive");
        s->limits.push_back(l);
        s->limit_names.push_back(std::string(kinds[kind]) + "_" + v[1]);
    }
    range("@LIMIT blocks");
    if (qb) {
        s->fractions = nums(*qb, P, 1, 100000);
        for (double q : s->fractions)
            if (!(q > 0.0 && q < 1.0)) fail(*qb, "the fractions must lie between 0 and 1");
        std::sort(s->fractions.begin(), s->fractions.end(), [](double a, double b) { return a > b; });
        s->fractions.erase(std::unique(s->fractions.begin(), s->fractions.end()), s->fractions.end());
    }
    if (nb) {
        s->scan = integer(*nb, P);
        if (s->scan < 1) fail(*nb, "positive value expected");
    }
    return s;
}

std::vector<std::string> engine_columns(const EngineStudy& s, int& text_at) {
    const gp_engine* e = s.engine.get();
    std::vector<std::string> c{"altitude", "mach", "temperature_offset", "fuel_flow"};
    if (!s.limits.empty()) c.push_back("fuel_fraction");
    c.push_back("status");
    text_at = -1;
    if (!s.limits.empty()) {
        text_at = int(c.size());
        c.push_back("limit");
    }
    for (const std::string& sp : s.spools)
        for (const char* q : {"speed_", "torque_", "power_"}) c.push_back(q + sp);
    for (const char* q : {"air_flow", "fuel_air_ratio", "net_thrust", "gross_thrust", "ambient_pressure",
                          "ambient_temperature", "flight_speed", "inlet_total_pressure", "inlet_total_temperature"})
        c.push_back(q);
    for (int i = 0; i < gp_ncomp(e); ++i) {
        const std::string name = gp_comp_name(e, i);
        c.push_back(name + ".total_pressure");
        c.push_back(name + ".total_temperature");
        const int type = gp_comp_type(e, i);
        if (type != GP_COMPRESSOR && type != GP_TURBINE) continue;
        for (const char* q : {"line_parameter", "corrected_speed", "corrected_flow",
                              type == GP_TURBINE ? "expansion_ratio" : "pressure_ratio", "efficiency", "torque",
                              "in_map", "inlet_temperature"})
            c.push_back(name + "." + q);
    }
    return c;
}

// A steady state with the powers of the deck taken off the spools. find() computes the state with the torques of the
// solver and returns it, or null if there is none. The torque of a power is first that of the given speed or, on a free
// spool, of the speed of the state start (null: of the reference speed). On a free spool it is then corrected by the
// secant method until it is that of the power at the speed of the state found. A spool at rest has the torque of the
// reference speed. False: the correction does not converge
static bool with_powers(const EngineStudy& s, gas::SteadySolver& solver, const gas::SteadyState* start,
                        const std::function<const gas::SteadyState*()>& find) {
    std::vector<size_t> free;
    std::vector<double> file(s.spools.size());  // torques of the engine
    solver.offtake.assign(s.spools.size(), 0.0);
    for (size_t k = 0; k < s.offtake_power.size(); ++k) {
        if (s.offtake_power[k] == 0.0) continue;
        if (s.free_spool[k]) free.push_back(k);
        file[k] = gp_spool_offtake(s.engine.get(), int(k));
        const double w = !s.free_spool[k] ? s.omega[k] : start ? start->omega[k] : 0.0;
        if (w > 0.0) solver.offtake[k] = s.offtake_power[k] / w - file[k];
    }
    if (free.empty()) {
        find();
        return true;
    }
    std::vector<double> q0(s.spools.size()), g0(s.spools.size());  // torques and their errors one state before
    for (int it = 0; it < 40; ++it) {
        const gas::SteadyState* st = find();
        if (!st) return true;
        bool done = true;
        for (size_t k : free) {
            double& q = solver.offtake[k];
            const double torque = s.offtake_power[k] / st->omega[k], g = torque - file[k] - q;
            if (std::fabs(g) <= 1e-12 * std::fabs(torque)) continue;
            done = false;
            const double slope = it > 0 && q != q0[k] ? (g - g0[k]) / (q - q0[k]) : -1.0;
            q0[k] = q;
            g0[k] = g;
            q -= g / (slope != 0.0 ? slope : -1.0);
        }
        if (done) return true;
    }
    return false;
}

int engine_performance(const EngineStudy& s, Log& log,
                       const std::function<void(const std::vector<double>&, const std::string&)>& row) {
    gas::SteadySolver solver(s.engine, s.omega, s.free_spool);
    int bad = 0;
    MapUse maps(s.engine.get());
    for (const gas::Flight& f : s.flights) {
        if (s.limits.empty() && s.balanced < 0) {
            gas::SteadyState prev;
            bool have = false;
            for (double wf : s.fuel_flows) {
                const gas::SteadyState* start = have ? &prev : nullptr;
                gas::SteadyState st;
                if (!with_powers(s, solver, start, [&] {
                        st = solver.solve(f, wf, start);
                        return st.status == 0 ? &st : nullptr;
                    }))
                    st.status = 1;
                row(result_row(s, f, 1.0, st.status, st, st.status != 0), std::string());
                if (st.status == 0) {
                    maps.add(st.gas);
                    prev = st;
                    have = true;
                } else {
                    ++bad;
                }
            }
            continue;
        }
        // range of the fuel flow: the corrected range times delta sqrt(theta) of the free-stream total state
        double P0 = 0.0, T0 = 0.0;
        gp_isa(f.alt, f.dT, &P0, &T0);
        const double m2 = 1.0 + 0.2 * f.mach * f.mach;
        const double scale = P0 / 101325.0 * std::pow(m2, 3.5) * std::sqrt(T0 / 288.15 * m2);
        double lo = 0.0, hi = 0.0;
        auto range = [&] {
            lo = s.wf_lo * scale;
            hi = s.wf_hi * scale;
            if (!s.auto_range) return;
            gas::SteadyState a;
            lo = solver.first_state(f, lo, hi, s.scan, &a);
            // a balanced spool: the two neighboring states between which the net torque changes its sign
            const double top = hi;
            for (int j = 1; s.balanced >= 0 && a.status == 0 && j <= s.scan; ++j) {
                const double wf = lo + (top - lo) * double(j) / s.scan;
                const gas::SteadyState b = solver.from_below(f, a, wf);
                if (b.status != 0) break;
                hi = wf;
                if ((b.gas.Qnet[s.balanced] > 0.0) != (a.gas.Qnet[s.balanced] > 0.0)) {
                    lo = a.fuel_flow;
                    break;
                }
                a = b;
            }
        };
        if (s.balanced >= 0) {
            gas::SteadyState st;
            if (!with_powers(s, solver, nullptr, [&] {
                    range();
                    st = solver.balanced(f, s.balanced, lo, hi);
                    return st.status == 0 ? &st : nullptr;
                }))
                st.status = 1;
            row(result_row(s, f, 1.0, st.status, st, st.status == 1 || st.status == 2), std::string());
            log("   altitude %s m, Mach number %s: ", fmt_g(f.alt).c_str(), fmt_g(f.mach).c_str());
            if (st.status == 0)
                log("fuel flow %s kg/s at zero net torque of the spool %s\n", fmt_g(st.fuel_flow).c_str(),
                    s.spools[size_t(s.balanced)].c_str());
            else
                log("no fuel flow of the range gives zero net torque of the spool %s (status %d)\n",
                    s.spools[size_t(s.balanced)].c_str(), st.status);
            if (st.status == 0) maps.add(st.gas);
            else ++bad;
            continue;
        }
        gas::LimitedState ls;
        if (!with_powers(s, solver, nullptr, [&] {
                range();
                ls = solver.limited(f, s.limits, lo, hi, s.scan);
                return ls.status == 0 ? &ls.state : nullptr;
            }))
            ls.status = 1;
        const bool no_state = ls.status == 1 || ls.status == 2;
        const std::string name = ls.active >= 0 ? s.limit_names[ls.active] : "NONE";
        row(result_row(s, f, 1.0, ls.status, ls.state, no_state), name);
        log("   altitude %s m, Mach number %s: ", fmt_g(f.alt).c_str(), fmt_g(f.mach).c_str());
        if (ls.status == 0) log("fuel flow %s kg/s at the limit %s\n", fmt_g(ls.state.fuel_flow).c_str(), name.c_str());
        else log("no limit point (status %d)\n", ls.status);
        if (ls.status != 0) {
            ++bad;
            continue;
        }
        maps.add(ls.state.gas);
        gas::SteadyState prev = ls.state;
        for (double q : s.fractions) {
            gas::SteadyState st;
            if (!with_powers(s, solver, &prev, [&] {
                    st = solver.solve(f, q * ls.state.fuel_flow, &prev);
                    return st.status == 0 ? &st : nullptr;
                }))
                st.status = 1;
            row(result_row(s, f, q, st.status, st, st.status != 0), "NONE");
            if (st.status == 0) {
                maps.add(st.gas);
                prev = st;
            } else {
                ++bad;
            }
        }
    }
    for (const MapUse::Exit& x : maps.exits())
        log("   warning: %s is outside its map in %d of %d rows (%s), and the map is continued linearly there%s\n",
            x.component.c_str(), x.states, maps.states(), x.where.c_str(), x.hint.c_str());
    return bad;
}

}  // namespace deck
}  // namespace rd
