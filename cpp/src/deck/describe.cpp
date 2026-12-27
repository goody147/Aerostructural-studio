/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * describe.cpp - texts, names and picture of a model (describe.hpp).
 */
#include "deck/describe.hpp"

#include <algorithm>
#include <cmath>

#include "deck/internal.hpp"

namespace rd {
namespace deck {

namespace {

const double PI = 3.14159265358979323846;

std::string count(size_t n, const char* one, const char* many) {
    return n == 0 ? std::string() : (n == 1 ? std::string("1 ") + one : std::to_string(n) + " " + many) + ", ";
}

// outer and inner radius of the round section with the area A and the second moment of area I
void radii(double A, double I, double& outer, double& inner) {
    const double sum = A > 0.0 ? 4.0 * I / A : 0.0, diff = A / PI;  // ro^2 + ri^2 and ro^2 - ri^2
    outer = std::sqrt(std::max(0.5 * (sum + diff), 0.0));
    inner = std::sqrt(std::max(0.5 * (sum - diff), 0.0));
    if (inner < 1e-6 * outer) inner = 0.0;
}

Picture lateral_picture(const LatDeck& d) {
    Picture p;
    const lat::Model& m = d.model;
    double largest = 0.0;
    for (const lat::Shaft& s : m.shafts) {
        Picture::Body b{s.name, s.turns(), {}};
        for (const lat::Segment& g : s.segments) {
            Picture::Segment q{g.x0, g.x1, 0.0, 0.0};
            radii(g.A, g.I, q.outer, q.inner);
            largest = std::max(largest, q.outer);
            b.segments.push_back(q);
        }
        p.bodies.push_back(b);
    }
    // a round disk with the polar inertia Ip and the diametral inertia It: radius sqrt(2 Ip / m), and width from
    // It = m (3 r^2 + w^2) / 12
    auto disk = [&](const std::string& name, double x, double mass, double Ip, double It, bool turns) {
        if (!(mass > 0.0) || !(Ip > 0.0)) return;
        Picture::Disk q{name, x, std::sqrt(2.0 * Ip / mass), 0.0, turns};
        q.width = std::sqrt(std::max(12.0 * It / mass - 3.0 * q.radius * q.radius, 0.0));
        p.disks.push_back(q);
    };
    auto body = [&](const std::string& name) -> const lat::Shaft* {
        for (const lat::Shaft& s : m.shafts)
            if (s.name == name) return &s;
        return nullptr;
    };
    for (const lat::Disk& k : m.disks) {
        const lat::Shaft* s = body(k.at.body);
        disk(k.name, k.at.x, k.m, k.Ip, k.It, s && s->turns());
    }
    for (const lat::PointBody& b : m.points) disk(b.name, b.x, b.m, b.Ip, b.It, b.turns());
    // surface radius of a point: of the segment of its shaft there
    auto section = [&](const lat::Ref& r, double& outer, double& inner) {
        outer = inner = 0.0;
        if (const lat::Shaft* s = body(r.body))
            for (const lat::Segment& g : s->segments)
                if (r.x >= g.x0 && r.x <= g.x1) {
                    radii(g.A, g.I, outer, inner);
                    return;
                }
    };
    for (const lat::Link& l : m.links) {
        double ao, ai, bo = 0.0, bi = 0.0, x = l.a.x;
        section(l.a, ao, ai);
        if (!l.a.has_x) {
            for (const lat::PointBody& b : m.points)
                if (b.name == l.a.body) x = b.x;
            if (l.b.has_x) x = l.b.x;
        }
        const bool ground = l.b.ground();
        if (!ground) section(l.b, bo, bi);
        Picture::Link q{l.name, x + l.offset, ao, 1.3 * largest, ground};
        if (!ground) {
            if (bi >= ao) q.r1 = bi;                   // b around a
            else if (ai >= bo) q.r0 = ai, q.r1 = bo;   // a around b
            else q.r1 = bo;
        }
        p.links.push_back(q);
    }
    return p;
}

std::array<double, 3> at(const Eigen::Vector3d& x) { return {x[0], x[1], x[2]}; }

Picture space_picture(const BuiltModel& b) {
    Picture p;
    const Model& m = b.m;
    for (const BeamInfo& q : b.beams) {
        Picture::Line l{q.name, Picture::Line::BEAM, {}, q.outer, q.inner};
        for (int n : q.nodes) l.points.push_back(at(m.nodes[size_t(n)].x0));
        p.lines.push_back(l);
    }
    auto name = [&](ObjectKind k, size_t i) { return i < b.names[k].size() ? b.names[k][i] : std::string(); };
    for (size_t i = 0; i < m.springs.size(); ++i) {
        const Spring& s = m.springs[i];
        const Eigen::Vector3d xb = m.nodes[size_t(s.nb)].x0;
        p.lines.push_back({name(OBJ_SPRING, i), Picture::Line::SPRING, {at(xb - s.r0), at(xb)}, 0.0, 0.0});
    }
    for (size_t i = 0; i < m.bodies.size(); ++i) {
        const RigidBody& r = m.bodies[i];
        const Eigen::Vector3d x = m.nodes[size_t(r.node)].x0;
        p.lines.push_back({name(OBJ_BODY, i), Picture::Line::BODY, {at(x + r.c)}, 0.0, 0.0});
        if (r.c.norm() > 0.0) p.lines.back().points.push_back(at(x));
    }
    for (const Joint& j : m.joints) {
        const Eigen::Vector3d x = m.nodes[size_t(j.nb)].x0;
        if (j.na >= 0 && j.r0.norm() > 0.0)
            p.lines.push_back({std::string(), Picture::Line::ARM, {at(x - j.r0), at(x)}, 0.0, 0.0});
    }
    auto circle = [&](const std::string& what, Picture::Line::Kind kind, const Eigen::Vector3d& c,
                      const Eigen::Vector3d& axis, double radius) {
        const Eigen::Vector3d e = axis.unitOrthogonal(), f = axis.normalized().cross(e);
        Picture::Line l{what, kind, {}, 0.0, 0.0};
        for (int k = 0; k <= 48; ++k)
            l.points.push_back(at(c + radius * (std::cos(PI * k / 24) * e + std::sin(PI * k / 24) * f)));
        p.lines.push_back(l);
    };
    for (const Rotor& r : m.rotors)
        if (!r.wing)
            circle(r.name, Picture::Line::SURFACE,
                   r.hub >= 0 ? Eigen::Vector3d(m.nodes[size_t(r.hub)].x0 + r.c0) : r.c0, r.a0, r.R);
    for (size_t i = 0; i < m.gears.size(); ++i) {  // the pitch radii have the ratio of the base radii
        const GearPair& g = m.gears[i];
        const Eigen::Vector3d x1 = m.nodes[size_t(g.n1)].x0, x2 = m.nodes[size_t(g.n2)].x0;
        const Eigen::Vector3d d = (x2 - x1) - (x2 - x1).dot(g.axis1) * g.axis1;
        const double r1 = g.mesh.P.rb1, r2 = g.mesh.P.rb2, scale = d.norm() / (g.mesh.P.internal ? r2 - r1 : r1 + r2);
        circle(name(OBJ_GEAR, i), Picture::Line::GEAR, x1, g.axis1, scale * r1);
        circle(std::string(), Picture::Line::GEAR, x2, g.axis2, scale * r2);
    }
    // a model whose parts are all at one point has no picture
    double size = 0.0;
    for (const Picture::Line& l : p.lines)
        for (const auto& x : l.points)
            for (int k = 0; k < 3; ++k) size = std::max(size,
                std::fabs(x[size_t(k)] - p.lines[0].points[0][size_t(k)]));
    if (!(size > 0.0)) p.lines.clear();
    if (m.gravity.norm() > 0.0) p.up = at(-m.gravity.normalized());
    return p;
}

const char* type_name(LatAnalysis::Type t) {
    switch (t) {
        case LatAnalysis::CAMPBELL: return "CAMPBELL";
        case LatAnalysis::MODE_SHAPES: return "MODE_SHAPES";
        case LatAnalysis::UNBALANCE_RESPONSE: return "UNBALANCE_RESPONSE";
        case LatAnalysis::FREQUENCY_RESPONSE: return "FREQUENCY_RESPONSE";
        case LatAnalysis::CRITICAL_SPEEDS: return "CRITICAL_SPEEDS";
        case LatAnalysis::RUNUP: return "RUNUP";
        case LatAnalysis::NONLINEAR_RUNUP: return "NONLINEAR_RUNUP";
        case LatAnalysis::THERMAL_BOW: return "THERMAL_BOW";
        case LatAnalysis::THERMAL_STEADY: return "THERMAL_STEADY";
        case LatAnalysis::MULTIBODY_DECK: return "MULTIBODY_DECK";
        case LatAnalysis::THERMAL_STUDY: return "THERMAL_STUDY";
        case LatAnalysis::MODEL_DATA: return "MODEL_DATA";
    }
    return "";
}

std::string trimmed(std::string s) {  // without the last comma
    if (s.size() > 2) s.resize(s.size() - 2);
    return s;
}

}  // namespace

DeckInfo info_of(const std::vector<Block>& blocks, const std::vector<std::pair<std::string, double>>& params,
                 const std::vector<std::pair<std::string, double>>& points) {
    std::map<std::string, double> P(params.begin(), params.end());
    P.insert(points.begin(), points.end());
    return read_info(blocks, P);
}

const DeckInfo& DeckView::info_at(double value) const {
    for (const auto& s : study_info)
        if (std::fabs(s.first - value) <= 1e-9 * std::fabs(value)) return s.second;
    return info;
}

std::shared_ptr<const DeckView> describe(const std::vector<Block>& blocks, const BuiltModel& b) {
    auto v = std::make_shared<DeckView>();
    const Model& m = b.m;
    v->info = info_of(blocks, b.params, b.points);
    v->summary = trimmed(count(m.nodes.size(), "node", "nodes") + count(m.elems.size(), "beam element",
        "beam elements") +
                         count(m.bodies.size(), "rigid body", "rigid bodies") + count(m.springs.size(),
                             "spring", "springs") +
                         count(m.joints.size(), "joint", "joints") + count(m.gears.size(), "gear mesh", "gear meshes") +
                         count(m.rotary_loads.size(), "rotary load", "rotary loads") +
                         count(m.rotors.size(), "rotor or wing", "rotors and wings") +
                         count(m.engines.size(), "engine", "engines") +
                         count(m.governors.size(), "governor", "governors") + count(size_t(m.ndof),
                             "unknown", "unknowns"));
    v->params = b.params;
    v->points = b.points;
    for (const Analysis& a : b.analyses) v->analyses.push_back({a.name, a.type, ""});
    for (const Sensor& s : b.sensors) v->sensors.push_back({s.name, s.type, ""});
    v->notes = b.notes;
    v->study = b.study_param;
    v->picture = space_picture(b);
    return v;
}

std::shared_ptr<const DeckView> describe(const std::vector<Block>& blocks, const LatDeck& d, int nodes, int unknowns) {
    auto v = std::make_shared<DeckView>();
    const lat::Model& m = d.model;
    v->lateral = true;
    v->info = info_of(blocks, d.params, d.points);
    v->summary = trimmed(count(m.shafts.size(), "shaft", "shafts") + count(m.points.size(), "point body",
        "point bodies") +
                         count(m.disks.size(), "disk", "disks") + count(m.links.size(), "link", "links") +
                         count(m.unbalances.size(), "unbalance", "unbalances") + count(size_t(nodes), "node", "nodes") +
                         count(size_t(unknowns), "unknown", "unknowns"));
    v->params = d.params;
    v->points = d.points;
    for (const LatAnalysis& a : d.analyses) v->analyses.push_back({a.name, type_name(a.type), ""});
    for (const lat::Sensor& s : m.sensors)
        v->sensors.push_back({s.name, "SENSOR", s.quantity == lat::Sensor::DISPLACEMENT ? "m"
                                                : s.quantity == lat::Sensor::VELOCITY   ? "m/s"
                                                                                        : "m/s^2"});
    v->notes = d.notes;
    v->study = d.study_param;
    v->picture = lateral_picture(d);
    return v;
}

}  // namespace deck
}  // namespace rd
