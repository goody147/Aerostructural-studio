/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * thermal.cpp - thermal model and thermal-bow analysis from an input deck (thermal.hpp; keywords in doc/INPUT.md).
 */
#include "deck/thermal.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>

#include "deck/internal.hpp"
#include "deck/study.hpp"
#include "geom/delaunay.hpp"
#include "geom/features.hpp"
#include "geom/profile.hpp"
#include "thermal/bow.hpp"

namespace rd {
namespace deck {

using namespace detail;

namespace {

const double kNaN = std::numeric_limits<double>::quiet_NaN();
typedef thermal::Vec Vec;

Vec vec(const std::vector<double>& v) { return Eigen::Map<const Vec>(v.data(), Eigen::Index(v.size())); }

// x rounded to 12 decimal places, as the breakpoints of a profile
double round12(double x) {
    char buf[64];
    std::snprintf(buf, sizeof buf, "%.12f", x);
    return std::strtod(buf, nullptr);
}

// ------------------------------------------------------------------------------------------------- builder
struct ThermalBuilder {
    Params P;  // parameters of the deck and, with a layout of disks, the limits of its disks
    const lat::Model& lm;
    ThermalDeck& t;
    std::map<std::string, int> mats;
    std::set<std::string> node_names, link_names, source_names, film_names;
    const Profiles& profiles;
    const std::map<std::string, lat::ShaftGeometry>& geometry;

    ThermalBuilder(const Params& params, const lat::Model& model, const Profiles& prof,
                   const std::map<std::string, lat::ShaftGeometry>& geo, ThermalDeck& out)
        : P(params), lm(model), t(out), profiles(prof), geometry(geo) {}

    double positive(const Block& b) const {
        const double v = num(b, P);
        if (!(v > 0.0)) fail(b, "expected a positive value");
        return v;
    }
    double not_negative(const Block& b) const {
        const double v = num(b, P);
        if (!(v >= 0.0)) fail(b, "expected a value that is not negative");
        return v;
    }

    double emissivity(const Block& b) const {
        const double v = num(b, P);
        if (!(v > 0.0 && v <= 1.0)) fail(b, "expected a value in (0, 1]");
        return v;
    }

    // a number, or pairs of temperature and value
    thermal::Prop prop(const Block& b) const {
        const std::vector<double> v = nums(b, P, 1, 100000);
        if (v.size() == 1) return thermal::Prop(v[0]);
        if (v.size() % 2) fail(b, "expected one value, or pairs of temperature and value");
        std::vector<double> T, y;
        for (size_t i = 0; i < v.size(); i += 2) {
            T.push_back(v[i]);
            y.push_back(v[i + 1]);
            if (i > 0 && !(v[i] > v[i - 2])) fail(b, "the temperatures of the table must increase");
        }
        return thermal::Prop(T, y);
    }

    int material(const Block& b, const std::string& name) const {
        const auto it = mats.find(name);
        if (it == mats.end()) fail(b, "no thermal material named '" + name + "'");
        return it->second;
    }

    // class of thermal materials for a structural material, with a note for the log
    std::string class_of(const lat::Material& sm) {
        const std::string cls = thermal::material_class(sm.name, sm.E, sm.rho);
        t.notes.push_back("thermal material " + sm.name + ": values of the class " + cls +
                          ", chosen from the structural material");
        return cls;
    }

    void material_defs(const Block& blk) {
        for (const Named& n : named_items(blk, "THERMAL_MATERIAL_NAME")) {
            if (mats.count(n.name)) fail(*n.block, "thermal material defined twice");
            Props p(*n.block, n.props);
            thermal::Material m;
            m.name = n.name;
            if (const Block* b = p.get("CLASS")) {
                // the values of the class; the properties given beside it replace them
                std::string cls = option(*b, {"STEEL", "IN718", "TI64", "ALUMINUM", "AUTO"});
                if (cls == "AUTO") {
                    const lat::Material* sm = nullptr;
                    for (const lat::Material& q : lm.materials)
                        if (q.name == n.name) sm = &q;
                    if (!sm) fail(*b, "AUTO needs a structural material of the same name (@MATERIAL_DEFINITION)");
                    cls = class_of(*sm);
                }
                thermal::class_material(cls, m);
                if (const Block* c = p.get("CONDUCTIVITY")) m.k = prop(*c);
                if (const Block* c = p.get("DENSITY")) m.rho = positive(*c);
                if (const Block* c = p.get("SPECIFIC_HEAT")) m.cp = prop(*c);
            } else {
                m.k = prop(p.need("CONDUCTIVITY"));
                m.rho = positive(p.need("DENSITY"));
                m.cp = prop(p.need("SPECIFIC_HEAT"));
            }
            if (const Block* b = p.get("EXPANSION")) m.alpha = prop(*b);
            if (const Block* b = p.get("YOUNG_MODULUS")) m.E = prop(*b);
            if (const Block* b = p.get("EMISSIVITY")) m.eps = emissivity(*b);
            p.done();
            mats[n.name] = int(t.materials.size());
            t.material_names.push_back(n.name);
            t.materials.push_back(m);
        }
    }

    thermal::Where::Surface surface(const Block& b) const {
        const std::string s = option(b, {"OUTER", "BORE", "FACE", "END", "ALL"});
        return s == "OUTER"  ? thermal::Where::OUTER
               : s == "BORE" ? thermal::Where::BORE
               : s == "FACE" ? thermal::Where::FACE
               : s == "END"  ? thermal::Where::END
                             : thermal::Where::ALL;
    }

    // surface, span and radial limits of a film; the span is limited to the rotor
    thermal::Where where(Props& p) const {
        thermal::Where w;
        if (const Block* b = p.get("SURFACE")) w.surface = surface(*b);
        w.x0 = t.xa();
        w.x1 = t.xb();
        if (const Block* b = p.get("SPAN")) {
            const std::vector<double> v = nums(*b, P, 2, 2);
            w.x0 = std::max(v[0], t.xa());
            w.x1 = std::min(v[1], t.xb());
            if (!(w.x1 > w.x0)) fail(*b, "the span does not lie on the rotor");
        }
        if (const Block* b = p.get("RADII")) {
            const std::vector<double> v = nums(*b, P, 2, 2);
            w.r_min = v[0];
            w.r_max = v[1];
        }
        if (const Block* b = p.get("FACE")) {
            if (w.surface != thermal::Where::FACE) fail(*b, "@FACE belongs to the surface FACE");
            const auto& v = values(*b);
            if (v.size() != 1 && v.size() != 3) fail(*b, "expected {x} or {x, inner radius, outer radius}");
            const std::vector<double> x = nums(*b, P, 1, 3);
            w.x = x[0];
            if (x.size() == 3) {
                w.ra = x[1];
                w.rb = x[2];
            }
        } else if (w.surface == thermal::Where::FACE) {
            p.need("FACE");
        }
        return w;
    }

    // Sections and mesh of the thermal model from a profile: one section between two breakpoints, with the metal at
    // its middle; at level 2 the stepped mesh or a Delaunay mesh. Throws std::runtime_error.
    void sections_of_profile(const geom::ShaftSections& along, const std::string& kind, const std::string& label) {
        const geom::Profile& prof = along.outline();
        if (prof.empty() && t.level == 2)
            throw std::runtime_error("level 2 needs the outline of the body (@OUTER or @OUTLINE), and the profile is a "
                                     "table of sections");
        const std::vector<double>& bk = along.breakpoints();
        bool single = true;
        for (size_t i = 0; i + 1 < bk.size(); ++i) {
            if (!(bk[i + 1] - bk[i] > 1e-12)) continue;
            const double xm = 0.5 * (bk[i] + bk[i + 1]);
            const geom::Section g = along.at(xm);
            single = single && !prof.empty() && prof.intervals(xm).size() == 1;
            ThermalDeck::Section s;
            s.x0 = bk[i], s.x1 = bk[i + 1], s.ro = g.r_out, s.ri = g.r_in, s.A = g.A, s.I = g.I;
            if (!(s.A > 0.0) || !(s.I > 0.0))
                throw std::runtime_error("the profile has no metal at x = " + fmt_g(0.5 * (s.x0 + s.x1)));
            t.sections.push_back(s);
        }
        if (t.sections.empty()) throw std::runtime_error("the profile has no length");
        std::string mesh;
        if (t.level == 2) {
            const bool steps = prof.rectilinear() && single;
            if (kind == "STEPPED" && !steps)
                throw std::runtime_error("a stepped mesh needs a profile of lines along the axis and normal to it, "
                                         "with one interval of metal at every station");
            if (kind == "DELAUNAY" || !steps) {
                const geom::TriMesh m = geom::mesh_profile(prof, t.h);
                t.mesh_nodes.resize(Eigen::Index(m.nodes.size()), 2);
                for (size_t i = 0; i < m.nodes.size(); ++i)
                    t.mesh_nodes.row(Eigen::Index(i)) << m.nodes[i].x, m.nodes[i].r;
                t.mesh_tris.resize(Eigen::Index(m.tris.size()), 3);
                for (size_t i = 0; i < m.tris.size(); ++i)
                    t.mesh_tris.row(Eigen::Index(i)) << m.tris[i][0], m.tris[i][1], m.tris[i][2];
                mesh = "; Delaunay mesh of " + std::to_string(m.nodes.size()) + " nodes and " +
                       std::to_string(m.tris.size()) + " triangles";
            } else {
                mesh = "; stepped mesh";
            }
        }
        const size_t nc = prof.empty() ? 0 : prof.first_edges().size() - 1;
        if (nc > 0)
            mesh += "; the walls of " + std::to_string(nc) + (nc == 1 ? " closed cavity" : " closed cavities") +
                    " exchange no heat";
        t.notes.push_back(label + ": " + std::to_string(t.sections.size()) + " sections between its breakpoints" +
                          mesh);
    }

    // A disk of the lateral model is a lumped mass. The segments of the shaft do not have its metal, which only a
    // layout adds: the check of the deck names both kinds of disks. metal: name and dimensions of the disks of a layout
    void remark_on_disks(const std::vector<std::pair<std::string, std::string>>& metal) {
        std::string with, without;
        int n_with = 0, n_without = 0;
        for (const lat::Disk& q : lm.disks) {
            if (q.at.body != t.body || !(q.m > 0.0)) continue;
            const auto it = std::find_if(metal.begin(), metal.end(), [&q](const auto& p) { return p.first == q.name; });
            std::string& list = it == metal.end() ? without : with;
            ++(it == metal.end() ? n_without : n_with);
            list += (list.empty() ? "" : ", ") + q.name;
            if (it != metal.end() && metal.size() <= 3) list += " (" + it->second + ")";
        }
        if (n_with)
            t.disk_remark = std::string("the metal of the disk") + (n_with > 1 ? "s " : " ") + with +
                            " takes part in the heat transfer (@DISK_LAYOUT)";
        if (n_without)
            t.disk_remark += (n_with ? "; that of " : "the metal of ") + std::string("the disk") +
                             (n_without > 1 ? "s " : " ") + without + " does not take part in " +
                             (n_with ? "it" : "the heat transfer: the thermal model has the segments of the shaft only "
                                              "(@DISK_LAYOUT adds a disk whose dimensions are given)");
    }

    // Layout of the rotor with its disks. The lateral model has a disk as a lumped mass; the thermal model needs its
    // metal. Each item {disk, rim radius, thermal material, inner radius, core radius} makes the disk a full annular
    // disk from the inner radius (BORE or SHAFT: the bore or the outer radius of the shaft at the disk, or a value)
    // to the rim radius, centered at the disk, with the width that gives the mass of the disk at the density of the
    // material. The sections are those of the segments of the shaft with the disks added: a face of a disk within
    // 0.2 mm of a limit of a segment is moved onto it, radii within 0.2 mm of each other are joined at the smallest
    // of them, and neighbors with the same radii are one section. The disk is a material zone above its core radius
    // (INNER: the inner radius, or a value), which is also the core radius of its span for the bow. The limits and
    // the width of a disk are the parameters <disk>_X0, <disk>_X1 and <disk>_WIDTH of the expressions read after it.
    void disk_layout(const std::vector<const Block*>& items, const std::vector<lat::Segment>& segs,
                     const std::string& kind) {
        const double snap = 2.0e-4;
        const Block& first = *items[0];
        struct Cell {
            double x0, x1, ro, ri;
        };
        std::vector<Cell> cells;
        for (const lat::Segment& g : segs) {
            const double ro2 = 0.5 * (4.0 * g.I / g.A + g.A / thermal::PI);
            const Cell c{g.x0, g.x1, std::sqrt(std::max(ro2, 0.0)), std::sqrt(std::max(ro2 - g.A / thermal::PI, 0.0))};
            if (!(c.x1 > c.x0) || !(c.ro > c.ri))
                fail(first, "a segment of the shaft " + t.body + " gives no annulus: @SECTION is required here");
            if (!cells.empty() && std::fabs(c.x0 - cells.back().x1) > 1e-9)
                fail(first, "the segments of the shaft " + t.body + " do not join: @SECTION is required here");
            cells.push_back(c);
        }
        auto cell_at = [&cells](double x) -> const Cell* {
            for (const Cell& c : cells)
                if (c.x0 - 1e-12 <= x && x <= c.x1 + 1e-12) return &c;
            return nullptr;
        };
        struct Disk {
            std::string name;
            const Block* b;
            double x0, x1, r_rim, r_in, core;
            int material;
        };
        std::vector<Disk> disks;
        for (const Block* b : items) {
            const auto& v = values(*b);
            if (v.size() != 5)
                fail(*b, "expected {disk, rim radius, thermal material, inner radius, core radius}");
            const lat::Disk* ld = nullptr;
            for (const lat::Disk& q : lm.disks)
                if (q.name == v[0] && q.at.body == t.body) ld = &q;
            if (!ld) fail(*b, "no disk named '" + v[0] + "' on the shaft " + t.body);
            bool id = !std::isdigit(static_cast<unsigned char>(v[0][0]));
            for (char c : v[0]) id = id && (std::isalnum(static_cast<unsigned char>(c)) || c == '_');
            if (!id)
                fail(*b, "the name of a disk of the layout starts the names of parameters: letters, digits and _, no "
                         "digit at the start");
            Disk d;
            d.name = v[0];
            d.b = b;
            for (const Disk& q : disks)
                if (q.name == d.name) fail(*b, "disk given twice");
            d.r_rim = eval_number(v[1], P, b->where());
            d.material = material(*b, v[2]);
            const Cell* c = cell_at(ld->at.x);
            if (!c) fail(*b, "the disk does not lie on the shaft " + t.body);
            const std::string in = upper(v[3]);
            d.r_in = in == "BORE" ? c->ri : in == "SHAFT" ? c->ro : eval_number(v[3], P, b->where());
            if (!(d.r_in >= 0.0) || !(d.r_rim > d.r_in))
                fail(*b, "expected a rim radius above the inner radius, which is not negative");
            d.core = upper(v[4]) == "INNER" ? d.r_in : eval_number(v[4], P, b->where());
            if (!(d.core > 0.0) || !(d.core < d.r_rim))
                fail(*b, "expected a core radius above 0 and below the rim radius");
            if (!(ld->m > 0.0)) fail(*b, "the disk has no mass");
            const double width =
                ld->m / (t.materials[d.material].rho * thermal::PI * (d.r_rim * d.r_rim - d.r_in * d.r_in));
            d.x0 = ld->at.x - 0.5 * width, d.x1 = ld->at.x + 0.5 * width;
            disks.push_back(d);
        }
        // a face within the distance snap of a limit of a segment is moved onto it
        std::vector<double> limits;
        for (const Cell& c : cells) limits.push_back(c.x0);
        limits.push_back(cells.back().x1);
        for (Disk& d : disks)
            for (double* x : {&d.x0, &d.x1}) {
                size_t j = 0;
                for (size_t i = 1; i < limits.size(); ++i)
                    if (std::fabs(limits[i] - *x) < std::fabs(limits[j] - *x)) j = i;
                if (std::fabs(limits[j] - *x) < snap) *x = limits[j];
            }
        // intervals between the limits of the segments and the faces of the disks
        std::set<double> xset;
        for (double x : limits) xset.insert(round12(x));
        for (const Disk& d : disks) {
            if (!(d.x1 > d.x0)) fail(*d.b, "the disk has no width in the layout");
            xset.insert(round12(d.x0));
            xset.insert(round12(d.x1));
        }
        const std::vector<double> xs(xset.begin(), xset.end());
        struct Interval {
            double a, b, ro, ri;
        };
        std::vector<Interval> iv;
        for (size_t i = 0; i + 1 < xs.size(); ++i) {
            const double xm = 0.5 * (xs[i] + xs[i + 1]);
            const Cell* c = cell_at(xm);
            if (!c) fail(first, "a disk of the layout reaches beyond the end of the shaft " + t.body);
            double ro = c->ro;
            for (const Disk& d : disks)
                if (d.x0 - 1e-12 <= xm && xm <= d.x1 + 1e-12) ro = std::max(ro, d.r_rim);
            iv.push_back({xs[i], xs[i + 1], ro, c->ri});
        }
        // radii within the distance snap of each other are joined at the smallest of them
        std::set<double> rset;
        for (const Interval& v : iv) {
            rset.insert(v.ro);
            rset.insert(v.ri);
        }
        std::map<double, double> joined;
        double rep = 0.0;
        bool have = false;
        for (double r : rset) {
            if (!have || !(r - rep < snap)) rep = r;
            have = true;
            joined[r] = rep;
        }
        for (Interval& v : iv) v.ro = joined[v.ro], v.ri = joined[v.ri];
        // neighbors with the same radii are one interval
        std::vector<Interval> merged{iv[0]};
        for (size_t i = 1; i < iv.size(); ++i) {
            if (std::fabs(iv[i].ro - merged.back().ro) < 1e-9 && std::fabs(iv[i].ri - merged.back().ri) < 1e-9)
                merged.back().b = iv[i].b;
            else
                merged.push_back(iv[i]);
        }
        // outer line and bore line of the layout
        std::vector<geom::Item> outer, bore;
        auto add = [](std::vector<geom::Item>& line, double x, double r) {
            if (!line.empty() && std::fabs(x - line.back().p.x) <= 1e-13 && std::fabs(r - line.back().p.r) <= 1e-13)
                return;
            geom::Item it;
            it.p.x = x, it.p.r = r;
            line.push_back(it);
        };
        bool solid = true;
        for (const Interval& v : merged) {
            add(outer, v.a, v.ro);
            add(outer, v.b, v.ro);
            add(bore, v.a, v.ri);
            add(bore, v.b, v.ri);
            solid = solid && v.ri < 1e-12;
        }
        if (solid) bore.clear();
        try {
            sections_of_profile(geom::ShaftSections(geom::Profile::from_radii(outer, bore)), kind,
                                "layout of the shaft " + t.body + " with " + std::to_string(disks.size()) + " disks");
        } catch (const Error&) {
            throw;
        } catch (const std::exception& e) {
            fail(first, e.what());
        }
        std::vector<std::pair<std::string, std::string>> metal;
        for (const Disk& d : disks) {
            char size[120];
            std::snprintf(size, sizeof size, "radii %.4g and %.4g m, width %.4g m", d.r_in, d.r_rim, d.x1 - d.x0);
            metal.push_back({d.name, size});
            ThermalDeck::Zone z;
            z.x0 = d.x0, z.x1 = d.x1, z.r0 = d.core - 1e-9, z.r1 = 1e30;
            z.material = d.material;
            t.zones.push_back(z);
            core_radius(*d.b, d.x0, d.x1, d.core);
            const std::pair<const char*, double> names[] = {{"_X0", d.x0}, {"_X1", d.x1}, {"_WIDTH", d.x1 - d.x0}};
            for (const auto& kv : names) {
                if (P.count(d.name + kv.first))
                    fail(*d.b, "the parameter " + d.name + kv.first + " is defined already");
                P[d.name + kv.first] = kv.second;
            }
            t.notes.push_back("disk " + d.name + ": x = " + fmt_g(d.x0) + " to " + fmt_g(d.x1) + ", radius " +
                              fmt_g(d.r_in) + " to " + fmt_g(d.r_rim) + ", material " + t.material_names[d.material] +
                              " above the core radius " + fmt_g(d.core));
        }
        remark_on_disks(metal);
    }

    // The curvature between x0 and x1 is taken from the metal inside the radius rc: every section there must have some.
    // Returns the first section without it (-1: none).
    int without_metal(double x0, double x1, double rc) const {
        for (size_t k = 0; k < t.sections.size(); ++k) {
            const ThermalDeck::Section& s = t.sections[k];
            if (std::min(s.x1, x1) - std::max(s.x0, x0) > 1e-9 && !(rc > s.ri + 1e-9)) return int(k);
        }
        return -1;
    }

    std::string no_metal(int k, double rc) const {
        const ThermalDeck::Section& s = t.sections[k];
        return "the core radius " + fmt_g(rc) + " leaves no metal on x = " + fmt_g(s.x0) + " to " + fmt_g(s.x1) +
               ", where the bore radius is " + fmt_g(s.ri);
    }

    void core_radius(const Block& b, double x0, double x1, double rc) {
        const int k = without_metal(x0, x1, rc);
        if (k >= 0) fail(b, no_metal(k, rc));
        t.core.push_back({x0, x1, rc});
    }

    void model_def(const Block& blk) {
        if (t.present) fail(blk, "only one thermal model is allowed");
        if (blk.groups.size() != 1 || !blk.groups[0].has_blocks) fail(blk, "expected { properties }");
        Props p(blk, &blk.groups[0],
                {"SECTION", "MATERIAL_SPAN", "MATERIAL_ZONE", "CORE_RADIUS", "RUNNING_FILM", "DISK_LAYOUT"});
        t.present = true;
        t.where = blk.where() + ": @" + blk.key;
        const Block& bb = p.need("BODY");
        t.body = word(bb);
        bool found = false;
        for (const lat::Shaft& s : lm.shafts) found = found || s.name == t.body;
        if (!found) fail(bb, "no shaft named '" + t.body + "'");
        // segments of the shaft from one end to the other
        std::vector<lat::Segment> segs;
        for (const lat::Shaft& s : lm.shafts)
            if (s.name == t.body) segs = s.segments;
        std::stable_sort(segs.begin(), segs.end(),
                         [](const lat::Segment& a, const lat::Segment& b) { return a.x0 < b.x0; });
        // thermal material of every segment from its structural material: without any thermal material, or on request
        bool from_shaft = t.materials.empty();
        if (const Block* b = p.get("MATERIAL_FROM_SHAFT")) {
            if (!yes(*b) && from_shaft) fail(*b, "a thermal material is required (@THERMAL_MATERIAL_DEFINITION)");
            from_shaft = yes(*b);
        }
        if (from_shaft) {
            if (const Block* b = p.get("MATERIAL")) fail(*b, "the thermal materials are taken from the shaft");
            if (!p.all("MATERIAL_SPAN").empty())
                fail(*p.all("MATERIAL_SPAN")[0], "the thermal materials are taken from the shaft");
            for (const lat::Segment& g : segs) {
                const lat::Material& sm = lm.materials[g.material];
                // a thermal material of the deck with the name of the structural material replaces the class values
                if (!mats.count(sm.name)) {
                    thermal::Material m;
                    m.name = sm.name;
                    thermal::class_material(class_of(sm), m);
                    mats[sm.name] = int(t.materials.size());
                    t.material_names.push_back(sm.name);
                    t.materials.push_back(m);
                }
                ThermalDeck::Span s;
                s.x0 = g.x0, s.x1 = g.x1;
                s.material = mats[sm.name];
                t.spans.push_back(s);
            }
        }
        if (const Block* b = p.get("LEVEL")) {
            t.level = integer(*b, P);
            if (t.level != 1 && t.level != 2) fail(*b, "expected 1 or 2");
        }
        if (const Block* b = p.get("HARMONICS")) {
            t.nharm = integer(*b, P);
            if (t.nharm < 0 || t.nharm > 8 || (t.level == 1 && t.nharm > 1))
                fail(*b, t.level == 1 ? "level 1 has the harmonics 0 and 1 only" : "expected 0 to 8");
        }
        if (const Block* b = p.get("THETA")) {
            t.theta = num(*b, P);
            if (!(t.theta > 0.0 && t.theta <= 1.0)) fail(*b, "expected a value above 0 and up to 1");
        }
        if (const Block* b = p.get("TEMPERATURE_OFFSET")) t.T_offset = num(*b, P);
        if (const Block* b = p.get("PICARD_ITERATIONS")) {
            t.picard = integer(*b, P);
            if (t.picard < 1) fail(*b, "expected a positive number");
        }
        if (const Block* b = p.get("CELL_SIZE")) t.h = positive(*b);
        if (const Block* b = p.get("RADIAL_CELL_SIZE")) t.hr = positive(*b);
        for (const Block* b : p.all("SECTION")) {
            const std::vector<double> v = nums(*b, P, 4, 6);
            if (v.size() == 5) fail(*b, "expected {x0, x1, outer radius, bore radius} and optionally {area, I}");
            ThermalDeck::Section s;
            s.x0 = v[0], s.x1 = v[1], s.ro = v[2], s.ri = v[3];
            if (!(s.x1 > s.x0) || !(s.ro > s.ri) || !(s.ri >= 0.0))
                fail(*b, "expected x1 > x0 and an outer radius above the bore radius, which is not negative");
            s.A = v.size() == 6 ? v[4] : thermal::PI * (s.ro * s.ro - s.ri * s.ri);
            s.I = v.size() == 6 ? v[5] : thermal::PI / 4 * (std::pow(s.ro, 4) - std::pow(s.ri, 4));
            if (!(s.A > 0.0) || !(s.I > 0.0)) fail(*b, "the area and the second moment of area must be positive");
            if (!t.sections.empty() && std::fabs(s.x0 - t.sections.back().x1) > 1e-9)
                fail(*b, "the sections must join without a gap or an overlap, from one end of the rotor to the other");
            t.sections.push_back(s);
        }
        const Block *bp = p.get("PROFILE"), *bm = p.get("MESH");
        const std::vector<const Block*> layout = p.all("DISK_LAYOUT");
        if (bm && !bp && layout.empty()) fail(*bm, "@MESH chooses the mesh of a profile (@PROFILE or @DISK_LAYOUT)");
        std::string kind = "AUTO";
        if (bm) {
            kind = option(*bm, {"AUTO", "STEPPED", "DELAUNAY"});
            if (t.level != 2) fail(*bm, "a mesh needs level 2");
        }
        if (bp) {
            if (!t.sections.empty()) fail(*bp, "give either @PROFILE or @SECTION");
            if (!layout.empty())
                fail(*layout[0], "the disks of a layout are added to the shaft: @PROFILE is not given");
            const auto it = profiles.find(word(*bp));
            if (it == profiles.end()) fail(*bp, "no profile named '" + word(*bp) + "' (@PROFILE_DEFINITION)");
            try {
                sections_of_profile(it->second, kind, "profile " + word(*bp));
            } catch (const Error&) {
                throw;
            } catch (const std::exception& e) {
                fail(*bp, e.what());
            }
        }
        if (!layout.empty()) {
            if (!t.sections.empty())
                fail(*layout[0], "the disks of a layout are added to the shaft: @SECTION is not given");
            if (t.level != 2) fail(*layout[0], "a layout of disks needs level 2");
            disk_layout(layout, segs, kind);
        }
        const bool full_sections = layout.empty() && !t.sections.empty();  // with the metal of the disks
        if (t.sections.empty()) {
            // one section per segment of the shaft: the annulus with the area and the second moment of the segment
            for (const lat::Segment& g : segs) {
                ThermalDeck::Section s;
                s.x0 = g.x0, s.x1 = g.x1, s.A = g.A, s.I = g.I;
                const double ro2 = 0.5 * (4.0 * g.I / g.A + g.A / thermal::PI);
                s.ro = std::sqrt(std::max(ro2, 0.0));
                s.ri = std::sqrt(std::max(ro2 - g.A / thermal::PI, 0.0));
                if (!(s.x1 > s.x0) || !(s.ro > s.ri))
                    fail(blk, "a segment of the shaft " + t.body + " gives no annulus: @SECTION is required here");
                if (!t.sections.empty() && std::fabs(s.x0 - t.sections.back().x1) > 1e-9)
                    fail(blk, "the segments of the shaft " + t.body + " do not join: @SECTION is required here");
                t.sections.push_back(s);
            }
            t.notes.push_back("sections of the thermal model: the " + std::to_string(t.sections.size()) +
                              " segments of the shaft " + t.body);
            remark_on_disks({});
        }
        if (from_shaft) {
            // the spans of the segments are set above
        } else if (const Block* b = p.get("MATERIAL")) {
            t.material = material(*b, word(*b));
        } else if (t.materials.size() > 1 && p.all("MATERIAL_SPAN").empty()) {
            fail(blk, "@MATERIAL or @MATERIAL_SPAN is required with more than one thermal material");
        }
        for (const Block* b : p.all("MATERIAL_SPAN")) {
            const auto& v = values(*b);
            if (v.size() != 3) fail(*b, "expected {x0, x1, thermal material}");
            ThermalDeck::Span s;
            s.x0 = eval_number(v[0], P, b->where());
            s.x1 = eval_number(v[1], P, b->where());
            s.material = material(*b, v[2]);
            if (!(s.x1 > s.x0)) fail(*b, "expected x1 > x0");
            if (!t.spans.empty() && s.x0 < t.spans.back().x0) fail(*b, "the spans must be given with increasing x0");
            t.spans.push_back(s);
        }
        for (const Block* b : p.all("MATERIAL_ZONE")) {
            const auto& v = values(*b);
            if (v.size() != 5) fail(*b, "expected {x0, x1, r0, r1, thermal material}");
            if (t.level != 2) fail(*b, "a material zone needs level 2");
            ThermalDeck::Zone z;
            z.x0 = eval_number(v[0], P, b->where());
            z.x1 = eval_number(v[1], P, b->where());
            z.r0 = eval_number(v[2], P, b->where());
            z.r1 = eval_number(v[3], P, b->where());
            z.material = material(*b, v[4]);
            t.zones.push_back(z);
        }
        for (const Block* b : p.all("CORE_RADIUS")) {
            const std::vector<double> v = nums(*b, P, 3, 3);
            if (!(v[1] > v[0]) || !(v[2] > 0.0)) fail(*b, "expected {x0, x1, core radius} with x1 > x0");
            core_radius(*b, v[0], v[1], v[2]);
        }
        if (const Block* b = p.get("CORE_DETECTION")) {
            if (!t.core.empty())
                fail(*b, layout.empty() ? "give either @CORE_RADIUS or @CORE_DETECTION"
                                        : "the disks of the layout have their core radii: no @CORE_DETECTION");
            const std::vector<double> v = nums(*b, P, 2, 2);
            if (!(v[0] > 1.0) || !(v[1] > 0.0)) fail(*b, "expected {radius ratio above 1, largest length / diameter}");
            std::vector<double> xs, ro;
            for (const ThermalDeck::Section& s : t.sections) {
                xs.push_back(s.x0);
                ro.push_back(s.ro);
            }
            xs.push_back(t.sections.back().x1);
            for (const geom::Feature& f : geom::detect_features(xs, ro, v[0], v[1])) {
                const double x0 = xs[f.first], x1 = xs[f.last + 1];
                const std::string part = "x = " + fmt_g(x0) + " to " + fmt_g(x1) + " (outer radius " +
                                         fmt_g(f.r_peak) + ")";
                const int k = without_metal(x0, x1, f.r_core);
                if (k >= 0) {
                    t.notes.push_back("no core radius on " + part + ": " + no_metal(k, f.r_core));
                    continue;
                }
                t.core.push_back({x0, x1, f.r_core});
                t.notes.push_back("core radius " + fmt_g(f.r_core) + " on " + part);
            }
            if (t.core.empty()) t.notes.push_back("no short thick feature found: no core radius");
        } else if (t.core.empty() && full_sections && geometry.count(t.body)) {
            // the beam elements of the shaft have the section inside the core radii of its disks
            for (const lat::GeometryDisk& d : geometry.at(t.body).disks) {
                const int k = without_metal(d.x0, d.x1, d.r_core);
                if (k >= 0) fail(blk, "disk " + d.name + " of the shaft " + t.body + ": " + no_metal(k, d.r_core));
                t.core.push_back({d.x0, d.x1, d.r_core});
                t.notes.push_back("core radius " + fmt_g(d.r_core) + " on x = " + fmt_g(d.x0) + " to " + fmt_g(d.x1) +
                                  ": disk " + d.name + " of the shaft " + t.body);
            }
        }
        if (const Block* bi = p.get("INITIAL_TEMPERATURE")) {
            const Block& b = *bi;
            const std::vector<double> v = nums(b, P, 1, 100000);
            if (v.size() == 1) {
                t.init_x = {0.0};
                t.init_T = {v[0]};
            } else {
                if (v.size() % 2) fail(b, "expected one temperature, or pairs of x and temperature");
                for (size_t i = 0; i < v.size(); i += 2) {
                    if (i > 0 && !(v[i] > v[i - 2])) fail(b, "the positions of the table must increase");
                    t.init_x.push_back(v[i]);
                    t.init_T.push_back(v[i + 1]);
                }
            }
        }
        const Block *bn = p.get("MESH_NODES"), *bt = p.get("MESH_TRIANGLES");
        if (bn || bt) {
            if (bp) fail(bn ? *bn : *bt, "give either @PROFILE or a mesh of nodes and triangles");
            if (!layout.empty()) fail(bn ? *bn : *bt, "give either @DISK_LAYOUT or a mesh of nodes and triangles");
            if (!bn || !bt) fail(bn ? *bn : *bt, "@MESH_NODES and @MESH_TRIANGLES are given together");
            if (t.level != 2) fail(*bn, "a mesh needs level 2");
            const std::vector<double> xr = nums(*bn, P, 6, 100000000);
            if (xr.size() % 2) fail(*bn, "expected pairs of x and r");
            t.mesh_nodes.resize(xr.size() / 2, 2);
            for (size_t i = 0; i < xr.size() / 2; ++i) t.mesh_nodes.row(i) << xr[2 * i], xr[2 * i + 1];
            const std::vector<double> tr = nums(*bt, P, 3, 100000000);
            if (tr.size() % 3) fail(*bt, "expected three node numbers per triangle");
            t.mesh_tris.resize(tr.size() / 3, 3);
            for (size_t i = 0; i < tr.size(); ++i) {
                if (tr[i] != std::floor(tr[i]) || tr[i] < 1.0 || tr[i] > double(xr.size() / 2))
                    fail(*bt, "a node number lies outside 1 to the number of nodes");
                t.mesh_tris(i / 3, i % 3) = int(tr[i]) - 1;
            }
        }
        int k = 0;
        for (const Block* b : p.all("RUNNING_FILM")) {
            if (t.level != 2) fail(*b, "the field of the running machine needs level 2");
            const auto& v = values(*b);
            if (v.size() != 6 && v.size() != 8)
                fail(*b, "expected {name, surface, x0, x1, coefficient, temperature} and optionally {r_min, r_max}");
            ThermalDeck::RunningFilm f;
            f.name = "run" + std::to_string(k++) + "_" + v[0];
            const std::string s = upper(v[1]);
            if (s != "OUTER" && s != "BORE" && s != "END" && s != "ALL") fail(*b, "expected OUTER, BORE, END or ALL");
            f.on.surface = s == "OUTER"  ? thermal::Where::OUTER
                           : s == "BORE" ? thermal::Where::BORE
                           : s == "END"  ? thermal::Where::END
                                         : thermal::Where::ALL;
            f.on.x0 = eval_number(v[2], P, b->where());
            f.on.x1 = eval_number(v[3], P, b->where());
            f.h = eval_number(v[4], P, b->where());
            f.T = eval_number(v[5], P, b->where());
            if (v.size() == 8) {
                f.on.r_min = eval_number(v[6], P, b->where());
                f.on.r_max = eval_number(v[7], P, b->where());
            }
            t.running.push_back(f);
        }
        if (const Block* b = p.get("RUNNING_ITERATIONS")) {
            t.running_iterations = integer(*b, P);
            if (t.running_iterations < 1) fail(*b, "expected a positive number");
        }
        if (const Block* b = p.get("RUNNING_START_TEMPERATURE")) t.running_start = num(*b, P);
        if (const Block* b = p.get("AMBIENT_TEMPERATURE")) t.T_amb = num(*b, P);
        if (t.init_T.empty() && t.running.empty())
            fail(blk, "@INITIAL_TEMPERATURE is required here (or the films of the running machine)");
        p.done();
    }

    void need_model(const Block& b) const {
        if (!t.present) fail(b, "the thermal model is not defined (@THERMAL_MODEL_DEFINITION)");
    }

    void node_defs(const Block& blk) {
        need_model(blk);
        for (const Named& n : named_items(blk, "THERMAL_NODE_NAME")) {
            if (!node_names.insert(n.name).second) fail(*n.block, "thermal node defined twice");
            Props p(*n.block, n.props);
            thermal::Node nd;
            nd.name = n.name;
            if (const Block* b = p.get("CAPACITY")) nd.C = not_negative(*b);
            if (const Block* b = p.get("TEMPERATURE")) nd.T = num(*b, P);
            if (const Block* b = p.get("FIXED")) nd.fixed = yes(*b);
            nd.fixed_value = nd.T;
            if (const Block* b = p.get("HARMONIC")) {
                nd.harmonic = integer(*b, P);
                if (nd.harmonic < 0) fail(*b, "expected a number that is not negative");
            }
            p.done();
            t.nodes.push_back(nd);
        }
    }

    void link_defs(const Block& blk) {
        need_model(blk);
        for (const Named& n : named_items(blk, "THERMAL_LINK_NAME")) {
            if (!link_names.insert(n.name).second) fail(*n.block, "thermal link defined twice");
            Props p(*n.block, n.props);
            thermal::NodeLink l;
            l.name = n.name;
            const auto& v = values(p.need("NODES"));
            if (v.size() != 2) fail(p.need("NODES"), "expected two thermal nodes");
            l.a = v[0];
            l.b = v[1];
            if (const Block* b = p.get("CONDUCTANCE")) l.G = not_negative(*b);
            if (const Block* b = p.get("RADIATION_AREA")) l.rad = not_negative(*b);
            p.done();
            t.links.push_back(l);
        }
    }

    void source_defs(const Block& blk) {
        need_model(blk);
        for (const Named& n : named_items(blk, "THERMAL_SOURCE_NAME")) {
            if (!source_names.insert(n.name).second) fail(*n.block, "thermal source defined twice");
            Props p(*n.block, n.props);
            thermal::Source s;
            s.row = word(p.need("NODE"));
            const auto& v = values(p.need("DRIVER"));
            if (v.size() != 2) fail(p.need("DRIVER"), "expected two thermal nodes");
            s.col = v[0];
            s.ref = v[1];
            s.G = num(p.need("CONDUCTANCE"), P);
            p.done();
            t.sources.push_back(s);
        }
    }

    void shape(Props& p, thermal::films::Shape& s, bool local_ok) const {
        const Block *h1 = p.get("FIRST_HARMONIC"), *d = p.get("DISTRIBUTION");
        if (h1 && d) fail(*d, "give either @FIRST_HARMONIC or @DISTRIBUTION");
        if (h1) {
            s.direct = true;
            s.h1h0 = num(*h1, P);
        }
        if (d) {
            const std::string o = option(*d, {"UNIFORM", "PIECEWISE", "HALF_SINE", "LAMINAR_LAYER", "KG1980"});
            s.distribution = o == "UNIFORM"         ? thermal::cor::UNIFORM
                             : o == "PIECEWISE"     ? thermal::cor::PIECEWISE
                             : o == "HALF_SINE"     ? thermal::cor::HALF_SINE
                             : o == "LAMINAR_LAYER" ? thermal::cor::LAMINAR_LAYER
                                                    : thermal::cor::KG1980;
            if (s.distribution == thermal::cor::KG1980 && !local_ok)
                fail(*d, "KG1980 is the distribution of a cylinder in still air");
        }
        if (const Block* b = p.get("RATIO")) s.ratio = positive(*b);
    }

    template <class T>
    void annulus_common(Props& p, T& a) const {
        a.Di = positive(p.need("ROTOR_DIAMETER"));
        a.Do = positive(p.need("CASING_DIAMETER"));
        a.length = positive(p.need("LENGTH"));
        a.casing_C = not_negative(p.need("CASING_CAPACITY"));
        if (const Block* b = p.get("CASING_TEMPERATURE")) a.T_casing = num(*b, P);
        if (const Block* b = p.get("AMBIENT_TEMPERATURE")) a.T_amb = num(*b, P);
        if (const Block* b = p.get("AMBIENT_COEFFICIENT")) a.h_amb = not_negative(*b);
        if (const Block* b = p.get("CASING_OUTER_DIAMETER")) a.Do_ext = positive(*b);
        if (const Block* b = p.get("ROTOR_EMISSIVITY")) a.eps_i = not_negative(*b);
        if (const Block* b = p.get("CASING_EMISSIVITY")) a.eps_o = positive(*b);
        if (const Block* b = p.get("OUTER_PRANDTL_FACTOR")) a.outer_pr_factor = yes(*b);
        shape(p, a.shape, false);
        if (!(a.Do > a.Di)) fail(p.need("CASING_DIAMETER"), "the casing diameter must exceed the rotor diameter");
    }

    void film_defs(const Block& blk) {
        need_model(blk);
        for (const Named& n : named_items(blk, "FILM_NAME")) {
            if (!film_names.insert(n.name).second) fail(*n.block, "film defined twice");
            Props p(*n.block, n.props, {"SINK_HARMONIC_NODE", "DEPOSIT"});
            ThermalFilm f;
            f.name = n.name;
            f.where = n.block->where();
            const std::string type =
                p.get("FILM_TYPE") ? option(p.need("FILM_TYPE"), {"CONSTANT", "STILL_AIR", "ANNULUS", "ANNULUS_RING",
                                                                  "CAVITY_RADIATION", "LINING"})
                                   : "CONSTANT";
            f.on = where(p);
            if (type == "CONSTANT") {
                f.type = ThermalFilm::CONSTANT;
                thermal::Film& fl = f.film;
                fl.name = n.name;
                fl.where = f.on;
                if (const Block* b = p.get("COEFFICIENT")) fl.h = vec(nums(*b, P, 1, 64));
                const Block *st = p.get("SINK_TEMPERATURE"), *sn = p.get("SINK_NODE");
                if (st && sn) fail(*sn, "give either @SINK_TEMPERATURE or @SINK_NODE");
                if (st) fl.sink = vec(nums(*st, P, 1, 64));
                if (sn) fl.sink_node = word(*sn);
                if (const Block* b = p.get("SINK_HARMONICS")) {
                    if (!sn) fail(*b, "@SINK_HARMONICS belongs to @SINK_NODE");
                    fl.sink_harm = vec(nums(*b, P, 1, 64));
                }
                if (const Block* b = p.get("RADIATION_FACTOR")) fl.rad_F = not_negative(*b);
                for (const Block* b : p.all("SINK_HARMONIC_NODE")) {
                    const auto& v = values(*b);
                    if (v.size() != 2) fail(*b, "expected {harmonic, thermal node}");
                    const double hn = eval_number(v[0], P, b->where());
                    if (hn != std::floor(hn) || hn < 1.0 || hn > 64.0) fail(*b, "expected a harmonic of 1 or more");
                    if (!sn) fail(*b, "@SINK_HARMONIC_NODE belongs to @SINK_NODE");
                    fl.sink_nodes[int(hn)] = v[1];
                }
                for (const Block* b : p.all("DEPOSIT")) {
                    const std::vector<double> v = nums(*b, P, 2, 2);
                    if (v[0] != std::floor(v[0]) || v[0] < 1.0 || v[0] > 64.0)
                        fail(*b, "expected a harmonic of 1 or more");
                    fl.sink_dist[int(v[0])] = v[1];
                }
                if (const Block* b = p.get("SELF_COEFFICIENT")) fl.h_self = vec(nums(*b, P, 1, 64));
            } else if (type == "STILL_AIR") {
                f.type = ThermalFilm::STILL_AIR;
                thermal::films::StillAir& a = f.still;
                a.D = positive(p.need("DIAMETER"));
                if (const Block* b = p.get("AMBIENT_TEMPERATURE")) a.T_amb = num(*b, P);
                if (const Block* b = p.get("SCALE")) a.scale = positive(*b);
                if (const Block* b = p.get("CORRELATION")) {
                    const std::string c = option(*b, {"CHURCHILL_CHU", "KUEHN_GOLDSTEIN", "MORGAN"});
                    a.correlation = c == "CHURCHILL_CHU"     ? thermal::cor::CHURCHILL_CHU
                                    : c == "KUEHN_GOLDSTEIN" ? thermal::cor::KUEHN_GOLDSTEIN
                                                             : thermal::cor::MORGAN;
                }
                shape(p, a.shape, true);
                if (const Block* b = p.get("EMISSIVITY")) a.eps = not_negative(*b);
            } else if (type == "ANNULUS") {
                f.type = ThermalFilm::ANNULUS;
                annulus_common(p, f.annulus);
                if (const Block* b = p.get("STRATIFICATION")) f.annulus.strat = num(*b, P);
                if (const Block* b = p.get("GAS_CAPACITY")) f.annulus.gas_C = not_negative(*b);
            } else if (type == "ANNULUS_RING") {
                f.type = ThermalFilm::ANNULUS_RING;
                thermal::films::AnnulusRing& a = f.ring;
                annulus_common(p, a);
                if (const Block* b = p.get("CASING_CONDUCTANCE")) a.casing_kt = not_negative(*b);
                if (const Block* b = p.get("DEPOSIT_HARMONIC")) a.outer_o1 = num(*b, P);
                if (const Block* b = p.get("DRAFT")) {
                    a.draft = num(*b, P);
                    if (!(a.draft >= 0.0 && a.draft <= 1.0)) fail(*b, "expected a value from 0 to 1");
                }
                if (const Block* b = p.get("DRAFT_GAIN")) {
                    if (upper(word(*b)) == "CYLINDER")
                        a.draft_gain = kNaN;
                    else
                        a.draft_gain = positive(*b);
                }
                if (const Block* b = p.get("DRAFT_WEIGHT")) {
                    const std::string o = option(*b, {"FAHY2023", "COS", "FAHY2020"});
                    a.draft_weight = o == "FAHY2023" ? thermal::cor::DRAFT_FAHY2023
                                     : o == "COS"    ? thermal::cor::DRAFT_COS
                                                     : thermal::cor::DRAFT_FAHY2020;
                }
                if (const Block* b = p.get("SCALE")) a.scale = positive(*b);
                if (const Block* b = p.get("AMBIENT_FIRST_HARMONIC")) a.ext_h1h0 = num(*b, P);
                if (const Block* b = p.get("END_FACES")) {
                    const std::vector<double> v = nums(*b, P, 2, 6);
                    a.end_faces.on = true;
                    a.end_faces.eps = v[0];
                    a.end_faces.U = v[1];
                    if (v.size() > 2) a.end_faces.length = v[2];
                    if (v.size() > 3) a.end_faces.C = v[3];
                    if (v.size() == 6) {
                        a.end_faces.F_io = v[4];
                        a.end_faces.F_oo = v[5];
                    } else {
                        a.end_faces.view_factors(a.Di, a.Do, a.length);
                    }
                    if (v.size() == 5 || !(v[0] > 0.0 && v[0] <= 1.0) || !(v[1] >= 0.0) ||
                        !(a.end_faces.length >= 0.0) || !(a.end_faces.C >= 0.0) ||
                        !(a.end_faces.F_io > 0.0 && a.end_faces.F_io <= 1.0) ||
                        !(a.end_faces.F_oo >= 0.0 && a.end_faces.F_oo < 1.0))
                        fail(*b, "expected {emissivity, loss coefficient} and optionally {length of the enclosure, "
                                 "capacity} and {view factor rotor to casing, view factor casing to casing}");
                    if (!(a.eps_i > 0.0)) fail(*b, "end faces need a rotor emissivity above zero");
                }
            } else if (type == "CAVITY_RADIATION") {
                f.type = ThermalFilm::CAVITY_RADIATION;
                f.cavity_eps = num(p.need("EMISSIVITY"), P);
                if (!(f.cavity_eps > 0.0 && f.cavity_eps <= 1.0))
                    fail(p.need("EMISSIVITY"), "expected a value in (0, 1]");
            } else {
                f.type = ThermalFilm::LINING;
                thermal::films::Lining& l = f.lining;
                l.k = positive(p.need("CONDUCTIVITY"));
                l.thickness = positive(p.need("THICKNESS"));
                l.rho_c = not_negative(p.need("HEAT_CAPACITY"));
                if (const Block* b = p.get("CELLS")) {
                    l.n_cells = integer(*b, P);
                    if (l.n_cells < 1) fail(*b, "expected a positive number");
                }
                const Block *bi = p.get("INTERIOR_TEMPERATURE"), *ba = p.get("ADIABATIC");
                if (ba) l.adiabatic = yes(*ba);
                if (bi) {
                    if (l.adiabatic) fail(*bi, "an adiabatic far face has no interior temperature");
                    const std::vector<double> v = nums(*bi, P, 1, 2);
                    l.Ti0 = v[0];
                    l.Ti1 = v.size() == 2 ? v[1] : 0.0;
                }
                if (const Block* b = p.get("WALL_TEMPERATURE")) l.T_wall = num(*b, P);
                if (l.adiabatic && std::isnan(l.T_wall)) fail(*ba, "an adiabatic far face needs @WALL_TEMPERATURE");
                if (const Block* b = p.get("AREA")) l.area = positive(*b);
            }
            p.done();
            t.films.push_back(f);
        }
    }

    // span of a region: the whole rotor, or the given span limited to the rotor; radial limits
    void span(Props& p, thermal::Where& w) const {
        w.x0 = t.xa();
        w.x1 = t.xb();
        if (const Block* b = p.get("SPAN")) {
            const std::vector<double> v = nums(*b, P, 2, 2);
            w.x0 = std::max(v[0], t.xa());
            w.x1 = std::min(v[1], t.xb());
            if (!(w.x1 > w.x0)) fail(*b, "the span does not lie on the rotor");
        }
        if (const Block* b = p.get("RADII")) {
            const std::vector<double> v = nums(*b, P, 2, 2);
            w.r_min = v[0];
            w.r_max = v[1];
        }
    }

    void region_defs(const Block& blk) {
        need_model(blk);
        for (const Named& n : named_items(blk, "REGION_NAME")) {
            Props p(*n.block, n.props, {"RANGE"});
            const std::string sit =
                option(p.need("SITUATION"), {"STILL_AIR", "SEALED_ANNULUS", "OPEN_GAS_PATH", "CAVITY"});
            if (sit == "CAVITY") {
                if (!film_names.insert(n.name + "_cav").second)
                    fail(*n.block, "the film '" + n.name + "_cav' of this cavity is defined already");
                ThermalCavity c;
                c.name = n.name;
                c.where = n.block->where();
                c.on.surface = thermal::Where::BORE;
                if (const Block* b = p.get("SURFACE")) {
                    const std::string s = option(*b, {"BORE", "OUTER", "ALL"});
                    c.on.surface = s == "BORE"    ? thermal::Where::BORE
                                   : s == "OUTER" ? thermal::Where::OUTER
                                                  : thermal::Where::ALL;
                }
                span(p, c.on);
                if (const Block* b = p.get("EMISSIVITY")) c.eps = emissivity(*b);
                p.done();
                t.cavities.push_back(c);
                continue;
            }
            if (!film_names.insert(n.name).second) fail(*n.block, "a film or a region of this name is defined already");
            ThermalRegion r;
            r.name = n.name;
            r.where = n.block->where();
            r.situation = sit == "STILL_AIR"        ? ThermalRegion::STILL_AIR
                          : sit == "SEALED_ANNULUS" ? ThermalRegion::SEALED_ANNULUS
                                                    : ThermalRegion::OPEN_GAS_PATH;
            const bool still = r.situation == ThermalRegion::STILL_AIR;
            r.on.surface = thermal::Where::OUTER;
            span(p, r.on);
            // diameter of the correlations: given, or the largest outer diameter on the span
            if (const Block* b = p.get("ROTOR_DIAMETER")) {
                r.Di = positive(*b);
            } else {
                double ro = 0.0;
                for (const ThermalDeck::Section& s : t.sections)
                    if (std::min(s.x1, r.on.x1) - std::max(s.x0, r.on.x0) > 1e-12) ro = std::max(ro, s.ro);
                r.Di = 2.0 * ro;
            }
            r.eps_rotor = t.materials[t.material_at(0.5 * (r.on.x0 + r.on.x1))].eps;
            if (const Block* b = p.get("ROTOR_EMISSIVITY")) r.eps_rotor = emissivity(*b);
            if (const Block* b = p.get("FIRST_HARMONIC")) r.h1h0 = num(*b, P);
            if (const Block* b = p.get("SCALE")) r.scale = positive(*b);
            if (still) {
                if (const Block* b = p.get("CORRELATION")) {
                    const std::string c = option(*b, {"CHURCHILL_CHU", "KUEHN_GOLDSTEIN", "MORGAN"});
                    r.correlation = c == "CHURCHILL_CHU"     ? thermal::cor::CHURCHILL_CHU
                                    : c == "KUEHN_GOLDSTEIN" ? thermal::cor::KUEHN_GOLDSTEIN
                                                             : thermal::cor::MORGAN;
                }
            } else {
                const Block& bd = p.need("CASING_DIAMETER");
                r.Do = positive(bd);
                if (!(r.Do > r.Di))
                    fail(bd, "the casing diameter must exceed the rotor diameter of the region, " + fmt_g(r.Di));
                if (const Block* b = p.get("FLOW_FORM")) {
                    const std::string f = option(*b, {"BOTH", "CELLULAR", "STAGNANT_CAP"});
                    r.flow = f == "BOTH"       ? ThermalRegion::BOTH
                             : f == "CELLULAR" ? ThermalRegion::CELLULAR
                                               : ThermalRegion::STAGNANT_CAP;
                }
                if (const Block* b = p.get("NETWORK")) r.ring = option(*b, {"RING", "GAS_NODE"}) == "RING";
                if (const Block* b = p.get("DEPOSIT_HARMONIC")) r.o1 = num(*b, P);
                if (const Block* b = p.get("CASING_EMISSIVITY")) r.eps_casing = emissivity(*b);
                if (const Block* b = p.get("CASING_WALL")) r.wall = positive(*b);
                if (const Block* b = p.get("CASING_CONDUCTIVITY")) r.casing_k = not_negative(*b);
                if (const Block* b = p.get("CASING_HEAT_CAPACITY")) r.casing_rho_c = not_negative(*b);
                if (const Block* b = p.get("CASING_CAPACITY_FACTOR")) r.capacity_factor = not_negative(*b);
                if (const Block* b = p.get("CASING_CAPACITY")) r.casing_C = not_negative(*b);
                const Block *bt = p.get("CASING_TEMPERATURE"), *br = p.get("CASING_RATIO");
                if (bt && br) fail(*br, "give either @CASING_TEMPERATURE or @CASING_RATIO");
                if (bt) r.T_casing = num(*bt, P);
                if (br) {
                    r.casing_ratio = num(*br, P);
                    if (!(r.casing_ratio >= 0.0 && r.casing_ratio <= 1.0)) fail(*br, "expected a value from 0 to 1");
                }
                if (const Block* b = p.get("AMBIENT_COEFFICIENT")) r.h_amb = not_negative(*b);
                if (const Block* b = p.get("CASING_STILL_AIR")) r.casing_still_air = yes(*b);
                if (const Block* b = p.get("AMBIENT_FIRST_HARMONIC")) r.ext_h1h0 = num(*b, P);
                r.draft = r.situation == ThermalRegion::OPEN_GAS_PATH ? 0.93 : 0.0;
                if (const Block* b = p.get("DRAFT")) {
                    if (r.situation != ThermalRegion::OPEN_GAS_PATH) fail(*b, "a draft needs an open gas path");
                    r.draft = num(*b, P);
                    if (!(r.draft >= 0.0 && r.draft <= 1.0)) fail(*b, "expected a value from 0 to 1");
                }
                if (const Block* b = p.get("DRAFT_GAIN")) {
                    if (r.situation != ThermalRegion::OPEN_GAS_PATH) fail(*b, "a draft needs an open gas path");
                    r.draft_gain = positive(*b);
                }
                if (const Block* b = p.get("RATIO")) r.ratio = positive(*b);
                if (const Block* b = p.get("END_FACES")) {
                    if (r.situation != ThermalRegion::SEALED_ANNULUS || !r.ring)
                        fail(*b, "end faces need a sealed annulus with a casing ring");
                    const std::vector<double> v = nums(*b, P, 2, 4);
                    r.end_faces.on = true;
                    r.end_faces.eps = v[0];
                    r.end_faces.U = v[1];
                    if (v.size() > 2) r.end_faces.length = v[2];
                    if (v.size() > 3) r.end_faces.C = v[3];
                    if (!(v[0] > 0.0 && v[0] <= 1.0) || !(v[1] >= 0.0) || !(r.end_faces.length >= 0.0) ||
                        !(r.end_faces.C >= 0.0))
                        fail(*b, "expected {emissivity, loss coefficient} and optionally {length of the enclosure, "
                                 "capacity}");
                }
            }
            for (const Block* b : p.all("RANGE")) {
                const auto& v = values(*b);
                if (v.size() != 3) fail(*b, "expected {input, low end, high end}");
                const int k = study_input(upper(v[0]));
                if (k < 0 || k == IN_CAVITY_EMISSIVITY) fail(*b, "'" + v[0] + "' is not an input of a region");
                if (r.ends.count(k)) fail(*b, "the range of " + upper(v[0]) + " is given twice");
                r.ends[k] = {eval_number(v[1], P, b->where()), eval_number(v[2], P, b->where())};
            }
            p.done();
            t.regions.push_back(r);
        }
    }
};

// major semi-axis of the orbit of the complex amplitudes Y and Z
double major(const std::complex<double>& Y, const std::complex<double>& Z) {
    const std::complex<double> i(0.0, 1.0);
    return std::abs(0.5 * (Y + i * Z)) + std::abs(0.5 * (Y - i * Z));
}

}  // namespace

// ------------------------------------------------------------------------------------------------- deck data
double ThermalDeck::r_cut(double x) const {
    for (const Core& c : core)
        if (c.x0 - 1e-12 <= x && x <= c.x1 + 1e-12) return c.rc;
    return kNaN;
}

int ThermalDeck::material_at(double x) const {
    if (spans.empty()) return material;
    for (const Span& s : spans)
        if (s.x0 - 1e-12 <= x && x <= s.x1 + 1e-12) return s.material;
    return x < spans.front().x0 ? spans.front().material : spans.back().material;
}

int ThermalDeck::material_at(double x, double r) const {
    for (const Zone& z : zones)
        if (z.x0 - 1e-12 <= x && x <= z.x1 + 1e-12 && z.r0 - 1e-12 <= r && r <= z.r1 + 1e-12) return z.material;
    return material_at(x);
}

double ThermalDeck::r_out_at(double x) const {
    for (const Section& s : sections)
        if (s.x0 - 1e-12 <= x && x <= s.x1 + 1e-12) return s.ro;
    return x < xa() ? sections.front().ro : sections.back().ro;
}

double ThermalDeck::initial(double x) const { return thermal::interp(x, init_x, init_T); }

// ------------------------------------------------------------------------------------------------- model
static std::string located(const ThermalDeck& t, const std::string& msg) {
    return t.where.empty() ? msg : t.where + ": " + msg;
}

ThermalModel make_thermal(const ThermalDeck& t, const thermal::Vec* start) {
    ThermalModel out;
    if (!t.present) throw Error("the deck defines no thermal model");
    try {
        if (t.level == 1) {
            std::vector<thermal::Station> st;
            for (const ThermalDeck::Section& c : t.sections) {
                const int n = std::max(1, int(std::ceil((c.x1 - c.x0) / t.h - 1e-9)));
                for (int j = 0; j < n; ++j) {
                    thermal::Station s;
                    s.x0 = c.x0 + (c.x1 - c.x0) * j / n;
                    s.x1 = c.x0 + (c.x1 - c.x0) * (j + 1) / n;
                    s.A = c.A;
                    s.I = c.I;
                    s.R = c.ro;
                    s.Ri = c.ri;
                    s.material = t.material_at(0.5 * (s.x0 + s.x1));
                    st.push_back(s);
                }
            }
            out.l1 = new thermal::Level1(st, t.materials, t.nharm, t.theta, t.T_offset);
            out.model.reset(out.l1);
        } else {
            thermal::Mesh mesh;
            if (t.mesh_nodes.rows() > 0) {
                mesh = thermal::Mesh(t.mesh_nodes, t.mesh_tris);
            } else {
                std::vector<double> xs = {t.sections[0].x0}, ro, ri;
                for (size_t k = 0; k < t.sections.size(); ++k) {
                    if (k > 0 && std::fabs(t.sections[k].x0 - t.sections[k - 1].x1) > 1e-9)
                        throw std::runtime_error("the stepped mesh needs sections without a gap");
                    xs.push_back(t.sections[k].x1);
                    ro.push_back(t.sections[k].ro);
                    ri.push_back(t.sections[k].ri);
                }
                mesh = thermal::Mesh::stepped(xs, ro, ri, t.h, std::isnan(t.hr) ? t.h : t.hr);
            }
            if (t.materials.size() > 1)
                for (int e = 0; e < mesh.tris.rows(); ++e) {
                    double xc = 0.0, rc = 0.0;
                    for (int j = 0; j < 3; ++j) {
                        xc += mesh.nodes(mesh.tris(e, j), 0);
                        rc += mesh.nodes(mesh.tris(e, j), 1);
                    }
                    xc /= 3.0, rc /= 3.0;
                    mesh.region(e) = t.zones.empty() ? t.material_at(xc) : t.material_at(xc, rc);
                }
            out.l2 = new thermal::Level2(mesh, t.materials, t.nharm, t.theta, t.T_offset);
            out.model.reset(out.l2);
        }
    } catch (const Error&) {
        throw;
    } catch (const std::exception& e) {
        throw Error(located(t, e.what()));
    }
    thermal::HarmonicModel& m = *out.model;
    for (const thermal::Node& nd : t.nodes) {
        if (nd.fixed)
            m.add_fixed_node(nd.name, nd.fixed_value, nd.harmonic);
        else
            m.add_node(nd.name, nd.C, nd.T, nd.harmonic);
    }
    for (const thermal::NodeLink& l : t.links) m.add_link(l.a, l.b, l.G, l.rad).name = l.name;
    for (const thermal::Source& s : t.sources) m.add_source(s.row, s.col, s.ref, s.G);
    for (const ThermalFilm& f : t.films) {
        try {
            if (f.type == ThermalFilm::CONSTANT)
                m.add_film(f.film);
            else if (f.type == ThermalFilm::STILL_AIR)
                out.names[f.name] = thermal::films::add_still_air(m, f.name, f.on, f.still);
            else if (f.type == ThermalFilm::ANNULUS)
                out.names[f.name] = thermal::films::add_annulus(m, f.name, f.on, f.annulus);
            else if (f.type == ThermalFilm::ANNULUS_RING)
                out.names[f.name] = thermal::films::add_annulus_ring(m, f.name, f.on, f.ring);
            else if (f.type == ThermalFilm::CAVITY_RADIATION)
                thermal::films::add_cavity_radiation(m, f.name, f.on, f.cavity_eps);
            else
                out.names[f.name] = thermal::films::add_lining(m, f.name, f.on, f.lining);
        } catch (const std::exception& e) {
            throw Error(f.where + ": film '" + f.name + "': " + e.what());
        }
    }
    m.picard = t.picard;
    try {
        Vec T0(m.nrot);
        if (start) {
            if (start->size() != m.nrot) throw std::runtime_error("the start field has not one value per rotor point");
            T0 = *start;
        } else if (!t.running.empty()) {
            // steady field of the running machine, with no first harmonic
            thermal::Level2 run(out.l2->mesh, t.materials, 1, 1.0, t.T_offset);
            for (const ThermalDeck::RunningFilm& f : t.running)
                run.add_film(f.name, f.on, Vec::Constant(1, f.h), Vec::Constant(1, f.T));
            run.picard = 1;
            run.initialize(t.running_start);
            run.solve_steady(t.running_iterations);
            T0 = run.u.head(run.nrot);
        } else {
            for (int i = 0; i < m.nrot; ++i)
                T0(i) = t.initial(out.l1 ? out.l1->x(i) : out.l2->mesh.nodes(i, 0));
        }
        m.initialize(T0);
        out.start = T0;
        m.state(m.u, 0.0);  // builds the surface of every film
    } catch (const Error&) {
        throw;
    } catch (const std::exception& e) {
        throw Error(located(t, e.what()));
    }
    return out;
}

// ------------------------------------------------------------------------------------------------- analysis
ThermalRun run_thermal(const lat::System& s, const ThermalDeck& t, const ThermalOptions& o,
                       const std::vector<double>& speeds, const std::vector<int>& unbalances,
                       const std::function<void(double)>& progress, const thermal::Vec* start) {
    ThermalRun r;
    const int ib = s.body(t.body);
    r.xs = s.body_x[ib];
    const std::vector<int>& nodes = s.body_nodes[ib];
    const int ne = int(r.xs.size()) - 1, nn = int(r.xs.size());
    const lat::StaticSolver solver(s, 0.0);
    const std::vector<double> mass = lat::lumped_masses(s, ib);
    ThermalModel tm = make_thermal(t, start);
    thermal::HarmonicModel& m = *tm.model;
    r.nrot = m.nrot;
    r.nharm = m.nharm;
    r.field_xr.resize(m.nrot, 2);
    for (int i = 0; i < m.nrot; ++i) {
        if (tm.l1)
            r.field_xr.row(i) << tm.l1->x(i), tm.l1->R(i);
        else
            r.field_xr.row(i) = tm.l2->mesh.nodes.row(i);
    }
    for (const thermal::Node& nd : m.nodes) r.node_names.push_back(nd.name);
    const std::function<double(double)> r_cut = [&t](double x) { return t.r_cut(x); };
    const std::function<int(double)> mat_at = [&t](double x) { return t.material_at(x); };
    std::vector<Eigen::VectorXd> kap, dT, W, nodeT;
    auto load = [&](const Eigen::VectorXd& k) {
        return lat::curvature_load(s, ib, {}, std::vector<double>(k.data(), k.data() + k.size()));
    };
    auto store = [&]() {
        const Vec& u = m.u;
        r.t.push_back(m.t);
        Eigen::VectorXd k;
        if (tm.l1)
            k = thermal::element_curvatures(*tm.l1, r.xs, u, r_cut);
        else if (t.materials.size() == 1)
            k = thermal::element_curvatures(*tm.l2, r.xs, u, r_cut);
        else
            k = thermal::element_curvatures(*tm.l2, r.xs, u, r_cut, mat_at);
        kap.push_back(k);
        // top minus bottom temperature at the outer surface, at the middle of every beam element
        Eigen::VectorXd d = Eigen::VectorXd::Zero(ne);
        if (m.nharm >= 1) {
            if (tm.l1) {
                const Vec tb = tm.l1->top_bottom(u);
                const std::vector<double> xc(tm.l1->x.data(), tm.l1->x.data() + m.nrot);
                const std::vector<double> yc(tb.data(), tb.data() + m.nrot);
                for (int e = 0; e < ne; ++e) {
                    const double xm = 0.5 * (r.xs[e] + r.xs[e + 1]);
                    d(e) = xm < xc.front() || xm > xc.back() ? 0.0 : thermal::interp(xm, xc, yc);
                }
            } else {
                for (int e = 0; e < ne; ++e) {
                    const double xm = 0.5 * (r.xs[e] + r.xs[e + 1]);
                    const double t1 = tm.l2->surface_harmonic(xm, t.r_out_at(xm) * (1.0 - 1e-6), 1, u);
                    d(e) = std::isnan(t1) ? 0.0 : 2.0 * t1;
                }
            }
        }
        dT.push_back(d);
        {
            std::vector<thermal::SpMat> Cs, Ks;
            m.volume_matrices(u.head(m.nrot), Cs, Ks);
            r.T_mean.push_back(thermal::PI * (Cs[0] * u.head(m.nrot)).sum() / (thermal::PI * Cs[0].sum()));
        }
        const Eigen::VectorXd q = solver.solve(load(k));
        Eigen::VectorXd w(nn);
        for (int i = 0; i < nn; ++i) w(i) = q(lat::NDOF * nodes[i] + 1);
        W.push_back(w);
        int j = 0;
        r.peak.push_back(w.cwiseAbs().maxCoeff(&j));
        r.x_peak.push_back(r.xs[j]);
        double sum = 0.0;
        for (int i = 0; i < nn; ++i) sum += mass[i] * w(i);
        r.unbalance.push_back(std::fabs(sum));
        Eigen::VectorXd nt(m.nodes.size());
        for (size_t i = 0; i < m.nodes.size(); ++i) nt(i) = m.node_T(m.nodes[i].name);
        nodeT.push_back(nt);
    };
    auto field = [&]() {
        r.field_t.push_back(m.t);
        r.field_u.push_back(m.u);
    };
    if (o.steady) {
        m.solve_steady(o.iterations);
        store();
        field();
    } else {
        const long nsteps = std::lround(o.t_end / o.dt);
        std::vector<char> wanted(o.field_times.size(), 1);
        auto fields = [&]() {
            for (size_t i = 0; i < o.field_times.size(); ++i)
                if (wanted[i] && o.field_times[i] <= m.t + 0.5 * o.dt) {
                    wanted[i] = 0;
                    if (r.field_t.empty() || r.field_t.back() != m.t) field();
                }
        };
        store();
        fields();
        for (long k = 0; k < nsteps; ++k) {
            m.step(o.dt);
            if ((k + 1) % o.out_every == 0 || k == nsteps - 1) store();
            fields();
            if (progress) progress(double(k + 1) / double(nsteps));
        }
        r.steps = int(nsteps);
    }
    r.u_end = m.u;
    const int nt = int(r.t.size());
    r.kap.resize(nt, ne), r.dT.resize(nt, ne), r.W.resize(nt, nn), r.node_T.resize(nt, int(m.nodes.size()));
    for (int k = 0; k < nt; ++k) {
        r.kap.row(k) = kap[k].transpose();
        r.dT.row(k) = dT[k].transpose();
        r.W.row(k) = W[k].transpose();
        r.node_T.row(k) = nodeT[k].transpose();
    }
    // the largest bow, its time and station
    r.i_peak = int(std::max_element(r.peak.begin(), r.peak.end()) - r.peak.begin());
    r.peak_max = r.peak[r.i_peak];
    r.t_peak = r.t[r.i_peak];
    r.x_peak_max = r.x_peak[r.i_peak];
    r.unbalance_peak = r.unbalance[r.i_peak];
    r.dT_max = r.dT.size() ? r.dT.cwiseAbs().maxCoeff() : 0.0;
    for (const lat::Clearance& c : o.clearances) {
        ThermalRun::MarginRow mr;
        mr.name = c.name;
        mr.x = c.x;
        mr.clearance = c.clearance;
        for (int k = 0; k < nt; ++k) {
            std::vector<double> a(nn);
            for (int i = 0; i < nn; ++i) a[i] = std::fabs(r.W(k, i));
            const double b = std::fabs(lat::interpolate(c.x, r.xs, a));
            if (k == 0 || b > mr.bow) {
                mr.bow = b;
                mr.t = r.t[k];
            }
        }
        mr.margin = c.clearance - mr.bow;
        mr.ratio = c.clearance != 0.0 ? mr.bow / c.clearance : std::numeric_limits<double>::infinity();
        r.margins.push_back(mr);
    }
    typedef ThermalRun::MarginRow Row;
    std::stable_sort(r.margins.begin(), r.margins.end(),
                     [](const Row& a, const Row& b) { return a.margin < b.margin; });
    if (!speeds.empty()) bowed_response(s, t.body, r, o.restart_time, o.bow_phase, speeds, unbalances);
    return r;
}

void bowed_response(const lat::System& s, const std::string& body, ThermalRun& r, double t_restart, double bow_phase,
                    const std::vector<double>& speeds, const std::vector<int>& unbalances) {
    const int ib = s.body(body);
    const std::vector<int>& nodes = s.body_nodes[ib];
    const int nt = int(r.t.size()), nn = int(r.xs.size());
    const lat::StaticSolver solver(s, 0.0);
    // synchronous response of the rotor with the bow of the restart time
    r.has_runup = true;
    r.t_restart = std::isnan(t_restart) ? r.t_peak : t_restart;
    Eigen::VectorXd k;
    if (nt == 1) {
        k = r.kap.row(0).transpose();
    } else {
        int i = int(std::lower_bound(r.t.begin(), r.t.end(), r.t_restart) - r.t.begin()) - 1;
        i = std::min(std::max(i, 0), nt - 2);
        double f = r.t[i + 1] > r.t[i] ? (r.t_restart - r.t[i]) / (r.t[i + 1] - r.t[i]) : 0.0;
        f = std::min(std::max(f, 0.0), 1.0);
        k = ((1.0 - f) * r.kap.row(i) + f * r.kap.row(i + 1)).transpose();
    }
    r.f_restart = lat::curvature_load(s, ib, {}, std::vector<double>(k.data(), k.data() + k.size()));
    r.q_restart = solver.solve(r.f_restart);
    r.bow_restart = 0.0;
    for (int i = 0; i < nn; ++i)
        r.bow_restart = std::max(r.bow_restart, std::fabs(r.q_restart(lat::NDOF * nodes[i] + 1)));
    r.response = lat::bow_response(s, speeds, r.f_restart, bow_phase, unbalances);
    const Eigen::MatrixXcd rel = lat::relative_response(r.response, r.q_restart, bow_phase, s.body_spin[ib]);
    r.amp.resize(speeds.size(), nn);
    r.amp_rel.resize(speeds.size(), nn);
    for (size_t k2 = 0; k2 < speeds.size(); ++k2)
        for (int i = 0; i < nn; ++i) {
            const int iy = lat::NDOF * nodes[i];
            r.amp(k2, i) = major(r.response.Q(k2, iy), r.response.Q(k2, iy + 1));
            r.amp_rel(k2, i) = major(rel(k2, iy), rel(k2, iy + 1));
        }
}

double bowed_amplitude(const lat::System& s, const std::string& body, const lat::Response& q, int k) {
    double a = 0.0;
    for (int n : s.body_nodes[s.body(body)])
        a = std::max(a, major(q.Q(k, lat::NDOF * n), q.Q(k, lat::NDOF * n + 1)));
    return a;
}

std::vector<double> bowed_peaks(const lat::System& s, const std::string& body, const ThermalRun& r, double bow_phase,
                                const std::vector<int>& unbalances, double prominence,
                                std::vector<double>* undamped) {
    const std::vector<double>& speeds = r.response.speed;
    const Eigen::VectorXd top = r.amp.rowwise().maxCoeff();
    const std::vector<double> y(top.data(), top.data() + top.size());
    const double xtol = 1e-7 * speeds.back();
    const auto solve = [&](double x) { return lat::bow_response(s, {x}, r.f_restart, bow_phase, unbalances); };
    std::vector<int> points;
    std::vector<double> at;
    const std::vector<lat::Resonance> narrow = lat::narrow_resonances(r.response, solve);
    std::vector<lat::Top> tops = lat::curve_maxima(speeds, y, prominence, narrow, [&](double x) {
        return bowed_amplitude(s, body, lat::response_near(solve, x), 0);
    }, xtol);
    lat::without_undamped(tops, narrow, xtol, undamped);
    for (const lat::Top& t : tops) {
        points.push_back(t.k);
        at.push_back(t.speed);
    }
    return lat::speeds_beside(speeds, at, points, xtol);
}

// ------------------------------------------------------------------------------------------------- builder interface
const std::vector<std::string>& thermal_keys() {
    static const std::vector<std::string> k = {"THERMAL_MATERIAL_DEFINITION", "THERMAL_MODEL_DEFINITION",
                                               "THERMAL_NODE_DEFINITION",     "THERMAL_LINK_DEFINITION",
                                               "THERMAL_SOURCE_DEFINITION",   "FILM_DEFINITION",
                                               "REGION_DEFINITION"};
    return k;
}

void build_thermal(const std::vector<Block>& blocks, const std::map<std::string, double>& params,
                   const lat::Model& model, const Profiles& profiles,
                   const std::map<std::string, lat::ShaftGeometry>& geometry, ThermalDeck& out) {
    ThermalBuilder B(params, model, profiles, geometry, out);
    auto each = [&](const char* key, void (ThermalBuilder::*f)(const Block&)) {
        for (const Block& b : blocks)
            if (b.key == key) (B.*f)(b);
    };
    each("THERMAL_MATERIAL_DEFINITION", &ThermalBuilder::material_defs);
    each("THERMAL_MODEL_DEFINITION", &ThermalBuilder::model_def);
    each("THERMAL_NODE_DEFINITION", &ThermalBuilder::node_defs);
    each("THERMAL_LINK_DEFINITION", &ThermalBuilder::link_defs);
    each("THERMAL_SOURCE_DEFINITION", &ThermalBuilder::source_defs);
    each("FILM_DEFINITION", &ThermalBuilder::film_defs);
    each("REGION_DEFINITION", &ThermalBuilder::region_defs);
    if (!out.present) {
        for (const Block& b : blocks)
            if (b.key == "THERMAL_MATERIAL_DEFINITION")
                fail(b, "thermal materials are given, but no thermal model (@THERMAL_MODEL_DEFINITION)");
        return;
    }
    if (out.films.empty() && out.regions.empty())
        throw Error(located(out, "the thermal model has no film: the rotor would not cool"));
    if (out.regions.empty() && out.cavities.empty())
        make_thermal(out);  // errors of the model stop the run before any analysis
    else
        prepare_study(out);
}

void thermal_options(Props& p, const std::map<std::string, double>& P, bool steady, ThermalOptions& o) {
    o.steady = steady;
    if (steady) {
        if (const Block* b = p.get("ITERATIONS")) {
            o.iterations = integer(*b, P);
            if (o.iterations < 1) fail(*b, "expected a positive number");
        }
    } else {
        o.t_end = num(p.need("END_TIME"), P);
        o.dt = num(p.need("TIME_STEP"), P);
        if (!(o.dt > 0.0)) fail(p.need("TIME_STEP"), "expected a positive value");
        if (!(o.t_end >= o.dt)) fail(p.need("END_TIME"), "the end time must be at least one time step");
        if (const Block* b = p.get("OUTPUT_EVERY")) {
            o.out_every = integer(*b, P);
            if (o.out_every < 1) fail(*b, "expected a positive number");
        }
        if (const Block* b = p.get("FIELD_TIMES")) o.field_times = nums(*b, P, 1, 100000);
        if (const Block* b = p.get("RESTART_TIME")) {
            o.restart_time = num(*b, P);
            if (!(o.restart_time >= 0.0 && o.restart_time <= o.t_end)) fail(*b, "expected a time of the analysis");
        }
    }
    std::set<std::string> names;
    for (const Block* b : p.all("CLEARANCE")) {
        const auto& v = values(*b);
        if (v.size() != 3) fail(*b, "expected {name, x, radial clearance}");
        if (!valid_name(v[0])) fail(*b, "invalid name '" + v[0] + "' (letters, digits, _ - . only)");
        if (!names.insert(v[0]).second) fail(*b, "clearance '" + v[0] + "' is given twice");
        lat::Clearance c;
        c.name = v[0];
        c.x = eval_number(v[1], P, b->where());
        c.clearance = eval_number(v[2], P, b->where());
        if (!(c.clearance > 0.0)) fail(*b, "expected a positive clearance");
        o.clearances.push_back(c);
    }
    if (const Block* b = p.get("BOW_PHASE")) o.bow_phase = num(*b, P);
}

}  // namespace deck
}  // namespace rd
