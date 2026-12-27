/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * lateral.cpp - lateral model and its linear analyses from an input deck (lateral.hpp; keywords in doc/INPUT.md).
 */
#include "deck/describe.hpp"
#include "deck/lateral.hpp"

#include "core/fpmode.hpp"
#include "core/version.hpp"
#include "deck/info.hpp"
#include "deck/internal.hpp"
#include "deck/curve_input.hpp"
#include "deck/engine.hpp"
#include "deck/law_input.hpp"
#include "deck/points.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <memory>

namespace rd {
namespace deck {

using namespace detail;

namespace {

typedef std::complex<double> cplx;
const double kPi = 3.141592653589793238463;
const double PEAK_PROMINENCE = 0.02;  // of the peaks of UNBALANCE_RESPONSE that the program looks at more closely

const std::vector<std::string>& model_keys() {
    static const std::vector<std::string> k = {"MATERIAL_DEFINITION",   "PROFILE_DEFINITION", "SHAFT_DEFINITION",
                                               "POINT_BODY_DEFINITION", "DISK_DEFINITION",    "LINK_DEFINITION",
                                               "UNBALANCE_DEFINITION"};
    return k;
}

std::string g17(double v) {
    char b[64];
    std::snprintf(b, sizeof b, "%.17g", v);
    return b;
}

// ------------------------------------------------------------------------------------------------- builder
struct LatBuilder {
    LatDeck& d;
    lat::Model& m;
    Params P;
    std::map<std::string, double> overrides;
    std::map<std::string, std::string> expressions;
    std::set<std::string> overrides_used;
    std::map<std::string, int> materials, disks, links, unbalances, sensors;
    std::set<std::string> analysis_names;

    explicit LatBuilder(LatDeck& deck) : d(deck), m(deck.model) {}

    void parameters(const Block& blk) { read_parameters(blk, P, overrides, expressions, overrides_used, d.params); }

    const lat::Shaft* shaft(const std::string& name) const {
        for (const lat::Shaft& s : m.shafts)
            if (s.name == name) return &s;
        return nullptr;
    }
    const lat::PointBody* point(const std::string& name) const {
        for (const lat::PointBody& p : m.points)
            if (p.name == name) return &p;
        return nullptr;
    }
    double spin_of(const std::string& body) const {
        if (const lat::Shaft* s = shaft(body)) return s->speed_ratio;
        return point(body)->speed_ratio;
    }
    const lat::SpinTable& table_of(const std::string& body) const {
        if (const lat::Shaft* s = shaft(body)) return s->spin_table;
        return point(body)->spin_table;
    }
    bool turns(const std::string& body) const { return spin_of(body) != 0.0 || !table_of(body).empty(); }
    // true if the unbalance forces of two bodies have the same frequency at every reference speed: speed ratios of
    // one magnitude, or one spin table up to the sign
    bool same_frequency(const std::string& a, const std::string& b) const {
        const lat::SpinTable &ta = table_of(a), &tb = table_of(b);
        if (ta.empty() != tb.empty()) return false;
        if (ta.empty()) return std::fabs(spin_of(a)) == std::fabs(spin_of(b));
        if (ta.speed != tb.speed) return false;
        if (ta.spin == tb.spin) return true;
        for (size_t i = 0; i < ta.spin.size(); ++i)
            if (ta.spin[i] != -tb.spin[i]) return false;
        return true;
    }
    // position of a body among the bodies of the system: the shafts, then the point bodies
    int body_index(const std::string& body) const {
        for (size_t i = 0; i < m.shafts.size(); ++i)
            if (m.shafts[i].name == body) return int(i);
        for (size_t i = 0; i < m.points.size(); ++i)
            if (m.points[i].name == body) return int(m.shafts.size() + i);
        return -1;
    }
    // spin of a body: @SPEED_RATIO, @SPIN_SPEED (a constant spin speed) or @SPIN_TABLE
    void spin(Props& p, const Block& owner, bool required, double& ratio, lat::SpinTable& table) const {
        const Block *br = p.get("SPEED_RATIO"), *bs = p.get("SPIN_SPEED"), *bt = p.get("SPIN_TABLE");
        if (int(br != nullptr) + int(bs != nullptr) + int(bt != nullptr) > 1)
            fail(owner, "give one of @SPEED_RATIO, @SPIN_SPEED and @SPIN_TABLE");
        if (br) {
            ratio = num(*br, P);
        } else if (bs) {
            table.speed = {0.0};
            table.spin = {num(*bs, P)};
            if (table.spin[0] == 0.0) fail(*bs, "expected a speed that is not zero (@SPEED_RATIO {0}: no rotation)");
        } else if (bt) {
            if (bt->groups.size() != 1 || !bt->groups[0].has_blocks) fail(*bt, "expected { @SPEED {...} @SPIN {...} }");
            Props tp(*bt, &bt->groups[0]);
            table.speed = nums(tp.need("SPEED"), P, 2, 1000000);
            table.spin = nums(tp.need("SPIN"), P, table.speed.size(), table.speed.size());
            tp.done();
            for (size_t i = 0; i + 1 < table.speed.size(); ++i)
                if (!(table.speed[i] < table.speed[i + 1])) fail(*bt, "the speeds of the table must increase");
        } else if (required) {
            fail(owner, "@SPEED_RATIO, @SPIN_SPEED or @SPIN_TABLE is required");
        }
    }
    void new_body(const Named& n) const {
        if (upper(n.name) == "GROUND") fail(*n.block, "GROUND is reserved for the fixed ground");
        if (shaft(n.name) || point(n.name)) fail(*n.block, "a shaft or point body named '" + n.name + "' exists");
    }

    // a point: {shaft, x}, {point body} or, where allowed, {GROUND}
    lat::Ref ref(const Block& b, bool ground_ok) const {
        const auto& v = values(b);
        if (v.empty() || v.size() > 2) fail(b, "expected {shaft, x} or {point body}");
        lat::Ref r;
        if (upper(v[0]) == "GROUND") {
            if (!ground_ok) fail(b, "GROUND is not allowed here");
            if (v.size() != 1) fail(b, "GROUND takes no station");
            return r;
        }
        r.body = v[0];
        const lat::Shaft* sh = shaft(v[0]);
        if (!sh && !point(v[0])) fail(b, "no shaft or point body named '" + v[0] + "'");
        if (sh) {
            if (v.size() != 2) fail(b, "a station x is required on the shaft '" + v[0] + "'");
            r.x = eval_number(v[1], P, b.where() + ": @" + b.key);
            r.has_x = true;
            if (!(sh->x0() - 1e-12 <= r.x && r.x <= sh->x1() + 1e-12))
                fail(b, "x = " + fmt_g(r.x) + " is outside the shaft '" + sh->name + "' (" + fmt_g(sh->x0()) + " to " +
                            fmt_g(sh->x1()) + ")");
        } else if (v.size() == 2) {
            fail(b, "the point body '" + v[0] + "' takes no station");
        }
        return r;
    }

    // 2 x 2 coefficients from one value (the same in y and z), two (y, z) or four (yy, yz, zy, zz)
    Eigen::Matrix2d mat2(const Block& b) const {
        const std::vector<double> v = nums(b, P, 1, 4);
        Eigen::Matrix2d A = Eigen::Matrix2d::Zero();
        if (v.size() == 1) {
            A(0, 0) = A(1, 1) = v[0];
        } else if (v.size() == 2) {
            A(0, 0) = v[0];
            A(1, 1) = v[1];
        } else if (v.size() == 4) {
            A << v[0], v[1], v[2], v[3];
        } else {
            fail(b, "expected 1, 2 or 4 values");
        }
        return A;
    }
    lat::Mat4 mat4(const Block& b) const {
        const std::vector<double> v = nums(b, P, 16, 16);
        lat::Mat4 A;
        for (int i = 0; i < 4; ++i)
            for (int j = 0; j < 4; ++j) A(i, j) = v[4 * i + j];
        return A;
    }

    // ---------------------------------------------------------------------------------------------- model
    void material_defs(const Block& blk) {
        for (const Named& n : named_items(blk, "MATERIAL_NAME")) {
            if (materials.count(n.name)) fail(*n.block, "material defined twice");
            Props p(*n.block, n.props);
            lat::Material mat;
            mat.name = n.name;
            mat.E = num(p.need("YOUNG_MODULUS"), P);
            mat.nu = num(p.need("POISSON_RATIO"), P);
            mat.rho = num(p.need("DENSITY"), P);
            if (!(mat.E > 0.0) || !(mat.nu > -1.0 && mat.nu <= 0.5) || !(mat.rho >= 0.0))
                fail(*n.block, "expected a positive modulus, a Poisson ratio in (-1, 0.5] and a density that is not "
                               "negative");
            p.done();
            materials[n.name] = int(m.materials.size());
            m.materials.push_back(mat);
        }
    }

    int material(const Block& b, const std::string& name) const {
        const auto it = materials.find(name);
        if (it == materials.end()) fail(b, "no material named '" + name + "'");
        return it->second;
    }

    void profile_defs(const Block& blk) { read_profiles(blk, P, d.profiles); }

    // a segment; mat and shear are the material and the shear coefficient of its shaft (null: not given there)
    lat::Segment segment(const Block& sb, const Block* mat, const Block* shear) const {
        if (sb.groups.size() != 1 || !sb.groups[0].has_blocks) fail(sb, "expected { @X {x0, x1} ... }");
        Props p(sb, &sb.groups[0]);
        lat::Segment s;
        const std::vector<double> x = nums(p.need("X"), P, 2, 2);
        s.x0 = x[0];
        s.x1 = x[1];
        if (!(s.x1 > s.x0)) fail(sb, "the segment must end after it starts");
        const Block* own = p.get("MATERIAL_NAME");
        const Block& mb = own ? *own : mat ? *mat : p.need("MATERIAL_NAME");
        s.material = material(mb, word(mb));
        const Block *a = p.get("AREA"), *i = p.get("INERTIA"), *od = p.get("OUTER_DIAMETER"),
                    *id = p.get("INNER_DIAMETER");
        if (od) {
            if (a || i) fail(*od, "give either @OUTER_DIAMETER or @AREA and @INERTIA");
            const double Do = num(*od, P), Di = id ? num(*id, P) : 0.0;
            if (!(Do > 0.0 && Di >= 0.0 && Di < Do)) fail(*od, "expected 0 <= inner diameter < outer diameter");
            s.A = kPi * (std::pow(Do, 2) - std::pow(Di, 2)) / 4.0;
            s.I = kPi * (std::pow(Do, 4) - std::pow(Di, 4)) / 64.0;
        } else {
            if (id) fail(*id, "@INNER_DIAMETER needs @OUTER_DIAMETER");
            if (!a || !i) fail(sb, "@AREA and @INERTIA, or @OUTER_DIAMETER, are required");
            s.A = num(*a, P);
            s.I = num(*i, P);
            if (!(s.A > 0.0 && s.I > 0.0)) fail(sb, "area and inertia must be positive");
        }
        if (const Block* b = p.get("POLAR_INERTIA")) s.Ip = num(*b, P);
        if (const Block* b = p.get("STIFFNESS_INERTIA")) {
            s.Ik = num(*b, P);
            if (!(s.Ik > 0.0)) fail(*b, "expected a positive value");
        }
        if (const Block* b = p.get("STIFFNESS_AREA")) {
            s.Ak = num(*b, P);
            if (!(s.Ak > 0.0)) fail(*b, "expected a positive value");
        }
        if (p.get("SHEAR_COEFFICIENT")) shear = p.get("SHEAR_COEFFICIENT");
        if (shear) {
            s.kappa = shear_coefficient(*shear);
            if (std::isnan(s.kappa)) s.kappa = lat::cowper_ring(m.materials[s.material].nu, s.A, s.I);
        }
        p.done();
        return s;
    }

    // a number, or COWPER (not a number)
    double shear_coefficient(const Block& b) const {
        if (upper(word(b)) == "COWPER") return std::numeric_limits<double>::quiet_NaN();
        const double v = num(b, P);
        if (!(v > 0.0)) fail(b, "expected a positive value or COWPER");
        return v;
    }

    // segments and disks of a shaft from its profile; the position of a disk is the parameter <disk>_X of the
    // expressions read after the shafts
    void shaft_from_profile(Props& p, const Block& pb, lat::Shaft& s) {
        const auto it = d.profiles.find(word(pb));
        if (it == d.profiles.end()) fail(pb, "no profile named '" + word(pb) + "' (@PROFILE_DEFINITION)");
        auto positive = [&](const Block& b, double v) {
            if (!(v > 0.0)) fail(b, "expected a positive value");
            return v;
        };
        auto disk_name = [&](const Block& b, const std::string& name) {
            if (!valid_name(name)) fail(b, "invalid name '" + name + "' (letters, digits, _ - . only)");
            return name;
        };
        lat::GeometryOptions o;
        const Block& mb = p.need("MATERIAL_NAME");
        o.material = material(mb, word(mb));
        for (const Block* b : p.all("MATERIAL_SPAN")) {
            const auto& v = values(*b);
            if (v.size() != 3) fail(*b, "expected {x0, x1, material}");
            o.spans.push_back({eval_number(v[0], P, b->where()), eval_number(v[1], P, b->where()), material(*b, v[2])});
        }
        if (const Block* b = p.get("SHEAR_COEFFICIENT")) o.kappa = shear_coefficient(*b);
        const Block* tb = p.get("TAPER_LENGTH");
        o.taper = tb ? positive(*tb, num(*tb, P)) : s.h;
        const double right = 0.5 * 3.141592653589793238463;
        const Block *ab = p.get("STIFFNESS_ANGLE"), *hb = p.get("STIFFNESS_MESH");
        if (ab && hb) fail(*hb, "give either @STIFFNESS_ANGLE or @STIFFNESS_MESH");
        if (hb) o.mesh = positive(*hb, num(*hb, P));
        const double angle = ab ? num(*ab, P) : right / 3.0;
        if (!(angle > 0.0) || angle > right * (1.0 + 1e-12))
            fail(*ab, "expected an angle above 0 and up to 90 * DEG (no limits)");
        if (angle < right * (1.0 - 1e-12)) o.angle = angle;
        const std::vector<const Block*> given = p.all("DISK_SPAN");
        const Block *db = p.get("DISK_DETECTION"), *nb = p.get("DISK_NAMES"), *xb = p.get("DISK_PREFIX");
        if (db) {
            if (!given.empty()) fail(*db, "give either @DISK_SPAN or @DISK_DETECTION");
            const std::vector<double> v = nums(*db, P, 2, 2);
            if (!(v[0] > 1.0) || !(v[1] > 0.0)) fail(*db, "expected {radius ratio above 1, largest length / diameter}");
            o.detect = true;
            o.radius_ratio = v[0];
            o.max_aspect = v[1];
        }
        for (const Block* b : given) {
            const auto& v = values(*b);
            if (v.size() != 3 && v.size() != 4) fail(*b, "expected {x0, x1, core radius} and optionally {name}");
            lat::GeometryOptions::Core c;
            c.x0 = eval_number(v[0], P, b->where());
            c.x1 = eval_number(v[1], P, b->where());
            c.r_core = eval_number(v[2], P, b->where());
            if (v.size() == 4) c.name = disk_name(*b, v[3]);
            o.cores.push_back(c);
        }
        for (const Block* b : {nb, xb})
            if (b && !db && given.empty()) fail(*b, "the shaft has no disks (@DISK_SPAN or @DISK_DETECTION)");
        if (nb)
            for (const std::string& v : values(*nb)) o.names.push_back(disk_name(*nb, v));
        o.prefix = xb ? disk_name(*xb, word(*xb)) : s.name + "_D";
        lat::ShaftGeometry g;
        try {
            g = lat::shaft_geometry(it->second, m.materials, o);
        } catch (const std::exception& e) {
            fail(pb, e.what());
        }
        s.segments = g.segments;
        d.notes.push_back("shaft " + s.name + " from the profile " + it->first + ": " +
                          std::to_string(g.segments.size()) + " segments, mass " + fmt_g(g.mass) +
                          (g.disks.empty() ? std::string(", no disks")
                                           : ", of which " + fmt_g(g.mass_disks) + " in " +
                                                 std::to_string(g.disks.size()) + " disks"));
        for (const std::string& text : g.notes) d.notes.push_back("shaft " + s.name + ": " + text);
        for (const lat::GeometryDisk& q : g.disks) {
            if (disks.count(q.name)) fail(pb, "a disk named '" + q.name + "' exists");
            lat::Disk k;
            k.name = q.name;
            k.at.body = s.name;
            k.at.x = q.x;
            k.at.has_x = true;
            k.m = q.m, k.It = q.It, k.Ip = q.Ip;
            disks[k.name] = int(m.disks.size());
            m.disks.push_back(k);
            bool id = !std::isdigit(static_cast<unsigned char>(q.name[0]));
            for (char c : q.name) id = id && (std::isalnum(static_cast<unsigned char>(c)) || c == '_');
            if (id) {
                if (P.count(q.name + "_X")) fail(pb, "the parameter " + q.name + "_X is defined already");
                P[q.name + "_X"] = q.x;
            }
            d.notes.push_back("disk " + q.name + " of the shaft " + s.name + ": x = " + fmt_g(q.x0) + " to " +
                              fmt_g(q.x1) + ", radius " + fmt_g(q.r_core) + " to " + fmt_g(q.r_peak) + ", mass " +
                              fmt_g(q.m) + " at x = " + fmt_g(q.x) + ", inertias " + fmt_g(q.It) + " and " +
                              fmt_g(q.Ip));
        }
        d.geometry[s.name] = g;
    }

    void shaft_defs(const Block& blk) {
        for (const Named& n : named_items(blk, "SHAFT_NAME")) {
            new_body(n);
            Props p(*n.block, n.props, {"SEGMENT", "MATERIAL_SPAN", "DISK_SPAN"});
            lat::Shaft s;
            s.name = n.name;
            spin(p, *n.block, true, s.speed_ratio, s.spin_table);
            s.h = num(p.need("ELEMENT_LENGTH"), P);
            if (!(s.h > 0.0)) fail(*n.block, "@ELEMENT_LENGTH must be positive");
            s.role = s.turns() ? "ROTOR" : "STATOR";
            if (const Block* b = p.get("ROLE")) {
                s.role = word(*b);
                if (!valid_name(s.role)) fail(*b, "invalid name '" + s.role + "' (letters, digits, _ - . only)");
            }
            for (const Block* sb : p.all("SEGMENT"))
                s.segments.push_back(segment(*sb, p.get("MATERIAL_NAME"), p.get("SHEAR_COEFFICIENT")));
            if (const Block* b = p.get("PROFILE")) {
                if (!s.segments.empty()) fail(*b, "the segments come from the profile: @SEGMENT is not given");
                shaft_from_profile(p, *b, s);
            } else {
                for (const char* key : {"MATERIAL_SPAN", "TAPER_LENGTH", "STIFFNESS_ANGLE", "STIFFNESS_MESH",
                                        "DISK_DETECTION", "DISK_SPAN", "DISK_NAMES", "DISK_PREFIX"})
                    if (const Block* q = p.get(key)) fail(*q, "belongs to a shaft with @PROFILE");
            }
            if (s.segments.empty()) fail(*n.block, "@PROFILE or at least one @SEGMENT is required");
            if (const Block* b = p.get("STATIONS")) s.extra_stations = nums(*b, P, 1, 1000000);
            for (double x : s.extra_stations)
                if (!(s.x0() - 1e-12 <= x && x <= s.x1() + 1e-12))
                    fail(*p.get("STATIONS"), "the station " + fmt_g(x) + " is outside the shaft");
            p.done();
            std::vector<const lat::Segment*> sg;
            for (const lat::Segment& x : s.segments) sg.push_back(&x);
            std::stable_sort(sg.begin(), sg.end(),
                             [](const lat::Segment* a, const lat::Segment* b) { return a->x0 < b->x0; });
            for (size_t i = 0; i + 1 < sg.size(); ++i)
                if (std::fabs(sg[i]->x1 - sg[i + 1]->x0) > 1e-9)
                    fail(*n.block, "gap or overlap between segments at x = " + fmt_g(sg[i]->x1));
            m.shafts.push_back(s);
        }
    }

    void point_defs(const Block& blk) {
        for (const Named& n : named_items(blk, "POINT_BODY_NAME")) {
            new_body(n);
            Props p(*n.block, n.props);
            lat::PointBody b;
            b.name = n.name;
            b.role = "HUB";
            if (const Block* v = p.get("MASS")) b.m = num(*v, P);
            if (const Block* v = p.get("TRANSVERSE_INERTIA")) b.It = num(*v, P);
            if (const Block* v = p.get("POLAR_INERTIA")) b.Ip = num(*v, P);
            spin(p, *n.block, false, b.speed_ratio, b.spin_table);
            if (const Block* v = p.get("X")) b.x = num(*v, P);
            if (const Block* v = p.get("ROLE")) {
                b.role = word(*v);
                if (!valid_name(b.role)) fail(*v, "invalid name '" + b.role + "' (letters, digits, _ - . only)");
            }
            if (!(b.m >= 0.0 && b.It >= 0.0 && b.Ip >= 0.0)) fail(*n.block, "mass and inertias cannot be negative");
            p.done();
            m.points.push_back(b);
        }
    }

    void disk_defs(const Block& blk) {
        for (const Named& n : named_items(blk, "DISK_NAME")) {
            if (disks.count(n.name)) fail(*n.block, "disk defined twice");
            Props p(*n.block, n.props);
            lat::Disk k;
            k.name = n.name;
            const Block& lb = p.need("LOCATION");
            k.at = ref(lb, false);
            if (!shaft(k.at.body))
                fail(lb, "a disk must be on a shaft (give the mass of a point body in its definition)");
            if (const Block* mb = p.get("MATERIAL_NAME")) {       // round disk of constant width
                for (const char* key : {"MASS", "TRANSVERSE_INERTIA", "POLAR_INERTIA"})
                    if (const Block* v = p.get(key))
                        fail(*v, std::string("a disk has either @MATERIAL_NAME with its dimensions or @") + key);
                const Block &ob = p.need("OUTER_DIAMETER"), &wb = p.need("WIDTH");
                const double D = num(ob, P), w = num(wb, P);
                double d = 0.0;
                if (!(D > 0.0)) fail(ob, "expected a positive value");
                if (!(w > 0.0)) fail(wb, "expected a positive value");
                if (const Block* v = p.get("INNER_DIAMETER"))
                    if (d = num(*v, P); !(d >= 0.0 && d < D)) fail(*v, "expected 0 <= inner diameter < outer diameter");
                const double pi = 3.14159265358979323846, s = D * D + d * d;
                k.m = m.materials[size_t(material(*mb, word(*mb)))].rho * pi / 4.0 * (D * D - d * d) * w;
                k.Ip = k.m * s / 8.0;
                k.It = k.m * (s / 16.0 + w * w / 12.0);
            } else {
                for (const char* key : {"OUTER_DIAMETER", "INNER_DIAMETER", "WIDTH"})
                    if (const Block* v = p.get(key)) fail(*v, std::string("@") + key + " needs @MATERIAL_NAME");
                if (const Block* v = p.get("MASS")) k.m = num(*v, P);
                if (const Block* v = p.get("TRANSVERSE_INERTIA")) k.It = num(*v, P);
                if (const Block* v = p.get("POLAR_INERTIA")) k.Ip = num(*v, P);
            }
            if (!(k.m >= 0.0 && k.It >= 0.0 && k.Ip >= 0.0)) fail(*n.block, "mass and inertias cannot be negative");
            p.done();
            disks[n.name] = int(m.disks.size());
            m.disks.push_back(k);
        }
    }

    void speed_table(const Block& blk, lat::SpeedTable& t) const {
        if (blk.groups.size() != 1 || !blk.groups[0].has_blocks) fail(blk, "expected { @SPEED {...} @KYY {...} ... }");
        Props p(blk, &blk.groups[0]);
        t.speed = nums(p.need("SPEED"), P, 2, 1000000);
        for (size_t i = 0; i + 1 < t.speed.size(); ++i)
            if (!(t.speed[i] < t.speed[i + 1])) fail(blk, "the speeds of the table must increase");
        static const char* axis[2] = {"Y", "Z"};
        bool any = false;
        for (int i = 0; i < 2; ++i)
            for (int j = 0; j < 2; ++j) {
                if (const Block* b = p.get(std::string("K") + axis[i] + axis[j])) {
                    t.k[i][j] = nums(*b, P, t.speed.size(), t.speed.size());
                    any = true;
                }
                if (const Block* b = p.get(std::string("C") + axis[i] + axis[j])) {
                    t.c[i][j] = nums(*b, P, t.speed.size(), t.speed.size());
                    any = true;
                }
            }
        if (!any) fail(blk, "the table holds no coefficient");
        p.done();
    }

    // lateral coefficients of a link that are proportional to a power of the reference speed
    void power_law(const Block& blk, lat::PowerLaw& w) const {
        if (blk.groups.size() != 1 || !blk.groups[0].has_blocks)
            fail(blk, "expected { @REFERENCE_SPEED {...} @EXPONENT {...} @KYZ {...} ... }");
        Props p(blk, &blk.groups[0]);
        const Block &rb = p.need("REFERENCE_SPEED"), &eb = p.need("EXPONENT");
        w.speed_ref = num(rb, P);
        if (!(w.speed_ref > 0.0)) fail(rb, "expected a positive value");
        w.exponent = num(eb, P);
        if (!(w.exponent > 0.0)) fail(eb, "expected a positive value");
        static const char* axis[2] = {"Y", "Z"};
        for (int i = 0; i < 2; ++i)
            for (int j = 0; j < 2; ++j) {
                if (const Block* b = p.get(std::string("K") + axis[i] + axis[j])) {
                    w.k(i, j) = num(*b, P);
                    w.has_k[i][j] = true;
                }
                if (const Block* b = p.get(std::string("C") + axis[i] + axis[j])) {
                    w.c(i, j) = num(*b, P);
                    w.has_c[i][j] = true;
                }
            }
        if (w.empty()) fail(blk, "the power law holds no coefficient");
        p.done();
    }

    // stiffness and damping of a link from the lateral and tilt keywords or from the full matrices
    void coefficients(Props& p, lat::Mat4& K, lat::Mat4& C) const {
        const char* lat_key[2] = {"STIFFNESS", "DAMPING"};
        const char* tilt_key[2] = {"TILT_STIFFNESS", "TILT_DAMPING"};
        const char* full_key[2] = {"STIFFNESS_MATRIX", "DAMPING_MATRIX"};
        for (int q = 0; q < 2; ++q) {
            lat::Mat4& A = q == 0 ? K : C;
            const Block *bl = p.get(lat_key[q]), *bt = p.get(tilt_key[q]), *bf = p.get(full_key[q]);
            if (bf) {
                if (bl || bt)
                    fail(*bf, std::string("@") + full_key[q] + " replaces @" + lat_key[q] + " and @" + tilt_key[q] +
                                  "; give one form");
                A = mat4(*bf);
            } else {
                if (bl) A.topLeftCorner<2, 2>() = mat2(*bl);
                if (bt) A.bottomRightCorner<2, 2>() = mat2(*bt);
            }
        }
    }

    // nonlinear law of a link
    void law(const Block& blk, lat::Law& w) const {
        if (blk.groups.size() != 1 || !blk.groups[0].has_blocks) fail(blk, "expected { @LAW_TYPE {...} ... }");
        Props p(blk, &blk.groups[0]);
        const std::string type = option(p.need("LAW_TYPE"), {"SQUEEZE_FILM", "CONTACT", "LINEAR"});
        if (type == "LINEAR") {
            w.type = lat::Law::LINEAR;
            if (const Block* b = p.get("STIFFNESS")) w.k = mat2(*b);
            if (const Block* b = p.get("DAMPING")) w.c = mat2(*b);
        } else {
            read_film_or_contact(p, blk, P, type == "SQUEEZE_FILM", w);
            if (type == "CONTACT")
                if (const Block* b = p.get("SURFACE_SPEED_RATIO")) w.spin_ratio = num(*b, P);
            if (const Block* b = p.get("CENTER")) {
                const auto& v = values(*b);
                if (v.size() == 1 && upper(v[0]) == "STATIC") {
                    w.center_static = true;
                } else {
                    const std::vector<double> c = nums(*b, P, 2, 2);
                    w.center[0] = c[0];
                    w.center[1] = c[1];
                }
            }
        }
        law_value(p, P, "LENGTH_SCALE", w.length_scale, true);
        if (const Block* b = p.get("LINEAR_PART")) {
            if (b->groups.size() == 1 && b->groups[0].has_blocks) {
                w.linear_part = lat::Law::REPLACED;
                Props lp(*b, &b->groups[0]);
                coefficients(lp, w.K_lin, w.C_lin);
                lp.done();
            } else {
                w.linear_part = option(*b, {"FULL", "NONE"}) == "FULL" ? lat::Law::FULL : lat::Law::REMOVED;
            }
        }
        p.done();
    }

    void link_defs(const Block& blk) {
        for (const Named& n : named_items(blk, "LINK_NAME")) {
            if (links.count(n.name)) fail(*n.block, "link defined twice");
            Props p(*n.block, n.props);
            lat::Link l;
            l.name = n.name;
            l.a = ref(p.need("POINT_A"), false);
            if (const Block* b = p.get("POINT_B")) l.b = ref(*b, true);
            if (!l.b.ground() && l.a.body == l.b.body && (!l.a.has_x || std::fabs(l.a.x - l.b.x) <= 1e-9))
                fail(*n.block, "the two points of the link are the same");
            coefficients(p, l.K, l.C);
            if (const Block* b = p.get("OFFSET")) l.offset = num(*b, P);
            if (const Block* b = p.get("SPEED_TABLE")) speed_table(*b, l.table);
            if (const Block* b = p.get("SPEED_POWER_LAW")) {
                power_law(*b, l.power);
                for (int i = 0; i < 2; ++i)
                    for (int j = 0; j < 2; ++j)
                        if ((l.power.has_k[i][j] && !l.table.k[i][j].empty()) ||
                            (l.power.has_c[i][j] && !l.table.c[i][j].empty()))
                            fail(*b, "a coefficient is given by @SPEED_TABLE and by @SPEED_POWER_LAW");
            }
            if (const Block* b = p.get("NONLINEAR_LAW")) law(*b, l.law);
            if (l.K.isZero(0.0) && l.C.isZero(0.0) && l.table.empty() && l.power.empty() && !l.nonlinear())
                d.notes.push_back("the link '" + n.name + "' has no stiffness and no damping; it has no effect");
            p.done();
            links[n.name] = int(m.links.size());
            m.links.push_back(l);
        }
    }

    void unbalance_defs(const Block& blk) {
        for (const Named& n : named_items(blk, "UNBALANCE_NAME")) {
            if (unbalances.count(n.name)) fail(*n.block, "unbalance defined twice");
            Props p(*n.block, n.props);
            lat::Unbalance u;
            u.name = n.name;
            u.at = ref(p.need("LOCATION"), false);
            u.U = num(p.need("UNBALANCE"), P);
            if (const Block* b = p.get("PHASE")) u.phase = num(*b, P);
            p.done();
            unbalances[n.name] = int(m.unbalances.size());
            m.unbalances.push_back(u);
        }
    }

    void sensor_defs(const Block& blk) {
        for (const Named& n : named_items(blk, "SENSOR_NAME")) {
            if (sensors.count(n.name)) fail(*n.block, "sensor defined twice");
            Props p(*n.block, n.props);
            lat::Sensor s;
            s.name = n.name;
            const std::string t = option(p.need("SENSOR_TYPE"), {"DISPLACEMENT", "VELOCITY", "ACCELERATION"});
            s.quantity = t == "VELOCITY" ? lat::Sensor::VELOCITY
                         : t == "ACCELERATION" ? lat::Sensor::ACCELERATION
                                               : lat::Sensor::DISPLACEMENT;
            s.at = ref(p.need("LOCATION"), false);
            p.done();
            sensors[n.name] = int(m.sensors.size());
            m.sensors.push_back(s);
        }
    }

    // ---------------------------------------------------------------------------------------------- analyses
    // values of a list keyword, or first, last and number of a range keyword
    std::vector<double> grid_values(Props& p, const Block& owner, const std::string& list_key,
                                    const std::string& range_key) const {
        const Block *l = p.get(list_key), *r = p.get(range_key);
        if (l && r) fail(*r, "give either @" + list_key + " or @" + range_key);
        if (l) return nums(*l, P, 1, 10000000);
        if (!r) fail(owner, "@" + list_key + " or @" + range_key + " is required");
        const std::vector<double> v = nums(*r, P, 3, 3);
        if (v[2] != std::floor(v[2]) || v[2] < 2.0 || v[2] > 1e7) fail(*r, "expected first, last, number (2 or more)");
        const int nv = int(v[2]);
        std::vector<double> out(nv);
        for (int k = 0; k < nv; ++k) out[k] = v[0] + (v[1] - v[0]) * double(k) / double(nv - 1);
        out[nv - 1] = v[1];
        return out;
    }

    void eigen_options(Props& p, lat::EigenOptions& e) const {
        if (const Block* b = p.get("EIGEN_SOLVER")) e.sparse = option(*b, {"DENSE", "SPARSE"}) == "SPARSE";
        if (const Block* b = p.get("NUMBER_OF_MODES")) {
            e.nmodes = integer(*b, P);
            if (e.nmodes < 1) fail(*b, "expected a positive number");
        }
        if (const Block* b = p.get("MINIMUM_FREQUENCY")) e.wmin = num(*b, P);
        if (const Block* b = p.get("SHIFT")) {
            const std::vector<double> v = nums(*b, P, 1, 2);
            e.shift = cplx(v[0], v.size() > 1 ? v[1] : 0.0);
            if (!e.sparse && e.shift.imag() != 0.0) fail(*b, "the dense solver takes a real shift");
            e.auto_shift = false;
        }
        if (const Block* b = p.get("NUMBER_OF_EIGENVALUES")) {
            e.nev = integer(*b, P);
            if (e.nev < 1) fail(*b, "expected a positive number");
        }
        if (const Block* b = p.get("KRYLOV_VECTORS")) e.ncv = integer(*b, P);
        if (const Block* b = p.get("EIGEN_TOLERANCE")) e.tol = num(*b, P);
        if (const Block* b = p.get("EIGEN_RESTARTS")) e.maxit = integer(*b, P);
    }

    // F:<link>, M:<link>, R:<link>, D:<disk> or S:<sensor>; with laws (the nonlinear run-up) also L:<link>, N:<link>
    // and E:<link> of a link with a law
    lat::Output output(const std::string& label, const Block& b, bool laws) const {
        lat::Output o;
        o.label = label;
        const std::string name = label.size() > 2 ? label.substr(2) : std::string();
        const std::string kind = upper(label.substr(0, std::min<size_t>(2, label.size())));
        if (kind == "F:" && links.count(name)) {
            o.kind = lat::Output::LINK_FORCE;
            o.index = links.at(name);
        } else if (kind == "M:" && links.count(name)) {
            o.kind = lat::Output::LINK_MOMENT;
            o.index = links.at(name);
        } else if (kind == "R:" && links.count(name)) {
            o.kind = lat::Output::LINK_RELATIVE;
            o.index = links.at(name);
        } else if (laws && (kind == "L:" || kind == "N:" || kind == "E:") && links.count(name)) {
            const lat::Law& w = m.links[links.at(name)].law;
            if (w.type == lat::Law::NONE) fail(b, "'" + label + "': the link has no nonlinear law");
            if (kind != "L:" && !(w.type != lat::Law::LINEAR && w.clearance > 0.0))
                fail(b, "'" + label + "': the law of the link has no clearance");
            o.kind = kind == "L:" ? lat::Output::LAW_FORCE
                     : kind == "N:" ? lat::Output::CONTACT_FORCE
                                    : lat::Output::ECCENTRICITY;
            o.index = links.at(name);
        } else if (kind == "D:" && disks.count(name)) {
            o.kind = lat::Output::DISPLACEMENT;
            o.at = m.disks[disks.at(name)].at;
        } else if (kind == "S:" && sensors.count(name)) {
            o.kind = lat::Output::SENSOR;
            o.index = sensors.at(name);
        } else {
            fail(b, "'" + label + "' is not an output of this model and analysis (F:<link>, M:<link>, R:<link>, " +
                        "D:<disk>, S:<sensor>; in a nonlinear run-up also L:<link>, N:<link>, E:<link>)");
        }
        o.label = kind + name;
        return o;
    }
    static void refinement(Props& p, LatAnalysis& a) {
        const Block* b = p.get("REFINE_PEAKS");
        if (!b) return;
        a.refine_peaks = yes(*b);
        bool rising = a.speeds.size() > 2;
        for (size_t i = 1; i < a.speeds.size(); ++i) rising = rising && a.speeds[i] > a.speeds[i - 1];
        if (a.refine_peaks && !rising) fail(*b, "expected three or more increasing speeds");
    }

    void outputs(Props& p, LatAnalysis& a, bool laws = false) const {
        const Block* b = p.get("OUTPUTS");
        if (!b) return;  // all outputs of the model (lat::default_outputs)
        std::set<std::string> seen;
        for (const std::string& label : values(*b)) {
            a.outputs.push_back(output(label, *b, laws));
            if (!seen.insert(a.outputs.back().label).second) fail(*b, "'" + label + "' is listed twice");
        }
        if (a.outputs.empty()) fail(*b, "expected at least one output");
    }

    // unbalances of one case: turning bodies whose unbalance forces have one common frequency (common true)
    std::vector<int> unbalance_set(const std::vector<std::string>& names, size_t first, const Block& b,
                                   bool common = true) const {
        std::vector<int> out;
        for (size_t i = first; i < names.size(); ++i) {
            const auto it = unbalances.find(names[i]);
            if (it == unbalances.end()) fail(b, "no unbalance named '" + names[i] + "'");
            if (std::find(out.begin(), out.end(), it->second) != out.end())
                fail(b, "unbalance '" + names[i] + "' is listed twice");
            out.push_back(it->second);
        }
        if (out.empty()) fail(b, "expected at least one unbalance");
        if (common) check_ratio(out, b);
        return out;
    }
    void check_ratio(const std::vector<int>& set, const Block& b) const {
        const std::string& first = m.unbalances[set[0]].at.body;
        for (int i : set)
            if (!turns(m.unbalances[i].at.body) || !same_frequency(m.unbalances[i].at.body, first))
                fail(b, "the unbalances of one case must be on turning bodies whose spin speeds have one common "
                        "magnitude");
    }
    // groups the unbalances of a response by the frequency of their forces
    void components(LatAnalysis& a, const Block& b) const {
        for (int i : a.unbalances) {
            const std::string& body = m.unbalances[i].at.body;
            if (!turns(body)) fail(b, "the unbalance '" + m.unbalances[i].name + "' is on a body that does not turn");
            size_t g = 0;
            while (g < a.components.size() && !same_frequency(a.component_names[g], body)) ++g;
            if (g == a.components.size()) {
                a.components.emplace_back();
                a.component_names.push_back(body);
            }
            a.components[g].push_back(i);
        }
    }
    // a body that turns, from its name
    std::string turning_body(const std::string& name, const Block& b) const {
        if (!shaft(name) && !point(name)) fail(b, "no shaft or point body named '" + name + "'");
        if (!turns(name)) fail(b, "'" + name + "' does not turn");
        return name;
    }

    // analysis that writes the model as blocks of a multibody deck
    void multibody_deck_defs(Props& p, LatAnalysis& a) const {
        a.type = LatAnalysis::MULTIBODY_DECK;
        MbDeckOptions& x = a.mbdeck;
        x.speed = num(p.need("SPEED"), P);
        auto positive = [&](const char* key, double& v) {
            const Block* b = p.get(key);
            if (!b) return;
            v = num(*b, P);
            if (!(v > 0.0)) fail(*b, "expected a positive value");
        };
        auto vec3 = [&](const Block& b) {
            const std::vector<double> v = nums(b, P, 3, 3);
            return Eigen::Vector3d(v[0], v[1], v[2]);
        };
        if (const Block* b = p.get("SUBDIVISIONS")) {
            x.subdivisions = integer(*b, P);
            if (x.subdivisions < 1) fail(*b, "expected 1 or more");
        }
        if (const Block* b = p.get("NONLINEAR_LAWS")) x.laws = yes(*b);
        positive("AXIAL_STIFFNESS", x.k_axial);
        positive("ROLL_STIFFNESS", x.k_roll);
        if (const Block* b = p.get("PREFIX")) {
            x.prefix = word(*b);
            if (!valid_name(x.prefix) || std::isdigit(static_cast<unsigned char>(x.prefix[0])))
                fail(*b, "the prefix must be a valid name");
        }
        if (const Block* b = p.get("ORIGIN")) x.origin = vec3(*b);
        const Block *ab = p.get("ROTOR_AXIS"), *lb = p.get("LATERAL_AXIS");
        if (ab || lb) {
            Eigen::Vector3d e1 = ab ? vec3(*ab) : Eigen::Vector3d::UnitX().eval();
            Eigen::Vector3d e2 = lb ? vec3(*lb) : Eigen::Vector3d::UnitY().eval();
            if (!(e1.norm() > 0.0)) fail(*ab, "the rotor axis has no length");
            e1.normalize();
            e2 -= e2.dot(e1) * e1;
            if (!(e2.norm() > 1e-9)) fail(lb ? *lb : *ab, "@LATERAL_AXIS must not be parallel to the rotor axis");
            e2.normalize();
            x.axes.col(0) = e1;
            x.axes.col(1) = e2;
            x.axes.col(2) = e1.cross(e2);
        }
        if (const Block* b = p.get("GROUND_NODE")) x.ground_node = word(*b);
        if (const Block* b = p.get("DRIVE")) x.drive = yes(*b);
        positive("DRIVE_STIFFNESS", x.k_drive);
        positive("SPIN_UP_TIME", x.spin_up);
        if (const Block* b = p.get("BEAM_MOMENTA")) x.spatial = option(*b, {"SECTION", "SPATIAL"}) == "SPATIAL";
    }

    void analysis_defs(const Block& blk) {
        for (const Named& n : named_items(blk, "ANALYSIS_NAME")) {
            if (!analysis_names.insert(upper(n.name)).second)
                fail(*n.block, "analysis defined twice (names that differ only in the case of letters are one name)");
            Props p(*n.block, n.props, {"CASE", "STATIC_POINT", "CLEARANCE", "SHAFT_ORDERS", "INPUT_POSITION"});
            LatAnalysis a;
            a.name = n.name;
            a.where = n.block->where();
            const std::string type =
                option(p.need("ANALYSIS_TYPE"), {"CAMPBELL", "MODE_SHAPES", "UNBALANCE_RESPONSE", "FREQUENCY_RESPONSE",
                                                 "CRITICAL_SPEEDS", "RUNUP", "NONLINEAR_RUNUP", "THERMAL_BOW",
                                                 "THERMAL_STEADY", "THERMAL_STUDY", "MULTIBODY_DECK",
                                                 "MODEL_DATA"});
            if (type == "MULTIBODY_DECK") {
                multibody_deck_defs(p, a);
            } else if (type == "MODEL_DATA") {
                a.type = LatAnalysis::MODEL_DATA;
                if (const Block* b = p.get("SPEED")) a.speed = num(*b, P);
            } else if (type == "CAMPBELL") {
                a.type = LatAnalysis::CAMPBELL;
                a.speeds = grid_values(p, *n.block, "SPEEDS", "SPEED_RANGE");
                eigen_options(p, a.eigen);
                if (const Block* b = p.get("MAXIMUM_FREQUENCY")) a.wmax = num(*b, P);
                if (const Block* b = p.get("ENERGY_SHARES")) a.shares = yes(*b);
                if (const Block* b = p.get("ORDERS")) a.orders = nums(*b, P, 1, 1000);
                for (const Block* sb : p.all("SHAFT_ORDERS")) {
                    const auto& v = values(*sb);
                    if (v.size() < 2) fail(*sb, "expected {shaft or point body, order, ...}");
                    for (const auto& so : a.shaft_orders)
                        if (so.first == v[0]) fail(*sb, "'" + v[0] + "' is given twice");
                    std::vector<double> orders;
                    for (size_t i = 1; i < v.size(); ++i)
                        orders.push_back(eval_number(v[i], P, sb->where() + ": @" + sb->key));
                    a.shaft_orders.emplace_back(turning_body(v[0], *sb), orders);
                    const double ratio = table_of(v[0]).empty() ? std::fabs(spin_of(v[0])) : 1.0;
                    if (std::count(orders.begin(), orders.end(), 1.0)) continue;
                    for (double order : orders)
                        if (ratio != 1.0 && std::fabs(order - ratio) <= 1e-9 * ratio)
                            d.notes.push_back("warning: " + a.name + ": the order " + fmt_g(order) + " of " + v[0] +
                                              " in @SHAFT_ORDERS is its speed ratio; an order counts per revolution of "
                                              "this body, so the line of its own speed has the order 1");
                }
                if (const Block* b = p.get("REFINE_CROSSINGS")) a.refine = yes(*b);
                if (const Block* b = p.get("MINIMUM_FORWARD_FRACTION")) a.min_fwd = num(*b, P);
                a.xtol = 1e-7 * std::fabs(*std::max_element(a.speeds.begin(), a.speeds.end()));
                if (const Block* b = p.get("CROSSING_TOLERANCE")) {
                    a.xtol = num(*b, P);
                    if (!(a.xtol > 0.0)) fail(*b, "expected a positive value");
                }
            } else if (type == "MODE_SHAPES") {
                a.type = LatAnalysis::MODE_SHAPES;
                a.speed = num(p.need("SPEED"), P);
                eigen_options(p, a.eigen);
                if (const Block* b = p.get("MAXIMUM_FREQUENCY")) a.wmax = num(*b, P);
                if (const Block* b = p.get("ENERGY_SHARES")) a.shares = yes(*b);
                if (const Block* b = p.get("WHIRL"))
                    a.whirl = option(*b, {"FORWARD", "BACKWARD"}) == "FORWARD" ? 1 : -1;
                if (const Block* b = p.get("ORDER")) {
                    if (a.whirl == 0) fail(*b, "@ORDER selects one mode together with @WHIRL");
                    a.order = num(*b, P);
                }
            } else if (type == "UNBALANCE_RESPONSE") {
                a.type = LatAnalysis::UNBALANCE_RESPONSE;
                a.speeds = grid_values(p, *n.block, "SPEEDS", "SPEED_RANGE");
                if (const Block* b = p.get("UNBALANCES")) {
                    a.unbalances = unbalance_set(values(*b), 0, *b, false);
                    components(a, *b);
                } else {
                    if (m.unbalances.empty()) fail(*n.block, "the model has no unbalance");
                    for (size_t i = 0; i < m.unbalances.size(); ++i) a.unbalances.push_back(int(i));
                    components(a, *n.block);
                }
                refinement(p, a);
                outputs(p, a);
            } else if (type == "FREQUENCY_RESPONSE") {
                a.type = LatAnalysis::FREQUENCY_RESPONSE;
                a.freqs = grid_values(p, *n.block, "FREQUENCIES", "FREQUENCY_RANGE");
                a.at = ref(p.need("LOCATION"), false);
                const std::string dir = option(p.need("DIRECTION"), {"Y", "Z", "FORWARD", "BACKWARD", "SLOPE_Y",
                                                                   "SLOPE_Z"});
                a.dir = dir == "Y" ? lat::DIR_Y
                        : dir == "Z" ? lat::DIR_Z
                        : dir == "FORWARD" ? lat::DIR_FWD
                        : dir == "BACKWARD" ? lat::DIR_BWD
                        : dir == "SLOPE_Y" ? lat::DIR_SLOPE_Y
                                           : lat::DIR_SLOPE_Z;
                if (const Block* b = p.get("SPEED")) a.speed = num(*b, P);
                outputs(p, a);
            } else if (type == "RUNUP" || type == "NONLINEAR_RUNUP") {
                runup_defs(p, *n.block, a, type == "NONLINEAR_RUNUP");
            } else if (type == "THERMAL_BOW" || type == "THERMAL_STEADY" || type == "THERMAL_STUDY") {
                if (!d.thermal.present)
                    fail(*n.block, "the deck defines no thermal model (@THERMAL_MODEL_DEFINITION)");
                a.type = type == "THERMAL_BOW"      ? LatAnalysis::THERMAL_BOW
                         : type == "THERMAL_STEADY" ? LatAnalysis::THERMAL_STEADY
                                                    : LatAnalysis::THERMAL_STUDY;
                thermal_options(p, P, type == "THERMAL_STEADY", a.thermal);
                if (type == "THERMAL_STUDY") {
                    if (d.thermal.regions.empty())
                        fail(*n.block, "a study needs film regions (@REGION_DEFINITION)");
                    if (const Block* b = p.get("FIELD_TIMES"))
                        fail(*b, "the temperature fields of the runs of a study are not stored");
                    if (const Block* b = p.get("RUNS")) {
                        const std::string r = option(*b, {"CENTER", "ONE_AT_A_TIME", "CORNERS"});
                        a.study.runs = r == "CENTER"          ? StudyOptions::CENTER
                                       : r == "ONE_AT_A_TIME" ? StudyOptions::ONE_AT_A_TIME
                                                              : StudyOptions::CORNERS;
                    }
                    if (const Block* b = p.get("SAMPLES")) {
                        a.study.samples = integer(*b, P);
                        if (a.study.samples < 16) fail(*b, "expected at least 16 samples");
                    }
                    if (const Block* b = p.get("SEED")) {
                        const double v = num(*b, P);
                        if (!(v >= 0.0 && v < 9.0e15 && v == std::floor(v))) fail(*b, "expected an integer from 0");
                        if (!a.study.samples) fail(*b, "a seed belongs to @SAMPLES");
                        a.study.seed = static_cast<unsigned long long>(v);
                    }
                } else {
                    // films of the regions: one flow form and one position of every input
                    const bool regions = !d.thermal.regions.empty() || !d.thermal.cavities.empty();
                    if (const Block* b = p.get("FLOW_FORM")) {
                        if (!regions) fail(*b, "a flow form belongs to film regions (@REGION_DEFINITION)");
                        const std::string f = option(*b, {"CELLULAR", "STAGNANT_CAP"});
                        a.thermal.form = f == "CELLULAR" ? FORM_CELLULAR : FORM_STAGNANT_CAP;
                        const std::vector<int> forms = study_forms(d.thermal);
                        if (std::find(forms.begin(), forms.end(), a.thermal.form) == forms.end())
                            fail(*b, "the regions of the deck do not have the flow form " + f);
                    }
                    std::set<int> given;
                    for (const Block* b : p.all("INPUT_POSITION")) {
                        if (!regions) fail(*b, "an input position belongs to film regions (@REGION_DEFINITION)");
                        const auto& v = values(*b);
                        if (v.size() != 2) fail(*b, "expected {input, position from -1 to 1}");
                        const int k = study_input(upper(v[0]));
                        if (k < 0) fail(*b, "'" + v[0] + "' is not an input of the film regions");
                        if (!given.insert(k).second) fail(*b, "the position of " + upper(v[0]) + " is given twice");
                        const double u = eval_number(v[1], P, b->where());
                        if (!(u >= -1.0 && u <= 1.0)) fail(*b, "expected a position from -1 to 1");
                        a.thermal.point[k] = u;
                    }
                }
                const Block *bl = p.get("SPEEDS"), *br = p.get("SPEED_RANGE");
                if (bl || br) {  // synchronous response of the bowed rotor
                    a.speeds = grid_values(p, *n.block, "SPEEDS", "SPEED_RANGE");
                    if (spin_of(d.thermal.body) == 0.0)
                        fail(bl ? *bl : *br, "the response of the bowed rotor needs a shaft with a speed ratio");
                    if (const Block* b = p.get("UNBALANCES")) {
                        a.unbalances = unbalance_set(values(*b), 0, *b);
                        if (!same_frequency(m.unbalances[a.unbalances[0]].at.body, d.thermal.body))
                            fail(*b, "the unbalances and the bowed shaft must have speed ratios of the same magnitude");
                    }
                    refinement(p, a);
                    outputs(p, a);
                }
            } else {
                a.type = LatAnalysis::CRITICAL_SPEEDS;
                a.speeds = grid_values(p, *n.block, "SPEEDS", "SPEED_RANGE");
                if (a.speeds.size() < 3) fail(*n.block, "at least three speeds are required");
                for (size_t i = 0; i + 1 < a.speeds.size(); ++i)
                    if (!(a.speeds[i] < a.speeds[i + 1])) fail(*n.block, "the speeds must increase");
                std::set<std::string> case_names;
                for (const Block* cb : p.all("CASE")) {
                    const auto& v = values(*cb);
                    if (v.size() < 2) fail(*cb, "expected {case name, unbalance, ...}");
                    if (!valid_name(v[0])) fail(*cb, "invalid name '" + v[0] + "' (letters, digits, _ - . only)");
                    if (!case_names.insert(v[0]).second) fail(*cb, "case '" + v[0] + "' is given twice");
                    lat::CriticalCase c;
                    c.name = v[0];
                    c.unbalances = unbalance_set(v, 1, *cb);
                    a.cases.push_back(c);
                }
                if (a.cases.empty()) {  // one case per unbalance
                    if (m.unbalances.empty()) fail(*n.block, "the model has no unbalance");
                    for (size_t i = 0; i < m.unbalances.size(); ++i) {
                        lat::CriticalCase c;
                        c.name = m.unbalances[i].name;
                        c.unbalances = {int(i)};
                        check_ratio(c.unbalances, *n.block);
                        a.cases.push_back(c);
                    }
                }
                outputs(p, a);
                if (const Block* b = p.get("COMPONENT")) {
                    const std::string c = option(*b, {"Y", "Z", "FORWARD", "BACKWARD", "MAJOR", "MINOR"});
                    a.crit.comp = c == "Y" ? lat::COMP_Y
                                  : c == "Z" ? lat::COMP_Z
                                  : c == "FORWARD" ? lat::COMP_FWD
                                  : c == "BACKWARD" ? lat::COMP_BWD
                                  : c == "MAJOR" ? lat::COMP_MAJOR
                                                 : lat::COMP_MINOR;
                }
                if (const Block* b = p.get("PROMINENCE")) {
                    a.crit.prominence = num(*b, P);
                    if (!(a.crit.prominence >= 0.0)) fail(*b, "expected a value that is not negative");
                }
                a.crit.cluster_gap = 0.015 * a.speeds.back();
                if (const Block* b = p.get("CLUSTER_GAP")) {
                    a.crit.cluster_gap = num(*b, P);
                    if (!(a.crit.cluster_gap >= 0.0)) fail(*b, "expected a value that is not negative");
                }
                if (const Block* b = p.get("ROUND_TO")) {
                    a.crit.round_to = num(*b, P);
                    if (!(a.crit.round_to > 0.0)) fail(*b, "expected a positive value");
                }
                if (const Block* b = p.get("REFINE_PEAKS")) a.crit.refine = yes(*b);
                a.crit.xtol = 1e-7 * a.speeds.back();
                if (const Block* b = p.get("PEAK_TOLERANCE")) {
                    a.crit.xtol = num(*b, P);
                    if (!(a.crit.xtol > 0.0)) fail(*b, "expected a positive value");
                }
            }
            p.done();
            d.analyses.push_back(a);
        }
    }

    // keywords of RUNUP and NONLINEAR_RUNUP
    void runup_defs(Props& p, const Block& owner, LatAnalysis& a, bool nl) const {
        auto positive = [&](const char* key, double& v) {
            const Block* b = p.get(key);
            if (!b) return;
            v = num(*b, P);
            if (!(v > 0.0)) fail(*b, "expected a positive value");
        };
        a.type = nl ? LatAnalysis::NONLINEAR_RUNUP : LatAnalysis::RUNUP;
        const Block& sb = p.need("SPEED_SCHEDULE");
        if (sb.groups.size() != 1 || !sb.groups[0].has_blocks) fail(sb, "expected { @TIME {...} @SPEED {...} }");
        Props sp(sb, &sb.groups[0]);
        a.profile.t = nums(sp.need("TIME"), P, 2, 1000000);
        a.profile.speed = nums(sp.need("SPEED"), P, a.profile.t.size(), a.profile.t.size());
        sp.done();
        if (a.profile.t[0] != 0.0) fail(sb, "the schedule must start at the time 0");
        if (const Block* b = p.get("INITIAL_ANGLE")) a.profile.phi0 = num(*b, P);
        try {
            a.profile.prepare();
        } catch (const std::exception& e) {
            fail(sb, e.what());
        }
        const Block& tb = p.need("TIME_STEP");
        a.nonlinear.dt = num(tb, P);
        if (!(a.nonlinear.dt > 0.0)) fail(tb, "expected a positive value");
        positive("END_TIME", a.end);
        const double T = std::isnan(a.end) ? a.profile.end() : a.end;
        if (T / a.nonlinear.dt < 1.0 || T / a.nonlinear.dt > 1e9)
            fail(tb, "the run needs between 1 and 1e9 time steps");
        if (const Block* b = p.get("SAMPLE_EVERY")) {
            a.nonlinear.every = integer(*b, P);
            if (a.nonlinear.every < 1) fail(*b, "expected a positive number");
        }
        if (const Block* b = p.get("UNBALANCES")) {
            for (const std::string& name : values(*b)) {
                const auto it = unbalances.find(name);
                if (it == unbalances.end()) fail(*b, "no unbalance named '" + name + "'");
                if (std::find(a.unbalances.begin(), a.unbalances.end(), it->second) != a.unbalances.end())
                    fail(*b, "unbalance '" + name + "' is listed twice");
                a.unbalances.push_back(it->second);
            }
        } else {
            for (size_t i = 0; i < m.unbalances.size(); ++i) a.unbalances.push_back(int(i));
        }
        if (!nl && a.unbalances.empty()) fail(owner, "the run-up needs an unbalance; the model has none");
        outputs(p, a, nl);
        if (const Block* b = p.get("HISTORY_EVERY")) {
            a.history_every = integer(*b, P);
            if (a.history_every < 0) fail(*b, "expected a number that is not negative");
        }
        // curves against speed
        default_curve_options(a.curves);
        read_curve_options(p, P, a.curves);
        if (const Block* b = p.get("CURVE_SHAFTS"))
            for (const std::string& name : values(*b)) {
                if (std::find(a.curve_shafts.begin(), a.curve_shafts.end(), name) != a.curve_shafts.end())
                    fail(*b, "'" + name + "' is listed twice");
                a.curve_shafts.push_back(turning_body(name, *b));
                a.nonlinear.angle_bodies.push_back(body_index(name));
            }
        const double hi = std::isnan(a.curves.speed_max) ? a.profile.top_speed() : a.curves.speed_max;
        if (hi / a.curves.bin > 1e6) fail(owner, "the curves would have more than 1e6 speed bins");
        if (a.curves.method == lat::CurveOptions::DEMODULATION) {
            const double nsamp = T / (a.nonlinear.dt * a.nonlinear.every);
            if (nsamp < 16.0)
                fail(owner, "the demodulation needs more than 15 samples; use @CURVE_METHOD {FIT} or a longer run");
            if (!(a.curves.w_lowpass / kPi * a.nonlinear.dt * a.nonlinear.every < 1.0))
                fail(owner, "@LOWPASS_FREQUENCY must be below half the sampling rate");
        }
        if (!nl) return;
        lat::NonlinearOptions& o = a.nonlinear;
        if (const Block* b = p.get("UNBALANCE_SCALE")) a.unbalance_scale = num(*b, P);
        if (const Block* b = p.get("GRAVITY")) {
            const std::vector<double> g = nums(*b, P, 2, 2);
            o.gravity[0] = g[0];
            o.gravity[1] = g[1];
        }
        if (const Block* b = p.get("START")) a.start_static = option(*b, {"STATIC", "REST"}) == "STATIC";
        if (const Block* b = p.get("REDUCTION")) {
            const std::string r = option(*b, {"FREE", "FIXED", "FULL"});
            o.reduction = r == "FREE" ? lat::NonlinearOptions::FREE
                          : r == "FIXED" ? lat::NonlinearOptions::FIXED
                                         : lat::NonlinearOptions::FULL;
        }
        positive("CUTOFF_FREQUENCY", o.w_cut);
        const std::vector<const Block*> sps = p.all("STATIC_POINT");
        o.has_static_refs = !sps.empty();
        for (const Block* b : sps) o.static_refs.push_back(ref(*b, false));
        if (const Block* b = p.get("REFERENCE_SPEED")) o.speed_ref = num(*b, P);
        positive("NEWTON_TOLERANCE", o.newton_tol);
        if (const Block* b = p.get("NEWTON_ITERATIONS")) {
            o.newton_maxit = integer(*b, P);
            if (o.newton_maxit < 1) fail(*b, "expected a positive number");
        }
        if (const Block* b = p.get("REFACTOR_SPEED_CHANGE")) {
            o.refactor_domega = num(*b, P);
            if (!(o.refactor_domega >= 0.0)) fail(*b, "expected a value that is not negative");
        }
    }

    void study(const Block& blk) {
        if (!d.study_param.empty()) fail(blk, "only one parameter study is allowed");
        if (blk.groups.size() != 1 || !blk.groups[0].has_blocks) fail(blk, "expected { properties }");
        Props p(blk, &blk.groups[0]);
        const Block& nb = p.need("PARAMETER");
        d.study_param = word(nb);
        bool found = false;
        for (const auto& kv : d.params) found = found || kv.first == d.study_param;
        if (!found) fail(nb, "no parameter named '" + d.study_param + "'");
        d.study_values = nums(p.need("VALUES"), P, 1, 100000);
        p.done();
    }
};

// ------------------------------------------------------------------------------------------------- runner
struct LatRunner {
    const std::vector<Block>& blocks;
    const RunOptions& opt;
    Log& log;
    std::map<std::string, std::unique_ptr<Csv>> files;
    bool study = false;
    std::string study_name;
    double study_value = 0.0;
    int analyses = 0;

    LatRunner(const std::vector<Block>& b, const RunOptions& o, Log& l) : blocks(b), opt(o), log(l) {}

    // result file <name>.csv, opened at its first use; null without a results folder
    Csv* file(const std::string& name, std::vector<std::string> cols) {
        if (opt.outdir.empty()) return nullptr;
        const auto it = files.find(name);
        if (it != files.end()) return it->second.get();
        if (study) cols.insert(cols.begin(), study_name);
        files[name].reset(new Csv(opt.outdir + "/" + name + ".csv", cols));
        return files[name].get();
    }
    void row(Csv* f, std::vector<std::string> cells) const {
        if (!f) return;
        if (study) cells.insert(cells.begin(), g17(study_value));
        f->line(cells);
    }
    static void put(std::vector<std::string>& cells, std::initializer_list<double> v) {
        for (double x : v) cells.push_back(g17(x));
    }

    static void share_columns(const lat::System& s, std::vector<std::string>& cols) {
        for (const std::string& b : s.body_name) cols.push_back("kinetic." + b);
        std::vector<std::string> roles;
        for (const std::string& r : s.body_role)
            if (std::find(roles.begin(), roles.end(), r) == roles.end()) roles.push_back(r);
        for (const std::string& r : roles) cols.push_back("kinetic_role." + r);
        for (const lat::Link& l : s.model.links) cols.push_back("strain." + l.name);
        for (const lat::Link& l : s.model.links) cols.push_back("strain_lateral." + l.name);
        for (const lat::Link& l : s.model.links) cols.push_back("strain_tilt." + l.name);
        cols.push_back("strain_shafts");
    }
    static void share_cells(const lat::Shares& sh, std::vector<std::string>& cells) {
        for (double v : sh.kin_body) cells.push_back(g17(v));
        for (const auto& kv : sh.kin_role) cells.push_back(g17(kv.second));
        for (double v : sh.se) cells.push_back(g17(v));
        for (double v : sh.se_lat) cells.push_back(g17(v));
        for (double v : sh.se_tilt) cells.push_back(g17(v));
        cells.push_back(g17(sh.se_beams));
    }

    void not_converged(const LatAnalysis& a, const lat::ModeSet& md) const {
        if (md.nconv >= 0 && md.nconv < md.nev)
            log("  warning: %s: %d of %d eigenvalues converged at the speed %s\n", a.name.c_str(), md.nconv, md.nev,
                fmt_g(md.speed).c_str());
    }

    // note on a shift that the solver has chosen, for a model with eigenvalues at zero
    void moved_shift(const LatAnalysis& a, const lat::ModeSet& md) const {
        if (md.shift != a.eigen.shift && md.shift.imag() == 0.0 && a.eigen.auto_shift)
            log("  note: eigenvalues at zero are not listed: a part of the model moves without a restoring force "
                "(shift of the eigenvalue solver %s)\n", fmt_g(md.shift.real()).c_str());
    }

    // warning if the modes of the list end below the line w = f(speed), so that crossings can be missing
    void modes_below(const LatAnalysis& a, const lat::Campbell& c, const std::string& line,
                     const std::function<double(double)>& f) const {
        for (const lat::ModeSet& md : c.modes) {
            // a list with fewer modes than asked for, or with one for each unknown, leaves none out
            if (md.size() == 0 || md.size() < a.eigen.nmodes || md.size() >= int(md.vec.rows()) ||
                md.lam.back().imag() >= f(md.speed))
                continue;
            log("  warning: %s: from the speed %s on, the line of %s lies above the %d modes of the list; crossings "
                "there are not found (increase @NUMBER_OF_MODES)\n", a.name.c_str(), fmt_g(md.speed).c_str(),
                line.c_str(), md.size());
            return;
        }
    }

    void campbell(const lat::System& s, const LatAnalysis& a) {
        // progress: a crossing search takes about as long as the modes at 70 speeds
        size_t nline = a.orders.size(), iline = 0;
        for (const auto& so : a.shaft_orders) nline += so.second.size();
        const double sweep = a.refine && nline > 0 ? a.speeds.size() / (a.speeds.size() + 70.0 * nline) : 1.0;
        const lat::Progress done = progress();
        const lat::Campbell c =
            lat::campbell(s, a.speeds, a.eigen, a.wmax, a.shares, part(done, 0.0, sweep), opt.threads);
        auto search = [&] {
            const double w = (1.0 - sweep) / nline, from = sweep + w * iline++;
            return part(done, from, from + w);
        };
        std::vector<std::string> cols = {"speed", "mode", "branch", "real", "imag", "frequency_hz", "damping_ratio",
                                         "whirl", "forward_fraction"};
        if (a.shares) share_columns(s, cols);
        Csv* f = file(a.name + "_campbell", cols);
        std::vector<std::vector<int>> branch(c.modes.size());
        for (size_t i = 0; i < c.modes.size(); ++i) branch[i].assign(c.modes[i].size(), 0);
        const auto br = lat::branches(c);
        for (size_t k = 0; k < br.size(); ++k)
            for (const auto& ij : br[k]) branch[ij.first][ij.second] = int(k) + 1;
        size_t nrow = 0;
        if (!c.modes.empty()) moved_shift(a, c.modes[0]);
        for (size_t i = 0; i < c.modes.size(); ++i) {
            const lat::ModeSet& md = c.modes[i];
            not_converged(a, md);
            for (int j = 0; j < md.size(); ++j, ++nrow) {
                std::vector<std::string> cells;
                put(cells, {md.speed, double(j + 1), double(branch[i][j]), md.lam[j].real(), md.lam[j].imag(),
                            md.frequency(j), md.zeta(j), c.fwd_frac[i][j] > 0.5 ? 1.0 : -1.0, c.fwd_frac[i][j]});
                if (a.shares) share_cells(c.shares[i][j], cells);
                row(f, cells);
            }
        }
        log("  %zu speeds, %zu modes in %zu branches\n", c.speeds.size(), nrow, br.size());
        if (!a.orders.empty()) {
            Csv* fc = file(a.name + "_crossings", {"order", "speed", "frequency_hz", "forward_fraction"});
            for (double order : a.orders) {
                const std::vector<lat::Crossing> xs =
                    lat::fw_crossings(s, c, a.eigen, order, a.refine, a.min_fwd, a.xtol, -1, search(), opt.threads);
                log("  order %s: %zu crossings of forward branches at the speeds", fmt_g(order).c_str(), xs.size());
                for (const lat::Crossing& x : xs) {
                    std::vector<std::string> cells;
                    put(cells, {x.order, x.speed, x.w / 6.283185307179586476925, x.fwd_frac});
                    row(fc, cells);
                    log(" %s", fmt_g(x.speed).c_str());
                }
                log("\n");
                modes_below(a, c, "the order " + fmt_g(order), [&](double r) { return std::fabs(order * r); });
            }
        }
        const std::vector<lat::StabilityLimit> xl =
            lat::stability_limits(s, c, a.eigen, a.refine, a.xtol, opt.threads);
        Csv* fl = file(a.name + "_stability", {"speed", "frequency_hz", "whirl", "forward_fraction", "change",
                                               "lowest_damping_ratio", "almost_undamped"});
        for (const lat::StabilityLimit& x : xl) {
            std::vector<std::string> cells;
            put(cells, {x.speed, x.w / 6.283185307179586476925, x.fwd_frac > 0.5 ? 1.0 : -1.0, x.fwd_frac,
                        double(x.change), x.zeta, x.weak ? 1.0 : 0.0});
            row(fl, cells);
            char zeta[24];
            std::snprintf(zeta, sizeof zeta, "%.2g", x.zeta);
            const char* side = x.fwd_frac > 0.5 ? "forward" : "backward";
            const std::string hz = fmt_g(x.w / 6.283185307179586476925);
            log("  %s speed %s%s: a %s mode at %s Hz %s (lowest damping ratio %s)\n", x.change ? "at the"
                : "at the first", fmt_g(x.speed).c_str(),
                x.change == 2 ? ", the first one at which the list has this mode" : "", side, hz.c_str(),
                x.change == 0 || x.change == 2 ? "is unstable" : x.change > 0 ? "becomes unstable"
                : "becomes stable again", zeta);
            if (x.weak && x.change >= 0)
                log("  warning: %s: the instability of the %s mode at %s Hz from %s on is very weak (lowest damping "
                    "ratio %s). The model leaves out the damping of the shaft material, which can be of this size and "
                    "stabilizes a mode with a frequency above the speeds of the shafts\n", a.name.c_str(), side,
                    hz.c_str(), rpm_text(x.speed).c_str(), zeta);
        }
        if (xl.empty()) log("  no mode of the list is unstable\n");
        if (a.shaft_orders.empty()) return;
        Csv* fs = file(a.name + "_shaft_crossings", {"shaft", "order", "speed", "frequency_hz", "forward_fraction"});
        for (const auto& so : a.shaft_orders)
            for (double order : so.second) {
                const std::vector<lat::Crossing> xs =
                    lat::fw_crossings(s, c, a.eigen, order, a.refine, a.min_fwd, a.xtol, s.body(so.first), search(),
                                      opt.threads);
                log("  %s, order %s: %zu crossings of forward branches at the speeds", so.first.c_str(),
                    fmt_g(order).c_str(), xs.size());
                for (const lat::Crossing& x : xs) {
                    std::vector<std::string> cells = {so.first};
                    put(cells, {x.order, x.speed, x.w / 6.283185307179586476925, x.fwd_frac});
                    row(fs, cells);
                    log(" %s", fmt_g(x.speed).c_str());
                }
                log("\n");
                modes_below(a, c, so.first + ", order " + fmt_g(order),
                            [&](double r) { return std::fabs(order * s.spin(s.body(so.first), r)); });
            }
    }

    void mode_shapes(const lat::System& s, const LatAnalysis& a) {
        const lat::ModeSet all = lat::eig(s, a.speed, a.eigen);
        moved_shift(a, all);
        not_converged(a, all);
        std::vector<int> pick;
        if (a.whirl != 0) {
            const int j = lat::mode_near_order(s, all, a.whirl, a.order);
            if (j < 0) throw Error(a.where + ": no " + (a.whirl > 0 ? "forward" : "backward") + " mode was found");
            pick.push_back(j);
        } else {
            for (int j = 0; j < all.size(); ++j)
                if (all.lam[j].imag() <= a.wmax) pick.push_back(j);
        }
        std::vector<std::string> cols = {"mode", "real", "imag", "frequency_hz", "damping_ratio", "whirl",
                                         "forward_fraction"};
        if (a.shares) share_columns(s, cols);
        Csv* fm = file(a.name + "_modes", cols);
        Csv* fs = file(a.name + "_shapes", {"mode", "body", "x", "y_re", "y_im", "z_re", "z_im", "slope_y_re",
                                            "slope_y_im", "slope_z_re", "slope_z_im"});
        for (int j : pick) {
            const Eigen::VectorXcd v = all.vec.col(j);
            const double ff = lat::forward_fraction(s, v);
            std::vector<std::string> cells;
            put(cells, {double(j + 1), all.lam[j].real(), all.lam[j].imag(), all.frequency(j), all.zeta(j),
                        ff > 0.5 ? 1.0 : -1.0, ff});
            if (a.shares) share_cells(lat::energy_shares(s, v, a.speed), cells);
            row(fm, cells);
            const Eigen::VectorXcd u = lat::normalized_shape(v);
            for (int nd = 0; nd < s.nnode; ++nd) {
                std::vector<std::string> sc = {g17(double(j + 1)), s.body_name[s.node_body[nd]], g17(s.node_x[nd])};
                for (int q = 0; q < lat::NDOF; ++q)
                    put(sc, {u[lat::NDOF * nd + q].real(), u[lat::NDOF * nd + q].imag()});
                row(fs, sc);
            }
        }
        log("  %zu modes at the speed %s\n", pick.size(), fmt_g(a.speed).c_str());
    }

    static std::string rpm_text(double speed) {
        char b[40];
        std::snprintf(b, sizeof b, "%.0f rpm", speed * 30.0 / kPi);
        return b;
    }
    // warning if the amplitude of a displacement is larger than 1 % of the length of the longest turning shaft
    void check_deflection(const lat::System& s, const std::string& name, const lat::Response& r,
                          const std::vector<lat::Output>& outs) {
        double length = 0.0, top = 0.0, at = 0.0;
        for (size_t b = 0; b < s.body_x.size(); ++b)
            if (s.turns(int(b)) && s.body_x[b].size() > 1)
                length = std::max(length, s.body_x[b].back() - s.body_x[b].front());
        std::string label;
        for (const lat::Output& o : outs) {
            if (o.kind != lat::Output::DISPLACEMENT && o.kind != lat::Output::LINK_RELATIVE &&
                !(o.kind == lat::Output::SENSOR && s.model.sensors[o.index].quantity == lat::Sensor::DISPLACEMENT))
                continue;
            for (size_t k = 0; k < r.speed.size(); ++k) {
                cplx Y, Z;
                lat::output_yz(r, o, int(k), Y, Z);
                const double y = lat::component_abs(Y, Z, lat::COMP_MAJOR);
                if (y > top) top = y, at = r.speed[k], label = o.label;
            }
        }
        if (length > 0.0 && top > 0.01 * length)
            log("  warning: %s: the amplitude of %s reaches %.4g mm at %s, more than 1 %% of the length of the shaft; "
                "the linear model does not hold for such a deflection\n",
                name.c_str(), label.c_str(), 1e3 * top, rpm_text(at).c_str());
    }

    // response to a set of unbalances, for UNBALANCE_RESPONSE
    lat::Response unbalance(const lat::System& s, const LatAnalysis& a, const std::vector<int>& set,
                            const std::vector<lat::Output>& outs, const lat::Progress& done) {
        const lat::Response r = refined(s, a, set, outs, done);
        check_deflection(s, a.name, r, outs);
        return r;
    }
    lat::Response refined(const lat::System& s, const LatAnalysis& a, const std::vector<int>& set,
                          const std::vector<lat::Output>& outs, const lat::Progress& done) {
        const lat::Response r = lat::unbalance_response(s, a.speeds, set, done, opt.threads);
        if (a.refine_peaks) {
            std::vector<double> undamped;
            const std::vector<double> more =
                lat::peak_speeds(s, r, set, outs, PEAK_PROMINENCE, 1e-7 * a.speeds.back(), opt.threads, &undamped);
            log("  %zu further speeds at the peaks\n", more.size());
            no_limit(a.name, undamped);
            return more.empty() ? r : lat::merged(r, lat::unbalance_response(s, more, set, nullptr, opt.threads));
        }
        narrow_peaks(a, {&r}, outs.size(), [&](double x, size_t) { return lat::unbalance_response(s, {x}, set); },
                     [&](const lat::Response& q, size_t io, int k) {
                         cplx Y, Z;
                         lat::output_yz(q, outs[io], k, Y, Z);
                         return lat::component_abs(Y, Z, lat::COMP_MAJOR);
                     });
        return r;
    }

    // The speeds in text, each once: those that are closer than 1e-6 of their size are one
    static std::string speed_list(std::vector<double> at) {
        std::sort(at.begin(), at.end());
        std::string text;
        size_t n = 0;
        for (size_t k = 0; k < at.size(); ++k) {
            if (k > 0 && at[k] - at[k - 1] <= 1e-6 * at[k]) continue;
            if (++n == 7) return text + " and others";
            text += (text.empty() ? "" : ", ") + rpm_text(at[k]);
        }
        return text;
    }

    // a warning on resonances without damping, at which the response has no limit
    void no_limit(const std::string& name, const std::vector<double>& at) {
        if (!at.empty())
            log("  warning: %s: the model has no damping for the resonance at %s; the response has no limit there, and "
                "its values near this speed depend on the speeds of the list (give the model a @DAMPING)\n",
                name.c_str(), speed_list(at).c_str());
    }

    // A warning if a peak of a curve over the speeds of the analysis is much higher than its values at the speeds. The
    // curves: each output of each response. solve: a response at any speed; value: an output at point k of a response
    void narrow_peaks(const LatAnalysis& a, const std::vector<const lat::Response*>& responses, size_t outputs,
                      const std::function<lat::Response(double, size_t)>& solve,
                      const std::function<double(const lat::Response&, size_t, int)>& response_value) {
        for (size_t i = 1; i < a.speeds.size(); ++i)
            if (!(a.speeds[i] > a.speeds[i - 1])) return;
        std::vector<std::vector<double>> curves;
        for (const lat::Response* r : responses)
            for (size_t io = 0; io < outputs; ++io) {
                curves.emplace_back(a.speeds.size());
                for (size_t k = 0; k < a.speeds.size(); ++k) curves.back()[k] = response_value(*r, io, int(k));
            }
        const auto value = [&](size_t io, double x) {
            const auto one = [&](double v) { return solve(v, io / outputs); };
            return response_value(lat::response_near(one, x), io % outputs, 0);
        };
        std::vector<std::vector<lat::Resonance>> narrow;
        std::vector<double> undamped;
        for (size_t ir = 0; ir < responses.size(); ++ir) {
            narrow.push_back(
                lat::narrow_resonances(*responses[ir], [&](double x) { return solve(x, ir); }, opt.threads));
            for (const lat::Resonance& q : narrow.back())
                if (q.undamped()) undamped.push_back(q.speed);
        }
        // the peaks that three points of the list do not show well: of the curves with a peak at the same speed the
        // one whose neighbors are lowest
        std::map<int, std::pair<double, size_t>> sharp;
        for (size_t io = 0; io < curves.size(); ++io)
            for (int k : lat::find_peaks(curves[io], PEAK_PROMINENCE)) {
                const std::vector<double>& y = curves[io];
                if (k < 1 || k + 1 >= int(y.size())) continue;
                const double beside = std::max(y[size_t(k) - 1], y[size_t(k) + 1]) / y[size_t(k)];
                if (beside > 0.8 && lat::peak_height(a.speeds, y, k) < 1.05) continue;
                const auto known = sharp.find(k);
                if (known == sharp.end() || beside < known->second.first) sharp[k] = {beside, io};
            }
        double height = 1.0, at = 0.0;
        for (const auto& p : sharp) {
            const size_t k = size_t(p.first), io = p.second.second;
            const double left = a.speeds[k - 1], right = a.speeds[k + 1];
            if (std::any_of(undamped.begin(), undamped.end(), [&](double v) { return v > left && v < right; }))
                continue;
            const double x = lat::brent_minimum([&](double v) { return -value(io, v); }, left, right,
                                                1e-4 * (right - left));
            const double h = value(io, x) / curves[io][k];
            if (h > height) height = h, at = a.speeds[k];
        }
        // resonances between two speeds, also those that are no local maximum of the list
        for (size_t ir = 0; ir < responses.size(); ++ir)
            for (const lat::Resonance& q : narrow[ir])
                for (size_t io = 0; io < outputs && !q.undamped(); ++io) {
                    const std::vector<double>& y = curves[ir * outputs + io];
                    const double v = response_value(q.at, io, 0), beside = std::max(y[size_t(q.k)], y[size_t(q.k) + 1]);
                    if (v > height * beside && v >= PEAK_PROMINENCE * *std::max_element(y.begin(), y.end()))
                        height = v / beside, at = q.speed;
                }
        if (height > 1.05)
            log("  warning: %s: the peak near %s is narrow for the steps between the speeds; it is %s than the values "
                "of the list show (use @REFINE_PEAKS {YES})\n",
                a.name.c_str(), rpm_text(at).c_str(),
                height < 3.0 ? ("approximately " + fmt_g(std::round(100.0 * (height - 1.0))) + " % higher").c_str()
                             : "much higher");
        no_limit(a.name, undamped);
    }

    // the peaks of the responses of bowed rotors at the speeds of the analysis: further speeds or a warning
    void bowed_refinement(const lat::System& s, const LatDeck& d, const LatAnalysis& a,
                          const std::vector<ThermalRun*>& runs) {
        if (a.refine_peaks) {
            std::vector<double> all = a.speeds, undamped;
            for (const ThermalRun* r : runs) {
                const std::vector<double> more =
                    bowed_peaks(s, d.thermal.body, *r, a.thermal.bow_phase, a.unbalances, PEAK_PROMINENCE, &undamped);
                all.insert(all.end(), more.begin(), more.end());
            }
            std::sort(all.begin(), all.end());
            all.erase(std::unique(all.begin(), all.end()), all.end());
            log("  %zu further speeds at the peaks\n", all.size() - a.speeds.size());
            no_limit(a.name, undamped);
            for (ThermalRun* r : runs)
                bowed_response(s, d.thermal.body, *r, r->t_restart, a.thermal.bow_phase, all, a.unbalances);
            return;
        }
        std::vector<const lat::Response*> responses;
        for (const ThermalRun* r : runs) responses.push_back(&r->response);
        narrow_peaks(a, responses, 1, [&](double x, size_t i) {
            return lat::bow_response(s, {x}, runs[i]->f_restart, a.thermal.bow_phase, a.unbalances);
        }, [&](const lat::Response& q, size_t, int k) { return bowed_amplitude(s, d.thermal.body, q, k); });
    }

    // response of unbalances whose forces have several frequencies: one file per frequency and the sum
    void component_files(const lat::System& s, LatAnalysis a, const std::vector<lat::Output>& outs) {
        if (a.refine_peaks) {  // the same speeds for all components
            std::vector<double> more, undamped;
            for (const std::vector<int>& set : a.components) {
                const lat::Response r = lat::unbalance_response(s, a.speeds, set, nullptr, opt.threads);
                const std::vector<double> x =
                    lat::peak_speeds(s, r, set, outs, PEAK_PROMINENCE, 1e-7 * a.speeds.back(), opt.threads, &undamped);
                more.insert(more.end(), x.begin(), x.end());
            }
            log("  %zu further speeds at the peaks\n", more.size());
            no_limit(a.name, undamped);
            a.speeds.insert(a.speeds.end(), more.begin(), more.end());
            std::sort(a.speeds.begin(), a.speeds.end());
            a.speeds.erase(std::unique(a.speeds.begin(), a.speeds.end()), a.speeds.end());
            a.refine_peaks = false;
        }
        std::vector<lat::Response> rs;
        const lat::Progress done = progress();
        const double n = double(a.components.size());
        for (size_t c = 0; c < a.components.size(); ++c) {
            log("  component of the spin speed of %s, %zu unbalances\n", a.component_names[c].c_str(),
                a.components[c].size());
            rs.push_back(unbalance(s, a, a.components[c], outs, part(done, c / n, (c + 1) / n)));
            response_file(a, rs.back(), outs, a.name + "_1x_" + a.component_names[c]);
        }
        std::vector<std::string> cols = {"speed"};
        for (const lat::Output& o : outs)
            for (const char* c : {".largest", ".rms"}) cols.push_back(o.label + c);
        Csv* f = file(a.name + "_total", cols);
        for (size_t k = 0; k < a.speeds.size(); ++k) {
            std::vector<std::string> cells = {g17(a.speeds[k])};
            for (const lat::Output& o : outs) {
                std::vector<std::pair<cplx, cplx>> yz(rs.size());
                for (size_t c = 0; c < rs.size(); ++c) lat::output_yz(rs[c], o, int(k), yz[c].first, yz[c].second);
                double largest, rms;
                lat::combine_components(yz, largest, rms);
                put(cells, {largest, rms});
            }
            row(f, cells);
        }
    }

    void response_file(const LatAnalysis& a, const lat::Response& r, const std::vector<lat::Output>& outs,
                       const std::string& name = std::string()) {
        std::vector<std::string> cols = {"speed", "frequency"};
        for (const lat::Output& o : outs)
            for (const char* c : {".y_re", ".y_im", ".z_re", ".z_im", ".major", ".minor"}) cols.push_back(o.label + c);
        Csv* f = file(name.empty() ? a.name : name, cols);
        for (size_t k = 0; k < r.w.size(); ++k) {
            std::vector<std::string> cells;
            put(cells, {r.speed[k], r.w[k]});
            for (const lat::Output& o : outs) {
                cplx Y, Z;
                lat::output_yz(r, o, int(k), Y, Z);
                put(cells, {Y.real(), Y.imag(), Z.real(), Z.imag(), lat::component_abs(Y, Z, lat::COMP_MAJOR),
                            lat::component_abs(Y, Z, lat::COMP_MINOR)});
            }
            row(f, cells);
        }
        log("  %zu points, %zu outputs\n", r.w.size(), outs.size());
    }

    void critical(const lat::System& s, const LatAnalysis& a, const std::vector<lat::Output>& outs) {
        const lat::CriticalResult res =
            lat::critical_speeds(s, a.speeds, a.cases, outs, a.crit, progress(), opt.threads);
        Csv* fc = file(a.name + "_critical_speeds", {"critical_speed", "peak_speeds", "lowest", "highest"});
        log("  critical speeds:");
        for (size_t k = 0; k < res.critical.size(); ++k) {
            std::vector<std::string> cells;
            put(cells, {res.critical[k], double(res.clusters[k].size()), res.clusters[k].front(),
                        res.clusters[k].back()});
            row(fc, cells);
            log(" %s", fmt_g(res.critical[k]).c_str());
        }
        log("%s\n", res.critical.empty() ? " none" : "");
        if (!res.undamped.empty())
            log("  note: %s: the model has no damping for the resonance at %s; the critical speed holds, but the "
                "amplitude there has no limit\n", a.name.c_str(), speed_list(res.undamped).c_str());
        const double gap = a.crit.cluster_gap;
        const auto listed = [&](double speed) {  // within the range of a critical speed
            const double near = gap + 0.5 * a.crit.round_to;
            for (const std::vector<double>& c : res.clusters)
                if (speed >= c.front() - near && speed <= c.back() + near) return true;
            return false;
        };
        std::string between;  // the peaks that the list does not show, one for each speed
        for (size_t k = 0, n = 0; k < res.hidden.size(); ++k) {
            bool known = listed(res.hidden[k].speed);
            for (size_t j = 0; j < k; ++j) known = known || std::fabs(res.hidden[j].speed - res.hidden[k].speed) <= gap;
            if (known || ++n > 6) continue;
            between += (between.empty() ? "" : ", ") + rpm_text(res.hidden[k].speed) + " (" +
                       outs[size_t(res.hidden[k].output)].label + ")";
        }
        if (!between.empty())
            log("  warning: %s: the response has narrow peaks between two speeds of the list, which does not show "
                "them; they are not among the critical speeds (use @REFINE_PEAKS {YES}): %s\n", a.name.c_str(),
                between.c_str());
        // the small peaks away from the critical speeds, one for each speed: the highest of its outputs
        std::vector<lat::CriticalResult::Peak> small;
        for (const lat::CriticalResult::Peak& p : res.small)
            if (!listed(p.speed)) small.push_back(p);
        std::sort(small.begin(), small.end(), [](const auto& p, const auto& q) { return p.speed < q.speed; });
        std::string text;
        for (size_t k = 0, n = 0; k < small.size(); ++n) {
            size_t best = k, e = k + 1;
            const auto share = [&](size_t i) {
                return small[i].amplitude / res.maxima[size_t(small[i].icase)][size_t(small[i].output)];
            };
            for (; e < small.size() && small[e].speed - small[e - 1].speed <= gap; ++e)
                if (share(e) > share(best)) best = e;
            if (n == 6) {
                text += " and others";
                break;
            }
            text += (text.empty() ? "" : ", ") + rpm_text(small[best].speed) + " (" +
                    outs[size_t(small[best].output)].label + ")";
            k = e;
        }
        if (!text.empty())
            log("  warning: %s: the response has further, small peaks, which are not among the critical speeds because "
                "their prominence is below %s of the largest value (@PROMINENCE): %s\n", a.name.c_str(),
                fmt_g(a.crit.prominence).c_str(), text.c_str());
        std::vector<std::string> pc = {"case", "output", "speed", "amplitude"};
        if (a.crit.refine) pc.insert(pc.end(), {"refined_speed", "refined_amplitude"});
        Csv* fp = file(a.name + "_peaks", pc);
        for (const lat::CriticalResult::Peak& p : res.peaks) {
            std::vector<std::string> cells = {a.cases[p.icase].name, outs[p.output].label, g17(p.speed),
                                              g17(p.amplitude)};
            if (a.crit.refine) cells.insert(cells.end(), {g17(p.refined), g17(p.refined_amplitude)});
            row(fp, cells);
        }
        Csv* fx = file(a.name + "_maxima", {"case", "output", "maximum"});
        for (size_t ic = 0; ic < a.cases.size(); ++ic)
            for (size_t io = 0; io < outs.size(); ++io)
                row(fx, {a.cases[ic].name, outs[io].label, g17(res.maxima[ic][io])});
        log("  %zu cases, %zu outputs, %zu peaks\n", a.cases.size(), outs.size(), res.peaks.size());
    }

    // ---------------------------------------------------------------------------------------------- run-ups
    static std::string cell(double v) { return std::isnan(v) ? std::string("nan") : g17(v); }

    // The progress of an analysis on the console: the percentage that is done, at most every half second.
    lat::Progress progress() const {
        struct State {
            int percent = 0;
            std::chrono::steady_clock::time_point t = std::chrono::steady_clock::now();
        };
        auto last = std::make_shared<State>();
        Log* lg = &log;
        return [last, lg](double f) {
            const int percent = int(std::floor(100.0 * f + 1e-9));
            if (percent <= last->percent || percent >= 100) return;
            const auto now = std::chrono::steady_clock::now();
            if (now - last->t < std::chrono::milliseconds(500)) return;
            last->t = now;
            last->percent = percent;
            lg->console("  %d %%\n", percent);
        };
    }

    // The progress of a part that takes an analysis from the fraction a to the fraction b.
    static lat::Progress part(const lat::Progress& whole, double a, double b) {
        return [whole, a, b](double f) { whole(a + (b - a) * f); };
    }

    void record_files(const LatAnalysis& a, const lat::Records& r) {
        if (a.history_every > 0) {
            std::vector<std::string> cols = {"time", "speed", "angle"};
            for (const std::string& b : r.body) cols.push_back("angle." + b);
            for (size_t j = 0; j < r.label.size(); ++j) {
                if (r.role[j] == lat::Records::VECTOR) {
                    cols.push_back(r.label[j] + ".y");
                    cols.push_back(r.label[j] + ".z");
                } else {
                    cols.push_back(r.label[j]);
                }
            }
            Csv* f = file(a.name + "_history", cols);
            for (int k = 0; f && k < r.samples(); k += a.history_every) {
                std::vector<std::string> cells;
                put(cells, {r.t[k], r.speed[k], r.angle[k]});
                for (size_t b = 0; b < r.body.size(); ++b) cells.push_back(g17(r.body_angle[b][k]));
                for (size_t j = 0; j < r.label.size(); ++j) {
                    cells.push_back(g17(r.x(k, j).real()));
                    if (r.role[j] == lat::Records::VECTOR) cells.push_back(g17(r.x(k, j).imag()));
                }
                row(f, cells);
            }
        }
        const lat::Curves c = lat::summarize(r, a.curves);
        std::vector<std::string> cols = {"speed", "speed_from", "speed_to"};
        cols.insert(cols.end(), c.name.begin(), c.name.end());
        Csv* f = file(a.name + "_curves", cols);
        for (int k = 0; f && k + 1 < int(c.edges.size()); ++k) {
            std::vector<std::string> cells;
            put(cells, {0.5 * (c.edges[k] + c.edges[k + 1]), c.edges[k], c.edges[k + 1]});
            for (int j = 0; j < int(c.name.size()); ++j) cells.push_back(cell(c.y(k, j)));
            row(f, cells);
        }
        log("  %d samples of %zu records; curves in %zu speed bins of %s\n", r.samples(), r.label.size(),
            c.edges.size() - 1, fmt_g(a.curves.bin).c_str());
    }

    // Size of the time step of a run-up against its fastest excitation: the steps in one period of the unbalance
    // force at the highest speed of the run. The trapezoidal rule gives a force of the frequency w the response of the
    // model at the frequency (2 / dt) tan(w dt / 2), so that a resonance at the frequency w appears at the lower speed
    // (2 / dt) atan(w dt / 2).
    void step_note(const lat::System& s, const LatAnalysis& a) {
        const double T = std::isnan(a.end) ? a.profile.end() : a.end;
        double om, al, phi;
        a.profile.at(T, om, al, phi);
        double top = std::fabs(om), ratio = 0.0;
        for (size_t i = 0; i < a.profile.t.size(); ++i)
            if (a.profile.t[i] <= T) top = std::max(top, std::fabs(a.profile.speed[i]));
        for (int i : a.unbalances) {
            const int b = s.body(s.model.unbalances[i].at.body);
            if (s.body_table[b].empty()) ratio = std::max(ratio, std::fabs(s.body_spin[b]));
        }
        double x = 0.5 * ratio * top * a.nonlinear.dt;
        if (!s.table_bodies.empty()) {  // bodies with a spin table: their own highest speed
            const lat::BodyMotion motion(s, a.profile);
            for (int i : a.unbalances) {
                const int b = s.body(s.model.unbalances[i].at.body);
                if (!s.body_table[b].empty()) x = std::max(x, 0.5 * motion.top(b, T, top) * a.nonlinear.dt);
            }
        }
        if (!(x > 0.0)) return;
        log("  time step: %.3g steps per period of the unbalance force at the highest speed; a resonance at that "
            "frequency appears %.3g %% lower in speed\n", kPi / x, 100.0 * (1.0 - std::atan(x) / x));
    }

    void runup(const lat::System& s, const LatAnalysis& a, const std::vector<lat::Output>& outs) {
        lat::RunupOptions ro;
        ro.dt = a.nonlinear.dt;
        ro.every = a.nonlinear.every;
        ro.T = a.end;
        ro.angle_bodies = a.nonlinear.angle_bodies;
        const lat::Records r = lat::runup(s, a.profile, a.unbalances, outs, ro, progress());
        const long steps = long(r.samples() - 1) * ro.every;
        log("  %ld steps of %s to the time %s, %d unknowns\n", steps, fmt_g(ro.dt).c_str(), fmt_g(r.t.back()).c_str(),
            s.n);
        step_note(s, a);
        record_files(a, r);
        Csv* f = file(a.name + "_run", {"steps", "samples", "time_step", "unknowns"});
        std::vector<std::string> cells;
        put(cells, {double(steps), double(r.samples()), ro.dt, double(s.n)});
        row(f, cells);
    }

    void nonlinear_runup(const lat::Model& model, const LatAnalysis& a) {
        const lat::NonlinearModel nm(model, a.unbalances, a.unbalance_scale, a.nonlinear);
        const lat::System& s = *nm.sys;
        log("  %d of %d unknowns: %d modes below %s rad/s and %d static deflections; %d links with a law\n", nm.nr,
            s.n, nm.n_modes, fmt_g(a.nonlinear.w_cut).c_str(), nm.nr - nm.n_modes, nm.m);
        if (a.nonlinear.reduction != lat::NonlinearOptions::FULL)
            log("  highest frequency of the reduced model %s rad/s\n",
                fmt_g(std::sqrt(std::max(nm.Kr.diagonal().maxCoeff(), 0.0))).c_str());
        for (const std::string& note : nm.notes) log("  note: %s\n", note.c_str());
        Eigen::VectorXd q0;
        if (a.start_static) {
            const lat::NonlinearModel::Static st = nm.static_state();
            q0 = st.q;
            Csv* f = file(a.name + "_static", {"link", "y", "z", "force_y", "force_z", "contact_force",
                                              "eccentricity"});
            for (int j = 0; j < nm.m; ++j) {
                const double ecc = nm.eccentricity(j, st.x[2 * j], st.x[2 * j + 1]);
                row(f, {model.links[nm.nl_links[j]].name, g17(st.x[2 * j]), g17(st.x[2 * j + 1]), g17(st.f(j, 0)),
                        g17(st.f(j, 1)), g17(st.f(j, 2)), cell(ecc)});
                if (!std::isnan(ecc))
                    log("  at rest: %s at the eccentricity ratio %s, contact force %s\n",
                        model.links[nm.nl_links[j]].name.c_str(), fmt_g(ecc).c_str(), fmt_g(st.f(j, 2)).c_str());
            }
        }
        const lat::NonlinearResult res =
            nm.run(a.profile, a.end, false, a.start_static ? &q0 : nullptr, nullptr, progress());
        log("  %ld steps of %s to the time %s\n", res.nstep, fmt_g(a.nonlinear.dt).c_str(),
            fmt_g(res.t.back()).c_str());
        step_note(s, a);
        log("  Newton iterations per step at most %d; steps without convergence %d", res.nit_max, res.nfail);
        if (res.nfail > 0) log(" (largest residual %s)", fmt_g(res.newton_residual_fail_max).c_str());
        log("\n  energy balance: residual %s of the largest work%s\n", fmt_g(res.energy_residual).c_str(),
            res.energy_exact ? "" : " (approximate check)");
        if (res.nfail > 0)
            log("  warning: %s: Newton's method did not converge in %d steps\n", a.name.c_str(), res.nfail);
        record_files(a, nm.records(res, a.outputs.empty() ? nm.default_outputs() : a.outputs));
        Csv* f = file(a.name + "_run", {"steps", "samples", "time_step", "unknowns", "reduced_unknowns", "modes",
                                       "newton_iterations_max", "newton_failures", "newton_residual_max",
                                       "energy_residual", "energy_exact"});
        std::vector<std::string> cells;
        put(cells, {double(res.nstep), double(res.t.size()), a.nonlinear.dt, double(s.n), double(nm.nr),
                    double(nm.n_modes), double(res.nit_max), double(res.nfail), res.newton_residual_fail_max,
                    res.energy_residual, res.energy_exact ? 1.0 : 0.0});
        row(f, cells);
    }

    void thermal_bow(const lat::System& s, const LatDeck& d, const LatAnalysis& a,
                     const std::vector<lat::Output>& outs) {
        const bool regions = !d.thermal.regions.empty() || !d.thermal.cavities.empty();
        const int form = !regions ? -1 : a.thermal.form >= 0 ? a.thermal.form : study_forms(d.thermal)[0];
        if (regions) log("  films of the regions for the flow form %s\n", study_form_name(form));
        ThermalRun r =
            regions ? run_thermal(s, study_deck(d.thermal, form, a.thermal.point), a.thermal, a.speeds, a.unbalances,
                                  progress())
                    : run_thermal(s, d.thermal, a.thermal, a.speeds, a.unbalances, progress());
        if (r.has_runup) bowed_refinement(s, d, a, {&r});
        const int nt = int(r.t.size()), ne = int(r.kap.cols()), nn = int(r.W.cols());
        if (a.thermal.steady)
            log("  steady state of %d rotor points with the harmonics 0 to %d\n", r.nrot, r.nharm);
        else
            log("  %d steps of %s to the time %s, %d rotor points with the harmonics 0 to %d\n", r.steps,
                fmt_g(a.thermal.dt).c_str(), fmt_g(r.t.back()).c_str(), r.nrot, r.nharm);
        log("  largest bow %s at x = %s and the time %s; largest top-to-bottom difference %s\n",
            fmt_g(r.peak_max).c_str(), fmt_g(r.x_peak_max).c_str(), fmt_g(r.t_peak).c_str(), fmt_g(r.dT_max).c_str());
        {
            std::vector<std::string> cols = {"time", "mean_temperature", "top_bottom_max", "bow_peak", "bow_peak_x",
                                             "unbalance"};
            for (const std::string& nm : r.node_names) cols.push_back("node." + nm);
            Csv* f = file(a.name + "_history", cols);
            for (int k = 0; k < nt; ++k) {
                std::vector<std::string> cells;
                put(cells, {r.t[k], r.T_mean[k], ne ? r.dT.row(k).cwiseAbs().maxCoeff() : 0.0, r.peak[k], r.x_peak[k],
                            r.unbalance[k]});
                for (int j = 0; j < int(r.node_names.size()); ++j) cells.push_back(g17(r.node_T(k, j)));
                row(f, cells);
            }
        }
        {
            Csv* f = file(a.name + "_elements", {"time", "element", "x0", "x1", "curvature", "top_bottom"});
            for (int k = 0; k < nt; ++k)
                for (int e = 0; e < ne; ++e) {
                    std::vector<std::string> cells;
                    put(cells, {r.t[k], double(e + 1), r.xs[e], r.xs[e + 1], r.kap(k, e), r.dT(k, e)});
                    row(f, cells);
                }
        }
        {
            Csv* f = file(a.name + "_bow", {"time", "x", "bow"});
            for (int k = 0; k < nt; ++k)
                for (int i = 0; i < nn; ++i) {
                    std::vector<std::string> cells;
                    put(cells, {r.t[k], r.xs[i], r.W(k, i)});
                    row(f, cells);
                }
        }
        {
            Csv* f = file(a.name + "_summary", {"bow_peak", "time", "x", "unbalance", "top_bottom_max"});
            std::vector<std::string> cells;
            put(cells, {r.peak_max, r.t_peak, r.x_peak_max, r.unbalance_peak, r.dT_max});
            row(f, cells);
        }
        if (!r.margins.empty()) {
            Csv* f = file(a.name + "_margins", {"clearance_name", "x", "clearance", "bow", "time", "margin", "ratio"});
            for (const ThermalRun::MarginRow& mr : r.margins) {
                row(f, {mr.name, g17(mr.x), g17(mr.clearance), g17(mr.bow), g17(mr.t), g17(mr.margin), g17(mr.ratio)});
                log("  clearance %s: bow %s of %s (ratio %s)\n", mr.name.c_str(), fmt_g(mr.bow).c_str(),
                    fmt_g(mr.clearance).c_str(), fmt_g(mr.ratio).c_str());
            }
        }
        if (!r.field_t.empty()) {
            std::vector<std::string> cols = {"time", "x", "r"};
            for (int n = 0; n <= r.nharm; ++n) cols.push_back("T" + std::to_string(n));
            Csv* f = file(a.name + "_field", cols);
            for (size_t k = 0; k < r.field_t.size(); ++k)
                for (int i = 0; i < r.nrot; ++i) {
                    std::vector<std::string> cells;
                    put(cells, {r.field_t[k], r.field_xr(i, 0), r.field_xr(i, 1)});
                    for (int n = 0; n <= r.nharm; ++n) cells.push_back(g17(r.field_u[k](n * r.nrot + i)));
                    row(f, cells);
                }
        }
        if (r.has_runup) {
            std::vector<std::string> cols = {"speed", "frequency", "amplitude_max", "amplitude_max_x",
                                             "relative_max"};
            std::vector<int> at;  // node of the shaft nearest to each clearance
            for (const lat::Clearance& c : a.thermal.clearances) {
                int j = 0;
                for (int i = 1; i < nn; ++i)
                    if (std::fabs(r.xs[i] - c.x) < std::fabs(r.xs[j] - c.x)) j = i;
                at.push_back(j);
                cols.push_back("amplitude." + c.name);
            }
            Csv* f = file(a.name + "_runup", cols);
            double env = 0.0, env_speed = 0.0;
            for (size_t k = 0; k < r.response.speed.size(); ++k) {
                int j = 0;
                const double amax = r.amp.row(k).maxCoeff(&j);
                std::vector<std::string> cells;
                put(cells, {r.response.speed[k], r.response.w[k], amax, r.xs[j], r.amp_rel.row(k).maxCoeff()});
                for (int i : at) cells.push_back(g17(r.amp(k, i)));
                row(f, cells);
                if (amax > env) {
                    env = amax;
                    env_speed = r.response.speed[k];
                }
            }
            log("  bowed rotor at the time %s: bow %s, largest amplitude %s at the speed %s\n",
                fmt_g(r.t_restart).c_str(), fmt_g(r.bow_restart).c_str(), fmt_g(env).c_str(),
                fmt_g(env_speed).c_str());
            row(file(a.name + "_restart", {"time", "bow", "amplitude_max", "speed"}),
                {g17(r.t_restart), g17(r.bow_restart), g17(env), g17(env_speed)});
            response_file(a, r.response, outs);
        }
    }

    // study of the thermal bow over the flow forms and the ranges of the inputs of the film regions. Result files:
    //   <name>_runs.csv         one row per run: form, label, largest bow with its time and station, equivalent
    //                           unbalance, largest top-to-bottom difference, positions of the inputs
    //   <name>_ranges.csv       low end, value and high end of every input of every region for each form
    //   <name>_band.csv         per stored time: range of the bow over all runs; per form the center run, the range
    //                           over the runs of the form, and the top-to-bottom difference and the mean temperature
    //                           of the center run
    //   <name>_sensitivity.csv  per form and input: largest bow and its time at the two ends of the input
    //   <name>_margins.csv      per run and clearance: largest bow at that station and the remaining clearance
    //   <name>_bow.csv          bow line at the time of the largest bow: the runs LOWER and UPPER (smallest and
    //                           largest bow of the study) and the center run of each form
    //   <name>_elements.csv     top-to-bottom difference of the beam elements at that time, UPPER and the centers
    //   <name>_nodes.csv        temperatures of the lumped nodes of the center runs
    //   <name>_summary.csv      range of the largest bow, of its time and of the equivalent unbalance
    //   <name>_runup.csv        with speeds: response of the bowed rotor of UPPER and of the centers
    //   <name>_restart.csv      with speeds: the bow of these runs at the restart time and their largest amplitude
    //   <name>.csv              with speeds: the outputs of the response of UPPER
    //   <name>_samples.csv      with samples: form, largest bow and its time, position of every sampled input, and
    //                           the columns of the sample in [0, 1) that chose the form and that no run uses
    //   <name>_statistics.csv   with samples: rank correlation and share of the variance of every column
    //   <name>_percentiles.csv  with samples: percentiles of the largest bow
    void thermal_study(const lat::System& s, const LatDeck& d, const LatAnalysis& a,
                       const std::vector<lat::Output>& outs) {
        const ThermalDeck& t = d.thermal;
        Log* lg = &log;
        StudyResult res = run_study(s, t, a.thermal, a.study, a.speeds, a.unbalances, opt.threads,
                                    [lg](int done, int total) { lg->console("  run %d of %d\n", done, total); });
        if (res.has_runup) {
            std::vector<ThermalRun*> bowed;
            for (int i : res.runup_runs) bowed.push_back(&res.runs[i].r);
            bowed_refinement(s, d, a, bowed);
        }
        const int nf = int(res.forms.size()), ni = int(res.inputs.size()), nr = int(res.runs.size());
        const ThermalRun& lo = res.runs[res.i_low].r;
        const ThermalRun& up = res.runs[res.i_high].r;
        const ThermalRun& first = res.runs[0].r;
        const int nt = int(first.t.size()), ne = int(first.kap.cols()), nn = int(first.W.cols());
        auto form_index = [&](int form) {
            return int(std::find(res.forms.begin(), res.forms.end(), form) - res.forms.begin());
        };
        std::vector<std::string> fname;
        for (int f : res.forms) fname.push_back(study_form_name(f));
        std::string list;
        for (int k : res.inputs) list += std::string(list.empty() ? "" : ", ") + study_input_name(k);
        log("  %d runs of %d steps of %s to the time %s, %d rotor points; flow forms %s\n", nr, first.steps,
            fmt_g(a.thermal.dt).c_str(), fmt_g(first.t.back()).c_str(), first.nrot, name_list(fname).c_str());
        if (ni > 0) log("  inputs with a range: %s\n", list.c_str());
        log("  largest bow %s to %s (runs %s %s and %s %s), at the times %s to %s\n", fmt_g(lo.peak_max).c_str(),
            fmt_g(up.peak_max).c_str(), study_form_name(res.runs[res.i_low].form), res.runs[res.i_low].label.c_str(),
            study_form_name(res.runs[res.i_high].form), res.runs[res.i_high].label.c_str(),
            fmt_g(res.t_peak_min).c_str(), fmt_g(res.t_peak_max).c_str());
        for (int f = 0; f < nf; ++f) {
            const ThermalRun& c = res.runs[res.center[f]].r;
            log("  %s: center run %s at x = %s and the time %s (range %s to %s); top-to-bottom difference %s\n",
                fname[f].c_str(), fmt_g(c.peak_max).c_str(), fmt_g(c.x_peak_max).c_str(), fmt_g(c.t_peak).c_str(),
                fmt_g(res.form_low[f].maxCoeff()).c_str(), fmt_g(res.form_high[f].maxCoeff()).c_str(),
                fmt_g(c.dT_max).c_str());
        }
        for (const ThermalRun::MarginRow& mr : up.margins)
            log("  clearance %s: bow of the run with the largest bow %s of %s (ratio %s)\n", mr.name.c_str(),
                fmt_g(mr.bow).c_str(), fmt_g(mr.clearance).c_str(), fmt_g(mr.ratio).c_str());
        for (const std::string& w : study_warnings(t)) log("  note: %s\n", w.c_str());
        {
            std::vector<std::string> cols = {"run", "form", "label", "bow_peak", "time", "x", "unbalance",
                                             "top_bottom_max"};
            for (int k : res.inputs) cols.push_back(std::string("u.") + study_input_name(k));
            Csv* f = file(a.name + "_runs", cols);
            for (int i = 0; i < nr; ++i) {
                const StudyRun& run = res.runs[i];
                std::vector<std::string> cells = {std::to_string(i + 1), study_form_name(run.form), run.label};
                put(cells, {run.r.peak_max, run.r.t_peak, run.r.x_peak_max, run.r.unbalance_peak, run.r.dT_max});
                for (int k : res.inputs) cells.push_back(g17(run.u[k]));
                row(f, cells);
            }
        }
        {
            Csv* f = file(a.name + "_ranges", {"region", "form", "input", "low", "value", "high"});
            for (int form : res.forms) {
                for (const ThermalRegion& r : t.regions) {
                    const StudyRanges b = region_ranges(r, form);
                    for (int k = 0; k < N_STUDY_INPUTS; ++k)
                        if (b[k].on)
                            row(f, {r.name, study_form_name(form), study_input_name(k), g17(b[k].low),
                                    g17(b[k].value), g17(b[k].high)});
                }
                for (const ThermalCavity& c : t.cavities) {
                    const StudyRange b = cavity_range(c);
                    row(f, {c.name, study_form_name(form), study_input_name(IN_CAVITY_EMISSIVITY), g17(b.low),
                            g17(b.value), g17(b.high)});
                }
            }
        }
        {
            std::vector<std::string> cols = {"time", "band_low", "band_high"};
            for (const std::string& fn : fname)
                for (const char* q : {"center", "low", "high", "top_bottom", "mean_temperature"})
                    cols.push_back(fn + "." + q);
            Csv* f = file(a.name + "_band", cols);
            for (int k = 0; k < nt; ++k) {
                std::vector<std::string> cells;
                put(cells, {first.t[k], res.band_low(k), res.band_high(k)});
                for (int j = 0; j < nf; ++j) {
                    const ThermalRun& c = res.runs[res.center[j]].r;
                    put(cells, {c.peak[k], res.form_low[j](k), res.form_high[j](k),
                                ne ? c.dT.row(k).cwiseAbs().maxCoeff() : 0.0, c.T_mean[k]});
                }
                row(f, cells);
            }
        }
        if (ni > 0) {
            Csv* f = file(a.name + "_sensitivity", {"form", "input", "bow_low", "bow_high", "time_low", "time_high"});
            for (int j = 0; j < nf; ++j)
                for (int i = 0; i < ni; ++i) {
                    const ThermalRun& r0 = res.runs[res.single[j][i][0]].r;
                    const ThermalRun& r1 = res.runs[res.single[j][i][1]].r;
                    row(f, {fname[j], study_input_name(res.inputs[i]), g17(r0.peak_max), g17(r1.peak_max),
                            g17(r0.t_peak), g17(r1.t_peak)});
                }
        }
        if (!a.thermal.clearances.empty()) {
            Csv* f = file(a.name + "_margins", {"run", "form", "label", "clearance_name", "x", "clearance", "bow",
                                                "time", "margin", "ratio"});
            for (int i = 0; i < nr; ++i)
                for (const ThermalRun::MarginRow& mr : res.runs[i].r.margins)
                    row(f, {std::to_string(i + 1), study_form_name(res.runs[i].form), res.runs[i].label, mr.name,
                            g17(mr.x), g17(mr.clearance), g17(mr.bow), g17(mr.t), g17(mr.margin), g17(mr.ratio)});
        }
        {
            std::vector<std::string> cols = {"x", "LOWER", "UPPER"};
            for (const std::string& fn : fname) cols.push_back(fn + ".CENTER");
            Csv* f = file(a.name + "_bow", cols);
            for (int i = 0; i < nn; ++i) {
                std::vector<std::string> cells;
                put(cells, {first.xs[i], lo.W(lo.i_peak, i), up.W(up.i_peak, i)});
                for (int j = 0; j < nf; ++j) {
                    const ThermalRun& c = res.runs[res.center[j]].r;
                    cells.push_back(g17(c.W(c.i_peak, i)));
                }
                row(f, cells);
            }
        }
        {
            std::vector<std::string> cols = {"element", "x0", "x1", "UPPER"};
            for (const std::string& fn : fname) cols.push_back(fn + ".CENTER");
            Csv* f = file(a.name + "_elements", cols);
            for (int e = 0; e < ne; ++e) {
                std::vector<std::string> cells;
                put(cells, {double(e + 1), first.xs[e], first.xs[e + 1], up.dT(up.i_peak, e)});
                for (int j = 0; j < nf; ++j) {
                    const ThermalRun& c = res.runs[res.center[j]].r;
                    cells.push_back(g17(c.dT(c.i_peak, e)));
                }
                row(f, cells);
            }
        }
        {
            std::vector<std::string> cols = {"time"};
            for (int j = 0; j < nf; ++j)
                for (const std::string& nm : res.runs[res.center[j]].r.node_names) cols.push_back(fname[j] + "." + nm);
            Csv* f = file(a.name + "_nodes", cols);
            for (int k = 0; k < nt; ++k) {
                std::vector<std::string> cells = {g17(first.t[k])};
                for (int j = 0; j < nf; ++j) {
                    const ThermalRun& c = res.runs[res.center[j]].r;
                    for (int i = 0; i < int(c.node_names.size()); ++i) cells.push_back(g17(c.node_T(k, i)));
                }
                row(f, cells);
            }
        }
        {
            Csv* f = file(a.name + "_summary", {"runs", "run_low", "run_high", "bow_low", "bow_high", "time_min",
                                                "time_max", "unbalance_low", "unbalance_high"});
            std::vector<std::string> cells;
            put(cells, {double(nr), double(res.i_low + 1), double(res.i_high + 1), lo.peak_max, up.peak_max,
                        res.t_peak_min, res.t_peak_max, lo.unbalance_peak, up.unbalance_peak});
            row(f, cells);
        }
        if (res.has_runup) {
            std::vector<std::string> labels;
            for (int i : res.runup_runs)
                labels.push_back(i == res.runup_runs[0] ? std::string("UPPER")
                                                        : fname[form_index(res.runs[i].form)] + ".CENTER");
            std::vector<int> at;  // node of the shaft nearest to each clearance
            for (const lat::Clearance& c : a.thermal.clearances) {
                int j = 0;
                for (int i = 1; i < nn; ++i)
                    if (std::fabs(first.xs[i] - c.x) < std::fabs(first.xs[j] - c.x)) j = i;
                at.push_back(j);
            }
            std::vector<std::string> cols = {"speed", "frequency"};
            for (const std::string& lb : labels) {
                cols.push_back(lb + ".amplitude_max");
                cols.push_back(lb + ".amplitude_max_x");
                cols.push_back(lb + ".relative_max");
                for (const lat::Clearance& c : a.thermal.clearances) cols.push_back(lb + ".amplitude." + c.name);
            }
            Csv* f = file(a.name + "_runup", cols);
            const lat::Response& rs = up.response;
            std::vector<double> env(labels.size(), 0.0), env_speed(labels.size(), 0.0);
            for (size_t k = 0; k < rs.speed.size(); ++k) {
                std::vector<std::string> cells;
                put(cells, {rs.speed[k], rs.w[k]});
                for (size_t q = 0; q < labels.size(); ++q) {
                    const ThermalRun& r = res.runs[res.runup_runs[q]].r;
                    int j = 0;
                    const double amax = r.amp.row(k).maxCoeff(&j);
                    put(cells, {amax, r.xs[j], r.amp_rel.row(k).maxCoeff()});
                    for (int i : at) cells.push_back(g17(r.amp(k, i)));
                    if (amax > env[q]) {
                        env[q] = amax;
                        env_speed[q] = rs.speed[k];
                    }
                }
                row(f, cells);
            }
            Csv* fr = file(a.name + "_restart", {"run", "time", "bow", "amplitude_max", "speed"});
            for (size_t q = 0; q < labels.size(); ++q) {
                const double bow = res.runs[res.runup_runs[q]].r.bow_restart;
                log("  bowed rotor at the time %s, %s: bow %s, largest amplitude %s at the speed %s\n",
                    fmt_g(res.t_restart).c_str(), labels[q].c_str(), fmt_g(bow).c_str(), fmt_g(env[q]).c_str(),
                    fmt_g(env_speed[q]).c_str());
                row(fr, {labels[q], g17(res.t_restart), g17(bow), g17(env[q]), g17(env_speed[q])});
            }
            response_file(a, up.response, outs);
        }
        if (!res.samples.empty()) {
            const int nk = int(res.sample_inputs.size());
            std::vector<std::string> cols = {"sample", "form", "bow_peak", "time"};
            for (int k : res.sample_inputs) cols.push_back(std::string("u.") + study_input_name(k));
            if (nf > 1) cols.push_back("flow_form");
            cols.push_back("dummy");
            Csv* f = file(a.name + "_samples", cols);
            for (size_t i = 0; i < res.samples.size(); ++i) {
                const StudySample& sm = res.samples[i];
                std::vector<std::string> cells = {std::to_string(i + 1), study_form_name(sm.form), g17(sm.peak),
                                                  g17(sm.t_peak)};
                for (int k : res.sample_inputs) cells.push_back(g17(sm.u[k]));
                for (size_t j = nk; j < sm.uu.size(); ++j) cells.push_back(g17(sm.uu[j]));
                row(f, cells);
            }
            Csv* fs = file(a.name + "_statistics", {"input", "spearman_bow", "first_order_bow", "spearman_time",
                                                    "first_order_time"});
            for (const StudyStatistic& st : res.statistics)
                row(fs, {st.name, g17(st.spearman_bow), g17(st.first_order_bow), g17(st.spearman_time),
                         g17(st.first_order_time)});
            Csv* fp = file(a.name + "_percentiles", {"percent", "bow_peak"});
            for (size_t i = 0; i < res.percent.size(); ++i) row(fp, {g17(res.percent[i]), g17(res.percentile[i])});
            log("  %zu samples: largest bow %s to %s, median %s, 5 %% and 95 %% at %s and %s\n", res.samples.size(),
                fmt_g(res.percentile[0]).c_str(), fmt_g(res.percentile[6]).c_str(), fmt_g(res.percentile[3]).c_str(),
                fmt_g(res.percentile[1]).c_str(), fmt_g(res.percentile[5]).c_str());
            for (const StudyStatistic& st : res.statistics)
                log("    %-24s rank correlation %7.3f, share of the variance %6.3f\n", st.name.c_str(),
                    st.spearman_bow, st.first_order_bow);
        }
    }

    // the model as blocks of a multibody deck: file <name>.rdk
    void multibody_deck_file(const lat::System& s, const LatAnalysis& a) {
        std::vector<std::string> notes;
        const std::string text =
            multibody_deck(s, a.mbdeck, "Lateral model written by the analysis " + a.name + " as a multibody model",
                           notes);
        for (const std::string& n : notes) log("  note: %s\n", n.c_str());
        int nbeam = 0;
        for (size_t b = 0; b < s.model.shafts.size(); ++b) nbeam += int(s.body_nodes[b].size()) - 1;
        log("  %d nodes, %d beams of %d elements, %zu rigid bodies, %zu springs\n", s.nnode, nbeam,
            a.mbdeck.subdivisions, s.model.disks.size() + s.model.points.size(), s.model.links.size());
        if (opt.outdir.empty()) return;
        const std::string path = opt.outdir + "/" + a.name + ".rdk";
        std::ofstream f(path, std::ios::binary);
        f << text;
        if (!f) throw Error("cannot write the file '" + path + "'");
        log("  written %s.rdk\n", a.name.c_str());
    }

    // masses, mesh and coefficients of the model
    void model_data(const lat::System& s, const LatDeck& d, const LatAnalysis& a) {
        const lat::Model& md = s.model;
        Csv* fb = file(a.name + "_bodies", {"body", "kind", "role", "speed_ratio", "spin_speed", "nodes", "x0", "x1",
                                            "mass", "center", "transverse_inertia", "polar_inertia", "segment_mass",
                                            "disk_mass"});
        Csv* fn = file(a.name + "_nodes", {"node", "body", "x"});
        Csv* fs = file(a.name + "_segments",
                       {"body", "x0", "x1", "material", "area", "inertia", "polar_inertia", "stiffness_area",
                        "stiffness_inertia", "shear_coefficient", "outer_radius", "inner_radius", "mass"});
        Csv* fd = file(a.name + "_disks", {"disk", "body", "x", "mass", "transverse_inertia", "polar_inertia", "x0",
                                           "x1", "core_radius", "largest_radius"});
        std::vector<std::string> cols = {"link", "body_a", "x_a", "body_b", "x_b", "offset"};
        for (const char* q : {"k", "c"})
            for (int i = 1; i <= 4; ++i)
                for (int j = 1; j <= 4; ++j) cols.push_back(q + std::to_string(i) + std::to_string(j));
        Csv* fl = file(a.name + "_links", cols);
        const double nan = std::numeric_limits<double>::quiet_NaN();
        auto add = [](std::vector<std::string>& cells, std::initializer_list<double> v) {
            for (double x : v) cells.push_back(cell(x));
        };
        for (int i = 0; i < s.nnode; ++i)
            row(fn, {std::to_string(i + 1), s.body_name[s.node_body[i]], g17(s.node_x[i])});
        double total = 0.0;
        for (size_t b = 0; b < s.body_name.size(); ++b) {
            const bool is_shaft = b < md.shafts.size();
            double ms = 0.0, mk = 0.0, center = nan, It = 0.0, Ip = 0.0;
            if (is_shaft) {
                const lat::Shaft& sh = md.shafts[b];
                std::vector<const lat::Segment*> sg;
                for (const lat::Segment& q : sh.segments) sg.push_back(&q);
                std::stable_sort(sg.begin(), sg.end(),
                                 [](const lat::Segment* p, const lat::Segment* q) { return p->x0 < q->x0; });
                double mx = 0.0;
                for (const lat::Segment* q : sg) {
                    const lat::Material& mat = md.materials[q->material];
                    const double mass = mat.rho * q->A * (q->x1 - q->x0);
                    const double J = std::isnan(q->Ip) ? 2.0 * q->I : q->Ip;
                    double ro, ri;
                    lat::equivalent_ring(q->A, q->I, ro, ri);
                    std::vector<std::string> cells = {sh.name, g17(q->x0), g17(q->x1), mat.name};
                    add(cells, {q->A, q->I, J, std::isnan(q->Ak) ? q->A : q->Ak, std::isnan(q->Ik) ? q->I : q->Ik,
                                q->kappa, ro, ri, mass});
                    row(fs, cells);
                    ms += mass;
                    mx += mass * 0.5 * (q->x0 + q->x1);
                    Ip += mat.rho * J * (q->x1 - q->x0);
                }
                for (const lat::Disk& k : md.disks)
                    if (k.at.body == sh.name) mk += k.m, mx += k.m * k.at.x, Ip += k.Ip;
                if (ms + mk > 0.0) center = mx / (ms + mk);
                for (const lat::Segment* q : sg) {
                    const double rho = md.materials[q->material].rho, L = q->x1 - q->x0;
                    const double c = std::isnan(center) ? 0.0 : 0.5 * (q->x0 + q->x1) - center;
                    It += rho * L * (q->I + q->A * (L * L / 12.0 + c * c));
                }
                for (const lat::Disk& k : md.disks)
                    if (k.at.body == sh.name) It += k.It + (k.m > 0.0 ? k.m * std::pow(k.at.x - center, 2) : 0.0);
            } else {
                const lat::PointBody& q = md.points[b - md.shafts.size()];
                ms = q.m, center = q.x, It = q.It, Ip = q.Ip;
            }
            const std::vector<double>& x = s.body_x[b];
            std::vector<std::string> cells = {s.body_name[b], is_shaft ? "SHAFT" : "POINT_BODY", s.body_role[b]};
            add(cells, {s.body_spin[b], s.spin(int(b), a.speed), double(x.size()), x.front(), x.back(), ms + mk, center,
                        It, Ip, is_shaft ? ms : 0.0, mk});
            row(fb, cells);
            log("  %-16s %-10s %3zu nodes, mass %s, center of mass %s\n", s.body_name[b].c_str(),
                is_shaft ? "shaft" : "point body", x.size(), fmt_g(ms + mk).c_str(), fmt_g(center).c_str());
            total += ms + mk;
        }
        for (const lat::Disk& k : md.disks) {
            const lat::GeometryDisk* q = nullptr;
            const auto it = d.geometry.find(k.at.body);
            if (it != d.geometry.end())
                for (const lat::GeometryDisk& x : it->second.disks)
                    if (x.name == k.name) q = &x;
            std::vector<std::string> cells = {k.name, k.at.body};
            add(cells, {k.at.x, k.m, k.It, k.Ip, q ? q->x0 : nan, q ? q->x1 : nan, q ? q->r_core : nan,
                        q ? q->r_peak : nan});
            row(fd, cells);
        }
        for (const lat::Link& l : md.links) {
            const int na = s.node(l.a), nb = l.b.ground() ? -1 : s.node(l.b);
            std::vector<std::string> cells = {l.name, l.a.body, g17(s.node_x[na]), nb < 0 ? "GROUND" : l.b.body,
                                              cell(nb < 0 ? nan : s.node_x[nb]), g17(l.offset)};
            lat::Mat4 K, C;
            l.matrices(a.speed, K, C);
            for (const lat::Mat4* A : {&K, &C})
                for (int i = 0; i < 4; ++i)
                    for (int j = 0; j < 4; ++j) cells.push_back(g17((*A)(i, j)));
            row(fl, cells);
        }
        log("  %d nodes, %zu disks, %zu links, mass of the model %s\n", s.nnode, md.disks.size(), md.links.size(),
            fmt_g(total).c_str());
    }

    DeckInfo run_all(const std::map<std::string, double>& overrides) {  // returns the results with these parameters
        const LatDeck d = build_lateral(blocks, overrides, opt.expressions);
        std::unique_ptr<lat::System> sys;
        try {
            sys.reset(new lat::System(d.model));
        } catch (const std::exception& e) {
            throw Error(std::string("lateral model: ") + e.what());
        }
        const lat::System& s = *sys;
        if (!d.points.empty()) {
            std::vector<std::string> cols, cells;
            for (const auto& kv : d.points) {
                cols.push_back(kv.first);
                cells.push_back(g17(kv.second));
            }
            row(file("points", cols), cells);
        }
        for (const LatAnalysis& a : d.analyses) {
            if (!opt.analyses.empty() &&
                std::find(opt.analyses.begin(), opt.analyses.end(), a.name) == opt.analyses.end())
                continue;  // not among the analyses selected for the run
            const auto t0 = std::chrono::steady_clock::now();
            static const char* names[] = {"CAMPBELL",        "MODE_SHAPES", "UNBALANCE_RESPONSE", "FREQUENCY_RESPONSE",
                                          "CRITICAL_SPEEDS", "RUNUP",       "NONLINEAR_RUNUP",    "THERMAL_BOW",
                                          "THERMAL_STEADY",  "MULTIBODY_DECK", "THERMAL_STUDY",
                                          "MODEL_DATA"};
            log("\nanalysis %s (%s)\n", a.name.c_str(), names[a.type]);
            const std::vector<lat::Output> outs = a.outputs.empty() ? lat::default_outputs(s) : a.outputs;
            try {
                if (a.type == LatAnalysis::MULTIBODY_DECK) {
                    multibody_deck_file(s, a);
                } else if (a.type == LatAnalysis::MODEL_DATA) {
                    model_data(s, d, a);
                } else if (a.type == LatAnalysis::CAMPBELL) {
                    campbell(s, a);
                } else if (a.type == LatAnalysis::MODE_SHAPES) {
                    mode_shapes(s, a);
                } else if (a.type == LatAnalysis::UNBALANCE_RESPONSE) {
                    if (a.components.size() > 1)
                        component_files(s, a, outs);
                    else
                        response_file(a, unbalance(s, a, a.unbalances, outs, progress()), outs);
                } else if (a.type == LatAnalysis::FREQUENCY_RESPONSE) {
                    response_file(a, lat::frequency_response(s, a.freqs, a.at, a.dir, a.speed, progress(), opt.threads),
                                  outs);
                } else if (a.type == LatAnalysis::RUNUP) {
                    runup(s, a, outs);
                } else if (a.type == LatAnalysis::NONLINEAR_RUNUP) {
                    nonlinear_runup(d.model, a);
                } else if (a.type == LatAnalysis::THERMAL_BOW || a.type == LatAnalysis::THERMAL_STEADY) {
                    thermal_bow(s, d, a, outs);
                } else if (a.type == LatAnalysis::THERMAL_STUDY) {
                    thermal_study(s, d, a, outs);
                } else {
                    critical(s, a, outs);
                }
            } catch (const Error&) {
                throw;
            } catch (const std::exception& e) {
                throw Error(a.where + ": analysis '" + a.name + "': " + e.what());
            }
            for (auto& kv : files) kv.second->flush();
            log("  %.2f s\n", seconds_since(t0));
            ++analyses;
        }
        return info_of(blocks, d.params, d.points);
    }
};

}  // namespace

bool is_lateral(const std::vector<Block>& blocks) {
    // materials are common to both kinds of model
    for (const Block& b : blocks)
        if (b.key != "MATERIAL_DEFINITION" &&
            std::find(model_keys().begin(), model_keys().end(), b.key) != model_keys().end())
            return true;
    return false;
}

LatDeck build_lateral(const std::vector<Block>& blocks, const std::map<std::string, double>& overrides,
                      const std::map<std::string, std::string>& expressions) {
    LatDeck d;
    LatBuilder B(d);
    B.overrides = overrides;
    B.expressions = expressions;
    static const std::vector<std::string> common = {"PARAMETERS", "SENSOR_DEFINITION", "ANALYSIS_DEFINITION",
                                                    "PARAMETER_STUDY", "FLIGHT_POINT_DEFINITION",
                                                    "ENGINE_POINT_DEFINITION"};
    for (const Block& b : blocks)
        if (std::find(common.begin(), common.end(), b.key) == common.end() && !is_info(b.key) &&
            std::find(model_keys().begin(), model_keys().end(), b.key) == model_keys().end() &&
            std::find(thermal_keys().begin(), thermal_keys().end(), b.key) == thermal_keys().end())
            throw Error(b.where() + ": @" + b.key + " is not a keyword of the lateral model, which this deck defines");
    auto each = [&](const char* key, void (LatBuilder::*f)(const Block&)) {
        for (const Block& b : blocks)
            if (b.key == key) (B.*f)(b);
    };
    // parameters and operating points in the order of the deck: a point uses the parameters above it, and the
    // parameters below it use its values
    Points points(B.P, d.points, d.notes);
    for (const Block& b : blocks) {
        if (b.key == "PARAMETERS") B.parameters(b);
        if (b.key == "FLIGHT_POINT_DEFINITION") points.flight(b);
        if (b.key == "ENGINE_POINT_DEFINITION") points.engine(b, {});
    }
    for (const auto& kv : overrides)
        if (!B.overrides_used.count(kv.first)) throw Error("parameter '" + kv.first + "' is not defined in the deck");
    for (const auto& kv : expressions)
        if (!B.overrides_used.count(kv.first)) throw Error("parameter '" + kv.first + "' is not defined in the deck");
    read_info(blocks, B.P);  // for its messages
    each("MATERIAL_DEFINITION", &LatBuilder::material_defs);
    each("PROFILE_DEFINITION", &LatBuilder::profile_defs);
    each("SHAFT_DEFINITION", &LatBuilder::shaft_defs);
    each("POINT_BODY_DEFINITION", &LatBuilder::point_defs);
    each("DISK_DEFINITION", &LatBuilder::disk_defs);
    each("LINK_DEFINITION", &LatBuilder::link_defs);
    each("UNBALANCE_DEFINITION", &LatBuilder::unbalance_defs);
    each("SENSOR_DEFINITION", &LatBuilder::sensor_defs);
    if (d.model.shafts.empty() && d.model.points.empty())
        throw Error("the lateral model has no shaft and no point body");
    try {
        d.model.validate();
    } catch (const std::exception& e) {
        throw Error(std::string("lateral model: ") + e.what());
    }
    double length = 0.0;  // of the longest shaft
    for (const lat::Shaft& s : d.model.shafts) length = std::max(length, s.x1() - s.x0());
    for (const lat::Link& l : d.model.links)
        if (l.a.has_x && l.b.has_x && std::fabs(l.a.x - l.b.x) > 1e-3 * length)
            d.notes.push_back("warning: the link " + l.name + " joins x = " + fmt_g(l.a.x) + " m of " + l.a.body +
                              " with x = " + fmt_g(l.b.x) + " m of " + l.b.body + "; a link has no length, and its two "
                              "forces leave a moment if the positions differ");
    const auto same = [](const lat::Ref& p, const lat::Ref& q) {
        return p.body == q.body && p.has_x == q.has_x && (!p.has_x || std::fabs(p.x - q.x) <= 1e-9);
    };
    for (const lat::Link& p : d.model.links)
        for (const lat::Link& q : d.model.links) {
            const Eigen::Matrix2d K = q.K.topLeftCorner<2, 2>();
            if (!p.nonlinear() && q.nonlinear() && !K.isZero(0.0) && K == p.K.topLeftCorner<2, 2>() &&
                ((same(p.a, q.a) && same(p.b, q.b)) || (same(p.a, q.b) && same(p.b, q.a))))
                d.notes.push_back("warning: the link " + p.name + " and the link " + q.name + " with a nonlinear law "
                                  "join the same points with the same stiffness, and both act: together they are twice "
                                  "as stiff. One centering spring belongs into one of the two links");
        }
    build_thermal(blocks, B.P, d.model, d.profiles, d.geometry, d.thermal);
    if (!d.thermal.disk_remark.empty()) d.notes.push_back(d.thermal.disk_remark);
    each("ANALYSIS_DEFINITION", &LatBuilder::analysis_defs);
    each("PARAMETER_STUDY", &LatBuilder::study);
    if (!d.points.empty()) check_file_names(d.analyses, "points");
    return d;
}

RunSummary run_lateral(const std::vector<Block>& blocks, const std::string& deck_name, const RunOptions& opt) {
    const FlushSubnormals flush(opt.flush_subnormals);
    const auto t0 = std::chrono::steady_clock::now();
    // errors of the deck stop the run before any file
    const LatDeck base = build_lateral(blocks, opt.overrides, opt.expressions);
    if (!base.study_param.empty() && (opt.overrides.count(base.study_param) || opt.expressions.count(base.study_param)))
        throw Error("parameter '" + base.study_param + "' is varied by the parameter study of the deck and cannot be "
                    "set on the command line");
    std::vector<std::string> names;
    for (const LatAnalysis& a : base.analyses) names.push_back(a.name);
    check_selected(opt.analyses, names);
    std::unique_ptr<lat::System> sys;
    try {
        sys.reset(new lat::System(base.model));
    } catch (const std::exception& e) {
        throw Error(std::string("lateral model: ") + e.what());
    }
    const std::shared_ptr<DeckView> view = std::make_shared<DeckView>(*describe(blocks, base, sys->nnode, sys->n));
    if (!opt.outdir.empty()) {
        std::error_code ec;
        std::filesystem::create_directories(opt.outdir, ec);
        if (ec) throw Error("cannot create the results folder '" + opt.outdir + "': " + ec.message());
    }
    Log log(opt.outdir.empty() ? std::string() : opt.outdir + "/log.txt", opt.verbose);
    const lat::Model& m = base.model;
    log("rotordyn %s\ndeck %s\n", RD_VERSION, deck_name.c_str());
    log("lateral model: %zu shafts, %zu point bodies, %zu disks, %zu links, %zu unbalances; %d nodes, %d unknowns\n",
        m.shafts.size(), m.points.size(), m.disks.size(), m.links.size(), m.unbalances.size(), sys->nnode, sys->n);
    for (size_t b = 0; b < sys->body_name.size(); ++b) {
        const lat::SpinTable& tb = sys->body_table[b];
        if (tb.empty())
            log("  %-16s %4zu nodes, speed ratio %s\n", sys->body_name[b].c_str(), sys->body_nodes[b].size(),
                fmt_g(sys->body_spin[b]).c_str());
        else if (tb.speed.size() == 1)
            log("  %-16s %4zu nodes, constant spin speed %s\n", sys->body_name[b].c_str(), sys->body_nodes[b].size(),
                fmt_g(tb.spin[0]).c_str());
        else
            log("  %-16s %4zu nodes, spin table of %zu speeds\n", sys->body_name[b].c_str(),
                sys->body_nodes[b].size(), tb.speed.size());
    }
    if (!base.params.empty()) {
        log("parameters:");
        for (const auto& kv : base.params) log(" %s = %s", kv.first.c_str(), fmt_g(kv.second).c_str());
        log("\n");
    }
    log_overrides(log, opt.overrides, opt.expressions, base.params);
    log("%zu sensors, %zu analyses\n", m.sensors.size(), base.analyses.size());
    if (!opt.analyses.empty()) {
        std::vector<std::string> sel;
        for (const std::string& n : names)
            (std::find(opt.analyses.begin(), opt.analyses.end(), n) != opt.analyses.end() ? sel : view->not_run)
                .push_back(n);
        log("analyses selected on the command line: %s\n", name_list(sel).c_str());
    }
    size_t nlaw = 0;
    for (const lat::Link& l : m.links) nlaw += l.nonlinear() ? 1 : 0;
    if (nlaw > 0) log("%zu links have a nonlinear law, which only a nonlinear run-up uses\n", nlaw);
    if (base.thermal.present) {
        const ThermalModel tm = make_thermal(base.thermal);
        log("thermal model of the shaft %s: level %d, %d rotor points, harmonics 0 to %d", base.thermal.body.c_str(),
            base.thermal.level, tm.model->nrot, tm.model->nharm);
        if (tm.model->films.empty() && !base.thermal.regions.empty())
            log("; films from the regions\n");
        else
            log(", %zu films, %zu lumped nodes, %zu links\n", tm.model->films.size(), tm.model->nodes.size(),
                tm.model->links.size());
        for (const std::string& note : base.thermal.notes) log("  %s\n", note.c_str());
        if (!base.thermal.regions.empty() || !base.thermal.cavities.empty()) {
            std::vector<std::string> forms;
            for (int f : study_forms(base.thermal)) forms.push_back(study_form_name(f));
            log("  film regions: %zu, cavities: %zu; flow forms %s\n", base.thermal.regions.size(),
                base.thermal.cavities.size(), name_list(forms).c_str());
            for (const ThermalRegion& r : base.thermal.regions)
                log("  region %-20s x %s to %s, rotor diameter %s, mean start temperature %s\n", r.name.c_str(),
                    fmt_g(r.on.x0).c_str(), fmt_g(r.on.x1).c_str(), fmt_g(r.Di).c_str(), fmt_g(r.T_mean0).c_str());
        }
    }
    for (const std::string& note : base.notes) log("%s\n", remark(note).c_str());
    if (base.analyses.empty()) log("warning: the deck defines no analysis\n");
    const std::string unused = unused_parameters(blocks, deck_name);
    if (!unused.empty()) log("%s\n", unused.c_str());
    sys.reset();
    LatRunner R(blocks, opt, log);
    try {
        if (base.study_param.empty()) {
            R.run_all(opt.overrides);
        } else {
            R.study = true;
            R.study_name = base.study_param;
            for (double v : base.study_values) {
                std::map<std::string, double> ov = opt.overrides;
                ov[base.study_param] = v;
                R.study_value = v;
                log("\n== parameter study: %s = %s\n", base.study_param.c_str(), fmt_g(v).c_str());
                view->study_info.emplace_back(v, R.run_all(ov));
            }
        }
    } catch (const std::exception& e) {  // the log file ends with the error (the caller reports it)
        log.file_only("\nerror: %s\n", e.what());
        throw;
    }
    RunSummary sum;
    sum.analyses = R.analyses;
    sum.wall = seconds_since(t0);
    sum.view = view;
    log("\nfinished: %d analyses in %.2f s\n", sum.analyses, sum.wall);
    return sum;
}

}  // namespace deck
}  // namespace rd
