/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * mbdeck.cpp - see mbdeck.hpp.
 */
#include "deck/mbdeck.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <map>
#include <sstream>
#include <stdexcept>

namespace rd {
namespace deck {

namespace {

typedef Eigen::Vector3d V3;
typedef Eigen::Matrix<double, 6, 6> M6;
using lat::Mat4;

[[noreturn]] void fail(const std::string& msg) { throw std::runtime_error("multibody deck: " + msg); }

std::string num(double v) {
    char b[40];
    std::snprintf(b, sizeof b, "%.17g", v);
    return b;
}

// true if a rotation of the axes about x leaves the coefficients unchanged: every 2 x 2 block is a I + b J
bool isotropic(const Mat4& A) {
    for (int i = 0; i < 4; i += 2)
        for (int j = 0; j < 4; j += 2)
            if (A(i, j) != A(i + 1, j + 1) || A(i, j + 1) != -A(i + 1, j)) return false;
    return true;
}

// coefficients on [v, w, tz, b] as those of a spring on [d1, d2, d3, phi1, phi2, phi3]: v = d2, w = d3, tz = phi3
// and b = -phi2
M6 spring_matrix(const Mat4& A) {
    static const int idx[4] = {1, 2, 5, 4};
    static const double sg[4] = {1.0, 1.0, 1.0, -1.0};
    M6 B = M6::Zero();
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j)
            if (A(i, j) != 0.0) B(idx[i], idx[j]) = sg[i] * sg[j] * A(i, j);
    return B;
}

// values of a 6 x 6 matrix for @STIFFNESS or @DAMPING: the diagonal, or the rows. An entry of B, if given, is
// added as a multiple of the parameter named by factor
std::string matrix_text(const M6& A, const std::string& indent, const M6* B = nullptr,
                        const std::string& factor = std::string()) {
    bool diagonal = true;
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j)
            if (i != j && (A(i, j) != 0.0 || (B && (*B)(i, j) != 0.0))) diagonal = false;
    auto entry = [&](int i, int j) {
        std::string t = num(A(i, j));
        if (!B || (*B)(i, j) == 0.0) return t;
        const double b = (*B)(i, j);
        return t + (b < 0.0 ? " - " : " + ") + num(std::fabs(b)) + " * " + factor;
    };
    std::string t;
    if (diagonal) {
        for (int i = 0; i < 6; ++i) t += (i ? ", " : "") + entry(i, i);
        return t;
    }
    for (int i = 0; i < 6; ++i) {
        if (i) t += ",\n" + indent;
        for (int j = 0; j < 6; ++j) t += (j ? ", " : "") + entry(i, j);
    }
    return t;
}

class Writer {
public:
    Writer(const lat::System& sys, const MbDeckOptions& opt, std::vector<std::string>& n)
        : s(sys), m(sys.model), o(opt), notes(n), P(opt.prefix), nshaft(int(sys.model.shafts.size())),
          objects_(sys.body_name.size()) {
        if (o.subdivisions < 1) fail("the number of subdivisions must be 1 or more");
        if (!(o.k_axial > 0.0) || !(o.k_roll > 0.0)) fail("the axial and roll stiffnesses must be positive");
        if (o.spin_up < 0.0) fail("the spin-up time must be positive");
        if (o.spin_up > 0.0 && !o.drive) fail("a spin-up time needs a drive");
        const Eigen::Matrix3d I = o.axes.transpose() * o.axes;
        if (!(I - Eigen::Matrix3d::Identity()).isZero(1e-9) || o.axes.determinant() < 0.0)
            fail("the axes must be three orthogonal unit vectors of a right-handed system");
        for (const lat::Unbalance& u : m.unbalances) {
            Eigen::Vector2d& c = offsets_.emplace(s.node(u.at), Eigen::Vector2d::Zero().eval()).first->second;
            c += u.U * Eigen::Vector2d(std::cos(u.phase), std::sin(u.phase));
            unbalance_name_[s.node(u.at)] = u.name;
        }
        shaft_unbalances();
    }

    std::string text(const std::string& title) {
        out_ << "! " << title << "\n"
             << "! Blocks of a multibody model, for a deck that includes this file and adds its environment and its\n"
             << "! analyses. The rotor axis x of the lateral model lies along the first of the axes below.\n";
        parameters();
        sections();
        nodes();
        beams();
        bodies();
        springs();
        if (o.drive) drives();
        motions();
        sensors();
        if (o.drive) curve_lines();
        return out_.str();
    }

private:
    const lat::System& s;
    const lat::Model& m;
    const MbDeckOptions& o;
    std::vector<std::string>& notes;
    const std::string P;
    const int nshaft;
    std::ostringstream out_;
    std::map<int, Eigen::Vector2d> offsets_;      // node -> sum of U (cos, sin) of its unbalances not yet placed
    std::map<int, std::string> unbalance_name_;
    // beam elements that hold an unbalance: (shaft, element of the lateral mesh, beam element of it) -> first moment
    // of mass per length along y and z, and the name of the section with it
    using Element = std::array<int, 3>;
    struct Moment {
        Eigen::Vector2d q = Eigen::Vector2d::Zero();
        std::string section;
    };
    std::map<Element, Moment> moments_;
    std::vector<std::vector<std::string>> objects_;  // per body, the objects of its initial motion

    std::string vec(const V3& v) const { return num(v[0]) + ", " + num(v[1]) + ", " + num(v[2]); }
    V3 pos(double x) const { return o.origin + x * o.axes.col(0); }
    std::string axes_text() const {
        return vec(o.axes.col(0)) + ",  " + vec(o.axes.col(1)) + ",  " + vec(o.axes.col(2));
    }
    std::string ground() const { return o.ground_node.empty() ? "GROUND" : o.ground_node; }

    std::string node_name(int n) const {
        const int b = s.node_body[n];
        if (b >= nshaft) return P + s.body_name[b];
        const std::vector<int>& nodes = s.body_nodes[b];
        const int k = int(std::find(nodes.begin(), nodes.end(), n) - nodes.begin());
        return P + s.body_name[b] + "_N" + std::to_string(k + 1);
    }
    std::string node_name(const lat::Ref& r) const { return r.ground() ? ground() : node_name(s.node(r)); }
    bool turns(const lat::Ref& r) const { return !r.ground() && s.turns(s.body(r.body)); }

    void object(int body, const std::string& name) { objects_[body].push_back(name); }

    void parameters() {
        out_ << "@PARAMETERS {\n"
             << "    @" << P << "OMEGA {" << num(o.speed) << "}            ! reference speed [rad/s]\n"
             << "    @" << P << "UNBALANCE_FACTOR {1}   ! factor on the unbalances\n"
             << "    @" << P << "DAMPING_TIME {0}       ! structural damping time of the shafts [s]\n";
        if (o.drive)
            out_ << "    @" << P << "SPEED_RATE {0}         ! rate of the reference speed of the drives [rad/s^2]\n";
        if (o.spin_up > 0.0)
            out_ << "    @" << P << "SPIN_UP_TIME {" << num(o.spin_up)
                 << "}   ! the drives turn the parts up from rest in this time [s]\n";
        out_ << "}\n";
    }

    std::string section_name(int shaft, int segment) const {
        return P + m.shafts[shaft].name + "_S" + std::to_string(segment + 1);
    }

    int segment_at(int shaft, int element) const {
        const lat::Shaft& sh = m.shafts[shaft];
        const double xm = 0.5 * (s.body_x[shaft][element] + s.body_x[shaft][element + 1]);
        int seg = -1;
        for (size_t g = 0; g < sh.segments.size(); ++g)
            if (xm >= sh.segments[g].x0 && xm <= sh.segments[g].x1) seg = int(g);
        if (seg < 0) fail("no segment at an element of the shaft '" + sh.name + "'");
        return seg;
    }

    // An unbalance U at a station of a shaft without a disk. Two beam elements hold it as first moments of their mass,
    // with shares that leave the resultant at the station. The elements of the lengths l1 and l2 on the two sides of
    // the station take l2 / (l1 + l2) and l1 / (l1 + l2). At an end of the shaft the element of the length l1 at the
    // end and the next one of the length l2 take (2 l1 + l2) / (l1 + l2) and -l1 / (l1 + l2).
    void shaft_unbalances() {
        std::vector<char> body(s.nnode, 0);
        for (const lat::Disk& d : m.disks) body[s.node(d.at)] = 1;
        const int n = o.subdivisions;
        for (auto it = offsets_.begin(); it != offsets_.end();) {
            const int node = it->first, is = s.node_body[node];
            if (is >= nshaft || body[node]) {
                ++it;
                continue;
            }
            const std::vector<int>& nodes = s.body_nodes[is];
            const std::vector<double>& xs = s.body_x[is];
            const int k = int(std::find(nodes.begin(), nodes.end(), node) - nodes.begin());
            const int last = int(xs.size()) - 1;  // number of elements of the lateral mesh
            // beam element e of the shaft, counted from its first end, lies in the element e / n of the lateral mesh
            auto length = [&](int e) { return (xs[e / n + 1] - xs[e / n]) / n; };
            auto add = [&](int e, double share) {
                moments_[Element{is, e / n, e % n}].q += it->second * (share / length(e));
            };
            const std::string name = "unbalance '" + unbalance_name_[node] + "' is at ";
            const std::string shaft = "the shaft '" + m.shafts[is].name + "'";
            if (k > 0 && k < last) {
                const int e1 = k * n - 1, e2 = k * n;
                const double l1 = length(e1), l2 = length(e2);
                add(e1, l2 / (l1 + l2));
                add(e2, l1 / (l1 + l2));
                notes.push_back(name + "a station of " + shaft + " without a disk: the beam elements on the two sides "
                                "of the station hold it as offsets of their mass centers");
            } else {
                if (last * n < 2)
                    fail("the unbalance '" + unbalance_name_[node] + "' is at an end of " + shaft + ", which has one "
                         "beam element: an unbalance at an end without a disk needs two");
                const int e1 = k == 0 ? 0 : last * n - 1, e2 = k == 0 ? 1 : last * n - 2;
                const double l1 = length(e1), l2 = length(e2);
                add(e1, (2.0 * l1 + l2) / (l1 + l2));
                add(e2, -l1 / (l1 + l2));
                notes.push_back(name + "an end of " + shaft + " without a disk: the two beam elements at that end hold "
                                "it as offsets of their mass centers, with the resultant at the end");
            }
            it = offsets_.erase(it);
        }
        int count = 0;
        for (auto& kv : moments_)
            kv.second.section = section_name(kv.first[0], segment_at(kv.first[0], kv.first[1])) + "_U" +
                                std::to_string(++count);
    }

    // The section of the segment k of a shaft. With q, the first moments of mass per length along y and z of an
    // unbalance: the momentum per length of a section with its mass center at c is mu (V + W x c), so the mass matrix
    // has q_z at (1,5), -q_y at (1,6), -q_z at (2,4) and q_y at (3,4), and the same below its diagonal.
    void section(int is, int k, const std::string& name, const Eigen::Vector2d* q = nullptr) {
        const lat::Shaft& sh = m.shafts[is];
        const lat::Segment& g = sh.segments[k];
        const lat::Material& mat = m.materials[g.material];
        const double Ak = std::isnan(g.Ak) ? g.A : g.Ak, Ik = std::isnan(g.Ik) ? g.I : g.Ik;
        const double Ip = std::isnan(g.Ip) ? 2.0 * g.I : g.Ip;
        const double mu = mat.rho * g.A, ri = mat.rho * g.I, rp = mat.rho * Ip;
        const double kga = g.kappa * mat.G() * Ak;
        if (!(mu > 0.0 && ri > 0.0 && rp > 0.0))
            fail("segment " + std::to_string(k + 1) + " of the shaft '" + sh.name +
                 "' has no mass or no inertia: a beam of the multibody model needs both");
        const std::string f = " * " + P + "UNBALANCE_FACTOR";
        const std::string qy = q ? num((*q)[0]) + f : "0", qz = q ? num((*q)[1]) + f : "0";
        const std::string my = q ? num(0.0 - (*q)[0]) + f : "0", mz = q ? num(0.0 - (*q)[1]) + f : "0";
        const std::string row = q ? ",\n                      " : ",  ";  // one row per line with an unbalance
        out_ << "    @SECTION_NAME {" << name << "} {\n"
             << "        @AXIAL_STIFFNESS {" << num(mat.E * Ak) << "} @SHEAR_STIFFNESS {" << num(kga) << ", "
             << num(kga) << "}\n"
             << "        @TORSIONAL_STIFFNESS {" << num(mat.G() * 2.0 * Ik) << "} @BENDING_STIFFNESS {"
             << num(mat.E * Ik) << ", " << num(mat.E * Ik) << "}\n"
             << "        @MASS_MATRIX {" << num(mu) << ", 0, 0, 0, " << qz << ", " << my << row << num(mu) << ", 0, "
             << mz << ", 0, 0" << row << num(mu) << ", " << qy << ", 0, 0,\n                      " << num(rp)
             << ", 0, 0,  " << num(ri) << ", 0,  " << num(ri) << "}\n"
             << "        @STRUCTURAL_DAMPING {" << P << "DAMPING_TIME}\n    }\n";
    }

    void sections() {
        out_ << "@SECTION_DEFINITION {\n";
        for (int is = 0; is < nshaft; ++is)
            for (size_t k = 0; k < m.shafts[is].segments.size(); ++k) section(is, int(k), section_name(is, int(k)));
        for (const auto& kv : moments_)
            section(kv.first[0], segment_at(kv.first[0], kv.first[1]), kv.second.section, &kv.second.q);
        out_ << "}\n";
    }

    void nodes() {
        out_ << "@NODE_DEFINITION {\n";
        for (size_t b = 0; b < s.body_name.size(); ++b)
            for (size_t k = 0; k < s.body_nodes[b].size(); ++k)
                out_ << "    @NODE_NAME {" << node_name(s.body_nodes[b][k]) << "} { @POSITION {"
                     << vec(pos(s.body_x[b][k])) << "} }\n";
        if (o.drive)
            for (size_t b = 0; b < s.body_name.size(); ++b)
                if (s.turns(int(b)))
                    out_ << "    @NODE_NAME {" << P << s.body_name[b] << "_DRIVE} { @POSITION {"
                         << vec(pos(s.body_x[b][0])) << "} }\n";
        out_ << "}\n";
    }

    // the section of the beam of an element of the lateral mesh, or its sections along the beam where some of its beam
    // elements hold an unbalance: a step of the table at each change of the section
    std::string beam_sections(int is, int k) const {
        const int n = o.subdivisions;
        std::vector<std::string> names(n, section_name(is, segment_at(is, k)));
        bool any = false;
        for (int j = 0; j < n; ++j) {
            const auto it = moments_.find(Element{is, k, j});
            if (it == moments_.end()) continue;
            names[j] = it->second.section;
            any = true;
        }
        if (!any || n == 1) return "@SECTION_NAME {" + names[0] + "}";
        std::string t = "@SECTIONS {";
        for (int j = 0; j < n; ++j) {
            if (j > 0 && names[j] == names[j - 1]) continue;
            int e = j + 1;
            while (e < n && names[e] == names[j]) ++e;
            t += std::string(j ? ", " : "") + num(j / double(n)) + ", " + names[j] + ", " + num(e / double(n)) + ", " +
                 names[j];
        }
        return t + "}";
    }

    void beams() {
        out_ << "@BEAM_DEFINITION {\n";
        for (int is = 0; is < nshaft; ++is) {
            const lat::Shaft& sh = m.shafts[is];
            const std::vector<double>& xs = s.body_x[is];
            for (size_t k = 0; k + 1 < xs.size(); ++k) {
                const std::string name = P + sh.name + "_B" + std::to_string(k + 1);
                out_ << "    @BEAM_NAME {" << name << "} {\n        @NODES {" << node_name(s.body_nodes[is][k]) << ", "
                     << node_name(s.body_nodes[is][k + 1]) << "} @NUMBER_OF_ELEMENTS {" << o.subdivisions << "} "
                     << beam_sections(is, int(k)) << "\n        @ORIENTATION {" << vec(o.axes.col(1)) << "}"
                     << (o.spatial ? " @MOMENTA {SPATIAL}" : "") << "\n    }\n";
                object(is, name);
            }
        }
        out_ << "}\n";
    }

    void body(const std::string& name, int node, double mass, double It, double Ip, const std::string& what) {
        const int b = s.node_body[node];
        if (!(mass > 0.0)) fail(what + " has no mass: a rigid body of the multibody model needs mass");
        if (!(It > 0.0))
            fail(what + " has no transverse inertia: a rigid body of the multibody model needs inertia about every "
                        "axis");
        if (!(Ip > 0.0)) {
            if (s.turns(b)) fail(what + " turns and has no polar inertia");
            Ip = 2.0 * It;
            notes.push_back(what + " has no polar inertia: twice its transverse inertia is used");
        }
        const Eigen::Matrix3d J = o.axes * V3(Ip, It, It).asDiagonal() * o.axes.transpose();
        out_ << "    @RIGID_BODY_NAME {" << name << "} {\n        @NODE_NAME {" << node_name(node) << "} @MASS {"
             << num(mass) << "}\n        @INERTIA {" << num(J(0, 0)) << ", " << num(J(1, 1)) << ", " << num(J(2, 2))
             << ", " << num(J(0, 1)) << ", " << num(J(0, 2)) << ", " << num(J(1, 2)) << "}\n";
        const auto it = offsets_.find(node);
        if (it != offsets_.end()) {
            const V3 c = o.axes * V3(0.0, it->second[0] / mass, it->second[1] / mass);
            const std::string f = " * " + P + "UNBALANCE_FACTOR";
            out_ << "        @MASS_CENTER {" << num(c[0]) << f << ", " << num(c[1]) << f << ", " << num(c[2]) << f
                 << "}\n";
            offsets_.erase(it);
        }
        out_ << "    }\n";
        object(b, name);
    }

    void bodies() {
        if (m.disks.empty() && m.points.empty()) return;
        out_ << "@RIGID_BODY_DEFINITION {\n";
        for (const lat::Disk& d : m.disks)
            body(P + d.name, s.node(d.at), d.m, d.It, d.Ip, "the disk '" + d.name + "'");
        for (size_t ip = 0; ip < m.points.size(); ++ip) {
            const lat::PointBody& p = m.points[ip];
            body(P + p.name, s.body_nodes[nshaft + ip][0], p.m, p.It, p.Ip, "the point body '" + p.name + "'");
        }
        out_ << "}\n";
    }

    std::string law_text(const lat::Link& l, bool swapped) {
        const lat::Law& w = l.law;
        const bool film = w.type == lat::Law::SQUEEZE_FILM;
        const double sg = swapped ? -1.0 : 1.0;  // the journal of the spring is the other point of the link
        std::ostringstream t;
        t << "        @NONLINEAR_LAW {\n            @LAW_TYPE {" << (film ? "SQUEEZE_FILM" : "CONTACT") << "} @CENTER {"
          << num(sg * w.center[0]) << ", " << num(sg * w.center[1]) << "}";
        if (film) {
            t << " @CLEARANCE {" << num(w.clearance) << "}\n            @RADIUS {" << num(w.radius) << "} @LENGTH {"
              << num(w.length) << "} @VISCOSITY {" << num(w.viscosity) << "}\n            @ECCENTRICITY_LIMIT {"
              << num(w.eps_limit) << "} @LIMIT_WIDTH {" << num(w.eps_width) << "} @VELOCITY_SMOOTHING {"
              << num(w.v_reg) << "}\n";
        } else {
            t << " @CLEARANCE {" << num(w.clearance) << "}\n            @FRICTION {" << num(w.friction)
              << "} @SURFACE_RADIUS {" << num(w.r_surface) << "} @FRICTION_VELOCITY {" << num(w.v_friction) << "}\n";
            if (w.friction != 0.0)
                notes.push_back("link '" + l.name + "': the friction of the contact takes the relative spin of the two "
                                "nodes of the spring as the speed of the surface");
        }
        t << "            @CONTACT_STIFFNESS {" << num(w.k_contact) << "} @CONTACT_DAMPING {" << num(w.c_contact)
          << "}\n            @PENETRATION_SMOOTHING {" << num(w.w_pen) << "} @FORCE_SMOOTHING {" << num(w.w_force)
          << "}\n        }\n";
        return t.str();
    }

    void springs() {
        if (m.links.empty() && !o.drive) return;
        out_ << "@SPRING_DEFINITION {\n";
        for (const lat::Link& l : m.links) {
            const lat::Law& w = l.law;
            const bool nl = o.laws && l.nonlinear();
            const bool own = !nl || w.linear_part == lat::Law::FULL;  // the coefficients of the link itself
            Mat4 K = Mat4::Zero(), C = Mat4::Zero();
            if (own) {
                l.matrices(o.speed, K, C);
                if (l.speed_dependent())
                    notes.push_back("link '" + l.name + "': coefficients at the reference speed " + num(o.speed));
            } else if (w.linear_part == lat::Law::REPLACED) {
                K = w.K_lin;
                C = w.C_lin;
            }
            const bool law = nl && w.type != lat::Law::LINEAR;
            if (nl && w.type == lat::Law::LINEAR) {
                K.topLeftCorner<2, 2>() += w.k;
                C.topLeftCorner<2, 2>() += w.c;
            }
            if (law && l.offset != 0.0) fail("link '" + l.name + "': a squeeze film or a contact at an offset");
            if (law && w.center_static)
                fail("link '" + l.name + "': the center of the law must be given by its two values");
            if (l.offset != 0.0) {
                const Mat4 L = lat::lever(l.offset);
                K = (L.transpose() * K * L).eval();
                C = (L.transpose() * C * L).eval();
            }
            const bool ta = turns(l.a), tb = turns(l.b);
            if (!l.b.ground() && std::fabs(s.node_x[s.node(l.a)] - s.node_x[s.node(l.b)]) > 1e-9)
                fail("link '" + l.name + "': the two points of a link must be at one station");
            if (ta && tb && !(isotropic(K) && isotropic(C)))
                fail("link '" + l.name + "' joins two turning parts: its coefficients must be isotropic");
            if (ta && tb && law) fail("link '" + l.name + "' joins two turning parts: a squeeze film or a contact");
            // the spring axes belong to node a of the spring: the part that does not turn
            const bool swapped = !l.b.ground() && !ta && tb;
            const std::string na = swapped ? node_name(l.a) : node_name(l.b);
            const std::string nb = swapped ? node_name(l.b) : node_name(l.a);
            M6 K6 = spring_matrix(K);
            const M6 C6 = spring_matrix(C);
            K6(0, 0) = o.k_axial;
            if (!ta && !tb) K6(3, 3) = o.k_roll;
            // Both parts turn: the axes of the spring turn with node a at the speed W, and its damping acts on the
            // rates seen in those axes, q' - W S q with S the generator of the rotation about axis 1. The stiffness
            // K + W C S gives the forces of the lateral model, whose damping acts on the rates in axes at rest.
            M6 KW = M6::Zero();
            std::string factor;
            if (ta && tb && !C6.isZero(0.0)) {
                if (o.drive)
                    fail("link '" + l.name + "' joins two turning parts with damping, which acts in the axes of one "
                         "of them: its conversion holds at one speed, not with a drive");
                M6 S = M6::Zero();
                S(2, 1) = S(5, 4) = 1.0;
                S(1, 2) = S(4, 5) = -1.0;
                const int ba = s.body(l.b.body);  // node a of the spring is point b of the link
                KW = C6 * S;
                if (std::isnan(s.body_spin[ba])) {
                    K6 += s.spin(ba, o.speed) * KW;
                    KW.setZero();
                } else {
                    KW *= s.body_spin[ba];
                    factor = P + "OMEGA";
                }
                notes.push_back("link '" + l.name + "' joins two turning parts: its damping acts in axes that turn "
                                "with '" + l.b.body + "', and the stiffness holds the term that restores the damping "
                                "of the lateral model at the reference speed");
            }
            out_ << "    @SPRING_NAME {" << P << l.name << "} {\n        @NODES {" << na << ", " << nb << "}"
                 << (ta || tb ? " @FREE_ROTATION {YES}" : "") << "\n        @AXES {" << axes_text() << "}\n"
                 << "        @STIFFNESS {" << matrix_text(K6, "                    ", &KW, factor) << "}\n";
            if (!C6.isZero(0.0)) out_ << "        @DAMPING {" << matrix_text(C6, "                  ") << "}\n";
            if (law) out_ << law_text(l, swapped);
            out_ << "    }\n";
        }
        if (o.drive)
            for (size_t b = 0; b < s.body_name.size(); ++b)
                if (s.turns(int(b)))
                    out_ << "    @SPRING_NAME {" << P << s.body_name[b] << "_COUPLING} {\n        @NODES {" << P
                         << s.body_name[b] << "_DRIVE, " << node_name(s.body_nodes[b][0]) << "}\n        @AXES {"
                         << axes_text() << "}\n        @STIFFNESS {0, 0, 0, " << num(o.k_drive) << ", 0, 0}\n    }\n";
        out_ << "}\n";
    }

    // per turning part a node that a revolute joint turns by the angle of the part, ratio x (OMEGA t + RATE t^2 / 2).
    // With a spin-up time T the reference speed rises from rest as OMEGA (3 s^2 - 2 s^3), s = t / T, which has no
    // acceleration at its two ends, and the rate acts after T.
    void drives() {
        const std::string T = P + "SPIN_UP_TIME";
        const std::string angle = o.spin_up > 0.0
            ? P + "OMEGA * if(t < " + T + ",\n            t^3 / " + T + "^2 - 0.5 * t^4 / " + T + "^3, t - 0.5 * " +
              T + ")\n            + 0.5 * " + P + "SPEED_RATE * max(t - " + T + ", 0)^2"
            : P + "OMEGA * t + 0.5 * " + P + "SPEED_RATE * t^2";
        out_ << "@JOINT_DEFINITION {\n";
        for (size_t b = 0; b < s.body_name.size(); ++b) {
            if (!s.turns(int(b))) continue;
            if (std::isnan(s.body_spin[b]))
                fail("'" + s.body_name[b] + "' has a spin table: a drive needs a speed ratio");
            out_ << "    @JOINT_NAME {" << P << s.body_name[b] << "_DRIVE} {\n        @JOINT_TYPE {REVOLUTE} @NODES {"
                 << ground() << ", " << P << s.body_name[b] << "_DRIVE} @AXIS {" << vec(o.axes.col(0)) << "}\n"
                 << "        @PRESCRIBED_ROTATION {" << num(s.body_spin[b]) << " * (" << angle << ")}\n    }\n";
        }
        out_ << "}\n";
    }

    void motions() {
        bool any = false;
        for (size_t b = 0; b < s.body_name.size(); ++b) any = any || s.turns(int(b));
        if (!any || o.spin_up > 0.0) return;   // with a spin-up time the parts start at rest
        out_ << "@INITIAL_MOTION_DEFINITION {\n";
        for (size_t b = 0; b < s.body_name.size(); ++b) {
            if (!s.turns(int(b))) continue;
            const V3 e1 = o.axes.col(0);
            std::string w;
            if (std::isnan(s.body_spin[b])) {
                w = vec(s.spin(int(b), o.speed) * e1);
                notes.push_back("'" + s.body_name[b] + "' has a spin table: its spin speed at the reference speed " +
                                num(o.speed));
            } else {
                for (int i = 0; i < 3; ++i)
                    w += (i ? ", " : "") + num(s.body_spin[b] * e1[i]) + " * " + P + "OMEGA";
            }
            out_ << "    @INITIAL_MOTION_NAME {" << P << "SPIN_" << s.body_name[b] << "} {\n        @OBJECTS {";
            const std::vector<std::string>& ob = objects_[b];
            if (ob.empty()) fail("'" + s.body_name[b] + "' turns and has no beam and no rigid body");
            size_t col = 18;
            for (size_t i = 0; i < ob.size(); ++i) {
                if (i && col + ob[i].size() + 2 > 116) {
                    out_ << ",\n                  ";
                    col = 18;
                } else if (i) {
                    out_ << ", ";
                    col += 2;
                }
                out_ << ob[i];
                col += ob[i].size();
            }
            out_ << "}\n        @ANGULAR_VELOCITY {" << w << "} @CENTER {" << vec(o.origin) << "}\n    }\n";
        }
        out_ << "}\n";
    }

    // with a drive: the lines of a block @SPEED_CURVES for the time analysis of the deck that includes this file
    void curve_lines() {
        int ref = -1;  // the first turning part with the speed ratio 1, or else the first turning part
        for (size_t b = 0; b < s.body_name.size(); ++b)
            if (s.turns(int(b)) && (ref < 0 || (s.body_spin[b] == 1.0 && s.body_spin[ref] != 1.0))) ref = int(b);
        if (ref < 0) return;
        out_ << "! Lines of a block @SPEED_CURVES of a time analysis (curves against the reference speed):\n"
             << "!     @ANGLE {" << P << s.body_name[ref] << "_ANGLE.angle} @SPEED_RATIO {" << num(s.body_spin[ref])
             << "}\n";
        for (size_t b = 0; b < s.body_name.size(); ++b)
            if (s.turns(int(b)) && int(b) != ref)
                out_ << "!     @SHAFT_ANGLE {" << s.body_name[b] << ", " << P << s.body_name[b] << "_ANGLE.angle}\n";
        for (const lat::Sensor& x : m.sensors)
            if (x.quantity == lat::Sensor::DISPLACEMENT && o.axes.isIdentity(0.0))
                out_ << "!     @RECORD {" << x.name << ", " << P << x.name << ".u2, " << P << x.name << ".u3}\n";
        for (const lat::Link& l : m.links) {
            const std::string n = P + l.name;
            out_ << "!     @RECORD {D_" << l.name << ", " << n << "_D.d2, " << n << "_D.d3} @RECORD {F_" << l.name
                 << ", " << n << "_F.f2, " << n << "_F.f3}\n";
            if (o.laws && l.nonlinear() && l.law.type != lat::Law::LINEAR) {
                if (l.law.clearance > 0.0)
                    out_ << "!     @ECCENTRICITY {E_" << l.name << ", " << n << "_L.eccentricity}\n";
                out_ << "!     @CONTACT {N_" << l.name << ", " << n << "_L.normal}\n";
            }
        }
    }

    void sensors() {
        out_ << "@SENSOR_DEFINITION {\n";
        for (const lat::Sensor& x : m.sensors) {
            if (x.quantity != lat::Sensor::DISPLACEMENT) {
                notes.push_back("sensor '" + x.name + "' is left out: the deck takes the displacement sensors");
                continue;
            }
            out_ << "    @SENSOR_NAME {" << P << x.name << "} { @SENSOR_TYPE {DISPLACEMENT} @OBJECT_NAME {"
                 << node_name(x.at) << "} }\n";
        }
        for (const lat::Link& l : m.links) {
            const std::string n = P + l.name;
            out_ << "    @SENSOR_NAME {" << n << "_D} { @SENSOR_TYPE {DEFORMATION} @OBJECT_NAME {" << n << "} }\n"
                 << "    @SENSOR_NAME {" << n << "_F} { @SENSOR_TYPE {FORCE} @OBJECT_NAME {" << n << "} }\n";
            if (o.laws && l.nonlinear() && l.law.type != lat::Law::LINEAR)
                out_ << "    @SENSOR_NAME {" << n << "_L} { @SENSOR_TYPE {LAW} @OBJECT_NAME {" << n << "} }\n";
        }
        if (o.drive)
            for (size_t b = 0; b < s.body_name.size(); ++b)
                if (s.turns(int(b)))
                    out_ << "    @SENSOR_NAME {" << P << s.body_name[b] << "_ANGLE} { @SENSOR_TYPE {JOINT_ANGLE} "
                         << "@OBJECT_NAME {" << P << s.body_name[b] << "_DRIVE} }\n";
        out_ << "}\n";
    }
};

}  // namespace

std::string multibody_deck(const lat::System& s, const MbDeckOptions& o, const std::string& title,
                           std::vector<std::string>& notes) {
    Writer w(s, o, notes);
    return w.text(title);
}

}  // namespace deck
}  // namespace rd
