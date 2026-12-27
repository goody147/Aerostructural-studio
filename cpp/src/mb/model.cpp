/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * model.cpp - see model.hpp.
 */
#include "mb/model.hpp"

#include "core/parallel.hpp"
#include "mb/balance.hpp"
#include "mb/inflow.hpp"
#include "mb/loose.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <exception>
#include <limits>
#include <stdexcept>
#include <type_traits>

#include <Eigen/Dense>

namespace rd {

Section Section::diagonal(double EA, double GA2, double GA3, double GJ, double EI2, double EI3, double m, double i22,
                          double i33) {
    Section s;
    s.K.setZero();
    s.K.diagonal() << EA, GA2, GA3, GJ, EI2, EI3;
    s.Mass.setZero();
    s.Mass.diagonal() << m, m, m, i22 + i33, i22, i33;
    return s;
}

int Model::add_node(const Eigen::Vector3d& x) {
    Node n;
    n.x0 = x;
    nodes.push_back(n);
    return int(nodes.size()) - 1;
}

std::vector<int> Model::add_beam(int ia, int ib, int n, const Eigen::Vector3d& b2, const Section& s) {
    if (n < 1) throw std::runtime_error("add_beam: bad length or element count");
    return add_beam(ia, ib, n, b2, std::vector<Section>(n, s), std::vector<double>());
}

std::vector<int> Model::add_beam(int ia, int ib, int n, const Eigen::Vector3d& b2, const std::vector<Section>& s,
                                 const std::vector<double>& twist) {
    const Eigen::Vector3d xa = nodes[ia].x0, xb = nodes[ib].x0;
    const double len = (xb - xa).norm();
    if (n < 1 || len <= 0.0) throw std::runtime_error("add_beam: bad length or element count");
    if (int(s.size()) != n || (!twist.empty() && int(twist.size()) != n))
        throw std::runtime_error("add_beam: one section and one twist angle per element expected");
    const Eigen::Vector3d t1 = (xb - xa) / len;
    Eigen::Vector3d t2 = b2 - b2.dot(t1) * t1;
    if (t2.norm() < 1e-9)
        throw std::runtime_error("add_beam: the orientation vector b2 (0, 1, 0 if none is given) is parallel to the "
                                 "axis of the beam");
    t2.normalize();
    Eigen::Matrix3d R0;
    R0.col(0) = t1;
    R0.col(1) = t2;
    R0.col(2) = t1.cross(t2);
    std::vector<int> ids{ia};
    for (int k = 1; k < n; ++k) ids.push_back(add_node(xa + (xb - xa) * (double(k) / n)));
    ids.push_back(ib);
    for (int k = 0; k < n; ++k) {
        const Mat6 S = s[k].K.inverse(), Minv = s[k].Mass.inverse();
        const double mu = s[k].Mass(0, 0);
        const Eigen::Matrix3d B = s[k].Mass.block<3, 3>(3, 0);  // mu xi~
        const Eigen::Vector3d xi =
            mu > 0.0 ? Eigen::Vector3d(B(2, 1), B(0, 2), B(1, 0)) / mu : Eigen::Vector3d::Zero().eval();
        GebElement e;
        e.n1 = ids[k];
        e.n2 = ids[k + 1];
        e.dL = len / n;
        e.R0 = R0;
        if (!twist.empty() && twist[k] != 0.0) {
            const double c = std::cos(twist[k]), sn = std::sin(twist[k]);
            e.R0.col(1) = c * R0.col(1) + sn * R0.col(2);
            e.R0.col(2) = c * R0.col(2) - sn * R0.col(1);
        }
        e.rc = 0.5 * (nodes[e.n1].x0 + nodes[e.n2].x0);
        e.S = S;
        e.Minv = Minv;
        e.mu = mu;
        e.xi = xi;
        if (!(s[k].damping >= 0.0)) throw std::runtime_error("add_beam: negative structural damping");
        e.damp = s[k].damping;
        elems.push_back(e);
    }
    return ids;
}

int Model::add_rigid_body(int node, double m, const Eigen::Vector3d& c, const Eigen::Matrix3d& Jc) {
    if (node < 0 || node >= int(nodes.size())) throw std::runtime_error("add_rigid_body: bad node");
    if (!(m > 0.0)) throw std::runtime_error("the mass of a rigid body must be positive");
    const Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> principal(Jc);
    const Eigen::Vector3d j = principal.eigenvalues();
    const double top = j.cwiseAbs().maxCoeff();
    if (!(j.minCoeff() >= -1e-9 * top)) throw std::runtime_error("the inertia of a rigid body must not be negative");
    RigidBody b;
    b.node = node;
    b.mass = m;
    b.c = c;
    b.Mass = rigid_mass_matrix(m, c, Jc);
    b.invertible = j.minCoeff() > 1e-12 * top;
    if (b.invertible) {
        b.Minv = b.Mass.inverse();
    } else {  // Mass = T^T diag(m I, Jc) T with T = [I, -c~; 0, I]
        Mat6 Ti = Mat6::Identity(), D = Mat6::Zero();
        Ti.topRightCorner<3, 3>() = skew(c);
        D.topLeftCorner<3, 3>() = Eigen::Matrix3d::Identity() / m;
        for (int i = 0; i < 3; ++i) {
            const Eigen::Vector3d a = principal.eigenvectors().col(i);
            if (j[i] > 1e-12 * top) D.bottomRightCorner<3, 3>() += a * a.transpose() / j[i];
        }
        b.Minv = Ti * D * Ti.transpose();
    }
    bodies.push_back(b);
    return int(bodies.size()) - 1;
}

int Model::add_spring(int na, int nb, const Mat6& K, const Mat6& C, const Eigen::Matrix3d& axes, bool stationary,
                      bool free_rotation) {
    if (nb < 0 || nb >= int(nodes.size()) || na >= int(nodes.size()) || na == nb)
        throw std::runtime_error("add_spring: bad nodes");
    if (stationary && na >= 0) throw std::runtime_error("add_spring: the stationary option needs a ground spring");
    bool tilt = false;
    if (free_rotation)
        for (int i = 0; i < 6; ++i)
            for (int j = 0; j < 6; ++j) {
                if (K(i, j) == 0.0 && C(i, j) == 0.0) continue;
                if (i == 3 || j == 3)
                    throw std::runtime_error("add_spring: a spring with free rotation takes no stiffness or damping "
                                             "for the rotation about its first axis");
                if (i > 3 || j > 3) tilt = true;
            }
    if (tilt && stationary)
        throw std::runtime_error("add_spring: a stationary spring with free rotation takes translational stiffness "
                                 "and damping only");
    Spring s;
    s.tilt = tilt;
    s.na = na;
    s.nb = nb;
    s.Q0 = axes;
    s.K = K;
    s.C = C;
    s.stationary = stationary;
    s.free_rotation = free_rotation;
    s.r0 = na >= 0 ? Eigen::Vector3d(nodes[nb].x0 - nodes[na].x0) : Eigen::Vector3d::Zero().eval();
    springs.push_back(s);
    return int(springs.size()) - 1;
}

int Model::add_rotary_load(int na, int nb, const Eigen::Vector3d& axis, double c1, double c2,
                           std::function<double(double)> torque) {
    if (nb < 0 || nb >= int(nodes.size()) || na >= int(nodes.size()) || na == nb)
        throw std::runtime_error("add_rotary_load: bad nodes");
    if (!(axis.norm() > 0.0)) throw std::runtime_error("add_rotary_load: zero axis");
    RotaryLoad L;
    L.na = na;
    L.nb = nb;
    L.n0 = axis.normalized();
    L.c1 = c1;
    L.c2 = c2;
    L.torque = std::move(torque);
    rotary_loads.push_back(L);
    return int(rotary_loads.size()) - 1;
}

int Model::add_joint(JointType type, int na, int nb, const Eigen::Vector3d& axis, std::function<double(double)> angle)
{
    if (nb < 0 || nb >= int(nodes.size()) || na >= int(nodes.size()) || na == nb)
        throw std::runtime_error("add_joint: bad nodes");
    if (angle && type != JOINT_REVOLUTE) throw std::runtime_error("add_joint: only a revolute joint can be driven");
    if (axis.norm() <= 0.0) throw std::runtime_error("add_joint: zero axis");
    Joint j;
    j.type = type;
    j.na = na;
    j.nb = nb;
    j.r0 = na >= 0 ? Eigen::Vector3d(nodes[nb].x0 - nodes[na].x0) : Eigen::Vector3d::Zero().eval();
    j.n0 = axis.normalized();
    const Eigen::Vector3d e = std::fabs(j.n0.x()) < 0.9 ? Eigen::Vector3d::UnitX() : Eigen::Vector3d::UnitY();
    j.t10 = (e - e.dot(j.n0) * j.n0).normalized();
    j.t20 = j.n0.cross(j.t10);
    j.angle = angle;
    j.nc = joint_constraint_count(j);
    joints.push_back(j);
    return int(joints.size()) - 1;
}

bool Model::switching(double t0, double t1) const {
    for (const Joint& j : joints)
        if (j.driven() && j.release > t0 && j.release <= t1) return true;
    for (const EngineElem& e : engines)
        if (e.start > t0 && e.start <= t1) return true;
    return false;
}

void Model::set_joint_governor(int k, int gov) {
    if (k < 0 || k >= int(joints.size()) || gov < 0 || gov >= int(governors.size()))
        throw std::runtime_error("set_joint_governor: bad joint or governor");
    if (joints[k].type != JOINT_REVOLUTE)
        throw std::runtime_error("set_joint_governor: only a revolute joint can be driven");
    joints[k].gov = gov;
    joints[k].nc = joint_constraint_count(joints[k]);
}

// position, orientation, velocity and angular velocity of node n at (y, yd), with J_l(dthhat) and
// dW = d(J_l(dthhat) dthhat')/d dthhat (zero motion for a fixed node)
struct NodeKin {
    Eigen::Vector3d x, v, w;
    Eigen::Matrix3d R, Jl, dW;
};

static NodeKin node_kin(const Model& m, int n, const Vec& y, const Vec& yd) {
    NodeKin k;
    const Node& nd = m.nodes[n];
    if (nd.fixed) {
        k.x = nd.x0;
        k.R = nd.Cref;
        k.v.setZero();
        k.w.setZero();
        k.Jl.setIdentity();
        k.dW.setZero();
        return k;
    }
    const Eigen::Vector3d th = y.segment<3>(nd.dof + 3), thd = yd.segment<3>(nd.dof + 3);
    k.x = nd.x0 + y.segment<3>(nd.dof);
    k.R = rotmat(th) * nd.Cref;
    k.v = yd.segment<3>(nd.dof);
    typedef Dual<3> D3;
    V3<D3> t;
    for (int i = 0; i < 3; ++i) t[i] = D3(th[i], i);
    const M3<D3> J = jac_left<D3>(t);
    for (int i = 0; i < 3; ++i) {
        const D3 wi = J(i, 0) * thd[0] + J(i, 1) * thd[1] + J(i, 2) * thd[2];
        k.w[i] = wi.v;
        for (int j = 0; j < 3; ++j) {
            k.dW(i, j) = wi.d[j];
            k.Jl(i, j) = J(i, j).v;
        }
    }
    return k;
}

static void gear_state(const NodeKin& k1, const NodeKin& k2, rdgear::State& s) {
    for (int i = 0; i < 3; ++i) {
        s.x1[i] = k1.x[i];
        s.x2[i] = k2.x[i];
        s.v1[i] = k1.v[i];
        s.v2[i] = k2.v[i];
        s.w1[i] = k1.w[i];
        s.w2[i] = k2.w[i];
        for (int j = 0; j < 3; ++j) {
            s.R1[3 * i + j] = k1.R(i, j);
            s.R2[3 * i + j] = k2.R(i, j);
        }
    }
}

int Model::add_gear(int n1, int n2, const rdgear::Params& P, const Eigen::Vector3d& axis1,
                    const Eigen::Vector3d& axis2, std::string* note) {
    if (n1 < 0 || n2 < 0 || n1 == n2) throw std::runtime_error("add_gear: two different nodes are required");
    GearPair g;
    g.n1 = n1;
    g.n2 = n2;
    g.axis1 = axis1;
    g.axis2 = axis2;
    g.mesh.P = P;
    NodeKin k1, k2;  // the reference: current node positions and orientations, at rest
    k1.x = nodes[n1].x0;
    k1.R = nodes[n1].Cref;
    k2.x = nodes[n2].x0;
    k2.R = nodes[n2].Cref;
    k1.v = k1.w = k2.v = k2.w = Eigen::Vector3d::Zero();
    rdgear::State s;
    gear_state(k1, k2, s);
    char msg[320] = "";
    const int rc = g.mesh.init(s, axis1.data(), axis2.data(), msg, int(sizeof msg));
    if (rc == 1) throw std::runtime_error(std::string("add_gear: ") + msg);
    if (note) *note = rc == 2 ? msg : "";
    gears.push_back(g);
    return int(gears.size()) - 1;
}

// engine element from the engine file at path or, if text is given, from that text (path then names it)
static int add_engine_from(Model& m, const std::string& path, const std::string* text, rdengine::Params P,
                           const std::vector<int>& nodes_) {
    if (nodes_.size() > size_t(rdengine::MAXN)) throw std::runtime_error("add_engine: too many attached nodes");
    for (int n : nodes_)
        if (n < 0 || n >= int(m.nodes.size())) throw std::runtime_error("add_engine: invalid node");
    P.nnode = int(nodes_.size());
    if (P.casing >= P.nnode) throw std::runtime_error("add_engine: the casing slot is not an attached node");
    if (P.nspool < 1 || P.nspool > GP_MAXSPOOL) throw std::runtime_error("add_engine: invalid number of spools");
    P.ndof = 0;
    for (int k = 0; k < P.nspool; ++k) {
        rdengine::SpoolSpec& sp = P.sp[k];
        if (sp.mode == 1) {
            if (sp.out >= P.nnode || !(sp.J > 0.0))
                throw std::runtime_error("add_engine: internal spool needs a positive inertia and a valid output slot");
            sp.idof = P.ndof;
            P.ndof += sp.out >= 0 ? 2 : 1;
        } else if (sp.mode == 0 || sp.mode == 2) {
            if (sp.node < 0 || sp.node >= P.nnode) throw std::runtime_error("add_engine: invalid spool node slot");
        } else {
            throw std::runtime_error("add_engine: invalid spool mode");
        }
    }
    EngineElem e;
    e.core.P = P;
    e.path = path;
    e.nodes = nodes_;
    char msg[512] = "";
    const int rc = text ? e.core.init_text(text->c_str(), path.c_str(), msg, int(sizeof msg))
                        : e.core.init(path.c_str(), msg, int(sizeof msg));
    if (e.core.gp) e.gp.reset(e.core.gp, gp_free);
    if (rc != 0) throw std::runtime_error(std::string("add_engine: ") + msg);
    m.engines.push_back(e);
    return int(m.engines.size()) - 1;
}

int Model::add_engine(const std::string& path, rdengine::Params P, const std::vector<int>& nodes_) {
    return add_engine_from(*this, path, nullptr, P, nodes_);
}

int Model::add_engine_text(const std::string& text, const std::string& label, rdengine::Params P,
                           const std::vector<int>& nodes_) {
    return add_engine_from(*this, label, &text, P, nodes_);
}

int Model::add_governor(rdgovernor::Params P, const std::vector<int>& nodes_, std::function<double(double)> om_ref) {
    if (nodes_.empty() || nodes_.size() > 2) throw std::runtime_error("add_governor: one or two nodes are required");
    for (int n : nodes_)
        if (n < 0 || n >= int(nodes.size())) throw std::runtime_error("add_governor: invalid node");
    if (!(P.tau > 0.0)) throw std::runtime_error("add_governor: the actuator lag must be positive");
    if (P.kd != 0.0 && !(P.tau_d > 0.0)) throw std::runtime_error("add_governor: the filter time must be positive");
    if (P.has_limits && !(P.hi > P.lo)) throw std::runtime_error("add_governor: invalid limits");
    const double na = std::sqrt(P.a0[0] * P.a0[0] + P.a0[1] * P.a0[1] + P.a0[2] * P.a0[2]);
    if (!(na > 0.0)) throw std::runtime_error("add_governor: zero axis");
    for (int i = 0; i < 3; ++i) P.a0[i] /= na;
    P.nnode = int(nodes_.size());
    P.finish();
    if (!P.y0_given) {  // the command of the initial integral state
        P.y0 = P.offset + P.ki * P.x0;
        if (P.has_limits && !P.limit_at_output) P.y0 = std::min(std::max(P.y0, P.lo), P.hi);
    }
    GovernorElem g;
    g.core.P = P;
    g.nodes = nodes_;
    g.om_ref = om_ref;
    governors.push_back(g);
    return int(governors.size()) - 1;
}

int Model::add_rotor(const Rotor& r) {
    auto fail = [](const std::string& w) { throw std::runtime_error("add_rotor: " + w); };
    if (r.NB < 1 || r.npb < 1 || int(r.points.size()) != r.NB * r.npb) fail("NB * npb points expected");
    if (r.hub >= int(nodes.size())) fail("bad hub node");
    if (!(r.a0.norm() > 0.0)) fail("zero axis");
    if (!(r.R > 0.0) || r.r_root < 0.0 || !(r.r_root < r.R)) fail("bad tip or root radius");
    if (!(r.rho > 0.0) || !(r.a_sound > 0.0)) fail("bad air density or speed of sound");
    if (r.inflow < INFLOW_NONE || r.inflow > INFLOW_WAKE) fail("bad inflow model");
    if (r.unsteady && !(r.lift_slope > 0.0)) fail("bad lift-curve slope");
    if (r.unsteady && r.slope_table) {
        if (!(r.slope_hi > r.slope_lo)) fail("empty angle range of the lift-curve slope");
        for (const AirfoilTable& A : r.tables)
            for (double mach : A.mach[0])
                if (table_lift_slope(A, r.slope_lo, r.slope_hi, mach) < 0.0)
                    fail("negative lift-curve slope of table " + A.name);
    }
    if (r.stall < STALL_NONE || r.stall > STALL_SNEL) fail("bad dynamic stall model");
    if (r.stall != STALL_NONE && !(r.fit_hi > r.fit_lo)) fail("empty fit range of the dynamic stall model");
    if (r.stall == STALL_SNEL && !(r.snel_ks > 0.0)) fail("Strouhal number of the Snel model must be positive");
    if (r.pitch_gov >= int(governors.size())) fail("bad pitch governor");
    if (r.wing && (r.NB != 1 || r.hub >= 0 || (r.inflow != INFLOW_NONE && r.inflow != INFLOW_WAKE) || r.pitch_gov >= 0))
        fail("a wing has one blade, no hub node, no inflow model but the wake and no pitch governor");
    if (r.inflow == INFLOW_WAKE) {
        const WakeOptions& w = r.vortex;
        if (r.npb < 2) fail("a lifting line with a wake needs two points or more");
        if (!(w.revolutions > 0.0) || w.steps_per_revolution < 4 || w.length < 0.0 || w.steps < 5 || w.speed < 0.0 ||
            w.core < 0.0 || w.growth < 0.0 || (!r.wing && w.revolutions * w.steps_per_revolution < 5.0))
            fail("bad options of the wake");
    }
    Rotor q = r;
    q.a0.normalize();
    q.sense = r.sense < 0.0 ? -1.0 : 1.0;
    q.wsum = 0.0;
    for (int k = 0; k < int(q.points.size()); ++k) {
        AeroPoint& p = q.points[k];
        if (p.elem < 0 || p.elem >= int(elems.size())) fail("point on a beam element that does not exist");
        if (p.table < 0 || p.table >= int(q.tables.size())) fail("point without airfoil table");
        if (p.blade != k / q.npb || p.station != k % q.npb) fail("points not in blade-major order");
        if (!(p.xi >= -1.0 && p.xi <= 1.0)) fail("point position outside its element");
        if (!(p.chord > 0.0) || !(p.weight > 0.0)) fail("point chord and weight must be positive");
        q.wsum += p.weight;
    }
    if (q.inflow == INFLOW_PETERS_HE) {
        peters_he_init(q.wake, q.ph_order);
        Eigen::Vector3d e = q.e_ref;
        if (!(e.norm() > 0.0)) {
            const Eigen::Vector3d v = q.v_air - va, vp = v - v.dot(q.a0) * q.a0;
            if (vp.norm() > 1e-9 * std::max(1.0, v.norm())) {
                e = vp;
            } else {
                int i = 0;
                for (int k = 1; k < 3; ++k)
                    if (std::fabs(q.a0[k]) < std::fabs(q.a0[i])) i = k;
                e = Eigen::Vector3d::Unit(i);
            }
        }
        const Eigen::Vector3d ep = e - e.dot(q.a0) * q.a0;
        if (!(ep.norm() > 1e-6 * e.norm())) fail("azimuth reference along the rotor axis");
        q.e_ref = ep.normalized();
    } else {
        q.wake = PetersHeWake();
    }
    q.fits.clear();
    if (q.stall != STALL_NONE) {
        q.fits.resize(q.tables.size());
        for (size_t i = 0; i < q.tables.size(); ++i) stall_fit(q.tables[i], q.fit_lo, q.fit_hi, q.fits[i]);
    }
    rotors.push_back(q);
    return int(rotors.size()) - 1;
}

void Model::init_element_states(Vec& y) const {
    for (const EngineElem& e : engines)
        for (int k = 0; k < e.core.P.nspool; ++k) {
            const rdengine::SpoolSpec& sp = e.core.P.sp[k];
            if (sp.mode != 1) continue;
            y[e.dof + sp.idof] = sp.omega0;
            if (sp.out >= 0) y[e.dof + sp.idof + 1] = sp.delta0;
        }
    for (const GovernorElem& g : governors) {
        const rdgovernor::Params& P = g.core.P;
        y[g.dof + P.iI] = P.x0;
        if (P.iD >= 0) y[g.dof + P.iD] = 0.0;
        y[g.dof + P.iY] = P.y0;
    }
}

static double input_at(const std::function<double(double)>& f, double t) { return f ? f(t) : 0.0; }

// fuel flow of an engine at the state y (governor output or schedule) and its derivative by the governor output state
static double engine_fuel(const Model& m, const EngineElem& e, const Vec& y, double t, double* dWf_dy) {
    if (e.fuel_gov < 0) {
        if (dWf_dy) *dWf_dy = 0.0;
        return input_at(e.Wf, t);
    }
    const GovernorElem& g = m.governors[e.fuel_gov];
    const double yv = y[g.dof + g.core.P.iY], out = g.core.output_value(yv);
    if (dWf_dy) *dWf_dy = out == yv ? 1.0 : 0.0;
    return out;
}

static void engine_state(const Model& m, const EngineElem& e, const Vec& y, const Vec& yd, double t, NodeKin* k,
                         rdengine::State& s, double* dWf_dy) {
    const rdengine::Params& P = e.core.P;
    for (int a = 0; a < P.nnode; ++a) {
        k[a] = node_kin(m, e.nodes[a], y, yd);
        for (int i = 0; i < 3; ++i) s.w[a][i] = k[a].w[i];
    }
    if (P.casing >= 0)
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) s.Rc[3 * i + j] = k[P.casing].R(i, j);
    for (int j = 0; j < P.ndof; ++j) {
        s.q[j] = y[e.dof + j];
        s.qp[j] = yd[e.dof + j];
    }
    for (int i = 0; i < 3; ++i) s.wf[i] = m.wa[i];
    s.active = !m.hold_states && t >= e.start ? 1 : 0;
    s.Wf = engine_fuel(m, e, y, t, dWf_dy);
    s.alt = input_at(e.alt, t);
    s.mach = input_at(e.mach, t);
    s.dT = input_at(e.dT, t);
    for (int q = 0; q < P.nspool; ++q) s.Qacc[q] = input_at(e.Qacc[q], t);
}

// derivative of the engine residuals by the gas-path torque of spool q: moments g T a on the spool or output node and
// -g T a on the casing; internal spools +T in their speed equation and -T a on the casing (rdengine_core.cpp)
static void engine_dRdT(const rdengine::Params& P, const double* a, int q, double* d, int nr) {
    std::fill(d, d + nr, 0.0);
    const rdengine::SpoolSpec& sp = P.sp[q];
    const int C = P.casing;
    if (sp.mode == 0 || sp.mode == 2) {
        const double g = sp.mode == 2 ? sp.ratio : 1.0;
        for (int i = 0; i < 3; ++i) {
            d[3 * sp.node + i] += g * a[i];
            if (C >= 0) d[3 * C + i] -= g * a[i];
        }
    } else {
        d[3 * P.nnode + sp.idof] = 1.0;
        if (C >= 0)
            for (int i = 0; i < 3; ++i) d[3 * C + i] -= a[i];
    }
}

static void governor_state(const Model& m, const GovernorElem& g, const Vec& y, const Vec& yd, double t, NodeKin* k,
                           rdgovernor::State& s) {
    const rdgovernor::Params& P = g.core.P;
    std::memset(&s, 0, sizeof s);
    s.Rc[0] = s.Rc[4] = s.Rc[8] = 1.0;
    for (int a = 0; a < P.nnode; ++a) {
        k[a] = node_kin(m, g.nodes[a], y, yd);
        for (int i = 0; i < 3; ++i) s.w[a][i] = k[a].w[i];
    }
    if (P.nnode == 2)
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) s.Rc[3 * i + j] = k[1].R(i, j);
    for (int j = 0; j < P.ndof; ++j) {
        s.q[j] = y[g.dof + j];
        s.qp[j] = yd[g.dof + j];
    }
    s.om_ref = input_at(g.om_ref, t);
}

// Jacobian entries of rows `rows` (global indices, -1 skipped) of a core with node slots `slots` (3 columns each,
// angular velocity / rotation increment) and then its own states at dof0: chain rule to [dthhat, dthhat'].
template <int LD>
static void core_jacobian(const Model& m, const int* rows, int nr, const std::vector<int>& slots, const NodeKin* k,
                          int dof0, int nd, const double (*JQ)[LD], const double (*JV)[LD], double cy, double cyd,
                          Triplets* trip) {
    const int nn = int(slots.size());
    for (int i = 0; i < nr; ++i) {
        if (rows[i] < 0) continue;
        for (int a = 0; a < nn; ++a) {
            const Node& n = m.nodes[slots[a]];
            if (n.fixed) continue;
            for (int jj = 0; jj < 3; ++jj) {
                double ka = 0.0, kd = 0.0;
                for (int l = 0; l < 3; ++l) {
                    ka += JQ[i][3 * a + l] * k[a].Jl(l, jj) + JV[i][3 * a + l] * k[a].dW(l, jj);
                    kd += JV[i][3 * a + l] * k[a].Jl(l, jj);
                }
                trip->emplace_back(rows[i], n.dof + 3 + jj, -(cy * ka + cyd * kd));
            }
        }
        for (int j = 0; j < nd; ++j)
            trip->emplace_back(rows[i], dof0 + j, -(cy * JQ[i][3 * nn + j] + cyd * JV[i][3 * nn + j]));
    }
}

Eigen::Vector3d Model::side_a_x0(int na, int nb, const Eigen::Vector3d& r0) const {
    return na >= 0 ? nodes[na].x0 : Eigen::Vector3d(nodes[nb].x0 - r0);
}

const Eigen::Matrix3d& Model::side_cref(int n) const {
    static const Eigen::Matrix3d I = Eigen::Matrix3d::Identity();
    return n >= 0 ? nodes[n].Cref : I;
}

void Model::number() {
    int k = 0;
    for (GebElement& e : elems) {
        e.dof = k;
        k += 18;
    }
    for (Node& n : nodes) {
        n.dof = n.fixed ? -1 : k;
        if (!n.fixed) k += 6;
    }
    for (RigidBody& b : bodies) {
        b.dof = k;
        k += 6;
    }
    for (Joint& j : joints) {
        j.nc = joint_constraint_count(j);
        j.dof = k;
        k += j.nc;
    }
    for (EngineElem& e : engines) {
        e.dof = k;
        k += e.core.P.ndof;
    }
    for (GovernorElem& g : governors) {
        g.dof = k;
        k += g.core.P.ndof;
    }
    for (Joint& j : joints) {
        j.gov_dof = -1;
        if (j.gov < 0) continue;
        const GovernorElem& g = governors[j.gov];
        j.gov_dof = g.dof + g.core.P.iY;
        j.gov_clip = g.core.P.has_limits && g.core.P.limit_at_output;
        j.gov_lo = g.core.P.lo;
        j.gov_hi = g.core.P.hi;
    }
    for (Rotor& rt : rotors) {
        rt.dof = k;
        k += rt.ninflow();
        rt.sdof = k;
        k += rt.nstall() * int(rt.points.size());
        rt.pitch_dof = -1;
        if (rt.pitch_gov >= 0) {
            const GovernorElem& g = governors[rt.pitch_gov];
            rt.pitch_dof = g.dof + g.core.P.iY;
            rt.pitch_clip = g.core.P.has_limits && g.core.P.limit_at_output;
            rt.pitch_lo = g.core.P.lo;
            rt.pitch_hi = g.core.P.hi;
        }
    }
    ndof = k;
    Eigen::Vector3d lo = nodes.empty() ? Eigen::Vector3d::Zero() : nodes[0].x0, hi = lo;
    for (const Node& n : nodes) {
        lo = lo.cwiseMin(n.x0);
        hi = hi.cwiseMax(n.x0);
    }
    Lc = std::max((hi - lo).norm(), 1e-12);
    double mb = 1e-300, Jb = 1e-300, Mt = 0.0, Jt = 0.0;
    for (const RigidBody& b : bodies) {
        const double J = b.Mass.block<3, 3>(3, 3).diagonal().maxCoeff();
        Lc = std::max({Lc, b.c.norm(), std::sqrt(J / b.mass)});
        mb = std::max(mb, b.mass);
        Jb = std::max(Jb, J);
        Mt += b.mass;
        Jt += J;
    }
    for (const RigidBody& b : bodies)  // the angular momentum of a point mass is zero: a scale for its updates
        if (!b.invertible) Jb = std::max(Jb, 1e-6 * b.mass * Lc * Lc);
    EAc = EIc = mc = ic = 1e-300;
    for (const GebElement& e : elems) {
        for (int i = 0; i < 3; ++i) {
            EAc = std::max(EAc, 1.0 / e.S(i, i));
            EIc = std::max(EIc, 1.0 / e.S(i + 3, i + 3));
            mc = std::max(mc, 1.0 / e.Minv(i, i));
            ic = std::max(ic, 1.0 / e.Minv(i + 3, i + 3));
        }
        Mt += e.mu * e.dL;
    }
    double kt = 0.0, kr = 0.0;
    for (const Spring& s : springs) {
        kt = std::max(kt, s.K.diagonal().head<3>().maxCoeff());
        kr = std::max(kr, s.K.diagonal().tail<3>().maxCoeff());
    }
    for (const GearPair& g : gears) {
        kt = std::max(kt, g.mesh.P.km);
        for (double k : g.mesh.P.tab_k) kt = std::max(kt, k);
    }
    if (!elems.empty()) {
        wc = std::sqrt(EIc / (mc * std::pow(Lc, 4)));
    } else {
        double w = wa.norm();
        if (Mt > 0.0) w = std::max(w, std::sqrt(kt / Mt));
        if (Jt > 0.0) w = std::max(w, std::sqrt(kr / Jt));
        wc = w > 0.0 ? w : 1.0;
    }
    double Fc = elems.empty() ? 1e-300 : EAc;
    Fc = std::max({Fc, Mt * (gravity.norm() + Lc * wc * wc), kt * Lc, kr});
    const double f[N_GROUPS] = {Lc, 1.0, EAc, EIc / Lc, mc * Lc * wc, ic * wc, mb * Lc * wc, Jb * wc, Fc, Fc * Lc};
    std::copy(f, f + N_GROUPS, floor);
    // engine and governor states: spool speed 1e3 rad/s, twist and integral states 1, governor outputs their range
    double wy = 1e-12;
    for (const GovernorElem& g : governors) {
        const rdgovernor::Params& P = g.core.P;
        wy = std::max({wy, std::fabs(P.offset), std::fabs(P.y0)});
        if (P.has_limits) wy = std::max({wy, std::fabs(P.lo), std::fabs(P.hi)});
    }
    floor[G_ENG_W] = 1e3;
    floor[G_ENG_D] = 1.0;
    floor[G_GOV_X] = 1.0;
    floor[G_GOV_Y] = wy;
    // induced velocities: the far-field air speed, at least 1 m/s
    double vr = 1.0;
    for (const Rotor& rt : rotors) vr = std::max(vr, rt.v_air.norm());
    floor[G_INFLOW] = vr;
    // dynamic stall states: coefficients, angles and dimensionless rates
    floor[G_STALL] = 1.0;
    // circulations: that velocity times half the largest chord
    double ch = 0.0;
    for (const Rotor& rt : rotors)
        for (const AeroPoint& p : rt.points) ch = std::max(ch, p.chord);
    floor[G_CIRC] = ch > 0.0 ? 0.5 * vr * ch : 1.0;
    define_wakes();
}

void Model::define_wakes() {
    int np = 0;
    for (Rotor& rt : rotors) {
        rt.wake_point = rt.has_wake() ? np : -1;
        if (rt.has_wake()) np += int(rt.points.size());
    }
    wake.clear(np);
    if (np == 0) return;
    typedef Eigen::Vector3d V;
    auto fail = [](const std::string& w) { throw std::runtime_error("wakes: " + w); };
    wake.va = va;
    wake.wa = wa;
    bool first = true;
    for (const Rotor& rt : rotors) {
        if (!rt.has_wake()) continue;
        if (first) wake.v_air = rt.v_air;
        else if ((rt.v_air - wake.v_air).norm() > 1e-9 * wake.v_air.norm())
            fail("the rotors and wings with a wake need the same air velocity");
        first = false;
    }
    // position on the undeformed reference line of the beams
    auto place = [&](const AeroPoint& p) {
        const GebElement& e = elems[p.elem];
        return V(e.rc + (0.5 * p.xi * e.dL) * e.R0.col(0));
    };
    // positions of the points along the line by the distances between them. The start of the line is the point for
    // which the weights integrate the position over the length exactly, as every quadrature rule for linear functions
    auto positions = [&](WakeLine& l, const std::vector<V>& x) {
        double at = 0.0, sum = 0.0;
        for (size_t j = 0; j < x.size(); ++j) {
            if (j) at += (x[j] - x[j - 1]).norm();
            l.s.push_back(at);
            l.length += l.weight[j];
            sum += l.weight[j] * at;
        }
        const double start = sum / l.length - 0.5 * l.length;
        for (double& s : l.s) s -= start;
    };
    auto put = [&](WakeLine& l, std::vector<V>& x, const Rotor& rt, int k) {
        const AeroPoint& p = rt.points[k];
        l.pts.push_back(rt.wake_point + k);
        l.weight.push_back(p.weight);
        l.chord.push_back(p.chord);
        x.push_back(place(p));
    };
    int group = 0;
    for (const Rotor& rt : rotors) {
        if (!rt.has_wake() || rt.wing) continue;
        for (int b = 0; b < rt.NB; ++b) {
            WakeLine l;
            l.name = rt.name + " blade " + std::to_string(b + 1);
            l.rotor = true;
            l.group = group;
            l.opt = rt.vortex;
            std::vector<V> x;
            for (int j = 0; j < rt.npb; ++j) put(l, x, rt, b * rt.npb + j);
            positions(l, x);
            wake.add(l);
        }
        ++group;
    }
    // wings: the end node of one chain is the start node of the next; where several chains meet, the pair with the
    // smallest change of direction forms one line
    std::vector<int> wings;
    for (int k = 0; k < int(rotors.size()); ++k)
        if (rotors[k].has_wake() && rotors[k].wing) wings.push_back(k);
    const int nw = int(wings.size());
    std::vector<int> next(nw, -1), prev(nw, -1);
    struct Pair {
        double c;
        int a, b;
    };
    std::vector<Pair> pairs;
    for (int a = 0; a < nw; ++a)
        for (int b = 0; b < nw; ++b) {
            const Rotor &ra = rotors[wings[a]], &rb = rotors[wings[b]];
            if (a == b || ra.line_last < 0 || ra.line_last != rb.line_first) continue;
            const V ta = elems[ra.points.back().elem].R0.col(0), tb = elems[rb.points.front().elem].R0.col(0);
            pairs.push_back({ta.dot(tb), a, b});
        }
    std::stable_sort(pairs.begin(), pairs.end(), [](const Pair& p, const Pair& q) { return p.c > q.c; });
    for (const Pair& p : pairs) {
        if (next[p.a] >= 0 || prev[p.b] >= 0) continue;
        int e = p.b;  // no closed line
        while (next[e] >= 0) e = next[e];
        if (e == p.a) continue;
        next[p.a] = p.b;
        prev[p.b] = p.a;
    }
    for (int a = 0; a < nw; ++a) {
        if (prev[a] >= 0) continue;
        WakeLine l;
        l.group = group++;
        l.opt = rotors[wings[a]].vortex;
        std::vector<V> x;
        for (int b = a; b >= 0; b = next[b]) {
            const Rotor& rt = rotors[wings[b]];
            if (!(rt.vortex == l.opt))
                fail("the wings " + l.name + " and " + rt.name + " join and need the same options");
            l.name += (b == a ? "" : "+") + rt.name;
            for (int k = 0; k < int(rt.points.size()); ++k) put(l, x, rt, k);
        }
        positions(l, x);
        wake.add(l);
    }
}

void Model::leave_out_airloads(const std::vector<int>& list) {
    for (Rotor& rt : rotors) rt.off = false;
    for (int k : list) rotors[k].off = true;
    define_wakes();
}

std::vector<int> Model::groups() const {
    std::vector<int> g(ndof, 0);
    for (const GebElement& e : elems)
        for (int i = 0; i < 18; ++i) g[e.dof + i] = i / 3;
    for (const Node& n : nodes)
        if (!n.fixed)
            for (int i = 0; i < 6; ++i) g[n.dof + i] = i / 3;
    for (const RigidBody& b : bodies)
        for (int i = 0; i < 6; ++i) g[b.dof + i] = i < 3 ? G_BODY_P : G_BODY_H;
    for (const Joint& j : joints)
        for (int i = 0; i < j.nc; ++i) g[j.dof + i] = i < 3 ? G_JOINT_F : G_JOINT_M;
    for (const EngineElem& e : engines)
        for (int k = 0; k < e.core.P.nspool; ++k) {
            const rdengine::SpoolSpec& sp = e.core.P.sp[k];
            if (sp.mode != 1) continue;
            g[e.dof + sp.idof] = G_ENG_W;
            if (sp.out >= 0) g[e.dof + sp.idof + 1] = G_ENG_D;
        }
    for (const GovernorElem& gv : governors) {
        const rdgovernor::Params& P = gv.core.P;
        g[gv.dof + P.iI] = G_GOV_X;
        if (P.iD >= 0) g[gv.dof + P.iD] = G_GOV_X;
        g[gv.dof + P.iY] = G_GOV_Y;
    }
    for (const Rotor& rt : rotors) {
        for (int i = 0; i < rt.ninflow(); ++i)
            g[rt.dof + i] = rt.inflow == INFLOW_WAKE && i % 4 == 3 ? G_CIRC : G_INFLOW;
        for (int i = 0; i < rt.nstall() * int(rt.points.size()); ++i) g[rt.sdof + i] = G_STALL;
    }
    return g;
}

static void orthonormalize(Eigen::Matrix3d& C) {
    Eigen::Vector3d c0 = C.col(0).normalized();
    Eigen::Vector3d c1 = (C.col(1) - C.col(1).dot(c0) * c0).normalized();
    C.col(0) = c0;
    C.col(1) = c1;
    C.col(2) = c0.cross(c1);
}

static void commit_rotation(Eigen::Matrix3d& Cref, Vec& y, Vec& yd, int i) {
    const Eigen::Vector3d th = y.segment<3>(i);
    const Eigen::Vector3d w = jac_left(th) * yd.segment<3>(i);
    Cref = rotmat(th) * Cref;
    orthonormalize(Cref);
    y.segment<3>(i).setZero();
    yd.segment<3>(i) = w;
}

Eigen::Matrix3d node_rotation(const Model& m, const Vec& y, int n) {
    if (n < 0) return Eigen::Matrix3d::Identity();
    const Node& nd = m.nodes[n];
    if (nd.fixed) return nd.Cref;
    return rotmat(Eigen::Vector3d(y.segment<3>(nd.dof + 3))) * nd.Cref;
}

void node_velocity(const Model& m, const Vec& y, const Vec& yd, int n, Eigen::Vector3d& v, Eigen::Vector3d& w) {
    const NodeKin k = node_kin(m, n, y, yd);
    v = m.va + m.wa.cross(k.x) + k.v;
    w = m.wa + k.w;
}

void Model::commit(Vec& y, Vec& yd) {
    for (EngineElem& e : engines) e.core.commit();
    for (GearPair& g : gears) {
        rdgear::State s;
        gear_state(node_kin(*this, g.n1, y, yd), node_kin(*this, g.n2, y, yd), s);
        rdgear::Output o;
        g.mesh.evaluate(s, o, false);
        g.mesh.commit(s, o);
    }
    for (Joint& j : joints) {
        if (j.type != JOINT_REVOLUTE) continue;
        Eigen::Matrix3d Q = node_rotation(*this, y, j.na).transpose() * node_rotation(*this, y, j.nb);
        orthonormalize(Q);
        j.phi_ref += j.n0.dot(logmap(Eigen::Matrix3d(j.Qref.transpose() * Q)));
        j.Qref = Q;
    }
    for (GebElement& e : elems) commit_rotation(e.Cref, y, yd, e.dof + 3);
    for (Node& n : nodes)
        if (!n.fixed) commit_rotation(n.Cref, y, yd, n.dof + 3);
}

// local indices of the 6 unknowns of node n (-1 for a fixed node or the ground)
static void node_idx(const Model& m, int n, int* idx) {
    const bool none = n < 0 || m.nodes[n].fixed;
    for (int i = 0; i < 6; ++i) idx[i] = none ? -1 : m.nodes[n].dof + i;
}

// add the local residual fn(z1, za, zda, out) of an element with N local unknowns at the global indices idx and,
// with trip, its Jacobian ce d/dz1 + cy d/dza + cyd d/dzda (every local pair, so the pattern never changes)
template <int N, class Fn>
static void add_local(const int* idx, const Vec& y1, const Vec& ya, const Vec& yda, double ce, double cy, double cyd,
                      Vec& r, Triplets* trip, Fn&& fn) {
    if (trip) {
        typedef Dual<N> D;
        D z1[N], za[N], zda[N], out[N];
        for (int k = 0; k < N; ++k) {
            if (idx[k] >= 0) {
                z1[k] = D(y1[idx[k]], k, ce);
                za[k] = D(ya[idx[k]], k, cy);
                zda[k] = D(yda[idx[k]], k, cyd);
            } else {
                z1[k] = za[k] = zda[k] = D(0.0);
            }
        }
        fn(z1, za, zda, out);
        for (int i = 0; i < N; ++i) {
            if (idx[i] < 0) continue;
            r[idx[i]] += out[i].v;
            for (int k = 0; k < N; ++k)
                if (idx[k] >= 0) trip->emplace_back(idx[i], idx[k], out[i].d[k]);
        }
    } else {
        double z1[N], za[N], zda[N], out[N];
        for (int k = 0; k < N; ++k) {
            z1[k] = idx[k] >= 0 ? y1[idx[k]] : 0.0;
            za[k] = idx[k] >= 0 ? ya[idx[k]] : 0.0;
            zda[k] = idx[k] >= 0 ? yda[idx[k]] : 0.0;
            out[k] = 0.0;
        }
        fn(z1, za, zda, out);
        for (int i = 0; i < N; ++i)
            if (idx[i] >= 0) r[idx[i]] += out[i];
    }
}

// as add_local for a residual whose rows (out_idx, NO) differ from its inputs (in_idx, NI)
template <int NI, int NO, class Fn>
static void add_local_rect(const int* in_idx, const int* out_idx, const Vec& y1, const Vec& ya, const Vec& yda,
                           double ce, double cy, double cyd, Vec& r, Triplets* trip, Fn&& fn) {
    if (trip) {
        typedef Dual<NI> D;
        D z1[NI], za[NI], zda[NI], out[NO];
        for (int k = 0; k < NI; ++k) {
            if (in_idx[k] >= 0) {
                z1[k] = D(y1[in_idx[k]], k, ce);
                za[k] = D(ya[in_idx[k]], k, cy);
                zda[k] = D(yda[in_idx[k]], k, cyd);
            } else {
                z1[k] = za[k] = zda[k] = D(0.0);
            }
        }
        fn(z1, za, zda, out);
        for (int i = 0; i < NO; ++i) {
            if (out_idx[i] < 0) continue;
            r[out_idx[i]] += out[i].v;
            for (int k = 0; k < NI; ++k)
                if (in_idx[k] >= 0) trip->emplace_back(out_idx[i], in_idx[k], out[i].d[k]);
        }
    } else {
        double z1[NI], za[NI], zda[NI], out[NO];
        for (int k = 0; k < NI; ++k) {
            z1[k] = in_idx[k] >= 0 ? y1[in_idx[k]] : 0.0;
            za[k] = in_idx[k] >= 0 ? ya[in_idx[k]] : 0.0;
            zda[k] = in_idx[k] >= 0 ? yda[in_idx[k]] : 0.0;
        }
        fn(z1, za, zda, out);
        for (int i = 0; i < NO; ++i)
            if (out_idx[i] >= 0) r[out_idx[i]] += out[i];
    }
}

#define RD_SCALAR(out) typename std::remove_pointer<decltype(out)>::type

// Jacobian assembly of count independent items with NI local inputs and NO local rows on m.threads threads.
// setup(k, in, out) gives the global indices of item k and eval(k, z1, za, zda, out) its local residual. Each item is
// seeded and evaluated as in add_local_rect into its own buffer; the buffers are then added to r and to the triplets
// in item order, which are the operations of the serial loop (identical results for any number of threads).
template <int NI, int NO>
struct LocalJac {
    int in[NI], out[NO];
    double v[NO];
    double d[NO][NI];
};

template <int NI, int NO, class Setup, class Eval>
static void add_locals_parallel(const Model& m, int count, const Vec& y1, const Vec& ya, const Vec& yda, double ce,
                                double cy, double cyd, Vec& r, Triplets* trip, const Setup& setup, const Eval& eval) {
    // reused across calls of the calling thread; the workers reach it through the reference (a thread_local named
    // inside the lambda would be the worker's own, empty buffer)
    static thread_local std::vector<LocalJac<NI, NO>> tl_buf;
    std::vector<LocalJac<NI, NO>>& buf = tl_buf;
    if (int(buf.size()) < count) buf.resize(count);
    parallel_for(count, m.threads, [&](int k) {
        typedef Dual<NI> D;
        LocalJac<NI, NO>& b = buf[k];
        setup(k, b.in, b.out);
        D z1[NI], za[NI], zda[NI], out[NO];
        for (int i = 0; i < NI; ++i) {
            if (b.in[i] >= 0) {
                z1[i] = D(y1[b.in[i]], i, ce);
                za[i] = D(ya[b.in[i]], i, cy);
                zda[i] = D(yda[b.in[i]], i, cyd);
            } else {
                z1[i] = za[i] = zda[i] = D(0.0);
            }
        }
        eval(k, z1, za, zda, out);
        for (int i = 0; i < NO; ++i) {
            b.v[i] = out[i].v;
            for (int j = 0; j < NI; ++j) b.d[i][j] = out[i].d[j];
        }
    });
    for (int k = 0; k < count; ++k) {
        const LocalJac<NI, NO>& b = buf[k];
        for (int i = 0; i < NO; ++i) {
            if (b.out[i] < 0) continue;
            r[b.out[i]] += b.v[i];
            for (int j = 0; j < NI; ++j)
                if (b.in[j] >= 0) trip->emplace_back(b.out[i], b.in[j], b.d[i][j]);
        }
    }
}

// buffer of a Peters-He point for the parallel assembly: inputs, rows, values, derivatives (row-major, ni per row)
// and the wake harmonics at the alpha point (hv) and at the end of the step (hv1)
struct PhPointBuf {
    std::vector<int> in, outi;
    std::vector<double> v, d, hv, hv1;
};

// Peters-He wake of rotor rt without the point loads, g = R M (ad + Omega_f K a) + 2 L^-1 V a (aero.hpp), at the hub
// node unknowns zh (zero without hub node), the states a and their rates ad; with Ga, the derivatives dg/da (dense)
// and dg/dzh (Gh)
static void peters_he_rotor(const Model& m, const Rotor& rt, const double* zh, const double* a, const double* ad,
                            Eigen::VectorXd& g, Eigen::MatrixXd* Ga, Eigen::MatrixXd* Gh) {
    typedef Dual<7> D;
    typedef V3<D> V;
    typedef M3<D> M;
    using std::abs;
    using std::sqrt;
    const PetersHeWake& w = rt.wake;
    const int nt = w.ntot;
    V ax, c;
    if (rt.hub >= 0) {
        D z[6];
        for (int i = 0; i < 6; ++i) z[i] = D(zh[i], i, 1.0);
        const M Ch = rotmat(geb_v3(z + 3)) * m.nodes[rt.hub].Cref.cast<D>();
        ax = Ch * rt.a0.cast<D>();
        c = m.nodes[rt.hub].x0.cast<D>() + geb_v3(z) + Ch * rt.c0.cast<D>();
    } else {
        ax = rt.a0.cast<D>();
        c = rt.c0.cast<D>();
    }
    const V vrel = rt.v_air.cast<D>() - m.va.cast<D>() - m.wa.cast<D>().cross(c);
    const D Vax = -ax.dot(vrel);
    const V vip = vrel + Vax * ax;
    V ex = rt.e_ref.cast<D>();
    ex = ex - ex.dot(ax) * ax;
    ex = ex / sqrt(ex.squaredNorm());
    const V ey = rt.sense * ax.cross(ex);
    const D Vx = vip.dot(ex), Vy = vip.dot(ey);
    const D Of = rt.sense * m.wa.cast<D>().dot(ax);  // rate of the azimuth reference turning with the a frame
    const D a0 = D(a[0], 6, 1.0);
    const D vm = std::sqrt(3.0) * a0;
    const D Vz = Vax + vm;
    const D Vip2 = Vx * Vx + Vy * Vy;
    const D Vm = sqrt(Vip2 + Vz * Vz + 1e-24);
    const D Vbar = (Vip2 + Vz * (Vz + vm) + 1e-24) / Vm;
    const D den = Vm + abs(Vz);
    const D zx = Vx / den, zy = Vy / den;
    std::vector<D> L(nt * nt), b(nt);
    peters_he_L(w, zx, zy, L.data());
    b[0] = Vm * a0;
    for (int k = 1; k < nt; ++k) b[k] = Vbar * a[k];
    Eigen::MatrixXd L0(nt, nt);
    Eigen::VectorXd b0(nt);
    for (int i = 0; i < nt; ++i) {
        b0[i] = b[i].v;
        for (int k = 0; k < nt; ++k) L0(i, k) = L[i * nt + k].v;
    }
    const Eigen::PartialPivLU<Eigen::MatrixXd> lu(L0);
    const Eigen::VectorXd y0 = lu.solve(b0);
    // K a: (K a)_cos = -m a_sin, (K a)_sin = m a_cos of each harmonic m > 0 (state kp, factor f)
    std::vector<int> kp(nt, -1);
    std::vector<double> f(nt, 0.0);
    for (int k = w.off; k < w.ncos; ++k) {
        const int ks = w.ncos + k - w.off;
        kp[k] = ks;
        f[k] = -w.m[k];
        kp[ks] = k;
        f[ks] = w.m[k];
    }
    g.resize(nt);
    for (int k = 0; k < nt; ++k) {
        const double RM = rt.R * w.mass[w.cosine(k)];
        g[k] = RM * ad[k] + 2.0 * y0[k];
        if (kp[k] >= 0) g[k] += RM * Of.v * f[k] * a[kp[k]];
    }
    if (!Ga) return;
    Ga->resize(nt, nt);
    Gh->resize(nt, 6);
    Eigen::VectorXd rhs(nt);
    for (int s = 0; s < 7; ++s) {
        for (int i = 0; i < nt; ++i) {
            double t = b[i].d[s];
            for (int k = 0; k < nt; ++k) t -= L[i * nt + k].d[s] * y0[k];
            rhs[i] = t;
        }
        const Eigen::VectorXd dy = 2.0 * lu.solve(rhs);
        if (s < 6)
            Gh->col(s) = dy;
        else
            Ga->col(0) = dy;
    }
    const Eigen::MatrixXd Li = lu.inverse();
    for (int k = 1; k < nt; ++k) Ga->col(k) = (2.0 * Vbar.v) * Li.col(k);
    for (int k = 0; k < nt; ++k) {
        if (kp[k] < 0) continue;
        const double RM = rt.R * w.mass[w.cosine(k)];
        (*Ga)(k, kp[k]) += RM * Of.v * f[k];
        for (int s = 0; s < 6; ++s) (*Gh)(k, s) += RM * Of.d[s] * f[k] * a[kp[k]];
    }
}

// rotor rows of the Peters-He wake (peters_he_rotor) at the generalized-alpha point: states aw and rates adw there
static void peters_he_rotor_rows(const Model& m, const Rotor& rt, const Vec& ya, const std::vector<double>& aw,
                                 const std::vector<double>& adw, double cy, double cyd, Vec& r, Triplets* trip) {
    const int nt = rt.wake.ntot;
    int hi[6];
    node_idx(m, rt.hub, hi);
    double zh[6];
    for (int i = 0; i < 6; ++i) zh[i] = hi[i] >= 0 ? ya[hi[i]] : 0.0;
    Eigen::VectorXd g;
    Eigen::MatrixXd Ga, Gh;
    peters_he_rotor(m, rt, zh, aw.data(), adw.data(), g, trip ? &Ga : nullptr, trip ? &Gh : nullptr);
    for (int i = 0; i < nt; ++i) r[rt.dof + i] += g[i];
    if (!trip) return;
    for (int i = 0; i < nt; ++i) {
        for (int k = 0; k < nt; ++k)
            if (Ga(i, k) != 0.0) trip->emplace_back(rt.dof + i, rt.dof + k, cy * Ga(i, k));
        trip->emplace_back(rt.dof + i, rt.dof + i, cyd * rt.R * rt.wake.mass[rt.wake.cosine(i)]);
        for (int s = 0; s < 6; ++s)
            if (hi[s] >= 0 && Gh(i, s) != 0.0) trip->emplace_back(rt.dof + i, hi[s], cy * Gh(i, s));
    }
}

// rotor with the Peters-He wake: the point rows (node balance and the point shares of the state equations) and the
// rotor rows, all at the generalized-alpha point
static void assemble_peters_he(const Model& m, const Rotor& rt, const Eigen::Matrix3d& Ch, const Eigen::Vector3d& xh,
                               const Vec& ya, const Vec& yda, double cy, double cyd, double lam, Vec& r,
                               Triplets* trip) {
    const int nt = rt.wake.ntot;
    std::vector<double> aw(nt), adw(nt), hv(nt);
    for (int k = 0; k < nt; ++k) {
        aw[k] = ya[rt.dof + k];
        adw[k] = yda[rt.dof + k];
    }
    const int no = 12 + nt;
    std::vector<int> outi(no);
    for (int k = 0; k < nt; ++k) outi[12 + k] = rt.dof + k;
    const int np = int(rt.points.size());
    if (trip && m.threads > 1 && np > 1) {  // as the serial loop below, each point into its own buffer
        static thread_local std::vector<PhPointBuf> tl_buf;  // the workers use the caller's buffer (see above)
        std::vector<PhPointBuf>& buf = tl_buf;
        if (int(buf.size()) < np) buf.resize(np);
        parallel_for(np, m.threads, [&](int pk) {
            typedef Dual<AERO_NI> D;
            PhPointBuf& b = buf[pk];
            const AeroPoint& p = rt.points[pk];
            const GebElement& e = m.elems[p.elem];
            b.in.resize(AERO_NI);
            b.outi = outi;
            int* in = b.in.data();
            for (int i = 0; i < 18; ++i) in[i] = e.dof + i;
            in[18] = in[19] = -1;
            node_idx(m, rt.hub, in + 20);
            in[26] = rt.pitch_dof;
            node_idx(m, e.n1, b.outi.data());
            node_idx(m, e.n2, b.outi.data() + 6);
            D za[AERO_NI], zda[AERO_NI];
            std::vector<D> out(no);
            for (int k = 0; k < AERO_NI; ++k) za[k] = in[k] >= 0 ? D(ya[in[k]], k, cy) : D(0.0);
            za[18] = D(0.0, 18, cy);
            if (rt.unsteady)
                for (int k = 0; k < AERO_NI; ++k) zda[k] = in[k] >= 0 ? D(yda[in[k]], k, cyd) : D(0.0);
            b.hv.resize(nt);
            aero_point_residual_ph<D>(rt, p, e, Ch, xh, lam, aw.data(), za, out.data(), b.hv.data(),
                                      rt.unsteady ? zda : nullptr, m.wa.data());
            b.v.resize(no);
            b.d.resize(size_t(no) * AERO_NI);
            for (int i = 0; i < no; ++i) {
                b.v[i] = out[i].v;
                for (int k = 0; k < AERO_NI; ++k) b.d[size_t(i) * AERO_NI + k] = out[i].d[k];
            }
        });
        for (int pk = 0; pk < np; ++pk) {
            const PhPointBuf& b = buf[pk];
            const double* d = b.d.data();
            for (int i = 0; i < no; ++i) {
                if (b.outi[i] < 0) continue;
                r[b.outi[i]] += b.v[i];
                for (int k = 0; k < AERO_NI; ++k)
                    if (b.in[k] >= 0) trip->emplace_back(b.outi[i], b.in[k], d[size_t(i) * AERO_NI + k]);
                const double dl = d[size_t(i) * AERO_NI + 18];
                if (dl != 0.0)
                    for (int k = 0; k < nt; ++k) trip->emplace_back(b.outi[i], rt.dof + k, dl * b.hv[k]);
            }
        }
        peters_he_rotor_rows(m, rt, ya, aw, adw, cy, cyd, r, trip);
        return;
    }
    for (int pk = 0; pk < np; ++pk) {
        const AeroPoint& p = rt.points[pk];
        const GebElement& e = m.elems[p.elem];
        int in[AERO_NI];
        for (int i = 0; i < 18; ++i) in[i] = e.dof + i;
        in[18] = in[19] = -1;
        node_idx(m, rt.hub, in + 20);
        in[26] = rt.pitch_dof;
        node_idx(m, e.n1, outi.data());
        node_idx(m, e.n2, outi.data() + 6);
        if (trip) {
            typedef Dual<AERO_NI> D;
            D za[AERO_NI], zda[AERO_NI];
            std::vector<D> out(no);
            for (int k = 0; k < AERO_NI; ++k) za[k] = in[k] >= 0 ? D(ya[in[k]], k, cy) : D(0.0);
            za[18] = D(0.0, 18, cy);
            if (rt.unsteady)
                for (int k = 0; k < AERO_NI; ++k) zda[k] = in[k] >= 0 ? D(yda[in[k]], k, cyd) : D(0.0);
            aero_point_residual_ph<D>(rt, p, e, Ch, xh, lam, aw.data(), za, out.data(), hv.data(),
                                      rt.unsteady ? zda : nullptr, m.wa.data());
            for (int i = 0; i < no; ++i) {
                if (outi[i] < 0) continue;
                r[outi[i]] += out[i].v;
                for (int k = 0; k < AERO_NI; ++k)
                    if (in[k] >= 0) trip->emplace_back(outi[i], in[k], out[i].d[k]);
                const double dl = out[i].d[18];
                if (dl != 0.0)
                    for (int k = 0; k < nt; ++k) trip->emplace_back(outi[i], rt.dof + k, dl * hv[k]);
            }
        } else {
            double za[AERO_NI], zda[AERO_NI];
            std::vector<double> out(no);
            for (int k = 0; k < AERO_NI; ++k) {
                za[k] = in[k] >= 0 ? ya[in[k]] : 0.0;
                zda[k] = in[k] >= 0 ? yda[in[k]] : 0.0;
            }
            aero_point_residual_ph<double>(rt, p, e, Ch, xh, lam, aw.data(), za, out.data(), hv.data(),
                                           rt.unsteady ? zda : nullptr, m.wa.data());
            for (int i = 0; i < no; ++i)
                if (outi[i] >= 0) r[outi[i]] += out[i];
        }
    }
    peters_he_rotor_rows(m, rt, ya, aw, adw, cy, cyd, r, trip);
}

// rotor points with dynamic stall and momentum inflow (or none): inputs [AERO_NI | the NS stall unknowns of the point],
// rows [AERO_NO | NS] (aero_point_residual_stall)
template <int NS>
static void assemble_stall_points(const Model& m, const Rotor& rt, const Eigen::Matrix3d& Ch, const Eigen::Vector3d& xh,
                                  const Vec& y1, const Vec& ya, const Vec& yda, double ce, double cy, double cyd,
                                  double lam, Vec& r, Triplets* trip) {
    auto setup = [&](int k, int* in, int* outi) {
        const AeroPoint& p = rt.points[k];
        const GebElement& e = m.elems[p.elem];
        for (int i = 0; i < 18; ++i) in[i] = e.dof + i;
        const int fi = rt.inflow_dof(k);
        in[18] = outi[12] = fi;
        in[19] = outi[13] = rt.inflow == INFLOW_ANNULUS ? fi + 1 : -1;
        node_idx(m, rt.hub, in + 20);
        in[26] = rt.pitch_dof;
        node_idx(m, e.n1, outi);
        node_idx(m, e.n2, outi + 6);
        for (int i = 0; i < NS; ++i) in[AERO_NI + i] = outi[AERO_NO + i] = rt.stall_dof(k) + i;
    };
    auto eval = [&](int k, const auto* z1, const auto* za, const auto* zda, auto* out) {
        typedef RD_SCALAR(out) T;
        const AeroPoint& p = rt.points[k];
        aero_point_residual_stall<T>(rt, p, m.elems[p.elem], Ch, xh, lam, z1, za, zda, out, m.wa.data());
    };
    const int np = int(rt.points.size());
    if (trip && m.threads > 1 && np > 1) {
        add_locals_parallel<AERO_NI + NS, AERO_NO + NS>(m, np, y1, ya, yda, ce, cy, cyd, r, trip, setup, eval);
        return;
    }
    for (int k = 0; k < np; ++k) {
        int in[AERO_NI + NS], outi[AERO_NO + NS];
        setup(k, in, outi);
        add_local_rect<AERO_NI + NS, AERO_NO + NS>(
            in, outi, y1, ya, yda, ce, cy, cyd, r, trip,
            [&](const auto* z1, const auto* za, const auto* zda, auto* out) { eval(k, z1, za, zda, out); });
    }
}

// rotor with the Peters-He wake and dynamic stall: as assemble_peters_he with the NS stall unknowns of each point
// (aero_point_residual_ph_stall), whose algebraic rows hold at the end of the step
template <int NS>
static void assemble_peters_he_stall(const Model& m, const Rotor& rt, const Eigen::Matrix3d& Ch,
                                     const Eigen::Vector3d& xh, const Vec& y1, const Vec& ya, const Vec& yda,
                                     double ce, double cy, double cyd, double lam, Vec& r, Triplets* trip) {
    const int nt = rt.wake.ntot, ni = AERO_NI + NS, no = 12 + nt + NS;
    std::vector<double> aw(nt), aw1(nt), adw(nt), hv(nt), hv1(nt);
    for (int k = 0; k < nt; ++k) {
        aw[k] = ya[rt.dof + k];
        aw1[k] = y1[rt.dof + k];
        adw[k] = yda[rt.dof + k];
    }
    std::vector<int> outi(no);
    for (int k = 0; k < nt; ++k) outi[12 + k] = rt.dof + k;
    const int np = int(rt.points.size());
    if (trip && m.threads > 1 && np > 1) {  // as the serial loop below, each point into its own buffer
        static thread_local std::vector<PhPointBuf> tl_buf;  // the workers use the caller's buffer (see above)
        std::vector<PhPointBuf>& buf = tl_buf;
        if (int(buf.size()) < np) buf.resize(np);
        parallel_for(np, m.threads, [&](int pk) {
            typedef Dual<AERO_NI + NS> D;
            PhPointBuf& b = buf[pk];
            const AeroPoint& p = rt.points[pk];
            const GebElement& e = m.elems[p.elem];
            b.in.resize(ni);
            b.outi = outi;
            int* in = b.in.data();
            for (int i = 0; i < 18; ++i) in[i] = e.dof + i;
            in[18] = in[19] = -1;
            node_idx(m, rt.hub, in + 20);
            in[26] = rt.pitch_dof;
            for (int i = 0; i < NS; ++i) in[AERO_NI + i] = b.outi[12 + nt + i] = rt.stall_dof(pk) + i;
            node_idx(m, e.n1, b.outi.data());
            node_idx(m, e.n2, b.outi.data() + 6);
            D z1[AERO_NI + NS], za[AERO_NI + NS], zda[AERO_NI + NS];
            std::vector<D> out(no);
            for (int k = 0; k < ni; ++k) {
                if (in[k] >= 0) {
                    z1[k] = D(y1[in[k]], k, ce);
                    za[k] = D(ya[in[k]], k, cy);
                    zda[k] = D(yda[in[k]], k, cyd);
                } else {
                    z1[k] = za[k] = zda[k] = D(0.0);
                }
            }
            za[18] = D(0.0, 18, cy);  // induced velocity at za and at the end of the step
            z1[19] = D(0.0, 19, ce);
            b.hv.resize(nt);
            b.hv1.resize(nt);
            aero_point_residual_ph_stall<D>(rt, p, e, Ch, xh, lam, aw.data(), aw1.data(), z1, za, zda, out.data(),
                                            b.hv.data(), b.hv1.data(), m.wa.data());
            b.v.resize(no);
            b.d.resize(size_t(no) * ni);
            for (int i = 0; i < no; ++i) {
                b.v[i] = out[i].v;
                for (int k = 0; k < ni; ++k) b.d[size_t(i) * ni + k] = out[i].d[k];
            }
        });
        for (int pk = 0; pk < np; ++pk) {
            const PhPointBuf& b = buf[pk];
            const double* d = b.d.data();
            for (int i = 0; i < no; ++i) {
                if (b.outi[i] < 0) continue;
                r[b.outi[i]] += b.v[i];
                for (int k = 0; k < ni; ++k)
                    if (b.in[k] >= 0) trip->emplace_back(b.outi[i], b.in[k], d[size_t(i) * ni + k]);
                const double da = d[size_t(i) * ni + 18], d1 = d[size_t(i) * ni + 19];
                if (da != 0.0 || d1 != 0.0)
                    for (int k = 0; k < nt; ++k)
                        trip->emplace_back(b.outi[i], rt.dof + k, da * b.hv[k] + d1 * b.hv1[k]);
            }
        }
        peters_he_rotor_rows(m, rt, ya, aw, adw, cy, cyd, r, trip);
        return;
    }
    for (int pk = 0; pk < np; ++pk) {
        const AeroPoint& p = rt.points[pk];
        const GebElement& e = m.elems[p.elem];
        int in[AERO_NI + NS];
        for (int i = 0; i < 18; ++i) in[i] = e.dof + i;
        in[18] = in[19] = -1;
        node_idx(m, rt.hub, in + 20);
        in[26] = rt.pitch_dof;
        for (int i = 0; i < NS; ++i) in[AERO_NI + i] = outi[12 + nt + i] = rt.stall_dof(pk) + i;
        node_idx(m, e.n1, outi.data());
        node_idx(m, e.n2, outi.data() + 6);
        if (trip) {
            typedef Dual<AERO_NI + NS> D;
            D z1[AERO_NI + NS], za[AERO_NI + NS], zda[AERO_NI + NS];
            std::vector<D> out(no);
            for (int k = 0; k < ni; ++k) {
                if (in[k] >= 0) {
                    z1[k] = D(y1[in[k]], k, ce);
                    za[k] = D(ya[in[k]], k, cy);
                    zda[k] = D(yda[in[k]], k, cyd);
                } else {
                    z1[k] = za[k] = zda[k] = D(0.0);
                }
            }
            za[18] = D(0.0, 18, cy);  // induced velocity at za and at the end of the step
            z1[19] = D(0.0, 19, ce);
            aero_point_residual_ph_stall<D>(rt, p, e, Ch, xh, lam, aw.data(), aw1.data(), z1, za, zda, out.data(),
                                            hv.data(), hv1.data(), m.wa.data());
            for (int i = 0; i < no; ++i) {
                if (outi[i] < 0) continue;
                r[outi[i]] += out[i].v;
                for (int k = 0; k < ni; ++k)
                    if (in[k] >= 0) trip->emplace_back(outi[i], in[k], out[i].d[k]);
                const double da = out[i].d[18], d1 = out[i].d[19];
                if (da != 0.0 || d1 != 0.0)
                    for (int k = 0; k < nt; ++k) trip->emplace_back(outi[i], rt.dof + k, da * hv[k] + d1 * hv1[k]);
            }
        } else {
            double z1[AERO_NI + NS], za[AERO_NI + NS], zda[AERO_NI + NS];
            std::vector<double> out(no);
            for (int k = 0; k < ni; ++k) {
                z1[k] = in[k] >= 0 ? y1[in[k]] : 0.0;
                za[k] = in[k] >= 0 ? ya[in[k]] : 0.0;
                zda[k] = in[k] >= 0 ? yda[in[k]] : 0.0;
            }
            aero_point_residual_ph_stall<double>(rt, p, e, Ch, xh, lam, aw.data(), aw1.data(), z1, za, zda, out.data(),
                                                 hv.data(), hv1.data(), m.wa.data());
            for (int i = 0; i < no; ++i)
                if (outi[i] >= 0) r[outi[i]] += out[i];
        }
    }
    peters_he_rotor_rows(m, rt, ya, aw, adw, cy, cyd, r, trip);
}

// points of a rotor or wing with a vortex wake (aero_point_residual_wake) with NS stall unknowns per point
template <int NS>
static void assemble_wake_points(const Model& m, const Rotor& rt, const Eigen::Matrix3d& Ch, const Eigen::Vector3d& xh,
                                 const Vec& y1, const Vec& ya, const Vec& yda, double ce, double cy, double cyd,
                                 double lam, Vec& r, Triplets* trip) {
    auto setup = [&](int k, int* in, int* outi) {
        const AeroPoint& p = rt.points[k];
        const GebElement& e = m.elems[p.elem];
        for (int i = 0; i < 18; ++i) in[i] = e.dof + i;
        const int fi = rt.inflow_dof(k);
        for (int i = 0; i < 3; ++i) in[18 + i] = fi + i;
        node_idx(m, rt.hub, in + 21);
        in[27] = rt.pitch_dof;
        node_idx(m, e.n1, outi);
        node_idx(m, e.n2, outi + 6);
        outi[12] = fi + 3;
        for (int i = 0; i < NS; ++i) in[VORTEX_NI + i] = outi[VORTEX_NO + i] = rt.stall_dof(k) + i;
    };
    auto eval = [&](int k, const auto* z1, const auto* za, const auto* zda, auto* out) {
        typedef RD_SCALAR(out) T;
        const AeroPoint& p = rt.points[k];
        aero_point_residual_wake<T>(rt, p, m.elems[p.elem], Ch, xh, lam, z1, za, zda, out, m.wa.data());
    };
    const int np = int(rt.points.size());
    if (trip && m.threads > 1 && np > 1) {
        add_locals_parallel<VORTEX_NI + NS, VORTEX_NO + NS>(m, np, y1, ya, yda, ce, cy, cyd, r, trip, setup, eval);
    } else {
        for (int k = 0; k < np; ++k) {
            int in[VORTEX_NI + NS], outi[VORTEX_NO + NS];
            setup(k, in, outi);
            add_local_rect<VORTEX_NI + NS, VORTEX_NO + NS>(
                in, outi, y1, ya, yda, ce, cy, cyd, r, trip,
                [&](const auto* z1, const auto* za, const auto* zda, auto* out) { eval(k, z1, za, zda, out); });
        }
    }
    for (int k = 0; k < np; ++k) {  // the circulation in its own row
        const int i = rt.inflow_dof(k) + 3;
        r[i] += y1[i];
        if (trip) trip->emplace_back(i, i, ce);
    }
}

// induced velocities of the points with a vortex wake: v - A G - V0 = 0 at the end of the step (wake.hpp)
static void assemble_wakes(const Model& m, const Vec& y1, double ce, Vec& r, Triplets* trip) {
    const int np = m.wake.npoints();
    if (np == 0) return;
    std::vector<int> at;  // first unknown of each point
    for (const Rotor& rt : m.rotors)
        if (rt.has_wake())
            for (int k = 0; k < int(rt.points.size()); ++k) at.push_back(rt.inflow_dof(k));
    Vec G(np);
    for (int j = 0; j < np; ++j) G[j] = y1[at[j] + 3];
    const Vec v = m.wake.A * G + m.wake.V0;
    for (int i = 0; i < np; ++i)
        for (int c = 0; c < 3; ++c) {
            const int row = at[i] + c;
            r[row] += y1[row] - v[3 * i + c];
            if (!trip) continue;
            trip->emplace_back(row, row, ce);
            for (int j = 0; j < np; ++j) trip->emplace_back(row, at[j] + 3, -ce * m.wake.A(3 * i + c, j));
        }
}

void assemble(const Model& m, const Vec& y1, const Vec& ya, const Vec& yda, double ce, double cy, double cyd,
              double lam, Vec& r, Triplets* trip) {
    r.setZero(m.ndof);
    if (trip) trip->clear();
    const Eigen::Vector3d glam = lam * m.gravity;
    auto geb_setup = [&](int k, int* idx, int* rows) {
        const GebElement& e = m.elems[k];
        for (int i = 0; i < 18; ++i) idx[i] = e.dof + i;
        node_idx(m, e.n1, idx + 18);
        node_idx(m, e.n2, idx + 24);
        for (int i = 0; i < GEB_NZ; ++i) rows[i] = idx[i];
    };
    auto geb_eval = [&](int k, const auto* z1, const auto* za, const auto* zda, auto* out) {
        typedef RD_SCALAR(out) T;
        const GebElement& e = m.elems[k];
        geb_compat<T>(e, m.nodes[e.n1].Cref, m.nodes[e.n2].Cref, z1, out);
        geb_dynamic<T>(e, m.va, m.wa, za, zda, out + 12, glam);
    };
    const int ne = int(m.elems.size());
    if (trip && m.threads > 1 && ne > 1) {
        add_locals_parallel<GEB_NZ, GEB_NZ>(m, ne, y1, ya, yda, ce, cy, cyd, r, trip, geb_setup, geb_eval);
    } else {
        for (int k = 0; k < ne; ++k) {
            int idx[GEB_NZ], rows[GEB_NZ];
            geb_setup(k, idx, rows);
            add_local<GEB_NZ>(idx, y1, ya, yda, ce, cy, cyd, r, trip,
                              [&](const auto* z1, const auto* za, const auto* zda, auto* out) {
                                  geb_eval(k, z1, za, zda, out);
                              });
        }
    }
    for (const RigidBody& b : m.bodies) {
        const Node& n = m.nodes[b.node];
        int idx[12];
        for (int i = 0; i < 6; ++i) idx[i] = b.dof + i;
        node_idx(m, b.node, idx + 6);
        add_local<12>(idx, y1, ya, yda, ce, cy, cyd, r, trip,
                      [&](const auto*, const auto* za, const auto* zda, auto* out) {
                          typedef RD_SCALAR(out) T;
                          rb_residual<T>(b, n.x0, n.Cref, m.va, m.wa, glam, za, zda, out);
                      });
    }
    for (const Spring& s : m.springs) {
        const Eigen::Vector3d xa0 = m.side_a_x0(s.na, s.nb, s.r0), xb0 = m.nodes[s.nb].x0;
        const Eigen::Matrix3d& Ca = m.side_cref(s.na);
        const Eigen::Matrix3d& Cb = m.side_cref(s.nb);
        int idx[12];
        node_idx(m, s.na, idx);
        node_idx(m, s.nb, idx + 6);
        add_local<12>(idx, y1, ya, yda, ce, cy, cyd, r, trip,
                      [&](const auto*, const auto* za, const auto* zda, auto* out) {
                          typedef RD_SCALAR(out) T;
                          spring_residual<T>(s, xa0, xb0, Ca, Cb, m.va, m.wa, za, zda, out);
                      });
    }
    for (const RotaryLoad& L : m.rotary_loads) {
        const Eigen::Matrix3d& Ca = m.side_cref(L.na);
        const double T0 = L.torque ? lam * L.torque(m.time - m.alpha_shift) : 0.0;
        int idx[12];
        node_idx(m, L.na, idx);
        node_idx(m, L.nb, idx + 6);
        add_local<12>(idx, y1, ya, yda, ce, cy, cyd, r, trip,
                      [&](const auto*, const auto* za, const auto* zda, auto* out) {
                          typedef RD_SCALAR(out) T;
                          rotary_load_residual<T>(L, Ca, za, zda, T0, out);
                      });
    }
    for (const Joint& j : m.joints) {
        const Eigen::Vector3d xa0 = m.side_a_x0(j.na, j.nb, j.r0), xb0 = m.nodes[j.nb].x0;
        const Eigen::Matrix3d& Ca = m.side_cref(j.na);
        const Eigen::Matrix3d& Cb = m.side_cref(j.nb);
        int idx[19];
        for (int i = 0; i < 6; ++i) idx[i] = i < j.nc ? j.dof + i : -1;
        node_idx(m, j.na, idx + 6);
        node_idx(m, j.nb, idx + 12);
        // released drive: the drive torque of the balance equations is zero
        const bool released = j.released(m.time - m.alpha_shift);
        if (j.gov >= 0) {  // the output state of the governor is input 18 of the angle constraint
            idx[18] = j.gov_dof;
            add_local_rect<19, 18>(idx, idx, y1, ya, yda, ce, cy, cyd, r, trip,
                                   [&](const auto* z1, const auto* za, const auto*, auto* out) {
                                       typedef RD_SCALAR(out) T;
                                       joint_constraints<T>(j, xa0, xb0, Ca, Cb, m.time, z1, out, z1 + 18);
                                       joint_balance<T>(j, Ca, Cb, za, out);
                                   });
            continue;
        }
        add_local<18>(idx, y1, ya, yda, ce, cy, cyd, r, trip,
                      [&](const auto* z1, const auto* za, const auto*, auto* out) {
                          typedef RD_SCALAR(out) T;
                          joint_constraints<T>(j, xa0, xb0, Ca, Cb, m.time, z1, out);
                          if (released) out[5] = za[5];
                          joint_balance<T>(j, Ca, Cb, za, out);
                      });
    }
    for (const GearPair& g : m.gears) {
        const NodeKin k1 = node_kin(m, g.n1, ya, yda), k2 = node_kin(m, g.n2, ya, yda);
        rdgear::State s;
        gear_state(k1, k2, s);
        rdgear::Output o;
        g.mesh.evaluate(s, o, trip != nullptr);
        int idx[12];
        node_idx(m, g.n1, idx);
        node_idx(m, g.n2, idx + 6);
        for (int i = 0; i < 12; ++i)
            if (idx[i] >= 0) r[idx[i]] -= o.Q[i];
        if (!trip) continue;
        // chain rule from the core coordinates [x, psi] and [v, w] of each node to [uhat, dthhat] and their rates
        Eigen::Matrix<double, 12, 12> JQ, JV;
        for (int i = 0; i < 12; ++i)
            for (int j = 0; j < 12; ++j) {
                JQ(i, j) = o.JQ[i][j];
                JV(i, j) = o.JV[i][j];
            }
        Eigen::Matrix<double, 12, 12> Ka = JQ, Kd = JV;
        for (int b = 0; b < 2; ++b) {
            const NodeKin& k = b == 0 ? k1 : k2;
            const int c = 6 * b + 3;
            Ka.middleCols<3>(c) = JQ.middleCols<3>(c) * k.Jl + JV.middleCols<3>(c) * k.dW;
            Kd.middleCols<3>(c) = JV.middleCols<3>(c) * k.Jl;
        }
        for (int i = 0; i < 12; ++i) {
            if (idx[i] < 0) continue;
            for (int j = 0; j < 12; ++j)
                if (idx[j] >= 0) trip->emplace_back(idx[i], idx[j], -(cy * Ka(i, j) + cyd * Kd(i, j)));
        }
    }
    const double tb = m.time - m.alpha_shift;  // time of the balance equations
    for (const EngineElem& e : m.engines) {
        const rdengine::Params& P = e.core.P;
        const int nn = P.nnode, nd = P.ndof, nv = 3 * nn + nd, nr = nv + (P.thrust ? 3 : 0);
        if (m.hold_states) {  // static solution: the states are held by unit entries
            if (trip)
                for (int j = 0; j < nd; ++j) trip->emplace_back(e.dof + j, e.dof + j, 1.0);
            continue;
        }
        NodeKin k[rdengine::MAXN];
        rdengine::State s;
        double dWf_dy = 0.0;
        engine_state(m, e, ya, yda, tb, k, s, &dWf_dy);
        rdengine::Output o;
        e.core.evaluate(s, o, trip != nullptr);
        int rows[rdengine::MAXR];
        for (int a = 0; a < nn; ++a) {
            const Node& n = m.nodes[e.nodes[a]];
            for (int i = 0; i < 3; ++i) rows[3 * a + i] = n.fixed ? -1 : n.dof + 3 + i;
        }
        for (int j = 0; j < nd; ++j) rows[3 * nn + j] = e.dof + j;
        if (P.thrust) {  // force rows of the casing node
            const Node& n = m.nodes[e.nodes[P.casing]];
            for (int i = 0; i < 3; ++i) rows[nv + i] = n.fixed ? -1 : n.dof + i;
        }
        for (int i = 0; i < nr; ++i)
            if (rows[i] >= 0) r[rows[i]] -= o.R[i];
        if (!trip) continue;
        core_jacobian<rdengine::MAXR>(m, rows, nr, e.nodes, k, e.dof, nd, o.JQ, o.JV, cy, cyd, trip);
        if (e.fuel_gov >= 0) {  // dR/dy = dR/dT dT/dWf dWf/dy at the governor output state, and the thrust rows
            double dQdWf[GP_MAXSPOOL] = {0.0, 0.0, 0.0, 0.0}, dFdWf = 0.0;
            if (dWf_dy != 0.0 && o.gas_status == 0) {
                gp_input in;
                gp_input_init(&in);
                for (int q = 0; q < P.nspool; ++q) {
                    in.N[q] = o.N[q];
                    in.Qx[q] = s.Qacc[q];
                }
                in.Wf = s.Wf;
                in.alt = s.alt;
                in.mach = s.mach;
                in.dT = s.dT;
                if (gp_tangent(e.core.gp, &in, &o.gas, nullptr, dQdWf) != 0)
                    std::fill(dQdWf, dQdWf + GP_MAXSPOOL, 0.0);
                if (P.thrust && gp_tangent_thrust(e.core.gp, &in, &o.gas, nullptr, &dFdWf) != 0) dFdWf = 0.0;
            }
            double dRdT[rdengine::MAXR], dRdy[rdengine::MAXR] = {0.0};
            for (int q = 0; q < P.nspool; ++q) {
                engine_dRdT(P, o.a, q, dRdT, nr);
                for (int i = 0; i < nr; ++i) dRdy[i] += dRdT[i] * dQdWf[q] * dWf_dy;
            }
            if (P.thrust)
                for (int i = 0; i < 3; ++i) dRdy[nv + i] += o.t[i] * dFdWf * dWf_dy;
            const GovernorElem& g = m.governors[e.fuel_gov];
            for (int i = 0; i < nr; ++i)
                if (rows[i] >= 0) trip->emplace_back(rows[i], g.dof + g.core.P.iY, -cy * dRdy[i]);
        }
    }
    for (const GovernorElem& g : m.governors) {
        const rdgovernor::Params& P = g.core.P;
        if (m.hold_states) {  // static solution: the states are held by unit entries
            if (trip)
                for (int j = 0; j < P.ndof; ++j) trip->emplace_back(g.dof + j, g.dof + j, 1.0);
            continue;
        }
        NodeKin k[2];
        rdgovernor::State s;
        governor_state(m, g, ya, yda, tb, k, s);
        rdgovernor::Output o;
        g.core.evaluate(s, o, trip != nullptr);
        int rows[3];
        for (int j = 0; j < P.ndof; ++j) {
            rows[j] = g.dof + j;
            r[rows[j]] -= o.R[j];
        }
        if (trip) core_jacobian<9>(m, rows, P.ndof, g.nodes, k, g.dof, P.ndof, o.JQ, o.JV, cy, cyd, trip);
    }
    for (const Rotor& rt : m.rotors) {
        if (rt.off) {  // the unknowns of the airloads are zero
            auto zero = [&](int first, int n) {
                for (int i = first; i < first + n; ++i) {
                    r[i] += y1[i];
                    if (trip) trip->emplace_back(i, i, ce);
                }
            };
            zero(rt.dof, rt.ninflow());
            zero(rt.sdof, rt.nstall() * int(rt.points.size()));
            continue;
        }
        const Eigen::Matrix3d Ch = rt.hub >= 0 ? m.nodes[rt.hub].Cref : Eigen::Matrix3d::Identity().eval();
        const Eigen::Vector3d xh = rt.hub >= 0 ? m.nodes[rt.hub].x0 : Eigen::Vector3d::Zero().eval();
        if (rt.inflow == INFLOW_PETERS_HE) {
            if (rt.stall == STALL_ONERA)
                assemble_peters_he_stall<9>(m, rt, Ch, xh, y1, ya, yda, ce, cy, cyd, lam, r, trip);
            else if (rt.stall == STALL_SNEL)
                assemble_peters_he_stall<5>(m, rt, Ch, xh, y1, ya, yda, ce, cy, cyd, lam, r, trip);
            else
                assemble_peters_he(m, rt, Ch, xh, ya, yda, cy, cyd, lam, r, trip);
            continue;
        }
        if (rt.inflow == INFLOW_WAKE) {
            if (rt.stall == STALL_ONERA)
                assemble_wake_points<9>(m, rt, Ch, xh, y1, ya, yda, ce, cy, cyd, lam, r, trip);
            else if (rt.stall == STALL_SNEL)
                assemble_wake_points<5>(m, rt, Ch, xh, y1, ya, yda, ce, cy, cyd, lam, r, trip);
            else
                assemble_wake_points<0>(m, rt, Ch, xh, y1, ya, yda, ce, cy, cyd, lam, r, trip);
            continue;
        }
        if (rt.stall == STALL_ONERA) {
            assemble_stall_points<9>(m, rt, Ch, xh, y1, ya, yda, ce, cy, cyd, lam, r, trip);
            continue;
        }
        if (rt.stall == STALL_SNEL) {
            assemble_stall_points<5>(m, rt, Ch, xh, y1, ya, yda, ce, cy, cyd, lam, r, trip);
            continue;
        }
        auto setup = [&](int k, int* in, int* outi) {
            const AeroPoint& p = rt.points[k];
            const GebElement& e = m.elems[p.elem];
            for (int i = 0; i < 18; ++i) in[i] = e.dof + i;
            const int fi = rt.inflow_dof(k);
            in[18] = outi[12] = fi;
            in[19] = outi[13] = rt.inflow == INFLOW_ANNULUS ? fi + 1 : -1;
            node_idx(m, rt.hub, in + 20);
            in[26] = rt.pitch_dof;
            node_idx(m, e.n1, outi);
            node_idx(m, e.n2, outi + 6);
        };
        auto eval = [&](int k, const auto* z1, const auto* za, const auto* zda, auto* out) {
            typedef RD_SCALAR(out) T;
            const AeroPoint& p = rt.points[k];
            aero_point_residual<T>(rt, p, m.elems[p.elem], Ch, xh, lam, z1, za, out, rt.unsteady ? zda : nullptr,
                                   m.wa.data());
        };
        const int np = int(rt.points.size());
        if (trip && m.threads > 1 && np > 1) {
            add_locals_parallel<AERO_NI, AERO_NO>(m, np, y1, ya, yda, ce, cy, cyd, r, trip, setup, eval);
            continue;
        }
        for (int k = 0; k < np; ++k) {
            int in[AERO_NI], outi[AERO_NO];
            setup(k, in, outi);
            add_local_rect<AERO_NI, AERO_NO>(
                in, outi, y1, ya, yda, ce, cy, cyd, r, trip,
                [&](const auto* z1, const auto* za, const auto* zda, auto* out) { eval(k, z1, za, zda, out); });
        }
    }
    assemble_wakes(m, y1, ce, r, trip);
    for (const Node& n : m.nodes)
        if (!n.fixed) r.segment<6>(n.dof) -= lam * n.load;
    if (!m.hold_states) return;
    for (const RotationHold& h : m.holds) {  // a . (moment balance) = 0 gives way to a . (rotation of the node) = 0
        const Node& n = m.nodes[h.node];
        if (n.fixed) continue;
        const int d = n.dof + 3;
        const Eigen::Vector3d& a = h.axis;
        const double k = m.EIc / m.Lc;  // moment for the size of the row
        r.segment<3>(d) -= a * a.dot(r.segment<3>(d));
        typedef Dual<3> D;
        V3<D> dth;
        for (int i = 0; i < 3; ++i) dth(i) = D(ya[d + i], i, cy);
        const V3<D> phi = logmap(M3<D>(rotmat(dth) * n.Cref.cast<D>()));
        const D turn = D(a[0]) * phi(0) + D(a[1]) * phi(1) + D(a[2]) * phi(2);
        r.segment<3>(d) += k * turn.v * a;
        if (!trip) continue;
        const size_t count = trip->size();
        for (size_t q = 0; q < count; ++q) {
            const int i = (*trip)[q].row() - d, col = (*trip)[q].col();
            const double v = (*trip)[q].value();
            if (i < 0 || i > 2) continue;
            for (int j = 0; j < 3; ++j) trip->emplace_back(d + j, col, -a[j] * a[i] * v);
        }
        for (int j = 0; j < 3; ++j)
            for (int i = 0; i < 3; ++i) trip->emplace_back(d + j, d + i, k * a[j] * turn.d[i]);
    }
}

#undef RD_SCALAR

static void gather(const Model& m, const Vec& y, const int* idx, int n, double* z) {
    for (int i = 0; i < n; ++i) z[i] = idx[i] >= 0 ? y[idx[i]] : 0.0;
    (void)m;
}

Vec6 joint_reaction(const Model& m, const Vec& y, int k) {
    const Joint& j = m.joints[k];
    int idx[18];
    for (int i = 0; i < 6; ++i) idx[i] = i < j.nc ? j.dof + i : -1;
    node_idx(m, j.na, idx + 6);
    node_idx(m, j.nb, idx + 12);
    double z[18];
    gather(m, y, idx, 18, z);
    Eigen::Vector3d F, Mb;
    joint_reactions<double>(j, m.side_cref(j.na), m.side_cref(j.nb), z, F, Mb);
    Vec6 out;
    out << F, Mb;
    return out;
}

// loads of point i of a rotor at the state y with the rates yd (null: circulatory loads only); z receives the inputs
// of the point after those of the element: [inflow 3 | hub node 6 | governor output 1]
static void point_state(const Model& m, const Rotor& rt, int i, const Vec& y, const Vec* yd, const double* aw,
                        AeroEval<double>& a, double* zi) {
    const AeroPoint& p = rt.points[i];
    const GebElement& e = m.elems[p.elem];
    int idx[28];
    for (int j = 0; j < 18; ++j) idx[j] = e.dof + j;
    const int fi = rt.inflow_dof(i);
    idx[18] = fi;
    idx[19] = rt.inflow == INFLOW_ANNULUS || rt.inflow == INFLOW_WAKE ? fi + 1 : -1;
    idx[20] = rt.inflow == INFLOW_WAKE ? fi + 2 : -1;
    node_idx(m, rt.hub, idx + 21);
    idx[27] = rt.pitch_dof;
    double z[28], zd[28];
    gather(m, y, idx, 28, z);
    const bool us = rt.unsteady && yd;
    if (us) gather(m, *yd, idx, 28, zd);
    std::vector<double> zs(rt.nstall());
    for (int j = 0; j < rt.nstall(); ++j) zs[j] = y[rt.stall_dof(i) + j];
    const Eigen::Matrix3d Ch = rt.hub >= 0 ? m.nodes[rt.hub].Cref : Eigen::Matrix3d::Identity().eval();
    const Eigen::Vector3d xh = rt.hub >= 0 ? m.nodes[rt.hub].x0 : Eigen::Vector3d::Zero().eval();
    aero_eval<double>(rt, p, e, Ch, xh, z, z + 18, z + 21, z + 27, a, aw, us ? zd : nullptr, m.wa.data(),
                      zs.empty() ? nullptr : zs.data());
    if (zi) std::copy(z + 18, z + 28, zi);
}

// direction of the axis of a rotor and its center at the state y
static void rotor_axis(const Model& m, const Vec& y, const Rotor& rt, Eigen::Vector3d& axis, Eigen::Vector3d& center) {
    axis = rt.a0;
    center = rt.c0;
    if (rt.hub < 0) return;
    const Eigen::Matrix3d C = node_rotation(m, y, rt.hub);
    const Node& nd = m.nodes[rt.hub];
    axis = C * rt.a0;
    center = nd.x0 + C * rt.c0;
    if (!nd.fixed) center += y.segment<3>(nd.dof);
}

std::vector<WakePoint> wake_points(const Model& m, const Vec& y, bool at_rest) {
    std::vector<WakePoint> p;
    for (const Rotor& rt : m.rotors) {
        if (!rt.has_wake()) continue;
        for (int i = 0; i < int(rt.points.size()); ++i) {
            AeroEval<double> a;
            point_state(m, rt, i, y, nullptr, nullptr, a, nullptr);
            WakePoint q;
            q.x = a.x_ac;
            q.v = at_rest ? Eigen::Vector3d(m.va + m.wa.cross(q.x)) : Eigen::Vector3d(a.v_ac);
            q.w = at_rest ? m.wa : Eigen::Vector3d(a.om);
            p.push_back(q);
        }
    }
    size_t at = p.size();  // the groups of lines: the rotors first (Model::define_wakes)
    p.resize(at + m.wake.groups());
    for (const Rotor& rt : m.rotors) {
        if (!rt.has_wake() || rt.wing) continue;
        Eigen::Vector3d axis;
        rotor_axis(m, y, rt, axis, p[at++].x);
    }
    return p;
}

Vec wake_circulations(const Model& m, const Vec& y) {
    Vec G(m.wake.npoints());
    int n = 0;
    for (const Rotor& rt : m.rotors)
        if (rt.has_wake())
            for (int i = 0; i < int(rt.points.size()); ++i) G[n++] = y[rt.inflow_dof(i) + 3];
    return G;
}

double wake_step(const Model& m, const Vec& y, const Vec& dy) {
    if (!m.wake.started) return 1.0;
    const double limit = 3.0 * 3.14159265358979323846 / 180.0;
    const Vec y1 = y + dy;
    double big = 0.0;
    for (const Rotor& rt : m.rotors) {
        if (!rt.has_wake()) continue;
        for (int i = 0; i < int(rt.points.size()); ++i) {
            AeroEval<double> a, b;
            point_state(m, rt, i, y, nullptr, nullptr, a, nullptr);
            point_state(m, rt, i, y1, nullptr, nullptr, b, nullptr);
            big = std::max(big, std::fabs(std::remainder(b.alpha - a.alpha, 6.28318530717958647693)));
        }
    }
    return big > limit ? limit / big : 1.0;
}

RotorOutput rotor_output(const Model& m, const Vec& y, int k, double lam, const Vec* yd) {
    const Rotor& rt = m.rotors[k];
    if (rt.off) lam = 0.0;
    RotorOutput o;
    double sw = 0.0;
    std::vector<double> aw(rt.ninflow());
    for (int k = 0; k < int(aw.size()); ++k) aw[k] = y[rt.dof + k];
    const bool ph = rt.inflow == INFLOW_PETERS_HE;
    for (int i = 0; i < int(rt.points.size()); ++i) {
        const AeroPoint& p = rt.points[i];
        AeroEval<double> a;
        double zi[10];
        point_state(m, rt, i, y, yd, ph ? aw.data() : nullptr, a, zi);
        RotorPointOutput q;
        q.r = a.r;
        q.alpha = a.alpha;
        q.mach = a.mach;
        q.W = a.W;
        q.cl = a.cl;
        q.cd = a.cd;
        q.cm = a.cm;
        q.va = rt.inflow == INFLOW_NONE ? 0.0 : ph ? a.lam : zi[0];
        q.vt = rt.inflow == INFLOW_ANNULUS ? zi[1] : 0.0;
        if (rt.inflow == INFLOW_WAKE) {  // components against the axis and in the direction of rotation
            q.v = Eigen::Vector3d(zi[0], zi[1], zi[2]);
            q.G = y[rt.inflow_dof(i) + 3];
            Eigen::Vector3d ax, c;
            rotor_axis(m, y, rt, ax, c);
            const Eigen::Vector3d t = rt.sense * ax.cross(Eigen::Vector3d(a.x_ac - c));
            q.va = -q.v.dot(ax);
            q.vt = !rt.wing && t.norm() > 0.0 ? q.v.dot(t.normalized()) : 0.0;
        }
        q.F = 1.0;
        if (rt.inflow == INFLOW_ANNULUS && (rt.tip_loss || rt.hub_loss))
            q.F = prandtl(rt, a.r, std::atan2(a.V + q.va, a.Vt - q.vt));
        q.dT = lam * a.dT;
        q.dQ = lam * a.dQ;
        o.points.push_back(q);
        o.T += p.weight * q.dT;
        o.Q += p.weight * q.dQ;
        o.force += (lam * p.weight) * a.f;
        o.moment += (lam * p.weight) * a.mc;
        o.P -= (lam * p.weight) * (a.f.dot(a.v) + a.m.dot(a.om));
        o.vi += q.va * a.r * p.weight;
        sw += a.r * p.weight;
    }
    if (sw > 0.0) o.vi /= sw;
    return o;
}

void rotary_load_output(const Model& m, const Vec& y, const Vec& yd, int k, double t, double lam, double& Omega,
                        double& T) {
    const RotaryLoad& L = m.rotary_loads[k];
    int idx[12];
    node_idx(m, L.na, idx);
    node_idx(m, L.nb, idx + 6);
    double z[12], zd[12], out[12];
    for (int i = 0; i < 12; ++i) {
        z[i] = idx[i] >= 0 ? y[idx[i]] : 0.0;
        zd[i] = idx[i] >= 0 ? yd[idx[i]] : 0.0;
    }
    rotary_load_residual<double>(L, m.side_cref(L.na), z, zd, L.torque ? lam * L.torque(t) : 0.0, out, &Omega, &T);
}

void Model::set_spring_law(int k, int kind, const double* p) {
    if (k < 0 || k >= int(springs.size())) throw std::runtime_error("set_spring_law: bad spring");
    if (kind != blaw::FILM && kind != blaw::CONTACT)
        throw std::runtime_error("set_spring_law: the law of a spring is a squeeze film or a contact");
    Spring& s = springs[k];
    if (s.stationary) throw std::runtime_error("set_spring_law: a stationary spring takes no law");
    s.law = kind;
    std::copy(p, p + blaw::kNpar, s.lawp);
}

Eigen::Matrix<double, kSpringAux, 1> spring_output(const Model& m, const Vec& y, const Vec& yd, int k) {
    const Spring& s = m.springs[k];
    int idx[12];
    node_idx(m, s.na, idx);
    node_idx(m, s.nb, idx + 6);
    double z[12], zd[12], out[12], aux[kSpringAux];
    gather(m, y, idx, 12, z);
    gather(m, yd, idx, 12, zd);
    spring_residual<double>(s, m.side_a_x0(s.na, s.nb, s.r0), m.nodes[s.nb].x0, m.side_cref(s.na),
                            m.side_cref(s.nb), m.va, m.wa, z, zd, out, nullptr, aux);
    Eigen::Matrix<double, kSpringAux, 1> v;
    for (int i = 0; i < kSpringAux; ++i) v[i] = aux[i];
    return v;
}

Vec6 spring_deformation(const Model& m, const Vec& y, int k) {
    const Spring& s = m.springs[k];
    int idx[12];
    node_idx(m, s.na, idx);
    node_idx(m, s.nb, idx + 6);
    double z[12], zd[12] = {0}, out[12], q[6];
    gather(m, y, idx, 12, z);
    spring_residual<double>(s, m.side_a_x0(s.na, s.nb, s.r0), m.nodes[s.nb].x0, m.side_cref(s.na),
                            m.side_cref(s.nb), m.va, m.wa, z, zd, out, q);
    Vec6 v;
    v << q[0], q[1], q[2], q[3], q[4], q[5];
    return v;
}

rdengine::Output engine_output(const Model& m, const Vec& y, const Vec& yd, int k, double t) {
    const EngineElem& e = m.engines[k];
    NodeKin kin[rdengine::MAXN];
    rdengine::State s;
    engine_state(m, e, y, yd, t, kin, s, nullptr);
    // the evaluation leaves the gas-path warm start, the last valid torques and the counters as they were: the gas
    // path is solved iteratively from the warm start, so an output request would otherwise change the next solution
    // at the level of the gas-path tolerance
    rdengine::Engine& c = e.core;
    double xlast[GP_MAXX], Tvalid[GP_MAXSPOOL], dTvalid[GP_MAXSPOOL][GP_MAXSPOOL];
    std::copy(c.xlast, c.xlast + GP_MAXX, xlast);
    std::copy(c.Tvalid, c.Tvalid + GP_MAXSPOOL, Tvalid);
    std::copy(&c.dTvalid[0][0], &c.dTvalid[0][0] + GP_MAXSPOOL * GP_MAXSPOOL, &dTvalid[0][0]);
    const int have_last = c.have_last, have_valid = c.have_valid;
    const long nfail = c.nfail, nsolve = c.nsolve;
    const gp_result last = c.last;
    const gp_input tried = c.tried, started = c.started, searched = c.searched;
    const int lost = c.lost, searches = c.searches;
    const long misses = c.misses;
    rdengine::Output o;
    c.evaluate(s, o, false);
    std::copy(xlast, xlast + GP_MAXX, c.xlast);
    std::copy(Tvalid, Tvalid + GP_MAXSPOOL, c.Tvalid);
    std::copy(&dTvalid[0][0], &dTvalid[0][0] + GP_MAXSPOOL * GP_MAXSPOOL, &c.dTvalid[0][0]);
    c.have_last = have_last;
    c.have_valid = have_valid;
    c.nfail = nfail;
    c.nsolve = nsolve;
    c.last = last;
    c.tried = tried;
    c.started = started;
    c.searched = searched;
    c.lost = lost;
    c.searches = searches;
    c.misses = misses;
    return o;
}

rdgovernor::Output governor_output(const Model& m, const Vec& y, const Vec& yd, int k, double t) {
    const GovernorElem& g = m.governors[k];
    NodeKin kin[2];
    rdgovernor::State s;
    governor_state(m, g, y, yd, t, kin, s);
    rdgovernor::Output o;
    g.core.evaluate(s, o, false);
    return o;
}

rdgear::Output gear_output(const Model& m, const Vec& y, const Vec& yd, int k) {
    const GearPair& g = m.gears[k];
    rdgear::State s;
    gear_state(node_kin(m, g.n1, y, yd), node_kin(m, g.n2, y, yd), s);
    rdgear::Output o;
    g.mesh.evaluate(s, o, false);
    return o;
}

// an update is small when, in every variable group, max|dy| <= rtol (max|y| + 1e-4 floor), with the group
// magnitudes of Model::number() (a strain or curvature of 1e-4, a velocity of 1e-4 Lc wc, ...)
bool Newton::small_update(const Model& m, const Vec& y, const Vec& dy) const {
    double ymax[N_GROUPS] = {0}, dmax[N_GROUPS] = {0};
    for (int i = 0; i < m.ndof; ++i) {
        ymax[grp_[i]] = std::max(ymax[grp_[i]], std::fabs(y[i]));
        dmax[grp_[i]] = std::max(dmax[grp_[i]], std::fabs(dy[i]));
    }
    for (int g = 0; g < N_GROUPS; ++g)
        if (dmax[g] > rtol * (ymax[g] + 1e-4 * m.floor[g])) return false;
    return true;
}

double Newton::update_ratio(const Model& m, const Vec& y, const Vec& dy) const {
    double ymax[N_GROUPS] = {0}, dmax[N_GROUPS] = {0};
    for (int i = 0; i < m.ndof; ++i) {
        ymax[grp_[i]] = std::max(ymax[grp_[i]], std::fabs(y[i]));
        dmax[grp_[i]] = std::max(dmax[grp_[i]], std::fabs(dy[i]));
    }
    double q = 0.0;
    for (int g = 0; g < N_GROUPS; ++g)
        if (dmax[g] > 0.0) q = std::max(q, dmax[g] / (rtol * (ymax[g] + 1e-4 * m.floor[g])));
    return q;
}

// true if every residual entry is within 1e3 roundoff units of the magnitude of the terms of its equation. The
// magnitude is sum_j |J_ij| a_j with the column magnitudes a_j = |y_j| + 1e-4 floor (the absolute part of the update
// tolerance) + |x0| for displacements (positions enter the residuals as x0 + u), plus the constant terms of the angle
// equation of a driven revolute joint, |phi_ref| + |angle(t)|, which the Jacobian does not see. Without them a
// driven joint at 268 rad stalls at its angle roundoff (5.7e-14 rad) while the drive-torque update stays above its
// tolerance (diag gov_newton). Gear meshes need no term: at tracked angles up to 1e6 rad the iteration converges by
// the update test (diag gear_floor).
static bool residual_at_roundoff(const Model& m, const std::vector<int>& grp, const Eigen::SparseMatrix<double>& J,
                                 const Vec& r, const Vec& y) {
    Vec a(m.ndof);
    for (int j = 0; j < m.ndof; ++j) a[j] = std::fabs(y[j]) + 1e-4 * m.floor[grp[j]];
    for (const Node& nd : m.nodes)
        if (!nd.fixed)
            for (int i = 0; i < 3; ++i) a[nd.dof + i] += std::fabs(nd.x0[i]);
    Vec S = Vec::Zero(r.size());
    for (int k = 0; k < J.outerSize(); ++k)
        for (Eigen::SparseMatrix<double>::InnerIterator it(J, k); it; ++it)
            S[it.row()] += std::fabs(it.value()) * a[it.col()];
    for (const Joint& j : m.joints)
        if (j.type == JOINT_REVOLUTE && j.driven() && !j.released(m.time - m.alpha_shift))
            S[j.dof + 5] += std::fabs(j.phi_ref) + (j.angle ? std::fabs(j.angle(m.time)) : 0.0);
    const double eps = std::numeric_limits<double>::epsilon();
    for (int i = 0; i < r.size(); ++i)
        if (std::fabs(r[i]) > 1e3 * eps * S[i]) return false;
    return true;
}

void Newton::fill_jacobian(int n) {
    const size_t nt = trip_.size();
    if (J_.rows() == n && J_.cols() == n && nt == pat_.size()) {
        double* v = J_.valuePtr();
        const Eigen::Triplet<double>* t = trip_.data();
        const PatEntry* q = pat_.data();
        size_t k = 0;
        for (; k < nt; ++k) {
            if (t[k].row() != q[k].row || t[k].col() != q[k].col) break;  // new pattern: rebuilt below
            const int p = q[k].pos;
            if (p < 0)
                v[~p] = t[k].value();
            else
                v[p] += t[k].value();
        }
        if (k == nt) return;
    }
    J_.resize(n, n);
    J_.setFromTriplets(trip_.begin(), trip_.end());
    analyzed_ = false;  // the factorization analyzes the new pattern
    pat_.resize(nt);
    std::vector<char> seen(J_.nonZeros(), 0);
    const int* outer = J_.outerIndexPtr();
    const int* inner = J_.innerIndexPtr();
    for (size_t k = 0; k < nt; ++k) {
        const int i = trip_[k].row(), j = trip_[k].col();
        const int p = int(std::lower_bound(inner + outer[j], inner + outer[j + 1], i) - inner);
        pat_[k] = {i, j, seen[p] ? p : ~p};
        seen[p] = 1;
    }
}

NewtonResult Newton::solve(const Model& m, Vec& y1, Vec& ya, Vec& yda, double cy, double cyd, double lam) {
    if (int(grp_.size()) != m.ndof) {
        grp_ = m.groups();
        analyzed_ = false;
        have_lu_ = false;
    }
    return update == EVERY_ITERATION ? solve_newton(m, y1, ya, yda, cy, cyd, lam)
                                     : solve_reuse(m, y1, ya, yda, cy, cyd, lam);
}

// static solutions: factor of the update that moves no journal of a law by more than half of its clearance. The
// Jacobian of a journal within the clearance does not contain the stiffness of the contact beyond it, and a whole
// update can alternate between a journal in the clearance and one far beyond it
static double law_step(const Model& m, const Vec& dy) {
    double s = 1.0;
    for (const Spring& q : m.springs) {
        if (!q.law || !(q.lawp[2] > 0.0)) continue;
        Eigen::Vector3d d = Eigen::Vector3d::Zero();
        if (q.nb >= 0 && !m.nodes[q.nb].fixed) d += dy.segment<3>(m.nodes[q.nb].dof);
        if (q.na >= 0 && !m.nodes[q.na].fixed) d -= dy.segment<3>(m.nodes[q.na].dof);
        const Eigen::Vector3d a = m.side_cref(q.na) * q.Q0.col(0);
        const double move = (d - a.dot(d) * a).norm();
        if (move > 0.5 * q.lawp[2]) s = std::min(s, 0.5 * q.lawp[2] / move);
    }
    return s;
}

// largest component of the rotation of a node in an update or a state [rad], infinite if a value is not finite
static double largest_turn(const Model& m, const Vec& dy) {
    if (!dy.allFinite()) return std::numeric_limits<double>::infinity();
    double turn = 0.0;
    for (const Node& n : m.nodes)
        if (!n.fixed) turn = std::max(turn, dy.segment<3>(n.dof + 3).cwiseAbs().maxCoeff());
    return turn;
}

// a static update that turns a node by more than 100 rad comes from a Jacobian that is singular but for roundoff
static bool wild(const Model& m, const Vec& dy) { return largest_turn(m, dy) > 100.0; }

NewtonResult Newton::solve_newton(const Model& m, Vec& y1, Vec& ya, Vec& yda, double cy, double cyd, double lam) {
    NewtonResult res;
    const Vec y1_0 = y1;
    Vec r(m.ndof), dy, d;
    const Eigen::SparseMatrix<double>& J = J_;
    for (int it = 0; it < maxit; ++it) {
        assemble(m, y1, ya, yda, 1.0, cy, cyd, lam, r, &trip_);
        res.rnorm.push_back(r.cwiseAbs().maxCoeff());
        fill_jacobian(m.ndof);
        if (!analyzed_) {
            lu_.analyzePattern(J);
            analyzed_ = true;
        }
        lu_.factorize(J);
        bool regular = lu_.info() == Eigen::Success;
        if (regular) dy = lu_.solve(-r);
        double rate = cyd;
        // a hinged part in a turning frame has no stiffness before the first iteration has given it its tension: this
        // iteration then takes the Jacobian of a motion at the rate of the frame, which contains the inertia. The
        // residual, and with it the solution, stays the same
        if (m.hold_states && it == 0 && m.wa.norm() > 0.0 && (!regular || wild(m, dy))) {
            rate = m.wa.norm();
            assemble(m, y1, ya, yda, 1.0, cy, rate, lam, r, &trip_);
            fill_jacobian(m.ndof);
            lu_.analyzePattern(J);
            analyzed_ = true;
            lu_.factorize(J);
            regular = lu_.info() == Eigen::Success;
            if (regular) dy = lu_.solve(-r);
        }
        if (!regular) throw std::runtime_error("Newton: singular Jacobian");
        ++jacobians;
        have_lu_ = true;
        lu_cy_ = cy;
        lu_cyd_ = rate;
        // the limits of the static solutions; in a time step that of the wakes, when four iterations have not
        // converged
        const double s = m.hold_states ? std::min(law_step(m, dy), wake_step(m, y1, dy))
                                       : it >= 4 ? wake_step(m, y1, dy) : 1.0;
        if (s < 1.0) dy *= s;
        if (m.hold_states) res.turn = std::max(res.turn, largest_turn(m, dy));
        y1 += dy;
        ya += cy * dy;
        yda += cyd * dy;
        res.iters = it + 1;
        if (it < 10 && correct_inflow(m, y1_0, dy, lam, y1, d)) {
            ya += cy * d;
            yda += cyd * d;
            continue;
        }
        if (small_update(m, y1, dy)) {
            res.converged = true;
            break;
        }
        if (it >= 2 && res.rnorm[it] > 0.9 * res.rnorm[it - 1] &&
            (update_ratio(m, y1, dy) <= 1e3 || residual_at_roundoff(m, grp_, J, r, y1 - dy))) {
            res.converged = res.at_floor = true;
            break;
        }
    }
    return res;
}

// iteration with the Jacobian and its LU factors reused (update EVERY_STEP or AS_NEEDED). Without a new Jacobian
// only the residual is assembled (no derivatives). The roundoff-floor test of Newton's method is applied only after
// two consecutive iterations with new Jacobians: with a reused one, a residual that does not decrease asks for a new
// Jacobian instead. A non-finite update ends the attempt: the update test skips NaN entries, and a reused LU, unlike
// a Jacobian formed at a NaN state (singular), gives a NaN update without an error.
NewtonResult Newton::solve_reuse(const Model& m, Vec& y1, Vec& ya, Vec& yda, double cy, double cyd, double lam) {
    NewtonResult res;
    const Vec y1_0 = y1, ya_0 = ya, yda_0 = yda;
    bool form = update == EVERY_STEP || !have_lu_ || cy != lu_cy_ || cyd != lu_cyd_;
    bool formed_prev = false;
    double q_prev = 0.0;
    Vec r(m.ndof), dy, d;
    for (int it = 0; it < maxit; ++it) {
        const bool formed = form;
        assemble(m, y1, ya, yda, 1.0, cy, cyd, lam, r, formed ? &trip_ : nullptr);
        res.rnorm.push_back(r.cwiseAbs().maxCoeff());
        if (formed) {
            fill_jacobian(m.ndof);
            if (!analyzed_) {
                lu_.analyzePattern(J_);
                analyzed_ = true;
            }
            lu_.factorize(J_);
            if (lu_.info() != Eigen::Success) throw std::runtime_error("Newton: singular Jacobian");
            ++jacobians;
            have_lu_ = true;
            lu_cy_ = cy;
            lu_cyd_ = cyd;
            form = false;
        }
        dy = lu_.solve(-r);
        res.iters = it + 1;
        if (!dy.allFinite()) break;
        y1 += dy;
        ya += cy * dy;
        yda += cyd * dy;
        if (it < 10 && correct_inflow(m, y1_0, dy, lam, y1, d)) {
            ya += cy * d;
            yda += cyd * d;
            formed_prev = false;
            q_prev = 0.0;
            form = true;
            continue;
        }
        if (small_update(m, y1, dy)) {
            res.converged = true;
            break;
        }
        const double q = update_ratio(m, y1, dy);
        if (it > 0 && q > reuse_rate * q_prev) form = true;  // slow: a new Jacobian at the next iteration
        if (formed && formed_prev && it >= 2 && res.rnorm[it] > 0.9 * res.rnorm[it - 1] &&
            (q <= 1e3 || residual_at_roundoff(m, grp_, J_, r, y1 - dy))) {
            res.converged = res.at_floor = true;
            break;
        }
        q_prev = q;
        formed_prev = formed;
    }
    if (res.converged) return res;
    // repeated from the starting point by Newton's method; the iterations of both attempts are counted
    ++repeats;
    y1 = y1_0;
    ya = ya_0;
    yda = yda_0;
    NewtonResult nr = solve_newton(m, y1, ya, yda, cy, cyd, lam);
    nr.iters += res.iters;
    return nr;
}

// the state y without its section forces, momenta and reactions
static Vec without_forces(const Model& m, Vec y) {
    for (const GebElement& e : m.elems) y.segment<12>(e.dof + 6).setZero();
    for (const RigidBody& b : m.bodies) y.segment<6>(b.dof).setZero();
    for (const Joint& j : m.joints) y.segment(j.dof, j.nc).setZero();
    return y;
}

NewtonResult Newton::solve_static(const Model& m, Vec& y, double lam) {
    const Vec given = y;
    start_inflow(m, y, lam, true);
    struct Hold {
        const Model& m;
        const bool was;
        explicit Hold(const Model& m_) : m(m_), was(m_.hold_states) { m.hold_states = true; }
        ~Hold() { m.hold_states = was; }
    } hold(m);
    const auto attempt = [&](Vec& at) {
        Vec ya = at, yda = Vec::Zero(m.ndof);
        return solve(m, at, ya, yda, 1.0, 0.0, lam);
    };
    const Vec start = y;
    NewtonResult res;
    std::exception_ptr failure;
    try {
        res = attempt(y);
    } catch (const std::runtime_error&) {
        failure = std::current_exception();
    }
    const bool solved = !failure && res.converged, small = solved && res.turn <= 0.5;
    // Loads can hold a part that nothing else holds, as gravity holds a pendulum. The equations are singular until the
    // forces of the state give this stiffness, and the iteration can end in an equilibrium that is not stable or on the
    // other side of a hinge. A solution near a loaded state, such as that of the load step before, is taken as it is
    const Vec bare = without_forces(m, given);
    if (small && bare != given) return res;
    Loose loose;
    if (m.wa.isZero(0.0) && m.va.isZero(0.0)) {
        loose = loose_parts(m, bare, 0.0);
    } else {  // the motion of the frame is a load as well
        Model still = m;
        still.wa.setZero();
        still.va.setZero();
        loose = loose_parts(still, bare, 0.0);
    }
    if (solved && loose.motions.empty()) return res;
    if (!loose.motions.empty()) {
        res.load_held = std::make_shared<const Loose>(loose);
        const int low = 2 * int(loose.motions.size()) + 6;
        if (small && loose_parts(m, y, lam).motions.empty() && growing_motions(m, y, lam, low).rates.empty())
            return res;
        if (stable_balance(*this, m, start, y, lam, low, res)) return res;
    }
    if (solved) return res;
    // a second attempt starts with the forces of the linearized equations. Its solution counts only if the state holds
    // every part
    const Vec change = change_to_balance(m, start, lam);
    if (change.size() > 0) {
        Vec other = start + change;
        try {
            NewtonResult again = attempt(other);
            if (again.converged) {
                const Loose left = loose_parts(m, other, lam);
                if (left.motions.empty() && left.joints.empty()) {
                    again.iters += res.iters;
                    y = other;
                    return again;
                }
            }
        } catch (const std::runtime_error&) {
        }
    }
    if (failure) std::rethrow_exception(failure);
    return res;
}

}  // namespace rd
