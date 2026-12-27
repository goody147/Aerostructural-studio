/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * model.hpp - lateral model of rotors and casings: data of the shafts, point bodies, disks, links, unbalances and
 * sensors.
 *
 * A model is a set of bodies connected by links:
 *   Shaft      a Timoshenko beam along the x axis (rotor shaft or casing) made of segments with constant section
 *              properties; speed_ratio = spin speed / reference speed (1 for the reference rotor, 0 for a part that
 *              does not turn, negative for a shaft that turns the other way). A spin table gives the spin speed
 *              against the reference speed in place of the ratio.
 *   PointBody  a lumped rigid body with its own node (bearing housing)
 *   Disk       a lumped mass and inertia at a station of a shaft
 *   Link       a linear spring and damper between two points, or between a point and the ground: 4 x 4 stiffness and
 *              damping matrices on the node unknowns, optionally at an axial offset from the points and with lateral
 *              coefficients tabulated against the reference speed or proportional to a power of it
 *   Law        a local nonlinear force law of a link (squeeze film, contact, or a linear law), which only the
 *              nonlinear run-up uses
 *   Unbalance, Sensor  excitation and output points
 * A point is a station x of a shaft or a point body (Ref).
 *
 * Node unknowns: [v, w, tz, b], the displacements along y and z and the slopes tz = dv/dx (rotation about z) and
 * b = dw/dx (minus the rotation about y). The spin is about +x; a forward whirl turns from +y to +z.
 */
#pragma once

#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include <Eigen/Dense>

namespace rd {
namespace lat {

typedef Eigen::Matrix<double, 4, 4> Mat4;

const int NDOF = 4;

struct Material {
    std::string name;
    double E = 0.0, nu = 0.0, rho = 0.0;
    double G() const { return E / (2.0 * (1.0 + nu)); }
};

// a point of the model: station x of a shaft, a point body (has_x false), or the ground (empty body name)
struct Ref {
    std::string body;
    double x = 0.0;
    bool has_x = false;
    bool ground() const { return body.empty(); }
};

// shaft segment x0..x1 with constant section properties. A, I, Ip (area, diametral and polar second moments) give the
// mass per length rho A, the rotary inertia rho I and the polar inertia rho Ip; Ik and Ak give the bending stiffness
// E Ik and the shear stiffness kappa G Ak. Values that are not given (NaN) default to Ip = 2 I, Ik = I, Ak = A.
struct Segment {
    double x0 = 0.0, x1 = 0.0, A = 0.0, I = 0.0;
    double Ip = std::numeric_limits<double>::quiet_NaN();
    double Ik = std::numeric_limits<double>::quiet_NaN();
    double Ak = std::numeric_limits<double>::quiet_NaN();
    double kappa = 0.9;
    int material = -1;  // index into Model::materials
};

// Spin speed of a body against the reference speed: linear interpolation, constant outside the table. A table of one
// point gives a body that turns at a constant speed whatever the reference speed.
struct SpinTable {
    std::vector<double> speed, spin;
    bool empty() const { return speed.empty(); }
    double at(double reference) const;
};

// nodes are placed at the segment ends, at every station referred to by a disk, link, unbalance or sensor, at the
// extra stations, and between them at equal distances of approximately h
struct Shaft {
    std::string name, role = "rotor";  // the role groups the kinetic-energy shares
    std::vector<Segment> segments;
    double speed_ratio = 0.0, h = 0.0;
    SpinTable spin_table;  // if not empty, the spin speed in place of speed_ratio x reference speed
    std::vector<double> extra_stations;
    double x0() const;
    double x1() const;
    bool turns() const { return speed_ratio != 0.0 || !spin_table.empty(); }
};

struct PointBody {
    std::string name, role = "hub";
    double m = 0.0, It = 0.0, Ip = 0.0, x = 0.0, speed_ratio = 0.0;
    SpinTable spin_table;
    bool turns() const { return speed_ratio != 0.0 || !spin_table.empty(); }
};

struct Disk {
    std::string name;
    Ref at;
    double m = 0.0, It = 0.0, Ip = 0.0;
};

// lateral coefficients against the reference speed: linear interpolation, constant outside the table
struct SpeedTable {
    std::vector<double> speed;
    std::vector<double> k[2][2], c[2][2];  // empty: not tabulated
    bool empty() const { return speed.empty(); }
};

// lateral coefficients proportional to a power of the reference speed: value x (|speed| / speed_ref)^exponent, where
// the value is the coefficient at the speed speed_ref
struct PowerLaw {
    double speed_ref = 0.0, exponent = 0.0;
    Eigen::Matrix2d k = Eigen::Matrix2d::Zero(), c = Eigen::Matrix2d::Zero();
    bool has_k[2][2] = {{false, false}, {false, false}}, has_c[2][2] = {{false, false}, {false, false}};
    bool empty() const;
    double scale(double speed) const;
};

// Local nonlinear force law of a link. d = u_a - u_b in y and z at the point where the link acts; the law gives the
// force on point a and the opposite force on point b. The nonlinear run-up uses the law; every linear analysis uses the
// coefficients K and C of the link, which hold, for example, the linearized damping of a squeeze film.
//   SQUEEZE_FILM  short bearing with open ends and a pi film (no supply pressure, no fluid inertia) with the factor
//                 viscosity x radius x length^3 / clearance^3; the film eccentricity is limited smoothly to eps_limit
//                 (width eps_width), and beyond the clearance the bore acts as in CONTACT
//   CONTACT       radial contact beyond the clearance: normal force k_contact a (1 + c_contact da/dt) of the
//                 penetration a, smoothed over w_pen (length) and w_force (force); optional Coulomb friction with the
//                 surface speed spin_ratio x speed x r_surface of the side a, regularized by tanh(v / v_friction)
//   LINEAR        F = -(k d + c d'), for checks of the nonlinear solution
struct Law {
    enum Type { NONE = 0, SQUEEZE_FILM, CONTACT, LINEAR };
    // coefficients of the link in the nonlinear run: its own (FULL), none (REMOVED), or K_lin and C_lin (REPLACED)
    enum LinearPart { FULL = 0, REMOVED, REPLACED };
    Type type = NONE;
    double center[2] = {0.0, 0.0};  // bore center relative to point b, in y and z
    // true: the bore center is the position of the journal at rest under the weight with the forces of all laws off
    // (a damper that is centered at assembly)
    bool center_static = false;
    double clearance = 0.0;         // radial
    double radius = 0.0, length = 0.0, viscosity = 0.0;  // SQUEEZE_FILM
    double eps_limit = 0.98, eps_width = 0.005, v_reg = 0.0;
    double k_contact = 1e8, c_contact = 0.0, w_pen = 1e-8, w_force = 0.01;
    double friction = 0.0, r_surface = 0.0, spin_ratio = 1.0, v_friction = 1e-3;  // CONTACT
    Eigen::Matrix2d k = Eigen::Matrix2d::Zero(), c = Eigen::Matrix2d::Zero();     // LINEAR
    // size of the link coordinates, to which the tolerances of the nonlinear solution are scaled; 0: the clearance,
    // or 1e-4 for a law without one
    double length_scale = 0.0;
    LinearPart linear_part = FULL;
    Mat4 K_lin = Mat4::Zero(), C_lin = Mat4::Zero();
};

// The force on point b is (K + i w C) (u_a - u_b) for a harmonic motion and the force on point a is the opposite;
// b is the ground when its body name is empty. K and C act on [v, w, tz, b] at the axial distance offset from the
// points, to which both ends are joined by rigid levers (v' = v + offset tz, w' = w + offset b).
struct Link {
    std::string name;
    Ref a, b;
    Mat4 K = Mat4::Zero(), C = Mat4::Zero();
    double offset = 0.0;
    SpeedTable table;
    PowerLaw power;
    Law law;
    bool speed_dependent() const { return !table.empty() || !power.empty(); }
    bool nonlinear() const { return law.type != Law::NONE; }
    // true if K or C joins the lateral and the tilt unknowns
    bool coupled() const;
    // K and C at the reference speed (the entries of the table and of the power law replace the lateral coefficients);
    // without with_power the entries of the power law are zero
    void matrices(double speed, Mat4& Kout, Mat4& Cout, bool with_power = true) const;
};

struct Unbalance {
    std::string name;
    Ref at;
    double U = 0.0;      // mass times eccentricity
    double phase = 0.0;  // rad
};

struct Sensor {
    enum Quantity { DISPLACEMENT = 0, VELOCITY, ACCELERATION };
    std::string name;
    Ref at;
    Quantity quantity = DISPLACEMENT;
};

struct Model {
    std::vector<Material> materials;
    std::vector<Shaft> shafts;
    std::vector<PointBody> points;
    std::vector<Disk> disks;
    std::vector<Link> links;
    std::vector<Unbalance> unbalances;
    std::vector<Sensor> sensors;
    // throws std::runtime_error for names used twice, points outside their shaft, gaps between segments, disks that
    // are not on a shaft, and invalid spin tables, speed tables and power laws
    void validate() const;
};

// rigid lever over the axial distance d: node unknowns at x to those at x + d
Mat4 lever(double d);

// linear interpolation, constant outside the table
double interpolate(double x, const std::vector<double>& xs, const std::vector<double>& ys);

}  // namespace lat
}  // namespace rd
