/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * wake.hpp - vortex wakes of lifting lines: the velocities that the vorticity left behind by rotor blades, wings and
 * tail surfaces induces at their aerodynamic points (Rotor::inflow INFLOW_WAKE, aero.hpp). Every wake acts on every
 * lifting line.
 *
 * Lifting line. A chain of n aerodynamic points at the positions s_j along the line, 0 < s_j < L: a blade of a rotor
 * or a wing. Wings whose chains join end to start (the left half from its tip to the root and the right half from the
 * root to its tip) form one line, so that the circulation is continuous across the root. Strip j around point j has
 * the circulation G_j about the direction of the line, positive for a lift along section axis 3, G = W c cl / 2 with
 * the speed W, the chord c and the lift coefficient cl of the section (Kutta and Joukowski).
 *
 * Trailing vortices. With s = L (1 - cos th) / 2 the n + 1 trailing vortices leave the line halfway between the points
 * in th, the first and the last one halfway between the end of the line and the nearest point. Vortex e has the
 * strength G_e-1 - G_e in the direction away from the line (G = 0 beyond the ends). A sum over discrete vortices
 * differs from the integral over a continuous sheet by the logarithm of the ratio of the spacings hl and hr (in th)
 * of the point from its neighbors, an end of the line taking the place of a neighbor that does not exist:
 *     v_j = ln(hr / hl) / (4 pi) dG/ds (t x s) / |t x s|^2,
 * t the direction of the wake at the point, s that of the line and dG/ds from the parabola through the three points.
 * This velocity is added to the sum.
 *
 * Wake of a line. Nodes r(k, e) and circulations g(k, j) at the ages k dtau, k = 0 .. K; the layer k = 0 lies on the
 * line (g = G). The vortex rings between two layers have the mean circulation of the layers, so the trailing vortices
 * have the strength of the differences between neighboring strips and the vortices along the line direction at layer k
 * that of the difference between neighboring rings (shed vorticity, zero in a steady state). In the a frame
 *     dr/dt = -dr/dtau + v_air - v_a - w_a x r + v_i(r),   dg/dt = -dg/dtau,
 * v_i the velocity induced by all wakes and lines (zero with a rigid wake geometry). The derivatives with respect to
 * the age are five-point differences biased against the direction of transport, and the equations are integrated with
 * the classical Runge-Kutta scheme in steps of at most dtau; the layer 0 moves with the line. The nodes stay at
 * fixed ages, so the age step does not depend on the time step. The induced velocities of the nodes, which take most
 * of the computing time, are evaluated once per age step and extrapolated linearly in time in axes that turn with the
 * line.
 *
 * Far wake. Beyond the last layer the trailing vortices continue with constant strength: those of a rotor for twice
 * the length of the wake, in cells of three age steps, those of a wing straight, along the air velocity plus the mean
 * induced velocity of the last layer, for 255 times the length of the wake. The far wake of a rotor moves with the
 * rotor relative to the air and with the mean axial velocity that the last layers have had since they left the blades
 * (their distance from the layers 0 along the axis divided by their age). The induced velocity of the last layer at
 * one time is no measure for it: in the disordered wake of a hovering rotor even its sign changes, and the far wake
 * would then lie in the disk. When the last layers are still near the disk (after a start from rest in still air, or
 * in a descent), the far wake leaves the rotor with the least speed v, v^2 = |w| S / (4 pi R^2), S the sum of the
 * strengths of its vortices times the squares of their radii at the blades: the induced velocity in hover that
 * momentum theory gives for its circulation. The rest of the helix of radius r of a rotor, from the end of its far
 * wake to infinity, acts as a line of vortex loops with the area vector -r^2 w / 2 per unit of age that begins at the
 * center x_F of the last nodes and has the direction u, the velocity of the wake relative to the rotor (w the angular
 * velocity). With d = x - x_F and w_n the part of w normal to u its velocity per unit strength is
 *     r^2 (w.u / (8 pi u^2) d / D^3 + w_n / (16 pi |u| D^2)),   D^2 = d.d + r^2 / 2,
 * for u parallel to w exact on the axis up to terms of the order (r / d)^4.
 *
 * Velocity of a straight vortex from a to b with the circulation G (Biot and Savart), r1 = x - a, r2 = x - b,
 * r0 = b - a:
 *     v = G / (4 pi) (r1 x r2) r0.(r1 / |r1| - r2 / |r2|) / (|r1 x r2|^2 + rc^2 |r0|^2),
 * rc^2 = core^2 + growth * age the square of the core radius. At the points of its own line a trailing vortex has no
 * core up to half a revolution of a rotor (a wing: at any age), and the shed vorticity has the core c / 4 of the
 * point, for which a line in a uniform stream with a wake of cells up to 4 c long has the lift deficiency of
 * Theodorsen within 2 percent up to the reduced frequency 0.2. For the velocities at the points the first cell of each
 * wake is divided at 0.05, 0.2 and 0.5 of the age step, with positions and circulations from the cubic polynomial
 * through the first four layers: the curvature of a helical vortex next to its blade is otherwise lost.
 *
 * Coupling. The induced velocities v (three components per point) and the circulations G (one per point) are unknowns
 * of the model with the equations
 *     v - A G - V0 = 0,   G - W c cl / 2 = 0
 * at the end of a time step (Model, aero_point_residual_wake). In a steady state A holds the whole wake and V0 = 0;
 * in a time step A holds the part of the circulation at the end of the step (the line and the first cell), V0 the
 * part of the older vorticity. Both are formed once per step with the wake at the end of the step, for which the
 * motion of the line is extrapolated as a screw motion and its circulation linearly; when the step has converged the
 * wake is advanced again with the motion and the circulation of the solution (WakeSystem::predict, accept).
 */
#pragma once

#include <string>
#include <vector>

#include <Eigen/Dense>

namespace rd {

typedef Eigen::Vector3d Vec3d;

struct WakeOptions {
    bool free_geometry = true;      // the nodes move with the air and the induced velocity; false: with the air
    bool shed = true;               // vorticity shed by a circulation that varies in time
    double revolutions = 2.0;       // rotor: length of the wake and age steps per revolution
    int steps_per_revolution = 36;
    double length = 0.0;            // wing: length of the wake [m] (0: twice the length of the lifting line) and
    int steps = 40;                 // number of its age steps
    double speed = 0.0;             // speed to which the age step refers, rotor [rad/s] or wing [m/s] (0: at the start)
    double core = 0.0;              // core radius at age zero [m] (0: half the mean chord)
    double growth = 0.0;            // rate of the square of the core radius [m^2/s]
    bool operator==(const WakeOptions& o) const {
        return free_geometry == o.free_geometry && shed == o.shed && revolutions == o.revolutions &&
               steps_per_revolution == o.steps_per_revolution && length == o.length && steps == o.steps &&
               speed == o.speed && core == o.core && growth == o.growth;
    }
};

// velocity at x of a straight vortex of unit circulation from a to b with the square rc2 of the core radius
Eigen::Vector3d vortex_segment(const Eigen::Vector3d& x, const Eigen::Vector3d& a, const Eigen::Vector3d& b,
                               double rc2);

// aerodynamic point at one time (a-frame axes): aerodynamic center, its inertial velocity and the inertial angular
// velocity of the section. After the points of a WakeSystem comes one entry per group of lines, of which x is the
// center of a rotor (not used for wings)
struct WakePoint {
    Eigen::Vector3d x = Eigen::Vector3d::Zero(), v = Eigen::Vector3d::Zero(), w = Eigen::Vector3d::Zero();
};

struct WakeLine {
    // definition
    std::string name;
    std::vector<int> pts;             // points of the system in the order along the line
    std::vector<double> s, weight, chord;
    double length = 0.0;
    bool rotor = false;               // blade of a rotor (else a wing)
    int group = 0;                    // lines that move as one body: the blades of a rotor
    WakeOptions opt;
    // layout (WakeSystem::add)
    int n = 0;
    std::vector<double> edge;         // positions of the trailing vortices
    std::vector<int> ej;              // vortex e lies at (1 - ew) x[ej] + ew x[ej + 1] of the points of the line
    std::vector<double> ew;
    std::vector<double> lg;           // logarithmic term: factors of G_j-1, G_j, G_j+1 (n x 3)
    double core2 = 0.0;
    // state: layer-major arrays
    int K = 0;
    double dtau = 0.0;
    std::vector<double> x;            // nodes, 3 (K + 1) (n + 1)
    std::vector<double> g;            // circulations, (K + 1) n
    std::vector<double> gdot;         // rate of the circulation in the last step
    std::vector<double> u0, u1;       // induced velocities of the nodes at the times WakeSystem::tu0 and tu1
    double age(int k) const { return k * dtau; }
    const double* node(int k, int e) const { return x.data() + 3 * (k * (n + 1) + e); }
};

class WakeSystem {
public:
    typedef Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> MatR;

    std::vector<WakeLine> lines;
    Vec3d v_air = Vec3d::Zero(), va = Vec3d::Zero(), wa = Vec3d::Zero();  // air velocity, motion of the a frame
    MatR A;                 // 3 npoints x npoints
    Eigen::VectorXd V0;     // 3 npoints
    bool started = false;   // the lines have a wake
    double time = 0.0;      // time of the state
    long evaluations = 0;   // of the induced velocities of the nodes

    int npoints() const { return int(line_.size()); }
    int groups() const { return groups_; }
    // removes the lines; np: number of points of the lines that are added next
    void clear(int np = 0);
    // adds a line (its definition part); throws std::runtime_error
    void add(const WakeLine& l);
    // wake of lines that have moved with their velocities at the points p for all time (a rotor straight on, turning
    // about its center; a wing with velocities that are constant in its own axes): every node was left by the line and
    // moves with the air, and a free wake also with the induced velocity drift of its group (none if empty). Sets the
    // age steps; throws std::runtime_error for a line at rest in the air
    void start(const std::vector<WakePoint>& p, double t, const std::vector<Vec3d>& drift = {});
    // no wakes and no induced velocities until the next start
    void stop();
    // steady wake with the circulations G: one step of the iteration for the geometry with the lines at p. The nodes
    // move by the part relax of their change, less if a node would move by more than limit times the length of its
    // line. Returns the largest change of a node before this factor, divided by the length of its line
    double steady_step(const std::vector<WakePoint>& p, const Eigen::VectorXd& G, double relax, double limit,
                       int threads);
    // A for circulations that are constant along the wake; V0 = 0
    void steady_influence(const std::vector<WakePoint>& p, int threads);
    // A and V0 at the time of the state plus h, with the extrapolated motion of the lines
    void predict(double h, int threads);
    // advances the state by h; p, G: points and circulations at the end of the step
    void accept(const std::vector<WakePoint>& p, const Eigen::VectorXd& G, double h, int threads);
    // the wakes of another system with the same lines (starting point of the iteration for a steady state); false and
    // no change if the lines differ
    bool take(const WakeSystem& o);
    // velocities at the positions x induced by the wakes and lines of the state (cores as at the nodes of a wake)
    std::vector<Vec3d> velocities(const std::vector<Vec3d>& x, int threads = 1) const;
    // strength of trailing vortex e of a line between the layers k and k + 1, positive away from the line
    static double trailing_strength(const WakeLine& l, int k, int e);

private:
    // motion of a group of lines relative to the air: the velocity v0 + w x (x - x0) at the position x, x0 the center
    // of a rotor or the mean position of wings
    struct Motion {
        Vec3d x0 = Vec3d::Zero(), v0 = Vec3d::Zero(), w = Vec3d::Zero();
        bool rotor = false;
        Vec3d at(const Vec3d& x) const { return v0 + w.cross(x - x0); }
    };
    struct Path;                        // positions of the points of a group after a time
    // rest of the wake of a line of a rotor beyond its far wake
    struct Tail {
        Vec3d x = Vec3d::Zero(), b = Vec3d::Zero();  // center of its beginning, factors of the velocity
        double a = 0.0;
        std::vector<double> r2;                      // squares of the radii of the trailing vortices; empty: none
        Vec3d velocity(const Vec3d& at, int e) const;  // of the vortex e with unit strength
    };
    std::vector<int> line_, strip_;     // line and strip of each point
    std::vector<WakePoint> p_;          // points at the time of the state
    double tu0_ = 0.0, tu1_ = 0.0;      // times of u0 and u1
    int groups_ = 0;

    std::vector<Motion> motions(const std::vector<WakePoint>& p) const;
    Motion relative(const Motion& m) const;  // to the a frame
    void edges(const WakeLine& l, const std::vector<WakePoint>& p, std::vector<Vec3d>& xe,
               std::vector<Vec3d>& ve) const;
    // end of the wake of a line: center of the last layer (of a rotor with two blades or more the mean position of the
    // last layers) and axial velocity in the air of the far wake of a rotor
    struct End {
        Vec3d x = Vec3d::Zero(), u = Vec3d::Zero();
    };
    std::vector<End> ends(const std::vector<Motion>& mo, const std::vector<const double*>& x,
                          const std::vector<const double*>& g) const;
    // nodes of the trailing vortices beyond the last layer (edge-major), F of each vortex, and the rest beyond them
    int far_nodes(const WakeLine& l, const Motion& m, const End& end, const double* x, std::vector<double>& f,
                  Tail& tail) const;
    void influence(const std::vector<WakePoint>& p, const std::vector<Motion>& mo,
                   const std::vector<std::vector<double>>& x, const std::vector<std::vector<double>>& g, bool steady,
                   int threads);
    struct Sources;
    void sources(const std::vector<Motion>& mo, bool steady, std::vector<Sources>& src) const;
    static Vec3d source_velocity(const std::vector<Sources>& src, const Vec3d& x);
    void node_velocities(const std::vector<Motion>& mo, bool steady, int threads,
                         std::vector<std::vector<double>>& u) const;
    void advance(const WakeLine& l, const Motion& m, double h, const std::vector<Vec3d>& x1,
                 const std::vector<double>& G1, std::vector<double>& x, std::vector<double>& g) const;
};

}  // namespace rd
