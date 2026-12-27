/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * model.hpp - nodes, elements, unknown numbering, assembly and Newton solution.
 *
 * Elements: beams (geb_beam.hpp), rigid bodies (rigid_body.hpp), springs and dampers (spring.hpp), rotary loads
 * (rotary_load.hpp), joints (joint.hpp), gear meshes (gear_mesh.hpp), engines and speed governors
 * (engine_governor.hpp), rotors with aerodynamic points on beams (aero.hpp). The unknown vector
 * holds, in this order, for each beam element [u, dth, F, M, P, H] (18), for each node that is not fixed
 * [uhat, dthhat] (6), for each rigid body [P, H] (6), for each joint its multipliers (nc), for each engine its internal
 * states, for each governor its states and for each rotor its inflow unknowns (with a vortex wake the induced velocity
 * and the circulation of each point). The equations use the same indices: an element's own equations share the indices
 * of its unknowns, and the 6 balance equations of a node share the indices of the node unknowns.
 *
 * The assembly evaluates the beam compatibility equations and the joint constraints at y1 (the end of a time step)
 * and the other equations at (ya, yda) (the generalized-alpha point); statics and linearization pass the same vector
 * for y1 and ya. The Jacobian it returns is ce d(y1 equations)/dy1 + cy d(others)/dya + cyd d(others)/dyda.
 * The load factor lam scales the node loads, gravity and the aerodynamic loads.
 */
#pragma once

#include <functional>
#include <memory>
#include <string>
#include <vector>

#include <Eigen/Core>
#include <Eigen/Sparse>
#include <Eigen/SparseLU>

#include "elem/aero.hpp"
#include "elem/engine_governor.hpp"
#include "elem/gear_mesh.hpp"
#include "elem/geb_beam.hpp"
#include "elem/joint.hpp"
#include "elem/rigid_body.hpp"
#include "elem/rotary_load.hpp"
#include "elem/spring.hpp"

namespace rd {

typedef Eigen::VectorXd Vec;
typedef std::vector<Eigen::Triplet<double>> Triplets;

struct Node {
    Eigen::Vector3d x0 = Eigen::Vector3d::Zero();         // initial position
    Eigen::Matrix3d Cref = Eigen::Matrix3d::Identity();  // converged deformation rotation of the previous step
    bool fixed = false;                                   // clamped: uhat = 0, Chat = I, no balance equations
    Vec6 load = Vec6::Zero();                             // dead force and moment (a frame) at load factor 1
    int dof = -1;
};

// rotation of a node about an axis (a frame) that a static solution holds at zero: this equation takes the place of the
// moment balance of the node about the axis. A part that turns freely has no other stiffness about its axis
struct RotationHold {
    int node = -1;
    Eigen::Vector3d axis = Eigen::Vector3d::UnitX();  // unit vector
};

struct Section {
    Mat6 K = Mat6::Identity();     // [F; M] = K [gamma; kappa]
    Mat6 Mass = Mat6::Identity();  // [P; H] = Mass [V; Omega]
    double damping = 0.0;          // structural damping time [s] (GebElement::damp)
    static Section diagonal(double EA, double GA2, double GA3, double GJ, double EI2, double EI3, double m,
                            double i22, double i33);
};

// variable groups of the convergence test (engine spool speeds and shaft twists, governor integral and filter states,
// governor outputs, induced velocities of rotors, dynamic stall states, circulations)
enum {
    G_DISP = 0, G_ROT, G_BEAM_F, G_BEAM_M, G_BEAM_P, G_BEAM_H, G_BODY_P, G_BODY_H, G_JOINT_F, G_JOINT_M,
    G_ENG_W, G_ENG_D, G_GOV_X, G_GOV_Y, G_INFLOW, G_STALL, G_CIRC, N_GROUPS
};

struct Model {
    std::vector<Node> nodes;
    std::vector<GebElement> elems;
    std::vector<RigidBody> bodies;
    std::vector<Spring> springs;
    std::vector<RotaryLoad> rotary_loads;
    std::vector<Joint> joints;
    std::vector<GearPair> gears;
    std::vector<EngineElem> engines;
    std::vector<GovernorElem> governors;
    std::vector<Rotor> rotors;
    WakeSystem wake;  // vortex wakes of the rotors and wings with INFLOW_WAKE, defined by number()
    Eigen::Vector3d va = Eigen::Vector3d::Zero();       // velocity of the a frame
    Eigen::Vector3d wa = Eigen::Vector3d::Zero();       // angular velocity of the a frame
    Eigen::Vector3d gravity = Eigen::Vector3d::Zero();  // a-frame axes, scaled by the load factor
    double time = 0.0;  // time of the state being solved (GenAlpha::step advances it); drives prescribed joints
    // the balance equations hold at time - alpha_shift (GenAlpha::step: (1 - alpha_f) dt; zero otherwise); the time
    // inputs of engines and governors are taken there
    double alpha_shift = 0.0;
    // static solution in progress (Newton::solve_static, and the outputs of a static analysis): engines and governors
    // hold their states and engines apply no loads
    mutable bool hold_states = false;
    std::vector<RotationHold> holds;  // act while hold_states is true
    int ndof = 0;
    // threads of the Jacobian assembly of beam elements and aero points; the results do not depend on it (each item
    // is evaluated into its own buffer and the buffers are added in item order, as in the serial loop)
    int threads = 1;
    // characteristic magnitudes, set by number(): length, largest axial or shear stiffness, largest bending or
    // torsional stiffness, largest mass and rotary inertia per length, and a frequency scale
    double Lc = 1.0, EAc = 1.0, EIc = 1.0, mc = 1.0, ic = 1.0, wc = 1.0;
    double floor[N_GROUPS];  // magnitude of each variable group (convergence floors are 1e-4 of these)

    int add_node(const Eigen::Vector3d& x);
    // straight beam of n elements between nodes ia and ib; b2 sets the second section axis; returns its node list
    std::vector<int> add_beam(int ia, int ib, int n, const Eigen::Vector3d& b2, const Section& s);
    // the same with the section of each element and, if twist is not empty, the angle [rad] by which the section axes
    // of each element are turned about the beam axis (from the second axis toward the third)
    std::vector<int> add_beam(int ia, int ib, int n, const Eigen::Vector3d& b2, const std::vector<Section>& s,
                              const std::vector<double>& twist);
    // rigid body of mass m with its mass center at x_node + c and inertia tensor Jc about the mass center (initial
    // global axes)
    int add_rigid_body(int node, double m, const Eigen::Vector3d& c, const Eigen::Matrix3d& Jc);
    // spring between nodes na and nb (na < 0: ground at node b); axes: columns are the spring axes (initial global);
    // free_rotation: the relative rotation about spring axis 1 is free (K and C without entries for it; entries for
    // the rotations about axes 2 and 3 act on the tilt of the axis of node b)
    int add_spring(int na, int nb, const Mat6& K, const Mat6& C,
                   const Eigen::Matrix3d& axes = Eigen::Matrix3d::Identity(), bool stationary = false,
                   bool free_rotation = false);
    // local force law of spring k in the plane of its axes 2 and 3 (elem/bearing_law.hpp): a squeeze film or a
    // contact with its 16 parameters; node b is the journal
    void set_spring_law(int k, int kind, const double* p);
    // speed-dependent torque T = -(c1 Omega + c2 Omega |Omega|) about axis (initial global axes, turning with node
    // na) on node nb, reaction on node na (na < 0: the a frame); Omega is the relative angular velocity about the
    // axis. torque(t), if given, is added to T, scaled by the load factor
    int add_rotary_load(int na, int nb, const Eigen::Vector3d& axis, double c1, double c2 = 0.0,
                        std::function<double(double)> torque = nullptr);
    // joint at node b between nodes na and nb (na < 0: ground); axis is the revolute axis; angle(t) prescribes the
    // relative rotation of a revolute joint about its axis
    int add_joint(JointType type, int na, int nb, const Eigen::Vector3d& axis = Eigen::Vector3d::UnitZ(),
                  std::function<double(double)> angle = nullptr);
    // adds the output of governor gov to the relative angle of revolute joint k (joint.hpp)
    void set_joint_governor(int k, int gov);
    // gear mesh between nodes n1 and n2 (gear 2 may be the internal gear: P.internal); axis1 and axis2 are the gear
    // axes in the node frames. The mesh reference (center distance, operating pressure angle, reference axis) is
    // taken from the current node positions and orientations, so the nodes must be placed first. Throws if the
    // geometry is invalid; note receives a warning (input pressure angle differing from the geometry), if any.
    int add_gear(int n1, int n2, const rdgear::Params& P, const Eigen::Vector3d& axis1 = Eigen::Vector3d::UnitX(),
                 const Eigen::Vector3d& axis2 = Eigen::Vector3d::UnitX(), std::string* note = nullptr);
    // engine element with the gas-path engine file at path and the spool specification P (rdengine_core.h): nodes
    // lists the model node of each attached-node slot, P.casing is a slot index (-1: the a frame). The layout of the
    // internal states (P.ndof, SpoolSpec::idof) is set here. Inputs and coupling: the members of EngineElem. Throws if
    // the file or the specification is invalid.
    int add_engine(const std::string& path, rdengine::Params P, const std::vector<int>& nodes);
    // the same with the text of an engine file held in memory (gas/engine_model.hpp); label names the text in the
    // messages and is stored as the path of the element
    int add_engine_text(const std::string& text, const std::string& label, rdengine::Params P,
                        const std::vector<int>& nodes);
    // speed governor (rdgovernor_core.h) on node nodes[0], relative to node nodes[1] if given; om_ref(t) is the
    // reference speed. The state layout (P.finish) and the default initial output are set here.
    int add_governor(rdgovernor::Params P, const std::vector<int>& nodes, std::function<double(double)> om_ref);
    // rotor (aero.hpp) with its points, tables and parameters set; checks the points (elements, blades and stations
    // in blade-major order, tables) and sets the weight sum. Throws std::runtime_error.
    int add_rotor(const Rotor& r);
    // initial values of the engine and governor states in y (spool speeds and twists, integral and output states)
    void init_element_states(Vec& y) const;
    // true if a joint is released or an engine starts at a time of the balance equations in (t0, t1]
    bool switching(double t0, double t1) const;
    void number();
    // variable group of each unknown (G_*)
    std::vector<int> groups() const;
    // fold the incremental rotations of a converged step into the references; rotation rates become the spatial
    // angular velocities, which are the rates of the zero increments of the next step; revolute joints add the
    // relative angle of the step to phi_ref; gear meshes commit their tracked angles
    void commit(Vec& y, Vec& yd);
    // lifting lines of the rotors and wings with a vortex wake (number() calls it); the wakes are removed
    void define_wakes();
    // leaves out the airloads of the rotors and wings of the list and applies those of all others: a rotor without
    // airloads has no loads on the model and no vortex wake, and its induced velocities, circulations and stall states
    // are zero. For static analyses, such as that of an airplane whose propeller is at rest in the stream. The wakes
    // are removed (define_wakes)
    void leave_out_airloads(const std::vector<int>& list);
    // initial position and reference rotation of the a side of a spring or joint
    Eigen::Vector3d side_a_x0(int na, int nb, const Eigen::Vector3d& r0) const;
    const Eigen::Matrix3d& side_cref(int n) const;
};

void assemble(const Model& m, const Vec& y1, const Vec& ya, const Vec& yda, double ce, double cy, double cyd,
              double lam, Vec& r, Triplets* trip);

// reaction force and moment on node b of joint k at the state y (a-frame axes)
Vec6 joint_reaction(const Model& m, const Vec& y, int k);
// deformations q = [d; phi] of spring k at the state y
Vec6 spring_deformation(const Model& m, const Vec& y, int k);
// output values of spring k at the state (y, yd): kSpringAux values (elem/spring.hpp)
Eigen::Matrix<double, kSpringAux, 1> spring_output(const Model& m, const Vec& y, const Vec& yd, int k);
// rotation of node n at the state y
Eigen::Matrix3d node_rotation(const Model& m, const Vec& y, int n);
// inertial velocity v and angular velocity w of node n at the state y with the rates yd (a-frame axes)
void node_velocity(const Model& m, const Vec& y, const Vec& yd, int n, Eigen::Vector3d& v, Eigen::Vector3d& w);
// relative speed Omega and torque T of rotary load k at (y, yd), time t and load factor lam
void rotary_load_output(const Model& m, const Vec& y, const Vec& yd, int k, double t, double lam, double& Omega,
                        double& T);
// state of gear mesh k at (y, yd): mesh angle, deflections, tooth forces, tracked angles, contact state, and the
// forces and moments Q on the two nodes (applied, a-frame axes, moments about the node points). After a
// generalized-alpha step, GenAlpha::gear_alpha holds the values that enter the balance equations.
rdgear::Output gear_output(const Model& m, const Vec& y, const Vec& yd, int k);
// engine k at (y, yd) and time t: spool speeds, gas-path torques and coupling torques, gas-path result
rdengine::Output engine_output(const Model& m, const Vec& y, const Vec& yd, int k, double t);
// governor k at (y, yd) and time t: speed, error, command and output
rdgovernor::Output governor_output(const Model& m, const Vec& y, const Vec& yd, int k, double t);
// rotor k at the state y and the load factor lam: thrust, absorbed torque, aerodynamic power, mean axial induced
// velocity (weights r w over the points), resultant force and moment about the rotor center (a-frame axes), and the
// values of every point. With unsteady airloads the rates yd give the noncirculatory loads (without yd: circulatory
// loads only).
struct RotorPointOutput {
    double r, alpha, mach, W, cl, cd, cm, va, vt, F, dT, dQ;
    double G = 0.0;                                 // vortex wake: circulation and induced velocity (a-frame axes)
    Eigen::Vector3d v = Eigen::Vector3d::Zero();
};
struct RotorOutput {
    double T = 0.0, Q = 0.0, P = 0.0, vi = 0.0;
    Eigen::Vector3d force = Eigen::Vector3d::Zero(), moment = Eigen::Vector3d::Zero();
    std::vector<RotorPointOutput> points;
};
RotorOutput rotor_output(const Model& m, const Vec& y, int k, double lam = 1.0, const Vec* yd = nullptr);
// points of the vortex wakes at the state y: aerodynamic centers, their velocities and the angular velocities of the
// sections, from the momenta or, with at_rest, those of the a frame (every part at rest in it), and the centers of the
// rotors (WakePoint); and their circulations
std::vector<WakePoint> wake_points(const Model& m, const Vec& y, bool at_rest);
Vec wake_circulations(const Model& m, const Vec& y);
// share of the update dy (at most 1) with which no angle of attack at a point of the vortex wakes changes by more than
// 3 degrees, for static and starting solutions and for time steps that do not converge in four iterations. The induced
// velocities of a narrow strip change its angle of attack by a multiple of what its lift curve gives, so the full
// update of a section near stall can pass from one side of the lift curve to the other at every iteration
double wake_step(const Model& m, const Vec& y, const Vec& dy);

struct Loose;

struct NewtonResult {
    bool converged = false;
    bool at_floor = false;      // converged at the roundoff floor of the residual (see Newton)
    int iters = 0;
    std::vector<double> rnorm;  // max-norm of the residual before each update
    double turn = 0.0;          // static solutions: largest rotation of a node in one iteration [rad]
    // static solutions from a state without forces: the motions that only the loads hold (loose.hpp), if there are any
    std::shared_ptr<const Loose> load_held;
};

// The iteration stops when the update is small in every variable group (small_update). It also stops at the
// roundoff floor: from the third iteration on, when the residual has stopped decreasing (above 0.9 of the previous
// one) while every group update lies within 1e3 of its tolerance, or while every residual entry lies within 1e3
// roundoff units of the terms of its equation (sum_j |J_ij| a_j with a_j = |y_j| + 1e-4 floor + |x0| for
// displacements, plus |phi_ref| + |angle(t)| on the angle equation of a driven revolute joint). Small time steps
// amplify roundoff through the rate terms (order 1 / dt), and the multipliers can then reach a floor above their
// tolerance (planetary gear set at dt = 5e-6 s: multiplier updates of 3e-7 N repeat against a tolerance of 2e-7 N
// with a constant residual). The second form covers groups whose tolerance is far below their roundoff noise: the
// drive torque of a joint turning a body of momentum h has the noise cyd eps |h| (4e-11 N m for a body of 166 N m s
// at dt = 1e-3 s), while a model without stiffness has a force scale of 1 and a torque tolerance of 1e-14 N m; and
// the angle equation of a driven joint at 268 rad has the roundoff eps 268 = 6e-14 rad, which moves the drive torque
// by 9e-9 N m from one iteration to the next (body of 1 kg m^2, dt = 1e-3 s).
class Newton {
public:
    int maxit = 50;
    double rtol = 1e-10;  // relative update, per variable group, below which the iteration stops
    // When the Jacobian and its LU factors are formed. EVERY_ITERATION: at every iteration (Newton's method, the
    // default). EVERY_STEP: at the first iteration of each solve and reused within it. AS_NEEDED: reused across
    // iterations and solves (time steps). With reuse, a new Jacobian is formed at the iteration after an update that
    // is larger than reuse_rate times the update before it, and a solve that does not converge is repeated from its
    // starting point by Newton's method. The convergence test is the same, so the solution differs from that of
    // Newton's method by the error left after the last update: for updates that shrink by a factor r per iteration,
    // about r / (1 - r) times the last update (once that update for r = 0.5), of the order of the update tolerance.
    enum Update { EVERY_ITERATION, EVERY_STEP, AS_NEEDED };
    Update update = EVERY_ITERATION;
    double reuse_rate = 0.5;
    long jacobians = 0, repeats = 0;  // Jacobians formed, solves repeated by Newton's method (with reuse)
    // solve for y1; ya and yda move with it as ya += cy dy1, yda += cyd dy1
    NewtonResult solve(const Model& m, Vec& y1, Vec& ya, Vec& yda, double cy, double cyd, double lam);
    // Static or steady solution (all rates zero). For parts that only the loads hold it is the stable equilibrium near
    // the state y, or the one that the model reaches from y at rest (balance.hpp); an equilibrium in y itself is kept
    NewtonResult solve_static(const Model& m, Vec& y, double lam);
    bool small_update(const Model& m, const Vec& y, const Vec& dy) const;
    // largest ratio, over the variable groups, of the update to its tolerance (small_update: ratio <= 1)
    double update_ratio(const Model& m, const Vec& y, const Vec& dy) const;
    // the next solve forms a new Jacobian (for a step in which the equations change: Model::switching)
    void renew() { have_lu_ = false; }

private:
    Eigen::SparseLU<Eigen::SparseMatrix<double>, Eigen::COLAMDOrdering<int>> lu_;
    bool analyzed_ = false;
    std::vector<int> grp_;
    NewtonResult solve_newton(const Model& m, Vec& y1, Vec& ya, Vec& yda, double cy, double cyd, double lam);
    NewtonResult solve_reuse(const Model& m, Vec& y1, Vec& ya, Vec& yda, double cy, double cyd, double lam);
    bool have_lu_ = false;       // lu_ holds the factors of a Jacobian of the current model size
    double lu_cy_ = 0.0, lu_cyd_ = 0.0;  // and was formed with these coefficients
    // Jacobian from the assembly triplets. While the triplet coordinates repeat those of the last pattern, the values
    // are summed into the stored matrix in triplet order, the first entry of a position assigned and the others
    // added, which are the operations of setFromTriplets (identical bits without its sorting and transposition).
    void fill_jacobian(int n);
    struct PatEntry {
        int row, col, pos;  // triplet coordinates and value index (~index for the first entry of a position)
    };
    Triplets trip_;
    Eigen::SparseMatrix<double> J_;
    std::vector<PatEntry> pat_;
};

}  // namespace rd
