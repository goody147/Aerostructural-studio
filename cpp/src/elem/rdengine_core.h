/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * rdengine_core.h - solver-neutral physics of the RotorDyn Studio engine element: spool torques from the gas-path
 * library (gaspath/src/gaspath.h) applied to structural nodes or to internal spool degrees of freedom, with their
 * Jacobians. Plain C++ without solver types: the multibody core calls it through mb/model.cpp
 * (elem/engine_governor.hpp).
 *
 * Spool modes (per spool k of the engine file):
 *   node      the spool is a structural node S_k (its inertia is a body of the multibody model, so its gyroscopic
 *             moments come from the solver). Speed Omega_k = a . (w_S - w_C). Moment +T_k a on S_k, -T_k a on C.
 *   internal  the spool is an internal degree of freedom Omega_k (speed relative to the casing) with polar inertia J:
 *               J Omega_k' = T_k - T_c
 *             optionally coupled to an output node O_k through an ideal gear of ratio r (spool speed / output speed)
 *             and a torsional coupling (stiffness k, damping c, twist delta in spool-side radians):
 *               delta' = Omega_k - r a . (w_O - w_C),      T_c = k delta + c delta'
 *             moments: +r T_c a on O_k; -(T_k + (r - 1) T_c) a - J Omega_k (w x a) on C (gas and gearbox reactions,
 *             gyroscopic moment of the spool angular momentum J Omega_k a turned by the casing rotation).
 *   geared    rigid ratio to a structural node O_k (e.g. the propeller shaft): Omega_k = r a . (w_O - w_C); moments
 *             +r T_k a on O_k and -r T_k a - J (1 - r) Omega_k (w x a) on C. The spool polar inertia must be in the
 *             model as a body polar inertia J r^2 on O_k (reflected inertia). That body turns at Omega_k / r, so its
 *             angular momentum J r Omega_k a is r times that of the spool, and the model returns its gyroscopic
 *             moment to the node that supports O_k. The element adds the gyroscopic moment of the difference,
 *             J (1 - r) Omega_k a, on the casing, which must be that supporting node. With this form the fast spool
 *             is not a structural node, whose rotation would need a small time step.
 * T_k = Qnet_k(N, Wf, flight) - Qacc_k: net gas-path torque of the spool (map torques and the constant offtake of
 * the engine file) minus the accessory torque input. a = R_C a0 (casing node) or a0 (global, no casing node).
 * w = w_C + w_f is the inertial angular velocity of the casing: w_f (State::wf) is the angular velocity of the frame
 * of the global quantities, in which the angular velocities of the nodes are measured.
 * Thrust (Params::thrust): the net thrust F_n of the gas path acts on the casing node as the force F_n t, t = R_C t0.
 * Not started (State::active = 0): no moments and no force, the internal states hold their values (q' = 0) and the
 * gas path is not solved (gas_status -1).
 * Neglected: the change of the spool's absolute axial angular momentum by the casing's own rotation about a
 * (J d(a . w_C)/dt); for a geared spool the axial reaction (r - 1) J Omega_k' a of the momentum difference during
 * an acceleration; exhaust swirl; gas-path dynamics (quasi-steady).
 *
 * Residual layout of evaluate(): 3 moment rows per attached node (attached nodes: spool nodes, output nodes, casing
 * last), then one row per internal degree of freedom, then with thrust the 3 force rows of the casing node.
 * Jacobians JV = dR/d(velocity variables) and JQ = dR/d(position variables), with velocity variables (w of each
 * attached node, q' of each dof) and position variables (rotation increment psi of each attached node, q of each
 * dof).
 */
#ifndef RDENGINE_CORE_H
#define RDENGINE_CORE_H

#include "gaspath.h"

namespace rdengine {

const int MAXN = 2 * GP_MAXSPOOL + 1;
const int MAXDOF = 2 * GP_MAXSPOOL;
const int MAXR = 3 * MAXN + MAXDOF + 3;   /* rows: the moment and state rows and the thrust force */

struct SpoolSpec {
	int mode;       /* 0 node, 1 internal, 2 geared */
	int node;       /* node mode: attached-node index of the spool node; geared mode: of the output node */
	int out;        /* internal mode: attached-node index of the output node, -1 none */
	double J, ratio, k, c;
	int idof;       /* internal mode: index of Omega among the dofs; the twist delta is the next dof when out >= 0 */
	double omega0;  /* internal mode: initial speed [rad/s] */
	double delta0;  /* internal mode with coupling: initial twist [rad, spool side] */
};

struct Params {
	int nspool;
	SpoolSpec sp[GP_MAXSPOOL];
	int nnode;      /* attached nodes */
	int casing;     /* attached-node index of the casing, -1 = ground */
	int ndof;
	double a0[3];   /* spool axis in the casing frame (global without casing node) */
	int thrust;     /* 1: the net thrust acts on the casing node */
	double t0[3];   /* direction of the thrust force in the casing frame */
	Params();
};

struct State {
	double w[MAXN][3];          /* angular velocities of the attached nodes, global */
	double Rc[9];               /* casing orientation, row-major (identity without casing node) */
	double q[MAXDOF], qp[MAXDOF];
	double Wf, alt, mach, dT;   /* gas-path inputs */
	double Qacc[GP_MAXSPOOL];   /* accessory torque on each spool [N m] */
	double wf[3];               /* angular velocity of the frame of the global quantities (inertial frame: zero) */
	int active;                 /* 0: not started */
	State();
};

struct Output {
	int nr, nv;                 /* rows, variables (nr = nv + 3 with thrust) */
	double R[MAXR];
	double JV[MAXR][MAXR], JQ[MAXR][MAXR];
	double a[3];
	double Fn, t[3];            /* with thrust: net thrust applied [N] and its direction */
	double Omega[GP_MAXSPOOL], N[GP_MAXSPOOL], T[GP_MAXSPOOL], Tc[GP_MAXSPOOL], dTdW[GP_MAXSPOOL][GP_MAXSPOOL];
	int gas_status;             /* 0 ok; -1 not started; otherwise the last valid torque was used */
	gp_result gas;
};

class Engine {
public:
	Params P;
	gp_engine* gp;
	double xlast[GP_MAXX], xconv[GP_MAXX];
	int have_last, have_conv;
	double Tvalid[GP_MAXSPOOL], dTvalid[GP_MAXSPOOL][GP_MAXSPOOL];
	int have_valid;
	long nfail, nsolve;
	gp_result last;
	gp_input tried;             /* input of the latest solution, also of one that failed */
	int lost;                   /* 0, or the status of the latest solution if it failed */
	long misses;                /* solutions that failed since the last valid one, */
	int searches;               /* and among them the searches from the cold starts */
	gp_input started, searched; /* input of the last start from the valid solution and of the last search */

	Engine();
	~Engine();
	/* load the engine file and check the spool specification; 0 ok */
	int init(const char* path, char* msg, int nmsg);
	/* the same with the text of an engine file held in memory; label names the text in the messages */
	int init_text(const char* text, const char* label, char* msg, int nmsg);
	/* checks of the loaded engine against the spool specification (kind and label name it in the messages) */
	int check(const char* kind, const char* label, char* msg, int nmsg);
	/* residuals and (jac) Jacobians at a state; returns the gas-path status */
	int evaluate(const State& s, Output& o, bool jac);
	/* commit the warm start after a converged step */
	void commit();
	/* gas path alone at spool speeds Omega [rad/s]: torques T_k and dT_k/dOmega_j */
	int spool_torque(const State& s, const double* Omega, double* T, double (*dT)[GP_MAXSPOOL], bool jac, gp_result* res);
private:
	void input(const State& s, const double* Omega, gp_input& in) const;
};

} /* namespace rdengine */

#endif
