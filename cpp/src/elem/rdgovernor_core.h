/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * rdgovernor_core.h - solver-neutral core of the RotorDyn Studio speed governor.
 *
 * A PI(D) law on the speed error of a structural node drives a first-order actuator with position and rate limits:
 *     Omega = a . (w_S - w_C)                 (a = R_C a0 with a reference node C, a = a0 global without one)
 *     e     = s (Omega - Omega_ref)           (s = +1 'direct', e.g. propeller pitch; -1 'reverse', e.g. fuel flow)
 *     xI'   = g e                             (integral state; g = 0 when anti-windup holds it, else 1)
 *     xD'   = (e - xD) / tau_d                (derivative filter state, only with kd != 0)
 *     u     = offset + kp e + ki xI + kd (e - xD) / tau_d
 *     y'    = clip_rate((sat(u) - y) / tau)   (actuator lag tau > 0; sat() when the limits act on the command)
 *     out   = y, or sat(y) when the limits act on the output
 * The element applies no load; its output drives other elements (the fuel flow of an engine element,
 * elem/engine_governor.hpp, or the pitch of a propeller).
 * Residual form R = rhs - x' for every state; Jacobians JV = dR/d(node angular velocities, state rates) and
 * JQ = dR/d(node rotations, states), as in rdengine_core.
 */
#ifndef RDGOVERNOR_CORE_H
#define RDGOVERNOR_CORE_H

namespace rdgovernor {

struct Params {
	int nnode;              /* 1 (speed node) or 2 (+ reference node, index 1) */
	double a0[3];           /* axis: global, or in the reference node frame */
	int sense;              /* +1 direct, -1 reverse */
	double kp, ki, kd, tau_d;
	double offset;
	double tau;             /* actuator lag, > 0 */
	int has_limits;
	double lo, hi;
	int limit_at_output;    /* 0: on the command (before the lag), 1: on the output (after the lag) */
	double rate;            /* > 0: rate limit of y' */
	int anti_windup;
	double x0, y0;
	int y0_given;
	/* derived */
	int ndof, iI, iD, iY;
	Params();
	void finish();          /* dof layout */
};

struct State {
	double w[2][3];         /* node angular velocities (global) */
	double Rc[9];           /* reference node rotation (row major), if nnode == 2 */
	double q[3], qp[3];     /* states and rates in dof order */
	double om_ref;          /* reference speed [rad/s] */
};

struct Output {
	double R[3];
	double JV[3][9];        /* columns: 3 per node (angular velocity), then the dofs (rates) */
	double JQ[3][9];        /* columns: 3 per node (rotation), then the dofs (values) */
	double Om, e, u, uc, f, y, yout, xI, xD;
	int sat_cmd, sat_rate, held;
};

class Governor {
public:
	Params P;
	void evaluate(const State& s, Output& o, bool jac) const;
	double output_value(double y) const;
};

}  // namespace rdgovernor

#endif
