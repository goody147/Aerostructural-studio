/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * rdgovernor_core.cpp - solver-neutral core of the RotorDyn Studio speed governor.
 * Equations: rdgovernor_core.h.
 */
#include <cmath>
#include <cstring>

#include "rdgovernor_core.h"

namespace rdgovernor {

Params::Params()
: nnode(1), sense(1), kp(0.), ki(0.), kd(0.), tau_d(0.01), offset(0.), tau(0.05), has_limits(0), lo(0.), hi(0.),
  limit_at_output(0), rate(0.), anti_windup(0), x0(0.), y0(0.), y0_given(0), ndof(0), iI(-1), iD(-1), iY(-1)
{
	a0[0] = 1.; a0[1] = 0.; a0[2] = 0.;
}

void
Params::finish()
{
	ndof = 0;
	iI = ndof++;
	iD = (kd != 0.) ? ndof++ : -1;
	iY = ndof++;
}

double
Governor::output_value(double y) const
{
	if (P.has_limits && P.limit_at_output) {
		if (y < P.lo) return P.lo;
		if (y > P.hi) return P.hi;
	}
	return y;
}

void
Governor::evaluate(const State& s, Output& o, bool jac) const
{
	const int nn = P.nnode, nd = P.ndof;
	const int nc = 3 * nn + nd;
	std::memset(&o, 0, sizeof(o));
	/* axis and speed */
	double a[3];
	if (nn == 2) {
		for (int i = 0; i < 3; i++) a[i] = s.Rc[3 * i] * P.a0[0] + s.Rc[3 * i + 1] * P.a0[1] + s.Rc[3 * i + 2] * P.a0[2];
	} else {
		for (int i = 0; i < 3; i++) a[i] = P.a0[i];
	}
	double u_rel[3];
	for (int i = 0; i < 3; i++) u_rel[i] = s.w[0][i] - (nn == 2 ? s.w[1][i] : 0.);
	o.Om = a[0] * u_rel[0] + a[1] * u_rel[1] + a[2] * u_rel[2];
	const double sg = double(P.sense);
	o.e = sg * (o.Om - s.om_ref);
	/* de/d(columns): velocity part (node angular velocities) and rotation part (reference node rotation) */
	double deV[9] = {0.}, deQ[9] = {0.};
	for (int i = 0; i < 3; i++) {
		deV[i] = sg * a[i];
		if (nn == 2) deV[3 + i] = -sg * a[i];
	}
	if (nn == 2) {
		/* dOmega/dpsi_C = (a x u)^T */
		deQ[3 + 0] = sg * (a[1] * u_rel[2] - a[2] * u_rel[1]);
		deQ[3 + 1] = sg * (a[2] * u_rel[0] - a[0] * u_rel[2]);
		deQ[3 + 2] = sg * (a[0] * u_rel[1] - a[1] * u_rel[0]);
	}
	const double xI = s.q[P.iI];
	const double xD = (P.iD >= 0) ? s.q[P.iD] : 0.;
	const double y = s.q[P.iY];
	o.y = y;
	o.xI = xI;
	o.xD = xD;
	o.yout = output_value(y);
	const double dfil = (P.iD >= 0) ? (o.e - xD) / P.tau_d : 0.;
	o.u = P.offset + P.kp * o.e + P.ki * xI + P.kd * dfil;
	double duc_du = 1.;
	o.uc = o.u;
	if (P.has_limits && !P.limit_at_output) {
		if (o.u > P.hi) { o.uc = P.hi; duc_du = 0.; o.sat_cmd = 1; }
		else if (o.u < P.lo) { o.uc = P.lo; duc_du = 0.; o.sat_cmd = -1; }
	}
	/* anti-windup (conditional integration): hold the integral while the command (or the output, with limits at
	 * the output) is saturated and the error drives it further into the limit */
	double g = 1.;
	if (P.anti_windup && P.has_limits) {
		const double v = P.limit_at_output ? y : o.u;
		if ((v >= P.hi && P.ki * o.e > 0.) || (v <= P.lo && P.ki * o.e < 0.)) { g = 0.; o.held = 1; }
	}
	/* actuator */
	double f = (o.uc - y) / P.tau;
	double df_dur = 1. / P.tau;          /* df/duc */
	double df_dy = -1. / P.tau;
	if (P.rate > 0.) {
		if (f > P.rate) { f = P.rate; df_dur = 0.; df_dy = 0.; o.sat_rate = 1; }
		else if (f < -P.rate) { f = -P.rate; df_dur = 0.; df_dy = 0.; o.sat_rate = -1; }
	}
	o.f = f;
	/* residuals */
	o.R[P.iI] = g * o.e - s.qp[P.iI];
	if (P.iD >= 0) o.R[P.iD] = dfil - s.qp[P.iD];
	o.R[P.iY] = f - s.qp[P.iY];
	if (!jac) return;
	const int cI = 3 * nn + P.iI, cD = (P.iD >= 0) ? 3 * nn + P.iD : -1, cY = 3 * nn + P.iY;
	/* integral row */
	for (int c = 0; c < 3 * nn; c++) {
		o.JV[P.iI][c] = g * deV[c];
		o.JQ[P.iI][c] = g * deQ[c];
	}
	o.JV[P.iI][cI] = -1.;
	/* derivative-filter row */
	if (P.iD >= 0) {
		for (int c = 0; c < 3 * nn; c++) {
			o.JV[P.iD][c] = deV[c] / P.tau_d;
			o.JQ[P.iD][c] = deQ[c] / P.tau_d;
		}
		o.JQ[P.iD][cD] = -1. / P.tau_d;
		o.JV[P.iD][cD] = -1.;
	}
	/* actuator row: f(uc(u(e, xI, xD)), y) */
	const double du_de = P.kp + ((P.iD >= 0) ? P.kd / P.tau_d : 0.);
	const double k = df_dur * duc_du;
	for (int c = 0; c < 3 * nn; c++) {
		o.JV[P.iY][c] = k * du_de * deV[c];
		o.JQ[P.iY][c] = k * du_de * deQ[c];
	}
	o.JQ[P.iY][cI] = k * P.ki;
	if (P.iD >= 0) o.JQ[P.iY][cD] = -k * P.kd / P.tau_d;
	o.JQ[P.iY][cY] += df_dy;
	o.JV[P.iY][cY] = -1.;
	(void)nc;
}

}  // namespace rdgovernor
