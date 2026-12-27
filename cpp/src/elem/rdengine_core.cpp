/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * rdengine_core.cpp - solver-neutral physics of the RotorDyn Studio engine element. Equations: rdengine_core.h.
 */
#include "rdengine_core.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>

namespace rdengine {

static const double RPM = 30.0 / 3.14159265358979323846;   /* rad/s -> rpm */

Params::Params() : nspool(0), nnode(0), casing(-1), ndof(0), thrust(0)
{
	a0[0] = 1.0; a0[1] = 0.0; a0[2] = 0.0;
	t0[0] = 1.0; t0[1] = 0.0; t0[2] = 0.0;
	std::memset(sp, 0, sizeof(sp));
	for (int k = 0; k < GP_MAXSPOOL; k++) { sp[k].out = -1; sp[k].node = -1; sp[k].ratio = 1.0; }
}

State::State() : Wf(0.0), alt(0.0), mach(0.0), dT(0.0), active(1)
{
	std::memset(w, 0, sizeof(w));
	std::memset(wf, 0, sizeof(wf));
	std::memset(q, 0, sizeof(q));
	std::memset(qp, 0, sizeof(qp));
	std::memset(Qacc, 0, sizeof(Qacc));
	std::memset(Rc, 0, sizeof(Rc));
	Rc[0] = Rc[4] = Rc[8] = 1.0;
}

Engine::Engine() : gp(0), have_last(0), have_conv(0), have_valid(0), nfail(0), nsolve(0), lost(0), misses(0),
	searches(0)
{
	std::memset(&last, 0, sizeof(last));
	gp_input_init(&tried);
	gp_input_init(&started);
	gp_input_init(&searched);
	std::memset(xlast, 0, sizeof(xlast));
	std::memset(xconv, 0, sizeof(xconv));
	std::memset(Tvalid, 0, sizeof(Tvalid));
	std::memset(dTvalid, 0, sizeof(dTvalid));
}

Engine::~Engine()
{
	if (gp) gp_free(gp);
}

int Engine::init(const char* path, char* msg, int nmsg)
{
	gp = gp_load(path, msg, nmsg);
	return check("engine file ", path, msg, nmsg);
}

int Engine::init_text(const char* text, const char* label, char* msg, int nmsg)
{
	gp = gp_load_text(text, label, msg, nmsg);
	return check("", label, msg, nmsg);
}

int Engine::check(const char* kind, const char* label, char* msg, int nmsg)
{
	if (!gp) return 1;
	if (P.nspool != gp_nspool(gp)) {
		std::snprintf(msg, nmsg, "%s%s has %d spools, the element defines %d", kind, label, gp_nspool(gp), P.nspool);
		return 1;
	}
	double n = std::sqrt(P.a0[0] * P.a0[0] + P.a0[1] * P.a0[1] + P.a0[2] * P.a0[2]);
	if (!(n > 0.0)) {
		std::snprintf(msg, nmsg, "zero axis");
		return 1;
	}
	for (int i = 0; i < 3; i++) P.a0[i] /= n;
	if (P.thrust) {
		if (P.casing < 0) {
			std::snprintf(msg, nmsg, "the thrust acts on the casing node, which is not given");
			return 1;
		}
		n = std::sqrt(P.t0[0] * P.t0[0] + P.t0[1] * P.t0[1] + P.t0[2] * P.t0[2]);
		if (!(n > 0.0)) {
			std::snprintf(msg, nmsg, "zero thrust axis");
			return 1;
		}
		for (int i = 0; i < 3; i++) P.t0[i] /= n;
	}
	return 0;
}

void Engine::commit()
{
	if (have_last) {
		for (int i = 0; i < GP_MAXX; i++) xconv[i] = xlast[i];
		have_conv = 1;
	}
}

/* gas-path input at the spool speeds Omega [rad/s] */
void Engine::input(const State& s, const double* Omega, gp_input& in) const
{
	gp_input_init(&in);
	for (int k = 0; k < P.nspool; k++) {
		in.N[k] = Omega[k] * RPM;
		in.Qx[k] = s.Qacc[k];
	}
	in.Wf = s.Wf;
	in.alt = s.alt;
	in.mach = s.mach;
	in.dT = s.dT;
}

/* largest relative difference of two inputs of the gas path (altitude over 10 km, temperature offset over 300 K) */
static double difference(const gp_input& a, const gp_input& b, int nspool)
{
	double d = std::fmax(std::fabs(a.alt - b.alt) / 1e4, std::fabs(a.mach - b.mach));
	d = std::fmax(d, std::fabs(a.dT - b.dT) / 300.0);
	d = std::fmax(d, std::fabs(a.Wf - b.Wf) / std::fmax(std::fmax(std::fabs(a.Wf), std::fabs(b.Wf)), 1e-9));
	for (int k = 0; k < nspool; k++) {
		d = std::fmax(d, std::fabs(a.N[k] - b.N[k]) / std::fmax(std::fmax(std::fabs(a.N[k]), std::fabs(b.N[k])), 1.0));
		d = std::fmax(d, std::fabs(a.Qx[k] - b.Qx[k]) / std::fmax(std::fmax(std::fabs(a.Qx[k]), std::fabs(b.Qx[k])), 1.0));
	}
	return d;
}

int Engine::spool_torque(const State& s, const double* Omega, double* T, double (*dT)[GP_MAXSPOOL], bool jac,
	gp_result* res)
{
	gp_input in;
	input(s, Omega, in);
	tried = in;
	nsolve++;
	const double* x0 = have_last ? xlast : (have_conv ? xconv : 0);
	/* The search from the cold starts takes hundreds of iterations. If it found nothing, it is repeated only when the
	   input has moved, first by 0.01 % and then by twice as much each time. Between two searches the solution starts
	   from the last valid one, 100 times and then each time that the input has moved by 0.01 %. */
	int st = lost;
	if (!lost || difference(in, searched, P.nspool) >= 1e-4 * std::ldexp(1.0, std::min(searches - 1, 30))) {
		st = gp_solve(gp, &in, x0, res);
		searched = started = in;
		searches++;
	} else if (x0 && (misses < 100 || difference(in, started, P.nspool) >= 1e-4)) {
		st = gp_solve_from(gp, &in, x0, res);
		started = in;
	} else {
		std::memset(res, 0, sizeof(*res));
		res->status = st;
	}
	lost = st;
	if (st == 0) {
		misses = 0;
		searches = 0;
		for (int i = 0; i < gp_nx(gp); i++) xlast[i] = res->x[i];
		have_last = 1;
		for (int k = 0; k < P.nspool; k++) T[k] = res->Qnet[k];
		if (jac) {
			double dQdN[GP_MAXSPOOL * GP_MAXSPOOL];
			if (gp_tangent(gp, &in, res, dQdN, 0) == 0) {
				for (int k = 0; k < P.nspool; k++)
					for (int j = 0; j < P.nspool; j++) dT[k][j] = dQdN[k * GP_MAXSPOOL + j] * RPM;
			} else {
				for (int k = 0; k < P.nspool; k++)
					for (int j = 0; j < P.nspool; j++) dT[k][j] = have_valid ? dTvalid[k][j] : 0.0;
			}
			for (int k = 0; k < P.nspool; k++)
				for (int j = 0; j < P.nspool; j++) dTvalid[k][j] = dT[k][j];
		}
		for (int k = 0; k < P.nspool; k++) Tvalid[k] = T[k];
		have_valid = 1;
		last = *res;
	} else {
		nfail++;
		misses++;
		for (int k = 0; k < P.nspool; k++) {
			T[k] = have_valid ? Tvalid[k] : 0.0;     /* last valid torque (the failure is counted) */
			if (jac)
				for (int j = 0; j < P.nspool; j++) dT[k][j] = have_valid ? dTvalid[k][j] : 0.0;
		}
	}
	return st;
}

/* skew matrix [v x] */
static void skew(const double* v, double S[3][3])
{
	S[0][0] = 0.0;   S[0][1] = -v[2]; S[0][2] = v[1];
	S[1][0] = v[2];  S[1][1] = 0.0;   S[1][2] = -v[0];
	S[2][0] = -v[1]; S[2][1] = v[0];  S[2][2] = 0.0;
}

static void cross(const double* a, const double* b, double* c)
{
	c[0] = a[1] * b[2] - a[2] * b[1];
	c[1] = a[2] * b[0] - a[0] * b[2];
	c[2] = a[0] * b[1] - a[1] * b[0];
}

int Engine::evaluate(const State& s, Output& o, bool jac)
{
	const int nn = P.nnode, nd = P.ndof, ns = P.nspool, C = P.casing;
	const int nv = 3 * nn + nd, nr = nv + (P.thrust ? 3 : 0);
	o.nr = nr;
	o.nv = nv;
	o.Fn = 0.0;
	o.t[0] = o.t[1] = o.t[2] = 0.0;
	std::memset(o.R, 0, sizeof(o.R));
	if (jac) {
		std::memset(o.JV, 0, sizeof(o.JV));
		std::memset(o.JQ, 0, sizeof(o.JQ));
	}
	double* a = o.a;
	for (int i = 0; i < 3; i++) a[i] = s.Rc[3 * i] * P.a0[0] + s.Rc[3 * i + 1] * P.a0[1] + s.Rc[3 * i + 2] * P.a0[2];
	double wc[3] = {0.0, 0.0, 0.0};
	if (C >= 0) for (int i = 0; i < 3; i++) wc[i] = s.w[C][i];
	/* inertial angular velocity of the casing, for the gyroscopic moments. In a frame at rest the sum is not formed,
	   so that the sign of a zero component stays that of w_C */
	double wi[3];
	for (int i = 0; i < 3; i++) wi[i] = s.wf[i] != 0.0 ? wc[i] + s.wf[i] : wc[i];
	double A[3][3];             /* d a / d psi_c = -[a x] */
	skew(a, A);
	for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) A[i][j] = -A[i][j];

	/* spool speeds and their derivatives: dOm/dv (velocity variables), dOm/dp (position variables) */
	double Om[GP_MAXSPOOL] = {0.0, 0.0, 0.0, 0.0};
	double dOmV[GP_MAXSPOOL][MAXR], dOmP[GP_MAXSPOOL][MAXR];
	std::memset(dOmV, 0, sizeof(dOmV));
	std::memset(dOmP, 0, sizeof(dOmP));
	for (int k = 0; k < ns; k++) {
		const SpoolSpec& sp = P.sp[k];
		if (sp.mode == 0 || sp.mode == 2) {
			/* node mode (g = 1) or geared mode (spool speed = r x the node's relative speed, g = r) */
			const double g = sp.mode == 2 ? sp.ratio : 1.0;
			double u[3], au[3];
			for (int i = 0; i < 3; i++) u[i] = s.w[sp.node][i] - wc[i];
			Om[k] = g * (a[0] * u[0] + a[1] * u[1] + a[2] * u[2]);
			for (int i = 0; i < 3; i++) dOmV[k][3 * sp.node + i] += g * a[i];
			if (C >= 0) {
				cross(a, u, au);
				for (int i = 0; i < 3; i++) {
					dOmV[k][3 * C + i] -= g * a[i];
					dOmP[k][3 * C + i] += g * au[i];
				}
			}
		} else {
			Om[k] = s.q[sp.idof];
			dOmP[k][3 * nn + sp.idof] = 1.0;
		}
	}
	if (!s.active) {
		/* not started: the states hold their values */
		for (int k = 0; k < ns; k++) {
			o.Omega[k] = Om[k];
			o.N[k] = Om[k] * RPM;
			o.T[k] = 0.0;
			o.Tc[k] = 0.0;
			for (int j = 0; j < ns; j++) o.dTdW[k][j] = 0.0;
		}
		for (int d = 0; d < nd; d++) {
			o.R[3 * nn + d] = -s.qp[d];
			if (jac) o.JV[3 * nn + d][3 * nn + d] = -1.0;
		}
		std::memset(&o.gas, 0, sizeof(o.gas));
		o.gas_status = -1;
		return o.gas_status;
	}
	double T[GP_MAXSPOOL], dT[GP_MAXSPOOL][GP_MAXSPOOL];
	std::memset(dT, 0, sizeof(dT));
	o.gas_status = spool_torque(s, Om, T, dT, jac, &o.gas);
	for (int k = 0; k < ns; k++) {
		o.Omega[k] = Om[k];
		o.N[k] = Om[k] * RPM;
		o.T[k] = T[k];
		o.Tc[k] = 0.0;
		for (int j = 0; j < ns; j++) o.dTdW[k][j] = dT[k][j];
	}
	/* dT_k / d(variables) */
	double dTV[GP_MAXSPOOL][MAXR], dTP[GP_MAXSPOOL][MAXR];
	for (int k = 0; k < ns; k++) {
		for (int c = 0; c < nv; c++) {
			double v = 0.0, p = 0.0;
			for (int j = 0; j < ns; j++) { v += dT[k][j] * dOmV[j][c]; p += dT[k][j] * dOmP[j][c]; }
			dTV[k][c] = v;
			dTP[k][c] = p;
		}
	}
	for (int k = 0; k < ns; k++) {
		const SpoolSpec& sp = P.sp[k];
		if (sp.mode == 0 || sp.mode == 2) {
			/* moment g T a on the node, -g T a on the casing (geared: gas, accessory and gearbox reactions) */
			const double g = sp.mode == 2 ? sp.ratio : 1.0;
			int S = sp.node;
			for (int i = 0; i < 3; i++) {
				o.R[3 * S + i] += g * T[k] * a[i];
				if (C >= 0) o.R[3 * C + i] -= g * T[k] * a[i];
			}
			if (jac) {
				for (int i = 0; i < 3; i++) {
					for (int c = 0; c < nv; c++) {
						o.JV[3 * S + i][c] += g * a[i] * dTV[k][c];
						o.JQ[3 * S + i][c] += g * a[i] * dTP[k][c];
						if (C >= 0) {
							o.JV[3 * C + i][c] -= g * a[i] * dTV[k][c];
							o.JQ[3 * C + i][c] -= g * a[i] * dTP[k][c];
						}
					}
					if (C >= 0) {
						for (int j = 0; j < 3; j++) {
							o.JQ[3 * S + i][3 * C + j] += g * T[k] * A[i][j];
							o.JQ[3 * C + i][3 * C + j] -= g * T[k] * A[i][j];
						}
					}
				}
			}
			if (sp.mode == 2 && C >= 0 && sp.J != 0.0) {
				/* gyroscopic moment on the casing of the difference between the angular momentum of the spool and that
				   of its reflected inertia on the output node: -J (1 - r) Omega (w x a) */
				const double Jg = sp.J * (1.0 - sp.ratio);
				double wa[3], Sa[3][3], Sw[3][3];
				cross(wi, a, wa);
				skew(a, Sa);
				skew(wi, Sw);
				for (int i = 0; i < 3; i++) o.R[3 * C + i] -= Jg * Om[k] * wa[i];
				if (jac) {
					for (int i = 0; i < 3; i++) {
						for (int c = 0; c < nv; c++) {
							o.JV[3 * C + i][c] -= Jg * wa[i] * dOmV[k][c];
							o.JQ[3 * C + i][c] -= Jg * wa[i] * dOmP[k][c];
						}
						for (int j = 0; j < 3; j++) {
							double SwSa = 0.0;
							for (int m = 0; m < 3; m++) SwSa += Sw[i][m] * Sa[m][j];
							o.JQ[3 * C + i][3 * C + j] += Jg * Om[k] * SwSa;
							o.JV[3 * C + i][3 * C + j] += Jg * Om[k] * Sa[i][j];
						}
					}
				}
			}
		} else {
			const int d = sp.idof, rO = 3 * nn + d;
			double Tc = 0.0, sc = 0.0;      /* coupling torque (spool side) and casing factor of T_c */
			const double r = sp.ratio;
			if (sp.out >= 0) {
				const int O = sp.out, rD = rO + 1;
				double uo[3], au[3], wo = 0.0;
				for (int i = 0; i < 3; i++) { uo[i] = s.w[O][i] - wc[i]; wo += a[i] * uo[i]; }
				Tc = sp.k * s.q[d + 1] + sp.c * s.qp[d + 1];
				sc = r - 1.0;
				o.R[rD] = Om[k] - r * wo - s.qp[d + 1];
				for (int i = 0; i < 3; i++) o.R[3 * O + i] += r * Tc * a[i];
				if (jac) {
					o.JQ[rD][3 * nn + d] += 1.0;
					o.JV[rD][3 * nn + d + 1] += -1.0;
					cross(a, uo, au);
					for (int i = 0; i < 3; i++) {
						o.JV[rD][3 * O + i] += -r * a[i];
						if (C >= 0) {
							o.JV[rD][3 * C + i] += r * a[i];
							o.JQ[rD][3 * C + i] += -r * au[i];
						}
						o.JQ[3 * O + i][3 * nn + d + 1] += r * sp.k * a[i];
						o.JV[3 * O + i][3 * nn + d + 1] += r * sp.c * a[i];
						if (C >= 0)
							for (int j = 0; j < 3; j++) o.JQ[3 * O + i][3 * C + j] += r * Tc * A[i][j];
					}
					o.JQ[rO][3 * nn + d + 1] += -sp.k;
					o.JV[rO][3 * nn + d + 1] += -sp.c;
					if (C >= 0) {
						for (int i = 0; i < 3; i++) {
							o.JQ[3 * C + i][3 * nn + d + 1] += -sc * sp.k * a[i];
							o.JV[3 * C + i][3 * nn + d + 1] += -sc * sp.c * a[i];
						}
					}
				}
			}
			o.Tc[k] = Tc;
			o.R[rO] = T[k] - Tc - sp.J * s.qp[d];
			if (jac) {
				o.JV[rO][3 * nn + d] += -sp.J;
				for (int c = 0; c < nv; c++) {
					o.JV[rO][c] += dTV[k][c];
					o.JQ[rO][c] += dTP[k][c];
				}
			}
			if (C >= 0) {
				double wa[3], f = -(T[k] + sc * Tc);
				cross(wi, a, wa);
				for (int i = 0; i < 3; i++) o.R[3 * C + i] += f * a[i] - sp.J * Om[k] * wa[i];
				if (jac) {
					double Sa[3][3], Sw[3][3];
					skew(a, Sa);
					skew(wi, Sw);
					for (int i = 0; i < 3; i++) {
						for (int c = 0; c < nv; c++) {
							o.JV[3 * C + i][c] += -a[i] * dTV[k][c];
							o.JQ[3 * C + i][c] += -a[i] * dTP[k][c];
						}
						o.JQ[3 * C + i][3 * nn + d] += -sp.J * wa[i];
						for (int j = 0; j < 3; j++) {
							double SwSa = 0.0;
							for (int m = 0; m < 3; m++) SwSa += Sw[i][m] * Sa[m][j];
							o.JQ[3 * C + i][3 * C + j] += f * A[i][j] + sp.J * Om[k] * SwSa;
							o.JV[3 * C + i][3 * C + j] += sp.J * Om[k] * Sa[i][j];
						}
					}
				}
			}
		}
	}
	if (P.thrust) {
		/* net thrust on the casing node: F = Fn t, t = R_C t0; with a failed gas path the last valid thrust */
		const int rF = nv;
		double dF[GP_MAXSPOOL] = {0.0, 0.0, 0.0, 0.0};
		double* t = o.t;
		for (int i = 0; i < 3; i++) t[i] = s.Rc[3 * i] * P.t0[0] + s.Rc[3 * i + 1] * P.t0[1] + s.Rc[3 * i + 2] * P.t0[2];
		if (o.gas_status == 0) {
			o.Fn = o.gas.Fn;
			if (jac) {
				gp_input in;
				double dFdN[GP_MAXSPOOL];
				input(s, Om, in);
				if (gp_tangent_thrust(gp, &in, &o.gas, dFdN, 0) == 0)
					for (int k = 0; k < ns; k++) dF[k] = dFdN[k] * RPM;
			}
		} else if (have_valid) {
			o.Fn = last.Fn;
		}
		for (int i = 0; i < 3; i++) o.R[rF + i] = o.Fn * t[i];
		if (jac) {
			double St[3][3];
			skew(t, St);
			for (int i = 0; i < 3; i++) {
				for (int c = 0; c < nv; c++) {
					double v = 0.0, p = 0.0;
					for (int j = 0; j < ns; j++) { v += dF[j] * dOmV[j][c]; p += dF[j] * dOmP[j][c]; }
					o.JV[rF + i][c] += t[i] * v;
					o.JQ[rF + i][c] += t[i] * p;
				}
				for (int j = 0; j < 3; j++) o.JQ[rF + i][3 * C + j] -= o.Fn * St[i][j];   /* d t / d psi_c = -[t x] */
			}
		}
	}
	return o.gas_status;
}

} /* namespace rdengine */
