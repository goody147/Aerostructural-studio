/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * gaspath.c - RotorDyn Studio gas-path library. See gaspath.h for the API and README.md of the library for the
 * equations, the file format and the provenance.
 *
 * Written new; sources of the relations:
 *   - gas properties: polynomials of bladerow/meanline.py (cp_wf, h_wf, phi_wf; Walsh & Fletcher form, own code)
 *   - inlet ram, burner enthalpy balance, convergent nozzle, duct loss scaling: procedures of bladerow/engine.py
 *     (ram_wf, burner_exit_temperature form "lhv298", nozzle_wf, flow-parameter-squared losses; own code)
 *   - torque-form maps (corrected flow, pressure ratio, corrected torque against corrected speed and beta):
 *     conventions of bladerow/maps.py (own code)
 *   - efficiency-form maps (corrected flow, pressure ratio, isentropic efficiency): textbook definitions of the
 *     isentropic efficiency of a compressor and of a turbine
 *   - standard atmosphere, corrected quantities, Euler energy relation W dh = Q omega: textbook relations.
 * No code was taken from NASA T-MATS or from the engine element of DYMORE4.
 */
#include "gaspath.h"

#include <ctype.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#undef far                      /* names of variables below */
#undef near
#endif

#define GP_R GP_GAS_CONSTANT    /* gas constant of air and products [J/(kg K)] (meanline.R_AIR) */
#define GP_TSTD 288.15
#define GP_PSTD 101325.0
#define GP_PI 3.14159265358979323846
#define GP_MAXSCH 32            /* points of a bleed schedule */

typedef struct {
	int nN, nB;
	double tt_ref;
	double *Nc, *beta, *Wc, *PR, *Tq;     /* Wc, PR, Tq: nN x nB, speed-major */
	/* efficiency form: eta (isentropic efficiency, nN x nB) is given and Tq is not; with er, the table PR holds the
	   expansion ratio Pt_in / Pt_out, which is interpolated and then inverted */
	double *eta;
	int er;
} gp_map;

typedef struct {
	char name[GP_NAMELEN];
	int type;
	int spool;          /* 0-based, map components */
	int nmaps;
	gp_map maps[2];
	double eram;        /* inlet: ram recovery factor on (Pt_ram - P0) */
	double dp, phi_ref; /* duct / burner: fractional loss at the reference flow parameter W sqrt(Tt)/Pt */
	double eta, lhv, tref;  /* burner */
	double area, cd, cv;    /* nozzle */
	double frac, wfix;      /* bleed: fraction of the flow and fixed flow [kg/s] taken overboard */
	/* bleed: return of the bled flow at the inlet of a downstream component ('to', ret -1: overboard)
	   and a fraction schedule against the corrected speed of a spool at the engine inlet ('schedule', nsch > 0) */
	int ret;
	char retname[GP_NAMELEN];
	int sch_spool, nsch;
	double sch_nc[GP_MAXSCH], sch_f[GP_MAXSCH];
	double guess;           /* map components: cold-start beta */
	double xmin, xmax;      /* map components: range of beta in the Newton iteration */
} gp_comp;

struct gp_engine {
	char name[64];
	int ncomp, nspool, nx;
	gp_comp c[GP_MAXCOMP];
	int xcomp[GP_MAXX];         /* component index of each unknown */
	double rpm_ref[GP_MAXSPOOL], inertia[GP_MAXSPOOL], qoff[GP_MAXSPOOL];
	double tol;
	int maxit;
};

/* ------------------------------------------------------------------------------------------- gas properties */
static const double CPA[9] = {0.992313, 0.236688, -1.852148, 6.083152, -8.893933, 7.097112, -3.234725, 0.794571,
	-0.081873};
static const double CPB[8] = {-0.718874, 8.747481, -15.863157, 17.254096, -10.233795, 3.081778, -0.361112, -0.003919};

static double cp_in(double T, double far)
{
	double z = T / 1000.0, a = 0.0, b = 0.0, zi = 1.0;
	int i;
	for (i = 0; i < 9; i++) {
		a += CPA[i] * zi;
		if (i < 8) b += CPB[i] * zi;
		zi *= z;
	}
	return 1000.0 * (a + far / (1.0 + far) * b);
}

static double h_in(double T, double far)
{
	double z = T / 1000.0, a = 0.0, b = 0.0, zi = z;
	int i;
	for (i = 0; i < 9; i++) {
		a += CPA[i] * zi / (i + 1);
		if (i < 8) b += CPB[i] * zi / (i + 1);
		zi *= z;
	}
	return 1.0e6 * (a + far / (1.0 + far) * b);
}

static double phi_in(double T, double far)
{
	double z = T / 1000.0, a = CPA[0] * log(z), b = CPB[0] * log(z), zi = z;
	int i;
	for (i = 1; i < 9; i++) {
		a += CPA[i] * zi / i;
		if (i < 8) b += CPB[i] * zi / i;
		zi *= z;
	}
	return 1000.0 * (a + far / (1.0 + far) * b);
}

GP_API double gp_cp(double T, double far)
{
	if (T < 200.0) T = 200.0;
	if (T > 2000.0) T = 2000.0;
	return cp_in(T, far);
}

/* enthalpy, continued outside 200..2000 K with the specific heat of the range end (meanline._h_x) */
GP_API double gp_h(double T, double far)
{
	if (T > 2000.0) return h_in(2000.0, far) + cp_in(2000.0, far) * (T - 2000.0);
	if (T < 200.0) return h_in(200.0, far) + cp_in(200.0, far) * (T - 200.0);
	return h_in(T, far);
}

GP_API double gp_phi(double T, double far)
{
	if (T > 2000.0) return phi_in(2000.0, far) + cp_in(2000.0, far) * log(T / 2000.0);
	if (T < 200.0) return phi_in(200.0, far) + cp_in(200.0, far) * log(T / 200.0);
	return phi_in(T, far);
}

GP_API double gp_t_from_h(double h, double far, double guess)
{
	double T = guess > 1.0 ? guess : 1000.0;
	int k;
	for (k = 0; k < 60; k++) {
		double dT = (gp_h(T, far) - h) / gp_cp(T, far);
		T -= dT;
		if (T < 1.0) T = 1.0;
		if (fabs(dT) < 1.0e-12 * T) break;
	}
	return T;
}

GP_API double gp_t_from_phi(double phi, double far, double guess)
{
	double T = guess > 1.0 ? guess : 1000.0;
	int k;
	for (k = 0; k < 60; k++) {
		double dT = (gp_phi(T, far) - phi) * T / gp_cp(T, far);
		T -= dT;
		if (T < 1.0) T = 1.0;
		if (fabs(dT) < 1.0e-12 * T) break;
	}
	return T;
}

GP_API void gp_isa(double alt, double dT, double* P, double* T)
{
	double t, p;
	if (alt <= 11000.0) {
		t = GP_TSTD - 0.0065 * alt;
		p = GP_PSTD * pow(t / GP_TSTD, 5.25588);
	} else {
		t = 216.65;
		p = 22632.06 * exp(-(alt - 11000.0) / 6341.62);
	}
	*P = p;
	*T = t + dT;
}

/* ------------------------------------------------------------------------------------------- maps */
static int seg(const double* a, int n, double v)
{
	/* cell index i in 0..n-2 with a[i] < v <= a[i+1] (numpy searchsorted(a, v) - 1, clipped): linear continuation
	   outside the axis */
	int lo = 0, hi = n;     /* first index with a[idx] >= v */
	while (lo < hi) {
		int mid = (lo + hi) / 2;
		if (a[mid] < v) lo = mid + 1; else hi = mid;
	}
	lo -= 1;
	if (lo < 0) lo = 0;
	if (lo > n - 2) lo = n - 2;
	return lo;
}

static void map_lookup1(const gp_map* m, double Nc, double beta, double* out)
{
	int i = seg(m->Nc, m->nN, Nc), j = seg(m->beta, m->nB, beta);
	double u = (Nc - m->Nc[i]) / (m->Nc[i + 1] - m->Nc[i]);
	double v = (beta - m->beta[j]) / (m->beta[j + 1] - m->beta[j]);
	const double* tabs[3] = {m->Wc, m->PR, m->eta ? m->eta : m->Tq};
	int k, nB = m->nB;
	for (k = 0; k < 3; k++) {
		const double* a = tabs[k];
		out[k] = (1.0 - u) * ((1.0 - v) * a[i * nB + j] + v * a[i * nB + j + 1])
			+ u * ((1.0 - v) * a[(i + 1) * nB + j] + v * a[(i + 1) * nB + j + 1]);
	}
	if (m->er) out[1] = 1.0 / out[1];
}

static void comp_lookup(const gp_comp* c, double Nc, double beta, double Tt, double* out)
{
	if (c->nmaps == 1) {
		map_lookup1(&c->maps[0], Nc, beta, out);
	} else {
		double o1[3], o2[3], f = (Tt - c->maps[0].tt_ref) / (c->maps[1].tt_ref - c->maps[0].tt_ref);
		int k;
		if (f < 0.0) f = 0.0;
		if (f > 1.0) f = 1.0;
		map_lookup1(&c->maps[0], Nc, beta, o1);
		map_lookup1(&c->maps[1], Nc, beta, o2);
		for (k = 0; k < 3; k++) out[k] = (1.0 - f) * o1[k] + f * o2[k];
	}
}

GP_API int gp_map_lookup(const gp_engine* e, int comp, double Nc, double beta, double Tt, double* out)
{
	if (comp < 0 || comp >= e->ncomp || e->c[comp].nmaps < 1) return 1;
	comp_lookup(&e->c[comp], Nc, beta, Tt, out);
	return 0;
}

GP_API int gp_map_axes(const gp_engine* e, int comp, double* Nc, double* beta)
{
	const gp_comp* c;
	int k;
	if (comp < 0 || comp >= e->ncomp || e->c[comp].nmaps < 1) return 1;
	c = &e->c[comp];
	for (k = 0; k < c->nmaps; k++) {
		const gp_map* m = &c->maps[k];
		if (k == 0 || m->Nc[0] > Nc[0]) Nc[0] = m->Nc[0];
		if (k == 0 || m->Nc[m->nN - 1] < Nc[1]) Nc[1] = m->Nc[m->nN - 1];
		if (k == 0 || m->beta[0] > beta[0]) beta[0] = m->beta[0];
		if (k == 0 || m->beta[m->nB - 1] < beta[1]) beta[1] = m->beta[m->nB - 1];
	}
	return 0;
}

/* ------------------------------------------------------------------------------------------- components */
static void ram(double P0, double T0, double mach, double eram, double* Pt, double* Tt, double* V)
{
	double cp = gp_cp(T0, 0.0);
	double v = mach * sqrt(cp / (cp - GP_R) * GP_R * T0);
	double tt = gp_t_from_h(gp_h(T0, 0.0) + 0.5 * v * v, 0.0, T0);
	double pr = P0 * exp((gp_phi(tt, 0.0) - gp_phi(T0, 0.0)) / GP_R);
	*Pt = P0 + eram * (pr - P0);
	*Tt = tt;
	*V = v;
}

/* isentropic static state at Ps: Ts, V, Mach number */
static void nz_static(double Pt, double Tt, double far, double Ps, double* Ts, double* V, double* M)
{
	double ts = gp_t_from_phi(gp_phi(Tt, far) - GP_R * log(Pt / Ps), far, Tt);
	double dh = 2.0 * (gp_h(Tt, far) - gp_h(ts, far));
	double cp = gp_cp(ts, far);
	*Ts = ts;
	*V = sqrt(dh > 0.0 ? dh : 0.0);
	*M = *V / sqrt(cp / (cp - GP_R) * GP_R * ts);
}

/* critical (Mach 1) state of an isentropic expansion from Tt: static temperature Ts*, velocity V*, pressure ratio
   Ps* / Pt (Newton on Ts: 2 (h(Tt) - h(Ts)) = gamma(Ts) R Ts) */
static void nz_critical(double Tt, double far, double* Ts, double* V, double* pr)
{
	double ts = Tt / 1.2, cp, g, F;
	int k;
	for (k = 0; k < 60; k++) {
		double dF, dT;
		cp = gp_cp(ts, far);
		g = cp / (cp - GP_R);
		F = 2.0 * (gp_h(Tt, far) - gp_h(ts, far)) - g * GP_R * ts;
		dF = -2.0 * cp - g * GP_R;
		dT = -F / dF;
		ts += dT;
		if (fabs(dT) < 1.0e-13 * ts) break;
	}
	cp = gp_cp(ts, far);
	*Ts = ts;
	*V = sqrt(cp / (cp - GP_R) * GP_R * ts);
	*pr = exp(-(gp_phi(Tt, far) - gp_phi(ts, far)) / GP_R);
}

/* convergent nozzle: expansion to P0, or to the critical pressure when that lies above P0 (choked) */
static void nozzle(double Pt, double Tt, double far, double P0, double A, double cd, double* W, double* V, double* Ps)
{
	double ts, v, m, pr;
	if (Pt <= P0) {
		*W = 0.0; *V = 0.0; *Ps = P0;
		return;
	}
	nz_critical(Tt, far, &ts, &v, &pr);
	if (pr * Pt > P0) {                     /* choked */
		*Ps = pr * Pt;
	} else {
		*Ps = P0;
		nz_static(Pt, Tt, far, P0, &ts, &v, &m);
	}
	*W = cd * *Ps / (GP_R * ts) * v * A;
	*V = v;
}

/* inverse of the nozzle: total pressure Pt that passes the flow W at Tt (smooth in W, no square-root singularity at
   Pt = P0; used for the nozzle residual). Also returns the exit velocity and the throat static pressure. */
static double nozzle_pt(double W, double Tt, double far, double P0, double A, double cd, double* V, double* Ps)
{
	double ts, v, pr, K, h0 = gp_h(Tt, far);
	int k;
	nz_critical(Tt, far, &ts, &v, &pr);
	K = cd * pr / (GP_R * ts) * v * A;       /* choked flow per unit total pressure */
	if (W <= 0.0) {
		*V = 0.0; *Ps = P0;
		return P0;
	}
	if (W >= K * P0 / pr) {                  /* choked: W = K Pt */
		*V = v; *Ps = pr * W / K;
		return W / K;
	}
	/* unchoked: W = cd A P0 V / (R Ts(V)), Ts(V) from h(Ts) = h(Tt) - V^2/2; monotone in V on (0, V*) */
	{
		double vv = W * GP_R * Tt / (P0 * A * cd), t2 = Tt;
		if (vv > v) vv = v;
		for (k = 0; k < 60; k++) {
			double f, df, dv;
			t2 = gp_t_from_h(h0 - 0.5 * vv * vv, far, t2);
			f = cd * A * P0 * vv / (GP_R * t2) - W;
			/* dTs/dV = -V / cp */
			df = cd * A * P0 / (GP_R * t2) * (1.0 + vv * vv / (gp_cp(t2, far) * t2));
			dv = -f / df;
			vv += dv;
			if (vv > v) vv = v;
			if (vv < 0.0) vv = 0.5 * (vv - dv);
			if (fabs(dv) < 1.0e-14 * (vv > 1.0 ? vv : 1.0)) break;
		}
		t2 = gp_t_from_h(h0 - 0.5 * vv * vv, far, t2);
		*V = vv; *Ps = P0;
		return P0 * exp((gp_phi(Tt, far) - gp_phi(t2, far)) / GP_R);
	}
}

static double loss(const gp_comp* c, double W, double Tt, double Pt)
{
	double f = c->dp;
	if (c->phi_ref > 0.0) {
		double r = W * sqrt(Tt) / Pt / c->phi_ref;
		f *= r * r;
	}
	return Pt * (1.0 - f);
}

/* ambient state of an input */
static void ambient(const gp_input* in, double* P0, double* T0)
{
	double p, t;
	gp_isa(in->alt, in->dT, &p, &t);
	*P0 = in->P0 > 0.0 ? in->P0 : p;
	*T0 = in->T0 > 0.0 ? in->T0 : t;
}

/* chain from the first component to (but excluding) component 'upto', at air flow W; returns 0 or 2 */
static int upstream(const gp_engine* e, const gp_input* in, int upto, double W, double P0, double T0,
	double* Pt, double* Tt, double* V0, gp_result* res)
{
	int i;
	double pt = P0, tt = T0;
	*V0 = 0.0;
	for (i = 0; i < upto; i++) {
		const gp_comp* c = &e->c[i];
		if (c->type == GP_INLET) {
			ram(P0, T0, in->mach, c->eram, &pt, &tt, V0);
		} else if (c->type == GP_DUCT) {
			pt = loss(c, W, tt, pt);
			if (!(pt > 0.0)) return 2;
		} else {
			return 2;   /* only inlet and ducts may precede the first map component (checked at load) */
		}
		if (res) {
			gp_station* s = &res->st[i];
			memset(s, 0, sizeof(*s));
			s->W = W; s->Pt = pt; s->Tt = tt;
		}
	}
	*Pt = pt;
	*Tt = tt;
	return 0;
}

GP_API int gp_eval(const gp_engine* e, const gp_input* in, const double* x, double* r, gp_result* res)
{
	double P0, T0, V0 = 0.0, W = 0.0, Wa = 0.0, Wfu = 0.0, far = 0.0, Pt = 0.0, Tt = 0.0;
	int i, k, ix = 0, ir = 0, first = e->xcomp[0];
	double Qmap[GP_MAXSPOOL];
	double rW[GP_MAXCOMP], rWa[GP_MAXCOMP], rWf[GP_MAXCOMP], rH[GP_MAXCOMP];   /* bled flows returned per target */
	gp_result tmp;
	if (!res) res = &tmp;
	memset(rW, 0, sizeof(rW)); memset(rWa, 0, sizeof(rWa)); memset(rWf, 0, sizeof(rWf)); memset(rH, 0, sizeof(rH));
	memset(Qmap, 0, sizeof(Qmap));
	ambient(in, &P0, &T0);
	res->P0 = P0; res->T0 = T0;
	res->ncomp = e->ncomp;
	res->nspool = e->nspool;
	res->nx = e->nx;
	for (k = 0; k < e->nx; k++) res->x[k] = x[k];
	/* first map component sets the air flow; the inlet and ducts ahead of it depend on that flow (fixed point) */
	{
		const gp_comp* c = &e->c[first];
		double o[3], ptc = 0.0, ttc = 0.0;
		int it;
		W = -1.0;
		for (it = 0; it < 50; it++) {
			double th, de, Nc, Wn;
			if (upstream(e, in, first, W > 0.0 ? W : 0.0, P0, T0, &ptc, &ttc, &V0, NULL)) return 2;
			th = ttc / GP_TSTD; de = ptc / GP_PSTD;
			Nc = in->N[c->spool] / sqrt(th);
			comp_lookup(c, Nc, x[0], ttc, o);
			Wn = o[0] * de / sqrt(th);
			if (W >= 0.0 && fabs(Wn - W) <= 1.0e-15 * fabs(Wn)) { W = Wn; break; }
			W = Wn;
		}
		if (upstream(e, in, first, W, P0, T0, &Pt, &Tt, &V0, res)) return 2;
		res->Pt2 = Pt; res->Tt2 = Tt; res->V0 = V0;
		Wa = W;
	}
	if (!(W > 0.0)) return 2;
	res->W = W;
	for (i = first; i < e->ncomp; i++) {
		const gp_comp* c = &e->c[i];
		gp_station* s = &res->st[i];
		memset(s, 0, sizeof(*s));
		if (rW[i] > 0.0) {     /* bled flow returned here: adiabatic mixing at the main-stream total pressure */
			double Hm = W * gp_h(Tt, far) + rH[i];
			Wa += rWa[i];
			Wfu += rWf[i];
			W += rW[i];
			far = Wa > 0.0 ? Wfu / Wa : 0.0;
			Tt = gp_t_from_h(Hm / W, far, Tt);
		}
		if (c->type == GP_COMPRESSOR || c->type == GP_TURBINE) {
			double th = Tt / GP_TSTD, de = Pt / GP_PSTD, o[3], Wm, om, h2, beta = x[ix];
			double N = in->N[c->spool];
			s->Nc = N / sqrt(th);
			comp_lookup(c, s->Nc, beta, Tt, o);
			Wm = o[0] * de / sqrt(th);
			if (i != first) r[ir++] = Wm / W - 1.0;
			s->beta = beta; s->Wc = o[0]; s->PR = o[1];
			om = N * GP_PI / 30.0;
			if (c->maps[0].eta) {
				/* efficiency form: the enthalpy change is that of the isentropic process to the exit pressure, divided
				   (compressor) or multiplied (turbine) by the efficiency o[2]; the torque is that of the flow W */
				double h1 = gp_h(Tt, far), dhs;
				if (!(o[1] > 0.0) || !(o[2] > 0.0) || !(om > 0.0)) return 2;
				dhs = gp_h(gp_t_from_phi(gp_phi(Tt, far) + GP_R * log(o[1]), far, Tt), far) - h1;
				h2 = h1 + (c->type == GP_COMPRESSOR ? dhs / o[2] : dhs * o[2]);
				s->Q = W * (h2 - h1) / om;
			} else {
				s->Q = o[2] * de;
				h2 = gp_h(Tt, far) + s->Q * om / W;
			}
			s->choked = beta > 1.0;
			Qmap[c->spool] += s->Q;
			Tt = gp_t_from_h(h2, far, Tt);
			Pt = o[1] * Pt;
			ix++;
		} else if (c->type == GP_DUCT) {
			Pt = loss(c, W, Tt, Pt);
		} else if (c->type == GP_BLEED) {
			double fr = in->bleed >= 0.0 ? in->bleed : c->frac;
			double Wn;
			if (c->nsch > 0 && in->bleed < 0.0) {      /* schedule, held at its ends */
				double Ncs = in->N[c->sch_spool] / sqrt(res->Tt2 / GP_TSTD);
				if (c->nsch == 1 || Ncs <= c->sch_nc[0]) fr = c->sch_f[0];
				else if (Ncs >= c->sch_nc[c->nsch - 1]) fr = c->sch_f[c->nsch - 1];
				else {
					int j = seg(c->sch_nc, c->nsch, Ncs);
					double u = (Ncs - c->sch_nc[j]) / (c->sch_nc[j + 1] - c->sch_nc[j]);
					fr = (1.0 - u) * c->sch_f[j] + u * c->sch_f[j + 1];
				}
			}
			Wn = W * (1.0 - fr) - c->wfix;
			if (!(Wn > 0.0)) return 2;
			if (c->ret > i) {          /* store the bled flow (air, fuel, enthalpy) for its target */
				double Wb = W - Wn;
				rW[c->ret] += Wb;
				rWa[c->ret] += Wa * Wb / W;
				rWf[c->ret] += Wfu * Wb / W;
				rH[c->ret] += Wb * gp_h(Tt, far);
			}
			Wa *= Wn / W;
			Wfu *= Wn / W;
			W = Wn;
		} else if (c->type == GP_BURNER) {
			double wf = in->Wf > 0.0 ? in->Wf : 0.0, Win = W, farin = far, hout, hr1, hr2;
			Pt = loss(c, W, Tt, Pt);
			Wfu += wf;
			W = Wa + Wfu;
			far = Wfu / Wa;
			/* tref 0: no reference temperature, the enthalpies of the property functions (zero at 0 K) as they are */
			hr1 = c->tref > 0.0 ? gp_h(c->tref, farin) : 0.0;
			hr2 = c->tref > 0.0 ? gp_h(c->tref, far) : 0.0;
			hout = (Win * (gp_h(Tt, farin) - hr1) + wf * c->eta * c->lhv) / W + hr2;
			Tt = wf > 0.0 ? gp_t_from_h(hout, far, Tt + 500.0) : Tt;
			res->Wf = wf; res->far4 = far;
		} else if (c->type == GP_NOZZLE) {
			double Wn, V, Ps, Preq;
			/* residual on the total pressure the nozzle needs for the flow (smooth), relative to Pt */
			Preq = nozzle_pt(W, Tt, far, P0, c->area, c->cd, &V, &Ps);
			r[ir++] = (Pt - Preq) / Pt;
			nozzle(Pt, Tt, far, P0, c->area, c->cd, &Wn, &V, &Ps);
			res->V8 = V; res->Ps8 = Ps; res->W8 = Wn;
			res->Fg = c->cv * W * V + (Ps - P0) * c->area;
			res->Fn = res->Fg - Wa * V0;
		} else {
			return 2;
		}
		if (!(Pt > 0.0) || !(Tt > 0.0) || Pt != Pt || Tt != Tt) return 2;
		s->W = W; s->fuel_air = far; s->Pt = Pt; s->Tt = Tt;
	}
	for (k = 0; k < e->nspool; k++) {
		double om = in->N[k] * GP_PI / 30.0;
		res->Qmap[k] = Qmap[k];
		res->Qoff[k] = e->qoff[k] + in->Qx[k];
		res->Qnet[k] = -Qmap[k] - res->Qoff[k];
		res->Pnet[k] = res->Qnet[k] * om;
	}
	for (k = 0; k < ir; k++) {
		if (r[k] != r[k]) return 2;
	}
	return 0;
}

/* ------------------------------------------------------------------------------------------- Newton */
static int lu_solve(int n, double* A, double* b)
{
	/* Gaussian elimination with partial pivoting, A row-major n x n, b overwritten with the solution */
	int i, j, k;
	for (k = 0; k < n; k++) {
		int p = k;
		double mx = fabs(A[k * n + k]);
		for (i = k + 1; i < n; i++) {
			if (fabs(A[i * n + k]) > mx) { mx = fabs(A[i * n + k]); p = i; }
		}
		if (!(mx > 0.0)) return 1;
		if (p != k) {
			double t;
			for (j = 0; j < n; j++) { t = A[k * n + j]; A[k * n + j] = A[p * n + j]; A[p * n + j] = t; }
			t = b[k]; b[k] = b[p]; b[p] = t;
		}
		for (i = k + 1; i < n; i++) {
			double f = A[i * n + k] / A[k * n + k];
			for (j = k; j < n; j++) A[i * n + j] -= f * A[k * n + j];
			b[i] -= f * b[k];
		}
	}
	for (i = n - 1; i >= 0; i--) {
		double s = b[i];
		for (j = i + 1; j < n; j++) s -= A[i * n + j] * b[j];
		b[i] = s / A[i * n + i];
	}
	return 0;
}

static double nrm(const double* r, int n)
{
	double s = 0.0;
	int i;
	for (i = 0; i < n; i++) s += r[i] * r[i];
	return sqrt(s);
}

static double nrmi(const double* r, int n)
{
	double s = 0.0;
	int i;
	for (i = 0; i < n; i++) if (fabs(r[i]) > s) s = fabs(r[i]);
	return s;
}

static void clampx(const gp_engine* e, double* x)
{
	int k;
	for (k = 0; k < e->nx; k++) {
		const gp_comp* c = &e->c[e->xcomp[k]];
		if (x[k] < c->xmin) x[k] = c->xmin;
		if (x[k] > c->xmax) x[k] = c->xmax;
	}
}

/* Jacobian dr/dx by central differences */
static int jac_x(const gp_engine* e, const gp_input* in, const double* x, double* J)
{
	int n = e->nx, j, i;
	double xp[GP_MAXX], rp[GP_MAXX], rm[GP_MAXX], h = 1.0e-7;
	for (j = 0; j < n; j++) {
		for (i = 0; i < n; i++) xp[i] = x[i];
		xp[j] = x[j] + h;
		if (gp_eval(e, in, xp, rp, NULL)) return 2;
		xp[j] = x[j] - h;
		if (gp_eval(e, in, xp, rm, NULL)) return 2;
		for (i = 0; i < n; i++) J[i * n + j] = (rp[i] - rm[i]) / (2.0 * h);
	}
	return 0;
}

static int newton(const gp_engine* e, const gp_input* in, double* x, gp_result* res, int* iters)
{
	int n = e->nx, it, k;
	double r[GP_MAXX], J[GP_MAXX * GP_MAXX], dx[GP_MAXX], xt[GP_MAXX], rt[GP_MAXX], f0;
	clampx(e, x);
	if (gp_eval(e, in, x, r, res)) return 2;
	f0 = nrm(r, n);
	for (it = 0; it < e->maxit; it++) {
		double lam = 1.0, mx = 0.0;
		int ok = 0, ls;
		if (nrmi(r, n) < e->tol) {
			res->resid = nrmi(r, n);
			return 0;
		}
		(*iters)++;
		if (jac_x(e, in, x, J)) return 2;
		for (k = 0; k < n; k++) dx[k] = -r[k];
		if (lu_solve(n, J, dx)) return 1;
		for (k = 0; k < n; k++) if (fabs(dx[k]) > mx) mx = fabs(dx[k]);
		if (mx > 0.3) lam = 0.3 / mx;
		for (ls = 0; ls < 30; ls++) {
			double f1;
			for (k = 0; k < n; k++) xt[k] = x[k] + lam * dx[k];
			clampx(e, xt);
			if (gp_eval(e, in, xt, rt, NULL) == 0) {
				f1 = nrm(rt, n);
				if (f1 < (1.0 - 1.0e-4 * lam) * f0 || f1 < 0.1 * e->tol) { ok = 1; break; }
			}
			lam *= 0.5;
		}
		if (!ok) return 1;
		for (k = 0; k < n; k++) { x[k] = xt[k]; r[k] = rt[k]; }
		f0 = nrm(r, n);
	}
	if (gp_eval(e, in, x, r, res)) return 2;
	res->resid = nrmi(r, n);
	return nrmi(r, n) < e->tol ? 0 : 1;
}

GP_API int gp_solve(const gp_engine* e, const gp_input* in, const double* x0, gp_result* res)
{
	static const double grid[] = {0.5, 0.2, 0.05, 0.8, 0.01, 1.2, 0.35, 1.6};
	const int ng = (int)(sizeof(grid) / sizeof(grid[0]));
	double x[GP_MAXX];
	int n = e->nx, k, st = 1, iters = 0, starts = 0, idx[GP_MAXX], done = 0;
	/* 1: given start; 2: the file's guesses; 3: a grid of starts (all unknowns for n <= 3, common values otherwise) */
	if (x0) {
		for (k = 0; k < n; k++) x[k] = x0[k];
		starts++;
		st = newton(e, in, x, res, &iters);
		done = st == 0;
	}
	if (!done) {
		for (k = 0; k < n; k++) x[k] = e->c[e->xcomp[k]].guess;
		starts++;
		st = newton(e, in, x, res, &iters);
		done = st == 0;
	}
	if (!done) {
		long tot = 1, m;
		for (k = 0; k < n; k++) tot *= (n <= 3 ? ng : 1);
		if (n > 3) tot = ng;
		for (m = 0; m < tot && !done; m++) {
			long q = m;
			for (k = 0; k < n; k++) {
				if (n <= 3) { idx[k] = (int)(q % ng); q /= ng; } else idx[k] = (int)m;
				x[k] = grid[idx[k]];
				if (e->c[e->xcomp[k]].type == GP_TURBINE && grid[idx[k]] > 0.6 && grid[idx[k]] < 1.0) x[k] *= 0.5;
			}
			starts++;
			st = newton(e, in, x, res, &iters);
			done = st == 0;
		}
	}
	res->status = done ? 0 : (st == 2 ? 2 : 1);
	res->iterations = iters;
	res->restarts = starts;
	if (done) {
		double r[GP_MAXX];
		gp_eval(e, in, x, r, res);
		res->resid = nrmi(r, n);
		res->status = 0;
		res->iterations = iters;
		res->restarts = starts;
	}
	return res->status;
}

GP_API int gp_solve_from(const gp_engine* e, const gp_input* in, const double* x0, gp_result* res)
{
	double x[GP_MAXX], r[GP_MAXX];
	int n = e->nx, k, iters = 0, st;
	for (k = 0; k < n; k++) x[k] = x0[k];
	st = newton(e, in, x, res, &iters);
	if (st == 0) {
		gp_eval(e, in, x, r, res);
		res->resid = nrmi(r, n);
	}
	res->status = st == 0 ? 0 : (st == 2 ? 2 : 1);
	res->iterations = iters;
	res->restarts = 1;
	return res->status;
}

/* tangents of the spool torques and of the net thrust at a converged result; any output may be NULL */
static int tangent(const gp_engine* e, const gp_input* in, const gp_result* res, double* dQdN, double* dQdWf,
	double* dFdN, double* dFdWf)
{
	int n = e->nx, ns = e->nspool, i, j, s;
	double J[GP_MAXX * GP_MAXX], rp[GP_MAXX], rm[GP_MAXX], b[GP_MAXX], x[GP_MAXX];
	double Qx[GP_MAXSPOOL][GP_MAXX], Fx[GP_MAXX];
	gp_result a, c;
	gp_input ip;
	const double hx = 1.0e-7;
	for (i = 0; i < n; i++) x[i] = res->x[i];
	/* dQ/dx and dFn/dx */
	for (j = 0; j < n; j++) {
		double xp[GP_MAXX];
		for (i = 0; i < n; i++) xp[i] = x[i];
		xp[j] = x[j] + hx;
		if (gp_eval(e, in, xp, rp, &a)) return 2;
		xp[j] = x[j] - hx;
		if (gp_eval(e, in, xp, rm, &c)) return 2;
		for (i = 0; i < n; i++) J[i * n + j] = (rp[i] - rm[i]) / (2.0 * hx);
		for (s = 0; s < ns; s++) Qx[s][j] = (a.Qnet[s] - c.Qnet[s]) / (2.0 * hx);
		Fx[j] = (a.Fn - c.Fn) / (2.0 * hx);
	}
	/* parameters: spool speeds, then fuel flow */
	for (j = 0; j <= ns; j++) {
		double h, Jc[GP_MAXX * GP_MAXX], dQp[GP_MAXSPOOL], dFp;
		if (j < ns && !dQdN && !dFdN) continue;
		if (j == ns && !dQdWf && !dFdWf) continue;
		ip = *in;
		if (j < ns) {
			h = 1.0e-6 * (e->rpm_ref[j] > 0.0 ? e->rpm_ref[j] : 1.0e4);
			ip.N[j] = in->N[j] + h;
		} else {
			h = 1.0e-6 * (in->Wf > 1.0e-3 ? in->Wf : 1.0e-3);
			ip.Wf = in->Wf + h;
		}
		if (gp_eval(e, &ip, x, rp, &a)) return 2;
		if (j < ns) ip.N[j] = in->N[j] - h; else ip.Wf = in->Wf - h;
		if (j == ns && ip.Wf < 0.0) {     /* one-sided at zero fuel */
			ip.Wf = in->Wf;
			if (gp_eval(e, &ip, x, rm, &c)) return 2;
			h *= 0.5;
		} else if (gp_eval(e, &ip, x, rm, &c)) {
			return 2;
		}
		for (i = 0; i < n; i++) b[i] = -(rp[i] - rm[i]) / (2.0 * h);
		for (i = 0; i < n * n; i++) Jc[i] = J[i];
		if (lu_solve(n, Jc, b)) return 1;        /* b = dx/dparameter */
		for (s = 0; s < ns; s++) {
			dQp[s] = (a.Qnet[s] - c.Qnet[s]) / (2.0 * h);
			for (i = 0; i < n; i++) dQp[s] += Qx[s][i] * b[i];
			if (j < ns) {
				if (dQdN) dQdN[s * GP_MAXSPOOL + j] = dQp[s];
			} else if (dQdWf) {
				dQdWf[s] = dQp[s];
			}
		}
		dFp = (a.Fn - c.Fn) / (2.0 * h);
		for (i = 0; i < n; i++) dFp += Fx[i] * b[i];
		if (j < ns) {
			if (dFdN) dFdN[j] = dFp;
		} else if (dFdWf) {
			*dFdWf = dFp;
		}
	}
	return 0;
}

GP_API int gp_tangent(const gp_engine* e, const gp_input* in, const gp_result* res, double* dQdN, double* dQdWf)
{
	return tangent(e, in, res, dQdN, dQdWf, 0, 0);
}

GP_API int gp_tangent_thrust(const gp_engine* e, const gp_input* in, const gp_result* res, double* dFdN, double* dFdWf)
{
	return tangent(e, in, res, 0, 0, dFdN, dFdWf);
}

/* ------------------------------------------------------------------------------------------- transient */
static double wf_of_t(const gp_input* in, int nwf, const double* tw, const double* wf, double t)
{
	int k;
	if (nwf <= 0) return in->Wf;
	if (t <= tw[0]) return wf[0];
	if (t >= tw[nwf - 1]) return wf[nwf - 1];
	for (k = 0; k < nwf - 1; k++) {
		if (t <= tw[k + 1]) {
			double d = tw[k + 1] - tw[k];
			return d > 0.0 ? wf[k] + (wf[k + 1] - wf[k]) * (t - tw[k]) / d : wf[k + 1];
		}
	}
	return wf[nwf - 1];
}

static int rhs(const gp_engine* e, const gp_input* in0, double t, const double* N, const double* J,
	const double* c0, const double* c1, const double* c2, int nwf, const double* tw, const double* wf,
	double* xw, int* have, double* dw, gp_result* res)
{
	gp_input in = *in0;
	int s, st;
	for (s = 0; s < e->nspool; s++) in.N[s] = N[s];
	in.Wf = wf_of_t(in0, nwf, tw, wf, t);
	st = gp_solve(e, &in, *have ? xw : NULL, res);
	if (st) return st;
	for (s = 0; s < e->nx; s++) xw[s] = res->x[s];
	*have = 1;
	for (s = 0; s < e->nspool; s++) {
		double ql = (c0 ? c0[s] : 0.0) + (c1 ? c1[s] * N[s] : 0.0) + (c2 ? c2[s] * N[s] * fabs(N[s]) : 0.0);
		dw[s] = (res->Qnet[s] - ql) / J[s];     /* rad/s^2 */
	}
	return 0;
}

GP_API int gp_transient_rk4(const gp_engine* e, const gp_input* in, const double* N0, const double* J,
	const double* c0, const double* c1, const double* c2, int nwf, const double* tw, const double* wf,
	double dt, int nsteps, int every, double* t_out, double* N_out, double* Q_out, double* W_out,
	double* Tt4_out, int* status_out)
{
	int ns = e->nspool, s, k, nrec = 0, have = 0, b, iburn = -1;
	double N[GP_MAXSPOOL], xw[GP_MAXX], k1[GP_MAXSPOOL], k2[GP_MAXSPOOL], k3[GP_MAXSPOOL], k4[GP_MAXSPOOL];
	double Nt[GP_MAXSPOOL], t = 0.0;
	const double c = 30.0 / GP_PI;      /* rad/s -> rpm */
	gp_result res;
	if (every < 1) every = 1;
	for (b = 0; b < e->ncomp; b++) if (e->c[b].type == GP_BURNER) iburn = b;
	for (s = 0; s < ns; s++) N[s] = N0[s];
	for (k = 0; k <= nsteps; k++) {
		int st = rhs(e, in, t, N, J, c0, c1, c2, nwf, tw, wf, xw, &have, k1, &res);
		if (st) return -1 - k;
		if (k % every == 0) {
			if (t_out) t_out[nrec] = t;
			for (s = 0; s < ns; s++) {
				if (N_out) N_out[nrec * ns + s] = N[s];
				if (Q_out) Q_out[nrec * ns + s] = res.Qnet[s];
			}
			if (W_out) W_out[nrec] = res.W;
			if (Tt4_out) Tt4_out[nrec] = iburn >= 0 ? res.st[iburn].Tt : 0.0;
			if (status_out) status_out[nrec] = res.status;
			nrec++;
		}
		if (k == nsteps) break;
		for (s = 0; s < ns; s++) Nt[s] = N[s] + 0.5 * dt * k1[s] * c;
		if (rhs(e, in, t + 0.5 * dt, Nt, J, c0, c1, c2, nwf, tw, wf, xw, &have, k2, &res)) return -1 - k;
		for (s = 0; s < ns; s++) Nt[s] = N[s] + 0.5 * dt * k2[s] * c;
		if (rhs(e, in, t + 0.5 * dt, Nt, J, c0, c1, c2, nwf, tw, wf, xw, &have, k3, &res)) return -1 - k;
		for (s = 0; s < ns; s++) Nt[s] = N[s] + dt * k3[s] * c;
		if (rhs(e, in, t + dt, Nt, J, c0, c1, c2, nwf, tw, wf, xw, &have, k4, &res)) return -1 - k;
		for (s = 0; s < ns; s++) N[s] += dt * c * (k1[s] + 2.0 * k2[s] + 2.0 * k3[s] + k4[s]) / 6.0;
		t = (k + 1) * dt;
	}
	return nrec;
}

/* ------------------------------------------------------------------------------------------- file reader */
typedef struct {
	char* buf;
	char** tok;
	int n, pos;
} toks;

/* opens a file for reading; the path is a text in UTF-8 or, on Windows, in the code page of the process */
static FILE* open_file(const char* path)
{
#ifdef _WIN32
	wchar_t w[4096];
	if (MultiByteToWideChar(CP_UTF8, MB_ERR_INVALID_CHARS, path, -1, w, 4096) > 0) return _wfopen(w, L"rb");
#endif
	return fopen(path, "rb");
}

static char* read_text(const char* path, char* err, int nerr)
{
	FILE* f = open_file(path);
	long len;
	char* buf;
	if (!f) { snprintf(err, nerr, "cannot open %s", path); return NULL; }
	fseek(f, 0, SEEK_END);
	len = ftell(f);
	fseek(f, 0, SEEK_SET);
	buf = (char*)malloc(len + 1);
	if (!buf) { fclose(f); snprintf(err, nerr, "out of memory"); return NULL; }
	if ((long)fread(buf, 1, len, f) != len) {
		fclose(f);
		free(buf);
		snprintf(err, nerr, "read error %s", path);
		return NULL;
	}
	fclose(f);
	buf[len] = 0;
	return buf;
}

/* words of the text in T->buf, which is modified in place */
static int tokenize(toks* T, char* err, int nerr)
{
	char* p;
	int room = 1024, inword = 0;
	T->tok = (char**)malloc(room * sizeof(char*));
	if (!T->tok) { snprintf(err, nerr, "out of memory"); return 1; }
	T->n = 0;
	T->pos = 0;
	for (p = T->buf; *p; p++) {
		if (*p == '#') {                 /* comment to the end of the line */
			while (*p && *p != '\n') { *p = 0; p++; }
			inword = 0;
			if (!*p) break;
		}
		if (isspace((unsigned char)*p)) {
			*p = 0;
			inword = 0;
		} else if (!inword) {
			if (T->n == room) {
				char** more = (char**)realloc(T->tok, 2 * room * sizeof(char*));
				if (!more) { snprintf(err, nerr, "out of memory"); return 1; }
				T->tok = more;
				room *= 2;
			}
			T->tok[T->n++] = p;
			inword = 1;
		}
	}
	return 0;
}

static const char* tk_next(toks* T) { return T->pos < T->n ? T->tok[T->pos++] : NULL; }
static const char* tk_peek(toks* T) { return T->pos < T->n ? T->tok[T->pos] : NULL; }

static int tk_num(toks* T, double* v)
{
	const char* s = tk_next(T);
	char* end;
	if (!s) return 1;
	*v = strtod(s, &end);
	return *end != 0;
}

static void map_free(gp_map* m)
{
	free(m->Nc); free(m->beta); free(m->Wc); free(m->PR); free(m->Tq); free(m->eta);
	memset(m, 0, sizeof(*m));
}

static int read_array(toks* T, const char* key, int n, double** out, char* err, int nerr)
{
	const char* s = tk_next(T);
	int i;
	if (!s || strcmp(s, key) != 0) { snprintf(err, nerr, "map: '%s' expected, got '%s'", key, s ? s : "EOF"); return 1; }
	*out = (double*)malloc(n * sizeof(double));
	for (i = 0; i < n; i++) {
		if (tk_num(T, &(*out)[i])) { snprintf(err, nerr, "map: number %d of %s", i, key); return 1; }
	}
	return 0;
}

static int read_map(toks* T, gp_map* m, char* err, int nerr)
{
	const char* s;
	double v;
	int i;
	m->nN = m->nB = 0;
	m->tt_ref = 0.0;
	while ((s = tk_peek(T)) && strcmp(s, "Nc") != 0) {
		tk_next(T);
		if (tk_num(T, &v)) { snprintf(err, nerr, "map: value of %s", s); return 1; }
		if (!strcmp(s, "tt_ref")) m->tt_ref = v;
		else if (!strcmp(s, "nN")) m->nN = (int)v;
		else if (!strcmp(s, "nB")) m->nB = (int)v;
		/* other keys (pt_ref, rpm_ref, far) are informative */
	}
	if (m->nN < 2 || m->nB < 2) { snprintf(err, nerr, "map: nN and nB (>= 2) expected"); return 1; }
	if (read_array(T, "Nc", m->nN, &m->Nc, err, nerr)) return 1;
	if (read_array(T, "beta", m->nB, &m->beta, err, nerr)) return 1;
	if (read_array(T, "Wc", m->nN * m->nB, &m->Wc, err, nerr)) return 1;
	/* second table: PR (Pt_out / Pt_in) or, in the efficiency form, ER (Pt_in / Pt_out); third table: Tq (torque
	   form) or eta (efficiency form) */
	s = tk_peek(T);
	m->er = s && !strcmp(s, "ER");
	if (read_array(T, m->er ? "ER" : "PR", m->nN * m->nB, &m->PR, err, nerr)) return 1;
	s = tk_peek(T);
	if (s && !strcmp(s, "eta")) {
		if (read_array(T, "eta", m->nN * m->nB, &m->eta, err, nerr)) return 1;
		for (i = 0; i < m->nN * m->nB; i++) {
			if (!(m->eta[i] > 0.0) || !(m->PR[i] > 0.0)) {
				snprintf(err, nerr, "map: efficiencies and pressure ratios must be positive");
				return 1;
			}
		}
	} else {
		if (m->er) { snprintf(err, nerr, "map: ER is read in the efficiency form only (eta after it)"); return 1; }
		if (read_array(T, "Tq", m->nN * m->nB, &m->Tq, err, nerr)) return 1;
	}
	s = tk_next(T);
	if (!s || strcmp(s, "endmap")) { snprintf(err, nerr, "map: 'endmap' expected"); return 1; }
	for (i = 1; i < m->nN; i++) if (!(m->Nc[i] > m->Nc[i - 1])) { snprintf(err, nerr, "map: Nc not increasing"); return 1; }
	for (i = 1; i < m->nB; i++) if (!(m->beta[i] > m->beta[i - 1])) { snprintf(err, nerr, "map: beta not increasing"); return 1; }
	return 0;
}

/* words that end the key-value list of a 'spool' line, and of a 'component' line (spool lines precede the
   components; inside a component, 'spool' is a key) */
static int is_comp_key(const char* s)
{
	return !strcmp(s, "component") || !strcmp(s, "end") || !strcmp(s, "map") || !strcmp(s, "spool")
		|| !strcmp(s, "spools") || !strcmp(s, "name");
}

static int is_comp_end(const char* s)
{
	return !strcmp(s, "component") || !strcmp(s, "end") || !strcmp(s, "map");
}

/* engine from the text in buf, which is freed here; label names the source in the messages */
static gp_engine* load_buf(char* buf, const char* label, char* err, int nerr)
{
	toks T;
	gp_engine* e;
	const char* s;
	int i, k;
	memset(&T, 0, sizeof(T));
	T.buf = buf;
	if (tokenize(&T, err, nerr)) { free(buf); return NULL; }
	e = (gp_engine*)calloc(1, sizeof(gp_engine));
	if (!e) { snprintf(err, nerr, "out of memory"); goto fail; }
	e->tol = 1.0e-11;
	e->maxit = 60;
	e->nspool = 1;
	strcpy(e->name, "engine");
	s = tk_next(&T);
	if (!s || strcmp(s, "rdgaspath")) { snprintf(err, nerr, "%s: not an rdgaspath engine file", label); goto fail; }
	s = tk_next(&T);   /* format version */
	if (!s || strcmp(s, "1")) { snprintf(err, nerr, "%s: format version 1 expected", label); goto fail; }
	while ((s = tk_next(&T))) {
		if (!strcmp(s, "end")) break;
		if (!strcmp(s, "name")) {
			const char* v = tk_next(&T);
			if (v) { strncpy(e->name, v, sizeof(e->name) - 1); }
		} else if (!strcmp(s, "spools")) {
			double v;
			if (tk_num(&T, &v) || v < 1 || v > GP_MAXSPOOL) { snprintf(err, nerr, "spools: 1..%d", GP_MAXSPOOL); goto fail; }
			e->nspool = (int)v;
		} else if (!strcmp(s, "spool")) {
			double v, P = 0.0, Nref = 0.0;
			int sp;
			if (tk_num(&T, &v) || v < 1 || v > e->nspool) { snprintf(err, nerr, "spool: index 1..nspool"); goto fail; }
			sp = (int)v - 1;
			while ((s = tk_peek(&T)) && !is_comp_key(s)) {
				tk_next(&T);
				if (tk_num(&T, &v)) { snprintf(err, nerr, "spool %d: value of %s", sp + 1, s); goto fail; }
				if (!strcmp(s, "rpm_ref")) e->rpm_ref[sp] = v;
				else if (!strcmp(s, "inertia")) e->inertia[sp] = v;
				else if (!strcmp(s, "offtake_torque")) e->qoff[sp] = v;
				else if (!strcmp(s, "offtake_power")) P = v;
				else if (!strcmp(s, "offtake_rpm")) Nref = v;
				else { snprintf(err, nerr, "spool: unknown key %s", s); goto fail; }
			}
			if (P != 0.0) {
				if (Nref <= 0.0) Nref = e->rpm_ref[sp];
				if (Nref <= 0.0) { snprintf(err, nerr, "spool %d: offtake_power needs offtake_rpm or rpm_ref", sp + 1); goto fail; }
				e->qoff[sp] += P / (Nref * GP_PI / 30.0);
			}
		} else if (!strcmp(s, "component")) {
			gp_comp* c;
			const char* nm = tk_next(&T);
			const char* ty = tk_next(&T);
			double v;
			if (e->ncomp == GP_MAXCOMP) { snprintf(err, nerr, "more than %d components", GP_MAXCOMP); goto fail; }
			if (!nm || !ty) { snprintf(err, nerr, "component: name and type expected"); goto fail; }
			c = &e->c[e->ncomp++];
			strncpy(c->name, nm, GP_NAMELEN - 1);
			c->eram = 1.0; c->cd = 1.0; c->cv = 1.0; c->tref = 298.15; c->eta = 1.0; c->lhv = 42.8e6;
			c->guess = 0.5; c->xmin = -0.2; c->xmax = 2.0; c->spool = 0; c->ret = -1;
			if (!strcmp(ty, "inlet")) c->type = GP_INLET;
			else if (!strcmp(ty, "duct")) c->type = GP_DUCT;
			else if (!strcmp(ty, "compressor")) c->type = GP_COMPRESSOR;
			else if (!strcmp(ty, "turbine")) c->type = GP_TURBINE;
			else if (!strcmp(ty, "burner")) c->type = GP_BURNER;
			else if (!strcmp(ty, "bleed")) c->type = GP_BLEED;
			else if (!strcmp(ty, "nozzle_conv")) c->type = GP_NOZZLE;
			else { snprintf(err, nerr, "component %s: unknown type %s", nm, ty); goto fail; }
			while ((s = tk_peek(&T)) && !is_comp_end(s)) {
				tk_next(&T);
				if (c->type == GP_BLEED && !strcmp(s, "to")) {         /* return target (a component name) */
					const char* tg = tk_next(&T);
					if (!tg) { snprintf(err, nerr, "component %s: name after 'to' expected", nm); goto fail; }
					strncpy(c->retname, tg, GP_NAMELEN - 1);
					continue;
				}
				if (c->type == GP_BLEED && !strcmp(s, "schedule")) {   /* n, then n pairs: corrected speed [rpm], fraction */
					int j;
					if (tk_num(&T, &v) || v < 1 || v > GP_MAXSCH) {
						snprintf(err, nerr, "component %s: schedule needs 1..%d points", nm, GP_MAXSCH); goto fail;
					}
					c->nsch = (int)v;
					for (j = 0; j < c->nsch; j++) {
						if (tk_num(&T, &c->sch_nc[j]) || tk_num(&T, &c->sch_f[j])) {
							snprintf(err, nerr, "component %s: schedule point %d", nm, j + 1); goto fail;
						}
						if (j > 0 && !(c->sch_nc[j] > c->sch_nc[j - 1])) {
							snprintf(err, nerr, "component %s: schedule speeds not increasing", nm); goto fail;
						}
					}
					continue;
				}
				if (tk_num(&T, &v)) { snprintf(err, nerr, "component %s: value of %s", nm, s); goto fail; }
				if (!strcmp(s, "eram")) c->eram = v;
				else if (!strcmp(s, "dp")) c->dp = v;
				else if (!strcmp(s, "phi_ref")) c->phi_ref = v;
				else if (!strcmp(s, "eta")) c->eta = v;
				else if (!strcmp(s, "lhv")) c->lhv = v;
				else if (!strcmp(s, "tref")) c->tref = v;
				else if (!strcmp(s, "area")) c->area = v;
				else if (!strcmp(s, "cd")) c->cd = v;
				else if (!strcmp(s, "cv")) c->cv = v;
				else if (!strcmp(s, "fraction")) c->frac = v;
				else if (!strcmp(s, "flow")) c->wfix = v;
				else if (!strcmp(s, "schedule_spool")) c->sch_spool = (int)v - 1;
				else if (!strcmp(s, "spool")) c->spool = (int)v - 1;
				else if (!strcmp(s, "guess")) c->guess = v;
				else if (!strcmp(s, "beta_min")) c->xmin = v;
				else if (!strcmp(s, "beta_max")) c->xmax = v;
				else { snprintf(err, nerr, "component %s: unknown key %s", nm, s); goto fail; }
			}
			while ((s = tk_peek(&T)) && !strcmp(s, "map")) {
				tk_next(&T);
				if (c->nmaps == 2) { snprintf(err, nerr, "component %s: at most two maps", nm); goto fail; }
				if (read_map(&T, &c->maps[c->nmaps], err, nerr)) {
					map_free(&c->maps[c->nmaps]);
					goto fail;
				}
				c->nmaps++;
			}
		} else {
			snprintf(err, nerr, "unknown keyword '%s'", s);
			goto fail;
		}
	}
	/* checks and the unknowns */
	for (i = 0; i < e->ncomp; i++) {
		gp_comp* c = &e->c[i];
		if (c->type == GP_COMPRESSOR || c->type == GP_TURBINE) {
			if (c->nmaps < 1) { snprintf(err, nerr, "component %s: no map", c->name); goto fail; }
			if (c->spool < 0 || c->spool >= e->nspool) { snprintf(err, nerr, "component %s: spool out of range", c->name); goto fail; }
			if (c->nmaps == 2 && c->maps[1].tt_ref == c->maps[0].tt_ref) {
				snprintf(err, nerr, "component %s: the two maps need different tt_ref", c->name); goto fail;
			}
			if (c->nmaps == 2 && (c->maps[0].eta == NULL) != (c->maps[1].eta == NULL)) {
				snprintf(err, nerr, "component %s: the two maps need the same form", c->name); goto fail;
			}
			if (e->nx == GP_MAXX) { snprintf(err, nerr, "more than %d map components", GP_MAXX); goto fail; }
			e->xcomp[e->nx++] = i;
		}
		if (c->type == GP_BLEED && c->retname[0]) {
			for (k = i + 1; k < e->ncomp; k++) if (!strcmp(e->c[k].name, c->retname)) break;
			if (k >= e->ncomp) {
				snprintf(err, nerr, "bleed %s: 'to %s' is not a downstream component", c->name, c->retname); goto fail;
			}
			c->ret = k;
		}
		if (c->type == GP_BLEED && c->nsch > 0 && (c->sch_spool < 0 || c->sch_spool >= e->nspool)) {
			snprintf(err, nerr, "bleed %s: schedule_spool out of range", c->name); goto fail;
		}
		if (c->type == GP_NOZZLE && !(c->area > 0.0)) { snprintf(err, nerr, "nozzle %s: area > 0 needed", c->name); goto fail; }
		if (c->type == GP_BURNER && !(c->lhv > 0.0)) { snprintf(err, nerr, "burner %s: lhv > 0 needed", c->name); goto fail; }
	}
	if (e->nx < 1) { snprintf(err, nerr, "no map component"); goto fail; }
	for (i = 0; i < e->xcomp[0]; i++) {
		if (e->c[i].type != GP_INLET && e->c[i].type != GP_DUCT) {
			snprintf(err, nerr, "only inlet and ducts may precede the first map component (%s)", e->c[i].name);
			goto fail;
		}
	}
	if (e->c[e->ncomp - 1].type != GP_NOZZLE) { snprintf(err, nerr, "the last component must be a nozzle"); goto fail; }
	for (i = 0, k = 0; i < e->ncomp; i++) if (e->c[i].type == GP_NOZZLE) k++;
	if (k != 1) { snprintf(err, nerr, "exactly one nozzle"); goto fail; }
	free(T.buf);
	free(T.tok);
	return e;
fail:
	free(T.buf);
	free(T.tok);
	gp_free(e);
	return NULL;
}

GP_API gp_engine* gp_load(const char* path, char* err, int nerr)
{
	char dummy[256];
	char* buf;
	if (!err) { err = dummy; nerr = sizeof(dummy); }
	err[0] = 0;
	buf = read_text(path, err, nerr);
	return buf ? load_buf(buf, path, err, nerr) : NULL;
}

GP_API gp_engine* gp_load_text(const char* text, const char* label, char* err, int nerr)
{
	char dummy[256];
	char* buf;
	size_t len = strlen(text);
	if (!err) { err = dummy; nerr = sizeof(dummy); }
	err[0] = 0;
	buf = (char*)malloc(len + 1);
	if (!buf) { snprintf(err, nerr, "out of memory"); return NULL; }
	memcpy(buf, text, len + 1);
	return load_buf(buf, label ? label : "engine text", err, nerr);
}

GP_API void gp_free(gp_engine* e)
{
	int i, k;
	if (!e) return;
	for (i = 0; i < e->ncomp; i++) for (k = 0; k < e->c[i].nmaps; k++) map_free(&e->c[i].maps[k]);
	free(e);
}

GP_API const char* gp_version(void) { return GP_VERSION; }
GP_API int gp_nspool(const gp_engine* e) { return e->nspool; }
GP_API int gp_ncomp(const gp_engine* e) { return e->ncomp; }
GP_API int gp_nx(const gp_engine* e) { return e->nx; }
GP_API const char* gp_comp_name(const gp_engine* e, int i) { return (i >= 0 && i < e->ncomp) ? e->c[i].name : ""; }
GP_API int gp_comp_type(const gp_engine* e, int i) { return (i >= 0 && i < e->ncomp) ? e->c[i].type : 0; }
GP_API int gp_comp_spool(const gp_engine* e, int i)
{
	if (i < 0 || i >= e->ncomp) return -1;
	return (e->c[i].type == GP_COMPRESSOR || e->c[i].type == GP_TURBINE) ? e->c[i].spool : -1;
}
GP_API double gp_spool_rpm_ref(const gp_engine* e, int s) { return (s >= 0 && s < e->nspool) ? e->rpm_ref[s] : 0.0; }
GP_API double gp_spool_inertia(const gp_engine* e, int s) { return (s >= 0 && s < e->nspool) ? e->inertia[s] : 0.0; }
GP_API double gp_spool_offtake(const gp_engine* e, int s) { return (s >= 0 && s < e->nspool) ? e->qoff[s] : 0.0; }
GP_API int gp_result_size(void) { return (int)sizeof(gp_result); }

GP_API void gp_input_init(gp_input* in)
{
	int s;
	memset(in, 0, sizeof(*in));
	for (s = 0; s < GP_MAXSPOOL; s++) { in->N[s] = 0.0; in->Qx[s] = 0.0; }
	in->bleed = -1.0;
}

GP_API void gp_set_tol(gp_engine* e, double tol, int maxit)
{
	if (tol > 0.0) e->tol = tol;
	if (maxit > 0) e->maxit = maxit;
}
