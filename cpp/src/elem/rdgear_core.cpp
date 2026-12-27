/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * rdgear_core.cpp - solver-neutral gear-mesh element (RotorDyn Studio). Equations: rdgear_core.h.
 */
#include "rdgear_core.h"

#include <cmath>
#include <cstdio>
#include <cstring>

namespace rdgear {

static const double PI = 3.14159265358979323846;

// --------------------------------------------------------------------------------------------- small helpers
static inline double dot(const double a[3], const double b[3]) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
static inline void cross(const double a[3], const double b[3], double c[3])
{
	c[0] = a[1] * b[2] - a[2] * b[1];
	c[1] = a[2] * b[0] - a[0] * b[2];
	c[2] = a[0] * b[1] - a[1] * b[0];
}
static inline void matvec(const double R[9], const double v[3], double o[3])
{
	for (int i = 0; i < 3; i++) o[i] = R[3 * i] * v[0] + R[3 * i + 1] * v[1] + R[3 * i + 2] * v[2];
}
static void mul_abt(const double A[9], const double B[9], double C[9])   // C = A B^T
{
	for (int i = 0; i < 3; i++)
		for (int j = 0; j < 3; j++) {
			double s = 0.;
			for (int k = 0; k < 3; k++) s += A[3 * i + k] * B[3 * j + k];
			C[3 * i + j] = s;
		}
}
static inline void skew(const double a[3], double S[3][3])
{
	S[0][0] = 0.; S[0][1] = -a[2]; S[0][2] = a[1];
	S[1][0] = a[2]; S[1][1] = 0.; S[1][2] = -a[0];
	S[2][0] = -a[1]; S[2][1] = a[0]; S[2][2] = 0.;
}

void rotvec(const double R[9], double v[3])
{
	double tr = R[0] + R[4] + R[8];
	double cth = 0.5 * (tr - 1.);
	if (cth > 1.) cth = 1.;
	if (cth < -1.) cth = -1.;
	double w[3] = {R[7] - R[5], R[2] - R[6], R[3] - R[1]};    // 2 sin(th) axis
	double s2 = std::sqrt(dot(w, w));                          // 2 sin(th)
	double th = std::atan2(0.5 * s2, cth);
	if (th < 1e-6) {
		for (int i = 0; i < 3; i++) v[i] = 0.5 * w[i] * (1. + th * th / 6.);
		return;
	}
	if (PI - th > 1e-4) {
		double f = th / s2;
		for (int i = 0; i < 3; i++) v[i] = w[i] * f;
		return;
	}
	// near pi: axis from the symmetric part
	double B[3] = {std::sqrt(std::fmax(0., (R[0] + 1.) / 2.)), std::sqrt(std::fmax(0., (R[4] + 1.) / 2.)),
		std::sqrt(std::fmax(0., (R[8] + 1.) / 2.))};
	int k = 0;
	if (B[1] > B[k]) k = 1;
	if (B[2] > B[k]) k = 2;
	double ax[3];
	ax[k] = B[k];
	for (int i = 0; i < 3; i++) if (i != k) ax[i] = (R[3 * i + k] + R[3 * k + i]) / (4. * B[k]);
	double n = std::sqrt(dot(ax, ax));
	for (int i = 0; i < 3; i++) ax[i] /= n;
	if (dot(ax, w) < 0.) for (int i = 0; i < 3; i++) ax[i] = -ax[i];
	for (int i = 0; i < 3; i++) v[i] = th * ax[i];
}

void rot_from_vec(const double v[3], double R[9])
{
	double th = std::sqrt(dot(v, v));
	double S[3][3];
	skew(v, S);
	double a, b;
	if (th < 1e-8) { a = 1. - th * th / 6.; b = 0.5 - th * th / 24.; }
	else { a = std::sin(th) / th; b = (1. - std::cos(th)) / (th * th); }
	for (int i = 0; i < 3; i++)
		for (int j = 0; j < 3; j++) {
			double s2 = 0.;
			for (int k = 0; k < 3; k++) s2 += S[i][k] * S[k][j];
			R[3 * i + j] = (i == j ? 1. : 0.) + a * S[i][j] + b * s2;
		}
}

// --------------------------------------------------------------------------------------------- parameters
void Params::set_contact_ratio(double eps_a, double kt, int nharm)
{
	km = kt * eps_a;
	ka.assign(nharm, 0.);
	kb.assign(nharm, 0.);
	for (int n = 1; n <= nharm; n++) ka[n - 1] = 2. * std::sin(n * PI * (eps_a - 1.)) / (n * PI) / eps_a;
	ktype = 0;
}

double GearMesh::stiffness(double th, double* dk) const
{
	if (P.ktype == 1) {
		double tw = std::fmod(th, 2. * PI);
		if (tw < 0.) tw += 2. * PI;
		const std::vector<double>& T = P.tab_th;
		const std::vector<double>& K = P.tab_k;
		size_t n = T.size();
		// periodic linear interpolation; T increasing within [0, 2 pi)
		for (size_t i = 0; i < n; i++) {
			double ta = T[i], tb = (i + 1 < n) ? T[i + 1] : T[0] + 2. * PI;
			double ka = K[i], kb = (i + 1 < n) ? K[i + 1] : K[0];
			double tt = tw;
			if (i + 1 == n && tt < ta) tt += 2. * PI;
			if (i == 0 && tt < ta) { tt += 2. * PI; ta = T[n - 1]; tb = T[0] + 2. * PI; ka = K[n - 1]; kb = K[0]; }
			if (tt >= ta && tt <= tb) {
				double s = (kb - ka) / (tb - ta);
				*dk = s;
				return ka + s * (tt - ta);
			}
		}
		*dk = 0.;
		return K[0];
	}
	double k = 1., d = 0.;
	for (size_t n = 1; n <= P.ka.size(); n++) {
		double cn = std::cos(n * th), sn = std::sin(n * th);
		double b = (n - 1 < P.kb.size()) ? P.kb[n - 1] : 0.;
		k += P.ka[n - 1] * cn + b * sn;
		d += n * (-P.ka[n - 1] * sn + b * cn);
	}
	*dk = P.km * d;
	return P.km * k;
}

double GearMesh::te(double th, double* de) const
{
	double e = P.e0, d = 0.;
	size_t N = P.ea.size() > P.eb.size() ? P.ea.size() : P.eb.size();
	for (size_t n = 1; n <= N; n++) {
		double a = (n - 1 < P.ea.size()) ? P.ea[n - 1] : 0.;
		double b = (n - 1 < P.eb.size()) ? P.eb[n - 1] : 0.;
		double cn = std::cos(n * th), sn = std::sin(n * th);
		e += a * cn + b * sn;
		d += n * (-a * sn + b * cn);
	}
	*de = d;
	return e;
}

// --------------------------------------------------------------------------------------------- init
int GearMesh::init(const State& s, const double a1l[3], const double a2l[3], char* msg, int msglen)
{
	double n1 = std::sqrt(dot(a1l, a1l)), n2 = std::sqrt(dot(a2l, a2l));
	for (int i = 0; i < 3; i++) { a1loc[i] = a1l[i] / n1; a2loc[i] = a2l[i] / n2; }
	matvec(s.R1, a1loc, a0);
	double a2[3];
	matvec(s.R2, a2loc, a2);
	if (std::fabs(dot(a0, a2)) < 1. - 1e-8) {
		std::snprintf(msg, msglen, "gear axes are not parallel (a1.a2 = %.9f)", dot(a0, a2));
		return 1;
	}
	sig = P.internal ? -1. : 1.;
	sc = sig;
	double r[3], u[3];
	for (int i = 0; i < 3; i++) r[i] = sc * (s.x2[i] - s.x1[i]);
	double ra = dot(r, a0);
	for (int i = 0; i < 3; i++) u[i] = r[i] - ra * a0[i];
	d0 = std::sqrt(dot(u, u));
	if (d0 < 1e-12) {
		std::snprintf(msg, msglen, "the two nodes lie on one line along the axis; the centers of the wheels need the "
			"distance (r1 %s r2) / cos(pressure angle) across the axis", P.internal ? "-" : "+");
		return 1;
	}
	double rbs = std::fabs(P.rb1 + sig * P.rb2);
	if (rbs >= d0) {
		std::snprintf(msg, msglen, "the centers of the wheels are %g m apart across the axis, but the base radii %g m "
			"and %g m need more: the distance is (r1 %s r2) / cos(pressure angle), %g m for 20 deg", d0, P.rb1, P.rb2,
			P.internal ? "-" : "+", rbs / std::cos(std::acos(-1.) / 9.));
		return 1;
	}
	alpha = std::acos(rbs / d0);
	r1 = P.rb1 / std::cos(alpha);
	r2 = P.rb2 / std::cos(alpha);
	kap2 = P.internal ? r2 : -r2;
	for (int i = 0; i < 3; i++) cp[i] = u[i] / d0;
	delta_a0 = 0.;
	for (int i = 0; i < 3; i++) delta_a0 += a0[i] * (s.x1[i] - s.x2[i]);
	delta_a0 += -r1 * dot(cp, a0) + kap2 * dot(cp, a2);
	phi1p = phi2p = gammap = 0.;
	std::memcpy(R1p, s.R1, sizeof(R1p));
	std::memcpy(R2p, s.R2, sizeof(R2p));
	if (msg && msglen > 0) msg[0] = '\0';
	if (P.alpha_in >= 0. && std::fabs(P.alpha_in - alpha) > 1e-6) {
		const double deg = 180. / std::acos(-1.);
		std::snprintf(msg, msglen, "the pressure angle of the deck, %.4f deg, differs from that of the node positions, "
			"%.4f deg, which is used; for the angle of the deck the axes need the distance %.6g m",
			P.alpha_in * deg, alpha * deg, rbs / std::cos(P.alpha_in));
		return 2;
	}
	return 0;
}

// --------------------------------------------------------------------------------------------- evaluate
namespace {
struct Kin {
	double a1[3], a2[3], phi1, phi2, gamma, d, c[3], t[3], Pi[3][3];
};

// law: 0 linear, drive / back flank piecewise (1) or smooth (2)
void law(int btype, bool back, double D, double eps, double& g, double& g1, double& g2)
{
	if (btype == 0) { g = D; g1 = 1.; g2 = 0.; return; }
	if (btype == 1) {
		if (!back) { g = D > 0. ? D : 0.; g1 = D > 0. ? 1. : 0.; }
		else { g = D < 0. ? D : 0.; g1 = D < 0. ? 1. : 0.; }
		g2 = 0.;
		return;
	}
	double x = (back ? -D : D) / eps;
	double sp = x > 35. ? x : (x < -35. ? std::exp(x) : std::log1p(std::exp(x)));
	double sg = 1. / (1. + std::exp(-x));
	if (!back) { g = eps * sp; g1 = sg; g2 = sg * (1. - sg) / eps; }
	else { g = -eps * sp; g1 = sg; g2 = -sg * (1. - sg) / eps; }
}
} // namespace

void GearMesh::evaluate(const State& s, Output& o, bool jac) const
{
	Kin K;
	matvec(s.R1, a1loc, K.a1);
	matvec(s.R2, a2loc, K.a2);
	double dR[9], v[3];
	mul_abt(s.R1, R1p, dR);
	rotvec(dR, v);
	K.phi1 = phi1p + dot(a0, v);
	mul_abt(s.R2, R2p, dR);
	rotvec(dR, v);
	K.phi2 = phi2p + dot(a0, v);
	double r[3], u[3];
	for (int i = 0; i < 3; i++) r[i] = sc * (s.x2[i] - s.x1[i]);
	double ra = dot(r, a0);
	for (int i = 0; i < 3; i++) u[i] = r[i] - ra * a0[i];
	K.d = std::sqrt(dot(u, u));
	for (int i = 0; i < 3; i++) K.c[i] = u[i] / K.d;
	cross(a0, K.c, K.t);
	double cc[3];
	cross(cp, K.c, cc);
	K.gamma = gammap + std::atan2(dot(a0, cc), dot(cp, K.c));
	for (int i = 0; i < 3; i++)
		for (int j = 0; j < 3; j++) K.Pi[i][j] = K.t[i] * K.t[j];      // I - a0 a0^T - c c^T

	const double sa = std::sin(alpha), cb = std::cos(P.beta_b), sb = std::sin(P.beta_b), h = P.hand;
	const double rbs = P.rb1 + sig * P.rb2;
	const double d = K.d;
	const double s1 = -sc, s2 = sc;       // du/dx1 = s1 P, du/dx2 = s2 P

	// ---------------------------------------------------------------- scalar kinematics
	double ca1 = dot(K.c, K.a1), ca2 = dot(K.c, K.a2);
	double dx[3];
	for (int i = 0; i < 3; i++) dx[i] = s.x1[i] - s.x2[i];
	o.delta_a = dot(a0, dx) - r1 * ca1 + kap2 * ca2 - delta_a0;
	o.phi1 = K.phi1; o.phi2 = K.phi2; o.gamma = K.gamma; o.d = d;
	o.theta_m = P.z1 * (K.phi1 - K.gamma) + P.theta0;
	o.k = stiffness(o.theta_m, &o.dk);
	o.e = te(o.theta_m, &o.de);

	// ---------------------------------------------------------------- gradients (12)
	double Gphi1[12] = {0}, Gphi2[12] = {0}, Gd[12] = {0}, Gg[12] = {0}, Ga[12] = {0};
	for (int i = 0; i < 3; i++) {
		Gphi1[3 + i] = a0[i];
		Gphi2[9 + i] = a0[i];
		Gd[i] = s1 * K.c[i]; Gd[6 + i] = s2 * K.c[i];
		Gg[i] = s1 * K.t[i] / d; Gg[6 + i] = s2 * K.t[i] / d;
	}
	// c.a_i: u part w_i / d = Pi a_i / d ; psi_i part a_i x c
	double w1[3], w2[3], axc1[3], axc2[3];
	for (int i = 0; i < 3; i++) {
		w1[i] = 0.; w2[i] = 0.;
		for (int j = 0; j < 3; j++) { w1[i] += K.Pi[i][j] * K.a1[j]; w2[i] += K.Pi[i][j] * K.a2[j]; }
	}
	cross(K.a1, K.c, axc1);
	cross(K.a2, K.c, axc2);
	for (int i = 0; i < 3; i++) {
		Ga[i] = a0[i] + (-r1 * w1[i] + kap2 * w2[i]) / d * s1;
		Ga[6 + i] = -a0[i] + (-r1 * w1[i] + kap2 * w2[i]) / d * s2;
		Ga[3 + i] = -r1 * axc1[i];
		Ga[9 + i] = kap2 * axc2[i];
	}
	double Gth[12];
	for (int k = 0; k < 12; k++) Gth[k] = P.z1 * (Gphi1[k] - Gg[k]);

	// ---------------------------------------------------------------- second derivatives (12x12), only if jac
	double Dd[12][12], Dg[12][12], Da[12][12];
	if (jac) {
		std::memset(Dd, 0, sizeof(Dd));
		std::memset(Dg, 0, sizeof(Dg));
		std::memset(Da, 0, sizeof(Da));
		double Hd[3][3], Hg[3][3], Hca[3][3], Duq1[3][3], Dqu1[3][3], Dqq1[3][3], Duq2[3][3], Dqu2[3][3],
			Dqq2[3][3], Hca2[3][3];
		double S1[3][3], S2[3][3];
		skew(K.a1, S1);
		skew(K.a2, S2);
		for (int i = 0; i < 3; i++)
			for (int j = 0; j < 3; j++) {
				Hd[i][j] = K.Pi[i][j] / d;
				Hg[i][j] = -(K.c[i] * K.t[j] + K.t[i] * K.c[j]) / (d * d);
				Hca[i][j] = -(w1[i] * K.c[j] + K.c[i] * w1[j] + ca1 * K.Pi[i][j]) / (d * d);
				Hca2[i][j] = -(w2[i] * K.c[j] + K.c[i] * w2[j] + ca2 * K.Pi[i][j]) / (d * d);
				double pa1 = 0., ap1 = 0., pa2 = 0., ap2 = 0.;
				for (int k = 0; k < 3; k++) {
					pa1 += K.Pi[i][k] * S1[k][j];
					ap1 += S1[i][k] * K.Pi[k][j];
					pa2 += K.Pi[i][k] * S2[k][j];
					ap2 += S2[i][k] * K.Pi[k][j];
				}
				Duq1[i][j] = -pa1 / d;   // d(G_u)/d(psi)
				Dqu1[i][j] = ap1 / d;    // d(G_psi)/d(u)
				Duq2[i][j] = -pa2 / d;
				Dqu2[i][j] = ap2 / d;
				Dqq1[i][j] = K.a1[i] * K.c[j] - (i == j ? ca1 : 0.);
				Dqq2[i][j] = K.a2[i] * K.c[j] - (i == j ? ca2 : 0.);
			}
		const double sx[2] = {s1, s2};
		const int ox[2] = {0, 6};
		for (int A = 0; A < 2; A++)
			for (int B = 0; B < 2; B++) {
				double f = sx[A] * sx[B];
				for (int i = 0; i < 3; i++)
					for (int j = 0; j < 3; j++) {
						Dd[ox[A] + i][ox[B] + j] = f * Hd[i][j];
						Dg[ox[A] + i][ox[B] + j] = f * Hg[i][j];
						Da[ox[A] + i][ox[B] + j] = f * (-r1 * Hca[i][j] + kap2 * Hca2[i][j]);
					}
			}
		for (int A = 0; A < 2; A++)
			for (int i = 0; i < 3; i++)
				for (int j = 0; j < 3; j++) {
					// gear 1 rotation (psi1 at 3..5), gear 2 rotation (psi2 at 9..11)
					Da[ox[A] + i][3 + j] += sx[A] * (-r1) * Duq1[i][j];
					Da[3 + i][ox[A] + j] += sx[A] * (-r1) * Dqu1[i][j];
					Da[ox[A] + i][9 + j] += sx[A] * kap2 * Duq2[i][j];
					Da[9 + i][ox[A] + j] += sx[A] * kap2 * Dqu2[i][j];
				}
		for (int i = 0; i < 3; i++)
			for (int j = 0; j < 3; j++) {
				Da[3 + i][3 + j] += -r1 * Dqq1[i][j];
				Da[9 + i][9 + j] += kap2 * Dqq2[i][j];
			}
	}

	// ---------------------------------------------------------------- flanks
	double qd[12];
	for (int i = 0; i < 3; i++) {
		qd[i] = s.v1[i]; qd[3 + i] = s.w1[i]; qd[6 + i] = s.v2[i]; qd[9 + i] = s.w2[i];
	}
	std::memset(o.Q, 0, sizeof(o.Q));
	if (jac) {
		std::memset(o.JQ, 0, sizeof(o.JQ));
		std::memset(o.JV, 0, sizeof(o.JV));
	}
	const int nfl = (P.btype == 0) ? 1 : 2;
	double phis = P.rb1 * K.phi1 + sig * P.rb2 * K.phi2 - rbs * K.gamma;
	o.state = 0;
	o.F[0] = o.F[1] = 0.;
	o.delta_n[1] = o.delta_dot[1] = o.Delta[1] = 0.;
	for (int f = 0; f < nfl; f++) {
		const bool back = (f == 1);
		// linear law: one line of action, chosen by 'flank' (+1: load with delta > 0, i.e. gear 1 drives in the +a0
		// sense; -1: delta < 0). Backlash: the forward contact (delta > 0) is always on n+ = cos(a) t + sin(a) c and
		// the back contact on n-, so that the radial tooth force separates the gears on both flanks.
		const double sfl = (P.btype == 0) ? P.flank : (back ? -1. : 1.);
		double dt_ = phis - sig * sfl * sa * (d - d0);
		double dn = cb * dt_ + h * sb * o.delta_a;
		if (f == 0) o.delta_t = dt_;
		double Gn[12];
		for (int k = 0; k < 12; k++)
			Gn[k] = cb * (P.rb1 * Gphi1[k] + sig * P.rb2 * Gphi2[k] - rbs * Gg[k] - sig * sfl * sa * Gd[k])
				+ h * sb * Ga[k];
		double ddot = 0.;
		for (int k = 0; k < 12; k++) ddot += Gn[k] * qd[k];
		double D = dn - o.e + (back ? P.backlash : 0.);
		double g, g1, g2;
		law(P.btype, back, D, P.eps, g, g1, g2);
		double F = o.k * g + P.c * g1 * ddot;
		o.delta_n[f] = dn; o.delta_dot[f] = ddot; o.Delta[f] = D; o.F[f] = F;
		if (P.btype == 0) o.state = D > 0. ? 1 : D < 0. ? -1 : 0;
		else {
			if (!back && D > 0.) o.state = 1;
			if (back && D < 0.) o.state = -1;
		}
		for (int k = 0; k < 12; k++) o.Q[k] -= F * Gn[k];
		if (!jac) continue;
		double Dn[12][12], Dqd[12];
		for (int i = 0; i < 12; i++)
			for (int j = 0; j < 12; j++)
				Dn[i][j] = cb * (-rbs * Dg[i][j] - sig * sfl * sa * Dd[i][j]) + h * sb * Da[i][j];
		for (int k = 0; k < 12; k++) {
			Dqd[k] = 0.;
			for (int j = 0; j < 12; j++) Dqd[k] += Dn[j][k] * qd[j];
		}
		double dFdq[12], dFdv[12];
		for (int k = 0; k < 12; k++) {
			double gD = Gn[k] - o.de * Gth[k];
			dFdq[k] = o.dk * g * Gth[k] + o.k * g1 * gD + P.c * g2 * gD * ddot + P.c * g1 * Dqd[k];
			dFdv[k] = P.c * g1 * Gn[k];
		}
		for (int i = 0; i < 12; i++)
			for (int k = 0; k < 12; k++) {
				o.JQ[i][k] -= Gn[i] * dFdq[k] + F * Dn[i][k];
				o.JV[i][k] -= Gn[i] * dFdv[k];
			}
	}
	o.Ftot = o.F[0] + o.F[1];
	o.Faxial = o.Q[6] * a0[0] + o.Q[7] * a0[1] + o.Q[8] * a0[2];
}

void GearMesh::commit(const State& s, const Output& o)
{
	phi1p = o.phi1;
	phi2p = o.phi2;
	gammap = o.gamma;
	double r[3], u[3];
	for (int i = 0; i < 3; i++) r[i] = sc * (s.x2[i] - s.x1[i]);
	double ra = dot(r, a0);
	for (int i = 0; i < 3; i++) u[i] = r[i] - ra * a0[i];
	double dd = std::sqrt(dot(u, u));
	for (int i = 0; i < 3; i++) cp[i] = u[i] / dd;
	std::memcpy(R1p, s.R1, sizeof(R1p));
	std::memcpy(R2p, s.R2, sizeof(R2p));
}

} // namespace rdgear
