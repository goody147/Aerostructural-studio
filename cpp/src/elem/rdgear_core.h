/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * rdgear_core.h - solver-neutral gear-mesh element (RotorDyn Studio).
 * Plain C++ without solver types: the multibody core calls it through mb/model.cpp (elem/gear_mesh.hpp).
 *
 * Spur / helical pair between two rigid gear bodies (node 1 = gear 1, node 2 = gear 2). Gear 2 may be an internal
 * (ring) gear; gear 1 is then the external gear inside it. Parallel axes; large rotations about the gear axes
 * (tracked angles), small tilts (axis vectors).
 *
 * Kinematics (reference axis a0 = axis of gear 1 at initialisation, fixed in the global frame):
 *   r  = s_c (x2 - x1)   (s_c = +1 external, -1 internal: the centre line points from the ring centre outwards)
 *   u  = (I - a0 a0^T) r,   d = |u|,   c = u / d,   t = a0 x c
 *   gamma = tracked angle of c about a0,  phi_i = tracked rotation angle of gear i about a0
 *   transverse deflection along the line of action of flank s (n_s = cos(alpha) t + s sin(alpha) c):
 *     delta_t = rb1 phi1 + sig rb2 phi2 - (rb1 + sig rb2) gamma - sig s sin(alpha) (d - d0)
 *     (sig = +1 external, -1 internal; alpha = operating pressure angle, cos(alpha) d0 = |rb1 + sig rb2|)
 *   axial approach of the two face planes at the pitch point (rho1 = r1 c, rho2 = -/+ r2 c ext./int.):
 *     delta_a = a0.(x1 - x2) - rho1.a1 + rho2.a2      (a_i = current axis of gear i)
 *   normal deflection (helical: base helix angle beta_b, hand h = +-1):
 *     delta_n = cos(beta_b) delta_t + h sin(beta_b) delta_a
 * Mesh angle theta_m = z1 (phi1 - gamma) + theta0 (relative to the centre line: planetary meshes get the
 * mesh frequency relative to the carrier).
 * Force law (normal force F along the tooth normal; generalised forces Q = -F d(delta_n)/dq):
 *   linear (no backlash):  F = k(theta_m) (delta_n - e(theta_m)) + c delta_n_dot
 *   backlash b (dead band), forward flank (s = +1) and back flank (s = -1), each with its own delta_n:
 *     F_drive = k g+(delta_n+ - e) + c g+'(.) delta_n+_dot,   g+(D) = max(D, 0)
 *     F_back  = k g-(delta_n- - e + b) + c g-'(.) delta_n-_dot, g-(D) = min(D, 0)
 *   regularisation: 'piecewise' (exact kinks) or 'smooth': g+(D) = eps ln(1 + exp(D/eps)),
 *     g-(D) = -eps ln(1 + exp(-D/eps)) (softplus; error <= eps ln 2 at the kink, exact far from it).
 *   Contact damping acts only through g' (no damping force while the teeth are separated).
 * Stiffness k(theta): Fourier series km (1 + sum a_n cos n theta + b_n sin n theta); contact-ratio default
 *   (rectangular single/double contact wave of a spur pair with contact ratio eps_a, single-pair stiffness kt,
 *   truncated after N harmonics): k = kt (eps_a + sum 2 sin(n pi (eps_a - 1)) / (n pi) cos n theta);
 *   or a periodic table k(theta) on [0, 2 pi) with linear interpolation.
 * Static transmission error e(theta) = e0 + sum ea_n cos n theta + eb_n sin n theta.
 *
 * Generalised coordinates of the Jacobians: q = [dx1(3), dpsi1(3), dx2(3), dpsi2(3)] (global translations and
 * global incremental rotations, delta a_i = dpsi_i x a_i, delta phi_i = a0 . dpsi_i), velocities
 * qd = [v1, w1, v2, w2]. evaluate() returns Q (forces / moments about the node points, global frame) and
 * JQ = dQ/dq, JV = dQ/dqd (hand-written; checked against central differences in rdgear_fdcheck.cc).
 */
#ifndef RDGEAR_CORE_H
#define RDGEAR_CORE_H

#include <vector>

namespace rdgear {

struct Params {
	double rb1 = 0., rb2 = 0.;         // base radii [m]
	double alpha_in = -1.;             // input pressure angle [rad] (< 0: from geometry); checked against geometry
	double beta_b = 0.;                // base helix angle [rad]
	int hand = 1;                      // +1 / -1: sign of the axial component of the tooth normal
	double z1 = 1.;                    // teeth of gear 1 (mesh angle)
	double z2 = 0.;                    // teeth of gear 2 (informative)
	bool internal = false;             // gear 2 is an internal (ring) gear
	int flank = 1;                     // linear law only: line of action n = cos(a) t + flank sin(a) c; +1 when the
	                                   // transmitted load has delta > 0 (gear 1 drives in the +a0 sense), -1 for
	                                   // delta < 0 (the radial tooth force then separates the gears); ignored with
	                                   // backlash (forward contact on n+, back contact on n-)
	// stiffness
	int ktype = 0;                     // 0 Fourier (km, ka, kb), 1 table
	double km = 0.;
	std::vector<double> ka, kb;        // relative harmonic coefficients
	std::vector<double> tab_th, tab_k; // table on [0, 2 pi)
	double theta0 = 0.;
	double c = 0.;                     // mesh damping [N s/m]
	double e0 = 0.;                    // transmission error [m]
	std::vector<double> ea, eb;
	int btype = 0;                     // 0 none (linear), 1 piecewise, 2 smooth
	double backlash = 0.;              // [m] along the tooth normal
	double eps = 0.;                   // smooth regularisation width [m]

	void set_contact_ratio(double eps_a, double kt, int nharm);   // fills km, ka, kb
};

struct State {
	double x1[3], x2[3], v1[3], v2[3], w1[3], w2[3];
	double R1[9], R2[9];               // orientation matrices (row-major)
};

struct Output {
	double Q[12];                      // f1, m1, f2, m2 (applied, global)
	double JQ[12][12], JV[12][12];
	double theta_m, k, dk, e, de;
	double delta_t, delta_a, delta_n[2], delta_dot[2], Delta[2], F[2], Ftot, Faxial;
	double phi1, phi2, gamma, d;
	int state;                         // +1 drive flank in contact, -1 back flank, 0 separated or no force;
	                                   // linear law: the sign of the deflection
};

class GearMesh {
public:
	Params P;
	// reference (set by init)
	double a0[3], a1loc[3], a2loc[3];
	double d0, alpha, r1, r2, kap2, sig, sc, delta_a0;
	// tracking (previous converged step)
	double phi1p, phi2p, gammap, cp[3], R1p[9], R2p[9];

	GearMesh() {}
	// a1loc, a2loc: gear axes in the node frames. Returns 0, or 1 with a message in msg.
	int init(const State& s, const double a1l[3], const double a2l[3], char* msg, int msglen);
	void evaluate(const State& s, Output& o, bool jac) const;
	void commit(const State& s, const Output& o);   // after convergence: tracked angles, previous orientations
	double stiffness(double th, double* dk) const;
	double te(double th, double* de) const;
};

// helpers (row-major 3x3)
void rotvec(const double R[9], double v[3]);
void rot_from_vec(const double v[3], double R[9]);

} // namespace rdgear

#endif
