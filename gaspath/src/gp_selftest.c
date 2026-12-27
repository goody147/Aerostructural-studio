/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * gp_selftest.c - stand-alone use of the gas-path library from C (no Python): one matched point, its tangent against
 * a secant, and a short transient.
 *   gp_selftest <engine.gpe> [N_rpm Wf_kg_s alt_m mach]
 */
#include <stdio.h>
#include <stdlib.h>
#include "gaspath.h"

int main(int argc, char** argv)
{
	char err[512];
	gp_engine* e;
	gp_input in;
	gp_result r, rp, rm;
	double dQdN[GP_MAXSPOOL * GP_MAXSPOOL], dQdWf[GP_MAXSPOOL], h;
	int i, ns;
	if (argc < 2) {
		fprintf(stderr, "usage: gp_selftest engine.gpe [N Wf alt mach]\n");
		return 2;
	}
	e = gp_load(argv[1], err, sizeof(err));
	if (!e) {
		fprintf(stderr, "load: %s\n", err);
		return 1;
	}
	ns = gp_nspool(e);
	printf("%s; %d components, %d spools, %d unknowns\n", gp_version(), gp_ncomp(e), ns, gp_nx(e));
	gp_input_init(&in);
	in.N[0] = argc > 2 ? atof(argv[2]) : gp_spool_rpm_ref(e, 0);
	in.Wf = argc > 3 ? atof(argv[3]) : 0.0;
	in.alt = argc > 4 ? atof(argv[4]) : 0.0;
	in.mach = argc > 5 ? atof(argv[5]) : 0.0;
	for (i = 1; i < ns; i++) in.N[i] = gp_spool_rpm_ref(e, i);
	if (gp_solve(e, &in, NULL, &r)) {
		printf("solve failed: status %d\n", r.status);
		return 1;
	}
	printf("W %.6f kg/s, Qnet %.6f N m, iterations %d, residual %.2e\n", r.W, r.Qnet[0], r.iterations, r.resid);
	for (i = 0; i < r.ncomp; i++) {
		printf("  %-8s W %.5f Pt %.1f Tt %.2f", gp_comp_name(e, i), r.st[i].W, r.st[i].Pt, r.st[i].Tt);
		if (gp_comp_spool(e, i) >= 0) printf(" beta %.5f Q %.4f PR %.5f", r.st[i].beta, r.st[i].Q, r.st[i].PR);
		printf("\n");
	}
	gp_tangent(e, &in, &r, dQdN, dQdWf);
	h = 1.0;
	in.N[0] += h;
	gp_solve(e, &in, r.x, &rp);
	in.N[0] -= 2.0 * h;
	gp_solve(e, &in, r.x, &rm);
	in.N[0] += h;
	printf("dQ/dN %.9e N m/rpm, secant (+-1 rpm) %.9e; dQ/dWf %.6e\n", dQdN[0], (rp.Qnet[0] - rm.Qnet[0]) / (2.0 * h),
		dQdWf[0]);
	return 0;
}
