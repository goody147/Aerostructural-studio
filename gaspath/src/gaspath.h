/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * gaspath.h - RotorDyn Studio gas-path library: 1-D gas-turbine engine model with component maps in the torque form
 * or in the efficiency form, steady matching and quasi-steady spool dynamics.
 *
 * Written new for RotorDyn Studio from textbook relations and from the project's own bladerow package (gas property
 * polynomials of meanline.py, inlet / burner / nozzle procedures of engine.py, map conventions of maps.py); no code
 * from NASA T-MATS or from the engine element of DYMORE4. Provenance: README.md of the library.
 *
 * The code is C99 and also compiles as C++.
 *
 * Engine topology: a linear chain of components in flow order (inlet, ducts, compressors, bleeds, burner, turbines,
 * nozzle). Every map component (compressor or turbine) contributes one unknown, its map line parameter beta. The
 * first map component sets the air flow; every further map component and the nozzle contribute a flow-continuity
 * residual. Spool speeds, fuel flow and flight state are inputs. Any number of spools (<= GP_MAXSPOOL) with any
 * assignment of the map components to them: single-shaft turboprop, gas generator + free power turbine, two-spool jet.
 * Bypass streams (mixed or separate) are not covered. Bleeds may return their flow at the inlet of a
 * downstream component (cooling air of a turbine), and their fraction may be a table over a spool's corrected speed.
 */
#ifndef RD_GASPATH_H
#define RD_GASPATH_H

#ifdef __cplusplus
extern "C" {
#endif

#if defined(_WIN32) && defined(GP_BUILD_DLL)
#define GP_API __declspec(dllexport)
#else
#define GP_API
#endif

/* 1.1: bleed return (to) and bleed schedule; 1.2: maps of the efficiency form, gp_load_text */
#define GP_VERSION "rdgaspath 1.2 (2026-12-23)"
#define GP_MAXSPOOL 4
#define GP_MAXCOMP 24
#define GP_MAXX 8
#define GP_NAMELEN 32
#define GP_GAS_CONSTANT 287.05   /* gas constant of air and of the combustion products [J/(kg K)] */

/* component types */
enum { GP_INLET = 1, GP_DUCT, GP_COMPRESSOR, GP_TURBINE, GP_BURNER, GP_BLEED, GP_NOZZLE };

typedef struct gp_engine gp_engine;

/* inputs of one operating point */
typedef struct {
	double N[GP_MAXSPOOL];   /* mechanical spool speeds [rpm]; may be zero or negative (maps continued linearly),
	                            except the spool of a map of the efficiency form (positive speed) */
	double Wf;               /* fuel flow [kg/s] into the burner */
	double alt;              /* pressure altitude [m] of the standard atmosphere */
	double mach;             /* flight Mach number */
	double dT;               /* temperature offset from the standard day [K] */
	double P0, T0;           /* ambient static pressure [Pa] and temperature [K]: used instead of the atmosphere when > 0 */
	double Qx[GP_MAXSPOOL];  /* additional offtake torque on each spool [N m] (accessories, governor load), added to
	                            the constant offtake of the engine file; positive = load on the spool */
	double bleed;            /* override of every bleed fraction when >= 0; < 0: the fractions of the file */
} gp_input;

/* station data of one component exit */
typedef struct {
	double W;      /* total mass flow leaving the component [kg/s] */
	double fuel_air; /* fuel-air ratio (not 'far': a macro of the Windows headers) */
	double Pt, Tt; /* exit total pressure [Pa], temperature [K] */
	double Q;      /* map components: torque on the gas [N m] (positive: the shaft drives the gas) */
	double beta, Nc, Wc, PR;  /* map components: line parameter, corrected speed [rpm], corrected flow [kg/s], Pt ratio */
	int choked;    /* map components: 1 when beta > 1 (vertical / choked part of the map) */
} gp_station;

typedef struct {
	int status;              /* 0 converged; 1 not converged; 2 evaluation failed (e.g. no flow through the nozzle) */
	int iterations;          /* Newton iterations of the last solve (summed over restarts) */
	int restarts;            /* starts used (1 = the first start converged) */
	double resid;            /* largest residual (relative flow mismatch) */
	int nx;
	double x[GP_MAXX];       /* map line parameters (unknowns) in component order */
	double P0, T0, V0;       /* ambient static state and flight speed */
	double Pt2, Tt2;         /* engine inlet total state (after the inlet component) */
	double W;                /* air flow into the engine [kg/s] */
	double Wf, far4;         /* fuel flow, fuel-air ratio after the burner */
	int nspool;
	double Qnet[GP_MAXSPOOL];    /* net torque delivered by each spool [N m] = -(sum of map torques) - offtakes */
	double Qmap[GP_MAXSPOOL];    /* sum of the map torques on each spool (positive: shaft drives gas) */
	double Qoff[GP_MAXSPOOL];    /* offtake torque on each spool (file constant + input Qx) */
	double Pnet[GP_MAXSPOOL];    /* Qnet x omega [W] */
	double Fg, Fn;           /* gross thrust, net thrust [N] */
	double V8, Ps8, W8;      /* nozzle exit velocity, throat static pressure, nozzle flow */
	int ncomp;
	gp_station st[GP_MAXCOMP];
} gp_result;

/* engine file (text, section "File format" of README.md); path: text in UTF-8 */
GP_API gp_engine* gp_load(const char* path, char* err, int nerr);
/* the same from the text of an engine file held in memory; label names the text in the messages (may be NULL) */
GP_API gp_engine* gp_load_text(const char* text, const char* label, char* err, int nerr);
GP_API void gp_free(gp_engine* e);
GP_API const char* gp_version(void);

/* topology queries */
GP_API int gp_nspool(const gp_engine* e);
GP_API int gp_ncomp(const gp_engine* e);
GP_API int gp_nx(const gp_engine* e);
GP_API const char* gp_comp_name(const gp_engine* e, int i);
GP_API int gp_comp_type(const gp_engine* e, int i);
GP_API int gp_comp_spool(const gp_engine* e, int i);   /* 0-based spool of a map component, -1 otherwise */
GP_API double gp_spool_rpm_ref(const gp_engine* e, int s);
GP_API double gp_spool_inertia(const gp_engine* e, int s);
GP_API double gp_spool_offtake(const gp_engine* e, int s);  /* constant offtake torque of the file [N m] */
GP_API void gp_input_init(gp_input* in);               /* zero speeds / fuel, sea level static, no override */
GP_API void gp_set_tol(gp_engine* e, double tol, int maxit);

/* evaluate the gas path at given unknowns x: residuals r[nx]; returns 0 or 2 (failed) */
GP_API int gp_eval(const gp_engine* e, const gp_input* in, const double* x, double* r, gp_result* res);

/* matched point: Newton on the unknowns from x0 (NULL: the file's cold-start guesses), then cold starts */
GP_API int gp_solve(const gp_engine* e, const gp_input* in, const double* x0, gp_result* res);

/* matched point from the start x0 alone, without the cold starts of gp_solve: for a point next to a solved one,
   whose unknowns are x0. A point without a solution then takes one iteration. Where the iteration from x0
   converges, the result is that of gp_solve with the same x0. */
GP_API int gp_solve_from(const gp_engine* e, const gp_input* in, const double* x0, gp_result* res);

/* tangent at a converged result (implicit function theorem, central differences of the residuals):
   dQdN[i*GP_MAXSPOOL + j] = d Qnet_i / d N_j [N m / rpm]; dQdWf[i] = d Qnet_i / d Wf [N m s / kg]
   (either pointer may be NULL); returns 0 or the status of a failed evaluation */
GP_API int gp_tangent(const gp_engine* e, const gp_input* in, const gp_result* res, double* dQdN, double* dQdWf);
/* the same for the net thrust: dFdN[j] = d Fn / d N_j [N / rpm]; *dFdWf = d Fn / d Wf [N s / kg] */
GP_API int gp_tangent_thrust(const gp_engine* e, const gp_input* in, const gp_result* res, double* dFdN, double* dFdWf);

/* standard atmosphere: static pressure [Pa] and temperature [K] at altitude [m] (+ offset dT) */
GP_API void gp_isa(double alt, double dT, double* P, double* T);

/* gas properties (air and kerosene products at fuel-air ratio fa; polynomials of meanline.py, Walsh & Fletcher form) */
GP_API double gp_cp(double T, double fa);
GP_API double gp_h(double T, double fa);
GP_API double gp_phi(double T, double fa);
GP_API double gp_t_from_h(double h, double fa, double guess);
GP_API double gp_t_from_phi(double phi, double fa, double guess);

/* map lookup of a map component (both reference maps, interpolated in the inlet total temperature):
   out[0..2] = Wc [kg/s], PR, Tqc [N m] at corrected speed Nc [rpm], line parameter beta, inlet temperature Tt [K];
   for a map of the efficiency form out[2] is the isentropic efficiency */
GP_API int gp_map_lookup(const gp_engine* e, int comp, double Nc, double beta, double Tt, double* out);

/* axis ranges of the map of a map component (of the part common to both reference maps): Nc[0..1] = lowest and
   highest corrected speed [rpm], beta[0..1] = lowest and highest line parameter; returns 1 for another component */
GP_API int gp_map_axes(const gp_engine* e, int comp, double* Nc, double* beta);

/* transient: spool dynamics J dw/dt = Qnet(N, Wf(t)) - Qload(N) with the gas path quasi-steady, classical
   Runge-Kutta with fixed step dt, nsteps steps. Per spool s: J[s] [kg m^2] (inertia seen at the spool, including
   reflected load inertia), load torque at the spool Qload = c0[s] + c1[s] N + c2[s] N |N| (N in rpm).
   Fuel flow: piecewise-linear table (nwf points tw[], wf[]; constant beyond the ends; nwf = 0: in->Wf).
   Writes every 'every'-th step: t_out, N_out[k*nspool + s], Q_out[k*nspool + s] (Qnet), W_out (air flow),
   Tt4_out (burner exit), status_out (NULL allowed for any output). Returns the number of records written, or
   -1 - k when the gas path failed at step k. */
GP_API int gp_transient_rk4(const gp_engine* e, const gp_input* in, const double* N0, const double* J,
	const double* c0, const double* c1, const double* c2, int nwf, const double* tw, const double* wf,
	double dt, int nsteps, int every, double* t_out, double* N_out, double* Q_out, double* W_out,
	double* Tt4_out, int* status_out);

/* result accessors (for wrappers that do not map the struct) */
GP_API int gp_result_size(void);

#ifdef __cplusplus
}
#endif

#endif /* RD_GASPATH_H */
