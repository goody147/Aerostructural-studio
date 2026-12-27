/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * correlations.hpp - natural-convection correlations for a rotor at rest and their distributions around the
 * circumference, and grey-body radiation factors.
 *
 * Sources:
 *   horizontal cylinder, mean Nusselt number: Churchill and Chu (1975), Eqs. (6) and (10); Morgan (1975) power laws
 *   horizontal concentric annulus: Kuehn and Goldstein (1976, Int. J. Heat Mass Transfer 19), Eqs. (12), (22), (23),
 *     (24), (26), (27). The overall convection number is the series of the two conduction layers that belong to the
 *     thin-layer Nusselt numbers of the two walls.
 *   local values around an isolated cylinder: Kuehn and Goldstein (1980, Int. J. Heat Mass Transfer 23), Table 1
 *   local values on the walls of an annulus with Do / Di = 2.6: Kuehn and Goldstein (1976, J. Fluid Mech. 74), Table 2
 *   distribution that is constant over the top and the lowest 45 degrees and linear between, and the share of the
 *     exchange that goes to the air drawn through an annulus open at one end: Fahy (2020), Fahy and Ireland (2023)
 *   rotor that turns: face of a disk, Owen and Rogers (1989); cylinder, Anderson and Saunders (1953), Kays and
 *     Bjorklund (1958); rim of a disk as a flat plate, Bergman et al. (2011)
 *
 * Angles: theta is measured from the top of the rotor, so that cos(theta) = 1 at the top. A hot rotor has the larger
 * film coefficient at its lowest point, and the first harmonic h1 of h(theta) = h0 + h1 cos(theta) + ... is negative.
 */
#pragma once

#include <functional>
#include <vector>

#include <Eigen/Dense>

#include "thermal/material.hpp"

namespace rd {
namespace thermal {
namespace cor {

typedef Eigen::VectorXd Vec;

// cosine series a0 + sum a_n cos(n theta) of an even function of theta, n = 0..nharm (midpoint rule on 0..pi)
Vec cos_harmonics(const std::function<double(double)>& fn, int nharm = 4, int nquad = 720);
double eval_harmonics(const Vec& a, double theta);
// |theta| reduced to 0..pi
double angle_from_top(double theta);

// ------------------------------------------------------------------------------------------------- cylinder
// mean Nusselt number on the diameter of an isothermal horizontal cylinder (laminar and turbulent)
double churchill_chu(double Ra, double Pr);
// laminar form (Ra below 1e9)
double churchill_chu_laminar(double Ra, double Pr);
double morgan(double Ra);

enum Correlation { CHURCHILL_CHU = 0, KUEHN_GOLDSTEIN, MORGAN };
struct CylinderInfo {
    double Ra = 0.0, Nu = 0.0, Pr = 0.0, k = 0.0;
};
// mean film coefficient [W/m^2 K] of a horizontal cylinder in still air; temperatures in kelvin
double cylinder_h(double T_wall, double T_inf, double D, const Air& air, Correlation c,
                  CylinderInfo* info = nullptr, double g = G0);

// h(theta) / mean of an isothermal hot cylinder from the thin laminar layer form (zero where the plume leaves)
double local_laminar_layer(double theta);
// 1 over the top 45 degrees, ratio over the lowest 45 degrees, linear between, divided by the mean
double local_piecewise(double theta, double ratio);
// 1 at the top rising as sin(theta / 2) to ratio at the lowest point, divided by the mean
double local_half_sine(double theta, double ratio);

// cosine series (n = 0..nharm) through samples at equal angles from 0 to 180 degrees from the top
Vec samples_to_harmonics(const std::vector<double>& values_from_top, int nharm = 6);
// h_n / h_0 of an isolated isothermal cylinder, interpolated in log Ra_D (constant outside 1 to 1e7)
Vec kg1980_harmonics(double Ra_D, int nharm = 1);
// h_n / h_0 on the inner (or outer) wall of an annulus with Do / Di = 2.6; Ra_L on the gap width, laminar
Vec kg1976_inner_harmonics(double Ra_L, int nharm = 1, bool outer = false);

enum Distribution { UNIFORM = 0, PIECEWISE, HALF_SINE, LAMINAR_LAYER, KG1980 };
// harmonics [h0, h1, ...] of h(theta) for a mean coefficient and a distribution (not KG1980, which depends on Ra)
Vec film_harmonics(double h_mean, Distribution d, double ratio, int nharm);

// share of the inner-wall exchange that goes to the air drawn in through an annulus open at one end
enum DraftWeight { DRAFT_FAHY2023 = 0, DRAFT_COS, DRAFT_FAHY2020 };
double draft_weight(DraftWeight w, double theta);

// ------------------------------------------------------------------------------------------------- recommended values
// value of an uncertain input of a film with the two ends of its range: low gives the weaker and high the stronger
// top-to-bottom difference of the film
struct Recommended {
    double value = 0.0, low = 0.0, high = 0.0;
};
// h1 / h0 of the film on a rotor without a casing in still air: laminar numerical solutions for Ra_D from 1 to 1e7
// (Kuehn and Goldstein 1980), widened to the flatter published curves. No local data exist above Ra_D = 1e9.
Recommended recommended_first_harmonic_cylinder();
// h1 / h0 of the film on the inner wall of a sealed annulus with the diameter ratio Do / Di.
//   stagnant false: flow in cells in the top sector. Do / Di up to 1.4: measured -0.16 to -0.25 at Ra_Di near 6e7
//     (Fahy and Ireland 2021, 2023), with the strong end from a three-dimensional flow solution of that rig during
//     its cooling; Do / Di from 2.6: laminar numerical values and the experiment of Kuehn and Goldstein (1976, 1978);
//     linear in Do / Di between the two.
//   stagnant true: upper estimate, the distribution under a layer of hot gas at rest below the top of the casing. It
//     is not a predicted flow form; it covers the one sealed rig test whose top-to-bottom difference exceeds the
//     flow solution.
Recommended recommended_first_harmonic_annulus(double Do_Di, bool stagnant);
// first harmonic o1 of the distribution 1 + o1 cos(theta) with which the convective heat of the rotor is deposited
// on the casing of an annulus: 1.0 from the one measured distribution (Fahy 2020, 0.98 at Do / Di = 1.25); weak end
// 0.85, strong end 1.05 up to Do / Di = 1.4 rising linearly to 1.3 at 2.6 (laminar data, Kuehn and Goldstein 1976)
Recommended recommended_deposit_harmonic(double Do_Di);

// ------------------------------------------------------------------------------------------------- annulus
// Nusselt number of the inner wall (conduction-layer form); nu_layer receives the thin-layer number
double kg_nu_inner(double Ra_Di, double Pr, double* nu_layer = nullptr);
double kg_nu_outer(double Ra_Do, double Pr, bool outer_pr_factor = true, double* nu_layer = nullptr);

struct KG {
    double Nu_i = 0.0, Nu_o = 0.0, phi = 0.0, Nu_conv = 0.0, Nu_cond = 0.0, Nu = 0.0, keq = 0.0;
};
// Correlating equations of Kuehn and Goldstein for a horizontal concentric annulus. Ra_Di_total = g beta (Ti - To)
// Di^3 / (nu alpha). Nu is the overall Nusselt number on Di and (Ti - To): heat per length pi k Nu (Ti - To);
// keq = Nu / Nu_cond; phi = (Ti - Tb) / (Ti - To) with the bulk temperature Tb. a4_literal inserts the
// conduction-layer numbers once more, as the equation is printed in Fahy (2020).
KG kuehn_goldstein(double Ra_Di_total, double Pr, double Do_Di, bool outer_pr_factor = true, double tol = 1e-12,
                   bool a4_literal = false);

struct AnnulusFilms {
    double h_i = 0.0, h_o = 0.0, T_b = 0.0, keq = 1.0, Ra_Di = 0.0, q_lin = 0.0, Nu = 0.0, Pr = 0.0;
};
// film coefficients of the two walls of an air-filled annulus towards the bulk gas (temperatures in kelvin): h_i on
// the inner wall (area pi Di), h_o on the outer wall (area pi Do). The two films in series give the heat per length
// q_lin of the overall Nusselt number, which includes the conduction limit.
AnnulusFilms annulus_films(double T_i, double T_o, double Di, double Do, const Air& air, double g = G0,
                           bool outer_pr_factor = true);

// ------------------------------------------------------------------------------------------------- radiation
// grey-body factor F of long concentric cylinders: q_i = F sigma (Ti^4 - To^4) per inner area
double concentric_exchange(double eps_i, double eps_o, double Di, double Do);
// factor F_n of the flux F_n 4 sigma T0^3 T_n that levels the cos(n theta) harmonic of the wall temperature inside a
// long cylindrical cavity with a diffuse grey wall (F_0 = 0, F_1 = 4 eps / (4 - eps))
double cavity_mode_factor(double eps, int n);
// total exchange areas S [m^2] of a grey diffuse enclosure: the net heat that leaves surface k is
// sum_j S(k, j) sigma (T_k^4 - T_j^4). A: areas, eps: emissivities, F: view factors.
Eigen::MatrixXd exchange_areas(const Vec& A, const Vec& eps, const Eigen::MatrixXd& F);

struct EndExchange {
    double io = 0.0, ie = 0.0, oe = 0.0;  // exchange areas divided by the inner-cylinder area pi Di length
    Eigen::Matrix3d F = Eigen::Matrix3d::Zero();
    Eigen::Vector3d A = Eigen::Vector3d::Zero();
};
// Grey exchange of a finite annulus closed by two plane end faces (surfaces: inner cylinder, outer cylinder, both end
// faces). F_io is the view factor from the inner cylinder to the outer one and F_oo that of the outer cylinder to
// itself; the other factors are obtained from reciprocity and summation.
EndExchange annulus_end_exchange(double eps_i, double eps_o, double eps_e, double Di, double Do, double length,
                                 double F_io, double F_oo);
// view factor from the inside of the outer cylinder to a coaxial inner cylinder of the same length (closed form of
// the catalog of Howell); F_io = (Do / Di) x this value
double howell_cylinder_to_coaxial(double Di, double Do, double length);
// View factor from the inside of the outer cylinder of a concentric annulus of finite length to itself (the inner
// cylinder of the same length hides part of it); closed form of the same catalog.
double howell_outer_to_itself(double Di, double Do, double length);

// ------------------------------------------------------------------------------------------------- rotor that turns
// Mean film coefficients [W/m^2 K] on the surfaces of a rotor that turns at the speed omega [rad/s] in air of the
// temperature T [K] and the pressure p [Pa]. They give the temperature field of the running machine, from which the
// cooling after a shutdown starts.
// Face of a disk of the radius r, turbulent free disk: Nu = 0.0151 Re^0.8 with Re = omega r^2 / nu and the radius as
// the length. The factor is below 1 for a face enclosed by a stator wall.
double free_disk_h(double omega, double r, double T, double p, double factor = 1.0);
// Cylinder of the diameter D in air at rest: Nu = 0.133 Re^(2/3) Pr^(1/3) with Re = omega D^2 / nu and the diameter
// as the length.
double rotating_cylinder_h(double omega, double D, double T, double p);
// Rim of a disk of the radius r under a blade row: turbulent flat plate of the length chord in a stream of the wheel
// speed of the rim, mean over the length: Nu = 0.037 Re^0.8 Pr^(1/3) with Re = omega r chord / nu.
double rim_h(double omega, double r, double chord, double T, double p);

}  // namespace cor
}  // namespace thermal
}  // namespace rd
