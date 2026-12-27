/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * level1.hpp - thermal model of level 1: stations along the rotor with two unknowns per station.
 *
 * A station (axial cell of the length L, metal area A, outer radius R, bore radius Ri) has the temperature
 *
 *   T(x, r, theta) = T0(x) + T1(x) phi(r) cos(theta),   phi(r) = (r + Ri^2 / r) / (R + Ri^2 / R),
 *
 * with theta from the top. phi is the exact radial shape of a steady first harmonic in a ring with an insulated bore;
 * for a solid section it is r / R, a temperature linear over the height. T1 is the amplitude at the outer surface, so
 * that the top-to-bottom difference there is 2 T1. The projection of the heat equation on 1 and on phi cos(theta)
 * gives per unit length, for the film h0 + h1 cos(theta) on the outer surface,
 *
 *   rho c A     dT0/dt = d/dx(k A dT0/dx)                 - 2 pi R [h0 (T0 - Ts0) + h1 (T1 - Ts1) / 2]
 *   rho c pi c2 dT1/dt = d/dx(k pi c2 dT1/dx) - k pi cg T1 - pi R [h0 (T1 - Ts1) + h1 (T0 - Ts0)]
 *
 *   c2 = int phi^2 r dr,  cg = int (phi'^2 + phi^2 / r^2) r dr = (R^2 - Ri^4 / R^2) / (R + Ri^2 / R)^2,
 *   cm = int phi r^2 dr,  thermal curvature kappa_z = -alpha T1 pi cm / I   (solid section: -alpha T1 / R).
 *
 * The term with cg is the conduction across the section. Assumptions: the mean temperature is uniform over the radius
 * (small Biot number h R / k) and the first harmonic has the radial shape phi at all times. For a solid section the
 * model relaxes a top-to-bottom difference at the rate 4 a / R^2 (a = k / rho c) against the exact 3.390 a / R^2, 18 %
 * too fast in a transient; the steady first harmonic under a film is exact. Between stations of different radius the
 * slope T1 / R is the continuous quantity. A film on a bore uses phi(Ri). A film on a step face uses the surface
 * integrals of the annulus with r / R as shape and acts in series with the conduction over half the cell.
 */
#pragma once

#include <functional>
#include <vector>

#include "thermal/network.hpp"

namespace rd {
namespace thermal {

struct Station {
    double x0 = 0.0, x1 = 0.0, A = 0.0, I = 0.0, R = 0.0, Ri = 0.0;
    int material = 0;
    double L() const { return x1 - x0; }
    double xc() const { return 0.5 * (x0 + x1); }
    // c2, cg, cm and phi(Ri) of the first-harmonic shape
    void shape(double& c2, double& cg, double& cm, double& phi_bore) const;
};

class Level1 : public HarmonicModel {
public:
    Level1(const std::vector<Station>& stations, const std::vector<Material>& materials, int nharm = 1,
           double theta = 1.0, double T_offset = T_ZERO);

    // stations of a stepped hollow shaft: limits xs, outer radius ro and bore radius ri of each interval, cells of a
    // length of at most h
    static std::vector<Station> from_radii(const std::vector<double>& xs, const std::vector<double>& ro,
                                           const std::vector<double>& ri, double h = 0.01, int material = 0);

    std::vector<Station> st;
    std::vector<Material> mats;
    Vec x, L, A, I, R, Ri, c2, cg, cm, phi_bore;

    void volume_matrices(const Vec& T0, std::vector<SpMat>& C, std::vector<SpMat>& K) override;
    void film_surface(const Film& f, SpMat& B, Vec& b, std::vector<Vec>& S) override;
    std::vector<int> constrained(int) const override { return {}; }
    Vec adjust_film(const Film& f, const Vec& h, const Vec& T0) override;

    // top minus bottom temperature at the outer surface of every station (2 T1)
    Vec top_bottom(const Vec& uu) const;
    // Thermal curvature kappa_z of every station: -alpha(T0) T1 pi cm / I. r_cut(x) (NaN: none) restricts the section
    // moment and the second moment of area to r <= r_cut (core of a lumped feature) with the same radial shape.
    Vec curvature(const Vec& uu, const std::function<double(double)>& r_cut = {}) const;
};

}  // namespace thermal
}  // namespace rd
