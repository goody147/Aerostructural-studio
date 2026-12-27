/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * bow.hpp - from the first harmonic of the temperature field to the curvature of the beam elements of a rotor.
 *
 * Thermal curvature of a section (theta from the top, z up, T = T0 + T1 cos(theta)):
 *
 *   kappa_z = -(int alpha E T z dA) / (int E z^2 dA) = -(int alpha E T1 r^2 dr) / (int E r^3 dr)
 *
 * (level 1: -alpha T1 pi cm / I). The curvature of a beam element is the mean over the element. A section hotter at
 * the top bows upward between two bearings.
 *
 * Lumped features. The beam model of a rotor has only the core (r <= r_core) of a short thick feature such as a disk;
 * with r_cut(x) the section moment is integrated over the same core radii, so that the curvature belongs to the
 * section whose stiffness the beam element has. Without r_cut the whole metal section is taken.
 */
#pragma once

#include <functional>
#include <vector>

#include "thermal/level1.hpp"
#include "thermal/level2.hpp"

namespace rd {
namespace thermal {

// means of a function that is constant in the cells x0..x1 with the values val (0 elsewhere) over the intervals
// between the edges
Vec piecewise_means(const Vec& x0, const Vec& x1, const Vec& val, const std::vector<double>& edges);

// mean thermal curvature kappa_z of every interval between the edges (the node positions of the beam elements);
// r_cut(x) returns the core radius at x or NaN
Vec element_curvatures(const Level1& model, const std::vector<double>& edges, const Vec& uu,
                       const std::function<double(double)>& r_cut = {});
// level 2: two Gauss points per element; material_at(x) returns the material of the section (empty: the first one)
Vec element_curvatures(const Level2& model, const std::vector<double>& edges, const Vec& uu,
                       const std::function<double(double)>& r_cut = {},
                       const std::function<int(double)>& material_at = {});

}  // namespace thermal
}  // namespace rd
