/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * delaunay.hpp - Delaunay triangulation of points of the plane and the triangular mesh of the section inside a
 * profile.
 *
 * The triangulation inserts the points one at a time (Bowyer 1981, Watson 1981): the triangles whose circumscribed
 * circle holds the new point are removed and the hole is filled with triangles around the point. The outside of the
 * convex hull is covered by triangles with one vertex at infinity, so that a point outside the hull or on it is
 * treated as any other. The two geometric tests, the orientation of three points and the position of a point against
 * the circle through three others, are exact: a floating-point value decides when it exceeds its error estimate, and
 * the determinant is summed without rounding otherwise (Shewchuk 1997). Points on one circle or on one line therefore
 * give a valid triangulation, in which the choice among equal alternatives depends on the order of insertion only.
 *
 *   J. R. Shewchuk, Adaptive precision floating-point arithmetic and fast robust geometric predicates, Discrete and
 *   Computational Geometry 18 (1997) 305-363.
 */
#pragma once

#include <array>
#include <limits>
#include <vector>

#include "geom/profile.hpp"

namespace rd {
namespace geom {

// Sign of the area of the triangle a, b, c: +1 counter-clockwise, -1 clockwise, 0 on one line.
int orientation(const Point& a, const Point& b, const Point& c);
// Position of d against the circle through a, b, c, which are given counter-clockwise: +1 inside, -1 outside, 0 on
// the circle.
int in_circle(const Point& a, const Point& b, const Point& c, const Point& d);

// Delaunay triangulation of points that are all different. The triangles are counter-clockwise and fill the convex
// hull; points on one line give no triangle.
std::vector<std::array<int, 3>> delaunay(const std::vector<Point>& points);

struct TriMesh {
    std::vector<Point> nodes;  // the points of the outline first, in its order, then those of the cavities
    std::vector<std::array<int, 3>> tris;
    int n_outline = 0;
    std::vector<int> next;  // the point after each point of the outline or of its cavity
    double area = 0.0;      // area of the polygon of the outline points without those of the cavities
};

// Points of the mesh of a profile: points on the outline at a spacing of at most h (on an arc also limited by the
// distance arc_tol between the arc and its chord, h / 50 by default), then points of a staggered lattice of the
// spacing h inside the outline, farther than 0.6 h from it.
TriMesh profile_points(const Profile& profile, double h, double arc_tol = std::numeric_limits<double>::quiet_NaN());
// Mesh of a profile: Delaunay triangulation of profile_points, of which the triangles inside the outline are taken.
// Throws when a segment of the outline is not an edge of the mesh or when the area of the triangles differs from that
// of the polygon of the outline points; a smaller h resolves both.
TriMesh mesh_profile(const Profile& profile, double h, double arc_tol = std::numeric_limits<double>::quiet_NaN());

}  // namespace geom
}  // namespace rd
