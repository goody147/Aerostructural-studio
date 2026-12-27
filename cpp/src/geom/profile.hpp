/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * profile.hpp - profile of a body of revolution: a closed loop of straight lines and circular arcs in the (x, r) half
 * plane, r >= 0.
 *
 * The section at a station x is the set of radial intervals of the metal there (even-odd rule along the radius), so
 * that the area and the second moment of area about a diameter are exact:
 *
 *   A = pi sum (r2^2 - r1^2),   I = pi / 4 sum (r2^4 - r1^4).
 *
 * A profile is given as a closed outline, or as an outer line and a bore line that both run from one end of the body
 * to the other (no bore line: a solid body). A line is a list of items: a point, joined to the item before it by a
 * straight line, or an arc to a point about a center. Closed cavities inside the metal, such as the inside of a
 * welded drum, have outlines of their own.
 */
#pragma once

#include <limits>
#include <utility>
#include <vector>

#include "geom/features.hpp"

namespace rd {
namespace geom {

struct Point {
    double x = 0.0, r = 0.0;
};

// One edge of an outline: the straight line from p0 to p1, or the circular arc from p0 to p1 about the center c,
// counter-clockwise in the (x, r) plane when ccw is set.
struct Edge {
    Point p0, p1;
    bool arc = false;
    Point c;
    bool ccw = true;

    double radius() const;
    // angle of p0 seen from the center and the signed angle swept to p1 (a full turn when the two points coincide)
    void angles(double& t0, double& sweep) const;
    Point at(double angle) const;
    Edge reversed() const;
};

// Item of a line of points: the point p, or an arc to p about the center c.
struct Item {
    Point p;
    bool arc = false;
    Point c;
    bool ccw = true;
};

// Section at one station: area, second moment of area about a diameter, largest and smallest radius of the metal.
struct Section {
    double A = 0.0, I = 0.0, r_out = 0.0, r_in = 0.0;
};
// Section of radial intervals (r1, r2); a cut radius (not NaN) limits the radii from above, and r_low from below.
Section annuli_section(const std::vector<std::pair<double, double>>& intervals,
                       double r_cut = std::numeric_limits<double>::quiet_NaN(), double r_low = 0.0);

class Profile {
public:
    Profile() = default;
    // closed loop of edges: each edge starts where the one before it ends, and no point lies below the axis
    explicit Profile(const std::vector<Edge>& edges);
    // closed outline: the last item is joined to the first one by a straight line unless they coincide
    static Profile from_outline(const std::vector<Item>& items);
    // region between an outer line and a bore line, both given with increasing x between the same two ends (steps
    // as two points of the same x); an empty bore line gives a solid body
    static Profile from_radii(const std::vector<Item>& outer, const std::vector<Item>& bore);
    // the same body with closed cavities; throws for a cavity that is not inside the metal of the body and for two
    // cavities that overlap
    Profile with_cavities(const std::vector<std::vector<Item>>& outlines) const;

    // edges of the outline of the body, then those of its cavities
    const std::vector<Edge>& edges() const { return edges_; }
    // number of the first edge of the body (0) and of each cavity
    const std::vector<int>& first_edges() const { return first_; }
    bool empty() const { return edges_.empty(); }
    void x_range(double& x0, double& x1) const;
    // x of every vertex and of every vertical tangent of the arcs, in increasing order
    std::vector<double> breakpoints() const;
    // radii at which the station x meets the outline, in increasing order (x away from the breakpoints)
    std::vector<double> crossings(double x) const;
    // radial intervals of the metal at the station x
    std::vector<std::pair<double, double>> intervals(double x) const;
    Section section(double x, double r_cut = std::numeric_limits<double>::quiet_NaN(), double r_low = 0.0) const;
    // outer and inner surface between two stations with no breakpoint between them
    Surface outer(double x0, double x1) const;
    Surface inner(double x0, double x1) const;
    // stations between them at which an arc has a slope of this magnitude
    std::vector<double> slope_stations(double x0, double x1, double slope) const;
    // true if an arc whose center is not on the axis lies between two such stations: the section is then no
    // polynomial in x (the areas of cones, cylinders and spheres are)
    bool rounded(double x0, double x1) const;
    // true when every edge is a straight line along the axis or normal to it
    bool rectilinear() const;

private:
    // part of an edge on which x is monotonic: a line, or an arc between two vertical tangents
    struct Piece {
        Point p0, p1;
        bool arc = false;
        Point c;
        double R = 0.0;
        double s = 1.0;  // +1: upper half of the circle, -1: lower half
        double at(double x) const;  // radius at x between the two ends
        bool crossing(double x, double& r) const;
    };
    std::vector<Edge> edges_;
    std::vector<int> first_;
    std::vector<Piece> pieces_;
    // the outermost (top) or innermost piece between two stations; null without metal
    const Piece* surface(double x0, double x1, bool top) const;
};

}  // namespace geom
}  // namespace rd
