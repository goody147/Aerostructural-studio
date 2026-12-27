/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * sections.hpp - sections of a shaft along its axis.
 *
 * The section of a shaft is a function of the station x that is smooth between breakpoints. It comes from the outline
 * of a body of revolution, whose sections are exact, or from a table: spans that join each other, with the area, the
 * second moment of area about a diameter and the outer and inner radius at a few stations inside each span, for
 * example sections of a solid that a CAD program has cut. Between the stations of a span the values are those of the
 * polynomial through the points, so that five stations give the exact sections of a cone. The surface of a rounded
 * span (a fillet) can be normal to the axis at an end of the span; the polynomial of such a span is one in t with
 * x = x0 + (x1 - x0) (1 - cos(pi t)) / 2, in which the radius is smooth.
 */
#pragma once

#include <limits>
#include <vector>

#include "geom/features.hpp"
#include "geom/profile.hpp"

namespace rd {
namespace geom {

class ShaftSections {
public:
    struct Span {
        double x0 = 0.0, x1 = 0.0;
        bool rounded = false;
        std::vector<double> x;  // stations inside the span, increasing
        std::vector<Section> s;
    };

    ShaftSections() = default;
    explicit ShaftSections(const Profile& outline);
    // spans in increasing order; throws std::runtime_error for spans that do not join and for invalid sections
    explicit ShaftSections(const std::vector<Span>& spans);

    bool empty() const { return breaks_.empty(); }
    // outline of the body; empty for a table of sections
    const Profile& outline() const { return outline_; }
    const std::vector<double>& breakpoints() const { return breaks_; }
    // Section at x, which is no breakpoint: all of it, or the metal inside a core radius (not NaN) and outside a second
    // radius. A table does not tell between which radii the metal of a section lies: between limits that cut the
    // section it is the full ring between them, with no more than the area and the second moment of the section.
    Section at(double x, double r_core = std::numeric_limits<double>::quiet_NaN(), double r_low = 0.0) const;
    // outer and inner surface between two stations with no breakpoint between them
    Surface outer(double x0, double x1) const;
    Surface inner(double x0, double x1) const;
    // stations between them at which a rounded surface has a slope of this magnitude (a table: stations on the whole
    // span)
    std::vector<double> slope_stations(double x0, double x1, double slope) const;
    // true if the surface can be normal to the axis at an end of the interval between two such stations
    bool rounded(double x0, double x1) const;

private:
    Profile outline_;
    std::vector<Span> spans_;
    std::vector<std::vector<double>> points_, weights_;  // of the polynomial of each span
    std::vector<double> breaks_;
    int span(double x) const;
    double local(int k, double x) const;
    Section polynomial(int k, double x) const;
    Surface surface(double x0, double x1, double Section::*r) const;
};

// points and weights of the Gauss-Legendre rule with n points on (-1, 1)
void gauss_legendre(int n, std::vector<double>& x, std::vector<double>& w);

}  // namespace geom
}  // namespace rd
