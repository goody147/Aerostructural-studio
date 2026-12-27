/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * bow.cpp - thermal curvature of the beam elements (bow.hpp).
 */
#include "thermal/bow.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace rd {
namespace thermal {

Vec piecewise_means(const Vec& x0, const Vec& x1, const Vec& val, const std::vector<double>& edges) {
    const int ne = int(edges.size()) - 1;
    Vec out = Vec::Zero(std::max(ne, 0));
    for (int e = 0; e < ne; ++e) {
        const double a = edges[e], b = edges[e + 1];
        double s = 0.0;
        for (int i = 0; i < x0.size(); ++i) s += std::max(std::min(x1(i), b) - std::max(x0(i), a), 0.0) * val(i);
        out(e) = s / (b - a);
    }
    return out;
}

Vec element_curvatures(const Level1& model, const std::vector<double>& edges, const Vec& uu,
                       const std::function<double(double)>& r_cut) {
    const int n = model.nrot;
    Vec x0(n), x1(n);
    for (int i = 0; i < n; ++i) {
        x0(i) = model.st[i].x0;
        x1(i) = model.st[i].x1;
    }
    return piecewise_means(x0, x1, model.curvature(uu, r_cut), edges);
}

Vec element_curvatures(const Level2& model, const std::vector<double>& edges, const Vec& uu,
                       const std::function<double(double)>& r_cut, const std::function<int(double)>& material_at) {
    const double g2 = 0.5773502691896257;  // two Gauss points with unit weights
    const double xlo = model.mesh.nodes.col(0).minCoeff(), xhi = model.mesh.nodes.col(0).maxCoeff();
    const int ne = int(edges.size()) - 1;
    Vec out = Vec::Zero(std::max(ne, 0));
    for (int e = 0; e < ne; ++e) {
        const double a = std::max(edges[e], xlo), b = std::min(edges[e + 1], xhi);
        if (b <= a) continue;
        double num = 0.0, den = 0.0;
        for (double g : {-g2, g2}) {
            const double x = 0.5 * (a + b) + 0.5 * (b - a) * g;
            const double rc = r_cut ? r_cut(x) : std::numeric_limits<double>::quiet_NaN();
            const Material& mat = model.mats[material_at ? material_at(x) : 0];
            // numerator int alpha E T1 r^2 dr; denominator E(mean T0 of the section) int r^3 dr. E is taken as
            // uniform over one section: its variation with the radial temperature difference is neglected.
            double n1 = 0.0, I_pi = 0.0;
            model.section_moment(x, 1, uu, rc, [&mat](double T) { return mat.alpha(T) * mat.E(T); }, n1, I_pi);
            const double E_mean = mat.E(model.mean_T0(x, uu, rc));
            num += n1;
            den += E_mean * I_pi;
        }
        out(e) = den != 0.0 ? -(num / den) * (b - a) / (edges[e + 1] - edges[e]) : 0.0;
    }
    return out;
}

}  // namespace thermal
}  // namespace rd
