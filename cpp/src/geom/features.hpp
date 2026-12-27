/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * features.hpp - short thick features of a rotor (disks, wheels, flanges) from its outer surface.
 *
 * A feature hardly bends with its shaft. The metal outside the radius of the shaft beside it, the core radius, can
 * therefore be a rigid mass, and the metal inside it belongs to the shaft. A feature is looked for
 * at every local maximum of the outer radius, from the largest one down. On each side it ends at the station with the
 * smallest sum of two lengths: the outer radius just beyond the station, and the distance of the station from the
 * nearest point of the largest radius. A shoulder, a cone or a fillet that is shorter than it is high thus belongs to
 * the feature, and a longer one to the shaft. The core radius is the smaller of the outer radii just beyond the two
 * ends. The part between the ends is a feature if its largest radius is at least radius_ratio times the core radius
 * and its length is at most max_aspect times its largest diameter.
 */
#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <vector>

namespace rd {
namespace geom {

struct Feature {
    int first = 0, last = 0;  // intervals of the feature
    double r_core = 0.0, r_peak = 0.0;
};

// outer surface of a body on an interval between two stations: radius at its start and at its end, seen from inside
// the interval, and the largest radius
struct Surface {
    double r0 = 0.0, r1 = 0.0, r_max = 0.0;
};

// xs: the n + 1 stations between the n intervals; outer: the outer surface on the intervals; tol: tolerance on radii
// and on the sums of lengths, relative to the largest radius (of equal sums the farther station is taken)
inline std::vector<Feature> detect_features(const std::vector<double>& xs, const std::vector<Surface>& outer,
                                            double radius_ratio = 1.5, double max_aspect = 0.5, double tol = 1e-3) {
    const int n = int(outer.size());
    std::vector<Feature> out;
    std::vector<int> order(n);
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](int a, int b) { return outer[a].r_max > outer[b].r_max; });
    std::vector<char> seen(n, 0), taken(n, 0);
    for (int k : order) {
        if (seen[k]) continue;
        seen[k] = 1;
        const double rp = outer[k].r_max, eps = tol * rp;
        auto top = [&](double r) { return std::fabs(r - rp) <= eps; };
        // stations g0 <= g1 between which the outer radius is the largest one; a cone has it at one of its ends
        int g0 = top(outer[k].r0) || !top(outer[k].r1) ? k : k + 1;
        int g1 = top(outer[k].r1) || !top(outer[k].r0) ? k + 1 : k;
        while (g0 > 0 && top(outer[g0 - 1].r0) && top(outer[g0 - 1].r1)) seen[--g0] = 1;
        while (g1 < n && top(outer[g1].r0) && top(outer[g1].r1)) seen[g1++] = 1;
        if ((g0 > 0 && outer[g0 - 1].r_max > rp + eps) || (g1 < n && outer[g1].r_max > rp + eps)) continue;
        // end of the feature on one side, from the stations i = g, g + step, ... and the radii r just beyond them
        auto end = [&](int g, int step, double& r) {
            std::vector<double> v, rs;
            for (int i = g; step < 0 ? i > 0 : i < n; i += step) {
                const int beyond = step < 0 ? i - 1 : i;
                if (taken[beyond]) break;
                rs.push_back(step < 0 ? outer[beyond].r1 : outer[beyond].r0);
                v.push_back(rs.back() + std::fabs(xs[i] - xs[g]));
            }
            if (v.empty()) return g;  // the end of the body, or another feature
            const double least = *std::min_element(v.begin(), v.end());
            size_t j = v.size() - 1;
            while (v[j] > least + eps) --j;
            r = rs[j];
            return g + step * int(j);
        };
        double ra = std::numeric_limits<double>::infinity(), rb = ra;
        const int i0 = end(g0, -1, ra), i1 = end(g1, 1, rb);
        const double rc = std::min(ra, rb);
        if (std::isinf(rc) || i1 <= i0) continue;
        if (!(rp >= radius_ratio * rc && xs[i1] - xs[i0] <= max_aspect * 2.0 * rp)) continue;
        for (int i = i0; i < i1; ++i) seen[i] = taken[i] = 1;
        Feature f;
        f.first = i0;
        f.last = i1 - 1;
        f.r_core = rc;
        f.r_peak = rp;
        out.push_back(f);
    }
    std::sort(out.begin(), out.end(), [](const Feature& a, const Feature& b) { return a.first < b.first; });
    return out;
}

// the same for intervals of constant outer radius
inline std::vector<Feature> detect_features(const std::vector<double>& xs, const std::vector<double>& r_out,
                                            double radius_ratio = 1.5, double max_aspect = 0.5, double tol = 1e-3) {
    std::vector<Surface> s(r_out.size());
    for (size_t i = 0; i < r_out.size(); ++i) s[i].r0 = s[i].r1 = s[i].r_max = r_out[i];
    return detect_features(xs, s, radius_ratio, max_aspect, tol);
}

}  // namespace geom
}  // namespace rd
