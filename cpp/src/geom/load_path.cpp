/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * load_path.cpp - the metal of a shaft that takes part in its bending (load_path.hpp).
 */
#include "geom/load_path.hpp"

#include <algorithm>
#include <cmath>

namespace rd {
namespace geom {

namespace {

const double kPi = 3.141592653589793238463;
const double kTol = 1e-9;  // of two limits that differ by less than this part of the radius the first one is taken

}  // namespace

LoadPath::LoadPath(const ShaftSections& sections, double slope) : sections_(&sections), slope_(slope) {
    const std::vector<double>& b = sections.breakpoints();
    for (size_t k = 0; k + 1 < b.size(); ++k) {
        const Surface o = sections.outer(b[k], b[k + 1]), i = sections.inner(b[k], b[k + 1]);
        outer_.push_back({b[k], o.r0, o.r0 - i.r0});
        outer_.push_back({b[k + 1], o.r1, o.r1 - i.r1});
        inner_.push_back({b[k], i.r0, o.r0 - i.r0});
        inner_.push_back({b[k + 1], i.r1, o.r1 - i.r1});
        // on a rounded surface lines start where the surface has their slope
        for (double x : sections.slope_stations(b[k], b[k + 1], slope)) {
            const Section s = sections.at(x);
            outer_.push_back({x, s.r_out, s.r_out - s.r_in});
            inner_.push_back({x, s.r_in, s.r_out - s.r_in});
        }
    }
}

LoadPath::State LoadPath::state(double x, double& r_lo, double& r_hi) const {
    const Section s = sections_->at(x);
    State q;
    double hi = 0.0, lo = 0.0;
    for (size_t k = 0; k < outer_.size(); ++k) {
        const Origin& p = outer_[k];
        const double line = p.r + slope_ * std::fabs(x - p.x), wall = s.r_in + p.thickness, r = std::max(line, wall);
        if (k == 0 || r < hi - kTol * s.r_out) {
            hi = r;
            q.hi = int(2 * k) + (wall > line);
        }
    }
    for (size_t k = 0; k < inner_.size(); ++k) {
        const Origin& p = inner_[k];
        const double line = p.r - slope_ * std::fabs(x - p.x), wall = s.r_out - p.thickness, r = std::min(line, wall);
        if (k == 0 || r > lo + kTol * s.r_out) {
            lo = r;
            q.lo = int(2 * k) + (wall < line);
        }
    }
    const double t_hi = outer_[q.hi / 2].thickness, t_lo = inner_[q.lo / 2].thickness;
    if (hi >= s.r_out * (1.0 - kTol)) hi = s.r_out, q.hi = -1;
    if (lo <= s.r_in + kTol * s.r_out) lo = s.r_in, q.lo = -1;
    if (q.hi >= 0 && q.lo >= 0 && hi - lo < std::min(t_hi, t_lo)) {
        hi = s.r_out;
        lo = s.r_in;
        q.hi = q.lo = -1;
        q.beam = false;
    }
    r_lo = lo;
    r_hi = hi;
    return q;
}

bool LoadPath::limits(double x, double& r_lo, double& r_hi) const { return state(x, r_lo, r_hi).beam; }

std::vector<double> LoadPath::stations() const {
    std::vector<double> out;
    const std::vector<double>& b = sections_->breakpoints();
    const int n = 64;
    double lo, hi;
    for (size_t k = 0; k + 1 < b.size(); ++k) {
        const double L = b[k + 1] - b[k];
        double xa = 0.0;
        State sa;
        for (int i = 0; i < n; ++i) {
            const double x = b[k] + 0.5 * L * (1.0 - std::cos(kPi * (i + 0.5) / n));
            const State s = state(x, lo, hi);
            if (i > 0 && !(s == sa)) {
                double p = xa, q = x;
                while (q - p > 1e-12 * L) {
                    const double m = 0.5 * (p + q);
                    if (!(m > p && m < q)) break;
                    (state(m, lo, hi) == sa ? p : q) = m;
                }
                out.push_back(0.5 * (p + q));
            }
            xa = x;
            sa = s;
        }
    }
    return out;
}

}  // namespace geom
}  // namespace rd
