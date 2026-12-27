/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * sections.cpp - sections of a shaft along its axis (sections.hpp).
 */
#include "geom/sections.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>

namespace rd {
namespace geom {

namespace {

const double kPi = 3.141592653589793238463;

std::string g(double v) {
    char buf[40];
    std::snprintf(buf, sizeof buf, "%.9g", v);
    return buf;
}

}  // namespace

ShaftSections::ShaftSections(const Profile& outline) : outline_(outline), breaks_(outline.breakpoints()) {}

ShaftSections::ShaftSections(const std::vector<Span>& spans) : spans_(spans) {
    if (spans_.empty()) throw std::runtime_error("the shaft has no section");
    for (size_t k = 0; k < spans_.size(); ++k) {
        const Span& a = spans_[k];
        const std::string where = "the span " + g(a.x0) + " to " + g(a.x1);
        if (!(a.x1 > a.x0)) throw std::runtime_error(where + " has no length");
        if (k > 0 && std::fabs(a.x0 - spans_[k - 1].x1) > 1e-9)
            throw std::runtime_error("gap or overlap between the spans at x = " + g(a.x0));
        if (a.x.empty() || a.x.size() != a.s.size()) throw std::runtime_error(where + " has no section");
        for (size_t i = 0; i < a.x.size(); ++i) {
            if (!(a.x[i] >= a.x0 && a.x[i] <= a.x1) || (i > 0 && !(a.x[i] > a.x[i - 1])))
                throw std::runtime_error("the stations of the sections must increase inside " + where);
            const Section& s = a.s[i];
            if (!(s.A > 0.0 && s.I > 0.0 && s.r_out > 0.0 && s.r_in >= 0.0 && s.r_in < s.r_out))
                throw std::runtime_error("the section at x = " + g(a.x[i]) + " needs a positive area and second moment "
                                         "of area, and an outer radius above the inner radius");
        }
        breaks_.push_back(a.x0);
        // barycentric weights of the polynomial through the points
        std::vector<double> t, w;
        for (double x : a.x) t.push_back(local(int(k), x));
        for (size_t i = 0; i < t.size(); ++i) {
            double v = 1.0;
            for (size_t j = 0; j < t.size(); ++j)
                if (j != i) v *= t[i] - t[j];
            w.push_back(1.0 / v);
        }
        points_.push_back(t);
        weights_.push_back(w);
    }
    breaks_.push_back(spans_.back().x1);
}

int ShaftSections::span(double x) const {
    for (size_t k = 0; k + 1 < spans_.size(); ++k)
        if (x < spans_[k].x1) return int(k);
    return int(spans_.size()) - 1;
}

double ShaftSections::local(int k, double x) const {
    const Span& a = spans_[k];
    const double u = std::min(std::max((x - a.x0) / (a.x1 - a.x0), 0.0), 1.0);
    return a.rounded ? std::acos(1.0 - 2.0 * u) / kPi : u;
}

Section ShaftSections::polynomial(int k, double x) const {
    const std::vector<Section>& s = spans_[k].s;
    const std::vector<double>&t = points_[k], &w = weights_[k];
    const double u = local(k, x);
    Section out;
    double sum = 0.0;
    for (size_t i = 0; i < t.size(); ++i) {
        const double d = u - t[i];
        if (d == 0.0) return s[i];
        const double c = w[i] / d;
        sum += c;
        out.A += c * s[i].A;
        out.I += c * s[i].I;
        out.r_out += c * s[i].r_out;
        out.r_in += c * s[i].r_in;
    }
    out.A /= sum;
    out.I /= sum;
    out.r_out /= sum;
    out.r_in = std::max(out.r_in / sum, 0.0);
    return out;
}

Section ShaftSections::at(double x, double r_core, double r_low) const {
    if (spans_.empty()) return outline_.section(x, r_core, r_low);
    const Section s = polynomial(span(x), x);
    if ((std::isnan(r_core) || s.r_out <= r_core) && s.r_in >= r_low) return s;
    Section ring = annuli_section({{s.r_in, s.r_out}}, r_core, r_low);
    ring.A = std::min(ring.A, s.A);
    ring.I = std::min(ring.I, s.I);
    return ring;
}

Surface ShaftSections::surface(double x0, double x1, double Section::*r) const {
    const int k = span(0.5 * (x0 + x1));
    Surface f;
    f.r0 = polynomial(k, x0).*r;
    f.r1 = polynomial(k, x1).*r;
    f.r_max = std::max(f.r0, f.r1);
    for (size_t i = 0; i < spans_[k].x.size(); ++i)
        if (spans_[k].x[i] >= x0 && spans_[k].x[i] <= x1) f.r_max = std::max(f.r_max, spans_[k].s[i].*r);
    return f;
}

Surface ShaftSections::outer(double x0, double x1) const {
    return spans_.empty() ? outline_.outer(x0, x1) : surface(x0, x1, &Section::r_out);
}

Surface ShaftSections::inner(double x0, double x1) const {
    return spans_.empty() ? outline_.inner(x0, x1) : surface(x0, x1, &Section::r_in);
}

std::vector<double> ShaftSections::slope_stations(double x0, double x1, double slope) const {
    if (spans_.empty()) return outline_.slope_stations(x0, x1, slope);
    std::vector<double> out;
    const int n = 200;
    if (rounded(x0, x1))
        for (int i = 1; i < n; ++i) out.push_back(x0 + 0.5 * (x1 - x0) * (1.0 - std::cos(kPi * i / n)));
    return out;
}

bool ShaftSections::rounded(double x0, double x1) const {
    return spans_.empty() ? outline_.rounded(x0, x1) : spans_[span(0.5 * (x0 + x1))].rounded;
}

void gauss_legendre(int n, std::vector<double>& x, std::vector<double>& w) {
    x.assign(n, 0.0);
    w.assign(n, 0.0);
    for (int i = 0; i < n; ++i) {
        // zero of the Legendre polynomial P_n by Newton's method; p1 is P_(n-1)
        double t = -std::cos(kPi * (i + 0.75) / (n + 0.5)), dp = 1.0;
        for (int it = 0; it < 100; ++it) {
            double p1 = 1.0, p = t;
            for (int k = 2; k <= n; ++k) {
                const double q = ((2.0 * k - 1.0) * t * p - (k - 1.0) * p1) / k;
                p1 = p;
                p = q;
            }
            dp = n * (t * p - p1) / (t * t - 1.0);
            const double step = p / dp;
            t -= step;
            if (std::fabs(step) < 1e-15) break;
        }
        x[i] = t;
        w[i] = 2.0 / ((1.0 - t * t) * dp * dp);
    }
}

}  // namespace geom
}  // namespace rd
