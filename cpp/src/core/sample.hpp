/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * sample.hpp - random samples of uncertain inputs and the rank statistics of their effect on a result.
 *
 *   Random                     generator xoshiro256** (Blackman and Vigna, public domain), its four state words
 *                              taken from splitmix64 started at the seed: the same seed gives the same numbers on
 *                              every machine
 *   latin_hypercube(n, k, g)   n samples in [0, 1)^k; in every column each of the n equal intervals holds one sample
 *   spearman(x, y)             rank correlation; equal values share the mean of their ranks
 *   first_order(x, y, nb)      variance of the means of y over nb bins of equal numbers of samples ordered by x,
 *                              divided by the variance of y: an estimate of the first-order sensitivity index from
 *                              one sample. The same statistic of an input that has no effect gives its noise level.
 *   percentile(sorted, p)      linear interpolation between the ordered values
 */
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <stdexcept>
#include <vector>

#include <Eigen/Dense>

namespace rd {

class Random {
public:
    explicit Random(std::uint64_t seed) {
        std::uint64_t x = seed;
        for (std::uint64_t& w : s_) {
            x += 0x9e3779b97f4a7c15ULL;
            std::uint64_t z = x;
            z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
            z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
            w = z ^ (z >> 31);
        }
    }
    std::uint64_t next() {
        const std::uint64_t result = rotl(s_[1] * 5, 7) * 9;
        const std::uint64_t t = s_[1] << 17;
        s_[2] ^= s_[0];
        s_[3] ^= s_[1];
        s_[1] ^= s_[2];
        s_[0] ^= s_[3];
        s_[2] ^= t;
        s_[3] = rotl(s_[3], 45);
        return result;
    }
    // uniform in [0, 1) from the upper 53 bits
    double uniform() { return double(next() >> 11) * (1.0 / 9007199254740992.0); }
    // integer in [0, n) with equal probabilities (values above the largest multiple of n are drawn again)
    std::uint64_t below(std::uint64_t n) {
        const std::uint64_t rest = (0 - n) % n;  // 2^64 mod n
        for (;;) {
            const std::uint64_t x = next();
            if (x >= rest) return (x - rest) % n;
        }
    }

private:
    static std::uint64_t rotl(std::uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
    std::uint64_t s_[4];
};

// column by column: a random order of the n intervals, then one uniform number per sample inside its interval
inline Eigen::MatrixXd latin_hypercube(int n, int k, Random& g) {
    Eigen::MatrixXd u(n, k);
    std::vector<int> order(n);
    for (int c = 0; c < k; ++c) {
        std::iota(order.begin(), order.end(), 0);
        for (int i = n - 1; i > 0; --i) std::swap(order[i], order[int(g.below(std::uint64_t(i) + 1))]);
        for (int i = 0; i < n; ++i) u(i, c) = (order[i] + g.uniform()) / n;
    }
    return u;
}

// ranks from 0; equal values share the mean of their ranks
inline std::vector<double> mean_ranks(const std::vector<double>& v) {
    const int n = int(v.size());
    std::vector<int> order(n);
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](int a, int b) { return v[a] < v[b]; });
    std::vector<double> rank(n);
    for (int i = 0; i < n;) {
        int j = i;
        while (j + 1 < n && v[order[j + 1]] == v[order[i]]) ++j;
        for (int q = i; q <= j; ++q) rank[order[q]] = 0.5 * (i + j);
        i = j + 1;
    }
    return rank;
}

inline double mean_of(const std::vector<double>& v) {
    double s = 0.0;
    for (double x : v) s += x;
    return v.empty() ? 0.0 : s / double(v.size());
}

// variance with the number of values as divisor
inline double variance_of(const std::vector<double>& v) {
    const double m = mean_of(v);
    double s = 0.0;
    for (double x : v) s += (x - m) * (x - m);
    return v.empty() ? 0.0 : s / double(v.size());
}

inline double correlation(const std::vector<double>& a, const std::vector<double>& b) {
    if (a.size() != b.size()) throw std::runtime_error("correlation of two lists of different lengths");
    const double ma = mean_of(a), mb = mean_of(b);
    double sab = 0.0, saa = 0.0, sbb = 0.0;
    for (size_t i = 0; i < a.size(); ++i) {
        sab += (a[i] - ma) * (b[i] - mb);
        saa += (a[i] - ma) * (a[i] - ma);
        sbb += (b[i] - mb) * (b[i] - mb);
    }
    return saa > 0.0 && sbb > 0.0 ? sab / std::sqrt(saa * sbb) : 0.0;
}

inline double spearman(const std::vector<double>& x, const std::vector<double>& y) {
    return correlation(mean_ranks(x), mean_ranks(y));
}

inline double first_order(const std::vector<double>& x, const std::vector<double>& y, int nb = 8) {
    const int n = int(x.size());
    if (int(y.size()) != n || n < nb) throw std::runtime_error("the sample is smaller than the number of bins");
    const double var = variance_of(y), my = mean_of(y);
    if (!(var > 0.0)) return 0.0;
    std::vector<int> order(n);
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](int a, int b) { return x[a] < x[b]; });
    // the first n mod nb bins hold one sample more
    double sum = 0.0;
    int at = 0;
    for (int b = 0; b < nb; ++b) {
        const int len = n / nb + (b < n % nb ? 1 : 0);
        double m = 0.0;
        for (int i = 0; i < len; ++i) m += y[order[at + i]];
        m /= double(len);
        sum += double(len) / double(n) * (m - my) * (m - my);
        at += len;
    }
    return sum / var;
}

// p in percent; the values in rising order
inline double percentile(const std::vector<double>& sorted, double p) {
    const int n = int(sorted.size());
    if (n == 0) throw std::runtime_error("percentile of an empty list");
    const double h = (n - 1) * p / 100.0;
    const int i = std::min(std::max(int(std::floor(h)), 0), n - 1);
    if (i + 1 >= n) return sorted[n - 1];
    return sorted[i] + (h - i) * (sorted[i + 1] - sorted[i]);
}

}  // namespace rd
