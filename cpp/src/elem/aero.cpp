/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * aero.cpp - C81 airfoil tables: reader (free and fixed format), blending of two tables and the attached-flow fits
 * of the dynamic stall models.
 */
#include "elem/aero.hpp"

#include <charconv>
#include <cmath>
#include <fstream>
#include <sstream>
#include <stdexcept>

#include <Eigen/QR>

namespace rd {

namespace {

std::string trim(const std::string& s) {
    const size_t a = s.find_first_not_of(" \t\r\n");
    if (a == std::string::npos) return std::string();
    const size_t b = s.find_last_not_of(" \t\r\n");
    return s.substr(a, b - a + 1);
}

double to_number(const std::string& tok, const std::string& where) {
    const std::string t = trim(tok);
    double v = 0.0;
    const char* b = t.data();
    const char* e = b + t.size();
    if (!t.empty() && *b == '+') ++b;
    const auto res = std::from_chars(b, e, v);
    if (t.empty() || res.ec != std::errc() || res.ptr != e)
        throw std::runtime_error(where + ": bad number '" + t + "'");
    return v;
}

void check_grid(const std::vector<double>& g, const std::string& what, const std::string& where) {
    if (g.empty()) throw std::runtime_error(where + ": empty " + what + " list");
    for (size_t i = 1; i < g.size(); ++i)
        if (!(g[i] > g[i - 1])) throw std::runtime_error(where + ": " + what + " values not ascending");
}

// free format: whitespace-separated tokens after the header
void read_free(const std::vector<std::string>& lines, size_t first, const int* n, AirfoilTable& A,
               const std::string& where) {
    std::vector<std::string> tok;
    for (size_t l = first; l < lines.size(); ++l) {
        std::istringstream is(lines[l]);
        std::string t;
        while (is >> t) tok.push_back(t);
    }
    size_t k = 0;
    auto next = [&]() {
        if (k >= tok.size()) throw std::runtime_error(where + ": the file ends inside a table");
        return to_number(tok[k++], where);
    };
    for (int c = 0; c < 3; ++c) {
        const int nm = n[2 * c], na = n[2 * c + 1];
        A.mach[c].resize(nm);
        A.alpha[c].resize(na);
        A.c[c].resize(size_t(nm) * na);
        for (int j = 0; j < nm; ++j) A.mach[c][j] = next();
        for (int i = 0; i < na; ++i) {
            A.alpha[c][i] = next();
            for (int j = 0; j < nm; ++j) A.c[c][size_t(i) * nm + j] = next();
        }
    }
}

// fixed format: fields of 7 columns; a record holds a first field and up to 9 values, continued on the next lines
// whose first field is blank
void read_fixed(const std::vector<std::string>& lines, size_t first, const int* n, AirfoilTable& A,
                const std::string& where) {
    size_t l = first;
    auto field = [&](const std::string& s, size_t k) {
        const size_t a = 7 * k;
        return a < s.size() ? s.substr(a, 7) : std::string();
    };
    // values of a record: the first field (if want_head) and nv values in fields 1..9 of this and the next lines
    auto record = [&](bool want_head, int nv, double& head, std::vector<double>& vals) {
        vals.clear();
        bool firstline = true;
        while (int(vals.size()) < nv) {
            if (l >= lines.size()) throw std::runtime_error(where + ": the file ends inside a table");
            const std::string& s = lines[l++];
            if (firstline && want_head) head = to_number(field(s, 0), where + " line " + std::to_string(l));
            firstline = false;
            for (size_t k = 1; k <= 9 && int(vals.size()) < nv; ++k)
                vals.push_back(to_number(field(s, k), where + " line " + std::to_string(l)));
        }
    };
    for (int c = 0; c < 3; ++c) {
        const int nm = n[2 * c], na = n[2 * c + 1];
        double h = 0.0;
        std::vector<double> v;
        record(false, nm, h, v);
        A.mach[c] = v;
        A.alpha[c].resize(na);
        A.c[c].resize(size_t(nm) * na);
        for (int i = 0; i < na; ++i) {
            record(true, nm, h, v);
            A.alpha[c][i] = h;
            for (int j = 0; j < nm; ++j) A.c[c][size_t(i) * nm + j] = v[j];
        }
    }
}

}  // namespace

AirfoilTable read_c81(const std::string& path) {
    std::ifstream f(path);
    if (!f) throw std::runtime_error("cannot open the airfoil table '" + path + "'");
    std::vector<std::string> lines;
    std::string s;
    while (std::getline(f, s)) {
        if (!s.empty() && s.back() == '\r') s.pop_back();
        lines.push_back(s);
    }
    size_t l = 0;
    while (l < lines.size() && trim(lines[l]).empty()) ++l;
    if (l >= lines.size()) throw std::runtime_error(path + ": empty airfoil table");
    bool free_format = false;
    std::string up = trim(lines[l]);
    for (char& ch : up) ch = char(std::toupper(static_cast<unsigned char>(ch)));
    if (up.rfind("# FREE FORMAT", 0) == 0) {
        free_format = true;
        ++l;
        while (l < lines.size() && trim(lines[l]).empty()) ++l;
    }
    if (l >= lines.size()) throw std::runtime_error(path + ": no header line");
    AirfoilTable A;
    int n[6];
    const std::string& head = lines[l];
    if (free_format) {
        const size_t semi = head.find(';');
        std::string counts;
        if (semi != std::string::npos) {
            A.name = trim(head.substr(0, semi));
            counts = head.substr(semi + 1);
        } else {
            A.name = trim(head.substr(0, std::min<size_t>(30, head.size())));
            counts = head.size() > 30 ? head.substr(30) : std::string();
        }
        std::istringstream is(counts);
        for (int k = 0; k < 6; ++k) {
            std::string t;
            if (!(is >> t)) throw std::runtime_error(path + ": the header needs NML NAL NMD NAD NMM NAM");
            n[k] = int(to_number(t, path));
        }
    } else {
        A.name = trim(head.substr(0, std::min<size_t>(30, head.size())));
        for (int k = 0; k < 6; ++k) {
            const size_t a = 30 + 2 * k;
            n[k] = a < head.size() ? int(to_number(head.substr(a, 2), path + ": header")) : 0;
        }
    }
    for (int k = 0; k < 6; ++k)
        if (n[k] < 1) throw std::runtime_error(path + ": bad table size in the header");
    if (free_format)
        read_free(lines, l + 1, n, A, path);
    else
        read_fixed(lines, l + 1, n, A, path);
    for (int c = 0; c < 3; ++c) {
        check_grid(A.mach[c], "Mach", path);
        check_grid(A.alpha[c], "angle", path);
    }
    return A;
}

AirfoilTable blend_tables(const AirfoilTable& a, const AirfoilTable& b, double w) {
    AirfoilTable t = a;
    for (int c = 0; c < 3; ++c) {
        if (a.mach[c] != b.mach[c] || a.alpha[c] != b.alpha[c])
            throw std::runtime_error("airfoil tables '" + a.name + "' and '" + b.name +
                                     "' have different grids and cannot be interpolated");
        for (size_t i = 0; i < t.c[c].size(); ++i) t.c[c][i] = (1.0 - w) * a.c[c][i] + w * b.c[c][i];
    }
    t.name = a.name + " / " + b.name;
    return t;
}

AirfoilTable family_table(const std::vector<AirfoilTable>& tabs, const std::vector<double>& tcs, double tc) {
    const int n = int(tabs.size());
    if (n < 1 || int(tcs.size()) != n) throw std::runtime_error("airfoil family: one thickness per table expected");
    for (int i = 1; i < n; ++i)
        if (!(tcs[i] > tcs[i - 1])) throw std::runtime_error("airfoil family: thickness ratios not ascending");
    if (n == 1) return tabs[0];
    tc = std::min(std::max(tc, tcs[0]), tcs[n - 1]);
    int j = 0;
    for (int i = 0; i < n; ++i)
        if (tcs[i] <= tc + 1e-12) j = i;
    j = std::min(j, n - 2);
    const double w = (tc - tcs[j]) / (tcs[j + 1] - tcs[j]);
    return blend_tables(tabs[j], tabs[j + 1], w);
}

void stall_fit(const AirfoilTable& A, double lo, double hi, StallFit& F) {
    if (!(hi > lo)) throw std::runtime_error("dynamic stall: empty fit range of the angle of attack");
    const int ns = 201;
    for (int k = 0; k < 3; ++k) {
        const int nt = k == 1 ? 3 : 2, nm = int(A.mach[k].size());
        for (int i = 0; i < 3; ++i) F.p[k][i].assign(nm, 0.0);
        Eigen::MatrixXd X(ns, nt);
        for (int s = 0; s < ns; ++s) {
            const double sa = std::sin(lo + (hi - lo) * s / (ns - 1));
            X(s, 0) = 1.0;
            X(s, 1) = sa;
            if (nt == 3) X(s, 2) = sa * sa;
        }
        const Eigen::HouseholderQR<Eigen::MatrixXd> qr(X);
        for (int j = 0; j < nm; ++j) {
            Eigen::VectorXd b(ns);
            for (int s = 0; s < ns; ++s)
                b[s] = airfoil_coef<double>(A, k, lo + (hi - lo) * s / (ns - 1), A.mach[k][j]);
            const Eigen::VectorXd c = qr.solve(b);
            for (int i = 0; i < nt; ++i) F.p[k][i][j] = c[i];
        }
    }
}

// double factorial, 1 for N <= 0
static double dfact(int N) {
    double out = 1.0;
    for (int k = N; k > 1; k -= 2) out *= k;
    return out;
}

static double hmn(int m, int n) { return dfact(n + m - 1) / dfact(n + m) * (dfact(n - m - 1) / dfact(n - m)); }

void peters_he_init(PetersHeWake& w, int nmode) {
    if (nmode < 0 || nmode > 12) throw std::runtime_error("Peters-He wake: highest power of r 0 to 12 expected");
    w = PetersHeWake();
    w.nmode = nmode;
    for (int r = 0; r <= nmode; ++r)
        for (int j = r + 1; j <= nmode + 1; j += 2) {
            w.m.push_back(r);
            w.n.push_back(j);
        }
    w.ncos = int(w.m.size());
    w.off = 0;
    while (w.off < w.ncos && w.m[w.off] == 0) ++w.off;
    w.nsin = w.ncos - w.off;
    w.ntot = w.ncos + w.nsin;
    w.mass.resize(w.ncos);
    w.phi.resize(w.ncos);
    for (int k = 0; k < w.ncos; ++k) {
        const int m = w.m[k], n = w.n[k];
        w.mass[k] = 4.0 / kPi * hmn(m, n);
        std::vector<double>& c = w.phi[k];
        c.assign(n, 0.0);
        const double f = std::sqrt((2.0 * n + 1.0) * hmn(m, n));
        for (int q = m; q <= n - 1; q += 2)
            c[q] = f * (((q - m) / 2) % 2 == 0 ? 1.0 : -1.0) * dfact(n + q) /
                   (dfact(q - m) * dfact(q + m) * dfact(n - q - 1));
    }
    w.gamma.assign(w.ncos * w.ncos, 0.0);
    for (int i = 0; i < w.ncos; ++i)
        for (int k = 0; k < w.ncos; ++k) {
            const int r = w.m[i], j = w.n[i], m = w.m[k], n = w.n[k];
            const double H = std::sqrt(hmn(m, n) * hmn(r, j)), tn = 2.0 * n + 1.0, tj = 2.0 * j + 1.0;
            double g = 0.0;
            if ((r + m) % 2 == 0) {
                const double sg = ((n + j - 2 * r) / 2) % 2 == 0 ? 1.0 : -1.0;
                g = sg * 2.0 * std::sqrt(tn * tj) / (H * (j + n) * (j + n + 2.0) * ((j - n) * (j - n) - 1.0));
            } else if (j == n + 1 || j == n - 1) {
                g = kPi * (r - m >= 0 ? 1.0 : -1.0) / (2.0 * H * std::sqrt(tn * tj));
            }
            w.gamma[i * w.ncos + k] = g;
        }
}

}  // namespace rd
