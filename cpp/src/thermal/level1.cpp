/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * level1.cpp - thermal model of level 1 (level1.hpp).
 */
#include "thermal/level1.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace rd {
namespace thermal {

namespace {
typedef Eigen::Triplet<double> Trip;
[[noreturn]] void fail(const std::string& msg) { throw std::runtime_error("thermal model: " + msg); }
}  // namespace

void Station::shape(double& c2, double& cg, double& cm, double& phi_bore) const {
    const double N = R + Ri * Ri / R;
    const double R4 = std::pow(R, 4), Ri4 = std::pow(Ri, 4), R2 = R * R, Ri2 = Ri * Ri;
    c2 = ((R4 - Ri4) / 4 + Ri2 * (R2 - Ri2) + (Ri > 0 ? Ri4 * std::log(R / Ri) : 0.0)) / (N * N);
    cg = (R2 - Ri4 / R2) / (N * N);
    cm = ((R4 - Ri4) / 4 + Ri2 * (R2 - Ri2) / 2) / N;
    phi_bore = 2.0 * Ri / N;
}

Level1::Level1(const std::vector<Station>& stations, const std::vector<Material>& materials, int nharm_,
               double theta_, double T_offset_)
    : HarmonicModel(nharm_, theta_, T_offset_), st(stations), mats(materials) {
    if (nharm > 1) fail("level 1 has the harmonics 0 and 1 only");
    if (st.empty()) fail("level 1 needs at least one station");
    nrot = int(st.size());
    const int n = nrot;
    x.resize(n), L.resize(n), A.resize(n), I.resize(n), R.resize(n), Ri.resize(n);
    c2.resize(n), cg.resize(n), cm.resize(n), phi_bore.resize(n);
    materials_constant = true;
    for (int i = 0; i < n; ++i) {
        const Station& s = st[i];
        if (s.material < 0 || s.material >= int(mats.size())) fail("a station refers to a material that is not given");
        if (!(s.x1 > s.x0) || !(s.R > 0.0) || !(s.Ri >= 0.0) || !(s.Ri < s.R) || !(s.A > 0.0) || !(s.I > 0.0))
            fail("a station needs x1 > x0, an outer radius above the bore radius, and a positive area and second "
                 "moment of area");
        x(i) = s.xc(), L(i) = s.L(), A(i) = s.A, I(i) = s.I, R(i) = s.R, Ri(i) = s.Ri;
        s.shape(c2(i), cg(i), cm(i), phi_bore(i));
        materials_constant = materials_constant && mats[s.material].constant();
    }
}

std::vector<Station> Level1::from_radii(const std::vector<double>& xs, const std::vector<double>& ro,
                                        const std::vector<double>& ri, double h, int material) {
    if (xs.size() < 2 || ro.size() + 1 != xs.size() || ri.size() != ro.size())
        fail("stepped shaft: one outer and one bore radius per interval");
    std::vector<Station> out;
    for (size_t k = 0; k + 1 < xs.size(); ++k) {
        const double a = xs[k], b = xs[k + 1];
        const int n = std::max(1, int(std::ceil((b - a) / h - 1e-9)));
        for (int j = 0; j < n; ++j) {
            Station s;
            s.x0 = a + (b - a) * j / n;
            s.x1 = a + (b - a) * (j + 1) / n;
            s.A = PI * (ro[k] * ro[k] - ri[k] * ri[k]);
            s.I = PI / 4 * (std::pow(ro[k], 4) - std::pow(ri[k], 4));
            s.R = ro[k];
            s.Ri = ri[k];
            s.material = material;
            out.push_back(s);
        }
    }
    return out;
}

void Level1::volume_matrices(const Vec& T0, std::vector<SpMat>& Cs, std::vector<SpMat>& Ks) {
    const int n = nrot;
    Vec k(n), rc(n);
    for (int i = 0; i < n; ++i) {
        const Material& m = mats[st[i].material];
        k(i) = m.k(T0(i));
        rc(i) = m.rho * m.cp(T0(i));
    }
    std::vector<char> contig(std::max(n - 1, 0));
    for (int i = 0; i + 1 < n; ++i) contig[i] = std::fabs(st[i + 1].x0 - st[i].x1) < 1e-9;
    auto diagonal = [n](const Vec& d) {
        SpMat m(n, n);
        std::vector<Trip> tr;
        for (int i = 0; i < n; ++i) tr.emplace_back(i, i, d(i));
        m.setFromTriplets(tr.begin(), tr.end());
        return m;
    };
    auto tridiagonal = [n](const Vec& d, const Vec& off) {
        SpMat m(n, n);
        std::vector<Trip> tr;
        for (int i = 0; i < n; ++i) tr.emplace_back(i, i, d(i));
        for (int i = 0; i + 1 < n; ++i) {
            tr.emplace_back(i + 1, i, off(i));
            tr.emplace_back(i, i + 1, off(i));
        }
        m.setFromTriplets(tr.begin(), tr.end());
        return m;
    };
    Cs.clear();
    Ks.clear();
    // axial conductances between neighbors (the two half cells in series)
    const Vec C0 = (rc.array() * A.array() * L.array() / PI).matrix();
    const Vec r0 = (L.array() / (2.0 * k.array() * A.array())).matrix();
    Vec G0 = Vec::Zero(std::max(n - 1, 0)), d0 = Vec::Zero(n);
    for (int i = 0; i + 1 < n; ++i) G0(i) = contig[i] ? 1.0 / (r0(i) + r0(i + 1)) / PI : 0.0;
    for (int i = 0; i < n; ++i) d0(i) = (i + 1 < n ? G0(i) : 0.0) + (i > 0 ? G0(i - 1) : 0.0);
    Cs.push_back(diagonal(C0));
    Ks.push_back(tridiagonal(d0, -G0));
    if (nharm >= 1) {
        const Vec C1 = (rc.array() * c2.array() * L.array()).matrix();
        const Vec r1 = (L.array() / (2.0 * k.array() * PI * c2.array() * R.array() * R.array())).matrix();
        Vec Gg = Vec::Zero(std::max(n - 1, 0)), d1(n), off(std::max(n - 1, 0));  // on g = T1 / R
        for (int i = 0; i + 1 < n; ++i) Gg(i) = (contig[i] ? 1.0 / (r1(i) + r1(i + 1)) : 0.0) / PI;
        for (int i = 0; i < n; ++i) {
            const double d = (i + 1 < n ? Gg(i) : 0.0) + (i > 0 ? Gg(i - 1) : 0.0);
            d1(i) = d / (R(i) * R(i)) + k(i) * cg(i) * L(i);
        }
        for (int i = 0; i + 1 < n; ++i) off(i) = -Gg(i) / (R(i) * R(i + 1));
        Cs.push_back(diagonal(C1));
        Ks.push_back(tridiagonal(d1, off));
    }
}

void Level1::film_surface(const Film& film, SpMat& B, Vec& b, std::vector<Vec>& S) {
    const Where& w = film.where;
    const int n = nrot;
    b = Vec::Zero(n);
    Vec s1 = Vec::Ones(n);
    if (w.surface == Where::OUTER || w.surface == Where::BORE) {
        for (int i = 0; i < n; ++i) {
            const double ov = std::max(0.0, std::min(st[i].x1, w.x1) - std::max(st[i].x0, w.x0));
            if (ov <= 0.0) continue;
            if (w.surface == Where::OUTER) {
                b(i) = st[i].R * ov;
            } else {
                b(i) = st[i].Ri * ov;
                s1(i) = phi_bore(i);
            }
        }
    } else if (w.surface == Where::FACE) {
        // annular step face at x between the radii ra < rb, attached to the cell with the larger outer radius next to
        // it; shape factor of the first harmonic from int psi0 psi1 r dr / int psi0^2 r dr
        std::vector<int> cand;
        for (int i = 0; i < n; ++i)
            if (std::fabs(st[i].x0 - w.x) < 1e-9 || std::fabs(st[i].x1 - w.x) < 1e-9) cand.push_back(i);
        if (cand.empty()) fail("film '" + film.name + "': no station limit at the position of the face");
        int i = cand[0];
        double rmin = st[cand[0]].R;
        for (int j : cand) {
            if (st[j].R > st[i].R) i = j;
            rmin = std::min(rmin, st[j].R);
        }
        const double ra = std::isnan(w.ra) ? rmin : w.ra;
        const double rb = std::isnan(w.rb) ? st[i].R : w.rb;
        if (!(rb > ra)) fail("film '" + film.name + "': the face has no area (no step of the outer radius there)");
        b(i) = 0.5 * (rb * rb - ra * ra);
        s1(i) = 2.0 * (std::pow(rb, 3) - std::pow(ra, 3)) / (3.0 * st[i].R * (rb * rb - ra * ra));
    } else {
        fail("film '" + film.name + "': a film of level 1 acts on the outer surface, on the bore or on a step face");
    }
    B.resize(n, n);
    std::vector<Trip> tr;
    for (int i = 0; i < n; ++i)
        if (b(i) != 0.0) tr.emplace_back(i, i, b(i));
    B.setFromTriplets(tr.begin(), tr.end());
    S.clear();
    S.push_back(Vec::Ones(n));
    if (nh() > 1) S.push_back(s1);
}

Vec Level1::adjust_film(const Film& film, const Vec& h, const Vec& T0) {
    if (film.where.surface != Where::FACE) return h;
    const Vec& b = surf(size_t(&film - &films[0])).b;
    int i = 0;
    b.maxCoeff(&i);
    const double k = mats[st[i].material].k(T0(i));
    return h / (1.0 + h(0) * 0.5 * st[i].L() / k);
}

Vec Level1::top_bottom(const Vec& uu) const {
    if (nharm < 1) return Vec::Zero(nrot);
    return 2.0 * uu.segment(nrot, nrot);
}

Vec Level1::curvature(const Vec& uu, const std::function<double(double)>& r_cut) const {
    const int n = nrot;
    Vec kap(n);
    for (int i = 0; i < n; ++i) {
        const Station& s = st[i];
        const double T0 = uu(i), T1 = nharm >= 1 ? uu(n + i) : 0.0;
        const double al = mats[s.material].alpha(T0);
        double ratio = PI * cm(i) / I(i);
        if (r_cut) {
            const double rc = r_cut(s.xc());
            if (!std::isnan(rc) && rc < s.R && rc > s.Ri) {
                const double N = s.R + s.Ri * s.Ri / s.R;
                const double rc4 = std::pow(rc, 4), Ri4 = std::pow(s.Ri, 4);
                const double cmc = ((rc4 - Ri4) / 4 + s.Ri * s.Ri * (rc * rc - s.Ri * s.Ri) / 2) / N;
                ratio = cmc / ((rc4 - Ri4) / 4);
            }
        }
        kap(i) = -al * T1 * ratio;
    }
    return kap;
}

}  // namespace thermal
}  // namespace rd
