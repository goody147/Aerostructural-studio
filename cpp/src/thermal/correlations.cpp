/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * correlations.cpp - natural-convection correlations and radiation factors (correlations.hpp).
 */
#include "thermal/correlations.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace rd {
namespace thermal {
namespace cor {

namespace {

// Kuehn and Goldstein (1980), Table 1: local Nusselt number of an isothermal horizontal cylinder, Pr = 0.7, at 0, 30,
// ..., 180 degrees from the lowest point
const std::vector<double> KG1980_RA = {1e0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7};
const std::vector<std::vector<double>> KG1980_NU = {
    {1.41, 1.37, 1.25, 1.08, 0.87, 0.68, 0.56},        {1.83, 1.79, 1.67, 1.47, 1.21, 0.94, 0.81},
    {2.71, 2.66, 2.51, 2.23, 1.80, 1.27, 0.97},        {3.89, 3.85, 3.72, 3.45, 2.93, 2.01, 1.22},
    {6.24, 6.19, 6.01, 5.64, 4.82, 3.14, 1.46},        {10.15, 10.03, 9.65, 9.02, 7.91, 5.29, 1.72},
    {16.99, 16.78, 16.18, 15.19, 13.60, 9.38, 2.12},   {29.41, 29.02, 27.95, 26.20, 23.46, 16.48, 2.51}};
// Kuehn and Goldstein (1976), Table 2: local equivalent conductivity on the inner and the outer cylinder of the
// annulus, Pr = 0.7, gap width / Di = 0.8, at 0, 30, ..., 180 degrees from the top
const std::vector<double> KG1976_RAL = {1e2, 1e3, 3e3, 6e3, 1e4, 2e4, 3e4, 5e4, 7e4};
const std::vector<std::vector<double>> KG1976_INNER = {
    {0.95, 0.96, 0.98, 1.00, 1.02, 1.04, 1.05}, {0.57, 0.67, 0.90, 1.14, 1.32, 1.44, 1.47},
    {0.32, 0.61, 1.10, 1.58, 1.88, 2.04, 2.10}, {0.33, 0.74, 1.38, 2.00, 2.34, 2.50, 2.56},
    {0.37, 0.90, 1.64, 2.33, 2.70, 2.85, 2.90}, {0.44, 1.18, 2.01, 2.73, 3.21, 3.34, 3.41},
    {0.48, 1.41, 2.25, 2.95, 3.52, 3.66, 3.79}, {0.53, 1.68, 2.58, 3.28, 3.97, 4.15, 4.32},
    {0.56, 1.84, 2.82, 3.57, 4.32, 4.56, 4.76}};
const std::vector<std::vector<double>> KG1976_OUTER = {
    {1.06, 1.05, 1.03, 1.00, 0.97, 0.95, 0.94},  {1.78, 1.64, 1.33, 1.00, 0.75, 0.61, 0.57},
    {3.19, 2.72, 1.91, 1.11, 0.59, 0.35, 0.28},  {4.38, 3.52, 2.41, 1.33, 0.60, 0.27, 0.18},
    {5.35, 4.10, 2.72, 1.54, 0.68, 0.26, 0.14},  {7.02, 4.87, 3.04, 1.86, 0.82, 0.24, 0.13},
    {8.42, 5.25, 3.21, 2.05, 0.92, 0.24, 0.13},  {10.77, 5.57, 3.45, 2.28, 1.10, 0.26, 0.12},
    {12.91, 5.77, 3.65, 2.43, 1.19, 0.21, 0.12}};

Vec table_harmonics(double x, const std::vector<double>& xs, const std::vector<std::vector<double>>& rows, int nharm,
                    bool from_lowest) {
    const double lx = std::log10(std::min(std::max(x, xs.front()), xs.back()));
    std::vector<double> lxs;
    for (double v : xs) lxs.push_back(std::log10(v));
    std::vector<Vec> hs;
    for (const std::vector<double>& r : rows) {
        std::vector<double> s = r;
        if (from_lowest) std::reverse(s.begin(), s.end());
        Vec a = samples_to_harmonics(s, nharm);
        hs.push_back(a / a(0));
    }
    Vec out(nharm + 1);
    std::vector<double> col(rows.size());
    for (int n = 0; n <= nharm; ++n) {
        for (size_t i = 0; i < rows.size(); ++i) col[i] = hs[i](n);
        out(n) = interp(lx, lxs, col);
    }
    return out;
}

double kg_pr_outer(double Pr) {
    return std::pow(std::pow(1.0 + 0.6 / std::pow(Pr, 0.7), -5) + std::pow(0.4 + 2.6 * std::pow(Pr, 0.7), -5), -0.2);
}

// thin-layer Nusselt number from the conduction-layer form of the inner and of the outer wall
double kg_layer_inner(double nu_conv_i) { return 2.0 / (std::exp(2.0 / nu_conv_i) - 1.0); }
double kg_layer_outer(double nu_conv_o) { return 2.0 / (1.0 - std::exp(-2.0 / nu_conv_o)); }

// table of the thin laminar layer form at n + 1 angles from the lowest point, divided by its mean
struct LaminarLayer {
    std::vector<double> phi, f;
    LaminarLayer() {
        const int n = 4000;
        phi.resize(n + 1);
        f.resize(n + 1);
        const double step = PI / n;
        for (int i = 0; i <= n; ++i) phi[i] = i * step + 0.0;
        phi[n] = PI;
        std::vector<double> s13(n + 1);
        for (int i = 0; i <= n; ++i) s13[i] = std::pow(std::sin(phi[i]), 1.0 / 3.0);
        double integ = 0.0;
        f[0] = std::pow(4.0 / 3.0, 0.25);
        for (int i = 1; i <= n; ++i) {
            integ += 0.5 * (s13[i] + s13[i - 1]) * (phi[i] - phi[i - 1]);
            f[i] = s13[i] / std::pow(integ, 0.25);
        }
        f[n] = 0.0;
        double sum = 0.0;
        for (int i = 1; i <= n; ++i) sum += 0.5 * (f[i] + f[i - 1]) * (phi[i] - phi[i - 1]);
        const double mean = sum / PI;
        for (double& v : f) v /= mean;
    }
};

}  // namespace

Vec cos_harmonics(const std::function<double(double)>& fn, int nharm, int nquad) {
    std::vector<double> th(nquad), f(nquad);
    for (int i = 0; i < nquad; ++i) {
        th[i] = (i + 0.5) * PI / nquad;
        f[i] = fn(th[i]);
    }
    Vec a(nharm + 1);
    double s = 0.0;
    for (int i = 0; i < nquad; ++i) s += f[i];
    a(0) = s / nquad;
    for (int n = 1; n <= nharm; ++n) {
        s = 0.0;
        for (int i = 0; i < nquad; ++i) s += f[i] * std::cos(n * th[i]);
        a(n) = 2.0 * (s / nquad);
    }
    return a;
}

double eval_harmonics(const Vec& a, double theta) {
    double s = 0.0;
    for (int n = 0; n < a.size(); ++n) s += a(n) * std::cos(n * theta);
    return s;
}

double angle_from_top(double theta) { return std::fabs(std::atan2(std::sin(theta), std::cos(theta))); }

// ------------------------------------------------------------------------------------------------- cylinder
double churchill_chu(double Ra, double Pr) {
    return std::pow(0.60 + 0.387 * std::pow(Ra, 1.0 / 6.0) /
                               std::pow(1.0 + std::pow(0.559 / Pr, 9.0 / 16.0), 8.0 / 27.0),
                    2);
}

double churchill_chu_laminar(double Ra, double Pr) {
    return 0.36 + 0.518 * std::pow(Ra, 0.25) / std::pow(1.0 + std::pow(0.559 / Pr, 9.0 / 16.0), 4.0 / 9.0);
}

double morgan(double Ra) {
    static const double tab[5][4] = {{1e-10, 1e-2, 0.675, 0.058}, {1e-2, 1e2, 1.02, 0.148}, {1e2, 1e4, 0.850, 0.188},
                                     {1e4, 1e7, 0.480, 0.250},    {1e7, 1e12, 0.125, 0.333}};
    if (Ra >= 1e12) return 0.125 * std::pow(Ra, 0.333);
    for (const auto& r : tab)
        if (Ra >= r[0] && Ra < r[1]) return r[2] * std::pow(Ra, r[3]);
    return 0.0;
}

double cylinder_h(double T_wall, double T_inf, double D, const Air& air, Correlation c, CylinderInfo* info,
                  double g) {
    const double Tf = 0.5 * (T_wall + T_inf);
    Air::Props pr;
    double Ra = air.rayleigh(T_wall - T_inf, D, Tf, pr, g);
    Ra = std::max(Ra, 1e-10);
    double Nu;
    if (c == CHURCHILL_CHU)
        Nu = churchill_chu(Ra, pr.Pr);
    else if (c == KUEHN_GOLDSTEIN)
        Nu = kg_nu_inner(Ra, pr.Pr);
    else
        Nu = morgan(Ra);
    if (info) {
        info->Ra = Ra;
        info->Nu = Nu;
        info->Pr = pr.Pr;
        info->k = pr.k;
    }
    return Nu * pr.k / D;
}

double local_laminar_layer(double theta) {
    static const LaminarLayer tab;
    return interp(PI - angle_from_top(theta), tab.phi, tab.f);
}

double local_piecewise(double theta, double ratio) {
    const double a = angle_from_top(theta);
    const double f = a < PI / 4 ? 1.0 : (a > 3 * PI / 4 ? ratio : 1.0 + (ratio - 1.0) * (a - PI / 4) / (PI / 2));
    return f / (0.5 * (1.0 + ratio));
}

double local_half_sine(double theta, double ratio) {
    const double a = angle_from_top(theta);
    return (1.0 + (ratio - 1.0) * std::sin(0.5 * a)) / (1.0 + (ratio - 1.0) * 2.0 / PI);
}

Vec samples_to_harmonics(const std::vector<double>& f, int nharm) {
    const int N = int(f.size()) - 1;
    if (N < 1) throw std::runtime_error("samples_to_harmonics: at least two samples are required");
    Vec a(N + 1);
    for (int n = 0; n <= N; ++n) {
        double s = 0.0;
        for (int k = 0; k <= N; ++k) s += ((k == 0 || k == N) ? 0.5 : 1.0) * f[k] * std::cos(n * PI * k / N);
        a(n) = (2.0 / N) * s;
    }
    a(0) *= 0.5;
    a(N) *= 0.5;
    Vec out = Vec::Zero(nharm + 1);
    const int m = std::min(nharm, N);
    out.head(m + 1) = a.head(m + 1);
    return out;
}

Vec kg1980_harmonics(double Ra_D, int nharm) { return table_harmonics(Ra_D, KG1980_RA, KG1980_NU, nharm, true); }

Vec kg1976_inner_harmonics(double Ra_L, int nharm, bool outer) {
    return table_harmonics(Ra_L, KG1976_RAL, outer ? KG1976_OUTER : KG1976_INNER, nharm, false);
}

Vec film_harmonics(double h_mean, Distribution d, double ratio, int nharm) {
    Vec a;
    if (d == UNIFORM) {
        a = Vec::Zero(nharm + 1);
        a(0) = 1.0;
    } else if (d == PIECEWISE) {
        a = cos_harmonics([ratio](double t) { return local_piecewise(t, ratio); }, nharm);
    } else if (d == HALF_SINE) {
        a = cos_harmonics([ratio](double t) { return local_half_sine(t, ratio); }, nharm, 2000);
    } else if (d == LAMINAR_LAYER) {
        a = cos_harmonics(local_laminar_layer, nharm, 4000);
    } else {
        throw std::runtime_error("film_harmonics: this distribution depends on the Rayleigh number");
    }
    return h_mean * a / a(0);
}

Recommended recommended_first_harmonic_cylinder() {
    Recommended r;
    r.value = -0.37, r.low = -0.30, r.high = -0.40;
    return r;
}

Recommended recommended_first_harmonic_annulus(double Do_Di, bool stagnant) {
    Recommended r;
    if (stagnant) {
        r.value = -0.60, r.low = -0.55, r.high = -0.70;
        return r;
    }
    const double a[3] = {-0.20, -0.15, -0.28};  // narrow gap: value, weak end, strong end
    const double b[3] = {-0.45, -0.34, -0.60};  // Do / Di = 2.6
    double v[3];
    for (int i = 0; i < 3; ++i) {
        if (Do_Di <= 1.4) {
            v[i] = a[i];
        } else if (Do_Di >= 2.6) {
            v[i] = b[i];
        } else {
            const double s = (Do_Di - 1.4) / 1.2;
            v[i] = a[i] + s * (b[i] - a[i]);
        }
    }
    r.value = v[0], r.low = v[1], r.high = v[2];
    return r;
}

Recommended recommended_deposit_harmonic(double Do_Di) {
    const double s = std::min(1.0, std::max(0.0, (Do_Di - 1.4) / 1.2));
    Recommended r;
    r.value = 1.0, r.low = 0.85, r.high = 1.05 + s * 0.25;
    return r;
}

double draft_weight(DraftWeight w, double theta) {
    if (w == DRAFT_COS) return 0.5 * (1.0 - std::cos(theta));
    const double a = angle_from_top(theta);
    const double v = a / (w == DRAFT_FAHY2023 ? PI / 4 : 0.75 * PI);
    return std::min(std::max(v, 0.0), 1.0);
}

// ------------------------------------------------------------------------------------------------- annulus
double kg_nu_inner(double Ra_Di, double Pr, double* nu_layer) {
    Ra_Di = std::max(Ra_Di, 1e-30);
    const double nu = std::pow(
        std::pow(0.518 * std::pow(Ra_Di, 0.25) * std::pow(1.0 + std::pow(0.559 / Pr, 0.6), -5.0 / 12.0), 15) +
            std::pow(0.1 * std::pow(Ra_Di, 1.0 / 3.0), 15),
        1.0 / 15.0);
    if (nu_layer) *nu_layer = nu;
    return 2.0 / std::log(1.0 + 2.0 / nu);
}

double kg_nu_outer(double Ra_Do, double Pr, bool outer_pr_factor, double* nu_layer) {
    Ra_Do = std::max(Ra_Do, 1e-30);
    const double c = 0.587 * (outer_pr_factor ? kg_pr_outer(Pr) : 1.0);
    const double lam = std::pow(std::pow(2.0 / (1.0 - std::exp(-0.25)), 5.0 / 3.0) +
                                    std::pow(c * std::pow(Ra_Do, 0.25), 5.0 / 3.0),
                                0.6);
    const double nu = std::pow(std::pow(lam, 15) + std::pow(0.1 * std::pow(Ra_Do, 1.0 / 3.0), 15), 1.0 / 15.0);
    if (nu_layer) *nu_layer = nu;
    return -2.0 / std::log(1.0 - 2.0 / nu);
}

KG kuehn_goldstein(double Ra, double Pr, double Do_Di, bool outer_pr_factor, double tol, bool a4_literal) {
    double phi = 0.5;
    for (int it = 0; it < 200; ++it) {
        const double nui = kg_nu_inner(Ra * phi, Pr);
        const double nuo = kg_nu_outer(Ra * (1.0 - phi) * std::pow(Do_Di, 3), Pr, outer_pr_factor);
        const double next = 1.0 / (1.0 + nui / nuo);
        if (std::fabs(next - phi) < tol) {
            phi = next;
            break;
        }
        phi = 0.5 * (phi + next);
    }
    KG r;
    r.phi = phi;
    r.Nu_i = kg_nu_inner(Ra * phi, Pr);
    r.Nu_o = kg_nu_outer(Ra * (1.0 - phi) * std::pow(Do_Di, 3), Pr, outer_pr_factor);
    if (a4_literal)
        r.Nu_conv = 2.0 / std::log((1.0 + 2.0 / r.Nu_i) / (1.0 - 2.0 / r.Nu_o));
    else
        r.Nu_conv = 2.0 / std::log((1.0 + 2.0 / kg_layer_inner(r.Nu_i)) / (1.0 - 2.0 / kg_layer_outer(r.Nu_o)));
    r.Nu_cond = 2.0 / std::log(Do_Di);
    r.Nu = std::pow(std::pow(r.Nu_conv, 15) + std::pow(r.Nu_cond, 15), 1.0 / 15.0);
    r.keq = r.Nu / r.Nu_cond;
    return r;
}

AnnulusFilms annulus_films(double T_i, double T_o, double Di, double Do, const Air& air, double g,
                           bool outer_pr_factor) {
    AnnulusFilms out;
    const double dT = T_i - T_o;
    const double Tm = 0.5 * (T_i + T_o);
    const Air::Props pr = air.props(Tm);
    if (std::fabs(dT) < 1e-9) {
        const double nu_cond = 2.0 / std::log(Do / Di);
        out.h_i = 2 * nu_cond * pr.k / Di;
        out.h_o = 2 * nu_cond * pr.k / Do;
        out.T_b = Tm;
        return out;
    }
    const double Ra = g * pr.beta * std::fabs(dT) * std::pow(Di, 3) / (pr.nu * pr.alpha);
    const KG r = kuehn_goldstein(Ra, pr.Pr, Do / Di, outer_pr_factor);
    out.q_lin = PI * pr.k * r.Nu * dT;
    const double phi = dT > 0 ? r.phi : 1.0 - r.phi;  // the hot wall has the part of the inner wall of the equations
    out.T_b = T_i - phi * dT;
    out.h_i = out.q_lin / (PI * Di * (T_i - out.T_b));
    out.h_o = out.q_lin / (PI * Do * (out.T_b - T_o));
    out.keq = r.keq;
    out.Ra_Di = Ra;
    out.Nu = r.Nu;
    out.Pr = pr.Pr;
    return out;
}

// ------------------------------------------------------------------------------------------------- radiation
double concentric_exchange(double eps_i, double eps_o, double Di, double Do) {
    return 1.0 / (1.0 / eps_i + (Di / Do) * (1.0 / eps_o - 1.0));
}

double cavity_mode_factor(double eps, int n) {
    const double lam = 1.0 / (1.0 - 4.0 * n * n);
    return eps * (1.0 - lam) / (1.0 - (1.0 - eps) * lam);
}

Eigen::MatrixXd exchange_areas(const Vec& A, const Vec& eps, const Eigen::MatrixXd& F) {
    const int n = int(A.size());
    const Eigen::MatrixXd I = Eigen::MatrixXd::Identity(n, n);
    const Eigen::MatrixXd one_minus = (Vec::Ones(n) - eps).asDiagonal();
    const Eigen::MatrixXd M = I - one_minus * F;
    const Eigen::MatrixXd E = eps.asDiagonal();
    const Eigen::MatrixXd G = A.asDiagonal() * (I - F) * M.partialPivLu().solve(E);
    Eigen::MatrixXd S = -G;
    S.diagonal().setZero();
    return 0.5 * (S + S.transpose());
}

EndExchange annulus_end_exchange(double eps_i, double eps_o, double eps_e, double Di, double Do, double length,
                                 double F_io, double F_oo) {
    EndExchange out;
    const double Ai = PI * Di * length, Ao = PI * Do * length, Ae = 2.0 * 0.25 * PI * (Do * Do - Di * Di);
    Eigen::Matrix3d& F = out.F;
    F(0, 1) = F_io;
    F(0, 2) = 1.0 - F_io;
    F(1, 0) = Ai * F_io / Ao;
    F(1, 1) = F_oo;
    F(1, 2) = std::max(0.0, 1.0 - F(1, 0) - F_oo);
    F(2, 0) = Ai * F(0, 2) / Ae;
    F(2, 1) = Ao * F(1, 2) / Ae;
    F(2, 2) = std::max(0.0, 1.0 - F(2, 0) - F(2, 1));
    out.A << Ai, Ao, Ae;
    Vec A(3), eps(3);
    A << Ai, Ao, Ae;
    eps << eps_i, eps_o, eps_e;
    const Eigen::MatrixXd S = exchange_areas(A, eps, F);
    out.io = S(0, 1) / Ai;
    out.ie = S(0, 2) / Ai;
    out.oe = S(1, 2) / Ai;
    return out;
}

double howell_cylinder_to_coaxial(double Di, double Do, double length) {
    const double R = Do / Di, H = length / (0.5 * Di);
    const double A = H * H + R * R - 1.0;
    const double B = H * H - R * R + 1.0;
    return 1.0 / R - (1.0 / (PI * R)) * (std::acos(B / A) -
                                         (1.0 / (2.0 * H)) * (std::sqrt(std::pow(A + 2.0, 2) - std::pow(2.0 * R, 2)) *
                                                                  std::acos(B / (R * A)) +
                                                              B * std::asin(1.0 / R) - PI * A / 2.0));
}

double howell_outer_to_itself(double Di, double Do, double length) {
    const double R = Do / Di, H = length / (0.5 * Di);
    const double s = std::sqrt(4.0 * R * R + H * H) / H;
    return 1.0 - 1.0 / R + 2.0 / (PI * R) * std::atan(2.0 * std::sqrt(R * R - 1.0) / H) -
           H / (2.0 * PI * R) *
               (s * std::asin((4.0 * (R * R - 1.0) + H * H / (R * R) * (R * R - 2.0)) / (H * H + 4.0 * (R * R - 1.0))) -
                std::asin((R * R - 2.0) / (R * R)) + 0.5 * PI * (s - 1.0));
}

// ------------------------------------------------------------------------------------------------- rotor that turns
namespace {
Air::Props air_at(double T, double p) {
    Air air;
    air.p = p;
    return air.props(T);
}
}  // namespace

double free_disk_h(double omega, double r, double T, double p, double factor) {
    const Air::Props a = air_at(T, p);
    const double Re = omega * r * r / a.nu;
    return factor * 0.0151 * std::pow(Re, 0.8) * a.k / r;
}

double rotating_cylinder_h(double omega, double D, double T, double p) {
    const Air::Props a = air_at(T, p);
    const double Re = omega * D * D / a.nu;
    return 0.133 * std::pow(Re, 2.0 / 3.0) * std::pow(a.Pr, 1.0 / 3.0) * a.k / D;
}

double rim_h(double omega, double r, double chord, double T, double p) {
    const Air::Props a = air_at(T, p);
    const double Re = omega * r * chord / a.nu;
    return 0.037 * std::pow(Re, 0.8) * std::pow(a.Pr, 1.0 / 3.0) * a.k / chord;
}

}  // namespace cor
}  // namespace thermal
}  // namespace rd
