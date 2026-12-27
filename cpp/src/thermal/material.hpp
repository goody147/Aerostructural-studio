/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * material.hpp - thermal material data and the properties of air for the thermal model of a rotor at rest.
 *
 * A property of a solid is a number or a table of (temperature, value) pairs, interpolated linearly and constant
 * outside the table. The temperature unit of a model is free; the offset of the model converts it to kelvin where an
 * absolute temperature is needed (radiation, air properties).
 */
#pragma once

#include <cctype>
#include <cmath>
#include <initializer_list>
#include <stdexcept>
#include <string>
#include <vector>

namespace rd {
namespace thermal {

const double SIGMA = 5.670374419e-8;  // Stefan-Boltzmann constant, W/m^2 K^4
const double T_ZERO = 273.15;
const double G0 = 9.80665;
const double PI = 3.141592653589793238463;

// linear interpolation in a table with increasing xs, constant outside (one entry: that value)
inline double interp(double x, const std::vector<double>& xs, const std::vector<double>& ys) {
    const size_t n = xs.size();
    if (n == 0) throw std::runtime_error("interpolation in an empty table");
    if (n == 1 || x <= xs[0]) return ys[0];
    if (x >= xs[n - 1]) return ys[n - 1];
    size_t lo = 0, hi = n - 1;  // xs[lo] <= x < xs[hi]
    while (hi - lo > 1) {
        const size_t mid = (lo + hi) / 2;
        if (xs[mid] <= x)
            lo = mid;
        else
            hi = mid;
    }
    if (xs[lo] == x) return ys[lo];
    const double slope = (ys[lo + 1] - ys[lo]) / (xs[lo + 1] - xs[lo]);
    return slope * (x - xs[lo]) + ys[lo];
}

// a property: constant (table empty) or tabulated against temperature
struct Prop {
    double value = 0.0;
    std::vector<double> T, v;
    Prop() = default;
    Prop(double c) : value(c) {}  // NOLINT: a number is a constant property
    Prop(std::vector<double> temps, std::vector<double> vals) : T(std::move(temps)), v(std::move(vals)) {
        if (T.size() != v.size() || T.empty()) throw std::runtime_error("property table: one value per temperature");
        for (size_t i = 0; i + 1 < T.size(); ++i)
            if (!(T[i] < T[i + 1])) throw std::runtime_error("property table: the temperatures must increase");
    }
    bool constant() const { return T.empty(); }
    double operator()(double temp) const { return constant() ? value : interp(temp, T, v); }
};

struct Material;
// Rounded handbook values of a class of materials from 20 to 600 deg C (400 deg C for TI64), not the data of one
// alloy: STEEL (low-alloy steel), IN718 (nickel alloy 718), TI64 (Ti-6Al-4V), ALUMINUM (wrought alloy). The
// temperatures of the tables are in deg C. Returns false for another name.
bool class_material(const std::string& cls, Material& m);
// class of a structural material: by its name (steel, stainless, st, fe; titan, ti, ti64, ti6al4v; inconel, nickel,
// in718, in, ni, in713, in713c; alu, al), else by its modulus (below 90 GPa ALUMINUM, below 150 GPa TI64) and its
// density (from 8100 kg/m^3 IN718), else STEEL
std::string material_class(const std::string& name, double E, double rho);

// conductivity k [W/m K], density rho [kg/m^3], specific heat cp [J/kg K], mean coefficient of expansion alpha [1/K],
// Young's modulus E [Pa] (only its variation over a section enters the bow), emissivity eps of the surface (the value
// that a film region of the rotor takes when it gives none)
struct Material {
    std::string name;
    Prop k, cp, alpha = 1.2e-5, E = 2.0e11;
    double rho = 0.0;
    double eps = 0.8;
    // true if the conduction and capacity matrices do not depend on the temperature
    bool constant() const { return k.constant() && cp.constant(); }
};

// Dry air as an ideal gas: Sutherland laws for the viscosity and the conductivity and a polynomial for the specific
// heat (250 to 1200 K). Temperatures in kelvin.
inline bool class_material(const std::string& cls, Material& m) {
    typedef std::vector<double> V;
    const V T4 = {20.0, 200.0, 400.0, 600.0}, T3 = {20.0, 200.0, 400.0};
    if (cls == "STEEL") {
        m.k = Prop(T4, V{45.0, 42.0, 37.0, 32.0});
        m.rho = 7850.0;
        m.cp = Prop(T4, V{460.0, 520.0, 600.0, 720.0});
        m.alpha = Prop(T4, V{1.15e-5, 1.25e-5, 1.35e-5, 1.42e-5});
        m.E = Prop(T4, V{2.10e11, 2.00e11, 1.85e11, 1.65e11});
        m.eps = 0.8;
    } else if (cls == "IN718") {
        m.k = Prop(T4, V{11.4, 14.0, 17.0, 20.5});
        m.rho = 8200.0;
        m.cp = Prop(T4, V{435.0, 470.0, 500.0, 540.0});
        m.alpha = Prop(T4, V{1.28e-5, 1.33e-5, 1.40e-5, 1.46e-5});
        m.E = Prop(T4, V{2.00e11, 1.92e11, 1.80e11, 1.68e11});
        m.eps = 0.5;
    } else if (cls == "TI64") {
        m.k = Prop(T3, V{6.7, 8.8, 11.5});
        m.rho = 4430.0;
        m.cp = Prop(T3, V{530.0, 580.0, 630.0});
        m.alpha = Prop(T3, V{8.8e-6, 9.2e-6, 9.7e-6});
        m.E = Prop(T3, V{1.14e11, 1.04e11, 0.94e11});
        m.eps = 0.4;
    } else if (cls == "ALUMINUM") {
        m.k = Prop(160.0);
        m.rho = 2700.0;
        m.cp = Prop(900.0);
        m.alpha = Prop(2.3e-5);
        m.E = Prop(7.0e10);
        m.eps = 0.1;
    } else {
        return false;
    }
    return true;
}

inline std::string material_class(const std::string& name, double E, double rho) {
    std::string low;
    for (char c : name) low += char(std::tolower(static_cast<unsigned char>(c)));
    std::vector<std::string> tokens;
    std::string cur;
    for (char c : low + " ") {
        if (std::isalnum(static_cast<unsigned char>(c))) {
            cur += c;
        } else if (!cur.empty()) {
            tokens.push_back(cur);
            cur.clear();
        }
    }
    auto has = [&](const char* s) { return low.find(s) != std::string::npos; };
    auto token = [&](std::initializer_list<const char*> list) {
        for (const char* s : list)
            for (const std::string& t : tokens)
                if (t == s) return true;
        return false;
    };
    if (has("steel") || has("stainless") || token({"st", "fe"})) return "STEEL";
    if (has("titan") || token({"ti", "ti64", "ti6al4v"})) return "TI64";
    if (has("inconel") || has("nickel") || has("in718") || token({"in", "ni", "in713", "in713c"})) return "IN718";
    if (has("alu") || token({"al", "alu"})) return "ALUMINUM";
    if (E > 0.0 && E < 9.0e10) return "ALUMINUM";
    if (E > 0.0 && E < 1.5e11) return "TI64";
    if (rho >= 8100.0) return "IN718";
    return "STEEL";
}

struct Air {
    double p = 101325.0, R = 287.05;
    struct Props {
        double rho, mu, k, cp, nu, alpha, Pr, beta;
    };
    double rho(double T) const { return p / (R * T); }
    static double mu(double T) { return 1.716e-5 * std::pow(T / 273.15, 1.5) * (273.15 + 110.4) / (T + 110.4); }
    static double k(double T) { return 0.02414 * std::pow(T / 273.15, 1.5) * (273.15 + 194.0) / (T + 194.0); }
    static double cp(double T) { return 1002.5 + 275.0e-6 * std::pow(T - 200.0, 2); }
    Props props(double T) const {
        Props q;
        q.rho = rho(T);
        q.mu = mu(T);
        q.k = k(T);
        q.cp = cp(T);
        q.nu = q.mu / q.rho;
        q.alpha = q.k / (q.rho * q.cp);
        q.Pr = q.mu * q.cp / q.k;
        q.beta = 1.0 / T;
        return q;
    }
    // Rayleigh number g beta |dT| L^3 / (nu alpha) with the properties at the film temperature
    double rayleigh(double dT, double L, double T_film, Props& q, double g = G0) const {
        q = props(T_film);
        return g * q.beta * std::fabs(dT) * std::pow(L, 3) / (q.nu * q.alpha);
    }
};

}  // namespace thermal
}  // namespace rd
