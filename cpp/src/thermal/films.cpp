/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * films.cpp - film laws of the thermal model (films.hpp).
 */
#include "thermal/films.hpp"

#include <cmath>
#include <memory>
#include <stdexcept>

namespace rd {
namespace thermal {
namespace films {

namespace {
[[noreturn]] void fail(const std::string& msg) { throw std::runtime_error("thermal model: " + msg); }
}  // namespace

Vec Shape::harmonics(int nharm) const {
    if (direct) {
        Vec s = Vec::Zero(nharm + 1);
        s(0) = 1.0;
        if (nharm >= 1) s(1) = h1h0;
        return s;
    }
    return cor::film_harmonics(1.0, distribution, ratio, nharm);
}

// ------------------------------------------------------------------------------------------------- still air
CtxFn cylinder_free(const StillAir& o, int nharm) {
    const bool local = !o.shape.direct && o.shape.distribution == cor::KG1980;
    Vec shape;
    if (o.shape.direct) {  // two harmonics whatever the model has
        shape.resize(2);
        shape << 1.0, o.shape.h1h0;
    } else if (!local) {
        shape = o.shape.harmonics(nharm);
    }
    return [o, nharm, local, shape](const FilmCtx& ctx) -> Vec {
        const double Tw = ctx.state->K(ctx.T_surf), Ti = ctx.state->K(ctx.T_sink);
        cor::CylinderInfo info;
        const double hm = cor::cylinder_h(Tw, Ti, o.D, o.air, o.correlation, &info);
        if (local) return o.scale * hm * cor::kg1980_harmonics(info.Ra, nharm);
        return o.scale * hm * shape;
    };
}

Names add_still_air(HarmonicModel& model, const std::string& name, const Where& where, const StillAir& o) {
    if (!(o.D > 0.0)) fail("still air '" + name + "': the diameter must be positive");
    Names out;
    Film f;
    f.name = name + "_conv";
    f.where = where;
    f.h_fn = cylinder_free(o, model.nharm);
    f.sink = Vec::Constant(1, o.T_amb);
    model.add_film(f);
    out.film = f.name;
    if (o.eps > 0.0) {
        Film r;
        r.name = name + "_rad";
        r.where = where;
        r.sink = Vec::Constant(1, o.T_amb);
        r.rad_F = o.eps;
        model.add_film(r);
        out.rad_film = r.name;
    }
    return out;
}

// ------------------------------------------------------------------------------------------------- gas node
Names add_annulus(HarmonicModel& model, const std::string& name, const Where& where, const Annulus& o) {
    if (!(o.Do > o.Di) || !(o.Di > 0.0) || !(o.length > 0.0))
        fail("annulus '" + name + "': the casing diameter must exceed the rotor diameter, and the length be positive");
    Names out;
    out.gas = name + "_GAS";
    out.casing = name + "_CAS";
    out.ambient = name + "_AMB";
    out.film = name + "_conv";
    model.add_node(out.gas, o.gas_C, o.T_casing);
    model.add_node(out.casing, o.casing_C, o.T_casing);
    model.add_fixed_node(out.ambient, o.T_amb);
    const Vec shape = o.shape.harmonics(model.nharm);
    const std::string fname = out.film, cas = out.casing;
    const Annulus p = o;
    auto films_now = [p, fname, cas](const State& st) {
        return cor::annulus_films(st.K(st.surface(fname)), st.K(st.node(cas)), p.Di, p.Do, p.air, G0,
                                  p.outer_pr_factor);
    };
    Film f;
    f.name = fname;
    f.where = where;
    f.h_fn = [films_now, shape](const FilmCtx& ctx) -> Vec { return films_now(*ctx.state).h_i * shape; };
    f.sink_node = out.gas;
    if (o.strat != 0.0)
        f.sink_harm_fn = [p, cas](const FilmCtx& ctx) -> Vec {
            return Vec::Constant(1, p.strat * (ctx.T_surf - ctx.state->node(cas)));
        };
    model.add_film(f);
    model.add_link(out.gas, out.casing, [films_now, p](const State& st) {
        return films_now(st).h_o * PI * p.Do * p.length;
    });
    model.add_link(out.casing, out.ambient, o.h_amb * PI * (o.Do_ext != 0.0 ? o.Do_ext : o.Do) * o.length);
    if (o.eps_i > 0.0) {
        Film r;
        r.name = name + "_rad";
        r.where = where;
        r.sink_node = out.casing;
        r.rad_F = cor::concentric_exchange(o.eps_i, o.eps_o, o.Di, o.Do);
        model.add_film(r);
        out.rad_film = r.name;
    }
    return out;
}

// ------------------------------------------------------------------------------------------------- cavity
void add_cavity_radiation(HarmonicModel& model, const std::string& name, const Where& where, double eps) {
    const int nh = model.nharm;
    Vec F = Vec::Zero(nh + 1);
    for (int n = 1; n <= nh; ++n) F(n) = cor::cavity_mode_factor(eps, n);
    Film f;
    f.name = name;
    f.where = where;
    f.sink = Vec::Zero(1);
    f.h_self_fn = [F](const FilmCtx& ctx) -> Vec { return 4.0 * SIGMA * std::pow(ctx.state->K(ctx.T_surf), 3) * F; };
    model.add_film(f);
}

// ------------------------------------------------------------------------------------------------- casing ring
void EndFaces::view_factors(double Di, double Do, double ring_length) {
    const double L = length > 0.0 ? length : ring_length;
    F_io = Do / Di * cor::howell_cylinder_to_coaxial(Di, Do, L);
    F_oo = cor::howell_outer_to_itself(Di, Do, L);
}

Names add_annulus_ring(HarmonicModel& model, const std::string& name, const Where& where, const AnnulusRing& o) {
    if (!(o.Do > o.Di) || !(o.Di > 0.0) || !(o.length > 0.0))
        fail("annulus '" + name + "': the casing diameter must exceed the rotor diameter, and the length be positive");
    Names out;
    const int nh = model.nharm;
    out.casing = name + "_CAS";
    out.ambient = name + "_AMB";
    out.film = name + "_conv";
    const std::string zero = name + "_ZERO";
    model.add_node(out.casing, o.casing_C, o.T_casing);
    model.add_fixed_node(out.ambient, o.T_amb);
    std::map<int, std::string> snodes;
    if (nh >= 1) {
        out.casing1 = name + "_CAS1";
        model.add_node(out.casing1, o.casing_C, 0.0, 1);
        model.add_fixed_node(zero, 0.0);
        snodes[1] = out.casing1;
    }
    const Vec shape = o.shape.harmonics(nh);
    const double draft = o.draft;
    const cor::DraftWeight dw = o.draft_weight;
    // harmonics of the part exchanged with the casing and of the part exchanged with the ambient air
    const Vec sh_cas = cor::cos_harmonics(
        [&](double th) { return cor::eval_harmonics(shape, th) * (1.0 - draft * cor::draft_weight(dw, th)); }, nh);
    const Vec sh_amb = cor::cos_harmonics(
        [&](double th) { return cor::eval_harmonics(shape, th) * draft * cor::draft_weight(dw, th); }, nh);
    const std::string fname = out.film, cas = out.casing;
    const AnnulusRing p = o;
    auto U0 = [p, fname, cas](const State& st) {
        const double Tr = st.K(st.surface(fname)), Tc = st.K(st.node(cas));
        const cor::AnnulusFilms r = cor::annulus_films(Tr, Tc, p.Di, p.Do, p.air, G0, p.outer_pr_factor);
        if (std::fabs(Tr - Tc) < 1e-9) return p.scale * r.h_i * r.h_o * p.Do / (r.h_i * p.Di + r.h_o * p.Do);
        return p.scale * r.q_lin / (PI * p.Di * (Tr - Tc));
    };
    Film f;
    f.name = fname;
    f.where = where;
    f.h_fn = [U0, sh_cas](const FilmCtx& ctx) -> Vec { return U0(*ctx.state) * sh_cas; };
    f.sink_node = out.casing;
    f.sink_nodes = snodes;
    if (nh >= 1 && o.outer_o1 != 0.0) f.sink_dist[1] = o.outer_o1;
    model.add_film(f);
    if (draft != 0.0) {
        Film d;
        d.name = name + "_draft";
        d.where = where;
        d.h_fn = [U0, sh_amb, p](const FilmCtx& ctx) -> Vec {
            if (std::isnan(p.draft_gain)) {  // lower sector in ambient air: coefficient of an isolated cylinder
                const double hm = cor::cylinder_h(ctx.state->K(ctx.T_surf), ctx.state->K(ctx.T_sink), p.Di, p.air,
                                                  cor::KUEHN_GOLDSTEIN);
                return p.scale * hm * sh_amb;
            }
            return p.draft_gain * U0(*ctx.state) * sh_amb;
        };
        d.sink_node = out.ambient;
        model.add_film(d);
        out.draft_film = d.name;
    }
    const double A_ext = PI * (o.Do_ext != 0.0 ? o.Do_ext : o.Do) * o.length;
    const double g_ring = PI * o.casing_kt * o.length / (0.5 * o.Do);
    model.add_link(out.casing, out.ambient, o.h_amb * A_ext);
    if (nh >= 1) {
        model.add_link(out.casing1, zero, g_ring + 0.5 * o.h_amb * A_ext);
        if (o.ext_h1h0 != 0.0)
            model.add_source(out.casing1, out.casing, out.ambient, -o.ext_h1h0 * 0.5 * o.h_amb * A_ext);
    }
    if (o.end_faces.on && !(o.eps_i > 0.0))
        fail("annulus '" + name + "': end faces need a rotor emissivity above zero");
    if (o.eps_i > 0.0) {
        double F_io;
        if (!o.end_faces.on) {
            F_io = cor::concentric_exchange(o.eps_i, o.eps_o, o.Di, o.Do);
        } else {
            const EndFaces& ef = o.end_faces;
            const double L_enc = ef.length != 0.0 ? ef.length : o.length;
            const cor::EndExchange ex =
                cor::annulus_end_exchange(o.eps_i, o.eps_o, ef.eps, o.Di, o.Do, L_enc, ef.F_io, ef.F_oo);
            F_io = ex.io;
            const double A_rot = PI * o.Di * o.length;  // rotor area of this ring
            const double A_end = 0.5 * PI * (o.Do * o.Do - o.Di * o.Di) * o.length / L_enc;
            out.end_node = name + "_END";
            out.end_film = name + "_endrad";
            model.add_node(out.end_node, ef.C, o.T_casing);
            Film e;
            e.name = out.end_film;
            e.where = where;
            e.sink_node = out.end_node;
            e.rad_F = ex.ie;
            model.add_film(e);
            model.add_link(out.casing, out.end_node, 0.0, ex.oe * A_rot);
            model.add_link(out.end_node, out.ambient, ef.U * A_end);
        }
        Film r;
        r.name = name + "_rad";
        r.where = where;
        r.sink_node = out.casing;
        r.rad_F = F_io;
        r.sink_nodes = snodes;
        model.add_film(r);
        out.rad_film = r.name;
    }
    return out;
}

// ------------------------------------------------------------------------------------------------- lining
Names add_lining(HarmonicModel& model, const std::string& name, const Where& where, const Lining& o) {
    const int n = o.n_cells;
    if (n < 1 || !(o.k > 0.0) || !(o.thickness > 0.0) || !(o.rho_c >= 0.0))
        fail("lining '" + name + "': conductivity, thickness and the number of cells must be positive");
    const double h_half = 2.0 * o.k * n / o.thickness;  // W/m^2 K between a face and the next cell center
    double f0, f1;
    if (o.adiabatic) {
        if (std::isnan(o.T_wall)) fail("lining '" + name + "': an adiabatic far face needs the wall temperature");
        f0 = o.T_wall;
        f1 = 0.0;
    } else {
        f0 = o.Ti0;
        f1 = o.Ti1;
    }
    const double Tw = std::isnan(o.T_wall) ? f0 : o.T_wall;
    const int nh = model.nharm;
    Names out;
    for (int j = 0; j < n; ++j) out.cells0.push_back(name + "_L0_" + std::to_string(j));
    if (nh >= 1)
        for (int j = 0; j < n; ++j) out.cells1.push_back(name + "_L1_" + std::to_string(j));
    out.film = name + "_lining";
    Film f;
    f.name = out.film;
    f.where = where;
    f.h = Vec::Constant(1, h_half);
    f.sink_node = out.cells0[0];
    if (nh >= 1) f.sink_nodes[1] = out.cells1[0];
    model.add_film(f);
    double area = o.area;
    if (area == 0.0) {
        SpMat B;
        Vec b;
        std::vector<Vec> S;
        model.film_surface(model.films.back(), B, b, S);
        area = 2.0 * PI * b.sum();
    }
    out.area = area;
    const double Cc = o.rho_c * o.thickness / n * area;  // J/K per cell
    const double Gc = o.k * n / o.thickness * area;      // W/K between neighboring cell centers
    for (int j = 0; j < n; ++j) model.add_node(out.cells0[j], Cc, Tw + (f0 - Tw) * (j + 0.5) / n);
    for (int j = 0; j + 1 < n; ++j) model.add_link(out.cells0[j], out.cells0[j + 1], Gc);
    if (!o.adiabatic) {
        out.interior0 = name + "_INT";
        model.add_fixed_node(out.interior0, o.Ti0);
        model.add_link(out.cells0[n - 1], out.interior0, 2.0 * Gc);
    }
    if (nh >= 1) {
        for (int j = 0; j < n; ++j) model.add_node(out.cells1[j], Cc, f1 * (j + 0.5) / n, 1);
        // a link between nodes of a harmonic has half the conductance
        for (int j = 0; j + 1 < n; ++j) model.add_link(out.cells1[j], out.cells1[j + 1], 0.5 * Gc);
        if (!o.adiabatic) {
            out.interior1 = name + "_INT1";
            model.add_fixed_node(out.interior1, o.Ti1, 1);
            model.add_link(out.cells1[n - 1], out.interior1, Gc);
        }
    }
    return out;
}

}  // namespace films
}  // namespace thermal
}  // namespace rd
