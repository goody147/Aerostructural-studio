/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * study.cpp - films of the regions of a thermal deck and the study of the thermal bow (study.hpp).
 */
#include "deck/study.hpp"

#include <algorithm>
#include <cmath>
#include <cstdarg>
#include <cstdio>
#include <mutex>

#include "core/parallel.hpp"
#include "core/sample.hpp"

namespace rd {
namespace deck {

namespace {

const double kPi = thermal::PI;

double limited(double v, double lo, double hi) { return std::min(hi, std::max(lo, v)); }

StudyRange range(double low, double value, double high) {
    StudyRange b;
    b.on = true;
    b.low = low, b.value = value, b.high = high;
    return b;
}

// form of one region in a run of the form `form` of the study
int region_form(const ThermalRegion& r, int form) {
    if (r.situation == ThermalRegion::STILL_AIR) return FORM_STILL_AIR;
    if (r.flow == ThermalRegion::CELLULAR) return FORM_CELLULAR;
    if (r.flow == ThermalRegion::STAGNANT_CAP) return FORM_STAGNANT_CAP;
    return form == FORM_STAGNANT_CAP ? FORM_STAGNANT_CAP : FORM_CELLULAR;
}

std::string text(const char* fmt, ...) {
    char buf[1024];
    va_list ap;
    va_start(ap, fmt);
    std::vsnprintf(buf, sizeof buf, fmt, ap);
    va_end(ap);
    return buf;
}

}  // namespace

// ------------------------------------------------------------------------------------------------- names
const char* study_input_name(int input) {
    static const char* names[N_STUDY_INPUTS] = {"FIRST_HARMONIC", "DEPOSIT_HARMONIC",    "AMBIENT_FIRST_HARMONIC",
                                                "EMISSIVITY",     "SCALE",               "AMBIENT_COEFFICIENT",
                                                "CASING_RATIO",   "DRAFT",               "DRAFT_GAIN",
                                                "CAVITY_EMISSIVITY"};
    return input >= 0 && input < N_STUDY_INPUTS ? names[input] : "";
}

int study_input(const std::string& name) {
    for (int i = 0; i < N_STUDY_INPUTS; ++i)
        if (name == study_input_name(i)) return i;
    return -1;
}

const char* study_form_name(int form) {
    static const char* names[4] = {"CELLULAR", "STAGNANT_CAP", "GAS_NODE", "STILL_AIR"};
    return form >= 0 && form < 4 ? names[form] : "";
}

// ------------------------------------------------------------------------------------------------- forms and ranges
std::vector<int> study_forms(const ThermalDeck& t) {
    std::vector<const ThermalRegion*> cased;
    bool any_casing = false;
    for (const ThermalRegion& r : t.regions) {
        if (r.situation == ThermalRegion::STILL_AIR) continue;
        any_casing = true;
        if (r.ring) cased.push_back(&r);
    }
    if (cased.empty()) return {any_casing ? FORM_GAS_NODE : FORM_STILL_AIR};
    bool both = false, same = true;
    for (const ThermalRegion* r : cased) {
        both = both || r->flow == ThermalRegion::BOTH;
        same = same && r->flow == cased[0]->flow;
    }
    if (both || !same) return {FORM_CELLULAR, FORM_STAGNANT_CAP};
    return {cased[0]->flow == ThermalRegion::CELLULAR ? FORM_CELLULAR : FORM_STAGNANT_CAP};
}

StudyRanges region_ranges(const ThermalRegion& r, int form) {
    StudyRanges b;
    const bool still = r.situation == ThermalRegion::STILL_AIR;
    if (still || r.ring) {
        thermal::cor::Recommended rec;
        if (still)
            rec = thermal::cor::recommended_first_harmonic_cylinder();
        else
            rec = thermal::cor::recommended_first_harmonic_annulus(r.Do / r.Di,
                                                                   region_form(r, form) != FORM_CELLULAR);
        b[IN_FIRST_HARMONIC] = std::isnan(r.h1h0) ? range(rec.low, rec.value, rec.high) : range(r.h1h0, r.h1h0, r.h1h0);
    }
    const double e = r.eps_rotor;
    b[IN_EMISSIVITY] = range(std::max(0.05, e - 0.15), e, std::min(0.95, e + 0.15));
    const double c = r.scale;
    b[IN_SCALE] = range(0.75 * c, c, 1.30 * c);
    if (!still) {
        if (r.ring) {
            const thermal::cor::Recommended o = thermal::cor::recommended_deposit_harmonic(r.Do / r.Di);
            b[IN_DEPOSIT_HARMONIC] =
                r.o1 != 0.0 ? range(std::min(o.low, r.o1), r.o1, std::max(o.high, r.o1)) : range(0.0, 0.0, 0.0);
            // weak end -0.30, strong end -0.40; a value outside has that end at the value
            const double e1 = r.casing_still_air ? r.ext_h1h0 : 0.0;
            b[IN_AMBIENT_FIRST_HARMONIC] =
                e1 != 0.0 ? range(std::max(-0.30, e1), e1, std::min(-0.40, e1)) : range(0.0, 0.0, 0.0);
        }
        const double h = r.h_amb;
        b[IN_AMBIENT_COEFFICIENT] = range(0.5 * h, h, 1.5 * h);
        if (std::isnan(r.T_casing)) {
            const double cr = r.casing_ratio;
            b[IN_CASING_RATIO] = range(std::max(0.0, cr - 0.2), cr, std::min(1.0, cr + 0.2));
        }
        if (r.situation == ThermalRegion::OPEN_GAS_PATH && r.ring) {
            b[IN_DRAFT] = range(std::min(0.5, r.draft), r.draft, 1.0);
            b[IN_DRAFT_GAIN] = range(std::min(1.0, r.draft_gain), r.draft_gain, std::max(2.0, r.draft_gain));
        }
    }
    for (const auto& kv : r.ends)
        if (b[kv.first].on) {
            b[kv.first].low = kv.second.first;
            b[kv.first].high = kv.second.second;
        }
    return b;
}

StudyRange cavity_range(const ThermalCavity& c) {
    return range(std::max(0.05, c.eps - 0.15), c.eps, std::min(0.95, c.eps + 0.15));
}

std::vector<int> study_inputs(const ThermalDeck& t, const std::vector<int>& forms) {
    std::vector<int> act;
    for (int k = 0; k < N_STUDY_INPUTS; ++k) {
        if (k == IN_CAVITY_EMISSIVITY) {
            if (!t.cavities.empty()) act.push_back(k);
            continue;
        }
        bool found = false;
        for (int form : forms)
            for (const ThermalRegion& r : t.regions) {
                const StudyRange b = region_ranges(r, form)[k];
                found = found || (b.on && b.low != b.high);
            }
        if (found) act.push_back(k);
    }
    return act;
}

// ------------------------------------------------------------------------------------------------- films of a run
ThermalDeck study_deck(const ThermalDeck& t, int form, const StudyPoint& u) {
    ThermalDeck d = t;
    for (const ThermalRegion& r : t.regions) {
        const StudyRanges b = region_ranges(r, form);
        auto v = [&](int k) { return b[k].at(u[k]); };
        ThermalFilm f;
        f.name = r.name;
        f.where = r.where;
        f.on = r.on;
        const double eps_i = v(IN_EMISSIVITY);
        if (r.situation == ThermalRegion::STILL_AIR) {
            f.type = ThermalFilm::STILL_AIR;
            thermal::films::StillAir& a = f.still;
            a.D = r.Di;
            a.T_amb = t.T_amb;
            a.scale = v(IN_SCALE);
            a.shape.direct = true;
            a.shape.h1h0 = v(IN_FIRST_HARMONIC);
            a.correlation = r.correlation;
            a.eps = eps_i;
            d.films.push_back(f);
            continue;
        }
        const double Tc =
            std::isnan(r.T_casing) ? t.T_amb + v(IN_CASING_RATIO) * (r.T_mean0 - t.T_amb) : r.T_casing;
        const double L = r.length(), w = r.wall;
        const double C =
            std::isnan(r.casing_C) ? r.casing_rho_c * kPi * (r.Do + w) * w * L * r.capacity_factor : r.casing_C;
        if (!r.ring) {
            f.type = ThermalFilm::ANNULUS;
            thermal::films::Annulus& a = f.annulus;
            a.Di = r.Di, a.Do = r.Do, a.length = L, a.casing_C = C;
            a.T_casing = Tc, a.T_amb = t.T_amb, a.h_amb = v(IN_AMBIENT_COEFFICIENT);
            a.Do_ext = r.Do + 2.0 * w;
            a.eps_i = eps_i, a.eps_o = r.eps_casing;
            a.shape.distribution = thermal::cor::PIECEWISE;
            a.shape.ratio = r.ratio;
        } else {
            f.type = ThermalFilm::ANNULUS_RING;
            thermal::films::AnnulusRing& a = f.ring;
            a.Di = r.Di, a.Do = r.Do, a.length = L, a.casing_C = C;
            a.casing_kt = r.casing_k * w;
            a.T_casing = Tc, a.T_amb = t.T_amb, a.h_amb = v(IN_AMBIENT_COEFFICIENT);
            a.Do_ext = r.Do + 2.0 * w;
            a.eps_i = eps_i;
            // the casing has the same change of its emissivity as the rotor
            a.eps_o = limited(r.eps_casing + (eps_i - r.eps_rotor), 0.05, 0.95);
            a.shape.direct = true;
            a.shape.h1h0 = v(IN_FIRST_HARMONIC);
            a.outer_o1 = v(IN_DEPOSIT_HARMONIC);
            a.draft = b[IN_DRAFT].on ? v(IN_DRAFT) : 0.0;
            a.draft_gain = b[IN_DRAFT_GAIN].on ? v(IN_DRAFT_GAIN) : 1.5;
            a.draft_weight = thermal::cor::DRAFT_FAHY2023;
            a.scale = v(IN_SCALE);
            a.ext_h1h0 = v(IN_AMBIENT_FIRST_HARMONIC);
            if (r.end_faces.on) {
                a.end_faces = r.end_faces;
                a.end_faces.view_factors(r.Di, r.Do, L);
            }
        }
        d.films.push_back(f);
    }
    for (const ThermalCavity& c : t.cavities) {
        ThermalFilm f;
        f.name = c.name + "_cav";
        f.where = c.where;
        f.on = c.on;
        f.type = ThermalFilm::CAVITY_RADIATION;
        f.cavity_eps = cavity_range(c).at(u[IN_CAVITY_EMISSIVITY]);
        d.films.push_back(f);
    }
    return d;
}

void prepare_study(ThermalDeck& t) {
    // mean start temperature of the rotor on the span of each region: the table of the deck, or the section mean of
    // the steady field of the running machine, at 41 stations
    const ThermalModel base = make_thermal(t);
    for (ThermalRegion& r : t.regions) {
        const double step = (r.on.x1 - r.on.x0) / 40.0;
        double sum = 0.0;
        for (int i = 0; i <= 40; ++i) {
            const double x = i == 40 ? r.on.x1 : i * step + r.on.x0;
            if (t.running.empty()) {
                sum += t.initial(x);
            } else {
                const double xs = std::min(std::max(x, t.xa() + 1e-9), t.xb() - 1e-9);
                sum += base.l2->mean_T0(xs, base.model->u, std::numeric_limits<double>::quiet_NaN());
            }
        }
        r.T_mean0 = sum / 41.0;
    }
    const std::vector<int> forms = study_forms(t);
    for (const ThermalRegion& r : t.regions)
        for (const auto& kv : r.ends) {
            bool found = false;
            for (int form : forms) found = found || region_ranges(r, form)[kv.first].on;
            if (!found)
                throw Error(r.where + ": region '" + r.name + "': the input " + study_input_name(kv.first) +
                            " does not apply to this region, so it has no range");
        }
    for (int form : forms) make_thermal(study_deck(t, form, StudyPoint{}), &base.start);
}

// ------------------------------------------------------------------------------------------------- remarks
std::vector<std::string> study_warnings(const ThermalDeck& t) {
    std::vector<std::string> w;
    bool cased = false, open = false;
    for (const ThermalRegion& r : t.regions) {
        cased = cased || r.situation != ThermalRegion::STILL_AIR;
        open = open || r.situation == ThermalRegion::OPEN_GAS_PATH;
    }
    if (cased)
        w.push_back("rotor inside a casing: the CELLULAR result is that of the three-dimensional flow solution of the "
                    "sealed rig; the measured top-to-bottom difference of that rig is approximately 2.4 times larger, "
                    "for a reason that is not known. The STAGNANT_CAP form is the upper estimate that includes this "
                    "excess and is the one to design against. The model is validated for the mean cooling; the "
                    "top-to-bottom difference rests on one sealed rig test.");
    if (open)
        w.push_back("open gas path: the draft is a model with three inputs taken from one rig with one open end; the "
                    "mass flow is not computed and blade rows are not modeled. The level of the open-end test lies "
                    "inside the range of the draft inputs; its time history is not reproduced.");
    const thermal::Air air;
    for (const ThermalRegion& r : t.regions) {
        const double Tr = r.T_mean0 + t.T_offset, Ta = t.T_amb + t.T_offset;
        if (r.situation == ThermalRegion::STILL_AIR) {
            thermal::Air::Props q;
            const double Ra = air.rayleigh(Tr - Ta, r.Di, 0.5 * (Tr + Ta), q);
            if (Ra > 1.0e9)
                w.push_back(text("region %s: Ra_D %.1e at the start exceeds 1e9; the film distribution is a laminar "
                                 "solution and no local data exist above that value", r.name.c_str(), Ra));
            continue;
        }
        const double Dr = r.Do / r.Di;
        const double Tc = std::isnan(r.T_casing) ? t.T_amb + r.casing_ratio * (r.T_mean0 - t.T_amb) : r.T_casing;
        const thermal::cor::AnnulusFilms af = thermal::cor::annulus_films(Tr, Tc + t.T_offset, r.Di, r.Do, air);
        if (af.keq < 1.1 && r.ring)
            w.push_back(text("region %s: the gap conducts at the start (k_eq %.2f, Ra_Di %.1e): convection adds "
                             "little, and the h1 / h0 values, which belong to developed convection, overstate the "
                             "asymmetry of the film; the bow of this region is an upper estimate",
                             r.name.c_str(), af.keq, af.Ra_Di));
        if (Dr < 1.12)
            w.push_back(text("region %s: Do / Di %.2f is below the measured range (1.12 to 1.5)", r.name.c_str(), Dr));
        else if (Dr > 1.5 && Dr < 2.6)
            w.push_back(text("region %s: Do / Di %.2f lies between the narrow-gap measurements (up to 1.5) and the "
                             "laminar data at 2.6; h1 / h0 of the CELLULAR form is interpolated", r.name.c_str(), Dr));
        if (af.Ra_Di > 2.0e8)
            w.push_back(text("region %s: Ra_Di %.1e at the start is above the local measurements (near 6e7; none "
                             "above 2e8)", r.name.c_str(), af.Ra_Di));
        if (!r.ring)
            w.push_back(text("region %s: the network with one gas node has no flow forms and no range of the film "
                             "distribution; the casing ring is recommended", r.name.c_str()));
    }
    if (t.films.empty() && !t.regions.empty()) {
        std::vector<const ThermalRegion*> rs;
        for (const ThermalRegion& r : t.regions) rs.push_back(&r);
        std::stable_sort(rs.begin(), rs.end(),
                         [](const ThermalRegion* a, const ThermalRegion* b) { return a->on.x0 < b->on.x0; });
        std::string gaps;
        double x = t.xa();
        auto gap = [&](double a, double b) {
            gaps += text("%s%.4g to %.4g", gaps.empty() ? "" : ", ", a, b);
        };
        for (const ThermalRegion* r : rs) {
            if (r->on.x0 - x > 1e-6) gap(x, r->on.x0);
            x = std::max(x, r->on.x1);
        }
        if (t.xb() - x > 1e-6) gap(x, t.xb());
        if (!gaps.empty())
            w.push_back("no film region on x = " + gaps + ": the outer surface is insulated there (heat leaves by "
                        "conduction along the rotor only)");
    }
    if (t.level == 1 && !t.core.empty())
        w.push_back(text("level 1 on a rotor with %d core radii: the temperature is taken as uniform over the radius "
                         "of a disk, which makes the bow several percent too small; level 2 has no such assumption",
                         int(t.core.size())));
    double rmax = 0.0, wall = 0.0;
    for (const ThermalDeck::Section& s : t.sections) {
        rmax = std::max(rmax, s.ro);
        wall += (s.ro - s.ri) / s.ro;
    }
    if (!t.sections.empty() && wall / double(t.sections.size()) < 0.25 && (t.xb() - t.xa()) / (2.0 * rmax) < 3.0)
        w.push_back(text("short thin-walled rotor (L / D %.1f): the bow of a short drum as the bow of a beam was not "
                         "checked against a three-dimensional solution", (t.xb() - t.xa()) / (2.0 * rmax)));
    return w;
}

// ------------------------------------------------------------------------------------------------- the study
StudyResult run_study(const lat::System& s, const ThermalDeck& t, const ThermalOptions& o, const StudyOptions& so,
                      const std::vector<double>& speeds, const std::vector<int>& unbalances, int threads,
                      const std::function<void(int, int)>& progress) {
    StudyResult res;
    res.forms = study_forms(t);
    if (so.runs != StudyOptions::CENTER) res.inputs = study_inputs(t, res.forms);
    const int nf = int(res.forms.size()), ni = int(res.inputs.size());
    const bool corners = ni > 0 && so.runs == StudyOptions::CORNERS;
    if (so.samples > 0) {
        res.sample_inputs = study_inputs(t, res.forms);
        if (res.sample_inputs.empty()) throw std::runtime_error("no input of the film regions has a range to sample");
    }
    const int total = nf * (1 + 2 * ni) + (corners ? 2 * nf : 0) + so.samples;
    const thermal::Vec start = make_thermal(t).start;  // the same start field for all runs
    int done = 0;
    std::mutex mu;
    auto execute = [&](int first) {
        const int n = int(res.runs.size()) - first;
        parallel_for(n, threads, [&](int k) {
            StudyRun& run = res.runs[first + k];
            run.r = run_thermal(s, study_deck(t, run.form, run.u), o, {}, {}, {}, &start);
            std::lock_guard<std::mutex> lock(mu);
            ++done;
            if (progress) progress(done, total);
        });
    };
    auto add = [&](int form, const std::string& label, const StudyPoint& u) {
        StudyRun run;
        run.form = form;
        run.label = label;
        run.u = u;
        res.runs.push_back(run);
        return int(res.runs.size()) - 1;
    };
    // centers and one input at a time
    res.center.resize(nf);
    res.single.assign(nf, std::vector<std::array<int, 2>>(ni, std::array<int, 2>{{-1, -1}}));
    res.corner.assign(nf, std::array<int, 2>{{-1, -1}});
    for (int f = 0; f < nf; ++f) {
        res.center[f] = add(res.forms[f], "CENTER", StudyPoint{});
        for (int j = 0; j < ni; ++j) {
            StudyPoint u{};
            u[res.inputs[j]] = -1.0;
            res.single[f][j][0] = add(res.forms[f], std::string(study_input_name(res.inputs[j])) + ":LOW", u);
            u[res.inputs[j]] = 1.0;
            res.single[f][j][1] = add(res.forms[f], std::string(study_input_name(res.inputs[j])) + ":HIGH", u);
        }
    }
    execute(0);
    // every input at the end that gave the smaller, and at the end that gave the larger bow
    if (corners) {
        const int first = int(res.runs.size());
        for (int f = 0; f < nf; ++f) {
            StudyPoint lo{}, hi{};
            for (int j = 0; j < ni; ++j) {
                const double a = res.runs[res.single[f][j][0]].r.peak_max;
                const double b = res.runs[res.single[f][j][1]].r.peak_max;
                lo[res.inputs[j]] = a <= b ? -1.0 : 1.0;
                hi[res.inputs[j]] = a <= b ? 1.0 : -1.0;
            }
            res.corner[f][0] = add(res.forms[f], "CORNER:LOW", lo);
            res.corner[f][1] = add(res.forms[f], "CORNER:HIGH", hi);
        }
        execute(first);
    }
    // range of the bow over the runs
    const int nr = int(res.runs.size()), nt = int(res.runs[0].r.t.size());
    res.band_low = Eigen::VectorXd::Zero(nt);
    res.band_high = Eigen::VectorXd::Zero(nt);
    res.form_low.assign(nf, Eigen::VectorXd::Zero(nt));
    res.form_high.assign(nf, Eigen::VectorXd::Zero(nt));
    std::vector<char> seen(nf, 0);
    for (int i = 0; i < nr; ++i) {
        const ThermalRun& r = res.runs[i].r;
        const int f = int(std::find(res.forms.begin(), res.forms.end(), res.runs[i].form) - res.forms.begin());
        for (int k = 0; k < nt; ++k) {
            res.band_low(k) = i == 0 ? r.peak[k] : std::min(res.band_low(k), r.peak[k]);
            res.band_high(k) = i == 0 ? r.peak[k] : std::max(res.band_high(k), r.peak[k]);
            res.form_low[f](k) = !seen[f] ? r.peak[k] : std::min(res.form_low[f](k), r.peak[k]);
            res.form_high[f](k) = !seen[f] ? r.peak[k] : std::max(res.form_high[f](k), r.peak[k]);
        }
        seen[f] = 1;
        if (r.peak_max < res.runs[res.i_low].r.peak_max) res.i_low = i;
        if (r.peak_max > res.runs[res.i_high].r.peak_max) res.i_high = i;
        res.t_peak_min = i == 0 ? r.t_peak : std::min(res.t_peak_min, r.t_peak);
        res.t_peak_max = i == 0 ? r.t_peak : std::max(res.t_peak_max, r.t_peak);
    }
    // response of the bowed rotor at one restart time: the run of the largest bow and the centers
    if (!speeds.empty()) {
        res.has_runup = true;
        res.t_restart = std::isnan(o.restart_time) ? res.runs[res.i_high].r.t_peak : o.restart_time;
        res.runup_runs.push_back(res.i_high);
        for (int c : res.center)
            if (std::find(res.runup_runs.begin(), res.runup_runs.end(), c) == res.runup_runs.end())
                res.runup_runs.push_back(c);
        for (int i : res.runup_runs)
            bowed_response(s, t.body, res.runs[i].r, res.t_restart, o.bow_phase, speeds, unbalances);
    }
    // Latin hypercube sample: columns of the inputs, of the flow form (two forms) and of the dummy
    if (so.samples > 0) {
        const int ns = so.samples, nk = int(res.sample_inputs.size()), nc = nk + (nf > 1 ? 1 : 0) + 1;
        Random gen(so.seed);
        const Eigen::MatrixXd uu = latin_hypercube(ns, nc, gen);
        res.samples.resize(ns);
        for (int i = 0; i < ns; ++i) {
            StudySample& sm = res.samples[i];
            sm.uu.assign(nc, 0.0);
            for (int j = 0; j < nc; ++j) sm.uu[j] = uu(i, j);
            for (int j = 0; j < nk; ++j) sm.u[res.sample_inputs[j]] = 2.0 * uu(i, j) - 1.0;
            sm.form = res.forms[nf > 1 && uu(i, nk) >= 0.5 ? 1 : 0];
        }
        parallel_for(ns, threads, [&](int i) {
            StudySample& sm = res.samples[i];
            const ThermalRun r = run_thermal(s, study_deck(t, sm.form, sm.u), o, {}, {}, {}, &start);
            sm.peak = r.peak_max;
            sm.t_peak = r.t_peak;
            std::lock_guard<std::mutex> lock(mu);
            ++done;
            if (progress) progress(done, total);
        });
        std::vector<double> peak(ns), time(ns);
        for (int i = 0; i < ns; ++i) {
            peak[i] = res.samples[i].peak;
            time[i] = res.samples[i].t_peak;
        }
        const bool bow_varies = variance_of(peak) > 0.0, time_varies = variance_of(time) > 0.0;
        for (int j = 0; j < nc; ++j) {
            StudyStatistic st;
            st.name = j < nk ? study_input_name(res.sample_inputs[j]) : j == nc - 1 ? "DUMMY" : "FLOW_FORM";
            std::vector<double> x(ns);
            for (int i = 0; i < ns; ++i) x[i] = uu(i, j);
            if (bow_varies) {
                st.spearman_bow = spearman(x, peak);
                st.first_order_bow = first_order(x, peak);
            }
            if (time_varies) {
                st.spearman_time = spearman(x, time);
                st.first_order_time = first_order(x, time);
            }
            res.statistics.push_back(st);
        }
        std::sort(peak.begin(), peak.end());
        res.percent = {0.0, 5.0, 25.0, 50.0, 75.0, 95.0, 100.0};
        for (double p : res.percent) res.percentile.push_back(percentile(peak, p));
    }
    return res;
}

}  // namespace deck
}  // namespace rd
