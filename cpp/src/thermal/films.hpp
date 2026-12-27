/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * films.hpp - film laws that connect the correlations to the films, nodes and links of a thermal model.
 *
 * All coefficients are evaluated at the previous iterate; the temperatures of the model are converted to kelvin with
 * the offset of the model.
 */
#pragma once

#include <limits>
#include <string>
#include <vector>

#include "thermal/correlations.hpp"
#include "thermal/network.hpp"

namespace rd {
namespace thermal {
namespace films {

// names of what a law adds to the model (empty: not added)
struct Names {
    std::string film, rad_film, draft_film, end_film;
    std::string gas, casing, casing1, ambient, end_node;
    std::vector<std::string> cells0, cells1;
    std::string interior0, interior1;
    double area = 0.0;
};

// circumferential distribution of the film coefficient of the rotor surface
struct Shape {
    cor::Distribution distribution = cor::PIECEWISE;
    double ratio = 1.4;     // lowest point over top, for PIECEWISE and HALF_SINE
    bool direct = false;    // true: h = h0 (1 + h1h0 cos(theta))
    double h1h0 = 0.0;
    Vec harmonics(int nharm) const;
};

// ---- rotor surface of the diameter D in still air without a casing
struct StillAir {
    double D = 0.0, T_amb = 20.0, scale = 1.0;
    Shape shape;
    cor::Correlation correlation = cor::CHURCHILL_CHU;
    double eps = 0.0;  // emissivity for the radiation to the surroundings (0: none)
    Air air;
};
// film coefficient: mean value from the correlation at the current mean surface and sink temperatures, with the
// distribution of the shape (KG1980: local values at the current Rayleigh number)
CtxFn cylinder_free(const StillAir& o, int nharm);
// films <name>_conv and, with an emissivity, <name>_rad
Names add_still_air(HarmonicModel& model, const std::string& name, const Where& where, const StillAir& o);

// ---- closed air annulus between the rotor surface (diameter Di) and a casing (inner diameter Do) with one gas node
//   node <name>_GAS (bulk gas), node <name>_CAS (casing), fixed node <name>_AMB;
//   film rotor to gas with the inner-wall coefficient; strat adds the first harmonic strat (T_rotor - T_casing) of the
//   gas temperature seen by the rotor; link gas to casing with the outer-wall coefficient; link casing to ambient
//   h_amb pi Do_ext length; grey radiation rotor to casing with the factor of concentric cylinders.
struct Annulus {
    double Di = 0.0, Do = 0.0, length = 0.0, casing_C = 0.0, T_casing = 20.0, T_amb = 20.0, h_amb = 10.0;
    double Do_ext = 0.0;  // outer diameter of the casing (0: Do)
    double eps_i = 0.0, eps_o = 0.8;
    Shape shape;
    double strat = 0.0, gas_C = 0.0;
    bool outer_pr_factor = true;
    Air air;
};
Names add_annulus(HarmonicModel& model, const std::string& name, const Where& where, const Annulus& o);

// ---- grey radiation across a closed cylindrical cavity (the surface is the bore of a drum wall). The cavity
// exchanges no net heat in the mean; the harmonics n >= 1 of the wall temperature are leveled by the flux
// F_n 4 sigma T0^3 T_n (cor::cavity_mode_factor). Film <name>.
void add_cavity_radiation(HarmonicModel& model, const std::string& name, const Where& where, double eps);

// ---- air annulus between the rotor surface and a casing ring with its own top-to-bottom difference
//   nodes <name>_CAS (mean casing temperature), <name>_CAS1 (first harmonic of the ring; conduction around the ring
//   pi casing_kt length / (Do / 2) with casing_kt = conductivity times wall thickness), fixed <name>_AMB, <name>_ZERO;
//   convection wall to wall with the overall coefficient of the annulus (rotor area) and the distribution of the inner
//   wall; the sink of the local flux is the local casing temperature; the heat is deposited on the casing with the
//   distribution 1 + outer_o1 cos(theta);
//   draft: the share draft * w(theta) of the convective exchange goes to ambient air drawn in at the lowest point
//   instead of the casing, with the coefficient draft_gain times the overall one (NaN: the coefficient of an isolated
//   cylinder of the diameter Di in ambient air);
//   ext_h1h0: first harmonic of the loss coefficient on the outer surface of the casing;
//   grey radiation rotor to casing, local (harmonics 0 and 1);
//   end faces: radiation to the two faces that close a sealed annulus, a grey enclosure of three surfaces with a node
//   <name>_END for the mean temperature of the end faces.
struct EndFaces {
    bool on = false;
    double eps = 0.9, U = 5.0, length = 0.0, C = 0.0;  // length of the enclosure (0: the ring length)
    double F_io = 0.0, F_oo = 0.0;                     // view factors of the enclosure
    // view factors of an annulus between the diameters Di and Do with the length of the enclosure, or ring_length
    // without one, from the closed forms of thermal/correlations.hpp
    void view_factors(double Di, double Do, double ring_length);
};
struct AnnulusRing {
    double Di = 0.0, Do = 0.0, length = 0.0, casing_C = 0.0, casing_kt = 0.0;
    double T_casing = 20.0, T_amb = 20.0, h_amb = 10.0, Do_ext = 0.0;
    double eps_i = 0.0, eps_o = 0.8;
    Shape shape;
    double outer_o1 = 0.0, draft = 0.0, draft_gain = 1.5;
    cor::DraftWeight draft_weight = cor::DRAFT_FAHY2023;
    double scale = 1.0, ext_h1h0 = 0.0;
    bool outer_pr_factor = true;
    EndFaces end_faces;
    Air air;
};
Names add_annulus_ring(HarmonicModel& model, const std::string& name, const Where& where, const AnnulusRing& o);

// ---- layer of low conductivity with heat capacity on a rotor surface (insulation, liner, coating), a plane wall of
// n_cells cells; every cell is a lumped node for the mean and one for the first harmonic. The far face has a
// prescribed temperature with its own first harmonic, or is adiabatic.
struct Lining {
    double k = 0.0, thickness = 0.0, rho_c = 0.0;
    bool adiabatic = false;
    double Ti0 = 20.0, Ti1 = 0.0;  // mean and first harmonic of the temperature of the far face
    int n_cells = 8;
    double T_wall = std::numeric_limits<double>::quiet_NaN();  // wall temperature of the initial state (NaN: Ti0)
    double area = 0.0;                                         // surface area (0: from the model)
};
Names add_lining(HarmonicModel& model, const std::string& name, const Where& where, const Lining& o);

}  // namespace films
}  // namespace thermal
}  // namespace rd
