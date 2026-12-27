/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * law_input.hpp - keywords of the nonlinear laws (squeeze film, contact) that the links of the lateral model and the
 * springs of the multibody model share (doc/INPUT.md).
 */
#pragma once

#include "deck/internal.hpp"
#include "lat/model.hpp"

namespace rd {
namespace deck {
namespace detail {

// value of a keyword that must be positive, or not negative; false if the keyword is absent
inline bool law_value(Props& p, const Params& P, const char* key, double& v, bool positive) {
    const Block* b = p.get(key);
    if (!b) return false;
    v = num(*b, P);
    if (positive ? !(v > 0.0) : !(v >= 0.0))
        fail(*b, positive ? "expected a positive value" : "expected a value that is not negative");
    return true;
}

// keywords of a squeeze film (film true) or of a contact in the block blk of a law; the center of the bore and the
// keywords of one model only are read by the caller
inline void read_film_or_contact(Props& p, const Block& blk, const Params& P, bool film, lat::Law& w) {
    w.type = film ? lat::Law::SQUEEZE_FILM : lat::Law::CONTACT;
    if (film) {
        w.c_contact = 25.0;
        if (!law_value(p, P, "CLEARANCE", w.clearance, true)) fail(blk, "@CLEARANCE is required for a squeeze film");
        if (!law_value(p, P, "RADIUS", w.radius, true)) fail(blk, "@RADIUS is required for a squeeze film");
        if (!law_value(p, P, "LENGTH", w.length, true)) fail(blk, "@LENGTH is required for a squeeze film");
        if (!law_value(p, P, "VISCOSITY", w.viscosity, true)) fail(blk, "@VISCOSITY is required for a squeeze film");
        if (law_value(p, P, "ECCENTRICITY_LIMIT", w.eps_limit, true) && !(w.eps_limit < 1.0))
            fail(*p.get("ECCENTRICITY_LIMIT"), "expected a value below 1");
        law_value(p, P, "LIMIT_WIDTH", w.eps_width, true);
        law_value(p, P, "VELOCITY_SMOOTHING", w.v_reg, false);
    } else {
        law_value(p, P, "CLEARANCE", w.clearance, false);
        law_value(p, P, "FRICTION", w.friction, false);
        law_value(p, P, "SURFACE_RADIUS", w.r_surface, false);
        law_value(p, P, "FRICTION_VELOCITY", w.v_friction, true);
    }
    law_value(p, P, "CONTACT_STIFFNESS", w.k_contact, false);
    law_value(p, P, "CONTACT_DAMPING", w.c_contact, false);
    law_value(p, P, "PENETRATION_SMOOTHING", w.w_pen, false);
    law_value(p, P, "FORCE_SMOOTHING", w.w_force, false);
}

}  // namespace detail
}  // namespace deck
}  // namespace rd
