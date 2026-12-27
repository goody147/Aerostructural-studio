/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * curve_input.hpp - keywords of the curves against speed that the run-ups of the lateral model and the time analyses
 * of the multibody model share (doc/INPUT.md).
 */
#pragma once

#include "deck/internal.hpp"
#include "lat/runup.hpp"

namespace rd {
namespace deck {
namespace detail {

// defaults of the curve keywords, for times in seconds
inline void default_curve_options(lat::CurveOptions& c) {
    const double pi = 3.14159265358979323846;
    c.bin = 100.0 * pi / 30.0;
    c.w_lowpass = 2.0 * pi * 6.0;
    c.speed_1x_min = 900.0 * pi / 30.0;
    c.edge_time = 0.15;
}

inline void read_curve_options(Props& p, const Params& P, lat::CurveOptions& c) {
    auto positive = [&](const char* key, double& v) {
        const Block* b = p.get(key);
        if (!b) return;
        v = num(*b, P);
        if (!(v > 0.0)) fail(*b, "expected a positive value");
    };
    positive("SPEED_BIN", c.bin);
    positive("LOWPASS_FREQUENCY", c.w_lowpass);
    if (const Block* b = p.get("CURVE_METHOD"))
        c.method = option(*b, {"DEMODULATION", "FIT"}) == "FIT" ? lat::CurveOptions::FIT
                                                                : lat::CurveOptions::DEMODULATION;
    if (const Block* b = p.get("MINIMUM_1X_SPEED")) c.speed_1x_min = num(*b, P);
    if (const Block* b = p.get("EDGE_TIME")) {
        c.edge_time = num(*b, P);
        if (!(c.edge_time >= 0.0)) fail(*b, "expected a value that is not negative");
    }
    if (const Block* b = p.get("CURVES_FROM_TIME")) c.t_from = num(*b, P);
    positive("MAXIMUM_BIN_SPEED", c.speed_max);
}

}  // namespace detail
}  // namespace deck
}  // namespace rd
