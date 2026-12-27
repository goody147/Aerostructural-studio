/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * profile_input.cpp - profiles of bodies of revolution from an input deck (profile_input.hpp).
 */
#include "deck/profile_input.hpp"

#include "deck/internal.hpp"

namespace rd {
namespace deck {

using namespace detail;

namespace {

// items of a line of a profile: x and r of a point, or ARC, x, r, x and r of the center, CCW or CW
std::vector<geom::Item> profile_line(const Block& b, const Params& P) {
    const auto& v = values(b);
    std::vector<geom::Item> out;
    for (size_t i = 0; i < v.size();) {
        geom::Item it;
        if (upper(v[i]) == "ARC") {
            if (i + 5 >= v.size()) fail(b, "expected ARC, x, r, x of the center, r of the center, CCW or CW");
            it.arc = true;
            it.p.x = eval_number(v[i + 1], P, b.where());
            it.p.r = eval_number(v[i + 2], P, b.where());
            it.c.x = eval_number(v[i + 3], P, b.where());
            it.c.r = eval_number(v[i + 4], P, b.where());
            const std::string s = upper(v[i + 5]);
            if (s != "CCW" && s != "CW") fail(b, "expected CCW or CW after the center of an arc, found '" + s + "'");
            it.ccw = s == "CCW";
            i += 6;
        } else {
            if (i + 1 >= v.size()) fail(b, "expected pairs of x and r");
            it.p.x = eval_number(v[i], P, b.where());
            it.p.r = eval_number(v[i + 1], P, b.where());
            i += 2;
        }
        out.push_back(it);
    }
    return out;
}

// span of a table of sections: its ends and, at stations between them, the values of the sections
geom::ShaftSections::Span section_span(const Block& sb, const Params& P) {
    if (sb.groups.size() != 1 || !sb.groups[0].has_blocks) fail(sb, "expected { @X {x0, x1} @AREA {...} ... }");
    Props p(sb, &sb.groups[0]);
    geom::ShaftSections::Span s;
    const std::vector<double> x = nums(p.need("X"), P, 2, 2);
    s.x0 = x[0];
    s.x1 = x[1];
    if (const Block* b = p.get("STATIONS")) s.x = nums(*b, P, 1, 1000);
    if (s.x.empty()) s.x.push_back(0.5 * (s.x0 + s.x1));
    const size_t n = s.x.size();
    s.s.resize(n);
    const std::pair<const char*, double geom::Section::*> columns[] = {{"AREA", &geom::Section::A},
                                                                       {"INERTIA", &geom::Section::I},
                                                                       {"OUTER_RADIUS", &geom::Section::r_out},
                                                                       {"INNER_RADIUS", &geom::Section::r_in}};
    for (const auto& c : columns) {
        const std::vector<double> v = nums(p.need(c.first), P, n, n);
        for (size_t i = 0; i < n; ++i) s.s[i].*c.second = v[i];
    }
    if (const Block* b = p.get("ROUNDED")) s.rounded = yes(*b);
    p.done();
    return s;
}

}  // namespace

void read_profiles(const Block& blk, const Params& P, Profiles& out) {
    for (const Named& n : named_items(blk, "PROFILE_NAME")) {
        if (out.count(n.name)) fail(*n.block, "profile defined twice");
        Props p(*n.block, n.props, {"SECTION_SPAN", "CAVITY"});
        const Block *bo = p.get("OUTER"), *bb = p.get("BORE"), *bl = p.get("OUTLINE");
        const std::vector<const Block*> spans = p.all("SECTION_SPAN"), holes = p.all("CAVITY");
        if (!spans.empty() && (bo || bb || bl || !holes.empty()))
            fail(*spans[0], "a profile is given by its outline or by a table of sections");
        if (bl && (bo || bb)) fail(*bl, "give either @OUTLINE, or @OUTER with an optional @BORE");
        if (!bl && !bo && spans.empty()) fail(*n.block, "@OUTER or @OUTLINE is required here");
        try {
            if (!spans.empty()) {
                std::vector<geom::ShaftSections::Span> s;
                for (const Block* b : spans) s.push_back(section_span(*b, P));
                out[n.name] = geom::ShaftSections(s);
            } else {
                geom::Profile body = bl ? geom::Profile::from_outline(profile_line(*bl, P))
                                        : geom::Profile::from_radii(profile_line(*bo, P),
                                                                    bb ? profile_line(*bb, P)
                                                                       : std::vector<geom::Item>());
                std::vector<std::vector<geom::Item>> cavities;
                for (const Block* b : holes) cavities.push_back(profile_line(*b, P));
                out[n.name] = geom::ShaftSections(cavities.empty() ? body : body.with_cavities(cavities));
            }
        } catch (const Error&) {
            throw;
        } catch (const std::exception& e) {
            fail(*n.block, e.what());
        }
        p.done();
    }
}

}  // namespace deck
}  // namespace rd
