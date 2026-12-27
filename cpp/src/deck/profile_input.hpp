/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * profile_input.hpp - profiles of bodies of revolution from an input deck (keywords in doc/INPUT.md). A shaft takes
 * its segments and disks from a profile, and the thermal model its sections and mesh.
 */
#pragma once

#include <map>
#include <string>
#include <vector>

#include "deck/deck.hpp"
#include "geom/sections.hpp"

namespace rd {
namespace deck {

typedef std::map<std::string, geom::ShaftSections> Profiles;

// adds the profiles of a @PROFILE_DEFINITION block; throws Error with the location in the deck
void read_profiles(const Block& blk, const std::map<std::string, double>& params, Profiles& out);

}  // namespace deck
}  // namespace rd
