/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * units.hpp - units of the values in a deck that a language model has written. The mark of a parameter names its unit,
 * for example rpm, mm or GPa; the blocks need m, kg, s, N, Pa and rad.
 */
#pragma once

#include <set>
#include <string>
#include <vector>

#include "ui/reading.hpp"

namespace rd {
namespace ui {

// values with the mark USER whose unit is not that of the message of the user: {40} with the mark [m] for 40 mm, or
// {1.5e6} with the mark [N/m] for 1.5e6 N; a message to the model, "" if there are none. In deck the marks then get the
// units of the message. A number without a unit in the message is not checked, and neither is a formula. copy: the deck
// is a copy of an example, whose inputs keep their units
std::string check_given_units(const std::vector<DeckValue>& values, const std::string& words, std::string& deck,
                              bool copy = false);

// keywords whose values describe the machine and have a unit
const std::set<std::string>& keywords_of_data();

// factor from numbers in the unit a to numbers in the unit b, 0 if the units are of different kinds or not known
double factor_between(const std::string& a, const std::string& b);

// SI unit of the values of a keyword, "" if they have several, or none that is known here
std::string unit_of_keyword(const std::string& key);

// parameters whose mark has a unit that the checks below do not know, as a message to the model, "" if there are none
std::string check_marked_units(const std::vector<DeckValue>& values);

// places in the blocks where a parameter is used without the conversion from the unit of its mark, as a message to the
// model, "" if there are none. A factor that can be a conversion is taken for one, so that a right deck is not
// reported. known: places of the deck that this one is a copy of, which are not reported
std::string check_units(const std::string& deck, const Places& known = Places());

// places in the blocks where the unit of a parameter, or that of a formula of parameters, is of another kind than the
// keyword takes, such as a coefficient in N as a stiffness in N/m; a message to the model, "" if there are none. A
// formula with numbers that can have units of their own is not checked
std::string check_dimensions(const std::string& deck, const Places& known = Places());

// conversions in an answer that are wrong: a value with its unit and directly behind it, in parentheses or after = or
// ≈, a value in another unit of the same kind that differs by more than 3 % and the rounding, such as
// "0.009 kg/s (32.4 g/s)"
std::vector<std::string> wrong_conversions(const std::string& answer);

}  // namespace ui
}  // namespace rd
