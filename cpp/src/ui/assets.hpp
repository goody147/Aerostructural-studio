/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * assets.hpp - files of src/ui/assets that are part of the program: pages, style and scripts, and the instructions of
 * the language model.
 */
#pragma once

#include <string>

namespace rd {
namespace ui {

std::string asset(const std::string& name);  // throws std::runtime_error for an unknown name

}  // namespace ui
}  // namespace rd
