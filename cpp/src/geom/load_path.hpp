/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * load_path.hpp - the metal of a shaft that takes part in its bending.
 *
 * Where a thin length of a shaft joins a thicker one, the bending stress spreads into the thicker one over some
 * distance, and the corners beside the step stay nearly free of stress. The stiffness of a shaft with steps, disks and
 * internal rings is therefore taken from the metal between limits: lines that leave the outer and the inner surface at
 * an angle to the axis, away from the metal, at every station y,
 *
 *   r_hi(x) = min over y of (r_out(y) + s |x - y|),   r_lo(x) = max over y of (r_in(y) - s |x - y|),
 *
 * with the slope s, the tangent of the angle. Solutions with finite elements for steps, disks between equal and unequal
 * shafts and rings inside hollow shafts are met best with an angle of 30 degrees.
 *
 * A wall that rises more steeply than the lines, such as a conical shell, leads the load itself. The limits therefore
 * leave at least the thickness that the shaft has at y: r_hi(x) >= r_in(x) + r_out(y) - r_in(y), and r_lo likewise.
 * Two shafts at different radii that a web joins have no metal between their limits. The bending of such a web is not
 * the one of a beam, and the full section is taken there.
 */
#pragma once

#include <vector>

#include "geom/sections.hpp"

namespace rd {
namespace geom {

class LoadPath {
public:
    LoadPath() = default;
    // the sections must exist as long as this object; slope > 0
    LoadPath(const ShaftSections& sections, double slope);

    bool empty() const { return sections_ == nullptr; }
    // radii between which the metal at the station x takes part in the bending; false where the full section is taken
    // because the limits leave less than the thickness of the lengths they come from
    bool limits(double x, double& r_lo, double& r_hi) const;
    // stations inside the shaft at which a limit meets a surface or passes from one line to another
    std::vector<double> stations() const;

private:
    // point of a surface from which lines start: station, radius and thickness of the section
    struct Origin {
        double x = 0.0, r = 0.0, thickness = 0.0;
    };
    // which line gives the limits at a station
    struct State {
        int hi = -1, lo = -1;  // origin (doubled, plus 1 for the thickness), or -1 for the surface
        bool beam = true;
        bool operator==(const State& o) const { return hi == o.hi && lo == o.lo && beam == o.beam; }
    };
    const ShaftSections* sections_ = nullptr;
    double slope_ = 1.0;
    std::vector<Origin> outer_, inner_;
    State state(double x, double& r_lo, double& r_hi) const;
};

}  // namespace geom
}  // namespace rd
