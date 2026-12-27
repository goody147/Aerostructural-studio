/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * solid_bending.hpp - bending flexibility of a body of revolution from a finite-element solution of its solid.
 *
 * Under a bending moment that is constant along the axis a body of revolution moves in the first harmonic of the angle
 * t around the axis, measured from the plane of bending,
 *
 *   u_r = U(x, r) cos t,   u_t = V(x, r) sin t,   u_x = W(x, r) cos t.
 *
 * U, V and W are quadratic on the triangles of a mesh of the outline (6-node elements), and the integrals over t are
 * exact. The moment acts on the two end faces as the stress of a beam, r cos t / I. The rotation between the ends under
 * a unit moment is twice the strain energy, and the part of the energy in the metal between two stations is the
 * flexibility integral(dx / (E I)) that a beam needs there. It holds the effects of steps, disks, internal rings,
 * conical shells and thin walls between shafts of different radii, which a beam with the sections of the body lacks.
 */
#pragma once

#include <functional>
#include <vector>

#include "geom/delaunay.hpp"

namespace rd {
namespace geom {

class SolidBending {
public:
    SolidBending() = default;
    // material(x, E, nu) gives Young's modulus and Poisson's ratio at the center of an element. Throws
    // std::runtime_error if the outline has no face normal to the axis at one of its ends.
    SolidBending(const TriMesh& mesh, const std::function<void(double, double&, double&)>& material);

    bool empty() const { return x_.empty(); }
    // rotation per unit moment that the metal between the stations x0 < x1 adds
    double flexibility(double x0, double x1) const;
    // rotation between the ends per unit moment, from the displacements of the end faces
    double rotation() const { return rotation_; }
    int unknowns() const { return unknowns_; }

private:
    std::vector<double> x_, c_;  // stations of the nodes and the flexibility between the left end and each of them
    double rotation_ = 0.0;
    int unknowns_ = 0;
    double upto(double x) const;
};

}  // namespace geom
}  // namespace rd
