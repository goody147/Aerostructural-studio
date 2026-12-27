/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * shaft_geometry.hpp - segments and disks of a shaft from its geometry.
 *
 * The geometry is given by the sections along the axis (geom/sections.hpp). Between two breakpoints a shaft of
 * constant section is one segment. A tapered or rounded part is divided into segments whose area and second moment of
 * area are the means over their length, which gives their mass, and whose stiffnesses are those of beams in series,
 *
 *   I_k = L / integral(dx / I_s),   A_k = L / integral(dx / A_s).
 *
 * I_s and A_s are the values of the metal that takes part in the bending, between the limits of the load path at an
 * angle to the axis (geom/load_path.hpp). Without an angle they are those of the metal of the segments. With a mesh
 * size the integral of dx / I_s is the flexibility of the solid from its finite-element solution
 * (geom/solid_bending.hpp).
 *
 * Disks and other short thick parts (geom/features.hpp) hardly bend. The metal inside their core radius belongs to the
 * segments; the metal outside it is a rigid disk at its center of mass with
 *
 *   m = integral(rho dA dx),  Ip = 2 integral(rho dI dx),
 *   It = integral(rho (dI + dA (x - x_g)^2) dx),
 *
 * where dA and dI are the differences between the full section and the core. The mass and the center of mass of the
 * body are thereby those of its geometry.
 */
#pragma once

#include <limits>
#include <string>
#include <vector>

#include "geom/sections.hpp"
#include "lat/model.hpp"

namespace rd {
namespace lat {

struct GeometryOptions {
    int material = 0;  // of the shaft (index into the materials)
    struct Span {
        double x0 = 0.0, x1 = 0.0;
        int material = 0;
    };
    std::vector<Span> spans;  // other materials between two stations; of spans that overlap the last one counts
    double kappa = std::numeric_limits<double>::quiet_NaN();  // shear coefficient; NaN: Cowper's formula
    double angle = std::numeric_limits<double>::quiet_NaN();  // of the load path to the axis; NaN: no limits
    double mesh = 0.0;        // size of the mesh of the solid whose bending gives the stiffness; 0: none
    double taper = 0.0;       // largest length of a segment of a tapered or rounded part
    // disks: found with geom::detect_features, or given by their two ends and their core radius
    bool detect = false;
    double radius_ratio = 1.5, max_aspect = 0.5;
    struct Core {
        double x0 = 0.0, x1 = 0.0, r_core = 0.0;
        std::string name;  // empty: the name of the list, or the prefix and the number
    };
    std::vector<Core> cores;
    std::vector<std::string> names;  // in the order along the axis
    std::string prefix = "D";
};

struct GeometryDisk {
    std::string name;
    double x0 = 0.0, x1 = 0.0, r_core = 0.0, r_peak = 0.0;
    double x = 0.0, m = 0.0, It = 0.0, Ip = 0.0;  // center of mass, mass, inertias about it
};

struct ShaftGeometry {
    std::vector<Segment> segments;
    std::vector<GeometryDisk> disks;
    double mass_segments = 0.0, mass_disks = 0.0;
    // of the whole body from its geometry: mass, center of mass, transverse inertia about it and polar inertia
    double mass = 0.0, x = 0.0, It = 0.0, Ip = 0.0;
    std::vector<std::string> notes;
};

// throws std::runtime_error for spans outside the shaft, disks that overlap, and core radii without metal inside or
// outside them
ShaftGeometry shaft_geometry(const geom::ShaftSections& s, const std::vector<Material>& materials,
                             const GeometryOptions& o);

// shear coefficient of a hollow circular section with the ratio m of inner and outer radius (Cowper 1966)
double cowper(double nu, double m);
// the same for the ring that has the area and the second moment of area of a section
double cowper_ring(double nu, double A, double I);
// outer and inner radius of that ring
void equivalent_ring(double A, double I, double& r_out, double& r_in);
// shear coefficient of a rectangular section (Cowper 1966)
double cowper_rectangle(double nu);
// torsion constant J of a rectangle with the sides a and b (Saint-Venant): torque = G J times the twist per length
double torsion_rectangle(double a, double b);

}  // namespace lat
}  // namespace rd
