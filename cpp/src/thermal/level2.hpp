/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * level2.hpp - thermal model of level 2: axisymmetric conduction mesh of the revolved section with circumferential
 * harmonics.
 *
 *   T(x, r, theta, t) = sum_{n = 0..N} T_n(x, r, t) cos(n theta)     (theta from the top)
 *
 * Each harmonic satisfies on the (x, r) half plane
 *
 *   rho c dT_n/dt = (1 / r) d/dr(k r dT_n/dr) + d/dx(k dT_n/dx) - k n^2 T_n / r^2.
 *
 * Linear triangular ring elements (weak form with the weight r, all terms divided by pi):
 *
 *   K_n = w_n int k (grad N_i . grad N_j + n^2 N_i N_j / r^2) r dA,   C_n = w_n int rho c N_i N_j r dA,
 *
 * with w_0 = 2 and w_n = 1. For n >= 1 the amplitude is zero on the axis (nodes with r = 0 are constrained).
 */
#pragma once

#include <functional>
#include <utility>
#include <vector>

#include "thermal/network.hpp"

namespace rd {
namespace thermal {

// Triangular mesh of the (x, r) section. Triangles are stored counter-clockwise. The surface edges exclude the edges
// on the axis and have midpoints, outward normals and lengths.
struct Mesh {
    Eigen::MatrixX2d nodes;  // (x, r)
    Eigen::MatrixX3i tris;
    Vec area;
    Eigen::VectorXi region;  // material of every triangle
    Eigen::MatrixX2i bedges;
    Vec blen;
    Eigen::MatrixX2d bmid, bnormal;
    std::vector<char> enclosed;  // 1 for a surface edge on the wall of a closed cavity
    // stepped mesh: limits and radii of the intervals (empty for a mesh given by nodes and triangles)
    std::vector<double> xs, ro, ri;

    Mesh() = default;
    Mesh(const Eigen::MatrixX2d& nodes, const Eigen::MatrixX3i& tris, const Eigen::VectorXi& region = {});
    // Stepped hollow or solid section: limits xs, outer radius ro and bore radius ri of each interval. A tensor grid
    // with cells of at most hx by hr is split into triangles.
    static Mesh stepped(const std::vector<double>& xs, const std::vector<double>& ro, const std::vector<double>& ri,
                        double hx, double hr);

    // surface edges with fn(x, r, nx, nr) true (midpoint and outward normal)
    std::vector<int> select(const std::function<bool(double, double, double, double)>& fn) const;
    double volume() const;
    // radial intervals (r_a, r_b) of the metal at the station x
    std::vector<std::pair<double, double>> intervals(double x) const;
    // element and area coordinates of a point; the element is -1 outside the mesh
    int locate(double x, double r, Eigen::Vector3d& bary) const;
    // linear interpolation of a nodal field; NaN outside the mesh
    double interpolate(const Eigen::Ref<const Vec>& field, double x, double r) const;

private:
    void edges();
    mutable std::vector<std::pair<int, int>> outline_;  // all edges of one triangle only, for intervals()
    // search grid of locate()
    mutable std::vector<std::vector<int>> bins_;
    mutable int nbx_ = 0, nbr_ = 0;
    mutable double bx0_ = 0.0, br0_ = 0.0, bdx_ = 1.0, bdr_ = 1.0;
    void build_bins() const;
};

class Level2 : public HarmonicModel {
public:
    // materials are indexed by Mesh::region
    Level2(const Mesh& mesh, const std::vector<Material>& materials, int nharm = 1, double theta = 1.0,
           double T_offset = T_ZERO);

    Mesh mesh;
    std::vector<Material> mats;

    void volume_matrices(const Vec& T0, std::vector<SpMat>& C, std::vector<SpMat>& K) override;
    void film_surface(const Film& f, SpMat& B, Vec& b, std::vector<Vec>& S) override;
    std::vector<int> constrained(int n) const override;

    // Surface edges of a film (Where::edges, Where::test, or the surface kinds; see edge_kind). The walls of closed
    // cavities belong to no surface kind.
    std::vector<int> film_edges(const Film& f) const;
    // Kind of the surface at an edge: OUTER or BORE from the radial normal; a face normal to the axis is OUTER at or
    // above the smaller outer radius of the two sides, BORE below it, and END at the two ends of the rotor.
    Where::Surface edge_kind(double x, double r, double nx, double nr) const;
    // surface area [m^2] of a film
    double film_area(const Film& f);

    // int f(T0) T_n(x, r) r^2 dr over the metal at the station x (section moment of harmonic n divided by pi) and
    // int r^3 dr (= I / pi) over the same radii. weight_fn(T0) multiplies the integrand (empty: 1); r_cut (NaN: none)
    // limits the radii. Composite 3-point Gauss rule on every radial interval.
    void section_moment(double x, int n, const Vec& uu, double r_cut, const std::function<double(double)>& weight_fn,
                        double& num, double& den) const;
    // mean of T0 over the metal section at x, weighted with the radius
    double mean_T0(double x, const Vec& uu, double r_cut) const;
    double surface_harmonic(double x, double r, int n, const Vec& uu) const;

private:
    std::vector<Eigen::Matrix3d> Kc_, Mr_, Mi_;
    std::vector<int> axis_;
    std::vector<SpMat> Cs_, Ks_;  // matrices of constant materials
    double hmesh_ = 0.0, xa_ = 0.0, xb_ = 0.0;
};

}  // namespace thermal
}  // namespace rd
