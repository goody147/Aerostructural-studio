/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * solid_bending.cpp - bending flexibility of a body of revolution from its solid (solid_bending.hpp).
 */
#include "geom/solid_bending.hpp"

#include <Eigen/Dense>
#include <Eigen/SparseCholesky>
#include <algorithm>
#include <cmath>
#include <map>
#include <stdexcept>

namespace rd {
namespace geom {

namespace {

const double kPi = 3.141592653589793238463;
typedef Eigen::Matrix<double, 6, 18> StrainMatrix;
typedef Eigen::Matrix<double, 6, 6> Matrix6;
typedef Eigen::Matrix<double, 18, 1> Vector18;
typedef Eigen::SparseMatrix<double> SpMat;

// Gauss points on (0, 1)
const double kG[3] = {0.5 * (1.0 - 0.774596669241483377036), 0.5, 0.5 * (1.0 + 0.774596669241483377036)};
const double kW[3] = {5.0 / 18.0, 4.0 / 9.0, 5.0 / 18.0};

// Triangle with straight sides; nodes 0 to 2 at the corners, 3 to 5 at the middle of the sides 01, 12 and 20.
struct Triangle {
    double x[3], r[3], area2;  // area2: twice the area
    double dx[3], dr[3];       // derivatives of the area coordinates

    Triangle(const Point& a, const Point& b, const Point& c) : x{a.x, b.x, c.x}, r{a.r, b.r, c.r} {
        area2 = (x[1] - x[0]) * (r[2] - r[0]) - (x[2] - x[0]) * (r[1] - r[0]);
        for (int i = 0; i < 3; ++i) {
            const int j = (i + 1) % 3, k = (i + 2) % 3;
            dx[i] = (r[j] - r[k]) / area2;
            dr[i] = (x[k] - x[j]) / area2;
        }
    }
    // strains e_rr, e_tt, e_xx (cos t), g_rt, g_tx (sin t), g_rx (cos t) from U, V, W of the six nodes, at the area
    // coordinates L; the radius of the point is returned
    double strains(const double* L, StrainMatrix& B) const {
        const double rad = L[0] * r[0] + L[1] * r[1] + L[2] * r[2];
        B.setZero();
        for (int n = 0; n < 6; ++n) {
            double N, Nx, Nr;
            if (n < 3) {
                N = L[n] * (2.0 * L[n] - 1.0);
                Nx = (4.0 * L[n] - 1.0) * dx[n];
                Nr = (4.0 * L[n] - 1.0) * dr[n];
            } else {
                const int i = n - 3, j = (n - 2) % 3;
                N = 4.0 * L[i] * L[j];
                Nx = 4.0 * (L[i] * dx[j] + L[j] * dx[i]);
                Nr = 4.0 * (L[i] * dr[j] + L[j] * dr[i]);
            }
            const int u = 3 * n, v = u + 1, w = u + 2;
            const double h = N / rad;
            B(0, u) = Nr;
            B(1, u) = h, B(1, v) = h;
            B(2, w) = Nx;
            B(3, u) = -h, B(3, v) = Nr - h;
            B(4, v) = Nx, B(4, w) = -h;
            B(5, u) = Nx, B(5, w) = Nr;
        }
        return rad;
    }
};

Matrix6 elasticity(double E, double nu) {
    const double lam = E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu)), mu = E / (2.0 * (1.0 + nu));
    Matrix6 D = Matrix6::Zero();
    D.topLeftCorner<3, 3>().setConstant(lam);
    D.diagonal() << lam + 2.0 * mu, lam + 2.0 * mu, lam + 2.0 * mu, mu, mu, mu;
    return D;
}

}  // namespace

SolidBending::SolidBending(const TriMesh& mesh, const std::function<void(double, double&, double&)>& material) {
    const int ne = int(mesh.tris.size());
    if (ne == 0) throw std::runtime_error("the mesh of the solid has no element");
    // nodes at the middle of the sides
    std::vector<Point> nodes = mesh.nodes;
    std::map<std::pair<int, int>, int> middle;
    std::vector<std::array<int, 6>> conn(ne);
    double xa = nodes[mesh.tris[0][0]].x, xb = xa, r_max = 0.0;
    for (int e = 0; e < ne; ++e)
        for (int i = 0; i < 3; ++i) {
            const int a = mesh.tris[e][i], b = mesh.tris[e][(i + 1) % 3];
            const auto key = std::make_pair(std::min(a, b), std::max(a, b));
            const auto it = middle.find(key);
            conn[e][i] = a;
            if (it == middle.end()) {
                conn[e][3 + i] = middle[key] = int(nodes.size());
                nodes.push_back({0.5 * (nodes[a].x + nodes[b].x), 0.5 * (nodes[a].r + nodes[b].r)});
            } else {
                conn[e][3 + i] = it->second;
            }
            xa = std::min(xa, nodes[a].x);
            xb = std::max(xb, nodes[a].x);
            r_max = std::max(r_max, nodes[a].r);
        }
    const double tol = 1e-9 * (xb - xa);
    std::vector<char> used(nodes.size(), 0);
    for (const auto& c : conn)
        for (int n : c) used[n] = 1;

    // sides on the end faces and the stress of a unit moment there
    struct Side {
        int e, i;
        double sign;
    };
    std::vector<Side> sides;
    double inertia[2] = {0.0, 0.0};
    int held = -1;  // node without displacement: the outermost one of the left face
    for (int e = 0; e < ne; ++e)
        for (int i = 0; i < 3; ++i) {
            const Point &p = nodes[conn[e][i]], &q = nodes[conn[e][(i + 1) % 3]];
            for (int k = 0; k < 2; ++k) {
                const double x = k == 0 ? xa : xb;
                if (std::fabs(p.x - x) > tol || std::fabs(q.x - x) > tol) continue;
                sides.push_back({e, i, k == 0 ? -1.0 : 1.0});
                inertia[k] += kPi / 4.0 * std::fabs(std::pow(p.r, 4) - std::pow(q.r, 4));
                for (int n : {conn[e][i], conn[e][(i + 1) % 3]})
                    if (k == 0 && (held < 0 || nodes[n].r > nodes[held].r)) held = n;
            }
        }
    if (!(inertia[0] > 0.0) || !(inertia[1] > 0.0))
        throw std::runtime_error("the outline needs a face normal to the axis at both ends for the bending moment");

    // unknowns: on the axis V = -U and W = 0
    std::vector<std::array<int, 3>> id(nodes.size(), {-1, -1, -1});
    std::vector<double> sign_v(nodes.size(), 1.0);
    int n = 0;
    for (size_t k = 0; k < nodes.size(); ++k) {
        if (!used[k]) continue;
        if (nodes[k].r <= 1e-12 * r_max) {
            id[k] = {n, n, -1};
            sign_v[k] = -1.0;
            ++n;
        } else if (int(k) == held) {
            id[k][1] = n++;
        } else {
            for (int c = 0; c < 3; ++c) id[k][c] = n++;
        }
    }
    unknowns_ = n;
    auto dofs = [&](int e, int* d, double* s) {
        for (int q = 0; q < 6; ++q)
            for (int c = 0; c < 3; ++c) {
                d[3 * q + c] = id[conn[e][q]][c];
                s[3 * q + c] = c == 1 ? sign_v[conn[e][q]] : 1.0;
            }
    };

    // stiffness with 7 points per element (exact to the fifth degree)
    const double s15 = std::sqrt(15.0);
    const double p1 = (6.0 - s15) / 21.0, p2 = (6.0 + s15) / 21.0, w1 = (155.0 - s15) / 1200.0,
                 w2 = (155.0 + s15) / 1200.0;
    const double L7[7][3] = {{1.0 / 3, 1.0 / 3, 1.0 / 3}, {p1, p1, 1 - 2 * p1}, {p1, 1 - 2 * p1, p1},
                             {1 - 2 * p1, p1, p1},        {p2, p2, 1 - 2 * p2}, {p2, 1 - 2 * p2, p2},
                             {1 - 2 * p2, p2, p2}};
    const double W7[7] = {9.0 / 40, w1, w1, w1, w2, w2, w2};
    std::vector<Eigen::Triplet<double>> entries;
    entries.reserve(size_t(ne) * 171);
    std::vector<Triangle> tri;
    std::vector<Matrix6> law(ne);
    int d[18];
    double s[18];
    StrainMatrix B;
    for (int e = 0; e < ne; ++e) {
        const Point &a = nodes[conn[e][0]], &b = nodes[conn[e][1]], &c = nodes[conn[e][2]];
        tri.emplace_back(a, b, c);
        double E = 0.0, nu = 0.0;
        material((a.x + b.x + c.x) / 3.0, E, nu);
        law[e] = elasticity(E, nu);
        Eigen::Matrix<double, 18, 18> K = Eigen::Matrix<double, 18, 18>::Zero();
        for (int g = 0; g < 7; ++g) {
            const double r = tri[e].strains(L7[g], B);
            K.noalias() += (kPi * r * W7[g] * 0.5 * tri[e].area2) * (B.transpose() * (law[e] * B));
        }
        dofs(e, d, s);
        for (int i = 0; i < 18; ++i)
            for (int j = 0; j < 18; ++j)
                if (d[i] >= 0 && d[j] >= 0 && d[i] >= d[j]) entries.emplace_back(d[i], d[j], s[i] * s[j] * K(i, j));
    }
    Eigen::VectorXd f = Eigen::VectorXd::Zero(n);
    for (const Side& q : sides) {
        const int c[3] = {conn[q.e][q.i], conn[q.e][3 + q.i], conn[q.e][(q.i + 1) % 3]};
        const double r0 = nodes[c[0]].r, r1 = nodes[c[2]].r, I = inertia[q.sign < 0.0 ? 0 : 1];
        for (int g = 0; g < 3; ++g) {
            const double t = kG[g], r = r0 + (r1 - r0) * t;
            const double N[3] = {(1 - t) * (1 - 2 * t), 4 * t * (1 - t), t * (2 * t - 1)};
            for (int i = 0; i < 3; ++i)
                if (id[c[i]][2] >= 0)
                    f[id[c[i]][2]] += q.sign * N[i] * kPi * r * r / I * kW[g] * std::fabs(r1 - r0);
        }
    }
    SpMat K(n, n);
    K.setFromTriplets(entries.begin(), entries.end());
    std::vector<Eigen::Triplet<double>>().swap(entries);
    Eigen::SimplicialLDLT<SpMat, Eigen::Lower, Eigen::AMDOrdering<int>> solver(K);
    if (solver.info() != Eigen::Success) throw std::runtime_error("the bending of the solid has no solution");
    const Eigen::VectorXd u = solver.solve(f);
    rotation_ = f.dot(u);

    // strain energy between neighboring stations of the nodes
    std::vector<double> xs;
    for (const auto& c : mesh.tris)
        for (int k : c) xs.push_back(nodes[k].x);
    std::sort(xs.begin(), xs.end());
    for (double x : xs)
        if (x_.empty() || x - x_.back() > tol) x_.push_back(x);
    x_.back() = xb;
    std::vector<double> cell(x_.size(), 0.0);  // between a station and the next one
    for (int e = 0; e < ne; ++e) {
        const Triangle& T = tri[e];
        dofs(e, d, s);
        Vector18 q;
        for (int i = 0; i < 18; ++i) q[i] = d[i] < 0 ? 0.0 : s[i] * u[d[i]];
        const double lo = std::min({T.x[0], T.x[1], T.x[2]}), hi = std::max({T.x[0], T.x[1], T.x[2]});
        size_t k = size_t(std::upper_bound(x_.begin(), x_.end(), lo + tol) - x_.begin()) - 1;
        for (; k + 1 < x_.size() && x_[k] < hi - tol; ++k)
            for (int gx = 0; gx < 3; ++gx) {
                const double x = x_[k] + (x_[k + 1] - x_[k]) * kG[gx];
                double r[2];
                int m = 0;
                for (int i = 0; i < 3 && m < 2; ++i) {
                    const int j = (i + 1) % 3;
                    if ((T.x[i] - x) * (T.x[j] - x) < 0.0)
                        r[m++] = T.r[i] + (T.r[j] - T.r[i]) * (x - T.x[i]) / (T.x[j] - T.x[i]);
                }
                if (m < 2) continue;
                const double r0 = std::min(r[0], r[1]), dr = std::fabs(r[1] - r[0]);
                for (int gr = 0; gr < 3; ++gr) {
                    const double rad = r0 + dr * kG[gr];
                    double L[3];
                    for (int i = 0; i < 3; ++i) {
                        const int j = (i + 1) % 3;
                        L[i] = (x - T.x[j]) * T.dx[i] + (rad - T.r[j]) * T.dr[i];
                    }
                    T.strains(L, B);
                    const Eigen::Matrix<double, 6, 1> eps = B * q;
                    cell[k] += kPi * rad * kW[gr] * dr * kW[gx] * (x_[k + 1] - x_[k]) * eps.dot(law[e] * eps);
                }
            }
    }
    c_.assign(x_.size(), 0.0);
    for (size_t k = 0; k + 1 < x_.size(); ++k) c_[k + 1] = c_[k] + cell[k];
}

double SolidBending::upto(double x) const {
    if (x <= x_.front()) return 0.0;
    if (x >= x_.back()) return c_.back();
    const size_t k = size_t(std::upper_bound(x_.begin(), x_.end(), x) - x_.begin()) - 1;
    return c_[k] + (c_[k + 1] - c_[k]) * (x - x_[k]) / (x_[k + 1] - x_[k]);
}

double SolidBending::flexibility(double x0, double x1) const { return upto(x1) - upto(x0); }

}  // namespace geom
}  // namespace rd
