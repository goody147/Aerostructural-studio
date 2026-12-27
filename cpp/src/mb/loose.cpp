/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * loose.cpp - see loose.hpp.
 */
#include "mb/loose.hpp"

#include <algorithm>
#include <cmath>
#include <random>

#include <Eigen/Dense>
#include <Eigen/SparseLU>

namespace rd {

// columns in echelon form: each column has the value 1 at a row of its own, where all others are zero
static void echelon(Eigen::MatrixXd& A) {
    for (int k = 0; k < A.cols(); ++k) {
        Eigen::Index row = 0, col = 0;
        const double largest = A.rightCols(A.cols() - k).cwiseAbs().maxCoeff(&row, &col);
        if (!(largest > 0.0)) return;
        A.col(k).swap(A.col(k + col));
        A.col(k) /= A(row, k);
        for (int j = 0; j < A.cols(); ++j)
            if (j != k) A.col(j) -= A(row, j) * A.col(k);
    }
}

typedef Eigen::SparseMatrix<double> SpMat;
typedef Eigen::SparseLU<SpMat, Eigen::COLAMDOrdering<int>> SpLU;

// factors of A + e D, D a diagonal of random numbers near 1 and e = 1e-13, which exist for a singular A as well
static bool factorize(const SpMat& A, std::mt19937& gen, SpLU& lu) {
    const int n = int(A.cols());
    std::uniform_real_distribution<double> U(0.5, 1.5);
    SpMat B(n, n);
    std::vector<Eigen::Triplet<double>> d;
    for (int i = 0; i < n; ++i) d.emplace_back(i, i, 1e-13 * U(gen));
    B.setFromTriplets(d.begin(), d.end());
    B += A;
    B.makeCompressed();
    lu.compute(B);
    return lu.info() == Eigen::Success;
}

// orthonormal basis of the null space of a square matrix with largest entries of 1 in its rows and columns: subspace
// iteration with the inverse of A + e D (above), whose largest eigenvalues belong to the null space, and in the
// subspace the vectors x with |A x| <= 1e-11 |x|
static Eigen::MatrixXd null_space(const SpMat& A) {
    const int n = int(A.cols());
    std::mt19937 gen(20261227u);
    std::uniform_real_distribution<double> U(0.5, 1.5);
    SpLU lu;
    Eigen::MatrixXd none(n, 0);
    if (!factorize(A, gen, lu)) return none;
    for (int size = std::min(n, 12);; size = std::min(n, 4 * size)) {
        Eigen::MatrixXd X(n, size);
        for (int j = 0; j < size; ++j)
            for (int i = 0; i < n; ++i) X(i, j) = U(gen) - 1.0;
        for (int pass = 0; pass < 4; ++pass) {
            X = lu.solve(X).eval();
            for (int j = 0; j < size; ++j) X.col(j) /= X.col(j).cwiseAbs().maxCoeff();
            if (!X.allFinite()) return none;
            X = (Eigen::HouseholderQR<Eigen::MatrixXd>(X).householderQ() * Eigen::MatrixXd::Identity(n, size)).eval();
        }
        const Eigen::MatrixXd AX = A * X;
        const Eigen::BDCSVD<Eigen::MatrixXd> svd(AX, Eigen::ComputeThinV);
        int k = 0;
        while (k < size && svd.singularValues()[size - 1 - k] <= 1e-11) ++k;
        if (k < size || size == n || size > 400) return X * svd.matrixV().rightCols(k);
    }
}

// matrix A of the static equations at the state y and their residual r, with rows and columns scaled to largest entries
// of 1, those without entries left as they are; an unknown is scale times that of A. false if an entry is not finite
static bool static_equations(const Model& m, const Vec& y, double lam, SpMat& A, Vec& r, Eigen::VectorXd& scale) {
    const int n = m.ndof;
    Triplets trip;
    const bool hold = m.hold_states;
    m.hold_states = true;
    try {
        assemble(m, y, y, Vec::Zero(n), 1.0, 1.0, 0.0, lam, r, &trip);
    } catch (...) {
        m.hold_states = hold;
        throw;
    }
    m.hold_states = hold;
    A.resize(n, n);
    A.setFromTriplets(trip.begin(), trip.end());
    scale = Eigen::VectorXd::Ones(n);
    for (int pass = 0; pass < 6; ++pass) {
        Eigen::VectorXd a = Eigen::VectorXd::Zero(n), b = Eigen::VectorXd::Zero(n);
        for (int j = 0; j < n; ++j)
            for (SpMat::InnerIterator it(A, j); it; ++it) {
                if (!std::isfinite(it.value())) return false;
                a[it.row()] = std::max(a[it.row()], std::fabs(it.value()));
                b[j] = std::max(b[j], std::fabs(it.value()));
            }
        for (int i = 0; i < n; ++i) {
            a[i] = a[i] > 0.0 ? std::sqrt(a[i]) : 1.0;
            b[i] = b[i] > 0.0 ? std::sqrt(b[i]) : 1.0;
        }
        for (int j = 0; j < n; ++j)
            for (SpMat::InnerIterator it(A, j); it; ++it) it.valueRef() /= a[it.row()] * b[j];
        scale = scale.cwiseQuotient(b);
        r = r.cwiseQuotient(a).eval();
    }
    A.makeCompressed();
    return r.allFinite();
}

Vec change_to_balance(const Model& m, const Vec& y, double lam) {
    SpMat A;
    Vec r;
    Eigen::VectorXd scale;
    if (m.ndof == 0 || !static_equations(m, y, lam, A, r, scale)) return Vec();
    const double load = r.cwiseAbs().maxCoeff();
    std::mt19937 gen(20261227u);
    SpLU lu;
    if (!(load > 0.0) || !factorize(A, gen, lu)) return Vec();
    const Vec x = lu.solve(-r);
    if (!x.allFinite() || (A * x + r).cwiseAbs().maxCoeff() > 1e-6 * load) return Vec();
    return x.cwiseProduct(scale);
}

Loose loose_parts(const Model& m, const Vec& y, double lam, int max_unknowns) {
    Loose out;
    const int n = m.ndof;
    SpMat A;
    Vec r;
    Eigen::VectorXd scale;
    if (n == 0 || n > max_unknowns || !static_equations(m, y, lam, A, r, scale)) return out;
    Eigen::MatrixXd Z = null_space(A);
    const int nn = int(Z.cols());
    if (nn == 0) return out;
    // unknowns of the nodes: displacements divided by the size of the model, and rotations
    double size = 0.0;
    for (const Node& a : m.nodes) size = std::max(size, (a.x0 - m.nodes[0].x0).norm());
    if (!(size > 0.0)) size = 1.0;
    std::vector<int> free;
    for (size_t k = 0; k < m.nodes.size(); ++k)
        if (!m.nodes[k].fixed) free.push_back(int(k));
    for (int k = 0; k < nn; ++k) {
        for (int node : free)
            for (int i = 0; i < 6; ++i) {
                double& z = Z(m.nodes[node].dof + i, k);
                z *= scale[m.nodes[node].dof + i] / (i < 3 ? size : 1.0);
            }
        const double largest = Z.col(k).cwiseAbs().maxCoeff();
        if (!(largest > 0.0) || !std::isfinite(largest)) return out;
        Z.col(k) /= largest;
    }
    Eigen::MatrixXd U(6 * free.size(), nn);
    for (size_t k = 0; k < free.size(); ++k) U.middleRows<6>(6 * k) = Z.middleRows<6>(m.nodes[free[k]].dof);
    const Eigen::JacobiSVD<Eigen::MatrixXd> svd(U, Eigen::ComputeFullV);
    int moving = 0;
    while (moving < svd.singularValues().size() && svd.singularValues()[moving] > 1e-8) ++moving;
    Eigen::MatrixXd M = U * svd.matrixV().leftCols(moving);
    for (int k = 0; k < moving; ++k) M.col(k) /= svd.singularValues()[k];
    echelon(M);
    for (int k = 0; k < moving; ++k) {
        LooseMotion a;
        double turn = 0.0, move = 0.0;
        for (size_t j = 0; j < free.size(); ++j) {
            move = std::max(move, M.block<3, 1>(6 * j, k).norm());
            turn = std::max(turn, M.block<3, 1>(6 * j + 3, k).norm());
        }
        a.turns = turn > 1e-6 * move;
        for (size_t j = 0; j < free.size(); ++j) {
            const Eigen::Vector3d u = M.block<3, 1>(6 * j, k), th = M.block<3, 1>(6 * j + 3, k);
            const bool turned = th.norm() > 1e-6 * turn && a.turns;
            if (!turned && !(u.norm() > 1e-6 * std::max(move, turn))) continue;
            a.nodes.push_back(free[j]);
            if (a.turns && !turned) continue;  // moved by a part that turns
            Eigen::Vector3d d = (a.turns ? th : u).normalized();
            if (a.axis.norm() == 0.0) {
                Eigen::Index i;
                d.cwiseAbs().maxCoeff(&i);
                a.axis = d[i] < 0.0 ? (-d).eval() : d;
            } else if (a.axis.cross(d).norm() > 1e-4) {
                a.same_axis = false;
            }
        }
        if (a.turns && a.same_axis) {
            double fastest = 0.0;
            for (int node : a.nodes) {
                const size_t j = size_t(std::find(free.begin(), free.end(), node) - free.begin());
                a.speeds.push_back(M.block<3, 1>(6 * j + 3, k).dot(a.axis));
                if (std::fabs(a.speeds.back()) > (1.0 + 1e-6) * std::fabs(fastest)) fastest = a.speeds.back();
            }
            for (double& w : a.speeds) w /= fastest;
        }
        if (!a.nodes.empty()) out.motions.push_back(a);
    }
    // vectors without a motion of a node: reactions that the equations do not determine
    if (moving < nn && !m.joints.empty()) {
        Eigen::MatrixXd F = Z * svd.matrixV().rightCols(nn - moving);
        std::vector<int> owner(n, -1);
        for (size_t k = 0; k < m.joints.size(); ++k)
            for (int i = 0; i < m.joints[k].nc; ++i) owner[m.joints[k].dof + i] = int(k);
        for (int i = 0; i < n; ++i)
            if (owner[i] < 0) F.row(i).setZero();
        echelon(F);
        for (int k = 0; k < F.cols(); ++k) {
            const double largest = F.col(k).cwiseAbs().maxCoeff();
            std::vector<int> set;
            for (int i = 0; i < n && largest > 0.0; ++i)
                if (std::fabs(F(i, k)) > 1e-6 * largest) set.push_back(owner[i]);
            std::sort(set.begin(), set.end());
            set.erase(std::unique(set.begin(), set.end()), set.end());
            if (!set.empty() && std::find(out.joints.begin(), out.joints.end(), set) == out.joints.end())
                out.joints.push_back(set);
        }
    }
    return out;
}

}  // namespace rd
