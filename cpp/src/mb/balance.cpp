/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * balance.cpp - see balance.hpp.
 */
#include "mb/balance.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

#include <Eigen/SparseLU>

#include "mb/dynamics.hpp"
#include "mb/loose.hpp"

namespace rd {

// largest distance of a node or of the mass center of a body from the first node
static double model_size(const Model& m) {
    double size = 0.0;
    if (m.nodes.empty()) return 1.0;
    const Eigen::Vector3d x0 = m.nodes[0].x0;
    for (const Node& n : m.nodes) size = std::max(size, (n.x0 - x0).norm());
    for (const RigidBody& b : m.bodies) size = std::max(size, (m.nodes[b.node].x0 + b.c - x0).norm());
    return size > 0.0 ? size : 1.0;
}

double largest_move(const Model& m, const Vec& a, const Vec& b) {
    const double size = model_size(m);
    double move = 0.0;
    for (const Node& n : m.nodes) {
        if (n.fixed) continue;
        move = std::max(move, (b.segment<3>(n.dof) - a.segment<3>(n.dof)).norm() / size);
        move = std::max(move, (b.segment<3>(n.dof + 3) - a.segment<3>(n.dof + 3)).norm());
    }
    return std::isfinite(move) ? move : std::numeric_limits<double>::infinity();
}

// momenta of the beams and bodies at rest in the frame
static void take_rest(const Model& m, Vec& y) {
    const auto momenta = [&](const Mat6& M, const Eigen::Matrix3d& R, const Eigen::Vector3d& x, bool spatial) {
        Vec6 v;
        v << R.transpose() * (m.va + m.wa.cross(x)), R.transpose() * m.wa;
        Vec6 ph = M * v;
        if (spatial) ph << R * Eigen::Vector3d(ph.head<3>()), R * Eigen::Vector3d(ph.tail<3>());
        return ph;
    };
    for (const GebElement& e : m.elems) {
        const Eigen::Matrix3d R = rotmat(Eigen::Vector3d(y.segment<3>(e.dof + 3))) * e.Cref * e.R0;
        y.segment<6>(e.dof + 12) = momenta(e.Minv.inverse(), R, e.rc + y.segment<3>(e.dof), e.spatial);
    }
    for (const RigidBody& b : m.bodies) {
        const Node& n = m.nodes[b.node];
        const Eigen::Vector3d u = n.fixed ? Eigen::Vector3d::Zero().eval() : y.segment<3>(n.dof).eval();
        const Eigen::Vector3d th = n.fixed ? Eigen::Vector3d::Zero().eval() : y.segment<3>(n.dof + 3).eval();
        y.segment<6>(b.dof) = momenta(b.Mass, rotmat(th) * n.Cref, n.x0 + u, b.spatial);
    }
}

static Growth find_growing(const Model& m, const Vec& y, double lam, int low) {
    struct Hold {  // engines and governors hold their states, as in the static solution
        const Model& m;
        const bool was;
        explicit Hold(const Model& m_) : m(m_), was(m_.hold_states) { m.hold_states = true; }
        ~Hold() { m.hold_states = was; }
    } hold(m);
    Growth g;
    const Vec yd = Vec::Zero(m.ndof);
    Eigen::SparseMatrix<double> K, D;
    linearize(m, y, yd, lam, K, D);
    int nc = 0;  // unknowns with rates
    for (int k = 0; k < D.outerSize(); ++k) {
        bool any = false;
        for (Eigen::SparseMatrix<double>::InnerIterator it(D, k); it; ++it) any = any || it.value() != 0.0;
        nc += any;
    }
    if (nc == 0) return g;
    const bool dense = nc <= 60;
    const Modes near = dense ? modes(m, y, yd, lam) : modes_sparse(m, y, yd, lam, low, 0.0, 0, 1e-9, 100);
    if (near.s.empty()) return g;
    std::vector<double> size;
    for (const std::complex<double>& s : near.s) size.push_back(std::abs(s));
    std::sort(size.begin(), size.end());
    const double top = size[std::min(size.size(), size_t(low)) - 1];
    std::vector<std::pair<double, Vec>> found;
    const auto collect = [&](const Modes& md, double lo, double hi) {
        for (size_t k = 0; k < md.s.size(); ++k) {
            const double rate = md.s[k].real();
            if (!(rate > lo && rate <= hi) || std::fabs(md.s[k].imag()) > 1e-6 * rate) continue;
            // the vector of a real eigenvalue is real apart from a common phase
            Eigen::Index i = 0;
            md.shape.col(k).cwiseAbs().maxCoeff(&i);
            const Eigen::VectorXd x = (md.shape.col(k) * (std::abs(md.shape(i, k)) / md.shape(i, k))).real();
            Vec v = Vec::Zero(m.ndof);
            for (size_t j = 0; j < md.rate_dofs.size(); ++j) v[md.rate_dofs[j]] = x[j];
            found.push_back({rate, v});
        }
    };
    if (dense) {  // all eigenvalues; those of the constraints come out far above the others
        collect(near, 1e-6 * top, 1e4 * top);
    } else {
        collect(near, 1e-6 * top, std::numeric_limits<double>::infinity());
        // a positive eigenvalue below twice the shift is nearer to it than all that are not real
        if (found.empty() && top > 0.0 && nc <= 2000)
            collect(modes_sparse(m, y, yd, lam, 2, 2.0 * top, 0, 1e-9, 100), 1e-6 * top, 4.0 * top);
    }
    if (found.empty()) return g;
    std::sort(found.begin(), found.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
    // the unknowns without rates belong to the vector through K v = -rate D v
    K.makeCompressed();
    Eigen::SparseLU<Eigen::SparseMatrix<double>, Eigen::COLAMDOrdering<int>> lu;
    lu.compute(K);
    g.shapes = Eigen::MatrixXd::Zero(m.ndof, found.size());
    for (size_t k = 0; k < found.size(); ++k) {
        g.rates.push_back(found[k].first);
        if (lu.info() == Eigen::Success) g.shapes.col(k) = lu.solve(Vec(-found[k].first * (D * found[k].second)));
    }
    return g;
}

Growth growing_motions(const Model& m, const Vec& y, double lam, int low) {
    try {
        return find_growing(m, y, lam, low);
    } catch (const std::runtime_error&) {
        return Growth();
    }
}

// the state in which the model comes to rest from y; no step is taken at a rate below least. false if it does not
static bool come_to_rest(Newton& nw, const Model& m, Vec& y, double lam, double least, double tol, int& iters) {
    double s = std::max(least, m.wa.norm() > 0.0 ? m.wa.norm() : 1.0), before = 0.0;
    int stronger = 0;
    for (int step = 0; step < 400; ++step) {
        take_rest(m, y);
        Vec y1 = y, ya = y, yda = Vec::Zero(m.ndof);
        double move = std::numeric_limits<double>::infinity();
        try {
            const NewtonResult r = nw.solve(m, y1, ya, yda, 1.0, s, lam);
            iters += r.iters;
            if (r.converged) move = largest_move(m, y, y1);
        } catch (const std::runtime_error&) {
        }
        // under a constant force the motion of a step is proportional to 1 / s^2
        const double aim = std::sqrt(move / 0.2);
        if (!(move <= 0.3)) {
            if (++stronger > 60) return false;
            s *= std::min(aim, 4.0);
            before = 0.0;
            continue;
        }
        y = y1;
        if (move <= tol && move <= before) return true;  // the motion becomes smaller only near the equilibrium
        before = move;
        s = std::max(least, s * std::min(std::max(aim, 0.5), 1.0));
    }
    return false;
}

bool stable_balance(Newton& nw, const Model& m, const Vec& start, Vec& y, double lam, int low, NewtonResult& res) {
    Vec at = start;
    double least = 0.0, tol = 1e-2;
    int iters = 0;
    for (int round = 0; round < 8; ++round) {
        if (!come_to_rest(nw, m, at, lam, least, tol, iters)) return false;
        Vec z = at, za = at, zda = Vec::Zero(m.ndof);
        NewtonResult r;
        try {
            r = nw.solve(m, z, za, zda, 1.0, 0.0, lam);
        } catch (const std::runtime_error&) {
        }
        iters += r.iters;
        if (!r.converged || largest_move(m, at, z) > 0.3) {  // not near enough
            tol *= 0.1;
            continue;
        }
        const Loose left = loose_parts(m, z, lam);
        if (!left.motions.empty() || !left.joints.empty()) return false;
        const Growth g = growing_motions(m, z, lam, low);
        const bool leaves = largest_move(m, start, z) > 1e-3;
        if (g.rates.empty() || !leaves) {
            y = z;
            r.iters = iters + res.iters;
            r.load_held = res.load_held;
            res = r;
            return true;
        }
        // an equilibrium that is not stable: the steps go on from a state beside it, toward the start, at rates above
        // that of its growth, which lead away from it
        least = std::max(1.5 * g.rates[0], 2.0 * least);
        at = z;
        for (int k = 0; k < g.shapes.cols(); ++k) {
            const Vec d = g.shapes.col(k);
            double back = 0.0;
            for (const Node& n : m.nodes)
                if (!n.fixed)
                    back += d.segment<3>(n.dof + 3).dot(start.segment<3>(n.dof + 3) - z.segment<3>(n.dof + 3));
            const double size = largest_move(m, Vec::Zero(m.ndof), d);
            if (size > 0.0) at += (back < 0.0 ? -0.1 : 0.1) / size * d;
        }
    }
    return false;
}

}  // namespace rd
