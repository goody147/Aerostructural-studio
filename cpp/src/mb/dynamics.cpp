/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * dynamics.cpp - see dynamics.hpp.
 */
#include "mb/dynamics.hpp"

#include "core/krylov.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <random>
#include <stdexcept>

#include <Eigen/Dense>
#include <Eigen/Eigenvalues>

namespace rd {

// rates of a perturbation that does not turn with the spinning parts (dynamics.hpp): the matrix A
static Eigen::SparseMatrix<double> spin_rates(const Model& m, const Vec& y, const Vec& yd) {
    Triplets a;
    auto block = [&](int i0, const Eigen::Vector3d& w, double f) {  // -f w~ on the three unknowns from i0
        const Eigen::Matrix3d S = -f * skew(w);
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                if (S(i, j) != 0.0) a.emplace_back(i0 + i, i0 + j, S(i, j));
    };
    auto committed = [&](int i0) {
        if (y.segment<3>(i0).squaredNorm() != 0.0)
            throw std::runtime_error("modes about a steady spin: the state must hold zero rotation increments");
    };
    for (const GebElement& e : m.elems) {
        committed(e.dof + 3);
        const Eigen::Vector3d w = yd.segment<3>(e.dof + 3);
        const Eigen::Vector3d wm = (e.Cref * e.R0).transpose() * w;
        block(e.dof + 3, w, 0.5);
        if (!e.spatial) {
            block(e.dof + 12, wm, 1.0);
            block(e.dof + 15, wm, 1.0);
        }
        if (e.damp != 0.0) {
            block(e.dof + 6, wm, 1.0);
            block(e.dof + 9, wm, 1.0);
        }
    }
    for (const Node& n : m.nodes) {
        if (n.dof < 0) continue;
        committed(n.dof + 3);
        block(n.dof + 3, yd.segment<3>(n.dof + 3), 0.5);
    }
    for (const RigidBody& b : m.bodies) {
        const Node& n = m.nodes[b.node];
        if (b.spatial || n.dof < 0) continue;
        const Eigen::Vector3d wb = n.Cref.transpose() * yd.segment<3>(n.dof + 3);
        block(b.dof, wb, 1.0);
        block(b.dof + 3, wb, 1.0);
    }
    Eigen::SparseMatrix<double> A(m.ndof, m.ndof);
    A.setFromTriplets(a.begin(), a.end());
    return A;
}

// relative change of a 6 x 6 matrix of a section or a body by the rotation Q of its axes, block by block
static double rotation_change(const Mat6& A, const Eigen::Matrix3d& Q) {
    Mat6 T = Mat6::Zero();
    T.topLeftCorner<3, 3>() = Q;
    T.bottomRightCorner<3, 3>() = Q;
    const Mat6 B = T.transpose() * A * T - A;
    const double n1 = A.topLeftCorner<3, 3>().norm(), n2 = A.bottomRightCorner<3, 3>().norm();
    const double n12 = std::sqrt(n1 * n2);
    double e = 0.0;
    if (n1 > 0.0) e = std::max(e, B.topLeftCorner<3, 3>().norm() / n1);
    if (n2 > 0.0) e = std::max(e, B.bottomRightCorner<3, 3>().norm() / n2);
    if (n12 > 0.0) e = std::max({e, B.topRightCorner<3, 3>().norm() / n12, B.bottomLeftCorner<3, 3>().norm() / n12});
    return e;
}

SpinState spin_state(const Model& m, const Vec& yd) {
    SpinState s;
    for (const GebElement& e : m.elems) s.speed = std::max(s.speed, yd.segment<3>(e.dof + 3).norm());
    for (const Node& n : m.nodes)
        if (n.dof >= 0) s.speed = std::max(s.speed, yd.segment<3>(n.dof + 3).norm());
    if (!(s.speed > 0.0)) return s;
    // a rotation by 1 rad about the spin axis: a matrix that it leaves unchanged is symmetric about the axis
    auto change = [&](const Eigen::Vector3d& w, const Mat6& A1, const Mat6* A2) {
        const Eigen::Matrix3d Q = Eigen::AngleAxisd(1.0, w.normalized()).toRotationMatrix();
        return std::max(rotation_change(A1, Q), A2 ? rotation_change(*A2, Q) : 0.0);
    };
    for (size_t k = 0; k < m.elems.size(); ++k) {
        const GebElement& e = m.elems[k];
        const Eigen::Vector3d wm = (e.Cref * e.R0).transpose() * yd.segment<3>(e.dof + 3);
        if (wm.norm() <= 1e-6 * s.speed) continue;
        const double c = change(wm, e.S, &e.Minv);
        if (c > s.asymmetry) {
            s.asymmetry = c;
            s.elem = int(k);
            s.body = -1;
        }
    }
    for (size_t k = 0; k < m.bodies.size(); ++k) {
        const RigidBody& b = m.bodies[k];
        const Node& n = m.nodes[b.node];
        if (n.dof < 0) continue;
        const Eigen::Vector3d wb = n.Cref.transpose() * yd.segment<3>(n.dof + 3);
        if (wb.norm() <= 1e-6 * s.speed) continue;
        const double c = change(wb, b.Mass, nullptr);
        if (c > s.asymmetry) {
            s.asymmetry = c;
            s.elem = -1;
            s.body = int(k);
        }
    }
    return s;
}

void linearize(const Model& m, const Vec& y, const Vec& yd, double lam, Eigen::SparseMatrix<double>& K,
               Eigen::SparseMatrix<double>& D, bool steady_spin) {
    Vec r;
    Triplets trip;
    K.resize(m.ndof, m.ndof);
    D.resize(m.ndof, m.ndof);
    assemble(m, y, y, yd, 1.0, 1.0, 0.0, lam, r, &trip);
    K.setFromTriplets(trip.begin(), trip.end());
    assemble(m, y, y, yd, 0.0, 0.0, 1.0, lam, r, &trip);
    D.setFromTriplets(trip.begin(), trip.end());
    if (steady_spin) {
        const Eigen::SparseMatrix<double> KA = K + D * spin_rates(m, y, yd);
        K = KA;
    }
}

// Forces, moments, displacements and stiffnesses differ by many orders of magnitude: A becomes diag(row) A diag(col)
// with largest entries near 1. Each pass divides the rows and the columns by the square roots of their largest entries.
// false if a row or a column is empty
template <class Scalar>
static bool equilibrate(Eigen::SparseMatrix<Scalar>& A, Eigen::VectorXd& row, Eigen::VectorXd& col, int passes) {
    typedef typename Eigen::SparseMatrix<Scalar>::InnerIterator Entry;
    const int n = int(A.cols());
    row = col = Eigen::VectorXd::Ones(n);
    for (int pass = 0; pass < passes; ++pass) {
        Eigen::VectorXd r = Eigen::VectorXd::Zero(n), c = Eigen::VectorXd::Zero(n);
        for (int j = 0; j < n; ++j)
            for (Entry it(A, j); it; ++it) {
                const double a = std::abs(it.value());
                r[it.row()] = std::max(r[it.row()], a);
                c[j] = std::max(c[j], a);
            }
        if (!(r.minCoeff() > 0.0 && c.minCoeff() > 0.0)) return false;
        for (int j = 0; j < n; ++j)
            for (Entry it(A, j); it; ++it) it.valueRef() /= std::sqrt(r[it.row()] * c[j]);
        row = row.cwiseQuotient(r.cwiseSqrt());
        col = col.cwiseQuotient(c.cwiseSqrt());
    }
    return true;
}

// condition number of K + sigma D (dynamics.hpp), in real arithmetic for a real shift
template <class Scalar>
static double scaled_condition(const Eigen::SparseMatrix<double>& K, const Eigen::SparseMatrix<double>& D,
                               Scalar sigma) {
    typedef Eigen::SparseMatrix<Scalar> Sp;
    Sp A = K.cast<Scalar>() + sigma * D.cast<Scalar>();
    const int n = int(A.cols());
    const double infinity = std::numeric_limits<double>::infinity();
    Eigen::VectorXd row, col;
    if (!equilibrate(A, row, col, 6)) return infinity;
    A.makeCompressed();
    Eigen::SparseLU<Sp, Eigen::COLAMDOrdering<int>> lu;
    lu.compute(A);
    if (lu.info() != Eigen::Success) return infinity;
    double norm1 = 0.0;
    for (int j = 0; j < n; ++j) {
        double sum = 0.0;
        for (typename Sp::InnerIterator it(A, j); it; ++it) sum += std::abs(it.value());
        norm1 = std::max(norm1, sum);
    }
    // the larger one of the estimates |A| |A^-1 b| / |b| for two pseudo-random vectors b
    std::mt19937 gen(20261226u);
    std::uniform_real_distribution<double> U(-1.0, 1.0);
    double largest = 0.0;
    for (int pass = 0; pass < 2; ++pass) {
        Eigen::Matrix<Scalar, Eigen::Dynamic, 1> b(n);
        for (int i = 0; i < n; ++i) b[i] = U(gen);
        const Eigen::Matrix<Scalar, Eigen::Dynamic, 1> x = lu.solve(b);
        const double estimate = norm1 * x.template lpNorm<1>() / b.template lpNorm<1>();
        if (!(estimate < infinity)) return infinity;  // also if it is not a number
        largest = std::max(largest, estimate);
    }
    return largest;
}

double shift_condition(const Model& m, const Vec& y, const Vec& yd, double lam, std::complex<double> sigma,
                       bool steady_spin) {
    Eigen::SparseMatrix<double> K, D;
    linearize(m, y, yd, lam, K, D, steady_spin);
    return sigma.imag() == 0.0 ? scaled_condition<double>(K, D, sigma.real())
                               : scaled_condition<std::complex<double>>(K, D, sigma);
}

double regular_shift(const Model& m, const Vec& y, const Vec& yd, double lam, bool steady_spin, double& condition) {
    Eigen::SparseMatrix<double> K, D;
    linearize(m, y, yd, lam, K, D, steady_spin);
    condition = scaled_condition<double>(K, D, 0.0);
    double shift = 0.0;
    if (condition < 1e10) return shift;
    for (int k = 0; k <= 8 && !(condition < 1e8); ++k) {
        const double sigma = -std::pow(10.0, 0.5 * k), c = scaled_condition<double>(K, D, sigma);
        if (c < condition) {
            condition = c;
            shift = sigma;
        }
    }
    return shift;
}

// unknowns whose rates appear (columns of D with a nonzero entry) and equations that contain rates (rows)
static void rate_pattern(const Eigen::SparseMatrix<double>& D, std::vector<int>& cols, std::vector<int>& rows) {
    std::vector<char> c(D.cols(), 0), r(D.rows(), 0);
    for (int k = 0; k < D.outerSize(); ++k)
        for (Eigen::SparseMatrix<double>::InnerIterator it(D, k); it; ++it)
            if (it.value() != 0.0) {
                c[it.col()] = 1;
                r[it.row()] = 1;
            }
    cols.clear();
    rows.clear();
    for (int i = 0; i < D.cols(); ++i)
        if (c[i]) cols.push_back(i);
    for (int i = 0; i < D.rows(); ++i)
        if (r[i]) rows.push_back(i);
}

// The constraints give chains of eigenvalues nu = 1 / (sigma - s) = 0, which roundoff turns into small values: |s| from
// 1e6 rad/s upwards. One step of the inverse iteration at such an s tells them from the eigenvalues of the model: for
// one of these it gives 1 / (s - exact value), for one of a chain another small value of the order of 1e-8 s.
class EigenvalueTest {
public:
    EigenvalueTest(const Eigen::SparseMatrix<double>& K, const Eigen::SparseMatrix<double>& D,
                   const std::vector<int>& cols)
        : K_(K.cast<std::complex<double>>()), D_(D.cast<std::complex<double>>()), cols_(cols) {}
    // v: the eigenvector at the rate unknowns
    bool of_the_model(std::complex<double> s, std::complex<double> nu, const Eigen::VectorXcd& v) {
        Eigen::SparseMatrix<std::complex<double>> A = K_ + s * D_;
        Eigen::VectorXd row, col;  // without the scaling, roundoff governs the solution at a large s
        if (!equilibrate(A, row, col, 3)) return true;
        A.makeCompressed();
        if (first_) lu_.analyzePattern(A);
        first_ = false;
        lu_.factorize(A);
        if (lu_.info() != Eigen::Success) return true;  // singular at this s
        Eigen::VectorXcd x = Eigen::VectorXcd::Zero(K_.cols());
        for (size_t j = 0; j < cols_.size(); ++j) x[cols_[j]] = v[j];
        const Eigen::VectorXcd z = lu_.solve((row.asDiagonal() * (D_ * x)).eval());
        std::complex<double> sum = 0.0;
        for (size_t j = 0; j < cols_.size(); ++j) sum += std::conj(v[j]) * col[cols_[j]] * z[cols_[j]];
        const double value = std::abs(sum) / v.squaredNorm();
        return !(value < 100.0 * std::abs(nu) || value < 1e-7);
    }

private:
    const Eigen::SparseMatrix<std::complex<double>> K_, D_;
    const std::vector<int>& cols_;
    Eigen::SparseLU<Eigen::SparseMatrix<std::complex<double>>, Eigen::COLAMDOrdering<int>> lu_;
    bool first_ = true;
};

// doubtful: the size of nu, relative to the largest one, below which an eigenvalue of a model with joints is tested
static Modes dense_modes(const Model& m, const Vec& y, const Vec& yd, double lam, double sigma, bool steady_spin,
                         double doubtful) {
    Eigen::SparseMatrix<double> K, D;
    linearize(m, y, yd, lam, K, D, steady_spin);
    std::vector<int> cols, rows;
    rate_pattern(D, cols, rows);
    const int nc = int(cols.size());
    Eigen::SparseMatrix<double> Ks = K + sigma * D;
    Ks.makeCompressed();
    Eigen::SparseLU<Eigen::SparseMatrix<double>, Eigen::COLAMDOrdering<int>> lu;
    lu.compute(Ks);
    if (lu.info() != Eigen::Success) throw std::runtime_error("modes: K + sigma D is singular; choose a shift");
    Eigen::MatrixXd Dc = Eigen::MatrixXd::Zero(m.ndof, nc);
    Eigen::MatrixXd Dd(D);
    for (int j = 0; j < nc; ++j) Dc.col(j) = Dd.col(cols[j]);
    // B = (K + sigma D)^-1 D on the rate unknowns, eigenvalues nu = 1 / (s - sigma). Columns of D that are linearly
    // dependent (the rate of an unknown fixed by an algebraic equation entering a row only beside another rate, as
    // the stall deviations of aero.hpp) give eigenvalues nu = 0 (s infinite), which roundoff turns into spurious
    // values of |s| near 1e15. With such columns the eigenvalues are taken on the column space of D: with
    // Dc = Q R (rank r, columns scaled to unit length), the nonzero eigenvalues of B = S Q R are those of the r x r
    // matrix R S Q, with the eigenvectors S Q y; without them B itself is used.
    Eigen::VectorXd cn(nc);
    for (int j = 0; j < nc; ++j) cn[j] = Dc.col(j).norm();
    Eigen::ColPivHouseholderQR<Eigen::MatrixXd> qr(Dc * cn.cwiseInverse().asDiagonal());
    qr.setThreshold(1e-10);
    const int rk = int(qr.rank());
    Eigen::VectorXcd nu;
    Eigen::MatrixXcd vec;
    if (rk == nc) {
        const Eigen::MatrixXd X = lu.solve(Dc);
        Eigen::MatrixXd B(nc, nc);
        for (int i = 0; i < nc; ++i) B.row(i) = X.row(cols[i]);
        Eigen::EigenSolver<Eigen::MatrixXd> es(B, true);
        if (es.info() != Eigen::Success) throw std::runtime_error("modes: eigenvalue iteration failed");
        nu = es.eigenvalues();
        vec = es.eigenvectors();
    } else {
        const Eigen::MatrixXd Qr = qr.householderQ() * Eigen::MatrixXd::Identity(m.ndof, rk);
        const Eigen::MatrixXd Rh = qr.matrixR().topRows(rk).triangularView<Eigen::Upper>().toDenseMatrix() *
                                   qr.colsPermutation().transpose() * cn.asDiagonal();
        const Eigen::MatrixXd X = lu.solve(Qr);
        Eigen::MatrixXd SQ(nc, rk);
        for (int i = 0; i < nc; ++i) SQ.row(i) = X.row(cols[i]);
        Eigen::EigenSolver<Eigen::MatrixXd> es(Rh * SQ, true);
        if (es.info() != Eigen::Success) throw std::runtime_error("modes: eigenvalue iteration failed");
        nu = es.eigenvalues();
        vec = SQ.cast<std::complex<double>>() * es.eigenvectors();
        for (int k = 0; k < rk; ++k) vec.col(k).normalize();
    }
    const int nn = int(nu.size());
    const double numax = nu.cwiseAbs().maxCoeff();
    std::vector<int> finite;
    EigenvalueTest test(K, D, cols);
    if (m.joints.empty()) doubtful = std::min(doubtful, 1e-6);
    for (int i = 0; i < nn; ++i) {
        if (!(std::abs(nu[i]) > 1e-13 * numax)) continue;
        const bool pair = i > 0 && nu[i].imag() != 0.0 && nu[i] == std::conj(nu[i - 1]);  // tested with its first value
        if (std::abs(nu[i]) > doubtful * numax ||
            (pair ? !finite.empty() && finite.back() == i - 1
                  : test.of_the_model(sigma - 1.0 / nu[i], nu[i], vec.col(i))))
            finite.push_back(i);
    }
    std::vector<std::complex<double>> s(finite.size());
    for (size_t k = 0; k < finite.size(); ++k) s[k] = sigma - 1.0 / nu[finite[k]];
    std::vector<int> order(finite.size());
    for (size_t k = 0; k < order.size(); ++k) order[k] = int(k);
    std::sort(order.begin(), order.end(), [&](int a, int b) {
        const double ia = std::fabs(s[a].imag()), ib = std::fabs(s[b].imag());
        if (ia != ib) return ia < ib;
        return s[a].real() < s[b].real();
    });
    Modes md;
    md.rate_dofs = cols;
    md.shape.resize(nc, order.size());
    for (size_t k = 0; k < order.size(); ++k) {
        md.s.push_back(s[order[k]]);
        md.shape.col(k) = vec.col(finite[order[k]]);
    }
    return md;
}

Modes modes(const Model& m, const Vec& y, const Vec& yd, double lam, double sigma, bool steady_spin) {
    return dense_modes(m, y, yd, lam, sigma, steady_spin, 1e-2);
}

// ------------------------------------------------------------------------------------- sparse eigen solution
typedef std::complex<double> cplx;

// exchange the adjacent diagonal entries k and k + 1 of the upper-triangular T by a plane unitary transformation G,
// T <- G^H T G, Q <- Q G (as LAPACK ztrexc). The first column of G is the eigenvector of the 2 x 2 block for the
// eigenvalue T(k+1,k+1).
static void schur_swap(Eigen::MatrixXcd& T, Eigen::MatrixXcd& Q, int k) {
    const cplx t11 = T(k, k), t22 = T(k + 1, k + 1);
    Eigen::Vector2cd x(T(k, k + 1), t22 - t11);
    const double nx = x.norm();
    if (nx == 0.0) return;  // equal and uncoupled entries
    x /= nx;
    Eigen::Matrix2cd G;
    G << x(0), -std::conj(x(1)), x(1), std::conj(x(0));
    T.middleRows(k, 2) = G.adjoint() * T.middleRows(k, 2);
    T.middleCols(k, 2) = T.middleCols(k, 2) * G;
    Q.middleCols(k, 2) = Q.middleCols(k, 2) * G;
    T(k + 1, k) = 0.0;
    T(k, k) = t22;
    T(k + 1, k + 1) = t11;
}

// move the nsel diagonal entries of largest magnitude to the leading positions, in decreasing magnitude
static void schur_sort(Eigen::MatrixXcd& T, Eigen::MatrixXcd& Q, int nsel) {
    const int n = int(T.rows());
    for (int p = 0; p < std::min(nsel, n - 1); ++p) {
        int best = p;
        for (int i = p + 1; i < n; ++i)
            if (std::abs(T(i, i)) > std::abs(T(best, best))) best = i;
        for (int i = best; i > p; --i) schur_swap(T, Q, i - 1);
    }
}

// unit eigenvector of the upper-triangular T for the eigenvalue T(i, i) (back substitution, as LAPACK ztrevc)
static Eigen::VectorXcd triangular_eigenvector(const Eigen::MatrixXcd& T, int i) {
    Eigen::VectorXcd y = Eigen::VectorXcd::Zero(T.rows());
    const cplx t = T(i, i);
    const double smin = std::max(1e-16 * std::abs(t), 1e-300);
    y[i] = 1.0;
    for (int j = i - 1; j >= 0; --j) {
        cplx sum = 0.0;
        for (int l = j + 1; l <= i; ++l) sum += T(j, l) * y[l];
        cplx d = T(j, j) - t;
        if (std::abs(d) < smin) d = smin;
        y[j] = -sum / d;
    }
    return y / y.norm();
}

// eigenvalues of largest magnitude of an operator (core/krylov.hpp)
int krylov_schur(int n, const std::function<void(const Eigen::VectorXcd&, Eigen::VectorXcd&)>& op, int nev, int ncv,
                 double tol, int maxit, std::vector<cplx>& theta, Eigen::MatrixXcd& X, int& nops) {
    Eigen::MatrixXcd V = Eigen::MatrixXcd::Zero(n, ncv + 1), H = Eigen::MatrixXcd::Zero(ncv + 1, ncv), T, Q;
    std::mt19937 gen(20261215u);
    std::uniform_real_distribution<double> U(-1.0, 1.0);
    auto random_vector = [&]() {
        Eigen::VectorXcd v(n);
        for (int i = 0; i < n; ++i) v[i] = cplx(U(gen), U(gen));
        return v;
    };
    Eigen::VectorXcd w = random_vector(), h, h2;
    V.col(0) = w / w.norm();
    const int nr = std::min(ncv - 1, nev + std::max(1, (ncv - nev) / 2));
    int k = 0, nconv = 0;
    nops = 0;
    Eigen::RowVectorXcd b;
    for (int it = 0; it < maxit; ++it) {
        for (int j = k; j < ncv; ++j) {
            op(V.col(j), w);
            ++nops;
            h = V.leftCols(j + 1).adjoint() * w;
            w -= V.leftCols(j + 1) * h;
            h2 = V.leftCols(j + 1).adjoint() * w;
            w -= V.leftCols(j + 1) * h2;
            h += h2;
            double beta = w.norm();
            H.col(j).head(j + 1) = h;
            H(j + 1, j) = beta;
            if (beta <= 1e-14 * h.norm()) {  // invariant subspace: continue with a new direction
                H(j + 1, j) = 0.0;
                w = random_vector();
                for (int pass = 0; pass < 2; ++pass) w -= V.leftCols(j + 1) * (V.leftCols(j + 1).adjoint() * w);
                beta = w.norm();
            }
            V.col(j + 1) = w / beta;
        }
        Eigen::ComplexSchur<Eigen::MatrixXcd> cs(H.topRows(ncv));
        if (cs.info() != Eigen::Success) throw std::runtime_error("modes_sparse: Schur iteration failed");
        T = cs.matrixT();
        Q = cs.matrixU();
        schur_sort(T, Q, nr);
        b = H.row(ncv) * Q;
        nconv = 0;
        for (int i = 0; i < nev; ++i)
            if (std::abs((b * triangular_eigenvector(T, i)).value()) <= tol * std::abs(T(i, i))) ++nconv;
        if (nconv == nev || it == maxit - 1) break;
        // restart from the leading nr Schur vectors: A V_nr = V_nr T_nr + v b_nr
        V.leftCols(nr) = V.leftCols(ncv) * Q.leftCols(nr);
        V.col(nr) = V.col(ncv);
        H.setZero();
        H.topLeftCorner(nr, nr) = T.topLeftCorner(nr, nr);
        H.row(nr).head(nr) = b.head(nr);
        k = nr;
    }
    theta.resize(nev);
    X.resize(n, nev);
    for (int i = 0; i < nev; ++i) {
        theta[i] = T(i, i);
        X.col(i) = V.leftCols(ncv) * (Q * triangular_eigenvector(T, i));
        X.col(i) /= X.col(i).norm();
    }
    return nconv;
}

Modes modes_sparse(const Model& m, const Vec& y, const Vec& yd, double lam, int nev, std::complex<double> sigma,
                   int ncv, double tol, int maxit, bool steady_spin) {
    Eigen::SparseMatrix<double> K, D;
    linearize(m, y, yd, lam, K, D, steady_spin);
    std::vector<int> cols, rows;
    rate_pattern(D, cols, rows);
    const int nc = int(cols.size());
    if (nc < 3) throw std::runtime_error("modes_sparse: fewer than 3 rate unknowns; use modes()");
    nev = std::max(1, std::min(nev, nc - 2));
    if (ncv <= 0) ncv = std::max(2 * nev + 20, 40);
    ncv = std::max(nev + 2, std::min(ncv, nc));
    typedef Eigen::SparseMatrix<cplx> SpC;
    SpC A = K.cast<cplx>() + sigma * D.cast<cplx>();
    A.makeCompressed();
    Eigen::SparseLU<SpC, Eigen::COLAMDOrdering<int>> lu;
    lu.compute(A);
    if (lu.info() != Eigen::Success) throw std::runtime_error("modes_sparse: K + sigma D is singular; choose a shift");
    std::vector<int> pos(m.ndof, -1);
    for (int j = 0; j < nc; ++j) pos[cols[j]] = j;
    std::vector<Eigen::Triplet<cplx>> tr;
    for (int c = 0; c < D.outerSize(); ++c)
        for (Eigen::SparseMatrix<double>::InnerIterator it(D, c); it; ++it)
            if (pos[it.col()] >= 0 && it.value() != 0.0) tr.emplace_back(int(it.row()), pos[it.col()], it.value());
    SpC DE(m.ndof, nc);  // the columns of D at the rate unknowns
    DE.setFromTriplets(tr.begin(), tr.end());
    // With structural damping the section forces are rate unknowns. They exceed the displacements by the stiffness
    // (1e6 to 1e9 in SI units) and would govern the norms of the iteration, which leaves the displacement part of a
    // vector with few digits. The iteration then runs on the unknowns divided by sc, the inverse column norms of
    // D: the operator sc^-1 B sc has the eigenvalues of B.
    Eigen::VectorXd sc;
    for (const GebElement& e : m.elems)
        if (e.damp != 0.0) {
            sc.resize(nc);
            for (int j = 0; j < nc; ++j) sc[j] = 1.0 / DE.col(j).norm();
            DE = (DE * sc.cast<cplx>().asDiagonal()).eval();
            break;
        }
    Eigen::VectorXcd z, x;
    auto op = [&](const Eigen::VectorXcd& v, Eigen::VectorXcd& out) {
        z = DE * v;
        x = lu.solve(z);
        out.resize(nc);
        if (sc.size() == 0)
            for (int i = 0; i < nc; ++i) out[i] = x[cols[i]];
        else
            for (int i = 0; i < nc; ++i) out[i] = x[cols[i]] / sc[i];
    };
    std::vector<cplx> nu;
    Eigen::MatrixXcd X;
    Modes md;
    md.nconv = krylov_schur(nc, op, nev, ncv, tol, maxit, nu, X, md.nops);
    double numax = 0.0;
    for (const cplx& v : nu) numax = std::max(numax, std::abs(v));
    std::vector<int> finite;
    EigenvalueTest test(K, D, cols);
    for (int i = 0; i < nev; ++i) {
        if (!(std::abs(nu[i]) > 1e-13 * numax)) continue;
        Eigen::VectorXcd v = X.col(i);
        if (sc.size() != 0) v = sc.cast<cplx>().asDiagonal() * v;
        if (m.joints.empty() || std::abs(nu[i]) > 1e-5 || test.of_the_model(sigma - 1.0 / nu[i], nu[i], v))
            finite.push_back(i);
    }
    std::vector<cplx> s(finite.size());
    for (size_t k = 0; k < finite.size(); ++k) s[k] = sigma - 1.0 / nu[finite[k]];
    std::vector<int> order(finite.size());
    for (size_t k = 0; k < order.size(); ++k) order[k] = int(k);
    std::sort(order.begin(), order.end(), [&](int a, int b) {
        const double ia = std::fabs(s[a].imag()), ib = std::fabs(s[b].imag());
        if (ia != ib) return ia < ib;
        return s[a].real() < s[b].real();
    });
    md.rate_dofs = cols;
    md.shape.resize(nc, order.size());
    for (size_t k = 0; k < order.size(); ++k) {
        md.s.push_back(s[order[k]]);
        md.shape.col(k) = X.col(finite[order[k]]);
        if (sc.size() != 0) md.shape.col(k) = (sc.cast<cplx>().asDiagonal() * md.shape.col(k)).normalized();
    }
    return md;
}

// Is there an eigenvalue at the positive number rate? Computed with a shift near it. The error of an eigenvalue at zero
// is a small part of the shift, so that a shift far from zero can give such an eigenvalue at this number, but this one
// not.
static bool confirmed(const Model& m, const Vec& y, const Vec& yd, double lam, double rate, bool steady_spin, int nc) {
    try {
        const Modes q = nc < 5 ? modes(m, y, yd, lam, 1.3 * rate, steady_spin)
                               : modes_sparse(m, y, yd, lam, 3, 1.3 * rate, 0, 1e-9, 100, steady_spin);
        for (const cplx& s : q.s)
            if (std::abs(s - rate) < 1e-3 * rate) return true;
    } catch (const std::runtime_error&) {
    }
    return false;
}

Modes modes_range(const Model& m, const Vec& y, const Vec& yd, double lam, double w0, double w1, bool steady_spin,
                  std::complex<double>& sigma, int& computed, bool& dense, int dense_max) {
    if (!(w0 >= 0.0 && w1 > w0)) throw std::runtime_error("modes_range: expected 0 <= w0 < w1");
    int nc = 0;
    {
        Eigen::SparseMatrix<double> K, D;
        linearize(m, y, yd, lam, K, D, steady_spin);
        std::vector<int> cols, rows;
        rate_pattern(D, cols, rows);
        nc = int(cols.size());
    }
    Modes all;
    dense = nc <= dense_max;
    if (!dense) {
        const double half = 0.5 * (w1 - w0);
        sigma = cplx(-0.01 * half, 0.5 * (w0 + w1));  // off the imaginary axis, on which undamped modes lie
        for (int nev = 24;; nev *= 2) {
            if (2 * nev > nc) {
                dense = true;
                break;
            }
            all = modes_sparse(m, y, yd, lam, nev, sigma, 0, 1e-12, 300, steady_spin);
            if (all.nconv < nev) throw std::runtime_error("modes_range: the eigenvalue iteration did not converge");
            double radius = 0.0;
            for (const cplx& s : all.s) radius = std::max(radius, std::abs(s - sigma));
            if (radius >= 1.25 * half) break;
        }
    }
    if (dense) {
        sigma = -0.5 * w1;  // real, away from the eigenvalues at zero of free rigid motions
        // the values of the constraints lie far above the range, and a rate of growth is confirmed below
        all = dense_modes(m, y, yd, lam, sigma.real(), steady_spin, 1e-6);
    }
    computed = int(all.s.size());
    Modes md;
    md.rate_dofs = all.rate_dofs;
    std::vector<int> in;
    int zeros = 0;
    for (size_t k = 0; k < all.s.size(); ++k) {
        if (std::abs(all.s[k]) < 1e-5 * std::abs(sigma)) ++zeros;
        // the eigenvalues of free motions at zero come out as pairs of the order of the root of the rounding unit times
        // the shift, and those of the constraints, far above the range, can be real as well
        const double rate = all.s[k].real();
        if (rate > 1e-5 * std::abs(sigma) && rate <= 1e3 * w1 && std::fabs(all.s[k].imag()) < 1e-6 * rate &&
            ((rate > 1e-3 * std::abs(sigma) && rate < 1e2 * std::abs(sigma)) ||
             confirmed(m, y, yd, lam, rate, steady_spin, nc)))
            md.growing.push_back(rate);
        // two equal real eigenvalues, such as those of free motions at zero, come as a pair with small imaginary parts
        // of the order of the square root of the rounding unit
        const double w = all.s[k].imag(), least = 1e-6 * std::max(std::abs(all.s[k]), std::abs(sigma));
        if (w > least && w >= w0 && w <= w1) in.push_back(int(k));
    }
    std::sort(md.growing.begin(), md.growing.end());
    md.free_motions = (zeros + 1) / 2;  // two eigenvalues each, one of them not at zero with a damper
    md.shape.resize(all.shape.rows(), in.size());
    for (size_t k = 0; k < in.size(); ++k) {
        md.s.push_back(all.s[in[k]]);
        md.shape.col(k) = all.shape.col(in[k]);
    }
    return md;
}

// sparse form of the rate system of consistent_rates: A x = b with A = D(rows, cols), entries of D outside rows and
// cols ignored. With the equations and the unknowns scaled to largest entries of 1, x is the solution of least norm
// among those of least residual, from the augmented system
//     [ I     A^T  ] [ x ]   [ 0 ]
//     [ A   -eps I ] [ l ] = [ b ]
// in a sparse LU factorization. eps leaves the matrix regular where equations depend on each other; its effect on x is
// removed by repeating the solve for the residual. The system can leave rates free: in a beam, element momentum rates
// enter the node balances as averages of neighbouring elements, so rates that alternate from element to element can
// satisfy it (GenAlpha::start). It can also have no solution: a start that is not in equilibrium, such as undeformed
// blades that turn. The multipliers l then grow as the residual divided by eps, and their rounding gives errors of
// 1e-4 times the residual in x. For that reason the part r of b that no rates can balance (A^T r = 0) is calculated
// from the least-squares system
//     [ I    A     ] [ r ]   [ b ]
//     [ A^T  -eps I ] [ x ] = [ 0 ]
// with repeated solves for its residual (without the term of eps), and the first system is solved for b - r. Returns
// the residual max |A x - b|.
static double solve_rates_sparse(const Eigen::SparseMatrix<double>& D, const std::vector<int>& rows,
                                 const std::vector<int>& cols, const Vec& b, Vec& x) {
    const int nr = int(rows.size()), nc = int(cols.size());
    std::vector<int> ri(D.rows(), -1), ci(D.cols(), -1);
    for (int i = 0; i < nr; ++i) ri[rows[i]] = i;
    for (int j = 0; j < nc; ++j) ci[cols[j]] = j;
    std::vector<Eigen::Triplet<double>> a;
    for (int k = 0; k < D.outerSize(); ++k)
        for (Eigen::SparseMatrix<double>::InnerIterator it(D, k); it; ++it)
            if (it.value() != 0.0 && ri[it.row()] >= 0 && ci[it.col()] >= 0)
                a.emplace_back(ri[it.row()], ci[it.col()], it.value());
    Vec R = Vec::Zero(nr), S = Vec::Zero(nc);  // scales of the equations and of the unknowns
    for (const auto& t : a) R[t.row()] = std::max(R[t.row()], std::fabs(t.value()));
    for (int i = 0; i < nr; ++i)
        if (R[i] == 0.0) R[i] = 1.0;
    for (const auto& t : a) S[t.col()] = std::max(S[t.col()], std::fabs(t.value()) / R[t.row()]);
    for (int j = 0; j < nc; ++j)
        if (S[j] == 0.0) S[j] = 1.0;
    const double eps = 1e-12;
    std::vector<Eigen::Triplet<double>> scaled;
    for (const auto& t : a) scaled.emplace_back(t.row(), t.col(), t.value() / (R[t.row()] * S[t.col()]));
    Eigen::SparseMatrix<double> A(nr, nc);
    A.setFromTriplets(scaled.begin(), scaled.end());
    Eigen::SparseLU<Eigen::SparseMatrix<double>, Eigen::COLAMDOrdering<int>> lu;
    // the system with the unknowns x first (least norm) or with the equations first (least squares)
    auto factorize = [&](bool least_norm) {
        const int n1 = least_norm ? nc : nr, n2 = least_norm ? nr : nc;
        std::vector<Eigen::Triplet<double>> all;
        for (int j = 0; j < n1; ++j) all.emplace_back(j, j, 1.0);
        for (int i = 0; i < n2; ++i) all.emplace_back(n1 + i, n1 + i, -eps);
        for (const auto& t : scaled) {
            const int first = least_norm ? t.col() : t.row(), second = n1 + (least_norm ? t.row() : t.col());
            all.emplace_back(second, first, t.value());
            all.emplace_back(first, second, t.value());
        }
        Eigen::SparseMatrix<double> G(nr + nc, nr + nc);
        G.setFromTriplets(all.begin(), all.end());
        lu.compute(G);
        if (lu.info() != Eigen::Success) throw std::runtime_error("consistent_rates: the factorization failed");
    };
    Vec z, r;
    auto solve = [&](const Vec& c) {  // solution z of least norm for the right-hand side c, residual r
        z = Vec::Zero(nc);
        r = c;
        Vec l = Vec::Zero(nr), rhs(nr + nc);
        const double norm0 = r.size() ? r.cwiseAbs().maxCoeff() : 0.0;
        double norm = norm0;
        for (int it = 0; it < 20 && norm > 1e-17 * norm0; ++it) {
            rhs << -(z + A.transpose() * l), r;
            const Vec d = lu.solve(rhs);
            const Vec z1 = z + d.head(nc), r1 = c - A * z1;
            const double n1 = r1.cwiseAbs().maxCoeff();
            if (it > 0 && !(n1 < norm)) break;  // the last solution is the better one
            const bool last = it > 0 && n1 > 0.5 * norm;
            z = z1;
            l += d.tail(nr);
            r = r1;
            norm = n1;
            if (last) break;
        }
        return norm > 1e-9 * norm0;
    };
    const Vec c = b.cwiseQuotient(R);
    factorize(true);
    if (solve(c)) {  // no solution
        factorize(false);
        Vec unbalanced = Vec::Zero(nr), x1 = Vec::Zero(nc), rhs(nr + nc);
        for (int it = 0; it < 4; ++it) {
            rhs << c - unbalanced - A * x1, -(A.transpose() * unbalanced);
            const Vec d = lu.solve(rhs);
            unbalanced += d.head(nr);
            x1 += d.tail(nc);
        }
        factorize(true);
        solve(c - unbalanced);
        r = c - A * z;
    }
    x = z.cwiseQuotient(S);
    double res = 0.0;
    for (int i = 0; i < nr; ++i) res = std::max(res, std::fabs(r[i]) * R[i]);
    return res;
}

double consistent_rates(const Model& m, const Vec& y, double lam, Vec& yd, int dense_max, const Vec* free_rates,
                        const std::vector<int>* fixed) {
    Eigen::SparseMatrix<double> K, D;
    Vec base = Vec::Zero(m.ndof);  // rates from which the solve starts: zero, or the held rates
    Vec r0;
    assemble(m, y, y, base, 1.0, 1.0, 0.0, lam, r0, nullptr);
    linearize(m, y, base, lam, K, D);
    std::vector<int> cols, rows;
    rate_pattern(D, cols, rows);
    {  // section forces of beams with structural damping: their rates stay zero (dynamics.hpp)
        std::vector<char> force(m.ndof, 0);
        bool any = false;
        for (const GebElement& e : m.elems)
            if (e.damp != 0.0) {
                any = true;
                for (int i = 6; i < 12; ++i) force[e.dof + i] = 1;
            }
        const auto last = std::remove_if(cols.begin(), cols.end(), [&](int c) { return force[c] != 0; });
        if (any) cols.erase(last, cols.end());
    }
    if (fixed && !fixed->empty()) {  // rates that are not solved, and their equations: the rates stay as given
        std::vector<char> given(m.ndof, 0);
        for (int c : *fixed) given[c] = 1;
        cols.erase(std::remove_if(cols.begin(), cols.end(), [&](int c) { return given[c] != 0; }), cols.end());
        rows.erase(std::remove_if(rows.begin(), rows.end(), [&](int r) { return given[r] != 0; }), rows.end());
    }
    if (free_rates) {
        base = *free_rates;
        assemble(m, y, y, base, 1.0, 1.0, 0.0, lam, r0, nullptr);
    }
    if (int(cols.size()) > dense_max) {
        // the same solve and iteration as below without dense copies of D (5,000 unknowns: minutes and 200 MB)
        Vec b(rows.size()), x;
        for (size_t i = 0; i < rows.size(); ++i) b[i] = -r0[rows[i]];
        const double res = solve_rates_sparse(D, rows, cols, b, x);
        yd = base;
        for (size_t j = 0; j < cols.size(); ++j) yd[cols[j]] = free_rates ? base[cols[j]] + x[j] : x[j];
        if (m.engines.empty() && m.governors.empty() && m.rotary_loads.empty()) return res;
        for (int it = 0; it < 30; ++it) {
            Vec r;
            assemble(m, y, y, yd, 1.0, 1.0, 0.0, lam, r, nullptr);
            linearize(m, y, yd, lam, K, D);
            for (size_t i = 0; i < rows.size(); ++i) b[i] = -r[rows[i]];
            Vec dx;
            solve_rates_sparse(D, rows, cols, b, dx);
            double dmax = 0.0, ymax = 0.0;
            for (size_t j = 0; j < cols.size(); ++j) {
                yd[cols[j]] += dx[j];
                dmax = std::max(dmax, std::fabs(dx[j]));
                ymax = std::max(ymax, std::fabs(yd[cols[j]]));
            }
            if (dmax <= 1e-13 * ymax) break;
        }
        Vec r;
        assemble(m, y, y, yd, 1.0, 1.0, 0.0, lam, r, nullptr);
        double rn = 0.0;
        for (int i : rows) rn = std::max(rn, std::fabs(r[i]));
        return rn;
    }
    Eigen::MatrixXd Dd(D), A(rows.size(), cols.size());
    Vec b(rows.size());
    for (size_t i = 0; i < rows.size(); ++i) {
        b[i] = -r0[rows[i]];
        for (size_t j = 0; j < cols.size(); ++j) A(i, j) = Dd(rows[i], cols[j]);
    }
    const Vec x = A.colPivHouseholderQr().solve(b);
    yd = base;
    for (size_t j = 0; j < cols.size(); ++j) yd[cols[j]] = free_rates ? base[cols[j]] + x[j] : x[j];
    const double res = (A * x - b).cwiseAbs().maxCoeff();
    // the solve above is exact for residuals linear in the rates. Engines, governors and rotary loads read the
    // angular velocities of their nodes through nonlinear laws (gas-path torque, saturations, quadratic loads), and
    // at zero rates they see zero speed; Newton iterations on the rates from the first solution correct this
    if (m.engines.empty() && m.governors.empty() && m.rotary_loads.empty()) return res;
    double rn = 0.0;
    for (int it = 0; it < 30; ++it) {
        Vec r;
        assemble(m, y, y, yd, 1.0, 1.0, 0.0, lam, r, nullptr);
        linearize(m, y, yd, lam, K, D);
        Dd = Eigen::MatrixXd(D);
        rn = 0.0;
        for (size_t i = 0; i < rows.size(); ++i) {
            b[i] = -r[rows[i]];
            rn = std::max(rn, std::fabs(b[i]));
            for (size_t j = 0; j < cols.size(); ++j) A(i, j) = Dd(rows[i], cols[j]);
        }
        const Vec dx = A.colPivHouseholderQr().solve(b);
        double dmax = 0.0, ymax = 0.0;
        for (size_t j = 0; j < cols.size(); ++j) {
            yd[cols[j]] += dx[j];
            dmax = std::max(dmax, std::fabs(dx[j]));
            ymax = std::max(ymax, std::fabs(yd[cols[j]]));
        }
        if (dmax <= 1e-13 * ymax) break;
    }
    Vec r;
    assemble(m, y, y, yd, 1.0, 1.0, 0.0, lam, r, nullptr);
    rn = 0.0;
    for (int i : rows) rn = std::max(rn, std::fabs(r[i]));
    return rn;
}

GenAlpha::GenAlpha(double dt_, double rho_inf) : dt(dt_), rho(rho_inf) {
    am = 0.5 * (3.0 - rho) / (1.0 + rho);
    af = 1.0 / (1.0 + rho);
    gm = 0.5 + am - af;
}

NewtonResult GenAlpha::step(Model& m, Vec& y, Vec& yd, double lam_a) {
    const double t0 = m.time;
    m.time = t0 + dt;  // the constraints are enforced at the end of the step
    m.alpha_shift = (1.0 - af) * dt;  // the balance equations at t0 + alpha_f dt
    // a new Jacobian for a step in which the equations change (the balance times of the last step and of this one)
    if (m.switching(t0 - m.alpha_shift, m.time - m.alpha_shift)) newton.renew();
    const bool wakes = !m.wake.lines.empty();
    if (wakes) {
        if (!m.wake.started) throw std::runtime_error("time step: the wakes have no starting state (start_wakes)");
        m.wake.predict(dt, m.threads);
    }
    // predictor: constant rates
    Vec y1 = y + dt * yd;
    Vec ya = y + af * dt * yd;
    Vec yda = yd;
    if (!m.rotors.empty()) {  // rotors without induced velocity, such as a propeller that starts from rest
        Vec d = y1;
        start_inflow(m, d, lam_a, false, true);
        d -= y1;
        if (!d.isZero(0.0)) {
            y1 += d;
            ya += af * d;
            yda += am / (gm * dt) * d;
        }
    }
    NewtonResult res = newton.solve(m, y1, ya, yda, af, am / (gm * dt), lam_a);
    m.alpha_shift = 0.0;
    if (!res.converged) {
        m.time = t0;
        return res;
    }
    if (wakes) m.wake.accept(wake_points(m, y1, false), wake_circulations(m, y1), dt, m.threads);
    joint_alpha.resize(m.joints.size());
    for (size_t k = 0; k < m.joints.size(); ++k) joint_alpha[k] = joint_reaction(m, ya, int(k));
    gear_alpha.resize(m.gears.size());
    for (size_t k = 0; k < m.gears.size(); ++k) gear_alpha[k] = gear_output(m, ya, yda, int(k));
    t_alpha = t0 + af * dt;
    rate_shift = yd;  // the rates before the step
    yd = yd + (yda - yd) / am;
    y = y1;
    m.commit(y, yd);  // the rates of the rotations are spatial angular velocities now, as before the step
    rate_shift = (am - af) * (yd - rate_shift);
    return res;
}

bool GenAlpha::start(const Model& m, Vec& y, Vec& yd, double lam, const std::vector<int>* fixed) {
    const double shift = (af - am) * dt;
    rate_shift = Vec::Zero(yd.size());
    if (std::fabs(shift) < 1e-14 * dt) return true;
    Vec yd_given = yd;
    if (!m.joints.empty()) {
        // multipliers: alpha-point values of a short midpoint step. With rho_inf = 1 the step solution does not
        // depend on the given rates (the alpha-point rates are the chord), so these values are consistent with y.
        Model mc = m;
        Vec yc = y, ydc = yd;
        GenAlpha tr(std::fabs(shift), 1.0);
        if (!tr.step(mc, yc, ydc, lam).converged) return false;
        const Vec y0 = y;
        for (const Joint& j : m.joints)
            for (int i = 0; i < j.nc; ++i) y[j.dof + i] = 0.5 * (y0[j.dof + i] + yc[j.dof + i]);
        // rates: add the change of the consistent rates caused by the new multipliers (momentum rates of the
        // constrained parts), so rates given by the caller are otherwise unchanged
        Vec r_old, r_new;
        const Vec* given = fixed ? &yd_given : nullptr;
        consistent_rates(m, y0, lam, r_old, 1000, given, fixed);
        consistent_rates(m, y, lam, r_new, 1000, given, fixed);
        yd += r_new - r_old;
    }
    {  // momentum rates that the equations leave free, from the chords of two short steps
        GenAlpha half(0.5 * dt, 1.0), quarter(0.25 * dt, 1.0);
        Vec end2 = yd, end4 = yd;  // rates at the end of a step of rho_inf = 1: twice the chord minus the given rates
        Model m2 = m, m4 = m;
        Vec y2 = y, y4 = y;
        if (!half.step(m2, y2, end2, lam).converged || !quarter.step(m4, y4, end4, lam).converged) return false;
        Vec rates = yd, x;
        auto take = [&](int dof) {
            rates.segment<6>(dof) = 0.5 * yd.segment<6>(dof) + end4.segment<6>(dof) - 0.5 * end2.segment<6>(dof);
        };
        for (const GebElement& e : m.elems) take(e.dof + 12);
        for (const RigidBody& b : m.bodies) take(b.dof);
        consistent_rates(m, y, lam, x, 0, &rates, fixed);
        if (!half.newton.small_update(m, y, dt * (x - yd))) yd = yd_given = x;
    }
    Model mc = m;
    Vec yc = y, ydc = yd;
    GenAlpha tr(std::fabs(shift), 1.0);
    if (!tr.step(mc, yc, ydc, lam).converged) return false;
    // both rate vectors hold spatial angular velocities for the rotations (zero increments), so they can be combined
    yd += (shift / std::fabs(shift)) * (ydc - yd);
    rate_shift = yd_given - yd;
    return true;
}

double strain_energy(const Model& m, const Vec& y) {
    double E = 0.0;
    for (const GebElement& e : m.elems) {
        const Vec6 FM = y.segment<6>(e.dof + 6);
        E += 0.5 * e.dL * FM.dot(e.S * FM);
    }
    for (size_t k = 0; k < m.springs.size(); ++k) {
        const Vec6 q = spring_deformation(m, y, int(k));
        E += 0.5 * q.dot(m.springs[k].K * q);
    }
    return E;
}

double kinetic_energy(const Model& m, const Vec& y) {
    double E = 0.0;
    for (const GebElement& e : m.elems) {
        Vec6 PH = y.segment<6>(e.dof + 12);
        if (e.spatial) {
            const Eigen::Matrix3d Rt = (rotmat(Eigen::Vector3d(y.segment<3>(e.dof + 3))) * e.Cref * e.R0).transpose();
            PH << Rt * PH.head<3>(), Rt * PH.tail<3>();
        }
        E += 0.5 * e.dL * PH.dot(e.Minv * PH);
    }
    for (const RigidBody& b : m.bodies) {
        Vec6 PH = y.segment<6>(b.dof);
        if (b.spatial) {
            const Eigen::Matrix3d Rt = node_rotation(m, y, b.node).transpose();
            PH << Rt * PH.head<3>(), Rt * PH.tail<3>();
        }
        E += 0.5 * PH.dot(b.Minv * PH);
    }
    return E;
}

static Eigen::Matrix3d section_frame(const GebElement& e, const Vec& y) {
    return rotmat(Eigen::Vector3d(y.segment<3>(e.dof + 3))) * e.Cref * e.R0;
}

static Eigen::Vector3d node_position(const Model& m, const Vec& y, int n) {
    const Node& nd = m.nodes[n];
    return nd.fixed ? nd.x0 : Eigen::Vector3d(nd.x0 + y.segment<3>(nd.dof));
}

double gravity_energy(const Model& m, const Vec& y, double lam) {
    const Eigen::Vector3d g = lam * m.gravity;
    double E = 0.0;
    for (const GebElement& e : m.elems)
        E -= e.mu * e.dL * g.dot(e.rc + y.segment<3>(e.dof) + section_frame(e, y) * e.xi);
    for (const RigidBody& b : m.bodies)
        E -= b.mass * g.dot(node_position(m, y, b.node) + node_rotation(m, y, b.node) * b.c);
    return E;
}

Eigen::Vector3d linear_momentum(const Model& m, const Vec& y) {
    Eigen::Vector3d p = Eigen::Vector3d::Zero();
    for (const GebElement& e : m.elems)
        p += e.spatial ? Eigen::Vector3d(e.dL * y.segment<3>(e.dof + 12))
                       : Eigen::Vector3d(e.dL * (section_frame(e, y) * y.segment<3>(e.dof + 12)));
    for (const RigidBody& b : m.bodies)
        p += b.spatial ? Eigen::Vector3d(y.segment<3>(b.dof))
                       : Eigen::Vector3d(node_rotation(m, y, b.node) * y.segment<3>(b.dof));
    return p;
}

Eigen::Vector3d angular_momentum(const Model& m, const Vec& y) {
    Eigen::Vector3d L = Eigen::Vector3d::Zero();
    for (const GebElement& e : m.elems) {
        const Eigen::Matrix3d R = e.spatial ? Eigen::Matrix3d::Identity().eval() : section_frame(e, y);
        const Eigen::Vector3d x = e.rc + y.segment<3>(e.dof);
        L += e.dL * (x.cross(R * y.segment<3>(e.dof + 12)) + R * y.segment<3>(e.dof + 15));
    }
    for (const RigidBody& b : m.bodies) {
        const Eigen::Matrix3d R = b.spatial ? Eigen::Matrix3d::Identity().eval() : node_rotation(m, y, b.node);
        L += node_position(m, y, b.node).cross(R * y.segment<3>(b.dof)) + R * y.segment<3>(b.dof + 3);
    }
    return L;
}

}  // namespace rd
