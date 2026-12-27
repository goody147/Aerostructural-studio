/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * krylov.hpp - eigenvalues of largest magnitude of a linear operator by a Krylov-Schur iteration.
 *
 * The operator is given as a function that applies it to a vector, so a shift-invert operator needs one sparse
 * factorization and one forward and back substitution per application. The routine is defined in mb/dynamics.cpp.
 */
#pragma once

#include <complex>
#include <functional>
#include <vector>

#include <Eigen/Dense>

namespace rd {

// The nev eigenvalues of largest magnitude of the operator op of dimension n (theta) with unit eigenvectors (columns
// of X). Krylov-Schur restarts with ncv vectors (nev + 2 <= ncv <= n), Gram-Schmidt with one reorthogonalization; an
// eigenpair is converged when its residual estimate is below tol times the magnitude of its eigenvalue. Returns the
// number of converged eigenpairs among the nev (nev on success, fewer after maxit restarts); nops counts the
// applications of the operator.
int krylov_schur(int n, const std::function<void(const Eigen::VectorXcd&, Eigen::VectorXcd&)>& op, int nev, int ncv,
                 double tol, int maxit, std::vector<std::complex<double>>& theta, Eigen::MatrixXcd& X, int& nops);

}  // namespace rd
