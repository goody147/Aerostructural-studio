/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * nonlinear.cpp - see nonlinear.hpp.
 */
#include "lat/nonlinear.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <set>
#include <stdexcept>

#include <Eigen/Dense>

#include "elem/bearing_law.hpp"

namespace rd {
namespace lat {

namespace {

const double kPi = 3.141592653589793238463;
const int kNpar = blaw::kNpar;

typedef Eigen::MatrixXd Mat;
typedef Eigen::VectorXd Vec;

[[noreturn]] void fail(const std::string& msg) { throw std::runtime_error(msg); }

std::string num(double v) {
    char b[64];
    std::snprintf(b, sizeof b, "%.6g", v);
    return b;
}

// rows (2 x n) of B^T: lateral coordinates of point a relative to point b at the point where the link acts
Mat rel_rows(const System& s, const Link& l) {
    Mat Bt = Mat::Zero(2, s.n);
    const Mat4 L = lever(l.offset);
    for (int ax = 0; ax < 2; ++ax)
        for (int k = 0; k < 4; ++k) {
            if (L(ax, k) == 0.0) continue;
            Bt(ax, s.dof(l.a, k)) += L(ax, k);
            if (!l.b.ground()) Bt(ax, s.dof(l.b, k)) -= L(ax, k);
        }
    return Bt;
}

// eigenvalues (ascending) and M-orthonormal eigenvectors of the symmetric pair (K, M)
void eigh(const Mat& K, const Mat& M, Vec& lam, Mat& Phi, const char* what) {
    const Eigen::LLT<Mat> chol(M);
    if (chol.info() != Eigen::Success || !Mat(chol.matrixL()).allFinite())
        fail(std::string(what) + ": the mass matrix is not positive definite (every unknown needs mass or inertia)");
    const Eigen::GeneralizedSelfAdjointEigenSolver<Mat> es(K, M, Eigen::ComputeEigenvectors | Eigen::Ax_lBx);
    if (es.info() != Eigen::Success || !es.eigenvalues().allFinite() || !es.eigenvectors().allFinite())
        fail(std::string(what) + ": the modes of the linear part could not be computed");
    lam = es.eigenvalues();
    Phi = es.eigenvectors();
}

Mat solve(const Mat& A, const Mat& B, const char* what) {
    if (B.cols() == 0) return Mat::Zero(A.rows(), 0);
    const Eigen::PartialPivLU<Mat> lu(A);
    const Mat X = lu.solve(B);
    if (!X.allFinite()) fail(std::string(what) + ": the matrix is singular");
    return X;
}

// columns of X made orthonormal with respect to M; directions whose share is below 1e-10 of the largest are left out
Mat orthonormalize(const Mat& X, const Mat& M) {
    if (X.cols() == 0) return X;
    const Mat gx = X.transpose() * (M * X);
    const Eigen::SelfAdjointEigenSolver<Mat> es(gx);
    const Vec w = es.eigenvalues();
    const Mat V = es.eigenvectors();
    std::vector<int> ok;
    for (int i = 0; i < int(w.size()); ++i)
        if (w[i] > 1e-10 * w.maxCoeff()) ok.push_back(i);
    Mat out(X.rows(), int(ok.size()));
    for (size_t j = 0; j < ok.size(); ++j) out.col(int(j)) = X * V.col(ok[j]) / std::sqrt(w[ok[j]]);
    return out;
}

// linear interpolation of tabulated matrices, constant outside the table
void interp_mat(const std::vector<double>& rg, const std::vector<Mat>& MT, double speed, Mat& out) {
    const int n = int(rg.size());
    if (speed <= rg[0]) {
        out = MT[0];
        return;
    }
    if (speed >= rg[n - 1]) {
        out = MT[n - 1];
        return;
    }
    int i = 0;
    while (speed > rg[i + 1]) ++i;
    const double w = (speed - rg[i]) / (rg[i + 1] - rg[i]);
    out = MT[i] + w * (MT[i + 1] - MT[i]);
}

}  // namespace

void law_force(int kind, const double* p, double dy, double dz, double vy, double vz, double om, double& fy,
               double& fz, double& fn) {
    blaw::force<double>(kind, p, dy, dz, vy, vz, om, fy, fz, fn);
}

void law_parameters(const Law& w, const std::string& what, int& kind, double* p, double& length) {
    std::fill(p, p + kNpar, 0.0);
    double L = 1.0;
    kind = 0;
    if (w.type == Law::SQUEEZE_FILM) {
        kind = blaw::FILM;
        if (!(w.clearance > 0.0 && w.radius > 0.0 && w.length > 0.0 && w.viscosity > 0.0))
            fail(what + ": a squeeze film needs a positive clearance, radius, length and viscosity");
        const double c = w.clearance;
        const double K0 = w.viscosity * w.radius * std::pow(w.length, 3) / std::pow(c, 3);
        const double v[11] = {w.center[0], w.center[1], c,       K0,        w.eps_limit, w.eps_width,
                              w.k_contact, w.c_contact, w.w_pen, w.w_force, w.v_reg};
        std::copy(v, v + 11, p);
        L = c;
    } else if (w.type == Law::CONTACT) {
        kind = blaw::CONTACT;
        const double v[11] = {w.center[0], w.center[1], w.clearance, w.k_contact,  w.c_contact, w.w_pen,
                              w.w_force,   w.friction,  w.r_surface, w.spin_ratio, w.v_friction};
        std::copy(v, v + 11, p);
        L = w.clearance > 0.0 ? w.clearance : 1e-4;
    } else {
        kind = blaw::LINEAR;
        const double v[8] = {w.k(0, 0), w.k(0, 1), w.k(1, 0), w.k(1, 1), w.c(0, 0), w.c(0, 1), w.c(1, 0), w.c(1, 1)};
        std::copy(v, v + 8, p);
        L = 1e-4;
    }
    if (w.length_scale > 0.0 && (kind == blaw::LINEAR || (kind == blaw::CONTACT && !(w.clearance > 0.0))))
        L = w.length_scale;
    length = L;
}

// ------------------------------------------------------------------------------------------------- model
NonlinearModel::NonlinearModel(const Model& model, const std::vector<int>& unbalances, double scale,
                               const NonlinearOptions& o)
    : opts(o), lin(model) {
    for (Link& l : lin.links) {
        if (!l.nonlinear() || l.law.linear_part == Law::FULL) continue;
        const bool rep = l.law.linear_part == Law::REPLACED;
        l.K = rep ? l.law.K_lin : Mat4(Mat4::Zero());
        l.C = rep ? l.law.C_lin : Mat4(Mat4::Zero());
        l.table = SpeedTable();
        l.power = PowerLaw();
    }
    sys.reset(new System(lin));
    const System& s = *sys;
    const int n = s.n;
    // laws
    std::vector<Mat> rows;
    std::vector<std::vector<double>> prm;
    std::vector<double> lens;
    for (size_t il = 0; il < model.links.size(); ++il) {
        const Link& l = model.links[il];
        if (!l.nonlinear()) continue;
        const Law& w = l.law;
        std::vector<double> p(kNpar, 0.0);
        double L = 1.0;
        int kind = 0;
        law_parameters(w, "link '" + l.name + "'", kind, p.data(), L);
        nl_links.push_back(int(il));
        kinds.push_back(kind);
        prm.push_back(p);
        lens.push_back(L);
        rows.push_back(rel_rows(s, lin.links[il]));
    }
    m = int(nl_links.size());
    P = Mat::Zero(m, kNpar);
    lsc = Vec::Zero(m);
    Mat B = Mat::Zero(n, 2 * m);
    for (int j = 0; j < m; ++j) {
        for (int k = 0; k < kNpar; ++k) P(j, k) = prm[j][k];
        lsc[j] = lens[j];
        B.col(2 * j) = rows[j].row(0).transpose();
        B.col(2 * j + 1) = rows[j].row(1).transpose();
    }
    // unbalances
    const int nu = int(unbalances.size());
    Mat Pu_full = Mat::Zero(n, 2 * nu);
    U = Vec::Zero(nu);
    ph = Vec::Zero(nu);
    ub.assign(nu, 0);
    for (int k = 0; k < nu; ++k) {
        const Unbalance& u = model.unbalances.at(unbalances[k]);
        Pu_full(s.dof(u.at, 0), 2 * k) = 1.0;
        Pu_full(s.dof(u.at, 1), 2 * k + 1) = 1.0;
        U[k] = u.U * scale;
        ph[k] = u.phase;
        ub[k] = s.body(u.at.body);
    }
    // weight
    Vec fg_full = Vec::Zero(n);
    for (int ax = 0; ax < 2; ++ax) {
        if (o.gravity[ax] == 0.0) continue;
        Vec r = Vec::Zero(n);
        for (int i = ax; i < n; i += NDOF) r[i] = 1.0;
        fg_full = fg_full + o.gravity[ax] * (s.M * r);
    }
    // unit forces of the static deflections
    std::vector<Ref> refs;
    if (o.has_static_refs)
        refs = o.static_refs;
    else
        for (int k = 0; k < nu; ++k) refs.push_back(model.unbalances[unbalances[k]].at);
    std::vector<int> st_nodes;
    for (const Ref& rf : refs) {
        const int nd = s.node(rf);
        if (std::find(st_nodes.begin(), st_nodes.end(), nd) == st_nodes.end()) st_nodes.push_back(nd);
    }
    Mat P_st = Mat::Zero(n, 2 * int(st_nodes.size()));
    for (size_t i = 0; i < st_nodes.size(); ++i)
        for (int ax = 0; ax < 2; ++ax) P_st(NDOF * st_nodes[i] + ax, 2 * int(i) + ax) = 1.0;

    SpMat Ks, Cs;
    s.KC(o.speed_ref, Ks, Cs);
    const Mat K = Mat(Ks), M = Mat(s.M);
    // speeds of the tables of the linear part; the stiffness counts as symmetric if it is so at every one of them
    std::set<double> speeds;
    for (const Link& l : lin.links)
        if (l.speed_dependent()) speeds.insert(l.table.speed.begin(), l.table.speed.end());
    rg.assign(speeds.begin(), speeds.end());
    auto is_symmetric = [](const Mat& A) {
        return (A - A.transpose()).cwiseAbs().maxCoeff() <= 1e-12 * A.cwiseAbs().maxCoeff();
    };
    symmetric = is_symmetric(K);
    for (double x : rg) {
        SpMat Kx, Cx;
        s.KC(x, Kx, Cx);
        symmetric = symmetric && is_symmetric(Mat(Kx));
    }
    // links of the linear part with a power law: their lateral coefficients for the scale 1
    std::vector<Eigen::Matrix2d> pk, pc;
    for (size_t il = 0; il < lin.links.size(); ++il) {
        const PowerLaw& pw = lin.links[il].power;
        if (pw.empty()) continue;
        Eigen::Matrix2d k2 = Eigen::Matrix2d::Zero(), c2 = Eigen::Matrix2d::Zero();
        for (int i = 0; i < 2; ++i)
            for (int j = 0; j < 2; ++j) {
                if (pw.has_k[i][j]) k2(i, j) = pw.k(i, j);
                if (pw.has_c[i][j]) c2(i, j) = pw.c(i, j);
            }
        pw_links.push_back(int(il));
        pk.push_back(k2);
        pc.push_back(c2);
        symmetric = symmetric && k2(0, 1) == k2(1, 0);
    }
    const Mat Ksym = symmetric ? K : Mat(0.5 * (K + K.transpose()));
    if (!symmetric)
        notes.push_back("the stiffness matrix has a skew part (cross-coupled links): the modes of the basis are "
                        "those of its symmetric part, and the energy check is approximate");

    // ------------------------------------------------------------------------------------------ basis
    Vec lam;
    Mat Phi;
    eigh(Ksym, M, lam, Phi, "reduction");
    if (o.reduction == NonlinearOptions::FULL) {
        T = Phi;
        n_modes = n;
    } else {
        const bool rigid = lam.minCoeff() < 1e-9 * std::max(lam.cwiseAbs().maxCoeff(), 1e-30);
        Mat Kshift = K;
        if (rigid) {
            Kshift = K + std::pow(2.0 * kPi * 1.0, 2) * M;
            notes.push_back("lowest eigenvalue of the linear part below 1e-9 of its largest (a part that no link "
                            "holds to the ground, or very stiff parts): static deflections with "
                            "K + (2 pi x 1 Hz)^2 M");
        }
        const bool has_fg = fg_full.cwiseAbs().maxCoeff() > 0.0;
        Mat T0;
        if (o.reduction == NonlinearOptions::FIXED) {
            std::vector<int> idof, inner;
            for (int i = 0; i < n; ++i)
                (B.cols() > 0 && B.row(i).cwiseAbs().maxCoeff() > 0.0 ? idof : inner).push_back(i);
            const int ni = int(inner.size()), nb = int(idof.size());
            Mat Kii(ni, ni), Mii(ni, ni), Kib(ni, nb);
            for (int i = 0; i < ni; ++i) {
                for (int j = 0; j < ni; ++j) {
                    Kii(i, j) = K(inner[i], inner[j]);
                    Mii(i, j) = M(inner[i], inner[j]);
                }
                for (int j = 0; j < nb; ++j) Kib(i, j) = K(inner[i], idof[j]);
            }
            Vec li;
            Mat Pi;
            eigh(symmetric ? Kii : Mat(0.5 * (Kii + Kii.transpose())), Mii, li, Pi, "reduction");
            std::vector<int> kp;
            for (int i = 0; i < ni; ++i)
                if (std::sqrt(std::max(li[i], 0.0)) < o.w_cut) kp.push_back(i);
            const Mat Psi_i = -solve(Kii, Kib, "reduction with held link points");
            Mat cols(n, (has_fg ? 1 : 0) + P_st.cols());
            if (has_fg) cols.col(0) = fg_full;
            cols.rightCols(P_st.cols()) = P_st;
            const Mat X = solve(Kshift, cols, "static deflections");
            T0 = Mat::Zero(n, int(kp.size()) + nb + X.cols());
            for (size_t j = 0; j < kp.size(); ++j)
                for (int i = 0; i < ni; ++i) T0(inner[i], int(j)) = Pi(i, kp[j]);
            for (int j = 0; j < nb; ++j) {
                T0(idof[j], int(kp.size()) + j) = 1.0;
                for (int i = 0; i < ni; ++i) T0(inner[i], int(kp.size()) + j) = Psi_i(i, j);
            }
            T0.rightCols(X.cols()) = X;
            n_modes = int(kp.size());
            T0 = orthonormalize(T0, M);
        } else {
            std::vector<int> kp;
            for (int i = 0; i < n; ++i)
                if (std::sqrt(std::max(lam[i], 0.0)) < o.w_cut) kp.push_back(i);
            Mat Phi_k(n, int(kp.size()));
            for (size_t j = 0; j < kp.size(); ++j) Phi_k.col(int(j)) = Phi.col(kp[j]);
            Mat cols(n, B.cols() + (has_fg ? 1 : 0) + P_st.cols());
            cols.leftCols(B.cols()) = B;
            if (has_fg) cols.col(B.cols()) = fg_full;
            cols.rightCols(P_st.cols()) = P_st;
            Mat X = solve(Kshift, cols, "static deflections");
            X = X - Phi_k * (Phi_k.transpose() * (M * X));
            const Mat Xc = orthonormalize(X, M);
            T0.resize(n, Phi_k.cols() + Xc.cols());
            T0.leftCols(Phi_k.cols()) = Phi_k;
            T0.rightCols(Xc.cols()) = Xc;
            n_modes = int(kp.size());
        }
        if (T0.cols() == 0) fail("reduction: the basis is empty (no mode below the cut-off frequency)");
        const Mat Kr0 = T0.transpose() * (Ksym * T0), Mr0 = T0.transpose() * (M * T0);
        Vec lr;
        Mat Vr;
        eigh(0.5 * (Kr0 + Kr0.transpose()), 0.5 * (Mr0 + Mr0.transpose()), lr, Vr, "reduction");
        T = T0 * Vr;
    }
    nr = int(T.cols());
    const bool has_power = !pw_links.empty();
    SpMat Kb, Cb;  // K and C without the coefficients of the power laws
    if (has_power) s.KC(o.speed_ref, Kb, Cb, false);
    const Mat KrF = has_power ? Mat(T.transpose() * (Mat(Kb) * T)) : Mat(T.transpose() * (K * T));
    Kr = symmetric ? Mat(0.5 * (KrF + KrF.transpose())) : KrF;
    Cr = T.transpose() * (Mat(has_power ? Cb : Cs) * T);
    Gr = T.transpose() * (Mat(s.G) * T);
    for (const SpMat& Gb : s.Gt) GrT.push_back(T.transpose() * (Mat(Gb) * T));
    for (size_t j = 0; j < pw_links.size(); ++j) {
        const Mat Rr = rel_rows(s, lin.links[pw_links[j]]) * T;  // link coordinates on the reduced unknowns
        KrP.push_back(Rr.transpose() * (pk[j] * Rr));
        CrP.push_back(Rr.transpose() * (pc[j] * Rr));
    }
    if (has_power)
        notes.push_back("links with a power law of the speed: reduced K and C scaled with the speed; the energy "
                        "check is approximate");
    Br = T.transpose() * B;
    fg = T.transpose() * fg_full;
    Pu = T.transpose() * Pu_full;
    // links with speed tables: reduced K and C at the speeds of the tables
    for (double x : rg) {
        SpMat Kx, Cx;
        s.KC(x, Kx, Cx, false);
        const Mat kx = T.transpose() * (Mat(Kx) * T);
        KrT.push_back(symmetric ? Mat(0.5 * (kx + kx.transpose())) : kx);
        CrT.push_back(T.transpose() * (Mat(Cx) * T));
    }
    if (!rg.empty())
        notes.push_back("links with speed tables: reduced K and C interpolated in speed (" + std::to_string(rg.size()) +
                        " points); the energy check is approximate");
    // bores centered on the journal position at rest with the forces of all laws off
    bool any = false;
    for (int j = 0; j < m; ++j) any = any || model.links[nl_links[j]].law.center_static;
    if (any) {
        const Mat fr = link_free_displacement();
        for (int j = 0; j < m; ++j)
            if (model.links[nl_links[j]].law.center_static) {
                P(j, 0) = fr(j, 0);
                P(j, 1) = fr(j, 1);
            }
    }
}

int NonlinearModel::law_of_link(int link) const {
    for (int j = 0; j < m; ++j)
        if (nl_links[j] == link) return j;
    return -1;
}

double NonlinearModel::eccentricity(int j, double y, double z) const {
    if (!((kinds[j] == 1 || kinds[j] == 2) && P(j, 2) > 0.0)) return std::numeric_limits<double>::quiet_NaN();
    return std::hypot(y - P(j, 0), z - P(j, 1)) / P(j, 2);
}

Eigen::MatrixXd NonlinearModel::link_free_displacement() const {
    const Vec d = Br.transpose() * solve(Kr, fg, "static deflection");
    Mat out(m, 2);
    for (int j = 0; j < m; ++j) {
        out(j, 0) = d[2 * j];
        out(j, 1) = d[2 * j + 1];
    }
    return out;
}

NonlinearModel::Static NonlinearModel::static_state() const {
    const Eigen::SelfAdjointEigenSolver<Mat> es(0.5 * (Kr + Kr.transpose()), Eigen::EigenvaluesOnly);
    const Vec ev = es.eigenvalues();
    if (ev.minCoeff() <= 1e-10 * ev.maxCoeff())
        fail("equilibrium at rest: the linear part has rigid-body modes (a rotor that only laws hold); start the run "
             "from rest or add a linear support");
    Static st;
    const Vec Kinv_fg = solve(Kr, fg, "equilibrium at rest");
    if (m == 0) {
        st.q = Kinv_fg;
        st.x = Vec::Zero(0);
        st.f = Mat::Zero(0, 3);
        return st;
    }
    const int n2 = 2 * m;
    const Mat A2 = Br.transpose() * solve(Kr, Br, "equilibrium at rest");
    const Vec d0 = Br.transpose() * Kinv_fg;
    Vec x = d0;
    // a journal whose free position lies beyond its clearance starts on the bore
    for (int j = 0; j < m; ++j)
        if ((kinds[j] == 1 || kinds[j] == 2) && P(j, 2) > 0.0) {
            const double ey = x[2 * j] - P(j, 0), ez = x[2 * j + 1] - P(j, 1);
            const double e = std::hypot(ey, ez);
            if (e > P(j, 2)) {
                x[2 * j] = P(j, 0) + ey * P(j, 2) / e;
                x[2 * j + 1] = P(j, 1) + ez * P(j, 2) / e;
            }
        }
    Vec F = Vec::Zero(n2), FN = Vec::Zero(m), Fp(n2), FNp(m), r(n2);
    auto forces = [&](const Vec& xx, Vec& f, Vec& fnv) {
        for (int j = 0; j < m; ++j)
            law_force(kinds[j], P.row(j).eval().data(), xx[2 * j], xx[2 * j + 1], 0.0, 0.0, 0.0, f[2 * j], f[2 * j + 1],
                      fnv[j]);
    };
    const double tol = 1e-13 * std::max(1.0, lsc.minCoeff() / 1.5e-4);
    for (int it = 0; it < 500; ++it) {
        forces(x, F, FN);
        r = x - d0 - A2 * F;
        if (r.cwiseAbs().maxCoeff() < tol) break;
        Mat J = Mat::Zero(n2, n2);
        for (int j = 0; j < n2; ++j) {
            const double h = 6.6666666667e-7 * lsc[j / 2];
            Vec xp = x;
            xp[j] += h;
            forces(xp, Fp, FNp);
            J.col(j) = (Fp - F) / h;
        }
        const Vec dx = -Eigen::PartialPivLU<Mat>(Mat::Identity(n2, n2) - A2 * J).solve(r);
        const double sc = std::min(1.0, 0.05 * lsc.minCoeff() / std::max(dx.cwiseAbs().maxCoeff(), 1e-30));
        x = x + sc * dx;
    }
    forces(x, F, FN);
    r = x - d0 - A2 * F;
    if (!(r.cwiseAbs().maxCoeff() <= 1e3 * tol))
        fail("equilibrium at rest: the iteration did not converge (residual " + num(r.cwiseAbs().maxCoeff()) + ")");
    st.q = Kinv_fg + solve(Kr, Br * F, "equilibrium at rest");
    st.x = x;
    st.f.resize(m, 3);
    for (int j = 0; j < m; ++j) {
        st.f(j, 0) = F[2 * j];
        st.f(j, 1) = F[2 * j + 1];
        st.f(j, 2) = FN[j];
    }
    return st;
}

// ------------------------------------------------------------------------------------------------- integration
NonlinearResult NonlinearModel::run(const SpinProfile& prof, double T_end, bool start_static,
                                    const Eigen::VectorXd* q0, const Eigen::VectorXd* v0,
                                    const Progress& progress) const {
    const double dt = opts.dt;
    const int every = opts.every;
    if (!(dt > 0.0)) fail("nonlinear run-up: the time step must be positive");
    if (every < 1) fail("nonlinear run-up: a sample at least every step");
    const double Tt = std::isnan(T_end) ? prof.end() : T_end;
    if (!(Tt > 0.0)) fail("nonlinear run-up: the end time must be positive");
    const long nstep = std::lround(Tt / dt);
    if (nstep < 1) fail("nonlinear run-up: the end time is shorter than one time step");
    const int nout = int(nstep / every) + 1, n2 = 2 * m;
    const int nu = int(U.size());
    Vec q = q0 ? *q0 : (start_static ? static_state().q : Vec(Vec::Zero(nr)));
    Vec v = v0 ? *v0 : Vec(Vec::Zero(nr));
    if (q.size() != nr || v.size() != nr) fail("nonlinear run-up: the start state has the wrong size");

    // external force at a time; returns the speed
    const BodyMotion motion(*sys, prof);
    auto fext = [&](double t, Vec& out) {
        double om, al, phi;
        prof.at(t, om, al, phi);
        out = fg;
        for (int k = 0; k < nu; ++k) {
            double w, a_, ang;
            motion.at(ub[k], t, om, al, phi, w, a_, ang);
            const double c = std::cos(ang + ph[k]), sn = std::sin(ang + ph[k]);
            const double ay = U[k] * (w * w * c + a_ * sn), az = U[k] * (w * w * sn - a_ * c);
            out += ay * Pu.col(2 * k) + az * Pu.col(2 * k + 1);
        }
        return om;
    };
    // adds the gyroscopic matrices of the bodies with a spin table at a reference speed
    auto add_tables = [&](double om, Mat& D) {
        for (size_t k = 0; k < GrT.size(); ++k) D += sys->body_table[sys->table_bodies[k]].at(om) * GrT[k];
    };
    // adds the coefficients of the power laws at a reference speed
    auto add_power = [&](double om, Mat& Kx, Mat& Cx) {
        for (size_t j = 0; j < pw_links.size(); ++j) {
            const double sc = lin.links[pw_links[j]].power.scale(om);
            Kx += sc * KrP[j];
            Cx += sc * CrP[j];
        }
    };
    std::vector<std::vector<double>> prow(m, std::vector<double>(kNpar));
    for (int j = 0; j < m; ++j)
        for (int k = 0; k < kNpar; ++k) prow[j][k] = P(j, k);
    auto forces = [&](const Vec& X, const Vec& Vv, double om, Vec& Fo, Vec& FNo) {
        for (int j = 0; j < m; ++j)
            law_force(kinds[j], prow[j].data(), X[2 * j], X[2 * j + 1], Vv[2 * j], Vv[2 * j + 1], om, Fo[2 * j],
                      Fo[2 * j + 1], FNo[j]);
    };

    Vec f0(nr), f1(nr);
    const double om0 = fext(0.0, f0);
    Mat Kc = Kr, Cc = Cr;
    if (!rg.empty()) {
        interp_mat(rg, KrT, om0, Kc);
        interp_mat(rg, CrT, om0, Cc);
    }
    add_power(om0, Kc, Cc);
    Vec fnl = Vec::Zero(n2), fn = Vec::Zero(m);
    if (m > 0) {
        const Vec d = Br.transpose() * q, dv = Br.transpose() * v;
        forces(d, dv, om0, fnl, fn);
    }
    Vec a = f0 + Br * fnl - (Cc + om0 * Gr) * v - Kc * q;  // the reduced mass matrix is the identity
    if (!GrT.empty()) {
        Mat Dt = Mat::Zero(nr, nr);
        add_tables(om0, Dt);
        a -= Dt * v;
    }

    NonlinearResult res;
    res.nstep = nstep;
    res.Q.resize(nout, nr);
    res.V.resize(nout, nr);
    res.A.resize(nout, nr);
    res.F = Mat::Zero(nout, 3 * m);
    res.E = Mat::Zero(nout, 4);
    res.Nf = Vec::Zero(nout);
    res.energy_exact = rg.empty() && symmetric && pw_links.empty();

    const double b = 0.25, g = 0.5;
    const double c1 = g / (b * dt);
    const double dom = opts.refactor_domega;
    const double tol = m > 0 ? opts.newton_tol * lsc.minCoeff() : 0.0;
    double om_f = -1e9;
    const double E0 = 0.5 * v.dot(v) + 0.5 * q.dot(Kc * q);
    double Wext = 0.0, Dlin = 0.0, Wnl = 0.0;
    Mat Ct = Cc, Sinv(nr, nr), W(nr, n2), A2(n2, n2), J(n2, n2), Jm(n2, n2);
    const Mat Brt = Br.transpose(), Inr = Mat::Identity(nr, nr), In2 = Mat::Identity(n2, n2);
    Vec F = Vec::Zero(n2), FN = Vec::Zero(m), Fp = Vec::Zero(n2), FNp = Vec::Zero(m), Gf = Vec::Zero(n2),
        GN = Vec::Zero(m);
    Vec x(n2), xp(n2), vp(n2), xn(n2), vn(n2), sres(n2), r(n2), hh(m), dx(n2);
    Vec rhs(nr), qs(nr), ds(n2), d0(n2), v0d(n2), a0d(n2), cv0(n2), q1(nr), a1(nr), v1(nr), dq(nr), vm(nr);
    auto norm2 = [&](const Vec& y) { return n2 == 2 ? std::hypot(y[0], y[1]) : std::sqrt(y.squaredNorm()); };
    const long pstep = std::max<long>(1, nstep / 200);
    for (long kstep = 0; kstep <= nstep; ++kstep) {
        if (kstep % every == 0) {
            const int ko = int(kstep / every);
            res.Q.row(ko) = q.transpose();
            res.V.row(ko) = v.transpose();
            res.A.row(ko) = a.transpose();
            for (int j = 0; j < m; ++j) {
                res.F(ko, 3 * j) = fnl[2 * j];
                res.F(ko, 3 * j + 1) = fnl[2 * j + 1];
                res.F(ko, 3 * j + 2) = fn[j];
            }
            res.E(ko, 0) = 0.5 * v.dot(v) + 0.5 * q.dot(Kc * q) - E0;
            res.E(ko, 1) = Wext;
            res.E(ko, 2) = Dlin;
            res.E(ko, 3) = Wnl;
        }
        if (kstep == nstep) break;
        const double t1 = double(kstep + 1) * dt;
        const double om = fext(t1, f1);
        if (std::fabs(om - om_f) > dom) {
            if (!rg.empty()) {
                interp_mat(rg, KrT, om, Kc);
                interp_mat(rg, CrT, om, Cc);
            }
            if (!pw_links.empty()) {
                if (rg.empty()) {
                    Kc = Kr;
                    Cc = Cr;
                }
                add_power(om, Kc, Cc);
            }
            Ct = Cc + om * Gr;
            add_tables(om, Ct);
            const Mat S = Inr / (b * dt * dt) + c1 * Ct + Kc;
            Sinv = S.inverse();
            if (!Sinv.allFinite()) fail("nonlinear run-up: the step matrix is singular at the time " + num(t1));
            W = Sinv * Br;
            A2 = Brt * W;
            om_f = om;
        }
        rhs = f1 + (q / (b * dt * dt) + v / (b * dt) + (0.5 / b - 1.0) * a) +
              Ct * (c1 * q + (g / b - 1.0) * v + (dt * (g / (2.0 * b) - 1.0)) * a);
        qs = Sinv * rhs;
        int it = 0;
        if (m > 0) {
            ds = Brt * qs;
            d0 = Brt * q;
            v0d = Brt * v;
            a0d = Brt * a;
            cv0 = (1.0 - g / b) * v0d + (dt * (1.0 - g / (2.0 * b))) * a0d - c1 * d0;
            x = ds + A2 * fnl;
            bool conv = false;
            vp = c1 * x + cv0;
            forces(x, vp, om, F, FN);
            r = x - ds - A2 * F;
            double rn = norm2(r);
            while (it < opts.newton_maxit) {
                if (rn < tol) {
                    conv = true;
                    break;
                }
                for (int i = 0; i < m; ++i)
                    hh[i] = std::min(1e-7 * lsc[i], (1e-4 * std::hypot(c1 * x[2 * i] + cv0[2 * i],
                                                                       c1 * x[2 * i + 1] + cv0[2 * i + 1]) +
                                                     1e-12) /
                                                        c1);
                J.setZero();
                for (int jj = 0; jj < 2; ++jj) {
                    xp = x;
                    for (int i = 0; i < m; ++i) xp[2 * i + jj] += hh[i];
                    vp = c1 * xp + cv0;
                    forces(xp, vp, om, Fp, FNp);
                    for (int i = 0; i < m; ++i) {
                        J(2 * i, 2 * i + jj) = (Fp[2 * i] - F[2 * i]) / hh[i];
                        J(2 * i + 1, 2 * i + jj) = (Fp[2 * i + 1] - F[2 * i + 1]) / hh[i];
                    }
                }
                Jm = In2 - A2 * J;
                if (n2 == 2) {
                    const double det = Jm(0, 0) * Jm(1, 1) - Jm(0, 1) * Jm(1, 0);
                    dx[0] = -(Jm(1, 1) * r[0] - Jm(0, 1) * r[1]) / det;
                    dx[1] = -(-Jm(1, 0) * r[0] + Jm(0, 0) * r[1]) / det;
                } else {
                    dx = -Eigen::PartialPivLU<Mat>(Jm).solve(r);
                }
                double lam = 1.0;
                for (int i = 0; i < m; ++i) {
                    const double lim = 0.05 * lsc[i];
                    const double mx = std::max(std::fabs(dx[2 * i]), std::fabs(dx[2 * i + 1]));
                    if (mx > lim && lim / mx < lam) lam = lim / mx;
                }
                double sn = rn;
                for (int ls = 0; ls < 30; ++ls) {
                    xn = x + lam * dx;
                    vn = c1 * xn + cv0;
                    forces(xn, vn, om, Gf, GN);
                    sres = xn - ds - A2 * Gf;
                    sn = norm2(sres);
                    if (sn < (1.0 - 1e-4 * lam) * rn) break;
                    lam *= 0.5;
                }
                x = xn;
                F = Gf;
                r = sres;
                FN = GN;
                rn = sn;
                ++it;
            }
            if (!conv) {
                ++res.nfail;
                const int ko = int(kstep / every);
                if (rn > res.Nf[ko]) res.Nf[ko] = rn;
            }
        }
        if (it > res.nit_max) res.nit_max = it;
        if (m > 0)
            q1 = qs + W * F;
        else
            q1 = qs;
        a1 = (q1 - q) / (b * dt * dt) - v / (b * dt) - (0.5 / b - 1.0) * a;
        v1 = v + dt * ((1.0 - g) * a + g * a1);
        dq = q1 - q;
        vm = 0.5 * (v + v1);
        Wext += dq.dot(0.5 * (f0 + f1));
        Dlin += dt * vm.dot(Cc * vm);
        if (m > 0) Wnl += (Brt * dq).dot(0.5 * (fnl + F));
        q = q1;
        v = v1;
        a = a1;
        if (m > 0) {
            fnl = F;
            fn = FN;
        }
        f0 = f1;
        if (progress && (kstep + 1) % pstep == 0) progress(double(kstep + 1) / double(nstep));
    }
    res.t.resize(nout);
    res.speed.resize(nout);
    res.angle.resize(nout);
    res.body_angle.assign(opts.angle_bodies.size(), std::vector<double>(nout));
    for (int k = 0; k < nout; ++k) {
        double al;
        res.t[k] = double(k) * dt * double(every);
        prof.at(res.t[k], res.speed[k], al, res.angle[k]);
        for (size_t j = 0; j < opts.angle_bodies.size(); ++j) {
            double w, a_;
            motion.at(opts.angle_bodies[j], res.t[k], res.speed[k], 0.0, res.angle[k], w, a_, res.body_angle[j][k]);
        }
    }
    double emax = 0.0, wmax = 0.0;
    for (int k = 0; k < nout; ++k) {
        emax = std::max(emax, std::fabs(res.E(k, 0) - (res.E(k, 1) - res.E(k, 2) + res.E(k, 3))));
        for (int c = 1; c < 4; ++c) wmax = std::max(wmax, std::fabs(res.E(k, c)));
    }
    res.energy_residual = emax / std::max(wmax, 1e-30);
    res.newton_residual_fail_max = res.Nf.size() ? res.Nf.maxCoeff() : 0.0;
    return res;
}

// ------------------------------------------------------------------------------------------------- records
std::vector<Output> NonlinearModel::default_outputs() const {
    std::vector<Output> out = lat::default_outputs(*sys);
    for (int j = 0; j < m; ++j) {
        const std::string& name = lin.links[nl_links[j]].name;
        const bool clearance = (kinds[j] == 1 || kinds[j] == 2) && P(j, 2) > 0.0;
        for (int kind : {int(Output::LINK_RELATIVE), int(Output::LAW_FORCE), int(Output::CONTACT_FORCE),
                         int(Output::ECCENTRICITY)}) {
            if ((kind == Output::CONTACT_FORCE || kind == Output::ECCENTRICITY) && !clearance) continue;
            Output o;
            o.kind = Output::Kind(kind);
            o.index = nl_links[j];
            o.label = std::string(kind == Output::LINK_RELATIVE ? "R:" : kind == Output::LAW_FORCE ? "L:"
                                  : kind == Output::CONTACT_FORCE ? "N:" : "E:") + name;
            out.push_back(o);
        }
    }
    return out;
}

Records NonlinearModel::records(const NonlinearResult& res, const std::vector<Output>& outputs) const {
    const System& s = *sys;
    const int ns = int(res.t.size()), no = int(outputs.size());
    Records rec;
    rec.t = res.t;
    rec.speed = res.speed;
    rec.angle = res.angle;
    for (int b : opts.angle_bodies) rec.body.push_back(s.body_name.at(b));
    rec.body_angle = res.body_angle;
    rec.x = Eigen::MatrixXcd::Zero(ns, no);
    // rows of T of the lateral unknowns of a point
    auto rows2 = [&](const Ref& at) {
        Mat R(2, nr);
        R.row(0) = T.row(s.dof(at, 0));
        R.row(1) = T.row(s.dof(at, 1));
        return R;
    };
    for (int io = 0; io < no; ++io) {
        const Output& o = outputs[io];
        rec.label.push_back(o.label);
        Records::Role role = Records::VECTOR;
        if (o.kind == Output::DISPLACEMENT || o.kind == Output::SENSOR) {
            const Ref& at = o.kind == Output::SENSOR ? s.model.sensors[o.index].at : o.at;
            const Mat* X = &res.Q;
            if (o.kind == Output::SENSOR) {
                const Sensor::Quantity qn = s.model.sensors[o.index].quantity;
                X = qn == Sensor::VELOCITY ? &res.V : qn == Sensor::ACCELERATION ? &res.A : &res.Q;
            }
            const Mat Y = (*X) * rows2(at).transpose();
            for (int k = 0; k < ns; ++k) rec.x(k, io) = cplx(Y(k, 0), Y(k, 1));
        } else {
            const Link& l = lin.links.at(o.index);
            const int j = law_of_link(o.index);
            if (j < 0 && o.kind != Output::LINK_FORCE && o.kind != Output::LINK_MOMENT &&
                o.kind != Output::LINK_RELATIVE)
                fail("the output '" + o.label + "' needs a link with a nonlinear law");
            // u_a - u_b in [v, w, tz, b] where the link acts, as rows on the reduced unknowns
            Mat Ra(4, nr);
            for (int a = 0; a < 4; ++a) {
                Ra.row(a) = T.row(s.dof(l.a, a));
                if (!l.b.ground()) Ra.row(a) -= T.row(s.dof(l.b, a));
            }
            if (l.offset != 0.0) Ra = (lever(l.offset) * Ra).eval();
            const Mat da = res.Q * Ra.transpose();
            if (o.kind == Output::LINK_RELATIVE) {
                for (int k = 0; k < ns; ++k) rec.x(k, io) = cplx(da(k, 0), da(k, 1));
            } else if (o.kind == Output::LINK_FORCE || o.kind == Output::LINK_MOMENT) {
                const int i = o.kind == Output::LINK_FORCE ? 0 : 2;  // the law acts on the lateral unknowns only
                const Mat va = res.V * Ra.transpose();
                Mat4 K4, C4;
                l.matrices(0.0, K4, C4);
                for (int k = 0; k < ns; ++k) {
                    if (l.speed_dependent()) l.matrices(res.speed[k], K4, C4);
                    double fy = K4.row(i).dot(da.row(k)) + C4.row(i).dot(va.row(k));
                    double fz = K4.row(i + 1).dot(da.row(k)) + C4.row(i + 1).dot(va.row(k));
                    if (j >= 0 && i == 0) {
                        fy -= res.F(k, 3 * j);
                        fz -= res.F(k, 3 * j + 1);
                    }
                    rec.x(k, io) = cplx(fy, fz);
                }
            } else if (o.kind == Output::LAW_FORCE) {
                for (int k = 0; k < ns; ++k) rec.x(k, io) = cplx(res.F(k, 3 * j), res.F(k, 3 * j + 1));
            } else if (o.kind == Output::CONTACT_FORCE) {
                role = Records::CONTACT;
                for (int k = 0; k < ns; ++k) rec.x(k, io) = cplx(res.F(k, 3 * j + 2), 0.0);
            } else {
                role = Records::ECCENTRICITY;
                if (std::isnan(eccentricity(j, 0.0, 0.0)))
                    fail("the output '" + o.label + "' needs a law with a clearance");
                for (int k = 0; k < ns; ++k) rec.x(k, io) = cplx(eccentricity(j, da(k, 0), da(k, 1)), 0.0);
            }
        }
        rec.role.push_back(role);
    }
    return rec;
}

}  // namespace lat
}  // namespace rd
