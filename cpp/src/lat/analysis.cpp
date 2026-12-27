/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * analysis.cpp - linear analyses of a lateral model (analysis.hpp).
 */
#include "lat/analysis.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <mutex>
#include <random>
#include <set>

#include <Eigen/Eigenvalues>
#include <Eigen/SparseLU>

#include "core/krylov.hpp"
#include "core/parallel.hpp"

namespace rd {
namespace lat {

namespace {

const double kTwoPi = 6.283185307179586476925;

[[noreturn]] void fail(const std::string& msg) { throw std::runtime_error(msg); }

// forward and backward circular components of the lateral pair (Y, Z)
void orbit(cplx Y, cplx Z, cplx& f, cplx& b) {
    const cplx iZ(-Z.imag(), Z.real());
    f = 0.5 * (Y + iZ);
    b = 0.5 * (Y - iZ);
}

Eigen::VectorXcd times(const SpMat& A, const Eigen::VectorXcd& v) {
    Eigen::VectorXcd out(v.size());
    out.real() = A * v.real();
    out.imag() = A * v.imag();
    return out;
}

// Diagonal similarity T -> D^-1 T D that brings the 1-norms of each row and its column close together (Parlett and
// Reinsch). The factors are powers of two, so the scaling adds no rounding error; the eigenvalues are unchanged and an
// eigenvector y of the scaled matrix gives the eigenvector D y of T. The states of the lateral model differ by
// several orders of magnitude (displacements and their rates, translations and slopes); without the scaling the
// QR iteration loses that many digits.
void balance(Eigen::MatrixXd& T, Eigen::VectorXd& d) {
    const int n = int(T.rows());
    d = Eigen::VectorXd::Ones(n);
    for (bool done = false; !done;) {
        done = true;
        for (int i = 0; i < n; ++i) {
            double c = T.col(i).cwiseAbs().sum() - std::fabs(T(i, i));
            const double r = T.row(i).cwiseAbs().sum() - std::fabs(T(i, i));
            if (!(c > 0.0) || !(r > 0.0) || !std::isfinite(c) || !std::isfinite(r)) continue;
            const double sum = c + r;
            double f = 1.0;
            while (c < 0.5 * r) {
                f *= 2.0;
                c *= 4.0;
            }
            while (c >= 2.0 * r) {
                f *= 0.5;
                c *= 0.25;
            }
            if ((c + r) / f < 0.95 * sum) {
                done = false;
                d[i] *= f;
                T.row(i) /= f;
                T.col(i) *= f;
            }
        }
    }
}

// Estimate |P| |P^-1 r| / |r| of the condition number of P = K + sigma D + sigma^2 M in the 1-norm, the larger one for
// two pseudo-random vectors r. Above kSingular P is singular to working precision, which happens when the shift is at
// an eigenvalue (zero for a model with a part that moves without a restoring force).
const double kSingular = 1e13;
const double kInfinity = std::numeric_limits<double>::infinity();

template <class Vector, class Solve>
double condition(double norm1, int n, const Solve& solve) {
    std::mt19937 gen(20261222u);
    std::uniform_real_distribution<double> U(-1.0, 1.0);
    double largest = 0.0;
    for (int pass = 0; pass < 2; ++pass) {
        Vector r(n);
        for (int i = 0; i < n; ++i) r[i] = U(gen);
        const Vector u = solve(r);
        const double estimate = norm1 * u.template lpNorm<1>() / r.template lpNorm<1>();
        if (!(estimate < kInfinity)) return kInfinity;  // also if it is not a number
        largest = std::max(largest, estimate);
    }
    return largest;
}

const char* const kShiftMessage = "eigenvalues: the shift is at an eigenvalue (K + sigma D + sigma^2 M is singular); "
                                  "give another shift. A model without a link to the ground has eigenvalues at zero";

// Negative real shift for a model with eigenvalues at zero: -w 10^(k/2) with the smallest k from 0 to 8 for which the
// condition number is below 1e7, or the one with the least condition number. The relative error of the eigenvalues from
// the sparse solver is 1e-8 or less at this level. It grows with the condition number, and also with a shift far above
// the frequencies of interest.
template <class Condition>
double shift_beside_zero(double w, const Condition& condition_at) {
    double best = kInfinity, shift = 0.0;
    for (int k = 0; k <= 8 && !(best < 1e7); ++k) {
        const double sg = -(w > 0.0 ? w : 1.0) * std::pow(10.0, 0.5 * k), c = condition_at(sg);
        if (c < best) {
            best = c;
            shift = sg;
        }
    }
    if (!(best < kSingular))
        fail("eigenvalues: K + sigma D + sigma^2 M is singular to working precision for every shift sigma; a "
             "coordinate of the model has neither mass nor stiffness (for example the tilt of a point body without "
             "tilt inertia), or a part is far stiffer than the others (for example a very short element with a large "
             "shear coefficient)");
    return shift;
}

// Frequency of the force of an unbalance on a turning body and its direction (+1: from +y to +z). With a speed ratio r
// the frequency is |r| x speed, which has the sign of the reference speed; with a spin table it is the magnitude of the
// spin speed.
void excitation(const System& s, int body, double speed, double& w, double& sgn) {
    if (!s.body_table[body].empty()) {
        const double sp = s.body_table[body].at(speed);
        w = std::fabs(sp);
        sgn = sp < 0.0 ? -1.0 : 1.0;
        return;
    }
    const double r = s.body_spin[body];
    w = std::fabs(r) * speed;
    sgn = r > 0.0 ? 1.0 : -1.0;
}

// Modes with the same eigenvalue (relative difference up to 1e-7): if their vectors contain circular modes of both
// whirl directions, as in an axisymmetric model, these take the place of the arbitrary combinations that a solver
// returns, the backward ones first. The forward fraction of a combination c is c* Gf c / c* (Gf + Gb) c, with the
// products Gf and Gb of the forward and backward components of the orbits; its stationary values give the vectors.
void circular_modes(int nnode, const std::vector<cplx>& lam, Eigen::MatrixXcd& vec) {
    const int n = int(lam.size());
    std::vector<char> done(n, 0);
    for (int j = 0; j < n; ++j) {
        std::vector<int> set;
        const double tol = 1e-7 * std::abs(lam[j]);
        for (int k = j; k < n && lam[k].imag() - lam[j].imag() <= tol; ++k)
            if (!done[k] && std::abs(lam[k] - lam[j]) <= tol) set.push_back(k);
        const int m = int(set.size());
        if (m < 2) continue;
        Eigen::MatrixXcd V(vec.rows(), m), F(nnode, m), B(nnode, m);
        for (int k = 0; k < m; ++k) {
            done[set[k]] = 1;
            V.col(k) = vec.col(set[k]).normalized();
            for (int nd = 0; nd < nnode; ++nd) orbit(V(NDOF * nd, k), V(NDOF * nd + 1, k), F(nd, k), B(nd, k));
        }
        const Eigen::MatrixXcd Gf = F.adjoint() * F, G = Gf + B.adjoint() * B;
        const Eigen::VectorXd size = Eigen::SelfAdjointEigenSolver<Eigen::MatrixXcd>(G, false).eigenvalues();
        if (!(size[0] > 1e-8 * size[m - 1])) continue;  // the vectors are parallel to each other
        const Eigen::GeneralizedSelfAdjointEigenSolver<Eigen::MatrixXcd> ge(Gf, G);
        const Eigen::VectorXd& mu = ge.eigenvalues();  // forward fractions in ascending order
        bool circular = mu[0] < 1e-3 && mu[m - 1] > 1.0 - 1e-3;
        for (int k = 0; k < m; ++k) circular = circular && (mu[k] < 1e-3 || mu[k] > 1.0 - 1e-3);
        if (!circular) continue;
        const Eigen::MatrixXcd U = V * ge.eigenvectors();
        for (int k = 0; k < m; ++k) vec.col(set[k]) = U.col(k).normalized();
    }
}

}  // namespace

// ------------------------------------------------------------------------------------------------- eigenvalues
ModeSet eig(const System& s, double speed, const EigenOptions& opt) {
    SpMat K, C;
    s.KC(speed, K, C);
    const SpMat D = s.damping(C, speed);
    const int n = s.n;
    ModeSet md;
    md.speed = speed;
    std::vector<cplx> lam;  // whirl eigenvalues found
    std::vector<int> col;   // and their columns in W
    Eigen::MatrixXcd W;     // eigenvectors of T (2 n rows)
    // The iteration of the sparse solver computes 2 n - 2 eigenvalues at most. If no number of eigenvalues is given and
    // that many are needed, for a small model, the dense solver computes all of them.
    const int nev_max = 2 * n - 2;
    bool dense = !opt.sparse;
    if (!dense && opt.nev <= 0) dense = 2 * opt.nmodes + 8 >= nev_max;
    cplx sg = opt.shift;
    const bool may_move = opt.auto_shift && opt.shift == 0.0;
    if (!dense) {
        Eigen::SparseLU<SpMatC, Eigen::COLAMDOrdering<int>> lu;
        const auto factorize = [&](cplx z) {  // returns the condition number
            SpMatC P = K.cast<cplx>() + z * D.cast<cplx>() + (z * z) * s.M.cast<cplx>();
            P.makeCompressed();
            lu.compute(P);
            if (lu.info() != Eigen::Success) return kInfinity;
            double norm1 = 0.0;
            for (int j = 0; j < P.outerSize(); ++j) {
                double sum = 0.0;
                for (SpMatC::InnerIterator it(P, j); it; ++it) sum += std::abs(it.value());
                norm1 = std::max(norm1, sum);
            }
            const auto solve = [&](const Eigen::VectorXcd& r) { return Eigen::VectorXcd(lu.solve(r)); };
            return condition<Eigen::VectorXcd>(norm1, n, solve);
        };
        if (!(factorize(sg) < kSingular)) {
            if (!may_move) fail(kShiftMessage);
            sg = shift_beside_zero(opt.wmin, factorize);
            factorize(sg);
        }
        const SpMatC Mc = s.M.cast<cplx>();
        SpMatC DMc = D.cast<cplx>() + sg * Mc;
        Eigen::VectorXcd rhs, u;
        auto op = [&](const Eigen::VectorXcd& v, Eigen::VectorXcd& out) {
            rhs = Mc * v.tail(n) + DMc * v.head(n);
            u = lu.solve(rhs);
            out.resize(2 * n);
            out.head(n) = -u;
            out.tail(n) = v.head(n) - sg * u;
        };
        // The eigenvalues nearest to the shift hold conjugates, eigenvalues below wmin and real ones (overdamped
        // motions). Without a number given, 2 nmodes + 8 are computed, and twice as many again while fewer than nmodes
        // whirl eigenvalues are among them.
        int nev = opt.nev > 0 ? opt.nev : 2 * opt.nmodes + 8;
        nev = std::max(1, std::min(nev, nev_max));
        for (;;) {
            int ncv = opt.ncv > 0 ? opt.ncv : std::max(2 * nev + 20, 40);
            ncv = std::max(nev + 2, std::min(ncv, 2 * n));
            std::vector<cplx> nu;
            int nops = 0;
            md.nev = nev;
            md.nconv = krylov_schur(2 * n, op, nev, ncv, opt.tol, opt.maxit, nu, W, nops);
            double numax = 0.0;
            for (const cplx& v : nu) numax = std::max(numax, std::abs(v));
            lam.clear();
            col.clear();
            for (int i = 0; i < int(nu.size()); ++i) {
                if (!(std::abs(nu[i]) > 1e-13 * numax)) continue;
                const cplx l = sg + 1.0 / nu[i];
                if (l.imag() > opt.wmin) {
                    lam.push_back(l);
                    col.push_back(i);
                }
            }
            if (opt.nev > 0 || int(lam.size()) >= opt.nmodes) break;
            if (2 * nev >= nev_max) {
                dense = true;
                lam.clear();
                col.clear();
                md.nev = 0;
                md.nconv = -1;
                break;
            }
            nev *= 2;
        }
    }
    if (dense) {
        // of a complex shift, a real shift of the same magnitude on the stable side
        double sr = !opt.sparse || sg.imag() == 0.0 ? sg.real() : -std::abs(sg);
        const Eigen::MatrixXd Md(s.M), Dd(D);
        Eigen::PartialPivLU<Eigen::MatrixXd> lu;
        const auto factorize = [&](double z) {
            const Eigen::MatrixXd P = Eigen::MatrixXd(K) + z * Dd + (z * z) * Md;
            lu.compute(P);
            const auto solve = [&](const Eigen::VectorXd& r) { return Eigen::VectorXd(lu.solve(r)); };
            return condition<Eigen::VectorXd>(P.cwiseAbs().colwise().sum().maxCoeff(), n, solve);
        };
        if (!(factorize(sr) < kSingular)) {
            if (!may_move) fail(kShiftMessage);
            sr = shift_beside_zero(opt.wmin, factorize);
            factorize(sr);
        }
        sg = sr;
        const Eigen::MatrixXd DM = Dd + sr * Md;
        const Eigen::MatrixXd X1 = lu.solve(DM), X2 = lu.solve(Md);
        Eigen::MatrixXd T(2 * n, 2 * n);
        T.topLeftCorner(n, n) = -X1;
        T.topRightCorner(n, n) = -X2;
        T.bottomLeftCorner(n, n) = Eigen::MatrixXd::Identity(n, n) - sr * X1;
        T.bottomRightCorner(n, n) = -sr * X2;
        Eigen::VectorXd scale;
        balance(T, scale);
        const Eigen::EigenSolver<Eigen::MatrixXd> es(T, true);
        if (es.info() != Eigen::Success) fail("eigenvalues: the QR iteration failed");
        const Eigen::VectorXcd nu = es.eigenvalues();
        W = es.eigenvectors();
        for (int i = 0; i < W.rows(); ++i) W.row(i) *= scale[i];
        const double numax = nu.cwiseAbs().maxCoeff();
        for (int i = 0; i < nu.size(); ++i) {
            if (!(std::abs(nu[i]) > 1e-13 * numax)) continue;  // infinite eigenvalue
            const cplx l = sr + 1.0 / nu[i];
            if (l.imag() > opt.wmin) {
                lam.push_back(l);
                col.push_back(i);
            }
        }
    }
    std::vector<int> order(lam.size());
    for (size_t k = 0; k < order.size(); ++k) order[k] = int(k);
    std::stable_sort(order.begin(), order.end(), [&](int a, int b) { return lam[a].imag() < lam[b].imag(); });
    md.shift = sg;
    md.vec.resize(n, order.size());
    for (size_t k = 0; k < order.size(); ++k) {
        md.lam.push_back(lam[order[k]]);
        md.vec.col(k) = W.col(col[order[k]]).head(n);
    }
    circular_modes(s.nnode, md.lam, md.vec);
    if (md.size() > opt.nmodes) {
        md.lam.resize(std::max(opt.nmodes, 0));
        md.vec.conservativeResize(Eigen::NoChange, md.size());
    }
    return md;
}

double forward_fraction(const System& s, const Eigen::VectorXcd& v) {
    double pf = 0.0, pb = 0.0;
    for (int nd = 0; nd < s.nnode; ++nd) {
        cplx f, b;
        orbit(v[NDOF * nd], v[NDOF * nd + 1], f, b);
        pf += std::norm(f);
        pb += std::norm(b);
    }
    return pf / (pf + pb);
}

Shares energy_shares(const System& s, const Eigen::VectorXcd& v, double speed) {
    Shares sh;
    const Eigen::VectorXcd Mv = times(s.M, v);
    Eigen::VectorXd ke(s.n);
    for (int i = 0; i < s.n; ++i) ke[i] = (std::conj(v[i]) * Mv[i]).real();
    const double tot = ke.sum();
    for (size_t b = 0; b < s.body_name.size(); ++b) {
        double sum = 0.0;
        for (int nd : s.body_nodes[b])
            for (int a = 0; a < NDOF; ++a) sum += ke[NDOF * nd + a];
        sh.kin_body.push_back(sum / tot);
        size_t r = 0;
        while (r < sh.kin_role.size() && sh.kin_role[r].first != s.body_role[b]) ++r;
        if (r == sh.kin_role.size()) sh.kin_role.emplace_back(s.body_role[b], 0.0);
        sh.kin_role[r].second += sum / tot;
    }
    SpMat K, C;
    s.KC(speed, K, C);
    const SpMat Kt = K.transpose();
    const Eigen::VectorXcd Kv = 0.5 * (times(K, v) + times(Kt, v));
    const double tot_se = v.dot(Kv).real();  // dot conjugates its first argument
    double sum_se = 0.0;
    for (const Link& l : s.model.links) {
        Mat4 K4, C4;
        l.matrices(speed, K4, C4);
        const Eigen::Matrix4cd Ks = (0.5 * (K4 + K4.transpose())).cast<cplx>();
        const Eigen::Vector4cd d = s.link_rel(l, v);
        const Eigen::Vector2cd dt = d.tail<2>(), dl = d.head<2>();
        const double tilt = dt.dot(Ks.bottomRightCorner<2, 2>() * dt).real();
        const double lat = l.coupled() ? d.dot(Ks * d).real() - tilt : dl.dot(Ks.topLeftCorner<2, 2>() * dl).real();
        sh.se_lat.push_back(lat / tot_se);
        sh.se_tilt.push_back(tilt / tot_se);
        sh.se.push_back((lat + tilt) / tot_se);
        sum_se += sh.se.back();
    }
    sh.se_beams = 1.0 - sum_se;
    return sh;
}

double mac(const Eigen::VectorXcd& a, const Eigen::VectorXcd& b) {
    return std::norm(a.dot(b)) / (a.squaredNorm() * b.squaredNorm());
}

// f(i) for i = 0 .. n-1 on the given number of threads, with the progress after each
template <class F>
static void sweep(size_t n, int threads, const Progress& progress, const F& f) {
    std::mutex one;
    int done = 0;
    parallel_for(int(n), threads, [&](int i) {
        f(i);
        if (!progress) return;
        std::lock_guard<std::mutex> lock(one);
        progress(double(++done) / n);
    });
}

// ------------------------------------------------------------------------------------------------- Campbell
Campbell campbell(const System& s, const std::vector<double>& speeds, const EigenOptions& opt, double wmax,
                  bool shares, const Progress& progress, int threads) {
    Campbell c;
    c.speeds = speeds;
    c.modes.resize(speeds.size());
    c.fwd_frac.resize(speeds.size());
    c.shares.resize(speeds.size());
    sweep(speeds.size(), threads, progress, [&](int i) {
        const double speed = speeds[i];
        ModeSet all = eig(s, speed, opt), md;
        md.speed = speed;
        md.nev = all.nev;
        md.nconv = all.nconv;
        md.shift = all.shift;
        std::vector<int> listed;
        for (int j = 0; j < all.size(); ++j)
            if (all.lam[j].imag() <= wmax) listed.push_back(j);
        md.vec.resize(s.n, listed.size());
        for (size_t k = 0; k < listed.size(); ++k) {
            md.lam.push_back(all.lam[listed[k]]);
            md.vec.col(k) = all.vec.col(listed[k]);
        }
        std::vector<double> ff;
        std::vector<Shares> sh;
        for (int j = 0; j < md.size(); ++j) {
            ff.push_back(forward_fraction(s, md.vec.col(j)));
            if (shares) sh.push_back(energy_shares(s, md.vec.col(j), speed));
        }
        c.modes[i] = md;
        c.fwd_frac[i] = ff;
        c.shares[i] = sh;
    });
    return c;
}

std::vector<std::pair<int, int>> assignment(const Eigen::MatrixXd& dist) {
    const int nr = int(dist.rows()), nc = int(dist.cols());
    if (nr == 0 || nc == 0) return {};
    const bool tr = nr > nc;  // the algorithm needs rows <= columns
    const int n = tr ? nc : nr, m = tr ? nr : nc;
    auto a = [&](int i, int j) { return tr ? dist(j, i) : dist(i, j); };
    const double inf = std::numeric_limits<double>::infinity();
    std::vector<double> u(n + 1, 0.0), v(m + 1, 0.0), minv(m + 1);
    std::vector<int> p(m + 1, 0), way(m + 1, 0);
    std::vector<char> used(m + 1);
    for (int i = 1; i <= n; ++i) {  // shortest augmenting paths with potentials
        p[0] = i;
        int j0 = 0;
        std::fill(minv.begin(), minv.end(), inf);
        std::fill(used.begin(), used.end(), 0);
        do {
            used[j0] = 1;
            const int i0 = p[j0];
            int j1 = 0;
            double delta = inf;
            for (int j = 1; j <= m; ++j) {
                if (used[j]) continue;
                const double cur = a(i0 - 1, j - 1) - u[i0] - v[j];
                if (cur < minv[j]) {
                    minv[j] = cur;
                    way[j] = j0;
                }
                if (minv[j] < delta) {
                    delta = minv[j];
                    j1 = j;
                }
            }
            for (int j = 0; j <= m; ++j) {
                if (used[j]) {
                    u[p[j]] += delta;
                    v[j] -= delta;
                } else {
                    minv[j] -= delta;
                }
            }
            j0 = j1;
        } while (p[j0] != 0);
        do {
            const int j1 = way[j0];
            p[j0] = p[j1];
            j0 = j1;
        } while (j0 != 0);
    }
    std::vector<std::pair<int, int>> out;
    for (int j = 1; j <= m; ++j)
        if (p[j] != 0) out.emplace_back(tr ? j - 1 : p[j] - 1, tr ? p[j] - 1 : j - 1);
    std::sort(out.begin(), out.end());
    return out;
}

// modes of two speeds joined by the assignment that maximizes the sum of the MAC values, without the pairs below
// min_mac
static std::vector<std::pair<int, int>> join(const ModeSet& p, const ModeSet& q, double min_mac) {
    std::vector<std::pair<int, int>> out;
    if (p.size() == 0 || q.size() == 0) return out;
    Eigen::MatrixXd S(p.size(), q.size());
    for (int a = 0; a < p.size(); ++a)
        for (int b = 0; b < q.size(); ++b) S(a, b) = mac(p.vec.col(a), q.vec.col(b));
    for (const auto& ab : assignment(-S))
        if (S(ab.first, ab.second) >= min_mac) out.push_back(ab);
    return out;
}

std::vector<std::vector<std::pair<int, int>>> branches(const Campbell& c, double min_mac) {
    std::vector<std::vector<std::pair<int, int>>> br;
    if (c.modes.empty()) return br;
    std::map<int, int> open;  // mode index at the previous speed -> branch
    for (int j = 0; j < c.modes[0].size(); ++j) {
        br.push_back({{0, j}});
        open[j] = j;
    }
    for (size_t i = 1; i < c.modes.size(); ++i) {
        const ModeSet& prev = c.modes[i - 1];
        const ModeSet& cur = c.modes[i];
        std::map<int, int> next;
        for (const auto& ab : join(prev, cur, min_mac)) {  // no pairs if one of them has no modes
            const auto it = open.find(ab.first);
            if (it != open.end()) {
                br[it->second].emplace_back(int(i), ab.second);
                next[ab.second] = it->second;
            }
        }
        for (int b = 0; b < cur.size(); ++b)
            if (!next.count(b)) {
                br.push_back({{int(i), b}});
                next[b] = int(br.size()) - 1;
            }
        open = next;
    }
    return br;
}

// Brent's method for a root, in the form of the routine brentq of SciPy (Zeros/brentq.c)
bool brent_root(const std::function<double(double)>& f, double xa, double xb, double xtol, double& root, int maxit) {
    const double rtol = 4.0 * std::numeric_limits<double>::epsilon();
    double xpre = xa, xcur = xb, xblk = 0.0, fblk = 0.0, spre = 0.0, scur = 0.0;
    double fpre = f(xpre), fcur = f(xcur);
    if (fpre == 0.0) {
        root = xpre;
        return true;
    }
    if (fcur == 0.0) {
        root = xcur;
        return true;
    }
    if (std::signbit(fpre) == std::signbit(fcur)) return false;
    for (int i = 0; i < maxit; ++i) {
        if (fpre != 0.0 && fcur != 0.0 && std::signbit(fpre) != std::signbit(fcur)) {
            xblk = xpre;
            fblk = fpre;
            spre = scur = xcur - xpre;
        }
        if (std::fabs(fblk) < std::fabs(fcur)) {
            xpre = xcur;
            xcur = xblk;
            xblk = xpre;
            fpre = fcur;
            fcur = fblk;
            fblk = fpre;
        }
        const double delta = (xtol + rtol * std::fabs(xcur)) / 2.0, sbis = (xblk - xcur) / 2.0;
        if (fcur == 0.0 || std::fabs(sbis) < delta) {
            root = xcur;
            return true;
        }
        if (std::fabs(spre) > delta && std::fabs(fcur) < std::fabs(fpre)) {
            double stry;
            if (xpre == xblk) {  // secant step
                stry = -fcur * (xcur - xpre) / (fcur - fpre);
            } else {  // inverse quadratic step
                const double dpre = (fpre - fcur) / (xpre - xcur), dblk = (fblk - fcur) / (xblk - xcur);
                stry = -fcur * (fblk * dblk - fpre * dpre) / (dblk * dpre * (fblk - fpre));
            }
            if (2.0 * std::fabs(stry) < std::min(std::fabs(spre), 3.0 * std::fabs(sbis) - delta)) {
                spre = scur;
                scur = stry;
            } else {
                spre = sbis;
                scur = sbis;
            }
        } else {
            spre = sbis;
            scur = sbis;
        }
        xpre = xcur;
        fpre = fcur;
        if (std::fabs(scur) > delta)
            xcur += scur;
        else
            xcur += sbis > 0.0 ? delta : -delta;
        fcur = f(xcur);
    }
    root = xcur;
    return true;
}

// Brent's method for a minimum, in the form of SciPy's minimization of a scalar function on an interval (fminbound)
double brent_minimum(const std::function<double(double)>& func, double x1, double x2, double xatol, int maxfun) {
    const double sqrt_eps = std::sqrt(2.2e-16), golden_mean = 0.5 * (3.0 - std::sqrt(5.0));
    double a = x1, b = x2;
    double fulc = a + golden_mean * (b - a), nfc = fulc, xf = fulc;
    double rat = 0.0, e = 0.0, x = xf;
    double fx = func(x), ffulc = fx, fnfc = fx;
    int num = 1;
    double xm = 0.5 * (a + b), tol1 = sqrt_eps * std::fabs(xf) + xatol / 3.0, tol2 = 2.0 * tol1;
    auto sign1 = [](double v) { return v > 0.0 ? 1.0 : (v < 0.0 ? -1.0 : 1.0); };  // sign with sign(0) = 1
    while (std::fabs(xf - xm) > tol2 - 0.5 * (b - a)) {
        bool golden = true;
        if (std::fabs(e) > tol1) {  // parabolic fit
            golden = false;
            double r = (xf - nfc) * (fx - ffulc), q = (xf - fulc) * (fx - fnfc), p = (xf - fulc) * q - (xf - nfc) * r;
            q = 2.0 * (q - r);
            if (q > 0.0) p = -p;
            q = std::fabs(q);
            r = e;
            e = rat;
            if (std::fabs(p) < std::fabs(0.5 * q * r) && p > q * (a - xf) && p < q * (b - xf)) {
                rat = (p + 0.0) / q;
                x = xf + rat;
                if (x - a < tol2 || b - x < tol2) rat = tol1 * sign1(xm - xf);
            } else {
                golden = true;
            }
        }
        if (golden) {
            e = xf >= xm ? a - xf : b - xf;
            rat = golden_mean * e;
        }
        x = xf + sign1(rat) * std::max(std::fabs(rat), tol1);
        const double fu = func(x);
        ++num;
        if (fu <= fx) {
            if (x >= xf)
                a = xf;
            else
                b = xf;
            fulc = nfc;
            ffulc = fnfc;
            nfc = xf;
            fnfc = fx;
            xf = x;
            fx = fu;
        } else {
            if (x < xf)
                a = x;
            else
                b = x;
            if (fu <= fnfc || nfc == xf) {
                fulc = nfc;
                ffulc = fnfc;
                nfc = x;
                fnfc = fu;
            } else if (fu <= ffulc || fulc == xf || fulc == nfc) {
                fulc = x;
                ffulc = fu;
            }
        }
        xm = 0.5 * (a + b);
        tol1 = sqrt_eps * std::fabs(xf) + xatol / 3.0;
        tol2 = 2.0 * tol1;
        if (num >= maxfun) break;
    }
    return xf;
}

// speed at which a quantity of the modes changes its sign between two speeds of a Campbell diagram
struct Zero {
    double speed, fwd_frac;
    cplx lam;     // eigenvalue there
    bool rising;  // from negative to positive with increasing speed
};
// zeros along the branches of the quantity that values() gives for the modes of a set, in the order of the speeds.
// scale(r0, r1) is the change of the quantity between two speeds that does not come from the mode; share(v, r0, r1)
// gives the forward fraction to return for a mode of the interval, or a negative number for a mode to leave out
static std::vector<Zero> zeros(const System& s, const Campbell& c, const EigenOptions& opt, bool refine, double xtol,
                               const std::function<std::vector<double>(const ModeSet&)>& values,
                               const std::function<double(double, double)>& scale,
                               const std::function<double(const Eigen::VectorXcd&, double, double)>& share,
                               const Progress& progress, int threads) {
    using Pairs = std::vector<std::pair<int, int>>;
    // zeros of joined modes between the speeds r0 and r1, added to the list out
    std::function<void(double, const ModeSet&, double, const ModeSet&, const Pairs&, int, std::vector<Zero>&)>
        search = [&](double r0, const ModeSet& m0, double r1, const ModeSet& m1, const Pairs& joined, int depth,
                     std::vector<Zero>& out) {
            struct Hit {
                Zero x;
                Eigen::VectorXcd v;
            };
            if (r0 == r1) return;
            const std::vector<double> y0 = values(m0), y1 = values(m1);
            std::vector<Hit> hits;
            bool clear = true;
            for (const auto& ab : joined) {
                const double g0 = y0[ab.first], g1 = y1[ab.second];
                if (!((g0 > 0.0 && 0.0 >= g1) || (g0 < 0.0 && 0.0 <= g1))) continue;
                // The mode at the speed before the crossing gives the whirl direction. At standstill a mode has no
                // whirl direction: a planar mode has the forward fraction 0.5, and two modes with the same eigenvalue
                // are given as circular modes of both directions. An interval that starts at standstill therefore
                // takes the mode at its other end.
                const Eigen::VectorXcd v1 = m1.vec.col(ab.second);
                const Eigen::VectorXcd v0 = r0 == 0.0 ? v1 : Eigen::VectorXcd(m0.vec.col(ab.first));
                const double ff = share(v0, r0, r1);
                if (ff < 0.0) continue;
                Hit h;
                const double part = g0 / (g0 - g1);
                double rc = r0 + part * (r1 - r0);
                h.x.lam = m0.lam[ab.first] + part * (m1.lam[ab.second] - m0.lam[ab.first]);
                if (refine) {
                    // The refinement takes at each speed the mode that is most similar to the modes of both ends, each
                    // weighted with the distance from the other end, so that it starts and ends on the joined modes.
                    // Where two branches come near each other the choice can change over inside the interval, and the
                    // value then has a jump.
                    EigenOptions o = opt;
                    o.nmodes = m0.size() + 4;
                    std::vector<std::pair<double, double>> seen;
                    std::vector<Eigen::VectorXcd> shape;
                    std::vector<cplx> root_lam;
                    auto g = [&](double r) {
                        const ModeSet md = eig(s, r, o);
                        if (md.size() == 0) fail("crossings: no whirl eigenvalue at the speed " + std::to_string(r));
                        const double t = (r - r0) / (r1 - r0);
                        int best = 0;
                        double mbest = -1.0;
                        for (int q = 0; q < md.size(); ++q) {
                            const double mq = (1.0 - t) * mac(v0, md.vec.col(q)) + t * mac(v1, md.vec.col(q));
                            if (mq > mbest) {
                                mbest = mq;
                                best = q;
                            }
                        }
                        seen.emplace_back(r, values(md)[best]);
                        shape.push_back(md.vec.col(best));
                        root_lam.push_back(md.lam[best]);
                        return seen.back().second;
                    };
                    // the difference that remains at the root of a function without a jump: slope times tolerance
                    const double rest = 10.0 * xtol * (std::fabs(g0 - g1) + scale(r0, r1)) / std::fabs(r1 - r0);
                    double root = rc;
                    if (brent_root(g, r0, r1, xtol, root)) {
                        rc = root;
                        for (size_t q = 0; q < seen.size(); ++q)
                            if (seen[q].first == root) {
                                clear = clear && std::fabs(seen[q].second) <= rest;
                                h.v = shape[q];
                                h.x.lam = root_lam[q];
                            }
                        for (const Hit& p : hits)
                            if (p.v.size() > 0 && std::fabs(p.x.speed - rc) <= 10.0 * xtol && mac(p.v, h.v) > 0.9)
                                clear = false;
                    } else {
                        clear = false;
                    }
                }
                h.x.speed = rc;
                h.x.fwd_frac = ff;
                h.x.rising = (g1 > g0) == (r1 > r0);
                hits.push_back(h);
            }
            if (clear || depth == 0) {
                for (const Hit& h : hits) out.push_back(h.x);
                return;
            }
            // a jump, or one crossing for two pairs of modes: the interval is divided
            const double rm = 0.5 * (r0 + r1);
            EigenOptions o = opt;
            o.nmodes = std::max(m0.size(), m1.size()) + 4;
            const ModeSet mm = eig(s, rm, o);
            search(r0, m0, rm, mm, join(m0, mm, 0.0), depth - 1, out);
            search(rm, mm, r1, m1, join(mm, m1, 0.0), depth - 1, out);
        };
    // the pairs of each interval, in the order of the branches
    std::vector<Pairs> joined(c.speeds.empty() ? 0 : c.speeds.size() - 1);
    for (const auto& br : branches(c))
        for (size_t k = 0; k + 1 < br.size(); ++k) joined[br[k].first].emplace_back(br[k].second, br[k + 1].second);
    std::vector<std::vector<Zero>> found(joined.size());
    sweep(joined.size(), threads, progress, [&](int i) {
        search(c.speeds[i], c.modes[i], c.speeds[i + 1], c.modes[i + 1], joined[i], 12, found[i]);
    });
    std::vector<Zero> out;
    for (const std::vector<Zero>& f : found) out.insert(out.end(), f.begin(), f.end());
    std::stable_sort(out.begin(), out.end(), [](const Zero& a, const Zero& b) { return a.speed < b.speed; });
    return out;
}

std::vector<Crossing> fw_crossings(const System& s, const Campbell& c, const EigenOptions& opt, double order,
                                   bool refine, double min_fwd, double xtol, int body, const Progress& progress,
                                   int threads) {
    // frequency of the order line at a reference speed
    auto line = [&](double r) { return body < 0 ? order * r : order * std::fabs(s.spin(body, r)); };
    auto share = [&](const Eigen::VectorXcd& v, double r0, double r1) {
        double ff = forward_fraction(s, v);
        if (body >= 0) {  // the share of the whirl in the direction in which the body turns
            const double turn = s.spin(body, r0 == 0.0 ? r1 : r0);
            if (turn == 0.0) return -1.0;
            if (turn < 0.0) ff = 1.0 - ff;
        }
        return ff <= min_fwd ? -1.0 : ff;
    };
    auto distance = [&](const ModeSet& md) {
        std::vector<double> y;
        for (const cplx& lam : md.lam) y.push_back(lam.imag() - line(md.speed));
        return y;
    };
    std::vector<Crossing> out;
    for (const Zero& z : zeros(s, c, opt, refine, xtol, distance,
                               [&](double r0, double r1) { return std::fabs(line(r1) - line(r0)); }, share, progress,
                               threads)) {
        Crossing x;
        x.speed = z.speed;
        x.w = line(z.speed);
        x.fwd_frac = z.fwd_frac;
        x.order = order;
        out.push_back(x);
    }
    return out;
}

std::vector<double> growth_rates(const System& s, const ModeSet& md) {
    SpMat K, C;
    s.KC(md.speed, K, C);
    const SpMat D = s.damping(C, md.speed), Kt = K.transpose(), Dt = D.transpose();
    // twice the symmetric and the skew parts: that of a matrix without the part has only zeros
    const SpMat Ks = K + Kt, Ka = K - Kt, Ds = D + Dt, Da = D - Dt;
    std::vector<double> out;
    for (int j = 0; j < md.size(); ++j) {
        const Eigen::VectorXcd x = md.vec.col(j);
        auto form = [&](const SpMat& A) {  // x^H A x: real for a symmetric matrix, imaginary for a skew one
            cplx sum = 0.0;
            for (int q = 0; q < A.outerSize(); ++q)
                for (SpMat::InnerIterator it(A, q); it; ++it) sum += it.value() * (std::conj(x[it.row()]) * x[q]);
            return sum;
        };
        const double a = form(s.M).real();
        const cplx b(0.5 * form(Ds).real(), 0.5 * form(Da).imag()), k(0.5 * form(Ks).real(), 0.5 * form(Ka).imag());
        const cplx w = std::sqrt(b * b - 4.0 * a * k), l1 = (w - b) / (2.0 * a), l2 = (-w - b) / (2.0 * a);
        out.push_back(std::abs(l1 - md.lam[j]) <= std::abs(l2 - md.lam[j]) ? l1.real() : l2.real());
    }
    return out;
}

std::vector<StabilityLimit> stability_limits(const System& s, const Campbell& c, const EigenOptions& opt, bool refine,
                                             double xtol, int threads) {
    auto growth = [&](const ModeSet& md) {
        std::vector<double> y = growth_rates(s, md);
        for (int j = 0; j < md.size(); ++j) y[j] -= 1e-8 * std::abs(md.lam[j]);
        return y;
    };
    std::vector<StabilityLimit> out;
    if (c.modes.empty()) return out;
    const std::vector<std::vector<std::pair<int, int>>> joined = branches(c);
    std::map<int, std::vector<double>> rates;  // at the speeds at which a branch starts
    for (const auto& b : joined) {
        const int i = b[0].first, j = b[0].second;
        const ModeSet& md = c.modes[size_t(i)];
        if (!rates.count(i)) rates[i] = growth(md);
        if (!(rates[i][size_t(j)] > 0.0)) continue;
        StabilityLimit x;
        x.speed = c.speeds[size_t(i)];
        x.w = md.lam[size_t(j)].imag();
        x.fwd_frac = c.fwd_frac[size_t(i)][size_t(j)];
        x.change = i == 0 ? 0 : 2;
        out.push_back(x);
    }
    for (const Zero& z : zeros(s, c, opt, refine, xtol, growth, [](double, double) { return 0.0; },
                               [&](const Eigen::VectorXcd& v, double, double) { return forward_fraction(s, v); },
                               nullptr, threads)) {
        StabilityLimit x;
        x.speed = z.speed;
        x.w = z.lam.imag();
        x.fwd_frac = z.fwd_frac;
        x.change = z.rising ? 1 : -1;
        out.push_back(x);
    }
    if (out.empty()) return out;
    std::stable_sort(out.begin(), out.end(),
                     [](const StabilityLimit& a, const StabilityLimit& b) { return a.speed < b.speed; });
    double spin = 0.0;
    for (size_t b = 0; b < s.model.shafts.size() + s.model.points.size(); ++b)
        for (double r : c.speeds) spin = std::max(spin, std::fabs(s.spin(int(b), r)));
    for (StabilityLimit& x : out) {
        // the branch next to the limit: frequency and direction between its two speeds, and the change of the sign
        double nearest = std::numeric_limits<double>::infinity();
        for (const auto& b : joined)
            for (size_t q = 0; q < b.size(); ++q) {
                const auto& p0 = b[q > 0 ? q - 1 : 0];
                const auto& p1 = b[q];
                const double r0 = c.speeds[size_t(p0.first)], r1 = c.speeds[size_t(p1.first)];
                if (x.speed < r0 || x.speed > r1) continue;
                const ModeSet &m0 = c.modes[size_t(p0.first)], &m1 = c.modes[size_t(p1.first)];
                const double t = r1 > r0 ? (x.speed - r0) / (r1 - r0) : 0.0;
                const double w = (1.0 - t) * m0.lam[p0.second].imag() + t * m1.lam[p1.second].imag();
                const double ff = c.fwd_frac[size_t(p1.first)][size_t(p1.second)];
                const double rate = (x.change < 0 ? m0.lam[p0.second] : m1.lam[p1.second]).real();
                const double distance = std::fabs(w - x.w) / x.w + (std::fabs(ff - x.fwd_frac) > 0.5 ? 1.0 : 0.0) +
                                        (x.change != 0 && rate <= 0.0 ? 1.0 : 0.0);
                if (distance >= nearest) continue;
                nearest = distance;
                x.zeta = std::numeric_limits<double>::infinity();
                for (const auto& ij : b)
                    x.zeta = std::min(x.zeta, c.modes[size_t(ij.first)].zeta(ij.second));
            }
        x.weak = x.zeta > -1e-3 && x.w > spin;
    }
    return out;
}

// ------------------------------------------------------------------------------------------------- responses
std::vector<Output> default_outputs(const System& s) {
    std::vector<Output> out;
    for (size_t i = 0; i < s.model.links.size(); ++i) {
        Output o;
        o.label = "F:" + s.model.links[i].name;
        o.kind = Output::LINK_FORCE;
        o.index = int(i);
        out.push_back(o);
    }
    for (const Disk& d : s.model.disks) {
        if (!s.turns(s.body(d.at.body))) continue;
        Output o;
        o.label = "D:" + d.name;
        o.kind = Output::DISPLACEMENT;
        o.at = d.at;
        out.push_back(o);
    }
    for (size_t i = 0; i < s.model.sensors.size(); ++i) {
        Output o;
        o.label = "S:" + s.model.sensors[i].name;
        o.kind = Output::SENSOR;
        o.index = int(i);
        out.push_back(o);
    }
    return out;
}

void output_yz(const Response& r, const Output& o, int k, cplx& Y, cplx& Z) {
    const System& s = *r.sys;
    const double w = r.w[k];
    if (o.kind == Output::LINK_FORCE || o.kind == Output::LINK_MOMENT) {
        const int i = o.kind == Output::LINK_FORCE ? 0 : 2;
        const Link& l = s.model.links[o.index];
        const Eigen::VectorXcd q = r.Q.row(k).transpose();
        const Eigen::Vector4cd d = s.link_rel(l, q);
        Mat4 K4, C4;
        l.matrices(r.speed[k], K4, C4);
        const Eigen::Vector4cd fk = K4.cast<cplx>() * d, fc = C4.cast<cplx>() * d;
        Y = fk[i] + cplx(0.0, w) * fc[i];
        Z = fk[i + 1] + cplx(0.0, w) * fc[i + 1];
        return;
    }
    if (o.kind == Output::LINK_RELATIVE) {
        const Eigen::VectorXcd q = r.Q.row(k).transpose();
        const Eigen::Vector4cd d = s.link_rel(s.model.links[o.index], q);
        Y = d[0];
        Z = d[1];
        return;
    }
    if (o.kind != Output::DISPLACEMENT && o.kind != Output::SENSOR)
        fail("the output '" + o.label + "' is not available in a linear response");
    const Ref& at = o.kind == Output::SENSOR ? s.model.sensors[o.index].at : o.at;
    Y = r.Q(k, s.dof(at, 0));
    Z = r.Q(k, s.dof(at, 1));
    if (o.kind == Output::SENSOR) {
        const Sensor::Quantity q = s.model.sensors[o.index].quantity;
        if (q == Sensor::VELOCITY) {
            Y = cplx(-w * Y.imag(), w * Y.real());
            Z = cplx(-w * Z.imag(), w * Z.real());
        } else if (q == Sensor::ACCELERATION) {
            Y *= -(w * w);
            Z *= -(w * w);
        }
    }
}

double component_abs(cplx Y, cplx Z, Component c) {
    if (c == COMP_Y) return std::abs(Y);
    if (c == COMP_Z) return std::abs(Z);
    cplx f, b;
    orbit(Y, Z, f, b);
    if (c == COMP_FWD) return std::abs(f);
    if (c == COMP_BWD) return std::abs(b);
    if (c == COMP_MAJOR) return std::abs(f) + std::abs(b);
    return std::fabs(std::abs(f) - std::abs(b));
}

void unbalance_force(const System& s, double speed, const std::vector<int>& unbalances, Eigen::VectorXcd& f,
                     double& w) {
    if (unbalances.empty()) fail("unbalance response: no unbalance is given");
    std::vector<double> sgn(unbalances.size(), 1.0);
    w = 0.0;
    for (size_t k = 0; k < unbalances.size(); ++k) {
        const int b = s.body(s.model.unbalances[unbalances[k]].at.body);
        double wk = 0.0;
        if (s.turns(b)) excitation(s, b, speed, wk, sgn[k]);
        if (!s.turns(b) || (k > 0 && wk != w))
            fail("the unbalances of one case must be on turning bodies whose spin speeds have one common magnitude");
        w = wk;
    }
    f = Eigen::VectorXcd::Zero(s.n);
    for (size_t k = 0; k < unbalances.size(); ++k) {
        const Unbalance& u = s.model.unbalances[unbalances[k]];
        const cplx a = u.U * w * w * cplx(std::cos(u.phase), std::sin(u.phase));
        f[s.dof(u.at, 0)] += a;
        f[s.dof(u.at, 1)] += cplx(sgn[k] * a.imag(), -sgn[k] * a.real());  // -i sgn a
    }
}

void combine_components(const std::vector<std::pair<cplx, cplx>>& yz, double& largest, double& rms) {
    // |Y cos t + Z sin t|^2 = P + Q cos 2t + R sin 2t
    std::vector<double> P, Q, R;
    double sum = 0.0;
    for (const auto& c : yz) {
        const double ny = std::norm(c.first), nz = std::norm(c.second);
        sum += ny + nz;
        P.push_back(0.5 * (ny + nz));
        Q.push_back(0.5 * (ny - nz));
        R.push_back((c.first * std::conj(c.second)).real());
    }
    rms = std::sqrt(0.5 * sum);
    auto f = [&](double t) {
        const double c2 = std::cos(2.0 * t), s2 = std::sin(2.0 * t);
        double v = 0.0;
        for (size_t k = 0; k < P.size(); ++k) v += std::sqrt(std::max(P[k] + Q[k] * c2 + R[k] * s2, 0.0));
        return v;
    };
    // the largest of 360 directions over half a turn, refined between its two neighbors
    const int nt = 360;
    const double step = 0.5 * kTwoPi / nt;
    int best = 0;
    double fbest = -1.0;
    for (int i = 0; i < nt; ++i) {
        const double v = f(i * step);
        if (v > fbest) {
            fbest = v;
            best = i;
        }
    }
    const double t = brent_minimum([&](double x) { return -f(x); }, (best - 1) * step, (best + 1) * step, 1e-12);
    largest = std::max(fbest, f(t));
}

Response unbalance_response(const System& s, const std::vector<double>& speeds, const std::vector<int>& unbalances,
                            const Progress& progress, int threads) {
    Response r;
    r.sys = &s;
    r.speed = speeds;
    r.w.assign(speeds.size(), 0.0);
    r.Q = Eigen::MatrixXcd::Zero(speeds.size(), s.n);
    sweep(speeds.size(), threads, progress, [&](int k) {
        Eigen::VectorXcd f;
        unbalance_force(s, speeds[k], unbalances, f, r.w[k]);
        if (r.w[k] != 0.0) r.Q.row(k) = s.solve_harmonic(r.w[k], speeds[k], f).transpose();
    });
    return r;
}

Response frequency_response(const System& s, const std::vector<double>& w, const Ref& at, Direction dir,
                            double speed, const Progress& progress, int threads) {
    Eigen::VectorXcd f = Eigen::VectorXcd::Zero(s.n);
    const int iy = s.dof(at, 0), iz = s.dof(at, 1);
    if (dir == DIR_Y) f[iy] = 1.0;
    if (dir == DIR_Z) f[iz] = 1.0;
    if (dir == DIR_FWD) {
        f[iy] = 1.0;
        f[iz] = cplx(0.0, -1.0);
    }
    if (dir == DIR_BWD) {
        f[iy] = 1.0;
        f[iz] = cplx(0.0, 1.0);
    }
    if (dir == DIR_SLOPE_Y) f[s.dof(at, 2)] = 1.0;
    if (dir == DIR_SLOPE_Z) f[s.dof(at, 3)] = 1.0;
    Response r;
    r.sys = &s;
    r.w = w;
    r.speed.assign(w.size(), speed);
    r.Q.resize(w.size(), s.n);
    sweep(w.size(), threads, progress, [&](int k) { r.Q.row(k) = s.solve_harmonic(w[k], speed, f).transpose(); });
    return r;
}

// ------------------------------------------------------------------------------------------------- critical speeds
std::vector<int> find_peaks(const std::vector<double>& x, double prominence, std::vector<double>* heights) {
    std::vector<int> out;
    if (heights) heights->clear();
    const int n = int(x.size());
    if (n < 3) return out;
    double xmax = 0.0;
    for (double v : x) xmax = std::max(xmax, v);
    if (!(xmax > 0.0)) return out;
    const double pmin = prominence * xmax;
    std::vector<int> peaks;  // local maxima; the middle of a flat top
    for (int i = 1; i < n - 1; ++i) {
        if (!(x[i - 1] < x[i])) continue;
        int ahead = i + 1;
        while (ahead < n - 1 && x[ahead] == x[i]) ++ahead;
        if (x[ahead] < x[i]) {
            peaks.push_back((i + ahead - 1) / 2);
            i = ahead;
        }
    }
    for (int peak : peaks) {  // prominence: height above the higher of the two lowest points beside the peak
        double left_min = x[peak], right_min = x[peak];
        for (int i = peak; i >= 0 && x[i] <= x[peak]; --i) left_min = std::min(left_min, x[i]);
        for (int i = peak; i < n && x[i] <= x[peak]; ++i) right_min = std::min(right_min, x[i]);
        const double height = x[peak] - std::max(left_min, right_min);
        if (!(pmin <= height)) continue;
        out.push_back(peak);
        if (heights) heights->push_back(height);
    }
    return out;
}

double peak_height(const std::vector<double>& x, const std::vector<double>& y, int k) {
    if (k < 1 || k + 1 >= int(x.size()) || !(y[k] > 0.0)) return 1.0;
    // (y[k] / y)^2 = 1 + b (x - x[k]) + c (x - x[k])^2
    const auto v = [&](int i) { return y[i] > 0.0 ? y[k] / y[i] * (y[k] / y[i]) : 1e300; };
    const double h1 = x[k - 1] - x[k], h2 = x[k + 1] - x[k], d1 = (v(k - 1) - 1.0) / h1, d2 = (v(k + 1) - 1.0) / h2;
    const double c = (d2 - d1) / (h2 - h1), b = d1 - c * h1, least = c > 0.0 ? 1.0 - 0.25 * b * b / c : 1.0;
    return least > 0.0 ? 1.0 / std::sqrt(least) : std::numeric_limits<double>::infinity();
}

// Poles of a rational function that interpolates the columns of Q at the points t and fits the other columns: with the
// weights w of the support points, q(t) = sum(w_i q_i / (t - t_i)) / sum(w_i / (t - t_i)), whose poles are the zeros of
// the denominator (Nakatsukasa, Sete & Trefethen, SIAM J. Sci. Comput. 40 (2018) A1494). near: the point of interest,
// whose neighbors are the support points. value: q at a point.
struct Rational {
    std::vector<double> t;
    Eigen::MatrixXcd q;  // unknowns x support points
    Eigen::VectorXcd w;
    std::vector<cplx> poles;

    Rational(const std::vector<double>& points, const Eigen::MatrixXcd& Q, double near) {
        const int N = int(points.size()), m = N < 5 ? N - 1 : (N < 6 ? 3 : 4), n = int(Q.rows());
        std::vector<int> o(size_t(N), 0);
        for (int i = 0; i < N; ++i) o[size_t(i)] = i;
        std::sort(o.begin(), o.end(), [&](int a, int b) {
            return std::fabs(points[size_t(a)] - near) < std::fabs(points[size_t(b)] - near);
        });
        q.resize(n, m);
        for (int i = 0; i < m; ++i) {
            t.push_back(points[size_t(o[size_t(i)])]);
            q.col(i) = Q.col(o[size_t(i)]);
        }
        Eigen::MatrixXcd A((N - m) * n, m);
        for (int j = m; j < N; ++j)
            for (int i = 0; i < m; ++i)
                A.block((j - m) * n, i, n, 1) =
                    (Q.col(o[size_t(j)]) - q.col(i)) / (points[size_t(o[size_t(j)])] - t[size_t(i)]);
        Eigen::VectorXd size = A.colwise().norm().transpose();
        for (int i = 0; i < m; ++i) {
            if (!(size[i] > 0.0)) size[i] = 1.0;
            A.col(i) /= size[i];
        }
        const Eigen::MatrixXcd R =
            A.householderQr().matrixQR().topRows(std::min<int>(m, int(A.rows()))).triangularView<Eigen::Upper>();
        w = Eigen::JacobiSVD<Eigen::MatrixXcd>(R, Eigen::ComputeFullV).matrixV().col(m - 1);
        for (int i = 0; i < m; ++i) w[i] /= size[i];
        std::vector<cplx> c(size_t(m), 0.0);  // sum of w_i times the product of (t - t_j), j != i
        for (int i = 0; i < m; ++i) {
            std::vector<cplx> p = {w[i]};
            for (int j = 0; j < m; ++j)
                if (j != i) {
                    p.insert(p.begin(), 0.0);
                    for (size_t k = 0; k + 1 < p.size(); ++k) p[k] -= t[size_t(j)] * p[k + 1];
                }
            for (int k = 0; k < m; ++k) c[size_t(k)] += p[size_t(k)];
        }
        double big = 0.0;
        for (const cplx& v : c) big = std::max(big, std::abs(v));
        while (c.size() > 1 && std::abs(c.back()) <= 1e-13 * big) c.pop_back();
        const int d = int(c.size()) - 1;
        if (d < 1) return;
        Eigen::MatrixXcd companion = Eigen::MatrixXcd::Zero(d, d);
        for (int i = 0; i < d; ++i) {
            companion(i, d - 1) = -c[size_t(i)] / c.back();
            if (i > 0) companion(i, i - 1) = 1.0;
        }
        const Eigen::VectorXcd e = Eigen::ComplexEigenSolver<Eigen::MatrixXcd>(companion, false).eigenvalues();
        poles.assign(e.data(), e.data() + d);
    }
    Eigen::VectorXcd value(double at) const {
        Eigen::VectorXcd sum = Eigen::VectorXcd::Zero(q.rows());
        cplx down = 0.0;
        for (size_t i = 0; i < t.size(); ++i) {
            if (at == t[i]) return q.col(Eigen::Index(i));
            const cplx f = w[Eigen::Index(i)] / (at - t[i]);
            sum += f * q.col(Eigen::Index(i));
            down += f;
        }
        return sum / down;
    }
    // the part of the pole p in q at a point
    Eigen::VectorXcd part(cplx p, double at) const {
        Eigen::VectorXcd sum = Eigen::VectorXcd::Zero(q.rows());
        cplx slope = 0.0;
        for (size_t i = 0; i < t.size(); ++i) {
            const cplx f = w[Eigen::Index(i)] / (p - t[i]);
            sum += f * q.col(Eigen::Index(i));
            slope -= f / (p - t[i]);
        }
        return sum / (slope * (at - p));
    }
};

Response response_near(const std::function<Response(double)>& solve, double speed) {
    try {
        return solve(speed);
    } catch (const NoLimit&) {
        return solve(speed * (1.0 + 1e-10));
    }
}

std::vector<Resonance> narrow_resonances(const Response& r, const std::function<Response(double)>& solve, int threads) {
    const int n = int(r.speed.size()), N = std::min(6, n), dofs = int(r.Q.cols());
    std::vector<Resonance> out;
    if (n < 3) return out;
    // displacements and slopes relative to the largest value of each at the speeds of a fit
    const auto scaled = [&](const Eigen::MatrixXcd& Q) {
        double top[2] = {0.0, 0.0};
        for (int i = 0; i < dofs; ++i)
            top[i % NDOF >= 2] = std::max(top[i % NDOF >= 2], Q.row(i).cwiseAbs().maxCoeff());
        Eigen::MatrixXcd S = Q;
        for (int i = 0; i < dofs; ++i)
            if (top[i % NDOF >= 2] > 0.0) S.row(i) /= top[i % NDOF >= 2];
        return S;
    };
    const double undamped = 1e-7;  // the width of a pole, as a fraction of the interval, that is taken as zero
    // true if the pole adds more than 2 % to a displacement at the speed where it is largest, without damping close to
    // this speed
    const auto adds = [&](const Rational& f, cplx pole) {
        const double at = pole.real() + (std::fabs(pole.imag()) < undamped ? 10.0 * undamped : 0.0);
        const Eigen::VectorXcd q = f.value(at), part = f.part(pole, at);
        double top = 0.0;
        for (int i = 0; i < dofs; ++i)
            if (i % NDOF < 2) top = std::max(top, std::abs(q[i]));
        for (int i = 0; i < dofs; ++i)
            if (i % NDOF < 2 && std::abs(q[i]) > 1e-3 * top && std::abs(part[i]) > 0.02 * std::abs(q[i])) return true;
        return false;
    };
    std::vector<std::vector<Resonance>> found(size_t(n) - 1);
    sweep(found.size(), threads, nullptr, [&](int k) {
        const double left = r.speed[size_t(k)], step = r.speed[size_t(k) + 1] - left;
        if (!(step > 0.0)) return;
        const int first = std::min(std::max(k - (N - 2) / 2, 0), n - N);
        std::vector<double> t(size_t(N), 0.0);  // from 0 to 1 in the interval
        for (int i = 0; i < N; ++i) t[size_t(i)] = (r.speed[size_t(first + i)] - left) / step;
        const Eigen::MatrixXcd Q = r.Q.middleRows(first, N).transpose();
        if (!Q.allFinite() || Q.isZero(0.0)) return;
        const Rational all(t, scaled(Q), 0.5);
        for (const cplx& pole : all.poles) {
            const auto inside = [](cplx p, double by) {
                return p.real() > -by && p.real() < 1.0 + by && std::fabs(p.imag()) < 1.0;
            };
            if (!inside(pole, 0.05) || !adds(all, pole)) continue;
            // the solution at the pole takes the place of the farthest point until the pole stays
            std::vector<double> x = t;
            Eigen::MatrixXcd X = Q;
            cplx p = pole;
            for (int it = 0; it < 6 && inside(p, 0.5); ++it) {
                const double at = p.real();
                const Response one = response_near(solve, left + step * at);
                if (!one.Q.allFinite()) break;
                size_t to = 0;  // the point at this speed or the farthest one
                for (size_t i = 1; i < x.size(); ++i)
                    if (std::fabs(x[i] - at) > std::fabs(x[to] - at)) to = i;
                for (size_t i = 0; i < x.size(); ++i)
                    if (std::fabs(x[i] - at) < 1e-12) to = i;
                x[to] = at;
                X.col(Eigen::Index(to)) = one.Q.row(0).transpose();
                const Rational f(x, scaled(X), at);
                if (f.poles.empty()) break;
                cplx best = f.poles[0];
                for (const cplx& v : f.poles)
                    if (std::abs(v - p) < std::abs(best - p)) best = v;
                p = best;
                if (std::fabs(p.real() - at) < std::max(0.05 * std::fabs(p.imag()), undamped)) {
                    // without damping the response at the pole is far above that of the list
                    const bool high = std::fabs(p.imag()) >= undamped ||
                                      one.Q.cwiseAbs().maxCoeff() > 100.0 * Q.cwiseAbs().maxCoeff();
                    if (high && adds(f, p))
                        found[size_t(k)].push_back({left + step * p.real(), step * std::fabs(p.imag()), k, one});
                    break;
                }
            }
        }
    });
    for (const std::vector<Resonance>& f : found) out.insert(out.end(), f.begin(), f.end());
    std::sort(out.begin(), out.end(), [](const Resonance& a, const Resonance& b) { return a.speed < b.speed; });
    std::vector<Resonance> one;
    for (Resonance& q : out) {
        if (q.speed < r.speed.front() || q.speed > r.speed.back()) continue;
        if (!one.empty() &&
            q.speed - one.back().speed < std::max(0.5 * std::min(q.width, one.back().width), 1e-7 * q.speed))
            continue;
        q.k = std::min(int(std::upper_bound(r.speed.begin(), r.speed.end(), q.speed) - r.speed.begin()), n - 1) - 1;
        one.push_back(q);
    }
    return one;
}

std::vector<Top> curve_maxima(const std::vector<double>& x, const std::vector<double>& y, double prominence,
                              const std::vector<Resonance>& narrow, const std::function<double(double)>& value,
                              double xtol, bool all) {
    std::vector<Top> out;
    double top = 0.0;
    for (double v : y) top = std::max(top, v);
    const auto search = [&](double a, double b, int k, double least) {
        const double at = brent_minimum([&](double v) { return -value(v); }, a, b, xtol), h = value(at);
        if (!(h > least)) return;
        for (Top& o : out)
            if (std::fabs(o.speed - at) <= 0.01 * std::min(at - a, b - at) || std::fabs(o.speed - at) <= 8.0 * xtol) {
                if (h > o.value) o.speed = at, o.value = h;
                return;
            }
        out.push_back({at, h, k});
    };
    for (int k : find_peaks(y, prominence)) {
        const size_t i = size_t(k);
        const bool shown = peak_height(x, y, k) <= 1.0005 && std::min(y[i - 1], y[i + 1]) > 0.8 * y[i];
        if (!shown || all) search(x[i - 1], x[i + 1], k, 0.0);
    }
    for (size_t j = 0; j < narrow.size(); ++j) {
        const Resonance& r = narrow[j];
        if (!(value(r.speed) >= prominence * top)) continue;
        double d = 4.0 * std::max(r.width, 2.0 * xtol);  // not as far as the middle to the next resonance
        if (j > 0) d = std::min(d, 0.5 * (r.speed - narrow[j - 1].speed));
        if (j + 1 < narrow.size()) d = std::min(d, 0.5 * (narrow[j + 1].speed - r.speed));
        const double a = std::max(x.front(), r.speed - d), b = std::min(x.back(), r.speed + d);
        const size_t i = size_t(r.k);
        search(a, b, y[i] >= y[i + 1] ? r.k : r.k + 1, 1.0005 * std::max(value(a), value(b)));
    }
    std::sort(out.begin(), out.end(), [](const Top& a, const Top& b) { return a.speed < b.speed; });
    return out;
}

void without_undamped(std::vector<Top>& tops, const std::vector<Resonance>& narrow, double xtol,
                      std::vector<double>* undamped) {
    for (const Resonance& q : narrow) {
        if (!q.undamped()) continue;
        const double near = std::max(8.0 * xtol, 1e-6 * q.speed);
        tops.erase(std::remove_if(tops.begin(), tops.end(),
                                  [&](const Top& t) { return std::fabs(t.speed - q.speed) <= near; }), tops.end());
        if (undamped) undamped->push_back(q.speed);
    }
}

std::vector<double> peak_speeds(const System& s, const Response& r, const std::vector<int>& unbalances,
                                const std::vector<Output>& outputs, double prominence, double xtol, int threads,
                                std::vector<double>* undamped) {
    const auto value = [&](const Response& q, size_t io, int k) {
        cplx Y, Z;
        output_yz(q, outputs[io], k, Y, Z);
        return component_abs(Y, Z, COMP_MAJOR);
    };
    const auto solve = [&](double x) { return unbalance_response(s, {x}, unbalances); };
    const std::vector<Resonance> narrow = narrow_resonances(r, solve, threads);
    std::vector<std::vector<Top>> tops(outputs.size());
    sweep(outputs.size(), threads, nullptr, [&](int io) {
        std::vector<double> y(r.speed.size());
        for (size_t k = 0; k < y.size(); ++k) y[k] = value(r, size_t(io), int(k));
        tops[size_t(io)] = curve_maxima(r.speed, y, prominence, narrow,
                                        [&](double x) { return value(response_near(solve, x), size_t(io), 0); }, xtol);
    });
    for (size_t io = 0; io < tops.size(); ++io) without_undamped(tops[io], narrow, xtol, io > 0 ? nullptr : undamped);
    std::vector<double> at;
    std::vector<int> points;
    for (const std::vector<Top>& o : tops)
        for (const Top& t : o) {
            at.push_back(t.speed);
            points.push_back(t.k);
        }
    return speeds_beside(r.speed, at, points, xtol);
}

std::vector<double> speeds_beside(const std::vector<double>& speeds, std::vector<double> at, const std::vector<int>& k,
                                  double xtol) {
    std::vector<double> out;
    for (size_t i = 0; i < at.size(); ++i) {
        const double left = speeds[size_t(std::max(k[i] - 1, 0))],
                     right = speeds[std::min(size_t(k[i]) + 1, speeds.size() - 1)], step = 0.5 * (right - left);
        out.push_back(at[i]);
        for (double f : {0.5, 0.25, 0.125, 0.0625, 0.03125})
            for (double x : {at[i] - f * step, at[i] + f * step})
                if (x > left && x < right) out.push_back(x);
    }
    // outputs with their peaks at the same speed give each point once
    std::sort(out.begin(), out.end());
    std::sort(at.begin(), at.end());
    std::vector<double> few;
    const double near = (speeds.back() - speeds.front()) / double(speeds.size()) / 64.0;
    for (double x : out) {
        const bool top = std::binary_search(at.begin(), at.end(), x);
        const auto listed = std::lower_bound(speeds.begin(), speeds.end(), x);
        if (listed != speeds.end() && *listed == x) continue;
        const bool close = !few.empty() && x - few.back() < near;
        if (close && !top) continue;
        if (close && x - few.back() <= xtol) continue;
        few.push_back(x);
    }
    return few;
}

Response merged(const Response& a, const Response& b) {
    Response r;
    r.sys = a.sys;
    r.Q.resize(a.Q.rows() + b.Q.rows(), a.Q.cols());
    for (size_t i = 0, j = 0, k = 0; i < a.speed.size() || j < b.speed.size(); ++k) {
        const bool first = j >= b.speed.size() || (i < a.speed.size() && a.speed[i] <= b.speed[j]);
        const Response& q = first ? a : b;
        size_t& n = first ? i : j;
        r.speed.push_back(q.speed[n]);
        r.w.push_back(q.w[n]);
        r.Q.row(Eigen::Index(k)) = q.Q.row(Eigen::Index(n));
        ++n;
    }
    return r;
}

CriticalResult critical_speeds(const System& s, const std::vector<double>& speeds,
                               const std::vector<CriticalCase>& cases, const std::vector<Output>& outputs,
                               const CriticalOptions& opt, const Progress& progress, int threads) {
    CriticalResult res;
    if (speeds.size() < 2) fail("critical speeds: at least two speeds are required");
    res.grid_step = speeds[1] - speeds[0];
    for (size_t k = 1; k + 1 < speeds.size(); ++k) res.grid_step = std::min(res.grid_step, speeds[k + 1] - speeds[k]);
    std::set<double> rounded;
    for (size_t ic = 0; ic < cases.size(); ++ic) {
        Progress part;
        if (progress) part = [&](double f) { progress((ic + f) / cases.size()); };
        const Response r = unbalance_response(s, speeds, cases[ic].unbalances, part, threads);
        const auto one = [&](double x) {
            return response_near([&](double v) { return unbalance_response(s, {v}, cases[ic].unbalances); }, x);
        };
        const std::vector<Resonance> narrow = narrow_resonances(r, one, threads);
        for (const Resonance& q : narrow)
            if (q.undamped()) res.undamped.push_back(q.speed);
        const auto value = [&](const Response& q, size_t io, int k) {
            cplx Y, Z;
            output_yz(q, outputs[io], k, Y, Z);
            return component_abs(Y, Z, opt.comp);
        };
        const auto round = [&](double x) {
            if (!(opt.round_to > 0.0)) return x;
            // multiple of round_to; within 1e-9 of the middle between two multiples, the even one
            const double q = x / opt.round_to, fl = std::floor(q);
            const double m = std::fabs(q - fl - 0.5) < 1e-9 ? (std::fmod(fl, 2.0) == 0.0 ? fl : fl + 1.0)
                                                            : std::nearbyint(q);
            return m * opt.round_to;
        };
        res.maxima.emplace_back();
        std::vector<std::vector<double>> curves(outputs.size(), std::vector<double>(speeds.size()));
        for (size_t io = 0; io < outputs.size(); ++io)
            for (size_t k = 0; k < speeds.size(); ++k) curves[io][k] = value(r, io, int(k));
        std::vector<std::vector<Top>> tops(outputs.size());
        sweep(outputs.size(), threads, nullptr, [&](int io) {
            const std::vector<double>& y = curves[size_t(io)];
            if (opt.refine)
                tops[size_t(io)] = curve_maxima(speeds, y, opt.prominence, narrow,
                                                [&](double x) { return value(one(x), size_t(io), 0); }, opt.xtol, true);
            else
                for (const Resonance& q : narrow)
                    tops[size_t(io)].push_back({q.speed, value(q.at, size_t(io), 0),
                                                y[size_t(q.k)] >= y[size_t(q.k) + 1] ? q.k : q.k + 1});
        });
        for (size_t io = 0; io < outputs.size(); ++io) {
            const std::vector<double>& y = curves[io];
            res.maxima.back().push_back(*std::max_element(y.begin(), y.end()));
            std::vector<double> heights;
            const std::vector<int> all = find_peaks(y, 0.0, &heights);
            const double top = res.maxima.back().back();
            for (size_t j = 0; j < all.size(); ++j) {
                const double v = y[all[j]];
                if (heights[j] < opt.prominence * top && heights[j] >= 0.05 * v && v >= 0.05 * top) {
                    CriticalResult::Peak p;
                    p.icase = int(ic);
                    p.output = int(io);
                    p.speed = p.refined = speeds[all[j]];
                    p.amplitude = p.refined_amplitude = v;
                    res.small.push_back(p);
                }
            }
            std::vector<Top> more = tops[io];  // the maxima that are not the highest beside a peak of the list
            for (int k : find_peaks(y, opt.prominence)) {
                CriticalResult::Peak p;
                p.icase = int(ic);
                p.output = int(io);
                p.speed = speeds[k];
                p.amplitude = y[k];
                p.refined = p.speed;
                p.refined_amplitude = p.amplitude;
                size_t best = more.size();
                for (size_t j = 0; j < more.size(); ++j)
                    if (more[j].k == k && (best == more.size() || more[j].value > more[best].value)) best = j;
                if (best < more.size() && more[best].value > (1.0 - 1e-6) * p.amplitude) {
                    if (opt.refine) {
                        p.refined = more[best].speed;
                        p.refined_amplitude = std::max(p.amplitude, more[best].value);
                    }
                    more.erase(more.begin() + std::ptrdiff_t(best));
                }
                rounded.insert(round(p.refined));
                res.peaks.push_back(p);
            }
            for (const Top& t : more) {
                if (t.value < opt.prominence * top) continue;
                // between it and the next higher value on either side the curve goes down by the prominence
                const auto rises = [&](double way) {
                    double end = way < 0.0 ? speeds.front() : speeds.back(), low = t.value;
                    for (const Top& o : tops[io])
                        if (way * (o.speed - t.speed) > 0.0 && o.value > t.value && way * (end - o.speed) > 0.0)
                            end = o.speed;
                    for (size_t k = 0; k < speeds.size(); ++k)
                        if (y[k] > t.value && way * (speeds[k] - t.speed) > 0.0 && way * (end - speeds[k]) > 0.0)
                            end = speeds[k];
                    for (size_t k = 0; k < speeds.size(); ++k)
                        if (way * (speeds[k] - t.speed) > 0.0 && way * (end - speeds[k]) > 0.0)
                            low = std::min(low, y[k]);
                    for (int i = 1; i < 8; ++i)
                        low = std::min(low, value(one(t.speed + i / 8.0 * (end - t.speed)), io, 0));
                    return t.value - low;
                };
                if (std::min(rises(-1.0), rises(1.0)) < opt.prominence * top) continue;
                CriticalResult::Peak p;
                p.icase = int(ic);
                p.output = int(io);
                p.speed = p.refined = t.speed;
                p.amplitude = p.refined_amplitude = t.value;
                if (opt.refine) rounded.insert(round(p.speed));
                (opt.refine ? res.peaks : res.hidden).push_back(p);
            }
        }
    }
    for (double c : rounded) {
        if (!res.clusters.empty() && c - res.clusters.back().back() <= opt.cluster_gap * (1.0 + 1e-12))
            res.clusters.back().push_back(c);
        else
            res.clusters.push_back({c});
    }
    for (const std::vector<double>& cl : res.clusters) {
        const size_t m = cl.size();
        res.critical.push_back(m % 2 ? cl[m / 2] : 0.5 * (cl[m / 2 - 1] + cl[m / 2]));
    }
    return res;
}

// ------------------------------------------------------------------------------------------------- mode shapes
Eigen::VectorXcd normalized_shape(const Eigen::VectorXcd& v) {
    const int nn = int(v.size()) / NDOF;
    cplx best = 0.0;
    double abest = -1.0;
    for (int a = 0; a < 2; ++a)
        for (int nd = 0; nd < nn; ++nd)
            if (std::abs(v[NDOF * nd + a]) > abest) {
                abest = std::abs(v[NDOF * nd + a]);
                best = v[NDOF * nd + a];
            }
    return v / best;
}

int mode_near_order(const System& s, const ModeSet& m, int whirl_dir, double order) {
    int best = -1;
    const double w1 = order * m.speed;
    for (int j = 0; j < m.size(); ++j) {
        const int dir = forward_fraction(s, m.vec.col(j)) > 0.5 ? 1 : -1;
        if (dir == whirl_dir && (best < 0 || std::fabs(m.lam[j].imag() - w1) < std::fabs(m.lam[best].imag() - w1)))
            best = j;
    }
    return best;
}

}  // namespace lat
}  // namespace rd
