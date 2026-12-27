/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * analysis.hpp - linear analyses of a lateral model: whirl eigenvalues and Campbell diagram, whirl direction and
 * energy shares, crossings of the forward branches with an order line, unbalance response, frequency response,
 * critical speeds from response peaks, and mode shapes.
 *
 * Harmonic convention: q(t) = Re(Q exp(i w t)). For a lateral pair (Y, Z) the forward circular component is
 * (Y + i Z) / 2 and the backward one (Y - i Z) / 2; a forward circular orbit (y = cos, z = sin) has Z = -i Y.
 *
 * Eigenvalues. With z = [x; s x] the equation (s^2 M + s D + K) x = 0, D = C + Omega G, reads A z = s B z with
 * A = [0 I; -K -D] and B = [I 0; 0 M]. The eigenvalues are taken from the operator T = (A - sigma B)^-1 B, whose
 * eigenvalues are nu = 1 / (s - sigma):
 *   T [a; b] = [u; a + sigma u],  u = -P^-1 (M b + (D + sigma M) a),  P = sigma^2 M + sigma D + K.
 * The sparse solver computes the eigenvalues of T of largest magnitude, which are the eigenvalues s nearest to the
 * shift, by a Krylov-Schur iteration with one sparse factorization of P. It is the default: its time grows with the
 * number of unknowns, where that of the dense solver grows with its cube. The dense solver computes all eigenvalues
 * of T (real sigma) after balancing it. Both return the whirl eigenvalues of lowest frequency among those they
 * computed; a heavily damped mode far from the shift can therefore be absent from the sparse solution and present
 * in the dense one. Unknowns without mass give infinite eigenvalues (nu = 0), which are left out. A shift at an
 * eigenvalue makes P singular and is refused (zero for a model that no link holds to the ground).
 *
 * With isotropic links two modes can have the same eigenvalue (at standstill every mode has a partner in the other
 * plane). Any combination of their vectors is then an eigenvector, and a solver returns arbitrary ones. The vectors of
 * such a pair are therefore replaced by the circular ones that they contain, the backward mode first. With anisotropic
 * or cross-coupled links the orbits are elliptic; critical speeds are therefore taken from response peaks, and the
 * crossings of forward branches with an order line are given for comparison.
 *
 * Threads. The speeds or frequencies of an analysis are independent of each other and are computed on the given number
 * of threads; the results do not depend on it. The progress is reported by one thread at a time.
 */
#pragma once

#include <complex>
#include <functional>
#include <string>
#include <utility>
#include <vector>

#include "lat/system.hpp"

namespace rd {
namespace lat {

typedef std::complex<double> cplx;

// ------------------------------------------------------------------------------------------------- eigenvalues
struct EigenOptions {
    bool sparse = true;
    int nmodes = 20;        // whirl eigenvalues returned (at most)
    double wmin = 1.0;      // eigenvalues with an imaginary part above wmin are whirl eigenvalues
    cplx shift = 0.0;       // dense: real part only
    bool auto_shift = true; // a shift of zero that is an eigenvalue is replaced by a negative real one (false: refused)
    int nev = 0;            // sparse: eigenvalues computed (0: 2 nmodes + 8, doubled while fewer than nmodes
                            // whirl eigenvalues are among them; if all are needed, the dense solver is used)
    int ncv = 0;            // sparse: Krylov basis size (0: max(2 nev + 20, 40))
    double tol = 1e-12;     // sparse: convergence tolerance
    int maxit = 300;        // sparse: restarts
};

// whirl modes at one speed, sorted by the imaginary part of the eigenvalue
struct ModeSet {
    double speed = 0.0;
    std::vector<cplx> lam;
    Eigen::MatrixXcd vec;  // n x size(): displacement part of the eigenvectors
    int nev = 0, nconv = -1;  // sparse: eigenvalues asked for and converged
    cplx shift = 0.0;         // shift of the solution
    int size() const { return int(lam.size()); }
    double frequency(int j) const { return lam[j].imag() / 6.283185307179586476925; }  // cycles per unit time
    double zeta(int j) const { return -lam[j].real() / std::abs(lam[j]); }
};

ModeSet eig(const System& s, double speed, const EigenOptions& opt);

// share of the forward circular components in the orbits of all nodes: sum |f|^2 / sum (|f|^2 + |b|^2). 0.5 is a
// planar or mixed mode; above 0.5 forward, below backward.
double forward_fraction(const System& s, const Eigen::VectorXcd& v);

// kinetic-energy shares by body and by role, strain-energy shares by link (lateral and tilt parts) and of the shafts
struct Shares {
    std::vector<double> kin_body;                           // per body of the system
    std::vector<std::pair<std::string, double>> kin_role;   // in the order of first appearance
    std::vector<double> se, se_lat, se_tilt;                // per link of the model
    double se_beams = 0.0;
};
Shares energy_shares(const System& s, const Eigen::VectorXcd& v, double speed);

// modal assurance criterion of two complex vectors
double mac(const Eigen::VectorXcd& a, const Eigen::VectorXcd& b);

// called with the fraction of a calculation that is done
typedef std::function<void(double)> Progress;

// ------------------------------------------------------------------------------------------------- Campbell
struct Campbell {
    std::vector<double> speeds;
    std::vector<ModeSet> modes;                 // per speed, the modes up to wmax
    std::vector<std::vector<double>> fwd_frac;  // per speed and mode
    std::vector<std::vector<Shares>> shares;    // per speed and mode (empty without shares)
};
Campbell campbell(const System& s, const std::vector<double>& speeds, const EigenOptions& opt, double wmax,
                  bool shares, const Progress& progress = nullptr, int threads = 1);

// modes joined between successive speeds by the assignment that maximizes the sum of the MAC values. Each branch is a
// list of (speed index, mode index); a branch ends when its mode leaves the set or its MAC falls below min_mac.
std::vector<std::vector<std::pair<int, int>>> branches(const Campbell& c, double min_mac = 0.0);

// assignment of rows to columns (each used at most once) with the smallest sum of dist(i, j); min(rows, cols) pairs
std::vector<std::pair<int, int>> assignment(const Eigen::MatrixXd& dist);

struct Crossing {
    double speed = 0.0, w = 0.0, fwd_frac = 0.0, order = 1.0;
};
// crossings of the branches with the line w = order x speed, for modes with a forward fraction above min_fwd at the
// speed before the crossing (at the speed after it if the speed before is zero, where a mode has no whirl direction).
// With refine, the crossing speed is solved by Brent's method (tolerance xtol on the speed) on the mode of largest MAC
// with the modes of the two speeds; otherwise it is interpolated linearly between the two speeds. An interval in which
// the mode taken changes over to another branch, or in which two branches give one crossing, is divided, so that a
// coarse list of speeds gives each crossing once. With a body (index of the system),
// the line is w = order x |spin speed of that body at the reference speed|, and the fraction is that of the whirl in
// the direction in which the body turns (1 - forward fraction for a negative spin speed).
std::vector<Crossing> fw_crossings(const System& s, const Campbell& c, const EigenOptions& opt, double order,
                                   bool refine, double min_fwd, double xtol, int body = -1,
                                   const Progress& progress = nullptr, int threads = 1);

// Growth rates of the modes of a set: the real part of the root of x^H (lam^2 M + lam D + K) x = 0 next to the
// eigenvalue lam of each mode, with its shape x and the matrix D of the damping and gyroscopic terms. Inertia,
// gyroscopic terms and symmetric stiffnesses give no growth rate, up to roundoff. The real part of a computed
// eigenvalue is not used for this purpose: in a model with many elements it has errors of 1e-7 of the magnitude of the
// eigenvalue, of either sign.
std::vector<double> growth_rates(const System& s, const ModeSet& md);

// speed at which a mode becomes unstable or stable again: its growth rate changes its sign between two speeds of the
// list. A growth rate below 1e-8 of the magnitude of the eigenvalue counts as none, so a model without damping is not
// taken as unstable. The search is that of the crossings.
struct StabilityLimit {
    double speed = 0.0, w = 0.0, fwd_frac = 0.0;
    // 1: unstable above the speed, -1: stable above it, 0: unstable already at the first speed, 2: unstable at the
    // first speed at which the list has the mode, whose frequency is above the range of the list at lower speeds
    int change = 1;
    double zeta = 0.0;  // the lowest damping ratio of the branch of the mode at the speeds of the list
    // The instability is very weak: zeta is above -0.001 and w above the spin speeds of all bodies. The model leaves
    // out the damping of the shaft material, which can be of this size and stabilizes a whirl faster than the shaft.
    bool weak = false;
};
std::vector<StabilityLimit> stability_limits(const System& s, const Campbell& c, const EigenOptions& opt, bool refine,
                                             double xtol, int threads = 1);

// ------------------------------------------------------------------------------------------------- responses
enum Component { COMP_Y = 0, COMP_Z, COMP_FWD, COMP_BWD, COMP_MAJOR, COMP_MINOR };

// harmonic response Q.row(k) at the excitation frequency w[k] and the speed speed[k]
struct Response {
    const System* sys = nullptr;
    std::vector<double> speed, w;
    Eigen::MatrixXcd Q;  // points x n
};

// output of a response: lateral force of a link on its point b, moment of a link on its point b (the generalized
// forces on the slopes dv/dx and dw/dx), displacement of a point, a sensor, or the displacement of point a of a link
// relative to its point b (all at the point where the link acts). The nonlinear run-up has three more
// for a link with a nonlinear law: the force of the law on point a, the normal force of the contact and the
// eccentricity ratio (lat/nonlinear.hpp).
struct Output {
    enum Kind { LINK_FORCE = 0, DISPLACEMENT, SENSOR, LINK_RELATIVE, LAW_FORCE, CONTACT_FORCE, ECCENTRICITY,
                LINK_MOMENT };
    std::string label;  // F:<link>, D:<disk>, S:<sensor>, R:<link>, L:<link>, N:<link>, E:<link> or M:<link>
    Kind kind = LINK_FORCE;
    int index = -1;     // link or sensor of the model
    Ref at;             // DISPLACEMENT
};
// all link forces, the displacements of the disks on turning bodies, and the sensors
std::vector<Output> default_outputs(const System& s);
// complex Y and Z of an output at point k of the response
void output_yz(const Response& r, const Output& o, int k, cplx& Y, cplx& Z);
// |value| of a component (for COMP_MAJOR and COMP_MINOR the semi-axes of the orbit)
double component_abs(cplx Y, cplx Z, Component c);

// Force vector and excitation frequency of a set of unbalances at the reference speed. All must be on turning bodies
// whose spin speeds have one common magnitude at that speed, which is the frequency. Each force turns with its body,
// backward for a negative spin speed. For a body with the speed ratio r the frequency is |r| x speed.
void unbalance_force(const System& s, double speed, const std::vector<int>& unbalances, Eigen::VectorXcd& f,
                     double& w);
Response unbalance_response(const System& s, const std::vector<double>& speeds, const std::vector<int>& unbalances,
                            const Progress& progress = nullptr, int threads = 1);

// Sum of harmonic components of different frequencies, each given by its complex amplitudes (Y, Z).
// largest: the largest magnitude of the sum when the components line up, which is the largest value over the
// directions (c, s) of sum |Y c + Z s|; the sum reaches it when the frequencies have no common period.
// rms: root mean square of the magnitude over time, sqrt(sum (|Y|^2 + |Z|^2) / 2).
void combine_components(const std::vector<std::pair<cplx, cplx>>& yz, double& largest, double& rms);

enum Direction { DIR_Y = 0, DIR_Z, DIR_FWD, DIR_BWD, DIR_SLOPE_Y, DIR_SLOPE_Z };
// response to a unit harmonic force at a point (DIR_FWD, DIR_BWD: unit turning force; DIR_SLOPE_Y, DIR_SLOPE_Z: unit
// generalized force on tz or b) at the frequencies w, with the rotor at the reference speed
Response frequency_response(const System& s, const std::vector<double>& w, const Ref& at, Direction dir,
                            double speed, const Progress& progress = nullptr, int threads = 1);

// ------------------------------------------------------------------------------------------------- critical speeds
// local maxima of y (the middle of a flat top) with a prominence of at least prominence x max(y); heights: their
// prominences
std::vector<int> find_peaks(const std::vector<double>& y, double prominence, std::vector<double>* heights = nullptr);

// Height of the peak y[k] as a multiple of y[k], from the parabola through 1 / y^2 at the point and its two neighbors:
// near a resonance 1 / y^2 is a parabola. Infinite if the parabola reaches zero.
double peak_height(const std::vector<double>& x, const std::vector<double>& y, int k);

// A resonance between the points k and k + 1 of a list of speeds: the largest response is at speed, and at
// speed +- width it is 1 / sqrt(2) of it.
struct Resonance {
    double speed = 0.0, width = 0.0;
    int k = 0;
    Response at;  // the response there
    bool undamped() const { return width < 1e-6 * speed; }  // the response there has no limit
};
// solve(speed) for a search over the speeds: at the resonance of a mode without damping the response beside it
Response response_near(const std::function<Response(double)>& solve, double speed);
// The resonances whose width is below the step of the list. Near a resonance the response of all unknowns has a pole,
// so the values at neighboring speeds show it also where no output has a local maximum in the list, and two resonances
// between the same speeds are two poles. solve: the response at any speed, which confirms each one.
std::vector<Resonance> narrow_resonances(const Response& r, const std::function<Response(double)>& solve,
                                         int threads = 1);

// The maxima of a curve that its values y at the speeds x do not show well (all: also the others): beside each local
// maximum of the values with this prominence, and at the narrow resonances. value: the curve at any speed. k: the point
// of the list beside which the maximum lies.
struct Top {
    double speed = 0.0, value = 0.0;
    int k = 0;
};
std::vector<Top> curve_maxima(const std::vector<double>& x, const std::vector<double>& y, double prominence,
                              const std::vector<Resonance>& narrow, const std::function<double(double)>& value,
                              double xtol, bool all = false);

// Speeds that show the peaks of a response that are narrow for the steps of its list: the speed of the largest value of
// each output and, beside it, some points for the shape of the peak. Sorted, without the speeds of the list. Peaks
// whose height the list gives within 0.05 % are left out, and resonances without damping, whose speeds are added to
// undamped.
std::vector<double> peak_speeds(const System& s, const Response& r, const std::vector<int>& unbalances,
                                const std::vector<Output>& outputs, double prominence, double xtol, int threads = 1,
                                std::vector<double>* undamped = nullptr);
// takes the maxima at resonances without damping out and adds the speeds of these resonances to undamped
void without_undamped(std::vector<Top>& tops, const std::vector<Resonance>& narrow, double xtol,
                      std::vector<double>* undamped);
// the speeds at (one for each of the points k of the list) and some speeds beside them, without those of the list
std::vector<double> speeds_beside(const std::vector<double>& speeds, std::vector<double> at, const std::vector<int>& k,
                                  double xtol);
// one response from two of the same model, sorted by their speeds
Response merged(const Response& a, const Response& b);

struct CriticalOptions {
    Component comp = COMP_MAJOR;
    double prominence = 0.05;
    double cluster_gap = 0.0;  // peaks nearer than this belong to one critical speed
    double round_to = 0.0;     // peak speeds are rounded to multiples of this before clustering (0: not rounded)
    bool refine = false;
    double xtol = 0.0;         // tolerance of the refined peak speeds
};
struct CriticalCase {
    std::string name;
    std::vector<int> unbalances;
};
struct CriticalResult {
    struct Peak {
        int icase = 0, output = 0;
        double speed = 0.0, amplitude = 0.0;
        double refined = 0.0, refined_amplitude = 0.0;  // speed and amplitude with CriticalOptions::refine
    };
    std::vector<Peak> peaks;   // of the list and, with CriticalOptions::refine, those that lie between its speeds
    std::vector<Peak> hidden;  // without it: peaks that lie between two speeds and are no local maximum of the list
    std::vector<Peak> small;  // peaks below the prominence of the options that are distinct at their own height: both
                              // their prominence, as a fraction of it, and it, as a fraction of the largest value, 0.05
    std::vector<std::vector<double>> maxima;    // per case and output
    std::vector<std::vector<double>> clusters;  // rounded peak speeds, with CriticalOptions::refine the refined ones
    std::vector<double> critical;               // median of each cluster
    std::vector<double> undamped;               // resonances without damping: the amplitudes there have no limit
    double grid_step = 0.0;
};
CriticalResult critical_speeds(const System& s, const std::vector<double>& speeds,
                               const std::vector<CriticalCase>& cases, const std::vector<Output>& outputs,
                               const CriticalOptions& opt, const Progress& progress = nullptr, int threads = 1);

// ------------------------------------------------------------------------------------------------- mode shapes
// v divided by its lateral component of largest magnitude (the y components are searched first, then the z)
Eigen::VectorXcd normalized_shape(const Eigen::VectorXcd& v);
// index of the mode of the whirl direction (+1 forward, -1 backward) whose frequency is nearest to order x speed;
// -1 if there is none
int mode_near_order(const System& s, const ModeSet& m, int whirl_dir, double order);

// Root of f in [a, b] by Brent's method, to the tolerance xtol on the position. Returns false, and leaves root
// unchanged, if f(a) and f(b) have the same sign.
bool brent_root(const std::function<double(double)>& f, double a, double b, double xtol, double& root,
                int maxit = 100);
// Minimum of f in [a, b] by Brent's method without derivatives (golden-section and parabolic steps), to the
// tolerance xtol on the position, with at most maxfun evaluations of f.
double brent_minimum(const std::function<double(double)>& f, double a, double b, double xtol, int maxfun = 500);

}  // namespace lat
}  // namespace rd
