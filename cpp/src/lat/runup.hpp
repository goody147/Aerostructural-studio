/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * runup.hpp - response of a lateral model in the time domain while the speed of the reference rotor varies along a
 * schedule (run-up, run-down, constant speed), and the curves of the records against speed.
 *
 * Equation in the fixed frame with the prescribed speed Omega(t) and angle phi(t) of the reference rotor:
 *   M q'' + (C(Omega) + Omega G) q' + K(Omega) q = f(t).
 * An unbalance U at the phase phi0 on a body with the speed ratio r gives, with w = r Omega, a = r Omega' and
 * p = r phi + phi0,
 *   f_y = U (w^2 cos p + a sin p),   f_z = U (w^2 sin p - a cos p).
 * A body with a spin table has the spin speed w of its table at Omega(t), a = w' and the angle p - phi0 that is the
 * integral of w from zero (BodyMotion).
 * runup() integrates the linear model with all its unknowns by Newmark's method with average acceleration (the
 * trapezoidal rule: stable for every time step, no numerical damping). The effective matrix depends on the speed and
 * is factorized at every step in which the speed has changed. The run starts at rest. Nonlinear laws of links are not
 * used here (lat/nonlinear.hpp).
 *
 * Records are complex, y + i z, one per output and sample. summarize() gives, per speed bin, the largest magnitude of
 * each record, the amplitude of its forward synchronous (1x) component and the magnitude of its slowly varying (0x)
 * part. The synchronous component turns with the angle of the reference rotor; the records can hold the angles of
 * other bodies, each of which gives one more synchronous curve.
 */
#pragma once

#include <functional>
#include <limits>
#include <string>
#include <vector>

#include "lat/analysis.hpp"

namespace rd {
namespace lat {

// speed of the reference rotor against time: straight lines between the points, constant after the last point
struct SpinProfile {
    std::vector<double> t, speed;  // at least two points with increasing times
    double phi0 = 0.0;             // angle at the first point
    // computes the accelerations and angles of the points; throws std::runtime_error for an invalid schedule
    void prepare();
    // speed, acceleration and angle at a time (prepare() must have been called)
    void at(double time, double& om, double& al, double& phi) const;
    double end() const { return t.back(); }
    double top_speed() const;

private:
    std::vector<double> acc_, phi_;
};

// Spin speed of a body with a spin table along a schedule of the reference speed: the table applied to the schedule.
// The points are those of the schedule and the times at which the reference speed passes a speed of the table, so the
// spin speed is linear in time between them. The angle starts at zero. Throws std::runtime_error as prepare() does.
SpinProfile body_profile(const SpinProfile& reference, const SpinTable& table);

// spin speed, acceleration and angle of the bodies of a system along a schedule of the reference speed
class BodyMotion {
public:
    BodyMotion(const System& s, const SpinProfile& p);
    // of a body at a time, from the speed om, acceleration al and angle phi of the reference rotor at that time: the
    // speed ratio times them, or the values of the profile of a body with a spin table
    void at(int body, double time, double om, double al, double phi, double& w, double& a, double& angle) const;
    // largest magnitude of the spin speed of a body up to the time T, top being that of the reference speed
    double top(int body, double T, double top_reference) const;

private:
    std::vector<double> ratio_;
    std::vector<int> index_;  // per body: its profile, or -1 for a body with a speed ratio
    std::vector<SpinProfile> profile_;
};

// time records of a run
struct Records {
    // VECTOR: y + i z of a force or a motion; ECCENTRICITY: eccentricity ratio of a law with a clearance (real);
    // CONTACT: normal force of the contact (real)
    enum Role { VECTOR = 0, ECCENTRICITY, CONTACT };
    std::vector<double> t, speed, angle;
    std::vector<std::string> body;                // bodies whose angles are recorded
    std::vector<std::vector<double>> body_angle;  // per body, the angle at each sample
    std::vector<std::string> label;
    std::vector<Role> role;
    Eigen::MatrixXcd x;  // samples x records
    int samples() const { return int(t.size()); }
    int find(const std::string& name) const;  // -1 if there is none
};

struct RunupOptions {
    double dt = 0.0;
    int every = 1;  // a sample every so many steps
    double T = std::numeric_limits<double>::quiet_NaN();  // end time; NaN: the last time of the schedule
    std::vector<int> angle_bodies;  // bodies of the system whose angles are recorded
};

// lateral y and z of an output from a state (q, q', q'') at the reference speed
void output_time(const System& s, const Output& o, const Eigen::VectorXd& q, const Eigen::VectorXd& v,
                 const Eigen::VectorXd& a, double speed, double& y, double& z);

// Linear run-up of the model with all its unknowns from rest. Throws std::runtime_error for an invalid time step and
// for a singular matrix.
Records runup(const System& s, const SpinProfile& p, const std::vector<int>& unbalances,
              const std::vector<Output>& outputs, const RunupOptions& o, const Progress& progress = nullptr);

// ------------------------------------------------------------------------------------------------- curves
struct CurveOptions {
    // DEMODULATION: the 0x part is the record after a low-pass filter; the 1x amplitude is the magnitude of the
    // rest times exp(-i phi) after the same filter. FIT: least squares of a0 + a1 exp(i phi) + a2 exp(-i phi) over
    // the samples of each bin (8 samples or more); the 1x amplitude is |a1| and there is no 0x curve.
    // With recorded bodies, DEMODULATION uses the angle of each body in place of phi, and FIT adds the two terms of
    // each body to the same least-squares problem (8 samples or more per bin, and 4 for each term beyond the third).
    enum Method { DEMODULATION = 0, FIT };
    Method method = DEMODULATION;
    double bin = 0.0;        // width of the speed bins
    double speed_max = std::numeric_limits<double>::quiet_NaN();  // NaN: the largest speed of the records
    double w_lowpass = 0.0;  // corner frequency of the low-pass filter [rad/s]
    double speed_1x_min = 0.0;  // below this speed the 1x and 0x curves are left out
    double edge_time = 0.0;  // DEMODULATION: the 1x and 0x curves leave out this time at both ends of the records
    double t_from = -std::numeric_limits<double>::infinity();  // samples before this time are not used
};

struct Curves {
    std::vector<double> edges;      // bins [edges[k], edges[k + 1])
    // <label>.max, <label>.1x, <label>.0x, <label>.min, <label>.contact and, per recorded body, <label>.1x.<body>
    std::vector<std::string> name;
    Eigen::MatrixXd y;              // bins x curves; NaN where a bin has no value
    int find(const std::string& curve) const;  // -1 if there is none
};

// VECTOR records: max, 1x and (DEMODULATION) 0x, then the 1x component with the angle of each recorded body;
// ECCENTRICITY: max and min; CONTACT: max, and contact = 1 in the bins in which the normal force exceeds 1, else 0
Curves summarize(const Records& r, const CurveOptions& o);

// Butterworth low-pass filter of order 4 with the corner frequency fc [cycles per unit time], applied forward and
// backward (zero phase) to samples at the interval dt. Both ends are extended by 15 samples mirrored about the end
// values, and the filter starts from its steady state for the first value. Throws std::runtime_error for a record of
// 15 samples or less and for a corner frequency at or above half the sampling rate.
Eigen::VectorXcd lowpass(const Eigen::VectorXcd& x, double dt, double fc);

}  // namespace lat
}  // namespace rd
