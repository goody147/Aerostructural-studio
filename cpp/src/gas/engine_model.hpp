/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * engine_model.hpp - gas-turbine engine described by its components with maps of the efficiency form, the engine file
 * of the gas-path library written from it, and steady states of an engine.
 *
 * Engine model. The components are listed in flow order: an inlet, ducts, compressors, a burner, turbines and one
 * convergent nozzle at the end. A compressor map holds, on lines of constant corrected speed N / sqrt(theta), the
 * corrected flow W sqrt(theta) / delta, the pressure ratio and the isentropic efficiency at the same number of points
 * on every line, ordered from the surge end to the choke end. A turbine map holds the corrected flow and the
 * isentropic efficiency at expansion ratios (inlet over exit total pressure) that are the same on every line.
 * theta = Tt / 288.15 K and delta = Pt / 101,325 Pa refer to the inlet of the component.
 *
 * Engine file. file_text() writes the description read by the gas-path library (gaspath/README.md). The line
 * parameter beta of a compressor map is k / (n - 1) at point k of n, and that of a turbine map is linear in the
 * expansion ratio from 0 at the lowest to 1 at the highest value. The library interpolates the tables linearly in the
 * corrected speed and in beta, so a compressor map is interpolated between speed lines at equal point number and a
 * turbine map at equal expansion ratio. Numbers are written with 17 significant digits: an engine read from the text
 * gives the same results as one read from the file.
 *
 * Steady states. SteadySolver finds, at a fuel flow and a flight condition, the speeds of the free spools from zero
 * net torque by Newton's method with the tangent of the gas-path library; the other spools turn at given speeds and
 * deliver their net torque. limited() finds the fuel flow at which the first of a set of limits is met.
 */
#pragma once

#include <functional>
#include <memory>
#include <string>
#include <vector>

#include "gaspath.h"

namespace rd {
namespace gas {

struct SpoolSpec {
    std::string name;
    double speed_ref = 0.0;       // reference speed [rad/s]
    double inertia = 0.0;         // polar moment of inertia [kg m^2]
    double offtake_torque = 0.0;  // constant torque taken off the spool [N m]
    double offtake_power = 0.0;   // power [W] of which offtake_torque is the torque at the reference speed. It is not
                                  // in the file: the caller of a steady state may take this power at the speed found
};

struct ComponentSpec {
    enum Type { INLET, DUCT, COMPRESSOR, BURNER, TURBINE, NOZZLE };
    std::string name;
    Type type = DUCT;
    int spool = -1;  // compressor, turbine: index of its spool
    // map of a compressor or turbine: corrected speeds [rad/s] of the lines and, for each line, the corrected flow
    // [kg/s], the isentropic efficiency and (compressor) the pressure ratio at its points; er: expansion ratios of
    // the points of a turbine map
    std::vector<double> speeds, er;
    std::vector<std::vector<double>> flow, pr, eta;
    double guess = 0.5, beta_min = -0.25, beta_max = 1.25;  // line parameter: first value and range of the iteration
    double ram_recovery = 1.0;                              // inlet: recovered part of the ram pressure rise
    double loss = 0.0;                                      // duct, burner: lost fraction of the total pressure
    // burner: efficiency, lower heating value [J/kg] and its reference temperature [K] (0: the heating value is
    // added to the enthalpies of the property functions as they are)
    double efficiency = 1.0, heating_value = 42.8e6, t_ref = 298.15;
    double area = 0.0, cd = 1.0, cv = 1.0;                  // nozzle: area [m^2], discharge and velocity coefficients
};

struct EngineModel {
    std::string name;
    std::vector<SpoolSpec> spools;
    std::vector<ComponentSpec> comps;
    // checks of the values; throws std::runtime_error
    void check() const;
    // text of the engine file of the gas-path library
    std::string file_text() const;
};

typedef std::shared_ptr<gp_engine> EnginePtr;
// engine of the gas-path library from a file or from the text of a file; throw std::runtime_error
EnginePtr load_engine_file(const std::string& path);
EnginePtr load_engine_text(const std::string& text, const std::string& label);

// flight condition: pressure altitude [m], Mach number, temperature offset from the standard day [K]
struct Flight {
    double alt = 0.0, mach = 0.0, dT = 0.0;
};

struct SteadyState {
    int status = 0;             // 0 found; 1 spool balance not converged; 2 no solution of the gas path
    int iterations = 0;         // Newton iterations on the spool speeds, with the one after the tolerance is met
    double fuel_flow = 0.0;     // [kg/s]
    std::vector<double> omega;  // spool speeds [rad/s]
    gp_result gas = gp_result();  // gas path at the state (net torque of each spool: gas.Qnet)
};

// upper limit of a quantity of a steady state
struct Limit {
    enum Kind { TEMPERATURE, PRESSURE, SPEED, CORRECTED_SPEED, POWER, TORQUE };
    Kind kind = TEMPERATURE;
    int index = 0;       // component (TEMPERATURE, PRESSURE: at its exit; CORRECTED_SPEED) or spool
    double value = 0.0;  // K, Pa, rad/s, W or N m
};

struct LimitedState {
    // 0 limit met; 1, 2 as SteadyState, at the lowest fuel flow or during the search; 3 a limit is exceeded at the
    // lowest fuel flow; 4 no limit is reached and no steady state exists above the returned fuel flow; 5 no limit is
    // reached at the highest fuel flow
    int status = 0;
    int active = -1;  // index of the limit that is met (status 0) or exceeded (status 3)
    SteadyState state;
};

class SteadySolver {
public:
    // omega: speed of each spool [rad/s]; free_spool: true for a spool whose speed is found from zero net torque (its
    // omega is then the first value of the iteration)
    SteadySolver(EnginePtr engine, std::vector<double> omega, std::vector<bool> free_spool);

    // steady state at the fuel flow wf [kg/s]. start (may be null): a steady state whose free-spool speeds and map
    // line parameters are the first values of the iteration
    SteadyState solve(const Flight& f, double wf, const SteadyState* start = nullptr) const;

    // steady state at the fuel flow wf, found from the state a at a lower fuel flow. The gas path is first solved at
    // the speeds of a and can have no solution there. The step is then halved, and the states between are the next
    // starts. a: on return the last state found below the result; if the result has a status other than 0, no state is
    // found above a. stop (may be empty): the first state between for which it is true is the result
    SteadyState from_below(const Flight& f, SteadyState& a, double wf,
                           const std::function<bool(const SteadyState&)>& stop = nullptr) const;

    // value of the limited quantity at a steady state
    double quantity(const Limit& l, const SteadyState& s) const;

    // fuel flow in [wf_lo, wf_hi] at which the largest ratio of a quantity to its limit is one. The range is scanned
    // upward in nscan equal steps from wf_lo, each steady state starting from the one before it (from_below), and the
    // crossing is then refined.
    LimitedState limited(const Flight& f, const std::vector<Limit>& limits, double wf_lo, double wf_hi,
                         int nscan = 16) const;

    // the first of the fuel flows wf_lo + j (wf_hi - wf_lo) / nscan, j = 0 .. nscan - 1, with a steady state; wf_lo if
    // none of them has one. state, if given, receives that steady state
    double first_state(const Flight& f, double wf_lo, double wf_hi, int nscan, SteadyState* state = nullptr) const;

    // fuel flow in [wf_lo, wf_hi] at which the net torque of a spool with a given speed is zero: the steady state
    // at this speed. The free spools are found at each fuel flow as in solve. The net torque must have different
    // signs at the two ends of the range, which is then divided in two until no fuel flow lies between its ends.
    // status: 0 found; 1, 2 as SteadyState, at an end of the range or during the search; 6 the net torque has one
    // sign at both ends (the state is that of the end with the smaller magnitude of the net torque)
    SteadyState balanced(const Flight& f, int spool, double wf_lo, double wf_hi) const;

    // tol: net torque of a free spool over half the sum of the magnitudes of its component torques. One further
    // iteration is made after it is met, so the balance of the returned state is at the roundoff level of the gas path
    double tol = 1e-9;
    int maxit = 60;  // iterations allowed until the tolerance is met
    std::vector<double> offtake;  // empty, or torques [N m] taken off the spools in addition to those of the engine

    const gp_engine* engine() const { return e_.get(); }

private:
    EnginePtr e_;
    std::vector<double> omega_;
    std::vector<bool> free_;
};

// isentropic efficiency of a compressor (type GP_COMPRESSOR) or turbine (GP_TURBINE) between the total temperatures
// tt_in and tt_out at the total pressure ratio pr = Pt_out / Pt_in and the fuel-air ratio fa
double isentropic_efficiency(int type, double tt_in, double tt_out, double pr, double fa);

}  // namespace gas
}  // namespace rd
