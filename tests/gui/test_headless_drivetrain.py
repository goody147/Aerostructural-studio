# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""Headless test (freecadcmd) of the drive-train options that the example documents do not use, against closed forms,
small models of a few coordinates and the lateral model.

    <FC>/bin/freecadcmd.exe test_headless_drivetrain.py    -> out/drivetrain/headless_drivetrain_report.json

(1) two gears on elastic bearings, external and internal pair: every mode at rest and at speed;
(2) mesh stiffness against the mesh angle (harmonics, contact ratio, table), transmission error, backlash and helix
    angle: the modes use the mean stiffness with the teeth in contact;
(3) torque against time as a table, and loads that grow with the speed;
(4) speed against time as a table, with a second shaft on a gear pair;
(5) fuel flow of an engine against time as a table and as an expression, also with the step of a run;
(6) a rotor of the lateral model with a gear pair, one of whose gears is a station of the rotor;
(7) supports with coefficients against the speed: modes, constant speed and run-up;
(8) governors: limits at the output and at the command, rate limit, derivative, anti-windup, initial output, reference
    against time, compared with an integration of their equations;
(9) flight condition from the equivalent airspeed, the true airspeed, the Mach number and given air data;
(10) propeller: pitch against time, thickness of the tables, factor on the stiffness, options of the inflow;
(11) engine: accessory torque, and the reaction of the engine on a casing;
(12) propeller with a free vortex wake: its options, thrust and torque, documents of an earlier version.
"""
import json
import math
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor

sys.dont_write_bytecode = True


def _rdstudio_root():
    f = globals().get("__file__") or next((a for a in sys.argv if a.lower().endswith(".py")), "")
    here = os.path.dirname(os.path.abspath(f)) if f else os.getcwd()
    env = os.environ.get("RDSTUDIO_ROOT")
    if env:
        return os.path.abspath(env), here
    d = here
    while not os.path.isfile(os.path.join(d, "RotorDyn", "rdgui", "locations.py")):
        if os.path.dirname(d) == d:
            raise RuntimeError("RotorDyn Studio root not found above %s: set RDSTUDIO_ROOT" % here)
        d = os.path.dirname(d)
    return d, here


ROOT, HERE = _rdstudio_root()
sys.path.insert(0, os.path.join(ROOT, "RotorDyn"))
OUT = os.path.join(os.environ.get("RD_TEST_OUT") or os.path.join(HERE, "out"), "drivetrain")
os.makedirs(OUT, exist_ok=True)

import FreeCAD as App  # noqa: E402
import Part  # noqa: E402
import numpy as np  # noqa: E402

from rdgui import dtmodel, example_drivetrain as ED, example_engines as EE, factory as F, jobs  # noqa: E402
from rdgui import mbjobs as M  # noqa: E402

RPM = math.pi / 30.0
DEG = math.pi / 180.0
REP = dict(ok=False, checks={}, seconds={})
T0 = time.time()


def check(name, ok, **extra):
    REP["checks"][name] = dict(ok=bool(ok), **extra)
    print("RDTEST %-88s %s %s" % (name, "OK" if ok else "FAIL", json.dumps(extra, default=str)[:300]))
    return ok


def item(doc, label):
    return doc.getObjectsByLabel(label)[0]


def start(pool, doc, folder, threads=2, **s):
    """Starts a job of the multibody panel for the present state of a document."""
    doc.recompute()
    b = dtmodel.build(doc)
    return pool.submit(M.multibody_job, b["model"], b["drive"], dict(history_points=10 ** 7, threads=threads, **s),
                       folder=os.path.join(OUT, "runs", folder), name=folder)


def run(doc, folder, **s):
    with ThreadPoolExecutor(1) as pool:
        return start(pool, doc, folder, 4, **s).result()


def modes(doc, folder, rpms, fmax, **s):
    """{speed: frequencies in Hz} of the modes and the result."""
    r = run(doc, folder, analysis="campbell", rpm0=rpms[0], rpm1=rpms[-1], step=max(rpms[-1] - rpms[0], 1.0),
            fmin_hz=1.0, fmax_hz=fmax, **s)
    return {v: np.array(sorted(q["hz"] for q in r["rows"] if q["rpm"] == v)) for v in r["rpm"]}, r


def difference(a, b):
    a, b = np.sort(np.asarray(a, float)), np.sort(np.asarray(b, float))
    return float(np.abs(a / b - 1.0).max()) if a.shape == b.shape else float("inf")


# ================================================================================================ small models
def mesh_modes(m1, J1, K1, m2, J2, K2, k, rb1, rb2, internal=False):
    """Frequencies [Hz] of two gears in the direction of the line of action: displacements and rotations of both, with
    the mesh deflection u1 - u2 + rb1 phi1 +- rb2 phi2."""
    g = np.array([1.0, rb1, -1.0, -rb2 if internal else rb2])
    A = np.diag([K1, 0.0, K2, 0.0]) + k * np.outer(g, g)
    s = 1.0 / np.sqrt(np.array([m1, J1, m2, J2]))
    w2 = np.linalg.eigvalsh(A * np.outer(s, s))
    return np.sqrt(w2[w2 > 1e-6 * w2[-1]]) / (2.0 * math.pi)


def tilt_modes(Kt, It, Ip, w):
    """Frequencies [Hz] of the tilt of a rotor with the polar inertia Ip at the speed w."""
    a = 0.5 * Ip * w / It
    b = math.sqrt(a * a + Kt / It)
    return np.array([b - abs(a), b + abs(a)]) / (2.0 * math.pi)


def torsion(k, rb1, rb2, J1, J2):
    return math.sqrt(k * (rb1 ** 2 / J1 + rb2 ** 2 / J2)) / (2.0 * math.pi)


# ================================================================================================ (1)
S1 = dict(Mass=4.0, Ip=0.010, It=0.006, K=5.0e7, KAxial=2.0e8, Kt=4.0e5)
S2 = dict(Mass=9.0, Ip=0.050, It=0.030, K=8.0e7, KAxial=3.0e8, Kt=9.0e5)


def two_gears(name, internal, rpm, support="elastic", s1=S1, s2=S2, **pair):
    doc = App.newDocument(name)
    F.container(doc)
    a = F.make_shaft(doc, 0.0, 0.0, 0.0, "S1", Support=support, InitialSpeed="value", InitialRpm=rpm, **s1)
    b = F.make_shaft(doc, 0.0, 0.0, 0.0, "S2", Support=support, **s2)
    F.make_gear_pair(doc, a, b, "MESH", **dict(dict(
        Internal=internal, RadiusInput="base radii", BaseRadius1=40.0, BaseRadius2=100.0 if internal else 80.0,
        Teeth1=24, Teeth2=60 if internal else 48, PressureAngle=20.0, MeshStiffness=3.0e8,
        CentreLineAngle=30.0), **pair))
    doc.recompute()
    return doc


def elastic():
    speeds = (0.0, 6000.0)
    for internal in (False, True):
        rb1, rb2 = 0.040, 0.100 if internal else 0.080
        doc = two_gears("internal" if internal else "external", internal, 3000.0)
        got, r = modes(doc, doc.Name, speeds, 6000.0)
        d = {}
        for rpm in speeds:
            w1 = rpm * RPM
            want = list(mesh_modes(S1["Mass"], S1["Ip"], S1["K"], S2["Mass"], S2["Ip"], S2["K"], 3.0e8, rb1, rb2,
                                   internal))
            for s, w in ((S1, w1), (S2, w1 * rb1 / rb2)):
                want += [math.sqrt(s["K"] / s["Mass"]) / (2.0 * math.pi)]                # across the line of action
                want += [math.sqrt(s["KAxial"] / s["Mass"]) / (2.0 * math.pi)]
                want += list(tilt_modes(s["Kt"], s["It"], s["Ip"], w))
            want = [f for f in want if f < 6000.0]
            d[rpm] = difference(got[rpm], want)
        g = item(doc, "MESH")
        y, z = (float(getattr(item(doc, "S2"), a)) for a in "YZ")
        wheel = (rb2 - rb1 if internal else rb1 + rb2) / math.cos(20.0 * DEG) * 1000.0
        check("two gears on elastic bearings, %s pair: all modes at two speeds" % doc.Name, max(d.values()) < 1e-8
              and abs(math.hypot(y, z) / wheel - 1.0) < 1e-12 and abs(math.atan2(z, y) / DEG - 30.0) < 1e-9
              and not any("mean mesh stiffness" in q for q in r["notes"]), modes=len(got[0.0]), info=g.Info[:60], **{
                  "difference_at_%g_rpm" % k: v for k, v in d.items()})
        w = M.input_deck(None, dtmodel.build(doc)["drive"], dict(M.default_settings(), analysis="time", t_final=0.01,
                                                                 step_mode="seconds", dt=1e-4))[0]
        sign = "" if internal else "-"
        check("%s pair: speed of the second gear at the start" % doc.Name, "@W_S2 {%sW_S1 * 0.04 / %g}" % (sign, rb2)
              in w, line=next((q.strip() for q in w.splitlines() if "@W_S2" in q), ""))
        App.closeDocument(doc.Name)


# ================================================================================================ (2)
def varying_mesh():
    J1, J2, rb1, rb2 = S1["Ip"], S2["Ip"], 0.040, 0.080
    table = [(0.0, 2.0e8), (1.5, 3.0e8), (4.0, 2.5e8)]
    a, k = [q for q, _ in table] + [2.0 * math.pi], [q for _, q in table] + [table[0][1]]
    mean = float(np.trapezoid(k, a) if hasattr(np, "trapezoid") else np.trapz(k, a)) / (2.0 * math.pi)
    cases = dict(
        constant=(3.0e8, dict()),
        harmonics=(3.0e8, dict(StiffnessHarmonics=["0.2 0.1", "0.05 -0.03"], MeshPhase=40.0)),
        contact_ratio=(1.6 * 2.0e8, dict(StiffnessModel="contact ratio", ContactRatio=1.6, ToothPairStiffness=2.0e8)),
        table=(mean, dict(StiffnessModel="table", StiffnessTable=["%r %r" % q for q in table])),
        transmission_error=(3.0e8, dict(TransmissionError=5.0, TEHarmonics=["3 1"])),
        backlash=(3.0e8, dict(Backlash=True, BacklashGap=60.0)),
        backlash_piecewise=(3.0e8, dict(Backlash=True, BacklashGap=60.0, BacklashModel="piecewise", Flank=-1)),
        helix=(3.0e8 * math.cos(15.0 * DEG) ** 2, dict(HelixAngle=15.0)))
    d, notes = {}, {}
    for name, (km, pair) in cases.items():
        doc = two_gears("mesh_" + name, False, 3000.0, support="hinge", **pair)
        got, r = modes(doc, doc.Name, (0.0, 3000.0), 6000.0)
        want = [torsion(km, rb1, rb2, J1, J2)]
        d[name] = max(difference(q, want) for q in got.values())
        notes[name] = sum("mean mesh stiffness" in q for q in r["notes"])
        App.closeDocument(doc.Name)
    check("modes with a mesh that varies with the angle: mean stiffness, teeth in contact", max(d.values()) < 1e-8, **d)
    check("a note names the mean stiffness where the mesh varies", all(
        n == (0 if q in ("constant", "helix") else 1) for q, n in notes.items()), **notes)


# ================================================================================================ (3)
def torques():
    doc = App.newDocument("torques")
    F.container(doc)
    rows = [(0.0, 0.0), (0.1, 0.0), (0.2, 50.0), (0.4, 50.0), (0.5, -20.0), (0.8, -20.0)]
    F.make_shaft(doc, 0.0, 0.0, 0.0, "TABLE", Mass=5.0, Ip=0.2, It=0.1, InitialSpeed="value", InitialRpm=1000.0,
                 TorqueDrive="; ".join("%g %g" % q for q in rows))
    F.make_shaft(doc, 0.0, 300.0, 0.0, "LOAD", Mass=5.0, Ip=0.02, It=0.01, InitialSpeed="value", InitialRpm=500.0,
                 Torque=30.0, DragLinear=0.05, DragQuadratic=2.0e-4)
    F.make_shaft(doc, 0.0, 600.0, 0.0, "TEXT", Mass=5.0, Ip=0.02, It=0.01, InitialSpeed="value", InitialRpm=0.0,
                 TorqueDrive="4 * sin(20 * t)")
    r = run(doc, "torques", analysis="time", profile="as modeled", t_final=0.8, step_mode="seconds", dt=2.0e-4,
            output_every=1, end_window=0.01)
    t = np.array(r["history"]["t"])
    x, y = (np.array(q) for q in zip(*rows))
    fine = np.unique(np.concatenate([t, x]))
    T = np.interp(fine, x, y)
    impulse = np.concatenate([[0.0], np.cumsum(0.5 * (T[1:] + T[:-1]) * np.diff(fine))])
    want = dict(TABLE=1000.0 + np.interp(t, fine, impulse) / 0.2 / RPM, TEXT=4.0 / 20.0 * (1.0 - np.cos(20.0 * t))
                / 0.02 / RPM)
    c1, c2, J = 0.05, 2.0e-4, 0.02                              # J w' = T - c1 w - c2 w^2: solution with a tanh
    s = math.sqrt(c1 * c1 + 4.0 * c2 * 30.0)
    a = math.atanh((2.0 * c2 * 500.0 * RPM + c1) / s)
    want["LOAD"] = (s * np.tanh(a + 0.5 * s * t / J) - c1) / (2.0 * c2) / RPM
    d = {k: float(np.abs(np.array(r["history"]["speed:" + k]) - v).max() / np.abs(v).max()) for k, v in want.items()}
    check("torque as a table, as an expression, and loads that grow with the speed: speeds over the time",
          len(t) == 4001 and max(d.values()) < 1e-5, end_rpm={k: float(v[-1]) for k, v in want.items()}, **d)
    App.closeDocument(doc.Name)


# ================================================================================================ (4)
def imposed():
    doc = two_gears("imposed", False, 0.0, support="hinge", MeshDamping=3.0e4)
    a, b = item(doc, "S1"), item(doc, "S2")
    a.Support, a.SpeedDrive = "imposed speed", "0 100; 0.05 100; 0.25 300; 0.4 300"
    b.InitialSpeed = "from gear kinematics"
    r = run(doc, "imposed", analysis="time", profile="as modeled", t_final=0.4, step_mode="seconds", dt=2.0e-5,
            output_every=1, end_window=0.02)
    h = {k: np.array(v) for k, v in r["history"].items()}
    t, w1 = h["t"], np.interp(h["t"], [0.0, 0.05, 0.25, 0.4], [100.0, 100.0, 300.0, 300.0]) / RPM
    ramp = (t > 0.15) & (t < 0.24)
    alpha2 = 200.0 / 0.2 * 0.5                                  # rad/s^2 of the second shaft
    force = S2["Ip"] * alpha2 / 0.080
    d = dict(speed_1=float(np.abs(h["speed:S1"] - w1).max() / w1.max()),
             speed_2=float(abs(h["speed:S2"][-1] / (-0.5 * w1[-1]) - 1.0)),
             force=float(abs(abs(h["gear:MESH:F"][ramp].mean()) / force - 1.0)),
             torque_2=float(abs(abs(h["gear:MESH:torque 2"][ramp].mean()) / (force * 0.080) - 1.0)))
    check("speed against time as a table: both shafts and the force of the gear pair", d["speed_1"] < 3e-5
          and d["speed_2"] < 1e-9 and d["force"] < 1e-9 and d["torque_2"] < 1e-9, force_n=force, **d)
    a.SpeedDrive = "0 100; 0.2 300; 0.1 200"
    try:
        dtmodel.build(doc)
        text = ""
    except ValueError as e:
        text = str(e)
    check("a table with times that do not increase is refused with the name of the property",
          "S1.SpeedDrive" in text and "increasing times" in text, message=text)
    App.closeDocument(doc.Name)


# ================================================================================================ (5)
def fuel():
    doc = EE.build_t700_drivetrain(name="fuel_table", fuel_mode="constant")
    e = item(doc, "ENG")
    f0 = float(e.Fuel)
    e.FuelMode = "drive"
    base = dict(analysis="time", t_final=0.4, step_mode="seconds", dt=1.0e-4, output_every=1, end_window=0.01)
    r = {}
    pool = ThreadPoolExecutor(6)
    for name, text, s in (
            ("table", "0 %r; 0.1 %r; 0.2 %r; 0.4 %r" % (f0, f0, 1.4 * f0, 1.4 * f0), dict()),
            ("expression", "%r * (1 + 0.4 * ramp(t, 0.1, 0.1))" % f0, dict()),
            ("table_step", "0 %r; 0.1 %r; 0.2 %r; 0.4 %r" % (f0, f0, 1.4 * f0, 1.4 * f0),
             dict(profile="fuel step", t_event=0.3, ramp=0.01, step_pct=-20.0)),
            ("expression_step", "%r * (1 + 0.4 * ramp(t, 0.1, 0.1))" % f0,
             dict(profile="fuel step", t_event=0.3, ramp=0.01, step_pct=-20.0)),
            ("table_cut", "0 %r; 0.1 %r; 0.2 %r; 0.4 %r" % (f0, f0, 1.4 * f0, 1.4 * f0),
             dict(profile="fuel cut", t_event=0.3, ramp=0.01)),
            ("expression_cut", "%r * (1 + 0.4 * ramp(t, 0.1, 0.1))" % f0,
             dict(profile="fuel cut", t_event=0.3, ramp=0.01))):
        e.FuelDrive = text
        r[name] = start(pool, doc, "fuel_" + name, **dict(base, **s))
    r = {k: f.result() for k, f in r.items()}
    d, ends = {}, {}
    for a, b in (("table", "expression"), ("table_step", "expression_step"), ("table_cut", "expression_cut")):
        p, q = r[a]["history"], r[b]["history"]
        keys = ["speed:DYNO", "engine:ENG:N", "engine:ENG:N1", "engine:ENG:Wf"]
        d[a] = max(float(np.abs(np.array(p[k]) - np.array(q[k])).max() / np.abs(q[k]).max()) for k in keys)
        ends[a] = p["engine:ENG:Wf"][-1] / f0
    check("fuel flow as a table and as an expression, with a step and a cut of the run: the same speeds and flows",
          max(d.values()) < 1e-8 and abs(ends["table"] - 1.4) < 1e-9 and abs(ends["table_step"] - 1.12) < 1e-9
          and abs(ends["table_cut"]) < 1e-12, end_over_start=ends, **d)
    App.closeDocument(doc.Name)


# ================================================================================================ (6), (7)
def shaft_sketch(doc, length=300.0, radius=20.0):
    s = doc.addObject("Sketcher::SketchObject", "Outline")
    p = [App.Vector(x, r, 0.0) for x, r in ((0.0, 0.0), (length, 0.0), (length, radius), (0.0, radius))]
    for a, b in zip(p, p[1:] + p[:1]):
        s.addGeometry(Part.LineSegment(a, b), False)
    doc.recompute()
    return s


def rotor_document(name, E, K=2.0e7, C=0.0, table=(), rho=7850.0):
    doc = App.newDocument(name)
    F.container(doc)
    r = F.make_rotor(doc, shaft_sketch(doc), "ROTOR")
    r.MaterialName, r.YoungsModulus, r.PoissonRatio, r.Density = "", E, 0.3, rho
    for k, x in enumerate((40.0, 260.0)):
        F.make_bearing_support(doc, r, x, "B%d" % (k + 1), HubMass=0.0, StiffnessSource="Direct", K=K, C=C,
                               UseCoefTable=bool(table), CoefTable=list(table))
    doc.recompute()
    return doc, r


def rotor_and_gears():
    """A nearly rigid rotor on two bearings: the pair at its middle couples translation and rotation only."""
    km, rb1, rb2 = 3.0e8, 0.040, 0.080
    m = 7850.0 * math.pi * 0.02 ** 2 * 0.3
    Ip, It = 0.5 * m * 0.02 ** 2, m * (0.25 * 0.02 ** 2 + 0.3 ** 2 / 12.0)
    want, d, n = {}, {}, {}
    for name, E in (("rigid", 2.0e14), ("steel", 2.0e11)):
        doc, r = rotor_document("rotor_" + name, E)
        wheel = F.make_shaft(doc, 0.0, 0.0, 0.0, "WHEEL", Support="elastic", **S2)
        F.make_gear_pair(doc, r, wheel, "MESH", X1=150.0, RadiusInput="base radii", BaseRadius1=40.0, BaseRadius2=80.0,
                         Teeth1=24, Teeth2=48, PressureAngle=20.0, MeshStiffness=km if E > 1e12 else 1.0)
        got, q = modes(doc, doc.Name, (0.0, 6000.0), 2500.0, compare_lateral=True, nmodes=20, nsub=2)
        n[name] = {k: len(v) for k, v in got.items()}
        if E > 1e12:
            for rpm in got:
                w = rpm * RPM
                want[rpm] = np.concatenate([
                    mesh_modes(m, Ip, 4.0e7, S2["Mass"], S2["Ip"], S2["K"], km, rb1, rb2),
                    [math.sqrt(4.0e7 / m) / (2.0 * math.pi), math.sqrt(S2["K"] / S2["Mass"]) / (2.0 * math.pi)],
                    tilt_modes(4.0e7 * 0.11 ** 2, It, Ip, w), tilt_modes(S2["Kt"], S2["It"], S2["Ip"], 0.5 * w)])
                want[rpm] = want[rpm][want[rpm] < 2500.0]
                d[rpm] = max(float(np.abs(got[rpm] / f - 1.0).min()) for f in want[rpm])
            check("rotor with a gear pair, nearly rigid: modes of the small model at two speeds",
                  max(d.values()) < 2e-3, small_model_hz=[round(float(f), 2) for f in want[0.0]], modes=n[name],
                  **{"difference_at_%g_rpm" % k: v for k, v in d.items()})
            t = run(doc, "rotor_time", analysis="time", profile="constant speed", rpm=3000.0, t_final=0.02,
                    step_mode="seconds", dt=5.0e-5, output_every=1, end_window=0.01)
            h = t["history"]
            check("rotor with a gear pair in a time run: the wheel turns at the speed of the ratio",
                  abs(h["speed:ROTOR"][-1] / 3000.0 - 1.0) < 1e-6 and abs(h["speed:WHEEL"][-1] / -1500.0 - 1.0) < 1e-6
                  and max(abs(f) for f in h["gear:MESH:F"]) < 1e-3, rotor=h["speed:ROTOR"][-1],
                  wheel=h["speed:WHEEL"][-1], force=max(abs(f) for f in h["gear:MESH:F"]))
        else:
            c = q["compare"]
            check("rotor with a gear pair of very small stiffness: every mode of the lateral model is there",
                  c["unpaired"] == 0 and c["paired"] >= 8 and c["max_rel_df"] < 2e-3, modes=n[name], **c)
        App.closeDocument(doc.Name)


def speed_tables():
    """Bearings with coefficients against the speed: 'rpm kyy kzz kyz kzy cyy czz cyz czy' per line."""
    rows = ["0 1e7 2e7 0 0 400 400 0 0", "5000 2e7 3e7 1e6 -1e6 600 700 0 0", "10000 4e7 5e7 3e6 -3e6 800 900 0 0"]
    doc, r = rotor_document("tables", 2.0e11, table=rows)
    F.make_unbalance(doc, r, 150.0, "U", U_gmm=50.0, Case="U")
    F.make_sensor(doc, r, 150.0, "PROX", Quantity="disp")
    doc.recompute()
    got, q = modes(doc, "tables", (0.0, 5000.0), 2500.0, compare_lateral=True, nmodes=20, nsub=2)
    c = q["compare"]
    z = max((abs(p["zeta"] - p["lateral_zeta"]) for p in q["pairs"] if p["hz"] is not None), default=1.0)
    check("supports with coefficients against the speed: modes at two speeds beside those of the lateral model",
          c["unpaired"] == 0 and c["paired"] >= 8 and c["max_rel_df"] < 2e-3 and z < 1e-3, damping_ratio=z, **c)
    b = dtmodel.build(doc)
    lat = jobs.unbalance_job(b["model"], 5000.0, 7500.0, 2500.0, b["rep"]["cases"])
    unit = {"m": 1.0e6, "um": 1.0}[lat["units"]["S:PROX"]]
    want = {rpm: unit * a for rpm, a in zip(lat["rpm"], lat["cases"]["U"]["S:PROX"]["amp"])}
    pool = ThreadPoolExecutor(2)
    r = {rpm: start(pool, doc, "tables_%g" % rpm, analysis="time", profile="constant speed", rpm=rpm, t_final=0.6,
                    step_mode="seconds", dt=5.0e-5, output_every=1, end_window=0.05, unbalance=["U"], nsub_time=2)
         for rpm in want}
    d = {rpm: float(np.array(f.result()["history"]["sensor:PROX:displacement"])[-1200:].max() / want[rpm] - 1.0)
         for rpm, f in r.items()}
    check("supports with coefficients against the speed: unbalance response at two constant speeds",
          max(abs(v) for v in d.values()) < 2e-3, largest_um=want, **{"difference_at_%g_rpm" % k: v
                                                                      for k, v in d.items()})
    b = dtmodel.build(doc)
    text, notes = M.input_deck(b["model"], b["drive"], dict(M.default_settings(), analysis="time", profile="run-up",
                                                            rpm_start=0.0, rpm_end=10000.0, T_sweep=1.0,
                                                            unbalance=["U"]), "tables")
    check("run-up with such supports: a note names the speed of the coefficients",
          "the coefficients of B1, B2 are those of 10000 rpm in the whole run" in notes, notes=notes)
    App.closeDocument(doc.Name)


# ================================================================================================ (8)
def governor_output(t_end, speed, sense, ref, kp, ki, lag, offset, kd=0.0, tau_d=0.01, limits=None, at="output",
                    rate=0.0, hold=False, start=None, n=8):
    """Output of a speed governor over its equations: classical Runge-Kutta method with n steps in each output step."""
    lo, hi = limits or (-math.inf, math.inf)
    steps, h = int(round(t_end / DT)), DT / n
    t = np.linspace(0.0, t_end, 2 * n * steps + 1)
    error = (sense * (speed(t) - ref(t))).tolist()              # at the ends and in the middle of the small steps
    y = offset if start is None else start
    i, d = (y - offset) / ki if start is not None else 0.0, 0.0

    def f(e, i, d, y):
        u = offset + kp * e + ki * i + (kd * (e - d) / tau_d if kd else 0.0)
        v = y if at == "output" else u
        held = hold and (v >= hi and ki * e > 0.0 or v <= lo and ki * e < 0.0)
        r = ((min(max(u, lo), hi) if at == "command" else u) - y) / lag
        return 0.0 if held else e, (e - d) / tau_d, min(max(r, -rate), rate) if rate else r
    out = [y]
    for k in range(n * steps):
        e0, e1, e2 = error[2 * k:2 * k + 3]
        a = f(e0, i, d, y)
        b = f(e1, i + 0.5 * h * a[0], d + 0.5 * h * a[1], y + 0.5 * h * a[2])
        c = f(e1, i + 0.5 * h * b[0], d + 0.5 * h * b[1], y + 0.5 * h * b[2])
        g = f(e2, i + h * c[0], d + h * c[1], y + h * c[2])
        i, d, y = (x + h / 6.0 * (p + 2.0 * q + 2.0 * r + s) for x, p, q, r, s in zip((i, d, y), a, b, c, g))
        if k % n == n - 1:
            out.append(y)
    return np.clip(out, lo, hi) if at == "output" else np.array(out)


DT = 5.0e-4


def governors():
    doc = App.newDocument("governors")
    F.container(doc)
    rows = [(0.0, 100.0), (0.2, 100.0), (0.4, 104.0), (1.2, 104.0), (1.5, 97.0), (2.5, 97.0)]          # rad/s
    F.make_shaft(doc, 0.0, 0.0, 0.0, "HUB", Mass=5.0, Ip=0.2, It=0.1, Support="imposed speed",
                 SpeedDrive="; ".join("%g %g" % q for q in rows))
    hub, t_end = item(doc, "HUB"), 2.5

    def speed(t):
        return np.interp(t, *zip(*rows))
    rpm = 100.0 / RPM
    plain = dict(LimitMode="absolute", InitialOutputMode="offset", Limits=False)
    cases = dict(
        LIMITS_OUTPUT=(dict(Output="pitch", Kp=0.03, Ki=0.15, Lag=0.05, Offset=38.0, LimitLow=-6.0, LimitHigh=9.0,
                            InitialOutputMode="value", InitialOutput=37.0),
                       dict(sense=1, kp=0.03, ki=0.15, lag=0.05, offset=38.0 * DEG, start=37.0 * DEG,
                            limits=(32.0 * DEG, 47.0 * DEG))),
        ANTI_WINDUP=(dict(Output="pitch", Kp=0.03, Ki=0.15, Lag=0.05, Offset=38.0, LimitLow=-6.0, LimitHigh=9.0,
                          AntiWindup=True, InitialOutputMode="offset"),
                     dict(sense=1, kp=0.03, ki=0.15, lag=0.05, offset=38.0 * DEG, hold=True,
                          limits=(32.0 * DEG, 47.0 * DEG))),
        FUEL=(dict(Output="fuel", Kp=6.0e-3, Ki=3.0e-3, Lag=0.1, Offset=0.05, LimitMode="absolute", LimitLow=0.03,
                   LimitHigh=0.062, LimitAt="command", AntiWindup=True, InitialOutputMode="value", InitialOutput=0.045),
              dict(sense=-1, kp=6.0e-3, ki=3.0e-3, lag=0.1, offset=0.05, start=0.045, limits=(0.03, 0.062),
                   at="command", hold=True)),
        RATE=(dict(plain, Output="pitch", Kp=0.03, Ki=0.08, Kd=1.5e-3, TauD=0.02, Lag=0.05, Offset=30.0,
                   RateLimit=12.0),
              dict(sense=1, kp=0.03, ki=0.08, kd=1.5e-3, tau_d=0.02, lag=0.05, offset=30.0 * DEG, rate=12.0 * DEG)),
        REFERENCE=(dict(plain, Output="pitch", Kp=0.03, Ki=0.15, Lag=0.08, Offset=20.0,
                        ReferenceDrive="0 100; 1 100; 2 98; 2.5 98"),
                   dict(sense=1, kp=0.03, ki=0.15, lag=0.08, offset=20.0 * DEG,
                        ref=lambda t: np.interp(t, (0.0, 1.0, 2.0, 2.5), (100.0, 100.0, 98.0, 98.0)))))
    for name, (p, _) in cases.items():
        g = F.make_governor(doc, hub, name, ReferenceRpm=rpm, OffsetFromTrim=False, **p)
        if p["Output"] == "pitch":
            F.make_propeller(doc, hub, "PROP_" + name, ModelFile=ED.PROP_FILE, PitchMode="governor", Governor=g,
                             Inflow="no", Elements=1, Stations=2)
        else:
            F.make_engine(doc, hub, "ENG", EngineFile=ED.ENGINE_FILE, SpoolMode="geared", Ratio=41730.0 / rpm,
                          FuelMode="governor", Governor=g)
    r = run(doc, "governors", analysis="time", profile="as modeled", t_final=t_end, step_mode="seconds", dt=DT,
            output_every=1, end_window=0.1)
    d, reached = {}, {}
    for name, (p, q) in cases.items():
        want = governor_output(t_end, speed, **dict(dict(ref=lambda t: 100.0), **q))
        got = np.array(r["history"]["governor:%s:output" % name]) * (DEG if p["Output"] == "pitch" else 1.0)
        d[name] = float(np.abs(got - want).max() / (want.max() - want.min()))
        k = 1.0 if p["Output"] == "fuel" else 1.0 / DEG
        reached[name] = (float(want.min()) * k, float(want.max()) * k)
    check("governors: outputs against an integration of their equations", max(d.values()) < 2e-3, ranges=reached, **d)
    App.closeDocument(doc.Name)


# ================================================================================================ (9), (10)
def propeller_document(name, pitch=38.0, **p):
    doc = App.newDocument(name)
    F.container(doc)
    f = F.make_flight(doc, "FLIGHT", Altitude=7620.0, SpeedInput="KEAS", KEAS=160.0)
    hub = F.make_shaft(doc, 0.0, 0.0, 0.0, "HUB", Mass=25.0, Ip=57.0, It=30.0, Support="imposed speed", SpeedRpm=1591.0)
    F.make_propeller(doc, hub, "PROP", **dict(dict(ModelFile=ED.PROP_FILE, PitchMode="fixed", Pitch=pitch, Flight=f,
                                                   Inflow="uniform", Elements=2, Stations=4), **p))
    doc.recompute()
    return doc


def propeller_run(pool, doc, t_final):
    return start(pool, doc, doc.Name, analysis="time", profile="as modeled", t_final=t_final, step_mode="deg per step",
                 deg_per_step=2.0, output_every=1, end_window=0.0377, nsub_time=1)


def flights():
    R, g0, T0, p0, lapse = 287.05287, 9.80665, 288.15, 101325.0, 0.0065
    h = 7620.0
    T = T0 - lapse * h
    p = p0 * (T / T0) ** (g0 / (R * lapse))
    rho, a = p / (R * T), math.sqrt(1.4 * R * T)
    V = 160.0 * 1852.0 / 3600.0 / math.sqrt(rho / 1.225)
    warm = p / (R * (T + 20.0)), math.sqrt(1.4 * R * (T + 20.0))
    cases = dict(KEAS=dict(SpeedInput="KEAS", KEAS=160.0), TAS=dict(SpeedInput="true airspeed", TAS=V),
                 Mach=dict(SpeedInput="Mach", Mach=V / a),
                 given_air=dict(AirData="manual", Density=rho, SoundSpeed=a, SpeedInput="true airspeed", TAS=V),
                 warm=dict(DeltaISA=20.0, SpeedInput="true airspeed", TAS=V),
                 warm_given_air=dict(DeltaISA=20.0, AirData="manual", Density=warm[0], SoundSpeed=warm[1],
                                     SpeedInput="Mach", Mach=V / warm[1]))
    pool, r = ThreadPoolExecutor(6), {}
    for name, s in cases.items():
        doc = propeller_document("flight_" + name)
        f = item(doc, "FLIGHT")
        for k, v in s.items():
            setattr(f, k, v)
        r[name] = propeller_run(pool, doc, 0.02)
        App.closeDocument(doc.Name)
    got = {n: [np.array(f.result()["history"]["propeller:PROP:" + k]) for k in ("thrust", "torque")]
           for n, f in r.items()}
    d = {n: max(float(np.abs(x - y).max() / np.abs(y).max()) for x, y in zip(got[n], got[ref]))
         for n, ref in (("TAS", "KEAS"), ("Mach", "KEAS"), ("given_air", "KEAS"), ("warm_given_air", "warm"))}
    d["effect_of_20_K"] = float(got["warm"][0][-1] / got["KEAS"][0][-1] - 1.0)
    check("one flight condition given in four ways: the same thrust and torque of the propeller",
          max(d[k] for k in d if k != "effect_of_20_K") < 1e-6 and abs(d["effect_of_20_K"]) > 0.01, **d)


def propeller_options():
    pool, r = ThreadPoolExecutor(7), {}
    for name, pitch, s in (("fixed_38", 38.0, {}), ("fixed_40", 40.0, {}),
                           ("table", 38.0, dict(PitchMode="drive", PitchDrive="0 %r; 0.05 %r; 0.1 %r; 0.4 %r" % (
                               38.0 * DEG, 38.0 * DEG, 40.0 * DEG, 40.0 * DEG))),
                           ("smooth", 38.0, dict(TableMode="smooth")), ("bands_64", 38.0, dict(Bands=64)),
                           ("bands_2", 38.0, dict(Bands=2)), ("stiff", 38.0, dict(StiffnessFactor=100.0))):
        doc = propeller_document("propeller_" + name, pitch, **s)
        r[name] = propeller_run(pool, doc, 0.4)
        App.closeDocument(doc.Name)
    r = {k: f.result()["end_state"] for k, f in r.items()}
    T = {k: v["propeller:PROP:thrust"] for k, v in r.items()}
    check("propeller: pitch against time as a table ends at the thrust of its last pitch", T["fixed_40"] / T["fixed_38"]
          > 1.05 and abs(T["table"] / T["fixed_40"] - 1.0) < 1e-3, difference=T["table"] / T["fixed_40"] - 1.0, **T)
    check("propeller: tables at the thickness of each station against 64 bands", abs(T["smooth"] / T["bands_64"] - 1.0)
          < 2e-3 < abs(T["bands_2"] / T["bands_64"] - 1.0), bands_64=T["smooth"] / T["bands_64"] - 1.0,
          bands_2=T["bands_2"] / T["bands_64"] - 1.0, stiff=T["stiff"] / T["fixed_38"] - 1.0)
    e, area = r["stiff"], math.pi * 1.4 ** 2
    rho, V = 0.5489, 160.0 * 1852.0 / 3600.0 / math.sqrt(0.5489 / 1.225)
    v = e["propeller:PROP:inflow"]
    check("propeller: uniform inflow and thrust in the momentum balance of the disk", abs(
        2.0 * rho * area * v * (V + v) / e["propeller:PROP:thrust"] - 1.0) < 1e-2, inflow=v,
          ratio=2.0 * rho * area * v * (V + v) / e["propeller:PROP:thrust"])
    doc = propeller_document("options", Inflow="bem", BemTipLoss=False, BemHubLoss=True, BemSwirl=False, Damping=1e-4,
                             StiffnessFactor=10.0)
    text = {}
    for name, f in (("ten", 10.0), ("one", 1.0)):
        item(doc, "PROP").StiffnessFactor = f
        doc.recompute()
        text[name] = M.input_deck(None, dtmodel.build(doc)["drive"], dict(M.default_settings(), analysis="time"))[0]

    def first(t, key):
        return [float(q) for q in t.split(key + " {", 1)[1].split("}", 1)[0].split(",")]
    ratios = [a / b for k in ("@AXIAL_STIFFNESS", "@SHEAR_STIFFNESS", "@TORSIONAL_STIFFNESS", "@BENDING_STIFFNESS")
              for a, b in zip(first(text["ten"], k), first(text["one"], k))]
    keys = ("@TIP_LOSS {NO}", "@ROOT_LOSS {YES}", "@SWIRL {NO}", "@INFLOW {ANNULUS}", "@STRUCTURAL_DAMPING {0.0001}")
    check("propeller: options of the inflow, damping and factor on the stiffness in the input file",
          all(k in text["ten"] for k in keys) and max(abs(q - 10.0) for q in ratios) < 1e-12
          and first(text["ten"], "@MASS_PER_LENGTH") == first(text["one"], "@MASS_PER_LENGTH"),
          absent=[k for k in keys if k not in text["ten"]], factors=ratios)
    App.closeDocument(doc.Name)


# ================================================================================================ (11)
def engine_options():
    pool, r = ThreadPoolExecutor(2), {}
    for name, extra in (("plain", 0.0), ("accessory", 10.0)):
        doc = App.newDocument("engine_" + name)
        F.container(doc)
        f = F.make_flight(doc, "FLIGHT", Altitude=7620.0, SpeedInput="KEAS", KEAS=160.0)
        spool = F.make_shaft(doc, 0.0, 0.0, 0.0, "SPOOL", Mass=20.0, Ip=0.08, It=0.2, Support="hinge",
                             InitialSpeed="value", InitialRpm=41730.0)
        case = F.make_shaft(doc, 0.0, 500.0, 0.0, "CASE", Mass=60.0, Ip=5.0, It=8.0, Support="hinge",
                            InitialSpeed="value", InitialRpm=0.0)
        F.make_engine(doc, spool, "ENG", EngineFile=ED.ENGINE_FILE, SpoolMode="node", FuelMode="constant", Fuel=ED.FUEL,
                      Flight=f, Casing=case, AccessoryTorque=extra)
        r[name] = start(pool, doc, doc.Name, analysis="time", profile="as modeled", t_final=0.02, step_mode="seconds",
                        dt=1.0e-5, output_every=1, end_window=0.001)
        App.closeDocument(doc.Name)
    h = {k: {n: np.array(v) for n, v in q.result()["history"].items()} for k, q in r.items()}
    d = {}
    for k, q in h.items():
        T, t = q["engine:ENG:T"], q["t"]
        impulse = np.concatenate([[0.0], np.cumsum(0.5 * (T[1:] + T[:-1]) * np.diff(t))])
        d[k + "_spool"] = float(np.abs(0.08 * (q["speed:SPOOL"] - q["speed:SPOOL"][0]) * RPM / impulse[-1]
                                       - impulse / impulse[-1]).max())
        d[k + "_case"] = float(np.abs(5.0 * q["speed:CASE"] * RPM / impulse[-1] + impulse / impulse[-1]).max())
    first = h["plain"]["engine:ENG:T"][0] - h["accessory"]["engine:ENG:T"][0]
    check("engine: the spool and the casing take the torque and its reaction", max(d.values()) < 1e-4,
          torque=float(h["plain"]["engine:ENG:T"][0]), **d)
    check("engine: the accessory torque lowers the torque of the spool by its value", abs(first / 10.0 - 1.0) < 1e-6,
          difference=float(first))


# ================================================================================================ (12)
def free_wake():
    doc = propeller_document("free_wake", 38.374, Inflow="free wake", Elements=4, Stations=4)
    pool = ThreadPoolExecutor(1)
    job = propeller_run(pool, doc, 0.0377)                                       # one revolution
    s = dict(M.default_settings(), analysis="time")
    plain = M.input_deck(None, dtmodel.build(doc)["drive"], s)[0]
    p = item(doc, "PROP")
    for k, v in dict(WakeGeometry="rigid", WakeRevolutions=3.0, WakeSteps=24, WakeShedVorticity=False,
                     WakeCoreRadius=50.0, WakeCoreGrowth=1.0e-3, WakeReferenceRpm=1591.0).items():
        setattr(p, k, v)
    doc.recompute()
    text = M.input_deck(None, dtmodel.build(doc)["drive"], s)[0]
    keys = {plain: ("@INFLOW {FREE_WAKE}", "@WAKE_GEOMETRY {FREE}", "@WAKE_REVOLUTIONS {2.0}",
                    "@WAKE_STEPS_PER_REVOLUTION {36}", "@SHED_VORTICITY {YES}"),
            text: ("@INFLOW {FREE_WAKE}", "@WAKE_GEOMETRY {RIGID}", "@WAKE_REVOLUTIONS {3.0}",
                   "@WAKE_STEPS_PER_REVOLUTION {24}", "@SHED_VORTICITY {NO}", "@CORE_RADIUS {0.05}",
                   "@CORE_GROWTH {0.001}", "@WAKE_REFERENCE_SPEED {166.6")}
    absent = [k for t, q in keys.items() for k in q if k not in t]
    check("propeller: options of the free wake in the input file", not absent and "@CORE_" not in plain
          and "WAKE_REFERENCE_SPEED" not in plain, absent=absent)

    # a run-up from rest: the time between two layers of the wake comes from the speed at the end
    for k, v in dict(WakeGeometry="free", WakeRevolutions=1.0, WakeSteps=12, WakeShedVorticity=True, WakeCoreRadius=0.0,
                     WakeCoreGrowth=0.0, WakeReferenceRpm=0.0, Elements=2, Stations=2).items():
        setattr(p, k, v)
    doc.recompute()
    up = dict(analysis="time", profile="run-up", rpm_start=0.0, rpm_end=1591.0, T_sweep=0.1, step_mode="deg per step",
              deg_per_step=5.0, output_every=1)
    text = M.input_deck(None, dtmodel.build(doc)["drive"], dict(M.default_settings(), **up))[0]
    run_up = start(pool, doc, "run_up", **up)
    item(doc, "HUB").SpeedRpm = 0.0
    doc.recompute()
    try:
        M.input_deck(None, dtmodel.build(doc)["drive"], s)
        message = ""
    except ValueError as e:
        message = str(e)
    item(doc, "HUB").SpeedRpm = 1591.0
    doc.recompute()
    steady = propeller_run(pool, doc, 0.0377)
    App.closeDocument(doc.Name)
    T = [float(run_up.result()["history"]["propeller:PROP:thrust"][-1]),           # last instant, mean of the last turn
         steady.result()["end_state"]["propeller:PROP:thrust"]]
    check("propeller: run-up from rest with a free wake; a propeller at rest needs a speed for the wake",
          "@WAKE_REFERENCE_SPEED {166.6" in text and "WakeReferenceRpm" in message and abs(T[0] / T[1] - 1.0) < 0.01,
          thrust=T, difference=T[0] / T[1] - 1.0, message=message)
    e = job.result()["end_state"]                 # steady values of an input file written without the workbench
    d = {k: e["propeller:PROP:" + k] / v - 1.0 for k, v in dict(thrust=2456.23, torque=2038.03).items()}
    check("propeller: thrust and torque with a free wake after one revolution", max(map(abs, d.values())) < 5e-3,
          differences=d, thrust=e["propeller:PROP:thrust"], torque=e["propeller:PROP:torque"])

    doc = propeller_document("earlier_wake")      # the properties of the wake in documents of earlier versions
    p = item(doc, "PROP")
    for k in ("WakeGeometry", "WakeRevolutions", "WakeSteps", "WakeShedVorticity", "WakeCoreRadius",
              "WakeCoreGrowth", "WakeReferenceRpm"):
        p.removeProperty(k)
    for k, v in (("FwWakeRevs", 3.0), ("FwAgeStepDeg", 15.0)):
        p.addProperty("App::PropertyFloat", k, "Inflow free wake", "")
        setattr(p, k, v)
    p.Inflow = ["bem", "freewake", "uniform", "glauert", "dynamic inflow", "no"]
    p.Inflow = "freewake"
    path = os.path.join(OUT, "earlier_wake.FCStd")
    doc.saveAs(path)
    App.closeDocument(doc.Name)
    doc = App.openDocument(path, True)
    q = dtmodel.build(doc)["drive"].propellers[0]
    check("propeller: the free wake of a document of an earlier version", q.inflow == "free wake" and
          (q.wake.revolutions, q.wake.steps, q.wake.geometry) == (3.0, 24, "free"), wake=str(q.wake))
    App.closeDocument(doc.Name)


def main():
    for f in (elastic, varying_mesh, torques, imposed, fuel, rotor_and_gears, speed_tables, governors, flights,
              propeller_options, engine_options, free_wake):
        t0 = time.time()
        try:
            f()
        except Exception as e:  # noqa: BLE001
            import traceback
            check("part %s" % f.__name__, False, error="%s: %s" % (type(e).__name__, e),
                  trace=traceback.format_exc()[-1500:])
        REP["seconds"][f.__name__] = round(time.time() - t0, 1)
    REP["ok"] = bool(REP["checks"]) and all(c["ok"] for c in REP["checks"].values())
    REP["wall_s"] = time.time() - T0
    with open(os.path.join(OUT, "headless_drivetrain_report.json"), "w", encoding="utf-8") as fh:
        json.dump(REP, fh, indent=1, default=str)
    bad = [k for k, c in REP["checks"].items() if not c["ok"]]
    print("RDTEST %s (%d checks, %.0f s)" % ("ALL OK" if REP["ok"] else "FAILED: %s" % bad, len(REP["checks"]),
                                             REP["wall_s"]))


main()
