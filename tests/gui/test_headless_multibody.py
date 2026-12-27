# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""Headless test (freecadcmd) of the drive-train objects and of the multibody analysis with the program rotordyn.

    <FC>/bin/freecadcmd.exe test_headless_multibody.py    -> out/multibody/headless_multibody_report.json

(1) the example documents with a drive train are built, saved, closed and reopened: the drive train read from the
    document is the same before and after, and the same as that of the documents in examples/;
(2) the values of the turboprop: hub with the spool referred to its speed, governor, flight condition;
(3) the torsional frequency of the gear pair at two speeds against its closed form;
(4) time runs of the documents against input files of the same drive trains (cpp/examples, ref/decks): TPE331 in
    cruise, fuel cut of the P400, step of the reference speed of the T700, TPE331 with the free wake of its propeller;
(5) modes of the P400 over the speed beside those of the lateral model;
(6) a rotor in a squeeze film damper with gravity: a run at constant speed and a run-up from rest, from the static
    equilibrium, against the nonlinear analysis of the lateral model;
(7) gravity with a rotor that an engine turns, and with a propeller;
(8) the input deck saved from the panel is that of the run; settings and results of earlier versions; tables; the
    result stored in the document; export; cancelled run; errors with the names of the document.
"""
import dataclasses
import json
import math
import os
import re
import subprocess
import sys
import threading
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
OUT = os.path.join(os.environ.get("RD_TEST_OUT") or os.path.join(HERE, "out"), "multibody")
os.makedirs(OUT, exist_ok=True)

import FreeCAD as App  # noqa: E402
import numpy as np  # noqa: E402

from rdgui import deckmodel as D, dtmodel, example_drivetrain as ED, example_engines as EE, jobs  # noqa: E402
from rdgui import locations, mbjobs as M, nljobs, results, solver  # noqa: E402

RPM = math.pi / 30.0
DEG = math.pi / 180.0
REP = dict(ok=False, checks={})
T0 = time.time()
LOCK = threading.Lock()


def check(name, ok, **extra):
    with LOCK:
        REP["checks"][name] = dict(ok=bool(ok), **extra)
        print("RDTEST %-88s %s %s" % (name, "OK" if ok else "FAIL", json.dumps(extra, default=str)[:300]))
    return ok


def plain(x):
    """The drive train as dicts, lists and numbers, with the files by their names."""
    if dataclasses.is_dataclass(x):
        return {f.name: plain(getattr(x, f.name)) for f in dataclasses.fields(x)}
    if isinstance(x, dict):
        return {k: plain(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [plain(v) for v in x]
    if isinstance(x, str) and re.search(r"\.(gpe|json|c81|csv)$", x):
        return os.path.basename(x)
    return x


def largest(a, b, where=""):
    """Largest relative difference of two plain values, with its place."""
    if isinstance(a, dict) and isinstance(b, dict) and set(a) == set(b):
        return max((largest(a[k], b[k], "%s.%s" % (where, k)) for k in a), default=(0.0, where))
    if isinstance(a, list) and isinstance(b, list) and len(a) == len(b):
        return max((largest(x, y, "%s[%d]" % (where, k)) for k, (x, y) in enumerate(zip(a, b))), default=(0.0, where))
    if isinstance(a, (int, float)) and isinstance(b, (int, float)) and not isinstance(a, bool):
        return (abs(a - b) / max(abs(a), abs(b)) if a != b else 0.0), where
    return (0.0 if a == b else float("inf")), where


def error_of(f, *a, **k):
    try:
        f(*a, **k)
    except Exception as e:  # noqa: BLE001
        return str(e)
    return ""


def read_csv(path):
    t = solver.Table(path)
    return {n: np.asarray(t[n], float) for n in t.names}


def example(name, *parameters):
    """Runs an input file of ref/decks or cpp/examples, or that with the path name; returns its folder of results."""
    out = os.path.join(OUT, "decks", os.path.splitext(os.path.basename(name))[0])
    path = name if os.path.isabs(name) else locations.ref("decks/%s.rdk" % name)
    if not os.path.isfile(path):
        path = os.path.join(ROOT, "cpp", "examples", name + ".rdk")
    a = [solver.executable(), path, "-o", out, "-q", "--no-report", "-j", "4"]
    for p in parameters:
        a += ["-p", p]
    r = subprocess.run(a, capture_output=True, encoding="utf-8",
                       creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
    if r.returncode:
        raise RuntimeError("%s: %s" % (name, r.stderr))
    return out


def against(res, path, channels):
    """Largest difference of the channels {channel: (column, factor)} relative to the largest value of the column."""
    q, h = read_csv(path), res["history"]
    if len(q["time"]) != len(h["t"]) or np.abs(q["time"] - np.asarray(h["t"])).max() > 1e-9:
        raise RuntimeError("other output times: %d and %d" % (len(q["time"]), len(h["t"])))
    return {a: float(np.abs(np.asarray(h[a]) - f * q[c]).max() / np.abs(f * q[c]).max())
            for a, (c, f) in channels.items()}


# ================================================================================================ documents
def documents():
    """(1), (2): builds, saves and reopens the examples; {name: (document, what dtmodel reads from it)}"""
    build = dict(turboprop_tpe331=ED.build_turboprop, gear_pair_c1=ED.build_gear_pair, f404_engine=ED.build_f404_engine,
                 p400_engine=EE.build_p400_engine, t700_drivetrain=EE.build_t700_drivetrain)
    stored = dict(turboprop_tpe331="turboprop_tpe331", p400_engine="p400", t700_drivetrain="t700")
    out = {}
    for name, make in build.items():
        doc = make(None, name + "_test")
        first = plain(dtmodel.build(doc)["drive"])
        path = os.path.join(OUT, name + ".FCStd")
        doc.saveAs(path)
        App.closeDocument(doc.Name)
        doc = App.openDocument(path)
        b = dtmodel.build(doc)
        d, where = largest(first, plain(b["drive"]))
        check("%s: built, saved, reopened: same drive train" % name, d < 1e-13, difference=d, where=where)
        if name in stored:
            old = App.openDocument(os.path.join(ROOT, "examples", stored[name], name + ".FCStd"), True)
            d, where = largest(plain(b["drive"]), plain(dtmodel.build(old)["drive"]))
            check("%s: the drive train of the document in examples/" % name, d < 1e-14, difference=d, where=where)
            App.closeDocument(old.Name)
        path = locations.ref("earlier_%s.FCStd" % name)           # document with the properties of an earlier version
        if os.path.exists(path):
            old = App.openDocument(path, True)
            q = dtmodel.build(old)
            d, where = largest(plain(b["drive"]), plain(q["drive"]))
            same = [a["model"].deck() if a["model"] else "" for a in (b, q)]
            same = [[t for t in a.splitlines() if not t.startswith("!")] for a in same]
            check("%s: a document of an earlier version gives the same model" % name, d < 1e-14 and same[0] == same[1],
                  difference=d, where=where, lines=len(same[0]))
            App.closeDocument(old.Name)
        out[name] = (doc, b)
    d = out["turboprop_tpe331"][1]["drive"]
    hub, gov, eng, prop, fl = d.shafts[0], d.governors[0], d.engines[0], d.propellers[0], d.flights[0]
    J = 2.0 + 26.2287 ** 2 * 0.08
    got = dict(Ip=hub.Ip, It=hub.It, m=hub.m, speed=hub.speed0, altitude=fl.altitude, v=fl.speed[1], kp=gov.kp,
               ki=gov.ki, lag=gov.lag, offset=gov.offset, low=gov.limits[0], high=gov.limits[1], start=gov.start,
               ratio=eng.ratio, inertia=eng.inertia, fuel=eng.fuel, pitch=prop.pitch_deg, blades=prop.blades)
    want = dict(Ip=J, It=0.5 * J + 1.0, m=25.0, speed=1591.0 * RPM, altitude=7620.0, v=160.0 * 1852.0 / 3600.0,
                kp=0.012, ki=0.05, lag=0.05, offset=38.52, low=-20.0, high=20.0, start=38.374, ratio=26.2287,
                inertia=0.08, fuel=ED.FUEL, pitch=38.374, blades=3)
    d, where = largest(got, want)
    check("turboprop: hub with the spool referred to its speed, governor, flight condition, engine", d < 1e-14
          and fl.speed[0] == "EQUIVALENT_AIRSPEED" and gov.output == "pitch" and gov.relative, difference=d,
          where=where)
    return out


# ================================================================================================ runs
TIME = dict(analysis="time", threads=2, history_points=10 ** 7)


def run(b, folder, **s):
    return M.multibody_job(b["model"], b["drive"], s, folder=os.path.join(OUT, "runs", folder), name=folder)


def gear_pair(b):
    f0 = ED.gear_pair_frequency()
    r = run(b, "gear_pair", analysis="campbell", rpm0=0.0, rpm1=2864.8, step=2864.8, fmin_hz=1.0, fmax_hz=3000.0,
            threads=2)
    hz = [[q["hz"] for q in r["rows"] if q["rpm"] == v] for v in r["rpm"]]
    d = [abs(h[0] / f0 - 1.0) for h in hz if len(h) == 1]
    check("gear pair: torsional frequency at two speeds against its closed form", len(d) == 2 and max(d) < 1e-8,
          closed_form_hz=f0, rpm=r["rpm"], hz=hz, difference=max(d, default=None))


def cruise(b):
    """The input file has the pitch and the fuel flow of a trim; the document finds them by its operating points."""
    s = dict(TIME, step_mode="deg per step", trim_pitch=True, trim_fuel=True, thrust_target=2813.3, t_final=0.5,
             output_every=5, end_window=0.1)
    with ThreadPoolExecutor(2) as p:
        ref, r = p.submit(example, "tpe331_cruise", "T_END=0.5"), p.submit(run, b, "cruise", **s)
        ref, r = ref.result(), r.result()
    d = against(r, os.path.join(ref, "RUN.csv"), {
        "speed:HUB": ("HUB.w1", 1.0 / RPM), "propeller:PROP:thrust": ("PROP.thrust", 1.0),
        "propeller:PROP:torque": ("PROP.torque", 1.0), "engine:ENG:Wf": ("ENGINE.fuel_flow", 1.0),
        "governor:GOV:output": ("GOV.output", 1.0 / DEG)})
    t = r["trim"]
    trim = dict(pitch=abs(t["pitch_deg"] * DEG / 0.67664700583689208 - 1.0),
                fuel=abs(t["fuel_kg_s"] / 0.034592791042415777 - 1.0), thrust=abs(t["thrust"] / 2813.3 - 1.0))
    check("turboprop: pitch and fuel flow for a thrust against the trim of the input file", trim["thrust"] < 1e-9
          and trim["pitch"] < 2e-3 and trim["fuel"] < 1e-3, **trim, pitch_deg=t["pitch_deg"])
    check("turboprop: cruise against the input file", max(d.values()) < 0.05 and d["speed:HUB"] < 5e-3, **d)


def free_wake(doc):
    """The turboprop with the vortex wakes of its blades against the input file of the flight with this inflow model."""
    p = doc.getObjectsByLabel("PROP")[0]
    p.Inflow, p.Stations = "free wake", 4
    doc.recompute()
    b = dtmodel.build(doc)
    with open(locations.ref("decks/tpe331_flight.rdk"), encoding="utf-8") as fh:
        text = fh.read()
    if "@INFLOW {ANNULUS}" not in text:
        raise RuntimeError("tpe331_flight.rdk has another inflow model")
    text = text.replace("@INFLOW {ANNULUS}", "@INFLOW {FREE_WAKE}")
    path = os.path.join(OUT, "decks", "tpe331_flight_free_wake.rdk")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)
    s = dict(TIME, step_mode="deg per step", deg_per_step=1.0, trim_pitch=True, trim_fuel=True, thrust_target=2813.3,
             t_final=0.05, output_every=5, end_window=0.01)
    s["threads"] = 4
    with ThreadPoolExecutor(2) as pool:
        ref, r = pool.submit(example, path, "T_END=0.05"), pool.submit(run, b, "free_wake", **s)
        ref, r = ref.result(), r.result()
    with open(os.path.join(ref, "points.csv")) as fh:
        h, v = [ln.strip().split(",") for ln in fh][:2]
    q, t = dict(zip(h, v)), r["trim"]
    trim = dict(pitch=abs(t["pitch_deg"] * DEG / float(q["TRIM_pitch"]) - 1.0),
                torque=abs(t["torque"] / float(q["TRIM_torque"]) - 1.0), thrust=abs(t["thrust"] / 2813.3 - 1.0))
    d = against(r, os.path.join(ref, "RUN.csv"), {"speed:HUB": ("HUB.w1", 1.0 / RPM),
                                                  "propeller:PROP:thrust": ("PROP.thrust", 1.0),
                                                  "propeller:PROP:torque": ("PROP.torque", 1.0)})
    check("turboprop with a free wake: pitch, torque and run against the flight example", max(trim.values()) < 1e-3
          and max(d.values()) < 2e-3 and "free vortex wake" in " ".join(dtmodel.summary_lines(b)),
          pitch_deg=t["pitch_deg"], trim=trim, run=d, seconds=r["runtime_s"])


def fuel_cut(b):
    s = dict(TIME, profile="fuel cut", t_event=0.01, ramp=0.001, t_final=0.02, step_mode="deg per step",
             deg_per_step=2.0, output_every=10, rpm=98000.0, end_window=0.002)
    with ThreadPoolExecutor(2) as p:
        ref, r = p.submit(example, "p400_fuel_cut", "T_END=0.02"), p.submit(run, b, "fuel_cut", **s)
        ref, r = ref.result(), r.result()
    d = against(r, os.path.join(ref, "FUEL_CUT.csv"), {
        "speed:ROT": ("COMP.w1", 1.0 / RPM), "engine:ENG:N": ("ENGINE.rpm_SPOOL", 1.0),
        "engine:ENG:T": ("ENGINE.torque_SPOOL", 1.0), "engine:ENG:Wf": ("ENGINE.fuel_flow", 1.0)})
    n = r["history"]["speed:ROT"]
    check("P400: fuel cut against the input file", max(d.values()) < 3e-3 and d["speed:ROT"] < 1e-4 and n[-1] < n[0],
          **d, rpm_end=n[-1])


def reference_step(b):
    s = dict(TIME, profile="reference speed step", step_pct=-0.5, step_mode="seconds", dt=1e-4, output_every=10,
             t_event=0.5, ramp=0.01, t_final=1.0, end_window=0.1)
    with ThreadPoolExecutor(2) as p:
        ref, r = p.submit(example, "t700_reference_step", "T_END=1"), p.submit(run, b, "reference_step", **s)
        ref, r = ref.result(), r.result()
    d = against(r, os.path.join(ref, "REFERENCE_STEP.csv"), {
        "engine:ENG:N1": ("ENGINE.rpm_GG", 1.0), "engine:ENG:N2": ("ENGINE.rpm_PT", 1.0),
        "engine:ENG:T2": ("ENGINE.torque_PT", 1.0), "engine:ENG:Tc": ("ENGINE.coupling_PT", 1.0),
        "speed:DYNO": ("DYNO.speed", 1.0 / RPM), "governor:FUEL_GOV:output": ("GOVERNOR.output", 1.0)})
    check("T700: step of the reference speed against the input file", max(d.values()) < 1e-9, **d)


def modes(b):
    r = run(b, "modes", analysis="campbell", rpm0=0.0, rpm1=100000.0, step=50000.0, fmax_hz=1500.0, nmodes=40, nsub=2,
            threads=2)
    c = r["compare"]
    check("P400: every mode of the lateral model to 1500 Hz has one of the multibody model beside it",
          c["unpaired"] == 0 and c["paired"] > 30 and c["max_rel_df"] < 5e-4, speeds=r["rpm"],
          modes=len(r["rows"]), **c)
    header, rows = M.table(r)
    check("P400: table of the modes of the two models", len(rows) == len(r["rows"]) + len(r["lateral_rows"])
          and len(header) == 5, rows=len(rows))
    return r


def film(b):
    """(6): the squeeze film damper of the test model, whose journal rests on the bore"""
    model, cases = b["model"], b["rep"]["cases"]
    case = list(cases)[0]
    common = dict(TIME, step_mode="seconds", dt=5e-5, output_every=4, nonlinear=True, gravity=True, end_window=0.05,
                  unbalance=list(cases[case]))
    base = dict(nljobs.default_settings(3000.0), orbit_rpm=[], history_points=10 ** 7)
    with ThreadPoolExecutor(5) as p:
        q = [p.submit(run, b, "film_constant", **dict(common, profile="constant speed", rpm=3000.0, t_final=0.2)),
             p.submit(run, b, "film_run_up", **dict(common, profile="run-up", rpm_start=0.0, rpm_end=3000.0,
                                                    T_sweep=0.4, bin_rpm=100.0, curve_method="fit")),
             p.submit(nljobs.nonlinear_job, model, cases, case, dict(base, profile="constant speed", rpm_const=3000.0,
                                                                    T_const=0.2)),
             p.submit(nljobs.nonlinear_job, model, cases, case, dict(base, profile="run-up", rpm0=0.0, rpm1=3000.0,
                                                                    T_hold=0.0, T_ramp=0.4, bin_rpm=100.0)),
             p.submit(nljobs.nonlinear_job, model, cases, case, dict(base, profile="run-up", rpm0=0.0, rpm1=2950.0,
                                                                    T_hold=0.0, T_ramp=0.4, bin_rpm=100.0))]
        const, up, const0, up0, part = [f.result() for f in q]
    link = nljobs.nonlinear_links(model)[0][0]
    sensors = [a.name for a in model.sensors if a.quantity == "disp"]
    st, st0 = const["static"], const0["static"]
    n0 = st0["link_forces_N"][st0["links"].index(link)][2]
    s = dict(contact=st["link:%s:contact" % link] / n0 - 1.0,
             eps=st["link:%s:eccentricity" % link] / st0["eps"][link] - 1.0)
    check("squeeze film with contact: journal at rest on the bore against the lateral model",
          max(abs(v) for v in s.values()) < 2e-4, force_n=n0, eccentricity=st0["eps"][link], **s)
    pairs = dict(eps=("link:%s:eccentricity" % link, "eps:" + link, 1.0),
                 contact=("link:%s:contact" % link, "fn:" + link, 1.0))

    def compare(r, r0):
        h, g, d = r["history"], r0["runs"]["up"]["history"], {}
        n = min(len(h["t"]), len(g["t"]))
        for a, (x, y, f) in pairs.items():
            u, v = np.asarray(h[x][:n]), f * np.asarray(g[y][:n])
            d[a] = float(np.abs(u - v).max() / np.abs(v).max())
        for a in sensors:
            u = np.hypot(np.asarray(g["sensor:%s|y" % a][:n]), np.asarray(g["sensor:%s|z" % a][:n])) * 1e6
            v = np.asarray(h["sensor:%s:displacement" % a][:n])
            d[a] = float(np.abs(u - v).max() / u.max())
        return d, n
    (d, n), (e, k) = compare(const, const0), compare(up, up0)
    check("squeeze film with contact: constant speed against the nonlinear analysis of the lateral model", n > 900
          and max(d.values()) < 2e-3, **d, points=n, force_n=st["link:%s:contact" % link])
    check("squeeze film with contact: run-up from rest against the lateral model", k > 1900 and max(e.values()) < 4e-3,
          **e, points=k)
    c, c0 = up["curves"], up0["runs"]["up"]["curves"]
    g = {}
    for a in sensors:
        x, y = np.asarray(c["sensor:%s:displacement|max" % a]), 1e6 * np.asarray(c0["sensor:%s|max" % a])
        g[a] = float(np.nanmax(np.abs(x - y)) / np.nanmax(y))
    header, rows = M.table(up, curves=True)
    mid = [100.0 * k + 50.0 for k in range(30)]
    check("squeeze film with contact: curves of the run-up over the speed", max(g.values()) < 1e-3
          and len(rows) == 30 and header[0] == "rpm", **g, bins=len(rows))
    check("run-up that ends at the edge and in the middle of a speed bin: the same 30 bins",
          all(np.allclose(q, mid, rtol=1e-6)
              for q in (c["rpm"], c0["rpm_mid"], part["runs"]["up"]["curves"]["rpm_mid"])))
    lines = M.summary_lines(const)
    check("squeeze film with contact: static state in the summary", "static equilibrium at the start:" in lines
          and any(a.strip().startswith("link:%s:contact" % link) for a in lines), force_n=st["link:%s:contact" % link])
    return const


def gravity(docs):
    b = docs["p400_engine"][1]
    r = run(b, "gravity", **dict(TIME, gravity=True, t_final=0.002, deg_per_step=2.0, output_every=10, rpm=98000.0,
                                 end_window=0.001))
    f = {k: v for k, v in r["static"].items() if k.startswith("link:") and k.endswith(":F")}
    d = max(abs(r["history"][k][0] / v - 1.0) for k, v in f.items() if v > 1e-3)
    check("gravity with an engine that turns the rotor: static state with a held rotation, start from it", len(f) > 2
          and d < 1e-2 and not any("undeformed" in q for q in r["notes"]), change_at_start=d, **f)
    with solver.run(b["model"].deck([D.model_data("DATA")])) as q:
        weight = 9.81 * sum(float(v) for v in q.table("DATA_bodies")["mass"])
    check("gravity: the force of the mount is the weight of the engine", abs(f["link:MNT:F"] / weight - 1.0) < 1e-8,
          weight_n=weight, difference=f["link:MNT:F"] / weight - 1.0)
    b = docs["turboprop_tpe331"][1]
    text, notes = M.input_deck(b["model"], b["drive"], dict(TIME, gravity=True, t_final=0.01), "turboprop")
    check("gravity with a propeller: the run starts from the undeformed state, with a note", "{REST}" not in text
          and any("blades of PROP bend under their rotation" in q for q in notes), notes=notes)


# ================================================================================================ settings, texts
def others(docs, modes_result):
    b = docs["p400_engine"][1]
    # ---- the deck of the panel and the deck of the run
    s = dict(TIME, profile="fuel cut", t_event=0.0005, t_final=0.001, rpm=98000.0, output_every=10, end_window=0.001)
    text, notes = M.input_deck(b["model"], b["drive"], s, "deck")
    r = M.multibody_job(b["model"], b["drive"], s, folder=os.path.join(OUT, "runs", "deck"), name="deck")
    with open(os.path.join(OUT, "runs", "deck", "multibody.rdk"), encoding="utf-8") as fh:
        same = fh.read().replace("\r\n", "\n").strip() == text.replace("\r\n", "\n").strip()
    path = os.path.join(OUT, "saved.rdk")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(text)
    q = subprocess.run([solver.executable(), path, "--check"], capture_output=True, encoding="utf-8",
                       creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
    check("the deck saved from the panel is that of the run, and the program accepts it", same and q.returncode == 0,
          same=same, message=(q.stderr or q.stdout)[-200:])
    header, rows = M.table(r)
    names = [re.sub(r"\[.*\]$", "", h) for h in header[1:]]
    check("table of a time run: the time and every channel with its unit", header[0] == "t[s]" and len(rows)
          == len(r["history"]["t"]) and set(names) == set(r["history"]) - {"t"}, columns=len(header), rows=len(rows))
    # ---- settings and results of earlier versions
    old = M.load_settings(json.dumps(dict(profile="as modelled", pitch_after_cut="as modelled", compare_rdcore=False,
                                          t_final=7.5, mbdyn_exe="x")), 5000.0)
    new = M.load_settings(dict(profile="governor step: reference speed"))
    check("settings of earlier versions are read", old["profile"] == "as modeled" and old["t_final"] == 7.5
          and old["pitch_after_cut"] == "as given" and old["compare_lateral"] is False and "mbdyn_exe" not in old
          and new["profile"] == "reference speed step" and old["rpm1"] == 5000.0)
    was = dict(job="mbdyn", analysis="campbell", rpm=[0.0], fmax_hz=100.0, name="old", mb_rows=[
        dict(rpm=0.0, hz=10.0, zeta=0.01, lateral=1.0), dict(rpm=0.0, hz=50.0, zeta=0.0, lateral=0.0)],
        rd_rows=[dict(rpm=0.0, hz=10.1, zeta=0.01, fwd_frac=0.5)])
    now = M.convert_result(was)
    check("results of earlier versions are read", now["job"] == "multibody" and [q["lateral"] for q in now["rows"]]
          == [True, False] and len(M.table(now)[1]) == 3 and "mb_rows" not in now)
    # ---- stored result, exports
    doc = docs["p400_engine"][0]
    results.store_result(doc, "MultibodyResult", modes_result)
    path = os.path.join(OUT, "p400_with_result.FCStd")
    doc.saveAs(path)
    App.closeDocument(doc.Name)
    doc = App.openDocument(path)
    back = results.stored_result(doc, "MultibodyResult")
    check("result stored in the document and read after reopening", bool(back)
          and largest(plain(jobs._jsonable(modes_result)["rows"]), plain(back["rows"]))[0] == 0.0
          and back["compare"]["paired"] == modes_result["compare"]["paired"], modes=len(back["rows"]) if back else 0)
    sizes = {}
    for ext in ("json", "csv", "mat"):
        f = os.path.join(OUT, "modes." + ext)
        if os.path.exists(f):
            os.remove(f)
        jobs.export_result(modes_result, f)
        sizes[ext] = os.path.getsize(f)
    with open(os.path.join(OUT, "modes.csv"), encoding="utf-8") as fh:
        n = len([a for a in fh.read().splitlines() if a and not a.startswith("#")])
    check("export of the modes as JSON, CSV and MAT", min(sizes.values()) > 200
          and n == 1 + len(M.table(modes_result)[1]), sizes=sizes, lines=n)
    docs["p400_engine"] = (doc, dtmodel.build(doc))
    # ---- cancelled run
    b, t0, begun = docs["p400_engine"][1], time.time(), []

    def progress(f, text=""):
        if f > 0.05 and not begun:
            begun.append(time.time())
    try:
        M.multibody_job(b["model"], b["drive"], dict(TIME, t_final=1.0, deg_per_step=2.0, rpm=98000.0), progress,
                        lambda: bool(begun))
        stopped = ""
    except solver.Cancelled:
        stopped = "cancelled"
    wait = time.time() - (begun[0] if begun else t0)
    check("a cancelled run ends the program", stopped == "cancelled" and wait < 3.0, seconds=wait)
    # ---- errors
    turbo, pair = docs["turboprop_tpe331"][1], docs["gear_pair_c1"][1]
    e = dict(empty=error_of(M.multibody_job, None, None),
             speed=error_of(M.multibody_job, b["model"], b["drive"], dict(TIME, profile="constant speed")),
             unbalance=error_of(M.multibody_job, b["model"], b["drive"], dict(TIME, unbalance=["NO SUCH"])),
             cut=error_of(M.multibody_job, None, pair["drive"], dict(TIME, profile="fuel cut")),
             step=error_of(M.multibody_job, None, turbo["drive"], dict(analysis="campbell", step=0.0)))
    want = dict(empty="nothing to analyze", speed="needs a rotor that no engine turns", unbalance="NO SUCH",
                cut="engine", step="positive step")
    check("errors of the input name what they need", all(want[k] in e[k] for k in e), **e)


def main():
    docs = documents()
    path = locations.test_model("f404_3pt_sfd/f404_3pt_sfd.FCStd")
    sfd = App.openDocument(path, True)
    damper = dtmodel.build(sfd)
    b = {k: v[1] for k, v in docs.items()}
    with ThreadPoolExecutor(4) as pool:
        todo = [pool.submit(film, damper), pool.submit(cruise, b["turboprop_tpe331"]),
                pool.submit(fuel_cut, b["p400_engine"]), pool.submit(reference_step, b["t700_drivetrain"]),
                pool.submit(gear_pair, b["gear_pair_c1"])]
        m = pool.submit(modes, b["p400_engine"])
        for t in todo:
            t.result()
        m = m.result()
    gravity(docs)
    free_wake(docs["turboprop_tpe331"][0])
    others(docs, m)
    REP["ok"] = all(v.get("ok", False) for v in REP["checks"].values())


try:
    main()
except Exception:
    import traceback
    REP["traceback"] = traceback.format_exc()
    print(REP["traceback"])
REP["runtime_s"] = time.time() - T0
with open(os.path.join(OUT, "headless_multibody_report.json"), "w") as fh:
    json.dump(REP, fh, indent=1, default=str)
print("RDTEST %s (%d checks, %.0f s)" % ("ALL OK" if REP["ok"] else "FAILED", len(REP["checks"]), REP["runtime_s"]))
sys.stdout.flush()
os._exit(0 if REP["ok"] else 1)
