# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""Multibody analysis behind the "Multibody analysis" command, with the program rotordyn (no FreeCAD, no Qt).

    s = default_settings(rpm_max)                      settings of the panel (JSON-able, stored in the document)
    res = multibody_job(model, drive, s)               modes over the speed, or a time run
    text, notes = input_deck(model, drive, s)          the deck of the run
    hdr, rows = table(res)                             CSV / MAT table

``model`` is the lateral model of the document (None without a rotor) and ``drive`` its drive train
(``drivemodel.Drive``, None without one). With a rotor the program first writes the rotors and casings as the blocks
of a multibody deck, with a node at each gear, engine and governor. ``drivemodel.DeckWriter`` adds the drive train, the
operating points and the analysis.

The channels of a time run are named after the objects: ``speed:<shaft>``, ``engine:<engine>:<quantity>``,
``governor:``, ``gear:``, ``propeller:``, ``link:<link>:F`` and ``sensor:<sensor>:displacement``.
"""
from __future__ import annotations

import json
import math
import os
import re
import time
from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace
from typing import Callable, List, Optional

import numpy as np

from . import deckmodel as D
from . import drivemodel as V
from . import solver
from .jobs import _labels, _noop, _rpm, curve_columns, speed_grid, thin

RPM = math.pi / 30.0
DEG = math.pi / 180.0
PROFILES = ["as modeled", "fuel cut", "fuel step", "reference speed step", "run-up", "constant speed"]
AFTER_CUT = ["as given", "held", "feathered"]
STEP_MODES = ["deg per step", "seconds"]
CURVE_METHODS = ["demodulation", "fit"]         # synchronous part of a run-up: a filter, or a fit in each speed bin
# names in documents of earlier versions
_KEYS = {"compare_rdcore": "compare_lateral"}
_VALUES = {("profile", "as modelled"): "as modeled", ("profile", "governor step: fuel"): "fuel step",
           ("profile", "governor step: reference speed"): "reference speed step",
           ("pitch_after_cut", "as modelled"): "as given"}
PAIR_LIMIT = 0.05                       # largest relative difference of the frequencies of a pair of modes


def default_settings(rpm_max=10000.0):
    return dict(analysis="campbell",
                # modes over the speed
                rpm0=0.0, rpm1=float(rpm_max), step=1000.0, fmax_hz=330.0, fmin_hz=0.5, nmodes=16, nsub=2,
                compare_lateral=True, ref_shaft="",
                # time run
                profile="as modeled", t_final=3.0, step_mode="deg per step", deg_per_step=1.0, dt=1.0e-4,
                max_iterations=50, output_every=0, max_output_steps=20000, nsub_time=1, unbalance=[], nonlinear=False,
                gravity=False, rpm=float(rpm_max), rpm_start=0.0, rpm_end=float(rpm_max), T_sweep=9.5, bin_rpm=100.0,
                curve_method="demodulation", t_event=1.0, ramp=0.001, step_pct=10.0, pitch_after_cut="as given",
                feather_deg=82.0, feather_time=5.0,
                trim_pitch=False, thrust_target=0.0, trim_fuel=False,
                end_window=1.0, history_points=3000, threads=min(4, max(1, (os.cpu_count() or 2) // 2)))


def load_settings(stored, rpm_max=10000.0):
    """Stored settings (JSON text or dict) over the default ones; the names of earlier versions are translated."""
    s = default_settings(rpm_max)
    d = json.loads(stored) if isinstance(stored, str) and stored else stored or {}
    for k, v in d.items():
        k = _KEYS.get(k, k)
        if k in s:
            s[k] = _VALUES.get((k, v), v) if isinstance(v, str) else v
    return s


# ================================================================================================ rotors
def _free(drive, ratios):
    """True if an engine or a shaft with an imposed speed turns one of the rotors, so that no drive is needed."""
    if not drive:
        return False
    part = V.parts(drive)
    turned = [q.name for q in drive.shafts if q.support == "speed"]
    turned += [part.get(e.target, e.target) for e in drive.engines if e.target]
    w = V.gear_speeds(drive, {n: 1.0 for n in turned})
    return any(r != 0.0 and "@" + b in w for b, r in ratios.items())


def _imposed(model, drive):
    """True if the speed of a time run can be given: that of a shaft with an imposed speed, or that of the rotors, which
    a drive turns if no engine does."""
    return bool(drive and V.shares(drive)) or model is not None and not _free(
        drive, {q.name: q.speed_ratio for q in model.shafts})


def _start_speed(model, drive, s):
    """Reference speed of the rotors at the start of a time run [rpm]: that of the settings, or the one that an imposed
    speed gives through the gear pairs."""
    rpm = float(s["rpm_start"] if s["profile"] == "run-up" else s["rpm"])
    if drive:
        imposed = V.imposed_speeds(drive, s)
        w = V.gear_speeds(drive, imposed)
        for q in model.shafts:
            if q.speed_ratio and "@" + q.name in w:
                return w["@" + q.name] / q.speed_ratio / RPM
    return rpm


def rotor_blocks(model, drive, s, rpms, folder=None, progress=None, cancel=None):
    """The rotors and casings as multibody blocks at each of the speeds (list of ``drivemodel.RotorBlocks``), the
    lateral Campbell diagram of the same speeds for the modes (rows, or None) and the notes and warnings of the
    program."""
    modes = s["analysis"] == "campbell"
    ratios = {q.name: q.speed_ratio for q in model.shafts}
    driven = not modes and not _free(drive, ratios)
    acting = [] if modes else s["unbalance"] or []
    unknown = [n for n in acting if n not in [u.name for u in model.unbalances]]
    if unknown:
        raise ValueError("no unbalance %s in the model; it has %s" % (", ".join(unknown), ", ".join(
            u.name for u in model.unbalances) or "none"))
    m = replace(model, unbalances=[u for u in model.unbalances if u.name in acting],
                sensors=[] if modes else [q for q in model.sensors if q.quantity == "disp"])
    left_out = [] if modes else [q.name for q in model.sensors if q.quantity != "disp"]
    stations = {}
    for st in (drive.stations if drive else ()):
        stations.setdefault(st.body, []).append(st.x)
    names = ["ROTORS_%d" % (k + 1) for k in range(len(rpms))]
    todo = [D.multibody_deck(m, n, r, int(s["nsub"] if modes else s["nsub_time"]), not modes and bool(s["nonlinear"]),
                             ["@DRIVE {YES}"] if driven else []) for n, r in zip(names, rpms)]
    compare = modes and s["compare_lateral"]
    if compare:
        grid = [float(r) for r in speed_grid(float(s["rpm0"]), float(s["rpm1"]), float(s["step"]))]
        todo.append(D.campbell(m, "WHIRL", grid, int(s["nmodes"]), float(s["fmax_hz"])))
    nm = m.names()
    with solver.run(m.deck(todo, stations=stations), folder, "rotors", solver.default_threads(), progress,
                    cancel) as r:
        out = []
        for n in names:
            with open(r.path(n + ".rdk"), encoding="utf-8") as fh:
                out.append(_read_blocks(fh.read(), m, nm, ratios, driven))
        rows = None
        if compare:
            t = r.table("WHIRL_campbell")
            rows = [dict(rpm=min(grid, key=lambda g: abs(g - _rpm(a))), hz=float(b), zeta=float(c), fwd_frac=float(d))
                    for a, b, c, d in zip(t["speed"], t["frequency_hz"], t["damping_ratio"], t["forward_fraction"])
                    if b > float(s["fmin_hz"])]
        notes = [n for n in r.notes_of(None) + r.notes_of(names[0]) if not n.startswith(("shaft ", "disk ")) and
                 "coefficients at the reference speed" not in n] + _warnings(r, _labels(m))
    if left_out:
        notes.append("the results have displacements and no velocities or accelerations of the rotors and casings; "
                     "sensors left out: " + ", ".join(left_out))
    return out, rows, notes


def _warnings(r, names=None):
    """Warnings of a run in the form of the notes, with the word before them."""
    return ["warning: " + w for w in r.warnings_of(None, *r.seconds, names=names)]


def remark_lines(notes):
    """Lines of a list of notes, of which some are warnings."""
    return [n if n.startswith("warning: ") else "note: " + n for n in notes]


def _read_blocks(text, model, nm, ratios, driven):
    if text.count("UNBALANCE_FACTOR") == 1:  # no unbalance acts, so nothing uses the factor on the unbalances
        text = re.sub(r"(?m)^ *@UNBALANCE_FACTOR .*\n", "", text)
    found = re.findall(r"@[A-Z_]+_NAME \{([^}]+)\}", text)
    where = {n: float(x) for n, x in re.findall(r"@NODE_NAME \{([^}]+)\} \{ @POSITION \{([^,}]+),", text)}
    nodes = {}
    for q in model.shafts:
        head = re.compile(re.escape(nm[q.name]) + r"_N\d+$")
        nodes[q.name] = [(x, n) for n, x in where.items() if head.match(n)]
    w = float(re.search(r"@OMEGA \{([^}]+)\}", text).group(1))
    return V.RotorBlocks(text, found, nodes, ratios,
                         [(a.name, nm[a.name]) for a in model.sensors if nm[a.name] in found],
                         [(a.name, nm[a.name]) for a in model.links if nm[a.name] + "_F" in found], driven, w)


def _set_parameter(blocks, name, value):
    blocks.text = re.sub(r"(?m)^(    @%s) \{[^}]*\}" % name, lambda m: "%s {%s}" % (m.group(1), value), blocks.text,
                         count=1)


def _time_blocks(model, drive, s, folder, progress, cancel):
    """Blocks of the rotors for a time run, with their speed at the start and, for a run-up on a drive, its rate."""
    rpm0 = _start_speed(model, drive, s)
    up = s["profile"] == "run-up"
    (b,), _, notes = rotor_blocks(model, drive, s, [float(s["rpm_end"]) if up else rpm0], folder, progress, cancel)
    if _tables(model):
        notes.append("the coefficients of %s are those of %g rpm in the whole run" % (
            ", ".join(l.name for l in model.links if l.table), float(s["rpm_end"]) if up else rpm0))
    b.speed0 = rpm0 * RPM
    _set_parameter(b, "OMEGA", "%s * RPM" % D._n(V._round(rpm0)))
    if up and b.driven:
        _set_parameter(b, "SPEED_RATE", "(%s - %s) * RPM / %s" % (D._n(s["rpm_end"]), D._n(rpm0), D._n(s["T_sweep"])))
    return b, notes


# ================================================================================================ decks
def _check(model, drive, s):
    if model is None and (drive is None or not drive.shafts):
        raise ValueError("nothing to analyze: the document has no rotor and no drive train")
    if s["analysis"] == "campbell":
        if not (float(s["step"]) > 0 and float(s["rpm1"]) >= float(s["rpm0"])):
            raise ValueError("give a speed range with a positive step")
        if not float(s["fmax_hz"]) > float(s["fmin_hz"]) >= 0:
            raise ValueError("give a frequency range")
    elif s["profile"] in ("run-up", "constant speed"):
        if not _imposed(model, drive):
            raise ValueError("the profile %r needs a rotor that no engine turns or a shaft with an imposed speed"
                             % s["profile"])
        if s["profile"] == "run-up" and not float(s["T_sweep"]) > 0:
            raise ValueError("give the duration of the run-up")


def _tables(model):
    return model is not None and any(l.table for l in model.links)


def input_deck(model, drive, s, name="document", cancel=None):
    """Deck of the run and its notes. The modes of a rotor whose links have coefficients against the speed need one deck
    for each speed; the deck is then that of the last speed."""
    s = dict(default_settings(), **s)
    _check(model, drive, s)
    blocks, notes = None, []
    if s["analysis"] == "campbell":
        rpms = [float(r) for r in speed_grid(float(s["rpm0"]), float(s["rpm1"]), float(s["step"]))]
        if _tables(model):
            rpms = rpms[-1:]
            notes.append("the coefficients of the links are those of %g rpm, and the deck has this speed only" %
                         rpms[0])
        if model is not None:
            (blocks,), _, more = rotor_blocks(model, drive, dict(s, compare_lateral=False), rpms[-1:], cancel=cancel)
            notes += more
        w = V.DeckWriter(drive or V.Drive(), dict(s, speeds=rpms), blocks, name)
    else:
        if model is not None:
            blocks, more = _time_blocks(model, drive, s, None, None, cancel)
            notes += more
        w = V.DeckWriter(drive or V.Drive(), s, blocks, name)
    return w.text, w.notes + notes


# ================================================================================================ jobs
def multibody_job(model: Optional[D.Model], drive: Optional[V.Drive] = None, s: Optional[dict] = None,
                  progress: Callable = None, cancel: Callable = None, folder: str = None, name: str = "") -> dict:
    """Modes over the speed (settings analysis = 'campbell') or a time run (analysis = 'time')."""
    s = dict(default_settings(), **(s or {}))
    _check(model, drive, s)
    res = dict(job="multibody", analysis=s["analysis"], name=name or (model.name if model else "drive train"),
               settings=dict(s), notes=[], warnings=[])
    t0 = time.time()
    analysis = _modes if s["analysis"] == "campbell" else _time
    analysis(model, drive or V.Drive(), s, res, progress or _noop, cancel, folder)
    res["warnings"] += [n[9:] for n in res["notes"] if n.startswith("warning: ")]
    res["notes"] = [n for n in res["notes"] if not n.startswith("warning: ")]
    res["runtime_s"] = time.time() - t0
    res["time"] = time.strftime("%Y-%m-%d %H:%M:%S")
    return res


def _modes(model, drive, s, res, progress, cancel, folder):
    rpms = [float(r) for r in speed_grid(float(s["rpm0"]), float(s["rpm1"]), float(s["step"]))]
    threads = max(1, int(s["threads"]))
    n = len(rpms) if _tables(model) else min(threads, len(rpms))
    parts = [rpms[k::n] for k in range(n)]                      # speeds of each run of the program
    blocks, lateral, notes = [None] * n, None, []
    first = 0.0
    if model is not None:
        first = 0.3 if s["compare_lateral"] else 0.05
        speeds = [p[0] for p in parts] if _tables(model) else [rpms[-1]]
        b, lateral, notes = rotor_blocks(model, drive, s, speeds, folder,
                                         lambda f, t="": progress(first * f, t), cancel)
        blocks = b if _tables(model) else b * n
    writers = [V.DeckWriter(drive, dict(s, speeds=p), b, res["name"]) for p, b in zip(parts, blocks)]
    done = [0.0] * n

    def one(k):
        def show(f, text=""):
            done[k] = f
            progress(first + (1.0 - first) * sum(done) / n, "modes at %d speeds" % len(rpms))
        sub = os.path.join(folder, "modes_%d" % (k + 1)) if folder else None
        with solver.run(writers[k].text, sub, "modes", progress=show, cancel=cancel, repeats=len(parts[k])) as r:
            t = r.table("MODES_eigenvalues")
            rows = []
            for v, hz, zeta in zip(t[t.names[0]], t["frequency_hz"], t["damping_ratio"]):
                rows.append(dict(rpm=min(parts[k], key=lambda a: abs(a - _rpm(v))), hz=float(hz), zeta=float(zeta)))
            return rows, r.notes + _warnings(r)
    with ThreadPoolExecutor(threads) as pool:
        got = list(pool.map(one, range(n)))
    rows = sorted((q for a, _ in got for q in a), key=lambda q: (q["rpm"], q["hz"]))
    for _, more in got:
        notes += [t for t in more if t not in notes]
    res.update(rpm=rpms, fmax_hz=float(s["fmax_hz"]), rows=rows, lateral_rows=lateral or [], pairs=[],
               notes=writers[0].notes + [t for t in notes if "parts turn in the analysis frame" not in t])
    if lateral is not None:
        _pair(res)


def _pair(res):
    """Pairs of the modes of the lateral model with the nearest modes of the multibody model at the same speed."""
    for rpm in res["rpm"]:
        a = [q for q in res["lateral_rows"] if q["rpm"] == rpm]
        b = [q for q in res["rows"] if q["rpm"] == rpm]
        near = sorted((abs(p["hz"] - q["hz"]), i, j) for i, p in enumerate(a) for j, q in enumerate(b))
        used_a, used_b = set(), set()
        for d, i, j in near:
            if i in used_a or j in used_b or d > PAIR_LIMIT * a[i]["hz"]:
                continue
            used_a.add(i)
            used_b.add(j)
            b[j]["lateral"] = True
            res["pairs"].append(dict(rpm=rpm, hz=b[j]["hz"], lateral_hz=a[i]["hz"], zeta=b[j]["zeta"],
                                     lateral_zeta=a[i]["zeta"]))
        res["pairs"] += [dict(rpm=rpm, hz=None, lateral_hz=p["hz"], zeta=None, lateral_zeta=p["zeta"])
                         for i, p in enumerate(a) if i not in used_a]
    d = [p for p in res["pairs"] if p["hz"] is not None]
    res["compare"] = dict(paired=len(d), unpaired=len(res["pairs"]) - len(d),
                          max_abs_df_hz=max((abs(p["hz"] - p["lateral_hz"]) for p in d), default=None),
                          max_rel_df=max((abs(p["hz"] / p["lateral_hz"] - 1.0) for p in d), default=None))


def _time(model, drive, s, res, progress, cancel, folder):
    blocks, notes, first = None, [], 0.0
    if model is not None:
        first = 0.03
        blocks, notes = _time_blocks(model, drive, s, folder, lambda f, t="": progress(first * f, t), cancel)
    w = V.DeckWriter(drive, s, blocks, res["name"])
    res.update(profile=w.profile, t_final=w.duration, dt=w.dt, output_every=w.every)

    def show(f, text=""):
        progress(first + (0.97 - first) * f, "time run %s" % text.partition(": ")[2])
    with solver.run(w.text, folder, "multibody", int(s["threads"]), show, cancel) as r:
        t = r.table("RUN")
        points = r.table("points").rows()[0] if r.has("points") else {}
        curves = r.table("RUN_curves") if r.has("RUN_curves") else None
        res["run"] = dict(steps=w.steps, wall_s=r.seconds["RUN"])
        if w.static:
            q = r.table("REST")
            res["static"] = {c.name: float(c.make(*(np.asarray(q[k], float) for k in c.columns))[-1])
                             for c in w.channels
                             if c.group in ("links", "eccentricity ratios", "contact forces", "sensors")}
        res["notes"] = w.notes + [n for n in notes + r.notes + _warnings(r) if n not in w.notes and not n.startswith(
            ("flight point ", "propeller point ", "engine point "))]             # start_lines gives these states
    _states(res, w, points)
    x = np.asarray(t["time"], float)
    ch = {c.name: np.asarray(c.make(*(np.asarray(t[k], float) for k in c.columns)), float) for c in w.channels}
    window = x >= x[-1] - float(s["end_window"]) - 1.0e-12
    end = {k: float(np.mean(v[window])) for k, v in ch.items()}
    for k, v in ch.items():
        if k.startswith("speed:") and window.sum() > 2:
            end[k + "|drift_per_s"] = float(np.polyfit(x[window], v[window], 1)[0])
    xs, values, group = thin(x, [(v,) for v in ch.values()], s["history_points"])
    res["history"] = dict(t=xs.tolist(), **{k: v[0].tolist() for k, v in zip(ch, values)})
    res.update(history_group=group, samples=len(x), end_state=end, end_window_s=float(s["end_window"]),
               units={c.name: c.unit for c in w.channels}, groups={})
    for c in w.channels:
        res["groups"].setdefault(c.group, []).append(c.name)
    bad = [c.name for c in w.channels if c.name.endswith(":status") and np.any(ch[c.name] != 0.0)]
    if bad:
        res["warnings"].append("the gas path of %s has no solution at some of the output points: the status of the "
                               "engine gives the times" % ", ".join(b.split(":")[1] for b in bad))
    if curves is not None and len(curves):
        _curves(res, blocks, curve_columns(curves, float(s["rpm_end"])))


def _curves(res, blocks, t):
    """Curves of a run-up over the speed: the largest value (max), the synchronous part (1x) and the mean (0x) of the
    displacements and forces, and the extreme eccentricities and the contact forces of the nonlinear supports."""
    names = [("sensor:%s:displacement" % a, "um", 1.0e6, n) for a, n in blocks.sensors]
    for a, n in blocks.links:
        names += [("link:%s:F" % a, "N", 1.0, "F_" + n), ("link:%s:D" % a, "um", 1.0e6, "D_" + n),
                  ("link:%s:eccentricity" % a, "-", 1.0, "E_" + n), ("link:%s:contact" % a, "N", 1.0, "N_" + n)]
    res["curves"], res["curve_units"] = dict(rpm=[_rpm(a) for a in t["speed"]]), {}
    for name, unit, factor, base in names:
        for kind in ("max", "min", "1x", "0x", "contact"):
            if "%s.%s" % (base, kind) in t:
                res["curves"]["%s|%s" % (name, kind)] = (factor * t["%s.%s" % (base, kind)]).tolist()
                res["curve_units"][name] = unit


def _states(res, w, points):
    """Operating points of the start: the trimmed propeller and the engines."""
    if w.point_trim and points:
        p = w.point_trim + "_"
        res["trim"] = dict(pitch_deg=points[p + "pitch"] / DEG, thrust=points[p + "thrust"],
                           torque=points[p + "torque"], inflow=points[p + "induced_velocity"],
                           reference_rpm=_rpm(points[p + "speed"]),
                           efficiency=points[p + "efficiency"])
    for e in w.d.engines:
        if e.name in w.point_engine:
            p, trimmed, _ = w.point_engine[e.name]
            k = [q + 1 for q in range(len(e.others) + 1)]
            q = dict(engine=e.name, fuel_kg_s=points[p + "_fuel_flow"], trimmed=trimmed,
                     spool_rpm=[_rpm(points["%s_speed_%d" % (p, i)]) for i in k],
                     torque=[points["%s_torque_%d" % (p, i)] for i in k])
            res.setdefault("start", []).append(q)
            if trimmed:
                res["trim"]["fuel_kg_s"] = q["fuel_kg_s"]


# ================================================================================================ tables and texts
def convert_result(res):
    """Result of a document of an earlier version in the form of ``multibody_job``."""
    if not res or res.get("job") != "mbdyn":
        return res
    out = dict(res, job="multibody", earlier=True)
    out["rows"] = [dict(rpm=q["rpm"], hz=q["hz"], zeta=q["zeta"], lateral=(q.get("lateral") or 0.0) >= 0.5)
                   for q in out.pop("mb_rows", [])]
    out["lateral_rows"] = out.pop("rd_rows", [])
    return out


def table(res, curves=False):
    """(header, rows): one row per mode of the two models, the time and every channel, or the curves of a run-up."""
    if curves:
        c, u = res["curves"], res["curve_units"]
        keys = [k for k in c if k != "rpm"]
        return ["rpm"] + ["%s[%s]" % (k, u[k.rpartition("|")[0]]) for k in keys], [
            list(r) for r in zip(c["rpm"], *(c[k] for k in keys))]
    if res["analysis"] == "campbell":
        rows = [[1, q["rpm"], q["hz"], q["zeta"], math.nan] for q in res["rows"]]
        rows += [[0, q["rpm"], q["hz"], q["zeta"], q["fwd_frac"]] for q in res["lateral_rows"]]
        return ["multibody(1)_or_lateral(0)", "rpm", "hz", "zeta", "forward_fraction"], rows
    h, units = res["history"], res["units"]
    keys = [k for k in h if k != "t"]
    return ["t[s]"] + ["%s[%s]" % (k, units.get(k, "")) for k in keys], [
        list(r) for r in zip(h["t"], *(h[k] for k in keys))]


def start_lines(res) -> List[str]:
    out = []
    p = res.get("trim")
    if p:
        out.append("propeller at the start: pitch %.4f deg, thrust %.2f N, torque %.2f N m at %.6g rpm" % (
            p["pitch_deg"], p["thrust"], p["torque"], p["reference_rpm"]))
    for q in res.get("start", []):
        out.append("%s at the start: fuel flow %.6g kg/s%s; %s" % (
            q["engine"], q["fuel_kg_s"], " (for the torque of the propeller)" if q["trimmed"] else "",
            ", ".join("spool %d %.6g rpm, net torque %.5g N m" % (k + 1, a, b) for k, (a, b) in
                      enumerate(zip(q["spool_rpm"], q["torque"])))))
    return out


def summary_lines(res) -> List[str]:
    out = []
    if res["analysis"] == "campbell":
        out.append("%d modes at %d speeds up to %g Hz, %.1f s" % (len(res["rows"]), len(res["rpm"]), res["fmax_hz"],
                                                                res.get("runtime_s", 0.0)))
        c = res.get("compare")
        if c and c["paired"]:
            out.append("lateral model: %d of %d modes paired, largest difference %.3g Hz (%.2g %%)" % (
                c["paired"], c["paired"] + c["unpaired"], c["max_abs_df_hz"], 100.0 * c["max_rel_df"]))
        if len(res["rpm"]) <= 3:
            for r in res["rpm"]:
                f = ["%.6g" % q["hz"] for q in res["rows"] if q["rpm"] == r]
                out.append("  %.0f rpm: %s Hz" % (r, ", ".join(f)[:300]))
    else:
        r = res.get("run", {})
        out.append("%s: %.4g s in %d steps of %.4g s, wall time %.1f s" % (
            res.get("profile"), res.get("t_final", 0.0), r.get("steps", 0), res.get("dt", 0.0),
            res.get("runtime_s", 0.0)))
        out += start_lines(res)
        end, units = res.get("end_state", {}), res.get("units", {})
        if res.get("static"):
            out.append("static equilibrium at the start:")
            out += ["   %-34s %.6g %s" % (k, v, units.get(k, "")) for k, v in sorted(res["static"].items())]
        if end:
            out.append("mean values of the last %.3g s:" % res.get("end_window_s", 1.0))
            out += ["   %-34s %.6g %s" % (k, end[k], units.get(k, "")) for k in sorted(end)
                    if "|" not in k and not k.endswith(("status", "failures", "error", " PR"))]
    out += ["note: " + n for n in res.get("notes", [])]
    out += ["warning: " + n for n in res.get("warnings", [])]
    return out
