# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""Nonlinear run-up behind the "Nonlinear run-up" command (analysis NONLINEAR_RUNUP of the program rotordyn; no
FreeCAD, no Qt).

    s = default_settings(rpm_max)                      settings of the panel (JSON-able, stored in the document)
    res = nonlinear_job(model, cases, case_name, s)    runs the run-up, on request the run-down and the checks
    hdr, rows = table(res)                             CSV / MAT table: one row per speed bin

The channels of the result are named after the objects: ``link:<name>`` (force of a link on its second point),
``nl:<name>`` (force of the nonlinear law), ``fn:`` (normal force of its contact), ``eps:`` (eccentricity ratio),
``rel:`` (relative motion of the two points), ``sensor:`` and ``disk:``. A curve has the metric after a bar:
``|max``, ``|1x``, ``|0x``, ``|min`` or ``|contact_frac``.
"""
from __future__ import annotations

import math
from typing import Callable

import numpy as np

from . import deckmodel as D
from . import solver
from .jobs import _labels, _noop, curve_columns, thin

CHANNELS = {"F": "link", "L": "nl", "N": "fn", "E": "eps", "R": "rel", "S": "sensor", "D": "disk"}
UNITS = {"link": "N", "nl": "N", "fn": "N", "eps": "-", "rel": "m", "disk": "m"}


def default_settings(rpm_max=10000.0):
    return dict(profile="run-up", rpm0=0.0, rpm1=float(rpm_max), T_hold=0.3, T_ramp=9.5, rpm_const=float(rpm_max),
                T_const=2.0, rundown=False, settle_s=1.5, dt=5.0e-5, every=4, fcut=5000.0, reduction="free",
                gravity=True, scale=1.0, orbit_rpm=[2000.0, 5000.0, 9500.0], bin_rpm=100.0, dt_half=False,
                fcut_double=False, history_points=2000)


def nonlinear_links(model):
    """[(link name, law dict)] of the links with a nonlinear law."""
    return [(l.name, l.nonlinear) for l in model.links if l.nonlinear and l.nonlinear.get("type", "off") != "off"]


def describe_law(law):
    t = law.get("type")
    if t == "sfd":
        return ("pi-film SFD R %.4g mm, L %.4g mm, c %.4g mm, mu %.4g Pa s, contact %.3g N/m (HC %.3g s/m), "
                "film limit %.3g" % (1e3 * law["R"], 1e3 * law["L"], 1e3 * law["c"], law["mu"],
                                     law.get("k_contact", 1e8), law.get("c_contact", 25.0), law.get("eps_cap", 0.98)))
    if t == "contact":
        return "rub contact c %.4g mm, k %.3g N/m, friction %.3g" % (1e3 * law["c"], law.get("k_contact", 1e8),
                                                                   law.get("friction", 0.0))
    return t


def schedules(s):
    """{run: (times [s], speeds [rpm], start of the curves [s])} of the settings."""
    if s.get("profile", "run-up") == "constant speed":
        r, T = float(s["rpm_const"]), float(s["T_const"])
        return {"up": ([0.0, T], [r, r], None)}
    r0, r1, hold, ramp = (float(s[k]) for k in ("rpm0", "rpm1", "T_hold", "T_ramp"))
    if not r1 > r0:
        raise ValueError("the run-up needs a final speed above its first speed")
    up = ([0.0, hold, hold + ramp], [r0, r0, r1], None) if hold > 0 else ([0.0, ramp], [r0, r1], None)
    out = {"up": up}
    if s.get("rundown"):                    # dwell at the top speed from the state at rest, then the mirrored ramp
        dwell = float(s.get("settle_s", 1.5))
        out["down"] = ([0.0, dwell, dwell + ramp], [r1, r1, r0], dwell) if dwell > 0 else ([0.0, ramp], [r1, r0], None)
    return out


def nonlinear_job(model: D.Model, cases: dict, case_name: str, s: dict, progress: Callable = _noop,
                  cancel: Callable = None, folder=None) -> dict:
    """Runs the settings s for one load case (cases: report 'cases' of docmodel.build_model)."""
    if case_name not in cases:
        raise ValueError("unknown unbalance case %r (cases: %s)" % (case_name, ", ".join(cases) or "none"))
    unb = list(cases[case_name])
    dt, every, fcut = float(s["dt"]), int(s["every"]), float(s["fcut"])
    sched = schedules(s)
    common = dict(unbalances=unb, scale=float(s.get("scale", 1.0)), reduction=s.get("reduction", "free"),
                  gravity=(0.0, -9.81) if s.get("gravity", True) else (0.0, 0.0), bin_rpm=float(s["bin_rpm"]))
    todo, weights = [], {}

    def add(name, run, dt_, every_, fcut_, history=1):
        t, rpm, t_from = sched[run]
        todo.append(D.nonlinear_runup(model, name, t, rpm, dt_, every_, fcut_, t_from=t_from, history_every=history,
                                      **common))
        weights[name] = t[-1] / dt_
    for run in sched:
        add(run.upper(), run, dt, every, fcut)
    if s.get("dt_half"):
        add("CHECK_DT", "up", dt / 2, 2 * every, fcut, 0)
    if s.get("fcut_double"):
        add("CHECK_FC", "up", dt, every, 2 * fcut, 0)
    label = _labels(model)
    kinds, units = _channels(model)
    laws = nonlinear_links(model)
    with solver.run(model.deck(todo), folder=folder, name="nonlinear", progress=progress, cancel=cancel,
                    weights=weights) as r:
        runs, warnings = {}, []
        for run, (t, rpm, _) in sched.items():
            name = run.upper()
            sc = _scalars(r, name)
            cur = _curves(r, name, label, max(rpm))
            hist, orbits, group = _history(r, name, label, t, rpm, dt * every, laws, s)
            peaks = {k: list(p) for k, p in ((k, _peak(cur, k)) for k in cur if k.endswith(("|1x", "|max"))) if p}
            runs[run] = dict(curves=cur, scalars=sc, peaks=peaks, orbits=orbits, history=hist, history_group=group,
                             profile=dict(t=t, rpm=rpm))
            if sc["nfail"]:
                warnings.append("%s: Newton's method did not converge in %d steps (largest residual %.3g m)"
                                % (run, sc["nfail"], sc["newton_residual_fail_max_m"]))
        warnings += [w for w in r.warnings_of(None, *r.seconds, names=label) if not w.startswith("Newton's method")]
        first = runs["up"]
        info = dict(n_full=first["scalars"]["unknowns"], n_reduced=first["scalars"]["reduced_unknowns"],
                    n_modes=first["scalars"]["modes"], fcut=fcut, reduction=common["reduction"],
                    nonlinear_links=[n for n, _ in laws], laws=[dict(l) for _, l in laws],
                    unbalances=[dict(name=u.name, U=u.U * common["scale"], phase_deg=u.phase_deg)
                                for u in model.unbalances if u.name in unb], notes=r.notes)
        res = dict(job="nonlinear", model=model.name, case_name=case_name, info=info, settings=dict(s),
                   profile=first["profile"], bin_rpm=common["bin_rpm"], rundown="down" in runs, runs=runs, units=units,
                   kinds=kinds, warnings=warnings, static=_static(r, label))
        if "down" in runs:
            a, b = first["curves"], runs["down"]["curves"]
            res["hysteresis"] = {k: dict(peak_up=_peak(a, k), peak_down=_peak(b, k),
                                         max_diff_rel_to_up_peak=_differ(b, a, k))
                                 for k in a if k.endswith(("|1x", "|max", "|min")) and k in b}
        checks = dict(energy_residual_rel={k: v["scalars"]["energy_residual_rel"] for k, v in runs.items()},
                      newton_fail_steps={k: v["scalars"]["nfail"] for k, v in runs.items()})
        for key, name, extra in (("dt_half", "CHECK_DT", dict(dt=dt)), ("fcut_double", "CHECK_FC", dict(fcut=fcut))):
            if s.get(key):
                c = _curves(r, name, label, max(sched["up"][1]))
                d = {k: _differ(first["curves"], c, k) for k in c
                     if k.startswith(("link:", "eps:")) and k.endswith(("|1x", "|max"))}
                d = {k: v for k, v in d.items() if v is not None}
                checks[key] = dict(extra, max_rel_diff=max(d.values(), default=0.0), per_curve=d,
                                   wall_s=r.seconds.get(name, 0.0))
        res["checks"] = checks
        res["runtime_s"] = r.elapsed
    return res


def _channels(model):
    kinds, units = {}, {}
    for l in model.links:
        kinds["link:" + l.name] = l.kind
        for c in ("rel", "nl", "fn", "eps") if l.nonlinear else ():
            kinds["%s:%s" % (c, l.name)] = "nonlinear"
            units["%s:%s" % (c, l.name)] = UNITS[c]
        units["link:" + l.name] = "N"
    for q in model.sensors:
        kinds["sensor:" + q.name] = "sensor"
        units["sensor:" + q.name] = {"disp": "m", "vel": "m/s", "acc": "m/s^2"}[q.quantity]
    for d in model.disks:
        kinds["disk:" + d.name], units["disk:" + d.name] = "disk", "m"
    return kinds, units


def _channel(col, label):
    """Channel of a column '<letter>:<deck name>.<metric>' of a result file, and the metric."""
    name, metric = col.rsplit(".", 1) if col[0] not in "NE" or col.endswith((".max", ".min", ".contact")) else (col, "")
    return "%s:%s" % (CHANNELS[name[0]], label[name[2:]]), metric


def _curves(r, name, label, top):
    """Curves of a run up to the speed top [rpm]."""
    t = curve_columns(r.table(name + "_curves"), top)
    out = dict(rpm_mid=[round(v / solver.RPM, 6) for v in t["speed"]])
    for c, y in t.items():
        if c[1:2] == ":":
            ch, metric = _channel(c, label)
            out["%s|%s" % (ch, "contact_frac" if metric == "contact" else metric)] = [
                None if math.isnan(v) else float(v) for v in y]
    return out


def _scalars(r, name):
    q = r.table(name + "_run").rows()[0]
    return dict(nit_max=int(q["newton_iterations_max"]), nfail=int(q["newton_failures"]),
                newton_residual_fail_max_m=q["newton_residual_max"], energy_residual_rel=q["energy_residual"],
                energy_check_exact=bool(q["energy_exact"]), nsamples=int(q["samples"]), dt=q["time_step"],
                T=q["steps"] * q["time_step"], unknowns=int(q["unknowns"]),
                reduced_unknowns=int(q["reduced_unknowns"]), modes=int(q["modes"]), wall_s=r.seconds.get(name, 0.0))


def _history(r, name, label, t, rpm, dts, laws, s, revs=3.0):
    """The channels with at most history_points samples (jobs.thin) and the number of samples of a group, and the
    relative motion of the links with a law over three revolutions about the time at which the speed passes each of the
    chosen speeds."""
    with open(r.path(name + "_history"), encoding="utf-8") as fh:
        cols = fh.readline().strip().split(",")
        a = np.loadtxt(fh, delimiter=",", ndmin=2)
    n = len(a)
    time = dts * np.arange(n)
    speed = np.interp(time, t, rpm)
    at = {"|".join(filter(None, _channel(c, label))): k for k, c in enumerate(cols) if c[1:2] == ":"}
    sets = [(1,)] + [(k, at[ch[:-1] + "z"]) if ch.endswith("|y") else (k,) for ch, k in at.items()
                     if not ch.endswith("|z")]
    x, values, group = thin(a[:, 0], [tuple(a[:, k] for k in c) for c in sets], int(s.get("history_points", 2000)))
    digits = np.vectorize(lambda v: float("%.7g" % v), otypes=[float])
    hist = dict(t=digits(x).tolist(), rpm=digits(values[0][0] / solver.RPM).tolist())
    found = {k: v for c, vs in zip(sets[1:], values[1:]) for k, v in zip(c, vs)}
    hist.update((ch, digits(found[k]).tolist()) for ch, k in at.items())
    orbits = {}
    deck_name = {v: k for k, v in label.items()}
    for rp in s.get("orbit_rpm", []) or []:
        k = int(np.argmin(np.abs(speed - rp)))
        if abs(speed[k] - rp) > max(50.0, 0.02 * rp) or not speed[k] > 0:
            continue
        nh = int(round(revs * math.pi / (speed[k] * solver.RPM) / dts))
        rows = a[max(0, k - nh):min(n, k + nh + 1)]
        for link, _ in laws:
            j = [cols.index("R:%s.%s" % (deck_name[link], c)) for c in "yz"]
            orbits.setdefault(link, {})["%g" % rp] = [rows[:, j[0]].tolist(), rows[:, j[1]].tolist()]
    return hist, orbits, group


def _static(r, label):
    if not r.has("UP_static"):
        return {}
    q = r.table("UP_static")
    e = np.asarray(q["eccentricity"], float) if "eccentricity" in q else np.full(len(q), np.nan)
    return dict(links=[label[n] for n in q["link"]], link_coords_m=[[a, b] for a, b in zip(q["y"], q["z"])],
                link_forces_N=[[a, b, c] for a, b, c in zip(q["force_y"], q["force_z"], q["contact_force"])],
                eps={label[n]: float(v) for n, v in zip(q["link"], e) if np.isfinite(v)})


def _values(cur, k):
    return np.array([np.nan if v is None else v for v in cur[k]], float)


def _peak(cur, k):
    """(speed [rpm], value) of the largest value of a curve, None without values."""
    y = _values(cur, k)
    if not np.any(np.isfinite(y)):
        return None
    i = int(np.nanargmax(y))
    return cur["rpm_mid"][i], float(y[i])


def _differ(a, b, k):
    """Largest difference of two curves relative to the largest value of the second one."""
    if k not in a or k not in b:
        return None
    x, y = _values(a, k), _values(b, k)
    n = min(len(x), len(y))
    ok = np.isfinite(x[:n]) & np.isfinite(y[:n])
    top = np.abs(y[:n][ok]).max() if ok.any() else 0.0
    return float(np.abs(x[:n][ok] - y[:n][ok]).max() / top) if top > 0 else None


def table(res):
    """(header, rows): middle of the speed bin + every curve of every run ('<run>|<channel>|<metric>')."""
    runs = res.get("runs", {})
    if not runs:
        return ["rpm_mid"], []
    first = next(iter(runs.values()))["curves"]
    rpm = first["rpm_mid"]
    hdr, cols = ["rpm_mid"], [rpm]
    for rn, r in runs.items():
        for k, v in r["curves"].items():
            if k == "rpm_mid":
                continue
            unit = res.get("units", {}).get(k.split("|")[0], "")
            hdr.append("%s|%s[%s]" % (rn, k, unit))
            cols.append([np.nan if x is None else x for x in v])
    n = len(rpm)
    return hdr, [[c[i] if i < len(c) else np.nan for c in cols] for i in range(n)]


def summary_lines(res):
    """Short text summary: static position, peaks of the 1x link forces and eccentricity ranges, checks."""
    out = []
    st = res.get("static", {})
    for ln, e in (st.get("eps") or {}).items():
        out.append("static: %s eccentricity %.3f" % (ln, e))
    for rn, r in res.get("runs", {}).items():
        sc = r["scalars"]
        out.append("%s: %d samples, %.1f s, Newton max %d it., %d failed steps, energy residual %.1e" % (
            rn, sc["nsamples"], sc["wall_s"], sc["nit_max"], sc["nfail"], sc["energy_residual_rel"]))
        pk = r.get("peaks", {})
        for k in sorted(pk):
            if k.startswith("link:") and k.endswith("|1x") and res.get("kinds", {}).get(k.split("|")[0]) in (
                    "bearing", "frame", "mount", "link", None):
                out.append("   %-22s 1x peak %.4g N at %.0f rpm" % (k[:-3], pk[k][1], pk[k][0]))
        for k, v in r["curves"].items():
            if k.startswith("eps:") and k.endswith("|max"):
                mn = np.nanmin(np.array(r["curves"][k[:-4] + "|min"], float))
                out.append("   %-22s eccentricity %.3f - %.3f" % (k[:-4], mn, np.nanmax(np.array(v, float))))
    for k, v in res.get("checks", {}).items():
        if isinstance(v, dict) and "max_rel_diff" in v:
            out.append("check %s: largest curve change %.2e of the peak" % (k, v["max_rel_diff"]))
    for w in res.get("warnings", []):
        out.append("warning: " + w)
    return out
