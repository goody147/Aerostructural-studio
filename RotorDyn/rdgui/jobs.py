# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""Analysis jobs behind the RotorDyn buttons (numpy and the program rotordyn; no FreeCAD, no Qt).

Each job takes a lateral model (``deckmodel.Model``) and plain parameters, writes the input deck, runs the program
and returns a JSON-serializable result dict. ``progress(fraction, text)`` is called now and then, and ``cancel()`` is
asked during the run. With ``folder`` the input deck and the result files stay in that folder. The task panels run these
functions in a QThread (``workers.JobThread``); the GUI test runs the same panels, so the buttons and the test share one
code path.

    campbell_job      Campbell diagram (whirl eigenvalues over a speed list), forward crossings of the 1x line,
                      critical speeds from the peaks of the unbalance response
    unbalance_job     steady unbalance response: link (bearing, frame, mount) forces, sensor and disk responses
    frf_job           frequency response to a unit force / moment at a station, response at stations / sensors
    modes_job         complex modes at one speed with shapes (for the mode-shape animation)
    export_result     .json / .csv / .mat
"""
from __future__ import annotations

import csv
import json
import math
import time
from typing import Callable, Dict, List, Optional, Sequence

import numpy as np

from . import deckmodel as D
from . import solver
from .solver import RPM, Cancelled  # noqa: F401  (the panels take Cancelled from here)

TWO_PI = 2.0 * math.pi


def _noop(*a, **k):
    return False


def speed_grid(rpm0: float, rpm1: float, step: float) -> np.ndarray:
    """rpm0, rpm0 + step, ..., up to rpm1 inclusive (as np.arange(rpm0, rpm1 + 1, step) for integer steps)."""
    n = int(math.floor((rpm1 - rpm0) / step + 1e-9)) + 1
    return rpm0 + step * np.arange(n, dtype=float)


def _cplx(a):
    a = np.asarray(a)
    return dict(re=np.real(a).tolist(), im=np.imag(a).tolist())


def _rpm(v) -> float:
    """Speed of a result file in rpm; the speeds of the deck come back without the roundoff of the unit factor."""
    return round(float(v) / RPM, 6)


# ============================================================================================ outputs
def output_names(model: D.Model, links=True, disks=True, sensors=True, moments=False) -> List[str]:
    """Outputs of a response with the labels of the model: 'F:<link>', 'M:<link>' (links with a tilt stiffness),
    'D:<disk>' (disks on shafts that turn), 'S:<sensor>'."""
    out = ["F:" + l.name for l in model.links] if links else []
    if disks:
        out += ["D:" + d.name for d in model.disks if model.body(d.at.body).speed_ratio != 0.0]
    if sensors:
        out += ["S:" + s.name for s in model.sensors]
    if moments:
        out += ["M:" + l.name for l in model.links if l.tilt]
    return out


def output_unit(model: D.Model, name: str) -> str:
    if name[0] == "S":
        q = next(s.quantity for s in model.sensors if s.name == name[2:])
        return {"disp": "m", "vel": "m/s", "acc": "m/s^2"}[q]
    return {"F": "N", "M": "N m"}.get(name[0], "m")


def _output_kind(model: D.Model, name: str) -> str:
    if name[0] in "FM":
        return model.link(name[2:]).kind
    return dict(D="disp", X="disp", S="sensor")[name[0]]


def curve_columns(t: solver.Table, top: float) -> Dict[str, np.ndarray]:
    """Columns of a table of curves over the speed of a run whose highest speed is top [rpm]. The program puts the
    samples at a speed that is the edge of two bins into the upper one. At the end of a run-up they are in a bin of
    their own, and here they join the bin below."""
    out = {c: np.array(t[c], float) for c in t.names}
    if len(t) > 1 and out["speed_from"][-1] >= top * solver.RPM * (1.0 - 1.0e-6):
        for c, y in out.items():
            if not c.startswith("speed"):
                y[-2] = (np.fmin if c.endswith(".min") else np.fmax)(y[-2], y[-1])
            out[c] = y[:-1]
    return out


def thin(t, channels, points: int):
    """Long histories with at most `points` samples -> (times, channels, n).

    channels: tuples of the arrays that belong together, (v,) or the components (y, z). Of each n successive samples two
    are taken, in their order: those with the smallest and the largest value, for two components with the smallest and
    the largest magnitude. The amplitude of an oscillation is then right at any ratio of its period to the distance of
    the samples. The two samples are given at one and three quarters of the time of their group. The first and the last
    sample stay. n = 1: all samples."""
    t = np.asarray(t, float)
    if len(t) <= max(int(points), 4):
        return t, [tuple(np.asarray(v, float) for v in c) for c in channels], 1
    n = int(math.ceil(2.0 * len(t) / max(int(points), 4)))
    i = np.arange(0, len(t), n)
    size = np.minimum(i + n, len(t)) - i

    def both(a, b):
        k = np.column_stack([a, b]).ravel()
        k[0], k[-1] = 0, len(t) - 1
        return k
    out = []
    for c in channels:
        a = np.asarray(c[0], float) if len(c) == 1 else np.hypot(*(np.asarray(v, float) for v in c))
        end = [math.nan] * (len(i) * n - len(a))
        a = np.append(a, end).reshape(len(i), n)
        lo, hi = np.where(np.isnan(a), np.inf, a).argmin(1), np.where(np.isnan(a), -np.inf, a).argmax(1)
        k = both(i + np.minimum(lo, hi), i + np.minimum(np.maximum(lo, hi), size - 1))
        out.append(tuple(np.asarray(v, float)[k] for v in c))
    return t[both(i + size // 4, i + 3 * size // 4)], out, n


def component(t: solver.Table, col: str, comp: str):
    """Component of an output of a response file: 'y', 'z' (complex), 'fwd', 'bwd' (complex circular components),
    'major', 'minor' (semi-axes of the orbit)."""
    if comp in ("major", "minor"):
        return t["%s.%s" % (col, comp)]
    y, z = (t["%s.%s_re" % (col, a)] + 1j * t["%s.%s_im" % (col, a)] for a in "yz")
    return {"y": y, "z": z, "fwd": 0.5 * (y + 1j * z), "bwd": 0.5 * (y - 1j * z)}[comp]


def find_peaks(x, y, prominence: float = 0.05) -> List[tuple]:
    """Local maxima of |y| that stand out by at least prominence times the largest |y| -> [(x, |y|)]. A maximum
    stands out by its height above the higher one of two minima: the lowest values between it and the next higher
    value (or the end) on each side."""
    a = np.abs(np.asarray(y))
    top = float(a.max()) if len(a) else 0.0
    out, i, n = [], 1, len(a)
    while i < n - 1 and top > 0.0:
        j = i
        while j < n - 1 and a[j + 1] == a[i]:
            j += 1
        if a[i - 1] < a[i] and j < n - 1 and a[j + 1] < a[i]:
            k = (i + j) // 2
            low = []
            for side in (a[k::-1], a[k:]):
                higher = np.nonzero(side > a[k])[0]
                low.append(side[:higher[0]].min() if len(higher) else side.min())
            if a[k] - max(low) >= prominence * top:
                out.append((float(x[k]), float(a[k])))
        i = j + 1
    return out


# ============================================================================================ Campbell
def campbell_job(model: D.Model, rpm0: float = 0.0, rpm1: float = None, step: float = 250.0, nmodes: int = 24,
                 fmax_hz: float = 300.0, crossings: bool = True, refine: bool = True, peaks: Optional[dict] = None,
                 min_fwd: float = 0.5, progress: Callable = _noop, cancel: Callable = None, folder: str = None) -> dict:
    """Campbell diagram + forward crossings + critical speeds from the peaks of the response.

    min_fwd: crossings are given for the modes with a forward fraction above this value
    peaks: None (skip) or dict(rpm0, rpm1, step, comp='major', sensors=False, prominence=0.05, cluster_rpm=150,
           refine=False): speeds of the search, component, outputs with or without the sensors, smallest prominence,
           the distance within which peaks belong to one critical speed, and the refinement of the peaks between two
           speeds. One case per unbalance."""
    rpm1 = model.rpm_max if rpm1 is None else rpm1
    rpms = speed_grid(rpm0, rpm1, step)
    todo = [D.campbell(model, "WHIRL", rpms, nmodes, float(fmax_hz), orders=[1.0] if crossings else (), refine=refine,
                       min_fwd=min_fwd)]
    p = dict(rpm0=200.0, rpm1=rpm1, step=10.0, comp="major", sensors=False, prominence=0.05, cluster_rpm=150.0,
             refine=False)
    weights = {"WHIRL": 4.0 * len(rpms)}
    if peaks:
        p.update(peaks)
        grid = speed_grid(p["rpm0"], p["rpm1"], p["step"])
        cases = {u.name: [u.name] for u in model.unbalances}
        todo.append(D.critical_speeds(model, "CRITICAL", grid, cases, output_names(model, sensors=p["sensors"]),
                                      p["comp"], p["prominence"], p["cluster_rpm"], refine=p["refine"]))
        weights["CRITICAL"] = 0.2 * len(grid) * len(cases)
    with solver.run(model.deck(todo), folder, "campbell", solver.default_threads(), progress, cancel, weights) as r:
        t = r.table("WHIRL_campbell")
        rpm = np.asarray(t["speed"]) / RPM
        i = np.abs(rpm[:, None] - rpms[None, :]).argmin(1) if len(t) else np.zeros(0, int)
        rpm = rpms[i]
        rows = [dict(rpm=float(a), hz=float(b), zeta=float(c), whirl=int(d), fwd_frac=float(e)) for a, b, c, d, e in
                zip(rpm, t["frequency_hz"], t["damping_ratio"], t["whirl"], t["forward_fraction"])]
        branches = {}
        for q, b in zip(rows, t["branch"]):
            br = branches.setdefault(int(b), dict(rpm=[], hz=[], zeta=[], fwd_frac=[]))
            for key in br:
                br[key].append(q[key])
        res = dict(job="campbell", model=model.name, rpm=rpms.tolist(), fmax_hz=float(fmax_hz), nmodes=nmodes,
                   rows=rows, branches=[branches[b] for b in sorted(branches)], crossings=[], critical=None,
                   unknowns=model.unknowns, notes=r.notes_of("WHIRL"),
                   warnings=r.warnings_of(None, "WHIRL", "CRITICAL", names=_labels(model)))
        if crossings:
            c = r.table("WHIRL_crossings")
            res["crossings"] = [dict(rpm=_rpm(s), hz=float(f), fwd_frac=float(w), order=float(o)) for o, s, f, w in
                                zip(c["order"], c["speed"], c["frequency_hz"], c["forward_fraction"])]
        if peaks:
            label = _labels(model)
            crit = r.table("CRITICAL_critical_speeds")
            pk = {u: {} for u in cases}
            mx = {u: {} for u in cases}
            for q in r.table("CRITICAL_maxima").rows():
                mx[label[q["case"]]][_label(label, q["output"])] = q["maximum"]
                pk[label[q["case"]]][_label(label, q["output"])] = []
            at, height = ("refined_speed", "refined_amplitude") if p["refine"] else ("speed", "amplitude")
            for q in r.table("CRITICAL_peaks").rows():
                pk[label[q["case"]]][_label(label, q["output"])].append((_rpm(q[at]), q[height]))
            res["critical"] = dict(critical_rpm=[_rpm(v) for v in crit["critical_speed"]], peaks=pk, max=mx,
                                   ranges=[[_rpm(a), _rpm(b)] for a, b in zip(crit["lowest"], crit["highest"])],
                                   comp=p["comp"], settings=p)
        res["runtime_s"] = r.elapsed
    return res


def _labels(model, extra=()):
    """Label of every deck name."""
    nm = model.names()
    nm.update(D._deck_names([s.name for s in extra], set(nm.values())))
    return {v: k for k, v in nm.items()}


def _label(labels, output):
    return output[:2] + labels[output[2:]]


# ============================================================================================ unbalance response
def unbalance_job(model: D.Model, rpm0: float = 200.0, rpm1: float = None, step: float = 10.0,
                  cases: Optional[Dict[str, Sequence[str]]] = None, comp: str = "major",
                  links: bool = True, disks: bool = True, sensors: bool = True, moments: bool = False,
                  prominence: float = 0.05, refine: bool = False, progress: Callable = _noop,
                  cancel: Callable = None, folder: str = None) -> dict:
    """Steady synchronous unbalance response over a speed grid.

    cases: {case name: [unbalance names]} (default: one case per unbalance).  For every case and output
    ('F:<link>', 'M:<link>' tilt moments if moments=True, 'D:<disk>', 'S:<sensor>') the amplitude |comp| and the
    phase of the y component over the speed grid, the maximum and the response peaks are returned. The unbalances of
    one case must turn at one speed. refine: speeds at the peaks are added to the grid, also at those between two of
    its speeds. The program finds them for each case; a second run then gives all cases at all speeds."""
    rpm1 = model.rpm_max if rpm1 is None else rpm1
    rpms = speed_grid(rpm0, rpm1, step)
    if cases is None:
        cases = {u.name: [u.name] for u in model.unbalances}
    outs = output_names(model, links, disks, sensors, moments)
    for cn, unb in cases.items():
        ratios = {abs(model.body(u.at.body).speed_ratio) for u in model.unbalances if u.name in unb}
        if len(ratios) > 1:
            raise ValueError("the unbalances of the case %r are on rotors with different speeds: their forces have "
                             "different frequencies, so give the rotors a case each" % cn)
    names = {cn: "CASE_%d" % (k + 1) for k, cn in enumerate(cases)}
    res = dict(job="unbalance", model=model.name, rpm=rpms.tolist(), comp=comp, refine=bool(refine),
               cases={}, max={}, peaks={}, units={o: output_unit(model, o) for o in outs},
               kinds={o: _output_kind(model, o) for o in outs}, case_def={k: list(v) for k, v in cases.items()},
               warnings=[], runtime_s=0.0)
    deck_name = model.names()

    def tables(speeds, refined, first, last):
        todo = [D.unbalance_response(model, names[cn], speeds, unb, outs, refined) for cn, unb in cases.items()]
        with solver.run(model.deck(todo), folder, "unbalance", solver.default_threads(),
                        lambda f, t="": progress(first + (last - first) * f, t), cancel) as r:
            res["runtime_s"] += r.elapsed
            said = [("", r.warnings_of(None, names=_labels(model)))]
            said += [("case %s: " % cn if len(cases) > 1 else "", r.warnings_of(n, names=_labels(model)))
                     for cn, n in names.items()]
            new = [a + w for a, texts in said for w in texts]
            res["warnings"] += [w for w in new if w not in res["warnings"]]
            return {cn: r.table(n) for cn, n in names.items()}
    got = tables(rpms, refine, 0.0, 0.5 if refine and len(cases) > 1 else 1.0)
    if refine:
        own = [{_rpm(v) for v in t["speed"]} for t in got.values()]
        res["rpm"] = sorted(set().union(*own))
        if any(len(v) < len(res["rpm"]) for v in own):
            got = tables(res["rpm"], False, 0.5, 1.0)
    for cn, t in got.items():
        res["cases"][cn], res["max"][cn], res["peaks"][cn] = {}, {}, {}
        for o in outs:
            col = o[:2] + deck_name[o[2:]]
            amp = np.abs(component(t, col, comp))
            res["cases"][cn][o] = dict(amp=amp.tolist(),
                                       phase_deg=np.degrees(np.angle(component(t, col, "y"))).tolist())
            res["max"][cn][o] = float(amp.max())
            res["peaks"][cn][o] = find_peaks(res["rpm"], amp, prominence)
    return res


# ============================================================================================ frequency response
def frf_job(model: D.Model, f0: float = 1.0, f1: float = 300.0, n: int = 600, spacing: str = "lin",
            at: Optional[dict] = None, direction: str = "y", rpm: float = 0.0,
            stations: Optional[Sequence[dict]] = None, sensors: bool = True, links: bool = False,
            comp: str = "y", progress: Callable = _noop, cancel: Callable = None, folder: str = None) -> dict:
    """Frequency response to a unit force (y, z, fwd, bwd) or moment (my, mz) at ``at`` = dict(body, x) with the
    rotor at ``rpm``.  Outputs: displacement of every station in ``stations`` (dict(body, x[, name])), the sensors
    (their own quantity) and optionally the link forces; complex values of component ``comp``."""
    freqs = np.geomspace(f0, f1, n) if spacing == "log" else np.linspace(f0, f1, n)
    ref = D.Ref(at["body"], at.get("x"))
    extra, shown = [], {}
    for st in stations or []:
        q = D.Ref(st["body"], st.get("x"))
        nm = "X:" + (st.get("name") or ("%s@%.4g" % (q.body, q.x) if q.x is not None else q.body))
        extra.append(D.Sensor(nm, q))
        shown[nm] = "S:" + nm
    outs = {o: o for o in output_names(model, links, False, sensors)}
    outs.update(shown)
    nodes = {} if ref.x is None else {ref.body: [ref.x]}
    todo = [D.frequency_response(model, "FRF", freqs, ref, direction, rpm, list(outs.values()), extra)]
    unit = "/N" if direction in ("y", "z", "fwd", "bwd") else "/(N m)"
    res = dict(job="frf", model=model.name, freq_hz=freqs.tolist(), rpm=float(rpm), at=dict(body=ref.body, x=ref.x),
               direction=direction, comp=comp, outputs={}, units={o: output_unit(model, o) + unit for o in outs})
    with solver.run(model.deck(todo, extra, nodes), folder, "frequency", solver.default_threads(), progress,
                    cancel) as r:
        t = r.table("FRF")
        deck_name = {v: k for k, v in _labels(model, extra).items()}
        for o, name in outs.items():
            y = component(t, name[:2] + deck_name[name[2:]], comp)
            res["outputs"][o] = dict(_cplx(y), amp=np.abs(y).tolist(), phase_deg=np.degrees(np.angle(y)).tolist(),
                                     peaks=find_peaks(freqs, y, 0.05))
        res["warnings"] = r.warnings_of(None, "FRF", names=_labels(model, extra))
        res["runtime_s"] = r.elapsed
    return res


# ============================================================================================ modes
def modes_job(model: D.Model, rpm: float = 0.0, nmodes: int = 12, fmax_hz: float = None,
              progress: Callable = _noop, cancel: Callable = None, folder: str = None, hz: float = None) -> dict:
    """Complex modes at one speed with normalized shapes per body (for the animation) and energy shares. With hz, more
    modes than nmodes are computed if this frequency lies above them."""
    while True:
        res = _modes(model, rpm, nmodes, fmax_hz, progress, cancel, folder)
        if hz is None or len(res["modes"]) < nmodes or nmodes >= 400 or res["modes"][-1]["hz"] > hz * (1.0 + 1e-6):
            return res
        nmodes *= 2


def _modes(model, rpm, nmodes, fmax_hz, progress, cancel, folder):
    label = _labels(model)
    out = []
    with solver.run(model.deck([D.mode_shapes(model, "MODES", rpm, nmodes, fmax_hz)]), folder, "modes",
                    progress=progress, cancel=cancel) as r:
        t, sh = r.table("MODES_modes"), r.table("MODES_shapes")
        mode, body = np.asarray(sh["mode"], int), np.array(sh["body"]) if len(sh) else np.zeros(0, str)
        for q in t.rows():
            at = mode == int(q["mode"])
            shape = {}
            for b in dict.fromkeys(body[at]):
                k = np.nonzero(at & (body == b))[0]
                shape[label[b]] = dict(x=sh["x"][k].tolist(), **{a: dict(
                    re=sh["%s_re" % a][k].tolist(), im=sh["%s_im" % a][k].tolist()) for a in "yz"})
            out.append(dict(hz=q["frequency_hz"], zeta=q["damping_ratio"], fwd_frac=q["forward_fraction"],
                            whirl=int(q["whirl"]), shape=shape, se_beams=q["strain_shafts"],
                            kin_role={k[13:].lower(): v for k, v in q.items() if k.startswith("kinetic_role.")},
                            se={label[k[7:]]: v for k, v in q.items() if k.startswith("strain.")}))
        elapsed, notes, warnings = r.elapsed, r.notes_of("MODES"), r.warnings_of(None, "MODES", names=label)
    bodies = model.shafts + model.points
    return dict(job="modes", model=model.name, rpm=float(rpm), modes=out, runtime_s=elapsed, notes=notes,
                warnings=warnings, body_role={b.name: b.role for b in bodies},
                body_spin={b.name: b.speed_ratio for b in bodies})


# ============================================================================================ export
def _jsonable(o):
    if isinstance(o, dict):
        return {str(k): _jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_jsonable(v) for v in o]
    if isinstance(o, np.ndarray):
        return _jsonable(o.tolist())
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, complex):
        return [o.real, o.imag]
    if isinstance(o, float) and not math.isfinite(o):
        return str(o)
    return o


def table(result: dict):
    """Main table of a result: (header, rows) for CSV."""
    job = result.get("job")
    if job == "campbell":
        hdr = ["rpm", "hz", "zeta", "whirl", "fwd_frac"]
        return hdr, [[r[k] for k in hdr] for r in result["rows"]]
    if job == "unbalance":
        hdr, cols = ["rpm"], [result["rpm"]]
        for cn, d in result["cases"].items():
            for on, v in d.items():
                hdr.append("%s|%s|amp[%s]" % (cn, on, result["units"].get(on, "")))
                cols.append(v["amp"])
                hdr.append("%s|%s|phase_deg" % (cn, on))
                cols.append(v["phase_deg"])
        return hdr, [list(r) for r in zip(*cols)]
    if job == "frf":
        hdr, cols = ["freq_hz"], [result["freq_hz"]]
        for on, v in result["outputs"].items():
            hdr += ["%s|re" % on, "%s|im" % on, "%s|amp[%s]" % (on, result["units"].get(on, "")), "%s|phase_deg" % on]
            cols += [v["re"], v["im"], v["amp"], v["phase_deg"]]
        return hdr, [list(r) for r in zip(*cols)]
    if job == "nonlinear":                       # curves over the speed
        from .nljobs import table as nl_table
        return nl_table(result)
    if job in ("multibody", "mbdyn"):            # modes or time histories; mbdyn: documents of earlier versions
        from .mbjobs import convert_result, table as mb_table
        return mb_table(convert_result(result))
    if job == "thermal_bow":
        from .thermalcase import table as th_table
        return th_table(result)
    if job == "modes":
        hdr = ["mode", "hz", "zeta", "fwd_frac", "whirl"]
        return hdr, [[k + 1, m["hz"], m["zeta"], m["fwd_frac"], m["whirl"]] for k, m in enumerate(result["modes"])]
    raise ValueError("unknown job %r" % job)


def _mat_safe(name):
    out = "".join(c if c.isalnum() else "_" for c in name)
    if not out or not out[0].isalpha():
        out = "v_" + out
    return out[:63]


def export_result(result: dict, path: str, main=None) -> str:
    """Write a result as .json (complete), .csv (main table) or .mat (main table columns + JSON text). main: another
    table (header, rows) in place of the main one."""
    low = path.lower()
    main = main or (None if low.endswith(".json") else table(result))
    if low.endswith(".json"):
        with open(path, "w", encoding="utf-8") as fh:
            json.dump(_jsonable(result), fh, indent=1)
    elif low.endswith(".csv"):
        hdr, rows = main
        with open(path, "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(hdr)
            w.writerows(rows)
    elif low.endswith(".mat"):
        import scipy.io as sio
        hdr, rows = main
        arr = np.array(rows, dtype=float) if rows else np.zeros((0, len(hdr)))
        d = {"job": result.get("job", ""), "columns": np.array(hdr, dtype=object), "data": arr,
             "result_json": json.dumps(_jsonable(result))}
        for k, h in enumerate(hdr):
            d[_mat_safe(h)] = arr[:, k] if len(arr) else np.zeros(0)
        sio.savemat(path, d, long_field_names=True)
    else:
        raise ValueError("export: use .json, .csv or .mat")
    return path
