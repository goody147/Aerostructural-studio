# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""Thermal bow of a rotor at rest after shutdown: the case, its input deck for the program rotordyn (analysis
THERMAL_STUDY) and its result (no FreeCAD, no Qt).

    case = default_case("ROT")                          thermal case: a dict of plain values
    case["regions"].append(default_region("sealed_annulus", name="HPC", x0=0.1, x1=0.4, casing_d=0.30))
    case["state"]["table"] = [[0.0, 300.0], [0.6, 500.0]]    metal temperature at shutdown along the rotor [m, deg C]
    res = thermal_job(model, case)                      runs the study on a lateral model (deckmodel.Model)

The distribution of the film coefficient around the circumference sets the bow. Inside a casing it is not known which
of two flow forms is present, so the program runs both, and for each of them the recommended values of the uncertain
inputs, every input at the two ends of its range, and the two combinations of ends that lower and raise the bow. The
result is the range of the bow over all these runs. The manual of the program describes the films, the inputs and
their ranges (section THERMAL_STUDY).

Lengths of the case are in m, temperatures in deg C and times in s; the result has the bow in um (keys that end in
_um) and the equivalent unbalance in g mm.
"""
from __future__ import annotations

import copy
import math
from typing import Callable, Dict, List, Optional

import numpy as np

from . import deckmodel as D
from . import solver
from .deckmodel import _deck_names, _fill, _n
from .outline import Outline

SCHEMA = "rdstudio-thermal/1"
SITUATIONS = ("still_air", "sealed_annulus", "open_gas_path")
FLOW_FORMS = ("both", "cellular", "stagnant_cap")
# flow form: name in the deck and in the result files, text
FORMS = {"cellular": ("CELLULAR", "cellular flow in the top sector"),
         "stagnant_cap": ("STAGNANT_CAP", "upper estimate (stagnant-cap distribution)"),
         "gas_node": ("GAS_NODE", "annulus with one gas node"),
         "still_air": ("STILL_AIR", "rotor in still air")}
# uncertain input: name in the deck and in the result files, text
INPUTS = {"h1h0": ("FIRST_HARMONIC", "film asymmetry h1/h0"),
          "o1": ("DEPOSIT_HARMONIC", "deposit on the casing o1"),
          "ext_h1h0": ("AMBIENT_FIRST_HARMONIC", "uneven outer loss of the casing"),
          "eps": ("EMISSIVITY", "emissivity (rotor, casing)"),
          "conv_scale": ("SCALE", "mean convection scale"),
          "h_amb": ("AMBIENT_COEFFICIENT", "casing loss to the surroundings"),
          "casing_ratio": ("CASING_RATIO", "casing temperature at shutdown"),
          "draft": ("DRAFT", "draft share (open gas path)"),
          "draft_gain": ("DRAFT_GAIN", "draft coefficient factor"),
          "eps_cavity": ("CAVITY_EMISSIVITY", "cavity emissivity")}
RUNS = {"centre": "CENTER", "oat": "ONE_AT_A_TIME", "oat+corners": "CORNERS"}
CLASSES = {"steel": "STEEL", "in718": "IN718", "ti64": "TI64", "aluminium": "ALUMINUM", "aluminum": "ALUMINUM"}
PROPERTIES = {"k": "CONDUCTIVITY", "rho": "DENSITY", "cp": "SPECIFIC_HEAT", "alpha": "EXPANSION", "E": "YOUNG_MODULUS",
              "eps": "EMISSIVITY"}
UPPER_LABEL = "upper end of the range"

WARN_CASED = ("Rotor inside a casing: the result is a range. Design against the upper estimate (stagnant-cap "
              "distribution). The top-bottom difference measured on the one sealed rig is approximately 2.4 times that "
              "of the cellular form, for a reason that is not known.")
WARN_OPEN = ("Open gas path: the draft model comes from one rig with one open end. The mass flow is not computed and "
             "blade rows are not modeled.")


# ================================================================================================ case
def default_settings() -> dict:
    return dict(level=1, t_end=3 * 3600.0, dt=30.0, out_every=2, h=0.006, mesh="auto", picard=2,
                band_runs="oat+corners",            # key of RUNS
                lhs=0, seed=20261208,               # samples of the Latin hypercube (0: none) and their seed
                restart_time=None,                  # s after shutdown; None: time of the largest bow of all runs
                runup=True, rpm0=0.0, rpm1=None, rpm_step=100.0,
                radius_ratio=1.5, max_aspect=0.5,   # core radii of a rotor whose beam model has no disks of its profile
                workers=1)                          # runs computed at the same time


def default_region(situation="sealed_annulus", **kw) -> dict:
    """Film region on a length of the rotor. None: automatic or recommended value."""
    if situation not in SITUATIONS:
        raise ValueError("situation must be one of %s" % (SITUATIONS,))
    r = dict(name="region", x0=None, x1=None, situation=situation,
             rotor_d=None,                          # diameter of the correlations (None: largest outer diameter)
             casing_d=None,                         # inner diameter of the casing
             flow_form="both",
             h1h0=None,                             # None: recommended value and range; a number has no range
             o1=1.0, eps_rotor=None, eps_casing=0.8,
             casing_wall=0.003, casing_k=15.0, casing_rho_c=4.0e6, casing_capacity_factor=1.0, casing_C=None,
             T_casing=None, casing_ratio=0.8,       # casing temperature at shutdown, or its ratio of the rotor excess
             h_amb=10.0, casing_still_air=True, ext_h1h0=-0.37,
             end_faces=None,                        # dict(eps, U[, length, C]) of a sealed annulus
             draft=0.93 if situation == "open_gas_path" else 0.0, draft_gain=1.5,
             conv_scale=1.0, correlation="kuehn_goldstein",
             network="ring", ratio=1.4,             # 'ring' or 'gas_node'; ratio: bottom to top of the 'gas_node' form
             bands={})                              # {input: [low, high]} in place of the recommended ranges
    r.update(kw)
    return r


def default_cavity(**kw) -> dict:
    c = dict(name="cavity", x0=None, x1=None, eps=0.5)
    c.update(kw)
    return c


def default_case(body: Optional[str] = None) -> dict:
    return dict(schema=SCHEMA, body=body, regions=[], cavities=[], state=dict(table=[], T_amb=20.0),
                materials={},          # {structural material: class, or dict(class, k, rho, cp, alpha, E, eps)}
                clearances=[],         # [[x, radial clearance, name], ...]
                core_radius=None,      # [[x0, x1, radius], ...]; None: from the profile of the shaft
                settings=default_settings())


def normalise(case: dict) -> dict:
    """Case with every key that it lacks taken from the defaults (stored and hand-written cases stay valid)."""
    c = default_case()
    for k, v in case.items():
        if k in ("settings", "state"):
            c[k].update(v or {})
        else:
            c[k] = copy.deepcopy(v)
    if c.get("schema") != SCHEMA:
        raise ValueError("thermal case: unknown schema %r (expected %s)" % (c.get("schema"), SCHEMA))
    c["regions"] = [default_region(r.get("situation", "sealed_annulus"),
                                   **{k: v for k, v in r.items() if k != "situation"}) for r in c["regions"]]
    c["cavities"] = [default_cavity(**r) for r in c["cavities"]]
    return c


# ================================================================================================ input deck
def _span(r) -> List[str]:
    out = []
    if r["x0"] is not None or r["x1"] is not None:
        out.append("@SPAN {%s, %s}" % (_n(-1e30 if r["x0"] is None else r["x0"]),
                                       _n(1e30 if r["x1"] is None else r["x1"])))
    if r.get("r_min") is not None or r.get("r_max") is not None:
        out.append("@RADII {%s, %s}" % (_n(-1e30 if r.get("r_min") is None else r["r_min"]),
                                        _n(1e30 if r.get("r_max") is None else r["r_max"])))
    return out


def _region(r) -> List[str]:
    sit = r["situation"]
    t = ["@SITUATION {%s}" % sit.upper()] + _span(r)
    if r["rotor_d"]:
        t.append("@ROTOR_DIAMETER {%s}" % _n(r["rotor_d"]))
    if r["eps_rotor"] is not None:
        t.append("@ROTOR_EMISSIVITY {%s}" % _n(r["eps_rotor"]))
    if r["h1h0"] is not None:
        t.append("@FIRST_HARMONIC {%s}" % _n(r["h1h0"]))
    t.append("@SCALE {%s}" % _n(r["conv_scale"]))
    if sit == "still_air":
        t.append("@CORRELATION {%s}" % r["correlation"].upper())
    else:
        if not r["casing_d"]:
            raise ValueError("film region %s: the casing diameter is required" % r["name"])
        t += ["@CASING_DIAMETER {%s}" % _n(r["casing_d"]), "@FLOW_FORM {%s}" % r["flow_form"].upper(),
              "@NETWORK {%s}" % r["network"].upper(), "@DEPOSIT_HARMONIC {%s}" % _n(r["o1"]),
              "@CASING_EMISSIVITY {%s}" % _n(r["eps_casing"]), "@CASING_WALL {%s}" % _n(r["casing_wall"]),
              "@CASING_CONDUCTIVITY {%s}" % _n(r["casing_k"]), "@CASING_HEAT_CAPACITY {%s}" % _n(r["casing_rho_c"]),
              "@CASING_CAPACITY_FACTOR {%s}" % _n(r["casing_capacity_factor"])]
        if r["casing_C"] is not None:
            t.append("@CASING_CAPACITY {%s}" % _n(r["casing_C"]))
        t.append("@CASING_RATIO {%s}" % _n(r["casing_ratio"]) if r["T_casing"] is None else
                 "@CASING_TEMPERATURE {%s}" % _n(r["T_casing"]))
        t += ["@AMBIENT_COEFFICIENT {%s}" % _n(r["h_amb"]),
              "@CASING_STILL_AIR {%s}" % ("YES" if r["casing_still_air"] else "NO"),
              "@AMBIENT_FIRST_HARMONIC {%s}" % _n(r["ext_h1h0"])]
        if r["network"] == "gas_node":
            t.append("@RATIO {%s}" % _n(r["ratio"]))
        if sit == "open_gas_path":
            t += ["@DRAFT {%s}" % _n(r["draft"]), "@DRAFT_GAIN {%s}" % _n(r["draft_gain"])]
        f = r["end_faces"]
        if f and sit == "sealed_annulus":
            v = [f.get("eps", 0.9), f.get("U", 5.0)]
            if f.get("length") or f.get("C"):
                v.append(f.get("length") or 0.0)
            if f.get("C"):
                v.append(f["C"])
            t.append("@END_FACES {%s}" % ", ".join(_n(a) for a in v))
    for k, v in (r["bands"] or {}).items():
        if k not in INPUTS:
            raise ValueError("film region %s: unknown input %r of a range (inputs: %s)" % (r["name"], k,
                                                                                          " ".join(INPUTS)))
        t.append("@RANGE {%s, %s, %s}" % (INPUTS[k][0], _n(v[0]), _n(v[1])))
    return t


def _property(v) -> str:
    """A number, or a table [(T, value), ...] as pairs."""
    return _n(v) if isinstance(v, (int, float)) else ", ".join("%s, %s" % (_n(a), _n(b)) for a, b in v)


def _materials(case, model) -> List[str]:
    names = _deck_names(list(model.materials))
    out = []
    for m, given in case["materials"].items():
        if m not in names:
            raise ValueError("thermal materials: the model has no material %r (materials: %s)" % (
                m, ", ".join(model.materials)))
        given = {"class": given} if isinstance(given, str) else dict(given)
        cls = given.pop("class", None)
        if cls is not None and cls not in CLASSES:
            raise ValueError("thermal materials: unknown class %r of %r (classes: %s)" % (cls, m, ", ".join(
                c for c in CLASSES if c != "aluminum")))
        t = ["@CLASS {%s}" % (CLASSES[cls] if cls else "AUTO")]
        t += ["@%s {%s}" % (PROPERTIES[k], _property(v)) for k, v in given.items() if v is not None]
        out.append("    @THERMAL_MATERIAL_NAME {%s} { %s }" % (names[m], _fill(t, " ", 8, 100)))
    return ["@THERMAL_MATERIAL_DEFINITION {"] + out + ["}"] if out else []


def speeds(case, model) -> List[float]:
    """Speeds [rpm] of the run-up of the bowed rotor."""
    st = case["settings"]
    if not st["runup"]:
        return []
    a, b, step = float(st["rpm0"] or 0.0), float(st["rpm1"] or model.rpm_max), float(st["rpm_step"] or 100.0)
    r = [a + step * k for k in range(int(math.floor((b - a) / step + 1e-9)) + 1)]
    return [v for v in r if v > 0.0]


def study_deck(model: D.Model, case: dict) -> tuple:
    """Text of the input deck of a case, and the labels of the regions, cavities and clearances by their deck names."""
    case = normalise(case)
    st = case["settings"]
    shaft = model.shaft(case["body"]) if case["body"] else next((s for s in model.shafts if s.role == "rotor"), None)
    if shaft is None:
        raise ValueError("thermal case: the model has no rotor %r" % (case["body"],))
    if not case["regions"]:
        raise ValueError("the study has no film region: the rotor would not cool")
    table = sorted((float(x), float(T)) for x, T in case["state"]["table"])
    if not table:
        raise ValueError("the study has no temperature of the rotor at shutdown")
    body = model.names()[shaft.name]
    t = ["@BODY {%s}" % body, "@LEVEL {%d}" % int(st["level"]), "@PROFILE {%s}" % body, "@MATERIAL_FROM_SHAFT {YES}",
         "@CELL_SIZE {%s}" % _n(st["h"]), "@PICARD_ITERATIONS {%d}" % int(st["picard"])]
    if int(st["level"]) == 2:
        t.append("@MESH {%s}" % st["mesh"].upper())
    if case["core_radius"] is not None:
        t += ["@CORE_RADIUS {%s}" % ", ".join(_n(v) for v in c) for c in case["core_radius"]]
    elif not shaft.disks:                   # the core radii of the disks of a profile are known to the program
        t.append("@CORE_DETECTION {%s, %s}" % (_n(st["radius_ratio"]), _n(st["max_aspect"])))
    t.append("@INITIAL_TEMPERATURE {%s}" % (_n(table[0][1]) if len(table) == 1 else ", ".join(
        "%s, %s" % (_n(x), _n(T)) for x, T in table)))
    t.append("@AMBIENT_TEMPERATURE {%s}" % _n(case["state"]["T_amb"]))
    blocks = _materials(case, model)
    blocks += ["@THERMAL_MODEL_DEFINITION {", "    " + _fill(t, " ", 4), "}"]
    items = case["regions"] + case["cavities"]
    names = _unique_names([r["name"] for r in items])
    blocks.append("@REGION_DEFINITION {")
    for k, r in enumerate(items):
        if k < len(case["regions"]):
            q = _region(r)
        else:
            q = ["@SITUATION {CAVITY}"] + _span(r) + ["@EMISSIVITY {%s}" % _n(r["eps"])]
            if r.get("surface"):
                q.append("@SURFACE {%s}" % r["surface"].upper())
        blocks += ["    @REGION_NAME {%s} {" % names[k], "        " + _fill(q, " ", 8), "    }"]
    blocks.append("}")
    clear = _unique_names([c[2] for c in case["clearances"]])
    a = ["@ANALYSIS_TYPE {THERMAL_STUDY} @END_TIME {%s} @TIME_STEP {%s} @OUTPUT_EVERY {%d}" % (
        _n(st["t_end"]), _n(st["dt"]), int(st["out_every"])), "@RUNS {%s}" % RUNS[st["band_runs"]]]
    if int(st["lhs"] or 0):
        a[-1] += " @SAMPLES {%d} @SEED {%d}" % (int(st["lhs"]), int(st["seed"]))
    a += ["@CLEARANCE {%s, %s, %s}" % (n, _n(c[0]), _n(c[1])) for n, c in zip(clear, case["clearances"])]
    rpm = speeds(case, model)
    if rpm:
        a.append(D.speed_list(rpm) + " @REFINE_PEAKS {YES}")
        if st["restart_time"] is not None:
            a.append("@RESTART_TIME {%s}" % _n(st["restart_time"]))
    text = model.deck([D.Analysis("STUDY", a)], blocks=blocks)
    return text, dict(regions={n: r["name"] for n, r in zip(names, items)},
                      clearances={n: c[2] for n, c in zip(clear, case["clearances"])}, body=shaft.name)


def _unique_names(labels) -> List[str]:
    """Deck names of labels, in their order; two equal labels get two names."""
    keys = [(k, str(s)) for k, s in enumerate(labels)]
    used, out = set(), []
    for _, s in keys:
        n = _deck_names([s], used)[s]
        used.add(n)
        out.append(n)
    return out


# ================================================================================================ run and result
def _outer_radius(shaft, x):
    """Outer radius [m] of the profile of a shaft at the station x."""
    if isinstance(shaft.profile, Outline):
        return shaft.profile.radii(x)[1]
    return max((D.interpolate(x, s.stations, s.r_out) for s in shaft.profile if s.x0 - 1e-9 <= x <= s.x1 + 1e-9),
               default=0.0)


def _um(a) -> List[float]:
    return (1e6 * np.asarray(a, float)).tolist()


def thermal_job(model: D.Model, case: dict, progress: Callable = None, cancel: Callable = None,
                folder: str = None) -> dict:
    """Runs the study of a case and returns its result as a dict of plain values."""
    case = normalise(case)
    text, names = study_deck(model, case)
    with solver.run(text, folder, "thermal", int(case["settings"]["workers"] or 1), progress, cancel) as r:
        return _result(r, model, case, names)


def _result(r, model, case, names) -> dict:
    st = case["settings"]
    shaft = model.shaft(names["body"])
    runs = r.table("STUDY_runs").rows()
    band, bow, elem, nodes = (r.table("STUDY_" + k) for k in ("band", "bow", "elements", "nodes"))
    total = r.table("STUDY_summary").rows()[0]
    forms = [f for f, (d, _) in FORMS.items() if d + ".center" in band]
    by_deck = {d: f for f, (d, _) in FORMS.items()}
    inputs = [k for k, (d, _) in INPUTS.items() if runs and "u." + d in runs[0]]
    margins: Dict[int, list] = {}
    if case["clearances"]:
        for q in r.table("STUDY_margins").rows():
            margins.setdefault(int(q["run"]), []).append(dict(
                name=names["clearances"][q["clearance_name"]], x=q["x"], clearance=q["clearance"], bow=q["bow"],
                t=q["time"], margin=q["margin"], ratio=q["ratio"]))

    def run_of(q, shape, dT=None):
        d = dict(run="%s|%s" % (by_deck[q["form"]], q["label"]), peak=1e6 * q["bow_peak"], t_peak=q["time"],
                 x_peak=q["x"], unbalance_gmm=1e6 * q["unbalance"], dT_max_K=q["top_bottom_max"],
                 shape_peak_um=_um(bow[shape]), margins=margins.get(int(q["run"]), []))
        if dT is not None:
            d["dT_peak_K"] = elem[dT].tolist()
        return d
    low, high = runs[int(total["run_low"]) - 1], runs[int(total["run_high"]) - 1]
    res = dict(job="thermal_bow", schema=SCHEMA, model=model.name, body=shaft.name, level=int(st["level"]),
               forms=forms, design_form="stagnant_cap" if "stagnant_cap" in forms else forms[0],
               form_label={f: FORMS[f][1] for f in forms}, knobs=inputs, knob_label={k: INPUTS[k][1] for k in inputs},
               t=band["time"].tolist(), x=bow["x"].tolist(),
               x_mid=(0.5 * (elem["x0"] + elem["x1"])).tolist(), r_out=[_outer_radius(shaft, x) for x in bow["x"]],
               band=dict(lo_um=_um(band["band_low"]), hi_um=_um(band["band_high"]),
                         peak_um=[1e6 * total["bow_low"], 1e6 * total["bow_high"]],
                         t_peak=[total["time_min"], total["time_max"]], runs=int(total["runs"])),
               centre={}, form_band={}, sensitivity={}, regions=[], clearances=[list(c) for c in case["clearances"]],
               lower=run_of(low, "LOWER"), upper=run_of(high, "UPPER", "UPPER"),
               warnings=_warnings(r.warnings_of(None, "STUDY") + r.notes_of("STUDY"), names["regions"]),
               notes=[n for n in r.notes_of(None) if n.startswith((
                   "core radius", "no core radius", "thermal material", "sections of the thermal", "profile "))])
    res["band"].update(run_lo=res["lower"]["run"], run_hi=res["upper"]["run"])
    res["unbalance_gmm"] = [res["lower"]["unbalance_gmm"], res["upper"]["unbalance_gmm"]]
    res["runs"] = [dict(form=by_deck[q["form"]], label=q["label"], peak=1e6 * q["bow_peak"], t_peak=q["time"],
                        x_peak=q["x"], unbalance_gmm=1e6 * q["unbalance"], dT_max_K=q["top_bottom_max"],
                        u={k: q["u." + INPUTS[k][0]] for k in inputs}) for q in runs]
    region = names["regions"]
    for f in forms:
        d = FORMS[f][0]
        q = next(q for q in runs if q["form"] == d and q["label"] == "CENTER")
        c = run_of(q, d + ".CENTER", d + ".CENTER")
        c.update(peak_um=_um(band[d + ".center"]), dT_hist_K=band[d + ".top_bottom"].tolist(),
                 T_mean=band[d + ".mean_temperature"].tolist(), casing={}, casing_tb={})
        for n, label in region.items():
            for key, end, k in (("casing", "_CAS", 1.0), ("casing_tb", "_CAS1", 2.0)):
                if "%s.%s%s" % (d, n, end) in nodes:
                    c[key][label] = (k * nodes["%s.%s%s" % (d, n, end)]).tolist()
        res["centre"][f] = c
        peaks = [1e6 * q["bow_peak"] for q in runs if q["form"] == d]
        res["form_band"][f] = dict(lo_um=_um(band[d + ".low"]), hi_um=_um(band[d + ".high"]),
                                   peak_um=[min(peaks), max(peaks)])
        res["sensitivity"][f] = {}
    by_input = {d: k for k, (d, _) in INPUTS.items()}
    if inputs:
        for q in r.table("STUDY_sensitivity").rows():
            res["sensitivity"][by_deck[q["form"]]][by_input[q["input"]]] = dict(
                peak_um=[1e6 * q["bow_low"], 1e6 * q["bow_high"]], t_peak=[q["time_low"], q["time_high"]])
    ranges = {}
    for q in r.table("STUDY_ranges").rows():
        ranges.setdefault(region[q["region"]], {}).setdefault(by_deck[q["form"]], {})[by_input[q["input"]]] = [
            q["low"], q["value"], q["high"]]
    res["regions"] = [dict(name=q["name"], x0=q["x0"], x1=q["x1"], situation=q.get("situation", "cavity"),
                           bands=ranges.get(q["name"], {})) for q in case["regions"] + case["cavities"]]
    if r.has("STUDY_samples"):
        s, p = r.table("STUDY_samples"), r.table("STUDY_percentiles")
        res["lhs"] = dict(n=len(s), peak_um=_um(s["bow_peak"]), t_peak=s["time"].tolist(),
                          form=[by_deck[f] for f in s["form"]],
                          u={k: s["u." + INPUTS[k][0]].tolist() for k in INPUTS if "u." + INPUTS[k][0] in s},
                          percent=p["percent"].tolist(), percentiles_um=_um(p["bow_peak"]),
                          stats=[dict(q, input=by_input.get(q["input"], q["input"].lower()))
                                 for q in r.table("STUDY_statistics").rows()])
    if r.has("STUDY_restart"):
        res["runup"] = _runup(r, by_deck, names, shaft)
    res["inputs"] = case
    res["runtime_s"] = r.elapsed
    return res


def _warnings(notes, regions) -> List[str]:
    """Remarks of the program on the validity of a study, with the names of the regions as in the case."""
    out = []
    for n in notes:
        if n.startswith("rotor inside a casing"):
            n = WARN_CASED
        elif n.startswith("open gas path"):
            n = WARN_OPEN
        for deck, label in regions.items():
            n = n.replace("region %s:" % deck, "region %s:" % label)
        n = n.replace("CELLULAR", "cellular").replace("STAGNANT_CAP", "stagnant-cap")
        out.append(n[0].upper() + n[1:])
    return out


def _runup(r, by_deck, names, shaft) -> dict:
    t = r.table("STUDY_runup")
    rpm = [round(v / solver.RPM, 6) for v in t["speed"]]
    out = dict(rpm=rpm, speed_ratio=shaft.speed_ratio, runs={})
    for q in r.table("STUDY_restart").rows():
        form = by_deck.get(q["run"].split(".")[0])
        out["t"] = q["time"]
        out["runs"][UPPER_LABEL if form is None else "%s, recommended values" % FORMS[form][1]] = dict(
            form=form, bow_um=1e6 * q["bow"], amp_max_um=_um(t[q["run"] + ".amplitude_max"]),
            rel_max_um=_um(t[q["run"] + ".relative_max"]), peak_um=1e6 * q["amplitude_max"],
            rpm_peak=round(q["speed"] / solver.RPM, 6),
            stations={label: dict(amp_um=_um(t["%s.amplitude.%s" % (q["run"], n)]))
                      for n, label in names["clearances"].items()})
    return out


# ================================================================================================ text and table
def fmt(v) -> str:
    """Three significant digits, so that a bow of 0.04 um and one of 245 um are both readable."""
    v = float(v)
    return "%.0f" % v if abs(v) >= 100.0 else "%.3g" % v


def band_text(res: dict) -> str:
    b = res["band"]
    return "bow %s to %s um, %.0f to %.0f min after shutdown (%d runs)" % (
        fmt(b["peak_um"][0]), fmt(b["peak_um"][1]), b["t_peak"][0] / 60.0, b["t_peak"][1] / 60.0, b["runs"])


def summary_lines(res: dict) -> List[str]:
    g = fmt
    out = ["%s: largest %s" % (res["body"], band_text(res))]
    for f in res["forms"]:
        c, fb = res["centre"][f], res["form_band"][f]
        out.append("  %s: %s um at %.0f min, x = %.3f m (range %s to %s um); top-bottom difference %s K; equivalent "
                   "unbalance %s g mm" % (res["form_label"][f], g(c["peak"]), c["t_peak"] / 60.0, c["x_peak"],
                                          g(fb["peak_um"][0]), g(fb["peak_um"][1]), g(c["dT_max_K"]),
                                          g(c["unbalance_gmm"])))
    out.append("equivalent unbalance of the bow (lower to upper run): %s to %s g mm"
               % tuple(g(v) for v in res["unbalance_gmm"]))
    for m in res["upper"].get("margins", []):
        out.append("  clearance %s, x = %.3f m: %.0f um, bow of the upper run %s um at %.0f min, margin %.0f um"
                   % (m["name"], m["x"], 1e6 * m["clearance"], g(1e6 * m["bow"]), m["t"] / 60.0, 1e6 * m["margin"]))
    if res.get("runup"):
        for lab, d in res["runup"]["runs"].items():
            out.append("run-up at %.0f min, %s: bow %s um, largest amplitude %s um at %.0f rpm"
                       % (res["runup"]["t"] / 60.0, lab, g(d["bow_um"]), g(d["peak_um"]), d["rpm_peak"]))
    if res.get("lhs"):
        p = res["lhs"]["percentiles_um"]
        if len(p) == 7:                             # 0, 5, 25, 50, 75, 95 and 100 % (earlier results: 5 to 95 %)
            p = p[1:6]
        out.append("%d samples: 5, 50 and 95 %% of the largest bow at %s, %s and %s um" % (
            res["lhs"]["n"], g(p[0]), g(p[2]), g(p[4])))
    out += ["note: " + n for n in res.get("notes", [])]
    out += ["warning: " + w for w in res.get("warnings", [])]
    return out


def table(res: dict):
    """(header, rows) for CSV and MAT: time, range of all runs and the curves of each flow form."""
    hdr = ["t_s", "band_lo_um", "band_hi_um"]
    cols = [res["t"], res["band"]["lo_um"], res["band"]["hi_um"]]
    for f in res["forms"]:
        hdr += ["%s|centre_um" % f, "%s|lo_um" % f, "%s|hi_um" % f, "%s|top_bottom_K" % f, "%s|T_mean_C" % f]
        cols += [res["centre"][f]["peak_um"], res["form_band"][f]["lo_um"], res["form_band"][f]["hi_um"],
                 res["centre"][f]["dT_hist_K"], res["centre"][f]["T_mean"]]
    return hdr, [list(r) for r in zip(*cols)]
