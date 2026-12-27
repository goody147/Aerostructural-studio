# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""Headless test (freecadcmd) of the documents and of their lateral analyses with the program rotordyn.

    <FC>/bin/freecadcmd.exe test_headless_lateral.py      -> out/lateral/headless_lateral_report.json

(1) the f404 rig is built from its sketches, saved, closed and opened again: the sketches are fully constrained, and
    the model is that of the model file f404_3pt.json, which was written from the data of the rig without FreeCAD;
(2) Campbell diagram, critical speeds, unbalance response, frequency response and modes of the f404 rig, the P400 and
    the T700 against the stored values of this program (ref/lateral.json); peaks of the response between two speeds of
    the grid against a fine grid, and the warnings of the program on narrow peaks;
(3) bearing coefficients against the speed, alone and with a squeeze film damper;
(4) a converted support in the three link models; its mass on the hub, or shared by the rotor and the hub;
(5) run-up of the f404 rig with a nonlinear squeeze film damper and contact: energy balance, position of the journal at
    rest, and the curves over the speed against their stored values;
(6) results stored in the document, exports, a cancelled run, and the messages of wrong input.
The values of a run are written to out/lateral/lateral_values.json in the form of ref/lateral.json.
"""
import copy
import json
import math
import os
import sys
import tempfile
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
OUT = os.path.join(os.environ.get("RD_TEST_OUT") or os.path.join(HERE, "out"), "lateral")
os.makedirs(OUT, exist_ok=True)

import FreeCAD as App  # noqa: E402
import numpy as np  # noqa: E402

from rdgui import docmodel, example_f404, jobs, locations, nljobs, results, sfd as SFD, solver  # noqa: E402
from rdgui.deckmodel import as_mat2, interpolate  # noqa: E402

REP = dict(ok=False, checks={})
T0 = time.time()
LOCK = threading.Lock()
with open(locations.ref("lateral.json"), encoding="utf-8") as fh:
    REF = json.load(fh)
VALUES = {}                     # values of this run in the form of REF


def check(name, ok, **extra):
    with LOCK:
        REP["checks"][name] = dict(ok=bool(ok), **extra)
        print("RDTEST %-88s %s %s" % (name, "OK" if ok else "FAIL", json.dumps(extra, default=str)[:300]))
    return ok


def within(name, value, limit, **extra):
    return check(name, value <= limit, value=float(value), limit=limit, **extra)


def rel(a, b):
    """Largest difference relative to the largest value of b."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    if a.shape != b.shape:
        return float("inf")
    top = np.abs(b).max() if b.size else 0.0
    d = np.abs(a - b).max() if b.size else 0.0
    return float(d / top) if top > 0 else float(d)


def each(a, b):
    """Largest relative difference of corresponding values."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    return float(np.abs(a / b - 1.0).max()) if a.shape == b.shape else float("inf")


def nearest(values, wanted):
    """For each of the wanted values the nearest of the values."""
    return [min(values, key=lambda x: abs(x / w - 1.0)) for w in wanted]


def frequencies(model, rpm, n):
    return [m["hz"] for m in jobs.modes_job(model, rpm, n)["modes"]]


# ============================================================================================ (1) document
def rig():
    path = os.path.join(OUT, "f404_rig.FCStd")
    doc = example_f404.build_document(path, "f404_rig")
    App.closeDocument(doc.Name)
    doc = App.openDocument(path)
    sk = [o for o in doc.Objects if o.TypeId.startswith("Sketcher::SketchObject")]
    check("f404 rig: sketches solved and fully constrained after opening the file again",
          len(sk) == 2 and not any(s.solve() for s in sk) and all(s.FullyConstrained for s in sk),
          constraints=[len(s.Constraints) for s in sk])
    m, rep = docmodel.build_model(doc)
    with open(locations.test_model("f404_3pt/f404_3pt.json"), encoding="utf-8") as fh:
        ref = json.load(fh)
    check("f404 rig: names of the bodies, disks, links, unbalances and sensors", all(
        sorted(q.name for q in getattr(m, a)) == sorted(q["name"] for q in ref[b]) for a, b in
        (("shafts", "beams"), ("points", "points"), ("disks", "disks"), ("links", "links"),
         ("unbalances", "unbalances"), ("sensors", "sensors"))))
    d = {}
    for q in ref["beams"]:
        s = m.shaft(q["name"])
        for key in ("A", "I", "Ip"):
            x = [q["segments"][0]["x0"] + (k + 0.5) / 2000 * (q["segments"][-1]["x1"] - q["segments"][0]["x0"])
                 for k in range(2000)]
            a = [next(getattr(g, key) for g in s.segments if g.x0 <= v <= g.x1) for v in x]
            b = [next(g[key] for g in q["segments"] if g["x0"] <= v <= g["x1"]) for v in x]
            d["%s.%s" % (s.name, key)] = each(a, b)
        d[s.name + ".ends"] = max(abs(s.x0 - q["segments"][0]["x0"]), abs(s.x1 - q["segments"][-1]["x1"]))
    by = {k: {q.name: q for q in getattr(m, k)} for k in ("points", "disks", "links", "unbalances")}
    d["points"] = max(rel([p.m, p.It, p.Ip], [q[k] for k in ("m", "It", "Ip")])
                      for q in ref["points"] for p in [by["points"][q["name"]]])
    d["disks"] = max(max(abs(p.m / q["m"] - 1), abs(p.It / q["It"] - 1), abs(p.Ip / q["Ip"] - 1),
                         abs(p.at.x - q["at"]["x"])) for q in ref["disks"] for p in [by["disks"][q["name"]]])
    d["links"] = max(rel(as_mat2(getattr(p, k)), as_mat2(q[k])) for q in ref["links"] for p in [by["links"][q["name"]]]
                     for k in ("k", "c", "kt", "ct"))
    d["unbalances"] = max(abs(by["unbalances"][q["name"]].U / q["U"] - 1) for q in ref["unbalances"])
    ends = all((p.a.body, p.b.body if p.b else None) == (q["a"]["body"], q["b"]["body"] if q["b"] else None)
               for q in ref["links"] for p in [by["links"][q["name"]]])
    check("f404 rig: model of the document = model file of the rig", ends and max(d.values()) < 1e-9, **d)
    return doc, m, rep


# ============================================================================================ (2) analyses
def analyses(name, model, cases):
    r = REF[name]
    s, rc, ru, rf, rm = (r[k] for k in ("settings", "campbell", "unbalance", "frf", "modes"))
    c = jobs.campbell_job(model, **s["campbell"])
    u = jobs.unbalance_job(model, cases=cases, **s["unbalance"])
    f = jobs.frf_job(model, **s["frf"])
    q = jobs.modes_job(model, **s["modes"])["modes"][:len(rm["hz"])]
    disks = {d.name: [d.m, d.It, d.Ip, d.at.x] for d in model.disks}
    # the crossings of modes with a forward fraction of 0.5 (planar motion) are present in some runs only: the nearest
    # crossing is taken for each stored one
    v = VALUES[name] = dict(
        settings=s, mass={k: model.shaft(k).mass_segments for k in r["mass"]}, disks={k: disks[k] for k in r["disks"]},
        campbell=dict(rpm=rc["rpm"], hz=[nearest([a["hz"] for a in c["rows"] if abs(a["rpm"] - rpm) < 1e-6], hz)
                                         for rpm, hz in zip(rc["rpm"], rc["hz"])],
                      crossings=nearest([a["rpm"] for a in c["crossings"]], rc["crossings"]),
                      critical=c["critical"]["critical_rpm"]),
        unbalance=dict(rpm=list(u["rpm"]), amplitude={k: {o: list(u["cases"][k][o]["amp"]) for o in x}
                                                      for k, x in ru["amplitude"].items()}),
        frf=dict(points=rf["points"], amplitude={o: [f["outputs"][o]["amp"][i] for i in rf["points"]]
                                                 for o in rf["amplitude"]}),
        modes=dict(hz=[m["hz"] for m in q], zeta=[m["zeta"] for m in q], forward=[m["fwd_frac"] for m in q]))
    within("%s: masses of the shafts and disks" % name, max(
        max(abs(a / r["mass"][k] - 1.0) for k, a in v["mass"].items()),
        max(each(a[:3], b[:3]) if min(b[:3]) > 0 else rel(a[:3], b[:3]) for a, b in
            ((a, r["disks"][k]) for k, a in v["disks"].items()))), 1e-9, disks=len(disks))
    vc = v["campbell"]
    within("%s: whirl frequencies at three speeds" % name, max(map(each, vc["hz"], rc["hz"])), 1e-7,
           modes=sum(map(len, rc["hz"])))
    within("%s: crossings with the first-order line" % name, each(vc["crossings"], rc["crossings"]), 1e-6,
           rpm=[a["rpm"] for a in c["crossings"]])
    check("%s: critical speeds from the peaks of the response" % name, len(vc["critical"]) == len(rc["critical"])
          and each(vc["critical"], rc["critical"]) < 1e-9, rpm=vc["critical"])
    vu = v["unbalance"]
    d = {"%s|%s" % (k, o): rel(vu["amplitude"][k][o], b) for k, x in ru["amplitude"].items() for o, b in x.items()}
    within("%s: unbalance response" % name, max(d.values()) if rel(vu["rpm"], ru["rpm"]) < 1e-12 else np.inf, 1e-6,
           curves=len(d), largest_in=max(d, key=d.get))
    d = {o: rel(v["frf"]["amplitude"][o], b) for o, b in rf["amplitude"].items()}
    within("%s: frequency response" % name, max(d.values()), 1e-6, curves=len(d), largest_in=max(d, key=d.get))
    vm = v["modes"]
    within("%s: frequencies, damping ratios and whirl of the modes" % name, max(
        each(vm["hz"], rm["hz"]), rel(vm["zeta"], rm["zeta"]),
        float(np.abs(np.subtract(vm["forward"], rm["forward"])).max())), 1e-6, modes=len(q))
    return c


def refined(name, model, cases):
    """The option refine of the unbalance response: the grid of the peak search with and without it, and at the peak
    that it changes most a fine grid."""
    p = REF[name]["settings"]["campbell"]["peaks"]
    grid = dict(rpm0=p["rpm0"], rpm1=p["rpm1"], step=p["step"])
    a, b = (jobs.unbalance_job(model, cases=cases, refine=q, **grid) for q in (False, True))
    rpm = np.asarray(b["rpm"])
    at = np.abs(rpm[:, None] - np.asarray(a["rpm"])[None, :]).argmin(0)
    same, gain = 0.0, {}
    for k, outputs in a["cases"].items():
        for o, q in outputs.items():
            same = max(same, rel(np.asarray(b["cases"][k][o]["amp"])[at], q["amp"]))
            if a["max"][k][o] > 0:                      # a link without stiffness has no force
                gain[k, o] = b["max"][k][o] / a["max"][k][o]
    k, o = max(gain, key=gain.get)
    top = float(rpm[int(np.argmax(b["cases"][k][o]["amp"]))])
    f = jobs.unbalance_job(model, cases={k: cases[k]}, rpm0=max(top - p["step"], 1.0),
                           rpm1=min(top + p["step"], p["rpm1"]), step=p["step"] / 200.0)["max"][k][o]
    check("%s: refined peaks: same values at the speeds of the grid, largest value of a fine grid" % name,
          same < 1e-9 and min(gain.values()) > 1.0 - 1e-9 and abs(b["max"][k][o] / f - 1.0) < 1e-3, grid=same,
          speeds=[len(a["rpm"]), len(rpm)], output=o, rpm=top, increase=gain[k, o],
          from_fine_grid=b["max"][k][o] / f - 1.0)
    return a["warnings"], b["warnings"]


def narrow_peaks(model, cases):
    """P400: the peaks at the critical speeds are narrower than the step of the grid."""
    a, b = refined("p400", model, cases)
    check("p400: the program warns of narrow peaks on the grid, not with the refined peaks",
          len(a) == len(cases) and all('use the option "refine peaks"' in w for w in a) and not b, grid=a, refined=b)
    s = REF["p400"]["settings"]["campbell"]
    c = jobs.campbell_job(model, **dict(s, peaks=dict(s["peaks"], refine=True)))
    x = [q["rpm"] for q in c["crossings"]][:4]
    got = nearest(c["critical"]["critical_rpm"], x)
    within("p400: refined critical speeds = crossings of the whirl modes with the first-order line", each(got, x), 1e-4,
           rpm=got, crossings=x, grid=nearest(REF["p400"]["campbell"]["critical"], x))


# ============================================================================================ (3) tables
def tables(doc):
    b2, b3 = doc.getObject("BearingSupport001"), doc.getObject("BearingSupport002")
    b2.UseCoefTable = True
    b2.CoefTable = ["0 1.5e6 400", "6000 2.0e6 600", "12000 3.0e6 900"]
    b3.UseCoefTable = True
    b3.CoefTable = ["0 1.0e6 1.1e6 1.0e5 -1.0e5 500 520 10 -10", "10000 1.4e6 1.5e6 2.0e5 -2.0e5 700 720 20 -20"]
    b3.SFD, b3.SFD_eps = True, 0.2
    doc.recompute()
    m = docmodel.build_model(doc)[0]
    t2, t3 = m.link("B2").table, m.link("B3").table
    within("table of a bearing: 'rpm k c' gives equal coefficients in both planes", max(
        rel(t2[k], v) for k, v in dict(rpm=[0, 6000, 12000], kyy=[1.5e6, 2e6, 3e6], kzz=[1.5e6, 2e6, 3e6],
                                       cyy=[400, 600, 900], czz=[400, 600, 900], kyz=[0] * 3, kzy=[0] * 3,
                                       cyz=[0] * 3, czy=[0] * 3).items()), 1e-15)
    film = tuple(getattr(b3, p).Value / 1000.0 for p in ("SFD_R", "SFD_L", "SFD_c"))
    c0 = SFD.cco_coefficients(b3.SFD_mu, *film, 0.2, 0.0)[1]
    worst = 0.0
    for i, rpm in enumerate(t3["rpm"]):
        u = min(rpm, 10000.0) / 10000.0
        K = SFD.cco_coefficients(b3.SFD_mu, *film, 0.2, rpm * np.pi / 30.0)[0]
        want = dict(kyy=1.0e6 + 0.4e6 * u + K, kzz=1.1e6 + 0.4e6 * u + K, kyz=1.0e5 * (1 + u), kzy=-1.0e5 * (1 + u),
                    cyy=500 + 200 * u + c0, czz=520 + 200 * u + c0, cyz=10 * (1 + u), czy=-10 * (1 + u))
        worst = max(worst, max(abs(t3[k][i] / v - 1.0) for k, v in want.items()))
    within("table of a bearing with a film: sum of the table and of the coefficients of the film", worst, 1e-12,
           rpm=t3["rpm"], damping_of_the_film=c0)
    mc = copy.deepcopy(m)
    for l in (mc.link("B2"), mc.link("B3")):
        v = {k: interpolate(3000.0, l.table["rpm"], l.table[k]) for k in l.table if k != "rpm"}
        l.k = [[v["kyy"], v["kyz"]], [v["kzy"], v["kzz"]]]
        l.c = [[v["cyy"], v["cyz"]], [v["czy"], v["czz"]]]
        l.table = None
    a, b = jobs.modes_job(m, 3000.0, 12)["modes"], jobs.modes_job(mc, 3000.0, 12)["modes"]
    within("modes at 3000 rpm with the tables = modes with the values of the tables at this speed", max(
        each([q["hz"] for q in a], [q["hz"] for q in b]), rel([q["zeta"] for q in a], [q["zeta"] for q in b])), 1e-9)
    b2.UseCoefTable = b3.UseCoefTable = b3.SFD = False
    doc.recompute()


# ============================================================================================ (4) converted support
def supports(doc):
    b1 = doc.getObject("BearingSupport")
    with open(locations.ref("cage_h0.95_3_support.json"), encoding="utf-8") as fh:
        fem = json.load(fh)
    want = REF["links"]
    hz = VALUES["links"] = dict(direct=frequencies(docmodel.build_model(doc)[0], 6000.0, 8))
    b1.FemJSON, b1.StiffnessSource, b1.UseConvertedTilt = json.dumps(fem), "FEM", True
    for mode in want:
        if mode != "direct":
            b1.ConvertedLinkModel = mode
            doc.recompute()
            hz[mode] = frequencies(docmodel.build_model(doc)[0], 6000.0, 8)
    d = {mode: each(hz[mode], want[mode]) for mode in want}
    within("support 1: whirl frequencies at 6000 rpm with its direct stiffness and with the converted cage in the "
           "three link models", max(d.values()), 1e-7, **d)
    a, b, c = (hz[k] for k in ("4x4 at reference point", "centre of stiffness", "lateral at station"))
    check("converted cage: full matrix = springs at the center of stiffness; springs at the station differ",
          each(b, a) < 1e-6 < 1e-3 < each(c, a) < 1e-2, center=each(b, a), station=each(c, a))
    b1.ConvertedLinkModel, b1.SupportMass = "4x4 at reference point", "lumped on hub"
    doc.recompute()
    m = docmodel.build_model(doc)[0]
    h1 = next(p for p in m.points if p.name == "H1")
    within("mass of the converted cage on the hub", abs(h1.m / (1.2 + fem["mass"]["m_kg"]) - 1.0), 1e-12, hub=h1.m)
    b1.SupportMass = "condensed"
    b1.FemJSON = json.dumps(dict(fem, mass_condensed=dict(m_inner=0.1, It_inner=2e-5, Ip_inner=4e-5)))
    doc.recompute()
    m, rep = docmodel.build_model(doc)
    h1 = next(p for p in m.points if p.name == "H1")
    q = [e for e in m.disks if e.name.startswith("B1_mi")]
    check("condensed mass of the cage: a part on the rotor that does not turn, the rest on the hub",
          len(q) == 1 and q[0].m == 0.1 and q[0].Ip == 0.0 and q[0].at.body == "ROT"
          and abs(h1.m - (1.1 + fem["mass"]["m_kg"])) < 1e-12, rotor=q[0].m if q else None, hub=h1.m,
          method=rep["support_mass"]["B1"]["method"])
    b1.StiffnessSource, b1.SupportMass, b1.FemJSON = "Direct", "none", ""
    doc.recompute()


# ============================================================================================ (5) nonlinear run-up
def film(model, cases):
    law = model.link("B3").nonlinear or {}
    want = dict(type="sfd", R=0.028, L=0.012, c=1.5e-4, mu=0.025, k_contact=1.0e7, c_contact=25.0, eps_cap=0.98)
    check("f404 rig with a film: the law of support 3, without a linear part",
          all(law.get(k) == v or abs(law[k] - v) < 1e-12 * abs(v) for k, v in want.items())
          and not any(law["linear_part"].get(k) for k in ("k", "c", "kt", "ct"))
          and [n for n, _ in nljobs.nonlinear_links(model)] == ["B3"], law=nljobs.describe_law(law))
    c0 = np.pi * 0.025 * 0.028 * 0.012 ** 3 / (2 * 1.5e-4 ** 3)
    within("f404 rig with a film: damping of support 3 in the linear analyses",
           rel(as_mat2(model.link("B3").c), [[c0, 0.0], [0.0, c0]]), 1e-12, damping=c0)
    res = nljobs.nonlinear_job(model, cases, "lpt3", nljobs.default_settings(12000.0))
    REP["runup_s"] = res["runtime_s"]
    sc, st = res["runs"]["up"]["scalars"], res["static"]
    check("run-up with a film: every step converged, energy balance", sc["nfail"] == 0
          and sc["energy_residual_rel"] < 1e-6, steps_not_converged=sc["nfail"], energy=sc["energy_residual_rel"])
    y, f = st["link_coords_m"][0], st["link_forces_N"][0]
    check("run-up with a film: the journal rests on the bore before the start", abs(f[2] - 36.54456) < 1e-3
          and abs(1e6 * y[1] + 153.65445) < 1e-3, contact_N=f[2], journal_um=1e6 * y[1])
    r, cur = REF["runup"], res["runs"]["up"]["curves"]
    rpm = np.asarray(r["rpm"])
    v = VALUES["runup"] = dict(rpm=r["rpm"])
    d = {}
    for key, col, unit in (("fs3_1x", "link:S3|1x", 1.0), ("disk3_1x_um", "disk:LPT|1x", 1e6),
                           ("eps_max", "eps:B3|max", 1.0), ("eps_min", "eps:B3|min", 1.0)):
        a = np.array([np.nan if v is None else v for v in cur[col]], float) * unit
        b = np.array([np.nan if v is None else v for v in r[key]], float)
        a = np.interp(rpm, np.asarray(cur["rpm_mid"], float)[np.isfinite(a)], a[np.isfinite(a)])
        ok = np.isfinite(b)
        v[key] = [float(x) if k else None for x, k in zip(a, ok)]
        d[key] = float(np.abs(a[ok] - b[ok]).max() / np.abs(b[ok]).max())
    within("run-up with a film: first-order force and orbit, largest and smallest eccentricity ratio over the speed",
           max(d.values()), 1e-6, bins=int(ok.sum()), **d)
    return res


# ============================================================================================ (6) results, errors
def histories(runup, sfd):
    """Shortened histories (jobs.thin): a sweep to 200 Hz sampled at 5 kHz, of which 2000 of 50001 samples stay, and the
    stored history of the run-up against the curves over the speed, which come from all samples."""
    t = np.arange(50001) * 2.0e-4
    a = 1.0 + 0.1 * t
    phase = 2.0 * math.pi * 10.0 * t ** 2 + 0.3
    x, ((v,), (y, z)), n = jobs.thin(t, [(a * np.sin(phase),), (a * np.cos(phase), 0.5 * a * np.sin(phase))], 2000)
    top = np.maximum(np.abs(v[2:-2:2]), np.abs(v[3:-1:2])) / a[::n][1:len(v) // 2 - 1] - 1.0
    r = np.hypot(y, z)
    k = np.searchsorted(t, x[2:-2:2])
    pair = np.maximum(r[2:-2:2], r[3:-1:2]) / a[np.minimum(k, len(a) - 1)] - 1.0
    late = x[2:-2:2] > 2.5                          # from here a group spans half a period and more
    check("shortened history: amplitude of a sweep to 200 Hz, first and last sample, number of samples",
          len(x) <= 2002 and x[0] == 0.0 and x[-1] == t[-1] and v[0] == a[0] * math.sin(0.3) and np.all(np.diff(x) >= 0)
          and np.abs(top[late[:len(top)]]).max() < 0.03 and np.abs(pair[late]).max() < 0.03, samples=len(x), group=n,
          amplitude=float(np.abs(top[late[:len(top)]]).max()), two_components=float(np.abs(pair[late]).max()))
    h, c, d = runup["runs"]["up"]["history"], runup["runs"]["up"]["curves"], {}
    rpm, mid = np.asarray(h["rpm"]), np.asarray(c["rpm_mid"])
    for ch, pick in (("eps:B3", lambda q: np.asarray(h["eps:B3"])[q]),
                     ("link:B1", lambda q: np.hypot(h["link:B1|y"], h["link:B1|z"])[q])):
        full = np.array(c[ch + "|max"], float)
        e = [abs(pick(np.abs(rpm - s) <= 60.0).max() - f) for s, f in zip(mid, full) if 2000.0 < s < 11900.0]
        d[ch] = float(max(e) / full.max())
    check("shortened history of the run-up: largest values of the curves over the speed", len(h["t"]) <= 2002
          and max(d.values()) < 0.05, samples=len(h["t"]), group=runup["runs"]["up"]["history_group"], **d)


def error_of(fn, *a, **k):
    try:
        fn(*a, **k)
    except Exception as e:
        return "%s: %s" % (type(e).__name__, e)
    return ""


def left_behind(action):
    """Names of the files and folders that an action leaves in the folder for temporary files."""
    folder = os.path.join(OUT, "temp")
    os.makedirs(folder, exist_ok=True)
    before, tempfile.tempdir = set(os.listdir(folder)), folder
    try:
        action()
    finally:
        tempfile.tempdir = None
    return sorted(set(os.listdir(folder)) - before)


def others(doc, campbell, model, t700, runup):
    path = doc.FileName
    left = left_behind(lambda: results.store_result(doc, "CampbellResult", campbell))
    check("no temporary file stays after a result has been stored", not left, files=left)
    results.store_result(doc, "NonlinearResult", runup)
    doc.save()
    App.closeDocument(doc.Name)
    doc = App.openDocument(path)
    a, b = results.stored_result(doc, "CampbellResult"), results.stored_result(doc, "NonlinearResult")
    check("results in the document after opening it again", a == json.loads(json.dumps(jobs._jsonable(campbell)))
          and b is not None and b["static"] == json.loads(json.dumps(jobs._jsonable(runup["static"]))),
          rows=len(a["rows"]) if a else 0)
    sizes, lines = {}, {}
    for n, r, t in (("campbell", campbell, None), ("runup", runup, nljobs.table(runup))):
        for ext in ("json", "csv", "mat"):
            f = os.path.join(OUT, "%s.%s" % (n, ext))
            if os.path.exists(f):
                os.remove(f)
            jobs.export_result(r, f, None if ext == "json" else t)
            sizes["%s.%s" % (n, ext)] = os.path.getsize(f)
        with open(os.path.join(OUT, n + ".csv"), encoding="utf-8") as fh:
            lines[n] = [len(fh.read().splitlines()) - 1, len((t or jobs.table(r))[1])]
    check("export as JSON, CSV and MAT", min(sizes.values()) > 200 and all(a == b > 0 for a, b in lines.values()),
          sizes=sizes, rows=lines)
    # ---- cancelled run
    begun = []

    def progress(f, text=""):
        if f > 0.02 and not begun:
            begun.append(time.time())
    t0 = time.time()
    e = error_of(jobs.campbell_job, t700[0], rpm1=49170.0, step=100.0, progress=progress, cancel=lambda: bool(begun))
    wait = time.time() - (begun[0] if begun else t0)
    check("a cancelled run ends the program", e.startswith("Cancelled") and wait < 3.0, seconds=wait, error=e)
    # ---- messages
    b1 = doc.getObject("BearingSupport001")
    b1.UseCoefTable, b1.CoefTable = True, ["0 1.5e6"]
    doc.recompute()
    empty = App.newDocument("empty_document")
    old = os.environ.get("RD_ROTORDYN_EXE")
    got = dict(table=error_of(docmodel.build_model, doc), rotor=error_of(docmodel.build_model, empty),
               case=error_of(nljobs.nonlinear_job, model, {}, "NO SUCH", nljobs.default_settings(12000.0)),
               speeds=error_of(jobs.unbalance_job, t700[0], cases=dict(all=[u.name for u in t700[0].unbalances])))
    os.environ["RD_ROTORDYN_EXE"] = os.path.join(OUT, "no_such_program.exe")
    got["program"] = error_of(jobs.modes_job, model, 0.0, 4)
    if old is None:
        del os.environ["RD_ROTORDYN_EXE"]
    else:
        os.environ["RD_ROTORDYN_EXE"] = old
    want = dict(table="need 3 (rpm k c) or 9 values", rotor="no Rotor object", case="unknown unbalance case 'NO SUCH'",
                speeds="rotors with different speeds", program="the program rotordyn was not found")
    check("messages of wrong input", all(want[k] in got[k] for k in want), **got)
    App.closeDocument(empty.Name)
    App.closeDocument(doc.Name)


def example(rel_path):
    doc = App.openDocument(locations.test_model(rel_path), True)
    m, rep = docmodel.build_model(doc)
    App.closeDocument(doc.Name)
    return m, rep


def main():
    doc, m, rep = rig()
    p400, t700, sfd = (example(p) for p in ("p400/p400.FCStd", "t700/t700.FCStd", "f404_3pt_sfd/f404_3pt_sfd.FCStd"))
    with ThreadPoolExecutor(4) as pool:
        c = pool.submit(analyses, "f404", m, rep["cases"])
        todo = [pool.submit(analyses, n, x[0], x[1]["cases"]) for n, x in (("p400", p400), ("t700", t700))]
        todo += [pool.submit(refined, n, x[0], x[1]["cases"]) for n, x in (("f404", (m, rep)), ("t700", t700))]
        todo.append(pool.submit(narrow_peaks, p400[0], p400[1]["cases"]))
        run = pool.submit(film, sfd[0], sfd[1]["cases"])
        c, run = c.result(), run.result()
        for t in todo:
            t.result()
    tables(doc)
    supports(doc)
    histories(run, sfd)
    others(doc, c, m, t700, run)
    REP["ok"] = all(v["ok"] for v in REP["checks"].values())


try:
    main()
except Exception:
    import traceback
    REP["traceback"] = traceback.format_exc()
    print(REP["traceback"])
REP["runtime_s"] = time.time() - T0
with open(os.path.join(OUT, "lateral_values.json"), "w") as fh:
    json.dump(jobs._jsonable(VALUES), fh)
with open(os.path.join(OUT, "headless_lateral_report.json"), "w") as fh:
    json.dump(REP, fh, indent=1, default=str)
print("RDTEST %s (%d checks, %.0f s)" % ("ALL OK" if REP["ok"] else "FAILED", len(REP["checks"]), REP["runtime_s"]))
sys.stdout.flush()
os._exit(0 if REP["ok"] else 1)
