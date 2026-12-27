# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""Headless test (freecadcmd) of the engine examples with 3-D structural models: the P400-class micro turbojet and the
T700-class turboshaft of examples/p400 and examples/t700.

    <FC>/bin/freecadcmd.exe test_headless_engines.py      -> out/engines/headless_engines_report.json

(1) each document is built from its sketches, saved, closed and opened again; its model is that of the document in
    examples/;
(2) critical speeds of the two rotors of the T700 on ground bearings against the published ones (NASA/TM-2010-216094 and
    NASA CR-159586);
(3) values of this program against its stored ones (ref/engines.json): masses; modes at rest; crossings of the forward
    modes with the speed line of each rotor, attributed to a rotor by its share of the lateral amplitude (P400 >= 0.6,
    T700 >= 0.5); P400: force through the clamp band with the G2.5 unbalance; T700: damping ratios at the critical
    speeds with the squeeze film dampers, and three variants of the model (casing clamped, rotors on ground bearings,
    two-segment shaft of the power turbine);
(4) P400: no critical speed of the rotor between idle and the largest speed.
The report holds the values of the run in the form of ref/engines.json.
"""
import dataclasses
import json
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
OUT = os.path.join(os.environ.get("RD_TEST_OUT") or os.path.join(HERE, "out"), "engines")
os.makedirs(OUT, exist_ok=True)

import FreeCAD as App  # noqa: E402
import numpy as np  # noqa: E402

from rdgui import deckmodel as D, docmodel, example_engines as EX, jobs, locations, objects as O, solver  # noqa: E402

RPM = np.pi / 30.0
REP = dict(ok=False, checks={}, values=dict(p400={}, t700={}))
T0 = time.time()
POOL = ThreadPoolExecutor(8)
GROUPS_P400 = {"ROT": ["ROT"], "TUN": ["TUN"], "CAS": ["CAS"]}
PT = ["PT", "PT_T1", "PT_T2"]
GROUPS_T700 = {"GG": ["GG"], "PT": PT, "CAS": ["CAS"]}
# published critical speeds in rpm of the gas generator (NASA/TM-2010-216094, Table 1) and of the power turbine (NASA
# CR-159586). The supports of the gas generator were fitted to its first three, the shaft of the power turbine to both
PUBLISHED = {"GG": [6260.0, 12700.0, 26600.0, 76600.0], "PT": [8500.0, 13740.0]}
LIMIT = 1e-6                    # largest accepted relative difference from a stored value
with open(locations.ref("engines.json"), encoding="utf-8") as fh:
    REF = json.load(fh)


def check(name, ok, **extra):
    REP["checks"][name] = dict(ok=bool(ok), **extra)
    print("RDTEST %-84s %s %s" % (name, "OK" if ok else "FAIL", json.dumps(extra, default=str)[:300]))
    return ok


def leaves(x, name=""):
    """(name, value) of the numbers and texts of a structure of dictionaries and lists."""
    if isinstance(x, (dict, list)):
        for k, v in x.items() if isinstance(x, dict) else enumerate(x):
            yield from leaves(v, "%s/%s" % (name, k))
    else:
        yield name, x


def stored(engine, name, values):
    """Values of this run (numbers and texts in dictionaries and lists) against those of ref/engines.json."""
    REP["values"][engine][name] = values
    a, b = dict(leaves(values)), dict(leaves(REF.get(engine, {}).get(name, {})))
    same = bool(a) and a.keys() == b.keys() and all(a[k] == b[k] for k in a if isinstance(a[k], str))
    d = max((abs(a[k] / b[k] - 1.0) for k in a if not isinstance(a[k], str)), default=0.0) if same else None
    check("%s: %s" % (engine.upper(), name), same and d <= LIMIT, values=len(a), largest_difference=d)


def rebuilt(doc, name, stored):
    """The document saved, closed and opened again; its model, and the largest difference to the stored document."""
    path = os.path.join(OUT, name + ".FCStd")
    doc.saveAs(path)
    App.closeDocument(doc.Name)
    doc = App.openDocument(path)
    model, rep = docmodel.build_model(doc)
    old = App.openDocument(os.path.join(ROOT, "examples", stored), True)
    m0, _ = docmodel.build_model(old)
    App.closeDocument(old.Name)
    a, b = numbers(model), numbers(m0)
    d = max((abs(x - y) / max(abs(x), abs(y)) for x, y in zip(a[0], b[0]) if x != y), default=0.0)
    check("%s: built, saved, reopened: the model of examples/%s" % (name, stored), a[1] == b[1]
          and len(a[0]) == len(b[0]) and d < 1e-9, values=len(a[0]), difference=d)
    solve = [o.solve() for o in doc.Objects if o.TypeId.startswith("Sketcher::SketchObject")]
    check("%s: every sketch is solved and fully constrained" % name, solve and not any(solve) and all(
        o.FullyConstrained for o in doc.Objects if o.TypeId.startswith("Sketcher::SketchObject")), sketches=len(solve))
    return doc, model, rep


def numbers(model):
    """The numbers of a model in a fixed order, and its texts."""
    num, text = [], []

    def walk(x):
        if hasattr(x, "to_dict"):
            x = x.to_dict()
        if isinstance(x, dict):
            for k in x:
                walk(x[k])
        elif isinstance(x, (list, tuple)):
            for v in x:
                walk(v)
        elif isinstance(x, (int, float)) and not isinstance(x, bool):
            num.append(float(x))
        else:
            text.append(str(x))
    for k in ("materials", "shafts", "points", "disks", "links", "unbalances", "sensors"):
        q = getattr(model, k)
        for v in q.values() if isinstance(q, dict) else q:
            walk(dataclasses.asdict(v))
    return num, text


def shares(mode, groups):
    """{group: share of the group in the sum of the mean squared lateral amplitudes per station}"""
    tot = {}
    for g, bodies in groups.items():
        a = [np.abs(np.asarray(mode["shape"][b][c]["re"]) + 1j * np.asarray(mode["shape"][b][c]["im"])) ** 2
             for b in bodies if b in mode["shape"] for c in "yz"]
        if a:
            tot[g] = 2.0 * float(np.concatenate(a).mean())
    s = sum(tot.values())
    return {g: v / s for g, v in tot.items()}


def body_of(sh, casing="CAS"):
    """Body of a mode: the one with the largest share, except that a mode whose casing moves with 0.3 of the largest
    mean square or more belongs to the casing."""
    best = max(sh, key=sh.get)
    return casing if casing in sh and sh[casing] >= 0.3 * sh[best] else best


def standstill(model, groups, fmax):
    """[(frequency, body, share of the body)] of the lateral modes at rest, one for each pair of planes"""
    out = []
    for m in jobs.modes_job(model, 0.0, 60, fmax)["modes"]:
        sh = shares(m, groups)
        b = body_of(sh)
        if not out or abs(m["hz"] - out[-1][0]) > 0.5:
            out.append((m["hz"], b, sh[b]))
    return out


def crossings(model, groups, rotors, rpms, nmodes, fmax, smallest):
    """{rotor: [(reference speed, share)]}: crossings of the forward modes with the speed line of the rotor, for the
    modes of which the rotor has at least the smallest share. rotors: {rotor: its shaft}"""
    a = D.campbell(model, "WHIRL", rpms, nmodes, fmax)
    a.lines.append("@SHAFT_ORDERS {%s}" % "} @SHAFT_ORDERS {".join("%s, 1" % model.names()[s] for s in rotors.values()))
    with solver.run(model.deck([a]), threads=2) as r:
        t = r.table("WHIRL_shaft_crossings").rows()
    out = {g: [] for g in rotors}

    def one(q):
        rotor = next(g for g, s in rotors.items() if model.names()[s] == q["shaft"])
        rpm, hz = q["speed"] / RPM, q["frequency_hz"]
        modes = [m for m in jobs.modes_job(model, rpm, nmodes, fmax)["modes"] if m["fwd_frac"] > 0.5]
        m = min(modes, key=lambda m: abs(m["hz"] - hz))
        return rotor, rpm, shares(m, groups).get(rotor, 0.0), abs(m["hz"] / hz - 1.0)
    for rotor, rpm, s, d in map(one, t):
        if d > 1e-5:
            raise RuntimeError("no forward mode at the crossing %.3f rpm" % rpm)
        if s >= smallest:
            out[rotor].append((rpm, s))
    return {g: sorted(v) for g, v in out.items()}


# =================================================================================================== P400
def p400():
    doc, model, rep = rebuilt(EX.build_p400(None, "p400_test"), "p400", "p400/p400.FCStd")
    total, rotor = mass(model)
    stored("p400", "mass of the engine and of the rotor [kg]", dict(engine=total, rotor=rotor["ROT"]))
    st = POOL.submit(standstill, model, GROUPS_P400, 3000.0)
    fc = POOL.submit(crossings, model, GROUPS_P400, {"ROT": "ROT"}, np.arange(0.0, 200001.0, 5000.0), 30, 4000.0, 0.6)
    cases = {c: [u.name for u in model.unbalances if u.name.startswith(c)] for c in ("static", "couple")}
    fu = POOL.submit(jobs.unbalance_job, model, 1000.0, 100000.0, 250.0, cases, disks=False, sensors=False,
                     refine=True)
    st = st.result()
    stored("p400", "lateral modes at rest below 3 kHz [Hz]", dict(hz=[a[0] for a in st], body=[a[1] for a in st]))
    rot = [r for r, _ in fc.result()["ROT"]]
    stored("p400", "forward critical speeds of the rotor [rpm]", rot)
    check("P400: no critical speed of the rotor between idle and the largest speed", len(rot) == 3
          and rot[1] < EX.P400_RPM_IDLE and rot[2] > EX.P400_RPM_MAX, crossings=rot)
    u, force = fu.result(), {}
    x = np.asarray(u["rpm"])
    for c in cases:
        f = np.asarray(u["cases"][c]["F:MNT"]["amp"])
        i = int(np.where((x >= EX.P400_RPM_IDLE) & (x <= EX.P400_RPM_MAX), f, -1.0).argmax())
        force[c] = dict(unbalance_g_mm=1e6 * sum(a.U for a in model.unbalances if a.name in cases[c]), rpm=float(x[i]),
                        force_N=float(f[i]))
    stored("p400", "largest force through the clamp band between idle and the largest speed, G2.5", force)
    App.closeDocument(doc.Name)


def mass(model):
    """(mass of the model, {shaft: mass with its disks})"""
    with solver.run(model.deck([D.model_data("DATA")])) as r:
        q = r.table("DATA_bodies")
        m = {b: float(v) for b, v in zip(q["body"], q["mass"])}
    return sum(m.values()), {k: m[v] for k, v in model.names().items() if v in m}


# =================================================================================================== T700
def variant(name, **kw):
    """Model of a variant of the T700 without the dampers."""
    doc = EX.build_t700(None, name, **kw)
    for b in O.rd_objects(doc, "BearingSupport"):
        b.SFD = False
    doc.recompute()
    model = docmodel.build_model(doc)[0]
    App.closeDocument(doc.Name)
    return model


def t700():
    doc, damped, rep = rebuilt(EX.build_t700(None, "t700_test"), "t700", "t700/t700.FCStd")
    App.closeDocument(doc.Name)
    stored("t700", "mass of the engine [kg]", mass(damped)[0])
    grid = np.arange(0.0, 1.1001, 0.025) * EX.NG_DES
    wide = np.arange(0.0, 1.9001, 0.025) * EX.NG_DES
    both = {"GG": "GG", "PT": "PT"}
    models = {k: variant("t700_" + k, **kw) for k, kw in dict(
        mounts={}, clamped=dict(mounts="clamped"), ground=dict(mounts="ground"),
        two_ground=dict(pt="twoseg", mounts="ground", rotors="pt"), two_mounts=dict(pt="twoseg")).items()}
    runs = {k: POOL.submit(crossings, m, GROUPS_T700, {"PT": "PT"} if k == "two_ground" else both,
                           *((wide, 60, 1500.0) if "ground" in k else (grid, 60, 1200.0)), 0.5)
            for k, m in models.items()}
    st = [a for a in standstill(models["mounts"], GROUPS_T700, 560.0)
          if a[1] in ("GG", "PT") and a[2] >= 0.5 and a[0] < 500.0]
    stored("t700", "lateral modes of the rotors at rest below 500 Hz [Hz]",
           dict(hz=[a[0] for a in st], body=[a[1] for a in st]))
    title = dict(mounts="engine on its mounts", clamped="casing clamped", ground="rotors on ground bearings",
                 two_ground="two-segment shaft on ground bearings",
                 two_mounts="two-segment shaft, engine on its mounts")
    line = {"GG": 1.0, "PT": EX.PT_RATIO}                      # speed of the rotor relative to the reference speed
    speeds = {k: {g: [line[g] * r for r, _ in v] for g, v in runs[k].result().items()} for k in title}
    for k in title:
        stored("t700", "critical speeds of the rotors, %s [rpm]" % title[k], speeds[k])
    for g, name in (("GG", "gas generator"), ("PT", "power turbine")):
        d = [a / b - 1.0 for a, b in zip(speeds["ground"][g], PUBLISHED[g])]
        check("T700: critical speeds of the %s on ground bearings within 1 %% of the published ones" % name,
              len(d) == len(PUBLISHED[g]) and max(map(abs, d)) < 0.01, rpm=speeds["ground"][g], published=PUBLISHED[g],
              difference=d)

    def one(g, rpm):
        """The forward mode of a rotor next to its speed line at one of its critical speeds, with the dampers."""
        modes = [m for m in jobs.modes_job(damped, rpm / line[g], 60, 700.0)["modes"]
                 if m["fwd_frac"] > 0.5 and body_of(shares(m, GROUPS_T700)) == g]
        m = min(modes, key=lambda m: abs(m["hz"] - rpm / 60.0))
        return dict(rotor=g, rpm=rpm, hz=m["hz"], zeta=m["zeta"])
    points = [("GG", r) for r in speeds["mounts"]["GG"][:3]] + [("PT", r) for r in speeds["mounts"]["PT"][:2]]
    stored("t700", "damped forward modes at the critical speeds, engine on its mounts",
           list(POOL.map(lambda p: one(*p), points)))


try:
    p400()
    REP["p400_s"] = time.time() - T0
    t700()
    REP["ok"] = all(v["ok"] for v in REP["checks"].values())
except Exception:
    import traceback
    REP["traceback"] = traceback.format_exc()
    print(REP["traceback"])
REP["runtime_s"] = time.time() - T0
with open(os.path.join(OUT, "headless_engines_report.json"), "w") as fh:
    json.dump(REP, fh, indent=1, default=str)
print("RDTEST %s (%d checks, %.0f s)" % ("ALL OK" if REP["ok"] else "FAILED", len(REP["checks"]), REP["runtime_s"]))
sys.stdout.flush()
os._exit(0 if REP["ok"] else 1)
