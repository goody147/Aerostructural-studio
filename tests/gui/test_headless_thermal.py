# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""Headless test (freecadcmd) of the thermal-bow objects and of their studies with the program rotordyn.

    <FC>/bin/freecadcmd.exe test_headless_thermal.py        -> out/thermal/headless_thermal_report.json

(1) documents without thermal objects (examples/t700/t700.FCStd, examples/p400/p400.FCStd) open without thermal
    objects, no object gains a property from the thermal modules, and the input deck of the model is that of the same
    example with the thermal objects added;
(2) thermal objects from a case (rdgui.example_thermal) and back: the case read from the document equals the case;
(3) save, close, reopen: objects, tables and settings are restored;
(4) the studies of examples/*/*_thermal.FCStd, computed again: every run, curve and margin of the result stored in the
    document;
(5) a short study of the P400 example: two flow forms, ranges, samples, a restart time, thermal materials; the run
    folder with the deck; cancelled run; errors of the input with the names of the document;
(6) result stored in the document, saved, reopened, read back, exported.
"""
import json
import os
import re
import sys
import tempfile
import time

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
OUT = os.path.join(os.environ.get("RD_TEST_OUT") or os.path.join(HERE, "out"), "thermal")
os.makedirs(OUT, exist_ok=True)

import FreeCAD as App  # noqa: E402
import numpy as np  # noqa: E402

from rdgui import docmodel, example_thermal, jobs, objects as O, solver  # noqa: E402
from rdgui import thermal as TH, thermalcase as TC  # noqa: E402

REP = dict(ok=False, checks={})
T0 = time.time()


def check(name, ok, **extra):
    REP["checks"][name] = dict(ok=bool(ok), **extra)
    print("RDTEST %-88s %s %s" % (name, "OK" if ok else "FAIL", json.dumps(extra, default=str)[:300]))
    return ok


def close(a, b, tol=1e-9):
    if isinstance(a, dict) and isinstance(b, dict):
        return set(a) == set(b) and all(close(a[k], b[k], tol) for k in a)
    if isinstance(a, (list, tuple)) and isinstance(b, (list, tuple)):
        return len(a) == len(b) and all(close(x, y, tol) for x, y in zip(a, b))
    if isinstance(a, bool) or isinstance(b, bool) or a is None or b is None or isinstance(a, str):
        return a == b
    return abs(float(a) - float(b)) <= tol * max(1.0, abs(float(a)), abs(float(b)))


def rel(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    if a.shape != b.shape:
        return float("inf")
    return float(np.abs(a - b).max() / (np.abs(b).max() or 1.0)) if b.size else 0.0


def deck_difference(a, b):
    """Largest relative difference of the numbers of two decks with the same words (inf: other words). The first line
    has the name of the model; a stored document rounds the last digit of a number."""
    ta, tb = (re.findall(r"[^\s,{}*]+", t.split("\n", 1)[1]) for t in (a, b))
    d = 0.0 if len(ta) == len(tb) else float("inf")
    for p, q in zip(ta, tb):
        if p != q:
            try:
                d = max(d, abs(float(p) / float(q) - 1.0))
            except ValueError:
                return float("inf")
    return d


def case_core(c):
    c = TC.normalise(c)
    c.pop("settings")
    return c


def error_of(fn):
    """Message of the error that fn raises ('' if there is none)."""
    try:
        fn()
    except (ValueError, solver.SolverError) as e:
        return str(e)
    return ""


def compare(new, ref):
    """Largest differences of a study from its stored result: thermal part, run-up."""
    a = [rel(new["t"], ref["t"]), rel(new["x"], ref["x"]), rel(new["unbalance_gmm"], ref["unbalance_gmm"])]
    a += [rel(new["band"][k], ref["band"][k]) for k in ("lo_um", "hi_um", "peak_um", "t_peak")]
    a += [rel(new[w]["shape_peak_um"], ref[w]["shape_peak_um"]) for w in ("upper", "lower")]
    for w in ("upper", "lower"):
        ma, mb = ({m["name"]: m for m in r[w]["margins"]} for r in (new, ref))
        a += [rel([ma[n][k] for n in mb], [mb[n][k] for n in mb]) for k in ("bow", "t", "margin")]
    for f in ref["forms"]:
        ca, cb = new["centre"][f], ref["centre"][f]
        a += [rel(ca[k], cb[k]) for k in ("peak_um", "shape_peak_um", "dT_peak_K", "dT_hist_K", "T_mean", "t_peak")]
        a += [rel(ca["casing"][n], cb["casing"][n]) for n in cb["casing"]]
        a += [rel(new["sensitivity"][f][k]["peak_um"], ref["sensitivity"][f][k]["peak_um"]) for k in ref["knobs"]]
    b = []
    for ra, rb in zip(new["runup"]["runs"].values(), ref["runup"]["runs"].values()):
        b += [rel(ra[k], rb[k]) for k in ("bow_um", "peak_um", "rpm_peak")]
        # the speeds next to a peak come from an interpolation of the response, so that they and the values at them
        # differ more than the peak when the sketches of the document are solved again
        b += [0.1 * rel(ra[k], rb[k]) for k in ("amp_max_um", "rel_max_um")]
    return max(a), max(b)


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


def short_study(doc, path):
    """Checks (5) and (6) on the P400 example."""
    model, rep = docmodel.build_model(doc)
    bow, film = TH.first_of(doc, "ThermalBow"), TH.first_of(doc, "ThermalFilm")
    s = dict(t_end=600.0, dt=10.0, out_every=3, band_runs="oat", rpm_step=2000.0, workers=4, lhs=32, restart_time=300.0)
    case = TH.case_from_doc(doc, rep, settings=s)
    folder = os.path.join(OUT, "run_p400")
    seen = []
    res = TC.thermal_job(model, case, lambda f, txt: seen.append(f), None, folder)
    pk = [res["centre"][f]["peak"] for f in res["forms"]]
    b = res["band"]["peak_um"]
    check("both flow forms run by default", res["forms"] == ["cellular", "stagnant_cap"], forms=res["forms"])
    check("the range contains the runs with the recommended values of both forms", b[0] < min(pk) and b[1] > max(pk)
          and res["band"]["runs"] == 2 + 2 * 2 * len(res["knobs"]), band_um=b, centers_um=pk, runs=res["band"]["runs"])
    check("the upper estimate has the larger bow", pk[1] > pk[0], ratio=pk[1] / pk[0])
    check("the warnings name the rotor inside a casing", any(
        "Design against the upper estimate (stagnant-cap distribution)" in w for w in res["warnings"]),
          n=len(res["warnings"]))
    check("the warnings name the region with its label", any(w.startswith("Region shaft tunnel:")
                                                             for w in res["warnings"]))
    check("deck and result files in the run folder; progress to 1", os.path.isfile(folder + "/thermal.rdk")
          and os.path.isfile(folder + "/thermal_results/STUDY_runs.csv") and seen[0] == 0.0 and seen[-1] == 1.0)
    check("samples: percentiles in order, one row of statistics per input and for the two other columns",
          res["lhs"]["n"] == 32 and res["lhs"]["percentiles_um"] == sorted(res["lhs"]["percentiles_um"])
          and len(res["lhs"]["stats"]) == len(res["knobs"]) + 2, percentiles_um=res["lhs"]["percentiles_um"])
    check("restart at the given time", res["runup"]["t"] == 300.0 and len(res["runup"]["runs"]) == 3)
    text = TC.summary_lines(res)
    check("summary: range, forms, margins, run-ups, samples", len(text) >= 10 and any("samples" in t for t in text)
          and any("clearance impeller (assumed)" in t for t in text), lines=len(text))
    few = dict(s, lhs=0, band_runs="centre")
    bows = [res["centre"]["cellular"]["peak"]]
    for line in ("steel_p400 in718 eps=0.4", "steel_p400 k=11.4 rho=8200 eps=0.4"):
        bow.Materials = [line]
        bows.append(TC.thermal_job(model, TH.case_from_doc(doc, rep, settings=few))["centre"]["cellular"]["peak"])
    check("thermal material of the study: another class, and values that replace those of the class",
          len(set(bows)) == 3, bow_um=bows)
    # ------------------------------------------------------------------ errors with the names of the document

    def deck():
        return TC.study_deck(model, TH.case_from_doc(doc, rep))
    for lines, words in ((["steel_p400 brass"], ("brass", "steel_p400")), (["iron steel"], ("iron", "steel_p400"))):
        bow.Materials = lines
        e = error_of(deck)
        check("error: thermal material %r" % lines[0], all(w in e for w in words), message=e)
    bow.Materials = []
    for lines, words in ((["eps 0.4"], ("eps 0.4",)), (["paint 0.4 0.5"], ("paint", "casing_ratio"))):
        film.Ranges = lines
        e = error_of(deck)
        check("error: range %r" % lines[0], film.Label in e and all(w in e for w in words), message=e)
    film.Ranges = []
    diameter = film.CasingDiameter.Value
    film.CasingDiameter = 0.0
    e = error_of(deck)
    check("error: annulus without a casing diameter", film.Label in e and "casing diameter" in e, message=e)
    film.CasingDiameter = 10.0
    e = error_of(lambda: TC.thermal_job(model, TH.case_from_doc(doc, rep, settings=s)))
    check("error of the program: casing smaller than the rotor; the message names the deck", "thermal.rdk" in e,
          message=e)
    film.CasingDiameter = diameter
    t0 = time.time()
    try:
        TC.thermal_job(model, dict(case, settings=dict(case["settings"], lhs=2000)), None,
                       lambda: time.time() - t0 > 1.0)
        cancelled = False
    except solver.Cancelled:
        cancelled = True
    check("cancelled run", cancelled, seconds=time.time() - t0)
    # ------------------------------------------------------------------ (6) result stored in the document
    left = left_behind(lambda: TH.store_result(doc, bow, res))
    check("no temporary file stays after a result has been stored", not left, files=left)
    doc.save()
    App.closeDocument(doc.Name)
    doc = App.openDocument(path)
    back = TH.stored_result(doc)
    check("result stored in the document, read back after reopening", back == json.loads(json.dumps(res)),
          summary=TH.first_of(doc, "ThermalBow").ResultSummary)
    sizes = {}
    for ext in ("json", "csv", "mat"):
        sizes[ext] = os.path.getsize(jobs.export_result(back, os.path.join(OUT, "thermal_export." + ext)))
    hdr, rows = TC.table(back)
    check("export .json / .csv / .mat", len(rows) == len(back["t"]) and len(hdr) == 3 + 5 * len(back["forms"])
          and min(sizes.values()) > 1000, columns=len(hdr), rows=len(rows), bytes=sizes)
    return doc


def main():
    for name in ("t700", "p400"):
        # ------------------------------------------------------ (1) documents without thermal objects
        doc = App.openDocument(os.path.join(ROOT, "examples", name, name + ".FCStd"))
        props = {o.Name: sorted(o.PropertiesList) for o in doc.Objects}
        m_old, _ = docmodel.build_model(doc)
        thermal_props = [p for o in doc.Objects for p in o.PropertiesList if "Thermal" in p]
        check("%s: document without thermal objects opens; no thermal object, no thermal property" % name,
              not TH.th_objects(doc) and not thermal_props, objects=len(doc.Objects))
        check("%s: property lists unchanged after the model build" % name,
              props == {o.Name: sorted(o.PropertiesList) for o in doc.Objects})
        App.closeDocument(doc.Name)
        path = os.path.join(OUT, name + "_thermal_test.FCStd")
        doc = TH.build_example(name, path, name + "_thermal_test")
        m_new, rep = docmodel.build_model(doc)
        d = deck_difference(m_old.deck(), m_new.deck())
        check("%s: input deck of the model with the thermal objects = that of the old document" % name, d < 1e-12,
              difference=d)
        # -------------------------------------------------------------- (2) case -> objects -> case
        ref = getattr(example_thermal, name + "_case")()
        got = TH.case_from_doc(doc, rep)
        a, b = case_core(ref), case_core(got)
        for r in a["regions"] + b["regions"] + a["cavities"] + b["cavities"]:    # an open span ends at the rotor ends
            r.pop("x0"), r.pop("x1")
        check("%s: case read from the document = case of the example" % name, close(a, b, 1e-6),
              regions=len(b["regions"]), cavities=len(b["cavities"]))
        check("%s: settings stored on the study object" % name, close(ref["settings"], got["settings"], 1e-9))
        check("%s: flow form 'both' is the default of a new film region" % name,
              all(f.FlowForm == "Both" for f in TH.th_objects(doc, "ThermalFilm"))
              and TH.ThermalFilm.PROPS[6][4][0] == "Both" and TC.default_region()["flow_form"] == "both"
              and TC.default_region()["o1"] == 1.0)
        # -------------------------------------------------------------- (3) save, close, reopen
        doc.recompute()
        doc.save()
        App.closeDocument(doc.Name)
        doc = App.openDocument(path)
        got2 = TH.case_from_doc(doc, docmodel.build_model(doc)[1])
        check("%s: thermal objects restored after reopening, same case" % name,
              close(case_core(got), case_core(got2), 1e-12) and close(got["settings"], got2["settings"]),
              types=sorted(O.rd_type(o) for o in TH.th_objects(doc)))
        check("%s: film regions have a shape (casing tube) after recompute" % name,
              not any(f.Shape.isNull() for f in TH.th_objects(doc, "ThermalFilm")))
        # -------------------------------------------------------------- (4) the stored studies
        stored = App.openDocument(os.path.join(ROOT, "examples", name, name + "_thermal.FCStd"))
        ms, rs = docmodel.build_model(stored)
        res = TC.thermal_job(ms, TH.case_from_doc(stored, rs, settings=dict(workers=4)))
        res0 = TH.stored_result(stored)
        d1, d2 = compare(res, res0)
        check("%s: study of the document, computed again: bow, temperatures, margins, sensitivity" % name,
              d1 < 1e-8 and res["forms"] == res0["forms"] and res["band"]["runs"] == res0["band"]["runs"],
              difference=d1, runs=res["band"]["runs"], seconds=res["runtime_s"], band_um=res["band"]["peak_um"])
        check("%s: study of the document, computed again: run-up of the bowed rotor" % name, d2 < 1e-6, difference=d2)
        App.closeDocument(stored.Name)
        if name == "p400":
            doc = short_study(doc, path)
        App.closeDocument(doc.Name)
    REP["ok"] = all(v.get("ok", False) for v in REP["checks"].values())


try:
    main()
except Exception:
    import traceback
    REP["traceback"] = traceback.format_exc()
    print(REP["traceback"])
REP["runtime_s"] = time.time() - T0
with open(os.path.join(OUT, "headless_thermal_report.json"), "w") as fh:
    json.dump(REP, fh, indent=1, default=str)
print("RDTEST %s (%d checks, %.0f s)" % ("ALL OK" if REP["ok"] else "FAILED", len(REP["checks"]), REP["runtime_s"]))
sys.stdout.flush()
os._exit(0 if REP["ok"] else 1)
