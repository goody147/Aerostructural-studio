# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""Runs the tests of an unpacked package, or of the source tree, and writes one report.

    <FreeCAD>/bin/python.exe tests/run_package_tests.py [step ...] [--fem] [--freecad <folder>] [--out <folder>]

Steps (all of them if none is named):
    decks      the program computes the example decks of cpp/examples, and a copy of one with Korean letters and
               spaces in its path; the results are compared with the stored values tests/ref/example_decks.json
    page       the program serves its page without a window; an example is selected, checked and run with another
               input value, and its report is read
    words      only in a package with a language model (folder llm): one request in words through the page of this
               package, which has one conversation and one run more afterwards
    headless   the tests of the workbench without a window (tests/gui/test_headless_*.py)
    convert    the tests of the support conversion (tests/convert/t5, t6 and t9, with small CalculiX runs)
    gui        the tests that open the window of FreeCAD (tests/gui/test_gui_*.FCMacro)
--fem      adds the finite-element models of a squirrel cage and of a user solid to the step gui (14 minutes)
--freecad  folder of FreeCAD (default: that of the Python that runs this script)
--out      folder of the results (default: out beside this script): new, empty, or that of an earlier run, whose
           results are replaced

FreeCAD runs with copies of the user's settings in the results folder, so that the settings of the user do not change.
The steps decks, page and words need no FreeCAD, and any Python from version 3.9 runs them. The report is
<results>/package_tests.json; the exit code is 0 if every step has passed.
"""
import csv
import filecmp
import json
import os
import re
import shutil
import subprocess
import sys
import time
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
STEPS = ("decks", "page", "words", "headless", "convert", "gui")
# example decks and the parameters that shorten the long ones
DECKS = dict(simple_rotor="", geared_shafts="", rotor_outline="", airplane_wakes="REVS=2",
             basic_static_load="", basic_mechanism="", basic_drive_start="", basic_gear_mesh="",
             basic_planetary_gear="", basic_rotating_blade="", basic_propeller="", basic_hover_rotor="", basic_wing="",
             basic_engine_performance="", basic_rotor_cooling="",
             compare_t700_gas_path="", compare_t700_gas_generator="", compare_t700_power_turbine="",
             compare_p400_gas_path="", t700_fuel_step="", t700_reference_step="", t700_lateral="", t700_runup="",
             t700_thermal_bow="", t700_thermal_study="", p400_lateral="", p400_fuel_cut="T_END=0.02",
             p400_thermal_bow="", p400_thermal_study="", tpe331_flight="T_END=0.5",
             tpe331_fuel_cut_governed="T_END=1.5", tpe331_fuel_cut_hold="T_END=1.5")
COPY = "rotor_outline"             # deck of the copy, and the names of the copy and of the folder of its results
COPY_NAMES = ("회전체 시험/회전체 (1).rdk", "회전체 시험/결과")
PAGE_FOLDER = "복사본 (1)"          # copy of the program and of the examples for the step page
TOLERANCE = 1.0e-6                 # largest accepted difference from a stored value, relative to its column
# request of the step words and the values of a deck for it that was written by hand
REQUEST = ("A steel shaft (diameter 30 mm, length 900 mm, Young's modulus 206 GPa, Poisson's ratio 0.3, density "
           "7850 kg/m^3) turns in two bearings, 50 mm and 850 mm from its left end. Each bearing has a stiffness of "
           "2e6 N/m and a damping of 3000 N s/m in all directions. A steel disk (diameter 200 mm, width 40 mm, "
           "eccentricity 15 um) is 350 mm from the left end. What are the first forward critical speed and the "
           "largest amplitude of the disk up to 10,000 rpm?")
ANSWER = dict(critical_speed_rpm=2321.0, amplitude_um=176.0)


def find_root():
    d = os.environ.get("RDSTUDIO_ROOT") or HERE
    while not os.path.isfile(os.path.join(d, "RotorDyn", "rdgui", "locations.py")):
        if os.path.dirname(d) == d:
            sys.exit("RotorDyn Studio not found above %s: set RDSTUDIO_ROOT" % HERE)
        d = os.path.dirname(d)
    return os.path.abspath(d)


ROOT = find_root()


def option(name, default):
    return sys.argv[sys.argv.index(name) + 1] if name in sys.argv[:-1] else default


def folder(*names):
    """The first of some folders below ROOT that exists (package, source tree)."""
    return next(p for p in (os.path.join(ROOT, *n.split("/")) for n in names) if os.path.isdir(p))


def read_json(path):
    try:
        with open(path, encoding="utf-8") as fh:
            return json.load(fh)
    except (OSError, ValueError) as e:
        return dict(ok=False, error="%s: %s" % (path, e))


def run(command, log, env, cwd=None):
    """Runs a program with its output in a file; returns the exit code and the time in seconds."""
    t = time.time()
    with open(log, "w", encoding="utf-8", errors="replace") as fh:
        code = subprocess.call(command, stdin=subprocess.DEVNULL, stdout=fh, stderr=subprocess.STDOUT, env=env, cwd=cwd)
    return code, round(time.time() - t, 1)


def write_report(out, report):
    with open(os.path.join(out, "package_tests.json"), "w", encoding="utf-8") as fh:
        json.dump(report, fh, indent=1)


def results_folder(path):
    """The folder of the results. One with files, but without the report of an earlier run, is refused: the folders of
    the steps in it are emptied."""
    if os.path.isdir(path) and os.listdir(path) and not os.path.isfile(os.path.join(path, "package_tests.json")):
        sys.exit("%s has files that are not results of these tests: name a new folder with --out" % path)
    os.makedirs(path, exist_ok=True)
    return path


def new_folder(path):
    """An empty folder for the results of a step."""
    if os.path.isdir(path):
        shutil.rmtree(path)
    os.makedirs(path)
    return path


# ------------------------------------------------------------------------------------------------- example decks
def summary(path):
    """{file: {"rows": n, "columns": {name: [last, smallest, largest value]}}} of the result files of a deck. Mode
    shapes are left out because their phase is free, and columns of texts because they have no values. The file
    results.csv has one value in each row: its rows are the columns here. With a parameter study its first column is
    the parameter, whose value then belongs to the name."""
    out = {}
    for f in sorted(os.listdir(path)):
        if not f.endswith(".csv") or f.endswith("_shapes.csv"):
            continue
        with open(os.path.join(path, f), newline="", encoding="utf-8") as fh:
            rows = list(csv.reader(fh))
        if f == "results.csv":
            n, v = rows[0].index("name"), rows[0].index("value")
            rows = [[" ".join(r[:n + 1][::-1]) for r in rows[1:]], [r[v] for r in rows[1:]]]
        columns = {}
        for k, name in enumerate(rows[0]):
            try:
                v = [float(r[k]) for r in rows[1:]]
            except ValueError:
                continue
            v = [x for x in v if x == x]
            if v:
                columns[name] = [v[-1], min(v), max(v)]
        out[f] = dict(rows=len(rows) - 1, columns=columns)
    return out


def differences(got, ref):
    """Largest relative difference of the columns of a deck from the stored ones with its place, and the files or
    columns that are absent or have another length."""
    worst, place, wrong = 0.0, "", []
    for f, r in ref.items():
        if f not in got or got[f]["rows"] != r["rows"]:
            wrong.append(f)
            continue
        for name, v in r["columns"].items():
            w = got[f]["columns"].get(name)
            if w is None:
                wrong.append("%s %s" % (f, name))
                continue
            scale = max(abs(v[1]), abs(v[2]))
            d = max(abs(a - b) for a, b in zip(v, w)) / scale if scale else 0.0
            if d > worst:
                worst, place = d, "%s %s" % (f, name)
    return worst, place, wrong


def decks(out, env, exe):
    ref = read_json(os.path.join(folder("tests/ref", "tests_gui/ref"), "example_decks.json"))
    threads = 4
    jobs = max(1, min(4, (os.cpu_count() or 4) // threads))

    def one(name, deck=None, d=None):
        """A deck, its values against the stored ones, and its report."""
        words = ["-p", DECKS[name]] if DECKS[name] else []
        d = d or os.path.join(out, name)
        code, s = run([exe, deck or os.path.join(examples, name + ".rdk"), "-o", d, "-j", str(threads)] + words,
                      d + ".log", env)
        if code:
            return dict(ok=False, exit_code=code, seconds=s)
        worst, place, wrong = differences(summary(d), ref.get(name, {}))
        if not os.path.isfile(os.path.join(d, "report.html")):
            wrong.append("report.html")
        return dict(ok=name in ref and not wrong and worst < TOLERANCE, difference=worst, place=place, wrong=wrong[:5],
                    seconds=s)

    examples = os.path.join(ROOT, "cpp", "examples")
    deck, results = (os.path.join(out, *n.split("/")) for n in COPY_NAMES)
    os.makedirs(os.path.dirname(deck))
    shutil.copyfile(os.path.join(examples, COPY + ".rdk"), deck)
    with ThreadPoolExecutor(jobs) as pool:
        res = dict(zip(DECKS, pool.map(one, DECKS)))
    return dict(res, korean_path=one(COPY, deck, results))


# ------------------------------------------------------------------------------------------------- page of the program
class Page:
    """The page of a program that runs without a window."""

    def __init__(self, exe, env, log):
        t0, self.base = time.time(), ""
        with open(log, "w", encoding="utf-8") as fh:
            self.process = subprocess.Popen([exe, "--gui", "--no-window"], stdin=subprocess.DEVNULL, stdout=fh,
                                            stderr=subprocess.STDOUT, env=env)
        while not self.base and self.process.poll() is None and time.time() - t0 < 20.0:
            time.sleep(0.1)
            with open(log, encoding="utf-8") as fh:
                self.base = next((ln.split(None, 1)[1].strip() for ln in fh if ln.startswith("page:")), "")
        self.opener = urllib.request.build_opener(urllib.request.ProxyHandler({}))  # without a proxy server

    def ask(self, what, body=None, **words):
        url = self.base + "api/" + what + ("?" + urllib.parse.urlencode(words) if words else "")
        with self.opener.open(url, None if body is None else json.dumps(body).encode("utf-8"), 120) as r:
            return json.loads(r.read().decode("utf-8"))

    def close(self):
        self.process.terminate()
        self.process.wait()


def page(out, env, exe):
    """The page of a copy of the program with the examples and the engine files, whose runs stay in the folder of the
    results: list of the examples, input values of one, a value that is no number, a run with another value, its
    report."""
    root = os.path.join(out, PAGE_FOLDER)
    os.makedirs(os.path.join(root, "bin"))
    copy = shutil.copy2(exe, os.path.join(root, "bin", "rotordyn.exe"))
    for part in ("cpp/examples", "gaspath/data"):
        shutil.copytree(os.path.join(ROOT, part), os.path.join(root, part))
    res, t0 = {}, time.time()

    def check(name, ok, **extra):
        res[name] = dict(ok=bool(ok), seconds=round(time.time() - t0, 1), **extra)

    p = Page(copy, env, os.path.join(out, "page.log"))
    ask = p.ask
    try:
        check("address", p.base)
        listed = {d["name"] for d in ask("list")["examples"]}
        check("examples", listed == set(DECKS), number=len(listed), wrong=sorted(listed ^ set(DECKS))[:5])
        deck = ask("deck", id="examples/simple_rotor.rdk")
        half = 0.5 * float(next(i["value"] for i in deck["inputs"] if i["name"] == "K_BEARING"))
        q = dict(name=deck["name"], text=deck["text"])
        check("model", "report" in ask("check", q))
        wrong = ask("check", dict(q, params=dict(K_BEARING="stiff")))
        check("wrong_value", "K_BEARING" in wrong.get("error", ""), message=wrong.get("error", "")[:100])
        name = ask("run", dict(q, params=dict(K_BEARING=str(half))))["run"]
        state = dict(state="running")
        while state["state"] == "running" and time.time() - t0 < 120.0:
            time.sleep(0.2)
            state = ask("status", run=name)
        check("run", state["state"] == "done", state=state["state"])
        report = ask("report", run=name)
        check("report", dict(report["params"])["K_BEARING"] == half and len(report["results"]) > 1)
    except (OSError, ValueError, KeyError, TypeError, StopIteration) as e:
        check("answer", False, error="%s: %s" % (type(e).__name__, e))
    finally:
        p.close()
    return res


def words(out, env, exe):
    """One request in words: the language model of the package loads, writes a deck that runs, and gives both values."""
    p, t0, res = Page(exe, env, os.path.join(out, "page.log")), time.time(), {}
    try:
        p.ask("model", {})
        model = dict(state="loading")
        while model["state"] == "loading" and time.time() - t0 < 900.0:
            time.sleep(0.5)
            model = p.ask("model")
        res["model"] = dict(ok=model["state"] == "ready", seconds=round(time.time() - t0, 1),
                            **{k: model.get(k) for k in ("name", "device", "message")})
        talk = p.ask("talk", dict(text=REQUEST))["id"]
        t1, state = time.time(), dict(state="working")
        while state["state"] == "working" and time.time() - t1 < 1800.0:
            time.sleep(0.5)
            state = p.ask("talk", id=talk, after=0)
        runs = [e for e in state["events"] if e["type"] == "run" and e["state"] == "done"]
        text = "\n".join(e["text"] for e in state["events"] if e["type"] == "answer")
        values = [float(v) for v in re.findall(r"\d+(?:\.\d+)?", re.sub(r"(?<=\d)[, ](?=\d{3}\b)", "", text))]
        res["run"] = dict(ok=bool(runs), seconds=round(time.time() - t1, 1), state=state["state"])
        for name, x in ANSWER.items():
            res[name] = dict(ok=any(abs(v - x) < 0.003 * x for v in values), seconds=0.0, expected=x)
        with open(os.path.join(out, "answer.txt"), "w", encoding="utf-8") as fh:
            fh.write(REQUEST + "\n\n" + text + "\n")
    except (OSError, ValueError, KeyError, TypeError) as e:
        res["answer"] = dict(ok=False, seconds=round(time.time() - t0, 1), error="%s: %s" % (type(e).__name__, e))
    finally:
        p.close()
    return res


# ------------------------------------------------------------------------------------------------- workbench
START = """# written by run_package_tests.py: runs the test whose path is in RD_TEST_SCRIPT
import os
import sys
import traceback
sys.dont_write_bytecode = True               # the window of FreeCAD does not read PYTHONDONTWRITEBYTECODE
if hasattr(sys.stdout, "reconfigure"):       # for letters of a path outside the code page of the output
    sys.stdout.reconfigure(errors="backslashreplace")
path = os.environ["RD_TEST_SCRIPT"]
try:
    with open(path, encoding="utf-8") as fh:
        code = compile(fh.read(), path, "exec")
    exec(code, dict(globals(), __file__=path))
except Exception:                            # FreeCAD would run the script a second time
    print(traceback.format_exc())
    sys.stdout.flush()
    os._exit(1)
"""


def run_freecad(program, script, folder, log, env):
    """Runs a test in FreeCAD with copies of the settings files of the user. FreeCAD reads no settings file, and
    freecadcmd no script, whose path on the command line has letters outside ASCII. FreeCAD is therefore started in
    `folder` with the names of the copies and of a start script in that folder."""
    source = os.path.join(os.environ.get("APPDATA", ""), "FreeCAD", "v1-1")
    for name in ("user.cfg", "system.cfg"):
        if os.path.isfile(os.path.join(source, name)):
            shutil.copyfile(os.path.join(source, name), os.path.join(folder, name))
    start = "start" + os.path.splitext(script)[1]
    with open(os.path.join(folder, start), "w", encoding="utf-8") as fh:
        fh.write(START)
    return run([program, "--user-cfg", "user.cfg", "--system-cfg", "system.cfg", start], log,
               dict(env, RD_TEST_SCRIPT=script), folder)


def passed(report):
    return dict(ok=bool(report.get("ok")), checks=len(report.get("checks", {})),
                failed=[k for k, c in report.get("checks", {}).items() if not c.get("ok")],
                error=report.get("error") or report.get("traceback"))


def headless(out, env, freecad):
    res = {}
    for name in ("geometry", "lateral", "engines", "multibody", "drivetrain", "thermal"):
        script = os.path.join(folder("tests/gui", "tests_gui"), "test_headless_%s.py" % name)
        code, s = run_freecad(os.path.join(freecad, "bin", "freecadcmd.exe"), script, out,
                              os.path.join(out, name + ".log"), dict(env, RD_TEST_OUT=out))
        res[name] = dict(passed(read_json(os.path.join(out, name, "headless_%s_report.json" % name))), exit_code=code,
                         seconds=s)
    return res


def convert(out, env, python):
    """The tests write into their own folder: they run in a copy."""
    copy = os.path.join(out, "scripts")
    shutil.copytree(folder("tests/convert", "tests_convert"), copy, ignore=shutil.ignore_patterns("*.pre_*", "out"))
    os.makedirs(os.path.join(copy, "out"))
    res = {}
    for name in ("t5_analytic_unit", "t6_fem_unit", "t9_fem_guard"):
        code, s = run([python, os.path.join(copy, name + ".py")], os.path.join(out, name + ".log"), env)
        res[name] = dict(ok=code == 0, exit_code=code, seconds=s)
        report = os.path.join(copy, "out", name + ".json")
        if name != "t5_analytic_unit":
            r = passed(read_json(report))
            res[name].update(r, ok=r["ok"] and code == 0)
    return res


def gui(out, env, freecad, fem):
    res = {}
    runs = [("lateral", "lateral", {}), ("multibody", "multibody", {}), ("thermal", "thermal", {})]
    if fem:
        runs += [("lateral_fem_%s" % k, "lateral", dict(RD_GUI_FEM=k, RD_GUI_PARTS="converter")) for k in ("reference",
                                                                                                          "study")]
    for label, name, more in runs:
        d = new_folder(os.path.join(out, label))
        macro = os.path.join(folder("tests/gui", "tests_gui"), "test_gui_%s.FCMacro" % name)
        code, s = run_freecad(os.path.join(freecad, "bin", "freecad.exe"), macro, d, os.path.join(out, label + ".log"),
                              dict(env, RD_TEST_OUT=d, **more))
        res[label] = dict(passed(read_json(os.path.join(d, "gui_%s_report.json" % name))), exit_code=code, seconds=s)
    return res


# -------------------------------------------------------------------------------------------------
def check_workbench(freecad):
    """Stops if FreeCAD has another version of the workbench than this tree: the tests would load that version."""
    mine = os.path.join(ROOT, "RotorDyn")
    for top in (freecad, os.path.join(os.environ.get("APPDATA", ""), "FreeCAD", "v1-1")):
        other = os.path.join(top, "Mod", "RotorDyn")
        if not os.path.isdir(other) or os.path.samefile(mine, other):
            continue
        a, b = ({os.path.relpath(os.path.join(d, f), t) for d, _, names in os.walk(t) for f in names
                 if f.endswith(".py")} for t in (mine, other))
        differ = sorted(a ^ b) + [f for f in sorted(a & b)
                                  if not filecmp.cmp(os.path.join(mine, f), os.path.join(other, f), shallow=False)]
        if differ:
            sys.exit("%s is another version of the workbench (%d files differ, the first is %s): remove it with "
                     "install_workbench.ps1 -Uninstall and install the one of %s"
                     % (other, len(differ), differ[0], ROOT))


def main():
    sys.stdout.reconfigure(errors="backslashreplace")      # for letters of a path outside the code page of the output
    model = os.path.isfile(os.path.join(ROOT, "llm", "bin", "llama-server.exe"))
    steps = [a for a in sys.argv[1:] if a in STEPS] or [s for s in STEPS if model or s != "words"]
    if "words" in steps and not model:
        sys.exit("no language model in %s" % os.path.join(ROOT, "llm"))
    freecad = os.path.abspath(option("--freecad", os.path.dirname(os.path.dirname(os.path.abspath(sys.executable)))))
    python = os.path.join(freecad, "bin", "python.exe")
    if set(steps) - {"decks", "page", "words"}:
        if not os.path.isfile(os.path.join(freecad, "bin", "freecadcmd.exe")):
            sys.exit("no FreeCAD in %s: give its folder with --freecad, or name the steps decks, page and words"
                     % freecad)
        check_workbench(freecad)
    out = results_folder(os.path.abspath(option("--out", os.path.join(HERE, "out"))))
    sys.path.insert(0, os.path.join(ROOT, "RotorDyn"))
    sys.dont_write_bytecode = True
    from rdgui import locations
    exe = locations.rotordyn_exe()
    if not exe:
        sys.exit("the program rotordyn was not found in %s" % ROOT)
    env = dict(os.environ, RDSTUDIO_ROOT=ROOT, RD_ROTORDYN_EXE=exe, RD_RUNS_DIR=os.path.join(out, "runs"),
               RD_FREECAD_BIN=os.path.join(freecad, "bin"), PYTHONDONTWRITEBYTECODE="1", PYTHONIOENCODING="utf-8")
    version = subprocess.run([exe, "--version"], capture_output=True, text=True).stdout.splitlines()
    report = dict(root=ROOT, freecad=freecad, program=exe, version=version[0] if version else "",
                  started=time.strftime("%Y-%m-%d %H:%M:%S"), ok=False, steps={}, step_seconds={})
    write_report(out, report)
    print("%s\n%s" % (report["version"], exe), flush=True)
    for step in steps:
        d = new_folder(os.path.join(out, step))
        t = time.time()
        r = dict(decks=lambda: decks(d, env, exe), page=lambda: page(d, env, exe), words=lambda: words(d, env, exe),
                 headless=lambda: headless(d, env, freecad), convert=lambda: convert(d, env, python),
                 gui=lambda: gui(d, env, freecad, "--fem" in sys.argv))[step]()
        report["steps"][step] = r
        report["step_seconds"][step] = round(time.time() - t, 1)
        for name, x in r.items():
            shown = [k for k in x if k in ("difference", "values", "checks") or (not x["ok"] and k not in (
                "ok", "seconds"))]
            print("%-9s %-26s %-6s %6.1f s  %s" % (step, name, "ok" if x["ok"] else "FAILED", x["seconds"], ", ".join(
                "%s %s" % (k, "%.1e" % x[k] if k == "difference" else x[k]) for k in shown)), flush=True)
        print("%-9s %d of %d passed in %.0f s" % (step, sum(x["ok"] for x in r.values()), len(r),
                                                  report["step_seconds"][step]), flush=True)
    report["finished"] = time.strftime("%Y-%m-%d %H:%M:%S")
    report["ok"] = all(x["ok"] for r in report["steps"].values() for x in r.values())
    write_report(out, report)
    print("ALL PASSED" if report["ok"] else "FAILED", "- report: %s" % os.path.join(out, "package_tests.json"))
    return 0 if report["ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
