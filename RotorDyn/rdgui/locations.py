# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""Places of the solver program, the run folders and the data files of the workbench.

    rotordyn_exe()   the program rotordyn: environment variable RD_ROTORDYN_EXE, else the path of the settings
                     dialog, else <root>/bin (package), <root>/cpp/build (source tree) or RotorDyn/bin (a workbench
                     copied alone into the Mod folder of FreeCAD), else the search path of the system
    runs_dir()       base folder of the runs: RD_RUNS_DIR, else <root>/runs of a package, else a folder of the
                     temporary folder
    gaspath_dir()    engine files and gas-path data: RD_GASPATH_DIR, else <root>/gaspath
    engine_file(name), propeller_file(name)   data files that a document names
    ref(name)        a stored reference result of the tests, <root>/tests/ref/<name> or tests_gui/ref/<name>

<root> is the folder that holds RotorDyn/: RDSTUDIO_ROOT, else the path in RotorDyn/RDSTUDIO_ROOT.txt, which the
installation script writes when it copies the workbench, else the folder above this one. Every function returns None
or '' for an item that is not there; the caller then says what is needed.
"""
from __future__ import annotations

import json
import os
import shutil
import tempfile

MOD_DIR = os.path.dirname(os.path.dirname(os.path.realpath(os.path.abspath(__file__))))      # .../RotorDyn
EXE_NAME = "rotordyn.exe" if os.name == "nt" else "rotordyn"
PREFERENCES = "User parameter:BaseApp/Preferences/Mod/RotorDyn"


def _norm(p):
    return os.path.abspath(p).replace("\\", "/")


def _local():
    """Paths of one machine (devpaths.local.json beside RotorDyn/), a file that is not a part of the repository."""
    try:
        with open(os.path.join(os.path.dirname(MOD_DIR), "devpaths.local.json"), encoding="utf-8") as fh:
            d = json.load(fh)
        return d if isinstance(d, dict) else {}
    except (OSError, ValueError):
        return {}


def is_root(d):
    return bool(d) and os.path.isfile(os.path.join(d, "RotorDyn", "rdgui", "locations.py"))


def root():
    """Source tree or unpacked package, or None for a workbench copied alone without RDSTUDIO_ROOT."""
    env = os.environ.get("RDSTUDIO_ROOT")
    if env and is_root(env):
        return _norm(env)
    note = os.path.join(MOD_DIR, "RDSTUDIO_ROOT.txt")
    if os.path.isfile(note):
        with open(note, encoding="utf-8-sig") as fh:
            d = fh.read().strip()
        if is_root(d):
            return _norm(d)
    d = os.path.dirname(MOD_DIR)
    return _norm(d) if is_root(d) and any(os.path.isdir(os.path.join(d, s)) for s in ("examples", "tests")) else None


def preference(name):
    """A text of the workbench preferences ('' outside FreeCAD or when it is not set)."""
    try:
        import FreeCAD as App
        return App.ParamGet(PREFERENCES).GetString(name, "")
    except Exception:
        return ""


def set_preference(name, value):
    import FreeCAD as App
    App.ParamGet(PREFERENCES).SetString(name, value or "")


def rotordyn_exe(pref=None):
    """Path of the program rotordyn, '' if it is not found. A path given by RD_ROTORDYN_EXE or by the settings that
    does not exist is not replaced by another copy of the program."""
    given = os.environ.get("RD_ROTORDYN_EXE") or (preference("RotordynExe") if pref is None else pref)
    if given:
        return _norm(given) if os.path.isfile(given) else ""
    r = root()
    for d in ([os.path.join(r, "bin"), os.path.join(r, "cpp", "build")] if r else []) + [os.path.join(MOD_DIR, "bin")]:
        p = os.path.join(d, EXE_NAME)
        if os.path.isfile(p):
            return _norm(p)
    p = shutil.which("rotordyn")
    return _norm(p) if p else ""


def runs_dir(sub=""):
    base = os.environ.get("RD_RUNS_DIR")
    if not base:
        r = root()
        local = _local().get("runs")
        if r and os.path.isdir(os.path.join(r, "bin")):
            base = os.path.join(r, "runs")
        elif local and os.path.isdir(os.path.dirname(local)):
            base = local
        else:
            base = os.path.join(tempfile.gettempdir(), "rdstudio_runs")
    return _norm(os.path.join(base, sub) if sub else base)


def gaspath_dir():
    d = os.environ.get("RD_GASPATH_DIR") or (os.path.join(root(), "gaspath") if root() else "")
    return _norm(d) if d and os.path.isdir(d) else None


def _first(*paths):
    return next((_norm(p) for p in paths if p and os.path.isfile(p)), "")


def engine_file(name):
    """Engine file that a document names: a path, a path relative to <root>, or else the file of that name in
    gaspath/data (documents from another computer); '' if there is none."""
    d = gaspath_dir()
    base = os.path.basename(name.replace("\\", "/")) if name else ""
    return _first(name, os.path.join(root(), name) if root() and name else "",
                  os.path.join(d, "data", base) if d and base else "")


def propeller_file(name):
    """Propeller model that a document names, found in the same way; the models that come with the workbench are in
    RotorDyn/Resources/propellers, each in a folder of its own."""
    parts = name.replace("\\", "/").split("/") if name else []
    return _first(name, os.path.join(root(), name) if root() and name else "",
                  os.path.join(MOD_DIR, "Resources", "propellers", *parts[-2:]) if len(parts) > 1 else "")


def ref(name):
    """Stored reference result of the tests (the path in tests_gui/ref if there is none)."""
    r = root() or ""
    for p in (os.path.join(r, "tests", "ref", name), os.path.join(r, "tests_gui", "ref", name)):
        if os.path.exists(p):
            return _norm(p)
    return _norm(os.path.join(r, "tests_gui", "ref", name))


def test_model(rel):
    """Input of the tests: <root>/tests/ref/<rel> in a package, <root>/examples/<rel> in the source tree."""
    r = root() or ""
    for p in (os.path.join(r, "tests", "ref", rel), os.path.join(r, "examples", rel)):
        if os.path.exists(p):
            return _norm(p)
    return _norm(os.path.join(r, "examples", rel))
