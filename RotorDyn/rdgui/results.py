# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""Analysis results stored in the document: JSON files embedded in the .FCStd through PropertyFileIncluded
properties of the RotorDynModel container, and a log line per stored result.  FreeCAD App only (runs headless)."""
from __future__ import annotations

import json
import os
import tempfile
import time

from . import jobs
from . import objects as O


def embed(obj, prop, name, write):
    """Sets an embedded file (PropertyFileIncluded): write(path) writes it in a temporary folder, from which FreeCAD
    copies it into the document. Returns its size in bytes."""
    with tempfile.TemporaryDirectory(prefix="rotordyn_") as folder:
        path = os.path.join(folder, name)
        write(path)
        setattr(obj, prop, path)
        return os.path.getsize(path)


def store_result(doc, prop, res):
    """Store an analysis result in the document: JSON file embedded in the .FCStd (PropertyFileIncluded of the
    RotorDynModel container) and a line in its ResultLog."""
    if not prop:
        return None
    cont = O.first_of(doc, "RotorDynModel")
    if cont is None or prop not in cont.PropertiesList:
        return None
    size = embed(cont, prop, "%s.json" % prop, lambda path: jobs.export_result(res, path))
    summ = res.get("job", prop)
    if res.get("job") == "campbell" and res.get("critical"):
        summ += " criticals %s rpm" % ", ".join("%.0f" % r for r in res["critical"].get("critical_rpm", []))
    log = list(cont.ResultLog) + ["%s  %s  %s  (%d bytes)" % (time.strftime("%Y-%m-%d %H:%M:%S"), prop, summ, size)]
    cont.ResultLog = log[-50:]
    return getattr(cont, prop)


def stored_result(doc, prop):
    """The stored result (dict) of a RotorDynModel property, or None."""
    cont = O.first_of(doc, "RotorDynModel")
    if cont is None or prop not in cont.PropertiesList:
        return None
    path = getattr(cont, prop)
    if not path or not os.path.exists(path):
        return None
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)
