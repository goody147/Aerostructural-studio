# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""STEP export / import helpers (FreeCAD Part / OCC), units mm.

export_step(shape, path)       writes a STEP file (AP214 by default in FreeCAD)
import_step(path)              reads a STEP file and returns one Part.Solid (largest solid if several, or the
                               fused solid if fuse=True); also returns a short report dict
"""
from __future__ import annotations

import os

import Part


def export_step(shape, path):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    shape.exportStep(path)
    return os.path.getsize(path)


def import_step(path, fuse=False):
    sh = Part.Shape()
    sh.read(path)
    sols = sh.Solids
    rep = dict(path=path, shape_type=sh.ShapeType, solids=len(sols), faces=len(sh.Faces), valid=sh.isValid())
    if not sols:
        raise RuntimeError("no solid in %s" % path)
    if len(sols) == 1:
        s = sols[0]
    elif fuse:
        s = sols[0].multiFuse(sols[1:]).removeSplitter()
        s = s.Solids[0] if s.ShapeType != "Solid" and len(s.Solids) == 1 else s
    else:
        s = max(sols, key=lambda x: x.Volume)
    rep["volume_mm3"] = s.Volume
    return s, rep
