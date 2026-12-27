# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""Creation functions of the RotorDyn objects (App side; view providers are attached when the GUI is up)."""
from __future__ import annotations

import FreeCAD as App

from . import objects as O


def example_document(name):
    """New document for an example of the package, with the license of the package."""
    doc = App.newDocument(name)
    doc.License, doc.LicenseURL = "BSD-3-Clause", "https://opensource.org/licenses/BSD-3-Clause"
    return doc


def _vp(obj, name):
    if App.GuiUp and obj.ViewObject is not None:
        from . import viewproviders as VP
        getattr(VP, name)(obj.ViewObject)


def container(doc, create=True):
    c = O.first_of(doc, "RotorDynModel")
    if c is None and create:
        c = doc.addObject("App::DocumentObjectGroupPython", "RotorDyn")
        O.RotorDynModel(c)
        _vp(c, "VPModel")
    return c


def _add(doc, typ, cls, label, part=True):
    obj = doc.addObject("Part::FeaturePython" if part else "App::FeaturePython", typ)
    cls(obj)
    obj.Label = label or typ
    _vp(obj, "VP" + cls.Type)
    c = container(doc)
    c.addObject(obj)
    return obj


def make_rotor(doc, source=None, label="Rotor"):
    o = _add(doc, "Rotor", O.Rotor, label, part=False)
    o.Source = source
    return o


def make_casing(doc, source=None, label="Casing"):
    o = _add(doc, "Casing", O.Casing, label, part=False)
    o.Source = source
    return o


def make_disk(doc, body=None, x_mm=0.0, label="Disk", **kw):
    o = _add(doc, "Disk", O.Disk, label)
    o.Body = body
    o.X = x_mm
    _set(o, kw)
    return o


def make_bearing_support(doc, rotor=None, x_mm=0.0, label="Bearing", **kw):
    o = _add(doc, "BearingSupport", O.BearingSupport, label)
    o.Rotor = rotor or O.first_of(doc, "Rotor")
    o.X = x_mm
    _set(o, kw)
    return o


def make_strut_frame(doc, support=None, label="Frame", **kw):
    o = _add(doc, "StrutFrame", O.StrutFrame, label)
    o.Support = support
    if support is not None:
        o.X = support.X
    _set(o, kw)
    return o


def make_mount(doc, casing=None, x_mm=0.0, label="Mount", **kw):
    o = _add(doc, "MountLink", O.MountLink, label)
    o.Casing = casing
    o.X = x_mm
    _set(o, kw)
    return o


def make_unbalance(doc, body=None, x_mm=0.0, label="Unbalance", **kw):
    o = _add(doc, "Unbalance", O.Unbalance, label)
    o.Body = body or O.first_of(doc, "Rotor")
    o.X = x_mm
    _set(o, kw)
    if not o.Case:
        o.Case = o.Label
    return o


def make_sensor(doc, target=None, x_mm=0.0, label="Sensor", **kw):
    o = _add(doc, "Sensor", O.Sensor, label)
    o.Target = target
    o.X = x_mm
    _set(o, kw)
    return o


def _set(o, kw):
    for k, v in kw.items():
        setattr(o, k, v)


# ============================================================================================ drive train
def _dt():
    from . import dtobjects
    return dtobjects


def make_shaft(doc, x_mm=0.0, y_mm=0.0, z_mm=0.0, label="Shaft", **kw):
    o = _add(doc, "ShaftBody", _dt().ShaftBody, label)
    o.X, o.Y, o.Z = x_mm, y_mm, z_mm
    _set(o, kw)
    return o


def make_gear_pair(doc, gear1=None, gear2=None, label="GearPair", **kw):
    o = _add(doc, "GearPair", _dt().GearPair, label)
    o.Gear1, o.Gear2 = gear1, gear2
    _set(o, kw)
    return o


def make_engine(doc, target=None, label="Engine", **kw):
    o = _add(doc, "Engine", _dt().Engine, label)
    o.Target = target
    _set(o, kw)
    return o


def make_propeller(doc, hub=None, label="Propeller", **kw):
    o = _add(doc, "Propeller", _dt().Propeller, label)
    o.Hub = hub
    _set(o, kw)
    return o


def make_governor(doc, gear=None, label="Governor", **kw):
    o = _add(doc, "Governor", _dt().Governor, label, part=False)
    o.SpeedGear = gear
    _set(o, kw)
    return o


def make_flight(doc, label="Flight", **kw):
    o = _add(doc, "FlightCondition", _dt().FlightCondition, label, part=False)
    _set(o, kw)
    return o
