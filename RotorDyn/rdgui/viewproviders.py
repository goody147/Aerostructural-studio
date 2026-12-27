# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""View providers of the RotorDyn objects (icons, colours, double-click actions)."""
from __future__ import annotations

import FreeCAD as App
import FreeCADGui as Gui

from . import icon


class _VP:
    ICON = "RotorDynWorkbench"
    COLOR = None          # (r, g, b)
    LINE = None
    TRANSPARENCY = None

    def __init__(self, vobj):
        vobj.Proxy = self
        self.Object = vobj.Object

    def attach(self, vobj):
        self.Object = vobj.Object
        self.ViewObject = vobj
        try:
            if self.COLOR is not None and hasattr(vobj, "ShapeColor"):
                vobj.ShapeColor = self.COLOR
            if self.COLOR is not None and hasattr(vobj, "LineColor"):
                vobj.LineColor = self.COLOR
            if self.LINE is not None and hasattr(vobj, "LineWidth"):
                vobj.LineWidth = self.LINE
            if self.TRANSPARENCY is not None and hasattr(vobj, "Transparency"):
                vobj.Transparency = self.TRANSPARENCY
        except Exception:
            pass

    def getIcon(self):
        return icon(self.ICON)

    def dumps(self):
        return None

    def loads(self, state):
        return None

    __getstate__ = dumps

    def __setstate__(self, state):
        return None

    def updateData(self, obj, prop):
        pass

    def onChanged(self, vobj, prop):
        pass

    def claimChildren(self):
        return []


class VPModel(_VP):
    ICON = "Model"

    def claimChildren(self):
        return list(self.Object.Group) if hasattr(self.Object, "Group") else []

    def setEdit(self, vobj, mode=0):
        from . import panels
        panels.show(panels.BuildPanel(self.Object.Document))
        return True

    def unsetEdit(self, vobj, mode=0):
        Gui.Control.closeDialog()
        return True

    def doubleClicked(self, vobj):
        return self.setEdit(vobj)


class _VPBeam(_VP):
    def claimChildren(self):
        return []

    def doubleClicked(self, vobj):
        src = self.Object.Source
        try:
            from .sketchprofile import find_profile_sketch
            sk = find_profile_sketch(src)
            if sk is not None:
                Gui.ActiveDocument.setEdit(sk.Name)
                return True
        except Exception as e:
            App.Console.PrintWarning("RotorDyn: %s\n" % e)
        return False


class VPRotor(_VPBeam):
    ICON = "Rotor"


class VPCasing(_VPBeam):
    ICON = "Casing"


class VPDisk(_VP):
    ICON = "Disk"
    COLOR = (0.30, 0.45, 0.80)
    TRANSPARENCY = 30


class _VPSupport(_VP):
    def doubleClicked(self, vobj):
        from . import panels
        panels.show(panels.ConvertPanel(self.Object))
        return True

    def setupContextMenu(self, vobj, menu):
        from PySide import QtGui
        act = QtGui.QAction("Convert to equivalent model...", menu)
        act.triggered.connect(lambda: self.doubleClicked(vobj))
        menu.addAction(act)


class VPBearingSupport(_VPSupport):
    ICON = "BearingSupport"
    COLOR = (0.85, 0.55, 0.15)
    LINE = 2.0


class VPStrutFrame(_VPSupport):
    ICON = "StrutFrame"
    COLOR = (0.20, 0.60, 0.35)
    LINE = 2.0


class VPMountLink(_VP):
    ICON = "MountLink"
    COLOR = (0.25, 0.25, 0.25)
    LINE = 2.0


class VPUnbalance(_VP):
    ICON = "Unbalance"
    COLOR = (0.80, 0.10, 0.10)
    LINE = 2.0


class VPSensor(_VP):
    ICON = "Sensor"
    COLOR = (0.95, 0.80, 0.20)


# ============================================================================================ drive train
class VPShaftBody(_VP):
    ICON = "Shaft"
    COLOR = (0.30, 0.50, 0.85)
    TRANSPARENCY = 20


class VPGearPair(_VP):
    ICON = "GearPair"
    COLOR = (0.70, 0.55, 0.20)


class VPEngine(_VP):
    ICON = "Engine"
    COLOR = (0.55, 0.55, 0.58)
    TRANSPARENCY = 40


class VPPropeller(_VP):
    ICON = "Propeller"
    COLOR = (0.20, 0.35, 0.65)


class VPGovernor(_VP):
    ICON = "Governor"


class VPFlightCondition(_VP):
    ICON = "Flight"
