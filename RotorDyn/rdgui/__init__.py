# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""RotorDyn workbench: the FreeCAD pre- and postprocessor of the program rotordyn.

Modules that need no FreeCAD (testable in plain Python): ``sfd``, ``locations``, ``outline``, ``deckmodel``, ``solver``,
``jobs``, ``nljobs``.
Modules that need FreeCAD App only: ``sketchprofile``, ``fcsections``, ``objects``, ``dtobjects``, ``docmodel``,
``dtmodel``, ``thermal``, ``results``, ``symbols``, ``factory``, ``example_*``.
Modules that need the GUI (FreeCADGui, Qt, pivy): ``viewproviders``, ``workers``, ``docks``, ``panels``,
``thermalgui``, ``overlay``, ``commands``.
"""
import os

HERE = os.path.dirname(os.path.abspath(__file__))
MOD_DIR = os.path.dirname(HERE)
ICONS = os.path.join(MOD_DIR, "Resources", "icons")


def icon(name):
    return os.path.join(ICONS, name + ".svg")
