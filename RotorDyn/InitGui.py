# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
# RotorDyn workbench (RotorDyn Studio): GUI initialisation.
import FreeCADGui as Gui


class RotorDynWorkbench(Gui.Workbench):
    MenuText = "RotorDyn"
    ToolTip = ("Integrated rotordynamics: rotor and casing from sketches, support conversion to equivalent "
               "models, Campbell / critical speeds, unbalance and frequency response, mode shapes, nonlinear run-up")

    def __init__(self):
        import rdgui
        self.__class__.Icon = rdgui.icon("RotorDynWorkbench")

    def Initialize(self):
        from rdgui import commands
        commands.register()
        for title, cmds in commands.TOOLBARS:
            self.appendToolbar(title, cmds)
        for k, grp in enumerate(commands.MENU_GROUPS):
            self.appendMenu("RotorDyn", (["Separator"] if k else []) + grp)

    def Activated(self):
        pass

    def Deactivated(self):
        pass

    def ContextMenu(self, recipient):
        pass

    def GetClassName(self):
        return "Gui::PythonWorkbench"


Gui.addWorkbench(RotorDynWorkbench())
