# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""Drive-train document objects of the RotorDyn workbench (FreeCAD App only). ``dtmodel`` translates them into the data
of the multibody analysis (``drivemodel``).

    ShaftBody        shaft or gear body: rigid inertia on its own axis along x, on a rigid bearing (hinge), an elastic
                     bearing or at an imposed speed; torque and load that grows with the speed
    GearPair         mesh between two gears, each a ShaftBody or a station (X) of a Rotor: base radii or module and
                     teeth, pressure and helix angle, mesh stiffness (mean with harmonics, contact ratio, table), mesh
                     damping, transmission error, backlash
    Engine           gas-turbine engine from an engine file (.gpe): power spool on the target (node), geared to it
                     (rigid ratio) or a spool of its own with a quill shaft (internal); constant fuel flow, fuel flow
                     against time or from a governor; flight condition
    Propeller        flexible blades with C81 tables from a propeller model file, blade count, geometry, pitch fixed,
                     against time or from a governor, inflow model
    Governor         speed of a shaft -> PI(D) with lag, limits, rate limit and anti-windup -> pitch or fuel flow
    FlightCondition  altitude (standard atmosphere), airspeed (equivalent, true or Mach number), optional air data

Positions and lengths are in mm (FreeCAD lengths) and everything else in SI units unless the tooltip says otherwise
(pitch angles in degrees; offsets and limits of a pitch governor in degrees, its gains in rad per rad/s). A value
against time is a table 't value; t value; ...' (linear interpolation) or an expression in the time t, such as
0.07 * (1 - ramp(t, 1, 0.01)).
"""
from __future__ import annotations

import json
import math
import os

import FreeCAD as App
import Part

from . import locations
from .objects import _Base, length_mm, rd_type

V = App.Vector
MM = 1000.0
DEG = math.pi / 180.0
RPM = math.pi / 30.0

DT_TYPES = ("ShaftBody", "GearPair", "Engine", "Propeller", "Governor", "FlightCondition")
AGAINST_TIME = "a table 't value; t value; ...' or an expression in the time t"
KNOT = 1852.0 / 3600.0                  # m/s


# ============================================================================================ ISA / flight
def isa(h, dT=0.0):
    """Standard atmosphere (troposphere to 11 km, isothermal above) with an optional temperature offset dT [K]: T [K],
    p [Pa], rho [kg/m^3], a [m/s] (R 287.053 J/kg K, gamma 1.4)."""
    if h <= 11000.0:
        T = 288.15 - 0.0065 * h
        p = 101325.0 * (T / 288.15) ** 5.25588
    else:
        T = 216.65
        p = 101325.0 * (T / 288.15) ** 5.25588 * math.exp(-9.80665 * (h - 11000.0) / (287.053 * T))
    T = T + dT
    return T, p, p / (287.053 * T), math.sqrt(1.4 * 287.053 * T)


def flight_state(fc):
    """dict(alt_m, dT, rho, a, V, mach) of a FlightCondition object (None: standard sea level, no airspeed)."""
    if fc is None:
        T, p, rho, a = isa(0.0)
        return dict(alt_m=0.0, dT=0.0, rho=rho, a=a, V=0.0, mach=0.0)
    h = float(fc.Altitude)
    dT = float(fc.DeltaISA)
    T, p, rho, a = isa(h, dT)
    if fc.AirData == "manual":
        rho, a = float(fc.Density), float(fc.SoundSpeed)
    if fc.SpeedInput == "KEAS":
        Vt = float(fc.KEAS) * KNOT / math.sqrt(rho / 1.225)
    elif fc.SpeedInput == "true airspeed":
        Vt = float(fc.TAS)
    else:
        Vt = float(fc.Mach) * a
    return dict(alt_m=h, dT=dT, rho=rho, a=a, V=Vt, mach=Vt / a if a > 0 else 0.0)


# ============================================================================================ geometry helpers
def gear_centre_mm(obj, x_mm=0.0):
    """centre (x, y, z) [mm] of a gear: a Rotor / Casing station (x, 0, 0) or a ShaftBody's position"""
    t = rd_type(obj)
    if t == "ShaftBody":
        return (length_mm(obj.X), length_mm(obj.Y), length_mm(obj.Z))
    return (float(x_mm), 0.0, 0.0)


def _disk(c, r, w, r_in=0.0):
    cyl = Part.makeCylinder(max(r, 0.1), max(w, 0.1), V(c[0] - w / 2.0, c[1], c[2]), V(1, 0, 0))
    if 0 < r_in < r:
        cyl = cyl.cut(Part.makeCylinder(r_in, w, V(c[0] - w / 2.0, c[1], c[2]), V(1, 0, 0)))
    return cyl


def _gear_wheel(c, r_pitch, z, w, r_in=0.0):
    """toothed wheel: pitch disk plus z small tooth blocks (drawing only)"""
    z = int(max(6, min(int(z or 24), 120)))
    m = 2.0 * r_pitch / z
    base = _disk(c, r_pitch - 0.6 * m, w, r_in)
    teeth = []
    h, t = 1.6 * m, 0.9 * math.pi * r_pitch / z
    for k in range(z):
        a = 2 * math.pi * k / z
        bx = Part.makeBox(w, t, h, V(c[0] - w / 2.0, -t / 2.0, r_pitch - 0.8 * m))
        bx.rotate(V(0, 0, 0), V(1, 0, 0), math.degrees(a))
        bx.translate(V(0, c[1], c[2]))
        teeth.append(bx)
    try:
        return base.fuse(teeth).removeSplitter() if z <= 60 else Part.makeCompound([base] + teeth)
    except Exception:
        return Part.makeCompound([base] + teeth)


# ============================================================================================ ShaftBody
class ShaftBody(_Base):
    Type = "ShaftBody"
    PROPS = [("App::PropertyDistance", "X", "Location", "axial position of the body centre", 0.0),
             ("App::PropertyDistance", "Y", "Location", "lateral position y of the axis", 0.0),
             ("App::PropertyDistance", "Z", "Location", "lateral position z of the axis", 0.0),
             ("App::PropertyFloat", "Mass", "Inertia", "m [kg]", 1.0),
             ("App::PropertyFloat", "Ip", "Inertia", "polar inertia about the axis [kg m^2] (a geared engine adds "
              "ratio^2 x its spool inertia if AddReflectedInertia is on)", 1.0e-3),
             ("App::PropertyFloat", "It", "Inertia", "transverse inertia [kg m^2]", 5.0e-4),
             ("App::PropertyEnumeration", "Support", "Support", "rigid bearing (rotation about x free), elastic "
              "bearing (lateral / axial / tilt springs), or imposed speed about x",
              ["hinge", "elastic", "imposed speed"]),
             ("App::PropertyFloat", "K", "Support", "elastic bearing: lateral stiffness [N/m]", 1.0e8),
             ("App::PropertyFloat", "C", "Support", "elastic bearing: lateral damping [N s/m]", 0.0),
             ("App::PropertyFloat", "KAxial", "Support", "elastic bearing: axial stiffness [N/m]", 1.0e10),
             ("App::PropertyFloat", "Kt", "Support", "elastic bearing: tilt stiffness [N m/rad]", 1.0e10),
             ("App::PropertyFloat", "SpeedRpm", "Support", "imposed speed [rpm] (support 'imposed speed')", 0.0),
             ("App::PropertyString", "SpeedDrive", "Support", "imposed speed against time [rad/s] as a table "
              "'t value; t value; ...' (in place of SpeedRpm)", ""),
             ("App::PropertyEnumeration", "InitialSpeed", "Initial state", "initial speed from the gear kinematics of "
              "the pairs (starting at bodies with a known speed) or the value below",
              ["from gear kinematics", "value"]),
             ("App::PropertyFloat", "InitialRpm", "Initial state", "initial speed about +x [rpm]", 0.0),
             ("App::PropertyFloat", "Torque", "Load", "constant torque about +x on the body [N m]", 0.0),
             ("App::PropertyString", "TorqueDrive", "Load", "torque about +x against time [N m]: " + AGAINST_TIME +
              " (in place of Torque)", ""),
             ("App::PropertyFloat", "DragLinear", "Load", "c1 of the load torque -(c1 w + c2 w |w|) at the speed w "
              "[N m s/rad]", 0.0),
             ("App::PropertyFloat", "DragQuadratic", "Load", "c2 of the load torque -(c1 w + c2 w |w|) at the speed w "
              "[N m s^2/rad^2]", 0.0),
             ("App::PropertyLength", "DrawRadius", "Display", "radius of the drawn body (0: from m and Ip)", 0.0),
             ("App::PropertyLength", "DrawLength", "Display", "length of the drawn body", 20.0)]

    def execute(self, obj):
        c = gear_centre_mm(obj)
        r = length_mm(obj.DrawRadius)
        if r <= 0:
            r = math.sqrt(2.0 * obj.Ip / obj.Mass) * MM if obj.Mass > 0 and obj.Ip > 0 else 30.0
            r = min(max(r, 5.0), 2000.0)
        L = max(length_mm(obj.DrawLength), 1.0)
        parts = [_disk(c, r, L), Part.makeCylinder(0.12 * r, 2.5 * L, V(c[0] - 1.25 * L, c[1], c[2]), V(1, 0, 0))]
        obj.Shape = Part.makeCompound(parts)


# ============================================================================================ GearPair
class GearPair(_Base):
    Type = "GearPair"
    PROPS = [("App::PropertyLink", "Gear1", "Gears", "gear 1: Rotor (station X1) or ShaftBody", None),
             ("App::PropertyDistance", "X1", "Gears", "station of gear 1 on a rotor", 0.0),
             ("App::PropertyLink", "Gear2", "Gears", "gear 2: Rotor (station X2) or ShaftBody", None),
             ("App::PropertyDistance", "X2", "Gears", "station of gear 2 on a rotor", 0.0),
             ("App::PropertyBool", "Internal", "Gears", "gear 2 is an internal (ring) gear with gear 1 inside", False),
             ("App::PropertyBool", "PlaceGear2", "Gears", "move a ShaftBody gear 2 to the operating centre distance "
              "from gear 1 along CentreLineAngle", True),
             ("App::PropertyFloat", "CentreLineAngle", "Gears", "direction of the centre line in the y-z plane [deg] "
              "(0: +y, 90: +z)", 0.0),
             ("App::PropertyEnumeration", "RadiusInput", "Geometry", "base radii directly, or from module, teeth and "
              "pressure angle (rb = m z / 2 cos(alpha_t))", ["base radii", "module and teeth"]),
             ("App::PropertyLength", "BaseRadius1", "Geometry", "base radius of gear 1", 30.0),
             ("App::PropertyLength", "BaseRadius2", "Geometry", "base radius of gear 2", 50.0),
             ("App::PropertyLength", "Module", "Geometry", "normal module", 2.5),
             ("App::PropertyInteger", "Teeth1", "Geometry", "teeth of gear 1 (mesh frequency z1 x speed of gear 1)",
              24),
             ("App::PropertyInteger", "Teeth2", "Geometry", "teeth of gear 2", 40),
             ("App::PropertyFloat", "PressureAngle", "Geometry", "normal pressure angle [deg]", 20.0),
             ("App::PropertyFloat", "HelixAngle", "Geometry", "base helix angle [deg] (0: spur)", 0.0),
             ("App::PropertyInteger", "Hand", "Geometry", "helix hand +1 / -1", 1),
             ("App::PropertyInteger", "Flank", "Geometry", "flank in contact without backlash: +1 if gear 1 drives in "
              "the sense +x, -1 otherwise", 1),
             ("App::PropertyLength", "FaceWidth", "Display", "face width (drawing only; the model has one mesh point)",
              20.0),
             ("App::PropertyEnumeration", "StiffnessModel", "Mesh stiffness",
              "mean (+ harmonics of the mesh angle), contact ratio (single / double tooth-pair wave) or table",
              ["mean", "contact ratio", "table"]),
             ("App::PropertyFloat", "MeshStiffness", "Mesh stiffness", "mean normal mesh stiffness km [N/m]", 2.0e8),
             ("App::PropertyStringList", "StiffnessHarmonics", "Mesh stiffness",
              "relative Fourier coefficients of k(theta_m), one 'a_n b_n' per line", []),
             ("App::PropertyFloat", "ContactRatio", "Mesh stiffness", "contact ratio eps_a (model 'contact ratio')",
              1.6),
             ("App::PropertyFloat", "ToothPairStiffness", "Mesh stiffness", "stiffness of one tooth pair kt [N/m]",
              2.0e8),
             ("App::PropertyInteger", "ContactHarmonics", "Mesh stiffness", "harmonics of the rectangular wave", 15),
             ("App::PropertyStringList", "StiffnessTable", "Mesh stiffness",
              "periodic table, one 'theta_m [rad] k [N/m]' per line", []),
             ("App::PropertyFloat", "MeshPhase", "Mesh stiffness", "mesh phase theta0 [deg]", 0.0),
             ("App::PropertyFloat", "MeshDamping", "Mesh stiffness", "mesh damping along the line of action [N s/m]",
              0.0),
             ("App::PropertyFloat", "TransmissionError", "Transmission error", "static transmission error e0 [um]",
              0.0),
             ("App::PropertyStringList", "TEHarmonics", "Transmission error",
              "harmonics of the mesh angle, one 'a_n b_n' [um] per line", []),
             ("App::PropertyBool", "Backlash", "Backlash", "backlash with tooth separation and back-flank contact",
              False),
             ("App::PropertyFloat", "BacklashGap", "Backlash", "backlash b along the line of action [um]", 50.0),
             ("App::PropertyEnumeration", "BacklashModel", "Backlash", "smooth (softplus width eps) or piecewise",
              ["smooth", "piecewise"]),
             ("App::PropertyFloat", "BacklashEps", "Backlash", "smoothing width eps [um]", 0.2),
             ("App::PropertyString", "Info", "Info", "radii, centre distance and ratio of the last recompute", "")]

    def setup(self, obj, init=False):
        super().setup(obj, init)
        obj.setEditorMode("Info", 1)

    @staticmethod
    def radii_m(obj):
        """(rb1, rb2, r1, r2, alpha) [m, rad]: base and pitch radii, normal pressure angle"""
        al = float(obj.PressureAngle) * DEG
        if obj.RadiusInput == "module and teeth":
            beta = float(obj.HelixAngle) * DEG
            at = math.atan(math.tan(al) / max(math.cos(beta), 1e-9))
            mt = length_mm(obj.Module) / MM / max(math.cos(beta), 1e-9)
            r1, r2 = 0.5 * mt * obj.Teeth1, 0.5 * mt * obj.Teeth2
            return r1 * math.cos(at), r2 * math.cos(at), r1, r2, al
        rb1, rb2 = length_mm(obj.BaseRadius1) / MM, length_mm(obj.BaseRadius2) / MM
        return rb1, rb2, rb1 / math.cos(al), rb2 / math.cos(al), al

    @staticmethod
    def centre_distance_m(obj):
        rb1, rb2, r1, r2, al = GearPair.radii_m(obj)
        return (rb2 - rb1) / math.cos(al) if obj.Internal else (rb1 + rb2) / math.cos(al)

    def execute(self, obj):
        rb1, rb2, r1, r2, al = self.radii_m(obj)
        d0 = self.centre_distance_m(obj)
        c1 = gear_centre_mm(obj.Gear1, length_mm(obj.X1)) if obj.Gear1 is not None else (length_mm(obj.X1), 0.0, 0.0)
        if obj.PlaceGear2 and rd_type(obj.Gear2) == "ShaftBody":
            a = float(obj.CentreLineAngle) * DEG
            want = (c1[0], c1[1] + d0 * MM * math.cos(a), c1[2] + d0 * MM * math.sin(a))
            g2 = obj.Gear2
            for prop, v in zip(("X", "Y", "Z"), want):
                if abs(length_mm(getattr(g2, prop)) - v) > 1e-9:
                    setattr(g2, prop, v)
        c2 = gear_centre_mm(obj.Gear2, length_mm(obj.X2)) if obj.Gear2 is not None else c1
        d = math.sqrt((c2[1] - c1[1]) ** 2 + (c2[2] - c1[2]) ** 2) / MM
        ratio = rb2 / rb1 if rb1 > 0 else float("nan")
        txt = ("rb %.4g / %.4g mm, pitch r %.4g / %.4g mm, centre distance %.5g mm (nodes %.5g mm), ratio %.5g, "
               "mesh frequency %d x speed of gear 1" % (rb1 * MM, rb2 * MM, r1 * MM, r2 * MM, d0 * MM, d * MM, ratio,
                                                         obj.Teeth1))
        if obj.Info != txt:
            obj.Info = txt
        w = max(length_mm(obj.FaceWidth), 1.0)
        try:
            g1 = _gear_wheel(c1, r1 * MM, obj.Teeth1, w)
            if obj.Internal:
                ring = _disk(c2, r2 * MM + 2.5 * length_mm(obj.Module) + 3.0, w, r2 * MM)
                g2s = ring
            else:
                g2s = _gear_wheel(c2, r2 * MM, obj.Teeth2, w)
            obj.Shape = Part.makeCompound([g1, g2s])
        except Exception as e:
            App.Console.PrintWarning("RotorDyn: %s geometry: %s\n" % (obj.Label, e))
            obj.Shape = Part.makeCompound([_disk(c1, r1 * MM, w), _disk(c2, r2 * MM, w)])


# ============================================================================================ Engine
def engine_path(obj):
    """Engine file of an Engine object; a text with the reason if it is not found."""
    p = locations.engine_file(obj.EngineFile)
    if not p:
        raise ValueError("%s: engine file not found: %s" % (obj.Label, obj.EngineFile or "(none)"))
    return p


def propeller_path(obj):
    p = locations.propeller_file(obj.ModelFile)
    if not p:
        raise ValueError("%s: propeller model file not found: %s" % (obj.Label, obj.ModelFile or "(none)"))
    return p


class Engine(_Base):
    Type = "Engine"
    DROPPED = ("Tolerance",)
    PROPS = [("App::PropertyFile", "EngineFile", "Engine", "engine file (.gpe) of the gas-path library; the folder "
              "gaspath/data has engines with inferred and with public data", ""),
             ("App::PropertyEnumeration", "SpoolMode", "Spool", "geared: rigid ratio to the target; node: the target "
              "is the spool; internal: a spool of its own, with a quill shaft to the target on request",
              ["geared", "node", "internal"]),
             ("App::PropertyLink", "Target", "Spool", "driven body: ShaftBody, or Rotor (station TargetX)", None),
             ("App::PropertyDistance", "TargetX", "Spool", "station on a rotor target", 0.0),
             ("App::PropertyFloat", "Ratio", "Spool", "spool speed / target speed (geared, internal coupling)", 1.0),
             ("App::PropertyFloat", "SpoolInertia", "Spool", "spool polar inertia [kg m^2]", 0.08),
             ("App::PropertyBool", "AddReflectedInertia", "Spool", "geared: add ratio^2 x spool inertia to the Ip of a "
              "ShaftBody target in the analysis", True),
             ("App::PropertyBool", "Coupling", "Quill shaft", "internal mode: flexible coupling to the target", True),
             ("App::PropertyFloat", "QuillStiffness", "Quill shaft", "spool-side torsional stiffness [N m/rad]", 195.0),
             ("App::PropertyFloat", "QuillDamping", "Quill shaft", "spool-side damping [N m s/rad]", 0.031),
             ("App::PropertyEnumeration", "QuillTwist", "Quill shaft", "initial twist: equilibrium (gas-path torque at "
              "the start fuel and speed / stiffness), the value below, or zero",
              ["equilibrium at the start", "value", "zero"]),
             ("App::PropertyFloat", "QuillTwistValue", "Quill shaft", "initial twist [rad]", 0.0),
             ("App::PropertyFloat", "InitialSpoolRpm", "Spool", "internal spool initial speed [rpm] (0: ratio x the "
              "target's initial speed)", 0.0),
             ("App::PropertyLink", "Casing", "Casing", "optional casing for the reaction torques: ShaftBody or Casing "
              "(station CasingX); empty: ground", None),
             ("App::PropertyDistance", "CasingX", "Casing", "station on a Casing object", 0.0),
             ("App::PropertyEnumeration", "FuelMode", "Fuel", "constant fuel flow, fuel flow against time (FuelDrive), "
              "or the output of a fuel governor", ["constant", "drive", "governor"]),
             ("App::PropertyFloat", "Fuel", "Fuel", "fuel flow [kg/s] (TPE331QP5 design point 0.07107); with an "
              "expression in FuelDrive the fuel flow at the start", 0.07107),
             ("App::PropertyString", "FuelDrive", "Fuel", "fuel flow against time [kg/s]: " + AGAINST_TIME, ""),
             ("App::PropertyLink", "Governor", "Fuel", "Governor object with output 'fuel'", None),
             ("App::PropertyLink", "Flight", "Flight", "FlightCondition (altitude, Mach, dT); empty: sea level static",
              None),
             ("App::PropertyFloat", "AccessoryTorque", "Fuel", "extra accessory torque on the spool [N m]", 0.0),
             ("App::PropertyBool", "Dynamometer", "Load", "quadratic load -C w |w| on the target; C balances the "
              "torque of the engine at the start", False),
             # engine files with several spools, for example a gas generator and a free power turbine
             ("App::PropertyInteger", "PowerSpool", "Spool", "engine files with several spools: number of the spool "
              "for the spool mode and the target above (0: the last spool, e.g. the free power turbine); every other "
              "spool turns freely with the inertia of the engine file", 0),
             ("App::PropertyFloatList", "OtherSpoolsRpm", "Spool", "speeds of the other spools at the start [rpm] in "
              "the order of the engine file (none or 0: the speed of zero net torque at the fuel flow of the start)",
              []),
             ("App::PropertyDistance", "DrawX", "Display", "axial centre of the drawn engine box", 0.0),
             ("App::PropertyDistance", "DrawZ", "Display", "vertical offset of the drawn engine box", 0.0),
             ("App::PropertyLength", "DrawLength", "Display", "length of the engine box", 600.0),
             ("App::PropertyLength", "DrawDiameter", "Display", "diameter of the engine box", 300.0),
             ("App::PropertyString", "Info", "Info", "engine file summary", "")]

    def setup(self, obj, init=False):
        super().setup(obj, init)
        obj.setEditorMode("Info", 1)
        if init and not obj.EngineFile:
            obj.EngineFile = "gaspath/data/tpe331qp5.gpe"

    def execute(self, obj):
        path = locations.engine_file(obj.EngineFile)
        txt = ""
        try:
            if path:
                name, nsp = "", 1
                with open(path, encoding="utf-8", errors="replace") as fh:
                    for k, ln in enumerate(fh):
                        p = ln.split()
                        if p[:1] == ["name"]:
                            name = " ".join(p[1:])
                        elif p[:1] == ["spools"]:
                            nsp = int(p[1])
                        elif p[:1] == ["spool"]:
                            txt = "%s, %d spool(s); spool 1: %s" % (name, nsp, " ".join(p[2:8]))
                            break
                        if k > 200:
                            break
            else:
                txt = "engine file not found: %s" % obj.EngineFile
        except Exception as e:
            txt = "engine file not read: %s" % e
        if obj.Info != txt:
            obj.Info = txt
        L, D = max(length_mm(obj.DrawLength), 1.0), max(length_mm(obj.DrawDiameter), 1.0)
        x0, z0 = length_mm(obj.DrawX), length_mm(obj.DrawZ)
        box = Part.makeBox(L, D, D, V(x0 - L / 2.0, -D / 2.0, z0 - D / 2.0))
        cone = Part.makeCone(0.45 * D, 0.25 * D, 0.25 * L, V(x0 + L / 2.0, 0, z0), V(1, 0, 0))
        parts = [box, cone]
        tgt = obj.Target
        if tgt is not None:
            c = gear_centre_mm(tgt, length_mm(obj.TargetX))
            parts.append(Part.makePolygon([V(x0 + 0.75 * L, 0, z0), V(c[0], c[1], c[2])]))
        obj.Shape = Part.makeCompound(parts)


# ============================================================================================ Propeller
DEFAULT_PROPELLER = "RotorDyn/Resources/propellers/mq9_prop_v2/prop_v2.json"

INFLOW_TYPES = ["bem", "uniform", "dynamic inflow", "free wake", "no"]
EARLIER_INFLOW = {"glauert": "uniform", "freewake": "free wake"}       # names in documents of earlier versions
INFLOW_NOTES = {
    "bem": "annulus momentum theory with the options of the group 'Inflow BEM'",
    "uniform": "one momentum value over the disk",
    "dynamic inflow": "Peters-He finite-state wake with one state",
    "free wake": "vortices that the blades leave in the air, with the options of the group 'Inflow free wake'",
    "no": "no induced velocity"}


def read_propeller_model(path):
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


class Propeller(_Base):
    Type = "Propeller"
    DROPPED = ("Gauss", "TipLoss", "BemUpdate", "BemLag", "FwTrailers", "FwAgeStepDeg", "FwWakeRevs", "FwFarWake",
               "FwCoreRadius", "FwCoreGrowth", "FwBladeCoreRadius", "FwDevice", "FwThreads", "FwUpdateIterations",
               "FwUpdateEvery")
    PROPS = [("App::PropertyLink", "Hub", "Location", "ShaftBody of the hub (spin axis x; its inertia is that of the "
              "hub without the blades)", None),
             ("App::PropertyFile", "ModelFile", "Model", "propeller model file (blades, sections, tables); an inferred "
              "propeller of the MQ-9A class comes with the workbench", ""),
             ("App::PropertyString", "LoadedFile", "Model", "model file whose data fill the properties below", ""),
             ("App::PropertyInteger", "BladeCount", "Blades", "number of blades", 3),
             ("App::PropertyLength", "Radius", "Blades", "tip radius R", 1400.0),
             ("App::PropertyLength", "RootRadius", "Blades", "blade root (pitch joint) radius", 210.0),
             ("App::PropertyStringList", "Geometry", "Blades", "one 'r [mm] chord [mm] twist [deg, rel. 0.75 R] "
              "t/c [%]' per station (linear, held outside)", []),
             ("App::PropertyStringList", "Tables", "Blades", "C81 section tables: one 't/c [%] file' per line "
              "(relative paths: the model file's folder)", []),
             ("App::PropertyEnumeration", "PitchMode", "Pitch", "fixed pitch, pitch against time (PitchDrive), or the "
              "output of a pitch governor", ["fixed", "governor", "drive"]),
             ("App::PropertyFloat", "Pitch", "Pitch", "blade pitch at 0.75 R [deg]", 38.374),
             ("App::PropertyString", "PitchDrive", "Pitch", "blade pitch at 0.75 R against time [rad]: " + AGAINST_TIME,
              ""),
             ("App::PropertyLink", "Governor", "Pitch", "Governor object with output 'pitch'", None),
             ("App::PropertyLink", "Flight", "Air", "FlightCondition (density, speed of sound, flight speed); empty: "
              "sea level static", None),
             ("App::PropertyEnumeration", "Inflow", "Aerodynamics", "inflow model; InflowNote describes the selected "
              "one", INFLOW_TYPES),
             ("App::PropertyEnumeration", "TableMode", "Aerodynamics", "thickness for the tables: constant in each of "
              "equal span bands (value at the middle), or that of each station", ["bands", "smooth"]),
             ("App::PropertyInteger", "Bands", "Aerodynamics", "number of span bands (TableMode bands)", 8),
             ("App::PropertyInteger", "Elements", "Aerodynamics", "beam elements per blade", 4),
             ("App::PropertyInteger", "Stations", "Aerodynamics", "aerodynamic stations per beam element", 4),
             ("App::PropertyFloat", "StiffnessFactor", "Aerodynamics", "factor on the blade stiffness (large: rigid)",
              1.0),
             ("App::PropertyFloat", "Damping", "Aerodynamics", "structural damping time of the blades [s] (negative: "
              "that of the model file)", -1.0),
             ("App::PropertyString", "InflowNote", "Aerodynamics", "the selected inflow model", ""),
             ("App::PropertyBool", "BemTipLoss", "Inflow BEM", "Prandtl tip-loss factor", True),
             ("App::PropertyBool", "BemHubLoss", "Inflow BEM", "Prandtl root-loss factor at the root radius", False),
             ("App::PropertyBool", "BemSwirl", "Inflow BEM", "swirl (tangential induced velocity) from the torque",
              True),
             ("App::PropertyEnumeration", "WakeGeometry", "Inflow free wake", "motion of the wake: with the air and "
              "the velocities that all vortices induce (free), or with the undisturbed air (rigid)", ["free", "rigid"]),
             ("App::PropertyFloat", "WakeRevolutions", "Inflow free wake", "length of the wake in revolutions; the "
              "part behind it continues as helices", 2.0),
             ("App::PropertyInteger", "WakeSteps", "Inflow free wake", "layers of the wake per revolution (8 or more)",
              36),
             ("App::PropertyBool", "WakeShedVorticity", "Inflow free wake", "vortices parallel to the blades that a "
              "circulation with changes in time leaves", True),
             ("App::PropertyLength", "WakeCoreRadius", "Inflow free wake", "core radius of a new vortex (0: half the "
              "mean chord)", 0.0),
             ("App::PropertyFloat", "WakeCoreGrowth", "Inflow free wake", "rate of the square of the core radius with "
              "the age [m^2/s]", 0.0),
             ("App::PropertyFloat", "WakeReferenceRpm", "Inflow free wake", "speed for the time between two layers "
              "[rpm] (0: speed of the propeller at the start)", 0.0),
             ("App::PropertyString", "Info", "Info", "model summary", "")]

    def setup(self, obj, init=False):
        earlier = {"Gauss", "Stations"} & set(obj.PropertiesList) == {"Gauss"}
        wake = {"FwWakeRevs", "FwAgeStepDeg", "WakeSteps"} & set(obj.PropertiesList) == {"FwWakeRevs", "FwAgeStepDeg"}
        super().setup(obj, init)
        if earlier:                                 # these documents give the stations of one third of an element
            obj.Stations = 3 * int(obj.Gauss)
        if wake and float(obj.FwAgeStepDeg) > 0.0:  # length and step of the wake in documents of earlier versions
            obj.WakeRevolutions = float(obj.FwWakeRevs)
            obj.WakeSteps = max(8, int(round(360.0 / float(obj.FwAgeStepDeg))))
        for p in ("Info", "LoadedFile", "InflowNote"):
            obj.setEditorMode(p, 1)
        now = EARLIER_INFLOW.get(obj.Inflow, obj.Inflow)
        if now in INFLOW_TYPES and obj.getEnumerationsOfProperty("Inflow") != INFLOW_TYPES:     # earlier documents
            obj.Inflow = INFLOW_TYPES
            obj.Inflow = now
        if init and not obj.ModelFile:
            obj.ModelFile = DEFAULT_PROPELLER

    def load_model(self, obj):
        m = read_propeller_model(propeller_path(obj))
        g = m["geometry"]
        obj.BladeCount = int(m["NB"])
        obj.Radius = float(m["R"]) * MM
        obj.RootRadius = float(m["r_root"]) * MM
        obj.Geometry = ["%.10g %.10g %.10g %.10g" % (r * MM, c * MM, t, tc) for r, c, t, tc in
                        zip(g["r"], g["chord"], g["twist_deg_rel_75"], g["tc_percent"])]
        obj.Tables = ["%s %s" % (tc, m["tables"]["files"][str(int(tc))]) for tc in m["tables"]["tc_percent"]]
        obj.LoadedFile = obj.ModelFile

    @staticmethod
    def geometry_m(obj):
        rows = []
        for ln in obj.Geometry:
            p = ln.replace(",", " ").split()
            if len(p) >= 4:
                rows.append([float(p[0]) / MM, float(p[1]) / MM, float(p[2]), float(p[3])])
        return rows

    def execute(self, obj):
        if obj.ModelFile and obj.LoadedFile != obj.ModelFile:
            try:
                self.load_model(obj)
            except Exception as e:
                App.Console.PrintWarning("RotorDyn: %s model file: %s\n" % (obj.Label, e))
        rows = self.geometry_m(obj)
        txt = "%d blades, R %.4g m, root %.4g m, %d stations, %d tables" % (
            obj.BladeCount, length_mm(obj.Radius) / MM, length_mm(obj.RootRadius) / MM, len(rows), len(obj.Tables))
        if obj.Info != txt:
            obj.Info = txt
        if obj.InflowNote != INFLOW_NOTES.get(obj.Inflow, ""):
            obj.InflowNote = INFLOW_NOTES.get(obj.Inflow, "")
        hub = obj.Hub
        c = V(*gear_centre_mm(hub)) if hub is not None else V(0, 0, 0)
        theta = float(obj.Pitch) * DEG
        if obj.PitchMode == "governor" and obj.Governor is not None:
            theta = float(obj.Governor.Offset) * DEG
        parts = [Part.makeSphere(max(0.1 * length_mm(obj.Radius), 5.0), c)]
        if rows:
            a = V(1, 0, 0)
            for k in range(max(1, int(obj.BladeCount))):
                psi = 2.0 * math.pi * k / max(1, int(obj.BladeCount))
                er = V(0, math.cos(psi), math.sin(psi))
                ch0 = a.cross(er)
                le, te = [], []
                for r, chd, tw, _tc in rows:
                    b = theta + tw * DEG
                    cd = ch0 * math.cos(b) + a * math.sin(b)
                    p = c + er * (r * MM)
                    le.append(p + cd * (0.25 * chd * MM))
                    te.append(p - cd * (0.75 * chd * MM))
                try:
                    w1, w2 = Part.makePolygon(le), Part.makePolygon(te)
                    parts.append(Part.makeRuledSurface(w1, w2))
                except Exception:
                    parts.append(Part.makePolygon(le + te[::-1] + [le[0]]))
        obj.Shape = Part.makeCompound(parts)


# ============================================================================================ Governor
class Governor(_Base):
    Type = "Governor"
    PROPS = [("App::PropertyLink", "SpeedGear", "Input", "body whose speed is governed: ShaftBody or Rotor (station "
              "SpeedX)", None),
             ("App::PropertyDistance", "SpeedX", "Input", "station on a rotor", 0.0),
             ("App::PropertyEnumeration", "Output", "Output", "pitch (direct action: overspeed raises the pitch) or "
              "fuel (reverse action)", ["pitch", "fuel"]),
             ("App::PropertyFloat", "ReferenceRpm", "Input", "reference speed [rpm]", 1591.0),
             ("App::PropertyString", "ReferenceDrive", "Input", "reference speed against time [rad/s]: " +
              AGAINST_TIME + " (in place of ReferenceRpm)", ""),
             ("App::PropertyFloat", "Kp", "Gains", "proportional gain [output per rad/s; pitch output in rad]", 0.012),
             ("App::PropertyFloat", "Ki", "Gains", "integral gain [output per rad; pitch output in rad]", 0.05),
             ("App::PropertyFloat", "Kd", "Gains", "derivative gain [output s per rad/s]", 0.0),
             ("App::PropertyFloat", "TauD", "Gains", "derivative filter time constant [s]", 0.01),
             ("App::PropertyFloat", "Lag", "Gains", "first-order actuator time constant [s] (> 0)", 0.05),
             ("App::PropertyFloat", "Offset", "Output", "output offset [deg for pitch, kg/s for fuel]", 38.52),
             ("App::PropertyBool", "OffsetFromTrim", "Output", "if the analysis trims the pitch or the fuel flow, the "
              "trimmed value takes the place of the offset and of the initial output", True),
             ("App::PropertyBool", "Limits", "Limits", "output limits", True),
             ("App::PropertyEnumeration", "LimitMode", "Limits", "limits relative to the offset or absolute",
              ["relative to the offset", "absolute"]),
             ("App::PropertyFloat", "LimitLow", "Limits", "lower limit [deg / kg/s]", -20.0),
             ("App::PropertyFloat", "LimitHigh", "Limits", "upper limit [deg / kg/s]", 20.0),
             ("App::PropertyEnumeration", "LimitAt", "Limits", "limits at the output or at the command before the lag",
              ["output", "command"]),
             ("App::PropertyFloat", "RateLimit", "Limits", "output rate limit [deg/s or kg/s per s] (0: none)", 0.0),
             ("App::PropertyBool", "AntiWindup", "Limits", "hold the integral while saturated", False),
             ("App::PropertyEnumeration", "InitialOutputMode", "Initial state", "initial output = offset, or the value "
              "below (the integral starts at (y0 - offset) / ki)", ["offset", "value"]),
             ("App::PropertyFloat", "InitialOutput", "Initial state", "initial output [deg / kg/s]", 38.374)]


# ============================================================================================ FlightCondition
class FlightCondition(_Base):
    Type = "FlightCondition"
    PROPS = [("App::PropertyFloat", "Altitude", "Flight", "pressure altitude [m] (25,000 ft = 7,620 m)", 0.0),
             ("App::PropertyFloat", "DeltaISA", "Flight", "temperature offset from ISA [K] (engine and air data)", 0.0),
             ("App::PropertyEnumeration", "SpeedInput", "Flight", "flight speed given as KEAS, true airspeed or Mach",
              ["KEAS", "true airspeed", "Mach"]),
             ("App::PropertyFloat", "KEAS", "Flight", "equivalent airspeed [kt]", 0.0),
             ("App::PropertyFloat", "TAS", "Flight", "true airspeed [m/s]", 0.0),
             ("App::PropertyFloat", "Mach", "Flight", "flight Mach number", 0.0),
             ("App::PropertyEnumeration", "AirData", "Air data", "ISA from the altitude, or the values below",
              ["ISA", "manual"]),
             ("App::PropertyFloat", "Density", "Air data", "manual density [kg/m^3]", 1.225),
             ("App::PropertyFloat", "SoundSpeed", "Air data", "manual speed of sound [m/s]", 340.294),
             ("App::PropertyString", "State", "Info", "rho, a, V, Mach of the last recompute", "")]

    def setup(self, obj, init=False):
        super().setup(obj, init)
        obj.setEditorMode("State", 1)

    def execute(self, obj):
        s = flight_state(obj)
        txt = "rho %.6g kg/m^3, a %.6g m/s, V %.6g m/s, Mach %.5f" % (s["rho"], s["a"], s["V"], s["mach"])
        if obj.State != txt:
            obj.State = txt
