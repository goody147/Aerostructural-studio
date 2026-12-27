# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""Drive train of a document as the data of the multibody analysis (FreeCAD App only, runs headless).

    b = build(doc)      dict(model=lateral model or None, rep=its build report or None, drive=drivemodel.Drive or None,
                             notes=[...])

A ShaftBody becomes a shaft, and a gear, an engine, a casing or a governor on a Rotor or Casing object a station of the
lateral model at its position x. The spool inertia of a geared engine is added to the inertia of its ShaftBody. The
names in the results are the labels of the objects.
"""
from __future__ import annotations

import os

from . import drivemodel as V
from . import objects as O
from .dtobjects import (KNOT, MM, RPM, GearPair, Propeller, engine_path, flight_state, propeller_path,
                        read_propeller_model)
from .objects import length_mm, rd_type

TYPES = ("ShaftBody", "GearPair", "Engine", "Propeller", "Governor", "FlightCondition")
WAKES = {"free": "free vortex wake", "rigid": "rigid vortex wake"}


def has_rotor(doc):
    return bool(O.rd_objects(doc, "Rotor"))


def has_drivetrain(doc):
    return any(O.rd_objects(doc, t) for t in TYPES if t != "FlightCondition")


def build(doc, model=None, rep=None):
    """Lateral model of the document (if it has a rotor) and its drive train."""
    if model is None and has_rotor(doc):
        from . import docmodel
        model, rep = docmodel.build_model(doc)
    if not has_drivetrain(doc):
        return dict(model=model, rep=rep, drive=None, notes=[])
    r = _Reader(doc, rep)
    return dict(model=model, rep=rep, drive=r.drive, notes=r.notes)


def _signal(obj, prop):
    try:
        return V.signal(getattr(obj, prop))
    except ValueError as e:
        raise ValueError("%s.%s: %s" % (obj.Label, prop, e))


def _number_pairs(obj, prop):
    out = []
    for ln in getattr(obj, prop):
        p = ln.replace(",", " ").split()
        if not p:
            continue
        try:
            out.append((float(p[0]), float(p[1])))
        except (IndexError, ValueError):
            raise ValueError("%s.%s: give two numbers per line (%r)" % (obj.Label, prop, ln))
    return out


def engine_facts(path):
    """Number of spools, their inertias [kg m^2] and the name of the burner of an engine file."""
    n, inertia, burner = 1, {}, ""
    with open(path, encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            p = ln.split("#")[0].split()
            if p[:1] == ["spools"]:
                n = int(p[1])
            elif p[:1] == ["spool"] and len(p) > 1:
                q = dict(zip(p[2::2], p[3::2]))
                inertia[int(p[1])] = float(q.get("inertia", 0.0))
            elif p[:1] == ["component"] and len(p) > 2 and p[2] == "burner" and not burner:
                burner = p[1]
    return n, [inertia.get(k + 1, 0.0) for k in range(n)], burner


class _Reader:
    """Objects of a document -> Drive; notes for the log of the analysis."""

    def __init__(self, doc, rep):
        self.drive, self.notes = V.Drive(), []
        self.shaft_of_rotor = {b["object"]: name for name, b in (rep or {}).get("beams", {}).items()}
        self.used, self.name = set(self.shaft_of_rotor.values()), {}
        obj = {t: O.rd_objects(doc, t) for t in TYPES}
        for t in TYPES:
            for o in obj[t]:
                self.name[o.Name] = self._unique(o.Label)
        for o in obj["FlightCondition"]:
            self._flight(o)
        for o in obj["ShaftBody"]:
            self._shaft(o, obj["Engine"])
        for o in obj["GearPair"]:
            self._pair(o)
        for o in obj["Governor"]:
            self._governor(o)
        for o in obj["Engine"]:
            self._engine(o)
        for o in obj["Propeller"]:
            self._propeller(o)
        self.drive.reference = self._reference()

    def _unique(self, label):
        n, k = label, 1
        while n in self.used:
            k += 1
            n = "%s_%d" % (label, k)
        self.used.add(n)
        return n

    def _gear(self, obj, x_mm, what):
        """Name of a ShaftBody, or of a station of a rotor or a casing, which its first use adds."""
        if rd_type(obj) == "ShaftBody":
            return self.name[obj.Name]
        if rd_type(obj) not in ("Rotor", "Casing"):
            raise ValueError("%s: select a ShaftBody, a Rotor or a Casing%s" % (
                what, " (it is %s)" % obj.Label if obj is not None else ""))
        body = self.shaft_of_rotor.get(obj.Name)
        if body is None:
            raise ValueError("%s: %s is not a part of the lateral model" % (what, obj.Label))
        x = length_mm(x_mm) / MM
        for st in self.drive.stations:
            if st.body == body and abs(st.x - x) <= 1.0e-12:
                return st.name
        self.drive.stations.append(V.Station(self._unique("%s@%g" % (body, length_mm(x_mm))), body, x))
        return self.drive.stations[-1].name

    def _governor_of(self, o, output):
        if o.Governor is None or o.Governor.Name not in self.name:
            raise ValueError("%s: the governor is not set" % o.Label)
        if o.Governor.Output != output:
            raise ValueError("%s: the output of the governor %s is %r" % (o.Label, o.Governor.Label, o.Governor.Output))
        return self.name[o.Governor.Name]

    def _flight(self, o):
        speed = {"KEAS": ("EQUIVALENT_AIRSPEED", float(o.KEAS) * KNOT),
                 "true airspeed": ("TRUE_AIRSPEED", float(o.TAS)),
                 "Mach": ("MACH_NUMBER", float(o.Mach))}[o.SpeedInput]
        q = flight_state(o)
        self.drive.flights.append(V.FlightState(self.name[o.Name], q["alt_m"], q["dT"], speed, (
            q["rho"], q["a"], q["V"], q["mach"]) if o.AirData == "manual" else None))

    def _flight_of(self, o):
        return self.name[o.Flight.Name] if o.Flight is not None else None

    def _shaft(self, o, engines):
        J = float(o.Ip)
        for e in engines:
            if e.SpoolMode == "geared" and e.AddReflectedInertia and e.Target == o:
                J += float(e.Ratio) ** 2 * float(e.SpoolInertia)
        torque = _signal(o, "TorqueDrive")
        if torque is None and float(o.Torque) != 0.0:
            torque = float(o.Torque)
        speed = None
        if o.Support == "imposed speed":
            speed = _signal(o, "SpeedDrive")
            speed = float(o.SpeedRpm) * RPM if speed is None else speed
        self.drive.shafts.append(V.DriveShaft(
            self.name[o.Name], tuple(length_mm(getattr(o, a)) / MM for a in "XYZ"), float(o.Mass), J, float(o.It),
            {"imposed speed": "speed"}.get(o.Support, o.Support), float(o.K), float(o.C), float(o.KAxial), float(o.Kt),
            speed, None if o.InitialSpeed == "from gear kinematics" else float(o.InitialRpm) * RPM, torque,
            (float(o.DragLinear), float(o.DragQuadratic))))

    def _pair(self, o):
        if o.Gear1 is None or o.Gear2 is None:
            raise ValueError("%s: Gear1 and Gear2 must be set" % o.Label)
        rb1, rb2 = GearPair.radii_m(o)[:2]
        if o.StiffnessModel == "mean":
            k = dict(type="mean", km=float(o.MeshStiffness), harmonics=_number_pairs(o, "StiffnessHarmonics"))
        elif o.StiffnessModel == "contact ratio":
            k = dict(type="contact_ratio", eps_a=float(o.ContactRatio), kt=float(o.ToothPairStiffness),
                     harmonics=int(o.ContactHarmonics))
        else:
            rows = _number_pairs(o, "StiffnessTable")
            if len(rows) < 2:
                raise ValueError("%s: the stiffness table needs at least two rows 'angle stiffness'" % o.Label)
            k = dict(type="table", theta=[a for a, _ in rows], k=[b for _, b in rows])
        te = _number_pairs(o, "TEHarmonics")
        error = None
        if float(o.TransmissionError) != 0.0 or te:
            error = (float(o.TransmissionError) * 1.0e-6, [(a * 1.0e-6, b * 1.0e-6) for a, b in te])
        self.drive.pairs.append(V.GearPair(
            self.name[o.Name], self._gear(o.Gear1, o.X1, o.Label), self._gear(o.Gear2, o.X2, o.Label), rb1, rb2,
            int(o.Teeth1), int(o.Teeth2), bool(o.Internal), float(o.PressureAngle), float(o.HelixAngle),
            -1 if int(o.Hand) == -1 else 1, -1 if int(o.Flank) == -1 else 1, k, float(o.MeshPhase),
            float(o.MeshDamping), error,
            (float(o.BacklashGap) * 1.0e-6, o.BacklashModel, float(o.BacklashEps) * 1.0e-6) if o.Backlash
            else None))

    def _governor(self, o):
        reference = _signal(o, "ReferenceDrive")
        self.drive.governors.append(V.SpeedGovernor(
            self.name[o.Name], self._gear(o.SpeedGear, o.SpeedX, "%s.SpeedGear" % o.Label), o.Output,
            float(o.ReferenceRpm) * RPM if reference is None else reference, float(o.Kp), float(o.Ki), float(o.Kd),
            float(o.TauD), float(o.Lag), float(o.Offset), (float(o.LimitLow), float(o.LimitHigh)) if o.Limits else None,
            o.LimitMode == "relative to the offset", o.LimitAt, float(o.RateLimit), bool(o.AntiWindup),
            None if o.InitialOutputMode == "offset" else float(o.InitialOutput), bool(o.OffsetFromTrim)))

    def _engine(self, o):
        if o.Target is None and o.SpoolMode != "internal":
            raise ValueError("%s: Target must be set for the spool mode %r" % (o.Label, o.SpoolMode))
        path = engine_path(o)
        n, inertia, burner = engine_facts(path)
        power = int(o.PowerSpool) - 1 if int(o.PowerSpool) > 0 else n - 1
        if power >= n:
            raise ValueError("%s: PowerSpool is %d, but the engine file has %d spool%s" % (
                o.Label, power + 1, n, "s" if n > 1 else ""))
        target = self._gear(o.Target, o.TargetX, "%s.Target" % o.Label) if o.Target is not None else None
        if o.Dynamometer and target is None:
            raise ValueError("%s: the dynamometer needs a target" % o.Label)
        if o.SpoolMode == "geared" and o.AddReflectedInertia and rd_type(o.Target) != "ShaftBody":
            self.notes.append("%s: the spool inertia referred to %s, ratio^2 x %g = %.4g kg m^2, is not in the model "
                              "of the rotor; a Disk can add it" % (o.Label, o.Target.Label, float(o.SpoolInertia),
                                                               float(o.Ratio) ** 2 * float(o.SpoolInertia)))
        rpm, others = list(o.OtherSpoolsRpm), []
        for k in range(n):
            if k == power:
                continue
            if inertia[k] <= 0.0:
                raise ValueError("%s: spool %d has no inertia in the engine file" % (o.Label, k + 1))
            w = rpm[len(others)] if len(others) < len(rpm) else 0.0
            others.append((inertia[k], w * RPM if w else None))
        internal = o.SpoolMode == "internal"
        fuel, governor = float(o.Fuel), None
        if o.FuelMode == "governor":
            governor = self._governor_of(o, "fuel")
        elif o.FuelMode == "drive":
            fuel = _signal(o, "FuelDrive")
            if fuel is None:
                raise ValueError("%s: FuelDrive is empty" % o.Label)
        self.drive.engines.append(V.DriveEngine(
            self.name[o.Name], path, target, o.SpoolMode, 1.0 if o.SpoolMode == "node" else float(o.Ratio),
            float(o.SpoolInertia),
            (float(o.QuillStiffness), float(o.QuillDamping)) if internal and o.Coupling and target else None,
            {"value": float(o.QuillTwistValue), "zero": 0.0}.get(o.QuillTwist),
            float(o.InitialSpoolRpm) * RPM if internal and float(o.InitialSpoolRpm) else None, power, others,
            self._gear(o.Casing, o.CasingX, "%s.Casing" % o.Label) if o.Casing is not None else None, fuel,
            float(o.Fuel), governor, self._flight_of(o), float(o.AccessoryTorque), bool(o.Dynamometer), burner))

    def _propeller(self, o):
        if rd_type(o.Hub) != "ShaftBody":
            raise ValueError("%s: Hub must be a ShaftBody" % o.Label)
        path = propeller_path(o)
        m = read_propeller_model(path)
        rows = [tuple(r) for r in Propeller.geometry_m(o)]
        tables = []
        for ln in o.Tables:
            p = ln.split(None, 1)
            if len(p) != 2:
                continue
            f = os.path.join(os.path.dirname(path), p[1].strip())       # an absolute path stays as it is
            if not os.path.isfile(f):
                raise ValueError("%s: section table not found: %s" % (o.Label, f))
            tables.append((float(p[0]), os.path.abspath(f)))
        if not rows or not tables:
            raise ValueError("%s: the blades need rows of the geometry and section tables" % o.Label)
        pitch, governor = None, None
        if o.PitchMode == "governor":
            governor = self._governor_of(o, "pitch")
        elif o.PitchMode == "drive":
            pitch = _signal(o, "PitchDrive")
            if pitch is None:
                raise ValueError("%s: PitchDrive is empty" % o.Label)
        for prop, text in (("TipLoss", "the tip-loss text"), ("BemLag", "the time lag of the inflow")):
            if prop in o.PropertiesList and getattr(o, prop) and (prop != "BemLag" or o.Inflow == "bem"):
                self.notes.append("%s: %s of the document (property %s) is not used" % (o.Label, text, prop))
        s = m["sections"]
        self.drive.propellers.append(V.DrivePropeller(
            self.name[o.Name], self.name[o.Hub.Name], int(o.BladeCount), length_mm(o.Radius) / MM,
            length_mm(o.RootRadius) / MM, rows, s["rows"], tables,
            float(o.Damping) if float(o.Damping) >= 0.0 else float(s["damping_mu"]), float(o.StiffnessFactor),
            float(o.Pitch), pitch, governor, self._flight_of(o), o.Inflow, bool(o.BemTipLoss),
            bool(o.BemHubLoss), bool(o.BemSwirl), int(o.Bands) if o.TableMode == "bands" else 0, int(o.Elements),
            int(o.Stations), V.VortexWake(o.WakeGeometry, float(o.WakeRevolutions), int(o.WakeSteps),
                                          bool(o.WakeShedVorticity), length_mm(o.WakeCoreRadius) / MM,
                                          float(o.WakeCoreGrowth), float(o.WakeReferenceRpm) * RPM)))

    def _reference(self):
        """Shaft that sets the speeds of the panel: that of the first governor, the hub of the first propeller, or the
        first shaft that has a speed."""
        d = self.drive
        if d.governors:
            g = d.governors[0]
            return g.gear, V.value_at(g.reference) or 0.0, "governor %s" % g.name
        if d.propellers:
            p = d.propellers[0]
            return p.hub, d.shaft(p.hub).speed0 or 0.0, "hub of %s" % p.name
        for q in d.shafts:
            if q.support == "speed" and V.value_at(q.speed):
                return q.name, V.value_at(q.speed), "imposed speed"
            if q.speed0:
                return q.name, q.speed0, "speed at the start"
        return (d.shafts[0].name, 0.0, "first shaft") if d.shafts else None


def summary_lines(b):
    """Short text of a build() result for the panel."""
    out = []
    m, d = b["model"], b["drive"]
    if m is not None:
        out.append("lateral model %s: %d shafts, %d links, %d disks" %
                   (m.name, len(m.shafts), len(m.links), len(m.disks)))
    if d is None:
        return out + ["no drive train"]
    count = [(len(d.shafts), "shaft", "shafts"), (len(d.stations), "station on a rotor or casing",
             "stations on rotors or casings"), (len(d.pairs), "gear pair", "gear pairs"), (len(d.engines), "engine",
             "engines"), (len(d.propellers), "propeller", "propellers"), (len(d.governors), "governor", "governors")]
    out.append("drive train: " + ", ".join("%d %s" % (n, a if n == 1 else c) for n, a, c in count if n))
    if d.reference:
        out.append("reference speed: %s, %.6g rpm (%s)" % (d.reference[0], d.reference[1] / RPM, d.reference[2]))
    for p in d.propellers:
        kind = {"bem": "annulus momentum theory", "uniform": "uniform inflow", "dynamic inflow": "Peters-He inflow",
                "free wake": WAKES[p.wake.geometry], "no": "no induced velocity"}[p.inflow]
        more = [a for a, on in (("swirl", p.swirl), ("tip loss", p.tip_loss), ("root loss", p.root_loss)) if on]
        out.append("propeller %s: %d blades, %s%s" % (
            p.name, p.blades, kind, " with " + ", ".join(more) if p.inflow == "bem" and more else ""))
    return out + ["note: " + n for n in b["notes"]]
