# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""Drive train as data, and the input deck of its multibody model for the program rotordyn (no FreeCAD, no Qt).

    d = Drive()
    d.shafts.append(DriveShaft("PINION", (0.0, 0.0, 0.0), m=1.0, Ip=2.0e-3, It=1.0e-3, speed0=500.0))
    d.shafts.append(DriveShaft("WHEEL", (0.0, 0.0851, 0.0), m=4.0, Ip=8.0e-3, It=4.0e-3))
    d.pairs.append(GearPair("MESH", "PINION", "WHEEL", 0.03, 0.05, 24, 40, stiffness=dict(type="mean", km=2.0e8)))
    w = DeckWriter(d, settings)         w.text: the deck; w.channels: the quantities that its results give

The shafts of the drive train turn about axes along x. A shaft is a rigid body on a bearing of its own; the rotors and
casings of the lateral model enter as flexible shafts (RotorBlocks), and a gear, an engine or a governor is connected
to them at a Station. Units: SI and rad/s, except for the pitch of propellers in degrees (with the output and the
limits of a pitch governor).

A quantity that may vary in time is a number, a table [(t, value), ...] with linear interpolation, or a text, which is
an expression of the deck in the time t (function ``signal``).
"""
from __future__ import annotations

import math
import re
from dataclasses import dataclass, field
from typing import Callable, Dict, List, Optional, Sequence, Tuple

from .deckmodel import _ascii, _deck_names, _fill, _n

RPM = math.pi / 30.0
DEG = math.pi / 180.0
RESERVED = {"T", "PI", "DEG", "RPM", "OMEGA", "UNBALANCE_FACTOR", "DAMPING_TIME", "SPEED_RATE", "SPIN_UP_TIME"}


# ================================================================================================ values against time
def signal(text):
    """Value against time from the text of a property: None for an empty text, a number, a table from the rows
    't value; t value; ...', or the text itself as an expression in t. The texts of earlier documents (drive callers
    of the program MBDyn: const, linear, ramp, piecewise linear, string) are converted."""
    s = str(text).strip().rstrip(";").strip()
    if not s:
        return None
    try:
        return float(s)
    except ValueError:
        pass
    if ";" in s or "\n" in s:
        rows = [r.replace(",", " ").split() for r in re.split(r"[;\n]", s) if r.strip()]
        try:
            return _table([(float(a), float(b)) for a, b in rows], s)
        except ValueError:
            raise ValueError("%r: a table consists of rows 't value' separated by semicolons, with increasing times" %
                             s)
    p = [a.strip() for a in s.split(",")]
    kind = p[0].lower()
    try:
        if kind == "const":
            return float(p[1])
        if kind == "linear":
            return "%s + %s * t" % (_n(p[1]), _n(p[2]))
        if kind == "ramp":
            t0, t1 = float(p[2]), math.inf if p[3].lower() == "forever" else float(p[3])
            top = "max(t, %s)" % _n(t0) if t1 == math.inf else "clip(t, %s, %s)" % (_n(t0), _n(t1))
            return "%s + %s * (%s - %s)" % (_n(p[4]), _n(p[1]), top, _n(t0))
        if kind == "piecewise linear":
            v = [float(a) for a in p[2:2 + 2 * int(p[1])]]
            return _table(list(zip(v[0::2], v[1::2])), s)
    except (IndexError, ValueError):
        raise ValueError("%r: the values of this drive cannot be read" % s)
    if kind == "string":
        return re.sub(r"\bTime\b", "t", ",".join(p[1:]).strip().strip('"'))
    if "{node}" in s or re.match(r"[a-z][a-z ]*,", s, re.I) and "(" not in s:
        raise ValueError("%r: give a number, a table 't value; t value; ...' or an expression in the time t" % s)
    return s


def _table(rows, s):
    if len(rows) < 2 or any(b[0] <= a[0] for a, b in zip(rows, rows[1:])):
        raise ValueError(s)
    return rows


def value_at(sig, t=0.0):
    """Value of a number or of a table at a time; None for an expression."""
    if isinstance(sig, (int, float)):
        return float(sig)
    if isinstance(sig, list):
        if t <= sig[0][0]:
            return sig[0][1]
        for (ta, a), (tb, b) in zip(sig, sig[1:]):
            if t <= tb:
                return a + (t - ta) / (tb - ta) * (b - a)
        return sig[-1][1]
    return None


# ================================================================================================ data
@dataclass
class DriveShaft:
    """Rigid shaft or gear body on an axis of its own along x."""
    name: str
    position: Tuple[float, float, float] = (0.0, 0.0, 0.0)
    m: float = 1.0
    Ip: float = 1.0e-3                      # with the reflected inertia of the spools geared to it
    It: float = 5.0e-4
    support: str = "hinge"                  # 'hinge', 'elastic' or 'speed' (imposed speed)
    k: float = 0.0                          # elastic bearing: lateral stiffness and damping
    c: float = 0.0
    k_axial: float = 0.0
    kt: float = 0.0
    speed: object = None                    # imposed speed [rad/s]: number or table
    speed0: Optional[float] = None          # speed at the start [rad/s]; None: from the gear pairs
    torque: object = None                   # torque about x [N m]
    drag: Tuple[float, float] = (0.0, 0.0)  # c1, c2 of the load -(c1 w + c2 w |w|)


@dataclass
class Station:
    """Point of a rotor or a casing of the lateral model (label of the shaft, x [m])."""
    name: str
    body: str
    x: float


@dataclass
class GearPair:
    """stiffness: {'type': 'mean', 'km', 'harmonics': [(a, b), ...]}, {'type': 'contact_ratio', 'eps_a', 'kt',
    'harmonics': n} or {'type': 'table', 'theta': [...], 'k': [...]}; error: (e0, [(a, b), ...]) in m;
    backlash: (gap [m], 'smooth' or 'piecewise', width [m])."""
    name: str
    gear1: str
    gear2: str
    rb1: float
    rb2: float
    z1: int = 1
    z2: int = 0
    internal: bool = False
    pressure_deg: float = 20.0
    helix_deg: float = 0.0
    hand: int = 1
    flank: int = 1
    stiffness: dict = field(default_factory=dict)
    phase_deg: float = 0.0
    damping: float = 0.0
    error: Optional[tuple] = None
    backlash: Optional[tuple] = None


@dataclass
class FlightState:
    """Altitude [m], offset from the standard temperature [K] and airspeed: ('EQUIVALENT_AIRSPEED' or 'TRUE_AIRSPEED',
    m/s) or ('MACH_NUMBER', value). air: density and speed of sound in place of the standard atmosphere, with the true
    airspeed and the Mach number."""
    name: str
    altitude: float = 0.0
    dT: float = 0.0
    speed: Tuple[str, float] = ("MACH_NUMBER", 0.0)
    air: Optional[Tuple[float, float, float, float]] = None


@dataclass
class SpeedGovernor:
    """Speed governor of a shaft or a station. The offset, the limits, the rate and the initial output are in degrees
    for the output 'pitch' and in kg/s for 'fuel'; the gains are in rad or kg/s per rad/s."""
    name: str
    gear: str
    output: str = "pitch"
    reference: object = 0.0                 # rad/s
    kp: float = 0.0
    ki: float = 0.0
    kd: float = 0.0
    tau_d: float = 0.01
    lag: float = 0.05
    offset: float = 0.0
    limits: Optional[Tuple[float, float]] = None
    relative: bool = True                   # limits relative to the offset
    limit_at: str = "output"
    rate: float = 0.0
    anti_windup: bool = False
    start: Optional[float] = None           # initial output; None: the offset
    from_trim: bool = True                  # a trimmed pitch takes the place of the offset and the initial output


@dataclass
class DriveEngine:
    """Gas-turbine engine. mode: how the power spool is connected to the target: 'geared' (rigid ratio), 'node' (the
    target is the spool) or 'internal' (a spool of its own, with a quill shaft (stiffness, damping) on the spool side).
    others: (inertia, speed at the start or None for the balanced speed) of the other spools in the order of the
    engine file."""
    name: str
    file: str
    target: Optional[str] = None
    mode: str = "geared"
    ratio: float = 1.0
    inertia: float = 0.0
    quill: Optional[Tuple[float, float]] = None
    twist: Optional[float] = None           # twist of the quill shaft at the start [rad]; None: in equilibrium
    speed0: Optional[float] = None          # speed of an internal power spool at the start; None: ratio x target
    power_spool: int = 0
    others: List[Tuple[float, Optional[float]]] = field(default_factory=list)
    casing: Optional[str] = None
    fuel: object = 0.0                      # kg/s
    fuel0: float = 0.0                      # fuel flow at the start, where fuel is an expression or a governor acts
    governor: Optional[str] = None
    flight: Optional[str] = None
    accessory: float = 0.0
    dynamometer: bool = False
    burner: str = ""                        # name of the burner in the engine file


@dataclass
class VortexWake:
    """Options of the wake of a propeller with the inflow 'free wake'."""
    geometry: str = "free"                  # 'free' or 'rigid'
    revolutions: float = 2.0                # length
    steps: int = 36                         # layers per revolution
    shed: bool = True                       # vorticity that a varying circulation sheds
    core: float = 0.0                       # core radius of a new vortex [m]; 0: value of the program
    growth: float = 0.0                     # of the square of the core radius with the age [m^2/s]
    speed: float = 0.0                      # for the time between two layers [rad/s]; 0: speed at the start


@dataclass
class DrivePropeller:
    """Propeller with flexible blades. rows: (radius, chord, twist [deg], thickness [%]); sections: dicts with s (radius
    [m]), EA, GA, EI2, EI3, GJ, m, i22, i33; tables: (thickness [%], C81 file)."""
    name: str
    hub: str
    blades: int
    radius: float
    root: float
    rows: List[Tuple[float, float, float, float]]
    sections: List[dict]
    tables: List[Tuple[float, str]]
    damping: float = 0.0                    # structural damping time of the blades [s]
    stiffness_factor: float = 1.0
    pitch_deg: float = 0.0
    pitch: object = None                    # expression or table [rad] in place of the constant pitch
    governor: Optional[str] = None
    flight: Optional[str] = None
    inflow: str = "bem"                     # 'bem', 'uniform', 'dynamic inflow', 'free wake' or 'no'
    tip_loss: bool = True
    root_loss: bool = False
    swirl: bool = True
    bands: int = 0                          # > 0: thickness constant in so many equal bands
    elements: int = 4
    stations: int = 4                       # aerodynamic stations per element
    wake: VortexWake = field(default_factory=VortexWake)

    def rigid(self):
        """Mass, polar and transverse inertia of the blades about the center of the hub, with straight radial blades and
        the sections at the middles of the elements, as the program takes them."""
        n, r0, h = self.elements, self.root, (self.radius - self.root) / self.elements
        m = Jp = Jt = 0.0
        for k in range(n):
            r = r0 + (k + 0.5) * h
            q = self.section_at(r)
            c2 = math.cos((self.pitch_deg + self.twist_at(r)) * DEG) ** 2      # section axis 2 is the chord
            mr2 = q["m"] * (r * r + h * h / 12.0)
            m += self.blades * h * q["m"]
            Jp += self.blades * h * (mr2 + q["i33"] * c2 + q["i22"] * (1.0 - c2))
            Jt += 0.5 * self.blades * h * (mr2 + q["i22"] * c2 + q["i33"] * (1.0 - c2) + q["i22"] + q["i33"])
        return m, Jp, Jt

    def twist_at(self, r):
        return value_at([(a[0], a[2]) for a in self.rows], r)

    def section_at(self, r):
        rows = self.sections
        if r <= rows[0]["s"]:
            return rows[0]
        for a, b in zip(rows, rows[1:]):
            if r <= b["s"]:
                f = (r - a["s"]) / (b["s"] - a["s"])
                return {k: a[k] + f * (b[k] - a[k]) for k in ("m", "i22", "i33")}
        return rows[-1]


@dataclass
class Drive:
    shafts: List[DriveShaft] = field(default_factory=list)
    stations: List[Station] = field(default_factory=list)
    pairs: List[GearPair] = field(default_factory=list)
    governors: List[SpeedGovernor] = field(default_factory=list)
    engines: List[DriveEngine] = field(default_factory=list)
    propellers: List[DrivePropeller] = field(default_factory=list)
    flights: List[FlightState] = field(default_factory=list)
    reference: Optional[Tuple[str, float, str]] = None      # shaft or station, its speed [rad/s], where it comes from

    def shaft(self, name):
        return next((s for s in self.shafts if s.name == name), None)

    def station(self, name):
        return next((s for s in self.stations if s.name == name), None)

    def governor(self, name):
        for g in self.governors:
            if g.name == name:
                return g
        raise ValueError("no governor %r" % name)


def parts(drive):
    """Part of every station: a rotor or casing of the lateral model turns as one and has the name '@' + its label."""
    return {st.name: "@" + st.body for st in drive.stations}


def gear_speeds(drive, start):
    """Speeds of all parts that gear pairs connect to those of start {part: speed}."""
    parent, w, queue = parts(drive), dict(start), list(start)
    while queue:
        a = queue.pop(0)
        for p in drive.pairs:
            g1, g2 = parent.get(p.gear1, p.gear1), parent.get(p.gear2, p.gear2)
            for x, y, ratio in ((g1, g2, p.rb1 / p.rb2), (g2, g1, p.rb2 / p.rb1)):
                if x == a and y not in w:
                    w[y] = (ratio if p.internal else -ratio) * w[x]
                    queue.append(y)
    return w


def shares(drive):
    """Imposed speeds of the shafts relative to the first one."""
    out, first = {}, None
    for q in drive.shafts:
        if q.support == "speed":
            v = value_at(q.speed)
            if v is None:
                raise ValueError("%s: an imposed speed is a number or a table of time and speed" % q.name)
            first = v if first is None else first
            out[q.name] = v / first if first else 1.0
    return out


def imposed_speeds(drive, s):
    """Speeds of the shafts with an imposed speed at the start [rad/s]. The profiles with a speed in the settings give
    it to the first of these shafts, and the others turn in the same proportion as in the document."""
    f = shares(drive)
    if s["analysis"] == "time" and s["profile"] in ("constant speed", "run-up"):
        rpm = float(s["rpm"] if s["profile"] == "constant speed" else s["rpm_start"])
        return {n: a * rpm * RPM for n, a in f.items()}
    return {n: value_at(drive.shaft(n).speed) for n in f}


@dataclass
class RotorBlocks:
    """Rotors and casings of the lateral model as blocks of the multibody deck, which the program has written
    (analysis MULTIBODY_DECK): text, deck names of all its objects, nodes {shaft: [(x, node), ...]}, speed ratios of the
    shafts, and the displacement sensors and links that the results take (label, deck name)."""
    text: str
    names: List[str]
    nodes: Dict[str, List[Tuple[float, str]]]
    ratios: Dict[str, float]
    sensors: List[Tuple[str, str]] = field(default_factory=list)
    links: List[Tuple[str, str]] = field(default_factory=list)
    driven: bool = False
    speed0: float = 0.0                     # parameter OMEGA [rad/s]

    def node(self, body, x):
        for q, n in self.nodes[body]:
            if abs(q - x) <= 1.0e-9:
                return n
        raise ValueError("no node of %s at x = %g m" % (body, x))


@dataclass
class Channel:
    """Quantity of a time run: columns of the result file and the function that makes it from them."""
    name: str
    unit: str
    group: str
    columns: List[str]
    make: Callable


# ================================================================================================ deck
def _file(path):
    p = str(path).replace("\\", "/")
    return p if re.fullmatch(r"[A-Za-z0-9_./:\-]+", p) else '"%s"' % p


def _lines(items, indent=8):
    return " " * indent + _fill(items, " ", indent)


class DeckWriter:
    """Input deck of a drive train for the settings of ``mbjobs.default_settings`` (and 'speeds', those of the modes
    [rpm]), with the blocks of the rotors if there are any. Attributes: text, notes, channels; duration, dt, steps and
    every of a time run; static, True if the run starts from the static equilibrium (analysis REST); point_trim (name
    of the operating point of the propeller) and point_engine {engine: (point, fuel flow from the trim, text of the fuel
    flow)}."""

    def __init__(self, drive: Drive, s: dict, rotor: Optional[RotorBlocks] = None, name: str = "drive train"):
        self.d, self.s, self.rotor, self.name = drive, s, rotor, name
        self.modes = s["analysis"] == "campbell"
        self.profile = "as modeled" if self.modes else s["profile"]
        self.notes: List[str] = []
        self.channels: List[Channel] = []
        self.functions: List[str] = []
        self.loads: List[str] = []
        self.sensors: List[str] = []
        self.params: List[Tuple[str, str, str]] = []
        self.used_params = set(RESERVED)
        d = drive
        labels = [o.name for o in d.shafts + d.stations + d.pairs + d.governors + d.engines + d.propellers + d.flights]
        if len(set(labels)) != len(labels):
            raise ValueError("two objects of the drive train have the same name")
        self.taken = set(rotor.names if rotor else ())
        self.nm = _deck_names(labels, self.taken)
        self.taken |= set(self.nm.values())
        self.point_trim, self.point_engine, self.trimmed_engine, self._ratios = None, {}, None, {}
        self.static = False
        self._speeds()
        self._signals()
        self.text = self._write()

    # -------------------------------------------------------------------------------------------- names
    def _param(self, name, expr, comment=""):
        """Adds a parameter; returns its name."""
        base = n = re.sub(r"[^A-Za-z0-9_]", "_", name)
        k = 1
        while n.upper() in self.used_params:
            k += 1
            n = "%s_%d" % (base, k)
        self.used_params.add(n.upper())
        self.params.append((n, expr, comment))
        return n

    def _point(self, name):
        """Name of an operating point, which starts the names of parameters."""
        base = n = re.sub(r"[^A-Za-z0-9_]", "_", name if re.match(r"[A-Za-z_]", name) else "P" + name)
        k = 1
        while n.upper() in self.used_params:
            k += 1
            n = "%s_%d" % (base, k)
        self.used_params.add(n.upper())
        return n

    def _unique(self, name):
        n = list(_deck_names([name], self.taken).values())[0]
        self.taken.add(n)
        return n

    def _node(self, gear):
        """Node of a shaft or of a station."""
        st = self.d.station(gear)
        return self.rotor.node(st.body, st.x) if st else self.nm[gear]

    def _time(self, sig, name, integral=False):
        """Text of a value against time; a table becomes a time function of the deck."""
        if isinstance(sig, list):
            n = self._unique(name)
            t = ["@FUNCTION_TYPE {TABLE_INTEGRAL}"] if integral else []
            t += ["@TIMES {%s}" % ", ".join(_n(a) for a, b in sig), "@VALUES {%s}" % ", ".join(_n(b) for a, b in sig)]
            self.functions += ["    @TIME_FUNCTION_NAME {%s} {" % n, _lines(t), "    }"]
            return n
        return _n(sig) if isinstance(sig, (int, float)) else "%s" % sig

    # -------------------------------------------------------------------------------------------- speeds at the start
    def _speeds(self):
        """Speeds at the start of all shafts and rotors: expressions of the deck (self.w) and numbers (self.w0). The
        speeds of the rotors and the imposed ones come first, and the gear pairs give the speeds of the other shafts."""
        d, s, rot = self.d, self.s, self.rotor
        self.w: Dict[str, str] = {}
        self.w0: Dict[str, float] = {}
        self.parent = parts(d)
        if rot:
            for b, r in rot.ratios.items():
                self.w["@" + b] = "0.0" if r == 0.0 else "OMEGA" if r == 1.0 else "%s * OMEGA" % _n(r)
                self.w0["@" + b] = r * rot.speed0
        given: List[Tuple[str, float]] = []
        ref = self._reference()
        if self.modes and not rot:
            if d.shaft(ref) is None:
                raise ValueError("no shaft for the speed range of the modes")
            given.append((ref, float(s["speeds"][0]) * RPM))
        given += list(imposed_speeds(d, s).items())
        given += [(q.name, q.speed0) for q in d.shafts if q.support != "speed" and q.speed0 is not None]
        queue = [g for g in self.w if g.startswith("@")]
        while True:
            while queue:                                                    # speeds that the gear pairs give
                a = queue.pop(0)
                for p in d.pairs:
                    g1, g2 = self._part(p.gear1), self._part(p.gear2)
                    for x, y, rx, ry in ((g1, g2, p.rb1, p.rb2), (g2, g1, p.rb2, p.rb1)):
                        if x == a and y not in self.w:
                            sign = 1.0 if p.internal else -1.0
                            self.w0[y] = sign * self.w0[x] * rx / ry
                            self.w[y] = self._param("W_" + self.nm[y], "%s%s * %s / %s" % (
                                "" if p.internal else "-", self.w[x], _n(rx), _n(ry)), "gear pair " + self.nm[p.name])
                            queue.append(y)
            while given and given[0][0] in self.w:
                n, v = given.pop(0)
                if not self.modes and abs(self.w0[n] - v) > 1.0e-6 * max(abs(v), abs(self.w0[n])):
                    text = "the speed %g rpm of %s does not fit the gear pairs, which give %g rpm" % (
                        v / RPM, n, self.w0[n] / RPM)
                    if d.shaft(n).support == "speed":
                        raise ValueError(text)
                    self.notes.append(text + " at the start")
            if not given:
                break
            n, v = given.pop(0)
            self.w0[n] = v
            self.w[n] = self._param("W_" + self.nm[n], "%s * RPM" % _n(_round(v / RPM)))
            queue.append(n)
        for q in d.shafts:
            if q.name not in self.w:
                self.w[q.name], self.w0[q.name] = "0.0", 0.0
                self.notes.append("shaft %s has no speed at the start and no gear pair to a shaft with one: it starts "
                                  "at rest" % q.name)
        self.ref = ref
        self.study = "OMEGA" if rot else self.w[ref] if self.modes else None

    def _part(self, gear):
        return self.parent.get(gear, gear)

    def _speed(self, gear):
        """Speed of a shaft or a station at the start as a text."""
        return self.w[self._part(gear)]

    def _speed0(self, gear):
        return self.w0[self._part(gear)]

    def _reference(self):
        """Shaft that sets the speeds of the settings: of the settings, else of the document, else the first one."""
        n = self.s.get("ref_shaft") or (self.d.reference[0] if self.d.reference else "")
        if self.d.shaft(n) or self.d.station(n):
            return n
        return self.d.shafts[0].name if self.d.shafts else ""

    # -------------------------------------------------------------------------------------------- trim, start, events
    def _signals(self):
        """Operating points, and the fuel flows, pitches and reference speeds against time with the event of the
        profile."""
        d, s = self.d, self.s
        self.flight: Dict[Optional[str], str] = {}
        self.fuel: Dict[str, str] = {}
        self.pitch: Dict[str, tuple] = {}
        self.reference: Dict[str, str] = {}
        self.offset: Dict[str, str] = {}
        self.gov_used: List[SpeedGovernor] = []
        if self.modes:
            return
        prof, single = self.profile, len(d.engines) == 1
        event = prof in ("fuel cut", "fuel step", "reference speed step")
        if event:
            self._param("T_EVENT", _n(s["t_event"]), "time of the event [s]")
            self._param("T_RAMP", _n(max(float(s["ramp"]), 1.0e-6)), "its duration [s]")
        if prof in ("fuel step", "reference speed step"):
            self._param("STEP", "%s / 100" % _n(s["step_pct"]), "relative size of the step")
        if prof.startswith("fuel") and not d.engines:
            raise ValueError("%s: the drive train has no engine" % prof)
        if prof == "reference speed step" and not d.governors:
            raise ValueError("%s: the drive train has no governor" % prof)
        after = s["pitch_after_cut"] if prof == "fuel cut" else "as given"
        # propellers: pitch at the start
        trim = bool(s["trim_pitch"] or s["trim_fuel"])
        if trim and not d.propellers:
            raise ValueError("trim: the drive train has no propeller")
        for k, p in enumerate(d.propellers):
            g = d.governor(p.governor) if p.governor else None
            own = g.start if g and g.start is not None else g.offset if g else p.pitch_deg
            start = "%s * DEG" % _n(own)
            if k == 0 and trim:
                self.point_trim, self.trim_pitch = self._point("TRIM"), start
                if s["trim_pitch"]:
                    self.trim_pitch = None
                    if g is None or g.from_trim:
                        start = self.point_trim + "_pitch"
                        if g:
                            self.offset[g.name] = start
                    else:
                        self.notes.append("%s: the governor %s does not take its offset from the trim, so the pitch at "
                                          "the start is that of the governor" % (p.name, g.name))
            self.pitch[p.name] = (start, after)
        # engines
        for k, e in enumerate(d.engines):
            point = self._point("START" if single else "START_" + self.nm[e.name])
            on_hub = self.point_trim and e.target == d.propellers[0].hub and e.mode in ("geared", "node")
            trimmed = bool(s["trim_fuel"] and on_hub and not self.trimmed_engine)
            need = trimmed or any(w is None for _, w in e.others) or e.dynamometer or (
                e.mode == "internal" and e.quill and e.twist is None)
            f0 = value_at(e.fuel) if e.governor is None else None
            wf = self._param("WF_" + self.nm[e.name], _n(f0 if f0 is not None else e.fuel0), "fuel flow at the start "
                             "[kg/s]") if not trimmed else point + "_fuel_flow"
            if need:
                self.point_engine[e.name] = (point, trimmed, wf)
            if trimmed:
                self.trimmed_engine = e.name
                if e.governor and d.governor(e.governor).from_trim:
                    self.offset[e.governor] = wf
            if e.governor and prof != "fuel cut":
                self.fuel[e.name] = "@FUEL_GOVERNOR {%s}" % self.nm[e.governor]
                if prof == "fuel step" and k == 0:
                    raise ValueError("fuel step: the fuel flow of %s comes from a governor; take the step of the "
                                     "reference speed" % e.name)
                continue
            sig, text = e.fuel, wf
            if e.governor or trimmed or isinstance(sig, (int, float)):
                sig = None
            factor = ""
            if prof == "fuel cut":
                factor = " * (1 - ramp(t, T_EVENT, T_RAMP))"
            elif prof == "fuel step" and k == 0:
                factor = " * (1 + STEP * ramp(t, T_EVENT, T_RAMP))"
            if isinstance(sig, list):
                sig = self._table_event(sig, prof, k)
                text, factor = self._time(sig, "FUEL_" + self.nm[e.name]), ""
            elif sig is not None:
                text = "(%s)" % sig if factor else str(sig)
            self.fuel[e.name] = "@FUEL_FLOW {%s%s}" % (text, factor)
        if s["trim_fuel"] and not self.trimmed_engine:
            raise ValueError("trim: no engine drives the hub of the propeller in the geared mode or as its node")
        # governors in use
        used = {e.governor for e in d.engines if e.governor and prof != "fuel cut"}
        used |= {p.governor for p in d.propellers if p.governor and after == "as given"}
        for g in d.governors:
            if g.name in used:
                self.gov_used.append(g)
                r = self._time(g.reference, "REFERENCE_" + self.nm[g.name]) if not isinstance(
                    g.reference, (int, float)) else "%s * RPM" % _n(_round(g.reference / RPM))
                if prof == "reference speed step":
                    if isinstance(g.reference, list):
                        raise ValueError("%s: the reference speed of %s is a table" % (prof, g.name))
                    r = "(%s) * (1 + STEP * ramp(t, T_EVENT, T_RAMP))" % r
                self.reference[g.name] = r
            elif g.name not in {x for x in [e.governor for e in d.engines] + [p.governor for p in d.propellers] if x}:
                self.notes.append("governor %s acts on nothing and is left out" % g.name)

    def _table_event(self, rows, prof, k):
        """Table of a fuel flow with the event of the profile."""
        t0, t1 = float(self.s["t_event"]), float(self.s["t_event"]) + max(float(self.s["ramp"]), 1.0e-6)
        if prof == "fuel cut":
            return [r for r in rows if r[0] < t0] + [(t0, value_at(rows, t0)), (t1, 0.0)]
        if prof == "fuel step" and k == 0:
            f = 1.0 + float(self.s["step_pct"]) / 100.0
            return [r for r in rows if r[0] < t0] + [(t0, value_at(rows, t0)), (t1, f * value_at(rows, t1))] + [
                (t, f * v) for t, v in rows if t > t1]
        return rows

    # -------------------------------------------------------------------------------------------- blocks
    def _write(self):
        d, nm = self.d, self.nm
        body: List[str] = []

        def block(kind, rows):
            if rows:
                body.append("@%s_DEFINITION {" % kind)
                body.extend(rows)
                body.append("}")
        self.nodes: List[str] = []
        self.bodies: List[str] = []
        self.joints: List[str] = []
        self.springs: List[str] = []
        self.motions: List[str] = []
        flights = self._flights()
        for q in d.shafts:
            self._shaft(q)
        if self.modes:
            self._mechanical_parts()
        sections, airfoils, props = self._propellers()
        gears = [ln for p in d.pairs for ln in self._gear(p)]
        govs = [ln for g in self.gov_used for ln in self._governor(g)]
        engines = [ln for e in d.engines for ln in self._engine(e)] if not self.modes else []
        self._rotor_sensors()
        analysis, points = self._analysis(), self._points()
        head = ["! multibody model of %s" % _ascii(self.name), "! " + self._subject()]
        if self.rotor:
            head += ["", self.rotor.text.rstrip("\n"), ""]
        if self.params:
            w = max(len(n) for n, _, _ in self.params)
            head.append("@PARAMETERS {")
            rows = [("    @%-*s {%s}" % (w, n, e), c) for n, e, c in self.params]
            m = min(60, max(len(a) for a, c in rows if c) if any(c for a, c in rows) else 0)
            head += ["%-*s   ! %s" % (m, a, c) if c else a for a, c in rows]
            head.append("}")
        if not self.modes and self.s["gravity"]:
            head.append("@ENVIRONMENT { @GRAVITY {0, 0, -9.81} }")
        head += flights + points
        block("TIME_FUNCTION", self.functions)
        block("SECTION", sections)
        block("AIRFOIL", airfoils)
        block("NODE", self.nodes)
        block("RIGID_BODY", self.bodies)
        block("JOINT", self.joints)
        block("SPRING", self.springs)
        block("ROTARY_LOAD", self.loads)
        block("PROPELLER", props)
        block("GEAR", gears)
        block("GOVERNOR", govs)
        block("ENGINE", engines)
        block("INITIAL_MOTION", self.motions)
        block("SENSOR", self.sensors)
        return "\n".join(head + body + analysis) + "\n"

    def _subject(self):
        if self.modes:
            return "modes of the mechanical parts over the speed"
        t = "time run: %s" % self.profile
        if self.point_trim and self.s["trim_pitch"]:
            t += "; pitch for a thrust of %g N" % float(self.s["thrust_target"])
        if self.s["trim_fuel"] and self.point_trim:
            t += "; fuel flow for the torque of the propeller"
        return t

    def _shaft(self, q: DriveShaft):
        n, x = self.nm[q.name], q.position
        self.nodes.append("    @NODE_NAME {%s} { @POSITION {%s} }" % (n, ", ".join(_n(a) for a in x)))
        self.bodies.append("    @RIGID_BODY_NAME {%s} { @NODE_NAME {%s} @MASS {%s} @INERTIA {%s, %s, %s} }"
                           % (n, n, _n(q.m), _n(q.Ip), _n(q.It), _n(q.It)))
        w = self.w[q.name]
        if q.support == "elastic":
            t = ["@NODES {GROUND, %s} @FREE_ROTATION {YES}" % n,
                 "@STIFFNESS {%s, %s, %s, 0, %s, %s}" % (_n(q.k_axial), _n(q.k), _n(q.k), _n(q.kt), _n(q.kt))]
            if q.c:
                t.append("@DAMPING {0, %s, %s, 0, 0, 0}" % (_n(q.c), _n(q.c)))
            self.springs += ["    @SPRING_NAME {%s} {" % self._unique("BEARING_" + n), _lines(t), "    }"]
        else:
            t = ["@JOINT_TYPE {REVOLUTE} @NODES {GROUND, %s} @AXIS {1, 0, 0}" % n]
            if q.support == "speed":
                if self.profile == "run-up":
                    rpm = float(self.s["rpm_end"]) * shares(self.d)[q.name]
                    end = self._param("W_END_" + n, "%s * RPM" % _n(_round(rpm)))
                    t.append("@PRESCRIBED_ROTATION {%s * t + (%s - %s) * t ^ 2 / (2 * %s)}" % (
                        w, end, w, _n(self.s["T_sweep"])))
                elif isinstance(q.speed, list) and self.profile != "constant speed" and not self.modes:
                    t.append("@PRESCRIBED_ROTATION {%s}" % self._time(q.speed, "ANGLE_" + n, integral=True))
                else:
                    t.append("@PRESCRIBED_ROTATION {%s * t}" % w)
            self.joints += ["    @JOINT_NAME {%s} {" % self._unique("BEARING_" + n), _lines(t), "    }"]
        if not self.modes and (q.torque is not None or any(q.drag)):
            t = ["@NODES {GROUND, %s} @AXIS {1, 0, 0}" % n]
            if q.torque is not None:
                t.append("@TORQUE {%s}" % self._time(q.torque, "TORQUE_" + n))
            if q.drag[0]:
                t.append("@LINEAR_COEFFICIENT {%s}" % _n(q.drag[0]))
            if q.drag[1]:
                t.append("@QUADRATIC_COEFFICIENT {%s}" % _n(q.drag[1]))
            self.loads += ["    @ROTARY_LOAD_NAME {%s} {" % self._unique("LOAD_" + n), _lines(t), "    }"]
        if self.w0[q.name] != 0.0 or self.modes and w != "0.0":
            objects = [n] + ([] if self.modes else [self.nm[p.name] for p in self.d.propellers if p.hub == q.name])
            self._motion(n, objects, w, x)
        if not self.modes:
            self._add_speed(q.name, n)

    def _motion(self, name, objects, w, x):
        t = ["@OBJECTS {%s} @ANGULAR_VELOCITY {%s, 0, 0}" % (", ".join(objects), w)]
        if x[1] or x[2]:
            t.append("@CENTER {%s}" % ", ".join(_n(a) for a in x))
        self.motions += ["    @INITIAL_MOTION_NAME {%s} {" % self._unique("SPIN_" + name), _lines(t), "    }"]

    def _sensor(self, name, kind, obj, components=""):
        n = self._unique(name)
        self.sensors.append("    @SENSOR_NAME {%s} { @SENSOR_TYPE {%s} @OBJECT_NAME {%s}%s }" % (
            n, kind, obj, " @COMPONENTS {%s}" % components if components else ""))
        return n

    def _channel(self, name, unit, group, columns, make=lambda y: y):
        self.channels.append(Channel(name, unit, group, columns, make))

    def _add_speed(self, label, obj):
        n = self._sensor("SPEED_" + obj, "ANGULAR_VELOCITY", obj, "1")
        self._channel("speed:" + label, "rpm", "speeds", [n + ".w1"], lambda y: y / RPM)

    def _rotor_sensors(self):
        """Speeds of the turning rotors, and the channels of the sensors in the blocks of the rotors."""
        if not self.rotor or self.modes:
            return
        for b, r in self.rotor.ratios.items():
            if r != 0.0:
                self._add_speed(b, self.rotor.nodes[b][0][1])
        for label, n in self.rotor.links:
            self._channel("link:%s:F" % label, "N", "links", [n + "_F.f2", n + "_F.f3"], _hypot)
        for label, n in self.rotor.links:
            if n + "_L" in self.rotor.names:
                self._channel("link:%s:eccentricity" % label, "-", "eccentricity ratios", [n + "_L.eccentricity"])
                self._channel("link:%s:contact" % label, "N", "contact forces", [n + "_L.normal"])
        for label, n in self.rotor.sensors:
            self._channel("sensor:%s:displacement" % label, "um", "sensors", [n + ".u2", n + ".u3"],
                          lambda a, b: 1.0e6 * _hypot(a, b))

    # -------------------------------------------------------------------------------------------- flight and points
    def _flights(self):
        """Blocks of the flight conditions in use; self.flight: the start of the names of their quantities."""
        if self.modes:
            return []
        used = [e.flight for e in self.d.engines] + [p.flight for p in self.d.propellers]
        out = []
        for f in dict.fromkeys(used):
            c = next((q for q in self.d.flights if q.name == f), None) or FlightState("SEA_LEVEL")
            n = self.flight[f] = self._point(self.nm.get(c.name, c.name))
            if c.air:
                q = ("altitude", "temperature_offset", "density", "speed_of_sound", "true_airspeed", "mach_number")
                out += ["@PARAMETERS {"] + ["    @%s_%s {%s}" % (n, a, _n(v)) for a, v in zip(
                    q, (c.altitude, c.dT) + tuple(c.air))] + ["}"]
                continue
            t = ["@ALTITUDE {%s}" % _n(c.altitude)]
            if c.dT:
                t.append("@TEMPERATURE_OFFSET {%s}" % _n(c.dT))
            t.append("@%s {%s}" % (c.speed[0], _n(c.speed[1])))
            out += ["@FLIGHT_POINT_DEFINITION {", "    @FLIGHT_POINT_NAME {%s} { %s }" % (n, " ".join(t)), "}"]
        return out

    def _points(self):
        """Operating points: the propeller at its thrust or pitch, and the engines at the start."""
        out: List[str] = []
        if self.point_trim:
            p = self.d.propellers[0]
            t = ["@PROPELLER_NAME {%s}" % self.nm[p.name], "@SPEED {%s}" % self._absolute(p.hub),
                 "@THRUST {%s}" % _n(self.s["thrust_target"]) if self.trim_pitch is None else
                 "@PITCH {%s}" % self.trim_pitch]
            out += ["@PROPELLER_POINT_DEFINITION {",
                    "    @PROPELLER_POINT_NAME {%s} { %s }" % (self.point_trim, " ".join(t)), "}"]
        for e in self.d.engines:
            if e.name not in self.point_engine:
                continue
            point, trimmed, wf = self.point_engine[e.name]
            f = self.flight[e.flight]
            speeds = []
            k_other = 0
            for k in range(len(e.others) + 1):
                if k == e.power_spool:
                    speeds.append(self._spool_speed(e))
                else:
                    w = e.others[k_other][1]
                    k_other += 1
                    speeds.append("FREE" if w is None else "%s * RPM" % _n(_round(w / RPM)))
            t = ["@ENGINE_FILE {%s}" % _file(e.file), "@SPOOL_SPEEDS {%s}" % ", ".join(speeds),
                 "@ALTITUDES {%s_altitude}" % f, "@MACH_NUMBERS {%s_mach_number}" % f,
                 "@TEMPERATURE_OFFSET {%s_temperature_offset}" % f]
            if trimmed:
                r = self._ratio(e)
                t.append("@LIMIT {TORQUE, %d, %s_torque%s}" % (e.power_spool + 1, self.point_trim,
                                                              " / abs(%s)" % r if r else ""))
            else:
                t.append("@FUEL_FLOWS {%s}" % wf)
            out += ["@ENGINE_POINT_DEFINITION {", "    @ENGINE_POINT_NAME {%s} {" % point, _lines(t), "    }", "}"]
        return out

    def _absolute(self, gear):
        return self._speed(gear) if self._speed0(gear) >= 0.0 else "abs(%s)" % self._speed(gear)

    def _ratio(self, e):
        """Ratio of the spool speed to the speed of the target as a text ('' for the target as the spool)."""
        if e.mode == "node" or e.target is None:
            return ""
        if e.name not in self._ratios:
            self._ratios[e.name] = self._param("RATIO_" + self.nm[e.name], _n(e.ratio), "spool speed over the speed of "
                                               + self.nm.get(e.target, e.target))
        return self._ratios[e.name]

    def _spool_speed(self, e):
        """Speed of the power spool at the start."""
        if e.mode == "internal" and e.speed0 is not None:
            return "%s * RPM" % _n(_round(e.speed0 / RPM))
        if e.target is None:
            raise ValueError("%s: give the speed of the spool at the start" % e.name)
        r = self._ratio(e)
        return "%s * %s" % (r, self._speed(e.target)) if r else self._speed(e.target)

    # -------------------------------------------------------------------------------------------- engine
    def _engine(self, e: DriveEngine):
        nm, f = self.nm, self.flight[e.flight]
        point = self.point_engine.get(e.name, (None,))[0]
        t = ["@ENGINE_FILE {%s}" % _file(e.file)]
        if e.casing:
            t.append("@CASING_NODE {%s}" % self._node(e.casing))
        out = ["    @ENGINE_NAME {%s} {" % nm[e.name], _lines(t)]
        single, k_other = not e.others, 0
        names = []
        for k in range(len(e.others) + 1):
            n = "SPOOL" if single else "N%d" % (k + 1)
            names.append(n)
            q = []
            if k == e.power_spool:
                if e.mode == "node":
                    q = ["@SPOOL_MODE {NODE} @NODE_NAME {%s}" % self._node(e.target)]
                elif e.mode == "geared":
                    q = ["@SPOOL_MODE {GEARED} @NODE_NAME {%s}" % self._node(e.target),
                         "@GEAR_RATIO {%s}" % self._ratio(e), "@INERTIA {%s}" % _n(e.inertia)]
                else:
                    q = ["@SPOOL_MODE {INTERNAL} @INERTIA {%s}" % _n(e.inertia),
                         "@INITIAL_SPEED {%s}" % self._spool_speed(e)]
                    if e.quill and e.target:
                        twist = _n(e.twist) if e.twist is not None else "%s_torque_%d / %s" % (point, k + 1,
                                                                                              _n(e.quill[0]))
                        q += ["@OUTPUT_NODE {%s}" % self._node(e.target), "@GEAR_RATIO {%s}" % self._ratio(e),
                              "@SHAFT_STIFFNESS {%s} @SHAFT_DAMPING {%s}" % (_n(e.quill[0]), _n(e.quill[1])),
                              "@INITIAL_TWIST {%s}" % twist]
            else:
                J, w = e.others[k_other]
                k_other += 1
                q = ["@SPOOL_MODE {INTERNAL} @INERTIA {%s}" % _n(J), "@INITIAL_SPEED {%s}" % (
                    "%s_speed_%d" % (point, k + 1) if w is None else "%s * RPM" % _n(_round(w / RPM)))]
            if k == 0 and e.accessory:
                q.append("@ACCESSORY_TORQUE {%s}" % _n(e.accessory))
            out += ["        @SPOOL_NAME {%s} {" % n, _lines(q, 12), "        }"]
        out += [_lines([self.fuel[e.name], "@ALTITUDE {%s_altitude}" % f, "@MACH_NUMBER {%s_mach_number}" % f,
                        "@TEMPERATURE_OFFSET {%s_temperature_offset}" % f]), "    }"]
        if e.accessory and point:
            self.notes.append("%s: the state at the start is found without the accessory torque" % e.name)
        # dynamometer
        if e.dynamometer:
            if e.target is None or self._speed0(e.target) == 0.0:
                raise ValueError("%s: the dynamometer needs a target that turns at the start" % e.name)
            w, r = self._speed(e.target), self._ratio(e)
            self.loads += ["    @ROTARY_LOAD_NAME {%s} {" % self._unique("DYNAMOMETER_" + nm[e.name]), _lines([
                "@NODES {GROUND, %s} @AXIS {1, 0, 0}" % self._node(e.target),
                "@QUADRATIC_COEFFICIENT {%s%s_torque_%d / (%s * abs(%s))}" % (r + " * " if r else "", point,
                                                                             e.power_spool + 1, w, w)]), "    }"]
        # results
        s1 = self._sensor("ENGINE_" + nm[e.name], "ENGINE", nm[e.name])
        s2 = self._sensor("GAS_PATH_" + nm[e.name], "ENGINE_GAS_PATH", nm[e.name])
        ch, c = "engine:%s:" % e.name, self._channel
        if not single:
            for k, n in enumerate(names):
                c(ch + "N%d" % (k + 1), "rpm", "speeds", ["%s.rpm_%s" % (s1, n)])
                c(ch + "T%d" % (k + 1), "N m", "engine", ["%s.torque_%s" % (s1, n)])
        n, r = names[e.power_spool], e.ratio
        c(ch + "N", "rpm", "speeds", ["%s.rpm_%s" % (s1, n)])
        c(ch + "T", "N m", "engine", ["%s.torque_%s" % (s1, n)])
        if e.mode == "internal" and e.quill and e.target:
            c(ch + "Tc", "N m", "engine", ["%s.coupling_%s" % (s1, n)])
            c(ch + "shaft torque", "N m", "engine", ["%s.coupling_%s" % (s1, n)], lambda y: r * y)
        else:
            c(ch + "shaft torque", "N m", "engine", ["%s.torque_%s" % (s1, n)],
              (lambda y: r * y) if e.mode == "geared" else lambda y: y)
        c(ch + "W", "kg/s", "gas path", [s2 + ".air_flow"])
        c(ch + "Wf", "kg/s", "gas path", [s1 + ".fuel_flow"])
        c(ch + "Fn", "N", "gas path", [s2 + ".net_thrust"])
        if e.burner:
            c(ch + "Tt4", "K", "gas path", ["%s.total_temperature_%s" % (s2, e.burner)])
        c(ch + "status", "-", "gas path", [s1 + ".status"])
        return out

    def _mechanical_parts(self):
        """Parts that take the place of the engines and propellers in the modes: a spool on a quill shaft as a body on
        the axis of its target, with its inertia and stiffness times the square of the speed ratio, and the blades of a
        propeller as a rigid body on the hub."""
        for e in self.d.engines:
            if e.mode != "internal" or not e.quill or not e.target:
                continue
            n = self._unique("SPOOL_" + self.nm[e.name])
            st = self.d.station(e.target)
            x = (st.x, 0.0, 0.0) if st else self.d.shaft(e.target).position
            r2 = e.ratio ** 2
            J = r2 * e.inertia
            self.nodes.append("    @NODE_NAME {%s} { @POSITION {%s} }" % (n, ", ".join(_n(a) for a in x)))
            self.bodies.append("    @RIGID_BODY_NAME {%s} { @NODE_NAME {%s} @MASS {1} @INERTIA {%s, %s, %s} }"
                               % (n, n, _n(J), _n(J), _n(J)))
            self.joints.append("    @JOINT_NAME {%s} { @JOINT_TYPE {REVOLUTE} @NODES {GROUND, %s} @AXIS {1, 0, 0} }"
                               % (self._unique("BEARING_" + n), n))
            self.springs.append("    @SPRING_NAME {%s} { @NODES {%s, %s} @STIFFNESS {0, 0, 0, %s, 0, 0} "
                                "@DAMPING {0, 0, 0, %s, 0, 0} }" % (
                                    self._unique("QUILL_" + self.nm[e.name]), self._node(e.target), n,
                                    _n(r2 * e.quill[0]), _n(r2 * e.quill[1])))
            self._motion(n, [n], self._speed(e.target), x)
            self.notes.append("%s: the power spool on its quill shaft enters the modes with its inertia and stiffness "
                              "referred to the speed of %s" % (e.name, e.target))
        for p in self.d.propellers:
            m, Jp, Jt = p.rigid()
            n = self.nm[p.name]
            self.bodies.append("    @RIGID_BODY_NAME {%s} { @NODE_NAME {%s} @MASS {%s} @INERTIA {%s, %s, %s} }"
                               % (n, self._node(p.hub), _n(m), _n(Jp), _n(Jt), _n(Jt)))
            shaft = self.d.shaft(p.hub)
            self._motion(n, [n], self._speed(p.hub), shaft.position if shaft else (0.0, 0.0, 0.0))
            self.notes.append("%s: the blades enter the modes as a rigid body on the hub" % p.name)
        if self.d.engines or self.d.governors:
            self.notes.append("the torques of the engines, the governors and the loads are not part of the modes")

    # -------------------------------------------------------------------------------------------- gears
    def _gear(self, p: GearPair):
        s, n = p.stiffness, self.nm[p.name]
        t = ["@NODES {%s, %s}" % (self._node(p.gear1), self._node(p.gear2)),
             "@BASE_RADII {%s, %s}" % (_n(p.rb1), _n(p.rb2)), "@NUMBER_OF_TEETH {%d, %d}" % (p.z1, p.z2)]
        if p.internal:
            t.append("@INTERNAL {YES}")
        t.append("@PRESSURE_ANGLE {%s * DEG}" % _n(p.pressure_deg))
        if p.helix_deg:
            t.append("@BASE_HELIX_ANGLE {%s * DEG} @HELIX_HAND {%d}" % (_n(p.helix_deg), p.hand))
        if self.modes:                          # linear model: mean stiffness with the teeth in contact
            t += ["@FLANK {%d}" % p.flank, "@MESH_STIFFNESS {%s}" % _n(mean_stiffness(s))]
            if p.damping:
                t.append("@MESH_DAMPING {%s}" % _n(p.damping))
            if s["type"] != "mean" or s.get("harmonics") or p.error or p.backlash:
                self.notes.append("%s: the modes use the mean mesh stiffness, %.6g N/m, with the teeth in contact"
                                  % (p.name, mean_stiffness(s)))
            return ["    @GEAR_NAME {%s} {" % n, _lines(t), "    }"]
        if not p.backlash:
            t.append("@FLANK {%d}" % p.flank)
        if s["type"] == "mean":
            t.append("@MESH_STIFFNESS {%s}" % _n(s["km"]))
            t += _harmonics("STIFFNESS", s.get("harmonics"))
        elif s["type"] == "contact_ratio":
            t.append("@CONTACT_RATIO {%s, %s, %d}" % (_n(s["eps_a"]), _n(s["kt"]), s["harmonics"]))
        else:
            t.append("@STIFFNESS_TABLE_ANGLES {%s}" % _fill([_n(a) for a in s["theta"]], ", ", 34))
            t.append("@STIFFNESS_TABLE_VALUES {%s}" % _fill([_n(a) for a in s["k"]], ", ", 34))
        if p.phase_deg:
            t.append("@MESH_PHASE {%s * DEG}" % _n(p.phase_deg))
        if p.damping:
            t.append("@MESH_DAMPING {%s}" % _n(p.damping))
        if p.error:
            t.append("@TRANSMISSION_ERROR {%s}" % _n(p.error[0]))
            t += _harmonics("TRANSMISSION_ERROR", p.error[1])
        if p.backlash:
            t.append("@BACKLASH {%s} @BACKLASH_MODEL {%s}" % (_n(p.backlash[0]), p.backlash[1].upper()))
            if p.backlash[1] == "smooth":
                t.append("@SMOOTHING_WIDTH {%s}" % _n(p.backlash[2]))
        q, ch, c = self._sensor("MESH_" + n, "MESH", n), "gear:%s:" % p.name, self._channel
        b = math.cos(p.helix_deg * DEG)
        c(ch + "F", "N", "gears", [q + ".force"])
        c(ch + "contact state", "-", "gears", [q + ".contact"])
        c(ch + "delta_n", "um", "gears", [q + ".delta_n"], lambda y: 1.0e6 * y)
        c(ch + "torque 1", "N m", "gears", [q + ".force"], lambda y, k=p.rb1 * b: k * y)
        c(ch + "torque 2", "N m", "gears", [q + ".force"], lambda y, k=p.rb2 * b: k * y)
        return ["    @GEAR_NAME {%s} {" % n, _lines(t), "    }"]

    # -------------------------------------------------------------------------------------------- governors
    def _governor(self, g: SpeedGovernor):
        n = self.nm[g.name]
        u = " * DEG" if g.output == "pitch" else ""
        off = self.offset.get(g.name) or "%s%s" % (_n(g.offset), u)
        start = off if g.name in self.offset or g.start is None else "%s%s" % (_n(g.start), u)
        t = ["@SPEED_NODE {%s} @AXIS {1, 0, 0}" % self._node(g.gear),
             "@SENSE {%s}" % ("DIRECT" if g.output == "pitch" else "REVERSE"),
             "@PROPORTIONAL_GAIN {%s} @INTEGRAL_GAIN {%s}" % (_n(g.kp), _n(g.ki))]
        if g.kd:
            t.append("@DERIVATIVE_GAIN {%s} @DERIVATIVE_FILTER_TIME {%s}" % (_n(g.kd), _n(g.tau_d)))
        t += ["@ACTUATOR_TIME_CONSTANT {%s}" % _n(g.lag), "@OFFSET {%s}" % off]
        if g.limits:
            lo, hi = ("%s%s" % (_n(a), u) for a in g.limits)
            if g.relative:
                lo, hi = ("%s %s %s%s" % (off, "-" if a < 0 else "+", _n(abs(a)), u) for a in g.limits)
            t.append("@LIMITS {%s, %s} @LIMITS_ON {%s}" % (lo, hi, g.limit_at.upper()))
        if g.rate > 0.0:
            t.append("@RATE_LIMIT {%s%s}" % (_n(g.rate), u))
        if g.anti_windup:
            t.append("@ANTI_WINDUP {YES}")
        if g.ki and start != off:
            t.append("@INITIAL_INTEGRAL {(%s - %s) / %s}" % (start, off, _n(g.ki)))
        t += ["@INITIAL_OUTPUT {%s}" % start, "@REFERENCE_SPEED {%s}" % self.reference[g.name]]
        q, ch, c = self._sensor("GOVERNOR_" + n, "GOVERNOR", n), "governor:%s:" % g.name, self._channel
        k, unit = (1.0 / DEG, "deg") if g.output == "pitch" else (1.0, "kg/s")
        for a, b in (("output", "output"), ("y", "state"), ("command", "command")):
            c(ch + a, unit, "governor", ["%s.%s" % (q, b)], lambda y: k * y)
        c(ch + "error", "rpm", "governor", [q + ".error"], lambda y: y / RPM)
        return ["    @GOVERNOR_NAME {%s} {" % n, _lines(t), "    }"]

    # -------------------------------------------------------------------------------------------- propellers
    def _propellers(self):
        sections: List[str] = []
        airfoils: List[str] = []
        props: List[str] = []
        if self.modes:
            return sections, airfoils, props
        for p in self.d.propellers:
            n, f = self.nm[p.name], self.flight[p.flight]
            names = []
            for k, q in enumerate(p.sections):
                names.append("%s_S%d" % (n, k))
                e = p.stiffness_factor
                t = ["@AXIAL_STIFFNESS {%s}" % _n(e * q["EA"]), "@SHEAR_STIFFNESS {%s, %s}" % ((_n(e * q["GA"]),) * 2),
                     "@TORSIONAL_STIFFNESS {%s}" % _n(e * q["GJ"]),
                     "@BENDING_STIFFNESS {%s, %s}" % (_n(e * q["EI2"]), _n(e * q["EI3"])),
                     "@MASS_PER_LENGTH {%s}" % _n(q["m"]),
                     "@MASS_MOMENTS_OF_INERTIA {%s, %s}" % (_n(q["i22"]), _n(q["i33"]))]
                if p.damping:
                    t.append("@STRUCTURAL_DAMPING {%s}" % _n(p.damping))
                sections += ["    @SECTION_NAME {%s} {" % names[-1], _lines(t), "    }"]
            tables = sorted(p.tables)
            airfoils += ["    @AIRFOIL_NAME {%s_AIRFOIL} {" % n,
                         "        @FILES {%s}" % _fill([_file(a[1]) for a in tables], ", ", 16),
                         "        @THICKNESS_RATIOS {%s}" % ", ".join(_n(a[0]) for a in tables), "    }"]
            t = ["@HUB_NODE {%s} @AXIS {1, 0, 0}" % self._node(p.hub)]
            if self._speed0(p.hub) < 0.0:
                t.append("@ROTATION {LEFT}")
            t += ["@NUMBER_OF_BLADES {%d}" % p.blades, "@RADIUS {%s}" % _n(p.radius), "@ROOT_RADIUS {%s}" % _n(p.root),
                  "@ELEMENTS_PER_BLADE {%d}" % p.elements, "@STATIONS_PER_ELEMENT {%d}" % p.stations]
            if p.bands > 0:
                t.append("@THICKNESS_BANDS {%d}" % p.bands)
            t.append("@AIRFOIL_NAME {%s_AIRFOIL}" % n)
            t += {"bem": ["@INFLOW {ANNULUS}",
                          "@TIP_LOSS {%s}" % _yes(p.tip_loss), "@ROOT_LOSS {%s}" % _yes(p.root_loss),
                          "@SWIRL {%s}" % _yes(p.swirl)],
                  "uniform": ["@INFLOW {UNIFORM}"], "dynamic inflow": ["@INFLOW {PETERS_HE} @NUMBER_OF_MODES {1}"],
                  "free wake": self._wake_lines(p), "no": ["@INFLOW {NONE}"]}[p.inflow]
            t += ["@AIR_DENSITY {%s_density}" % f, "@SPEED_OF_SOUND {%s_speed_of_sound}" % f,
                  "@AIR_VELOCITY {-%s_true_airspeed, 0, 0}" % f]
            t += self._pitch_lines(p)
            props += ["    @PROPELLER_NAME {%s} {" % n, _lines(t),
                      "        @SECTIONS {%s}" % _fill(["%s, %s" % (_n(q["s"]), a) for q, a in zip(p.sections, names)],
                                                      ", ", 19)]
            for kw, c, u in (("CHORD", 1, ""), ("TWIST", 2, " * DEG"), ("THICKNESS_RATIO", 3, "")):
                rows = ["%s, %s%s" % (_n(r[0]), _n(r[c]), u) for r in p.rows]
                props.append("        @%s {%s}" % (kw, _fill(rows, ", ",
                                                            11 + len(kw))))
            props.append("    }")
            q, ch, c = self._sensor("ROTOR_" + n, "ROTOR", n, "1, 2, 3, 4"), "propeller:%s:" % p.name, self._channel
            for a, b, unit in (("thrust", "thrust", "N"), ("torque", "torque", "N m"), ("power", "power", "W"),
                               ("inflow", "inflow", "m/s")):
                c(ch + a, unit, "propeller", ["%s.%s" % (q, b)])
        return sections, airfoils, props

    def _wake_lines(self, p):
        w, speed = p.wake, p.wake.speed
        if p.inflow != "free wake":
            return []
        if not speed and self.profile == "run-up":                 # the speed of the propeller at the end
            end = float(self.s["rpm_end"]) * RPM
            given = {n: end * f for n, f in shares(self.d).items()}
            if self.rotor:
                given.update(("@" + b, end * r) for b, r in self.rotor.ratios.items())
            speed = abs(gear_speeds(self.d, given).get(self._part(p.hub), 0.0))
        if not speed and not self._speed0(p.hub):
            raise ValueError("%s: the propeller is at rest at the start; give the speed for the time between two "
                             "layers of its wake (property WakeReferenceRpm)" % p.name)
        t = ["@INFLOW {FREE_WAKE} @WAKE_GEOMETRY {%s}" % w.geometry.upper(),
             "@WAKE_REVOLUTIONS {%s} @WAKE_STEPS_PER_REVOLUTION {%d}" % (_n(w.revolutions), w.steps),
             "@SHED_VORTICITY {%s}" % _yes(w.shed)]
        for key, v in (("CORE_RADIUS", w.core), ("CORE_GROWTH", w.growth), ("WAKE_REFERENCE_SPEED", speed)):
            if v:
                t.append("@%s {%s}" % (key, _n(v)))
        return t

    def _pitch_lines(self, p):
        start, after = self.pitch[p.name]
        if after == "feathered":
            return ["@PITCH_SCHEDULE {%s + (%s * DEG - %s) * ramp(t, T_EVENT, %s)}" % (
                start, _n(self.s["feather_deg"]), start, _n(self.s["feather_time"]))]
        trimmed = self.point_trim and start == self.point_trim + "_pitch"
        if after == "held" or not p.governor and (p.pitch is None or trimmed):
            return ["@PITCH {%s}" % start]
        if p.governor:
            return ["@PITCH {%s} @PITCH_GOVERNOR {%s}" % (start, self.nm[p.governor])]
        return ["@PITCH_SCHEDULE {%s}" % self._time(p.pitch, "PITCH_" + self.nm[p.name])]

    # -------------------------------------------------------------------------------------------- analysis
    def _analysis(self):
        s = self.s
        if self.modes:
            t = ["@ANALYSIS_TYPE {MODES} @STEADY_SPIN {YES}",
                 "@FREQUENCY_RANGE {2 * PI * %s, 2 * PI * %s}" % (_n(s["fmin_hz"]), _n(s["fmax_hz"]))]
            speeds = ["%s * RPM" % _n(r) for r in s["speeds"]]
            return ["@ANALYSIS_DEFINITION {", "    @ANALYSIS_NAME {MODES} {", _lines(t), "    }", "}",
                    "@PARAMETER_STUDY {", "    @PARAMETER {%s}" % self.study,
                    "    @VALUES {%s}" % _fill(speeds, ", ", 13), "}"]
        self.duration = float(s["T_sweep"] if self.profile == "run-up" else s["t_final"])
        step, self.dt = _n(s["dt"]), float(s["dt"])
        if s["step_mode"] == "deg per step":
            w, w0 = self._step_speed()
            step, self.dt = "%s * DEG / %s" % (_n(s["deg_per_step"]), w), float(s["deg_per_step"]) * DEG / w0
        self.steps = max(1, int(round(self.duration / self.dt)))
        self.every = int(s["output_every"]) or max(1, int(math.ceil(self.steps / float(s["max_output_steps"]))))
        t = ["@ANALYSIS_TYPE {TIME} @TIME_STEP {%s}" % step, "@FINAL_TIME {%s}" % _n(self.duration),
             "@SPECTRAL_RADIUS {0.6} @RELATIVE_TOLERANCE {1e-8}", "@JACOBIAN_UPDATE {AS_NEEDED}",
             "@MAXIMUM_ITERATIONS {%d}" % int(s["max_iterations"]), "@OUTPUT_EVERY {%d}" % self.every]
        out = ["@ANALYSIS_DEFINITION {"]
        if self._from_rest():                       # the deflections under the weight, then the speeds of the parts
            free = self.rotor and not self.rotor.driven or any(q.support != "speed" for q in self.d.shafts)
            out.append("    @ANALYSIS_NAME {REST} { @ANALYSIS_TYPE {STATIC}%s }" %
                       (" @HOLD_ROTATIONS {YES}" if free else ""))
            t.insert(1, "@INITIAL_MOTIONS {YES}")
        out += ["    @ANALYSIS_NAME {RUN} {", _lines(t)]
        if self.profile == "run-up" and self.rotor and self.rotor.driven:
            curves = re.findall(r"^!     (@(?:ANGLE|RECORD|ECCENTRICITY|CONTACT|SHAFT_ANGLE) .*)$",
                                self.rotor.text, re.M)
            if curves:
                out += ["        @SPEED_CURVES {"] + ["            " + c for c in curves]
                out += ["            @SPEED_BIN {%s * RPM} @CURVE_METHOD {%s}" % (
                    _n(s["bin_rpm"]), s["curve_method"].upper()), "        }"]
        return out + ["    }", "}"]

    def _from_rest(self):
        """True if a time run starts from the static equilibrium under gravity. The blades of a propeller have none
        without their rotation, and a shaft at rest on free bearings has no axis of rotation to hold."""
        if not self.s["gravity"]:
            return False
        rest = [q.name for q in self.d.shafts if q.support != "speed" and not self.w0.get(q.name)]
        if self.d.propellers or rest:
            why = "the blades of %s bend under their rotation" % self.d.propellers[0].name if self.d.propellers else \
                  "%s does not turn at the start" % rest[0]
            self.notes.append("the run starts from the undeformed state, not from the static equilibrium under "
                              "gravity: " + why)
            return False
        self.static = True
        return True

    def _step_speed(self):
        """Speed of the reference shaft for the time step: that of its governor, else at the start or at the end of a
        run-up; as a text and a number."""
        if self.profile == "run-up":
            w1 = float(self.s["rpm_end"]) * RPM
            return "(%s * RPM)" % _n(_round(w1 / RPM)), w1
        if self.ref and self._speed0(self.ref) != 0.0:
            return self._absolute(self.ref), abs(self._speed0(self.ref))
        if self.rotor and self.rotor.speed0:
            return "OMEGA", self.rotor.speed0
        if self.d.reference and self.d.reference[1]:
            w = abs(self.d.reference[1])
            return "(%s * RPM)" % _n(_round(w / RPM)), w
        raise ValueError("a time step in degrees needs a shaft that turns at the start: give the time step in seconds")


def mean_stiffness(s):
    """Mean of the mesh stiffness of a gear pair over the mesh angle [N/m]."""
    if s["type"] == "mean":
        return s["km"]
    if s["type"] == "contact_ratio":
        return s["eps_a"] * s["kt"]
    a, k = list(s["theta"]) + [s["theta"][0] + 2.0 * math.pi], list(s["k"]) + [s["k"][0]]
    return sum(0.5 * (k[i] + k[i + 1]) * (a[i + 1] - a[i]) for i in range(len(a) - 1)) / (2.0 * math.pi)


def _harmonics(kind, rows):
    if not rows:
        return []
    return ["@%s_COSINE_COEFFICIENTS {%s}" % (kind, ", ".join(_n(a) for a, b in rows)),
            "@%s_SINE_COEFFICIENTS {%s}" % (kind, ", ".join(_n(b) for a, b in rows))]


def _yes(v):
    return "YES" if v else "NO"


def _hypot(a, b):
    return (a * a + b * b) ** 0.5


def _round(rpm):
    """A speed in rpm without the roundoff of its conversion, so that 1591 rpm is written as 1591.0."""
    q = float("%.12g" % rpm)
    return q if abs(q - rpm) <= 1.0e-12 * abs(rpm) else rpm
