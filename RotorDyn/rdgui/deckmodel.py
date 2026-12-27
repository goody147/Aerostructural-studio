# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""Lateral model of a rotor as data, and its input deck for the program rotordyn (no FreeCAD, no Qt).

    m = Model("rig", rpm_max=12000.0)
    m.materials["steel"] = Material("steel", 2.06e11, 0.3, 7850.0)
    m.shafts.append(Shaft("ROT", outline, "steel", speed_ratio=1.0, h=0.01))
    m.links.append(Link("BRG1", Ref("ROT", 0.05), None, k=2.0e7, c=500.0))
    m.unbalances.append(Unbalance("U1", Ref("ROT", 0.2), 1.0e-5))
    text = m.deck([campbell(m, "WHIRL", range(0, 12001, 500), orders=[1.0])])

A shaft is given by its profile (``outline.Outline``, or the sections of a solid) and the program divides it into
segments and disks. ``solver.complete`` runs the program once for the tables of the model (analysis MODEL_DATA) and
adds the segments, the nodes, the masses and the disks found in the profile to the shafts and to ``Model.disks``.

Units: SI; speeds in rpm, frequencies in Hz and angles in degrees in this module and in rad/s and rad in the deck,
where they are written as expressions (``6000.0 * RPM``). Numbers are written with ``repr``, so that the program
reads the same floating-point values. The order of the unknowns of a point is [v, w, dv/dx, dw/dx].

Names of the deck consist of letters, digits, ``_``, ``-`` and ``.``. The label of an object can hold any text: other
characters become ``_``, a number is added where two names would be equal, and the results are given with the labels.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Union

from .outline import Outline, loop_items

Number = Union[int, float]
_OTHER = re.compile(r"[^A-Za-z0-9_.\-]")

SFD_DEFAULTS = dict(eps_cap=0.98, eps_width=0.005, k_contact=1.0e8, c_contact=25.0, w_pen=1.0e-8, w_force=0.01,
                    v_reg=0.0, offset=(0.0, 0.0))
CONTACT_DEFAULTS = dict(k_contact=1.0e8, c_contact=0.0, w_pen=1.0e-8, w_force=0.01, friction=0.0, r_surface=0.0,
                        spin_ratio=1.0, v_friction=1.0e-3, offset=(0.0, 0.0))


# ================================================================================================ coefficients
def as_mat2(v):
    """2 x 2 nested list of a coefficient given as a number (isotropic), a pair (y, z) or a matrix."""
    if v is None:
        return [[0.0, 0.0], [0.0, 0.0]]
    if isinstance(v, (int, float)):
        return [[float(v), 0.0], [0.0, float(v)]]
    v = list(v)
    if len(v) == 2 and all(isinstance(a, (int, float)) for a in v):
        return [[float(v[0]), 0.0], [0.0, float(v[1])]]
    if len(v) == 2 and all(len(a) == 2 for a in v):
        return [[float(a) for a in r] for r in v]
    raise ValueError("a coefficient is a number, a pair or a 2 x 2 matrix, not %r" % (v,))


def interpolate(x, xs, ys):
    """Linear interpolation, constant outside the table."""
    if x <= xs[0]:
        return float(ys[0])
    for i in range(len(xs) - 1):
        if x <= xs[i + 1]:
            return float(ys[i] + (x - xs[i]) / (xs[i + 1] - xs[i]) * (ys[i + 1] - ys[i]))
    return float(ys[-1])


# ================================================================================================ model
@dataclass
class Material:
    name: str
    E: float
    nu: float
    rho: float


@dataclass
class Ref:
    """A point of the model: a station x [m] of a shaft, or a point body (x = None)."""
    body: str
    x: Optional[float] = None


@dataclass
class SectionSpan:
    """Length of a solid between two breakpoints with the sections of cuts normal to the axis."""
    x0: float
    x1: float
    stations: List[float]
    A: List[float]
    I: List[float]
    r_out: List[float]
    r_in: List[float]
    rounded: bool = False


@dataclass
class Segment:
    """Segment of constant section as the program made it from the profile."""
    x0: float
    x1: float
    material: str
    A: float
    I: float
    Ip: float
    A_k: float
    I_k: float
    kappa: float
    m: float
    r_out: float
    r_in: float


@dataclass
class Shaft:
    """Rotor shaft or casing. ``profile``: an Outline or a list of SectionSpan."""
    name: str
    profile: object
    material: str
    speed_ratio: float = 0.0
    h: float = 0.02
    role: str = "rotor"                     # 'rotor' or 'casing'
    kappa: Optional[float] = None           # shear coefficient; None: Cowper's value of each section
    taper: Optional[float] = None           # largest length of a segment where the section varies (None: h)
    angle_deg: float = 30.0                 # angle at which the load spreads into a thicker length; 90: full section
    mesh: float = 0.0                       # > 0: bending stiffness from a mesh of the solid with this element size
    zones: list = field(default_factory=list)      # (x0, x1, material name); the first zone that holds x counts
    disks: object = None                    # None, 'auto' or [(x0, x1, core radius, name or None)]
    detection: tuple = (1.5, 0.5)           # 'auto': radius ratio and length ratio
    disk_names: List[str] = field(default_factory=list)
    disk_prefix: str = "D"
    stations: List[float] = field(default_factory=list)      # nodes in addition to those the program needs
    # from the program (solver.complete)
    segments: List[Segment] = field(default_factory=list)
    nodes: List[float] = field(default_factory=list)
    mass_segments: float = 0.0
    mass_disks: float = 0.0

    @property
    def x0(self):
        return self.nodes[0]

    @property
    def x1(self):
        return self.nodes[-1]


@dataclass
class PointBody:
    """Rigid body with a node of its own, for example a bearing hub."""
    name: str
    m: float
    It: float = 0.0
    Ip: float = 0.0
    x: float = 0.0
    speed_ratio: float = 0.0
    role: str = "hub"


@dataclass
class Disk:
    """Rigid mass on a station of a shaft. A disk that the program found in a profile has its ends, its core radius
    and its largest radius and is not written to the deck."""
    name: str
    at: Ref
    m: float
    It: float = 0.0
    Ip: float = 0.0
    found: bool = False
    x0: float = 0.0
    x1: float = 0.0
    r_core: float = 0.0
    r_peak: float = 0.0


@dataclass
class Link:
    """Spring and damper between two points, or between a point and the ground (b = None).

    k, c, kt, ct   lateral and tilt coefficients: a number, a pair (y, z) or a 2 x 2 matrix
    k4, c4         full 4 x 4 matrices in place of k and kt, or of c and ct
    offset         distance from the points to the plane in which the link acts
    table          {'rpm': [...], 'kyy': [...], ...}: lateral coefficients against the reference speed
    nonlinear      law of the nonlinear run-up: {'type': 'sfd' | 'contact', parameters, 'linear_part': 'full' |
                   'none' | {k, c, kt, ct, k4, c4}}
    kind           'bearing', 'frame', 'mount' or 'link': the group of its results"""
    name: str
    a: Ref
    b: Optional[Ref] = None
    kind: str = "link"
    k: object = 0.0
    c: object = 0.0
    kt: object = 0.0
    ct: object = 0.0
    k4: Optional[list] = None
    c4: Optional[list] = None
    offset: float = 0.0
    table: Optional[dict] = None
    nonlinear: Optional[dict] = None

    @property
    def tilt(self):
        """True if the link has a tilt stiffness."""
        K = self.k4 if self.k4 is not None else None
        if K is not None:
            return any(K[i][j] != 0.0 for i in range(4) for j in range(4) if i > 1 or j > 1)
        return any(a != 0.0 for r in as_mat2(self.kt) for a in r)


@dataclass
class Unbalance:
    name: str
    at: Ref
    U: float                                # kg m
    phase_deg: float = 0.0


@dataclass
class Sensor:
    name: str
    at: Ref
    quantity: str = "disp"                  # 'disp', 'vel' or 'acc'


@dataclass
class Model:
    name: str = "model"
    rpm_max: float = 10000.0
    notes: str = ""
    materials: Dict[str, Material] = field(default_factory=dict)
    shafts: List[Shaft] = field(default_factory=list)
    points: List[PointBody] = field(default_factory=list)
    disks: List[Disk] = field(default_factory=list)
    links: List[Link] = field(default_factory=list)
    unbalances: List[Unbalance] = field(default_factory=list)
    sensors: List[Sensor] = field(default_factory=list)

    def body(self, name):
        for b in self.shafts + self.points:
            if b.name == name:
                return b
        raise KeyError("no body %r" % name)

    def shaft(self, name):
        return next((s for s in self.shafts if s.name == name), None)

    def link(self, name):
        for l in self.links:
            if l.name == name:
                return l
        raise KeyError("no link %r" % name)

    @property
    def unknowns(self):
        return 4 * (sum(len(s.nodes) for s in self.shafts) + len(self.points))

    # ------------------------------------------------------------------ names
    def names(self) -> Dict[str, str]:
        """Deck name of every label of the model."""
        labels = [o.name for o in self.shafts + self.points + self.disks + self.links + self.unbalances + self.sensors]
        labels += [n for s in self.shafts for n in s.disk_names if n]
        labels += [d[3] for s in self.shafts if isinstance(s.disks, list) for d in s.disks if d[3]]
        return _deck_names(labels)

    # ------------------------------------------------------------------ deck
    def deck(self, analyses: Sequence["Analysis"] = (), sensors: Sequence[Sensor] = (),
             stations: Optional[Dict[str, Sequence[float]]] = None, blocks: Sequence[str] = ()) -> str:
        """Text of the input deck. sensors, stations: sensors and nodes for this deck only. blocks: lines of further
        blocks, for example of a thermal model, written before the analyses."""
        nm = self.names()
        for i, s in enumerate(sensors):
            if s.name in nm:
                raise ValueError("the name %r is used twice" % s.name)
        nm.update(_deck_names([s.name for s in sensors], set(nm.values())))
        mats = _deck_names(list(self.materials))
        out = ["! lateral model %s" % _ascii(self.name), ""]
        out.append("@MATERIAL_DEFINITION {")
        for m in self.materials.values():
            out.append("    @MATERIAL_NAME {%s} { @YOUNG_MODULUS {%s} @POISSON_RATIO {%s} @DENSITY {%s} }"
                       % (mats[m.name], _n(m.E), _n(m.nu), _n(m.rho)))
        out.append("}")
        out.append("@PROFILE_DEFINITION {")
        for s in self.shafts:
            out += ["    @PROFILE_NAME {%s} {" % nm[s.name]] + _profile_lines(s.profile, 8) + ["    }"]
        out.append("}")
        out.append("@SHAFT_DEFINITION {")
        for s in self.shafts:
            out += self._shaft_lines(s, nm, mats, list((stations or {}).get(s.name, ())))
        out.append("}")

        def block(title, item, rows):
            if rows:
                out.append("@%s {" % title)
                for name, items in rows:
                    head = "    @%s {%s} { " % (item, name)
                    out.append(head + _fill(items, " ", 8, 116 - (len(head) - 8)) + " }")
                out.append("}")
        block("POINT_BODY_DEFINITION", "POINT_BODY_NAME", [
            (nm[p.name], ["@MASS {%s}" % _n(p.m), "@TRANSVERSE_INERTIA {%s}" % _n(p.It),
                          "@POLAR_INERTIA {%s}" % _n(p.Ip), "@SPEED_RATIO {%s}" % _n(p.speed_ratio),
                          "@X {%s}" % _n(p.x), "@ROLE {%s}" % _name(p.role)])
            for p in self.points])
        block("DISK_DEFINITION", "DISK_NAME", [
            (nm[d.name], ["@LOCATION {%s}" % self.point(d.at, nm), "@MASS {%s}" % _n(d.m),
                          "@TRANSVERSE_INERTIA {%s}" % _n(d.It), "@POLAR_INERTIA {%s}" % _n(d.Ip)])
            for d in self.disks if not d.found])
        if self.links:
            out.append("@LINK_DEFINITION {")
            for l in self.links:
                out += self._link_lines(l, nm)
            out.append("}")
        block("UNBALANCE_DEFINITION", "UNBALANCE_NAME", [
            (nm[u.name], ["@LOCATION {%s}" % self.point(u.at, nm), "@UNBALANCE {%s}" % _n(u.U),
                          "@PHASE {%s * DEG}" % _n(u.phase_deg)]) for u in self.unbalances])
        kinds = dict(disp="DISPLACEMENT", vel="VELOCITY", acc="ACCELERATION")
        block("SENSOR_DEFINITION", "SENSOR_NAME", [
            (nm[s.name], ["@SENSOR_TYPE {%s}" % kinds[s.quantity], "@LOCATION {%s}" % self.point(s.at, nm)])
            for s in list(self.sensors) + list(sensors)])
        out += blocks
        if analyses:
            out.append("@ANALYSIS_DEFINITION {")
            for a in analyses:
                out.append("    @ANALYSIS_NAME {%s} {" % a.name)
                out += ["        " + line.replace("\n", "\n        ") for line in a.lines]
                out.append("    }")
            out.append("}")
        return "\n".join(out) + "\n"

    def point(self, r: Optional[Ref], nm=None) -> str:
        """A point of the model in the deck."""
        if r is None:
            return "GROUND"
        nm = nm or self.names()
        if r.body not in nm:
            raise ValueError("the model has no body %r" % r.body)
        return nm[r.body] if r.x is None else "%s, %s" % (nm[r.body], _n(r.x))

    def _shaft_lines(self, s, nm, mats, stations):
        t = ["@SPEED_RATIO {%s}" % _n(s.speed_ratio), "@ELEMENT_LENGTH {%s}" % _n(s.h), "@ROLE {%s}" % _name(s.role),
             "@PROFILE {%s}" % nm[s.name], "@MATERIAL_NAME {%s}" % mats[s.material],
             "@SHEAR_COEFFICIENT {%s}" % ("COWPER" if s.kappa is None else _n(s.kappa))]
        if s.taper:
            t.append("@TAPER_LENGTH {%s}" % _n(s.taper))
        t.append("@STIFFNESS_MESH {%s}" % _n(s.mesh) if s.mesh > 0 else "@STIFFNESS_ANGLE {%s * DEG}" % _n(s.angle_deg))
        # of overlapping spans the last one counts in the deck, and the first zone counts in the model
        t += ["@MATERIAL_SPAN {%s, %s, %s}" % (_n(z[0]), _n(z[1]), mats[z[2]]) for z in reversed(s.zones)]
        if s.disks == "auto":
            t.append("@DISK_DETECTION {%s, %s}" % (_n(s.detection[0]), _n(s.detection[1])))
            t.append("@DISK_PREFIX {%s}" % _name(s.disk_prefix))
            names = list(s.disk_names)
            while names and not names[-1]:
                names.pop()
            if names:
                t.append("@DISK_NAMES {%s}" % ", ".join(nm[n] if n else "%s%d" % (_name(s.disk_prefix), k + 1)
                                                       for k, n in enumerate(names)))
        elif s.disks:
            t += ["@DISK_SPAN {%s, %s, %s%s}" % (_n(x0), _n(x1), _n(r), ", " + nm[n] if n else "")
                  for x0, x1, r, n in s.disks]
            t.append("@DISK_PREFIX {%s}" % _name(s.disk_prefix))
        out = ["    @SHAFT_NAME {%s} {" % nm[s.name], "        " + _fill(t, " ", 8)]
        xs = sorted(set(list(s.stations) + stations))
        if xs:
            out.append("        @STATIONS {%s}" % _fill([_n(x) for x in xs], ", ", 19))
        return out + ["    }"]

    def _link_lines(self, l, nm):
        out = ["    @LINK_NAME {%s} {" % nm[l.name],
               "        @POINT_A {%s} @POINT_B {%s}" % (self.point(l.a, nm), self.point(l.b, nm))]
        out += ["        " + s for s in _coefficients(l.k, l.c, l.kt, l.ct, l.k4, l.c4, 8)]
        if l.offset:
            out.append("        @OFFSET {%s}" % _n(l.offset))
        if l.table:
            out.append("        @SPEED_TABLE {")
            out.append("            @SPEED {%s}" % _fill([_rpm(r) for r in l.table["rpm"]], ", ", 20))
            for key in ("kyy", "kyz", "kzy", "kzz", "cyy", "cyz", "czy", "czz"):
                if key in l.table:
                    out.append("            @%s {%s}" % (key.upper(), _fill([_n(a) for a in l.table[key]], ", ", 18)))
            out.append("        }")
        if l.nonlinear and l.nonlinear.get("type", "off") != "off":
            out.append("        " + "\n".join(_law(l.nonlinear, 8)))
        return out + ["    }"]


# ================================================================================================ text of the deck
def _n(v) -> str:
    return repr(float(v))


def _rpm(v) -> str:
    return "%s * RPM" % _n(v)


def _ascii(s) -> str:
    return str(s).encode("ascii", "replace").decode().replace("\n", " ").replace("\r", " ")


def _name(s) -> str:
    out = _OTHER.sub("_", str(s))
    if not out:
        raise ValueError("an object has an empty name")
    return out + "_" if out.upper() == "GROUND" else out


def _deck_names(labels, used=()) -> Dict[str, str]:
    out: Dict[str, str] = {}
    used = set(used)
    for s in labels:
        if s in out:
            continue
        base = n = _name(s)
        k = 1
        while n in used:
            k += 1
            n = "%s_%d" % (base, k)
        used.add(n)
        out[s] = n
    return out


def _fill(items: Sequence[str], sep: str, indent: int, width: int = 118) -> str:
    """Items joined by sep and wrapped to the width; the text starts at the column indent."""
    lines, cur = [], ""
    for it in items:
        if cur and indent + len(cur) + len(sep) + len(it) > width:
            lines.append(cur + sep.rstrip())
            cur = it
        else:
            cur = cur + sep + it if cur else it
    return ("\n" + " " * indent).join(lines + [cur])


def _profile_lines(p, indent):
    pad = " " * indent
    if isinstance(p, Outline):
        return [pad + "@%s {%s}" % (kw, _fill(loop_items(lp), ", ", indent + len(kw) + 3)) for kw, lp in
                [("OUTLINE" if k == 0 else "CAVITY", lp) for k, lp in enumerate(p.loops)]]
    out = []
    for s in p:
        t = ["@X {%s, %s}" % (_n(s.x0), _n(s.x1))]
        if s.rounded:
            t.append("@ROUNDED {YES}")
        for kw, v in (("STATIONS", s.stations), ("AREA", s.A), ("INERTIA", s.I), ("OUTER_RADIUS", s.r_out),
                      ("INNER_RADIUS", s.r_in)):
            t.append("@%s {%s}" % (kw, _fill([_n(a) for a in v], ", ", indent + 6 + len(kw))))
        out += [pad + "@SECTION_SPAN {", pad + "    " + ("\n" + pad + "    ").join([" ".join(t[:-5])] + t[-5:]),
                pad + "}"]
    return out


def _mat2(v) -> Optional[str]:
    m = as_mat2(v)
    if not any(a != 0.0 for r in m for a in r):
        return None
    if isinstance(v, (int, float)):
        return _n(v)
    if m[0][1] == 0.0 and m[1][0] == 0.0:
        return "%s, %s" % (_n(m[0][0]), _n(m[1][1]))
    return ", ".join(_n(a) for r in m for a in r)


def _coefficients(k, c, kt, ct, k4, c4, indent) -> List[str]:
    out: List[str] = []
    for full, lat, tilt, kw in ((k4, k, kt, "STIFFNESS"), (c4, c, ct, "DAMPING")):
        if full is not None:
            if any(a != 0.0 for r in full for a in r):
                rows = [", ".join(_n(a) for a in r) for r in full]
                out.append("@%s_MATRIX {%s}" % (kw, (",\n" + " " * (indent + 10 + len(kw))).join(rows)))
            continue
        if _mat2(lat) is not None:
            out.append("@%s {%s}" % (kw, _mat2(lat)))
        if _mat2(tilt) is not None:
            out.append("@TILT_%s {%s}" % (kw, _mat2(tilt)))
    return out


def _law(law: dict, indent: int) -> List[str]:
    t = law.get("type", "off")
    pad = " " * (indent + 4)
    out = ["@NONLINEAR_LAW {"]
    d = dict(SFD_DEFAULTS if t == "sfd" else CONTACT_DEFAULTS)
    d.update(law)

    def row(*items):
        out.append(pad + _fill(items, " ", indent + 4))
    contact = ["@CONTACT_STIFFNESS {%s}" % _n(d["k_contact"]), "@CONTACT_DAMPING {%s}" % _n(d["c_contact"]),
               "@PENETRATION_SMOOTHING {%s}" % _n(d["w_pen"]), "@FORCE_SMOOTHING {%s}" % _n(d["w_force"])]
    center = "@CENTER {%s, %s}" % (_n(d["offset"][0]), _n(d["offset"][1]))
    if t == "sfd":
        row("@LAW_TYPE {SQUEEZE_FILM}", "@CLEARANCE {%s}" % _n(d["c"]), "@RADIUS {%s}" % _n(d["R"]),
            "@LENGTH {%s}" % _n(d["L"]), "@VISCOSITY {%s}" % _n(d["mu"]))
        row(center, "@ECCENTRICITY_LIMIT {%s}" % _n(d["eps_cap"]), "@LIMIT_WIDTH {%s}" % _n(d["eps_width"]),
            "@VELOCITY_SMOOTHING {%s}" % _n(d["v_reg"]))
        row(*contact)
    elif t == "contact":
        row("@LAW_TYPE {CONTACT}", "@CLEARANCE {%s}" % _n(d["c"]), center)
        row(*contact)
        row("@FRICTION {%s}" % _n(d["friction"]), "@SURFACE_RADIUS {%s}" % _n(d["r_surface"]),
            "@SURFACE_SPEED_RATIO {%s}" % _n(d["spin_ratio"]), "@FRICTION_VELOCITY {%s}" % _n(d["v_friction"]))
        if not d["c"] > 0:
            row("@LENGTH_SCALE {%s}" % _n(law.get("length", 1e-4)))
    else:
        raise ValueError("unknown nonlinear law %r" % (t,))
    lp = law.get("linear_part", "full")
    if isinstance(lp, dict):
        lines = _coefficients(lp.get("k", 0.0), lp.get("c", 0.0), lp.get("kt", 0.0), lp.get("ct", 0.0), lp.get("k4"),
                              lp.get("c4"), indent + 18)
        out.append(pad + ("@LINEAR_PART { %s }" % " ".join(lines) if lines else "@LINEAR_PART {NONE}"))
    else:
        out.append(pad + "@LINEAR_PART {%s}" % lp.upper())
    return out + [" " * indent + "}"]


# ================================================================================================ analyses
@dataclass
class Analysis:
    name: str
    lines: List[str]


COMPONENTS = dict(y="Y", z="Z", fwd="FORWARD", bwd="BACKWARD", major="MAJOR", minor="MINOR")
DIRECTIONS = dict(y="Y", z="Z", fwd="FORWARD", bwd="BACKWARD", my="SLOPE_Y", mz="SLOPE_Z")


def speed_list(rpms) -> str:
    """Speeds of an analysis; an equally spaced list is written as a range."""
    r = [float(x) for x in rpms]
    if len(r) >= 3:
        step = (r[-1] - r[0]) / (len(r) - 1)
        if step > 0.0 and all(abs(x - (r[0] + k * step)) <= 1e-9 * abs(r[-1]) for k, x in enumerate(r)):
            return "@SPEED_RANGE {%s, %s, %d}" % (_rpm(r[0]), _rpm(r[-1]), len(r))
    return "@SPEEDS {%s}" % _fill([_rpm(x) for x in r], ", ", 9, 110)


def outputs_line(model, outputs, extra=()) -> List[str]:
    """Line @OUTPUTS of outputs 'F:<link>', 'M:<link>', 'D:<disk>', 'S:<sensor>', ... given with the labels."""
    if outputs is None:
        return []
    nm = model.names()
    nm.update(_deck_names([s.name for s in extra], set(nm.values())))
    return ["@OUTPUTS {%s}" % _fill([o[:2] + nm[o[2:]] for o in outputs], ", ", 10, 110)]


def model_data(name: str, rpm: float = 0.0) -> Analysis:
    return Analysis(name, ["@ANALYSIS_TYPE {MODEL_DATA} @SPEED {%s}" % _rpm(rpm)])


def campbell(model, name, rpms, nmodes=24, fmax_hz=None, shares=False, orders=(), refine=True,
             min_fwd=0.5) -> Analysis:
    t = ["@ANALYSIS_TYPE {CAMPBELL}", speed_list(rpms), "@NUMBER_OF_MODES {%d}" % nmodes]
    if fmax_hz is not None:
        t.append("@MAXIMUM_FREQUENCY {2 * PI * %s}" % _n(fmax_hz))
    t.append("@ENERGY_SHARES {%s}" % ("YES" if shares else "NO"))
    if orders:
        t.append("@ORDERS {%s} @REFINE_CROSSINGS {%s}" % (", ".join(_n(o) for o in orders), "YES" if refine else "NO"))
        if min_fwd != 0.5:
            t.append("@MINIMUM_FORWARD_FRACTION {%s}" % _n(min_fwd))
    return Analysis(name, t)


def mode_shapes(model, name, rpm, nmodes=20, fmax_hz=None, shares=True) -> Analysis:
    t = ["@ANALYSIS_TYPE {MODE_SHAPES}", "@SPEED {%s} @NUMBER_OF_MODES {%d}" % (_rpm(rpm), nmodes)]
    if fmax_hz is not None:
        t.append("@MAXIMUM_FREQUENCY {2 * PI * %s}" % _n(fmax_hz))
    return Analysis(name, t + ["@ENERGY_SHARES {%s}" % ("YES" if shares else "NO")])


def unbalance_response(model, name, rpms, unbalances=None, outputs=None, refine=False) -> Analysis:
    """refine: the program adds speeds at the peaks, also at those between two speeds of the list."""
    nm = model.names()
    t = ["@ANALYSIS_TYPE {UNBALANCE_RESPONSE}", speed_list(rpms)] + (["@REFINE_PEAKS {YES}"] if refine else [])
    if unbalances is not None:
        t.append("@UNBALANCES {%s}" % _fill([nm[u] for u in unbalances], ", ", 13, 110))
    return Analysis(name, t + outputs_line(model, outputs))


def frequency_response(model, name, freqs_hz, at: Ref, direction="y", rpm=0.0, outputs=None, extra=()) -> Analysis:
    f = [float(x) for x in freqs_hz]
    step = (f[-1] - f[0]) / (len(f) - 1) if len(f) > 1 else 0.0
    if len(f) >= 3 and step > 0 and all(abs(x - (f[0] + k * step)) <= 1e-9 * abs(f[-1]) for k, x in enumerate(f)):
        line = "@FREQUENCY_RANGE {2 * PI * %s, 2 * PI * %s, %d}" % (_n(f[0]), _n(f[-1]), len(f))
    else:
        line = "@FREQUENCIES {%s}" % _fill(["2 * PI * %s" % _n(x) for x in f], ", ", 14, 110)
    t = ["@ANALYSIS_TYPE {FREQUENCY_RESPONSE}", line, "@LOCATION {%s}" % model.point(at),
         "@DIRECTION {%s} @SPEED {%s}" % (DIRECTIONS[direction], _rpm(rpm))]
    return Analysis(name, t + outputs_line(model, outputs, extra))


def critical_speeds(model, name, rpms, cases=None, outputs=None, comp="major", prominence=0.05, cluster_rpm=150.0,
                    round_to=10.0, refine=False) -> Analysis:
    """Critical speeds from the peaks of the unbalance response; cases {case name: [labels of unbalances]}. refine: the
    program refines the speeds of the peaks, which are then not rounded, and adds the peaks between two speeds."""
    nm = model.names()
    t = ["@ANALYSIS_TYPE {CRITICAL_SPEEDS}", speed_list(rpms)]
    cn = _deck_names(list(cases or {}))
    for c, unb in (cases or {}).items():
        t.append("@CASE {%s}" % ", ".join([cn[c]] + [nm[u] for u in unb]))
    t += outputs_line(model, outputs)
    t.append("@COMPONENT {%s} @PROMINENCE {%s} @CLUSTER_GAP {%s}" % (COMPONENTS[comp], _n(prominence),
                                                                    _rpm(cluster_rpm)))
    if refine:
        t.append("@REFINE_PEAKS {YES}")
    elif round_to:
        t.append("@ROUND_TO {%s}" % _rpm(round_to))
    return Analysis(name, t)


def nonlinear_runup(model, name, t, rpm, dt=5.0e-5, every=4, fcut=5000.0, reduction="free", gravity=(0.0, -9.81),
                    start="static", unbalances=None, scale=1.0, outputs=None, history_every=1, bin_rpm=100.0,
                    t_from=None) -> Analysis:
    """Run-up with the nonlinear laws of the links along the speed schedule of the points (t [s], rpm)."""
    nm = model.names()
    out = ["@ANALYSIS_TYPE {NONLINEAR_RUNUP}",
           "@SPEED_SCHEDULE { @TIME {%s}" % _fill([_n(x) for x in t], ", ", 26, 110),
           "                  @SPEED {%s} }" % _fill([_rpm(x) for x in rpm], ", ", 26, 110),
           "@TIME_STEP {%s} @SAMPLE_EVERY {%d} @HISTORY_EVERY {%d}" % (_n(dt), every, history_every)]
    if unbalances is not None:
        out.append("@UNBALANCES {%s}" % _fill([nm[u] for u in unbalances], ", ", 13, 110))
    out += outputs_line(model, outputs)
    out.append("@UNBALANCE_SCALE {%s} @GRAVITY {%s, %s} @START {%s}"
               % (_n(scale), _n(gravity[0]), _n(gravity[1]), start.upper()))
    out.append("@REDUCTION {%s} @CUTOFF_FREQUENCY {2 * PI * %s}" % (reduction.upper(), _n(fcut)))
    out.append("@SPEED_BIN {%s}" % _rpm(bin_rpm))
    if t_from is not None:
        out.append("@CURVES_FROM_TIME {%s}" % _n(t_from))
    return Analysis(name, out)


def multibody_deck(model, name, rpm, subdivisions=1, nonlinear=False, extra=()) -> Analysis:
    """Analysis that writes the model as the blocks of a multibody deck."""
    return Analysis(name, ["@ANALYSIS_TYPE {MULTIBODY_DECK} @SPEED {%s} @SUBDIVISIONS {%d} @NONLINEAR_LAWS {%s}"
                           % (_rpm(rpm), subdivisions, "YES" if nonlinear else "NO")] + list(extra))
