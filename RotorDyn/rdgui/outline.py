# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""Section of a body of revolution in the half plane (x, r): closed loops of straight lines and circular arcs [m].

The loop with the largest area is the contour of the body and every other loop a closed cavity inside its metal. The
program rotordyn takes the section as a profile of its input deck (``profile_lines``) and computes the areas,
moments, segments and disks; this module only finds the radii at a station, which the drawing symbols need.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from typing import List, Tuple

Point = Tuple[float, float]
PI = math.pi


@dataclass
class Line:
    p0: Point
    p1: Point

    def reversed(self):
        return Line(self.p1, self.p0)

    def crossings(self, x):
        (x0, r0), (x1, r1) = self.p0, self.p1
        return [r0 + (r1 - r0) * (x - x0) / (x1 - x0)] if min(x0, x1) < x < max(x0, x1) else []

    def area(self):
        return 0.5 * (self.p1[0] - self.p0[0]) * (self.p0[1] + self.p1[1])


@dataclass
class Arc:
    """Arc from p0 to p1 about the center c, counter-clockwise in the plane (x to the right, r upward) if ccw."""
    p0: Point
    p1: Point
    c: Point
    ccw: bool = True

    @property
    def R(self):
        return math.hypot(self.p0[0] - self.c[0], self.p0[1] - self.c[1])

    def reversed(self):
        return Arc(self.p1, self.p0, self.c, not self.ccw)

    def angles(self):
        """Angle of the start and the angle swept (positive counter-clockwise)."""
        t0 = math.atan2(self.p0[1] - self.c[1], self.p0[0] - self.c[0])
        t1 = math.atan2(self.p1[1] - self.c[1], self.p1[0] - self.c[0])
        d = (t1 - t0) % (2 * PI) if self.ccw else -((t0 - t1) % (2 * PI))
        return t0, d if d else (2 * PI if self.ccw else -2 * PI)

    def crossings(self, x):
        u = x - self.c[0]
        if abs(u) >= self.R:
            return []
        t0, d = self.angles()
        out = []
        for t in (math.acos(u / self.R), -math.acos(u / self.R)):
            s = (t - t0) % (2 * PI) if d > 0 else (t0 - t) % (2 * PI)
            if s < abs(d):
                out.append(self.c[1] + self.R * math.sin(t))
        return out

    def area(self):
        """Integral of r dx along the arc."""
        t0, d = self.angles()
        t1, R = t0 + d, self.R
        return -R * R * (0.5 * d - 0.25 * (math.sin(2 * t1) - math.sin(2 * t0))) \
            + self.c[1] * R * (math.cos(t1) - math.cos(t0))


def chain_loops(edges, tol: float = 1e-9) -> List[list]:
    """Orders edges into closed loops (an edge is reversed where needed)."""
    left = list(edges)
    loops = []
    while left:
        loop = [left.pop(0)]
        start = loop[0].p0
        while math.dist(loop[-1].p1, start) > tol:
            end = loop[-1].p1
            for j, e in enumerate(left):
                if math.dist(e.p0, end) <= tol or math.dist(e.p1, end) <= tol:
                    left.pop(j)
                    loop.append(e if math.dist(e.p0, end) <= tol else e.reversed())
                    break
            else:
                raise ValueError("the profile is not closed near x = %.6g m, r = %.6g m" % end)
        loops.append(loop)
    return loops


class Outline:
    """Closed loops of Line and Arc edges; the first loop is the contour of the body."""

    def __init__(self, edges):
        loops = chain_loops(edges)
        for lp in loops:
            for e in lp:
                if e.p0[1] < -1e-12:
                    raise ValueError("a point of the profile lies below the axis at x = %.6g m" % e.p0[0])
        self.loops = sorted(loops, key=lambda lp: -abs(sum(e.area() for e in lp)))

    @property
    def edges(self):
        return [e for lp in self.loops for e in lp]

    @property
    def x_range(self):
        xs = [e.p0[0] for e in self.loops[0]]
        for e in self.loops[0]:
            if isinstance(e, Arc):              # the ends of the horizontal diameter that lie on the arc
                t0, d = e.angles()
                for t in (0.0, PI):
                    if ((t - t0) % (2 * PI) if d > 0 else (t0 - t) % (2 * PI)) < abs(d):
                        xs.append(e.c[0] + e.R * math.cos(t))
        return min(xs), max(xs)

    def radii(self, x: float) -> Tuple[float, float]:
        """Inner and outer radius of the metal at the station x, 0 and 0 outside the body. At a step the values are
        those of its two sides together."""
        rs = []
        for u in (x - 1e-7, x + 1e-7):
            r = [v for e in self.edges for v in e.crossings(u)]
            if r:
                rs.append((min(r), max(r)))
        return (min(a for a, _ in rs), max(b for _, b in rs)) if rs else (0.0, 0.0)

    # ------------------------------------------------------------------ stored form
    def to_dict(self):
        out = []
        for e in self.edges:
            d = dict(type="line", p0=list(e.p0), p1=list(e.p1))
            if isinstance(e, Arc):
                d.update(type="arc", c=list(e.c), ccw=e.ccw)
            out.append(d)
        return dict(type="profile", segments=out)

    @classmethod
    def from_dict(cls, d):
        return cls([Line(tuple(s["p0"]), tuple(s["p1"])) if s["type"] == "line" else
                    Arc(tuple(s["p0"]), tuple(s["p1"]), tuple(s["c"]), bool(s["ccw"])) for s in d["segments"]])


def loop_items(loop) -> List[str]:
    """Items of a closed outline of the input deck: a point `x, r`, or `ARC, x, r, xc, rc, CCW`. The list starts after
    a straight line if there is one, because the program closes the outline with a straight line."""
    k = next((i for i in range(len(loop)) if isinstance(loop[i - 1], Line)), 0)
    loop = loop[k:] + loop[:k]
    out = ["%r, %r" % (float(loop[0].p0[0]), float(loop[0].p0[1]))]
    for e in loop[:-1] if isinstance(loop[-1], Line) else loop:
        p = "%r, %r" % (float(e.p1[0]), float(e.p1[1]))
        if isinstance(e, Arc):
            p = "ARC, %s, %r, %r, %s" % (p, float(e.c[0]), float(e.c[1]), "CCW" if e.ccw else "CW")
        out.append(p)
    return out
