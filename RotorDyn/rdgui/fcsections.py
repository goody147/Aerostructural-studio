# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""Sections of a solid normal to its axis, as a table for the program rotordyn. Used for rotors and casings given as
any solid, such as a STEP import or a body with several features. The solid is in mm with the rotor axis on the
global X axis; the table is in SI units.

    spans, notes = section_spans(shape)     [deckmodel.SectionSpan] between the breakpoints of the solid
    r_in, r_out = radii_at(shape, x_mm)     smallest and largest radius of the metal at a station [mm]

A cut is the common part of the solid and a large disk normal to the axis; its area, center and second moments come
from the surface properties of its faces. The breakpoints are the axial limits of all faces. One cut serves a span
with planes and cylinders parallel to the axis only, five cuts at the Gauss points a span with cones and inclined
planes (the second moment of area of a cone is a polynomial of the fourth degree), and 20 cuts any other surface: the
polynomial through them is within 1e-7 of the second moment of area of a ball of 25 mm on a shaft of 10 mm.
"""
from __future__ import annotations

import math

import FreeCAD as App
import Part
from numpy.polynomial.legendre import leggauss

from .deckmodel import SectionSpan

MM = 1e-3
ROUNDED = 20
GAUSS = {n: tuple(float(t) for t in leggauss(n)[0]) for n in (1, 5, ROUNDED)}


def _cuts_of(face):
    """Number of cuts that a face needs on a span: 0 for a face normal to the axis."""
    s = face.Surface
    kind = type(s).__name__
    if kind in ("Plane", "Cylinder", "Cone"):
        along = abs(s.Axis.x) / max(s.Axis.Length, 1e-300)
        if kind == "Plane":
            return 0 if along > 1.0 - 1e-12 else (1 if along < 1e-9 else 5)
        if along > 1.0 - 1e-12:
            return 1 if kind == "Cylinder" else 5
    return ROUNDED


def _limits(face):
    b = face.BoundBox if _cuts_of(face) < ROUNDED else face.optimalBoundingBox(False, False)
    return b.XMin, b.XMax


class _Cut:
    """Section of the solid at the station x [mm]."""

    def __init__(self, shape, x, radius):
        disk = Part.Face(Part.Wire(Part.makeCircle(radius, App.Vector(x, 0, 0), App.Vector(1, 0, 0))))
        s = shape.common(disk)
        faces = s.Faces
        self.A = sum(f.Area for f in faces)
        if not self.A > 0.0:
            raise ValueError("the solid has no metal at x = %.6g mm: a rotor or casing must be one solid on the X axis"
                             % x)
        self.y = sum(f.Area * f.CenterOfMass.y for f in faces) / self.A
        self.z = sum(f.Area * f.CenterOfMass.z for f in faces) / self.A
        jy = jz = 0.0                       # second moments about the axis: integrals of z^2 and of y^2
        for f in faces:
            m, c = f.MatrixOfInertia, f.CenterOfMass
            jy += m.A22 + f.Area * c.z * c.z
            jz += m.A33 + f.Area * c.y * c.y
        self.Iy, self.Iz = jy - self.A * self.z ** 2, jz - self.A * self.y ** 2
        self.r_in = s.distToShape(Part.Vertex(App.Vector(x, 0, 0)))[0]
        self.r_out = max(self._radius(e) for e in s.Edges)
        if self.r_in < 1e-9 * self.r_out:
            self.r_in = 0.0

    @staticmethod
    def _radius(edge):
        c = edge.Curve
        if type(c).__name__ == "Circle" and math.hypot(c.Center.y, c.Center.z) < 1e-9 * c.Radius:
            return c.Radius
        return max(math.hypot(p.y, p.z) for p in edge.discretize(33))


def _extent(shape):
    b = shape.BoundBox
    return 2.0 * max(abs(b.YMin), abs(b.YMax), abs(b.ZMin), abs(b.ZMax)) + 1.0


def radii_at(shape, x_mm):
    c = _Cut(shape, x_mm, _extent(shape))
    return c.r_in, c.r_out


def section_spans(shape):
    """Table of sections of a solid and notes on spans that are not symmetric about the axis."""
    faces = [(a, b, n) for a, b, n in ((*_limits(f), _cuts_of(f)) for f in shape.Faces)]
    xs = []
    for x in sorted([a for a, _, _ in faces] + [b for _, b, _ in faces]):
        if not xs or x - xs[-1] > 1e-5:
            xs.append(round(x, 6))          # the stations of the cuts lie between the ends that the table gives
    if len(xs) < 2:
        raise ValueError("the solid has no length along the X axis")
    R = _extent(shape)
    out, notes = [], []
    for x0, x1 in zip(xs, xs[1:]):
        n = max((k for a, b, k in faces if min(b, x1) - max(a, x0) > 1e-6), default=1)
        stations = []
        for t in GAUSS[max(n, 1)]:
            u = 0.5 * (1.0 - math.cos(0.5 * math.pi * (1.0 + t))) if n == ROUNDED else 0.5 * (1.0 + t)
            stations.append(x0 + (x1 - x0) * u)
        cuts = [_Cut(shape, x, R) for x in stations]
        for x, c in zip(stations, cuts):
            if abs(c.Iy - c.Iz) > 1e-3 * 0.5 * (c.Iy + c.Iz) or math.hypot(c.y, c.z) > 1e-3:
                notes.append("x = %.5g mm: Iy/Iz = %.4f, center of the section %.3g mm off the axis (the beam has the "
                             "mean of both)" % (x, c.Iy / c.Iz, math.hypot(c.y, c.z)))
                break
        s = SectionSpan(round(x0 * MM, 9), round(x1 * MM, 9), [x * MM for x in stations], [c.A * MM ** 2 for c in cuts],
                        [0.5 * (c.Iy + c.Iz) * MM ** 4 for c in cuts], [c.r_out * MM for c in cuts],
                        [c.r_in * MM for c in cuts], n == ROUNDED)
        p = out[-1] if out else None
        if p is not None and len(p.A) == 1 and len(s.A) == 1 and all(
                abs(u[0] - v[0]) <= 1e-9 * abs(v[0]) + 1e-15 * w for u, v, w in
                ((p.A, s.A, 1e-3), (p.I, s.I, 1e-6), (p.r_out, s.r_out, 1.0), (p.r_in, s.r_in, 1.0))):
            p.x1, p.stations = s.x1, [0.5 * (p.x0 + s.x1)]
            continue
        out.append(s)
    return out, notes
