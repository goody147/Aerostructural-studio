# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""Part shapes of the 3-D symbols of the RotorDyn objects (mm, rotor axis = global X).  FreeCAD App only."""
from __future__ import annotations

import math

import FreeCAD as App
import Part

V = App.Vector


def radial(x, r, phi_deg):
    p = math.radians(phi_deg)
    return V(x, r * math.cos(p), r * math.sin(p))


def zigzag(p0, p1, n=6, amp=None, normal=None):
    """Zig-zag spring polyline from p0 to p1 (Part.Wire)."""
    d = p1 - p0
    L = d.Length
    if L < 1e-9:
        return Part.makePolygon([p0, p0 + V(1e-3, 0, 0)])
    t = V(d).normalize()
    if normal is None:
        normal = V(1, 0, 0) if abs(t.x) < 0.9 else V(0, 0, 1)
    nrm = t.cross(normal)
    if nrm.Length < 1e-9:
        nrm = t.cross(V(0, 1, 0))
    nrm.normalize()
    amp = amp if amp is not None else 0.12 * L
    pts = [p0, p0 + t * (0.15 * L)]
    for k in range(n):
        s = 0.15 + 0.7 * (k + 0.5) / n
        pts.append(p0 + t * (s * L) + nrm * (amp if k % 2 == 0 else -amp))
    pts += [p0 + t * (0.85 * L), p1]
    return Part.makePolygon(pts)


def ring(x, r):
    return Part.Wire(Part.makeCircle(r, V(x, 0, 0), V(1, 0, 0)))


def radial_springs(x, r0, r1, n=4, phi0=0.0):
    """n springs between radius r0 and r1 in the plane x, plus the two rings."""
    parts = [ring(x, r0), ring(x, r1)]
    for k in range(n):
        phi = phi0 + 360.0 * k / n
        parts.append(zigzag(radial(x, r0, phi), radial(x, r1, phi), n=6, amp=0.08 * (r1 - r0) + 0.5,
                            normal=V(1, 0, 0)))
    return Part.makeCompound(parts)


def ground_spring(x, r_attach, length=None, down=V(0, 0, -1)):
    """Spring from the bottom of a ring of radius r_attach down to a ground plate."""
    length = length or max(40.0, 0.5 * r_attach)
    p0 = V(x, 0, 0) + down * r_attach
    p1 = p0 + down * length
    w = 0.25 * length
    plate = Part.makePolygon([p1 + V(-w, 0, 0), p1 + V(w, 0, 0)])
    hatch = [Part.makePolygon([p1 + V(-w + k * w / 2, 0, 0), p1 + V(-w + k * w / 2 - 0.2 * w, 0, 0) + down * (0.2 * w)])
             for k in range(5)]
    nz = V(0, 1, 0) if abs(down.y) < 0.5 else V(0, 0, 1)          # zig-zag across the axis (x) direction
    return Part.makeCompound([zigzag(p0, p1, n=6, amp=0.12 * length, normal=nz), plate] + hatch)


def disk_solid(x, r_out, width, r_in=0.0):
    c = Part.makeCylinder(r_out, width, V(x - width / 2, 0, 0), V(1, 0, 0))
    if r_in > 0:
        c = c.cut(Part.makeCylinder(r_in, width, V(x - width / 2, 0, 0), V(1, 0, 0)))
    return c


def unbalance_mark(x, r, phase_deg, size=None):
    size = size or max(3.0, 0.15 * r)
    p = radial(x, r + size, phase_deg)
    sph = Part.makeSphere(size, p)
    line = Part.makePolygon([V(x, 0, 0), p])
    return Part.makeCompound([sph, line])


def sensor_probe(x, r, phi_deg=45.0, length=None, rad=None):
    """Proximity / accelerometer symbol: a short cylinder pointing at radius r."""
    length = length or max(12.0, 0.5 * r)
    rad = rad or max(2.0, 0.08 * r)
    d = radial(0, 1, phi_deg)
    base = V(x, 0, 0) + d * (r + 2.0)
    return Part.makeCylinder(rad, length, base, d)


def placed(shape, x_ref_template, x_target, flip=False):
    """Copy of a template solid moved so that its reference x lands on x_target (optionally mirrored about the
    plane x = x_ref first)."""
    sh = baked(shape)
    if flip:
        sh = sh.mirror(V(x_ref_template, 0, 0), V(1, 0, 0))
    m = App.Matrix()
    m.move(V(x_target - x_ref_template, 0, 0))
    return sh.transformGeometry(m)


def baked(shape):
    """Copy with its placement built into the geometry: a Part::FeaturePython overwrites the placement of the shape
    assigned in execute() with its own Placement property, so a translated copy would land back at the origin."""
    sh = shape.copy()
    m = sh.Placement.toMatrix()
    sh.Placement = App.Placement()
    if not m.isUnity():
        sh = sh.transformGeometry(m)
    return sh
