# SPDX-License-Identifier: BSD-3-Clause
# Copyright (c) 2026 RotorDyn Studio contributors
"""Coin3D overlays in the 3-D view: the analysis model (nodes of the shafts, disks, links) and the animated mode
shape.  Lengths in mm (FreeCAD), rotor axis = global X, the link symbols are drawn in the +Z direction."""
from __future__ import annotations

import math

import numpy as np
import FreeCADGui as Gui
from pivy import coin

MM = 1000.0
_OVERLAYS = {}
NRING = 32
_TH = np.linspace(0.0, 2.0 * math.pi, NRING + 1)
_COS, _SIN = np.cos(_TH), np.sin(_TH)

KIND_COLOR = {"bearing": (0.90, 0.55, 0.10), "frame": (0.15, 0.60, 0.30), "mount": (0.15, 0.15, 0.15),
              "link": (0.5, 0.2, 0.7)}


def jet(a):
    a = np.clip(np.asarray(a, float), 0.0, 1.0)
    r = np.clip(1.5 - np.abs(4 * a - 3), 0, 1)
    g = np.clip(1.5 - np.abs(4 * a - 2), 0, 1)
    b = np.clip(1.5 - np.abs(4 * a - 1), 0, 1)
    return np.stack([r, g, b], -1)


def _view():
    gd = Gui.ActiveDocument
    return gd.ActiveView if gd is not None else None


def clear(name=None):
    names = [name] if name else list(_OVERLAYS)
    for n in names:
        ov = _OVERLAYS.pop(n, None)
        if ov is not None:
            ov.detach()


class Overlay:
    NAME = "overlay"

    def __init__(self):
        self.root = coin.SoSeparator()
        self.sg = None

    def attach(self):
        clear(self.NAME)
        v = _view()
        if v is None:
            raise RuntimeError("no 3-D view")
        self.sg = v.getSceneGraph()
        self.sg.addChild(self.root)
        _OVERLAYS[self.NAME] = self
        return self

    def detach(self):
        try:
            if self.sg is not None:
                self.sg.removeChild(self.root)
        except Exception:
            pass
        self.sg = None


def _lineset(points, counts, colors=None, width=2.0, color=(0.2, 0.2, 0.2)):
    sep = coin.SoSeparator()
    ds = coin.SoDrawStyle()
    ds.lineWidth = width
    sep.addChild(ds)
    coords = coin.SoCoordinate3()
    coords.point.setValues(0, len(points), [tuple(map(float, p)) for p in points])
    mat = coin.SoMaterial()
    if colors is None:
        mat.diffuseColor = color
        mat.emissiveColor = color
    else:
        cl = [tuple(map(float, c)) for c in colors]
        mat.diffuseColor.setValues(0, len(cl), cl)
        mat.emissiveColor.setValues(0, len(cl), cl)
        mb = coin.SoMaterialBinding()
        mb.value = coin.SoMaterialBinding.PER_VERTEX
        sep.addChild(mb)
    lm = coin.SoLightModel()
    lm.model = coin.SoLightModel.BASE_COLOR
    sep.addChild(lm)
    sep.addChild(mat)
    sep.addChild(coords)
    ls = coin.SoLineSet()
    ls.numVertices.setValues(0, len(counts), [int(c) for c in counts])
    sep.addChild(ls)
    return sep, coords, mat


def _text(pos, txt, color=(0.1, 0.1, 0.1), size=11):
    sep = coin.SoSeparator()
    tr = coin.SoTranslation()
    tr.translation = tuple(map(float, pos))
    m = coin.SoBaseColor()
    m.rgb = color
    f = coin.SoFont()
    f.size = size
    t = coin.SoText2()
    t.string = txt
    for n in (tr, m, f, t):
        sep.addChild(n)
    return sep


def _points(points, color, size=5.0):
    sep = coin.SoSeparator()
    ds = coin.SoDrawStyle()
    ds.pointSize = size
    m = coin.SoBaseColor()
    m.rgb = color
    c = coin.SoCoordinate3()
    c.point.setValues(0, len(points), [tuple(map(float, p)) for p in points])
    ps = coin.SoPointSet()
    for n in (ds, m, c, ps):
        sep.addChild(n)
    return sep


def ring_radii(shaft):
    """Outer radius [mm] of the section of a shaft at every node: that of the ring with its area and second moment."""
    return np.array([MM * max((s.r_out for s in shaft.segments if s.x0 - 1e-9 <= x <= s.x1 + 1e-9), default=0.0)
                     for x in shaft.nodes])


def _nearest(shaft, x):
    return int(np.argmin(np.abs(np.asarray(shaft.nodes) - x)))


def _ring_pts(x, yc, zc, r):
    return np.stack([np.full(NRING + 1, x), yc + r * _COS, zc + r * _SIN], -1)


# ============================================================================================ model overlay
class ModelOverlay(Overlay):
    NAME = "model"

    def __init__(self, model, hub_r_mm=None, labels=True):
        super().__init__()
        self.model = model
        hub_r_mm = hub_r_mm or {}
        self.radius = {}
        for b in model.shafts:
            xs = np.asarray(b.nodes) * MM
            rr = ring_radii(b)
            self.radius[b.name] = rr
            col = (0.10, 0.35, 0.85) if b.role == "rotor" else (0.35, 0.55, 0.35)
            pts, cnt = [], []
            if b.role == "rotor":
                pts += [(x, 0.0, 0.0) for x in xs]
                cnt.append(len(xs))
            for x, r in zip(xs, rr):
                pts += _ring_pts(x, 0.0, 0.0, r * (1.0 if b.role == "rotor" else 1.02)).tolist()
                cnt.append(NRING + 1)
            sep, _, _ = _lineset(pts, cnt, width=1.5, color=col)
            self.root.addChild(sep)
            self.root.addChild(_points([(x, 0.0, 0.0) for x in xs] if b.role == "rotor" else
                                       [(x, 0.0, r) for x, r in zip(xs, rr)], col, 6.0))
        for p in model.points:
            r = hub_r_mm.get(p.name, 40.0)
            self.radius[p.name] = np.array([r])
            sep, _, _ = _lineset(_ring_pts(p.x * MM, 0, 0, r).tolist(), [NRING + 1], width=2.5, color=(0.9, 0.55, 0.1))
            self.root.addChild(sep)
            if labels:
                self.root.addChild(_text((p.x * MM, 0, -r - 8), p.name, (0.7, 0.4, 0.0)))
        # disks
        for d in model.disks:
            b = model.body(d.at.body)
            x = d.at.x * MM
            r0 = self.radius[b.name][_nearest(b, d.at.x)]
            if b.role == "rotor":
                r = max(MM * math.sqrt(2.0 * d.Ip / d.m) if d.m > 0 and d.Ip > 0 else 1.5 * r0, 1.2 * r0)
                for rr in (r, 0.97 * r, 0.94 * r):
                    sep, _, _ = _lineset(_ring_pts(x, 0, 0, rr).tolist(), [NRING + 1], width=3.0, color=(0.85, 0.1, 0.1))
                    self.root.addChild(sep)
                if labels:
                    self.root.addChild(_text((x, 0, r + 6), "%s %.3g kg" % (d.name, d.m), (0.75, 0.0, 0.0)))
            else:
                self.root.addChild(_points([(x, 0, r0 + 3)], (0.9, 0.5, 0.0), 8.0))
        # links
        for l in model.links:
            pa = self._attach_point(l.a)
            pb = self._attach_point(l.b) if l.b is not None else (pa[0], 0.0, -(abs(pa[2]) + 60.0))
            if l.b is None:
                pa = (pa[0], 0.0, -abs(pa[2]))
            col = KIND_COLOR.get(l.kind, (0.5, 0.2, 0.7))
            sep, _, _ = _lineset([pa, pb], [2], width=4.0, color=col)
            self.root.addChild(sep)
            if labels:
                mid = (0.5 * (pa[0] + pb[0]) + 4, 0, 0.5 * (pa[2] + pb[2]))
                self.root.addChild(_text(mid, l.name, col))

    def _attach_point(self, ref):
        b = self.model.body(ref.body)
        if ref.x is None:
            return (b.x * MM, 0.0, float(self.radius[b.name][0]))
        return (ref.x * MM, 0.0, float(self.radius[b.name][_nearest(b, ref.x)]))


# ============================================================================================ mode shape
class ModeShapeOverlay(Overlay):
    NAME = "mode"

    def __init__(self, model, mode, scale_mm=40.0, hub_r_mm=None, orbits=True):
        """mode: one entry of jobs.modes_job()['modes'] (shapes normalized to max 1)."""
        super().__init__()
        self.model, self.mode = model, mode
        self.scale = scale_mm
        hub_r_mm = hub_r_mm or {}
        self.items = []          # (coords node, x array, Y, Z, ring radii, centreline?)
        amp_all = []
        sh = mode["shape"]
        for b, d in sh.items():
            Y = np.asarray(d["y"]["re"]) + 1j * np.asarray(d["y"]["im"])
            Z = np.asarray(d["z"]["re"]) + 1j * np.asarray(d["z"]["im"])
            f, bw = 0.5 * (Y + 1j * Z), 0.5 * (Y - 1j * Z)
            amp_all.append(np.abs(f) + np.abs(bw))
        amax = max(float(a.max()) for a in amp_all) or 1.0
        # undeformed axis
        x0 = min(min(d["x"]) for d in sh.values()) * MM
        x1 = max(max(d["x"]) for d in sh.values()) * MM
        sep, _, _ = _lineset([(x0, 0, 0), (x1, 0, 0)], [2], width=1.0, color=(0.6, 0.6, 0.6))
        self.root.addChild(sep)
        for (b, d), amp in zip(sh.items(), amp_all):
            xs = np.asarray(d["x"]) * MM
            Y = np.asarray(d["y"]["re"]) + 1j * np.asarray(d["y"]["im"])
            Z = np.asarray(d["z"]["re"]) + 1j * np.asarray(d["z"]["im"])
            try:
                body = model.body(b)
            except KeyError:
                continue
            if hasattr(body, "segments"):
                rr = ring_radii(body)
                role = body.role
            else:
                rr = np.array([hub_r_mm.get(b, 40.0)])
                role = "hub"
            col = jet(amp / amax)
            n = len(xs)
            centre = role in ("rotor", "casing")
            cnt = ([n] if centre else []) + [NRING + 1] * n
            colors = (col.tolist() if centre else []) + [c for c in col.tolist() for _ in range(NRING + 1)]
            npts = sum(cnt)
            sep, coords, _ = _lineset(np.zeros((npts, 3)), cnt, colors=colors,
                                      width=3.0 if role == "rotor" else 2.0)
            self.root.addChild(sep)
            self.items.append((coords, xs, Y, Z, rr, centre))
            if orbits and role == "rotor":
                # orbit ellipses at the disks of this body
                for dk in model.disks:
                    if dk.at.body != b:
                        continue
                    k = int(np.argmin(np.abs(xs - dk.at.x * MM)))
                    ph = np.linspace(0, 2 * math.pi, 49)
                    oy = self.scale * np.real(Y[k] * np.exp(1j * ph))
                    oz = self.scale * np.real(Z[k] * np.exp(1j * ph))
                    s2, _, _ = _lineset(np.stack([np.full(49, xs[k]), oy, oz], -1), [49], width=1.5,
                                        color=(0.2, 0.2, 0.2))
                    self.root.addChild(s2)
        self.amax = amax
        self.set_phase(0.0)

    def set_scale(self, s):
        self.scale = float(s)

    def set_phase(self, phi):
        e = np.exp(1j * phi)
        for coords, xs, Y, Z, rr, centre in self.items:
            yc = self.scale * np.real(Y * e)
            zc = self.scale * np.real(Z * e)
            parts = []
            if centre:
                parts.append(np.stack([xs, yc, zc], -1))
            for k in range(len(xs)):
                parts.append(_ring_pts(xs[k], yc[k], zc[k], rr[min(k, len(rr) - 1)]))
            P = np.concatenate(parts)
            coords.point.setValues(0, len(P), P.tolist())


# ============================================================================================ face highlight
class FaceHighlightOverlay(Overlay):
    """Faces of a support solid drawn in colour over the 3-D view (interface preview before the FEM run).

    groups: [(shape, [face names], (r, g, b), label), ...]; shapes in document coordinates (mm). The faces are
    tessellated (Part.Face.tessellate) and drawn as filled triangles with a polygon offset so that they lie on top
    of the solid, plus their outline."""
    NAME = "faces"

    def __init__(self, groups, tol=0.05, labels=True):
        super().__init__()
        self.counts = {}
        for shape, faces, color, label in groups:
            pts, tri = [], []
            edges = []
            for fn in faces:
                f = shape.getElement(fn)
                p, t = f.tessellate(tol)
                k0 = len(pts)
                pts += [(v.x, v.y, v.z) for v in p]
                tri += [(a + k0, b + k0, c + k0) for a, b, c in t]
                for e in f.Edges:
                    edges.append([(v.x, v.y, v.z) for v in e.discretize(24)])
            self.counts[label] = dict(faces=len(faces), triangles=len(tri))
            if not tri:
                continue
            sep = coin.SoSeparator()
            po = coin.SoPolygonOffset()
            po.factor = -2.0
            po.units = -2.0
            mat = coin.SoMaterial()
            mat.diffuseColor = color
            mat.emissiveColor = tuple(0.5 * c for c in color)
            c3 = coin.SoCoordinate3()
            c3.point.setValues(0, len(pts), pts)
            fs = coin.SoIndexedFaceSet()
            idx = []
            for a, b, c in tri:
                idx += [a, b, c, -1]
            fs.coordIndex.setValues(0, len(idx), idx)
            for n in (po, mat, c3, fs):
                sep.addChild(n)
            self.root.addChild(sep)
            if edges:
                lp, cnt = [], []
                for e in edges:
                    lp += e
                    cnt.append(len(e))
                s2, _, _ = _lineset(lp, cnt, width=2.5, color=tuple(0.6 * c for c in color))
                self.root.addChild(s2)
            if labels and pts:
                q = np.asarray(pts)
                self.root.addChild(_text(tuple(q.mean(0) + np.array([0.0, 0.0, float(np.ptp(q[:, 2])) * 0.6 + 5.0])),
                                         "%s (%d faces)" % (label, len(faces)), color, 13))
