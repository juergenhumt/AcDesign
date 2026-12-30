# -*- coding: utf-8 -*-
"""
Fabric covering of the tail surfaces of the Arado Ar 76, with ribs, spars and edges inside.
Used by Ar76WingFabric.

The covering has the shape of the solids of Ar76Tail. It lies on ribs, edges and spars and
sags between them like a membrane with the same tension in all directions: the depth w follows from

    d2w/dx2 + d2w/ds2 = d2h/dx2 + d2h/ds2        h: half thickness of the smooth surface

with w = 0 on ribs, edges and spars. w is about 1 mm where the surfaces are nearly plane and 4 to
8 mm behind the curved leading edges and in the rounded tips.
FABRIC_SAG at the top of the macro multiplies it.

The positions of the ribs were measured in the plan, those of the tailplane from the dash-dotted
lines inside of SCALE PROFILE. Without a number in the plan: the width of the nose of the
rudder and the elevator up to the rear edge of the spar.

AcDesign allows to generate an aircraft fuselage or a boat hull in FreeCAD

 This file is part of AcDesign

     AcDesign is free software: you can redistribute it and/or modify
     it under the terms of the GNU General Public License as published by the
     Free Software Foundation, either version 3 of the License or any later
     version.

     AcDesign is distributed in the hope that it will be useful,
     but WITHOUT ANY WARRANTY; without even the implied warranty of
     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
     GNU General Public License for more details.

     You should have received a copy of the GNU General Public License along
     with AcDesign.  If not, see <http://www.gnu.org/licenses/>.

 Copyright 2026 Juergen Humt
"""

import numpy as np
from scipy.interpolate import PchipInterpolator, RegularGridInterpolator
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

from Ar76Cntr import MM_UNIT
from Ar76Skin import getZ
from Ar76Tail import N, getTail

# units of Ar76.csv: height (side view) or distance from the center line
RIBS = {'Fin': (348.1, 391.0, 426.6), 'Rudder': (316.6, 348.1, 391.0, 426.6),
        'Stabilizer': (0.0, 21.8, 64.4, 103.9, 145.8), 'Elevator': (0.0, 21.8, 64.4, 103.9, 145.8)}
RIB_T, EDGE_W = 12.7/MM_UNIT, 20.0/MM_UNIT          # thickness of the ribs, width of edges and spars (1/32 and 1/20 inch in the plan)
INSET, INSET_EDGE = 2.5/MM_UNIT, 1.2/MM_UNIT          # distance of the parts inside from the covering, at its edges
INSET_TIP = 5.0/MM_UNIT          # the same in the rounded tips, there the fabric is deepest
GRID = 1.0                       # step of the calculation


TAILFABRIC = '''

# tail surfaces with fabric. Covering: for each surface (vertical, faces). A face has rows of points
# (x, half thickness, depth of the fabric) for each station s (z or y). The four flags tell where it is
# closed: first and last station, leading and trailing edge
TAIL_FABRIC = {
@COVER@}
# parts inside: a solid that is a little smaller than the covering, as sections (s, points (x, half thickness)), and
# the parts that are cut out of it, seen from the side or from above, as (outline, hole) with points (x, s)
TAIL_INSIDE = {
@INSIDE@}


def tailCover(vertical, faces):
    res = []
    for closed, rows in faces:
        pnt = lambda q, s, p: vec((p[0], q*(p[1] - FABRIC_SAG*p[2]), s) if vertical else (p[0], s, Z_STAB + q*(p[1] - FABRIC_SAG*p[2])))
        ends = []                 # curves at the first and the last station on both sides
        for q in (1, -1):
            pnts = [[pnt(q, s, p) for p in row] for s, row in rows]
            if len(rows) > 2:
                srf = Part.BSplineSurface()
                srf.interpolate(pnts)
                u0, u1, v0, v1 = srf.bounds()
                res.append(srf.toShape())
                ends.append([srf.uIso(u).toShape() for u in (u0, u1)] + [srf.vIso(v).toShape() for v in (v0, v1)])
            else:
                crv = []
                for p in pnts:
                    c = Part.BSplineCurve()
                    c.interpolate(p)
                    crv.append(c.toShape())
                res += Part.makeRuledSurface(*crv).Faces
                ends.append(crv + [Part.makeLine(pnts[0][k], pnts[1][k]) for k in (0, -1)])
        # ends, leading and trailing edge
        for a, b, wanted in zip(ends[0], ends[1], closed):
            if wanted:
                res += Part.makeRuledSurface(a, b).Faces
    return res


def tailInside(vertical, sects, areas):
    core = Part.makeLoft([tailSection(vertical, *sect) for sect in sects], True, True)
    up = App.Vector(0, 1, 0) if vertical else App.Vector(0, 0, 1)
    res = []
    for outer, hole in areas:
        def face(pnts):
            v = [vec((x, -20, s) if vertical else (x, s, Z_STAB - 20)) for x, s in pnts]
            return Part.Face(Part.makePolygon(v + v[:1]))
        f = face(outer).cut(face(hole)) if hole else face(outer)
        res += core.common(f.extrude(up*(SCALE*40))).Solids
    return res


def addTailFabric():
    doc = App.ActiveDocument
    mir = lambda s: s.mirror(App.Vector(0, 0, 0), App.Vector(0, 1, 0))
    for name, (vertical, faces) in TAIL_FABRIC.items():
        inside = []
        for sects, areas in TAIL_INSIDE[name]:
            inside += tailInside(vertical, sects, areas)
        cover = tailCover(vertical, faces)
        if not vertical and MIRROR:
            inside += [mir(s) for s in inside]
            cover += [mir(s) for s in cover]
        pos = doc.getObject(name).Placement
        doc.removeObject(name)
        for suffix, shapes, color in (('Fabric', cover, (0.80, 0.80, 0.74)), ('Inside', inside, (0.72, 0.62, 0.45))):
            obj = doc.addObject('Part::Feature', name + suffix)
            obj.Shape = Part.makeCompound(shapes)
            obj.Placement = pos
            doc.Tail.addObject(obj)
            if App.GuiUp:
                obj.ViewObject.ShapeColor = color
    doc.recompute()
    print('%d tail surfaces covered with fabric' % len(TAIL_FABRIC))


addTailFabric()
'''


def clip(poly, p, n):
    # the part of a convex polygon on the side of the line through p to which n points
    res = []
    for a, b in zip(poly, np.roll(poly, -1, axis=0)):
      da, db = (a - p) @ n, (b - p) @ n
      if da >= 0:
        res.append(a)
      if da*db < 0:
        res.append(a + (b - a)*da/(da - db))
    return np.array(res).reshape(-1, 2)


def inset(poly, d):
    # convex polygon, counter-clockwise, made smaller by d
    res = poly
    for a, b in zip(poly, np.roll(poly, -1, axis=0)):
      t = b - a
      if np.hypot(*t) > 1.0e-3:
        n = np.array([-t[1], t[0]])/np.hypot(*t)
        res = clip(res, a + d*n, n)
    return res


def inside(poly, x, s):
    # points inside of a convex polygon
    res = np.ones(np.shape(x), bool)
    for a, b in zip(poly, np.roll(poly, -1, axis=0)):
      res &= (b[0] - a[0])*(s - a[1]) - (b[1] - a[1])*(x - a[0]) > 0
    return res


class TailPart:
    """ one part of a tail surface: between ribs (horn = False) or the rounded tip """

    def __init__(self, name, part, xHinge, skin):
      self.vertical, self.ruled, sects = part
      self.s = np.array([s for s, p in sects])
      self.p = np.array([p for s, p in sects])
      self.horn = not self.ruled
      self.shape = PchipInterpolator(self.s, self.p, axis=0) if self.horn else None
      # rudder and elevator have a rounded nose, its last point is the hinge line
      self.nNose = 9 if self.p.shape[1] > N else 0
      s0, s1 = self.s[[0, -1]]
      self.ribs = [r for r in RIBS[name] if s0 <= r < s1] if not self.horn else []
      # outline counter-clockwise. The trim tab lies outside of the edge
      xF, xR = self.p[:, 0, 0], self.p[:, -1, 0].copy()
      if 'Elevator'==name and not self.horn:
        xR = np.minimum(xR, xR[-1])
      line = np.vstack([np.c_[xR, self.s], np.c_[xF, self.s][::-1]])
      line = line[np.r_[True, np.hypot(*np.diff(line, axis=0).T) > 1.0e-3]]
      if 'Fin'==name:
        # the lower edge lies on the turtle deck
        a, b = [np.array([x, getZ('zu', x, True) + 0.5]) for x in (895.0, skin.xStep - 0.5)]
        line = clip(line, a, np.array([a[1] - b[1], b[0] - a[0]])/np.hypot(*(b - a)))
      self.outline = line
      self.hole = inset(line, EDGE_W)
      if name in ('Rudder', 'Elevator') and not self.horn:
        self.hole = clip(self.hole, np.array([xHinge + EDGE_W, 0]), np.array([1.0, 0]))
      # bands across the hole: ribs, or the spar in a tip
      band = lambda c, n, w: clip(clip(self.hole, (c - 0.5*w)*n, n), (c + 0.5*w)*n, -n)
      if self.horn:
        self.bands = [band(xHinge, np.array([1.0, 0]), EDGE_W)]
      else:
        self.bands = [band(r, np.array([0, 1.0]), RIB_T) for r in self.ribs]
      self.bands = [b for b in self.bands if len(b) > 2]
      self.solve()

    def points(self, s):
      # section at a station: straight between the sections, or the smooth tip
      if self.horn:
        return self.shape(s)
      j = int(np.clip(np.searchsorted(self.s, s) - 1, 0, len(self.s) - 2))
      f = (s - self.s[j])/(self.s[j+1] - self.s[j])
      return self.p[j] + f*(self.p[j+1] - self.p[j])

    def solve(self):
      # depth of the fabric on a grid
      x = np.arange(self.outline[:, 0].min() - GRID, self.outline[:, 0].max() + 1.5*GRID, GRID)
      s = np.arange(self.outline[:, 1].min() - GRID, self.outline[:, 1].max() + 1.5*GRID, GRID)
      h = np.array([np.interp(x, *self.points(np.clip(v, *self.s[[0, -1]])).T) for v in s])
      X, Y = np.meshgrid(x, s)
      free = inside(self.hole, X, Y)
      for b in self.bands:
        free &= ~inside(b, X, Y)
      free[[0, -1]] = free[:, [0, -1]] = False
      num = np.cumsum(free).reshape(free.shape) - 1
      i, j = np.nonzero(free)
      rows, cols, vals, rhs = [num[i, j]], [num[i, j]], [np.full(len(i), -4.0)], -4*h[i, j]
      for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1)):
        rhs = rhs + h[i+di, j+dj]
        m = free[i+di, j+dj]
        rows.append(num[i, j][m]); cols.append(num[i+di, j+dj][m]); vals.append(np.ones(m.sum()))
      w = np.zeros(h.shape)
      w[i, j] = spsolve(coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols)))).tocsr(), rhs)
      w = np.clip(w, 0, None)               # it never bulges outwards
      self.depth = w.max()
      self.w = RegularGridInterpolator((s, x), w, bounds_error=False, fill_value=0.0)

    def row(self, s, nose=False):
      # points of a section with the depth of the fabric
      p = self.points(s)
      if self.horn:
        pass
      elif nose:
        p = p[:self.nNose]
      else:
        # evenly spaced points, closer together at a leading edge
        q = p[max(self.nNose - 1, 0):]
        xF, c = q[0, 0], q[-1, 0] - q[0, 0]
        e = 1.0 if self.nNose else 1.6
        f = np.linspace(0, 1, 21 if self.nNose else 26)
        p = np.c_[xF + c*f**e, PchipInterpolator(((q[:, 0] - xF)/c)**(1/e), q[:, 1])(f)]
      return s, np.c_[p, self.w(np.c_[np.full(len(p), s), p[:, 0]])]

    def stations(self, n):
      # stations of a tip, evenly spaced along the outline
      s = np.linspace(self.s[0], self.s[-1], 2000)
      p = np.array([self.points(v)[[0, -1], 0] for v in s])
      d = np.r_[0, np.cumsum(np.hypot(np.abs(np.diff(p, axis=0)).mean(axis=1), np.diff(s)))]
      return np.interp(np.linspace(0, d[-1], n), d, s)

    def core(self):
      # sections of a solid that is a little smaller than the covering
      s = self.stations(25)[:-1] if self.horn else self.s.copy()
      if s[0] > 0:
        s[0] += INSET_EDGE
      if not self.horn:
        s = s[s < s[-1] - 2*INSET_EDGE].tolist() + [s[-1] - INSET_EDGE]
      res = []
      for v in s:
        x, h = self.points(v).T
        c = 0.5*(x[0] + x[-1])
        res.append((v, np.c_[c + (x - c)*(1 - 2*INSET_EDGE/(x[-1] - x[0])), np.maximum(h - (INSET_TIP if self.horn else INSET), 0.1)]))
      return res

    def faces(self):
      """ faces of the covering: (closed at the first, last station, leading, trailing edge), rows """
      s0, s1 = self.s[[0, -1]]
      if self.horn:
        return [((True, True, True, True), [self.row(v) for v in self.stations(25)])]
      # divided at both edges of the ribs and at the sections, which are close together in the
      # rounded corners: a surface through many rows with uneven distances would swing out there.
      # Short pieces have 2 rows, they are straight between them
      cut = [s0, s1]
      for r in self.ribs:
        cut += [v for v in (r - 0.5*RIB_T, r + 0.5*RIB_T) if s0 < v < s1]
      for v in self.s:
        if min(abs(v - q) for q in cut) > 0.2:
          cut.append(v)
      cut = sorted(cut)
      res = []
      for a, b in zip(cut[:-1], cut[1:]):
        first, last = bool(a == s0 and s0 > 0), bool(b == s1)
        res.append(((first, last, not self.nNose, True), [self.row(v) for v in np.linspace(a, b, 2 if b - a < 10 else 10)]))
        if self.nNose:
          res.append(((first, last, True, False), [self.row(v, True) for v in (a, b)]))
      return res


def tailFabricCode(skin):
    # the part of the macro that replaces the solid tail surfaces
    parts, zStab, xRud, xElv = getTail(skin.xStep)
    num = lambda v: '%.6g' % v
    pts = lambda ps: '[' + ', '.join('(' + ', '.join(num(c) for c in p) + ')' for p in ps) + ']'
    cover = ins = ''
    for name, prts in parts.items():
      pp = [TailPart(name, q, xRud if 'Rudder'==name else xElv, skin) for q in prts]
      cover += f'  {name!r}: ({pp[0].vertical}, [\n'
      ins += f'  {name!r}: [\n'
      for q in pp:
        for closed, rows in q.faces():
          cover += f'    ({closed}, [\n' + ''.join(f'      ({num(s)}, {pts(r)}),\n' for s, r in rows) + '    ]),\n'
        ins += '    ([\n' + ''.join(f'      ({num(s)}, {pts(p)}),\n' for s, p in q.core()) + '    ], [\n'
        ins += f'     ({pts(q.outline)},\n      {pts(q.hole)}),\n' + ''.join(f'     ({pts(b)}, None),\n' for b in q.bands) + '    ]),\n'
      cover += '  ]),\n'
      ins += '  ],\n'
      print('%-11s %d ribs, largest depth of the fabric %.1f mm' % (name, len(pp[0].ribs), MM_UNIT*max(q.depth for q in pp)))
    return TAILFABRIC.replace('@COVER@', cover).replace('@INSIDE@', ins)
