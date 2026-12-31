#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Writes the FreeCAD macro Ar76_complete_fabric.FCMacro: the complete aircraft of Ar76Complete,
but wing and tail surfaces are covered with fabric and have ribs and spars inside, and the
fabric on the fuselage sags between the battens (Ar76TailFabric, Ar76Fabric).

The nose is covered with sheet back to the rear edge of the front spar. The fabric behind it lies
on the ribs in their whole width and sags between them. The tension along the chord pulls it inwards where the profile
is curved, the tension along the span holds it back. For the depth w in the middle between two
ribs at the distance L this gives

    w'' - 10*w/L**2 = -1.25*k          k: curvature of the profile, ' = derivative along it

if the tension is the same in both directions and the shape between the ribs is a parabola. w is
0 at the edge of the nose sheet and at the trailing edge. Far from the edges w = k*L**2/8.
FABRIC_SAG at the top of the macro multiplies this depth and those of fuselage and tail.

Ribs and spars are those of the project ar76 of FreeCADwing. The holes in the ribs are those of
rib 5 of the plan. The ailerons have ribs, too, but their covering does not sag: the profile is
nearly straight there, the calculated depth is about 1 mm.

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
from scipy.interpolate import CubicSpline, PchipInterpolator

from Ar76FreeCad import mkMacro        # also adds the directory of the shared modules
from Ar76Cntr import MM_UNIT
from Ar76Complete import AILERON_ANGLE, MAX_AILERON, Wing, aircraft
from Ar76Surf import FIT
from Ar76Tail import ANGLES
from Ar76TailFabric import tailFabricCode

SAG_LINE = '''FABRIC_SAG     = 1.0      # depth of the fabric between ribs and battens, 1 = calculated, 0 = none
'''
RIB_INSET, SPAR_INSET = 1.5, 8.0          # distance of ribs and rear spar from the covering
FRONT_INSET = 3.0                # distance of the front spar from the nose sheet
HOLES = [(0.23, 0.062), (0.33, 0.070), (0.44, 0.062), (0.555, 0.045)]          # holes of the ribs: position and diameter, fractions of the chord
ROWS, ROWS_TIP, COLS = 7, 13, 22          # points of a panel of fabric along the span, in the tip, and along the chord


WINGFABRIC = '''

# wing with fabric, right half, in the coordinates of the wing: x from the leading edge aft, y
# upwards, s from the root rib outwards.
# fabric: panels between two ribs, rows of points (x, y, dx, dy) for each s. dx, dy is the sag
PANELS = [
@PANELS@]
# nose sheet and end of the wing tip: rows of points (s, [(x, y), ..])
NOSE = [
@NOSE@]
# ribs: s, thickness, upper and lower side from the trailing edge forwards (x, y), holes (x, y, radius)
RIBS = [
@RIBS@]
# spars: sections (s, corners (x, y))
SPARS = [
@SPARS@]
TIP_END = @TIPEND@      # last section: s and points


def wingMatrix():
    return App.Matrix(*[v*(SCALE if k == 3 else 1) for row in WING_POS for k, v in enumerate(row)], 0, 0, 0, 1)


def grid(rows):
    srf = Part.BSplineSurface()
    srf.interpolate(rows)
    return srf.toShape()


def mkCover(mat):
    v = lambda x, y, s: App.Vector(SCALE*x, SCALE*y, SCALE*s)
    faces = [grid([[v(x + FABRIC_SAG*dx, y + FABRIC_SAG*dy, s) for x, y, dx, dy in row] for s, row in rows]) for rows in PANELS]
    nose = [grid([[v(x, y, s) for x, y in row] for s, row in rows]) for rows in NOSE]
    return [f.transformGeometry(mat) for f in faces], [f.transformGeometry(mat) for f in nose]


def flatLoft(sects):
    s = Part.makeLoft([Part.makePolygon([App.Vector(SCALE*x, SCALE*y, SCALE*z) for x, y in p + p[:1]]) for z, p in sects], True, True)
    if s.Volume < 0:
        s.reverse()
    return s


def mkRib(s, thk, upper, lower, holes):
    # returns the plate and the cylinders of its holes
    v = lambda p: App.Vector(SCALE*p[0], SCALE*p[1], SCALE*(s - 0.5*thk))
    edges = []
    for pnts in (upper, lower[::-1]):
        crv = Part.BSplineCurve()
        crv.interpolate([v(p) for p in pnts])
        edges.append(crv.toShape())
    edges.insert(1, Part.makeLine(v(upper[-1]), v(lower[-1])))
    edges.append(Part.makeLine(v(lower[0]), v(upper[0])))
    d = App.Vector(0, 0, 1)
    plate = Part.Face(Part.Wire(edges)).extrude(d*(SCALE*thk))
    cyl = [Part.makeCylinder(SCALE*r, SCALE*3*thk, v((x, y)) - d*(SCALE*thk), d) for x, y, r in holes]
    return plate, cyl


def addWingFabric():
    doc = App.ActiveDocument
    mir = lambda s: s.mirror(App.Vector(0, 0, 0), App.Vector(0, 1, 0))
    comp = Part.makeCompound
    mat = wingMatrix()
    solids = [wingLoft(ruled, [wingSection(*q) for q in sects]).transformGeometry(mat) for ruled, sects in WING]
    opening = aileronBody(AILERON_OPENING, mat)
    cover, nose = mkCover(mat)
    # the fabric ends at the opening for the aileron. Its walls are the faces of the body that cuts it out
    box = opening.BoundBox
    cover = [f if not f.BoundBox.intersect(box) else f.cut(opening) for f in cover]
    walls = [opening.Shells[0].common(s) for s in solids[1:]]
    v = [App.Vector(SCALE*x, SCALE*y, SCALE*TIP_END[0]) for x, y in TIP_END[1]]
    end = Part.Face(Part.makePolygon(v + v[:1])).transformGeometry(mat)

    spars = [flatLoft(q).transformGeometry(mat) for q in SPARS]
    ribs = []
    for r in RIBS:
        plate, holes = mkRib(*r)
        rib = plate.transformGeometry(mat)
        for q in [h.transformGeometry(mat) for h in holes] + spars:
            if q.BoundBox.intersect(rib.BoundBox):
                rib = rib.cut(q)
        if rib.BoundBox.intersect(box):
            rib = rib.cut(opening)
        ribs.append(rib)

    # aileron: covering without sag, inside a nose and ribs, which are a little smaller
    solid = doc.Aileron_r.Shape.copy()
    hinge = doc.Aileron_r.Placement
    solid.Placement = App.Placement()
    up = App.Vector(0, 0, SCALE*@INSET@)
    core = solid.common(solid.translated(up)).common(solid.translated(up*-1))
    slabs = []
    for s in @AILRIBS@:
        slab = Part.makeBox(SCALE*400, SCALE*400, SCALE*@RIBTHK@, App.Vector(0, -SCALE*100, SCALE*(s - 0.5*@RIBTHK@)))
        slabs.append(core.common(slab.transformGeometry(mat)))
    x0, x1, s0, s1 = @AILNOSE@
    front = Part.makeBox(SCALE*(x1 - x0), SCALE*400, SCALE*(s1 - s0), App.Vector(SCALE*x0, -SCALE*100, SCALE*s0)).transformGeometry(mat)
    inside = comp([q for q in slabs if q.Solids] + [core.common(front)])

    root = wingSection(*WING[0][1][0]).transformGeometry(mat).Wires[0]
    center = wingLoft(True, [mir(root), root])
    fabric, metal, wood = (0.80, 0.80, 0.74), (0.75, 0.78, 0.82), (0.72, 0.62, 0.45)
    parts = [('WingFabric', comp(cover + walls), fabric), ('WingNose', comp(nose + [end]), metal), ('WingRibs', comp(ribs), wood),
             ('WingSpars', comp(spars), (0.62, 0.48, 0.30))]
    ail = [('AileronFabric', comp(solid.Faces), fabric), ('AileronInside', inside, wood)]

    for name in ('Wing', 'Aileron_r', 'Aileron_l'):
        if doc.getObject(name):
            doc.removeObject(name)
    grp = doc.addObject('App::DocumentObjectGroup', 'WingParts')
    todo = [(n + '_r', q, c, None) for n, q, c in parts] + [('WingCenter', center, metal, None)] + [(n + '_r', q, c, 1) for n, q, c in ail]
    if MIRROR:
        todo += [(n + '_l', mir(q), c, None) for n, q, c in parts] + [(n + '_l', mir(q), c, -1) for n, q, c in ail]
    for name, shape, color, side in todo:
        obj = doc.addObject('Part::Feature', name)
        obj.Shape = shape
        grp.addObject(obj)
        if side:
            p, q = [App.Vector(w.x, side*w.y, w.z) for w in (vec(AILERON_HINGE[0]), vec(AILERON_HINGE[1]))]
            turn(obj, p, q - p, -AILERON_ANGLE, 'AILERON_ANGLE', @MAXA@)
        if App.GuiUp:
            obj.ViewObject.ShapeColor = color
    doc.recompute()
    if FABRIC_SAG < 0 or FABRIC_SAG > 3:
        print('WARNING: FABRIC_SAG should be between 0 and 3, the fabric may touch the parts below it')
    print('wing with %d ribs covered with fabric on each side created' % len(RIBS))


addWingFabric()
'''


class WingParts(Wing):
    """ sections of the wing at any place, ribs, spars and fabric """

    def __init__(self):
      super().__init__()
      # the tip is a smooth surface through its sections
      sT = np.array([s for s, p in self.tip])
      self.tipShape = PchipInterpolator(sT, np.array([p for s, p in self.tip]), axis=0)
      self.sEnd = sT[-1]
      self.jLE = int(np.argmin(self.outer[0][1][:, 0]))
      n0, n1 = self.nRib
      self.ribs = (list(np.linspace(0, self.sInr, n0 + 2)) + list(np.linspace(self.sInr, self.sOut, n1 + 2))[1:] +
                   [self.sOut + d for d in self.tipRib])

    def points(self, s):
      if s > self.sOut:
        return self.tipShape(s)
      (s1, p1), (s2, p2) = self.inner if s <= self.sInr else self.outer
      return p1 + (p2 - p1)*(s - s1)/(s2 - s1)

    def side(self, s, upper):
      # upper or lower side from the leading to the trailing edge
      p = self.points(s)
      return p[self.jLE::-1] if upper else p[self.jLE:]

    def at(self, s, upper, x):
      # height of one side at x
      q = self.side(s, upper)
      return np.interp(x, q[:, 0], q[:, 1])

    def xSpar(self, k, s):
      # middle of a spar: straight from the root rib to the last one of the outer section, and beyond it
      a, b, wA, wB = self.spars[k]
      xA, xB = a/100*self.inner[0][1][0, 0], b/100*self.outer[1][1][0, 0]
      return xA + (xB - xA)*s/self.sOut, wA + (wB - wA)*min(s/self.sOut, 1)

    def xNose(self, s):
      # rear edge of the nose sheet: rear edge of the front spar. Near the end of the tip it moves aft
      x, w = self.xSpar(0, s)
      p = self.points(s)
      xLE = p[:, 0].min()
      return max(x + 0.5*w, xLE + 0.16*(p[0, 0] - xLE))

    def panel(self, s1, s2, upper, sag=True, n1=None):
      """ points of the fabric between two ribs: [(s, [(x, y, dx, dy), ..]), ..] """
      f = 0.5*(1 - np.cos(np.linspace(0, np.pi, COLS)))*0.6 + 0.4*np.linspace(0, 1, COLS)
      # depth in the middle between the ribs along the chord
      sM, L = 0.5*(s1 + s2), s2 - s1
      q = self.side(sM, upper)
      a = np.r_[0, np.cumsum(np.hypot(*np.diff(q, axis=0).T))]
      crv = CubicSpline(a, q)
      n = 400
      u = np.linspace(0, a[-1], n)
      d1, d2 = crv(u, 1), crv(u, 2)
      k = (d1[:, 0]*d2[:, 1] - d1[:, 1]*d2[:, 0])/np.hypot(*d1.T)**3*(-1 if upper else 1)
      # the profile is interpolated from a table with two decimals: without its small waves. Where it is hollow nothing sags
      m = 41
      k = np.convolve(np.pad(k, m//2, 'edge'), np.ones(m)/m, 'valid')
      k = np.clip(k, 0, None)
      j = int(np.argmin(abs(crv(u)[:, 0] - self.xNose(sM))))
      h = u[1] - u[0]
      N = n - j
      A = np.diag(np.full(N, -2/h**2 - 10/L**2)) + np.diag(np.full(N-1, 1/h**2), 1) + np.diag(np.full(N-1, 1/h**2), -1)
      b = -1.25*k[j:]
      A[0], A[-1] = 0, 0
      A[0, 0] = A[-1, -1] = 1
      b[0] = b[-1] = 0
      w = np.linalg.solve(A, b) if sag else np.zeros(N)
      xM = crv(u[j:])[:, 0]
      fM = (xM - xM[0])/(xM[-1] - xM[0])
      self.depth = max(getattr(self, 'depth', 0.0), w.max())
      rows = []
      for t in np.linspace(0, 1, n1 or (ROWS if s1 < self.sOut else ROWS_TIP)):
        s = s1 + t*L
        q = self.side(s, upper)
        x = self.xNose(s) + (q[-1, 0] - self.xNose(s))*f
        y = np.interp(x, q[:, 0], q[:, 1])
        tg = np.gradient(np.c_[x, y], axis=0)
        tg /= np.hypot(*tg.T)[:, None]
        nIn = np.c_[tg[:, 1], -tg[:, 0]]*(1 if upper else -1)          # to the inside
        dw = 4*t*(1 - t)*np.interp(f, fM, w)
        rows.append((s, np.c_[x, y + self.raised(s), nIn*dw[:, None]]))
      return rows

    def nose(self, ss):
      # sheet from the lower to the upper rear edge around the leading edge
      rows = []
      for s in ss:
        p, xN = self.points(s), self.xNose(s)
        xL = p[self.jLE, 0]
        pts = []
        for upper in (False, True):
          x = xL + (xN - xL)*np.linspace(1, 0, 13)**2          # closer together at the leading edge
          pts.append(np.c_[x, self.at(s, upper, x)])
        line = np.vstack([pts[0], pts[1][-2::-1]])
        rows.append((s, line + [0, self.raised(s)]))
      return rows

    def rib(self, s):
      """ outline of a rib: (s, thickness, upper, lower side, holes) """
      t = self.ribThk
      # the smaller one of its two faces, so that it does not stick out of the covering
      sS = min((max(s - 0.5*t, 0), min(s + 0.5*t, self.sEnd)), key=lambda v: self.points(v)[0, 0] - self.points(v)[:, 0].min())
      p = self.points(sS)
      xL, xT = p[:, 0].min(), p[0, 0]
      c = xT - xL
      mid = lambda x: 0.5*(self.at(sS, True, x) + self.at(sS, False, x))
      f = np.r_[0.965, np.linspace(0.93, 0.1, 18), 0.07, 0.045, 0.025, 0.012]
      x = xL + c*f
      r = self.raised(s)
      upper = np.c_[x, self.at(sS, True, x) - RIB_INSET + r]
      lower = np.c_[x, self.at(sS, False, x) + RIB_INSET + r]
      holes = [(xL + c*g, mid(xL + c*g) + r, 0.5*c*d) for g, d in HOLES]
      # not in the spars
      free = lambda h: all(abs(h[0] - self.xSpar(k, s)[0]) > h[2] + 0.5*self.xSpar(k, s)[1] + 12 for k in (0, 1))
      return s, t, upper, lower, [h for h in holes if free(h)]

    def spar(self, k):
      res = []
      for s in self.ribs:
        x, w = self.xSpar(k, s)
        p = self.points(s)
        if x + 0.5*w > p[0, 0] - 0.05*(p[0, 0] - p[:, 0].min()):
          break
        d = FRONT_INSET if 0==k else SPAR_INSET
        xs = np.array([x - 0.5*w, x + 0.5*w])
        yU, yL = self.at(s, True, xs) - d + self.raised(s), self.at(s, False, xs) + d + self.raised(s)
        res.append((s, [(xs[0], yL[0]), (xs[1], yL[1]), (xs[1], yU[1]), (xs[0], yU[0])]))
      return res


def wingFabricCode(skin):
    # the part of the macro that replaces the solid wing
    w = WingParts()
    num = lambda v: '%.7g' % (v/MM_UNIT)
    row = lambda ps: '[' + ', '.join('(' + ', '.join(num(c) for c in p) + ')' for p in ps) + ']'
    rows = lambda rr: '  [' + ',\n   '.join(f'({num(s)}, {row(p)})' for s, p in rr) + '],\n'
    panels = ''
    h = 0.5*w.ribThk
    for upper in (True, False):
      for a, b in zip(w.ribs[:-1], w.ribs[1:]):
        panels += rows(w.panel(max(a, h) + h, b - h, upper))
      # strips on the ribs. Behind the last one up to the end of the tip the covering lies on the edge
      for s in w.ribs:
        panels += rows(w.panel(max(s, h) - h, max(s, h) + h, upper, False, 3))
      panels += rows(w.panel(w.ribs[-1] + h, w.sEnd, upper, False))
    print(f'wing        largest depth of the fabric {w.depth:.1f} mm')
    lin = lambda a, b, n: list(np.linspace(a, b, n))
    nose = rows(w.nose(lin(0, w.sInr, 5))) + rows(w.nose(lin(w.sInr, w.sOut, 9))) + rows(w.nose(lin(w.sOut, w.sEnd, 41)))
    ribs = ''
    for s in w.ribs:
      s, t, up, lo, holes = w.rib(s)
      ribs += f'  ({num(max(s, 0.5*t))}, {num(t)}, {row(up)},\n   {row(lo)}, {row(holes)}),\n'
    end = w.points(w.sEnd) + [0, w.raised(w.sEnd)]
    s0 = w.aileron(0.0)[0][1][0][1]
    vU, vL, vH, r = w.aileronFront()
    rep = {'@PANELS@': panels, '@NOSE@': nose, '@RIBS@': ribs, '@SPARS@': rows(w.spar(0)) + rows(w.spar(1)),
           '@TIPEND@': f'({num(w.sEnd)}, {row(end[:-1])})', '@INSET@': num(RIB_INSET), '@RIBTHK@': num(w.ribThk),
           '@AILRIBS@': '[' + ', '.join(num(s) for s in [s0 + 0.5*w.ribThk + 1] + [s for s in w.ribs if s0 + 50 < s < w.sOut + 200]) + ']',
           '@AILNOSE@': f'({num(vL[0] - 60)}, {num(vH[0] + 14)}, {num(s0)}, {num(w.sOut)})', '@MAXA@': str(MAX_AILERON)}
    txt = WINGFABRIC
    for key, val in rep.items():
      txt = txt.replace(key, val)
    return txt


if __name__ == "__main__":
    mkMacro('_complete_fabric', lambda skin: aircraft(skin, True) + wingFabricCode(skin) + tailFabricCode(skin) + FIT, ANGLES + AILERON_ANGLE + SAG_LINE)
