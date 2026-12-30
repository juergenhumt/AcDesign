#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Writes the FreeCAD macro Ar76_complete.FCMacro: fuselage and tail surfaces of
Ar76Surf plus the wing, the struts, the landing gear (Ar76Gear), propeller, windscreen
and headrest pad (Ar76Details), exhausts and air intakes (Ar76Engine), and framework
and cockpit (Ar76Interior). Contours and frames are hidden.

The wing is the project ar76 of FreeCADwing, whose directory has to be next to the one
of AcDesign (WING_DIR). Its files are only read: change the wing there. Here it is
swept back, gets its dihedral and incidence and is put on the fuselage.

Positions of wing and struts are in mm of the real aircraft: x from the spinner tip aft,
y from the center line to the side, z with the thrust line at 1500. They were measured in
the side, front and top view of the plan.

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

import os
import sys
import numpy as np

from Ar76FreeCad import mkMacro        # also adds the directory of the shared modules
from Ar76Cntr import HERE, MM_UNIT
from Ar76Details import detailCode
from Ar76Engine import engineCode
from Ar76Fabric import fabricCode
from Ar76Gear import gearCode
from Ar76Interior import interiorCode
from Ar76Surf import FIT, surfCode
from Ar76Tail import ANGLES, getTail, tailCode

WING_DIR = os.path.normpath(os.path.join(HERE, '..', '..', 'FreeCADwing'))
WING_LE = (1790.0, 2288.0)       # x, z of the leading edge at the center line
INCIDENCE = 4.9                  # degrees

# aileron: distance of its inner end from the root rib, front edge at the wing tip as (s, distance
# behind the front edge of the straight part). The depth is in the project of the wing
AILERON_INNER = 1094.0
AILERON_TIP = [(4071.0, 0.0), (4137.0, 6.0), (4216.0, 17.0), (4270.0, 29.0), (4323.0, 43.0), (4400.0, 66.0)]
# the front edge of the lower side is further forward by AILERON_SLOPE (dashed line of the plan)
AILERON_SLOPE, AILERON_GAP = 37.0, 5.0
# Between both edges the front side is a part of a cylinder around the hinge line, which lies
# this far behind the middle of the edges, at right angles to their connection
AILERON_HINGE = 60.0
MAX_AILERON = 20                 # up to this angle nothing touches
# line at the top of the macro
AILERON_ANGLE = '''AILERON_ANGLE  = 0.0      # degrees, right aileron up and left one down if positive
'''

# trim tabs behind the trailing edge of the aileron: from, to (distance from the root rib). Depth,
# radius of the corners, thickness
TABS = [(1570.0, 2096.0), (3054.0, 3594.0)]
TAB_DEPTH, TAB_ROUND, TAB_THICK = 28.0, 26.0, 4.0

# struts: chord and thickness. The plan has them for the model at a scale of 1:16
MAIN, CABANE, JURY, STABIL = (76.0, 25.0), (45.0, 25.0), (25.0, 12.7), (38.0, 12.7)
ROD, WIRE = 12.7, 6.0            # diameter of the spreader rod and of the wires (assumed)

# lifting struts, front and rear: end at the fuselage (x, z), and at the wing as distance
# from the root rib along the leading edge and distance behind the leading edge
LIFT = {'Front': ((1812.0, 1026.0), (2692.0, 207.0)), 'Rear': ((2949.0, 1000.0), (2686.0, 1014.0))}
JURY_AT = {'Front': (1553.0, 212.0), 'Rear': (1620.0, 1019.0)}       # upper ends of the jury struts at the wing
# cabane struts: x of the upper end at the wing, x of the lower end at the longeron
CABANES = {'Front': (1954.0, 1838.0), 'Middle': (2024.0, 2277.0), 'Rear': (2786.0, 2786.0)}
Y_CABANE = 65.0                  # upper ends
LONGERON = (380.0, 1609.0)       # y, z of the lower ends
# tailplane struts: x, z at the fuselage, x, y at the hinge line of the stabilizer
STAB = ((6779.0, 1271.0), (6755.0, 1057.0))


def rdProfile(fName):
    # points from the trailing edge along the upper side to the leading edge and back
    with open(fName) as inpF:
      return np.array([[float(t) for t in ln.split()[:2]] for ln in inpF.readlines()[1:] if ln.strip()])


class Wing:
    """ right half of the wing, x from the leading edge aft, s from the root rib outwards """

    def __init__(self):
      if not os.path.isfile(os.path.join(WING_DIR, 'ar76', 'project.lis')):
        raise FileNotFoundError(f'the wing project {os.path.join(WING_DIR, "ar76")} was not found, see WING_DIR')
      sys.path.append(WING_DIR)
      from utilFCD2 import rdTipDat, rdWngDat
      import wngProject as wp
      wDir = os.path.join(WING_DIR, 'ar76', '')
      keys = list(rdKeys(wp, wDir + wp.SET_FILE))
      prj = {key: val for k, key, val in keys}
      spars = [wp.rdSpar(val) for k, key, val in keys if 'spar'==key]
      # depth of the aileron in % of the chord. The wing has only one
      self.depthAil = wp.rdAileron(prj['aileron'])[2]
      inr, out = [rdWngDat(wDir + prj['datFlName'], j) for j in (0, 1)]
      self.sInr, self.sOut = inr[3], out[3]
      # ribs and spars, used by Ar76WingFabric
      self.nRib, self.ribThk = (int(inr[7]), int(out[7])), float(prj['ribThk'])
      self.tipRib = wp.rdTipRib(prj['tipRib']) if 'tipRib' in prj else []
      self.spars = [[p[1] for p in q[:2]] + q[2:] for q in spars]
      self.dihedral = [np.tan(np.radians(w[6])) for w in (inr, out)]
      self.sweep, self.wCtr = wp.rdSweep(prj['sweep'])
      p1, p2 = rdProfile(wDir + prj['prfl1Name']), rdProfile(wDir + prj['prfl2Name'])
      if len(p1) != len(p2):
        raise ValueError('both profiles need the same number of points')
      # sections: s and points (x, y)
      self.inner = [(inr[2], p1*inr[4]), (inr[3], p2*inr[5])]
      self.outer = [(out[2], p2*out[4]), (out[3], p2*out[5])]
      self.tip = [self.outer[1]] + [(out[3] + s, p2*[xTE - xLE, out[5]*thk/100] + [xLE, lift])
                                    for s, xLE, xTE, thk, lift in rdTipDat(wDir + prj['tipFlName'])]
      # common parameters of the splines, so that all sections of a loft fit together
      d = np.hypot(*np.diff(p2, axis=0).T)
      self.par = np.r_[0, np.cumsum(d)]/d.sum()

    def raised(self, s):
      # the sections are only shifted upwards by the dihedral, not turned
      return s*self.dihedral[0] if s <= self.sInr else self.sInr*self.dihedral[0] + (s - self.sInr)*self.dihedral[1]

    def matrix(self):
      # (3 x 4) from x, y, s of the wing to the position on the aircraft: sweep, then incidence
      a, i = np.radians(self.sweep), np.radians(INCIDENCE)
      sw = np.array([[np.cos(a), 0, np.sin(a)], [0, 1, 0], [-np.sin(a), 0, np.cos(a)]])
      inc = np.array([[np.cos(i), np.sin(i), 0], [0, 0, 1], [-np.sin(i), np.cos(i), 0]])
      return np.c_[inc @ sw, inc @ [0, 0, self.wCtr] + [WING_LE[0], 0, WING_LE[1]]]

    def place(self, x, y, s):
      # position on the aircraft of a point of the wing
      return self.matrix() @ [x, y + self.raised(s), s, 1]

    def lower(self, x, s):
      # point on the lower side
      (s1, p1), (s2, p2) = self.inner if s <= self.sInr else self.outer
      p = p1 + (p2 - p1)*(s - s1)/(s2 - s1)
      j = int(np.argmin(p[:, 0]))
      return self.place(x, np.interp(x, p[j:, 0], p[j:, 1]), s)

    def lowerCenter(self, xA, y):
      # point on the lower side of the center section at x and y of the aircraft
      x = np.linspace(0, self.inner[0][1][:, 0].max(), 400)
      p = np.array([self.lower(v, 0.0) for v in x])
      return np.array([xA, y, np.interp(xA, p[:, 0], p[:, 2])])

    def lofts(self):
      # (ruled, sections) in the coordinates of the wing: s and the points (x, y)
      up = lambda sects: [(s, p + [0, self.raised(s)]) for s, p in sects]
      return [(True, up(self.inner)), (True, up(self.outer)), (False, up(self.tip))]

    def aileronFront(self):
      # upper and lower front edge of the aileron, its hinge line (x, y) and radius
      p = self.outer[0][1]
      j = int(np.argmin(p[:, 0]))
      xU = (1 - self.depthAil/100)*p[0, 0]
      xL = xU - AILERON_SLOPE
      vU = np.array([xU, np.interp(-xU, -p[:j+1, 0], p[:j+1, 1])])
      vL = np.array([xL, np.interp(xL, p[j:, 0], p[j:, 1])])
      d = (vU - vL)/np.linalg.norm(vU - vL)
      vH = 0.5*(vU + vL) + AILERON_HINGE*np.array([d[1], -d[0]])
      return vU, vL, vH, np.linalg.norm(vU - vH)

    def aileron(self, gap):
      """
      body that cuts out the aileron, enlarged by the gap: outlines from the bottom to the top as
      (y, points (x, s)). y is measured without the dihedral
      """
      vU, vL, vH, r = self.aileronFront()
      xEnd, sEnd = self.outer[0][1][0, 0] + 300, AILERON_TIP[-1][0]
      edge = [(AILERON_INNER, 0.0)] + AILERON_TIP
      # the lower and the upper line meet at the end of the aileron
      k = np.interp([q[0] for q in edge], [AILERON_TIP[0][0], sEnd], [1, 0.2])
      # heights: outside of the wing and along the cylinder
      a = np.linspace(np.arctan2(*(vL - vH)[::-1]) % (2*np.pi), np.arctan2(*(vU - vH)[::-1]) % (2*np.pi), 13)
      line = [(vL[1] - 60, vL[0])] + [(vH[1] + r*np.sin(b), vH[0] + r*np.cos(b)) for b in a[::-1]][::-1] + [(vU[1] + 60, vU[0])]
      front = lambda x, dx, kk: vU[0] + dx - (vU[0] - x)*kk
      # near the wing tip the front edge is not a part of the cylinder, the opening has to be larger there
      prof = np.array(line[1:-1])[:, ::-1]
      gaps = [gap + (self.room(np.c_[front(prof[:, 0], dx, kk), prof[:, 1]] - vH) if gap > 0 else 0)
              for (ss, dx), kk in zip(edge, k)]
      res = []
      for y, x in line:
        pnts = [(front(x, dx, kk) - g, ss - (gap if 0==i else 0)) for i, ((ss, dx), kk, g) in enumerate(zip(edge, k, gaps))]
        res.append((y, pnts + [(xEnd, sEnd), (xEnd, AILERON_INNER - gap)]))
      return res

    def tabs(self):
      # trim tabs like the bodies of the aileron: lower and upper outline (y, points (x, s))
      xT, r = self.outer[0][1][0, 0], TAB_ROUND
      a = np.linspace(0, np.pi/2, 7)
      res = []
      for s0, s1 in TABS:
        xE = xT + TAB_DEPTH
        line = [(xT - 25, s0), (xT + TAB_DEPTH - r, s0)] + [(xE - r + r*np.sin(b), s0 + r - r*np.cos(b)) for b in a[1:]]
        line += [(xE - r + r*np.cos(b), s1 - r + r*np.sin(b)) for b in a] + [(xT - 25, s1)]
        res.append([(y, line) for y in (-0.5*TAB_THICK, 0.5*TAB_THICK)])
      return res

    @staticmethod
    def room(p):
      # by how much the front edge p, points relative to the hinge line, moves forward if it is turned
      res = 0.0
      for a in np.radians(np.linspace(-MAX_AILERON - 1, MAX_AILERON + 1, 21)):
        q = p @ np.array([[np.cos(a), np.sin(a)], [-np.sin(a), np.cos(a)]])
        q = q[np.argsort(q[:, 1])]
        y = p[(p[:, 1] >= q[0, 1]) & (p[:, 1] <= q[-1, 1])]
        res = max(res, (y[:, 0] - np.interp(y[:, 1], q[:, 1], q[:, 0])).max())
      return res

    def hinge(self):
      # two points of the hinge line of the aileron on the aircraft
      vH = self.aileronFront()[2]
      return [self.place(*vH, s) for s in (AILERON_INNER, self.sOut)]


def rdKeys(wp, fName):
    return wp.rdKeyVal(fName, wp.TXT_KEYS + wp.OPT_KEYS + wp.NUM_KEYS + wp.LST_KEYS)


def atY(p, q, y):
    # point of the line from p to q at y
    return p + (q - p)*(y - p[1])/(q[1] - p[1])


def extend(p, q, d):
    # end point q moved by d along the line from p to q
    return q + (q - p)*d/np.linalg.norm(q - p)


def getStruts(wing, skin):
    """ right side: lists of (name, start, end, chord, thickness), diameter for rods and thickness 0 """
    struts, wires = [], []
    node, ends = {}, {}
    for name, ((xF, zF), (s, x)) in LIFT.items():
      q = wing.lower(x, s)
      p = np.array([xF, skin.skinY(xF/MM_UNIT, zF/MM_UNIT)*MM_UNIT, zF])
      ends[name] = p, q
      struts.append((f'Lift{name}', extend(q, p, 10), extend(p, q, 10), *MAIN))
      top = wing.lower(JURY_AT[name][1], JURY_AT[name][0])
      node[name] = atY(p, q, top[1])
      struts.append((f'Jury{name}', node[name], extend(node[name], top, 5), *JURY))
    struts.append(('Spreader', node['Front'], node['Rear'], ROD, 0))
    top = {}
    for name, (xT, xB) in CABANES.items():
      top[name], b = wing.lowerCenter(xT, Y_CABANE), np.array([xB, *LONGERON])
      struts.append((f'Cabane{name}', b, extend(b, top[name], 10), *CABANE))
    # tailplane: from the tail cone to the lower side of the stabilizer in front of the hinge
    (xF, zF), (xS, yS) = STAB
    sect = (skin.cone if xF/MM_UNIT > skin.xCone else skin.tail).section(xF/MM_UNIT)
    p = np.array([xF, np.interp(zF/MM_UNIT, sect[:, 1], sect[:, 0])*MM_UNIT, zF])
    parts, zStab = getTail(skin.xStep)[:2]
    y, prof = min(parts['Stabilizer'][0][2], key=lambda sc: abs(sc[0]*MM_UNIT - yS))
    q = np.array([xS, yS, (zStab - np.interp(xS/MM_UNIT, prof[:, 0], prof[:, 1]))*MM_UNIT])
    struts.append(('Tail', extend(q, p, 10), extend(p, q, 5), *STABIL))
    # landing wires to the wing root and drag bracing between the lifting struts
    wires += [('LandingFront', top['Middle'], node['Front']), ('LandingRear', top['Rear'], node['Rear'])]
    for k, name in enumerate(('Inner', 'Outer')):
      wires += [(f'Drag{name}1', ends['Front'][k], node['Rear']), (f'Drag{name}2', ends['Rear'][k], node['Front'])]
    return struts + [(f'Wire{n}', p, q, WIRE, 0) for n, p, q in wires]


COMPLETE = '''

# wing: lofts (straight, sections) of the right half. A section is the distance s from the
# root rib and its points (x, y), x from the leading edge aft, y upwards
WING_PAR = @PAR@      # parameters of the points of a section
WING = [
@WING@]
# bodies that cut out the ailerons and the slightly larger opening in the wing: outlines from the
# bottom to the top (y, points (x, s)), y without the dihedral, which raises them by rise + slope*s
AILERON, AILERON_OPENING = @AILERON@, @OPENING@
AILERON_RISE = @RISE@
TABS = @TABS@      # trim tabs of the aileron, like AILERON
AILERON_HINGE = @HINGE@      # two points of the hinge line, right side
WING_POS = @POS@      # position on the aircraft, rows of the matrix for (x, y, s, 1)
# struts of the right side: name, start, end, chord, thickness (0: rod with this diameter)
STRUTS = [
@STRUTS@]


def wingSection(s, pnts):
    crv = Part.BSplineCurve()
    crv.interpolate(Points=[App.Vector(SCALE*x, SCALE*y, SCALE*s) for x, y in pnts], Parameters=WING_PAR)
    return Part.Wire(crv.toShape())


def wingLoft(ruled, wires):
    s = Part.makeLoft(wires, True, ruled)
    if s.Volume < 0:
        s.reverse()
    return s


def aileronBody(outlines, mat):
    # mat is the position of the wing
    wires = []
    for y, pnts in outlines:
        v = [App.Vector(SCALE*a, SCALE*y, SCALE*s) for a, s in pnts]
        wires.append(Part.makePolygon(v + v[:1]))
    body = Part.makeLoft(wires, True, True)
    if body.Volume < 0:
        body.reverse()
    rise, slope = AILERON_RISE
    return body.transformGeometry(mat.multiply(App.Matrix(1, 0, 0, 0, 0, 1, slope, SCALE*rise, 0, 0, 1, 0, 0, 0, 0, 1)))


def mkWing():
    # returns the wing and the right aileron
    mat = App.Matrix(*[v*(SCALE if k == 3 else 1) for row in WING_POS for k, v in enumerate(row)], 0, 0, 0, 1)
    mirror = lambda s: s.mirror(App.Vector(0, 0, 0), App.Vector(0, 1, 0))
    # first everything is put in its position, then cut: a transformation of cut solids may be invalid
    inner, outer, tip = [wingLoft(ruled, [wingSection(*sect) for sect in sects]).transformGeometry(mat) for ruled, sects in WING]
    body, opening = [aileronBody(b, mat) for b in (AILERON, AILERON_OPENING)]
    aileron = outer.common(body).fuse(tip.common(body))
    if len(aileron.Solids) != 1:
        raise RuntimeError('the aileron consists of %d parts' % len(aileron.Solids))
    aileron = aileron.Solids[0].fuse([aileronBody(b, mat) for b in TABS]).Solids[0]
    solids = [s for part in (inner, outer.cut(opening), tip.cut(opening)) for s in part.Solids]
    if MIRROR:
        # the center section connects the root ribs of both sides
        root = wingSection(*WING[0][1][0]).transformGeometry(mat).Wires[0]
        solids += [mirror(s) for s in solids] + [wingLoft(True, [mirror(root), root])]
    return Part.makeCompound(solids), aileron


def mkStrut(p, q, chord, thk):
    p, q = vec(p), vec(q)
    d = q - p
    if thk == 0:
        return Part.makeCylinder(0.5*SCALE*chord, d.Length, p, d)
    # streamlined section at right angles to the strut, its chord lies in the direction of flight
    n = App.Vector(d).normalize()
    a = App.Vector(1, 0, 0) - n*n.x
    a.normalize()
    b = n.cross(a)
    f = [0, 0.0125, 0.05, 0.12, 0.22, 0.35, 0.5, 0.65, 0.8, 0.92, 1]
    h = [5*thk*(0.2969*x**0.5 - 0.1260*x - 0.3516*x**2 + 0.2843*x**3 - 0.1036*x**4) for x in f]
    pnt = lambda x, y: p + a*(SCALE*chord*(x - 0.4)) + b*(SCALE*y)
    crv = Part.BSplineCurve()
    crv.interpolate([pnt(x, y) for x, y in zip(f[::-1], h[::-1])] + [pnt(x, -y) for x, y in zip(f[1:], h[1:])])
    return Part.Face(Part.Wire(crv.toShape())).extrude(d)


def addWing():
    doc = App.ActiveDocument
    wing, aileron = mkWing()
    shapes = [('Wing', wing, (0.75, 0.78, 0.82)), ('Aileron_r', aileron, (0.62, 0.66, 0.72))]
    if MIRROR:
        shapes.append(('Aileron_l', aileron.mirror(App.Vector(0, 0, 0), App.Vector(0, 1, 0)), (0.62, 0.66, 0.72)))
    for name, shape, color in shapes:
        obj = doc.addObject('Part::Feature', name)
        obj.Shape = shape
        if name != 'Wing':
            # both hinge lines point outwards, so the ailerons turn in opposite directions
            side = 1 if name.endswith('_r') else -1
            p, q = [App.Vector(v.x, side*v.y, v.z) for v in (vec(AILERON_HINGE[0]), vec(AILERON_HINGE[1]))]
            turn(obj, p, q - p, -AILERON_ANGLE, 'AILERON_ANGLE', @MAXA@)
        if App.GuiUp:
            obj.ViewObject.ShapeColor = color
    grp = doc.addObject('App::DocumentObjectGroup', 'Struts')
    for name, p, q, chord, thk in STRUTS:
        shape = mkStrut(p, q, chord, thk)
        shapes = [(name + '_r', shape)]
        if MIRROR:
            shapes.append((name + '_l', shape.mirror(App.Vector(0, 0, 0), App.Vector(0, 1, 0))))
        for label, s in shapes:
            obj = doc.addObject('Part::Feature', label)
            obj.Shape = s
            grp.addObject(obj)
            if App.GuiUp:
                obj.ViewObject.ShapeColor = (0.2, 0.2, 0.2) if thk == 0 else (0.6, 0.63, 0.68)
    doc.recompute()
    if App.GuiUp:
        for name in ('SideView', 'TopView', 'Frames', 'Cockpit'):
            for obj in doc.getObject(name).Group:
                obj.ViewObject.Visibility = False
    print('wing and %d struts and wires created' % len(grp.Group))


addWing()
'''


def completeCode(skin):
    # the part of the macro that creates the wing and the struts
    wing = Wing()
    pnt = lambda p: '(' + ', '.join('%.7g' % (c/MM_UNIT) for c in p) + ')'
    num = lambda v: '%.7g' % (v/MM_UNIT)
    txt = ''
    for ruled, sects in wing.lofts():
      txt += f'  ({ruled}, [\n' + ''.join(f'    ({num(s)}, [' + ', '.join(f'({num(x)}, {num(y)})' for x, y in p) + ']),\n'
                                         for s, p in sects) + '  ]),\n'
    pos = wing.matrix()/[1, 1, 1, MM_UNIT]
    outl = lambda ol: '[' + ', '.join(f'({num(y)}, [' + ', '.join(f'({num(x)}, {num(s)})' for x, s in p) + '])' for y, p in ol) + ']'
    # the dihedral is a straight line in the whole range of the aileron
    slope = wing.dihedral[1]
    rise = f'({num(wing.raised(wing.sOut) - slope*wing.sOut)}, {slope:.12g})'
    struts = ''.join(f'  ({n!r}, {pnt(p)}, {pnt(q)}, {c/MM_UNIT:.6g}, {t/MM_UNIT:.6g}),\n' for n, p, q, c, t in getStruts(wing, skin))
    return (COMPLETE.replace('@PAR@', '[' + ', '.join('%.9g' % v for v in wing.par) + ']')
            .replace('@WING@', txt).replace('@POS@', repr([[float('%.12g' % v) for v in row] for row in pos])).replace('@STRUTS@', struts).replace('@AILERON@', outl(wing.aileron(0.0)))
            .replace('@OPENING@', outl(wing.aileron(AILERON_GAP))).replace('@RISE@', rise)
            .replace('@TABS@', '[' + ', '.join(outl(b) for b in wing.tabs()) + ']')
            .replace('@HINGE@', '[' + ', '.join(pnt(p) for p in wing.hinge()) + ']').replace('@MAXA@', str(MAX_AILERON)))


def aircraft(skin, sag=False):
    # all parts of the macro behind contours and frames. sag: the fabric on the fuselage sags
    return (surfCode(skin) + fabricCode(skin, sag) + tailCode(skin) + completeCode(skin) + gearCode(skin) + detailCode(skin)
            + engineCode(skin) + interiorCode(skin))


if __name__ == "__main__":
    mkMacro('_complete', lambda skin: aircraft(skin) + FIT, ANGLES + AILERON_ANGLE)
