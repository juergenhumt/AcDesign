# -*- coding: utf-8 -*-
"""
Openings of the cowling of the Arado Ar 76: cooling air intake and slots in the nose,
exhaust stubs with their shrouds, intakes of the carburetors, the flat air intake and the
scoop below the fuselage and the scoop on the cowling, the air outlets behind the cowling
and the trough with the machine gun on the right side.

All numbers are in mm of the real aircraft, measured in the side, front and top view of the
plan: x from the spinner tip aft, y to the right side, z with the thrust line at 1500. The
photos show aircraft without exhaust shrouds, they are objects of their own and can be
hidden.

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
from scipy.interpolate import PchipInterpolator

from Ar76Cntr import MM_UNIT
from Ar76Details import skinZ
from Ar76Skin import getZ

# openings in the nose, front view: intake (half width, z from, z to, radius of the corners),
# slot on both sides (y, z of the centers of its ends, radius)
INTAKE = (147.0, 1064.0, 1226.0, 45.0)
SLOT = ((235.0, 1313.0), (280.0, 1230.0), 20.0)
NOSE_X = (440.0, 720.0)          # range of x in which the skin is cut
DEPTH = 60.0                     # depth of the dark inside of the openings

# exhaust stubs: x, z, and outside and inside diameter
STUBS = [(810.0, 1252.0), (998.0, 1258.0), (1101.0, 1260.0), (1360.0, 1260.0)]
STUB_D = (53.0, 43.0)
# shroud: outline in the side view, distance of its inner and outer side from the skin
SHROUD = [(730.0, 1222.0), (736.0, 1216.0), (1359.0, 1196.0), (1385.0, 1200.0), (1398.0, 1214.0),
          (1443.0, 1322.0), (1443.0, 1335.0), (1432.0, 1342.0), (738.0, 1287.0), (730.0, 1280.0)]
SHROUD_GAP = (24.0, 40.0)

# intakes of the carburetors, left and right side: x of the front end, z of the front end and of
# the end at the skin, half width and half height, distance of the middle from the skin
CARB = {'l': (1456.0, 1102.0, 1190.0), 'r': (1456.0, 1478.0, 1385.0)}
CARB_SIZE, CARB_GAP = (15.0, 35.0), 24.0

# flat air intake below the fuselage: x from, x to, z of its lower side in front and behind, half width
BELLY = (1456.0, 1617.0, 815.0, 826.0, 103.0)
# scoop below the fuselage on the right side: x from, x to, y, half width, height
SCOOP_LOW = (2114.0, 2290.0, 180.0, 77.0, 20.0)
# scoop on the left side of the cowling: x from, x to, y, radius in front and behind, height above the skin
SCOOP_TOP = (710.0, 885.0, -189.0, 56.0, 18.0, 34.0)
WALL = 6.0                       # thickness of the walls

# air outlet on both sides: x of the rear edge of the cowling, depth of the step behind it, rear
# end of the slope that leads back to the skin in the side view (x, z) from top to bottom
OUTLET_X, OUTLET_DEPTH = 1790.0, 49.0
OUTLET = [(1790.0, 1576.0), (1828.0, 1491.0), (1858.0, 1411.0), (1879.0, 1338.0), (1888.0, 1266.0),
          (1879.0, 1186.0), (1850.0, 1121.0), (1790.0, 1061.0)]

# trough of the machine gun: x from, x to, y of the middle, z of its bottom, radius
TROUGH = (870.0, 1790.0, 89.0, 1813.0, 36.0)
# gun: x of the muzzle, y, z, diameter of the jacket and of the muzzle, length of the muzzle
GUN = (1300.0, 87.0, 1846.0, 36.0, 20.0, 14.0)


ENGINE = '''

# cowling: openings in the skin as outlines in the front view (y, z), cut between two values of x
OPENINGS = @OPENINGS@
OPENING_X, OPENING_DEPTH = @OPENINGX@, @DEPTH@
# exhaust stubs of the right side: lower and upper end, outside and inside diameter
STUBS = @STUBS@
# exhaust shroud: stations (x, inner y, outer y) and outline in the side view (x, z)
SHROUD_Y = @SHROUDY@
SHROUD = @SHROUD@
# pipes and scoops: sections (center, normal, direction of the first half axis, half axes), and the
# same for the cavity
PIPES = {
@PIPES@}
# flat air intake: outline in the side view (x, z) of the body and of its cavity, half width
BELLY = @BELLY@
# air outlet, right side: outline in the side view (x, z), rows of points of the slope and of the step
OUTLET, OUTLET_SLOPE, OUTLET_STEP = @OUTLET@
# trough of the gun: x from, x to, outline in the front view (y, z). Gun: muzzle, rear end, diameters, length
TROUGH = @TROUGH@
GUN = @GUN@


def oval(p, n, ref, a, b):
    # ellipse around p in the plane with the normal n, half axis a in the direction ref
    n, e = App.Vector(*n).normalize(), App.Vector(*ref)
    e = (e - n*n.dot(e)).normalize()
    f = n.cross(e)
    if a < b:
        e, f, a, b = f, e*-1, b, a
    crv = Part.Ellipse(App.Vector(0, 0, 0), SCALE*a, SCALE*b) if a > b else Part.Circle(App.Vector(0, 0, 0), App.Vector(0, 0, 1), SCALE*a)
    w = Part.Wire(crv.toShape())
    w.Placement = App.Placement(vec(p), App.Rotation(e, f, n, 'ZXY'))
    return w


def ovalLoft(sects, ruled=False):
    s = Part.makeLoft([oval(*q) for q in sects], True, ruled)
    if s.Volume < 0:
        s.reverse()
    return s


def sideFace(pnts, y):
    v = [vec((x, y, z)) for x, z in pnts]
    return Part.Face(Part.makePolygon(v + v[:1]))


def mkOpenings(skin):
    # cuts the openings out of the skin, returns it and the inside of the openings
    x0, x1 = OPENING_X
    inside = []
    for pnts in OPENINGS:
        v = [vec((x0, y, z)) for y, z in pnts]
        tool = Part.Face(Part.makePolygon(v + v[:1])).extrude(App.Vector(SCALE*(x1 - x0), 0, 0))
        patch = skin.common(tool)
        skin = skin.cut(tool)
        d = App.Vector(SCALE*OPENING_DEPTH, 0, 0)
        # bottom of the opening and its walls: the outer edges of the patch are those that occur only once
        edges = [e for f in patch.Faces for e in f.Edges]
        outer = [e for e in edges if sum(e.CenterOfMass.distanceToPoint(q.CenterOfMass) < 1.0e-3*SCALE for q in edges) == 1]
        inside += [f.translated(d) for f in patch.Faces] + [e.extrude(d) for e in outer]
    return skin, Part.makeCompound(inside)


def mkOutlet(skin):
    # cuts the area behind the cowling out of the skin on both sides
    y = 100
    tools = [sideFace(OUTLET, 0).extrude(App.Vector(0, SCALE*y, 0))]
    if MIRROR:
        tools.append(sideFace(OUTLET, -y).extrude(App.Vector(0, SCALE*y, 0)))
    for tool in tools:
        skin = skin.cut(tool)
    return skin, pane(OUTLET_SLOPE), pane(OUTLET_STEP)


def mkTrough(skin):
    # cuts the trough out of the skin, returns it, the inside of the trough and the gun
    x0, x1, pnts = TROUGH
    v = [vec((x0, y, z)) for y, z in pnts]
    tool = Part.Face(Part.makePolygon(v + v[:1])).extrude(App.Vector(SCALE*(x1 - x0), 0, 0))
    patch = skin.common(tool)
    skin = skin.cut(tool)
    inside = []
    for f in patch.Faces:
        # the space below the skin, without the skin itself
        body = f.extrude(App.Vector(0, 0, -SCALE*100)).common(tool)
        inside += [q for q in body.Faces if q.CenterOfMass.distanceToPoint(f.CenterOfMass) > 0.1*SCALE]
        if len(inside) != len(body.Faces) - 1:
            print('WARNING: the trough of the gun is not open')
    p, q, d, dM, l = GUN
    r = App.Vector(1, 0, 0)
    gun = Part.makeCylinder(0.5*SCALE*d, SCALE*(q[0] - p[0] - l), vec(p) + r*(SCALE*l), r).fuse(
          Part.makeCylinder(0.5*SCALE*dM, SCALE*(l + 1), vec(p), r))
    return skin, Part.makeCompound(inside), gun


def mkShroud():
    z = [p[1] for p in SHROUD]
    wires = []
    for x, yI, yO in SHROUD_Y:
        v = [vec((x, y, q)) for y, q in ((yI, min(z) - 2), (yO, min(z) - 2), (yO, max(z) + 2), (yI, max(z) + 2))]
        wires.append(Part.makePolygon(v + v[:1]))
    body = Part.makeLoft(wires, True, True)
    if body.Volume < 0:
        body.reverse()
    return body.common(sideFace(SHROUD, 0).extrude(App.Vector(0, SCALE*200, 0)))


def addEngine():
    doc = App.ActiveDocument
    mir = lambda s: s.mirror(App.Vector(0, 0, 0), App.Vector(0, 1, 0))
    dark, metal, paint = (0.08, 0.08, 0.08), (0.35, 0.33, 0.32), (0.75, 0.78, 0.82)
    n = len(doc.Skin.Shape.Faces)
    skin, inside = mkOpenings(doc.Skin.Shape)
    skin, slope, step = mkOutlet(skin)
    skin, trough, gun = mkTrough(skin)
    if not skin.isValid() or len(skin.Faces) != n:
        print('WARNING: the openings of the cowling are not correct')
    doc.Skin.Shape = skin

    stubs = Part.makeCompound([Part.makeCylinder(0.5*SCALE*d, (vec(q) - vec(p)).Length, vec(p), vec(q) - vec(p)).cut(
                               Part.makeCylinder(0.5*SCALE*di, (vec(q) - vec(p)).Length, vec(p), vec(q) - vec(p)))
                               for p, q, d, di in STUBS])
    shroud = mkShroud()
    shapes = [('NoseOpenings', inside, dark), ('ExhaustStubs_r', stubs, metal), ('ExhaustShroud_r', shroud, metal),
              ('AirOutlet_r', slope, paint), ('AirOutletGap_r', step, dark), ('GunTrough', trough, paint), ('Gun', gun, dark)]
    if MIRROR:
        shapes += [('ExhaustStubs_l', mir(stubs), metal), ('ExhaustShroud_l', mir(shroud), metal),
                   ('AirOutlet_l', mir(slope), paint), ('AirOutletGap_l', mir(step), dark)]
    for name, (sects, cavity) in PIPES.items():
        shapes.append((name, ovalLoft(sects).cut(ovalLoft(cavity)), paint))
    body, cavity, w, wall = BELLY
    box = lambda pnts, b: sideFace(pnts, -b).extrude(App.Vector(0, SCALE*2*b, 0))
    shapes.append(('AirIntake', box(body, w).cut(box(cavity, w - wall)), paint))

    grp = doc.addObject('App::DocumentObjectGroup', 'Cowling')
    for name, shape, color in shapes:
        obj = doc.addObject('Part::Feature', name)
        obj.Shape = shape
        grp.addObject(obj)
        if App.GuiUp:
            obj.ViewObject.ShapeColor = color
    doc.recompute()
    print('cowling with %d parts created' % len(shapes))


addEngine()
'''


def arc(y, z, r, a0, a1, n=9):
    a = np.radians(np.linspace(a0, a1, n))
    return [(y + r*np.cos(b), z + r*np.sin(b)) for b in a]


def openings():
    # outlines in the front view, seen from behind (y to the right)
    w, z0, z1, r = INTAKE
    intake = (arc(w - r, z1 - r, r, 90, 0) + arc(w - r, z0 + r, r, 0, -90) +
              arc(-w + r, z0 + r, r, -90, -180) + arc(-w + r, z1 - r, r, 180, 90))
    (y1, z1), (y2, z2), r = SLOT
    a = np.degrees(np.arctan2(z2 - z1, y2 - y1))
    slot = arc(y1, z1, r, a + 90, a + 270) + arc(y2, z2, r, a - 90, a + 90)
    return [intake, slot, [(-y, z) for y, z in slot]]


def outlet(skin, n=17, m=7):
    """ outline (x, z), slope and step behind the cowling as rows of points """
    skinY = lambda x, z: skin.skinY(x/MM_UNIT, z/MM_UNIT)*MM_UNIT
    p = np.array(OUTLET)
    # closer together at the ends, where the outline is round
    zs = 0.5*(p[0, 1] + p[-1, 1]) + 0.5*(p[0, 1] - p[-1, 1])*np.cos(np.linspace(0, np.pi, n))
    xs = PchipInterpolator(p[::-1, 1], p[::-1, 0])(zs)
    depth = OUTLET_DEPTH*np.sqrt(np.clip((xs - OUTLET_X)/(xs.max() - OUTLET_X), 0, 1))
    slope, step = [], []
    for z, x, d in zip(zs[1:-1], xs[1:-1], depth[1:-1]):
      a, b = skinY(OUTLET_X, z), skinY(x, z)
      slope.append([(OUTLET_X + (x - OUTLET_X)*t, a - d + (b - a + d)*t, z) for t in np.linspace(0, 1, m)])
      step.append([(OUTLET_X, a - d*t, z) for t in np.linspace(0, 1, 4)])
    return [(x, z) for x, z in zip(xs[1:-1], zs[1:-1])] + [(OUTLET_X, zs[-2]), (OUTLET_X, zs[1])], slope, step


def pipes(skin):
    """ intakes and scoops: name: (sections, sections of the cavity) """
    skinY = lambda x, z: skin.skinY(x/MM_UNIT, z/MM_UNIT)*MM_UNIT
    res = {}
    for name, (x, z0, z1) in CARB.items():
      side, up = (1 if 'r'==name else -1), np.sign(z1 - z0)
      a, b = CARB_SIZE
      y = lambda x, z, d: side*(skinY(x, z) + d)
      dz = abs(z1 - z0)
      # straight at first, then bent towards the skin
      line = [(x, z0, CARB_GAP, (1, 0, 0), a, b), (x + 40, z0, CARB_GAP, (1, 0, 0), a, b),
              (x + 75, z0 + up*0.25*dz, CARB_GAP - 2, (0.75, 0, 0.66*up), a, b*0.95),
              (x + 98, z0 + up*0.68*dz, CARB_GAP - 12, (0.35, -0.35*side, 0.87*up), a, b*0.85),
              (x + 103, z0 + up*dz, -a - 8, (0.1, -0.8*side, 0.6*up), a, b*0.75)]
      sects = [((px, y(px, pz, d), pz), n, (0, 1, 0), pa, pb) for px, pz, d, n, pa, pb in line]
      k = WALL*0.7
      cavity = [((px + dx, sects[0][0][1], z0), (1, 0, 0), (0, 1, 0), a - k, b - k) for px, dx in ((x, -2), (x, 38))]
      res[f'CarburetorIntake_{name}'] = sects, cavity

    # scoop below the fuselage: flat half ellipse, its middle lies on the skin
    x0, x1, yM, w, h = SCOOP_LOW
    zS = lambda px: getZ('zl', px/MM_UNIT)*MM_UNIT + lowSide(skin, px, yM)
    sect = lambda px, f, k=0.0: ((px, yM, zS(px) + 4), (1, 0, 0), (0, 1, 0), w*f - k, h*f + 4 - k)
    res['ScoopLow'] = ([sect(x0 + (x1 - x0)*t, f) for t, f in ((0, 1), (0.35, 0.86), (0.7, 0.55), (1, 0.2))],
                       [((x0 - 2,) + sect(x0, 1)[0][1:],) + sect(x0, 1, WALL*0.7)[1:], sect(x0 + 45, 0.95, WALL*0.7)])

    # scoop on the cowling: circles that sink into the skin
    x0, x1, yM, r0, r1, h = SCOOP_TOP
    def circle(t, k=0.0, dx=0.0):
      px = x0 + (x1 - x0)*t
      z = skinZ(skin, px, abs(yM))
      # normal of the skin in the plane x = const
      d = np.array([-(skinZ(skin, px, abs(yM) + 5) - skinZ(skin, px, abs(yM) - 5))/10, 1.0])
      d /= np.linalg.norm(d)
      r = r0 + (r1 - r0)*t**1.5
      s = h*(1 - t**1.5) - 3*t - r           # distance of the center from the skin
      return ((px + dx, np.sign(yM)*(abs(yM) + s*d[0]), z + s*d[1]), (1, 0, 0), (0, 1, 0), r - k, r - k)
    res['ScoopCowling'] = [circle(t) for t in (0, 0.35, 0.7, 1)], [circle(0, WALL*0.7, -2), circle(0.35, WALL*0.7)]
    return res


def lowSide(skin, x, y):
    # height of the lower side of the skin at y above the one at the center line
    p = skin.front.section(x/MM_UNIT)*MM_UNIT
    j = int(np.argmax(p[:, 0]))
    return float(np.interp(y, p[:j+1, 0], p[:j+1, 1]) - p[0, 1])


def engineCode(skin):
    # the part of the macro that cuts the openings and creates the parts of the cowling
    num = lambda v: '%.7g' % (v/MM_UNIT)
    pnt = lambda p: '(' + ', '.join(num(c) for c in p) + ')'
    row = lambda ps: '[' + ', '.join(pnt(p) for p in ps) + ']'
    skinY = lambda x, z: skin.skinY(x/MM_UNIT, z/MM_UNIT)*MM_UNIT
    vct = lambda v: '(' + ', '.join('%.6g' % c for c in v) + ')'
    sec = lambda ss: '[' + ', '.join(f'({pnt(p)}, {vct(n)}, {vct(r)}, {num(a)}, {num(b)})' for p, n, r, a, b in ss) + ']'
    stubs = [((x, skinY(x, z) - 25, z), (x, skinY(x, z) + SHROUD_GAP[0], z)) for x, z in STUBS]
    zM = np.mean([z for x, z in STUBS])
    shroud = [(x, skinY(x, zM) + SHROUD_GAP[0], skinY(x, zM) + SHROUD_GAP[1]) for x in np.linspace(SHROUD[0][0] - 2, SHROUD[5][0] + 2, 15)]
    x0, x1, z0, z1, w = BELLY
    zl = lambda x: getZ('zl', x/MM_UNIT)*MM_UNIT
    xs = np.linspace(x1, x0, 7)
    top = lowSide(skin, x0, w) + 3
    body = [(x0, z0), (x1 - 8, z1), (x1, z1 + 8)] + [(x, zl(x) + top) for x in xs]
    cavity = [(x0 - 2, z0 + WALL), (x1 - 40, z1 + WALL), (x1 - 40, zl(x1 - 40) - 2), (x0 - 2, zl(x0) - 2)]
    pipe = ''.join(f'  {n!r}: ({sec(s)},\n    {sec(c)}),\n' for n, (s, c) in pipes(skin).items())
    grid = lambda g: '[\n' + ''.join('    ' + row(r) + ',\n' for r in g) + ']'
    outl, slope, step = outlet(skin)
    x0, x1, yM, zB, r = TROUGH
    trough = [(yM + r, 2100.0)] + arc(yM, zB + r, r, 0, -180, 17) + [(yM - r, 2100.0)]
    xG, yG, zG, d, dM, l = GUN
    rep = {'@OUTLET@': f'{row(outl)}, {grid(slope)}, {grid(step)}',
           '@TROUGH@': f'({num(x0)}, {num(x1)}, {row(trough)})',
           '@GUN@': f'({pnt((xG, yG, zG))}, {pnt((x1, yG, zG))}, {num(d)}, {num(dM)}, {num(l)})',
           '@OPENINGS@': '[' + ',\n    '.join(row(o) for o in openings()) + ']', '@OPENINGX@': pnt(NOSE_X), '@DEPTH@': num(DEPTH),
           '@STUBS@': '[' + ', '.join(f'({pnt(p)}, {pnt(q)}, {num(STUB_D[0])}, {num(STUB_D[1])})' for p, q in stubs) + ']',
           '@SHROUDY@': row(shroud), '@SHROUD@': row(SHROUD), '@PIPES@': pipe,
           '@BELLY@': f'({row(body)},\n    {row(cavity)}, {num(w)}, {num(WALL)})'}
    txt = ENGINE
    for key, val in rep.items():
      txt = txt.replace(key, val)
    return txt
