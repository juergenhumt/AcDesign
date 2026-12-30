# -*- coding: utf-8 -*-
"""
Inside of the Arado Ar 76: framework of steel tubes, firewall, formers behind the cockpit,
floor, seat with belts, instrument panel and controls.

The plan does not show any of this. Shapes and arrangement follow photos of the Ar 68 and of
models of it, sizes are typical ones of the time. The positions of the framework are guessed.
Known are only the points at which forces are led into it: the lower ends of the cabane
struts (CABANES in Ar76Complete), those of the lifting struts (LIFT) and the longeron that
the plan shows just below the doors.

All numbers are in mm: x from the spinner tip aft, y to the right side, z with the thrust
line at 1500.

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

from Ar76Cntr import MM_UNIT
from Ar76Details import skinZ
from Ar76Skin import getZ

# framework: x of the nodes of the upper and lower longerons. Nodes 1 to 3 are at the struts of
# the wing, 4 is below the instrument panel, 5 behind the seat, the last one at the sternpost
UPPER = [1838.0, 2277.0, 2786.0, 3088.0, 3862.0, 4420.0, 4980.0, 5540.0, 6100.0, 6740.0]
LOWER = [1812.0, 2360.0, 2949.0, 3180.0, 3862.0, 4420.0, 4980.0, 5540.0, 6100.0, 6740.0]
COCKPIT = 3                      # number of the bay with the seat (0 = first)
FORK = (3560.0, 0.42)            # node of the brace beside the seat: x, fraction of the height
Z_UPPER, Y_UPPER = 1609.0, 380.0          # height and largest half width of the upper longerons
# lower longeron: height above the lower side of the fuselage at x
LOW_ABOVE = [(1812.0, 190.0), (2949.0, 152.0), (3862.0, 112.0), (4980.0, 85.0), (6100.0, 55.0), (6740.0, 42.0)]
CLEAR = 38.0                     # distance of the tubes from the skin
D_LONG, D_POST, D_DIAG = 28.0, 22.0, 18.0          # diameters of longerons, posts and diagonals

FLOOR = (2660.0, 3560.0, 285.0, 1032.0)          # x from, x to, half width, z of the upper side
PEDALS = (2740.0, 165.0, 1125.0)          # x, half distance, z of the bar
PANEL_X = 3112.0
STICK = (3190.0, 1032.0, 1490.0)          # x and z of the pivot, z of the middle of the grip

# seat: x of the lower rear edge, z of the pan, width, depth, height of the back, inclination (degrees)
SEAT = (3645.0, 1190.0, 420.0, 395.0, 700.0, 11.0)

# instruments: y, z, diameter, angle of the needle (degrees, 0 = upwards, clockwise)
DIALS = [(-128.0, 1795.0, 80.0, 215.0), (0.0, 1812.0, 92.0, 0.0), (128.0, 1795.0, 80.0, 130.0),
         (-215.0, 1690.0, 80.0, 180.0), (-108.0, 1692.0, 80.0, 0.0), (0.0, 1692.0, 80.0, 270.0),
         (108.0, 1692.0, 80.0, 180.0), (200.0, 1722.0, 58.0, 220.0), (268.0, 1722.0, 58.0, 320.0),
         (200.0, 1654.0, 58.0, 240.0), (268.0, 1654.0, 58.0, 150.0), (-45.0, 1500.0, 60.0, 90.0)]


INTERIOR = '''

# inside: tubes (start, end, diameter)
FRAMEWORK = @FRAMEWORK@
# outlines in planes x = const (x, thickness, outer (y, z), inner (y, z) or None)
FORMERS = @FORMERS@
FIREWALL = @FIREWALL@
PANEL = @PANEL@
# x of the rear side of the panel, instruments (y, z, diameter, angle of the needle)
PANEL_X, DIALS = @DIALS@
FLOOR = @FLOOR@      # x from, x to, half width, z
PEDALS = @PEDALS@      # x, half distance, z of the bar, z of the floor
STICK = @STICK@      # x, z of the pivot, z of the grip
SEAT = @SEAT@      # x, z, width, depth, height, x of the upper end
SIDE_Y = @SIDEY@      # half width inside of the framework beside the pilot
MM = @MM@      # 1 mm of the real aircraft


def rod(p, q, d):
    a, b = vec(p), vec(q)
    return Part.makeCylinder(0.5*SCALE*d, (b - a).Length, a, b - a)


def block(x0, x1, y0, y1, z0, z1):
    return Part.makeBox(SCALE*(x1 - x0), SCALE*(y1 - y0), SCALE*(z1 - z0), vec((x0, y0, z0)))


def ring(p, r, d, axis):
    return Part.makeTorus(SCALE*r, 0.5*SCALE*d, vec(p), App.Vector(*axis))


def ball(p, d):
    return Part.makeSphere(0.5*SCALE*d, vec(p))


def sheet(x, thk, outer, inner=None):
    # plate in the plane x = const
    face = lambda pnts: Part.Face(Part.makePolygon([vec((x, y, z)) for y, z in pnts + pnts[:1]]))
    f = face(outer)
    if inner:
        f = f.cut(face(inner))
    return f.extrude(App.Vector(SCALE*thk, 0, 0))


def mkSeat():
    # returns the seat and its belts
    x, z, w, d, h, xT = SEAT
    # plan view of the bucket: back and sides with round corners
    def outline(t):
        r, a = 105*MM - t, [k*math.pi/12 for k in range(7)]
        yB, xB = 0.5*w - t, x - t
        right = [(xB - r + r*math.cos(b), yB - r + r*math.sin(b)) for b in a]
        return right + [(x - d, yB), (x - d, -yB)] + [(p, -q) for p, q in right[::-1]]
    face = lambda pnts: Part.Face(Part.makePolygon([vec((p, q, z)) for p, q in pnts + pnts[:1]]))
    t = 5*MM
    slope = App.Vector(SCALE*(xT - x), 0, SCALE*h)
    shell = face(outline(0)).extrude(slope).cut(face(outline(t)).extrude(slope*1.01))
    # sides: high at the back, low in front
    side = [(-d - 10*MM, -10*MM), (-d - 10*MM, 65*MM), (-0.78*d, 85*MM), (-0.55*d, 135*MM), (-0.33*d, 225*MM), (-0.17*d, 360*MM),
            (-0.04*d, 520*MM), (0.12*d, h + 10*MM), (0.8*d, h + 10*MM), (0.8*d, -10*MM)]
    v = [vec((x + a, -w, z + b)) for a, b in side]
    keep = Part.Face(Part.makePolygon(v + v[:1])).extrude(App.Vector(0, SCALE*2*w, 0))
    # rounded upper end of the back
    top = [(0.5*w*math.cos(k*math.pi/16), z + 0.62*h + 0.38*h*math.sin(k*math.pi/16)) for k in range(17)]
    arch = sheet(x - 2*d, 4*d, [(-0.5*w, z - t), (0.5*w, z - t)] + top)
    seat = shell.common(keep).common(arch).fuse(face(outline(0)).extrude(App.Vector(0, 0, SCALE*t)))
    zS = z + 0.84*h
    seat = seat.cut(block(x - d, x + d, -50*MM, 50*MM, zS, zS + 38*MM))
    # shoulder belts from the opening in the back to the pan, lap belts
    xB = lambda q: x - t - 4*MM + (xT - x)*(q - z)/h
    belts = []
    for s in (-1, 1):
        for (z0, y0), (z1, y1) in (((zS, 26*MM), (z + 0.45*h, 55*MM)), ((z + 0.45*h, 55*MM), (z + 0.05*h, 95*MM))):
            b = 21*MM
            q = [vec((xB(zz), s*yy + e, zz)) for zz, yy, e in ((z0, y0, -b), (z0, y0, b), (z1, y1, b), (z1, y1, -b))]
            belts.append(Part.Face(Part.makePolygon(q + q[:1])).extrude(App.Vector(-SCALE*3*MM, 0, 0)))
        belts.append(block(x - 0.45*d, x - 0.45*d + 42*MM, min(s*30*MM, s*(0.5*w - 8*MM)), max(s*30*MM, s*(0.5*w - 8*MM)), z + t, z + t + 3*MM))
    return seat, Part.makeCompound(belts)


def mkDials():
    # instruments and their needles
    rings, needles = [], []
    ax = App.Vector(1, 0, 0)
    for y, z, d, a in DIALS:
        p = vec((PANEL_X, y, z))
        body = Part.makeCylinder(0.5*SCALE*d, SCALE*10*MM, p, ax)
        rings.append(body.cut(Part.makeCylinder(0.43*SCALE*d, SCALE*5*MM, p + ax*(SCALE*6*MM), ax)))
        # seen by the pilot, who looks forward: y to the right
        c, s = math.cos(math.radians(a)), math.sin(math.radians(a))
        q = [vec((PANEL_X + 7*MM, y + r*s + e*c, z + r*c - e*s)) for r, e in ((-0.08*d, -0.02*d), (-0.08*d, 0.02*d), (0.36*d, 0.008*d), (0.36*d, -0.008*d))]
        needles.append(Part.Face(Part.makePolygon(q + q[:1])).extrude(ax*(SCALE*1.5*MM)))
        for k in range(8):
            b = k*math.pi/4
            q = [vec((PANEL_X + 6*MM, y + r*math.sin(b) + e*math.cos(b), z + r*math.cos(b) - e*math.sin(b)))
                 for r, e in ((0.33*d, -0.012*d), (0.33*d, 0.012*d), (0.41*d, 0.012*d), (0.41*d, -0.012*d))]
            needles.append(Part.Face(Part.makePolygon(q + q[:1])).extrude(ax*(SCALE*1.0*MM)))
    return Part.makeCompound(rings), Part.makeCompound(needles)


def addInterior():
    doc = App.ActiveDocument
    green, dark, metal = (0.50, 0.53, 0.46), (0.10, 0.10, 0.11), (0.62, 0.64, 0.66)
    comp = Part.makeCompound
    parts = [('Framework', comp([rod(*t) for t in FRAMEWORK]), green),
             ('Formers', comp([sheet(*f) for f in FORMERS]), (0.72, 0.62, 0.45)), ('Firewall', sheet(*FIREWALL), metal)]

    x0, x1, w, z = FLOOR
    floor = []
    for s in (-1, 1):
        y0, y1 = sorted((s*8*MM, s*w))
        floor.append(block(x0, x1, y0, y1, z - 10*MM, z))
        n = 7
        floor += [block(x0 + 20*MM, x1 - 20*MM, y0 + (y1 - y0)*(k + 0.5)/n - 9*MM, y0 + (y1 - y0)*(k + 0.5)/n + 9*MM, z, z + 5*MM) for k in range(n)]
    parts.append(('CockpitFloor', comp(floor), green))

    seat, belts = mkSeat()
    parts += [('Seat', seat, green), ('SeatBelts', belts, (0.78, 0.70, 0.50))]
    rings, needles = mkDials()
    parts += [('InstrumentPanel', sheet(*PANEL), green), ('Instruments', rings, dark), ('Needles', needles, (0.95, 0.95, 0.92))]

    # control stick with a ring as grip
    x, zP, zG = STICK
    r = 62*MM
    stick = comp([ball((x, 0, zP + 25*MM), 60*MM), rod((x, 0, zP + 20*MM), (x + 25*MM, 0, zG - r), 34*MM), ring((x + 25*MM, 0, zG), r, 26*MM, (1, 0, 0)),
                  rod((x + 25*MM, 0, zG - r), (x + 25*MM, 0, zG - r - 45*MM), 48*MM)])
    # rudder pedals: bar on a post, plates with straps
    xP, yP, zB, zF = PEDALS
    pedals = [rod((xP, -yP, zB), (xP, yP, zB), 26*MM)]
    for s in (-1, 1):
        plate = block(xP - 4*MM, xP + 4*MM, s*yP - 45*MM, s*yP + 45*MM, zB - 55*MM, zB + 95*MM)
        plate.rotate(vec((xP, s*yP, zB)), App.Vector(0, 1, 0), -20)
        strap = ring((xP + 22*MM, s*yP, zB + 55*MM), 44*MM, 7*MM, (0.35, 0, 1))
        pedals += [plate, strap]
    post = rod((xP, 0, zF), (xP, 0, zB + 16*MM), 44*MM)
    # throttle on the left side, with two levers
    y = -SIDE_Y
    throttle = [block(3300*MM, 3440*MM, y, y + 38*MM, 1530*MM, 1625*MM)]
    knobs = []
    for k, e in ((0, 10*MM), (1, 28*MM)):
        a, b = (3370*MM, y + e, 1600*MM), ((3330 + 45*k)*MM, y + e + 8*MM, 1705*MM)
        throttle.append(rod(a, b, 9*MM))
        knobs.append(ball(b, 28*MM))
    # trim wheel on the left side
    wheel = [ring((3440*MM, y + 30*MM, 1335*MM), 78*MM, 16*MM, (0, 1, 0)), rod((3440*MM, y - 10*MM, 1335*MM), (3440*MM, y + 38*MM, 1335*MM), 30*MM)]
    wheel += [rod((3440*MM, y + 30*MM, 1335*MM), ((3440 + 78*math.cos(b))*MM, y + 30*MM, (1335 + 78*math.sin(b))*MM), 9*MM) for b in (0.5, 2.6, 4.7)]
    # switches on the right side and oxygen bottles below them
    y = SIDE_Y
    box = [block(3290*MM, 3480*MM, y - 28*MM, y, 1440*MM, 1575*MM)]
    switches = [block((3308 + 27*k)*MM, (3320 + 27*k)*MM, y - 38*MM, y - 28*MM, zz*MM, (zz + 24)*MM) for k in range(6) for zz in (1465, 1525)]
    bottles = []
    for k in range(3):
        p, q = ((3362 + 76*k)*MM, y - 48*MM, 1130*MM), ((3362 + 76*k)*MM, y - 48*MM, 1330*MM)
        bottles += [rod(p, q, 72*MM), ball(p, 72*MM), ball(q, 72*MM), rod(q, (q[0], q[1], q[2] + 65*MM), 20*MM)]
    parts += [('ControlStick', stick, dark), ('RudderPedals', comp(pedals), green), ('PedalPost', post, green),
              ('Throttle', comp(throttle), metal), ('ThrottleKnobs', comp(knobs), (0.9, 0.75, 0.1)), ('TrimWheel', comp(wheel), dark),
              ('SwitchPanel', comp(box), dark), ('Switches', comp(switches), (0.9, 0.88, 0.8)), ('OxygenBottles', comp(bottles), (0.15, 0.35, 0.6))]

    grp = doc.addObject('App::DocumentObjectGroup', 'Interior')
    for name, shape, color in parts:
        obj = doc.addObject('Part::Feature', name)
        obj.Shape = shape
        grp.addObject(obj)
        if App.GuiUp:
            obj.ViewObject.ShapeColor = color
    # stick and pedals follow the control surfaces: backwards for elevator up, to the right for the
    # right aileron up, right pedal forward for rudder to the right
    turn(doc.RudderPedals, vec((xP, 0, zB)), (0, 0, 1), 0.7*RUDDER_ANGLE, 'RUDDER_ANGLE', 90)
    rot = App.Rotation(App.Vector(0, 1, 0), 0.33*ELEVATOR_ANGLE).multiply(App.Rotation(App.Vector(1, 0, 0), -0.7*AILERON_ANGLE))
    doc.ControlStick.Placement = App.Placement(App.Vector(0, 0, 0), rot, vec((x, 0, zP + 25*MM)))
    doc.recompute()
    print('interior with %d parts created' % len(parts))


addInterior()
'''


class Frame:
    """ nodes of the framework, right side """

    def __init__(self, skin):
      self.skin = skin

    def skinY(self, x, z):
      # half breadth of the fuselage, also behind the step at the tailplane
      sk, u = self.skin, MM_UNIT
      part = sk.front if x/u <= sk.x6 else sk.body if x/u <= sk.xStep else sk.tail
      p = part.section(x/u)*u
      return float(np.interp(z, p[:, 1], p[:, 0]))

    def upper(self, x):
      return np.array([x, min(Y_UPPER, self.skinY(x, Z_UPPER) - CLEAR), Z_UPPER])

    def lower(self, x):
      z = getZ('zl', x/MM_UNIT)*MM_UNIT + np.interp(x, *zip(*LOW_ABOVE))
      return np.array([x, self.skinY(x, z) - CLEAR, z])

    def tubes(self):
      up, lo = [self.upper(x) for x in UPPER], [self.lower(x) for x in LOWER]
      mir = lambda p: p*[1, -1, 1]
      side, cross = [], []
      n = len(up)
      for line in (up, lo):
        side += [(p, q, D_LONG) for p, q in zip(line[:-1], line[1:])]
      side += [(p, q, D_POST) for p, q in zip(up, lo)]
      for i in range(n - 1):
        if i == COCKPIT:
          # forked brace beside the seat, so that the space above it stays free
          xF, f = FORK
          a, b = self.upper(xF), self.lower(xF)
          fork = b + (a - b)*f
          side += [(p, fork, D_DIAG) for p in (up[i+1], lo[i], lo[i+1])]
        elif i < COCKPIT:
          side.append((lo[i], up[i+1], D_DIAG))
        else:
          side.append((up[i], lo[i+1], D_DIAG))
      for i in range(n):
        cross += [(p, mir(p), D_POST) for p in (up[i], lo[i])]
      # diagonals above and below behind the cockpit, in front of it only below
      for i in range(n - 1):
        a, b = (i, i + 1) if i % 2 else (i + 1, i)
        cross.append((lo[a], mir(lo[b]), D_DIAG))
        if i > COCKPIT:
          cross.append((up[a], mir(up[b]), D_DIAG))
      # tubes below the seat
      for x in (SEAT[0] - 0.85*SEAT[3], SEAT[0] - 0.2*SEAT[3]):
        z = SEAT[1] - 0.5*D_POST
        y = self.skinY(x, z) - CLEAR
        cross.append((np.array([x, y, z]), np.array([x, -y, z]), D_POST))
      return side + [(mir(p), mir(q), d) for p, q, d in side] + cross

    def outline(self, x, inset):
      # closed outline inside of the skin in the plane x = const as (y, z)
      sk, u = self.skin, MM_UNIT
      if x/u <= sk.x6:
        p = sk.front.section(x/u)*u
      elif x/u <= sk.xStep:
        p = np.vstack([sk.body.section(x/u), sk.deck.section(x/u)[1:]])*u
      else:
        p = np.vstack([sk.tail.section(x/u), sk.top.section(x/u)[1:]])*u
      p[[0, -1], 0] = 0
      full = np.vstack([p, p[-2:0:-1]*[-1, 1]])
      # moved inwards at right angles to the outline
      d = np.roll(full, -1, axis=0) - np.roll(full, 1, axis=0)
      d /= np.linalg.norm(d, axis=1)[:, None]
      q = full + inset*np.c_[-d[:, 1], d[:, 0]]
      if inset > 0:
        # without the loops that arise in corners: points that are too close to the outline
        fine = np.vstack([a + (b - a)*np.linspace(0, 1, 8, endpoint=False)[:, None] for a, b in zip(full, np.roll(full, -1, axis=0))])
        q = np.array([v for v in q if np.hypot(*(fine - v).T).min() > 0.97*inset])
      return [tuple(v) for v in q]


def interiorCode(skin):
    # the part of the macro that creates the inside
    num = lambda v: '%.7g' % (v/MM_UNIT)
    pnt = lambda p: '(' + ', '.join(num(c) for c in p) + ')'
    row = lambda ps: '[' + ', '.join(pnt(p) for p in ps) + ']'
    fr = Frame(skin)
    tubes = '[\n' + ''.join(f'  ({pnt(p)}, {pnt(q)}, {num(d)}),\n' for p, q, d in fr.tubes()) + ']'
    # formers: at the nodes behind the cockpit
    formers = '[\n' + ''.join(f'  ({num(x)}, {num(10.0)}, {row(fr.outline(x, 3.0))},\n   {row(fr.outline(x, 27.0))}),\n'
                              for x in [q + 14 for q in UPPER[COCKPIT+1:-1]]) + ']'
    # firewall behind the cowling, inside of the step at the air outlet
    xW = 1792.0
    wall = [(y*0.86, 1330 + (z - 1330)*0.88) for y, z in fr.outline(xW, 0.0)]
    # instrument panel: below the skin, with a narrow lower part
    zM, zL, yM, yL = 1580.0, 1440.0, 330.0, 105.0
    top = [(y, skinZ(skin, PANEL_X, abs(y)) - 14) for y in np.linspace(yM, -yM, 25)]
    # not wider than the skin allows
    top = [(np.sign(y)*min(abs(y), fr.skinY(PANEL_X, z) - 14), z) for y, z in top]
    panel = top + [(-yM, zM), (-yL, zM), (-yL, zL), (yL, zL), (yL, zM), (yM, zM)]
    x, z, w, d, h, a = SEAT
    ySide = min(fr.skinY(q, z1) for q in (3290.0, 3560.0) for z1 in (1500.0, Z_UPPER)) - CLEAR - 0.5*D_LONG - 2
    rep = {'@FRAMEWORK@': tubes, '@FORMERS@': formers, '@FIREWALL@': f'({num(xW)}, {num(4.0)}, {row(wall)})',
           '@PANEL@': f'({num(PANEL_X - 4)}, {num(4.0)}, {row(panel)})',
           '@DIALS@': f'{num(PANEL_X)}, [' + ', '.join(f'({num(y)}, {num(z)}, {num(dd)}, {b:g})' for y, z, dd, b in DIALS) + ']',
           '@FLOOR@': pnt(FLOOR), '@PEDALS@': pnt((*PEDALS, FLOOR[3])), '@STICK@': pnt(STICK),
           '@SEAT@': pnt((x, z, w, d, h, x + h*np.tan(np.radians(a)))), '@SIDEY@': num(ySide), '@MM@': '%.12g' % (1/MM_UNIT)}
    txt = INTERIOR
    for key, val in rep.items():
      txt = txt.replace(key, val)
    return txt
