# -*- coding: utf-8 -*-
"""
Landing gear of the Arado Ar 76: bent legs with their fairings at the fuselage, main
wheels with wheel pants, tail wheel with its strut and fairing.

All numbers are in mm of the real aircraft, measured in the side, front and bottom views
of the plan: x from the spinner tip aft, y from the center line to the side, z with the
thrust line at 1500. The aircraft was also flown without wheel pants, they are objects of
their own and can be hidden.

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
from Ar76Skin import getZ

# leg: x of its leading edge, y, z of the middle at the fuselage fairing, at the bend and at its end
LEG = [(1673.0, 441.0, 802.0), (1665.0, 672.0, 462.0), (1654.0, 718.0, -45.0)]
LEG_CHORD, LEG_THICK = 222.0, 75.0
# fairing between leg and fuselage: distance from the upper end of the leg, chord, thickness.
# The last sections are inside of the fuselage
FAIRING = [(0.0, 230.0, 82.0), (90.0, 262.0, 100.0), (175.0, 330.0, 138.0), (270.0, 440.0, 190.0)]

# wheel: x, y, z of the center, radius, width, radius of the rim
WHEEL = (1765.0, 840.0, 2.0, 261.0, 134.0, 168.0)
TAIL_WHEEL = (6325.0, 0.0, 991.0, 77.0, 70.0, 42.0)

# wheel pants: upper and lower outline in the side view (x, z), half width (x, y). The lower side is
# cut off along PANTS_CUT, the outline below it only gives the shape of the sections
PANTS_TOP = [(1413, 104), (1426, 166), (1461, 231), (1537, 280), (1637, 310), (1768, 320), (1899, 304), (2039, 262), (2190, 199), (2301, 144), (2371, 108), (2394, 86)]
PANTS_BOTTOM = [(1413, 104), (1426, 50), (1456, -10), (1516, -85), (1637, -154), (1765, -166), (1889, -136), (1999, -67), (2090, -20), (2190, 10), (2301, 40), (2371, 65), (2394, 86)]
PANTS_WIDTH = [(1413, 0), (1426, 45), (1449, 68), (1479, 85), (1570, 113), (1731, 129), (1821, 127), (2032, 104), (2113, 86), (2233, 58), (2334, 34), (2379, 21), (2396, 0)]
PANTS_CUT = [(1386, -23), (1486, -33), (1637, -47), (1765, -53), (1889, -46), (2039, -25), (2090, -16)]
WELL = 8.0                       # gap between wheel and wheel pants

# fairing of the tail wheel like the wheel pants, its strut: x, diameter, and collar: diameter, height
TAIL_TOP = [(6160, 1023), (6166, 1049), (6182, 1074), (6223, 1101), (6276, 1116), (6330, 1119), (6397, 1115), (6477, 1101), (6561, 1081), (6575, 1072), (6578, 1061)]
TAIL_BOTTOM = [(6160, 1023), (6166, 999), (6182, 967), (6216, 927), (6256, 900), (6323, 890), (6400, 912), (6477, 967), (6561, 1031), (6575, 1049), (6578, 1061)]
TAIL_WIDTH = [(6160, 0), (6166, 15), (6177, 24), (6203, 36), (6243, 44), (6323, 49), (6424, 44), (6491, 34), (6561, 19), (6573, 13), (6578, 0)]
TAIL_CUT = [(6156, 1013), (6166, 999), (6182, 977), (6216, 955), (6256, 944), (6330, 946), (6400, 962), (6477, 993), (6561, 1037), (6568, 1040)]
TAIL_WELL = 5.0
TAIL_STRUT = (6190.0, 27.0, 44.0, 22.0)


def bySide(tab):
    # Interpolation of an outline that is rounded at both ends. The parameter is an angle:
    # x = middle - half length*cos(angle)
    p = np.array(tab)
    x0, x1 = p[0, 0], p[-1, 0]
    return PchipInterpolator(np.arccos(np.clip(1 - 2*(p[:, 0] - x0)/(x1 - x0), -1, 1)), p[:, 1])


def body(top, bottom, width, n=22, m=16):
    # sections of a streamlined body at right angles to x, n sections of 2*m points
    x0, x1 = top[0][0], top[-1][0]
    ft, fb, fw = bySide(top), bySide(bottom), bySide(width)
    z0, z1 = top[0][1], top[-1][1]
    sects = []
    for a in np.linspace(0.07, np.pi - 0.07, n):
      x = 0.5*(x0 + x1) - 0.5*(x1 - x0)*np.cos(a)
      zM = z0 + (z1 - z0)*(x - x0)/(x1 - x0)
      # upper and lower half of an ellipse with the widest point at the height zM
      b = np.linspace(0, 2*np.pi, 2*m, endpoint=False)
      h = np.where(np.sin(b) >= 0, float(ft(a)) - zM, zM - float(fb(a)))
      sects.append([(x, float(fw(a))*np.cos(c), zM + hh*np.sin(c)) for c, hh in zip(b, h)])
    return sects


GEAR = '''

import math

# landing gear, right side. Points and sections (x, y, z), section of a leg: point, normal of
# its plane, chord, thickness
LEG = @LEG@
LEG_FAIRING = @FAIRING@
# wheels: center, radius, width, radius of the rim
WHEEL, TAIL_WHEEL = @WHEEL@, @TAILWHEEL@
# streamlined bodies: sections, y of the center plane, gap around the wheel,
# lower edge in the side view (x, z)
PANTS = (@PANTS@)
TAIL_FAIRING = (@TAILBODY@)
TAIL_STRUT = @TAILSTRUT@      # lower and upper end, diameter, collar: diameter, height


def legSection(p, n, chord, thk):
    # streamlined section around p in the plane with the normal n, chord in the direction of flight
    p, n = vec(p), App.Vector(*n).normalize()
    a = App.Vector(1, 0, 0) - n*n.x
    a.normalize()
    b = n.cross(a)
    f = [0, 0.0125, 0.05, 0.12, 0.22, 0.35, 0.5, 0.65, 0.8, 0.92, 1]
    h = [5*thk*(0.2969*x**0.5 - 0.1260*x - 0.3516*x**2 + 0.2843*x**3 - 0.1036*x**4) for x in f]
    pnt = lambda x, y: p + a*(SCALE*chord*(x - 0.4)) + b*(SCALE*y)
    crv = Part.BSplineCurve()
    crv.interpolate([pnt(x, y) for x, y in zip(f[::-1], h[::-1])] + [pnt(x, -y) for x, y in zip(f[1:], h[1:])])
    return Part.Wire(crv.toShape())


def positive(s):
    if s.Volume < 0:
        s.reverse()
    return s


def disk(center, r, width):
    # cylinder with its axis along y
    x, y, z = center
    return Part.makeCylinder(SCALE*r, SCALE*width, vec((x, y - 0.5*width, z)), App.Vector(0, 1, 0))


def mkWheel(center, r, width, rim):
    # tire with an elliptic section and a disk as rim
    x, y, z = center
    rM, a, b = 0.5*(r + rim), 0.5*width, 0.5*(r - rim)*1.04
    crv = Part.BSplineCurve()
    crv.interpolate([vec((x, y + a*math.cos(t*math.pi/12), z + rM - 0.02*(r - rim) + b*math.sin(t*math.pi/12))) for t in range(24)], True)
    tire = positive(Part.Face(Part.Wire(crv.toShape())).revolve(vec(center), App.Vector(0, 1, 0), 360))
    return tire, disk(center, rim + 0.25*(r - rim), 0.62*width)


def mkBody(sects, y0, gap, edge, wheel):
    # cut off below the line edge. The opening has the shape of the wheel, enlarged by the gap
    center, r, width, rim = wheel
    wires = []
    for pnts in sects:
        crv = Part.BSplineCurve()
        crv.interpolate([vec((x, y0 + y, z)) for x, y, z in pnts], True)
        wires.append(Part.Wire(crv.toShape()))
    body = positive(Part.makeLoft(wires, True, False))
    v = [vec((x, y0 - 100, z)) for x, z in edge]
    v += [v[-1] - App.Vector(0, 0, SCALE*60), v[0] - App.Vector(0, 0, SCALE*60)]
    body = body.cut(Part.Face(Part.makePolygon(v + v[:1])).extrude(App.Vector(0, SCALE*200, 0)))
    for s in mkWheel(center, r + gap, width + 2*gap, rim):
        body = body.cut(s)
    return body


def addGear():
    doc = App.ActiveDocument
    grp = doc.addObject('App::DocumentObjectGroup', 'LandingGear')
    dark, metal, skin = (0.12, 0.12, 0.12), (0.6, 0.63, 0.68), (0.75, 0.78, 0.82)

    pants = mkBody(*PANTS, WHEEL)
    tire, rim = mkWheel(*WHEEL)
    right = [('Leg', positive(Part.makeLoft([legSection(*s) for s in LEG], True, True)), metal),
             ('LegFairing', positive(Part.makeLoft([legSection(*s) for s in LEG_FAIRING], True, False)), skin),
             ('Tire', tire, dark), ('Rim', rim, metal), ('WheelPants', pants, skin)]
    shapes = []
    for name, s, color in right:
        shapes.append((name + '_r', s, color))
        if MIRROR:
            shapes.append((name + '_l', s.mirror(App.Vector(0, 0, 0), App.Vector(0, 1, 0)), color))

    tire, rim = mkWheel(*TAIL_WHEEL)
    p, q, d, dC, hC = TAIL_STRUT
    strut = Part.makeCylinder(0.5*SCALE*d, SCALE*(q[2] - p[2]), vec(p)).fuse(
            Part.makeCylinder(0.5*SCALE*dC, SCALE*2*hC, vec((q[0], q[1], q[2] - 2*hC))))
    shapes += [('TailTire', tire, dark), ('TailRim', rim, metal), ('TailWheelStrut', strut, metal),
               ('TailWheelFairing', mkBody(*TAIL_FAIRING, TAIL_WHEEL), skin)]
    for name, s, color in shapes:
        obj = doc.addObject('Part::Feature', name)
        obj.Shape = s
        grp.addObject(obj)
        if App.GuiUp:
            obj.ViewObject.ShapeColor = color
    doc.recompute()
    print('landing gear with %d parts created' % len(grp.Group))


addGear()
'''


def gearCode(skin):
    # the part of the macro that creates the landing gear
    num = lambda v: '%.6g' % (v/MM_UNIT)
    pnt = lambda p: '(' + ', '.join(num(c) for c in p) + ')'
    row = lambda ps: '[' + ', '.join(pnt(p) for p in ps) + ']'
    unit = lambda v: v/np.linalg.norm(v)
    sec = lambda p, n, c, t: f'({pnt(p)}, ({n[0]:.6g}, {n[1]:.6g}, {n[2]:.6g}), {num(c)}, {num(t)})'

    # the sections are arranged around the point at 40 % of the chord
    p = [np.array(q) + [0.4*LEG_CHORD, 0, 0] for q in LEG]
    d1, d2 = unit(p[1] - p[0]), unit(p[2] - p[1])
    dM = unit(d1 + d2)
    leg = [sec(p[0], d1, LEG_CHORD, LEG_THICK), sec(p[1], dM, LEG_CHORD, LEG_THICK/(dM @ d1)), sec(p[2], d2, LEG_CHORD, LEG_THICK)]
    fairing = [sec(p[0] - d1*s, d1, c, t) for s, c, t in FAIRING]

    wheel = lambda w: f'({pnt(w[:3])}, {num(w[3])}, {num(w[4])}, {num(w[5])})'
    sects = lambda b: '[\n' + ''.join('    ' + row(s) + ',\n' for s in b) + ']'
    # upper end of the tail wheel strut at the lower side of the fuselage
    x, d, dC, hC = TAIL_STRUT
    zF = getZ('zl', x/MM_UNIT)*MM_UNIT
    strut = f'({pnt((x, 0, zF - 100))}, {pnt((x, 0, zF + 0.5*hC))}, {num(d)}, {num(dC)}, {num(hC)})'
    rep = {'@LEG@': '[' + ', '.join(leg) + ']', '@FAIRING@': '[' + ', '.join(fairing) + ']',
           '@WHEEL@': wheel(WHEEL), '@TAILWHEEL@': wheel(TAIL_WHEEL),
           '@PANTS@': sects(body(PANTS_TOP, PANTS_BOTTOM, PANTS_WIDTH)) + f', {num(WHEEL[1])}, {num(WELL)}, {row(PANTS_CUT)}',
           '@TAILBODY@': sects(body(TAIL_TOP, TAIL_BOTTOM, TAIL_WIDTH)) + f', 0, {num(TAIL_WELL)}, {row(TAIL_CUT)}', '@TAILSTRUT@': strut}
    txt = GEAR
    for key, val in rep.items():
      txt = txt.replace(key, val)
    return txt
