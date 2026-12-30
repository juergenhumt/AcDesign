# -*- coding: utf-8 -*-
"""
Tail surfaces of the Arado Ar 76: fin, rudder, stabilizer and elevator as solids.

The outlines are the contours zf, zr, ts and te of Ar76.csv. The section is a symmetric
NACA four-digit one over the whole chord, i.e. of fin and rudder together, divided at the
hinge line. The tips of rudder and elevator in front of which there is no fin or
stabilizer (horn balance) have a section of their own and are rounded: the thickness
decreases like an ellipse, as the front view of the plan shows it for the rudder.

Rudder and elevator are turned around their hinge lines by the angles at the top of the
macro. Their front edges are rounded around the hinge line, so that they can move.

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

from Ar76Skin import cntrPnts, elemPnts, getZ        # also adds the directory of the shared modules
from AcCntr import AcCntr

T_FIN = 10.7           # thickness of the fin, front view of the plan
H_ROUND = 42.6         # height of the part at the top in which it decreases
T_STAB = 10.8          # thickness of the stabilizer, side view of the plan
T_EDGE = 0.7           # smallest thickness, trailing edges and trim tab
YC = 620.0             # center line of the top view
N = 21                 # points of a section on each side


class Outline:
    # outline with x and the ordinate s (z or distance from the center line)

    def __init__(self, cName, s0=0.0):
      self.p = cntrPnts(cName) - [0, s0]
      # end points of the elements and points on the arcs
      self.breaks = []
      for cS in AcCntr.cntData[cName][1:]:
        n = max(int(cS['fhi']/8), 1) if 'cr'==cS['sTyp'] else 1
        self.breaks += list(elemPnts(cS, n+1)[:, 1] - s0)
      # longest straight edge that is neither along x nor at right angles to it
      ends = [(np.array(cS['vSv']) - [0, s0], np.array(cS['vEv']) - [0, s0]) for cS in AcCntr.cntData[cName][1:]]
      self.edge = max((e for e in ends if min(abs(e[1] - e[0])) > 1), key=lambda e: np.hypot(*(e[1] - e[0])))

    def cross(self, s):
      # smallest and largest x at the ordinate s
      a, b = self.p[:-1], self.p[1:]
      j = np.nonzero((np.minimum(a[:, 1], b[:, 1]) <= s) & (np.maximum(a[:, 1], b[:, 1]) >= s) & (a[:, 1] != b[:, 1]))[0]
      x = a[j, 0] + (b[j, 0] - a[j, 0])*(s - a[j, 1])/(b[j, 1] - a[j, 1])
      return x.min(), x.max()

    def line(self, s):
      # x of the straight edge, extended beyond its ends
      (x1, s1), (x2, s2) = self.edge
      return x1 + (x2 - x1)*(s - s1)/(s2 - s1)

    def stations(self, s1, s2):
      s = sorted([s1, s2] + [b for b in self.breaks if s1 + 0.3 < b < s2 - 0.3])
      return [b for i, b in enumerate(s) if 0==i or b - s[i-1] > 0.05]


def section(xF, xR, xL, xT, t):
    # Upper side of the section from xF to xR as (x, half thickness). The profile reaches
    # from xL to xT and has the thickness t
    x = xF + (xR - xF)*0.5*(1 - np.cos(np.linspace(0, np.pi, N)))
    f = np.clip((x - xL)/(xT - xL), 0, 1)
    y = 5*t*(0.2969*np.sqrt(f) - 0.1260*f - 0.3516*f**2 + 0.2843*f**3 - 0.1036*f**4)
    return np.c_[x, np.maximum(y, 0.5*T_EDGE)]


def movable(xF, r, xR, xL, xT, t):
    # section behind a hinge line at xF + r, the part in front of it is rounded. It lies inside
    # of a circle with the radius r around the hinge line, if the half thickness is not larger
    p = section(xF + r, xR, xL, xT, t)
    a = np.linspace(0, np.pi/2, 9)[:-1]
    nose = np.c_[xF + r*(1 - np.cos(a)), np.maximum(p[0, 1]*np.sin(a), 0.5*T_EDGE)]
    return np.vstack([nose, p])


def ellipse(t, f):
    return t*np.sqrt(np.clip(1 - np.clip(f, 0, 1)**2, 0, 1))


def tips(s1, s2, n=13):
    # stations of a rounded tip, closer together at its end
    return s1 + (s2 - s1)*np.sin(np.linspace(0, np.pi/2, n)*0.985)


def getTail(xStep):
    """
    returns the parts of each surface: (vertical, ruled, [(station, section), ..]), the height of the
    stabilizer and x of the hinge lines of rudder and elevator
    xStep is the station of the step in the fuselage in front of the stabilizer
    """
    fin, rud, stb, elv = Outline('zf'), Outline('zr'), Outline('ts', YC), Outline('te', YC)
    zD = getZ('zu', xStep, True)               # platform of the stabilizer
    parts = {}

    # fin and rudder. Below the turtle deck the fin ends inside of the fuselage
    xFin, xRud = fin.p[-1, 0], rud.p[0, 0]
    zTop, zHorn, zFin = rud.p[:, 1].max(), rud.p[0, 1], fin.p[:, 1].max()
    tFin = lambda z: ellipse(T_FIN, (z - zTop + H_ROUND)/H_ROUND)
    zs = fin.stations(max(zD + 0.5, fin.p[-1, 1]), zFin - 0.02)
    front = lambda z: fin.line(z) if z < fin.p[0, 1] else max(fin.line(z), fin.cross(z)[0])
    parts['Fin'] = [(True, True, [(z, section(front(z), xFin, fin.line(z), rud.line(z), tFin(z))) for z in zs])]

    zLow = [z for z in np.linspace(rud.p[:, 1].min(), zHorn, 2000) if rud.cross(z)[1] - xRud > 1.5][0]
    zs = rud.stations(zLow, zHorn)
    # radius of the front edge: largest half thickness at the hinge line
    rRud = max(section(xRud, rud.line(z), fin.line(z), rud.line(z), tFin(z))[0, 1] for z in zs)
    # at the lower end the sections must be longer than this radius
    depth = lambda z: rud.cross(z)[1] - xRud
    zLow = [z for z in np.linspace(zLow, zHorn, 2000) if depth(z) > 1.3*rRud][0]
    zs = rud.stations(zLow, zHorn)
    low = [(z, movable(xRud, rRud, rud.cross(z)[1], fin.line(z), rud.line(z), tFin(z))) for z in zs]
    horn = [(z, section(*rud.cross(max(z, zHorn + 0.02)), *rud.cross(max(z, zHorn + 0.02)), tFin(z))) for z in tips(zHorn, zTop)]
    parts['Rudder'] = [(True, True, low), (True, False, horn)]

    # stabilizer and elevator, right half
    xStb, xElv, ySide = stb.p[:, 0].max(), elv.p[0, 0], stb.p[:, 1].max()
    xNose = stb.p[0, 0]
    # trailing edge without the trim tab: the end of the rounded tip
    xTe = [cS['vEv'][0] for cS in AcCntr.cntData['te'][1:] if 'cr'==cS['sTyp']][-1]
    lead = lambda y: max(stb.line(y), xNose)
    parts['Stabilizer'] = [(False, True, [(y, section(max(lead(y), stb.cross(y)[0]) if y > 0 else xNose, xStb, lead(y), xTe, T_STAB))
                                          for y in stb.stations(0.0, ySide - 0.02)])]
    yHorn = [cS['vEv'][1] - YC for cS in AcCntr.cntData['te'][1:]][0]
    yTip = elv.p[:, 1].max()
    ys = elv.stations(0.0, yHorn)
    rElv = max(section(xElv, xTe, lead(y), xTe, T_STAB)[0, 1] for y in ys)
    mid = [(y, movable(xElv, rElv, elv.cross(np.clip(y, 0.01, yHorn - 0.02))[1], lead(y), xTe, T_STAB)) for y in ys]
    horn = [(y, section(*elv.cross(max(y, yHorn + 0.02)), *elv.cross(max(y, yHorn + 0.02)), ellipse(T_STAB, (y - yHorn)/(yTip - yHorn)))) for y in tips(yHorn, yTip)]
    parts['Elevator'] = [(False, True, mid), (False, False, horn)]
    return parts, zD + 0.5*T_STAB, xRud + rRud, xElv + rElv


# lines at the top of the macro
ANGLES = '''ELEVATOR_ANGLE = 0.0      # degrees, trailing edge up if positive
RUDDER_ANGLE   = 0.0      # degrees, trailing edge to the right if positive
'''
MAX_ELEVATOR, MAX_RUDDER = 25, 25      # up to these angles nothing touches

TAIL = '''

# tail surfaces: for each part (vertical, straight between the sections, sections). A section
# is its station (z or y) and one side of the profile as points (x, half thickness)
Z_STAB = @ZSTAB@      # center plane of stabilizer and elevator
X_RUDDER, X_ELEVATOR = @HINGES@      # hinge lines
TAIL = {
@TAIL@}


def tailSection(vertical, s, pnts):
    # closed wire around a section
    def side(q):
        return [App.Vector(SCALE*x, SCALE*q*t, SCALE*s) if vertical else
                App.Vector(SCALE*x, SCALE*s, SCALE*(Z_STAB + q*t)) for x, t in pnts]
    crv = []
    for v in (side(1), side(-1)[::-1]):
        c = Part.BSplineCurve()
        c.interpolate(v)
        crv.append((c.toShape(), v))
    (e1, v1), (e2, v2) = crv
    return Part.Wire([e1, Part.makeLine(v1[-1], v2[0]), e2, Part.makeLine(v2[-1], v1[0])])


def tailSurface(parts):
    solids = []
    for vertical, ruled, sects in parts:
        s = Part.makeLoft([tailSection(vertical, *sect) for sect in sects], True, ruled)
        if s.Volume < 0:
            s.reverse()
        solids.append(s)
        if not vertical and MIRROR:
            solids.append(s.mirror(App.Vector(0, 0, 0), App.Vector(0, 1, 0)))
    return solids[0].multiFuse(solids[1:]) if len(solids) > 1 else solids[0]


def turn(obj, p, axis, angle, name, limit):
    # turn an object around the axis through p
    if abs(angle) > limit:
        print('WARNING: %s is larger than %g degrees, parts may touch each other' % (name, limit))
    obj.Placement = App.Placement(App.Vector(0, 0, 0), App.Rotation(App.Vector(*axis), angle), p)


def addTail():
    doc = App.ActiveDocument
    grp = doc.addObject('App::DocumentObjectGroup', 'Tail')
    for name, parts in TAIL.items():
        obj = doc.addObject('Part::Feature', name)
        obj.Shape = tailSurface(parts)
        if 'Rudder' == name:
            turn(obj, vec((X_RUDDER, 0, 0)), (0, 0, 1), RUDDER_ANGLE, 'RUDDER_ANGLE', @MAXR@)
        elif 'Elevator' == name:
            turn(obj, vec((X_ELEVATOR, 0, Z_STAB)), (0, -1, 0), ELEVATOR_ANGLE, 'ELEVATOR_ANGLE', @MAXE@)
        grp.addObject(obj)
        if App.GuiUp:
            obj.ViewObject.ShapeColor = (0.75, 0.78, 0.82) if name in ('Fin', 'Stabilizer') else (0.62, 0.66, 0.72)
    doc.recompute()
    print('%d tail surfaces created' % len(TAIL))


addTail()
'''


def tailCode(skin):
    # the part of the macro that creates the tail surfaces
    parts, zStab, xRud, xElv = getTail(skin.xStep)
    txt = ''
    for name, prts in parts.items():
      txt += f'  {name!r}: [\n'
      for vertical, ruled, sects in prts:
        txt += f'    ({vertical}, {ruled}, [\n'
        for s, p in sects:
          txt += '      (%.6g, [' % s + ', '.join('(%.6g, %.4g)' % tuple(q) for q in p) + ']),\n'
        txt += '    ]),\n'
      txt += '  ],\n'
    rep = {'@HINGES@': '%.6g, %.6g' % (xRud, xElv), '@MAXR@': str(MAX_RUDDER), '@MAXE@': str(MAX_ELEVATOR)}
    code = TAIL
    for key, val in rep.items():
      code = code.replace(key, val)
    return code.replace('@ZSTAB@', '%.6g' % zStab).replace('@TAIL@', txt)
