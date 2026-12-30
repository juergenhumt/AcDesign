#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Writes the FreeCAD macro Ar76_surf.FCMacro: contours, frames and cockpit of
Ar76FreeCad plus the skin of the fuselage (Ar76Skin), the spinner, the fabric behind
frame 5 with its battens (Ar76Fabric) and the tail surfaces (Ar76Tail).

The macro puts smooth surfaces through the points of the skin and cuts out the
cockpit with closed doors. The spinner is turned around its axis, which is inclined
in the side view.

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

from Ar76FreeCad import mkMacro        # also adds the directory of the shared modules
from Ar76Fabric import fabricCode
from Ar76Skin import cntrPnts, getZ, halfB
from Ar76Tail import ANGLES, tailCode

SURF = '''

# skin: rows of points (x, y, z) of cross sections, y >= 0
SKIN = {
@SKIN@}
STEP = @STEP@      # step at the tailplane
CORNERS = @CORNERS@      # opening: front and rear corner and the points above them, (x, z)
X_REAR = @XREAR@      # joint between the front and the rear part of the skin
SPINNER = @SPINNER@      # (distance from the tip, radius)
AXIS = @AXIS@      # axis of the spinner: tip and direction


def vec(p):
    return App.Vector(SCALE*p[0], SCALE*p[1], SCALE*p[2])


def surface(name):
    srf = Part.BSplineSurface()
    srf.interpolate([[vec(p) for p in row] for row in SKIN[name]])
    return srf.toShape()


def prism(pnts):
    # solid over the area pnts of the side view
    v = [vec((x, -50, z)) for x, z in pnts]
    return Part.Face(Part.makePolygon(v + v[:1])).extrude(App.Vector(0, SCALE*250, 0))


def mkSkin():
    vF, vR, vFt, vRt = CORNERS
    zT, zB = vRt[1] + 60, vF[1] - 200
    f = (zT - vRt[1])/(vRt[1] - vR[1])
    vTop = (vRt[0] + f*(vRt[0] - vR[0]), zT)          # rear edge of the opening extended upwards
    f = (zT - vFt[1])/(vFt[1] - vF[1])
    vTopF = (vFt[0] + f*(vFt[0] - vF[0]), zT)
    # front part: without the opening and without everything above it as far as the joint
    front = surface('front').cut(prism([vTopF, vF, (X_REAR + 5, vF[1]), (X_REAR + 5, zT)]))
    # rear part: in front of the joint only the strip behind the edge of the opening
    tool = prism([(X_REAR - 60, zB), (X_REAR, zB), (X_REAR, vR[1]), vR, vTop, (X_REAR - 60, zT)])
    shapes = [front] + [surface(n).cut(tool) for n in ('body', 'deck')]
    shapes += [surface(n) for n in ('tail', 'top', 'cone', 'ctop')]
    shapes.append(Part.Face(Part.makePolygon([vec(p) for p in STEP + STEP[:1]])))
    if MIRROR:
        shapes += [s.mirror(App.Vector(0, 0, 0), App.Vector(0, 1, 0)) for s in shapes]
    # Join the parts. The gaps between them are smaller than the tolerance
    faces = [f for s in shapes for f in s.Faces]
    res = faces[0].generalFuse(faces[1:], SCALE*0.1)[0].copy()
    res.fix(SCALE*0.02, SCALE*0.02, SCALE*0.2)          # the tail cone ends in a point
    if not res.isValid() or len(res.Faces) != len(faces):
        print('WARNING: the parts of the skin are not joined correctly')
    return res


def mkSpinner():
    crv = Part.BSplineCurve()
    crv.interpolate([App.Vector(SCALE*r, 0, SCALE*s) for s, r in SPINNER])
    s, r = SPINNER[-1]
    v = [App.Vector(SCALE*r, 0, SCALE*s), App.Vector(0, 0, SCALE*s), App.Vector(0, 0, 0)]
    wire = Part.Wire([crv.toShape(), Part.makeLine(v[0], v[1]), Part.makeLine(v[1], v[2])])
    shape = Part.Face(wire).revolve(App.Vector(0, 0, 0), App.Vector(0, 0, 1), 360)
    tip, d = AXIS
    shape.Placement = App.Placement(vec(tip), App.Rotation(App.Vector(0, 0, 1), App.Vector(*d)))
    return shape


def addSkin():
    doc = App.ActiveDocument
    for name, shape, color in (('Skin', mkSkin(), (0.75, 0.78, 0.82)), ('Spinner', mkSpinner(), (0.55, 0.57, 0.6))):
        obj = doc.addObject('Part::Feature', name)
        obj.Shape = shape
        if App.GuiUp:
            obj.ViewObject.ShapeColor = color
        print('%s with %d faces created' % (name, len(shape.Faces)))
    doc.recompute()


addSkin()
'''


FIT = '''
if App.GuiUp:
    import FreeCADGui as Gui
    Gui.SendMsgToActiveView('ViewFit')
'''


def spinner(skin):
    # profile from the top view, axis from the tip to the middle between zu and zl
    x0, z0 = cntrPnts('zu')[0]
    xE = skin.xNose - 1
    d = np.array([xE - x0, 0.0, 0.5*(getZ('zu', xE) + getZ('zl', xE)) - z0])
    xs = xE*np.sin(np.linspace(0, np.pi/2, 16))**2
    return [(x, 0.0 if x < 1.0e-9 else halfB(x)) for x in xs], ((x0, 0.0, z0), tuple(d/np.linalg.norm(d)))


def surfCode(skin):
    # the part of the macro that creates the skin and the spinner
    pnt = lambda p: '(' + ', '.join('%.6g' % c for c in p) + ')'
    row = lambda ps: '[' + ', '.join(pnt(p) for p in ps) + ']'
    grids = ''.join(f'  {n!r}: [\n' + ''.join('    ' + row(r) + ',\n' for r in g) + '  ],\n' for n, g in skin.grids().items())
    profile, (tip, d) = spinner(skin)
    return (SURF.replace('@SKIN@', grids).replace('@STEP@', row([(skin.xStep, y, z) for y, z in skin.step]))
            .replace('@CORNERS@', row(skin.corners)).replace('@XREAR@', '%.6g' % skin.x6)
            .replace('@SPINNER@', row(profile)).replace('@AXIS@', f'({pnt(tip)}, {pnt(d)})'))


if __name__ == "__main__":
    mkMacro('_surf', lambda skin: surfCode(skin) + fabricCode(skin) + tailCode(skin) + FIT, ANGLES)
