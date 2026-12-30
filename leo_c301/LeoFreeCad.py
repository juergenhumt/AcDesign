#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Writes the FreeCAD macro LeO_C301_01.FCMacro with the contours, frames and
battens of the autogiro LeO C.301. Everything but the inclined frames comes from AcFreeCad.

The inclined frames are the contours e1, e2, .. of the input file. They are
folded into the side view around the straight line from their first to their
last point. Here they are turned back, so that they stand across the fuselage.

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

import contextlib
import io
import os
import sys

# the shared modules are in the directory above
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from AcCntr import AcCntr
from AcFreeCad import getElems, getGeom, wrtMacro
from LeoBattens import BATTEN_H, BATTEN_W, frmTo3D, getBattens, shrinkFrames, unfold
from LeoCntr import REF, mkRef

BATTENS = '''

# battens: for each frame the point on which the batten stands, the outward normal and the
# direction along the frame. y >= 0, they are mirrored to the other side. The frames are
# smaller by the height of the battens, so change the size only in LeoBattens.py
BATTEN_W = @W@     # width along the outline of the frame
BATTEN_H = @H@     # height at right angles to it
BATTENS = @BATTENS@


def corners(pnts):
    # Corners of the cross sections: upper and lower one on the frame, lower and upper one
    # outside. The sections lie in the planes of the frames. They are enlarged by the slope
    # of the batten, so that it has the given size at right angles to its axis
    V = [[App.Vector(*v) for v in pnt] for pnt in pnts]
    res = []
    for i, (p, n, t) in enumerate(V):
        d = V[min(i+1, len(V)-1)][0] - V[max(i-1, 0)][0]
        d.normalize()
        w = 0.5*BATTEN_W/(1 - t.dot(d)**2)**0.5
        h = BATTEN_H/(1 - n.dot(d)**2)**0.5
        res.append([p + t*a + n*b for a, b in ((-w, 0), (w, 0), (w, h), (-w, h))])
    return res


def polygon(pnts, side):
    return Part.makePolygon([App.Vector(SCALE*q.x, side*SCALE*q.y, SCALE*q.z) for q in pnts])


def mkBatten(pnts, side):
    wires = [polygon(v + v[:1], side) for v in corners(pnts)]
    solid = Part.makeLoft(wires, True, True)      # solid, straight between the frames
    if solid.Volume < 0:
        solid.reverse()
    return solid


def addBattens():
    doc = App.ActiveDocument
    grp = doc.addObject('App::DocumentObjectGroup', 'Battens')
    for name, pnts in BATTENS.items():
        if MIRROR and any(p[0][1] > 0 for p in pnts):
            sides = [(name + '_l', -1), (name + '_r', 1)]
        else:
            sides = [(name, 1)]
        for label, side in sides:
            obj = doc.addObject('Part::Feature', label)
            obj.Shape = mkBatten(pnts, side)
            grp.addObject(obj)
            if App.GuiUp:
                obj.ViewObject.ShapeColor = (0.8, 0.5, 0.2)
                obj.ViewObject.LineColor = (0.8, 0.4, 0.0)
    doc.recompute()
    print('%d battens created' % len(grp.Group))


addBattens()
'''


def battenCode():
    # the part of the macro that creates the battens
    vec = lambda v: '(' + ', '.join('%.12g' % (c + 0.0) for c in v) + ')'
    lines = []
    for name, pnts in getBattens().items():
      lines.append(f'    {name!r}: [\n')
      lines += ['        (' + ', '.join(vec(v) for v in pnt) + '),\n' for pnt in pnts]
      lines.append('    ],\n')
    return (BATTENS.replace('@BATTENS@', '{\n' + ''.join(lines) + '}')
            .replace('@W@', '%.6g' % BATTEN_W).replace('@H@', '%.6g' % BATTEN_H))


def getLeoGeom(fName):
    geom = []
    for grp, name, elems in getGeom(fName):
      if 'y'==name:
        # y does not start on the center line. This line connects both sides
        x, y, z = elems[0][0]
        elems = [[(x, 0.0, z), (x, y, z)]] + elems
      geom.append((grp, name, elems))
    for cName in AcCntr.cntData:
      if 'e'==cName[0] and cName[1:].isdigit():
        geom.append(('Frames', cName, getElems(cName, unfold(cName))))
    # the frames with battens are replaced by the smaller ones
    small = shrinkFrames()
    return [(grp, name, getElems(name, frmTo3D(name)) if name in small else elems) for grp, name, elems in geom]


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    fDir = os.path.dirname(os.path.abspath(__file__))
    fName = fDir + '/' + 'LeO_C301_01'

    if not os.path.exists(os.path.join(here, REF)):
      mkRef(os.path.join(here, REF))
    AcCntr.bgImg = REF
    with contextlib.redirect_stdout(io.StringIO()):
      geom = getLeoGeom(fName)
    for grp, name, elems in geom:
      print(f'{grp:9s} {name:10s} {len(elems):3d} elements')

    macName = os.path.join(here, os.path.basename(fName) + '.FCMacro')
    wrtMacro(geom, macName, os.path.basename(fName) + '.csv')
    # the header names the script that wrote the macro
    with open(macName, encoding='utf-8') as inpF:
      txt = inpF.read().replace('AcFreeCad.py', os.path.basename(__file__))
    txt += battenCode()
    with open(macName, 'w', encoding='utf-8') as outF:
      outF.write(txt)
    print('macro to ' + macName)
