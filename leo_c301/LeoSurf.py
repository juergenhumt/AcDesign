#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Writes the FreeCAD macro LeO_C301_01_surf.FCMacro: the contours, frames and
battens of LeoFreeCad plus the skin of the fuselage.

Where there are battens the skin lies on top of them (object Cover): straight lines
from one batten to the next one, i.e. ruled surfaces between the battens. The rest of
the fuselage (object Skin) is smooth: the part in front of the battens, the surroundings
of the rear cockpit above s1, the part above s1 behind the turtle deck and the bottom
between the battens s8 of both sides.

The smooth skin is one loft from e1 to e2 through the outlines of all complete
frames, from which the area of the battens is cut out. The
cockpits are cut out of it along the contour zu. The closed cockpit frames
(4, 5, 7) are therefore not part of the loft. In the nose, where the frames are
far apart, frame 1 is also used at the stations HELP as helper sections.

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
import numpy as np

# the shared modules are in the directory above
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import AcGlobal
from AcCntr import AcCntr
from AcFreeCad import MACRO_TAIL, getElems, wrtMacro
from AcFrmCntr import getSegs, mkFrmCntr, readFrmLine, sclSegs
from LeoBattens import frmTo3D
from LeoCntr import REF, mkRef
from LeoFreeCad import battenCode, getLeoGeom

HELP = [609, 613, 621, 650]       # stations of the helper sections, shape of frame 1
COCKPIT_FRAMES = [4, 5, 7]        # frames closed by a line, not used for the loft
CUTS = [(5, 7), (9, 13)]          # first and last segment of zu around each cockpit

LOFT = '''
HELPERS = @HELP@
LOFT = @LOFT@
CUTS = @CUTS@


def half(elems):
    return [mkEdge(e, 1) for e in elems]


def divide(edge, parts):
    # divide an edge at the given fractions of its length
    a, b = edge.ParameterRange
    p = [a] + [a + f*(b - a) for f in parts] + [b]
    return [edge.Curve.toShape(p[i], p[i+1]) for i in range(len(p)-1)]


def section(name, geom):
    # half section of 5 edges, so that the loft connects edges that correspond
    if 'e1' == name:
        # divided at the slopes of the arcs of the next section
        alf = [e.Length/e.Curve.Radius for e in half(HELPERS[LOFT[1]])]
        edges = divide(half(geom[name])[0], [sum(alf[:i+1])/sum(alf) for i in range(4)])
    elif 'e2' == name:
        arc, side, bottom = half(HELPERS[name])
        edges = divide(arc, [0.67]) + [side] + divide(bottom, [0.35])
    else:
        edges = half(HELPERS[name] if name in HELPERS else geom[name])
    return Part.Wire(edges)


def outside(name):
    # outer edges of a batten, (upper, lower) for each frame
    return [(c[3], c[2]) for c in corners(BATTENS[name])]


def between(rows, x):
    # edges of a batten at the station x between two frames
    for a, b in zip(rows[:-1], rows[1:]):
        if a[0].x <= x <= b[0].x + 1.0e-6:
            f = (x - a[0].x)/(b[0].x - a[0].x)
            return tuple(p + (q - p)*f for p, q in zip(a, b))


def battenRows():
    # deck and side battens from the top to the bottom. The side battens get an
    # additional section at the end of the deck battens
    deck = [outside(n) for n in sorted(BATTENS) if 'b' == n[0]]
    side = [outside(n) for n in sorted(BATTENS) if 's' == n[0]]
    xE = deck[0][-1][0].x
    for rows in side:
        rows.append(between(rows, xE))
        rows.sort(key=lambda r: r[0].x)
    return deck, side


def ruled(battens):
    # skin on top of the battens, straight from one batten to the next one
    wires = [polygon([p for edges in row for p in edges], 1) for row in zip(*battens)]
    return Part.makeLoft(wires, False, True)


def mkCover():
    deck, side = battenRows()
    x = [r[0].x for r in deck[0]]
    first = [r for r in side[0] if x[0] - 0.01 < r[0].x < x[-1] + 0.01]
    # the first batten lies on the center line, only one half of it is needed here
    deck[0] = [((a + b)*0.5, b) for a, b in deck[0]]
    # of s1 only the upper edge, its outer side belongs to the skin on the side
    return bothSides([ruled(deck + [[(a,) for a, b in first]]), ruled(side)])


def cutArea(pnts):
    # solid that cuts the area pnts of the side view out of the half skin
    v = [App.Vector(SCALE*p[0], -SCALE*50, SCALE*p[1]) for p in pnts]
    return Part.Face(Part.makePolygon(v + v[:1])).extrude(App.Vector(0, SCALE*250, 0))


def bothSides(shapes):
    if MIRROR:
        # sewing the faces of both halves directly would lose one half
        shapes = shapes + [s.mirror(App.Vector(0, 0, 0), App.Vector(0, 1, 0)) for s in shapes]
    res = Part.makeCompound(shapes)
    res.sewShape()
    return res


def mkSkin():
    geom = {name: elems for grp, name, elems in GEOM}
    skin = Part.makeLoft([section(n, geom) for n in LOFT], False, False)
    for i, j in CUTS:
        elems = geom['zu'][i-1:j]
        (xS, _, zS), (xE, _, zE) = elems[0][0], elems[-1][-1]
        zT = max(zS, zE) + 50
        elems = elems + [[(xE, 0, zE), (xE, 0, zT)], [(xE, 0, zT), (xS, 0, zT)], [(xS, 0, zT), (xS, 0, zS)]]
        tool = Part.Face(Part.Wire(half(elems))).extrude(App.Vector(0, SCALE*200, 0))
        tool.translate(App.Vector(0, -SCALE*50, 0))
        skin = skin.cut(tool)
    # area of the battens
    deck, side = battenRows()
    top = [(a.x, a.z) for a, b in side[0]]
    bottom = [(b.x, b.z) for a, b in side[-1]]
    for line in (top, bottom):              # beyond the inclined frame e2
        (x1, z1), (x2, z2) = line[-2:]
        line.append((x2 + 20, z2 + 20*(z2 - z1)/(x2 - x1)))
    skin = skin.cut(cutArea(top + bottom[::-1]))
    xS, xE = deck[0][0][0].x, deck[0][-1][0].x
    line = [(x, z - 1) for x, z in top if xS - 0.01 < x < xE + 0.01]
    skin = skin.cut(cutArea(line + [(xE, line[0][1] + 100), (xS, line[0][1] + 100)]))
    return bothSides([skin])


def addSkin():
    doc = App.ActiveDocument
    for name, shape, color in (('Skin', mkSkin(), (0.75, 0.78, 0.82)), ('Cover', mkCover(), (0.85, 0.82, 0.68))):
        obj = doc.addObject('Part::Feature', name)
        obj.Shape = shape
        if App.GuiUp:
            obj.ViewObject.ShapeColor = color
            obj.ViewObject.Transparency = 30
        print('%s with %d faces created' % (name, len(shape.Faces)))
    doc.recompute()
    if App.GuiUp:
        import FreeCADGui as Gui
        Gui.SendMsgToActiveView('ViewFit')


addSkin()
'''


def getHelpers(fName):
    # frame 1 at the stations HELP
    # access to the contours, which are class data. It has to be an object of AcCntr
    # itself: get3 selects the contour in the class of the object, e.g. only in Circle
    acCntr = AcCntr.__new__(AcCntr)
    acDat = readFrmLine(fName, 1)
    h, b = acDat[2][0], acDat[2][1]
    helpers = {}
    for xH in HELP:
      y, zu, zl = acCntr.get3(xH)
      name = f'h_{xH}'
      mkFrmCntr(name, sclSegs(getSegs(acDat), 2*y/b, (zu-zl)/h, h, xH, zl), np.array([xH, zu]),
                AcGlobal.AcGlobal.getAx())
      helpers[name] = getElems(name, lambda x, z, xH=xH: (xH, x - xH, z))
    return helpers


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    fDir = os.path.dirname(os.path.abspath(__file__))
    fName = fDir + '/' + 'LeO_C301_01'

    if not os.path.exists(os.path.join(here, REF)):
      mkRef(os.path.join(here, REF))
    AcCntr.bgImg = REF
    with contextlib.redirect_stdout(io.StringIO()):
      geom = getLeoGeom(fName)
      helpers = getHelpers(fName)

    # sections of the loft in the order of their stations
    st = [(elems[0][0][0], name) for grp, name, elems in geom
          if 'Frames'==grp and not (name[0]=='f' and int(name[1:].split('_')[0]) in COCKPIT_FRAMES)]
    st += [(elems[0][0][0], name) for name, elems in helpers.items()]
    loft = [name for x, name in sorted(st)]
    # outlines of the frames that are smaller in the model because of the battens
    helpers.update({name: getElems('o'+name, frmTo3D('o'+name)) for name in loft if 'o'+name in AcCntr.cntData})
    print('loft: ' + ' '.join(loft))

    macName = os.path.join(here, os.path.basename(fName) + '_surf.FCMacro')
    wrtMacro(geom, macName, os.path.basename(fName) + '.csv')
    with open(macName, encoding='utf-8') as inpF:
      txt = inpF.read().replace('AcFreeCad.py', os.path.basename(__file__))
    txt += battenCode() + LOFT.replace('@HELP@', repr(helpers)).replace('@LOFT@', repr(loft)).replace('@CUTS@', repr(CUTS))
    with open(macName, 'w', encoding='utf-8') as outF:
      outF.write(txt)
    print('macro to ' + macName)
