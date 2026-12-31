#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Writes Taylleur_of_Liverpool_skin.FCMacro: contours and frames of the ship
Tayleur of Liverpool like TaylleurFreeCad.py, with the skin of the hull, the
keel with stem and sternpost, the rudder, the decks and the bulkheads.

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

from TaylleurFreeCad import mkMacro        # also adds the directory of the shared modules
from TaylleurDeck import deckCode
from TaylleurSkin import HALF, RUDDER, Skin

SURF = '''

# B-spline surfaces of one side: poles, knots, multiplicities and degrees in both directions.
# Neighbours have exactly the same edges
SURFS = {
@SURFS@}

# outlines in the plane of the keel (x, z): each list of points is one curve. Half thickness
KEEL = [
@KEEL@], @HALF@
RUDDER = [
@RUDDER@], @THICK@


def vec(p):
    return App.Vector(SCALE*p[0], SCALE*p[1], SCALE*p[2])


def surface(name):
    poles, (uk, vk), (um, vm), (ud, vd) = SURFS[name]
    srf = Part.BSplineSurface()
    srf.buildFromPolesMultsKnots([[vec(p) for p in row] for row in poles], um, vm, uk, vk, False, False, ud, vd)
    return srf.toShape()


def mirrored(shape):
    return shape.mirror(App.Vector(0, 0, 0), App.Vector(0, 1, 0))


def join(shapes, name):
    faces = [f for s in shapes for f in s.Faces]
    shell = Part.makeCompound(faces)
    shell.sewShape()
    if not shell.isValid() or len(shell.Faces) != len(faces) or len(shell.Shells) != 1:
        print('WARNING: the parts of the %s are not joined correctly' % name)
        return Part.makeCompound(faces)
    return shell.Shells[0]


def skin():
    faces = [surface(name) for name in SURFS if not name.startswith('stern')]
    if MIRROR:
        # the strips on the stern connect both sides, the last one is a triangle
        a, b = [vec(p) for p in SURFS['poopRail'][0][-1]]
        tip = Part.Face(Part.makePolygon([a, b, App.Vector(b.x, -b.y, b.z), a]))
        faces += [mirrored(f) for f in faces] + [surface(name) for name in SURFS if name.startswith('stern')] + [tip]
    return join(faces, 'skin')


def plate(outline, half):
    # flat plate with the given outline in the plane of the keel
    edges = []
    for pnts in outline:
        v = [vec((x, -half, z)) for x, z in pnts]
        if len(v) == 2:
            edges.append(Part.LineSegment(*v).toShape())
        else:
            crv = Part.BSplineCurve()
            crv.interpolate(v)
            edges.append(crv.toShape())
    return Part.Face(Part.Wire(edges)).extrude(App.Vector(0, 2*SCALE*half, 0))


def addSkin():
    doc = App.ActiveDocument
    for name, shape, color in (('Skin', skin(), (0.30, 0.32, 0.36)),
                               ('Keel', plate(*KEEL), (0.45, 0.20, 0.15)),
                               ('Rudder', plate(*RUDDER), (0.45, 0.20, 0.15))):
        obj = doc.addObject('Part::Feature', name)
        obj.Shape = shape
        if App.GuiUp:
            obj.ViewObject.ShapeColor = color
        print('%s with %d faces created' % (name, len(shape.Faces)))
    doc.recompute()
    if App.GuiUp:
        import FreeCADGui as Gui
        Gui.SendMsgToActiveView('ViewFit')


addSkin()
'''


def surfText(surfs):
    # B-spline surfaces as entries of the table SURFS
    num = lambda a, f: '[' + ', '.join(f % c for c in a) + ']'
    txt = ''
    for name, (poles, knots, mults, deg) in surfs.items():
      txt += f'  {name!r}: ([\n' + ''.join('    [' + ', '.join('(%.9g, %.9g, %.9g)' % tuple(p) for p in row) + '],\n' for row in poles)
      txt += '    ], [' + ', '.join(num(k, '%.12g') for k in knots) + '], [' + ', '.join(num(m, '%d') for m in mults) + f'], {deg}),\n'
    return txt


def surfCode():
    # the part of the macro that creates the skin and the decks
    skin = Skin()
    lines = lambda outline: ''.join('  [' + ', '.join('(%.6f, %.6f)' % tuple(p) for p in c) + '],\n' for c in outline)
    surfs = skin.surfaces()
    txt = SURF
    for key, val in (('@SURFS@', surfText(surfs)), ('@KEEL@', lines(skin.keelOutline())), ('@HALF@', str(HALF)),
                     ('@RUDDER@', lines(skin.rudderOutline())), ('@THICK@', str(RUDDER))):
      txt = txt.replace(key, val)
    return txt + deckCode(surfs, surfText)


if __name__ == "__main__":
    mkMacro('_skin', surfCode)
