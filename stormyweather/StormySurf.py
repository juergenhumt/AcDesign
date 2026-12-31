#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Writes the FreeCAD macro StormyWeather_surf.FCMacro: contours and frames of
StormyFreeCad plus the skin of the hull with the transom and the rudder (StormySkin)
and the deck with the cockpit, the deck house and the fittings (StormyDeck).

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

from StormyFreeCad import mkMacro        # also adds the directory of the shared modules
from StormySkin import Skin
from StormyDeck import deckCode

SURF = '''

# B-spline surfaces of one side: poles, knots, multiplicities and degrees in both directions.
# Neighbours have exactly the same edges
SURFS = {
@SURFS@}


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


def mkRudder():
    side = surface('rudder')
    shell = join([side, mirrored(side)] + [surface('rudder' + n) for n in ('Rear', 'Front', 'Top', 'Low')], 'rudder')
    if shell.ShapeType != 'Shell' or not shell.isClosed():
        print('WARNING: the rudder is not closed')
        return shell
    solid = Part.Solid(shell)
    if solid.Volume < 0:
        solid.reverse()
    return solid


def addSkin():
    doc = App.ActiveDocument
    shapes = [surface(n) for n in ('sideA', 'sideF', 'keelA', 'keelF')]
    transom = [surface('transom')]
    if MIRROR:
        shapes += [mirrored(s) for s in shapes]
        transom.append(mirrored(transom[0]))
    for name, shape, color in (('Skin', join(shapes, 'skin'), (0.93, 0.93, 0.90)),
                               ('Transom', Part.makeCompound(transom), (0.55, 0.35, 0.2)),
                               ('Rudder', mkRudder(), (0.55, 0.35, 0.2))):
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
    # the part of the macro that creates the skin and the deck
    skin = Skin()
    return SURF.replace('@SURFS@', surfText(dict(skin.surfaces(), **skin.rudderSurf()))) + deckCode(skin, surfText)


if __name__ == "__main__":
    mkMacro('_surf', surfCode)
