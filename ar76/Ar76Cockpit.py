# -*- coding: utf-8 -*-
"""
Cockpit opening of the Arado Ar 76: the edge of the opening and the folding doors
on the skin of the fuselage.

The shape comes from the side view, so change it only in Ar76.csv: contour zd is the
outline of the doors. Its first and last point are the corners of the opening with
closed doors, zu runs from there up to the skin in front of it and to the headrest.

The half-breadths come from the skin in Ar76Skin.py.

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

from Ar76Skin import Skin        # also adds the directory of the shared modules
from AcCntr import AcCntr

OPEN = (11, 12)            # frames in the cockpit, closed by a line in the CSV only


def edges(skin, n=15):
    # edge of the opening and lower part of the doors as rows of points (x, y, z), y >= 0
    vF, vR, vFt, vRt = skin.corners
    res = {}
    u = np.linspace(0, 1, n)
    for name, vC, vT in (('front', vF, vFt), ('rear', vR, vRt)):
      # from the center line outwards, closer together where the skin is flat
      p = [vT + (vC - vT)*f**2 for f in u]
      res[name] = [(x, 0.0 if 0==i else skin.skinY(x, z, 'rear'==name), z) for i, (x, z) in enumerate(p)]
    res['side'] = [(x, skin.skinY(x, z), z) for x, z in (vF + (vR - vF)*f for f in u)]
    for i, cS in enumerate(AcCntr.cntData['zd'][1:]):
      vS, vE = np.array(cS['vSv'], float), np.array(cS['vEv'], float)
      res[f'door{i+1}'] = [(x, skin.skinY(x, z), z) for x, z in (vS + (vE - vS)*f for f in u)]
    # front and rear part of the skin differ slightly in this corner
    d = res['rear'][-1][1] - res['side'][-1][1]
    if abs(d) > 1:
      raise ValueError(f'the skin has a step of {d:.2f} at the rear corner of the opening')
    res['rear'][-1] = res['side'][-1]
    return res


COCKPIT = '''

# cockpit: points (x, y, z) of the edge of the opening and of the lower edges of the doors,
# y >= 0. They lie on the skin
OPENING = @OPENING@
DOOR = @DOOR@


def curves(rows, side):
    res = []
    for pnts in rows:
        crv = Part.BSplineCurve()
        crv.interpolate([App.Vector(SCALE*x, side*SCALE*y, SCALE*z) for x, y, z in pnts])
        res.append(crv.toShape())
    return res


def addCockpit():
    doc = App.ActiveDocument
    grp = doc.addObject('App::DocumentObjectGroup', 'Cockpit')
    sides = (-1, 1) if MIRROR else (1,)
    shapes = [('Opening', Part.Wire(Part.__sortEdges__([e for s in sides for e in curves(OPENING, s)])))]
    shapes += [('Door_l' if s < 0 else 'Door_r', Part.Wire(Part.__sortEdges__(curves(DOOR, s)))) for s in sides]
    for name, shape in shapes:
        if len(shape.Edges) != (len(sides)*len(OPENING) if 'Opening' == name else len(DOOR)):
            raise ValueError(name + ': edges are not connected')
        obj = doc.addObject('Part::Feature', name)
        obj.Shape = shape
        grp.addObject(obj)
        if App.GuiUp:
            obj.ViewObject.LineColor = (0.9, 0.5, 0.0)
            obj.ViewObject.LineWidth = 3.0
    doc.recompute()
    print('cockpit opening and doors created')


addCockpit()
'''


def cockpitCode(skin):
    # the part of the macro that creates the opening and the doors
    e = edges(skin)
    row = lambda names: '[\n' + ''.join('    [' + ', '.join('(%.6g, %.6g, %.6g)' % p for p in e[n]) + '],\n' for n in names) + ']'
    return (COCKPIT.replace('@OPENING@', row(['front', 'side', 'rear']))
            .replace('@DOOR@', row(['door1', 'door2', 'door3', 'side'])))
