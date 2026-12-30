# -*- coding: utf-8 -*-
"""
Cockpit opening of the Arado Ar 76: the edge of the opening and the folding doors
on the skin of the fuselage.

The shape comes from the side view, so change it only in Ar76.csv: contour zd is the
outline of the doors. Its first and last point are the corners of the opening with
closed doors, zu runs from there up to the skin in front of it and to the headrest.

Between the formers 5 and 6 the skin is interpolated: at the same fraction of the
height the half-breadths of both formers are weighted with the distance and scaled
to the contour y.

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

import os
import sys
import numpy as np

# the shared modules are in the directory above
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from AcCntr import AcCntr
from AcFreeCad import yCenter

FRM_F, FRM_R = 5, 6        # formers in front of and behind the cockpit
OPEN = (11, 12)            # frames in the cockpit, closed by a line in the CSV only


def cntrPnts(cName, n=60):
    # points on all segments of a contour or frame
    pnts = []
    for cS in AcCntr.cntData[cName][1:]:
      vS, vE = np.array(cS['vSv'], float), np.array(cS['vEv'], float)
      if 'cr'==cS['sTyp']:
        vC = np.array(cS['vC'], float)
        a0 = np.arctan2(*(vS - vC)[::-1])
        w = np.radians(cS['fhi'])*(1 if 'l'==cS['dStr'] else -1)*np.linspace(0, 1, n)
        pnts.append(np.c_[vC[0] + cS['r']*np.cos(a0+w), vC[1] + cS['r']*np.sin(a0+w)])
      else:
        pnts.append(vS + np.outer(np.linspace(0, 1, n), vE - vS))
    return np.vstack(pnts)


def getYZ(cName, x):
    # ordinate of a contour, without the steps
    p = cntrPnts(cName)
    j = np.nonzero((p[:-1, 0] <= x) & (p[1:, 0] > x))[0][0]
    return p[j, 1] + (p[j+1, 1] - p[j, 1])*(x - p[j, 0])/(p[j+1, 0] - p[j, 0])


def corners():
    # corners of the opening and the points on the center line above them, (x, z)
    door = AcCntr.cntData['zd'][1:]
    vF, vR = np.array(door[0]['vSv'], float), np.array(door[-1]['vEv'], float)
    zu = AcCntr.cntData['zu'][1:]
    front = [cS['vSv'] for cS in zu if np.hypot(*(cS['vEv'] - vF)) < 0.1]
    rear = [cS['vEv'] for cS in zu if np.hypot(*(cS['vSv'] - vR)) < 0.1 and cS['vEv'][1] > vR[1] + 1]
    if len(front) != 1 or len(rear) != 1:
      raise ValueError('zu does not pass through the first and the last point of zd')
    return vF, vR, np.array(front[0], float), np.array(rear[0], float)


def former(nFrm):
    # half outline of a former: station, half-breadth, z from the bottom to the top
    cName = [c for c in AcCntr.cntData if c.startswith(f'f{nFrm}_')][0]
    p = cntrPnts(cName)[::-1]
    x = AcCntr.cntData[cName][0]['vEv'][0]
    return x, p[:, 0] - x, p[:, 1]


def skinY(x, z, zTop=None):
    # Half-breadth of the skin. Above the corners of the opening zTop is the height at
    # which the edge meets the center line. There the shape changes to the one of the
    # next former, because the top of former 6 is the headrest
    vF, vR, vFt, vRt = corners()
    zC = vF[1]
    (xF, yF, zF), (xR, yR, zR) = former(FRM_F), former(FRM_R)
    t = np.clip((x - xF)/(xR - xF), 0, 1)
    if z <= zC:
      zl = getYZ('zl', x)
      y = [np.interp(zi[0] + (z - zl)/(zC - zl)*(zC - zi[0]), zi, yi)/yi.max() for yi, zi in ((yF, zF), (yR, zR))]
    else:
      f = (z - zC)/(zTop - zC)
      y = [np.interp(zC + f*(zi[-1] - zC), zi, yi)/yi.max() for yi, zi in ((yF, zF), (yR, zR))]
      t = t*(1 - f) if x < 0.5*(xF + xR) else t + (1 - t)*f
    return ((1 - t)*y[0] + t*y[1])*(getYZ('y', x) - yCenter(x))


def edges(n=15):
    # edge of the opening and lower part of the doors as rows of points (x, y, z), y >= 0
    vF, vR, vFt, vRt = corners()
    res = {}
    u = np.linspace(0, 1, n)
    for name, vC, vT in (('front', vF, vFt), ('rear', vR, vRt)):
      # from the center line outwards, closer together where the skin is flat
      p = [vT + (vC - vT)*f**2 for f in u]
      res[name] = [(x, 0.0 if 0==i else skinY(x, z, vT[1]), z) for i, (x, z) in enumerate(p)]
    res['side'] = [(x, skinY(x, z), z) for x, z in (vF + (vR - vF)*f for f in u)]
    for i, cS in enumerate(AcCntr.cntData['zd'][1:]):
      vS, vE = np.array(cS['vSv'], float), np.array(cS['vEv'], float)
      res[f'door{i+1}'] = [(x, skinY(x, z), z) for x, z in (vS + (vE - vS)*f for f in u)]
    return res


COCKPIT = '''

# cockpit: points (x, y, z) of the edge of the opening and of the lower edges of the doors,
# y >= 0. They lie on the skin interpolated between the formers in front and behind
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


def cockpitCode():
    # the part of the macro that creates the opening and the doors
    e = edges()
    row = lambda names: '[\n' + ''.join('    [' + ', '.join('(%.6g, %.6g, %.6g)' % p for p in e[n]) + '],\n' for n in names) + ']'
    return (COCKPIT.replace('@OPENING@', row(['front', 'side', 'rear']))
            .replace('@DOOR@', row(['door1', 'door2', 'door3', 'side'])))
