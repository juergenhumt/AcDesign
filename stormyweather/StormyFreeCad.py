#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Writes StormyWeather.FCMacro: contours and frames of the yawl Stormy Weather in
mm of the real boat, x from the stern to the bow, z= 0 is the waterline.
Frame 1 is the edge of the transom: its points are moved to contour zt.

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
from AcCntr import AcCntr
from AcFreeCad import getGeom, wrtMacro
from StormyCntr import HERE, MM_UNIT, REF, Z_REF, mkRef, segPnts


def transom(cName, n=8):
    # elements of frame 1, without the deck. Every arc is split into n arcs, whose points
    # are moved in x to the side view of the transom (contour zt)
    side = np.vstack([segPnts(cS) for cS in AcCntr.cntData['zt'][1:]])[::-1]     # from the lower end upwards
    cSegs = AcCntr.cntData[cName]
    x, zTop = cSegs[0]['vEv'][0], cSegs[2]['vSv'][1]
    zLow = cSegs[-1]['vEv'][1]
    elems = []
    for cS in cSegs[2:]:
      pnts = segPnts(cS, 2*n+1)
      # in the frame plan the upper end is a little higher than in the side view
      f = np.clip((pnts[:, 1] - zLow)/(zTop - zLow), 0, 1)
      xT = np.interp(side[0, 1] + f*(side[-1, 1] - side[0, 1]), side[:, 1], side[:, 0])
      p = [(float(a), float(b - x), float(c)) for a, (b, c) in zip(xT, pnts)]
      elems += [p[k:k+3] for k in range(0, 2*n, 2)]
    return elems


def mkMacro(suffix='', code=None):
    # writes the macro with contours and frames and the additional code code()
    fName = HERE + '/' + 'StormyWeather'

    if not os.path.exists(os.path.join(HERE, REF)):
      mkRef(os.path.join(HERE, REF))
    AcCntr.bgImg = REF
    with contextlib.redirect_stdout(io.StringIO()):
      geom = getGeom(fName)
    geom = [(grp, name, [None] + transom(name) if name.startswith('f1_') else elems) for grp, name, elems in geom]
    # height above the waterline, the top view lies in the plane of the waterline.
    # The first line of the frames is the deck, it is left out
    geom = [(grp, name, [[(x, y, z - (0 if 'TopView'==grp else Z_REF)) for x, y, z in e]
                         for e in (elems[1:] if 'Frames'==grp else elems)]) for grp, name, elems in geom]
    for grp, name, elems in geom:
      print(f'{grp:9s} {name:10s} {len(elems):3d} elements')

    macName = fName + suffix + '.FCMacro'
    wrtMacro(geom, macName, os.path.basename(fName) + '.csv')
    # the header names the script that wrote the macro, one unit is MM_UNIT mm
    with open(macName, encoding='utf-8') as inpF:
      txt = inpF.read().replace('AcFreeCad.py', os.path.basename(sys.argv[0]))
    if txt.count('SCALE  = 1.0 ') != 1:
      raise RuntimeError('SCALE not found in the macro')
    txt = txt.replace('SCALE  = 1.0 ', f'SCALE  = {MM_UNIT:.1f} ')
    if code:
      txt += code()
    with open(macName, 'w', encoding='utf-8') as outF:
      outF.write(txt)
    print('macro to ' + macName)


if __name__ == "__main__":
    mkMacro()
