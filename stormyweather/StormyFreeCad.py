#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Writes StormyWeather.FCMacro: contours and frames of the yawl Stormy Weather in
mm of the real boat, x from the stern to the bow, z= 0 is the waterline.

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
from AcFreeCad import getGeom, wrtMacro
from StormyCntr import HERE, MM_UNIT, REF, Z_REF, mkRef


if __name__ == "__main__":
    fName = HERE + '/' + 'StormyWeather'

    if not os.path.exists(os.path.join(HERE, REF)):
      mkRef(os.path.join(HERE, REF))
    AcCntr.bgImg = REF
    with contextlib.redirect_stdout(io.StringIO()):
      geom = getGeom(fName)
    # height above the waterline, the top view lies in the plane of the waterline.
    # The first line of the frames is the deck, it is left out
    geom = [(grp, name, [[(x, y, z - (0 if 'TopView'==grp else Z_REF)) for x, y, z in e]
                         for e in (elems[1:] if 'Frames'==grp else elems)]) for grp, name, elems in geom]
    for grp, name, elems in geom:
      print(f'{grp:9s} {name:10s} {len(elems):3d} elements')

    macName = fName + '.FCMacro'
    wrtMacro(geom, macName, os.path.basename(fName) + '.csv')
    # the header names the script that wrote the macro, one unit is MM_UNIT mm
    with open(macName, encoding='utf-8') as inpF:
      txt = inpF.read().replace('AcFreeCad.py', os.path.basename(sys.argv[0]))
    if txt.count('SCALE  = 1.0 ') != 1:
      raise RuntimeError('SCALE not found in the macro')
    with open(macName, 'w', encoding='utf-8') as outF:
      outF.write(txt.replace('SCALE  = 1.0 ', f'SCALE  = {MM_UNIT:.1f} '))
    print('macro to ' + macName)
