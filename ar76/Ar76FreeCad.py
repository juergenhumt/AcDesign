#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Writes the FreeCAD macro Ar76.FCMacro with the contours and frames of the Arado Ar 76
in mm of the real aircraft, and the opening of the cockpit (Ar76Cockpit). x = 0 is the spinner tip, the thrust line is at z = 1500.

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
from AcFreeCad import getElems, getGeom, wrtMacro, yCenter
from Ar76Cntr import HERE, MM_UNIT, REF, mkRef
from Ar76Cockpit import OPEN, cockpitCode
from Ar76Skin import Skin, getZ


def mkMacro(suffix, code, angles=''):
    # writes the macro with contours, frames, cockpit and the additional code(skin). angles are
    # lines with settings for the top of the macro
    fName = HERE + '/' + 'Ar76'

    if not os.path.exists(os.path.join(HERE, REF)):
      mkRef(os.path.join(HERE, REF))
    AcCntr.bgImg = REF
    with contextlib.redirect_stdout(io.StringIO()):
      geom = getGeom(fName)
    # the frames in the cockpit are open at the top, without the line that closes them
    geom = [(grp, name, elems[1:] if 'Frames'==grp and int(name[1:].split('_')[0]) in OPEN else elems)
            for grp, name, elems in geom]
    # outlines of stabilizer and elevator, in the plane of the platform they stand on
    skin = Skin()
    zD = getZ('zu', skin.xStep, True)
    geom += [('TopView', name, getElems(name, lambda x, y: (x, y - yCenter(x), zD))) for name in ('ts', 'te')]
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
    # behind the line with MIRROR
    i = txt.index('\n', txt.index('\nMIRROR = ') + 1) + 1
    txt = txt[:i] + angles + txt[i:]
    txt += cockpitCode(skin) + code(skin)
    with open(macName, 'w', encoding='utf-8') as outF:
      outF.write(txt)
    print('macro to ' + macName)


if __name__ == "__main__":
    mkMacro('', lambda skin: '')
