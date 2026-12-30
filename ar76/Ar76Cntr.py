#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Contours and frames of the Arado Ar 76, plotted over the drawing.

mkRef() makes the background image Ar76_ref.png from the scan in the PDF: the side
view with the thrust line at the ordinate Z_REF and the top view with its center
line at YC. One unit of the CSV is 6 mm of the real aircraft.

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
import subprocess
import sys
import tempfile

# the shared modules are in the directory above
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import AcGlobal
from AcCntr import AcCntr
from AcFrame16 import readFrmData
from AcFrmCntr import lblCntr, mkFrame, prnFrame

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, 'Ar-76_FSI-A4_oz7204_95p13percentSC.pdf')   # not in this repository, see README.md
REF = 'Ar76_ref.png'
W, H = 1445, 912                # size of the drawing area in AcCntr
MM_UNIT = 6.0                   # mm of the real aircraft per unit of the CSV
X_TIP, X_CONE = 2886, 6466      # columns of the scan: spinner tip, end of the tail cone
LENGTH = 7200/MM_UNIT           # the same length in units of the CSV
ROW_Z, Z_REF = 3011.7, 250      # side view: row of the thrust line and its ordinate
ROW_Y, YC = 2127.5, 620         # top view: row of the center line and its ordinate
ROWS_SIDE, ROWS_TOP = (2690, 3480), (1880, 2385)     # parts of the scan that are used


def mkRef(fOut):
    if not os.path.exists(SRC):
      return          # without the drawing the plot gets a white background
    from PIL import Image      # only needed here
    with tempfile.TemporaryDirectory() as tmp:
      subprocess.run(['pdfimages', '-png', SRC, os.path.join(tmp, 'scan')], check=True)
      img = Image.open(os.path.join(tmp, 'scan-000.png')).convert('L')
    k = (X_CONE - X_TIP)/LENGTH           # pixels per unit
    # Image row 0 is ordinate H. What lies outside of the scan stays white
    big = Image.new('L', (round(W*k), round(H*k)), 255)
    for (r0, r1), row, z in ((ROWS_SIDE, ROW_Z, Z_REF), (ROWS_TOP, ROW_Y, YC)):
      big.paste(img.crop((X_TIP, r0, img.width, r1)), (0, round((H - z)*k - (row - r0))))
    big.resize((W, H), Image.LANCZOS).convert('RGB').save(fOut)


if __name__ == "__main__":
    fName = HERE + '/' + 'Ar76'
    nFrms = list(range(1, 11))      # frames to be drawn

    if not os.path.exists(os.path.join(HERE, REF)):
      mkRef(os.path.join(HERE, REF))
    AcCntr.bgImg = REF
    acCntr = AcCntr(fName, readFrmData(fName, rdCntr=True))
    ax = AcGlobal.AcGlobal.getAx()

    for nFrm in nFrms:
      names = mkFrame(fName, nFrm, acCntr)
      prnFrame(names)
      for cName in names:
        x, z = acCntr.get_cntr(cName)[-1]['vEv']
        ax.text(x, z-9, str(nFrm), color='Red', fontsize=6, ha='center', va='top',
                bbox=dict(facecolor='White', edgecolor='none', pad=0.5))

    lblCntr(ax)
    fPlotName = f'{fName}_cntr_plot.png'
    AcGlobal.AcGlobal.getFg().savefig(fPlotName, dpi=200)
    print('plot to ' + fPlotName)
