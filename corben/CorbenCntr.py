#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Contours and frames of the Corben Super Ace, plotted over the drawing.

The input CorbenSuperAce.csv has the shapes of the model CorbenSuperAce.FCMacro,
but in units of 4 mm of the real aircraft. The macro does not read it: a change
to the CSV only changes the plot.

mkRef() makes the background image CorbenSuperAce_ref.png from the scan in the PDF.
It is turned by 0.45 degrees, so that the waterline is horizontal, and moved and
scaled to the units of the CSV.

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

SRC = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'Corben_Super_Ace.pdf')   # not in this repository, see README.md
REF = 'CorbenSuperAce_ref.png'
W, H = 1445, 912                  # size of the drawing area in AcCntr
TURN, CENTER = 0.45, (128, 2190)  # rotation of the scan in degrees (clockwise) and its center
X_TIP, X_RUDDER = 144, 3719       # columns of the turned scan: spinner tip, end of the rudder
ROW_WL = 2146                     # row of the waterline
LENGTH = 5640/4                   # the same length in units of the CSV
Z_WL = 200                        # ordinate of the waterline
NAMES = 'ABCDEFGH'                # bulkheads of the frames 1 to 8


def mkRef(fOut):
    if not os.path.exists(SRC):
      return          # without the drawing the plot gets a white background
    from PIL import Image      # only needed here
    with tempfile.TemporaryDirectory() as tmp:
      subprocess.run(['pdfimages', '-png', SRC, os.path.join(tmp, 'scan')], check=True)
      img = Image.open(os.path.join(tmp, 'scan-000.png')).convert('L')
    img = img.rotate(-TURN, resample=Image.BICUBIC, fillcolor=255, center=CENTER)
    k = (X_RUDDER - X_TIP)/LENGTH           # pixels per unit
    # Image row 0 is ordinate H. What lies outside of the scan stays white
    big = Image.new('L', (round(W*k), round(H*k)), 255)
    big.paste(img, (-X_TIP, round((H - Z_WL)*k) - ROW_WL))
    big.resize((W, H), Image.LANCZOS).convert('RGB').save(fOut)


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    fDir = here
    fName = fDir + '/' + 'CorbenSuperAce'
    nFrms = list(range(1, 9))      # frames to be drawn

    if not os.path.exists(os.path.join(here, REF)):
      mkRef(os.path.join(here, REF))
    AcCntr.bgImg = REF
    acCntr = AcCntr(fName, readFrmData(fName, rdCntr=True))
    ax = AcGlobal.AcGlobal.getAx()

    for nFrm in nFrms:
      names = mkFrame(fName, nFrm, acCntr)
      prnFrame(names)
      for cName in names:
        x, z = acCntr.get_cntr(cName)[-1]['vEv']
        ax.text(x, z-9, f'{nFrm} ({NAMES[nFrm-1]})', color='Red', fontsize=6, ha='center', va='top',
                bbox=dict(facecolor='White', edgecolor='none', pad=0.5))

    lblCntr(ax)
    fPlotName = f'{fName}_cntr_plot.png'
    AcGlobal.AcGlobal.getFg().savefig(fPlotName, dpi=200)
    print('plot to ' + fPlotName)
