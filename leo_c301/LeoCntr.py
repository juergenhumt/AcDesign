#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Contours zu, zl, y and yc, the frames and the battens of the autogiro LeO C.301.

mkRef() builds the background image LeO_C301_ref.png from the 3-view drawing:
the side view stays at its place (x of the drawing = x of the contours), the
top view is moved by DX_TOP to the same stations. It is also mirrored at its
center line, because the rotor blades cover the upper half of the fuselage.
The scale is about 104 pixels per meter.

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
import matplotlib.image as mpimg

# the shared modules are in the directory above
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import AcGlobal
from AcCntr import AcCntr
from AcFrame16 import readFrmData
from AcFrmCntr import mkFrame, prnFrame
from LeoBattens import getBattens, segPnt, shrinkFrames

SRC = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'LeO_C-301-SNCASE-autogires_3v.png')   # not in this repository, see README.md
REF = 'LeO_C301_ref.png'
W, H = 1445, 912          # size of the drawing area in AcCntr
DX_TOP = 425              # shift of the top view
Z0 = 1040                 # side view: ordinate = Z0 - row
YC, ROWC = 660, 272       # top view:  ordinate = YC + row - ROWC


def mkRef(fOut):
    if not os.path.exists(SRC):
      return          # without the drawing the plots get a white background
    img = mpimg.imread(SRC)[:, :, :3]
    ref = np.ones((H, W, 3), dtype=img.dtype)      # row 0 is ordinate 0 here
    for row in range(611, Z0+1):
      ref[Z0-row, 427:1419] = img[row, 427:1419]
    for row in range(40, 500):
      ref[YC+row-ROWC, DX_TOP:DX_TOP+892] = img[row, 0:892]
    mpimg.imsave(fOut, ref[::-1])


def lblFrame(txt, vP):
    # write the number of a frame below the point vP
    AcGlobal.AcGlobal.getAx().text(vP[0], vP[1]-9, txt, color='Red', fontsize=6, ha='center', va='top',
                                   bbox=dict(facecolor='White', edgecolor='none', pad=0.5))


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    fDir = os.path.dirname(os.path.abspath(__file__))
    fName = fDir + '/' + 'LeO_C301_01'
    nFrms = list(range(1, 15))      # frames to be drawn

    if not os.path.exists(os.path.join(here, REF)):
      mkRef(os.path.join(here, REF))
    AcCntr.bgImg = REF
    acCntr = AcCntr(fName, readFrmData(fName, rdCntr=True))

    print('\n     x        y       zu       zl        h')
    for x in (610, 634, 700, 765, 850, 951, 1050, 1118, 1170):
      y, zu, zl = acCntr.get3(x)
      print('%6.0f %8.2f %8.2f %8.2f %8.2f' % (x, y, zu, zl, zu-zl))

    for nFrm in nFrms:
      names = mkFrame(fName, nFrm, acCntr)
      prnFrame(names)
      for cName in names:
        # frame number below the red cross on zl, which is the end of the frame
        lblFrame(str(nFrm), acCntr.get_cntr(cName)[-1]['vEv'])

    # inclined frames e1 (engine) and e2 (sternpost) and their side view
    for cName in ('e1', 'e2'):
      prnFrame([cName])
      cSegs = acCntr.get_cntr(cName)
      vS, vE = cSegs[1]['vSv'], cSegs[-1]['vEv']
      AcGlobal.AcGlobal.getAx().plot([vS[0], vE[0]], [vS[1], vE[1]], color='Red', lw=1)
      lblFrame(cName, vE)

    # frames that are smaller by the height of the battens
    ax = AcGlobal.AcGlobal.getAx()
    for cName in shrinkFrames():
      prnFrame([cName])
      pnts = np.array([segPnt(cS, f)[0] for cS in AcCntr.cntData[cName][1:] for f in np.linspace(0, 1, 30)])
      ax.plot(pnts[:, 0], pnts[:, 1], color='Magenta', lw=0.6)

    # side view of the battens
    print('\nbattens (x, distance from the center line, z)')
    for bName, pnts in getBattens().items():
      print(bName + ''.join('  (%.1f, %.2f, %.2f)' % tuple(p[0]) for p in pnts))
      ax.plot([p[0][0] for p in pnts], [p[0][2] for p in pnts], color='DarkOrange', lw=0.8)

    fPlotName = f'{fName}_cntr_plot.png'
    AcGlobal.AcGlobal.getFg().savefig(fPlotName, dpi=200)
    print('plot to ' + fPlotName)
