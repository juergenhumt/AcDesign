#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Contours and frames of the yawl Stormy Weather.

mkRef() builds the background image StormyWeather_ref.png from the lines
drawing: it is leveled, side view and top view are moved to the ordinates of
the contours. Two plots are written:

StormyWeather_cntr_plot.png   contours with the frames at their stations
StormyWeather_body_plot.png   body plan over the enlarged frame drawing, frames
                              aft of the middle on the left side like in the
                              lines drawing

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

import matplotlib.pyplot as plt
import numpy as np

# the shared modules are in the directory above
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import AcGlobal
from AcCntr import AcCntr
from AcFrame16 import readFrmData
from AcFrmCntr import lblCntr, mkFrame, prnFrame

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, 'lines_StormyWeather.jpg')                # not in this repository
SRC_BODY = os.path.join(HERE, 'ln_frames_StormyWeather_mk1.jpg')   # not in this repository
REF = 'StormyWeather_ref.png'
W, H = 1445, 912                # size of the drawing area in AcCntr
MM_UNIT = 12.0                  # mm of the real boat per unit of the CSV
LENGTH = 16420/MM_UNIT          # length over all in units of the CSV
TILT = 1.17                     # degrees, the lines drawing is turned by this angle
X_STERN, X_BOW = 69.0, 3259.4   # columns of the leveled scan: stern, bow
ROW_Z, Z_REF = 1144.0, 230      # side view: row of the waterline and its ordinate
ROW_Y, YC = 409.0, 600          # top view: row of the center line and its ordinate
ROWS_SIDE, ROWS_TOP = (810, 1650), (0, 785)     # parts of the scan that are used
K = (X_BOW - X_STERN)/LENGTH    # pixels per unit, the same in both drawings
# enlarged frames: turned upside down, tilt, column and row of the center line at the waterline
TILT_BODY, X_BODY, Z_BODY = 0.5, 387.3, 467.0
MID = 7                         # frames 1 to MID are aft of the middle


def mkRef(fOut):
    if not os.path.exists(SRC):
      return          # without the drawing the plot gets a white background
    from PIL import Image      # only needed here
    img = Image.open(SRC).convert('L').rotate(TILT, resample=Image.BICUBIC, fillcolor=255)
    # Image row 0 is ordinate H. What lies outside of the scan stays white
    big = Image.new('L', (round(W*K), round(H*K)), 255)
    for (r0, r1), row, z in ((ROWS_SIDE, ROW_Z, Z_REF), (ROWS_TOP, ROW_Y, YC)):
      big.paste(img.crop((round(X_STERN), r0, img.width, r1)), (0, round((H - z)*K - (row - r0))))
    big.resize((W, H), Image.LANCZOS).convert('RGB').save(fOut)


def segPnts(cS, n=60):
    # points on a segment of a contour
    if 'ln'==cS['sTyp']:
      return np.array([cS['vSv'], cS['vEv']])
    vR = cS['vSv'] - cS['vC']
    alf = np.arctan2(vR[1], vR[0]) + (1 if 'l'==cS['dStr'] else -1)*np.radians(cS['fhi'])*np.linspace(0, 1, n)
    return cS['vC'] + cS['r']*np.column_stack([np.cos(alf), np.sin(alf)])


def pltBody(frames, fOut):
    # body plan: ordinate is the height above the waterline. Arcs turning right (convex)
    # are blue, arcs turning left (hollow) are red
    fg, ax = plt.subplots(figsize=(11, 11))
    if os.path.exists(SRC_BODY):
      from PIL import Image
      img = Image.open(SRC_BODY).convert('L').rotate(TILT_BODY, center=(X_BODY, Z_BODY), resample=Image.BICUBIC,
                                                     fillcolor=255)
      # turned by 180 degrees
      ax.imshow(np.array(img)[::-1, ::-1], cmap='gray', vmin=-300, vmax=255,
                extent=[(X_BODY + 0.5 - img.width)/K, (X_BODY + 0.5)/K, (-Z_BODY - 0.5)/K,
                        (img.height - Z_BODY - 0.5)/K])
    for nFrm, cName in frames:
      cSegs = AcCntr.cntData[cName]
      x = cSegs[0]['vEv'][0]
      sd = -1 if nFrm <= MID else 1
      for cS in cSegs[2:]:          # without the deck
        pnts = segPnts(cS)
        col = 'Green' if 'ln'==cS['sTyp'] else 'Blue' if 'r'==cS['dStr'] else 'Red'
        ax.plot(sd*(pnts[:, 0] - x), pnts[:, 1] - Z_REF, color=col, lw=1.2)
      y, z = cSegs[1]['vEv'] - [x, Z_REF]
      ax.text(sd*y, z + 3, str(nFrm), color='Black', fontsize=9, ha='center', va='bottom')
    ax.axhline(0, color='Gray', lw=0.6);  ax.axvline(0, color='Gray', lw=0.6)
    ax.set_xlim(-175, 175);  ax.set_ylim(-210, 150)
    ax.set_aspect('equal')
    ax.set_xlabel('half breadth')
    ax.set_ylabel('height above the waterline')
    ax.set_title('Stormy Weather, frames 1 (stern) to 13 (bow), 1 unit = %g mm. Blue convex, red hollow' % MM_UNIT)
    fg.savefig(fOut, dpi=130, bbox_inches='tight')
    print('plot to ' + fOut)


if __name__ == "__main__":
    fName = HERE + '/' + 'StormyWeather'
    nFrms = list(range(1, 14))      # frames to be drawn

    if not os.path.exists(os.path.join(HERE, REF)):
      mkRef(os.path.join(HERE, REF))
    AcCntr.bgImg = REF
    acCntr = AcCntr(fName, readFrmData(fName, rdCntr=True))
    ax = AcGlobal.AcGlobal.getAx()

    frames = []
    for nFrm in nFrms:
      names = mkFrame(fName, nFrm, acCntr)
      prnFrame(names)
      for cName in names:
        frames.append((nFrm, cName))
        x, z = acCntr.get_cntr(cName)[-1]['vEv']
        ax.text(x, z-9, str(nFrm), color='Red', fontsize=6, ha='center', va='top',
                bbox=dict(facecolor='White', edgecolor='none', pad=0.5))

    lblCntr(ax)
    fPlotName = f'{fName}_cntr_plot.png'
    AcGlobal.AcGlobal.getFg().savefig(fPlotName, dpi=200)
    print('plot to ' + fPlotName)
    pltBody(frames, f'{fName}_body_plot.png')
