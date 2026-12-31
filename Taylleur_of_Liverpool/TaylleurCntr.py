"""
Contours and frames of the iron ship Tayleur of Liverpool.

mkRef() builds the background image Taylleur_of_Liverpool_ref.png from the
lines drawing: side view and top view are leveled and moved to the ordinates
of the contours. Two plots are written:

Taylleur_of_Liverpool_cntr_plot.png   contours with the frames at their stations
Taylleur_of_Liverpool_body_plot.png   body plan over the drawing, forward frames
                                      on the right side like in the drawing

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
NAME = 'Taylleur_of_Liverpool'
SRC = os.path.join(HERE, NAME + '.jpg')       # not in this repository
REF = NAME + '_ref.png'
W, H = 1445, 912                # size of the drawing area in AcCntr
MM_UNIT = 50.0                  # mm of the real ship per unit of the CSV
Z_REF = 100                     # side view: ordinate of the upper edge of the keel
YC = 600                        # top view: ordinate of the center line
# Pixel of the drawing = matrix * (x, ordinate, 1), measured at the stations (7.5 ft), waterlines (3 ft)
# and buttocks (6 ft) of side view and top view. The body plan has the scale of the top view. The verticals of the drawing lean by 0.5 degrees
SIDE = [[1.31998, 0.01224, 129.74685], [0.00249, -1.32162, 746.08526]]
TOP = [[1.31682, 0.0, 131.18293], [0.00192, -1.2973, 978.97263]]
BODY = [[[1.29727, 0.0116, 993.51676], [0.00234, -1.32212, 747.76113]],      # left half, y negative
        [[1.29726, 0.01664, 995.3482], [0.00234, -1.32143, 747.70637]]]      # right half
ROWS_SIDE, ROWS_TOP = (400, 815), (815, 1000)   # rows of the drawing that are used
STAT1 = 1                       # frame n is station n + STAT1
AFT = 12                        # stations from here on are drawn on the left side of the body plan


def warp(img, mat, w, h, x0, z1, scl):
    # part of the drawing with w * h pixels, left edge x0, upper edge z1, scl pixels per unit
    from PIL import Image      # only needed here
    (a, b, c), (d, e, f) = mat
    x, z = x0 + 0.5/scl, z1 - 0.5/scl
    # pixel centers of the image are at +0.5
    return img.transform((w, h), Image.AFFINE, (a/scl, -b/scl, a*x + b*z + c + 0.5 - 0.5*(a - b)/scl,
                                                d/scl, -e/scl, d*x + e*z + f + 0.5 - 0.5*(d - e)/scl),
                         resample=Image.BICUBIC, fillcolor=255)


def mkRef(fOut):
    if not os.path.exists(SRC):
      return          # without the drawing the plot gets a white background
    from PIL import Image
    img = Image.open(SRC).convert('L')
    big = Image.new('L', (3*W, 3*H), 255)
    for (r0, r1), mat, z in ((ROWS_SIDE, SIDE, Z_REF), (ROWS_TOP, TOP, YC)):
      part = Image.new('L', img.size, 255)
      part.paste(img.crop((0, r0, img.width, r1)), (0, r0))
      part = warp(part, mat, 3*W, 3*H, 0.0, H - z, 3.0)
      big = Image.fromarray(np.minimum(np.array(big), np.array(part)))
    big.resize((W, H), Image.LANCZOS).convert('RGB').save(fOut)


def segPnts(cS, n=60):
    # points on a segment of a contour
    if 'ln'==cS['sTyp']:
      return np.array([cS['vSv'], cS['vEv']])
    vR = cS['vSv'] - cS['vC']
    alf = np.arctan2(vR[1], vR[0]) + (1 if 'l'==cS['dStr'] else -1)*np.radians(cS['fhi'])*np.linspace(0, 1, n)
    return cS['vC'] + cS['r']*np.column_stack([np.cos(alf), np.sin(alf)])


def pltBody(frames, fOut):
    # body plan: ordinate is the height above the keel. Arcs turning right (convex)
    # are blue, arcs turning left (hollow) are red
    fg, ax = plt.subplots(figsize=(12, 11))
    y1, z0, z1, scl = 125, -15, 225, 6
    if os.path.exists(SRC):
      from PIL import Image
      img = Image.open(SRC).convert('L')
      for x0, mat in zip((-y1, 0), BODY):
        ax.imshow(np.array(warp(img, mat, y1*scl, (z1 - z0)*scl, x0, z1, scl)), cmap='gray', vmin=-300, vmax=255,
                  extent=[x0, x0 + y1, z0, z1])
    for nFrm, cName in frames:
      cSegs = AcCntr.cntData[cName]
      x, nStat = cSegs[0]['vEv'][0], nFrm + STAT1
      sd = -1 if nStat >= AFT else 1
      for cS in cSegs[2:]:          # without the deck
        pnts = segPnts(cS)
        col = 'Green' if 'ln'==cS['sTyp'] else 'Blue' if 'r'==cS['dStr'] else 'Red'
        ax.plot(sd*(pnts[:, 0] - x), pnts[:, 1] - Z_REF, color=col, lw=1.1)
      y, z = cSegs[1]['vEv'] - [x, Z_REF]
      # the upper ends are close together, the numbers are staggered
      ax.text(sd*y, z + 3 + 5*(nStat % 3 if y > 90 else 0), str(nStat), color='Black', fontsize=8, ha='center', va='bottom')
    ax.axhline(0, color='Gray', lw=0.6);  ax.axvline(0, color='Gray', lw=0.6)
    ax.set_xlim(-y1, y1);  ax.set_ylim(z0, z1)
    ax.set_aspect('equal')
    ax.set_xlabel('half breadth')
    ax.set_ylabel('height above the keel')
    ax.set_title('Tayleur of Liverpool, stations 2 (bow) to 22 (stern), 1 unit = %g mm. Blue convex, red hollow' % MM_UNIT)
    fg.savefig(fOut, dpi=130, bbox_inches='tight')
    print('plot to ' + fOut)


if __name__ == "__main__":
    fName = HERE + '/' + NAME
    nFrms = list(range(1, 22))      # frames to be drawn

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
        ax.text(x, z-9, str(nFrm + STAT1), color='Red', fontsize=6, ha='center', va='top',
                bbox=dict(facecolor='White', edgecolor='none', pad=0.5))

    lblCntr(ax)
    fPlotName = f'{fName}_cntr_plot.png'
    AcGlobal.AcGlobal.getFg().savefig(fPlotName, dpi=200)
    print('plot to ' + fPlotName)
    pltBody(frames, f'{fName}_body_plot.png')
