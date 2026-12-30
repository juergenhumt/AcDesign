#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Builds the frames of the input file from the geometry classes of AcCntr
(DmyInit, Line, Circle) instead of AcFrame16.AcFrame.

Each station of a frame becomes a contour of its own in AcCntr.cntData,
e.g. 'f1_795'. It starts at the top on the center line and runs clockwise
down to the lower corner. Every segment of the input becomes exactly one
object. As in AcFrame16 the half frame is drawn at its station:
abscissa = x + y, ordinate = zl + z.

From AcFrame16 only the routines that read the input file are used.
Input files up to Corben_zy80 (with auxiliary fc circles at the corners)
need the version of this script with the tag v1-zy80BAK122726Snap1738.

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

from math import asin, atan2, cos, sin, sqrt, degrees, radians
import os
import re
import numpy as np

import AcGlobal
from AcCntr import AcCntr, DmyInit, Line, Circle
from AcFrame16 import readFrmData, inpLnTkn, mkAcDat


DIR = {"r": 1, "l": -1}     # turning direction, sign of the radius


def readFrmLine(fName, nFrm):
    # return the tokens of frame nFrm without creating an AcFrame
    with open(fName + '.csv', 'r') as inpF:
      for inpLine in inpF:
        # frame lines start with a digit, everything else is header or contour
        if not inpLine[0].isdigit():
          continue
        tmpDt = inpLnTkn(inpLine)
        if int(tmpDt[0]) == nFrm:
          return mkAcDat(tmpDt, nFrm)
    raise ValueError(f'frame {nFrm} not found in {fName}.csv')


def getSegs(acDat):
    # unscaled segments of the frame, y and z are relative to the frame origin
    #   ls   straight line, y and z are its end point. Next to a circle (fc) it is
    #        tangent to this circle. If fc is behind it, y and z are not used
    #   tc   arc, y and z are its end point. Three letters behind tc give the turning
    #        direction (l, r) of the segment before it, of the arc itself and of the
    #        segment behind it, travelling from the top to the bottom: tcrrr, tclrl, ..
    #        With the radius 0 it is calculated such that the arc ends vertically
    #        Next to a circle (fc) it is tangent to this circle instead of starting
    #        or ending in a point. If fc is behind it, y and z are not used
    #   fc   circle with fixed center y, z. It is left on the tangent to the end
    #        of the line behind it or where the tangent arc (tc) behind it starts
    #        Its direction is taken from the arcs next to it. Between lines it turns
    #        right, fcl turns left
    # q is the direction: 1 turning right, -1 turning left
    # swC is the contour that a sw<contour> item assigns to the segment before it
    #   ls, tc   the z of the end point is taken from the contour
    #   fc       fcsw<contour>  the center is moved up/down to the contour
    #            sw<contour>    only first segment: the radius is adapted such
    #                           that the line behind it starts on the contour
    y0, z0 = acDat[1][0], acDat[1][1]
    segs = []
    for k in range(4, len(acDat)-1, 2):
      rAlf, yz = acDat[k], acDat[k+1]
      if 'sw' in str(yz[-1]):
        kind, segs[-1]["swC"] = yz[-1].split('sw')
        segs[-1]["swFc"] = 'fc'==kind
        continue
      if not re.fullmatch('ls|fc[lr]?|tc[lr]{3}', yz[2]):
        raise NotImplementedError(f'segment type {yz[2]} is not implemented')
      if 'fc'==yz[2][0:2] and 0.0==rAlf[0]:
        raise ValueError('circle with radius 0: this input file needs the older version '
                         'of the script (tag v1-zy80BAK122726Snap1738)')
      segs.append({"r": rAlf[0], "y": yz[0]-y0, "z": yz[1]-z0, "sTyp": yz[2][0:2],
                   "seq": yz[2][2:], "scR": yz[3], "swC": None, "swFc": False})

    for k, sg in enumerate(segs):
      sg["q"] = 1
      if 'tc'==sg["sTyp"]:
        sg["q"] = DIR[sg["seq"][1]]
      elif 'fc'==sg["sTyp"]:
        # direction from fcl/fcr and from the arcs before and behind it
        ds = set(sg["seq"])
        if k > 0 and 'tc'==segs[k-1]["sTyp"]:
          ds.add(segs[k-1]["seq"][2])
        if k+1 < len(segs) and 'tc'==segs[k+1]["sTyp"]:
          ds.add(segs[k+1]["seq"][0])
        if len(ds) > 1:
          raise ValueError(f'segment {k+1}: contradictory turning directions for this circle')
        if ds:
          sg["q"] = DIR[ds.pop()]

    for k, sg in enumerate(segs):
      if sg["swC"] and 'fc'==sg["sTyp"] and k > 0 and not sg["swFc"]:
        raise ValueError(f'segment {k+1}: sw{sg["swC"]} behind a circle, use fcsw{sg["swC"]} or a corner. '
                         'Input files up to Corben_zy80 need the older version of the script '
                         '(tag v1-zy80BAK122726Snap1738)')
      if sg["swC"] and 'fc'!=sg["sTyp"] and k+1 < len(segs) and 'fc'==segs[k+1]["sTyp"]:
        raise ValueError(f'segment {k+1}: sw{sg["swC"]} has no effect, the segment ends at the circle behind it')
    return segs


def getCntrZ(cName, x):
    # ordinate of contour cName at x. AcCntr.getSeg only knows y, zu and zl.
    # Behind its end the contour is extended by its last segment
    cSegs = AcCntr.get_cntr(cName)[1:]
    if x < cSegs[0]['vSv'][0]:
      raise ValueError(f'x= {x} is in front of contour {cName}')
    for cS in cSegs:
      if x <= cS['vEv'][0]:
        break
    else:
      print(f"contour {cName} ends at x= {cS['vEv'][0]:.1f}, extended to {x:g}")
    return cS['obj'].getYZ(x, cS)


def fitTopArc(vC, r, vT, z):
    # change the radius of the first arc such that its tangent through vT starts
    # at the height z. The highest point of the arc is kept.
    zTop = vC[1] + r
    if z >= zTop:
      raise ValueError(f'start of line is {z-zTop:.2f} above the top of the frame')
    for j in range(100):
      rOld = r
      if np.hypot(vT[0]-vC[0], vT[1]-zTop+r) < r:
        raise ValueError(f'start of line {zTop-z:.2f} below the top of the frame is too low, '
                         f'the first arc would be wider than the end of the line')
      alf = tngAngl(np.array([vC[0], zTop - r]), r, vT)
      r = (zTop - z)/(1 - sin(radians(alf)))
      if abs(r - rOld) < 1.0e-10:
        return [np.array([vC[0], zTop - r]), r]
    raise ValueError('no radius found for the first arc')


def sclSegs(segs, scY, scZ, h, x, zl):
    # scale the segments and move them to the station x
    #   vP  end point (ls, tc) or center (fc),  r  radius
    fR = {"y": scY, "z": scZ, "n": 1.0}
    v0 = np.array([x, zl])
    out = []
    for k, sg in enumerate(segs):
      vP = v0 + np.array([scY*sg["y"], scZ*sg["z"]])
      r = fR[sg["scR"]]*sg["r"]
      if sg["swC"] and ('fc'!=sg["sTyp"] or sg["swFc"]):
        vP[1] = getCntrZ(sg["swC"], x)
      elif 'fc'==sg["sTyp"] and 0==k:
        # the first circle touches the top of the box, i.e. zu. With sw<contour> behind
        # it (radius adapted below) only the unscaled one does: scaled it is exactly
        # at zu only if r is scaled with z
        vP[1] = zl + scZ*h - sg["q"]*(scZ*sg["r"] if sg["swC"] else r)
      out.append({"sTyp": sg["sTyp"], "vP": vP, "r": r, "q": sg["q"]})

    sg = segs[0]
    if 'fc'==sg["sTyp"] and sg["swC"] and not sg["swFc"]:
      if len(segs) < 2 or 'ls'!=segs[1]["sTyp"] or (len(segs) > 2 and 'fc'==segs[2]["sTyp"]):
        raise NotImplementedError('sw<contour> behind the first circle needs a line (ls) to a corner')
      if sg["q"] < 0:
        raise NotImplementedError('sw<contour> behind the first circle: it has to turn right')
      out[0]["vP"], out[0]["r"] = fitTopArc(out[0]["vP"], out[0]["r"], out[1]["vP"], getCntrZ(sg["swC"], x))
    return out


def tngArc(vA, qA, vC, qC, r, qB):
    # arc with radius r and direction qB (1 right, -1 left) that is tangent to the
    # circles A and C with the centers vA, vC. qA, qC are their radii, negative if
    # they turn left. With the radius 0, A or C is a point, in which the arc
    # starts or ends. Returns radius, slope at the start and sweep of the arc
    dV = vC - vA;  d = sqrt(dV @ dV)
    if 0.0==d:
      raise ValueError('tangent arc between two circles with the same center')
    if 0.0==r:
      # the arc ends vertically, i.e. runs smoothly into the side of the fuselage
      if not 0.0==qA==qC:
        raise ValueError('an arc with radius 0 needs a corner at both ends, not a circle (fc)')
      if qB*dV[0] <= 0 or dV[1] >= 0:
        raise ValueError('radius 0 needs an end point that is lower and further '
                         + ('outside' if qB > 0 else 'inside'))
      r = d**2/(2*abs(dV[0]))
    # The center of a circle is at p + q*n, n is the normal on the right hand side
    # of the path in p. A and B have p and n in common where they touch, so
    # vB - vA = (qB - qA)*n
    qB = qB*r
    dA = qB - qA;   dC = qB - qC
    if abs(dA) < 1.0e-9 or abs(dC) < 1.0e-9:
      raise ValueError(f'the tangent arc has the same radius {r:.2f} and direction as the circle it touches')
    e = (dA**2 - dC**2 + d**2)/(2*d)
    w = dA**2 - e**2
    if w < 0:
      raise ValueError(f'no tangent arc with r= {r:.2f}, distance of its ends is {d:.2f}')
    u = dV/d
    # there are two solutions on both sides of A -> C, their sweeps add up to 360
    res = []
    for sg in (1, -1):
      vB = vA + e*u + sg*sqrt(w)*np.array([u[1], -u[0]])
      alfS = angl((vB - vA)/dA) + 90
      alfE = angl((vB - vC)/dC) + 90
      res.append((((alfS - alfE)*np.sign(qB)) % 360, alfS))
    sweep, alfS = min(res)
    return r, alfS, sweep


def angl(v):
    return degrees(atan2(v[1], v[0]))


def tngAngl(vC, r, vT):
    # angle of the radius vector at which the tangent of a clockwise circle
    # passes through the point vT, -180 <= angle < 180
    vCT = vT - vC
    q = vCT @ vCT - r**2
    if q < 0:
      raise ValueError(f'no tangent, end point of line is inside circle r= {r:.2f}')
    return (angl(vCT) + degrees(atan2(sqrt(q), r)) + 180) % 360 - 180


def clcSweep(alfS, alfE, q, k):
    # sweep of a circle with direction q between two slopes
    sweep = (q*(alfS - alfE)) % 360
    if sweep > 360 - 1.0e-6:
      sweep = 0.0        # rounding error
    if sweep > 270:
      raise ValueError(f"segment {k+1} would have to turn {'left' if q > 0 else 'right'}")
    return sweep


def tngLine(vA, qA, vC, qC):
    # line that is tangent to the circles A and C (qA, qC see tngArc, 0 for a point)
    # Returns length and slope
    dV = vC - vA;  d = sqrt(dV @ dV)
    if d <= abs(qC - qA):
      raise ValueError('no tangent line, one circle or point lies inside of the other circle')
    # vC - vA = L*t + (qC - qA)*n, t is the direction of the line, n its normal
    return sqrt(d**2 - (qC - qA)**2), angl(dV) + degrees(asin((qC - qA)/d))


def turnTo(cS, slope):
    # segment cS with another slope at its end: the next segment starts at a corner
    return dict(cS, alfE=slope)


def solveSeg(segs, k, vS):
    # solve the line or tangent arc k, returns length or radius, slope at its start
    # and the sweep. The segments before and behind it are either circles (fc), to
    # which it is tangent, or it starts at the point vS / ends at its end point
    sg = segs[k]
    (vA, qA), (vC, qC) = (vS, 0.0), (sg["vP"], 0.0)
    if k > 0 and 'fc'==segs[k-1]["sTyp"]:
      vA, qA = segs[k-1]["vP"], segs[k-1]["q"]*segs[k-1]["r"]
    if k+1 < len(segs) and 'fc'==segs[k+1]["sTyp"]:
      vC, qC = segs[k+1]["vP"], segs[k+1]["q"]*segs[k+1]["r"]
    if 'ls'==sg["sTyp"]:
      return *tngLine(vA, qA, vC, qC), 0.0
    return tngArc(vA, qA, vC, qC, sg["r"], sg["q"])


def mkFrmCntr(cName, segs, vTop, ax):
    # create the contour cName, one object for each scaled segment
    AcCntr.cntData[cName] = [];  AcCntr.cntData['n'+cName] = 0
    AcCntr.set_cDir(cName)

    if 'fc'==segs[0]["sTyp"]:
      vTop = segs[0]["vP"] + np.array([0.0, segs[0]["q"]*segs[0]["r"]])
    obj = DmyInit(vTop[0], vTop[1], 0.0)

    for k, sg in enumerate(segs):
      cSp = obj.getDat(cName)
      if 'ls'==sg["sTyp"]:
        d, slope, _ = solveSeg(segs, k, cSp["vEv"])
        obj = Line(0.0, 0.0, 0.0, 0.0, cSp, d=d, alfS=slope, asm="False")
      elif 'tc'==sg["sTyp"]:
        r, slope, sweep = solveSeg(segs, k, cSp["vEv"])
        obj = Circle(0.0, 0.0, r, 0.0, sweep, turnTo(cSp, slope), dStr='r' if sg["q"] > 0 else 'l')
      else:
        if k==len(segs)-1:
          slope = 180.0      # to the center line, a circle turning right ends at its lowest point
        elif 'fc'!=segs[k+1]["sTyp"]:
          slope = solveSeg(segs, k+1, None)[1]
        else:
          raise NotImplementedError(f'segment {k+1}: two circles (fc) need an arc (tc) or a line (ls) between them')
        obj = Circle(0.0, 0.0, sg["r"], 0.0, clcSweep(cSp["alfE"], slope, sg["q"], k), cSp,
                     dStr='r' if sg["q"] > 0 else 'l')
      obj.plot(ax)


def mkFrame(fName, nFrm, acCntr):
    # create frame nFrm at all of its stations, returns the contour names
    acDat = readFrmLine(fName, nFrm)
    h, b = acDat[2][0], acDat[2][1]
    segs = getSegs(acDat)
    ax = AcGlobal.AcGlobal.getAx()

    names = []
    for x in acDat[1][2:]:
      y, zu, zl = acCntr.get3(x)
      cName = f'f{nFrm}_{x:g}'
      mkFrmCntr(cName, sclSegs(segs, 2*y/b, (zu-zl)/h, h, x, zl), np.array([x, zu]), ax)
      ax.plot(x, zl, marker='x', color='Red')
      names.append(cName)
    return names


def lblCntr(ax):
    # write the names of the additional contours z1, z2, .. at their start
    for cName, cSegs in AcCntr.cntData.items():
      if cName[0]=='z' and cName[1:].isdigit() and cSegs:
        xS, zS = cSegs[0]['vEv']
        ax.text(xS-6, zS, cName, color='Red', fontsize=6, ha='right', va='center',
                bbox=dict(facecolor='White', edgecolor='none', pad=0.5))


def prnFrame(names):
    for cName in names:
      print(f'\n{cName}\n typ        R    sweep     alfS     alfE        xS        zS        xE        zE    length')
      for cS in AcCntr.get_cntr(cName)[1:]:
        print("  %s %8.2f %8.2f %8.2f %8.2f %9.2f %9.2f %9.2f %9.2f %9.2f"
              % (cS["sTyp"], cS.get("r", 0.0), cS.get("fhi", 0.0), cS["alfS"], cS["alfE"], *cS["vSv"], *cS["vEv"],
                 np.hypot(*(cS["vEv"]-cS["vSv"])) if 'ln'==cS["sTyp"] else radians(cS["fhi"])*cS["r"]))


if __name__ == "__main__":
    fDir = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'corben')
    fName = fDir + '/' + 'Corben_zy90'
    nFrms = [1, 2, 3, 4, 5, 6]      # frames to be drawn

    acCntr = AcCntr(fName, readFrmData(fName, rdCntr=True))
    for nFrm in nFrms:
      names = mkFrame(fName, nFrm, acCntr)
      prnFrame(names)

    lblCntr(AcGlobal.AcGlobal.getAx())
    fPlotName = f'{fName}_cntr_plot.png'
    AcGlobal.AcGlobal.getFg().savefig(fPlotName, dpi=200)
    print('plot to ' + fPlotName)
