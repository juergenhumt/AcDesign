# -*- coding: utf-8 -*-
"""
Battens of the LeO C.301 and the frames on which they stand.

The contours and the frames of the input file are the outside of the covering,
which lies on the battens. The frames from SHRINK_FROM on and e2 are therefore
smaller by the height of the battens: shrinkFrames() replaces them by parallel
curves and keeps the outlines as contours with an 'o' in front of the name.

  b0, b1, ..  battens on the turtle deck, traced in the top view
  s1, s2, ..  battens on the side, traced in the side view
  s<n+1>      batten at the lower corner of the frames, not in the drawing. It stands
              where the outline has turned down by CORNER degrees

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
from AcFrmCntr import getCntrZ

MM_PX = 9.6              # real size in mm of one unit of the drawing (about 104 pixels per meter)
BATTEN_W = 5.0/MM_PX     # width along the outline of the frame
BATTEN_H = 15.0/MM_PX    # height at right angles to the outline
SHRINK_FROM = 5          # first frame that carries battens
CORNER = 60.0


def unfold(cName):
    # returns the function that turns the contour cName back out of the side view
    cSegs = AcCntr.cntData[cName][1:]
    vS = cSegs[0]['vSv']
    vD = cSegs[-1]['vEv'] - vS
    vD = vD/np.hypot(*vD)
    vN = np.array([-vD[1], vD[0]])      # outward, the frames start at the top and run clockwise

    def to3D(x, z):
      v = np.array([x, z]) - vS
      vP = vS + (v @ vD)*vD             # point on the axis of the frame
      return vP[0], v @ vN, vP[1]
    return to3D


def frmTo3D(cName):
    # function that converts the drawing coordinates of a frame into x, y, z
    if 'e' in cName:
      return unfold(cName)
    xF = AcCntr.cntData[cName][0]['vEv'][0]
    return lambda x, z: (xF, x - xF, z)


def slopeV(alf):
    return np.array([np.cos(np.radians(alf)), np.sin(np.radians(alf))])


def normal(alf):
    # normal on the left hand side of the direction alf, i.e. outward
    t = slopeV(alf)
    return np.array([-t[1], t[0]])


# ---------------------------------------------------------------- parallel frames

def cross(a, b, vNear):
    # intersection of two elements that is next to vNear
    # line: (point, direction, None), circle: (center, None, radius)
    if a[2] is None and b[2] is None:
      s = np.linalg.solve(np.array([a[1], -b[1]]).T, b[0] - a[0])
      return a[0] + s[0]*a[1]
    if b[2] is None:
      a, b = b, a
    if a[2] is None:
      vP, vD = a[0], a[1]
      w = b[2]**2 - np.cross(vD, b[0] - vP)**2
      vP = vP + ((b[0] - vP) @ vD)*vD
    else:
      d = np.hypot(*(b[0] - a[0]))
      u = (b[0] - a[0])/d
      e = (a[2]**2 - b[2]**2 + d**2)/(2*d)
      vP, vD, w = a[0] + e*u, np.array([-u[1], u[0]]), a[2]**2 - e**2
    if w < -1.0e-6:
      raise ValueError('neighbouring elements of the smaller frame do not intersect')
    w = np.sqrt(max(w, 0.0))
    return min((vP + w*vD, vP - w*vD), key=lambda v: np.hypot(*(v - vNear)))


def parallel(cSegs, h):
    """
    Parallel curve inside of a frame at the distance h. A line at the start that ends
    at a corner only closes a frame at a cockpit, it keeps its height.
    """
    vS, vE = cSegs[1]['vSv'], cSegs[-1]['vEv']
    axis = (vS, (vE - vS)/np.hypot(*(vE - vS)), None)
    elems = []          # element, end point of the outline moved inwards, tangent to the next one, segment
    for k, cS in enumerate(cSegs[1:], 1):
      vN = normal(cS['alfE'])
      tng = k+1 < len(cSegs) and abs((cSegs[k+1]['alfS'] - cS['alfE'] + 180) % 360 - 180) < 1.0e-6
      if 'cr'==cS['sTyp']:
        r = cS['r'] - (h if 'r'==cS['dStr'] else -h)
        if r <= 1.0e-6:
          raise ValueError(f"radius {cS['r']:.2f} is too small for battens with a height of {h:.2f}")
        elem = (cS['vC'], None, r)
      else:
        d = 0.0 if 1==k and not tng else h
        elem = (cS['vSv'] - d*vN, slopeV(cS['alfE']), None)
      elems.append([elem, cS['vEv'] - h*vN, tng, cS])

    pnts = [cross(axis, elems[0][0], vS)]
    for a, b in zip(elems[:-1], elems[1:]):
      pnts.append(a[1] if a[2] else cross(a[0], b[0], a[1]))
    pnts.append(cross(axis, elems[-1][0], vE))

    out = [dict(cSegs[0], vEv=pnts[0])]
    for (elem, _, _, cS), vA, vB in zip(elems, pnts[:-1], pnts[1:]):
      new = dict(cS, vSv=vA, vEv=vB)
      if elem[2] is not None:
        q = 1 if 'r'==cS['dStr'] else -1
        alf = [np.degrees(np.arctan2(*(v - elem[0])[::-1])) for v in (vA, vB)]
        new.update(r=elem[2], alfS=alf[0] - 90*q, alfE=alf[1] - 90*q, fhi=(q*(alf[0] - alf[1])) % 360)
        if new['fhi'] > 180:
          raise ValueError('element of the smaller frame runs backwards')
      out.append(new)
    return out


def shrinkFrames():
    # all frames must have been created before. Returns the names of the smaller frames
    names = [c for c in AcCntr.cntData if 'e2'==c or
             ('f'==c[0] and c[1].isdigit() and int(c[1:].split('_')[0]) >= SHRINK_FROM)]
    for cName in names:
      AcCntr.cntData['o'+cName] = AcCntr.cntData[cName]
      AcCntr.cntData[cName] = parallel(AcCntr.cntData['o'+cName], BATTEN_H)
    return names


# ---------------------------------------------------------------- battens

def segPnt(cS, f):
    # point and direction of travel at the fraction f of a segment
    if 'cr'==cS['sTyp']:
      q = 1 if 'r'==cS['dStr'] else -1
      alf = cS['alfS'] - q*f*cS['fhi']
      return cS['vC'] + q*cS['r']*normal(alf), alf
    return cS['vSv'] + f*(cS['vEv'] - cS['vSv']), cS['alfE']


def findPnt(cName, func):
    """
    First point of a frame, from the top, at which func(x, y, z) changes its sign.
    Returns the point, the outward normal and the direction along the outline (3D)
    """
    to3D = frmTo3D(cName)
    for cS in AcCntr.cntData[cName][1:]:
      f = np.linspace(0.0, 1.0, 41)
      v = np.array([func(*to3D(*segPnt(cS, a)[0])) for a in f])
      for i in range(40):
        if v[i]*v[i+1] <= 0.0 and v[i] != v[i+1]:
          a, b = f[i], f[i+1]
          for _ in range(60):
            c = 0.5*(a + b)
            if func(*to3D(*segPnt(cS, c)[0]))*v[i] > 0.0:
              a = c
            else:
              b = c
          vP, alf = segPnt(cS, b)
          return vectors(to3D, vP, normal(alf))
    raise ValueError(f'batten does not cross the frame {cName}')


def vectors(to3D, vP, vN):
    p = np.array(to3D(*vP))
    return p, np.array(to3D(*(vP + vN))) - p, np.array(to3D(*(vP + [vN[1], -vN[0]]))) - p


def findCorner(cName):
    # point of a frame at which the outline has turned down by CORNER degrees, or the corner there
    to3D = frmTo3D(cName)
    cSegs = AcCntr.cntData[cName][1:]
    aX = np.degrees(np.arctan2(*(cSegs[-1]['vEv'] - cSegs[0]['vSv'])[::-1]))   # axis, downward
    alfC = aX - CORNER                                # slope of the outline at this point
    turn = lambda alf: (alf - alfC + 180) % 360 - 180         # positive in front of this point
    for cS in cSegs:
      if turn(cS['alfS']) <= 0.0:
        return vectors(to3D, cS['vSv'], normal(alfC))
      if turn(cS['alfE']) <= 0.0:
        vP, _ = segPnt(cS, turn(cS['alfS'])/cS['fhi'])
        return vectors(to3D, vP, normal(alfC))
    raise ValueError(f'no lower corner in {cName}')


def getBattens():
    """
    Returns {name: [(p, n, t), ..]} with one entry for each frame, call shrinkFrames
    before. p is the point on the smaller frame on which the batten stands, n the
    outward normal and t the direction along the frame, all of them x, y, z.
    An end between two frames is interpolated between them.
    """
    frms = sorted((AcCntr.cntData[c][0]['vEv'][0], c) for c in AcCntr.cntData
                  if 'o'+c in AcCntr.cntData)
    h = BATTEN_H
    battens = {}
    for bName in [c for c in AcCntr.cntData if c[0] in 'bs' and c[1:].isdigit()]:
      cSegs = AcCntr.cntData[bName]
      xS, xE = cSegs[0]['vEv'][0], cSegs[-1]['vEv'][0]
      res = []
      if 's'==bName[0]:
        for x, cName in frms:
          p, n, t = findPnt('o'+cName, lambda x, y, z: z - getCntrZ(bName, x))
          res.append((p - h*n, n, t))
      else:
        obj, cS = cSegs[1]['obj'], cSegs[1]
        yB = lambda x: abs(obj.getYZ(x, cS) - yCenter(x))
        i = max(k for k, f in enumerate(frms) if f[0] < xS+0.01)
        j = min(k for k, f in enumerate(frms) if f[0] > xE-0.01)
        for x, cName in frms[i:j+1]:
          if yB(x) < 0.05:           # on the center line
            z = AcCntr.cntData['o'+cName][0]['vEv'][1]
            p, n, t = np.array([x, 0.0, z]), np.array([0.0, 0.0, 1.0]), np.array([0.0, 1.0, 0.0])
          else:
            p, n, t = findPnt('o'+cName, lambda x, y, z: y - yB(x))
          res.append((p - h*n, n, t))
        if xE < frms[j][0]-0.01:
          f = (xE - frms[j-1][0])/(frms[j][0] - frms[j-1][0])
          p, n, t = ((1-f)*a + f*b for a, b in zip(res[-2], res[-1]))
          res[-1] = (p, n/np.linalg.norm(n), t/np.linalg.norm(t))
      battens[bName] = res
    nS = sum('s'==b[0] for b in battens)
    battens[f's{nS+1}'] = [findCorner(cName) for x, cName in frms]
    return battens
