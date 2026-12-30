# -*- coding: utf-8 -*-
"""
Skin of the Arado Ar 76 as grids of points, one side of the fuselage (y >= 0).

The outlines of the formers are divided into parts and each part into points at the
same fractions of its length. Between the formers the points are interpolated, relative
to the width and the height of the section. The sections are then scaled to the contours
y, zu and zl, so the skin follows them at every station.

  front       cowl to former 6, closed over the cockpit
  body, deck  former 6 to the step at the tailplane, below and above the crease beside
              headrest and turtle deck. They begin at X_REAR in front of former 6
  tail, top   from the step to the tail cone, side and flat upper side
  cone, ctop  the same for the tail cone, which becomes elliptic at its end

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
from scipy.interpolate import PchipInterpolator

# the shared modules are in the directory above
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from AcCntr import AcCntr
from AcFreeCad import yCenter

X_REAR = 628.0             # front end of body and deck, in front of the edge of the opening
CREASE = 2                 # number of elements of the formers 6 to 9 above the crease
N_FRONT, N_BODY, N_DECK, N_TOP = 45, 33, 13, 5       # points of a section


def elemPnts(cS, n=60):
    # points on a segment of a contour or frame
    vS, vE = np.array(cS['vSv'], float), np.array(cS['vEv'], float)
    f = np.linspace(0, 1, n)
    if 'cr'==cS['sTyp']:
      vC = np.array(cS['vC'], float)
      a0 = np.arctan2(*(vS - vC)[::-1])
      w = a0 + np.radians(cS['fhi'])*(1 if 'l'==cS['dStr'] else -1)*f
      return np.c_[vC[0] + cS['r']*np.cos(w), vC[1] + cS['r']*np.sin(w)]
    return vS + np.outer(f, vE - vS)


def cntrPnts(cName, first=0, last=None):
    return np.vstack([elemPnts(cS) for cS in AcCntr.cntData[cName][1:][first:last]])


def getZ(cName, x, behind=False):
    # Ordinate of a contour. At a step the one in front of it, or behind it
    p = cntrPnts(cName)
    d = np.diff(p[:, 0]) > 1.0e-6
    a, b = p[:-1][d], p[1:][d]
    j = np.nonzero((a[:, 0] <= x + 1.0e-6) & (b[:, 0] >= x - 1.0e-6))[0]
    j = j[-1] if behind else j[0]
    return a[j, 1] + (b[j, 1] - a[j, 1])*(x - a[j, 0])/(b[j, 0] - a[j, 0])


def former(nFrm, first=0, last=None):
    # part of the half outline of a former from the bottom upwards: station, (y, z)
    cName = [c for c in AcCntr.cntData if c.startswith(f'f{nFrm}_')][0]
    x = AcCntr.cntData[cName][0]['vEv'][0]
    return x, cntrPnts(cName, first, last)[::-1] - [x, 0]


def divide(p, n):
    # n points at equal distances along the line p
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(p, axis=0).T))]
    f = np.linspace(0, s[-1], n)
    return np.c_[np.interp(f, s, p[:, 0]), np.interp(f, s, p[:, 1])]


def corners():
    # corners of the opening and the points on the center line above them, (x, z)
    door = AcCntr.cntData['zd'][1:]
    vF, vR = np.array(door[0]['vSv'], float), np.array(door[-1]['vEv'], float)
    zu = AcCntr.cntData['zu'][1:]
    front = [cS['vSv'] for cS in zu if np.hypot(*(cS['vEv'] - vF)) < 0.1]
    rear = [cS['vEv'] for cS in zu if np.hypot(*(cS['vSv'] - vR)) < 0.1 and cS['vEv'][1] > vR[1] + 1]
    if len(front) != 1 or len(rear) != 1:
      raise ValueError('zu does not pass through the first and the last point of zd')
    return vF, vR, np.array(front[0], float), np.array(rear[0], float)


class Part:
    """ part of the skin between several stations, box(x) returns half width, zl and zu """

    def __init__(self, sects, box, n):
      # sects: list of (station, points of the outline)
      rel = []
      for x, p in sects:
        b, zl, zu = box(x)
        rel.append(np.c_[p[:, 0]/b, (p[:, 1] - zl)/(zu - zl)] if len(p)==n else
                   divide(p, n)/[b, zu - zl] - [0, zl/(zu - zl)])
      self.box = box
      self.shape = PchipInterpolator([x for x, p in sects], np.array(rel), axis=0)

    def section(self, x):
      # beyond the first and the last former their shape is used
      b, zl, zu = self.box(x)
      return self.shape(np.clip(x, self.shape.x[0], self.shape.x[-1]))*[b, zu - zl] + [0, zl]

    def grid(self, xs):
      return np.array([[(x, max(y, 0.0), z) for y, z in self.section(x)] for x in xs])


def stations(marks, dx):
    # stations at distances of about dx that include all marks
    xs = [marks[0]]
    for a, b in zip(marks[:-1], marks[1:]):
      xs += list(np.linspace(a, b, max(int(round((b - a)/dx)), 1) + 1)[1:])
    return np.array(xs)


def halfB(x):
    return getZ('y', x) - yCenter(x)


class Skin:

    def __init__(self):
      vF, vR, vFt, vRt = self.corners = corners()
      frm = {n: former(n) for n in range(1, 11)}
      x5, x6, x9, x10 = [frm[n][0] for n in (5, 6, 9, 10)]
      self.x6 = x6

      # corner between spinner and cowl: the short element that turns zu, zl and y there
      xNose = [cS['vEv'][0] for c in ('zu', 'zl', 'y') for cS in AcCntr.cntData[c][1:]
               if cS['vEv'][0] < frm[1][0] and np.hypot(*(cS['vEv'] - cS['vSv'])) < 0.01]
      self.xNose = max(xNose) + 0.02
      # step at the tailplane: the vertical element of zu behind former 9
      self.xStep = [cS['vEv'][0] for cS in AcCntr.cntData['zu'][1:]
                    if cS['vEv'][0] > x9 and abs(cS['vEv'][0] - cS['vSv'][0]) < 0.01 and cS['vSv'][1] - cS['vEv'][1] > 1][0]
      # front end of the tail cone: the corner of zu behind former 10
      self.xCone = min(cS['vSv'][0] for cS in AcCntr.cntData['zu'][1:] if cS['vSv'][0] > x10)
      self.xEnd = max(p[0] for p in cntrPnts('zu')) - 0.03

      # upper side of former 6 without the headrest: an arc from the crease to the center line
      body6 = former(6, CREASE)[1]
      (y1, z1), (y2, z2) = body6[-2], body6[-1]
      alf = np.arctan2(z2 - z1, y1 - y2)
      r = y2/np.sin(alf)
      a = np.linspace(alf, 0, 60)[1:]
      dome6 = np.vstack([body6, np.c_[r*np.sin(a), z2 + r*(np.cos(a) - np.cos(alf))]])
      z6 = dome6[-1, 1]

      def boxF(x):
        zu = getZ('zu', x) if x < vFt[0] else np.interp(x, [vFt[0], x6], [vFt[1], z6])
        return halfB(x), getZ('zl', x), zu
      b, zl, zu = boxF(self.xNose)
      a = np.linspace(-np.pi/2, np.pi/2, 181)
      ring = np.c_[b*np.cos(a), 0.5*(zl + zu) + 0.5*(zu - zl)*np.sin(a)]
      self.front = Part([(self.xNose, ring)] + [frm[n] for n in range(1, 6)] + [(x6, dome6)], boxF, N_FRONT)

      # the line of the turtle deck is extended to the front
      slope = (getZ('zu', vRt[0] + 5, True) - vRt[1])/5
      def boxR(x):
        return halfB(x), getZ('zl', x), getZ('zu', x) if x > vRt[0] + 0.01 else vRt[1] + slope*(x - vRt[0])
      self.body = Part([former(n, CREASE) for n in range(6, 10)], boxR, N_BODY)
      self.deck = Part([former(n, 0, CREASE) for n in range(6, 10)], boxR, N_DECK)

      # tail: former 9 cut off at the height behind the step, former 10 without its upper side
      def boxT(x):
        return halfB(x), getZ('zl', x), getZ('zu', x, True)
      zS = getZ('zu', self.xStep, True)
      sect = np.vstack([self.body.section(self.xStep), self.deck.section(self.xStep)[1:]])
      j = np.nonzero(sect[:, 1] < zS)[0][-1]
      f = (zS - sect[j, 1])/(sect[j+1, 1] - sect[j, 1])
      vS = sect[j] + f*(sect[j+1] - sect[j])
      self.step = np.vstack([[0, zS], vS, sect[j+1:]])        # outline of the step, y and z
      side10, top10 = former(10, 1), former(10, 0, 1)
      self.tail = Part([(self.xStep, np.vstack([sect[:j+1], vS])), side10], boxT, N_BODY)
      self.top = Part([(self.xStep, np.array([vS, [0, zS]])), top10], boxT, N_TOP)

      # tail cone: from former 10 to an ellipse with its corner at the same width
      xE = self.xCone + 0.6*(self.xEnd - self.xCone)
      b, zl, zu = boxT(xE)
      yC = side10[1][-1, 0]/halfB(x10)
      a = np.linspace(-np.pi/2, np.arccos(yC), 121)
      ell = lambda a: np.c_[b*np.cos(a), 0.5*(zl + zu) + 0.5*(zu - zl)*np.sin(a)]
      cone = lambda part, q: Part([(self.xCone, part.section(self.xCone)), (xE, q)], boxT, len(part.section(xE)))
      self.cone = cone(self.tail, ell(a))
      self.ctop = cone(self.top, ell(np.linspace(np.arccos(yC), np.pi/2, 31)))

    def fitRear(self, x):
      # In front of former 6 the rear skin gets the width of the front skin at the edge of the opening
      if x >= self.x6:
        return 1.0
      z, body, front = self.corners[1][1], self.body.section(x), self.front.section(x)
      return np.interp(z, front[:, 1], front[:, 0])/np.interp(z, body[:, 1], body[:, 0])

    def grids(self):
      x = {n: former(n)[0] for n in range(1, 11)}
      front = np.r_[self.xNose, self.xNose + (x[1] - self.xNose)*np.array([.03, .07, .13, .21, .31, .43, .57, .71, .85])]
      front = np.r_[front, stations([x[n] for n in range(1, 7)], 20)]
      rear = stations([X_REAR, x[6], x[7], x[8], self.xStep], 20)
      tail = stations([self.xStep, x[10], self.xCone], 20)
      cone = self.xCone + (self.xEnd - self.xCone)*np.sin(np.linspace(0, np.pi/2, 14))
      res = {'front': self.front.grid(front), 'body': self.body.grid(rear), 'deck': self.deck.grid(rear),
             'tail': self.tail.grid(tail), 'top': self.top.grid(tail),
             'cone': self.cone.grid(cone), 'ctop': self.ctop.grid(cone)}
      for name in ('body', 'deck'):
        for row in res[name]:
          row[:, 1] *= self.fitRear(row[0, 0])
      # the last section of the cone is a point
      tip = [self.xEnd, 0.0, 0.5*(getZ('zl', self.xEnd) + getZ('zu', self.xEnd, True))]
      for name in ('cone', 'ctop'):
        res[name][-1] = tip
      return res

    def skinY(self, x, z, rear=False):
      # half-breadth of the skin at the height z, in front of or behind the edge of the opening
      p = np.vstack([self.body.section(x), self.deck.section(x)[1:]]) if rear else self.front.section(x)
      return float(np.interp(z, p[:, 1], p[:, 0]))*(self.fitRear(x) if rear else 1.0)
