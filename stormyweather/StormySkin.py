# -*- coding: utf-8 -*-
"""
Skin of the yawl Stormy Weather as grids of points, one side of the hull (y >= 0),
z is measured from the waterline.

Every frame is divided at two points: where the hollow above the keel begins and where
it ends. Between these points the frames have rows of points at the same fractions of
the length. Along each row the points are interpolated from frame to frame. Finally the
skin is moved to the contours: the deck to y and zu, the lower edge to keelLine.

  side     from the edge of the deck to the end of the hollow, A and F: aft of the lower end of
           the rudder stock and in front of it
  keel     from there to the center line, behind the rudder stock the flat sternpost
  transom  from the center line to frame 1
  rudder   from the rudder stock to the trailing edge (zl)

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

import numpy as np
from scipy.interpolate import PchipInterpolator, make_interp_spline

from AcCntr import AcCntr
from StormyCntr import Z_REF, YC, segPnts

# frames without a hollow: half breadths of the two points at which they are divided
DIVIDE = {1: (25, 5), 2: (35, 6), 3: (42, 6), 12: (22, 6), 13: (12, 3.5)}
N_TOP, N_LOW, N_KEEL = 27, 17, 9       # points between the edge of the deck, the two points and the keel
DX = 17.0                              # distance of the cross sections
ROUND = 14.0                           # rounding of the corner where the rudder stock meets the hull
BLEND = 100.0                          # behind frame 4 the lower part changes to the extended one within this length
T_REAR = 0.35                          # half thickness of the trailing edge of the rudder


def cntrPnts(cName, z0=0.0):
    return np.vstack([segPnts(cS, 200) for cS in AcCntr.cntData[cName][1:]]) - [0, z0]


def line(cName, x, z0=0.0):
    p = cntrPnts(cName, z0)
    return np.interp(x, p[:, 0], p[:, 1])


def divide(p, n):
    # n points at equal distances along the line p
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(p, axis=0).T))]
    f = np.linspace(0, s[-1], n)
    return np.column_stack([np.interp(f, s, c) for c in p.T])


def cutZ(p, z):
    # part of the outline p (from the top downwards) above the height z
    j = np.nonzero(p[:, 1] < z)[0]
    if not len(j):
      return p
    j = j[0]
    f = (z - p[j-1, 1])/(p[j, 1] - p[j-1, 1])
    return np.vstack([p[:j], p[j-1] + f*(p[j] - p[j-1])])


def params(grid, axis):
    # parameters of the rows of a grid: mean distance of the points, 0 to 1
    d = np.linalg.norm(np.diff(grid, axis=axis), axis=2).mean(axis=1-axis)
    t = np.r_[0, np.cumsum(d)]
    return t/t[-1]


def splSurf(grid, u, v, dS=None, dE=None):
    # B-spline surface through the points of the grid: poles, knots with their multiplicities
    # and degrees in both directions. Surfaces with the same parameters u or v and the same
    # points at an edge have exactly the same edge. dS, dE: derivative to u at the start and end
    bc = ([(1, dS)] if dS is not None else [(2, np.zeros(grid.shape[1:]))],
          [(1, dE)] if dE is not None else [(2, np.zeros(grid.shape[1:]))])
    a = make_interp_spline(u, grid, k=3, bc_type=bc)
    b = make_interp_spline(v, np.moveaxis(a.c, 1, 0), k=3)
    knots = [np.unique(s.t, return_counts=True) for s in (a, b)]
    return np.moveaxis(b.c, 1, 0), [k[0] for k in knots], [k[1] for k in knots], [3, 3]


def ruled(p, q, knots, mults, degree):
    # surface between two curves with the poles p and q and the same knots
    return np.stack([p, q], axis=1), [knots, np.array([0.0, 1.0])], [mults, np.array([2, 2])], [degree, 1]


class Skin:

    def __init__(self):
      zl = cntrPnts('zl', Z_REF)
      self.zr = cntrPnts('zr', Z_REF)
      self.xPost = self.zr[-1, 0]                                # lower end of the sternpost
      # the bottom of the hull runs from the counter straight on to the rudder stock
      self.xCount = 219.0                                        # aft end of the rudder
      s = (np.interp(self.xCount, *zl.T) - np.interp(self.xCount - 40, *zl.T))/40
      z0 = np.interp(self.xCount, *zl.T)
      r = (self.zr[-1, 1] - self.zr[0, 1])/(self.zr[-1, 0] - self.zr[0, 0])
      self.xStock = (z0 - self.zr[0, 1] + r*self.zr[0, 0] - s*self.xCount)/(r - s)
      self.zl, self.slope, self.zCount, self.r = zl, s, z0, r

      self.frames = []           # (points of the three parts)
      x4, x5 = [AcCntr.cntData[c][0]['vEv'][0] for n in ('f4_', 'f5_') for c in AcCntr.cntData if c.startswith(n)]
      self.x45 = (x4, float(self.keelLine(x4))), (x5, float(np.interp(x5, *zl.T)))
      names = [c for c in AcCntr.cntData if c[0]=='f' and c[1].isdigit()]
      for c in names:
        self.frames.append(self.parts(int(c[1:].split('_')[0]), c))
      tip = np.array([cntrPnts('zu', Z_REF)[-1, 0], 0.0, cntrPnts('zu', Z_REF)[-1, 1]])
      self.tip = tip
      self.frames.append(np.tile(tip, (N_TOP + N_LOW + N_KEEL - 2, 1)))
      self.frames = np.array(self.frames)                        # frame, row, (x, y, z)
      self.x = self.frames[1:, 0, 0]
      # fraction of the length below the edge of the deck for each row
      d = np.hypot(*np.moveaxis(np.diff(self.frames[1:-1, :, 1:], axis=1), 2, 0))
      s = np.c_[np.zeros(len(d)), np.cumsum(d, axis=1)]
      self.s = (s/s[:, -1:]).mean(0)
      # the transom has another x in each row
      self.rows = [PchipInterpolator(np.r_[self.frames[0, k, 0], self.x], self.frames[:, k, 1:], axis=0)
                   for k in range(self.frames.shape[1])]
      # the lower part from frame 4 on once more, with frame 4 extended down to the keel at the
      # depth of frame 5. This gives smooth waterlines in front of the rudder stock
      i, k = N_TOP - 1, N_TOP + N_LOW - 2
      ext = self.frames[3:-1, i:, 1:].copy()
      ext[0, :k-i+1] = divide(np.vstack([self.frames[3, i:k+1, 1:], ext[1, k-i]]), N_LOW)
      ext[0, k-i:] = ext[1, k-i:]
      self.lower = PchipInterpolator(self.x[2:-1], ext, axis=0)

    def keelLine(self, x):
      # lower edge of the skin: counter, rudder stock, keel, stem
      x = np.asarray(x, float)
      c, st = self.zCount + self.slope*(x - self.xCount), self.zr[0, 1] + self.r*(x - self.zr[0, 0])
      low = 0.5*(c + st - np.sqrt((c - st)**2 + (ROUND*0.5)**2))
      z = np.interp(x, *self.zl.T)
      w = np.clip((x - self.xCount + 25)/25, 0, 1)               # the rounding begins at the counter
      return np.where(x > self.xPost, z, np.where(x < self.xCount, z + w*(low - np.minimum(c, st)), low))

    def lowEdge(self, x):
      # lower edge before the skin is cut off at the rudder stock: between frames 4 and 5 it runs
      # straight down to the keel
      (x4, z4), (x5, z5) = self.x45
      return np.where((x >= x4) & (x < x5), z4 + (z5 - z4)*(x - x4)/(x5 - x4),
                      np.where(x < x4, self.keelLine(x), np.interp(x, *self.zl.T)))

    def parts(self, nFrm, cName):
      # points of a frame from the deck downwards
      cSegs = AcCntr.cntData[cName][2:]          # without the deck
      x = AcCntr.cntData[cName][0]['vEv'][0]
      pnts = lambda segs: np.vstack([segPnts(cS, 200) for cS in segs]) - [x, Z_REF]
      p = pnts(cSegs)
      if nFrm in DIVIDE:
        q = [p[np.nonzero(p[:, 0] > y)[0][-1]] for y in DIVIDE[nFrm]]
      else:
        hol = [k for k, cS in enumerate(cSegs) if 'cr'==cS['sTyp'] and 'l'==cS['dStr']]
        q = [cSegs[hol[0]]['vSv'] - [x, Z_REF], cSegs[hol[-1]]['vEv'] - [x, Z_REF]]
      if 4==nFrm:
        # the lower part is the rudder: the hull ends with the flat sternpost
        p = cutZ(p, float(self.keelLine(x)))
        q[1] = p[-1]
        p = np.vstack([p, [0, p[-1, 1]]])
      j = [int(np.argmin(np.hypot(*(p - v).T))) for v in q]
      a = [divide(p[:j[0]+1], N_TOP), divide(p[j[0]:j[1]+1], N_LOW), divide(p[j[1]:], N_KEEL)]
      a = np.vstack([a[0], a[1][1:], a[2][1:]])
      xs = np.full(len(a), x)
      if 1==nFrm:
        # the transom is inclined, zt is its side view
        side = cntrPnts('zt', Z_REF)[::-1]
        f = (a[:, 1] - a[-1, 1])/(a[0, 1] - a[-1, 1])
        xs = np.interp(side[0, 1] + f*(side[-1, 1] - side[0, 1]), side[:, 1], side[:, 0])
      return np.column_stack([xs, a])

    def raw(self, xs):
      # section with the given x for each row
      return np.array([r(x) for r, x in zip(self.rows, xs)])

    def section(self, xs):
      # section moved to the contours. xs: one x for all rows or one for each
      xs = np.broadcast_to(np.asarray(xs, float), (len(self.rows),))
      p = self.raw(xs)
      i, k, x4 = N_TOP - 1, N_TOP + N_LOW - 2, self.x45[0][0]
      ahead = self.x45[1][0] <= xs[0] < self.x[4]
      if ahead:
        p[i:] = self.lower(xs[0])
      # the lower edge begins at the lower end of the transom
      xL = np.maximum(xs, self.frames[0, -1, 0])
      top = self.rows[0](xs);  low = self.rows[-1](xL)
      dTop = np.column_stack([line('y', xs, YC), line('zu', xs, Z_REF)]) - top
      dLow = self.lowEdge(xL) - low[:, 1]
      # near the stem the whole section is moved, elsewhere only its lower part
      e = np.interp(xs, [self.x[-3], self.x[-2]], [4, 1])
      p = p + dTop*((1 - self.s)**2)[:, None]
      p[:, 1] += dLow*self.s**e
      p[-1, 0] = 0.0
      if x4 < xs[0] < self.xPost - 0.01:
        # cut off at the rudder stock, below it the flat sternpost
        zS = float(self.keelLine(xs[0]))
        q = divide(cutZ(p[i:], zS), N_LOW)
        if not ahead:
          w = np.clip((xs[0] - x4)/BLEND, 0, 1)
          low = self.lower(xs[0])
          w = w*w*(3 - 2*w)
          # connect the upper part to it, the difference fades out up to the edge of the deck
          fade = np.linspace(0, 1, i + 1)[:, None]
          p[:i+1] += w*(low[0] - p[i])*fade**2*(3 - 2*fade)
          q += w*(divide(cutZ(low, zS), N_LOW) - q)
        p[i:k+1] = q
        p[k:] = np.column_stack([np.linspace(q[-1, 0], 0, N_KEEL), np.full(N_KEEL, q[-1, 1])])
      return np.column_stack([xs, np.maximum(p[:, 0], 0.0), p[:, 1]])

    def stations(self):
      xs = []
      marks = np.sort(np.r_[self.x, self.xPost])
      for a, b in zip(marks[:-1], marks[1:]):
        xs += list(np.linspace(a, b, max(int(round((b - a)/DX)), 1) + 1)[:-1])
      return np.r_[xs, self.tip[0]]

    def grids(self):
      xs, k = self.stations(), N_TOP + N_LOW - 2
      x0 = self.frames[0, :, 0]
      aft = [self.section(x0 + f*(self.x[0] - x0)) for f in np.linspace(0, 1, 7)[:-1]]
      grid = np.array(aft + [self.section(x) for x in xs])
      # the last section is a very short one instead of a point, FreeCAD can join the parts better then
      grid[-1] = self.section(self.tip[0] - 0.1)
      n = len(aft) + int(np.argmin(np.abs(xs - self.xPost)))
      res = {'sideA': grid[:n+1, :k+1], 'sideF': grid[n:, :k+1], 'keelA': grid[:n+1, k:], 'keelF': grid[n:, k:]}
      # transom: from its center line to frame 1
      edge = grid[0]
      zS = cntrPnts('zu', Z_REF)[0]
      f = (edge[:, 2] - edge[-1, 2])/(edge[0, 2] - edge[-1, 2])
      zC = edge[-1, 2] + f*(zS[1] - edge[-1, 2])
      mid = np.column_stack([np.interp(-zC, -self.zl[:300, 1], self.zl[:300, 0]), 0*zC, zC])
      q = np.linspace(0, 1, 9)
      res['transom'] = np.array([np.column_stack([a[0] + (b[0] - a[0])*q**3, b[1]*q, a[2] + (b[2] - a[2])*q*q])
                                 for a, b in zip(mid, edge)])
      return res

    def surfaces(self):
      # the skin and the transom as B-spline surfaces, see splSurf
      g = self.grids()
      side = np.concatenate([g['sideA'], g['sideF'][1:]])
      n = len(g['sideA']) - 1
      u, v, w = params(side, 0), params(side, 1), params(g['keelF'][:-1], 1)
      # common tangents at the joint between the parts A and F, at the keel there is a corner
      dS = make_interp_spline(u, side, k=3).derivative()(u[n])
      dA, dF = [make_interp_spline(t, p, k=3).derivative()(u[n]) for t, p in ((u[:n+1], g['keelA']), (u[n:], g['keelF']))]
      dA[0] = dF[0] = dS[-1]
      t = g['transom']
      return {'sideA': splSurf(g['sideA'], u[:n+1], v, None, dS), 'sideF': splSurf(g['sideF'], u[n:], v, dS),
              'keelA': splSurf(g['keelA'], u[:n+1], w, None, dA), 'keelF': splSurf(g['keelF'], u[n:], w, dF),
              'transom': splSurf(t, params(t, 0), params(t, 1))}

    def rudderSurf(self):
      # the side of the rudder and the surfaces that close it: front, rear, top and bottom
      g = self.rudder()
      side = splSurf(g, params(g, 0), params(g, 1))
      p, k, m, d = side
      res = {'rudder': side}
      for name, e, j in (('rudderRear', p[:, 0], 0), ('rudderFront', p[:, -1], 0), ('rudderTop', p[0], 1), ('rudderLow', p[-1], 1)):
        res[name] = ruled(e, e*[1, -1, 1], k[j], m[j], d[j])
      return res

    def rudder(self):
      # rows of points from the trailing edge to the rudder stock, one side
      a = self.zl[(self.zl[:, 0] > self.xCount + 1) & (self.zl[:, 0] < self.xPost - 1)]
      xs = np.linspace(self.xStock, self.xPost - 1, 80)
      b = np.column_stack([xs, self.keelLine(xs)])
      a, b = divide(a, 16), divide(b, 16)
      k = N_TOP + N_LOW - 2
      res = []
      for v, w in zip(a, b):
        t = self.section(w[0])[k, 1]
        q = np.linspace(0, 1, 9)
        # like frames 4 and 5: tapered at the top, nearly as thick as the keel at the lower end
        full = np.interp(w[0], [self.x45[0][0], self.x45[1][0]], [1, 0.4])
        res.append(np.column_stack([v[0] + (w[0] - v[0])*q, T_REAR + (t - T_REAR)*np.sin(q**full*np.pi/2), v[1] + (w[1] - v[1])*q]))
      return np.array(res)
