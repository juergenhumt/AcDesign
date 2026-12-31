#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Skin of the ship Tayleur of Liverpool, for TaylleurSurf.py.

The half breadth is interpolated along waterlines: from the stem through the
frames to the sternpost or the counter. The waterlines of the counter are
rounded towards the rail. The skin consists of parts that have the same
edges: below the sheer moulding (contour zm), above it up to the rail of the
waist, and the higher rails of forecastle and poop.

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
from scipy.interpolate import Akima1DInterpolator, CubicHermiteSpline, PchipInterpolator, make_interp_spline

from AcCntr import AcCntr
from TaylleurCntr import YC, Z_REF, segPnts

HALF = 2.62                     # half thickness of keel, stem and sternpost
RUDDER = 1.2                    # half thickness of the rudder, assumed
Z_MAX = 216.0                   # the frames are extended up to this height
LEVELS = Z_MAX*np.linspace(0, 1, 170)**1.5      # heights of the waterlines
N_LOW, N_UP = 34, 8             # rows of points below and above the moulding
DX = 17.0                       # distance of the cross sections
X_BOW, X_STERN = 228.6, 1188.7  # in front of and behind these stations the cross sections turn into the profile
N_BOW, N_STERN = 17, 24         # cross sections in these parts


def cntrPnts(cName, z0=0.0, i0=1, i1=None):
    return np.vstack([segPnts(cS, 200) for cS in AcCntr.cntData[cName][i0:i1]]) - [0, z0]


def divide(p, n):
    # n points at equal distances along the line p
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(p, axis=0).T))]
    f = np.linspace(0, s[-1], n)
    return np.column_stack([np.interp(f, s, c) for c in p.T])


def slopes(x, y):
    # slopes of a smooth curve through the points, limited at the ends so that it does not swing
    d = Akima1DInterpolator(x, y).derivative()(x)
    m = np.diff(y)/np.diff(x)
    for i, a, b in ((0, m[0], m[0]), (1, m[0], m[1]), (-2, m[-2], m[-1]), (-1, m[-1], m[-1])):
      s, c = np.sign(a), min(abs(a), abs(b))
      d[i] = s*np.clip(s*d[i], 0.25*c, 2.7*c) if a*b > 0 else 0.0
    return d


def rounded(p, i, r):
    # line p with the corner at point i replaced by a parabola that begins at the distance r
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(p, axis=0).T))]
    at = lambda v: np.array([np.interp(v, s, c) for c in p.T])
    a, b, c = at(s[i] - r), p[i], at(s[i] + r)
    t = np.linspace(0, 1, 30)[:, None]
    return np.vstack([p[s < s[i] - r], a*(1 - t)**2 + 2*b*t*(1 - t) + c*t**2, p[s > s[i] + r]])


def params(grid, axis):
    # parameters of the rows of a grid: mean distance of the points, 0 to 1
    d = np.linalg.norm(np.diff(grid, axis=axis), axis=2).mean(axis=1-axis)
    t = np.r_[0, np.cumsum(d)]
    return t/t[-1]


def splSurf(grid, u, v, dS, dE):
    # B-spline surface through the points of the grid: poles, knots with their multiplicities
    # and degrees in both directions. Surfaces with the same parameters u or v and the same
    # points at an edge have exactly the same edge. dS, dE: derivative to u at the start and end
    a = make_interp_spline(u, grid, k=3, bc_type=([(1, dS)], [(1, dE)]))
    b = make_interp_spline(v, np.moveaxis(a.c, 1, 0), k=min(3, len(v) - 1))
    knots = [np.unique(s.t, return_counts=True) for s in (a, b)]
    return np.moveaxis(b.c, 1, 0), [k[0] for k in knots], [k[1] for k in knots], [3, b.k]


class Skin:

    def __init__(self):
      zu = cntrPnts('zu', Z_REF)
      cut = np.nonzero(np.abs(np.diff(zu[:, 1])) > 3)[0]                   # front of forecastle, two steps
      self.steps = [zu[k:k+2] for k in cut]
      if len(self.steps) != 3:
        raise RuntimeError('contour zu must have three steps')
      self.xs = [float(s[:, 0].mean()) for s in self.steps]
      self.tip = zu[-1]
      zl, zm = cntrPnts('zl', Z_REF), cntrPnts('zm', Z_REF)
      # rail and lower edge of the head rail as separate lines
      self.zu = np.split(zu, cut + 1)
      self.dz = [abs(float(s[1, 1] - s[0, 1])) for s in self.steps[1:]]
      self.zm = np.vstack([[self.xs[0], np.interp(self.xs[0], *zm.T)], zm[zm[:, 0] > self.xs[0]+1]])
      head = self.zu[0]
      # the head rail ends at the front end of the moulding
      w = np.clip((head[:, 0] - self.xs[0] + 40)/40, 0, 1)
      self.head = np.column_stack([head[:, 0], head[:, 1] + w*w*(self.zm[0, 1] - head[-1, 1])])
      self.knee = cntrPnts('zh', Z_REF)
      # profile of the bow from the keel upwards: stem, then vertical through the knee
      k = int(np.argmax(zl[:, 1] < 0.02))                                  # end of the stem
      x0 = float(self.knee[:, 0].max()) + 1.5                              # behind the notch of the knee
      v = np.linspace(np.interp(x0, *zl.T), np.interp(x0, *self.head.T), 40)[1:]
      stem = np.vstack([zl[:k+1][::-1][:-1][zl[:k+1][::-1][:-1, 0] > x0 + 0.05], [x0, np.interp(x0, *zl.T)]])
      self.bow = rounded(np.vstack([stem, np.column_stack([0*v + x0, v])]), len(stem) - 1, 14.0)
      # profile of the stern from the keel upwards: sternpost, counter
      k = int(np.nonzero(zl[:, 1] < 0.02)[0][-1])
      post = zl[k:]
      dirs = np.degrees(np.arctan2(*np.diff(post, axis=0).T[::-1]))
      n = np.linalg.norm(np.diff(post, axis=0), axis=1) > 1e-3
      i = int(np.nonzero(n & (dirs < 60))[0][0])                          # upper end of the sternpost
      post = np.vstack([np.linspace(post[0], post[i], 80), post[i+1:]])
      self.stern = rounded(np.vstack([post[:-1], self.tip]), 79, 9.0)
      self.bow[0, 1] = self.stern[0, 1] = 0.0
      self.keel = cntrPnts('zk', Z_REF);  self.rud = cntrPnts('zd', Z_REF)
      self.outline = cntrPnts('y', YC, 2)
      self.waterlines()

    # contours at the station x
    def moulding(self, x):
      return np.interp(x, *self.zm.T)

    def rail(self, x, part):
      # part 1: forecastle, 2: waist, 3: poop
      return np.interp(x, *self.zu[part].T)

    def upper(self, x):
      # rail of the waist, continued below the rails of forecastle and poop
      x = np.asarray(x, float)
      return np.where(x < self.xs[1], self.rail(x, 1) - self.dz[0], np.where(x > self.xs[2], self.rail(x, 3) - self.dz[1], self.rail(x, 2)))

    def top(self, x):
      x = np.asarray(x, float)
      return np.where(x < self.xs[0], np.interp(x, *self.head.T), np.where(x < self.xs[1], self.rail(x, 1),
                      np.where(x > self.xs[2], self.rail(x, 3), self.rail(x, 2))))

    def low(self, x):
      return np.where(np.asarray(x) < self.bow[0, 0], np.interp(x, *self.bow[::-1].T),
                      np.where(np.asarray(x) > self.stern[0, 0], np.interp(x, *self.stern.T), 0.0))

    def waterlines(self):
      # half breadth of the frames at the LEVELS, above the deck they are extended in a straight line
      self.stat = []
      for c in AcCntr.cntData:
        if c[0]=='f' and c[1].isdigit():
          segs = AcCntr.cntData[c]
          x = segs[0]['vEv'][0]
          p = (np.vstack([segPnts(cS, 200) for cS in segs[2:-1]]) - [x, Z_REF])[::-1]
          p = p[np.r_[True, np.diff(p[:, 1]) > 1e-9]]
          j = int(np.searchsorted(p[:, 1], p[-1, 1] - 6))
          s = (p[-1, 0] - p[j, 0])/(p[-1, 1] - p[j, 1])
          p = np.vstack([p, [p[-1, 0] + s*(Z_MAX + 1 - p[-1, 1]), Z_MAX + 1]])
          self.stat.append((x, p[0, 1], np.where(LEVELS < p[0, 1] - 0.01, np.nan, np.interp(LEVELS, *p.T[::-1]))))
      # The first and the last frame exist in the upper waterlines only. The angle at which the
      # waterlines meet the profile is chosen so that they pass through these two frames
      zPost, zTip = self.stern[79, 1], self.tip[1]
      first, last = self.stat[0], self.stat[-1]
      self.lines, ends = [], []
      for i, z in enumerate(LEVELS):
        a = np.interp(z, *self.bow.T[::-1]);  b = np.interp(z, *self.stern.T[::-1])
        # at the rail the counter is round, the waterlines end there at right angles to the center line
        k = 1 + float(np.clip((z - zPost)/(zTip - zPost), 0, 1))
        q = [(x, v[i]) for x, _, v in self.stat[1:-1] if not np.isnan(v[i]) and x - a > 10]
        x = np.array([a] + [p[0] for p in q] + [b])
        y = np.array([HALF] + [p[1] for p in q] + [HALF*(2 - k)])**k
        d = slopes(x, y)
        self.lines.append([k, a, b, x, y, d])
        e = []
        for n, (xF, _, v), sgn in ((0, first, 1), (len(x) - 1, last, -1)):
          c = (y[n+sgn] - y[n])/(x[n+sgn] - x[n])
          e += [d[n]/c if abs(c) > 1e-6 else 0.0, np.nan]
          if not np.isnan(v[i]) and abs(xF - x[n]) > 9 and z < zTip:
            # slope at the end, for which the curve has the breadth of the frame at xF
            d0 = d.copy();  d0[n] = 0.0;  d1 = d.copy();  d1[n] = c
            u, w = [CubicHermiteSpline(x, y, s)(xF) for s in (d0, d1)]
            e[-1] = (v[i]**k - u)/(w - u)
        ends.append(e)
      ends = np.array(ends)
      self.ends = ends
      for n, o in ((0, 0), (-1, 2)):
        plain, r = ends[:, o], ends[:, o+1]
        ok = ~np.isnan(r)
        z0, z1 = LEVELS[ok][[0, -1]]
        fit = np.polynomial.Polynomial.fit(LEVELS[ok], r[ok], 3)(np.clip(LEVELS, z0, z1))
        w = np.clip((z0 - LEVELS)/60, 0, 1)
        w = w*w*(3 - 2*w)
        r = np.clip(w*plain + (1 - w)*fit, 0.05, 2.9)
        for ln, v in zip(self.lines, r):
          k, a, b, x, y, d = ln
          m = 1 if 0==n else -2
          d[n] = v*(y[m] - y[n])/(x[m] - x[n])
      self.lines = [(k, a, b, CubicHermiteSpline(x, y, d)) for k, a, b, x, y, d in self.lines]

    def raw(self, x):
      # half breadths at all levels
      return np.array([max(float(f(min(max(x, a), b))), 0.0)**(1/k) for k, a, b, f in self.lines])

    def breadth(self, x, z):
      # half breadth at x and the heights z (one or more), moved to the outline of the top view at the rail
      f = PchipInterpolator(LEVELS, self.raw(x))
      zT, zL = float(self.top(x)), float(self.low(x))
      d = np.interp(x, *self.outline.T)/max(float(f(zT)), 0.1) - 1
      z = np.asarray(z, float)
      return f(z)*(1 + d*np.clip((z - zL)/max(zT - zL, 1e-6), 0, 1)**4)

    def section(self, x):
      # points from the rail of the waist down to the keel at the station x
      zM, zS = float(self.moulding(x)), float(self.upper(x))
      z = np.linspace(0, 1, 500)**1.6*zM
      p = np.column_stack([self.breadth(x, z), z]);  p[0] = [HALF, 0.0]
      z = np.linspace(zM, zS, 60)
      q = np.column_stack([self.breadth(x, z), z])
      p = np.vstack([divide(q, N_UP)[::-1], divide(p, N_LOW)[::-1][1:]])
      return np.column_stack([np.full(len(p), x), p])

    def profile(self, line, zM, zS):
      # points on the profile from the rail downwards. At the bow (zS = None) there is no part above the moulding
      at = lambda z: np.array([np.interp(z, line[:, 1], line[:, 0]), z])
      p = divide(np.vstack([line[line[:, 1] < zM], at(zM)]), N_LOW)[::-1]
      if zS is None:
        return np.vstack([np.tile(p[0], (N_UP - 1, 1)), p])
      q = divide(np.vstack([at(zM), line[(line[:, 1] > zM) & (line[:, 1] < zS)], at(zS)]), N_UP)[::-1]
      return np.vstack([q, p[1:]])

    def end(self, x0, prof, f, seam, upper):
      # sections between the station x0 and the profile, f: fractions of the distance
      p0 = self.section(x0)
      res = []
      m = N_UP - 1
      for t in f:
        x = p0[:, 0] + t*(prof[:, 0] - x0)
        z = p0[:, 2] + t*(prof[:, 1] - p0[:, 2])
        # rows on the moulding and on the rail, the others follow
        dM = float(seam(x[m])) - z[m]
        dS = float(upper(x[0])) - z[0] if upper else dM
        k = np.arange(len(z))
        z = z + np.where(k <= m, dS + (dM - dS)*k/m, dM*(1 - (k - m)/(len(z) - 1 - m)))
        if t > 0.999999:
          x, z = prof.T
          y = np.where(z < self.stern[79, 1], HALF, 0.0) if x[0] > x0 else np.full(len(x), HALF)
          if x[0] > x0:
            # behind the sternpost the thickness fades out
            y = HALF*np.clip((self.tip[1] - z)/(self.tip[1] - self.stern[79, 1]), 0, 1)
        else:
          y = np.array([float(self.breadth(a, b)) for a, b in zip(x, z)])
        res.append(np.column_stack([x, np.maximum(y, 0.0), z]))
      return res

    def grid(self):
      # sections from the bow to the stern, rows from the rail of the waist to the keel
      m = N_UP - 1
      bow = self.profile(self.bow, float(self.bow[-1, 1]), None)
      # one section begins at the front of the forecastle
      fr = (self.xs[0] - X_BOW)/(bow[m, 0] - X_BOW)
      n = int(round(N_BOW*(1 - fr)))
      f = np.r_[np.linspace(1, fr, n + 1), np.linspace(fr, 0, N_BOW - n + 1)[1:-1]]
      seam = lambda x: self.moulding(x) if x > self.xs[0] - 1e-6 else np.interp(x, *self.head.T)
      cols = self.end(X_BOW, bow, f, seam, None)
      # the part above the moulding begins at the front of the forecastle
      for k in range(n, len(cols)):
        c = cols[k];  x = c[m, 0]
        z = np.linspace(float(self.upper(x)), c[m, 2], N_UP)
        c[:m+1] = np.column_stack([np.full(N_UP, x), self.breadth(x, z), z])
      self.iFront = n
      marks = [X_BOW, self.xs[1], self.xs[2], X_STERN]
      self.iStep = []
      for a, b in zip(marks[:-1], marks[1:]):
        for x in np.linspace(a, b, int(round((b - a)/DX)) + 1)[:-1]:
          cols.append(self.section(x))
        self.iStep.append(len(cols))
      zT = np.interp(self.zm[-1, 0], *self.stern.T)
      zS = self.tip[1] - self.dz[1]
      t = np.delete(np.linspace(0, 1, N_STERN + 1), -2)          # the last but one would be too close to the profile
      cols += self.end(X_STERN, self.profile(self.stern, zT, zS), 2*t - t*t,
                       lambda x: self.moulding(x) if x < self.zm[-1, 0] else zT, self.upper)
      return np.array(cols)

    def surfaces(self):
      # the skin as B-spline surfaces, see splSurf
      g, m = self.grid(), N_UP - 1
      i0, (i1, i2, _) = self.iFront, self.iStep
      self.g = g
      last = len(g) - 1
      u = params(g[:, m:], 0)
      vU, vL = params(g[i0:, :m+1], 1), params(g[:, m:], 1)
      # derivatives along the ship, common to the neighbouring parts
      d = make_interp_spline(u, g[:, m:], k=3).derivative()(u)
      dU = make_interp_spline(u[i0:], g[i0:, :m+1], k=3).derivative()(u[i0:])
      dU[:, -1] = d[i0:, 0]
      res = {}
      for name, a, b in (('head', 0, i0), ('foreLow', i0, i1), ('waistLow', i1, i2), ('poopLow', i2, last)):
        res[name] = splSurf(g[a:b+1, m:], u[a:b+1], vL, d[a], d[b])
        if a >= i0:
          res[name[:-3] + 'Up'] = splSurf(g[a:b+1, :m+1], u[a:b+1], vU, dU[a - i0], dU[b - i0])
      # rails of forecastle and poop
      for name, a, b, part in (('foreRail', i0, i1, 1), ('poopRail', i2, last, 3)):
        low = g[a:b+1, 0]
        up = []
        for p in low:
          x, z = p[0], float(self.rail(p[0], part))
          y = float(self.breadth(x, z))
          if 3==part and p[0] > X_STERN:
            # the profile goes on behind the lower edge
            x = X_STERN + (p[0] - X_STERN)*(self.tip[0] - X_STERN)/(g[-1, 0, 0] - X_STERN)
            z = float(self.rail(x, part));  y = float(np.interp(x, *self.outline.T))
          up.append([x, y, z])
        up = np.array(up)
        if 3==part:
          up[-1] = [self.tip[0], 0.0, self.tip[1]]
        t = u[a:b+1]
        e = make_interp_spline(t, up, k=3).derivative()(t)
        res[name] = splSurf(np.stack([up, low], axis=1), t, np.array([0.0, 1.0]), np.stack([e[0], dU[a - i0, 0]]), np.stack([e[-1], dU[b - i0, 0]]))
      # strips on the profile of the stern that connect both sides
      for name in ('poopLow', 'poopUp'):
        p, k, n, deg = res[name]
        res['stern' + name[4:]] = np.stack([p[-1], p[-1]*[1, -1, 1]]), [np.array([0.0, 1.0]), k[1]], [np.array([2, 2]), n[1]], [1, deg[1]]
      return res

    def keelOutline(self):
      # stem, keel and sternpost with the knee, seen from the side: lists of points, each is one curve
      k = self.keel
      i, j = [int(np.nonzero(np.abs(k[:, 1] - k[:, 1].min()) < 1e-3)[0][n]) for n in (0, -1)]
      top = np.array([k[-1, 0], np.interp(k[-1, 0], *self.stern.T)])
      inner = np.vstack([self.stern[self.stern[:, 0] < top[0]], top])[::-1]
      end = self.bow[-1]
      head = np.vstack([[end[0], np.interp(end[0], *self.head.T)], self.head[self.head[:, 0] < end[0] - 0.1][::-1]])
      knee = self.knee[np.r_[True, np.linalg.norm(np.diff(self.knee, axis=0), axis=1) > 1e-3]].copy()
      knee[0], knee[-1] = head[-1], k[0]
      return [divide(head, 6)] + [knee[n:n+2] for n in range(len(knee) - 1)] + [
              divide(k[:i+1], 25), k[[i, j]], np.array([k[j], top]), divide(inner, 40),
              np.array([inner[-1], self.bow[0]]), divide(self.bow, 50)]

    def rudderOutline(self):
      # the front edge is parallel to the sternpost
      p, top = self.rud, self.keel[-1] + [0.4, 0.0]
      return [divide(p, 30), np.array([p[-1], top]), np.array([top, p[0]])]
