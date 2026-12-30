# -*- coding: utf-8 -*-
"""
Fabric covering of the Arado Ar 76 behind frame 5 and below the cockpit, with the battens
and the frames that carry it.

The outer edges of the battens lie on the outline of the plan. The frames are smaller by the
height of the battens where the fabric is, the battens stand on them at right angles to the
outline. Between them the frames are cut back, so that the fabric does not touch them. The
fabric lies on the battens: a straight line moves along two neighbouring ones,
i.e. the covering consists of ruled surfaces. Its upper edge is the joint with the metal
panels below the upper longeron, there it follows the smooth skin.

  a, b, d   battens on the side, letters of the plan at the formers 5 to 10
  f         batten on the lower side between d and the center line, without a letter there
  k         batten on the lower center line

The positions were measured at the formers, in mm of the real aircraft: a and b as height
above the thrust line, d and f as distance from the center line. Between the formers the
battens are straight.

With fabricCode(skin, sag=True) the fabric sags between the battens (Ar76WingFabric): it is a
membrane with the same tension in both directions that is fixed at the battens and at the first and
the last frame. The battens are bent at the frames, there the fabric takes the shorter way inside.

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
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

from Ar76Cntr import MM_UNIT, Z_REF
from Ar76Skin import former

BATTEN_W, BATTEN_H = 7.0, 15.0          # width along the outline and height, mm
FORMERS = (5, 6, 7, 8, 9, 10)
Z_EDGE = 85.0                    # upper edge of the fabric above the thrust line
BATTENS = {'a': [-91.0, -81.0, -61.0, -51.0, -32.0, -20.0],
           'b': [-358.0, -323.0, -278.0, -237.0, -190.0, -155.0],
           'd': [347.0, 327.0, 259.0, 194.0, 114.0, 46.0],
           'f': [175.0, 157.0, 141.0, 110.0, 79.0, 34.6]}
FRAME_T, FRAME_D = 10.0, 25.0          # thickness and depth of the frames
FABRIC_GAP = 6.0                 # smallest distance of the frames from the fabric between the battens
SAG_GAP = 10.0                   # the same if the fabric sags
BAY, ACROSS = 72, 24             # steps of the calculation between two frames and between two battens
FRAME_INSET = 2.0                # distance of the frames from the metal skin above the fabric


FABRIC = '''

# fabric covering, right side. Range of x and height of the upper edge
FABRIC_X, FABRIC_Z = @RANGE@
# battens: for each frame the corners of the section: two at the frame, two outside (x, y, z)
BATTENS = {
@BATTENS@}
# outer corners of the sections from the top to the center line, one row for each frame
FABRIC = @FABRIC@
# upper edge between the frames, on the metal skin
FABRIC_EDGE = @EDGE@
# areas between the smooth outline and the fabric at the first and the last frame
FABRIC_ENDS = @ENDS@
# frames: x, thickness, outer and inner outline (y, z), one line from end to end if it is open
FRAMES = @FRAMES@


def polyFace(pnts):
    v = [vec(p) for p in pnts]
    return Part.Face(Part.makePolygon(v + v[:1]))


def mkBatten(rows):
    s = Part.makeLoft([Part.makePolygon([vec(p) for p in r + r[:1]]) for r in rows], True, True)
    if s.Volume < 0:
        s.reverse()
    return s


def mkFabric():
    mir = lambda s: s.mirror(App.Vector(0, 0, 0), App.Vector(0, 1, 0))
    faces = []
    # uppermost strip: from the curved edge of the metal skin to the first batten
    for pnts, r0, r1 in zip(FABRIC_EDGE, FABRIC[:-1], FABRIC[1:]):
        crv = Part.BSplineCurve()
        crv.interpolate([vec(p) for p in pnts])
        faces += Part.makeRuledSurface(crv.toShape(), Part.makeLine(vec(r0[1]), vec(r1[1]))).Faces
    # from batten to batten
    faces += Part.makeLoft([Part.makePolygon([vec(p) for p in r[1:]]) for r in FABRIC], False, True).Faces
    faces += [polyFace(p) for p in FABRIC_ENDS]
    res = Part.makeCompound(faces + ([mir(f) for f in faces] if MIRROR else []))
    res.sewShape()
    return res


def mkFrames():
    res = []
    for x, thk, outer, inner in FRAMES:
        wire = lambda pnts: Part.Face(Part.makePolygon([vec((x, y, z)) for y, z in pnts + pnts[:1]]))
        f = wire(outer).cut(wire(inner)) if inner else wire(outer)
        res.append(f.extrude(App.Vector(SCALE*thk, 0, 0)))
    return Part.makeCompound(res)


def addFabric():
    doc = App.ActiveDocument
    # the smooth skin ends where the fabric begins
    x0, x1 = FABRIC_X
    tool = Part.makeBox(SCALE*(x1 - x0), SCALE*200, SCALE*200, vec((x0, -100, FABRIC_Z - 200)))
    doc.Skin.Shape = doc.Skin.Shape.cut(tool)
    grp = doc.addObject('App::DocumentObjectGroup', 'FabricCovering')
    shapes = [('Fabric', mkFabric(), (0.80, 0.80, 0.74)), ('Frames_5_10', mkFrames(), (0.72, 0.62, 0.45))]
    for name, rows in BATTENS.items():
        s = mkBatten(rows)
        if name != 'k' and MIRROR:
            shapes.append(('Batten_%s_l' % name, s.mirror(App.Vector(0, 0, 0), App.Vector(0, 1, 0)), (0.8, 0.5, 0.2)))
        shapes.append(('Batten_%s' % name if name == 'k' else 'Batten_%s_r' % name, s, (0.8, 0.5, 0.2)))
    for name, shape, color in shapes:
        obj = doc.addObject('Part::Feature', name)
        obj.Shape = shape
        grp.addObject(obj)
        if App.GuiUp:
            obj.ViewObject.ShapeColor = color
    doc.recompute()
    print('fabric with %d battens created' % (len(shapes) - 2))


addFabric()
'''


# replaces the ruled surfaces in mkFabric
RULED = FABRIC[FABRIC.index('    # uppermost strip'):FABRIC.index('    faces += [polyFace(p)')]
SAGGING = '''    # between the battens it sags
    for rows in FABRIC_SAGGING:
        srf = Part.BSplineSurface()
        srf.interpolate([[vec([a + FABRIC_SAG*b for a, b in zip(p[:3], p[3:])]) for p in r] for r in rows])
        faces.append(srf.toShape())
    # on the battens
    for r0, r1 in zip(FABRIC[:-1], FABRIC[1:]):
        for j in range(1, len(r0) - 1, 2):
            faces += Part.makeRuledSurface(Part.makeLine(vec(r0[j]), vec(r1[j])), Part.makeLine(vec(r0[j+1]), vec(r1[j+1]))).Faces
'''


def halfOutline(nFrm):
    # outline of a former from the bottom to the top: station, points (y, z), in mm
    x, p = former(nFrm)
    p = p*MM_UNIT
    return x*MM_UNIT, p[np.r_[True, np.hypot(*np.diff(p, axis=0).T) > 1.0e-6]]


def onOutline(p, value, col):
    # point of the outline at which the coordinate col has the given value, on the side (z) or on
    # the lower side (y), with the outward normal and the direction along the outline upwards
    jW = int(np.argmax(p[:, 0]))               # widest point
    q = p[:jW+2] if 0==col else p[int(np.argmin(p[:, 1])):]
    v = q[:, col] - value
    j = np.nonzero(v[:-1]*v[1:] <= 0)[0][0]
    f = v[j]/(v[j] - v[j+1])
    vP = q[j] + f*(q[j+1] - q[j])
    t = (q[min(j+3, len(q)-1)] - q[max(j-2, 0)])
    t /= np.linalg.norm(t)
    return vP, np.array([t[1], -t[0]]), t


class Fabric:

    def __init__(self, skin, gap=FABRIC_GAP):
      self.skin, self.gap = skin, gap
      self.x, self.lines = zip(*[halfOutline(n) for n in FORMERS])
      zT = Z_REF*MM_UNIT
      self.zEdge = zT + Z_EDGE
      # points on which the middle of the outer edge of the battens lies
      self.pos = {}
      for name, vals in BATTENS.items():
        col = 1 if name in 'ab' else 0
        self.pos[name] = [onOutline(p, v + (zT if col else 0.0), col) for p, v in zip(self.lines, vals)]
      self.pos['k'] = [(p[0]*[0, 1], np.array([0.0, -1.0]), np.array([1.0, 0.0])) for p in self.lines]

    def corners(self, name):
      # corners of the sections of a batten: at the frame lower, upper, outside upper, lower. The
      # sections lie in the planes of the frames. They are enlarged by the slope of the batten,
      # so that it has the given size at right angles to its axis
      pnts = [np.r_[x, vP] for x, (vP, n, t) in zip(self.x, self.pos[name])]
      res = []
      for i, (x, (vP, n, t)) in enumerate(zip(self.x, self.pos[name])):
        d = pnts[min(i+1, len(pnts)-1)] - pnts[max(i-1, 0)]
        d /= np.linalg.norm(d)
        w = 0.5*BATTEN_W/np.sqrt(1 - (t @ d[1:])**2)
        h = BATTEN_H/np.sqrt(1 - (n @ d[1:])**2)
        res.append([np.r_[x, vP + a*t + b*n] for a, b in ((-w, -h), (w, -h), (w, 0), (-w, 0))])
      return res

    def rows(self):
      # outer corners from the upper edge to the center line
      cor = {n: self.corners(n) for n in 'abdf'}
      k = self.corners('k')
      res = []
      for i, x in enumerate(self.x):
        row = [np.array([x, self.halfY(x), self.zEdge])]
        for n in 'abdf':
          row += [cor[n][i][2], cor[n][i][3]]
        row += [np.array([x, max(q[1] for q in k[i][2:]), k[i][2][2]]), np.array([x, 0.0, k[i][2][2]])]
        res.append(row)
      return res

    def halfY(self, x):
      # half width of the smooth skin at the upper edge of the fabric
      sk, u = self.skin, MM_UNIT
      part = sk.front if x/u <= sk.x6 else sk.body if x/u <= sk.xStep else sk.tail
      p = part.section(x/u)*u
      return float(np.interp(self.zEdge, p[:, 1], p[:, 0]))

    def edge(self, n=9):
      # points of the upper edge between two frames
      return [[(x, self.halfY(x), self.zEdge) for x in np.linspace(a, b, n)] for a, b in zip(self.x[:-1], self.x[1:])]

    def ends(self):
      # areas between the outline and the straight lines of the fabric at the first and last frame
      res = []
      for i in (0, -1):
        x, line, row = self.x[i], self.lines[i], self.rows()[i]
        # position along the outline
        s = np.r_[0, np.cumsum(np.hypot(*np.diff(line, axis=0).T))]
        at = lambda q: s[np.argmin(np.hypot(*(line - q[1:]).T))]
        for a, b in zip(row[:-1:2], row[1::2]):
          sa, sb = at(a), at(b)
          mid = [np.r_[x, p] for p, v in zip(line, s) if min(sa, sb) + 4 < v < max(sa, sb) - 4][::-1][::3]
          if len(mid) > 1:
            res.append([a] + mid + [b])
      return res

    def cutBack(self, low, row):
      # moves the points of the outline of a frame to the inside, if they are too close to the fabric
      fine = np.vstack([a + (b - a)*np.linspace(0, 1, 5, endpoint=False)[:, None] for a, b in zip(low[:-1], low[1:])] + [low[-1:]])
      res = []
      for v in fine:
        for a, b in zip(row[:-1:2], row[1::2]):          # from the upper edge downwards
          d = (b - a)/np.linalg.norm(b - a)
          if 0 < (v - a) @ d < np.linalg.norm(b - a):
            n = np.array([d[1], -d[0]])                   # to the inside
            v = v + n*max(self.gap - (v - a) @ n, 0)
        res.append(v)
      return np.array(res)

    def sagging(self):
      """
      fabric between the battens: faces with rows of points (x, y, z, dx, dy, dz), the last three are
      the depth, one face for each pair of battens and frames
      """
      rows = self.rows()
      x = np.concatenate([np.linspace(a, b, BAY, endpoint=False) for a, b in zip(self.x[:-1], self.x[1:])] + [self.x[-1:]])
      t = np.linspace(0, 1, ACROSS + 1)
      line = lambda j: np.array([np.interp(x, self.x, [r[j][c] for r in rows]) for c in range(3)]).T
      nx, nt = len(x), len(t)
      num = np.arange(nx*nt).reshape(nx, nt)
      res, self.depth, self.depthFrame = [], 0.0, 0.0
      for j in range(0, len(rows[0]) - 1, 2):
        a, b = line(j), line(j+1)
        if 0 == j:
          a[:, 1] = [self.halfY(v) for v in x]
        p = a[:, None] + (b - a)[:, None]*t[None, :, None]
        L = np.linalg.norm(b - a, axis=1)
        # p,xx + p,tt/L**2 = 0 inside, the ruled surface on the edges
        i, k = [v.ravel() for v in np.meshgrid(np.arange(1, nx-1), np.arange(1, nt-1), indexing='ij')]
        h0, h1, ct = x[i] - x[i-1], x[i+1] - x[i], (nt - 1)**2/L[i]**2
        c0, c1 = 2/(h0*(h0 + h1)), 2/(h1*(h0 + h1))
        edge = np.ones((nx, nt), bool)
        edge[1:-1, 1:-1] = False
        n = num[i, k]
        r = np.concatenate([n, n, n, n, n, num[edge]])
        c = np.concatenate([n, num[i-1, k], num[i+1, k], num[i, k-1], num[i, k+1], num[edge]])
        v = np.concatenate([-c0 - c1 - 2*ct, c0, c1, ct, ct, np.ones(edge.sum())])
        rhs = np.where(edge[:, :, None], p, 0.0).reshape(-1, 3)
        q = spsolve(coo_matrix((v, (r, c))).tocsc(), rhs).reshape(p.shape)
        # component at right angles to the surface, to the inside
        nrm = np.cross(np.gradient(p, x, axis=0), (b - a)[:, None])
        nrm /= np.linalg.norm(nrm, axis=2)[:, :, None]
        nrm *= np.where(nrm[:, :, 1] - 1.0e-3*nrm[:, :, 2] > 0, -1, 1)[:, :, None] if j < 8 else np.where(nrm[:, :, 2] < 0, -1, 1)[:, :, None]
        w = np.clip(((q - p)*nrm).sum(2), 0, None)
        self.depth = max(self.depth, w.max())
        self.depthFrame = max(self.depthFrame, w[::BAY].max())
        # rows closer together at the frames, there the fabric is bent most
        m = np.unique(np.round(BAY*0.5*(1 - np.cos(np.linspace(0, np.pi, 13)))).astype(int))
        for f in range(len(self.x) - 1):
          res.append([[np.r_[p[g, u], w[g, u]*nrm[g, u]] for u in range(0, nt, 2)] for g in f*BAY + m])
      return res

    def frames(self):
      """ frames in the planes of the formers: (x, thickness, outer outline, inner outline) """
      res = []
      for n, x, p, row in zip(FORMERS, self.x, self.lines, self.rows()):
        low = offset(p, BATTEN_H)
        low = self.cutBack(low[low[:, 1] < self.zEdge], [q[1:] for q in row])
        inner = offset(p, BATTEN_H + FRAME_D)
        if n == FORMERS[0]:
          # frame 5 ends at the upper longeron, above it is the cockpit
          inner = inner[inner[:, 1] < self.zEdge + 20]
          up = offset(p, BATTEN_H)
          up = up[(up[:, 1] >= self.zEdge) & (up[:, 1] < self.zEdge + 20)]
          res.append((x - 0.5*FRAME_T, FRAME_T, closed(simple(np.vstack([low, up])), simple(inner)), None))
          continue
        top = offset(p, FRAME_INSET)
        top = top[top[:, 1] > self.zEdge]
        top[-1, 0] = 0.0
        inner = inner.copy()
        inner[[0, -1], 0] = 0.0
        both = lambda q: np.vstack([q, q[-2:0:-1]*[-1, 1]])
        res.append((x - 0.5*FRAME_T, FRAME_T, both(np.vstack([simple(low), simple(top)])), both(simple(inner))))
      return res


def closed(outer, inner):
    # outline of a frame that is open at the top: outside from the left to the right end, back inside
    both = lambda q: np.vstack([q[:0:-1]*[-1, 1], q])
    return np.vstack([both(outer), both(inner)[::-1]])


def simple(p, tol=0.2):
    # leaves out points of a line that are closer than tol to the connection of the remaining ones
    if len(p) < 3:
      return p
    d = p[-1] - p[0]
    v = p - p[0]
    dist = np.abs(d[0]*v[:, 1] - d[1]*v[:, 0])/np.linalg.norm(d) if np.linalg.norm(d) > 1.0e-6 else np.linalg.norm(v, axis=1)
    j = int(np.argmax(dist))
    if dist[j] < tol:
      return p[[0, -1]]
    return np.vstack([simple(p[:j+1], tol)[:-1], simple(p[j:], tol)])


def offset(p, d):
    # half outline moved inwards by d, without the loops that arise in corners
    fine = np.vstack([a + (b - a)*np.linspace(0, 1, 6, endpoint=False)[:, None] for a, b in zip(p[:-1], p[1:])] + [p[-1:]])
    # with the left side near the center line, so that the distance is right there too
    both = np.vstack([fine, fine*[-1, 1]])
    t = np.gradient(p, axis=0)
    t /= np.linalg.norm(t, axis=1)[:, None]
    q = p + d*np.c_[-t[:, 1], t[:, 0]]
    q = np.array([v for v in q if v[0] > -1.0e-6 and np.hypot(*(both - v).T).min() > 0.98*d])
    q = np.vstack([[0.0, q[0, 1]], q, [0.0, q[-1, 1]]])
    return q[np.r_[True, np.hypot(*np.diff(q, axis=0).T) > 0.5]]


def fabricCode(skin, sag=False):
    # the part of the macro that replaces the lower rear part of the skin by fabric
    fab = Fabric(skin, SAG_GAP if sag else FABRIC_GAP)
    num = lambda v: '%.7g' % (v/MM_UNIT)
    pnt = lambda p: '(' + ', '.join(num(c) for c in p) + ')'
    row = lambda ps: '[' + ', '.join(pnt(p) for p in ps) + ']'
    grid = lambda g: '[\n' + ''.join('    ' + row(r) + ',\n' for r in g) + ']'
    battens = ''.join(f'  {n!r}: {grid(fab.corners(n))},\n' for n in 'abdfk')
    frames = '[\n' + ''.join(f'  ({num(x)}, {num(t)}, {row(a)},\n   {row(b) if b is not None else None}),\n' for x, t, a, b in fab.frames()) + ']'
    rep = {'@RANGE@': f'({num(fab.x[0])}, {num(fab.x[-1])}), {num(fab.zEdge)}', '@BATTENS@': battens, '@FABRIC@': grid(fab.rows()),
           '@EDGE@': grid(fab.edge()), '@ENDS@': grid(fab.ends()), '@FRAMES@': frames}
    txt = FABRIC
    if sag:
      faces = ''.join('  [' + ',\n   '.join(row(r) for r in g) + '],\n' for g in fab.sagging())
      txt = txt.replace(RULED, SAGGING).replace('\n\ndef polyFace', '''# fabric between the battens: faces with rows of points and the depth at each point (x, y, z, dx, dy, dz)
FABRIC_SAGGING = [
''' + faces + ''']


def polyFace''', 1)
      print(f'fuselage    largest depth of the fabric {fab.depth:.1f} mm, at the frames {fab.depthFrame:.1f} mm')
    for key, val in rep.items():
      txt = txt.replace(key, val)
    return txt
