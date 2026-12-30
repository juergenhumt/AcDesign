# -*- coding: utf-8 -*-
"""
Propeller, windscreen, skylight and headrest pad of the Arado Ar 76.

All numbers are in mm of the real aircraft, measured in the plan: x from the spinner tip
aft, y from the center line to the side, z with the thrust line at 1500. The plan shows
the propeller of the flying model, which is too large. Used is its dashed line "approx
scale prop". The lower edges of the windscreen and the shape of the pad come from the
skin (Ar76Skin).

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
from scipy.interpolate import CubicSpline

from Ar76Cntr import MM_UNIT
from Ar76Surf import spinner

# propeller: distance of its plane from the spinner tip, radius, blade in the front view: radius,
# width in front of and behind the axis of the blade
PROP_X, PROP_R = 365.0, 1101.0
BLADE = [(100, 46, 50), (153, 46, 63), (238, 56, 74), (309, 66, 81), (460, 80, 85), (610, 80, 83), (761, 72, 69), (912, 54, 49), (1013, 43, 34), (1063, 35, 24)]
TIP_Y = 8.0                      # the tip lies in front of the axis of the blade
PITCH = 1800.0                   # assumed, fits to the width of the blades in the side view
PROP_ANGLE = 0.0                 # position of the first blade in degrees, 0 = upwards
TURN = 1                         # 1: clockwise seen from the cockpit (assumed), -1: counterclockwise

# windscreen: x, z of the lower and upper edge of the front pane at the center line, half width
# below and above, rear edge of the side pane from the top to the skin, lower edge of the side
# pane in the top view (x, y) behind the front pane
SCREEN = ((3122.0, 1926.0), (3261.0, 2092.0), 116.0, 122.0)
SCREEN_REAR = [(3286.0, 158.0, 2040.0), (3284.0, 198.0, 1960.0), (3264.0, 231.0, 1892.0)]
SCREEN_LOWER = [(3172.0, 190.0), (3238.0, 249.0)]
FRAME = 12.0                     # diameter of the frame

# skylight: window in the skin in front of the windscreen, half outline in the top view (x, y) from
# the center line to the lower edge of the windscreen
SKYLIGHT = [(2999.0, 0.0), (2999.0, 109.0), (3003.0, 134.0), (3011.0, 152.0), (3024.0, 169.0), (3042.0, 184.0),
            (3075.0, 202.0), (3132.0, 219.0), (3179.0, 228.0), (3214.0, 232.0)]

PAD, PAD_ROUND = 40.0, 28.0      # thickness of the headrest pad, radius of its edge


def blade():
    # sections at the radius r as points (forward in the direction of rotation, aft)
    tab = np.array(BLADE, float)
    # rounded tip: from the last measured radius on half an ellipse
    r1, a1, b1 = tab[-1]
    rs = np.r_[np.linspace(tab[0, 0], r1, 12), r1 + (PROP_R - r1)*np.sin(np.linspace(0, np.pi/2, 9)[1:]*0.97)]
    f = [0, 0.0125, 0.05, 0.12, 0.22, 0.35, 0.5, 0.65, 0.8, 0.92, 1]
    h = [5*(0.2969*x**0.5 - 0.1260*x - 0.3516*x**2 + 0.2843*x**3 - 0.1036*x**4) for x in f]
    sects = []
    for r in rs:
      if r <= r1:
        a, b = np.interp(r, tab[:, 0], tab[:, 1]), np.interp(r, tab[:, 0], tab[:, 2])
      else:
        k = np.sqrt(1 - ((r - r1)/(PROP_R - r1))**2)
        a, b = TIP_Y + (a1 - TIP_Y)*k, -TIP_Y + (b1 + TIP_Y)*k
      beta = min(np.arctan2(PITCH, 2*np.pi*r), np.radians(45))
      chord = (a + b)/np.cos(beta)
      thk = chord*np.interp(r, [100, 200, 400, 700, PROP_R], [0.36, 0.26, 0.16, 0.10, 0.07])
      c, d = np.array([np.cos(beta), -np.sin(beta)]), np.array([-np.sin(beta), -np.cos(beta)])
      vLE = np.array([a, -a*np.tan(beta)])
      # the front side is cambered, the rear side nearly flat
      front = [vLE - c*chord*x + d*thk*1.6*y for x, y in zip(f, h)]
      rear = [vLE - c*chord*x - d*thk*0.4*y for x, y in zip(f, h)]
      sects.append((r, [p*[TURN, 1] for p in front[::-1] + rear[1:]]))
    return sects


def propMatrix(skin, angle):
    # (3 x 4) from (forward in the direction of rotation, aft, radius) to the aircraft
    tip, d = [np.array(v) for v in spinner(skin)[1]]
    up = np.array([0, 0, 1.0]) - d*d[2]
    up /= np.linalg.norm(up)
    a, side = np.radians(angle), np.array([0, 1.0, 0])
    return np.c_[np.cos(a)*side - np.sin(a)*up, d, np.cos(a)*up + np.sin(a)*side, tip*MM_UNIT + d*PROP_X]


def skinZ(skin, x, y):
    # height of the upper side of the skin in front of the cockpit
    p = skin.front.section(x/MM_UNIT)*MM_UNIT
    j = int(np.argmax(p[:, 0]))
    return float(np.interp(-y, -p[j:, 0], p[j:, 1]))


def windscreen(skin, n=9):
    """ front pane and right side pane as grids of points, edges of the frame """
    (x0, z0), (x1, z1), w0, w1 = SCREEN
    k = (x1 - x0)/(z1 - z0)
    lower = []
    for y in np.linspace(0, w0, n):
      z = z0
      for i in range(30):                   # point of the plane of the pane on the skin
        z = skinZ(skin, x0 + k*(z - z0), y)
      lower.append((x0 + k*(z - z0), y, z))
    lower = np.array(lower)
    upper = np.array([(x1, y, z1) for y in np.linspace(0, w1, n)])
    u = np.linspace(0, 1, n)
    right = np.array([lower + (upper - lower)*t for t in u])
    front = np.concatenate([right[:, :0:-1]*[1, -1, 1], right], axis=1)

    # side pane: surface between its three edges, which meet in the upper corner
    corner = upper[-1]
    base = [lower[-1]] + [np.array([x, y, skinZ(skin, x, y)]) for x, y in SCREEN_LOWER]
    c = smooth(base, u)
    c[:, 2] = [skinZ(skin, x, y) for x, y, z in c]
    a = right[:, -1]
    b = smooth([base[-1]] + [np.array(p) for p in SCREEN_REAR[::-1]] + [corner], u)
    side = np.array([[(1 - s)*a[i] + s*b[i] + (1 - t)*c[j] + t*corner
                      - (1 - t)*((1 - s)*a[0] + s*b[0]) - t*corner for j, s in enumerate(u)] for i, t in enumerate(u)])
    return front, side, {'lower': front[0], 'upper': front[-1], 'corner': a, 'base': c, 'rear': b}


def dist(pts):
    s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(np.array(pts), axis=0), axis=1))]
    return s/s[-1]


def smooth(pts, u):
    # points at the fractions u of a smooth curve through pts
    return CubicSpline(dist(pts), np.array(pts))(u)


def pad(skin, n=21):
    """ sections of the pad as (distance from the bulkhead, outline (y, s)), s along the bulkhead """
    vF, vR, vFt, vRt = [np.array(v)*MM_UNIT for v in skin.corners]
    d = (vRt - vR)/np.linalg.norm(vRt - vR)
    # lower edge at the crease beside the headrest
    sect = skin.body.section(skin.x6)
    zL = sect[-1, 1]*MM_UNIT
    u = np.linspace(0, 1, n)
    pts = []
    for f in u:
      z = zL + (vRt[1] - zL)*(1 - (1 - f)**2)
      x = vR[0] + (z - vR[1])*d[0]/d[1]
      pts.append((0.0 if f==1 else skin.skinY(x/MM_UNIT, z/MM_UNIT, True)*MM_UNIT, (z - vR[1])/d[1]))
    pts = np.array(pts)
    line = np.vstack([pts, pts[-2::-1]*[-1, 1]])
    mid = np.array([0, 0.5*(pts[0, 1] + pts[-1, 1])])
    half = np.array([pts[:, 0].max(), 0.5*(pts[-1, 1] - pts[0, 1])])
    sects = []
    for f in np.r_[0, 0.5*(PAD - PAD_ROUND), PAD - PAD_ROUND + PAD_ROUND*np.sin(np.linspace(0, np.pi/2, 7))]:
      inset = PAD_ROUND*(1 - np.sqrt(max(1 - (max(f - PAD + PAD_ROUND, 0)/PAD_ROUND)**2, 0)))
      sects.append((f, mid + (line - mid)*(1 - inset/half)))
    # rows: from (y, s, distance) to the aircraft
    mat = np.array([[0, d[0], -d[1], vR[0]], [1, 0, 0, 0], [0, d[1], d[0], vR[1]]])
    return sects, mat


def skylight(skin):
    """ outline of the skylight in the top view (x, y), closed by the lower edge of the windscreen """
    lines = windscreen(skin)[2]
    lower = [tuple(p[:2]) for p in lines['base'][::-1]] + [tuple(p[:2]) for p in lines['lower'][::-1]]
    yE = SKYLIGHT[-1][1]
    right = SKYLIGHT[1:] + [p for p in lower if 0 <= p[1] < yE - 3 and p[0] < SKYLIGHT[-1][0]]
    return right + [(x, -y) for x, y in right[::-1] if y > 1.0e-6]


DETAILS = '''

# propeller: sections of a blade: radius and points, position of the blades
BLADE = @BLADE@
BLADE_POS = @BLADEPOS@
# windscreen: rows of points of the front pane and the right side pane, lines of the frame
SCREEN_FRONT = @FRONT@
SCREEN_SIDE = @SIDE@
SCREEN_FRAME = @FRAMELINES@
FRAME_D = @FRAMED@
# headrest pad: sections: distance from the bulkhead and points, position
PAD = @PAD@
PAD_POS = @PADPOS@
# skylight: outline in the top view (x, y)
SKYLIGHT = @SKYLIGHT@


def matrix(rows):
    return App.Matrix(*[v*(SCALE if k == 3 else 1) for row in rows for k, v in enumerate(row)], 0, 0, 0, 1)


def flatWire(t, pnts, close):
    crv = Part.BSplineCurve()
    v = [App.Vector(SCALE*a, SCALE*b, SCALE*t) for a, b in pnts]
    crv.interpolate(v)
    return Part.Wire([crv.toShape()] + ([Part.makeLine(v[-1], v[0])] if close else []))


def solidLoft(sects, close):
    s = Part.makeLoft([flatWire(t, p, close) for t, p in sects], True, False)
    if s.Volume < 0:
        s.reverse()
    return s


def pane(rows):
    srf = Part.BSplineSurface()
    srf.interpolate([[vec(p) for p in row] for row in rows])
    return srf.toShape()


def tube(pnts):
    crv = Part.BSplineCurve()
    crv.interpolate([vec(p) for p in pnts])
    a, b = crv.FirstParameter, crv.LastParameter
    par = [a + (b - a)*k/12 for k in range(13)]
    s = Part.makeLoft([Part.Wire(Part.makeCircle(0.5*SCALE*FRAME_D, crv.value(q), App.Vector(*crv.tangent(q)[0]))) for q in par], True, False)
    if s.Volume < 0:
        s.reverse()
    ends = [Part.makeSphere(0.5*SCALE*FRAME_D, vec(p)) for p in (pnts[0], pnts[-1])]
    return [s] + ends


def addDetails():
    doc = App.ActiveDocument
    mir = lambda s: s.mirror(App.Vector(0, 0, 0), App.Vector(0, 1, 0))
    blade = solidLoft(BLADE, False)
    side, frame = pane(SCREEN_SIDE), []
    for name, line in SCREEN_FRAME.items():
        t = tube(line)
        frame += t + ([mir(s) for s in t] if name not in ('lower', 'upper') else [])
    # the skylight is cut out of the skin and becomes an object of its own
    v = [vec((x, y, 260)) for x, y in SKYLIGHT]
    tool = Part.Face(Part.makePolygon(v + v[:1])).extrude(App.Vector(0, 0, SCALE*100))
    window = doc.Skin.Shape.common(tool)
    doc.Skin.Shape = doc.Skin.Shape.cut(tool)
    grp = doc.addObject('App::DocumentObjectGroup', 'Details')
    for name, shape, color, tr in (
            ('Propeller', Part.makeCompound([blade.transformGeometry(matrix(m)) for m in BLADE_POS]), (0.45, 0.3, 0.18), 0),
            ('Windscreen', Part.makeCompound([pane(SCREEN_FRONT), side, mir(side)]), (0.7, 0.85, 0.95), 70),
            ('Skylight', window, (0.7, 0.85, 0.95), 70),
            ('WindscreenFrame', Part.makeCompound(frame), (0.6, 0.63, 0.68), 0),
            ('HeadrestPad', solidLoft(PAD, True).transformGeometry(matrix(PAD_POS)), (0.12, 0.1, 0.1), 0)):
        obj = doc.addObject('Part::Feature', name)
        obj.Shape = shape
        grp.addObject(obj)
        if App.GuiUp:
            obj.ViewObject.ShapeColor = color
            obj.ViewObject.Transparency = tr
    doc.recompute()
    print('propeller, windscreen, skylight and headrest pad created')


addDetails()
'''


def detailCode(skin):
    # the part of the macro that creates these parts
    num = lambda v: '%.7g' % (v/MM_UNIT)
    pnt = lambda p: '(' + ', '.join(num(c) for c in p) + ')'
    row = lambda ps: '[' + ', '.join(pnt(p) for p in ps) + ']'
    grid = lambda g: '[\n' + ''.join('    ' + row(r) + ',\n' for r in g) + ']'
    sects = lambda ss: '[\n' + ''.join(f'    ({num(t)}, {row(p)}),\n' for t, p in ss) + ']'
    mat = lambda m: repr([[float('%.12g' % v) for v in r] for r in m/[1, 1, 1, MM_UNIT]])
    front, side, lines = windscreen(skin)
    pads, pos = pad(skin)
    rep = {'@BLADE@': sects(blade()),
           '@BLADEPOS@': '[' + ', '.join(mat(propMatrix(skin, PROP_ANGLE + a)) for a in (0, 180)) + ']',
           '@FRONT@': grid(front), '@SIDE@': grid(side),
           '@FRAMELINES@': '{\n' + ''.join(f'    {k!r}: {row(v)},\n' for k, v in lines.items()) + '}',
           '@SKYLIGHT@': row(skylight(skin)), '@FRAMED@': num(FRAME), '@PAD@': sects(pads), '@PADPOS@': mat(pos)}
    txt = DETAILS
    for key, val in rep.items():
      txt = txt.replace(key, val)
    return txt
