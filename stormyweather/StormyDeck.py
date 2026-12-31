# -*- coding: utf-8 -*-
"""
Deck of the yawl Stormy Weather with the cockpit, the deck house, the skylights, the fore
hatch, the winches, both masts with their booms, the cap rail and the tiller, for StormySurf.

The dimensions are measured in the deck plan and the elevation (sail plan) of the drawing
ln_StormyWeather.jpg. Units and coordinates are those of the hull: x from the stern to the
bow, y to port, z from the waterline. The deck lies below the upper edge of the skin, which
forms a low bulwark, see BULWARK. Not shown in the drawing and therefore assumed: the
camber of the deck, the depth of the cockpit, the thickness of the walls, the height of
the winches, the height of the extended sides of the deck house and that of the tiller.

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
from scipy.interpolate import BSpline, PchipInterpolator, make_interp_spline

from StormyCntr import YC
from StormySkin import line, params, splSurf, Z_REF

CAMBER = 6.6/158.0**2                  # assumed: 80 mm at the largest breadth, the same curve everywhere

# height of the bulwark (x, height): distance of the edge of the deck from the contour zu. It is the
# white line below the upper edge of the hull in the elevation, faint aft of x = 400
BULWARK = [(0, 12.6), (100, 12.4), (160, 12.6), (220, 14.0), (280, 15.7), (340, 17.6), (400, 18.9), (460, 19.1), (580, 18.7),
           (640, 18.1), (700, 17.8), (760, 17.8), (820, 18.3), (880, 19.0), (940, 19.8), (1000, 20.5), (1060, 21.0),
           (1120, 21.3), (1240, 21.8), (1370, 22.4)]

# cap rail on the bulwark: distances of its outer and inner edge from the contour y (x, distance), mean
# values of both sides. It is wider at the shrouds of both masts
CAPOUT = [(21, 3.6), (100, 4.0), (200, 4.2), (400, 4.0), (500, 4.0), (600, 4.7), (680, 4.9), (760, 4.0), (830, 3.2),
          (900, 2.7), (1000, 2.2), (1100, 1.7), (1200, 1.1), (1300, 0.8), (1369, 0.6)]
CAPIN = [(40, 4.0), (94, 4.0), (100, 6.5), (109, 12.8), (169, 12.8), (177, 6.5), (185, 3.2), (300, 2.9), (480, 2.9), (600, 2.3),
         (650, 2.3), (720, 2.8), (780, 3.7), (841, 4.6), (848, 9.0), (857, 15.0), (932, 15.5), (940, 9.0), (948, 5.9),
         (1000, 5.7), (1100, 5.8), (1200, 6.3), (1300, 7.0), (1350, 7.2)]
CAPSTERN = [(10.5, 0.0), (11.5, 15.0), (14.0, 28.0), (18.7, 39.0), (24.0, 46.0), (31.0, 50.8)]  # inner edge aft (x, y)
CAPBOW = 1347.0                        # in front of it the rail covers the whole breadth
CAPTHICK = 2.5                         # assumed: 30 mm

# measured, but see WALL, FLOOR and the heights of the hatches
DIMS = dict(
    # deck house: x aft and in front, half breadth, height of the roof at the center line aft and
    # in front, height of the crown of the roof
    HOUSE=(401.0, 673.0, 76.0, 115.5, 114.0, 4.0),
    # the sides of the house extend forward: x of the end, height of the upper edge at the house
    # and at the end (assumed: like the edge of the roof)
    SIDEEXT=(750.0, 110.0, 109.6),
    # portholes in both sides of the house: x, radius of the glass and of the ring, thickness of the
    # ring. They are half way between the deck and the edge of the roof (PORTZ)
    PORTHOLES=[461.0, 529.0, 601.0],
    PORTSIZE=(6.8, 8.5, 0.8),
    # on the roof: x, x, y, y, height above the roof: companionway, its sliding cover, starboard hatch
    HATCHES=[(398.5, 484.0, -20.3, 29.5, 1.5), (484.0, 571.0, -21.5, 30.5, 3.0), (538.0, 604.0, -75.0, -23.5, 2.5)],
    # cockpit well: x aft and in front, half breadths there
    WELL=(168.0, 344.5, 27.0, 30.0),
    FLOOR=33.0,                                                  # assumed: 45 cm below the deck
    # coaming: outer side (x, y) and upper edge (x, z) from aft to the deck house, thickness
    COAMING=[(108.0, 49.5), (150.0, 56.0), (200.0, 62.0), (250.0, 66.5), (300.0, 70.5), (350.0, 73.5), (401.0, 76.0)],
    COAMTOP=[(105.0, 88.5), (200.0, 87.3), (300.0, 88.0), (350.0, 89.7), (401.0, 93.0)],
    COAMTHICK=2.7,
    COAMAFT=(120.5, 123.2),                                      # transverse coaming
    LOCKER=(95.0, 120.5, 21.5, 2.5),                             # hatch behind it: x, x, half breadth, height
    WALL=2.5,                                                    # assumed: 30 mm
    # skylights: x aft and in front, half breadth, heights above the deck at the center line of the
    # sides and the ridge, half breadth of the ridge, x of the panes, y of the panes
    SKYLIGHTS=[(720.0, 801.0, 37.5, 26.8, 31.8, 3.5, [(728.0, 757.0), (764.5, 792.5)], (11.0, 30.5)),
               (950.0, 1004.5, 28.5, 25.7, 29.7, 3.2, [(955.5, 975.0), (980.0, 999.0)], (7.5, 24.5))],
    # fore hatch: x, x, half breadth, height above the deck, x and radius of the round glass
    FOREHATCH=(1030.0, 1082.0, 26.5, 25.0, 1056.0, 6.5),
    # winches: x, y, radius of the base, on the deck and on the roof of the deck house
    WINCHES=[(269.0, 98.0, 6.3), (268.0, -91.0, 6.3), (436.0, 127.5, 5.2), (433.5, -127.0, 5.2)],
    ROOFWINCHES=[(411.0, 67.5, 6.3), (410.0, -67.0, 6.3), (441.0, 42.5, 6.3)],
    WINCHH=12.0,                                                 # assumed: 144 mm
    # capstan for the anchor chain: x, radius of the base and of the head, height
    CAPSTAN=(1150.0, 13.0, 7.0, 37.0),
    # main mast: x at the deck, rake (x per z), heights of the foot and the top, half sizes of the
    # cross section, (height, factor for the cross section): taper
    MAST=(899.0, -0.0385, -85.0, 1760.0, 11.75, 8.3, [(1130.0, 1.0), (1540.0, 0.55), (1760.0, 0.3)]),
    MIZZEN=(134.2, -0.029, 36.0, 846.0, 6.2, 5.0, [(640.0, 1.0), (800.0, 0.6), (846.0, 0.4)]),
    # booms: length from the center of the mast to the aft end, heights at the mast and aft, half
    # height, half breadth (that of the main boom is assumed)
    MAINBOOM=(644.0, 223.0, 223.0, 6.2, 5.0),
    MIZZENBOOM=(254.0, 191.0, 190.0, 4.7, 4.2),
    # rail around the mast: x, x, y, y of the sides, width of the front part, lower and upper edge
    # above the deck, x of the posts
    RAIL=(877.0, 915.5, 11.0, 15.0, 3.0, 36.0, 39.0, (880.0, 912.0)),
    # winches at the rail: x, y, radius, height, point of the rail where the arm begins, handle
    MASTWINCHES=[(866.0, 38.0, 7.5, 12.0, (884.0, 13.0), True), (921.0, 21.0, 2.8, 6.0, (913.5, 13.0), False),
                 (921.0, -20.5, 2.8, 6.0, (913.5, -13.0), False)],
    # tiller: x, height, half width, half height; the heights are assumed
    TILLER=[(171.5, 76.0, 5.3, 3.0), (195.0, 77.8, 4.8, 2.8), (225.0, 79.8, 4.1, 2.4), (265.0, 82.0, 2.9, 2.0), (305.0, 83.5, 1.9, 1.8)],
    STOCK=3.2)                                                   # radius of the rudder stock (assumed)

DECK = '''

import math

# deck with cockpit and deck house
SURFS.update({
@SURFS@})
@DIMS@

def solid(pnts, ext):
    # prism on the polygon pnts
    p = [vec(q) for q in pnts]
    return Part.Face(Part.makePolygon(p + p[:1])).extrude(vec(ext))


def box(x0, x1, y0, y1, z0, z1):
    return solid([(x0, y0, z0), (x1, y0, z0), (x1, y1, z0), (x0, y1, z0)], (0, 0, z1 - z0))


def roof(x0, x1, half, lift, low):
    # body below the roof, raised by lift. The roof is an arc, straight in x direction
    xA, xF, b, zA, zF, crown = HOUSE
    s = (zF - zA)/(xF - xA)
    z = zA + s*(x0 - xA) + lift
    e = z - crown*(half/b)**2
    top = Part.Arc(vec((x0, half, e)), vec((x0, 0, z)), vec((x0, -half, e))).toShape()
    rest = Part.makePolygon([vec(q) for q in ((x0, -half, e), (x0, -half, low), (x0, half, low), (x0, half, e))])
    return Part.Face(Part.Wire([top] + rest.Edges)).extrude(vec((x1 - x0, 0, s*(x1 - x0))))


def side(pnts, f):
    crv = Part.BSplineCurve()
    crv.interpolate([vec((x, f*y, 40)) for x, y in pnts])
    return crv.toShape()


def coaming(f, below, above):
    t = COAMTHICK
    a, b = side(COAMING, f), side([(x, y - t) for x, y in COAMING], f)
    ends = [Part.makeLine(vec((x, f*y, 40)), vec((x, f*(y - t), 40))) for x, y in (COAMING[0], COAMING[-1])]
    return Part.Face(Part.Wire([a, ends[1], b, ends[0]])).extrude(vec((0, 0, 80))).cut(below).cut(above)


def ruled(prof, x0, x1, z, s):
    # body with the cross section prof (y, z above the deck) from x0 to x1, parallel to the
    # deck: height z at x0, slope s
    return solid([(x0, y, z + h) for y, h in prof], (x1 - x0, 0, s*(x1 - x0)))


def skylight(sky, z, s, below):
    # frame and panes of a skylight. z: height of the deck in the middle, s: slope
    x0, x1, b, hs, hr, br, xPane, (y0, y1) = sky
    w, t = WALL, 1.5
    at = lambda x: z + s*(x - 0.5*(x0 + x1))
    prof = lambda b, d: [(-b, -20), (b, -20), (b, hs - d), (br, hr - d), (-br, hr - d), (-b, hs - d)]
    frame = ruled(prof(b, 0), x0, x1, at(x0), s).cut(ruled(prof(b - w, t), x0 + w, x1 - w, at(x0 + w), s)).cut(below)
    top = lambda y: hs + (hr - hs)*(b - y)/(b - br)              # height of the inclined top
    panes = []
    for xa, xe in xPane:
        for f in (1, -1):
            body = lambda dl, dh: ruled([(f*y0, top(y0) + dl), (f*y1, top(y1) + dl), (f*y1, top(y1) + dh), (f*y0, top(y0) + dh)], xa, xe, at(xa), s)
            frame = frame.cut(body(-4, 4))
            panes.append(body(-1.1, -0.5))
    return frame, panes


def foreHatch(z, s, below):
    x0, x1, b, h, xg, rg = FOREHATCH
    w = WALL
    at = lambda x: z + s*(x - 0.5*(x0 + x1))
    slab = lambda x0, x1, b, h0, h1: ruled([(-b, h0), (b, h0), (b, h1), (-b, h1)], x0, x1, at(x0), s)
    frame = slab(x0 + 1, x1 - 1, b - 1, -20, h - 1.5).cut(slab(x0 + 1 + w, x1 - 1 - w, b - 1 - w, -21, h)).cut(below)
    hole = Part.makeCylinder(SCALE*rg, SCALE*20, vec((xg, 0, z + h - 10)))
    glass = slab(x0, x1, b, h - 1.2, h - 0.4).common(hole)
    return frame.fuse(slab(x0, x1, b, h - 1.5, h).cut(hole)), glass


def turned(x, y, z, prof):
    # body of revolution, prof: radius and height
    p = [vec((x + a, y, z + h)) for a, h in prof]
    return Part.Face(Part.makePolygon(p + p[:1])).revolve(vec((x, y, 0)), App.Vector(0, 0, 1), 360)


def winch(x, y, z, r, support=None, h=WINCHH):
    # base, waisted drum and head with the socket for the handle
    prof = [(0, -4), (r, -4), (r, 0.14*h), (0.8*r, 0.2*h), (0.62*r, 0.35*h), (0.6*r, 0.65*h), (0.8*r, 0.82*h), (0.8*r, h),
            (0.2*r, h), (0.2*r, 0.75*h), (0, 0.75*h)]
    if support is None:
        prof = [(a, max(b, 0)) for a, b in prof[2:]]
        return turned(x, y, z, [(0, 0), (r, 0)] + prof)
    return turned(x, y, z, prof).cut(support)


def capstan(z, below):
    x, r, rh, h = CAPSTAN
    return turned(x, 0, z, [(0, -4), (r, -4), (r, 0.18*h), (0.75*r, 0.25*h), (0.42*r, 0.35*h), (0.4*r, 0.65*h), (rh, 0.85*h), (rh, h), (0, h)]).cut(below)


def portholes():
    # openings, rings and panes of the portholes on both sides
    b = HOUSE[2]
    rg, rr, t = PORTSIZE
    disk = lambda x, z, r, f, y0, y1: Part.makeCylinder(SCALE*r, SCALE*(y1 - y0), vec((x, f*y0, z)), App.Vector(0, f, 0))
    pos = [(x, z, f) for x, z in zip(PORTHOLES, PORTZ) for f in (1, -1)]
    holes = [disk(x, z, rg, f, b - WALL - 1, b + t + 1) for x, z, f in pos]
    rings = [disk(x, z, rr, f, b, b + t).cut(h) for (x, z, f), h in zip(pos, holes)]
    return holes, rings, [disk(x, z, rg, f, b - 1.6, b - 1.0) for x, z, f in pos]


def oval(x, y, z, a, b, n, upright):
    # closed curve with the half axes a and b, n > 2: with flattened sides. It lies in the
    # plane z = const. or, if upright, in the plane x = const.
    pnts = []
    for k in range(24):
        c, s = math.cos(math.pi*k/12), math.sin(math.pi*k/12)
        u = math.copysign(a*abs(c)**(2.0/n), c)
        v = math.copysign(b*abs(s)**(2.0/n), s)
        pnts.append(vec((x, y + u, z + v) if upright else (x + u, y + v, z)))
    crv = Part.BSplineCurve()
    crv.interpolate(pnts, PeriodicFlag=True)
    return Part.Wire([crv.toShape()])


def mast(dims, deckZ, n):
    x, rake, z0, z1, a, b, taper = dims
    sec = lambda z, f: oval(x + rake*(z - deckZ), 0, z, f*a, f*b, n, False)
    # the lower part has the same cross section everywhere
    low = Part.makeLoft([sec(z0, 1.0), sec(taper[0][0], taper[0][1])], True, True)
    return low.fuse([Part.makeLoft([sec(*p), sec(*q)], True, True) for p, q in zip(taper[:-1], taper[1:])])


def boom(dims, mastDims, deckZ, pole):
    # boom with the gooseneck at the mast, thinner towards both ends
    length, zF, zA, h, b = dims
    xM = mastDims[0] + mastDims[1]*(zF - deckZ)
    x1, x0 = xM - mastDims[4] - 4.0, xM - length
    at = lambda f: (x0 + f*(x1 - x0), zA + f*(zF - zA))
    body = Part.makeLoft([oval(at(f)[0], 0, at(f)[1], g*b, g*h, 2.3, True)
                          for f, g in ((0.0, 0.75), (0.25, 0.93), (0.5, 1.0), (0.75, 0.97), (1.0, 0.85))], True, False)
    neck = Part.makeCylinder(SCALE*1.6, SCALE*(xM - x1 + 4), vec((x1 - 4, 0, zF)), App.Vector(1, 0, 0))
    return body.fuse(neck).cut(pole)


def strip(name):
    # solid with four long sides (surfaces) and flat ends
    sides = [surface('%s%d' % (name, k)) for k in range(4)]
    ends = []
    for u in (0, -1):
        p = [vec(SURFS['%s%d' % (name, k)][0][u][0]) for k in range(4)]
        ends.append(Part.Face(Part.makePolygon(p + p[:1])))
    shell = join(sides + ends, name)
    solid = Part.Solid(shell)
    if solid.Volume < 0:
        solid.reverse()
    return solid


def capRail():
    half = [strip('capSide'), strip('capBow')]
    return half[0].fuse([half[1]] + [mirrored(s) for s in half])


def bar(p, q, w, z0, z1):
    # horizontal bar of the width w from p to q (x, y)
    d = math.hypot(q[0] - p[0], q[1] - p[1])
    nx, ny = -0.5*w*(q[1] - p[1])/d, 0.5*w*(q[0] - p[0])/d
    return solid([(p[0] + nx, p[1] + ny, z0), (q[0] + nx, q[1] + ny, z0), (q[0] - nx, q[1] - ny, z0), (p[0] - nx, p[1] - ny, z0)], (0, 0, z1 - z0))


def mastRail(below):
    x0, x1, y0, y1, w, h0, h1, posts = RAIL
    z0, z1 = MASTZ + h0, MASTZ + h1
    parts = [box(x0, x1, y0, y1, z0, z1), box(x0, x1, -y1, -y0, z0, z1), box(x1 - w, x1, -y0, y0, z0, z1)]
    for x in posts:
        for y in (0.5*(y0 + y1), -0.5*(y0 + y1)):
            parts.append(Part.makeCylinder(SCALE*1.4, SCALE*(z0 - MASTZ + 5), vec((x, y, MASTZ - 5))).cut(below))
    drums = []
    for x, y, r, h, p, handle in MASTWINCHES:
        parts.append(bar(p, (x, y), min(3.5, 1.6*r), z0, z1).cut(Part.makeCylinder(SCALE*0.6*r, SCALE*20, vec((x, y, z0 - 5)))))
        drums.append(winch(x, y, z1, r, h=h))
        if handle:
            drums.append(bar((x, y - 12.5), (x, y + 12.5), 2.5, z1 + h, z1 + h + 1.5))
    return parts[0].fuse(parts[1:]), drums


def tiller():
    # tiller and rudder stock (x, z at the lower end and slope: STOCKLINE)
    arm = Part.makeLoft([oval(x, 0, z, b, h, 2.6, True) for x, z, b, h in TILLER], True, False)
    x0, z0, slope = STOCKLINE
    z1 = TILLER[0][1] - 1.5
    p, q = vec((x0, 0, z0)), vec((x0 + (z1 - z0)/slope, 0, z1))
    stock = Part.makeCylinder(SCALE*STOCK, (q - p).Length, p, q - p)
    return arm.fuse(stock), stock


def addDeck():
    doc = App.ActiveDocument
    # the walls stand on the deck: everything below it is cut off
    mid = surface('deckMid')
    below = mid.extrude(vec((0, 0, -60)))
    under = mid.extrude(vec((0, 0, 60)))

    xA, xF, b, w = HOUSE[0], HOUSE[1], HOUSE[2], WALL
    house = roof(xA, xF, b, 0, 40).cut(roof(xA + w, xF - w, b - w, -w, 39)).cut(below)
    xE, zH, zE = SIDEEXT
    ext = [solid([(xF - w, y, 40), (xE, y, 40), (xE, y, zE), (xF - w, y, zH - (zE - zH)*w/(xE - xF))], (0, w, 0)).cut(below) for y in (b - w, -b)]
    house = house.fuse(ext).removeSplitter()
    holes, rings, portGlass = portholes()
    for h in holes:
        house = house.cut(h)
    hatches = [box(x0, x1, y0, y1, 90, 130).common(roof(xA - 5, xF, b, h, 62)).cut(roof(xA, xF, b, 0, 62))
               for x0, x1, y0, y1, h in HATCHES]
    hatches = [h.common(box(x0, x1, y0, y1, 105, 130)) for h, (x0, x1, y0, y1, _) in zip(hatches, HATCHES)]

    x0, x1, h0, h1 = WELL
    plan = lambda t, z: [(x0 - t, -h0 - t, z), (x1 + t, -h1 - t, z), (x1 + t, h1 + t, z), (x0 - t, h0 + t, z)]
    inner = solid(plan(0, FLOOR), (0, 0, 60))
    well = solid(plan(w, FLOOR - w), (0, 0, 60)).cut(inner).cut(under)

    deck = [surface(n) for n in ('deckA', 'deckF')]
    if MIRROR:
        deck += [mirrored(s) for s in deck]
    deck = join(deck, 'deck').cut(inner).cut(box(xA + w, xF - w, w - b, b - w, 40, 130))

    frames, glass = [], portGlass
    for sky, (z, s) in zip(SKYLIGHTS, SKYDECK):
        a, b = skylight(sky, z, s, below)
        frames.append(a)
        glass += b
    a, b = foreHatch(*HATCHDECK, below)
    glass.append(b)
    frames.append(a)
    for x0, x1, h in [k[:3] for k in SKYLIGHTS] + [(FOREHATCH[0] + 1, FOREHATCH[1] - 1, FOREHATCH[2] - 1)]:
        deck = deck.cut(box(x0 + w, x1 - w, w - h, h - w, 40, 160))
    solidRoof = roof(xA, xF, HOUSE[2], 0, 62)
    winches = [winch(x, y, z, r, below) for (x, y, r), z in zip(WINCHES, WINCHZ)]
    winches += [winch(x, y, z, r, solidRoof) for (x, y, r), z in zip(ROOFWINCHES, ROOFWINCHZ)]
    winches.append(capstan(CAPSTANZ, below))
    pole, mizzen = mast(MAST, MASTZ, 3.0), mast(MIZZEN, MIZZENZ, 2.3)
    deck = deck.cut(pole).cut(mizzen)
    booms = [boom(MAINBOOM, MAST, MASTZ, pole), boom(MIZZENBOOM, MIZZEN, MIZZENZ, mizzen)]
    rail, drums = mastRail(below)
    winches += drums
    helm, stock = tiller()
    well = well.cut(stock)

    top = Part.Face(Part.makePolygon([vec((x, -100, z)) for x, z in COAMTOP + [(401, 140), (105, 140), COAMTOP[0]]])).extrude(vec((0, 200, 0)))
    coam = [coaming(f, below, top) for f in (1, -1)]
    # the transverse coaming ends at the longitudinal ones
    xs, xe = COAMAFT
    (xa, ya), (xb, yb) = COAMING[:2]
    y = [ya + (yb - ya)*(x - xa)/(xb - xa) - 0.6*COAMTHICK for x in COAMAFT]
    aft = solid([(xs, -y[0], 40), (xe, -y[1], 40), (xe, y[1], 40), (xs, y[0], 40)], (0, 0, 80)).cut(below).cut(top)
    coam = coam[0].fuse([aft, coam[1]])
    xs, xe, h, z = LOCKER
    lid = box(xs, xe, -h, h, 40, 120).cut(below)
    lid = lid.cut(mid.translated(vec((0, 0, z))).extrude(vec((0, 0, 60))))

    for name, shape, color in (('Deck', deck, (0.80, 0.65, 0.42)), ('DeckHouse', house, (0.93, 0.93, 0.90)),
                               ('Hatches', Part.makeCompound(hatches + [lid]), (0.55, 0.35, 0.2)),
                               ('CockpitWell', well, (0.80, 0.65, 0.42)), ('Coaming', coam, (0.55, 0.35, 0.2)),
                               ('Skylights', Part.makeCompound(frames[:-1]), (0.55, 0.35, 0.2)),
                               ('ForeHatch', frames[-1], (0.55, 0.35, 0.2)),
                               ('Portholes', Part.makeCompound(rings), (0.75, 0.65, 0.40)),
                               ('Glass', Part.makeCompound(glass), (0.55, 0.75, 0.85)),
                               ('CapRail', capRail(), (0.55, 0.35, 0.2)), ('MainMast', pole, (0.85, 0.68, 0.40)),
                               ('MizzenMast', mizzen, (0.85, 0.68, 0.40)), ('MainBoom', booms[0], (0.85, 0.68, 0.40)),
                               ('MizzenBoom', booms[1], (0.85, 0.68, 0.40)),
                               ('MastRail', rail, (0.55, 0.35, 0.2)),
                               ('Tiller', helm, (0.55, 0.35, 0.2)),
                               ('Winches', Part.makeCompound(winches), (0.75, 0.65, 0.40))):
        if not shape.isValid() or (name != 'Deck' and not shape.Solids):
            print('WARNING: %s is not valid' % name)
        obj = doc.addObject('Part::Feature', name)
        obj.Shape = shape
        if App.GuiUp:
            obj.ViewObject.ShapeColor = color
            if name == 'Glass':
                obj.ViewObject.Transparency = 50
        print('%s with %d faces created' % (name, len(shape.Faces)))
    doc.recompute()
    if App.GuiUp:
        import FreeCADGui as Gui
        Gui.SendMsgToActiveView('ViewFit')


addDeck()
'''


def camber(half, y):
    # height of the deck above its edge
    return CAMBER*(half**2 - y**2)


def deckLine(x):
    # height of the edge of the deck in the side view
    return line('zu', x, Z_REF) - PchipInterpolator(*np.array(BULWARK, float).T)(x)


def section(surf, axis, t, n=400):
    # points of a B-spline surface on the curve with the parameter t in the direction axis
    p, k, m, d = surf
    a, b = [np.repeat(k[i], m[i]) for i in (0, 1)]
    if 0==axis:
      return BSpline(b, BSpline(a, p, d[0])(t), d[1])(np.linspace(k[1][0], k[1][-1], n))
    return BSpline(a, BSpline(b, np.moveaxis(p, 1, 0), d[1])(t), d[0])(np.linspace(k[0][0], k[0][-1], n))


def crossing(p):
    # point of the curve p (running downwards) at the height of the edge of the deck, None if it is above
    d = p[:, 2] - deckLine(p[:, 0])
    j = np.nonzero(d <= 0)[0]
    if not len(j):
      return None
    j = max(j[0], 1)
    return p[j-1] + d[j-1]/(d[j-1] - d[j])*(p[j] - p[j-1])


def deckGrid(skin):
    # grid of the deck, port side: rows from the stern to the bow, each from the center line to
    # the skin. The first row lies on the transom
    srf = skin.surfaces()
    edge = []
    for a, b in (('sideA', 'keelA'), ('sideF', 'keelF')):
      for t in srf[a][1][0][0 if 'sideA'==a else 1:]:
        q = crossing(np.concatenate([section(srf[n], 0, t) for n in (a, b)]))
        if q is not None:
          edge.append(q)
    # the bow: where the deck meets the stem
    xs = np.linspace(edge[-1][0], skin.tip[0], 2000)
    xB = xs[np.nonzero(skin.keelLine(xs) >= deckLine(xs))[0][0]]
    edge = np.array([e for e in edge if e[0] < xB - 4])
    f = np.array([0.4, 0.1])                                     # the skin is nearly flat there
    x = xB - f*(xB - edge[-1, 0])
    e = np.column_stack([x, 0*x, deckLine(x)])
    for k in range(len(x)):
      p = skin.section(x[k])
      e[k, 1] = np.interp(-e[k, 2], -p[:, 2], p[:, 1])
    edge = np.vstack([edge, e, [xB, 0.02, deckLine(xB)]])

    q = np.linspace(0, 1, 17)
    t = np.array([crossing(section(srf['transom'], 1, v)) for v in np.linspace(0, 1, 60)])
    t[-1] = edge[0]
    first = np.column_stack([np.interp(q, t[:, 1]/t[-1, 1], c) for c in t.T])
    xF = skin.x[0]                                               # frame 2, from here on the rows are straight
    res = []
    fade = np.clip((edge[:, 0] - edge[0, 0])/(xF - edge[0, 0]), 0, 1)
    for (x, y, z), f in zip(edge, fade):
      xc = first[0, 0] + f*(xF - first[0, 0]) if f < 1 else x
      xs = xc + (x - xc)*q**3
      res.append(np.column_stack([xs, y*q, deckLine(xs) + f*camber(y, y*q)]))
    res = np.array(res)
    # the difference to the transom fades out
    res += ((1 - fade)**2)[:, None, None]*(first - res[0])
    res[:, -1] = edge
    return res, edge


def deckZ(edge, x, y):
    # height of the deck
    f = np.clip((x - edge[0, 0])/(117.5 - edge[0, 0]), 0, 1)
    return deckLine(x) + f*camber(np.interp(x, edge[:, 0], edge[:, 1]), y)


def heights(edge, skin):
    # height of the deck or the roof at the positions of the fittings, for the macro
    def mid(x0, x1):
      z0, z1 = deckZ(edge, np.array([x0, x1]), 0.0)
      return round(float(deckZ(edge, 0.5*(x0 + x1), 0.0)), 3), round(float((z1 - z0)/(x1 - x0)), 5)
    xA, xF, b, zA, zF, crown = DIMS['HOUSE']
    edgeZ = lambda x: zA + (zF - zA)*(x - xA)/(xF - xA) - crown
    return dict(PORTZ=[round(0.5*float(deckZ(edge, x, b) + edgeZ(x)), 3) for x in DIMS['PORTHOLES']],
                SKYDECK=[mid(*k[:2]) for k in DIMS['SKYLIGHTS']], HATCHDECK=mid(*DIMS['FOREHATCH'][:2]),
                WINCHZ=[round(float(deckZ(edge, x, y)), 3) for x, y, _ in DIMS['WINCHES']],
                ROOFWINCHZ=[round(zA + (zF - zA)*(x - xA)/(xF - xA) - crown*(y/b)**2, 3) for x, y, _ in DIMS['ROOFWINCHES']],
                # rudder stock: it begins just above the skin
                STOCKLINE=(round(float(skin.xStock) - 5, 3), round(float(np.interp(skin.xStock, *skin.zr.T)) - 5*skin.r, 3), round(float(skin.r), 5)),
                MASTZ=round(float(deckZ(edge, DIMS['MAST'][0], 0.0)), 3),
                MIZZENZ=round(float(deckZ(edge, DIMS['MIZZEN'][0], 0.0)), 3),
                CAPSTANZ=round(float(deckZ(edge, DIMS['CAPSTAN'][0], 0.0)), 3))


def capRail(skin):
    # surfaces of the cap rail, port side: the part up to CAPBOW and the solid one in front of it
    g = skin.grids()
    height = lambda x: line('zu', x, Z_REF)
    def resample(p, n):
      s = np.r_[0, np.cumsum(np.hypot(*np.diff(p, axis=0).T))]
      return np.column_stack([np.interp(np.linspace(0, s[-1], n), s, c) for c in p.T])
    def strips(name, out, inn):
      # out, inn: edges (x, y) with the same number of points
      a, b = [np.column_stack([p, height(p[:, 0])]) for p in (out, inn)]
      up = np.array([0, 0, CAPTHICK])
      curves = [a, a + up, b + up, b]
      t = np.r_[0, np.cumsum(np.maximum(np.linalg.norm(np.diff(a, axis=0), axis=1), np.linalg.norm(np.diff(b, axis=0), axis=1)))]
      spl = [make_interp_spline(t/t[-1], c, k=3) for c in curves]
      k, m = np.unique(spl[0].t, return_counts=True)
      return {f'{name}{i}': (np.stack([spl[i].c, spl[(i+1) % 4].c], axis=1), [k, np.array([0.0, 1.0])], [m, np.array([2, 2])], [3, 1])
              for i in range(4)}
    table = lambda d, x: PchipInterpolator(*np.array(d, float).T)(x)
    # around the stern: the edge of the transom, moved outwards
    xS = CAPIN[0][0]
    t = g['transom'][0][:, :2]
    x = np.linspace(t[-1, 0], xS, 12)
    base = resample(np.vstack([make_interp_spline(params(g['transom'], 1), t, k=3)(np.linspace(0, 1, 80)), np.column_stack([x, line('y', x, YC)])[1:]]), 200)
    d = np.gradient(base, axis=0)
    nrm = np.column_stack([-d[:, 1], d[:, 0]])/np.hypot(*d.T)[:, None]
    nrm[0] = [-1, 0]
    # 12 mm at the center line, further forward like CAPOUT
    w = np.interp(base[:, 1], [0, 25, base[-1, 1]], [1.0, 1.4, float(table(CAPOUT, xS))])
    aft = resample(base + w[:, None]*nrm, 40)
    inn = np.array(CAPSTERN + [(xS, line('y', xS, YC) - CAPIN[0][1])])
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(inn, axis=0).T))]
    inn = resample(PchipInterpolator(s, inn)(np.linspace(0, s[-1], 200)), 40)
    x = np.r_[np.arange(xS + 3, 190, 3), np.arange(190, 830, 12), np.arange(830, 955, 3), np.arange(960, CAPBOW - 5, 12), CAPBOW]
    y = line('y', x, YC)
    n = len(aft)
    aft[-1] = [xS, line('y', xS, YC) + table(CAPOUT, xS)]
    res = strips('capSide', np.vstack([aft, np.column_stack([x, y + table(CAPOUT, x)])]), np.vstack([inn, np.column_stack([x, y - table(CAPIN, x)])]))
    x = np.linspace(CAPBOW, skin.tip[0], 8)
    res.update(strips('capBow', np.column_stack([x, line('y', x, YC) + table(CAPOUT, x)]), np.column_stack([x, 0*x])))
    return res


def deckSurfaces(skin):
    deck, edge = deckGrid(skin)
    n = int(np.argmin(np.abs(edge[:, 0] - skin.xPost)))
    u, v = params(deck, 0), params(deck, 1)
    dS = make_interp_spline(u, deck, k=3).derivative()(u[n])
    # surface over the whole breadth with a slightly lower position, it cuts off the walls
    xs, ys = np.linspace(85, 1200, 80), np.linspace(-140, 140, 9)
    x, y = np.meshgrid(xs, ys, indexing='ij')
    mid = np.stack([x, y, deckZ(edge, x, y) - 0.3], axis=2)
    return {**capRail(skin), 'deckA': splSurf(deck[:n+1], u[:n+1], v, None, dS), 'deckF': splSurf(deck[n:], u[n:], v, dS),
            'deckMid': splSurf(mid, params(mid, 0), params(mid, 1))}, edge


def deckCode(skin, surfText):
    # the part of the macro that creates the deck
    surfs, edge = deckSurfaces(skin)
    dims = ''.join(f'{k} = {v!r}\n' for k, v in dict(DIMS, **heights(edge, skin)).items())
    return DECK.replace('@SURFS@', surfText(surfs)).replace('@DIMS@', dims)
