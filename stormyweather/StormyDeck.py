# -*- coding: utf-8 -*-
"""
Deck of the yawl Stormy Weather with the cockpit and the deck house, for StormySurf.

The dimensions are measured in the deck plan and the elevation (sail plan) of the drawing
ln_StormyWeather.jpg. Units and coordinates are those of the hull: x from the stern to the
bow, y to port, z from the waterline. Not shown in the drawing and therefore assumed: the
camber of the deck, the depth of the cockpit and the thickness of the walls.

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
from scipy.interpolate import make_interp_spline

from StormySkin import cntrPnts, line, params, splSurf, Z_REF

CAMBER = 6.6/158.0**2                  # assumed: 80 mm at the largest breadth, the same curve everywhere

# measured, but see WALL, FLOOR and the heights of the hatches
DIMS = dict(
    # deck house: x aft and in front, half breadth, height of the roof at the center line aft and
    # in front, height of the crown of the roof
    HOUSE=(401.0, 673.0, 76.0, 115.5, 114.0, 4.0),
    # on the roof: x, x, y, y, height above the roof: companionway, its sliding cover, starboard hatch
    HATCHES=[(398.5, 484.0, -20.3, 29.5, 1.5), (484.0, 571.0, -21.5, 30.5, 3.0), (538.0, 604.0, -75.0, -23.5, 2.5)],
    # cockpit well: x aft and in front, half breadths there
    WELL=(168.0, 344.5, 27.0, 30.0),
    FLOOR=48.0,                                                  # assumed: 45 cm below the deck
    # coaming: outer side (x, y) and upper edge (x, z) from aft to the deck house, thickness
    COAMING=[(108.0, 49.5), (150.0, 56.0), (200.0, 62.0), (250.0, 66.5), (300.0, 70.5), (350.0, 73.5), (401.0, 76.0)],
    COAMTOP=[(105.0, 88.5), (200.0, 87.3), (300.0, 88.0), (350.0, 89.7), (401.0, 93.0)],
    COAMTHICK=2.7,
    COAMAFT=(120.5, 123.2),                                      # transverse coaming
    LOCKER=(95.0, 120.5, 21.5, 2.5),                             # hatch behind it: x, x, half breadth, height
    WALL=2.5)                                                    # assumed: 30 mm

DECK = '''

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
    crv.interpolate([vec((x, f*y, 60)) for x, y in pnts])
    return crv.toShape()


def coaming(f, below, above):
    t = COAMTHICK
    a, b = side(COAMING, f), side([(x, y - t) for x, y in COAMING], f)
    ends = [Part.makeLine(vec((x, f*y, 60)), vec((x, f*(y - t), 60))) for x, y in (COAMING[0], COAMING[-1])]
    return Part.Face(Part.Wire([a, ends[1], b, ends[0]])).extrude(vec((0, 0, 60))).cut(below).cut(above)


def addDeck():
    doc = App.ActiveDocument
    # the walls stand on the deck: everything below it is cut off
    mid = surface('deckMid')
    below = mid.extrude(vec((0, 0, -60)))
    under = mid.extrude(vec((0, 0, 60)))

    xA, xF, b, w = HOUSE[0], HOUSE[1], HOUSE[2], WALL
    house = roof(xA, xF, b, 0, 62).cut(roof(xA + w, xF - w, b - w, -w, 61)).cut(below)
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
    deck = join(deck, 'deck').cut(inner).cut(box(xA + w, xF - w, w - b, b - w, 62, 130))

    top = Part.Face(Part.makePolygon([vec((x, -100, z)) for x, z in COAMTOP + [(401, 140), (105, 140), COAMTOP[0]]])).extrude(vec((0, 200, 0)))
    coam = [coaming(f, below, top) for f in (1, -1)]
    # the transverse coaming ends at the longitudinal ones
    xs, xe = COAMAFT
    (xa, ya), (xb, yb) = COAMING[:2]
    y = [ya + (yb - ya)*(x - xa)/(xb - xa) - 0.6*COAMTHICK for x in COAMAFT]
    aft = solid([(xs, -y[0], 60), (xe, -y[1], 60), (xe, y[1], 60), (xs, y[0], 60)], (0, 0, 60)).cut(below).cut(top)
    coam = coam[0].fuse([aft, coam[1]])
    xs, xe, h, z = LOCKER
    lid = box(xs, xe, -h, h, 60, 120).cut(below)
    lid = lid.cut(mid.translated(vec((0, 0, z))).extrude(vec((0, 0, 60))))

    for name, shape, color in (('Deck', deck, (0.80, 0.65, 0.42)), ('DeckHouse', house, (0.93, 0.93, 0.90)),
                               ('Hatches', Part.makeCompound(hatches + [lid]), (0.55, 0.35, 0.2)),
                               ('CockpitWell', well, (0.80, 0.65, 0.42)), ('Coaming', coam, (0.55, 0.35, 0.2))):
        if not shape.isValid() or (name != 'Deck' and not shape.Solids):
            print('WARNING: %s is not valid' % name)
        obj = doc.addObject('Part::Feature', name)
        obj.Shape = shape
        if App.GuiUp:
            obj.ViewObject.ShapeColor = color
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


def deckGrid(g):
    # grid of the deck, port side: rows from the stern to the bow, each from the center line to
    # the edge of the skin g. The first row is the upper edge of the transom
    edge = np.concatenate([g['sideA'], g['sideF'][1:]])[:, 0]
    first = g['transom'][0]
    q = np.linspace(0, 1, len(first))
    xF = edge[6, 0]                                              # frame 2, from here on the rows are straight
    res = []
    for x, y, z in edge:
      f = np.clip((x - edge[0, 0])/(xF - edge[0, 0]), 0, 1)
      xc = f*xF if f < 1 else x
      xs = xc + (x - xc)*q**3
      p = np.column_stack([xs, y*q, line('zu', xs, Z_REF) + f*camber(y, y*q)])
      p[:, 2] += (z - p[-1, 2])*q**2
      res.append(p)
    res = np.array(res)
    # the difference to the transom fades out
    d = first - res[0]
    f = np.clip((edge[:, 0] - edge[0, 0])/(xF - edge[0, 0]), 0, 1)
    return res + ((1 - f)**2)[:, None, None]*d, edge


def deckSurfaces(skin):
    g = skin.grids()
    deck, edge = deckGrid(g)
    side = np.concatenate([g['sideA'], g['sideF'][1:]])
    n = len(g['sideA']) - 1
    # same parameters and tangents as the skin and the transom, i.e. exactly the same edges
    u, v = params(side, 0), params(g['transom'], 1)
    dS = make_interp_spline(u, deck, k=3).derivative()(u[n])
    dS[-1] = make_interp_spline(u, side[:, 0], k=3).derivative()(u[n])
    # surface over the whole breadth with a slightly lower position, it cuts off the walls
    xs, ys = np.linspace(85, 690, 45), np.linspace(-95, 95, 9)
    half = np.interp(xs, edge[:, 0], edge[:, 1])
    f = np.clip((xs - edge[0, 0])/(edge[6, 0] - edge[0, 0]), 0, 1)
    z = line('zu', xs, Z_REF)[:, None] + f[:, None]*camber(half[:, None], ys[None]) - 0.3
    mid = np.stack([np.repeat(xs[:, None], 9, 1), np.repeat(ys[None], 45, 0), z], axis=2)
    return {'deckA': splSurf(deck[:n+1], u[:n+1], v, None, dS), 'deckF': splSurf(deck[n:], u[n:], v, dS),
            'deckMid': splSurf(mid, params(mid, 0), params(mid, 1))}


def deckCode(skin, surfText):
    # the part of the macro that creates the deck
    dims = ''.join(f'{k} = {v!r}\n' for k, v in DIMS.items())
    return DECK.replace('@SURFS@', surfText(deckSurfaces(skin))).replace('@DIMS@', dims)
