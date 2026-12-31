#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Decks and bulkheads of the ship Tayleur of Liverpool, for TaylleurSurf.py.

The main deck lies at the height of the sheer moulding, there the dashed lines
end that mark the breaks of forecastle and poop in the side view. It runs
through below both. The decks of forecastle and poop lie at the height of the
rail of the waist. The decks have the same edges as the parts of the skin.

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

CAMBER = 1/50                   # height of the deck in the middle by its breadth, assumed

# deck: (part of the skin, edge of it)
DECKS = {'MainDeck': (('head', 0), ('foreLow', 0), ('waistLow', 0), ('poopLow', 0)),
         'ForecastleDeck': (('foreUp', 0),), 'PoopDeck': (('poopUp', 0),)}
# bulkhead: part of the skin above the main deck, its first (0) or last (-1) section, up to the rail
BULKHEADS = {'HeadBulkhead': ('foreUp', 0, 'foreRail'), 'ForecastleBulkhead': ('foreUp', -1, None), 'PoopBulkhead': ('poopUp', 0, None)}

DECK = '''

# decks from side to side, their edges are those of the skin
SURFS.update({
@DECKS@})

# outlines of one side of the bulkheads, from the lower to the upper deck: poles, multiplicities,
# knots and degree. Poles of the lower and of the upper edge, corner on the rail or None
BULKHEADS = {
@BULKHEADS@}


def curve(poles, mults, knots, degree):
    crv = Part.BSplineCurve()
    crv.buildFromPolesMultsKnots([vec(p) for p in poles], mults, knots, False, degree)
    return crv.toShape()


def bulkhead(name):
    side, low, high, rail = BULKHEADS[name]
    s = curve(*side)
    arc = lambda poles: curve(poles, [3, 3], [0.0, 1.0], 2)
    if rail:
        # up to the rail, straight from side to side
        a, b = vec(high[0]), vec(rail)
        c, d = [App.Vector(p.x, -p.y, p.z) for p in (b, a)]
        top = [Part.LineSegment(p, q).toShape() for p, q in ((a, b), (b, c), (c, d))]
    else:
        top = [arc(high)]
    return Part.Face(Part.Wire([arc(low), s] + top + [mirrored(s)]))


def addDecks():
    doc = App.ActiveDocument
    wood, white = (0.85, 0.70, 0.47), (0.92, 0.91, 0.86)
    main = join([surface(n) for n in SURFS if n.startswith('MainDeck')], 'main deck')
    for name, shape, color in [('MainDeck', main, wood), ('ForecastleDeck', surface('ForecastleDeck0'), wood),
                               ('PoopDeck', surface('PoopDeck0'), wood)] + [(n, bulkhead(n), white) for n in BULKHEADS]:
        obj = doc.addObject('Part::Feature', name)
        obj.Shape = shape
        if App.GuiUp:
            obj.ViewObject.ShapeColor = color
        print('%s with %d faces created' % (name, len(shape.Faces)))
    doc.recompute()


addDecks()
'''


def across(p):
    # poles of the parabola from the points p on one side to the other side, last axis: x, y, z
    q = p*[1, 0, 1] + 2*CAMBER*2*p[..., 1:2]*[0, 0, 1]
    return np.stack([p, q, p*[1, -1, 1]], axis=-2)


def deckCode(surfs, surfText):
    # the part of the macro that creates the decks and the bulkheads. surfs: surfaces of the skin
    res = {}
    for deck, parts in DECKS.items():
      for i, (name, row) in enumerate(parts):
        p, k, m, d = surfs[name]
        res[f'{deck}{i}'] = across(p[:, row]), [k[0], np.array([0.0, 1.0])], [m[0], np.array([3, 3])], [d[0], 2]
    pnts = lambda q: '[' + ', '.join('(%.9g, %.9g, %.9g)' % tuple(v) for v in q) + ']'
    txt = ''
    for name, (part, n, rail) in BULKHEADS.items():
      p, k, m, d = surfs[part]
      p = p[n]
      nums = lambda a, f: '[' + ', '.join(f % c for c in a) + ']'
      corner = '(%.9g, %.9g, %.9g)' % tuple(surfs[rail][0][n, 0]) if rail else 'None'
      txt += f"  {name!r}: (({pnts(p)}, {nums(m[1], '%d')}, {nums(k[1], '%.12g')}, {d[1]}),\n"
      txt += f'    {pnts(across(p[-1]))}, {pnts(across(p[0]))}, {corner}),\n'
    return DECK.replace('@DECKS@', surfText(res)).replace('@BULKHEADS@', txt)
