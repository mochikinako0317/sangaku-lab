"""Checks that do not reuse the solver.
1. Known sangaku are rediscovered with the right exact answers.
2. Every proved problem in the given result files, judged only from its final circles and the figure:
   circles stay in the figure, never overlap or cross a drawn line/arc, each touches >= 3 things
   (walls, lines, arcs, other circles, or its own mirror image), and the answer string equals the diameter.
Usage: python tools/check.py results/depth3.json"""
import json, math, sys
sys.path.insert(0, '.')
import sympy as sp
from sangaku.figures import BY_ID, UNIT_INTERNAL
from sangaku.search import enumerate_fig
from sangaku.analyze import replay, identify, poly_root, fmt, MP

fails = 0


def ok(cond, msg):
    global fails
    if not cond:
        fails += 1
        print('FAIL', msg)


# 1. rediscovery of classic problems (diameters, unit = side / outer diameter)
KNOWN = {('S1', '1/8'): 'circle on the top side between two quarter circles (classic)',
         ('S1', '3/4'): 'circle on the bottom side under two quarter circles (classic)',
         ('D1', '1/3'): 'circle between two half-size circles inside a circle (classic)',
         ('S0', '3−2√2'): 'corner circle next to the inscribed circle'}
found = set()
for fid in {k[0] for k in KNOWN}:
    for c in enumerate_fig(BY_ID[fid], depth=2, verbose=False):
        circ = replay(BY_ID[fid], c.steps, MP)
        for x, y, r in circ:
            cf = identify(2 * r)
            if cf:
                found.add((fid, fmt(poly_root(cf, 2 * r))))
for k, what in KNOWN.items():
    ok(k in found, f'not rediscovered: {k} {what}')
print('known sangaku rediscovered:', sum(k in found for k in KNOWN), '/', len(KNOWN))

# 2. independent check of every proved figure
TOL = 1e-8
n = 0
for path in sys.argv[1:]:
    for it in json.load(open(path)):
        if it.get('proved') is not True:
            continue
        n += 1
        fig = BY_ID[it['fig']]
        C = it['circles']
        for i, (x, y, r) in enumerate(C):
            touch = 0
            for e in fig.elems:
                if e.kind == 'line':
                    a, b, c = e.f
                    d = a * x + b * y + c
                    if e.role == 'wall':
                        ok(d > r - TOL, f'{it["fig"]} circle leaves the figure')
                    elif e.role == 'line':
                        ok(abs(d) > r - TOL, f'{it["fig"]} circle crosses a line')
                    if abs(abs(d) - r) < TOL:
                        touch += 1
                else:
                    X, Y, R = e.f
                    d = math.hypot(x - X, y - Y)
                    if e.role == 'rim':
                        ok(d + r < R + TOL, f'{it["fig"]} circle leaves the outer circle')
                    else:
                        ok(d > R + r - TOL or d < R - r + TOL, f'{it["fig"]} circle crosses an arc')
                    if abs(d - (R + r)) < TOL or abs(d - abs(R - r)) < TOL:
                        touch += 1
            for j, (x2, y2, r2) in enumerate(C):
                if j != i:
                    d = math.hypot(x - x2, y - y2)
                    ok(d > r + r2 - TOL, f'{it["fig"]} circles overlap')
                    if abs(d - r - r2) < TOL:
                        touch += 1
            ok(touch >= 3, f'{it["fig"]} circle {i} touches only {touch} things')
        val = float(sp.N(sp.sympify(it['exact'].replace('√', 'sqrt')), 30))
        ok(abs(val - 2 * C[it['target']][2] / float(UNIT_INTERNAL.get(it['fig'], 1))) < 1e-9, f'{it["fig"]} answer {it["answer"]} != diameter')
print(f'checked {n} proved figures, failures: {fails}')
sys.exit(1 if fails else 0)
