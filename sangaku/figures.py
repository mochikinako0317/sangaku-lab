"""Base figures.  Each has exact elements and a symmetry group given as maps f(x, y, B) that work in any backend."""
import sympy as sp
from .geom import line_through, circle

H = sp.sqrt(3) / 2


def _sq(names):
    return dict(maps=_sq_maps(names), axes=[AXES[n] for n in names if n in AXES])


def _sq_maps(names):
    allm = {
        'id': lambda x, y, B: (x, y), 'mx': lambda x, y, B: (1 - x, y), 'my': lambda x, y, B: (x, 1 - y),
        'r2': lambda x, y, B: (1 - x, 1 - y), 'd': lambda x, y, B: (y, x), 'r1': lambda x, y, B: (1 - y, x),
        'r3': lambda x, y, B: (y, 1 - x), 'e': lambda x, y, B: (1 - y, 1 - x)}
    return [allm[n] for n in names]


SQ8 = ['id', 'mx', 'my', 'r2', 'd', 'r1', 'r3', 'e']


def _tri_maps():
    # equilateral triangle (0,0),(1,0),(1/2,sqrt3/2): rotations about the centroid and the three mirrors
    def rot(sgn):
        def f(x, y, B):
            cx, cy = B.conv(sp.Rational(1, 2)), B.sqrt(3) / 6
            cc, ss = B.conv(sp.Rational(-1, 2)), sgn * B.sqrt(3) / 2
            return (cx + cc * (x - cx) - ss * (y - cy), cy + ss * (x - cx) + cc * (y - cy))
        return f
    r0 = lambda x, y, B: (x, y)
    r120, r240 = rot(1), rot(-1)
    m = lambda x, y, B: (1 - x, y)
    return [r0, r120, r240, m, lambda x, y, B: r120(*m(x, y, B), B), lambda x, y, B: r240(*m(x, y, B), B)]


def square_walls():
    return [line_through((0, 0), (1, 0), 'wall', (sp.Rational(1, 2),) * 2, '下辺'),
            line_through((1, 0), (1, 1), 'wall', (sp.Rational(1, 2),) * 2, '右辺'),
            line_through((1, 1), (0, 1), 'wall', (sp.Rational(1, 2),) * 2, '上辺'),
            line_through((0, 1), (0, 0), 'wall', (sp.Rational(1, 2),) * 2, '左辺')]


def tri_walls():
    c = (sp.Rational(1, 2), H / 3)
    return [line_through((0, 0), (1, 0), 'wall', c), line_through((1, 0), (sp.Rational(1, 2), H), 'wall', c),
            line_through((sp.Rational(1, 2), H), (0, 0), 'wall', c)]


AXES = {'mx': ((h0 := sp.Rational(1, 2), 0), (h0, 1)), 'my': ((0, h0), (1, h0)), 'd': ((0, 0), (1, 1)), 'e': ((0, 1), (1, 0))}


class Fig:
    def __init__(self, id, title, unit, elems, maps=None, view=None, axes=()):
        self.id, self.title, self.unit, self.view = id, title, unit, view
        self.maps = maps
        keys = {tuple(round(v, 9) for v in e.f) for e in elems if e.kind == 'line'}
        keys |= {tuple(round(-v, 9) for v in k) for k in keys}
        self.elems = list(elems)
        for p, q in axes:
            a = line_through(p, q, 'axis')
            if tuple(round(v, 9) for v in a.f) not in keys:
                self.elems.append(a)


h = sp.Rational(1, 2)
FIGS = [
    Fig('S0', '正方形', '正方形の一辺', square_walls(), view=(0, 0, 1, 1), **_sq(SQ8)),
    Fig('S1', '正方形と二つの四分円', '正方形の一辺',
        square_walls() + [circle(0, 0, 1, 'arc'), circle(1, 0, 1, 'arc')], view=(0, 0, 1, 1), **_sq(['id', 'mx'])),
    Fig('S2', '正方形と半円', '正方形の一辺', square_walls() + [circle(h, 0, h, 'arc')], view=(0, 0, 1, 1), **_sq(['id', 'mx'])),
    Fig('S3', '正方形と二本の対角線', '正方形の一辺',
        square_walls() + [line_through((0, 0), (1, 1), 'line'), line_through((0, 1), (1, 0), 'line')], view=(0, 0, 1, 1), **_sq(SQ8)),
    Fig('S4', '正方形と四分円', '正方形の一辺', square_walls() + [circle(0, 0, 1, 'arc')], view=(0, 0, 1, 1), **_sq(['id', 'd'])),
    Fig('S5', '正方形と四つの半円', '正方形の一辺',
        square_walls() + [circle(h, 0, h, 'arc'), circle(1, h, h, 'arc'), circle(h, 1, h, 'arc'), circle(0, h, h, 'arc')],
        view=(0, 0, 1, 1), **_sq(SQ8)),
    Fig('S6', '正方形と一本の対角線', '正方形の一辺',
        square_walls() + [line_through((0, 0), (1, 1), 'line')], view=(0, 0, 1, 1), **_sq(['id', 'd', 'r2', 'e'])),
    Fig('S7', '正方形と二つの半円', '正方形の一辺',
        square_walls() + [circle(h, 0, h, 'arc'), circle(h, 1, h, 'arc')], view=(0, 0, 1, 1), **_sq(['id', 'mx', 'my', 'r2'])),
    Fig('T0', '正三角形', '正三角形の一辺', tri_walls(), _tri_maps(), (0, 0, 1, float(H)),
        axes=[((h, 0), (h, H)), ((0, 0), (sp.Rational(3, 4), H / 2)), ((1, 0), (sp.Rational(1, 4), H / 2))]),
    Fig('T1', '正三角形と垂線', '正三角形の一辺', tri_walls() + [line_through((h, 0), (h, H), 'line')],
        [lambda x, y, B: (x, y), lambda x, y, B: (1 - x, y)], (0, 0, 1, float(H)), axes=[((h, 0), (h, H))]),
    Fig('R0', '鈎股弦（3:4:5の直角三角形）', '股（長い方の直角をはさむ辺）',
        [line_through((0, 0), (1, 0), 'wall', (sp.Rational(1, 4), sp.Rational(1, 4))),
         line_through((1, 0), (0, sp.Rational(3, 4)), 'wall', (sp.Rational(1, 4), sp.Rational(1, 4))),
         line_through((0, sp.Rational(3, 4)), (0, 0), 'wall', (sp.Rational(1, 4), sp.Rational(1, 4)))],
        [lambda x, y, B: (x, y)], (0, 0, 1, 0.75)),
    Fig('D0', '円と二本の直径', '外円の直径',
        [circle(h, h, h, 'rim'), line_through((0, h), (1, h), 'line'), line_through((h, 0), (h, 1), 'line')],
        view=(0, 0, 1, 1), **_sq(SQ8)),
    Fig('D1', '円と二つの中円', '外円の直径',
        [circle(h, h, h, 'rim'), circle(sp.Rational(1, 4), h, sp.Rational(1, 4), 'arc'), circle(sp.Rational(3, 4), h, sp.Rational(1, 4), 'arc')],
        view=(0, 0, 1, 1), **_sq(['id', 'mx', 'my', 'r2'])),
    Fig('D2', '円と直径と中心の円', '外円の直径',
        [circle(h, h, h, 'rim'), line_through((0, h), (1, h), 'line'), circle(h, h, sp.Rational(1, 4), 'arc')],
        view=(0, 0, 1, 1), **_sq(['id', 'mx', 'my', 'r2'])),
]
BY_ID = {f.id: f for f in FIGS}
