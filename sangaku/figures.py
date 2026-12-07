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


# ---------------------------------------------------------------- more figures (v2)
def _dihedral(cx, cy, n, phis_deg, rot=True):
    """Maps of a dihedral-type group about (cx, cy): rotations by 360/n (if rot) and mirrors at angles phis_deg."""
    cx, cy = sp.sympify(cx), sp.sympify(cy)
    out = []

    def mk(m):
        (a, b), (c, d) = m
        def f(x, y, B):
            A, Bb, C, D = (B.conv(v) for v in (a, b, c, d))
            X0, Y0 = B.conv(cx), B.conv(cy)
            return (X0 + A * (x - X0) + Bb * (y - Y0), Y0 + C * (x - X0) + D * (y - Y0))
        return f
    for k in range(n if rot else 1):
        t = 2 * sp.pi * k / n
        c, s = sp.cos(t), sp.sin(t)
        out.append(mk(((c, -s), (s, c))))
    for p in phis_deg:
        t = 2 * sp.pi * sp.Rational(p, 180)
        c, s = sp.cos(t), sp.sin(t)
        out.append(mk(((c, s), (s, -c))))
    return out


def _axis_through(cx, cy, deg):
    t = sp.pi * sp.Rational(deg, 180)
    return ((cx, cy), (cx + sp.cos(t), cy + sp.sin(t)))


q = sp.Rational(1, 4)
# quarter disk (扇形): radii on the axes, arc of radius 1 about the origin
_Q = [line_through((0, 0), (1, 0), 'wall', (q, q)), line_through((0, 1), (0, 0), 'wall', (q, q)), circle(0, 0, 1, 'rim')]
# half disk: diameter on y = 0 from 0 to 1
_H = [line_through((0, 0), (1, 0), 'wall', (h, q)), circle(h, 0, h, 'rim')]
# rectangle 1 x 1/2
_RECT = [line_through((0, 0), (1, 0), 'wall', (h, q)), line_through((1, 0), (1, h), 'wall', (h, q)),
         line_through((1, h), (0, h), 'wall', (h, q)), line_through((0, h), (0, 0), 'wall', (h, q))]
# isosceles right triangle (0,0),(1,0),(0,1)
_ISO = [line_through((0, 0), (1, 0), 'wall', (q, q)), line_through((1, 0), (0, 1), 'wall', (q, q)), line_through((0, 1), (0, 0), 'wall', (q, q))]
# regular hexagon, center (1/2, 1/2), circumradius 1/2, flat top
_HV = [(h + sp.cos(sp.pi * k / 3) / 2, h + sp.sin(sp.pi * k / 3) / 2) for k in range(6)]
_HEX = [line_through(_HV[k], _HV[(k + 1) % 6], 'wall', (h, h)) for k in range(6)]

FIGS += [
    Fig('Q0', '四分円', '四分円の半径', _Q, _dihedral(0, 0, 1, [45], rot=False), (0, 0, 1, 1), axes=[((0, 0), (1, 1))]),
    Fig('H0', '半円', '半円の直径', _H, _dihedral(h, 0, 1, [90], rot=False), (0, 0, 1, 0.5), axes=[((h, 0), (h, 1))]),
    Fig('L0', '横長の長方形（2:1）', '長方形の横（長い辺）', _RECT, _dihedral(h, q, 2, [0, 90]), (0, 0, 1, 0.5),
        axes=[((0, q), (1, q)), ((h, 0), (h, 1))]),
    Fig('E0', '直角二等辺三角形', '直角をはさむ辺', _ISO, _dihedral(0, 0, 1, [45], rot=False), (0, 0, 1, 1), axes=[((0, 0), (1, 1))]),
    Fig('X0', '正六角形', '正六角形の一辺', _HEX, _dihedral(h, h, 6, [0, 30, 60, 90, 120, 150]), (0, 0, 1, 1),
        axes=[_axis_through(h, h, d) for d in (0, 30, 60, 90, 120, 150)]),
]
# asymmetric versions: same parts, no symmetry imposed
_ID = [lambda x, y, B: (x, y)]
for _base in ['S1', 'S2', 'S4', 'D1', 'Q0']:
    _b = next(f for f in FIGS if f.id == _base)
    FIGS.append(Fig(_base + 'a', _b.title, _b.unit, [e for e in _b.elems if e.role != 'axis'], _ID, _b.view))
BY_ID = {f.id: f for f in FIGS}
UNIT_INTERNAL = {'X0': h}  # length of the unit in internal coordinates (default 1)
