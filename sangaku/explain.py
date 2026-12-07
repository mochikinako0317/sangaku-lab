"""Write a short, human-readable solution for a generated sangaku, and verify every displayed equation exactly.

For each circle group (甲, 乙, …) in construction order, the center (x, y) and radius r are unknown.
Relations come from what the circle touches:
  linear:    touching a side or line (distance = r), center on a symmetry axis, touching its own mirror image
  quadratic: touching a circle or arc ((x-X)^2 + (y-Y)^2 = (R +- r)^2),
             or, if both circles touch the same horizontal/vertical line, the classical (dx)^2 = 4Rr.
The planner takes linear relations until they determine two unknowns in terms of the third, then substitutes
into one quadratic relation (subtracting two circle equations first when there are too few linear ones), and
keeps the plan whose written solution is shortest.  Every equation shown is checked to hold exactly at the
true values (sangaku/surd.py), and the values must agree with the 60-digit construction.
"""
import itertools
import sympy as sp
from .geom import EXACT
from .display import DISP, CIRCLE_NAMES, axis_name
from .surd import is_zero, surd_ok, Nested

x, y, r = sp.symbols('x y r')
VARS = (x, y, r)
TOL = 1e-9
USE_LEMMAS = True   # ablation switch: the 2√(Rr) and three-circle relations
USE_DESCARTES = True  # Descartes' circle theorem (curvatures)


# ---------------------------------------------------------------- printing
def num(e):
    """Exact number in Q(√…) as text: 1/2, 3−2√2, (5+√3)/4, √2/2 …"""
    e = sp.expand(sp.sympify(e))
    if e.is_Rational:
        return (str(e.p) if e.q == 1 else f'{e.p}/{e.q}').replace('-', '−')
    terms = e.as_coefficients_dict()
    den = 1
    for c in terms.values():
        den = sp.ilcm(den, sp.Rational(c).q)
    parts = []
    for base in sorted(terms, key=lambda b: (b != 1, sp.default_sort_key(b))):
        c = sp.Rational(terms[base]) * den
        if base == 1:
            parts.append((c, ''))
        else:
            if not (base.is_Pow and base.exp == sp.Rational(1, 2)):
                raise Nested(str(base))
            parts.append((c, f'√{base.base}'))
    # positive term first when the constant is negative: 2√3−3
    parts.sort(key=lambda p: bool(p[0] < 0))
    s = ''
    for i, (c, rad) in enumerate(parts):
        mag = abs(c)
        body = (('' if mag == 1 else str(mag)) + rad) if rad else str(mag)
        if i == 0:
            s = ('−' if c < 0 else '') + body
        else:
            s += ('−' if c < 0 else '+') + body
    if den == 1:
        return s
    return f'({s})/{den}' if len(parts) > 1 else f'{s}/{den}'


def _coef_term(c, var):
    """(negative?, text) for c*var with c an exact number: 2r, (1/2)x, √2r, (1+√2)r …"""
    c = sp.expand(c)
    neg = bool(sp.N(c) < 0) if len(sp.Add.make_args(c)) == 1 else False
    mag = -c if neg else c
    if not var:
        return neg, num(mag)
    if mag == 1:
        return neg, var
    t = num(mag)
    if len(sp.Add.make_args(mag)) > 1 or '/' in t:
        t = f'({t})'
    return neg, t + var


def poly_text(e, order=(x, y, r)):
    """Polynomial in x, y, r with exact coefficients, constant term last but moved first if it reads better."""
    e = sp.expand(e)
    if e == 0:
        return '0'
    P = sp.Poly(e, *order)
    terms = []
    for mon, c in P.terms():
        var = ''
        for v, k in zip(order, mon):
            if k:
                var += str(v) + ('²' if k == 2 else '' if k == 1 else f'^{k}')
        terms.append(_coef_term(c, var))
    # const first if the first variable term is negative and the constant positive: 1 − y
    if len(terms) > 1 and terms[0][0] and not terms[-1][0] and P.terms()[-1][0] == (0,) * len(order):
        terms = [terms[-1]] + terms[:-1]
    s = ''
    for i, (neg, t) in enumerate(terms):
        if i == 0:
            s = ('−' if neg else '') + t
        else:
            s += (' − ' if neg else ' + ') + t
    return s


def sq(e, const_first=False):
    e = sp.expand(e)
    if e != 0 and sp.Poly(e, *VARS).coeffs()[0].could_extract_minus_sign():
        e = -e
    t = poly_text(e)
    if const_first:
        P = sp.Poly(sp.expand(e), *VARS)
        c0 = P.coeff_monomial(1)
        rest = sp.expand(e - c0)
        if c0 != 0 and rest != 0 and not sp.sympify(c0).could_extract_minus_sign():
            rt = poly_text(rest)
            t = num(c0) + (' − ' + rt[1:] if rt.startswith('−') else ' + ' + rt)
    if t in ('x', 'y', 'r') or (t.replace('/', '').replace('−', '').isdigit() and '/' not in t and not t.startswith('−')):
        return t + '²'
    return f'({t})²'


# ---------------------------------------------------------------- relations
class Rel:
    def __init__(self, kind, expr, text, render, deps, cost_extra=0):
        self.kind, self.expr, self.text, self.render, self.deps = kind, sp.expand(expr), text, render, deps
        self.lin = sp.Poly(self.expr, *VARS).total_degree() <= 1
        self.cost = len(render({})) + cost_extra


def line_scale(a, b):
    """Factor that makes the line's coefficients simple integers (x − y, √3x − y, 3x + 4y …)."""
    nz = [abs(v) for v in (a, b) if v != 0]
    f = 1 / min(nz, key=lambda v: float(v))
    ca, cb = sp.nsimplify(a * f, rational=False) if False else sp.radsimp(a * f), sp.radsimp(b * f)
    if ca.is_Rational and cb.is_Rational:
        f = f * sp.ilcm(sp.Rational(ca).q, sp.Rational(cb).q)
    return sp.radsimp(f)


def lin_eq_text(e):
    """Linear expression = 0, written as  8x + 6y + 6r = 5."""
    e = sp.expand(e)
    den = 1
    for c in sp.Poly(e, *VARS).coeffs():
        for t_ in sp.Add.make_args(sp.expand(c)):
            den = sp.ilcm(den, sp.Rational(t_.as_coeff_Mul()[0]).q)
    e = sp.expand(e * den)
    c0 = sp.Poly(e, *VARS).coeff_monomial(1)
    left = sp.expand(e - c0)
    if left != 0 and sp.Poly(left, *VARS).coeffs()[0].could_extract_minus_sign():
        left, c0 = -left, -c0
    return eq_text(poly_text(left), num(-c0))


def eq_text(lhs, rhs):
    return f'{lhs} = {rhs}'


def subs_lin(e, subs):
    return sp.expand(e.xreplace(subs)) if subs else e


class Figure:
    """A base figure in display coordinates."""

    def __init__(self, fig):
        D = DISP[fig.id]
        self.fig, self.D = fig, D
        s, (ox, oy) = sp.Integer(D['scale']), tuple(sp.sympify(v) for v in D['origin'])
        self.s, self.o = s, (ox, oy)
        names = D['walls'] + D['extra']
        self.objs = []
        k = 0
        for e in fig.elems:
            if e.kind == 'line':
                a, b, c = e.exact
                c2 = sp.radsimp(s * (a * ox + b * oy + c))
                name = axis_name(a, b) if e.role == 'axis' else names[k]
                self.objs.append(dict(kind='line', role=e.role, ex=(a, b, c2), f=tuple(float(v) for v in (a, b, c2)), name=name))
            else:
                X, Y, R = e.exact
                ex = (s * (X - ox), s * (Y - oy), s * R)
                self.objs.append(dict(kind='circle', role=e.role, ex=ex, f=tuple(float(v) for v in ex), name=names[k]))
            if e.role != 'axis':
                k += 1

    def to_disp(self, p):
        return (self.s * (p[0] - self.o[0]), self.s * (p[1] - self.o[1]))

    def map(self, mi, X, Y):
        """Symmetry map mi applied to an exact display point."""
        px, py = X / self.s + self.o[0], Y / self.s + self.o[1]
        gx, gy = self.fig.maps[mi](px, py, EXACT)
        return sp.radsimp(sp.expand(self.s * (gx - self.o[0]))), sp.radsimp(sp.expand(self.s * (gy - self.o[1])))

    def mapf(self, mi, X, Y):
        from .geom import FLOAT
        px, py = X / float(self.s) + float(self.o[0]), Y / float(self.s) + float(self.o[1])
        gx, gy = self.fig.maps[mi](px, py, FLOAT)
        return float(self.s) * (gx - float(self.o[0])), float(self.s) * (gy - float(self.o[1]))


def gather(F, cf, known, own_images, name):
    """All relations of the new circle cf=(xf,yf,rf) (display floats) to base objects and known circles.
    known: list of dicts {name, ex:(X,Y,R), f:(…), group}.  own_images: [(mi, float center)] of the same group."""
    xf, yf, rf = cf
    rels = []
    for o in F.objs:
        if o['kind'] == 'line':
            a, b, c = o['ex']
            af, bf, cfl = o['f']
            v = af * xf + bf * yf + cfl
            if o['role'] == 'axis' and abs(v) < TOL:
                f = line_scale(a, b)
                lhs = sp.expand(f * (a * x + b * y + c))
                rels.append(_sym_rel(lhs, o['name']))
                continue
            if abs(abs(v) - rf) < TOL:
                sg = 1 if v > 0 else -1
                f = line_scale(a, b)
                lhs = sp.expand(sg * f * (a * x + b * y + c))
                rhs = sp.expand(f * r)
                if o['role'] == 'axis':
                    text = f'{o["name"]}の両側の{name}どうしが接する（軸までの距離が r）'
                else:
                    text = f'{o["name"]}に接する'
                rels.append(Rel('side', lhs - rhs, text, lambda S, l=lhs, rr=rhs: eq_text(poly_text(subs_lin(l, S)), poly_text(subs_lin(rr, S))), set()))
        else:
            X, Y, R = o['ex']
            Xf, Yf, Rf = o['f']
            d = ((xf - Xf) ** 2 + (yf - Yf) ** 2) ** .5
            if abs(d - (Rf + rf)) < TOL and o['role'] != 'rim':
                rels.append(_circ_rel(X, Y, R, 1, f'{o["name"]}（中心 ({num(X)}, {num(Y)})、半径 {num(R)}）に外接する', set()))
            elif abs(d - (Rf - rf)) < TOL:
                rels.append(_circ_rel(X, Y, R, -1, f'{o["name"]}（中心 ({num(X)}, {num(Y)})、半径 {num(R)}）に内接する', set()))
    for k in known:
        X, Y, R = k['ex']
        Xf, Yf, Rf = k['f']
        d = ((xf - Xf) ** 2 + (yf - Yf) ** 2) ** .5
        if abs(d - (Rf + rf)) < TOL:
            rels.append(_circ_rel(X, Y, R, 1, f'{k["name"]}（中心 ({num(X)}, {num(Y)})、半径 {num(R)}）に接する', {k['group']}))
            # same horizontal / vertical line touched by both: (dx)^2 = 4Rr
            for o in (F.objs if USE_LEMMAS else []):
                if o['kind'] != 'line' or o['role'] == 'axis':
                    continue
                a, b, c = o['f']
                if abs(a) > 1e-12 and abs(b) > 1e-12:
                    continue
                vn, vk = a * xf + b * yf + c, a * Xf + b * Yf + c
                if abs(abs(vn) - rf) < TOL and abs(abs(vk) - Rf) < TOL and vn * vk > 0:
                    along = x - X if abs(a) < 1e-12 else y - Y
                    expr = sp.expand(along ** 2 - 4 * R * r)
                    text = (f'{k["name"]}とともに{o["name"]}に接して互いに接するので、接点どうしの距離は 2√(Rr)'
                            f'（R = {num(R)}）')
                    rels.append(Rel('lemma', expr, text,
                                    lambda S, al=along, R=R: eq_text(sq(subs_lin(al, S)), poly_text(subs_lin(4 * R * r, S))),
                                    {k['group']}, cost_extra=-6))
    if USE_LEMMAS and USE_DESCARTES:
        rels += descartes_rels(F, cf, known)
    # three circles on one line, touching each other: 1/√r = 1/√R1 + 1/√R2  (the classic 1824 Gunma tablet)
    touching = [k for k in known if abs(((xf - k['f'][0]) ** 2 + (yf - k['f'][1]) ** 2) ** .5 - (k['f'][2] + rf)) < TOL]
    for o in (F.objs if USE_LEMMAS else []):
        if o['kind'] != 'line' or o['role'] == 'axis':
            continue
        a, b, c = o['f']
        vn = a * xf + b * yf + c
        if abs(abs(vn) - rf) > TOL:
            continue
        on = [k for k in touching if abs(abs(a * k['f'][0] + b * k['f'][1] + c) - k['f'][2]) < TOL and (a * k['f'][0] + b * k['f'][1] + c) * vn > 0]
        for k1, k2 in itertools.combinations(on, 2):
            d12 = ((k1['f'][0] - k2['f'][0]) ** 2 + (k1['f'][1] - k2['f'][1]) ** 2) ** .5
            if abs(d12 - k1['f'][2] - k2['f'][2]) > TOL or rf > min(k1['f'][2], k2['f'][2]):
                continue
            i1, i2 = (sp.radsimp(sp.sqrtdenest(1 / sp.sqrt(k['ex'][2]))) for k in (k1, k2))
            if not (surd_ok(i1) and surd_ok(i2)):
                continue
            tot = sp.radsimp(i1 + i2)
            val = sp.radsimp(1 / tot ** 2)
            who = f'二つの{k1["name"]}' if k1['name'] == k2['name'] else f'{k1["name"]}・{k2["name"]}'
            text = f'{who}とともに{o["name"]}に接し、互いに接するので（一直線に接する三円の定理）'
            shown = f'1/√r = {num(i1)} + {num(i2)} = {num(tot)}'
            rels.append(Rel('gunma', r - val, text, lambda S, t=shown: t, {k1['group'], k2['group']}, cost_extra=-30))
            rels[-1].checks = [sp.expand(i1 - 1 / sp.sqrt(k1['ex'][2])), sp.expand(i2 - 1 / sp.sqrt(k2['ex'][2])), sp.expand(i1 + i2 - tot), r - 1 / tot ** 2]
    for mi, (gxf, gyf) in own_images:
        d = ((xf - gxf) ** 2 + (yf - gyf) ** 2) ** .5
        if abs(d - 2 * rf) < TOL:
            gx, gy = F.map(mi, x, y)
            if sp.Poly(sp.expand(gx), x, y).total_degree() <= 1:
                expr = sp.expand((x - gx) ** 2 + (y - gy) ** 2 - 4 * r ** 2)
                if any(R_.kind == 'side' and 'の両側' in R_.text for R_ in rels):
                    continue  # already expressed through a mirror axis
                rels.append(Rel('self', expr, f'回して重なる{name}どうしが接する',
                                lambda S, gx=gx, gy=gy: eq_text(f'{sq(subs_lin(x - gx, S))} + {sq(subs_lin(y - gy, S))}', poly_text(subs_lin(4 * r ** 2, S))), set()))
    return rels


def descartes_rels(F, cf, known):
    """Descartes' circle theorem: if the new circle touches three objects (circles, lines, the outer circle) that
    also touch each other, its curvature is k = k1 + k2 + k3 ± 2√(k1k2 + k2k3 + k3k1)
    (a line has curvature 0, a circle that encloses the others a negative one)."""
    xf, yf, rf = cf
    objs = []  # (name, kind, exact data, float data, curvature exact, group)
    for o in F.objs:
        if o['role'] == 'axis':
            continue
        if o['kind'] == 'line':
            a, b, c = o['f']
            v = a * xf + b * yf + c
            if abs(abs(v) - rf) < TOL:
                objs.append((o['name'], 'line', o['ex'], o['f'], sp.Integer(0), None, 1 if v > 0 else -1))
        else:
            X, Y, R = o['f']
            d = ((xf - X) ** 2 + (yf - Y) ** 2) ** .5
            if abs(d - (R + rf)) < TOL and o['role'] != 'rim':
                objs.append((o['name'], 'circle', o['ex'], o['f'], sp.radsimp(1 / o['ex'][2]), None, 1))
            elif abs(d - (R - rf)) < TOL:
                objs.append((o['name'], 'circle', o['ex'], o['f'], sp.radsimp(-1 / o['ex'][2]), None, -1))
    for k in known:
        X, Y, R = k['f']
        if abs(((xf - X) ** 2 + (yf - Y) ** 2) ** .5 - (R + rf)) < TOL:
            objs.append((k['name'], 'circle', k['ex'], k['f'], sp.radsimp(1 / k['ex'][2]), k['group'], 1))

    def touch(A, B):
        if A[1] == 'line' and B[1] == 'line':
            (a1, b1, _), (a2, b2, _) = A[3], B[3]
            return abs(a1 * b2 - a2 * b1) < 1e-12  # parallel lines touch "at infinity"
        if A[1] == 'line':
            A, B = B, A
        if B[1] == 'line':
            X, Y, R = A[3]
            a, b, c = B[3]
            v = a * X + b * Y + c
            return abs(abs(v) - R) < TOL and v * B[6] > 0 and A[6] > 0
        (X1, Y1, R1), (X2, Y2, R2) = A[3], B[3]
        d = ((X1 - X2) ** 2 + (Y1 - Y2) ** 2) ** .5
        if A[6] > 0 and B[6] > 0:
            return abs(d - R1 - R2) < TOL
        return abs(d - abs(R1 - R2)) < TOL

    out = []
    for A, B, C in itertools.combinations(objs, 3):
        if sum(o[1] == 'line' for o in (A, B, C)) == 3 or sum(o[6] < 0 for o in (A, B, C)) > 1:
            continue
        if not (touch(A, B) and touch(B, C) and touch(A, C)):
            continue
        k1, k2, k3 = A[4], B[4], C[4]
        inner = sp.radsimp(k1 * k2 + k2 * k3 + k3 * k1)
        root = sp.radsimp(sp.sqrtdenest(sp.sqrt(inner))) if inner != 0 else sp.Integer(0)
        if not surd_ok(root):
            continue
        for sg in (1, -1):
            kk = sp.radsimp(k1 + k2 + k3 + sg * 2 * root)
            if abs(float(kk) * rf - 1) < 1e-8:
                val = sp.radsimp(1 / kk)
                names = '・'.join(o[0] for o in (A, B, C))
                text = f'{names}と互いに接するので、曲率（半径の逆数、囲む円は負）についてデカルトの円定理'
                ks = ' + '.join(f'({num(k)})' if str(num(k)).startswith('−') else num(k) for k in (k1, k2, k3))
                shown = f'1/r = {ks} {"+" if sg > 0 else "−"} 2√({num(inner)}) = {num(kk)}'
                R_ = Rel('descartes', r - val, text, lambda S, t=shown: t, {o[5] for o in (A, B, C) if o[5] is not None}, cost_extra=-25)
                R_.checks = [sp.expand(root ** 2 - inner), sp.expand(k1 + k2 + k3 + sg * 2 * root - kk), r - 1 / kk]
                out.append(R_)
                break
    return out


def _sym_rel(lhs, axname):
    # center on the axis: write it solved for one variable when possible (x = 1/2)
    P = sp.Poly(lhs, x, y)
    cx, cy = P.coeff_monomial(x), P.coeff_monomial(y)
    if cy == 0:
        val = sp.expand(-(lhs - cx * x) / cx)
        render = lambda S, v=val: eq_text('x', num(v)) if not S else eq_text(poly_text(subs_lin(x, S)), num(v))
    elif cx == 0:
        val = sp.expand(-(lhs - cy * y) / cy)
        render = lambda S, v=val: eq_text('y', num(v)) if not S else eq_text(poly_text(subs_lin(y, S)), num(v))
    else:
        c0 = P.coeff_monomial(1)
        left = sp.expand(lhs - c0)
        if sp.Poly(left, x, y).coeffs()[0].could_extract_minus_sign():
            left, c0 = -left, -c0
        render = lambda S, l=left, c0=c0: eq_text(poly_text(subs_lin(l, S)), num(-c0))
    return Rel('sym', lhs, f'{axname}について対称なので、中心は軸の上', render, set())


def _circ_rel(X, Y, R, sgn, text, deps):
    rhs = R + sgn * r
    expr = sp.expand((x - X) ** 2 + (y - Y) ** 2 - rhs ** 2)
    return Rel('circ', expr, text,
               lambda S, X=X, Y=Y, rhs=rhs: eq_text(f'{sq(subs_lin(x - X, S))} + {sq(subs_lin(y - Y, S))}', sq(subs_lin(rhs, S), True)),
               deps)


# ---------------------------------------------------------------- planning
def lin_rows(rels):
    return sp.Matrix([[sp.Poly(R.expr, *VARS).coeff_monomial(v) for v in VARS] for R in rels]) if rels else sp.zeros(0, 3)


def rank_of(rels):
    return lin_rows(rels).rank() if rels else 0


class Plan:
    def __init__(self, lins, diffs, quad):
        self.lins, self.diffs, self.quad = lins, diffs, quad


def plans(rels):
    lins = sorted([R for R in rels if R.lin], key=lambda R: (R.kind != 'sym', R.cost))
    quads = [R for R in rels if not R.lin]
    chosen = []
    for R in lins:
        if rank_of(chosen + [R]) > rank_of(chosen):
            chosen.append(R)
        if len(chosen) == 3:
            break
    k = len(chosen)
    if k == 3:
        yield Plan(chosen, [], None)
        return
    if k == 2:
        for q in quads:
            yield Plan(chosen, [], q)
        return
    circs = quads
    if k == 1:
        for q1, q2 in itertools.permutations(circs, 2):
            d = sp.expand(q1.expr - q2.expr)
            if sp.Poly(d, *VARS).total_degree() <= 1 and d != 0:
                dr = Rel('diff', d, f'二つの式の差をとる', lambda S, d=d: lin_eq_text(subs_lin(d, S)), q1.deps | q2.deps)
                if rank_of(chosen + [dr]) == 2:
                    yield Plan(chosen, [(q1, q2, dr)], q1)
        return
    for q1, q2, q3 in itertools.permutations(circs, 3):
        d1, d2 = sp.expand(q1.expr - q2.expr), sp.expand(q1.expr - q3.expr)
        if all(sp.Poly(d, *VARS).total_degree() <= 1 and d != 0 for d in (d1, d2)):
            r1 = Rel('diff', d1, '', lambda S, d=d1: lin_eq_text(subs_lin(d, S)), set())
            r2 = Rel('diff', d2, '', lambda S, d=d2: lin_eq_text(subs_lin(d, S)), set())
            if rank_of([r1, r2]) == 2:
                yield Plan([], [(q1, q2, r1), (q1, q3, r2)], q1)


def bound_reason(F, other, chosen_val):
    """A short reason that rules out the other root of the radius equation."""
    if float(other) <= 0:
        return 'r > 0 より'
    lim = {'S': (sp.Rational(1, 2), '正方形の中にあるので r < 1/2'), 'T': (1 / sp.sqrt(3), '正三角形の内接円より小さいので r < √3/3'),
           'R': (sp.Integer(1), '直角三角形の内接円（半径 1）より小さいので r ≤ 1'), 'D': (sp.Integer(1), '外円の中にあるので r < 1'),
           'Q': (sp.Rational(1, 2), '四分円の中にあるので r < 1/2'), 'H': (sp.Rational(1, 2), '半円の中にあるので r ≤ 1/2'),
           'L': (sp.Rational(1, 2), '長方形の中にあるので r ≤ 1/2'), 'E': (sp.Rational(1, 2), '直角二等辺三角形の中にあるので r < 1/2'),
           'X': (sp.sqrt(3) / 2, '正六角形の中にあるので r ≤ √3/2')}[F.fig.id[0]]
    if float(other) > float(lim[0]) + 1e-12 and float(chosen_val) <= float(lim[0]) + 1e-12:
        return lim[1] + ' より'
    return '図に合う' + ('小さい' if float(chosen_val) < float(other) else '大きい') + '方をとって'


def run_plan(F, plan, cf):
    """Execute a plan: returns (lines, (X, Y, R)) or None.  Lines are (kind, text, equation)."""
    lines = []
    for R in plan.lins:
        if R.kind in ('gunma', 'descartes'):
            lines.append(('gunma', R.text, R.render({}), R.checks))
        else:
            lines.append(('rel', R.text, R.render({})))
    for q1, q2, d in plan.diffs:
        for q in (q1, q2):
            if ('rel', q.text, q.render({})) not in lines:
                lines.append(('rel', q.text, q.render({})))
        lines.append(('diff', '二つの式を引くと', d.render({})))
    rows = [R.expr for R in plan.lins] + [d.expr for _, _, d in plan.diffs]
    xf, yf, rf = cf
    if plan.quad is None:
        sol = sp.solve(rows, VARS, dict=True)
        if len(sol) != 1:
            return None
        X, Y, Rr = (sp.radsimp(sol[0][v]) for v in VARS)
        lines.append(('solve', 'これらを解いて', f'x = {num(X)}、y = {num(Y)}、r = {num(Rr)}'))
    else:
        if plan.quad.text and ('rel', plan.quad.text, plan.quad.render({})) not in lines:
            lines.append(('rel', plan.quad.text, plan.quad.render({})))
        param = None
        for t in (r, y, x):
            others = [v for v in VARS if v != t]
            M = sp.Matrix([[sp.Poly(e, *VARS).coeff_monomial(v) for v in others] for e in rows])
            if M.shape == (2, 2) and M.det() != 0:
                param = t
                break
        if param is None:
            return None
        sol = sp.solve(rows, [v for v in VARS if v != param], dict=True)
        if len(sol) != 1:
            return None
        S = {v: sp.radsimp(sp.expand(val)) for v, val in sol[0].items()}
        if S:
            lines.append(('param', 'これから', '、'.join(f'{v} = {poly_text(S[v])}' for v in (x, y, r) if v in S)))
        lines.append(('subst', '代入すると', plan.quad.render(S)))
        E = sp.expand(plan.quad.expr.xreplace(S))
        P = sp.Poly(E, param)
        c = P.all_coeffs()
        den = 1
        for a in c:
            for t_ in sp.Add.make_args(sp.expand(a)):
                den = sp.ilcm(den, sp.fraction(sp.Rational(t_.as_coeff_Mul()[0]))[1])
        E2 = sp.expand(E * den)
        if sp.Poly(E2, param).LC().could_extract_minus_sign():
            E2 = -E2
        deg = sp.Poly(E2, param).degree()
        if deg == 1:
            a1, a0 = sp.Poly(E2, param).all_coeffs()
            lines.append(('simp', '整理すると', eq_text(poly_text(sp.expand(a1 * param), (param,)), num(-a0))))
            roots = [sp.radsimp(-a0 / a1)]
        elif deg == 2:
            lines.append(('simp', '整理すると', eq_text(poly_text(E2, (param,)), '0')))
            roots = [sp.radsimp(sp.sqrtdenest(rt)) for rt in sp.solve(E2, param)]
        else:
            return None
        target = {x: xf, y: yf, r: rf}[param]
        good = [rt for rt in roots if rt.is_real is not False and abs(complex(sp.N(rt, 30)) - target) < 1e-8]
        if len(good) != 1:
            return None
        val = good[0]
        if not surd_ok(val):
            return None
        if deg == 2:
            others = [rt for rt in roots if rt is not val]
            if others and surd_ok(others[0]) and others[0].is_real:
                if param == r:
                    why = bound_reason(F, others[0], val)
                elif F.fig.id[0] not in 'DHX' and float(others[0]) < 0 <= float(val):
                    why = f'{param} > 0 より'
                else:
                    why = '図に合う' + ('小さい' if float(val) < float(others[0]) else '大きい') + '方をとって'
                lines.append(('roots', f'{param} = {num(roots[0])}、{num(roots[1])}', why))
        S2 = {param: val}
        X, Y, Rr = (sp.radsimp(sp.expand(S[v].xreplace(S2))) if v in S else val for v in VARS)
    for v in (X, Y, Rr):
        if not surd_ok(v):
            return None
    if abs(float(X) - xf) > 1e-8 or abs(float(Y) - yf) > 1e-8 or abs(float(Rr) - rf) > 1e-8:
        return None
    return lines, (X, Y, Rr)


def verify_lines(lines, val):
    """Every displayed equation must hold exactly at the true (x, y, r)."""
    X, Y, R = val
    loc = {'x': X, 'y': Y, 'r': R}
    for ln in lines:
        kind, text, eq = ln[:3]
        if kind == 'gunma':
            for e in ln[3]:
                try:
                    ok = is_zero(e.xreplace({x: X, y: Y, r: R}))
                except Nested:
                    ok = abs(complex(sp.N(e.xreplace({x: X, y: Y, r: R}), 50))) < 1e-40 and sp.minimal_polynomial(e.xreplace({x: X, y: Y, r: R}), sp.Symbol('z')) == sp.Symbol('z')
                if not ok:
                    return f'{text}: {e}'
            continue
        if kind in ('roots', 'solve'):
            continue
        for part in eq.split('、'):
            if '=' not in part:
                continue
            lhs, rhs = part.split(' = ') if ' = ' in part else part.split('=')
            e = parse(lhs) - parse(rhs)
            if not is_zero(e.xreplace({x: X, y: Y, r: R})):
                return f'{text}: {part}'
    return None


def parse(t):
    """Parse our own printed math back into sympy (for verification of what is shown)."""
    s = t.strip().replace('−', '-').replace('²', '**2')
    import re
    s = re.sub(r'√(\d+)', r'sqrt(\1)', s)
    s = re.sub(r'(\d|\))\s*(sqrt|\(|[xyr])', r'\1*\2', s)
    s = re.sub(r'([xyr])\s*(\(|[xyr]|sqrt)', r'\1*\2', s)
    s = re.sub(r'\)\s*([xyr])', r')*\1', s)
    return sp.sympify(s, locals={'x': x, 'y': y, 'r': r, 'sqrt': sp.sqrt})


def r_only(rels, val):
    """Linear relations that already fix r (e.g. the three-circle theorem, or x = r with 1 − x = r)."""
    lins = sorted([R for R in rels if R.lin], key=lambda R: (R.kind not in ('gunma', 'descartes'), R.cost))
    chosen = []
    for R in lins:
        if rank_of(chosen + [R]) == rank_of(chosen):
            continue
        chosen.append(R)
        M = lin_rows(chosen)
        # r is fixed iff (0, 0, 1) lies in the row space
        if M.rank() == sp.Matrix.vstack(M, sp.Matrix([[0, 0, 1]])).rank():
            lines = []
            for R_ in chosen:
                lines.append(('gunma', R_.text, R_.render({}), R_.checks) if R_.kind in ('gunma', 'descartes') else ('rel', R_.text, R_.render({})))
            if not (len(chosen) == 1 and chosen[0].kind in ('gunma', 'descartes')):
                lines.append(('solve', 'これらから', f'r = {num(val[2])}'))
            else:
                lines.append(('solve', 'よって', f'r = {num(val[2])}'))
            return lines, Plan(chosen, [], None)
    return None


# ---------------------------------------------------------------- whole problem
def explain(fig, item):
    """Solution for a result item (see tools/run_all.py).  Returns dict or None if no readable solution."""
    F = Figure(fig)
    s = float(F.s)
    ox, oy = float(F.o[0]), float(F.o[1])
    circles = [(s * (cx - ox), s * (cy - oy), s * cr) for cx, cy, cr in item['circles']]
    groups, start = [], 0
    for st in item['steps']:
        kept = st[4]
        groups.append(list(range(start, start + len(kept))))
        start += len(kept)
    known = []
    sections = []
    exact = {}
    target_group = next(g for g, idx in enumerate(groups) if item['target'] in idx)
    for g, idx in enumerate(groups):
        name = CIRCLE_NAMES[g] + '円'
        kept = item['steps'][g][4]
        rep = circles[idx[0]]
        own = [(mi, circles[j][:2]) for mi, j in zip(kept[1:], idx[1:])]
        rels = gather(F, rep, known, own, name)
        best = None
        for plan in plans(rels):
            try:
                res = run_plan(F, plan, rep)
            except (Nested, ValueError, TypeError, ZeroDivisionError, sp.PolynomialError):
                res = None
            if res is None:
                continue
            cost = sum(len(l[1]) + len(l[2]) for l in res[0])
            if best is None or cost < best[0]:
                best = (cost, res, plan)
        if best is None:
            return None
        if g == target_group:  # the asked circle: stop as soon as r is known
            short = r_only(rels, best[1][1])
            if short and sum(len(l[1]) + len(l[2]) for l in short[0]) < best[0]:
                best = (0, (short[0], best[1][1]), short[1])
        _, (lines, val), plan = best
        bad = verify_lines(lines, val)
        if bad:
            raise AssertionError(f'{fig.id} {name}: displayed equation false: {bad}')
        deps = set()
        for R in plan.lins + ([plan.quad] if plan.quad else []):
            deps |= R.deps
        for q1, q2, _ in plan.diffs:
            deps |= q1.deps | q2.deps
        X, Y, R = val
        exact[g] = val
        sections.append(dict(group=g, name=name, lines=[list(l[:3]) for l in lines], x=num(X), y=num(Y), r=num(R), deps=sorted(deps)))
        for mi, j in zip(kept, idx):
            gx, gy = F.map(mi, X, Y) if mi != 0 else (X, Y)
            known.append(dict(name=name, ex=(gx, gy, R), f=(float(gx), float(gy), float(R)), group=g))
        if g == target_group:
            break
    # keep only the groups the target depends on
    need, stack = set(), [target_group]
    while stack:
        g = stack.pop()
        if g in need:
            continue
        need.add(g)
        stack += next(sec['deps'] for sec in sections if sec['group'] == g)
    sections = [sec for sec in sections if sec['group'] in need]
    R = exact[target_group][2]
    ratio = sp.radsimp(2 * R / F.D['unit_len'])
    answer_ok = is_zero(ratio - sp.sympify(item['exact']))
    if not answer_ok:
        raise AssertionError(f'{fig.id}: explained answer {num(ratio)} != {item["answer"]}')
    return dict(setup=F.D['setup'], sections=sections, target=CIRCLE_NAMES[target_group] + '円',
                diameter=num(2 * R), ratio=num(ratio), unit=fig.unit, unit_len=F.D['unit_len'],
                length=sum(len(l[1]) + len(l[2]) for sec in sections for l in sec['lines']),
                nlines=sum(len(sec['lines']) for sec in sections), groups=len(groups))
