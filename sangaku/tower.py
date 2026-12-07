"""Exact arithmetic in a tower of square-root extensions, used as a fourth backend for the construction.

A number is n/d with n, d polynomials over Q in t2=√2, t3=√3 and s1, s2, ... (one symbol per square root the
construction takes), always reduced modulo t2²-2, t3²-3, s_i²-R_i.  Those relations have pairwise coprime
leading monomials in lex order (s_k > ... > s1 > t3 > t2), so they are a Groebner basis and `rem` is a
normal form.  Soundness: every step is a valid identity, so if a polynomial expression reduces to the zero
polynomial, its value IS zero.  (The converse can fail if some radicand is secretly a square; that only
makes a proof fail, never succeed wrongly.)  Each number also carries its 60-digit mpmath value, used to pick
signs and to make sure we never divide by zero.
"""
import mpmath as mp
import sympy as sp
from sympy.polys.rings import ring
from sympy.polys.domains import QQ

NS = 12
_R, *_G = ring([f's{i}' for i in range(NS, 0, -1)] + ['t3', 't2'], QQ, order='lex')
T3, T2 = _G[NS], _G[NS + 1]
S = {i: _G[NS - i] for i in range(1, NS + 1)}


class Tower:
    """One tower per replay (the s_i are numbered as the construction takes square roots)."""
    kind = 'tower'

    def __init__(self):
        self.rel = [T3 ** 2 - 3, T2 ** 2 - 2]
        self.k = 0
        self.vals = {}

    def red(self, p):
        return p.rem(self.rel)

    def const(self, q):
        q = sp.Rational(q)
        return TNum(self, _R(QQ(q.p, q.q)), _R(1), mp.mpf(q.p) / q.q)

    def conv(self, e):
        """Exact sympy number built from rationals, √2, √3 (and √6) -> TNum."""
        e = sp.expand(sp.sympify(e))
        t2s, t3s = sp.Symbol('t2'), sp.Symbol('t3')
        e = e.subs({sp.sqrt(6): t2s * t3s, sp.sqrt(2): t2s, sp.sqrt(3): t3s})
        num, den = sp.fraction(sp.together(e))
        if num.free_symbols - {t2s, t3s} or den.free_symbols - {t2s, t3s}:
            raise ValueError(f'cannot express {e} with √2, √3')
        n, d = self.red(_R.from_expr(sp.expand(num))) if num != 0 else _R(0), self.red(_R.from_expr(sp.expand(den)))
        v = mp.mpf(str(sp.N(sp.sympify(e).subs({t2s: sp.sqrt(2), t3s: sp.sqrt(3)}), mp.mp.dps + 15)))
        return TNum(self, n, d, v)

    def _sqrt_in_field(self, x):
        return _tower_sqrt_in_field(self, x)

    def sqrt(self, x):
        if not isinstance(x, TNum):
            x = self.const(x)
        if x.n.is_ground and x.d.is_ground:
            q = sp.Rational(str(x.n.LC if x.n else 0)) / sp.Rational(str(x.d.LC))
            for c, g in ((1, None), (2, T2), (3, T3)):
                r = sp.sqrt(q / c)
                if r.is_Rational:
                    rr = self.const(r)
                    if g is None:
                        return rr
                    return TNum(self, self.red(rr.n * g), rr.d, rr.v * mp.sqrt(c))
        c = self._sqrt_in_field(x)
        if c is not None:
            return c
        # sqrt(n/d) = sqrt(n*d) / |d|
        rad = self.red(x.n * x.d)
        self.k += 1
        if self.k > NS:
            raise ValueError('too many square roots')
        s = S[self.k]
        vd = x.v_den()
        radv = x.v * vd * vd
        sv = mp.sqrt(radv) if radv > 0 else mp.mpf(0)
        self.rel.insert(0, s ** 2 - rad)
        self.vals[s] = sv
        den = x.d if vd > 0 else -x.d
        return TNum(self, s, den, sv / abs(vd))


def _monomials(T, p):
    """All square-free products of the tower generators that occur in p (a basis of the field p lives in)."""
    gens = [g for g, e in zip(_R.gens, [max(m[i] for m in p.monoms()) for i in range(len(_R.gens))]) if e]
    out = [_R(1)]
    for g in gens:
        out += [m * g for m in out]
    return out


def _tower_sqrt_in_field(T, x):
    """If sqrt(x) already lies in x's field, return it exactly (guessed by PSLQ, then verified: c*c - x == 0)."""
    if x.v <= 0:
        return None
    basis = _monomials(T, x.n * x.d)
    if len(basis) > 16:
        return None
    vals = [_eval(m, T) for m in basis]
    target = mp.sqrt(x.v)
    rel = mp.pslq([target] + vals, maxcoeff=10 ** 6, maxsteps=20000)
    if not rel or rel[0] == 0:
        return None
    c = T.const(0)
    for k, m in zip(rel[1:], basis):
        if k:
            c = c + TNum(T, T.red(m), _R(1), _eval(m, T)) * k
    c = c / (-rel[0])
    if (c * c - x).is_zero() and c.v > 0:
        return c
    return None


class TNum:
    __slots__ = ('T', 'n', 'd', 'v', '_vd')

    def __init__(self, T, n, d, v):
        self.T, self.n, self.d, self.v, self._vd = T, n, d, v, None

    def v_den(self):
        """60-digit value of the denominator polynomial (needed for the sign in sqrt)."""
        if self._vd is None:
            self._vd = _eval(self.d, self.T)
        return self._vd

    def _lift(self, o):
        return o if isinstance(o, TNum) else self.T.const(o)

    def _mk(self, n, d, v):
        T = self.T
        n, d = T.red(n), T.red(d)
        if n == 0:
            return TNum(T, _R(0), _R(1), mp.mpf(0) if abs(v) < mp.mpf(10) ** (-40) else v)
        g = n.gcd(d)
        if g != 1 and not g.is_ground:
            n, d = n.exquo(g), d.exquo(g)
        return TNum(T, n, d, v)

    def __add__(self, o):
        o = self._lift(o)
        return self._mk(self.n * o.d + o.n * self.d, self.d * o.d, self.v + o.v)
    __radd__ = __add__

    def __neg__(self):
        return TNum(self.T, -self.n, self.d, -self.v)

    def __sub__(self, o):
        return self + (-self._lift(o))

    def __rsub__(self, o):
        return self._lift(o) - self

    def __mul__(self, o):
        o = self._lift(o)
        return self._mk(self.n * o.n, self.d * o.d, self.v * o.v)
    __rmul__ = __mul__

    def __truediv__(self, o):
        o = self._lift(o)
        if abs(o.v) < mp.mpf(10) ** (-30):
            raise ZeroDivisionError('divisor is (numerically) zero')
        return self._mk(self.n * o.d, self.d * o.n, self.v / o.v)

    def __rtruediv__(self, o):
        return self._lift(o) / self

    def __pow__(self, k):
        r = self
        for _ in range(k - 1):
            r = r * self
        return r

    def is_zero(self):
        return self.T.red(self.n) == 0


def _eval(p, T):
    """60-digit value of a polynomial in the tower symbols (s_i values recorded when they were created)."""
    vals = {T2: mp.sqrt(2), T3: mp.sqrt(3)}
    vals.update(T.vals)
    tot = mp.mpf(0)
    gens = _R.gens
    for mon, c in p.terms():
        t = mp.mpf(c.numerator) / c.denominator
        for g, e in zip(gens, mon):
            if e:
                t *= vals[g] ** e
        tot += t
    return tot
