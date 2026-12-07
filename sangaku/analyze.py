"""Replay a construction in a chosen backend, identify answers, and prove them exactly."""
import math
import mpmath as mp
import sympy as sp
from .geom import Backend, EXACT, coeffs, solve_rows

mp.mp.dps = 60
MP = Backend('mp')
X = sp.Symbol('x')


def replay(fig, steps, B, simp=None):
    vals = [(e.kind, tuple(B.conv(v) for v in e.exact)) for e in fig.elems]
    circles = []
    for (tri, signs, k, root), kept in steps:
        rows = [coeffs(vals[i][0], vals[i][1], s) for i, s in zip(tri, signs)]
        x, y, r = solve_rows(rows, B, k, root)
        if simp:
            x, y, r = simp(x), simp(y), simp(r)
        for mi in kept:
            gx, gy = fig.maps[mi](x, y, B)
            if simp:
                gx, gy = simp(gx), simp(gy)
            vals.append(('circle', (gx, gy, r)))
            circles.append((gx, gy, r))
    return circles


def identify(v, maxdeg=2, maxcoeff=10 ** 4):
    """Smallest-degree integer polynomial with |coeff| <= maxcoeff having v as a root (60-digit PSLQ), or None."""
    for n in range(1, maxdeg + 1):
        c = mp.findpoly(v, n, maxcoeff=maxcoeff)
        if c:
            if c[0] < 0:
                c = [-a for a in c]
            return c
    return None


def poly_root(c, approx):
    """Exact root of the integer polynomial c (highest degree first) nearest to approx."""
    p = sp.Poly(c, X)
    roots = sp.roots(p, X)
    best = min(roots, key=lambda r: abs(complex(sp.N(r, 30)) - complex(approx)))
    return sp.radsimp(best)


def fmt(e):
    """(a + b√c)/d with integers, written with √ and a true minus sign."""
    e = sp.radsimp(e)
    if e.is_Rational:
        return str(e.p) if e.q == 1 else f'{e.p}/{e.q}'.replace('-', '−')
    surds = [a for a in e.atoms(sp.Pow) if a.exp == sp.Rational(1, 2)]
    if len(surds) != 1:
        return str(e)
    s = surds[0]
    q = sp.expand(e).coeff(s)
    p = sp.expand(e - q * s)
    if not (p.is_Rational and q.is_Rational):
        return str(e)
    d = sp.ilcm(sp.Rational(p).q, sp.Rational(q).q)
    A, Bc = int(p * d), int(q * d)
    c = s.base
    sq = f'√{c}'
    if Bc == 1:
        term = sq
    elif Bc == -1:
        term = '−' + sq
    else:
        term = f'{Bc}{sq}'.replace('-', '−')
    if A == 0:
        num = term
    elif Bc > 0 and A < 0:   # positive term first: 2√3−3
        num = f'{term}−{-A}'
    else:
        num = f'{A}' + (term if term.startswith('−') else '+' + term)
    num = num.replace('-', '−')
    return num if d == 1 else (f'({num})/{d}' if A != 0 else f'{num}/{d}')


def complexity(c):
    return sum(abs(a) for a in c) + 6 * (len(c) - 1)


def simp_exact(e):
    return sp.radsimp(sp.sqrtdenest(sp.simplify(e)))  # exact rewrites only (no nsimplify: it guesses numbers)


def prove(fig, steps, target_index, claimed):
    """True iff the diameter of circle target_index equals `claimed` exactly.
    The construction is replayed in sympy WITHOUT any simplification (sympy's simplify was seen to turn a
    nonzero nested radical into 0), and equality is decided only by minimal_polynomial(d - claimed) == x."""
    circles = replay(fig, steps, EXACT)
    d = 2 * circles[target_index][2]
    num = 2 * replay(fig, steps, MP)[target_index][2]
    if abs(complex(sp.N(d, 40)) - complex(num)) > 1e-30:
        raise ValueError('exact replay disagrees with the 60-digit replay')
    return sp.minimal_polynomial(d - claimed, X) == X
