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


def prove(fig, steps, target_index, claimed=None, poly=None, unit=1):
    """Exact proof that the diameter d of circle target_index is the root `claimed` of the integer polynomial `poly`.
    1. Replay the construction in the square-root tower (sangaku/tower.py) and reduce poly(d) to the zero
       polynomial -> d is exactly a root of poly (no simplifier, no numerics involved in this step).
    2. Of poly's (at most two) roots, `claimed` is the one within 1e-30 of d's 60-digit value, and the roots are
       at least 1e-6 apart, so d == claimed.
    (sympy's simplify()/nsimplify() are NOT used: simplify was seen to turn a nonzero nested radical into 0.)"""
    from .tower import Tower
    T = Tower()
    circles = replay(fig, steps, T)
    d = 2 * circles[target_index][2] / T.const(unit)
    acc = T.const(0)
    for c in poly:
        acc = acc * d + c
    if not acc.is_zero():
        return False
    roots = [complex(sp.N(r, 50)) for r in sp.Poly(poly, X).all_roots()]
    near = [r for r in roots if abs(r - complex(d.v)) < 1e-30]
    far_ok = all(abs(r - near[0]) > 1e-6 for r in roots if r is not near[0]) if near else False
    return bool(near) and far_ok and abs(complex(sp.N(claimed, 50)) - near[0]) < 1e-30
