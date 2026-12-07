"""Exact zero test for expressions built from rationals and square roots of rationals (no nesting).

Each prime p under a square root becomes a symbol q_p with q_p^2 = p.  The square roots of distinct squarefree
integers are linearly independent over Q, so the reduced polynomial is a canonical form: the value is 0
iff the reduced polynomial is 0 (both directions).  Only sympy's core arithmetic and polynomial division
are used; no simplify()."""
import sympy as sp


class Nested(Exception):
    pass


def _prime_form(e, syms):
    """Replace every sqrt(rational) in e by a product of prime symbols (and rational factors)."""
    rep = {}
    for p in e.atoms(sp.Pow):
        if p.exp == sp.Rational(1, 2) or p.exp == sp.Rational(-1, 2):
            b = p.base
            if not b.is_Rational:
                raise Nested(str(p))
            if b <= 0:
                raise Nested('sqrt of non-positive ' + str(b))
            num, den = b.p * b.q, b.q  # sqrt(p/q) = sqrt(p q) / q
            val = sp.Integer(1)
            for prime, k in sp.factorint(num).items():
                val *= sp.Integer(prime) ** (k // 2)
                if k % 2:
                    if prime not in syms:
                        syms[prime] = sp.Symbol(f'q{prime}')
                    val *= syms[prime]
            val = val / den
            rep[p] = val if p.exp > 0 else 1 / val
        elif p.exp.is_Rational and not p.exp.is_Integer:
            raise Nested(str(p))
    return e.xreplace(rep)


def is_zero(e):
    """True iff the exact expression e equals 0.  Raises Nested for nested radicals."""
    e = sp.sympify(e)
    syms = {}
    f = _prime_form(e, syms)
    num, den = sp.fraction(sp.together(f))
    if not syms:
        return sp.expand(num) == 0
    gens = list(syms.values())
    P = sp.Poly(sp.expand(num), *gens, domain='QQ')
    for prime, s in syms.items():
        P = P.rem(sp.Poly(s ** 2 - prime, *gens, domain='QQ'))
    return P.is_zero


def surd_ok(e):
    """Is e a rational combination of square roots of rationals (so that a reader can handle it)?"""
    try:
        _prime_form(sp.sympify(e), {})
        return True
    except Nested:
        return False
