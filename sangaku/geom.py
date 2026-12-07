"""Tangent-circle geometry for sangaku-style figures, written once for three number backends.

A circle (x, y, r) tangent to an object satisfies one equation that is LINEAR in (x, y, r, w) with
w = x^2 + y^2 - r^2:
  line  a x + b y + c = s r            ->  a x + b y - s r + c = 0
  circle |(x,y)-(X,Y)| = R + s r        ->  w - 2X x - 2Y y - 2sR r + (X^2+Y^2-R^2) = 0
Three objects give 3 linear equations in 4 unknowns: a line of solutions u = p + t n; substituting into
w = x^2+y^2-r^2 gives a quadratic in t.  So every new circle is (-b +/- sqrt(D)) / 2a of earlier numbers,
and the same code runs on floats (search), mpmath (60 digits, identification) and sympy (exact proof).
"""
import math
import sympy as sp
import mpmath as mp


class Backend:
    def __init__(self, kind):
        self.kind = kind
        if kind == 'float':
            self.sqrt, self.conv = math.sqrt, lambda e: float(e)
        elif kind == 'mp':
            self.sqrt = lambda v: mp.sqrt(v) if v > 0 else mp.mpf(0)  # D can be -1e-60 at a double root
            self.conv = lambda e: mp.mpf(str(sp.N(e, mp.mp.dps + 15)))
        else:
            self.sqrt, self.conv = sp.sqrt, lambda e: sp.sympify(e)


FLOAT, EXACT = Backend('float'), Backend('exact')

# roles: which tangency signs are allowed, and what a new circle must not do
#  wall: region side (circles stay on the inside, s=+1)      rim: region circle (circles inside, s=-1)
#  line: interior line (either side)                          arc: figure circle (inside or outside)
#  ball: a placed circle (new circles touch it from outside, s=+1)
#  axis: invisible mirror line of the figure (a circle touching it touches its own mirror image)
SIGNS = {'wall': (1,), 'rim': (-1,), 'line': (1, -1), 'arc': (1, -1), 'ball': (1,), 'axis': (1, -1)}


class Elem:
    def __init__(self, kind, exact, role, name=''):
        self.kind, self.role, self.name = kind, role, name
        self.exact = tuple(sp.sympify(v) for v in exact)
        self.f = tuple(float(v) for v in self.exact)


def line_through(p, q, role, inside=None, name=''):
    """Exact normalised line through points p, q; for walls, `inside` gets a positive value."""
    (x1, y1), (x2, y2) = [tuple(sp.sympify(v) for v in pt) for pt in (p, q)]
    a, b = y2 - y1, x1 - x2
    n = sp.sqrt(a * a + b * b)
    a, b = sp.radsimp(a / n), sp.radsimp(b / n)
    c = sp.radsimp(-(a * x1 + b * y1))
    if inside is not None and float(a * inside[0] + b * inside[1] + c) < 0:
        a, b, c = -a, -b, -c
    return Elem('line', (a, b, c), role, name)


def circle(X, Y, R, role, name=''):
    return Elem('circle', (X, Y, R), role, name)


def coeffs(kind, v, s):
    """Row (x, y, r, w | const) of the tangency equation."""
    if kind == 'line':
        a, b, c = v
        return (a, b, -s, 0, c)
    X, Y, R = v
    return (-2 * X, -2 * Y, -2 * s * R, 1, X * X + Y * Y - R * R)


def det3(m):
    return (m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]))


def solve_rows(rows, B, pivot=None, root=None):
    """rows: three coefficient rows.  Float mode (pivot=None) returns [(x,y,r,pivot,root), ...];
    replay mode (pivot, root given) returns the single (x,y,r) for that branch in backend B."""
    M = [r[:4] for r in rows]
    rhs = [-r[4] for r in rows]
    n = []
    for j in range(4):
        sub = [[row[k] for k in range(4) if k != j] for row in M]
        n.append((-1) ** j * det3(sub))
    ks = [pivot] if pivot is not None else [max(range(4), key=lambda j: abs(n[j]))]
    k = ks[0]
    if pivot is None and abs(n[k]) < 1e-12:
        return []
    cols = [j for j in range(4) if j != k]
    A = [[row[j] for j in cols] for row in M]
    dA = det3(A)
    p = [0] * 4
    for idx, j in enumerate(cols):
        Aj = [[(rhs[i] if c == idx else A[i][c]) for c in range(3)] for i in range(3)]
        p[j] = det3(Aj) / dA
    qa = n[0] ** 2 + n[1] ** 2 - n[2] ** 2
    qb = 2 * (p[0] * n[0] + p[1] * n[1] - p[2] * n[2]) - n[3]
    qc = p[0] ** 2 + p[1] ** 2 - p[2] ** 2 - p[3]
    if pivot is not None:  # replay
        t = -qc / qb if root == 0 else (-qb + root * B.sqrt(qb * qb - 4 * qa * qc)) / (2 * qa)
        return (p[0] + t * n[0], p[1] + t * n[1], p[2] + t * n[2])
    out = []
    scale = max(abs(qa), abs(qb), abs(qc), 1e-300)
    if abs(qa) < 1e-12 * scale:
        if abs(qb) > 1e-12:
            t = -qc / qb
            out.append((p[0] + t * n[0], p[1] + t * n[1], p[2] + t * n[2], k, 0))
        return out
    D = qb * qb - 4 * qa * qc
    if D < -1e-12 * scale * scale:
        return out
    sD = math.sqrt(max(D, 0.0))
    for root in ((1, -1) if sD > 1e-9 * scale else (1,)):
        t = (-qb + root * sD) / (2 * qa)
        out.append((p[0] + t * n[0], p[1] + t * n[1], p[2] + t * n[2], k, root))
    return out


def tangent_ok(kind, v, s, x, y, r, tol=1e-9):
    """Unsquared tangency check (the squared circle equation also admits |d| = -(R + s r))."""
    if kind == 'line':
        a, b, c = v
        return abs(a * x + b * y + c - s * r) < tol
    X, Y, R = v
    return R + s * r > 0 and abs(math.hypot(x - X, y - Y) - (R + s * r)) < tol


def fits(x, y, r, elems, rmin, tol=1e-9):
    """The new circle stays inside the region and crosses / encloses nothing."""
    if r < rmin:
        return False
    for e in elems:
        if e.kind == 'line':
            a, b, c = e.f
            d = a * x + b * y + c
            if e.role == 'wall':
                if d < r - tol:
                    return False
            elif e.role == 'axis':  # invisible mirror line: touching it = touching the mirror image
                if abs(d) < r - tol and abs(d) > 1e-9:
                    return False
            elif abs(d) < r - tol:
                return False
        else:
            X, Y, R = e.f
            d = math.hypot(x - X, y - Y)
            if e.role == 'rim':
                if d + r > R + tol:
                    return False
            elif e.role == 'ball':
                if d < R + r - tol:
                    return False
            else:  # arc: entirely inside or entirely outside, never enclosing it
                if not (d >= R + r - tol or d <= R - r + tol):
                    return False
    return True
