"""Enumerate symmetric tangent-circle figures: each step adds one new circle (tangent to three existing objects)
together with its whole orbit under the base figure's symmetry group."""
import itertools, math, time
from .geom import FLOAT, SIGNS, Elem, coeffs, solve_rows, tangent_ok, fits


class Config:
    __slots__ = ('elems', 'steps', 'cands', 'key')


def rkey(x, y, r):
    return (round(x, 7) + 0.0, round(y, 7) + 0.0, round(r, 7) + 0.0)


def ball(x, y, r):
    e = Elem.__new__(Elem)
    e.kind, e.role, e.name, e.exact, e.f = 'circle', 'ball', '', None, (x, y, r)
    return e


def gen_cands(elems, lo, rmin, out, seen):
    """Circles tangent to three elements, at least one of index >= lo, fitting the figure."""
    n = len(elems)
    for tri in itertools.combinations(range(n), 3):
        if tri[2] < lo:
            continue
        es = [elems[i] for i in tri]
        for signs in itertools.product(*[SIGNS[e.role] for e in es]):
            rows = [coeffs(e.kind, e.f, s) for e, s in zip(es, signs)]
            for x, y, r, k, root in solve_rows(rows, FLOAT):
                if r <= 0 or not all(tangent_ok(e.kind, e.f, s, x, y, r) for e, s in zip(es, signs)):
                    continue
                kk = rkey(x, y, r)
                if kk in seen or not fits(x, y, r, elems, rmin):
                    continue
                seen.add(kk)
                out.append(((x, y, r), (tri, signs, k, root)))


def orbit(fig, c):
    x, y, r = c
    imgs, keys, kept = [], set(), []
    for mi, g in enumerate(fig.maps):
        gx, gy = g(x, y, FLOAT)
        kk = rkey(gx, gy, r)
        if kk not in keys:
            keys.add(kk); imgs.append((gx, gy, r)); kept.append(mi)
    for (x1, y1, r1), (x2, y2, r2) in itertools.combinations(imgs, 2):
        if math.hypot(x1 - x2, y1 - y2) < r1 + r2 - 1e-9:
            return None, None
    return imgs, kept


def enumerate_fig(fig, depth=3, rmin=0.015, max_configs=200000, verbose=True):
    root = Config()
    root.elems = list(fig.elems); root.steps = []; root.key = (); root.cands = []
    gen_cands(root.elems, 0, rmin, root.cands, set())
    seen = {()}
    level, allc = [root], []
    t0 = time.time()
    for d in range(depth):
        nxt = []
        for cfg in level:
            balls = [rkey(*e.f) for e in cfg.elems if e.role == 'ball']
            for c, rec in cfg.cands:
                imgs, kept = orbit(fig, c)
                if imgs is None:
                    continue
                key = tuple(sorted(balls + [rkey(*i) for i in imgs]))
                if key in seen:
                    continue
                seen.add(key)
                ch = Config()
                new = [ball(*i) for i in imgs]
                ch.elems = cfg.elems + new
                ch.steps = cfg.steps + [(rec, kept)]
                ch.key = key
                ch.cands = []
                if d < depth - 1:
                    sk = set()
                    for c2, rec2 in cfg.cands:
                        if all(math.hypot(c2[0] - b.f[0], c2[1] - b.f[1]) >= b.f[2] + c2[2] - 1e-9 for b in new):
                            ch.cands.append((c2, rec2)); sk.add(rkey(*c2))
                    gen_cands(ch.elems, len(cfg.elems), rmin, ch.cands, sk)
                nxt.append(ch)
                if len(seen) > max_configs:
                    raise RuntimeError('too many configurations')
            cfg.cands = None
        allc.extend(nxt)
        if verbose:
            print(f'{fig.id} depth {d + 1}: {len(nxt)} figures ({time.time() - t0:.1f}s)', flush=True)
        level = nxt
    return allc
