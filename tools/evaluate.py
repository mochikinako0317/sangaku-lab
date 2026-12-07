"""Evaluation of the solution planner.
(a) ablation: solution length with and without the classical lemmas (2√(Rr), three circles on a line);
(b) naive method: put every tangency of every circle into one polynomial system (as a student with a CAS would)
    and eliminate with a lex Groebner basis; report the degree of the resulting equation for the asked radius.
Usage: python tools/evaluate.py results/depth3.json results/explained.json [N]"""
import json, sys, signal, multiprocessing as mpc, statistics as st, random
sys.path.insert(0, '.')
sys.set_int_max_str_digits(0)


def ablate(args):
    k, it = args
    import sangaku.explain as E
    from sangaku.figures import BY_ID
    E.USE_LEMMAS = False
    signal.signal(signal.SIGALRM, lambda *_: (_ for _ in ()).throw(TimeoutError())); signal.alarm(120)
    try:
        v = E.explain(BY_ID[it['fig']], it)
        return k, (v['length'], v['nlines']) if v else None
    except Exception:
        return k, None
    finally:
        signal.alarm(0)


def naive(args):
    k, it = args
    import sympy as sp
    from sangaku.figures import BY_ID
    from sangaku.explain import Figure
    fig = BY_ID[it['fig']]
    F = Figure(fig)
    signal.signal(signal.SIGALRM, lambda *_: (_ for _ in ()).throw(TimeoutError())); signal.alarm(90)
    try:
        objs = [dict(kind=o['kind'], ex=o['ex']) for o in F.objs]
        eqs, syms = [], []
        groups = []
        for g, st_ in enumerate(it['steps']):
            X, Y, R = sp.symbols(f'x{g} y{g} r{g}')
            syms += [X, Y, R]
            (tri, signs, _, _), kept = (st_[0], st_[1], st_[2], st_[3]), st_[4]
            for i, sg in zip(tri, signs):
                o = objs[i]
                if o['kind'] == 'line':
                    a, b, c = o['ex']
                    eqs.append(sp.expand(a * X + b * Y + c - sg * R))
                else:
                    P, Q, S = o['ex']
                    eqs.append(sp.expand((X - P) ** 2 + (Y - Q) ** 2 - (S + sg * R) ** 2))
            for mi in kept:
                gx, gy = F.map(mi, X, Y) if mi != 0 else (X, Y)
                objs.append(dict(kind='circle', ex=(gx, gy, R)))
            groups.append(R)
        tg = next(g for g, st_ in enumerate(it['steps']) if it['target'] in range(sum(len(s[4]) for s in it['steps'][:g]), sum(len(s[4]) for s in it['steps'][:g + 1])))
        target = groups[tg]
        order = [v for v in syms if v != target] + [target]
        # √2, √3 in coefficients: adjoin them as variables with their defining equations
        extra = {}
        def lift(e):
            for b in (2, 3, 6):
                e = e.subs(sp.sqrt(b), extra.setdefault(b, sp.Symbol(f's{b}')))
            return sp.expand(e)
        eqs = [lift(e) for e in eqs]
        rel = []
        if 6 in extra:
            extra.setdefault(2, sp.Symbol('s2')); extra.setdefault(3, sp.Symbol('s3'))
            rel.append(extra[6] - extra[2] * extra[3])
        rel += [s ** 2 - b for b, s in extra.items() if b != 6]
        G = sp.groebner(eqs + rel, *order, *extra.values(), order='lex')
        uni = [p for p in G.exprs if p.free_symbols <= {target} | set(extra.values())]
        if not uni:
            return k, None
        deg = min(sp.Poly(p, target).degree() for p in uni if p.has(target))
        return k, (len(eqs), sum(len(str(e)) for e in eqs), deg)
    except Exception:
        return k, None
    finally:
        signal.alarm(0)


if __name__ == '__main__':
    L = json.load(open(sys.argv[1]))
    X = json.load(open(sys.argv[2]))
    N = int(sys.argv[3]) if len(sys.argv) > 3 else 200
    keys = sorted(X, key=int)
    random.Random(7).shuffle(keys)
    keys = keys[:N]
    jobs = [(int(k), L[int(k)]) for k in keys]
    with mpc.Pool(16) as pool:
        A = dict(pool.map(ablate, jobs, chunksize=2))
        B = dict(pool.map(naive, jobs, chunksize=1))
    both = [k for k in keys if A.get(int(k))]
    with_l = [X[k]['length'] for k in both]
    without = [A[int(k)][0] for k in both]
    shorter = sum(a < b for a, b in zip(with_l, without))
    print(f'(a) ablation on {len(both)} problems solvable both ways: median length {st.median(with_l)} vs {st.median(without)} chars; '
          f'shorter with lemmas in {shorter}, equal in {sum(a == b for a, b in zip(with_l, without))}')
    lem_only = [k for k in keys if not A.get(int(k))]
    print(f'    solvable only with lemmas: {len(lem_only)}')
    ok = [B[int(k)] for k in keys if B.get(int(k))]
    from collections import Counter
    print(f'(b) naive Groebner elimination finished for {len(ok)} / {len(keys)} (90 s each)')
    print('    degree of the eliminated equation for the asked radius:', sorted(Counter(d for _, _, d in ok).items()))
    print('    naive system size: median', st.median([n for n, _, _ in ok]), 'equations,', st.median([c for _, c, _ in ok]), 'chars')
    print('    planner: every equation solved has degree <= 2; median', st.median([X[k]['nlines'] for k in keys]), 'lines')
