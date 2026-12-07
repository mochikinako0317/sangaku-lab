"""Enumerate every base figure, identify the smallest circle's diameter, and prove the nice ones exactly.
Usage: python tools/run_all.py DEPTH OUT.json"""
import json, sys, time, signal
sys.set_int_max_str_digits(0)
sys.path.insert(0, '.')
from sangaku.figures import FIGS, UNIT_INTERNAL
from sangaku.search import enumerate_fig
from sangaku.analyze import replay, identify, poly_root, fmt, complexity, prove, MP, mp

depth, out = int(sys.argv[1]), sys.argv[2]
only = set(sys.argv[3].split(',')) if len(sys.argv) > 3 else None


class Timeout(Exception):
    pass


def alarm(*_):
    raise Timeout()


signal.signal(signal.SIGALRM, alarm)
res = []
for fig in FIGS:
    if only and fig.id not in only:
        continue
    u = UNIT_INTERNAL.get(fig.id, 1)
    t0 = time.time()
    cfgs = enumerate_fig(fig, depth=depth, verbose=False)
    nice = proved = 0
    for c in cfgs:
        circ = replay(fig, c.steps, MP)
        radii = sorted({mp.nstr(r, 40) for _, _, r in circ})
        i = min(range(len(circ)), key=lambda j: circ[j][2])
        d = 2 * circ[i][2] / u
        cf = identify(d)
        others = []
        for rs in radii:  # every distinct circle size, for the "surprise" score
            oc = identify(2 * mp.mpf(rs))
            others.append(len(oc) - 1 if oc else None)
        item = dict(fig=fig.id, steps=[[list(rec[0]), list(rec[1]), rec[2], rec[3], kept] for rec, kept in c.steps],
                    circles=[[float(x), float(y), float(r)] for x, y, r in circ], target=i, d=float(d),
                    sizes=len(radii), size_degrees=others)
        if cf:
            nice += 1
            ex = poly_root(cf, d)
            item.update(poly=cf, answer=fmt(ex), exact=str(ex), cx=complexity(cf))
            signal.alarm(30)
            try:
                item['proved'] = bool(prove(fig, c.steps, i, ex, cf, u))
            except Timeout:
                item['proved'] = None
            except Exception as e:
                item['proved'] = None; item['proof_error'] = repr(e)[:200]
            finally:
                signal.alarm(0)
            proved += item['proved'] is True
        res.append(item)
    json.dump(res, open(out, 'w'), ensure_ascii=False)
    print(f'{fig.id} {fig.title}: {len(cfgs)} figures, nice answer {nice}, proved {proved} ({time.time() - t0:.0f}s)', flush=True)
json.dump(res, open(out, 'w'), ensure_ascii=False)
