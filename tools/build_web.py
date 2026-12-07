"""Pick the best proved problems from results/*.json and build web/dist/index.html.
Usage: python tools/build_web.py results/depth3.json [more.json ...]"""
import json, sys, collections
sys.path.insert(0, '.')
from sangaku.figures import BY_ID

items = []
for f in sys.argv[1:]:
    items += json.load(open(f))
total = len(items)
nice = [it for it in items if it.get('answer')]
proved = [it for it in nice if it.get('proved') is True]


def score(it):
    rational = len(it['poly']) == 2
    surprise = rational and any(d is None or d >= 2 for d in it['size_degrees'])
    return (-(it['sizes'] >= 2), -surprise, it['cx'] + 2 * len(it['circles']) - (8 if rational else 0))


def near_miss(it, lim=0.012):
    """Smallest visible gap that is NOT a tangency; a reader would take a gap under `lim` for a touch."""
    import math
    fig = BY_ID[it['fig']]
    C = it['circles']
    gaps = []
    for i, (x, y, r) in enumerate(C):
        for e in fig.elems:
            if e.role == 'axis':
                continue
            if e.kind == 'line':
                a, b, c = e.f
                gaps.append(abs(abs(a * x + b * y + c) - r))
            else:
                X, Y, R = e.f
                d = math.hypot(x - X, y - Y)
                gaps.append(min(abs(d - R - r), abs(abs(R - r) - d)))
        for x2, y2, r2 in C[i + 1:]:
            gaps.append(math.hypot(x - x2, y - y2) - r - r2)
    return any(1e-7 < g < lim for g in gaps)


# one problem per (figure, answer): the one with the fewest circles
best = {}
clean = [it for it in proved if it['circles'][it['target']][2] >= 0.03 and not near_miss(it)]
for it in clean:
    k = (it['fig'], it['answer'])
    if k not in best or (len(it['circles']), it['cx']) < (len(best[k]['circles']), best[k]['cx']):
        best[k] = it
pool = sorted(best.values(), key=score)
per = collections.Counter()
chosen = []
for it in pool:
    if it['sizes'] < 2 or len(it['circles']) > 14 or per[it['fig']] >= 5:
        continue
    per[it['fig']] += 1
    chosen.append(it)
chosen.sort(key=lambda it: (it['fig'][0] != 'S', it['fig'][0] != 'T', it['fig'][0] != 'R', score(it)))


def fig_draw(fig):
    walls = [e.f for e in fig.elems if e.role == 'wall']
    out = {'title': fig.title, 'unit': fig.unit, 'view': list(fig.view)}
    if walls:
        pts = []
        for (a1, b1, c1), (a2, b2, c2) in zip(walls, walls[1:] + walls[:1]):
            det = a1 * b2 - a2 * b1
            pts.append([round((b1 * c2 - b2 * c1) / det, 6), round((a2 * c1 - a1 * c2) / det, 6)])
        out['poly'] = pts
    rim = [e.f for e in fig.elems if e.role == 'rim']
    if rim:
        out['rim'] = [round(v, 6) for v in rim[0]]
    out['lines'] = [[round(-a * c - 3 * b, 6), round(-b * c + 3 * a, 6), round(-a * c + 3 * b, 6), round(-b * c - 3 * a, 6)]
                    for a, b, c in (e.f for e in fig.elems if e.role == 'line')]
    out['arcs'] = [[round(v, 6) for v in e.f] for e in fig.elems if e.role == 'arc']
    return out


def kind(fid):
    return {'S': '正方形', 'T': '正三角形', 'R': '直角三角形', 'D': '円'}[fid[0]]


probs = []
for it in chosen:
    rs = sorted({round(c[2], 7) for c in it['circles']}, reverse=True)
    circ = [[round(x, 5), round(y, 5), round(r, 5), rs.index(round(r, 7))] for x, y, r in it['circles']]
    probs.append({'f': it['fig'], 'k': kind(it['fig']), 'c': circ, 't': it['target'], 'a': it['answer'],
                  'steps': [len(s[4]) for s in it['steps']], 'rational': len(it['poly']) == 2})
figs = {fid: fig_draw(BY_ID[fid]) for fid in sorted({p['f'] for p in probs})}
stats = {'total': total, 'nice': len(nice), 'proved': len(proved), 'clean': len(clean), 'distinct': len(best), 'shown': len(probs)}
print(stats, collections.Counter(p['f'] for p in probs))
html = open('web/template.html').read().replace('/*DATA*/', 'const FIGS = ' + json.dumps(figs, ensure_ascii=False) +
                                                ';\nconst PROBS = ' + json.dumps(probs, ensure_ascii=False) +
                                                ';\nconst STATS = ' + json.dumps(stats) + ';')
import os
os.makedirs('web/dist', exist_ok=True)
open('web/dist/index.html', 'w').write(html)
