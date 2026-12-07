"""Build web/dist/index.html (算額帳) from result files and their written solutions.
Usage: python tools/build_web.py results/depth3.json:results/explained.json [more.json:explained.json ...]"""
import json, sys, math, collections, os
sys.path.insert(0, '.')
from sangaku.figures import BY_ID
from sangaku.display import DISP, CIRCLE_NAMES

items = []
for arg in sys.argv[1:]:
    res, expl = arg.split(':')
    L, X = json.load(open(res)), json.load(open(expl))
    for k, it in enumerate(L):
        it['sol'] = X.get(str(k))
        items.append(it)
total = len(items)
nice = [it for it in items if it.get('answer')]
proved = [it for it in nice if it.get('proved') is True]
solved = [it for it in proved if it['sol']]


def near_miss(it, lim=0.012):
    """A gap a reader would take for a touch (< lim) that is not a real tangency."""
    fig = BY_ID[it['fig']]
    C = it['circles']
    for i, (x, y, r) in enumerate(C):
        for e in fig.elems:
            if e.role == 'axis':
                continue
            if e.kind == 'line':
                a, b, c = e.f
                g = abs(abs(a * x + b * y + c) - r)
            else:
                X, Y, R = e.f
                d = math.hypot(x - X, y - Y)
                g = min(abs(d - R - r), abs(abs(R - r) - d))
            if 1e-7 < g < lim:
                return True
        for x2, y2, r2 in C[i + 1:]:
            if 1e-7 < math.hypot(x - x2, y - y2) - r - r2 < lim:
                return True
    return False


def score(it):
    rational = len(it['poly']) == 2
    return (it['sizes'] < 2, it['sol']['length'] + 3 * len(it['circles']) - (60 if rational else 0))


clean = [it for it in solved if it['circles'][it['target']][2] >= 0.03 and not near_miss(it) and len(it['circles']) <= 14]
best = {}
for it in clean:
    k = (it['fig'], it['answer'])
    if k not in best or score(it) < score(best[k]):
        best[k] = it
per = collections.Counter()
chosen = []
for it in sorted(best.values(), key=score):
    if it['sizes'] < 2 or per[it['fig']] >= 4:
        continue
    per[it['fig']] += 1
    chosen.append(it)
KIND = {'S': '正方形', 'T': '三角形', 'R': '三角形', 'E': '三角形', 'D': '円', 'H': '円', 'Q': '円', 'L': '長方形・六角形', 'X': '長方形・六角形'}
ORDER = '正方形 三角形 円 長方形・六角形'.split()
lens = sorted(it['sol']['length'] for it in chosen)
t1, t2 = lens[len(lens) // 3], lens[2 * len(lens) // 3]


def level(n):
    return '初級' if n <= t1 else '中級' if n <= t2 else '上級'


chosen.sort(key=lambda it: (ORDER.index(KIND[it['fig'][0]]), ['初級', '中級', '上級'].index(level(it['sol']['length'])), it['sol']['length']))


def outline(fig):
    """Region boundary as a convex polygon (exact vertices; the rim sampled)."""
    walls = [e.f for e in fig.elems if e.role == 'wall']
    rim = [e.f for e in fig.elems if e.role == 'rim']
    inside = lambda px, py: all(a * px + b * py + c > -1e-9 for a, b, c in walls) and all(
        math.hypot(px - X, py - Y) < R + 1e-9 for X, Y, R in rim)
    pts = []
    for i, (a1, b1, c1) in enumerate(walls):
        for a2, b2, c2 in walls[i + 1:]:
            det = a1 * b2 - a2 * b1
            if abs(det) > 1e-12:
                px, py = (b1 * c2 - b2 * c1) / det, (a2 * c1 - a1 * c2) / det
                if inside(px, py):
                    pts.append((px, py))
    for X, Y, R in rim:
        for k in range(240):
            t = 2 * math.pi * k / 240
            px, py = X + R * math.cos(t), Y + R * math.sin(t)
            if inside(px, py):
                pts.append((px, py))
        for a, b, c in walls:  # where the rim meets a wall
            d = a * X + b * Y + c
            if abs(d) < R:
                fx, fy = X - a * d, Y - b * d
                hl = math.sqrt(R * R - d * d)
                for s in (1, -1):
                    px, py = fx + s * b * hl, fy - s * a * hl
                    if inside(px, py):
                        pts.append((px, py))
    cx, cy = sum(p[0] for p in pts) / len(pts), sum(p[1] for p in pts) / len(pts)
    pts.sort(key=lambda p: math.atan2(p[1] - cy, p[0] - cx))
    return [[round(px, 5), round(py, 5)] for px, py in pts]


def fig_draw(fig):
    pts = outline(fig)
    xs, ys = [p[0] for p in pts], [p[1] for p in pts]
    return {'title': fig.title, 'unit': fig.unit, 'view': [min(xs), min(ys), max(xs), max(ys)], 'poly': pts,
            'lines': [[round(-a * c - 3 * b, 6), round(-b * c + 3 * a, 6), round(-a * c + 3 * b, 6), round(-b * c - 3 * a, 6)]
                      for a, b, c in (e.f for e in fig.elems if e.role == 'line')],
            'arcs': [[round(v, 6) for v in e.f] for e in fig.elems if e.role == 'arc']}


probs = []
for it in chosen:
    rs = sorted({round(c[2], 7) for c in it['circles']}, reverse=True)
    circ = [[round(x, 5), round(y, 5), round(r, 5), rs.index(round(r, 7))] for x, y, r in it['circles']]
    labels = []
    for g, st in enumerate(it['steps']):
        labels += [CIRCLE_NAMES[g]] * len(st[4])
    sol = it['sol']
    probs.append({'f': it['fig'], 'k': KIND[it['fig'][0]], 'c': circ, 'n': labels, 't': it['target'], 'a': it['answer'],
                  'steps': [len(s[4]) for s in it['steps']], 'lv': level(sol['length']),
                  'sol': {'setup': sol['setup'], 'target': sol['target'], 'd': sol['diameter'], 'ratio': sol['ratio'],
                          'unit_len': sol['unit_len'],
                          'secs': [{'name': s['name'], 'x': s['x'], 'y': s['y'], 'r': s['r'],
                                    'lines': [[l[1], l[2]] for l in s['lines']]} for s in sol['sections']]}})
figs = {fid: fig_draw(BY_ID[fid]) for fid in sorted({p['f'] for p in probs})}
stats = {'total': total, 'nice': len(nice), 'proved': len(proved), 'solved': len(solved), 'clean': len(clean),
         'distinct': len(best), 'shown': len(probs), 'figs': len({it['fig'] for it in items})}
print(stats, collections.Counter(p['lv'] for p in probs), collections.Counter(p['k'] for p in probs))
html = open('web/template.html').read().replace('/*DATA*/', 'const FIGS = ' + json.dumps(figs, ensure_ascii=False) +
                                                ';\nconst PROBS = ' + json.dumps(probs, ensure_ascii=False) +
                                                ';\nconst STATS = ' + json.dumps(stats) + ';')
os.makedirs('web/dist', exist_ok=True)
open('web/dist/index.html', 'w').write(html)
