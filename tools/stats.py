"""Summary tables for REPORT.md: per figure, and how niceness falls with the number of steps."""
import json, sys, collections
sys.path.insert(0, '.')
from sangaku.figures import BY_ID
items = [it for f in sys.argv[1:] for it in json.load(open(f))]
print('| 基本図 | 作った図 | 答えが一次・二次 | うち有理数 | 証明 | 証明できず |')
print('|---|---|---|---|---|---|')
by = collections.defaultdict(list)
for it in items:
    by[it['fig']].append(it)
for fid, L in by.items():
    nice = [i for i in L if i.get('answer')]
    print(f"| {BY_ID[fid].title} | {len(L)} | {len(nice)} | {sum(len(i['poly']) == 2 for i in nice)} | "
          f"{sum(i.get('proved') is True for i in nice)} | {sum(i.get('proved') is not True for i in nice)} |")
print()
print('| 手数 | 図 | 答えが一次・二次 | 割合 |')
print('|---|---|---|---|')
bd = collections.defaultdict(list)
for it in items:
    bd[len(it['steps'])].append(it)
for d in sorted(bd):
    L = bd[d]; n = sum(1 for i in L if i.get('answer'))
    print(f'| {d} | {len(L)} | {n} | {100 * n / len(L):.0f}% |')
