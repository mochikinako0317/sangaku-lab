"""Re-run the exact proof for every identified answer in a result file (parallel, 120 s each).
Usage: python tools/reprove.py results/depth3.json"""
import json, sys, signal, multiprocessing as mpc
sys.set_int_max_str_digits(0)
sys.path.insert(0, '.')


def work(args):
    import sympy as sp
    from sangaku.figures import BY_ID
    from sangaku.analyze import prove
    from sangaku.figures import UNIT_INTERNAL
    k, it = args
    def alarm(*_): raise TimeoutError()
    signal.signal(signal.SIGALRM, alarm); signal.alarm(120)
    try:
        steps = [((tuple(s[0]), tuple(s[1]), s[2], s[3]), s[4]) for s in it['steps']]
        return k, bool(prove(BY_ID[it['fig']], steps, it['target'], sp.sympify(it['exact']), it['poly'], UNIT_INTERNAL.get(it['fig'], 1))), ''
    except TimeoutError:
        return k, None, 'timeout'
    except Exception as e:
        return k, None, repr(e)[:200]
    finally:
        signal.alarm(0)


if __name__ == '__main__':
    path = sys.argv[1]
    L = json.load(open(path))
    jobs = [(k, it) for k, it in enumerate(L) if it.get('answer')]
    with mpc.Pool(16) as pool:
        for n, (k, res, err) in enumerate(pool.imap_unordered(work, jobs, chunksize=2)):
            L[k]['proved'] = res
            L[k].pop('proof_error', None)
            if err:
                L[k]['proof_error'] = err
            if res is not True:
                print(L[k]['fig'], L[k]['answer'], res, err, flush=True)
    json.dump(L, open(path, 'w'), ensure_ascii=False)
    print('proved', sum(it.get('proved') is True for it in L), 'of', len(jobs))
