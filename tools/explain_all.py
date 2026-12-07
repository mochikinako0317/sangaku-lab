"""Write readable solutions for every proved problem; report coverage and any failed verification.
Usage: python tools/explain_all.py results/depth3.json results/explained.json"""
import json, sys, multiprocessing as mpc, signal
sys.path.insert(0, '.')


def work(args):
    k, it = args
    from sangaku.figures import BY_ID
    from sangaku.explain import explain
    def alarm(*_): raise TimeoutError()
    signal.signal(signal.SIGALRM, alarm); signal.alarm(120)
    try:
        return k, explain(BY_ID[it['fig']], it), ''
    except AssertionError as e:
        return k, None, 'VERIFY ' + str(e)
    except TimeoutError:
        return k, None, 'timeout'
    except Exception as e:
        return k, None, 'ERROR ' + repr(e)[:150]
    finally:
        signal.alarm(0)


if __name__ == '__main__':
    L = json.load(open(sys.argv[1]))
    jobs = [(k, it) for k, it in enumerate(L) if it.get('proved') is True]
    out, errs = {}, []
    with mpc.Pool(16) as pool:
        for k, ex, err in pool.imap_unordered(work, jobs, chunksize=2):
            if ex:
                out[k] = ex
            if err:
                errs.append((L[k]['fig'], L[k]['answer'], err))
    for e in sorted(errs)[:40]:
        print(*e)
    from collections import Counter
    print('errors by kind', Counter(e[2].split()[0] for e in errs))
    print(f'readable solutions: {len(out)} / {len(jobs)}')
    json.dump({str(k): v for k, v in out.items()}, open(sys.argv[2], 'w'), ensure_ascii=False)
