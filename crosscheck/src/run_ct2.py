"""compute all CT2 vertices (1+3 and 2+2 ST) and write results/ct2_vertices.pkl + .json (MS0 pole parts)"""
import sys, os, json, pickle, time
sys.path.insert(0, 'src')
import ct2, ct2red
import sympy as sp
from multiprocessing import Pool

def job(args):
    kind, x = args
    t0 = time.time()
    if kind == '13':
        j, b, side = x
        r = ct2.ct2_13(j, b, side)
    else:
        a, b = x
        r = ct2.ct2_22(a, b)
    return kind, x, r, time.time() - t0

if __name__ == '__main__':
    jobs = []
    for (j, b) in ((1, 2), (2, 1), (2, 3), (3, 2)):
        for side in ('V1', 'V3'):
            jobs.append(('13', (j, b, side)))
    for (a, b) in ((1, 2), (2, 3)):
        jobs.append(('22', (a, b)))
    res = {}
    with Pool(3) as pool:
        for kind, x, r, dt in pool.imap_unordered(job, jobs):
            res[(kind,) + tuple(x)] = r
            print(kind, x, 'time %.1f' % dt, {nh: {p: str(c) for p, c in v.items() if c != 0 and p < 0} for nh, v in r.items()}, flush=True)
    pickle.dump(res, open('results/ct2_vertices.pkl', 'wb'))
    json.dump({str(k): {str(nh): {str(p): str(c) for p, c in v.items()} for nh, v in r.items()} for k, r in res.items()},
              open('results/ct2_vertices.json', 'w'), indent=1)
    # map to reduced-diagram configs
    cfgs = {}
    for cfg in ct2red.configs13():
        _, j, perm, side, b = cfg
        cfgs[cfg] = res[('13', j, b, side)]
    for cfg in ct2red.configs22():
        _, a, b, oB, c = cfg
        cfgs[cfg] = res[('22', a, b)]
    pickle.dump(cfgs, open('results/ct2_configs.pkl', 'wb'))
    print('configs', len(cfgs))
