"""two-loop hard electron-dipole matrix elements of the four-fermion structures Btilde_{n,h} (unit coefficient in L)
topology: tau loop with the 4f vertex + external photon + internal photon c, electron line with the 4f vertex and
vertex c (both orders).  Reuses ct2red machinery with coefficient {0: -1} (ct_elements applies a minus sign)."""
import sys, os, json, pickle, time
sys.path.insert(0, 'src')
import ct2red
from multiprocessing import Pool
def job(args):
    nh, cfg = args
    cfg2, out, dt = ct2red.work((cfg, {nh: {0: -1}}))
    return nh, cfg, out, dt
if __name__ == '__main__':
    tasks = []
    for nh in [(3, 1), (3, 3), (1, 1), (3, 2), (1, 0), (3, 0)]:
        for c in (1, 3):
            for oB in ((c, 'ext'), ('ext', c)):
                tasks.append((nh, ('22', 1 if c == 3 else 2, 2 if c == 3 else 3, oB, c)))
    os.makedirs('results/meB3', exist_ok=True)
    with Pool(2) as pool:
        for nh, cfg, out, dt in pool.imap_unordered(job, tasks):
            nm = 'n%d_h%d_c%d_%s' % (nh[0], nh[1], cfg[4], '-'.join(map(str, cfg[3])))
            json.dump({'nh': list(nh), 'config': [str(x) for x in cfg], 'proj': out, 'sec': dt}, open('results/meB3/%s.json' % nm, 'w'))
            print(nm, 'time %.1f' % dt, flush=True)
