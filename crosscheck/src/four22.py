"""
Four-loop 2+2 sector (single trace ST and double trace DT), full integrands.
ST: -tr[G1 X_A G2 X_B]   DT: (+1) tr[G1 X_A] tr[G2 X_B]   (G1 = 1, G2 = i g5), operator vertex i C_SP.
X = S(p0) V1 S(p1) V2 S(p2), p2 = loop momentum of the chain, p_{i-1} = p_i + K_i.
Routing: q through photon 3 (P3 = q - k1 - k2); electron line q-free.
Couplings factored out: C_SP e^7 Qt^4 Qe^3 ; global (i/16pi^2)^4 ; electron orderings are covered by labelling photons by their electron vertex (no extra factor, ../conventions.md).
B_SP = (a1 - i b2)/128  (Qt^4 Qe^3 = -1),  integrals normalised e^{4 gamma eps} J4.
"""
import sys, os, json, itertools, time
from fractions import Fraction
from collections import defaultdict
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(__file__))
import dirac as dr
import amp, gen, fam

dr.set_barred(amp.BARRED_IDX)
M = amp.Mom(['lA', 'lB', 'k1', 'k2', 'q'])
F, T = False, True
F4b = fam.CFam('F4b', ['lA', 'lB', 'k1', 'k2'],
               [({'lA': 1}, T), ({'lA': 1, 'k1': 1}, T), ({'lA': 1, 'k1': 1, 'k2': 1}, T),
                ({'lB': 1}, T), ({'lB': 1, 'k1': 1, 'k2': 1}, T),
                ({'k1': 1}, F), ({'k2': 1}, F), ({'k1': 1, 'k2': 1}, F)],
               [{'lA': 1, 'lB': 1}, {'lB': 1, 'k1': 1}], ['lA', 'lB'])
P = {1: {'k1': 1}, 2: {'k2': 1}, 3: {'q': 1, 'k1': -1, 'k2': -1}}

def addm(*ds):
    out = defaultdict(int)
    for d in ds:
        for k, v in d.items():
            out[k] += v
    return {k: v for k, v in out.items() if v}

def neg(d):
    return {k: -v for k, v in d.items()}

def chain(order, loopmom):
    Ks = [{'q': 1} if v == 'ext' else neg(P[v]) for v in order]
    p2 = {loopmom: 1}; p1 = addm(p2, Ks[1]); p0 = addm(p1, Ks[0])
    els = []
    for mom, v in zip([p0, p1], order):
        els.append(amp.tau_prop(M, mom))
        els.append(amp.qed_vertex('mu', 1) if v == 'ext' else amp.qed_vertex('a%d' % v, 0))
    els.append(amp.tau_prop(M, p2))
    return els

def build(kind, oA, oB):
    XA = chain(oA, 'lA'); XB = chain(oB, 'lB')
    if kind == 'ST':
        traces = [[gen.unit_vertex()] + XA + [gen.g5_vertex()] + XB]
        const = (Fraction(-1), Fraction(0))       # one closed loop
    else:
        traces = [[gen.unit_vertex()] + XA, [gen.g5_vertex()] + XB]
        const = (Fraction(1), Fraction(0))        # two closed loops
    const = amp.gmul(const, (Fraction(0), Fraction(1)))   # i C_SP
    const = amp.gmul(const, (Fraction(0), Fraction(1)))   # Gamma = i V
    ph = [amp.photon_prop(M, P[i]) for i in (1, 2, 3)]
    el = [amp.qed_vertex('a3'), amp.e_prop(M, {'k1': 1, 'k2': 1}), amp.qed_vertex('a2'),
          amp.e_prop(M, {'k1': 1}), amp.qed_vertex('a1')]
    return {'traces': traces, 'photons': ph, 'eline': el, 'const': const}

def configs():
    out = []
    allv = [1, 2, 3, 'ext']
    for SA in itertools.combinations(allv, 2):
        SB = [v for v in allv if v not in SA]
        for oA in itertools.permutations(SA):
            for oB in itertools.permutations(SB):
                for kind in ('ST', 'DT'):
                    out.append((kind, oA, tuple(oB)))
    return out

def claim(n):
    """atomic claim so that several pools can share the configuration list without duplicate work"""
    if os.path.exists('results/four22/c%03d.json' % n):
        return False
    try:
        fd = os.open('results/four22/.claim%03d' % n, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
        os.write(fd, ('%d %s\n' % (os.getpid(), time.ctime())).encode()); os.close(fd)
        return True
    except FileExistsError:
        return False

def work(args):
    n, (kind, oA, oB) = args
    if not claim(n):
        return n, (kind, oA, oB), None, 0.0
    t0 = time.time()
    diag = build(kind, oA, oB)
    raw = gen.run(diag)
    acc = {pj: fam.Accum() for pj in raw}
    cache = {}
    for pj, d in raw.items():
        dfr = fam.Deferred()      # reordered sum, identical result (logs/test_deferred.log)
        for mono, c in d.items():
            dfr.add_mono([F4b], mono, c, M.comp, ['lA', 'lB'], cache)
        dfr.flush(acc[pj])
    res = {pj: {'%s|%s' % (k[0], ','.join(map(str, k[1]))): v for k, v in fam.finalize_wl(a).items()}
           for pj, a in acc.items()}
    return n, (kind, oA, oB), res, time.time() - t0

if __name__ == '__main__':
    cf = configs()
    which = range(len(cf)) if len(sys.argv) < 2 or sys.argv[1] == 'all' else [int(x) for x in sys.argv[1].split(',')]
    nproc = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    os.makedirs('results/four22', exist_ok=True)
    tasks = [(n, cf[n]) for n in which if not os.path.exists('results/four22/c%03d.json' % n)]  # skip existing
    it = Pool(nproc).imap_unordered(work, tasks) if nproc > 1 else map(work, tasks)
    for n, c, res, dt in it:
        if res is None:
            continue
        json.dump({'config': [c[0], list(map(str, c[1])), list(map(str, c[2]))], 'proj': res, 'sec': dt},
                  open('results/four22/c%03d.json' % n, 'w'))
        print('config', n, c, 'time %.1f' % dt, {pj: len(v) for pj, v in res.items()}, flush=True)
