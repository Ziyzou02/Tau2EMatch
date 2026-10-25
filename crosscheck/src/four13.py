"""
Four-loop internal-photon 1+3 sector with the one-loop tau subloop X in closed (exact-D) form,
plus its one-loop MSbar counterterm (CT1, pure pole with full D-dim Dirac structure).

X^alpha(k) [photon momentum k incoming into X] = const * [ (k^2 g^a - k^a kslash) F(k^2) - (gamma^a kslash - k^a) B0(k^2) ]
F = (2-D)/(D-1) A0/k^2 + 2/(D-1) B0/k^2 + (D-2)/(2(D-1)) B0   (M=1, AMFlow-normalised A0,B0)
K[F] = 1/(3 eps), K[B0] = 1/eps.
Effective operator vertex: -tr[(X i g5 + i g5 X) X_B]  (single trace, Gamma1=1, Gamma2=i g5)
Couplings factored out: C_SP e^7 Qt^4 Qe^3 ; global loop factor (i/16pi^2)^4 ; electron orderings are covered by labelling photons by their electron vertex (no extra factor, ../conventions.md).
B_SP = (3/64)(a1 - i b2)  (for Qt^4 Qe^3 = -1),  integrals normalised e^{4 gamma eps} J4 (bare), e^{3 gamma eps} J3 (CT1).
"""
import sys, os, json, itertools, time, pickle
from fractions import Fraction
from collections import defaultdict
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(__file__))
import dirac as dr
import amp, gen, fam
import sympy as sp

dr.set_barred(amp.BARRED_IDX)
M = amp.Mom(['lB', 'k1', 'k2', 'q'])
F, T = False, True

F4a = fam.CFam('F4a', ['lA', 'lB', 'k1', 'k2'],
               [({'lA': 1}, T), ({'lA': 1, 'k1': 1}, T), ({'lB': 1}, T), ({'lB': 1, 'k2': 1}, T),
                ({'lB': 1, 'k1': 1, 'k2': 1}, T), ({'k1': 1}, F), ({'k2': 1}, F), ({'k1': 1, 'k2': 1}, F)],
               [{'lA': 1, 'lB': 1}, {'lA': 1, 'k2': 1}], ['lB'], xloop='lA', xmom={'k1': 1})
F3B = fam.CFam('F3', ['lB', 'k1', 'k2'],
               [({'lB': 1}, T), ({'lB': 1, 'k1': 1}, T), ({'lB': 1, 'k1': 1, 'k2': 1}, T),
                ({'k1': 1}, F), ({'k2': 1}, F), ({'k1': 1, 'k2': 1}, F)], [], ['lB'])

def x_element(k, idx, kind):
    n = M.name(k)
    gA = ('i', idx, 0); ks = ('v', n, 0); V = ('V', n, idx, 0); Skk = ('S', n, n)
    WA = ('W', 'A0', n); WB = ('W', 'B0', n); X1 = ('X1',); Dd = ('D',); XE = ('XE',); Qk = ('Q', n)
    if kind == 'bare':
        o = [(Fraction(2), [gA], [WA, X1], []), (Fraction(-1), [gA], [WA, X1, Dd], []),
             (Fraction(-2), [ks], [V, WA, X1], [Qk]), (Fraction(1), [ks], [V, WA, X1, Dd], [Qk]),
             (Fraction(2), [gA], [WB, X1], []), (Fraction(-2), [ks], [V, WB, X1], [Qk]),
             (Fraction(1, 2), [gA], [Skk, WB, X1, Dd], []), (Fraction(-1), [gA], [Skk, WB, X1], []),
             (Fraction(-1, 2), [ks], [V, WB, X1, Dd], []), (Fraction(1), [ks], [V, WB, X1], []),
             (Fraction(-1), [gA, ks], [WB], []), (Fraction(1), [], [V, WB], [])]
    else:   # minus pole part
        o = [(Fraction(-1, 3), [gA], [Skk, XE], []), (Fraction(1, 3), [ks], [V, XE], []),
             (Fraction(1), [gA, ks], [XE], []), (Fraction(-1), [], [V, XE], [])]
    return {'const': (Fraction(0), Fraction(1)), 'opts': {'0': o}, 'kind': 'X'}

def photon_moms(r):
    if r == 3:
        return {1: {'k1': 1}, 2: {'k2': 1}, 3: {'q': 1, 'k1': -1, 'k2': -1}}
    if r == 1:
        return {1: {'q': 1, 'k1': -1, 'k2': -1}, 2: {'k1': 1}, 3: {'k2': 1}}
    raise ValueError

def addm(*ds):
    out = defaultdict(int)
    for d in ds:
        for k, v in d.items():
            out[k] += v
    return {k: v for k, v in out.items() if v}

def neg(d):
    return {k: -v for k, v in d.items()}

def build(j, perm, place, kind):
    r = 3 if j != 3 else 1
    P = photon_moms(r)
    assert 'q' not in P[j]
    # B chain: X_B = S(p0) V1 S(p1) V2 S(p2) V3 S(p3), p3=lB, p_{i-1}=p_i+K_i
    Ks = [{'q': 1} if v == 'ext' else neg(P[v]) for v in perm]
    p3 = {'lB': 1}; p2 = addm(p3, Ks[2]); p1 = addm(p2, Ks[1]); p0 = addm(p1, Ks[0])
    B = []
    for mom, v in zip([p0, p1, p2], perm):
        B.append(amp.tau_prop(M, mom))
        B.append(amp.qed_vertex('mu', 1) if v == 'ext' else amp.qed_vertex('a%d' % v, 0))
    B.append(amp.tau_prop(M, p3))
    X = x_element(neg(P[j]), 'a%d' % j, kind)
    G = gen.g5_vertex()
    tr = ([X, G] if place == 'XG' else [G, X]) + B
    ph = [amp.photon_prop(M, P[i]) for i in (1, 2, 3)]
    K1 = P[1]; K12 = addm(P[1], P[2])
    def ep(K):
        d0 = {a: b for a, b in K.items() if a != 'q'}
        return gen.e_prop_q(M, d0, K.get('q', 0))
    el = [amp.qed_vertex('a3'), ep(K12), amp.qed_vertex('a2'), ep(K1), amp.qed_vertex('a1')]
    const = (Fraction(1), Fraction(0))   # (-1 loop) * (i C_SP) * (i from Gamma = i V)
    return {'traces': [tr], 'photons': ph, 'eline': el, 'const': const}

def configs():
    out = []
    for j in (1, 2, 3):
        others = ['ext'] + [x for x in (1, 2, 3) if x != j]
        for perm in itertools.permutations(others):
            for place in ('XG', 'GX'):
                for kind in ('bare', 'ct'):
                    out.append((j, perm, place, kind))
    return out

def work(args):
    n, (j, perm, place, kind) = args
    t0 = time.time()
    diag = build(j, perm, place, kind)
    raw = gen.run(diag)
    acc = {pj: fam.Accum() for pj in raw}
    cache = {}
    fams = [F4a] if kind == 'bare' else [F3B]
    for pj, d in raw.items():
        for mono, c in d.items():
            fam.process_mono(fams + [F3B] if kind == 'bare' else fams, mono, c, M.comp, ['lB'], acc[pj], cache)
    res = {pj: {'%s|%s' % (k[0], ','.join(map(str, k[1]))): v for k, v in fam.finalize_wl(a).items()}
           for pj, a in acc.items()}
    return n, (j, perm, place, kind), res, time.time() - t0

if __name__ == '__main__':
    cf = configs()
    which = range(len(cf)) if len(sys.argv) < 2 or sys.argv[1] == 'all' else [int(x) for x in sys.argv[1].split(',')]
    nproc = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    os.makedirs('results/four13', exist_ok=True)
    tasks = [(n, cf[n]) for n in which if not os.path.exists('results/four13/c%03d.json' % n)]  # skip existing
    it = Pool(nproc).imap_unordered(work, tasks) if nproc > 1 else map(work, tasks)
    for n, c, res, dt in it:
        json.dump({'config': [c[0], list(c[1]), c[2], c[3]], 'proj': res, 'sec': dt},
                  open('results/four13/c%03d.json' % n, 'w'))
        print('config', n, c, 'time %.1f' % dt, {pj: len(v) for pj, v in res.items()}, flush=True)
