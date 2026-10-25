"""
Three-loop transfer d_tau -> d_e (benchmark, step 1).
Generates all diagrams (electron ordering fixed, x6 by photon relabelling), expands to linear
order in q and first order in {m, p}, projects with the duals of amp.py and writes the scalar
integrand in the canonical family
   F3 = { l^2-M^2, (l+k1)^2-M^2, (l+k1+k2)^2-M^2, k1^2, k2^2, (k1+k2)^2 }  (Minkowski, M=1).
Output: results/transfer3_integrals.json  {projection: {"n1,..,n6": "coef(D)"}}
Couplings factored out: d_tau e^6 Qt^3 Qe^3 (and m for the d_e coefficient).
"""
import sys, os, json, itertools, time, pickle
from fractions import Fraction
from collections import defaultdict
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(__file__))
import dirac as dr
import amp
import weingarten as wg
import sympy as sp
Dsym = amp.Dsym

dr.set_barred(amp.BARRED_IDX)
M = amp.Mom(['l', 'k1', 'k2', 'q'])
KV = {1: {'k1': 1}, 2: {'k2': 1}, 3: {'q': 1, 'k1': -1, 'k2': -1}}   # photon momenta out of tau loop

def neg(d):
    return {k: -v for k, v in d.items()}

def addm(*ds):
    out = defaultdict(int)
    for d in ds:
        for k, v in d.items():
            out[k] += v
    return {k: v for k, v in out.items() if v}

def tau_loop(vertices):
    """vertices: list of 4 tuples ('qed', photon j | 'ext') or ('dip', 'ext' | j) in matrix order V1..V4.
    returns list of elements [V1,S(l1),V2,S(l2),V3,S(l3),V4,S(l4)]"""
    Ks = []
    for kind, ph in vertices:
        Ks.append({'q': 1} if ph == 'ext' else neg(KV[ph]))
    l4 = {'l': 1}
    l3 = addm(l4, Ks[3]); l2 = addm(l3, Ks[2]); l1 = addm(l2, Ks[1])
    moms = [l1, l2, l3, l4]
    els = []
    for n, (kind, ph) in enumerate(vertices):
        idx = 'mu' if ph == 'ext' else 'a%d' % ph
        if kind == 'qed':
            els.append(amp.qed_vertex(idx, 1 if ph == 'ext' else 0))
        else:
            els.append(amp.dipole_vertex(M, idx, Ks[n]))
        els.append(amp.tau_prop(M, moms[n]))
    return els

def electron_line():
    # matrix order: V3 S(p+k12) V2 S(p+k1) V1
    return [amp.qed_vertex('a3'), amp.e_prop(M, {'k1': 1, 'k2': 1}), amp.qed_vertex('a2'),
            amp.e_prop(M, {'k1': 1}), amp.qed_vertex('a1')]

def photons():
    return [amp.photon_prop(M, KV[j]) for j in (1, 2, 3)]

def diagrams():
    out = []
    for perm in itertools.permutations([1, 2, 3]):
        out.append(('i', perm, [('dip', 'ext')] + [('qed', j) for j in perm]))
    for j in (1, 2, 3):
        others = ['ext'] + [x for x in (1, 2, 3) if x != j]
        for perm in itertools.permutations(others):
            out.append(('ii', (j,) + perm, [('dip', j)] + [('qed', x) for x in perm]))
    return out

# ------------------------------------------------------------------ family mapping
CANON_T = [{'l': 1}, {'l': 1, 'k1': 1}, {'l': 1, 'k1': 1, 'k2': 1}]
CANON_Q = [{'k1': 1}, {'k2': 1}, {'k1': 1, 'k2': 1}]

def lin(d, sub):
    out = defaultdict(int)
    for b, c in d.items():
        for bb, cc in sub[b].items():
            out[bb] += c * cc
    return {k: v for k, v in out.items() if v}

def same_up_to_sign(a, b):
    return a == b or a == neg(b)

KMAPS = []
_k3 = {'k1': -1, 'k2': -1}
for x, y in itertools.permutations([{'k1': 1}, {'k2': 1}, _k3], 2):
    for s in (1, -1):
        KMAPS.append({'k1': {k: s * v for k, v in x.items()}, 'k2': {k: s * v for k, v in y.items()}})

def find_map(tmoms, qmoms):
    for km in KMAPS:
        for sl in (1, -1):
            cands = [{}]
            for t in tmoms:
                for ct in CANON_T:
                    # l -> sl*l + c ; want image of t equal +-ct
                    tk = {k: v for k, v in t.items() if k != 'l'}
                    timg = lin(tk, km)
                    # sl*l*t_l + c + timg = ct  -> c = ct - sl*t_l*l - timg (must have no l)
                    tl = t.get('l', 0)
                    c = addm(ct, neg(timg))
                    c = {k: v for k, v in c.items()}
                    c['l'] = c.get('l', 0) - sl * tl
                    if c['l'] == 0:
                        c.pop('l'); cands.append(c)
            for c in cands:
                sub = {'l': addm({'l': sl}, c), 'k1': km['k1'], 'k2': km['k2']}
                ok = True
                for t in tmoms:
                    im = lin(t, sub)
                    if not any(same_up_to_sign(im, ct) for ct in CANON_T):
                        ok = False; break
                if not ok:
                    continue
                for qq in qmoms:
                    im = lin(qq, sub)
                    if not any(same_up_to_sign(im, cq) for cq in CANON_Q):
                        ok = False; break
                if ok:
                    return sub
    raise RuntimeError('no map for %s %s' % (tmoms, qmoms))

BAS = ['l', 'k1', 'k2']
def sp_key(a, b):
    return tuple(sorted((a, b), key=BAS.index))

def expand_sp(da, db):
    out = defaultdict(int)
    for a, ca in da.items():
        for b, cb in db.items():
            out[sp_key(a, b)] += ca * cb
    return out

# canonical propagators: S(basic,basic) in terms of D1..D6 (M=1)
#  D1=l^2-1, D2=(l+k1)^2-1, D3=(l+k1+k2)^2-1, D4=k1^2, D5=k2^2, D6=(k1+k2)^2
def sp_in_props():
    z = sp.symbols('z1:7')
    rules = {('l', 'l'): z[0] + 1, ('k1', 'k1'): z[3], ('k2', 'k2'): z[4],
             ('l', 'k1'): (z[1] - z[0] - z[3]) / 2, ('k1', 'k2'): (z[5] - z[3] - z[4]) / 2,
             ('l', 'k2'): (z[2] - z[1] - z[5] + z[3]) / 2}
    return z, rules
Z, SPR = sp_in_props()

def den_index(mname, kind, sub):
    d = lin(M.comp[mname], sub)
    lst = CANON_T if kind == 'T' else CANON_Q
    for n, c in enumerate(lst):
        if same_up_to_sign(d, c):
            return n if kind == 'T' else n + 3
    raise RuntimeError('den not in family')

def process_monomial(mono, coef, acc):
    """mono: tuple of factors (S,B,D,T,Q); add integrals to acc (dict index-tuple -> sympy coef)"""
    tm = [f[1] for f in mono if f[0] == 'T']
    qm = [f[1] for f in mono if f[0] == 'Q']
    sub = find_map([M.comp[t] for t in set(tm)], [M.comp[q] for q in set(qm)])
    nden = [0] * 6
    for f in mono:
        if f[0] in ('T', 'Q'):
            nden[den_index(f[1], f[0], sub)] += 1
    dpow = sum(1 for f in mono if f[0] == 'D')
    # numerator: S and B factors in basic vectors
    Sterms = [defaultdict(int, {(): 1})]
    num = defaultdict(int); num[((), ())] = 1   # (S-pairs, B-pairs) -> int
    for f in mono:
        if f[0] in ('S', 'B'):
            e = expand_sp(lin(M.comp[f[1]], sub) if f[1] in M.comp else {f[1]: 1},
                          lin(M.comp[f[2]], sub) if f[2] in M.comp else {f[2]: 1})
            new = defaultdict(int)
            for (sk, bk), v in num.items():
                for pr, cc in e.items():
                    if cc == 0:
                        continue
                    if f[0] == 'S':
                        new[(tuple(sorted(sk + (pr,))), bk)] += v * cc
                    else:
                        new[(sk, tuple(sorted(bk + (pr,))))] += v * cc
            num = new
    base = sp.Integer(coef) * Dsym ** dpow
    for (sk, bk), v in num.items():
        if v == 0:
            continue
        for (kc, spairs) in wg.average_bars(list(bk)):
            allp = list(sk) + [tuple(sorted(p, key=BAS.index)) for p in spairs]
            expr = sp.Integer(1)
            for pr in allp:
                expr *= SPR[sp_key(*pr)]
            expr = sp.expand(expr)
            pol = sp.Poly(expr, *Z)
            for monom, cz in pol.terms():
                idx = tuple(nden[i] - monom[i] for i in range(6))
                acc[idx] += base * v * kc * cz

# ------------------------------------------------------------------ main computation per diagram
def run_diagram(args):
    ndiag, (case, lab, verts) = args
    t0 = time.time()
    tau = tau_loop(verts)
    ph = photons()
    el = electron_line()
    # constants: loop sign (-1), Gamma = i V
    const = amp.gmul(amp.const_of(tau + ph + el), (Fraction(-1), Fraction(0)))
    const = amp.gmul(const, (Fraction(0), Fraction(1)))
    # tau-side q-choices: one element among tau+photons carries 'q'
    tside = tau + ph
    results = {}
    # electron choices: one e-prop carries 'm' or 'p'
    eprops = [k for k, e in enumerate(el) if e['kind'] == 'eprop']
    Echoice = {}
    for k in eprops:
        for o in ('m', 'p'):
            oc = ['0'] * len(el); oc[k] = o
            Echoice[(k, o)] = amp.expand_chain(el, oc)
    raw = {pj: defaultdict(lambda: (Fraction(0), Fraction(0))) for pj in amp.MDUALS + amp.PDUALS}
    nterms = 0
    for qk, e in enumerate(tside):
        if 'q' not in e['opts']:
            continue
        oc = ['0'] * len(tside); oc[qk] = 'q'
        chain = amp.expand_chain(tside, oc)
        if not chain:
            continue
        # tau trace sum over options; photon scalars/dens included
        Ttot = defaultdict(int)
        ntau = len(tau)
        for (c, sl, sc, dn) in chain:
            # slots only from tau elements (photons have no slots)
            p = amp.tau_trace_poly(sl, sc, dn, 1)
            for kk, vv in p.items():
                Ttot[kk] += vv * c   # c is Fraction
        Ttot = {k_: v for k_, v in Ttot.items() if v}
        for pj in amp.MDUALS + amp.PDUALS:
            pref, dslots, dextra = amp.DUALS[pj]
            Tp = amp.contract_with(Ttot, dextra)
            orders = ('m',) if pj in amp.MDUALS else ('p',)
            for (k, o), echain in Echoice.items():
                if o not in orders:
                    continue
                Esum = defaultdict(int)
                for (c, sl, sc, dn) in echain:
                    p = amp.poly_trace_nog5(sl + dslots, sc, dn, 1)
                    for kk, vv in p.items():
                        Esum[kk] += vv * c
                Esum = {k_: v for k_, v in Esum.items() if v}
                R = amp.pmul_split(Tp, Esum)
                # overall complex prefactor: const * dual pref * (-(i/6)) from g5 trace
                cpre = amp.gmul(amp.gmul(const, pref), (Fraction(0), Fraction(-1, 6)))
                for mono, v in R.items():
                    nterms += 1
                    old = raw[pj][mono]
                    vv = Fraction(v)
                    raw[pj][mono] = (old[0] + cpre[0] * vv, old[1] + cpre[1] * vv)
    t1 = time.time()
    acc = {pj: defaultdict(lambda: sp.Integer(0)) for pj in raw}
    cache = {}
    nmono = 0
    for pj, d in raw.items():
        for mono, (re_, im_) in d.items():
            if re_ == 0 and im_ == 0:
                continue
            nmono += 1
            if mono not in cache:
                tmp = defaultdict(lambda: sp.Integer(0))
                process_monomial(mono, 1, tmp)
                cache[mono] = tmp
            cc = sp.Rational(re_.numerator, re_.denominator) + sp.I * sp.Rational(im_.numerator, im_.denominator)
            for idx, cz in cache[mono].items():
                acc[pj][idx] += cc * cz
    out = {}
    for pj, d in acc.items():
        out[pj] = {}
        for k, v in d.items():
            v = sp.factor(sp.together(sp.expand(v)))
            if v != 0:
                out[pj][','.join(map(str, k))] = str(v)
    print('  monomials', nmono, 'distinct', len(cache), 'post %.1fs' % (time.time() - t1), flush=True)
    return ndiag, case, lab, out, nterms, time.time() - t0

if __name__ == '__main__':
    dg = diagrams()
    which = list(range(len(dg))) if len(sys.argv) < 2 else [int(x) for x in sys.argv[1].split(',')]
    nproc = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    tasks = [(n, dg[n]) for n in which]
    os.makedirs('results/transfer3', exist_ok=True)
    if nproc > 1:
        with Pool(nproc) as pool:
            for res in pool.imap_unordered(run_diagram, tasks):
                n, case, lab, out, nt, dt = res
                json.dump({'case': case, 'label': list(lab), 'proj': out, 'nterms': nt, 'sec': dt},
                          open('results/transfer3/diag%02d.json' % n, 'w'))
                print('diag', n, case, lab, 'terms', nt, 'time %.1f' % dt, flush=True)
    else:
        for t in tasks:
            n, case, lab, out, nt, dt = run_diagram(t)
            json.dump({'case': case, 'label': list(lab), 'proj': out, 'nterms': nt, 'sec': dt},
                      open('results/transfer3/diag%02d.json' % n, 'w'))
            print('diag', n, case, lab, 'terms', nt, 'time %.1f' % dt, flush=True)
