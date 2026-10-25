"""
Reduced two-loop diagrams with the CT2 vertex  -K Rbar(gamma2) = -sum_{n,h} K[s_{n,h}] Btilde_{n,h}
inserted (1+3 and 2+2-ST sectors).  Family F2 = {lB^2-1, (lB+k)^2-1, k^2}, closed-form Gamma functions.
Couplings factored out as in four13/four22; global loop factor (i/16pi^2)^4 (two loops of gamma2 + two here).
Integrals normalised e^{2 gamma eps} J2; the CT2 coefficients already contain e^{2 gamma eps} of gamma2.
"""
import sys, os, json, itertools, time, pickle
from fractions import Fraction
from collections import defaultdict
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(__file__))
import dirac as dr
import amp, gen, fam, ct2
import sympy as sp

EXTRA_BAR = {'yy1', 'yy2', 'yy3'}
dr.set_barred(dr.BARRED | amp.BARRED_IDX | EXTRA_BAR)
M = amp.Mom(['lB', 'k', 'q'])
F, T = False, True
F2 = fam.CFam('F2', ['lB', 'k'], [({'lB': 1}, T), ({'lB': 1, 'k': 1}, T), ({'k': 1}, F)], [], ['lB'])

def addm(*ds):
    out = defaultdict(int)
    for d in ds:
        for k, v in d.items():
            out[k] += v
    return {k: v for k, v in out.items() if v}

def neg(d):
    return {k: -v for k, v in d.items()}

def to_frac(x):
    x = sp.nsimplify(x)
    re_, im_ = sp.re(x), sp.im(x)
    return (Fraction(int(sp.fraction(re_)[0]), int(sp.fraction(re_)[1])),
            Fraction(int(sp.fraction(im_)[0]), int(sp.fraction(im_)[1])))

def ct_elements(nh, Kcoef_by_pole):
    """tau and e elements of -sum_p K_p eps^p Btilde_{n,h}; returns (tau_elem, e_elem) or None"""
    n, h = nh
    hat = ['zz%d' % i for i in range(1, h + 1)]; bar = ['yy%d' % i for i in range(1, n - h + 1)]
    opts = []
    for p, kc in Kcoef_by_pole.items():
        if kc == 0 or p > 0:
            continue
        cfr = to_frac(-kc)   # minus: counterterm
        for c, sl in ct2.basis_tau(n, h, hat, bar):
            # complex coefficient: put real/imag into two options with an 'I' marker handled via const
            opts.append((cfr, c, [amp.G5] + sl, [('XE',)] * (-p)))
    return opts, ct2.basis_e(hat, bar)

def build_13(j, perm, side, nh, opts, eslots):
    P = {}
    c_ph = [v for v in perm if v != 'ext' and v != (perm[0] if side == 'V1' else perm[2])][0]
    b = perm[0] if side == 'V1' else perm[2]
    kc = {'k': 1}
    rem = list(perm[1:]) if side == 'V1' else list(perm[:2])
    Ks = [{'q': 1} if v == 'ext' else neg(kc) for v in rem]
    p_last = {'lB': 1}; p_mid = addm(p_last, Ks[1]); p_first = addm(p_mid, Ks[0])
    els = [amp.tau_prop(M, p_first)]
    els.append(amp.qed_vertex('mu', 1) if rem[0] == 'ext' else amp.qed_vertex('a%d' % rem[0], 0))
    els.append(amp.tau_prop(M, p_mid))
    els.append(amp.qed_vertex('mu', 1) if rem[1] == 'ext' else amp.qed_vertex('a%d' % rem[1], 0))
    els.append(amp.tau_prop(M, p_last))
    return els, c_ph, b

def diag_with_ct(tau_rest, c_ph, merged, opts_cplx, eslots):
    """opts_cplx: list of (complex Fraction pair, real coef, slots, scal).  Splits real and imaginary
    parts into two diagrams to keep element coefficients real."""
    kc = {'k': 1}
    out = []
    for part in (0, 1):
        o = []
        for (cfr, c, sl, sc) in opts_cplx:
            w = cfr[part]
            if w:
                o.append((w * c, sl, sc, []))
        if not o:
            continue
        cte = {'const': (Fraction(1), Fraction(0)) if part == 0 else (Fraction(0), Fraction(1)),
               'opts': {'0': o}, 'kind': 'ct'}
        ee = {'const': (Fraction(1), Fraction(0)), 'opts': {'0': [(Fraction(1), list(eslots), [], [])]}, 'kind': 'cte'}
        tr = [cte] + tau_rest
        if c_ph == 3:     # merged (1,2): V3 S(p+q-kc) CT
            el = [amp.qed_vertex('a3'), gen.e_prop_q(M, neg(kc), 1), ee]
        else:             # merged (2,3): CT S(p+kc) V1
            el = [ee, gen.e_prop_q(M, kc, 0), amp.qed_vertex('a1')]
        ph = [amp.photon_prop(M, kc)]
        const = (Fraction(1), Fraction(0))     # (-1 loop) (i C_SP) (i Gamma=iV)
        out.append({'traces': [tr], 'photons': ph, 'eline': el, 'const': const})
    return out

def configs13():
    out = []
    for j in (1, 2, 3):
        others = ['ext'] + [x for x in (1, 2, 3) if x != j]
        for perm in itertools.permutations(others):
            for side in ('V1', 'V3'):
                b = perm[0] if side == 'V1' else perm[2]
                if b == 'ext' or abs(j - b) != 1:
                    continue
                out.append(('13', j, perm, side, b))
    return out

def configs22():
    out = []
    for (a, b) in ((1, 2), (2, 3)):
        c = ({1, 2, 3} - {a, b}).pop()
        for oB in itertools.permutations([c, 'ext']):
            out.append(('22', a, b, oB, c))
    return out

def chain_B(oB):
    kc = {'k': 1}
    Ks = [{'q': 1} if v == 'ext' else neg(kc) for v in oB]
    p2 = {'lB': 1}; p1 = addm(p2, Ks[1]); p0 = addm(p1, Ks[0])
    els = [amp.tau_prop(M, p0),
           amp.qed_vertex('mu', 1) if oB[0] == 'ext' else amp.qed_vertex('a%d' % oB[0], 0),
           amp.tau_prop(M, p1),
           amp.qed_vertex('mu', 1) if oB[1] == 'ext' else amp.qed_vertex('a%d' % oB[1], 0),
           amp.tau_prop(M, p2)]
    return els

def work(args):
    cfg, ctdata = args
    t0 = time.time()
    res_all = {}
    for nh, kpoles in ctdata.items():
        opts, eslots = ct_elements(nh, kpoles)
        if not opts:
            continue
        if cfg[0] == '13':
            _, j, perm, side, b = cfg
            tau_rest, c_ph, bb = build_13(j, perm, side, nh, opts, eslots)
        else:
            _, a, b, oB, c_ph = cfg
            tau_rest = chain_B(oB)
        diags = diag_with_ct(tau_rest, c_ph, None, opts, eslots)
        for dg in diags:
            raw = gen.run(dg)
            acc = {pj: fam.Accum() for pj in raw}
            cache = {}
            for pj, d in raw.items():
                for mono, cc in d.items():
                    fam.process_mono([F2], mono, cc, M.comp, ['lB'], acc[pj], cache)
            for pj, a_ in acc.items():
                for k_, v in fam.finalize(a_).items():
                    key = (pj, '%s|%s' % (k_[0], ','.join(map(str, k_[1]))))
                    res_all[key] = res_all.get(key, 0) + v
    out = {}
    for (pj, ik), v in res_all.items():
        v = sp.factor(sp.together(v))
        if v != 0:
            out.setdefault(pj, {})[ik] = str(v)
    return cfg, out, time.time() - t0

if __name__ == '__main__':
    ctfile = sys.argv[1]      # pickle of {cfg-key: {nh: {pole: coef}}}
    nproc = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    ctd = pickle.load(open(ctfile, 'rb'))
    tasks = [(cfg, ctd[cfg[0:2] + cfg[2:]] if cfg in ctd else None) for cfg in ctd]
    tasks = [(cfg, data) for cfg, data in ctd.items()]
    os.makedirs('results/ct2red', exist_ok=True)
    it = Pool(nproc).imap_unordered(work, tasks) if nproc > 1 else map(work, tasks)
    for cfg, out, dt in it:
        nm = '_'.join(str(x) for x in cfg).replace("'", '').replace(' ', '').replace('(', '').replace(')', '').replace(',', '-')
        json.dump({'config': [str(x) for x in cfg], 'proj': out, 'sec': dt}, open('results/ct2red/%s.json' % nm, 'w'))
        print('ct2red', cfg, 'time %.1f' % dt, {pj: len(v) for pj, v in out.items()}, flush=True)
