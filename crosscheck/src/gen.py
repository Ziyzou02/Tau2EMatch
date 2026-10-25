"""
General diagram generator / projector (three- and four-loop), conventions in ../conventions.md.

Diagram = dict(
   traces = [ [elements...], ... ]      closed tau loops (matrix order); each may contain one G5 slot
   photons = [elements]                 photon propagators (no slots)
   eline = [elements]                   electron string, matrix order V3 S V2 S V1
   const = (re, im)                     extra constant (loop signs, operator vertex i C_SP, ...)
   fams = [postproc.Family, ...]        candidate canonical families
)
Element options: dict order -> list of (coef, slots, scal, den); orders '0','q' (tau/photon) and
'0','m','p','q','qm','qp' (electron propagators).  Special monomial factors:
  ('W', name, mom)  weight (one-loop subloop function), mapped by postproc to extra propagators
  ('X1',) one power of 1/(D-1);  ('XE',) one power of 1/eps = -2/(D-4)
Output: per projection, dict index -> {(n, e1, eE): {'re': poly, 'im': poly}} plus loop count per family.
"""
import sys, os, itertools, time
from fractions import Fraction
from collections import defaultdict
sys.path.insert(0, os.path.dirname(__file__))
import dirac as dr
import amp
import fastpmul   # validated against amp.pmul_skel (logs/testfast.log)
_FAST = os.environ.get('GEN_SLOW_PMUL', '') == ''
import postproc as pp
import sympy as sp

dr.set_barred(amp.BARRED_IDX)
G5 = amp.G5

def e_prop_q(M, K, cq):
    """electron propagator i(K+p+cq q + m)/((K+p+cq q)^2-m^2), p^2=m^2; K q-free; first order in q and in {p,m}"""
    n0 = M.name(K)
    c = Fraction(cq)
    o = {'0': [(Fraction(1), [('v', n0, 0)], [], [('Q', n0)])],
         'm': [(Fraction(1), [], [], [('Q', n0)])],
         'p': [(Fraction(1), [('i', 'rho', 1)], [], [('Q', n0)]),
               (Fraction(-2), [('v', n0, 0)], [('V', n0, 'rho', 1)], [('Q', n0), ('Q', n0)])]}
    if cq:
        o['q'] = [(c, [('i', 'nu', 1)], [], [('Q', n0)]),
                  (-2 * c, [('v', n0, 0)], [('V', n0, 'nu', 1)], [('Q', n0)] * 2)]
        o['qm'] = [(-2 * c, [], [('V', n0, 'nu', 1)], [('Q', n0)] * 2)]
        o['qp'] = [(-2 * c, [('i', 'rho', 1)], [('V', n0, 'nu', 1)], [('Q', n0)] * 2),
                   (-2 * c, [('i', 'nu', 1)], [('V', n0, 'rho', 1)], [('Q', n0)] * 2),
                   (-2 * c, [('v', n0, 0)], [amp.gsort('nu', 'rho')], [('Q', n0)] * 2),
                   (8 * c, [('v', n0, 0)], [('V', n0, 'nu', 1), ('V', n0, 'rho', 1)], [('Q', n0)] * 3)]
    return {'const': (Fraction(0), Fraction(1)), 'opts': o, 'kind': 'eprop'}

def g5_vertex():
    """the i gamma5 of the four-fermion operator (constant i)"""
    return {'const': (Fraction(0), Fraction(1)), 'opts': {'0': [(Fraction(1), [G5], [], [])]}, 'kind': 'g5'}

def unit_vertex():
    return {'const': (Fraction(1), Fraction(0)), 'opts': {'0': [(Fraction(1), [], [], [])]}, 'kind': 'unit'}

def expand_list(elems, orders):
    lists = []
    for e, o in zip(elems, orders):
        if o not in e['opts'] or not e['opts'][o]:
            return []
        lists.append(e['opts'][o])
    out = []
    for combo in itertools.product(*lists):
        c = Fraction(1); sl = []; sc = []; dn = []
        for (cc, s, x, d) in combo:
            c *= cc; sl += s; sc += x; dn += d
        if c:
            out.append((c, sl, sc, dn))
    return out

def trace_sum(elems, orders):
    """sum over option products of the trace, one trace per distinct slot pattern; returns (poly, n_g5)"""
    ex = expand_list(elems, orders)
    groups = defaultdict(list)
    ng5 = None
    for (c, sl, sc, dn) in ex:
        k = sl.count(G5)
        if ng5 is None:
            ng5 = k
        assert k == ng5 and k <= 1
        groups[tuple(sl)].append((c, sc, dn))
    acc = defaultdict(int)
    for sl, items in groups.items():
        sl = list(sl)
        S = defaultdict(int)
        for (c, sc, dn) in items:
            for m, v in dr.contract(list(sc) + list(dn), 1).items():
                S[m] += c * v
        S = {k_: v for k_, v in S.items() if v}
        if not S:
            continue
        if G5 in sl:
            j = sl.index(G5)
            T = dr.trace_g5(sl[j + 1:] + sl[:j])
        else:
            T = dr.trace_nog5(sl)
        for k_, v in amp.pmul_skel(T, S).items():
            acc[k_] += v
    return {k_: v for k_, v in acc.items() if v}, (ng5 or 0)

def factor_sum(elems, orders):
    ex = expand_list(elems, orders)
    acc = defaultdict(int)
    for (c, sl, sc, dn) in ex:
        assert not sl
        for mm, vv in dr.contract(list(sc) + list(dn), 1).items():
            acc[mm] += vv * c
    return {k_: v for k_, v in acc.items() if v}

def tau_side(diag, qpos):
    """qpos: None or (block, index) where block in ('t', ti) or ('ph',).  returns (poly, ng5)"""
    polys = []; ng5 = 0
    for ti, tr in enumerate(diag['traces']):
        orders = ['0'] * len(tr)
        if qpos is not None and qpos[0] == ('t', ti):
            orders[qpos[1]] = 'q'
        p, k = trace_sum(tr, orders)
        if not p:
            return {}, 0
        polys.append(p); ng5 += k
    ph = diag['photons']
    orders = ['0'] * len(ph)
    if qpos is not None and qpos[0] == ('ph',):
        orders[qpos[1]] = 'q'
    fp = factor_sum(ph, orders)
    if not fp:
        return {}, 0
    res = fp
    for p in polys:
        res = amp.pmul_skel(res, p)
    return res, ng5

def e_side(diag, qe, mpe, mp, dslots):
    """electron trace with dual slots appended. qe: index of e-element with q (or None); mpe: index with m/p"""
    el = diag['eline']
    orders = ['0'] * len(el)
    if qe is not None and qe == mpe:
        orders[mpe] = 'q' + mp
    else:
        orders[mpe] = mp
        if qe is not None:
            orders[qe] = 'q'
    ex = expand_list(el, orders)
    groups = defaultdict(list)
    for (c, sl, sc, dn) in ex:
        groups[tuple(sl)].append((c, sc, dn))
    acc = defaultdict(int)
    for sl, items in groups.items():
        S = defaultdict(int)
        for (c, sc, dn) in items:
            for m, v in dr.contract(list(sc) + list(dn), 1).items():
                S[m] += c * v
        S = {k_: v for k_, v in S.items() if v}
        if not S:
            continue
        T = dr.trace_nog5(list(sl) + dslots)
        for k_, v in amp.pmul_split(T, S).items():
            acc[k_] += v
    return {k_: v for k_, v in acc.items() if v}

def run(diag, projections=None, verbose=False):
    """returns dict proj -> dict mono -> (re, im) Fractions (before family mapping)"""
    if projections is None:
        projections = amp.MDUALS + amp.PDUALS
    t0 = time.time()
    const = diag['const']
    for tr in diag['traces']:
        const = amp.gmul(const, amp.const_of(tr))
    const = amp.gmul(const, amp.const_of(diag['photons']))
    const = amp.gmul(const, amp.const_of(diag['eline']))
    el = diag['eline']
    eprops = [k for k, e in enumerate(el) if e['kind'] == 'eprop']
    qe_list = [k for k in eprops if 'q' in el[k]['opts']]
    # tau-side q positions
    qpos_list = []
    for ti, tr in enumerate(diag['traces']):
        for k, e in enumerate(tr):
            if 'q' in e['opts'] and e['opts']['q']:
                qpos_list.append((('t', ti), k))
    for k, e in enumerate(diag['photons']):
        if 'q' in e['opts']:
            qpos_list.append((('ph',), k))
    Tq = defaultdict(int); ng5q = None
    for qp in qpos_list:
        p, k = tau_side(diag, qp)
        if p:
            ng5q = k if ng5q is None else ng5q
            assert k == ng5q
            for kk, vv in p.items():
                Tq[kk] += vv
    Tq = {k_: v for k_, v in Tq.items() if v}
    T0, ng50 = tau_side(diag, None) if qe_list else ({}, 0)
    out = {pj: defaultdict(lambda: (Fraction(0), Fraction(0))) for pj in projections}
    for pj in projections:
        pref, dslots, dextra = amp.DUALS[pj]
        mp = 'm' if pj in amp.MDUALS else 'p'
        for (T, ng5, qside) in ((Tq, ng5q, 'tau'), (T0, ng50, 'e')):
            if not T:
                continue
            Tp = amp.contract_with_skel(T, dextra)
            cpre = amp.gmul(const, pref)
            for _ in range(ng5 or 0):
                cpre = amp.gmul(cpre, (Fraction(0), Fraction(-1, 6)))
            Esum = defaultdict(int)
            for mpe in eprops:
                qes = [None] if qside == 'tau' else qe_list
                for qe in qes:
                    E = e_side(diag, qe, mpe, mp, dslots)
                    for k_, v in E.items():
                        Esum[k_] += v
            Esum = {k_: v for k_, v in Esum.items() if v}
            if not Esum:
                continue
            R = fastpmul.pmul_skel_fast(Tp, Esum) if _FAST else amp.pmul_skel(Tp, Esum)
            for mono, v in R.items():
                o = out[pj][mono]
                vv = Fraction(v)
                out[pj][mono] = (o[0] + cpre[0] * vv, o[1] + cpre[1] * vv)
    if verbose:
        print('  run %.1fs' % (time.time() - t0), flush=True)
    return {pj: {k: v for k, v in d.items() if v[0] or v[1]} for pj, d in out.items()}
