"""
K-term of the O_eD sector:  Y_P = p21 + sum_x z_{Px} r_x, where z_{Px} are the evanescent pieces of the one-loop MS0
counterterm of O_eD and r_x their (finite) one-loop physical d_e.  Computed as
   Kterm = R[ phys1(Pole_P) ] - z_v R[ phys1(O_eD) ]   (eps^0),
Pole_P = one-loop 1PI pole operator of O_eD (2-, 3-, 4-point vertices; exact massive electron propagators so that it
is the gauge-invariant MS counterterm), phys1 = one-loop on-shell d_e (1PI diagrams + external-leg insertions of
2-point vertices combined with the one-loop QED vertex), R = d_e / d_e(O_eD tree).  EOM-vanishing pieces and the
CP-odd mass piece have zero physical d_e and drop out automatically.
"""

# Shared algebra modules with an entry-specific cache directory.
import os as _cc_os
import sys as _cc_sys
from pathlib import Path as _CCPath
_cc_sys.path.append(str(_CCPath(__file__).resolve().parents[2] / "src"))
_cc_os.environ.setdefault("CROSSCHECK_CACHE_ROOT", str(_CCPath(__file__).resolve().parents[1] / "cache"))

import sys, os, time
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
import sympy as sp
import fl2, dirac as dr
import onshell1 as OS
from qed_blocks import qed, qed_ext, ph

G5 = fl2.G5

def oed(b, K, bflag=1):
    return fl2.Vtx([((Fr(-1), Fr(0)), [('i', b, bflag), ('vm', K, 1), G5], []),
                    ((Fr(1), Fr(0)), [G5], [('Vm', K, b, 1)])], name='OeD')

def PX(mom):
    return OS.PropX(mom, aux=1)

def pole_ops(opts):
    """CTElem opts (= -K) -> pole operator opts (+K), dropping the XE marker"""
    return [(fl2.cscale(c, Fr(-1)), sl, [f for f in fs if f != ('XE',)]) for (c, sl, fs) in opts]

def rename(opts, imap):
    out = []
    for (c, sl, fs) in opts:
        sl2 = [(s[0], imap.get(s[1], s[1]), s[2]) if s[0] == 'i' else s for s in sl]
        fs2 = []
        for f in fs:
            if f[0] == 'V':
                fs2.append(('V', f[1], imap.get(f[2], f[2]), f[3]))
            elif f[0] == 'G':
                a, b = imap.get(f[1], f[1]), imap.get(f[2], f[2])
                fs2.append(('G',) + tuple(sorted((a, b))) + (f[3],))
            else:
                fs2.append(f)
        out.append((c, sl2, fs2))
    return out

def compute_K():
    dr.set_barred(set())
    fl2.set_ext(set())
    hard = ('l',)
    K = {}
    phW = [ph('bO', 'bw', {'l': 1})]
    # 3-point (operator photon internal, external photon lam on the line)
    W1 = [oed('bO', {'l': 1}), PX({'kz': 1, 'ql': 1, 'l': -1}), qed_ext('lam', 0), PX({'kz': 1, 'l': -1}), qed('bw')]
    W2 = [qed('bw'), PX({'kz': 1, 'ql': 1, 'l': -1}), qed_ext('lam', 0), PX({'kz': 1, 'l': -1}), oed('bO', {'l': -1})]
    K['3'] = []
    for el in (W1, W2):
        K['3'] += pole_ops(fl2._k_single(el, phW, {}, hard, {'*': 1, 'tot': 1, 'omega': 1}, True).opts)
    # 3-point with the external photon at the operator, photon across (expected: no pole)
    X = [qed('xb'), PX({'kz': 1, 'ql': 1, 'l': -1}), oed('lam', {'ql': 1}, 1), PX({'kz': 1, 'l': -1}), qed('xa')]
    K['X'] = pole_ops(fl2._k_single(X, [ph('xa', 'xb', {'l': 1})], {}, hard, {'*': 1, 'tot': 1, 'omega': 0}, True).opts)
    # 2-point
    S1 = [oed('bO', {'l': 1}), PX({'kz': 1, 'l': -1}), qed('bw')]
    S2 = [qed('bw'), PX({'kz': 1, 'l': -1}), oed('bO', {'l': -1})]
    K['2'] = []
    for el in (S1, S2):
        K['2'] += pole_ops(fl2._k_single(el, phW, {}, hard, {'*': 2, 'tot': 2, 'omega': 2}, True).opts)
    # 4-point: operator photon spanning two photon vertices x1 (lam1, ql1), x2 (lam2, ql2)
    K['4'] = []
    for order in (('O', 'x1', 'x2', 'y'), ('O', 'x2', 'x1', 'y'), ('y', 'x1', 'x2', 'O'), ('y', 'x2', 'x1', 'O')):
        if order[0] == 'O':
            kick = {'O': {'l': -1}, 'y': {'l': 1}, 'x1': {'ql1': 1}, 'x2': {'ql2': 1}}
        else:
            kick = {'y': {'l': -1}, 'O': {'l': 1}, 'x1': {'ql1': 1}, 'x2': {'ql2': 1}}
        cur = {'kz': 1}; moms = []
        for lb in order:
            cur = fl2.madd(cur, kick[lb]); moms.append(dict(cur))
        vt = {'O': oed('bO', {'l': -1} if order[0] == 'O' else {'l': 1}), 'y': qed('bw'),
              'x1': qed_ext('lam1', 0), 'x2': qed_ext('lam2', 0)}
        el = []
        for k in range(3, -1, -1):
            el.append(vt[order[k]])
            if k > 0:
                el.append(PX(moms[k - 1]))
        K['4'] += pole_ops(fl2._k_single(el, phW, {}, hard, {'*': 0, 'tot': 0, 'omega': 0}, True).opts)
    return K

def ext_vertex_from(opts, vmap, imap, name):
    return OS.FixedVtx(OS.subst_vec_terms(rename(opts, imap), vmap), name=name)

def phys1(vertex_set, label):
    """vertex_set: dict with keys '3' (3-point opts in kz, ql, lam), optional '2' (kz), '4' (kz, ql1, ql2, lam1, lam2),
    or 'tree' (callable K, idx -> fl2 element for an O_eD-like vertex).  returns Acc1"""
    dr.set_barred({'mu'})
    fl2.set_ext({'p', 'q'})
    acc = OS.Acc1()
    p = {'p': 1}; q = {'q': 1}; k = {'k': 1}
    def mom(*ds):
        return fl2.madd(*ds)
    neg = lambda d: fl2.mscale(d, -1)
    def V3(kz, ql, lam):
        if 'tree' in vertex_set:
            return vertex_set['tree'](ql, lam)
        return ext_vertex_from(vertex_set['3'], {'kz': kz, 'ql': ql}, {'lam': lam}, 'V3')
    # (i) vertex with the external photon inside a QED vertex correction (photon k emitted at a, absorbed at b)
    line = [qed('b'), PX(mom(p, q, neg(k))), V3(mom(p, neg(k)), q, 'mu'), PX(mom(p, neg(k))), qed('a')]
    OS.evaluate(line, [ph('a', 'b', k)], fl2.ONE, acc)
    # (ii) vertex with internal photon c; external photon at x
    #  (V, x, w): V emits k (incoming photon momentum at V = -k), kz = p
    line = [qed('c2'), PX(mom(p, q, neg(k))), qed_ext('mu', 1), PX(mom(p, neg(k))), V3(p, neg(k), 'c1')]
    OS.evaluate(line, [ph('c1', 'c2', k)], fl2.ONE, acc)
    #  (w, x, V): w emits k, V absorbs k (ql = k), kz = p + q - k
    line = [V3(mom(p, q, neg(k)), k, 'c1'), PX(mom(p, q, neg(k))), qed_ext('mu', 1), PX(mom(p, neg(k))), qed('c2')]
    OS.evaluate(line, [ph('c2', 'c1', k)], fl2.ONE, acc)
    V2 = lambda kz: ext_vertex_from(vertex_set['2'], {'kz': kz}, {}, 'V2')
    if '2' in vertex_set:
        # (iii) 2-point insertion on an internal line of the QED vertex correction
        line = [qed('b'), PX(mom(p, q, neg(k))), qed_ext('mu', 1), PX(mom(p, neg(k))), V2(mom(p, neg(k))), PX(mom(p, neg(k))), qed('a')]
        OS.evaluate(line, [ph('a', 'b', k)], fl2.ONE, acc)
        line = [qed('b'), PX(mom(p, q, neg(k))), V2(mom(p, q, neg(k))), PX(mom(p, q, neg(k))), qed_ext('mu', 1), PX(mom(p, neg(k))), qed('a')]
        OS.evaluate(line, [ph('a', 'b', k)], fl2.ONE, acc)
        # (v) external-leg insertions with the one-loop QED vertex: S(p) V2(p) u -> -(i/2) Lambda_-(p) V2(p) u
        lam_in = OS.FixedVtx([((Fr(1, 2), Fr(0)), [], []), ((Fr(-1, 2), Fr(0)), [('v', 'p', 1)], [])], name='Lm_p')
        lam_out = OS.FixedVtx([((Fr(1, 2), Fr(0)), [], []), ((Fr(-1, 2), Fr(0)), [('v', 'p', 1)], []),
                               ((Fr(-1, 2), Fr(0)), [('v', 'q', 1)], [])], name='Lm_pp')
        mi = (Fr(0), Fr(-1, 2))
        line = [qed('b'), PX(mom(p, q, neg(k))), qed_ext('mu', 1), PX(mom(p, neg(k))), qed('a'), lam_in, V2(p)]
        OS.evaluate(line, [ph('a', 'b', k)], mi, acc)
        line = [V2(mom(p, q)), lam_out, qed('b'), PX(mom(p, q, neg(k))), qed_ext('mu', 1), PX(mom(p, neg(k))), qed('a')]
        OS.evaluate(line, [ph('a', 'b', k)], mi, acc)
    # (vi) one-loop operator self-energy on an external leg (Lambda_- recipe) times the tree QED vertex
    lam_in = OS.FixedVtx([((Fr(1, 2), Fr(0)), [], []), ((Fr(-1, 2), Fr(0)), [('v', 'p', 1)], [])], name='Lm_p')
    lam_out = OS.FixedVtx([((Fr(1, 2), Fr(0)), [], []), ((Fr(-1, 2), Fr(0)), [('v', 'p', 1)], []),
                           ((Fr(-1, 2), Fr(0)), [('v', 'q', 1)], [])], name='Lm_pp')
    mi = (Fr(0), Fr(-1, 2))
    for (P0, side) in ((p, 'in'), (mom(p, q), 'out')):
        sig = []
        #  3-point vertex with its photon internal: (a emits k, V absorbs) and (V emits k, a absorbs)
        sig.append(([V3(mom(P0, neg(k)), k, 'c1'), PX(mom(P0, neg(k))), qed('c2')], [ph('c2', 'c1', k)]))
        sig.append(([qed('c2'), PX(mom(P0, neg(k))), V3(P0, neg(k), 'c1')], [ph('c1', 'c2', k)]))
        if '2' in vertex_set:
            sig.append(([qed('b'), PX(mom(P0, neg(k))), V2(mom(P0, neg(k))), PX(mom(P0, neg(k))), qed('a')], [ph('a', 'b', k)]))
        for (els, phs) in sig:
            if side == 'in':
                line = [qed_ext('mu', 1), lam_in] + els
            else:
                line = els + [lam_out, qed_ext('mu', 1)]
            OS.evaluate(line, phs, mi, acc)
    if '4' in vertex_set:
        V4 = lambda kz, ql2, l2: ext_vertex_from(vertex_set['4'], {'kz': kz, 'ql1': q, 'ql2': ql2}, {'lam1': 'mu', 'lam2': l2}, 'V4')
        # (iv) 4-point vertex: photon c internal (to w), mu external
        #  (w, V4): w emits k; V4 absorbs k (ql2 = k) and q ; kz = p - k
        line = [V4(mom(p, neg(k)), k, 'c1'), PX(mom(p, neg(k))), qed('c2')]
        OS.evaluate(line, [ph('c2', 'c1', k)], fl2.ONE, acc)
        #  (V4, w): V4 absorbs q, emits k (ql2 = -k), kz = p ; w absorbs k
        line = [qed('c2'), PX(mom(p, q, neg(k))), V4(p, neg(k), 'c1')]
        OS.evaluate(line, [ph('c1', 'c2', k)], fl2.ONE, acc)
    return acc

def R_of(acc):
    """d_e relative to the O_eD tree: R = -x2, x2 = T2[Q2^1]/8"""
    L = OS.laurent(acc, 0, 1)
    if L == 0:
        return sp.Integer(0), sp.Integer(0)
    c1 = sp.expand(L).coeff(OS.Q2, 1)
    c0 = sp.expand(L).coeff(OS.Q2, 0)
    return sp.simplify(-c1 / 8), sp.simplify(c0)

def tree_R(V):
    """tree-level R of a vertex element V (external photon mu, momenta p -> p+q)"""
    dr.set_barred({'mu'})
    fl2.set_ext({'p', 'q'})
    hard = ('k', 'p'); maxdeg = {'q': 2, 'tot': 2}
    tot = 0
    for (c, sl, fs, dn, od) in V.materialize({}, hard, maxdeg):
        for (cl, sll, oql) in ((fl2.ONE, [('v', 'p', 1)], 0), (fl2.ONE, [('v', 'q', 1)], 1), (fl2.ONE, [], 0)):
            for (cr, slr) in ((fl2.ONE, [('v', 'p', 1)]), (fl2.ONE, [])):
                for (cy, sly, fy, oqy) in (((Fr(2), Fr(0)), [G5], [('V', 'p', 'mu', 1)], 0), (fl2.ONE, [G5], [('V', 'q', 'mu', 1)], 1)):
                    if od.get('q', 0) + oql + oqy > 2:
                        continue
                    cc = fl2.cmul(fl2.cmul(fl2.cmul(c, cl), cr), cy)
                    for (pref, T) in fl2.trace_closed(sll + list(sl) + slr + sly):
                        c2 = fl2.cmul(cc, pref)
                        for m, v in fl2.poly_with_scal(T, list(fs) + fy).items():
                            ext = 1
                            for f in m:
                                pr = (f[1], f[2])
                                ext *= {('p', 'p'): 1, ('p', 'q'): -OS.Q2 / 2, ('q', 'q'): OS.Q2}[pr]
                            tot += (sp.Rational(c2[0].numerator, c2[0].denominator) + sp.I * sp.Rational(c2[1].numerator, c2[1].denominator)) * v * ext
    tot = sp.expand(tot)
    return sp.simplify(-tot.coeff(OS.Q2, 1) / 8), sp.simplify(tot.coeff(OS.Q2, 0))

def tree_legs(opts2):
    """tree-level R of a 2-point vertex on the external legs (Lambda_- recipe) with the tree QED vertex"""
    dr.set_barred({'mu'})
    fl2.set_ext({'p', 'q'})
    V2 = lambda kz: ext_vertex_from(opts2, {'kz': kz}, {}, 'V2')
    lam_in = OS.FixedVtx([((Fr(1, 2), Fr(0)), [], []), ((Fr(-1, 2), Fr(0)), [('v', 'p', 1)], [])], name='Lm_p')
    lam_out = OS.FixedVtx([((Fr(1, 2), Fr(0)), [], []), ((Fr(-1, 2), Fr(0)), [('v', 'p', 1)], []),
                           ((Fr(-1, 2), Fr(0)), [('v', 'q', 1)], [])], name='Lm_pp')
    tot = 0
    for line in ([qed_ext('mu', 1), lam_in, V2({'p': 1})], [V2({'p': 1, 'q': 1}), lam_out, qed_ext('mu', 1)]):
        hard = ('k', 'p'); maxdeg = {'q': 2, 'tot': 2}
        opts = [e.materialize({}, hard, maxdeg) for e in line]
        for (c, sl, fs, dn, od) in fl2.product(opts, maxdeg):
            for (sll, oql) in (([('v', 'p', 1)], 0), ([('v', 'q', 1)], 1), ([], 0)):
                for slr in ([('v', 'p', 1)], []):
                    for (cy, sly, fy, oqy) in (((Fr(2), Fr(0)), [G5], [('V', 'p', 'mu', 1)], 0), (fl2.ONE, [G5], [('V', 'q', 'mu', 1)], 1)):
                        if od.get('q', 0) + oql + oqy > 2:
                            continue
                        cc = fl2.cmul(fl2.cmul(c, cy), (Fr(0), Fr(-1, 2)))
                        for (pref, T) in fl2.trace_closed(sll + list(sl) + slr + sly):
                            c2 = fl2.cmul(cc, pref)
                            for m, v in fl2.poly_with_scal(T, list(fs) + fy).items():
                                ext = 1
                                for f in m:
                                    if f == ('D',):
                                        ext *= OS.Dsym; continue
                                    ext *= {('p', 'p'): 1, ('p', 'q'): -OS.Q2 / 2, ('q', 'q'): OS.Q2}[(f[1], f[2])]
                                tot += (sp.Rational(c2[0].numerator, c2[0].denominator) + sp.I * sp.Rational(c2[1].numerator, c2[1].denominator)) * v * ext
    tot = sp.expand(tot)
    return sp.simplify(-tot.coeff(OS.Q2, 1) / 8), sp.simplify(tot.coeff(OS.Q2, 0))

if __name__ == '__main__':
    t0 = time.time()
    import pickle
    if os.path.exists('results/oed_poleP.pkl') and '--recompute' not in sys.argv:
        K = pickle.load(open('results/oed_poleP.pkl', 'rb'))
        print('Pole_P loaded from results/oed_poleP.pkl', flush=True)
    else:
        K = compute_K()
    for kk, v in K.items():
        print('Pole_P', kk, len(v), 'terms', flush=True)
    import pickle
    pickle.dump(K, open('results/oed_poleP.pkl', 'wb'))
    print('tree R of O_eD:', tree_R(oed('mu', {'q': 1}, 1)), flush=True)
    print('tree R of Pole_P (3-point):', tree_R(ext_vertex_from(K['3'], {'kz': {'p': 1}, 'ql': {'q': 1}}, {'lam': 'mu'}, 'V3t')), flush=True)
    print('tree R of Pole_P (X):', tree_R(ext_vertex_from(K['X'], {'kz': {'p': 1}, 'ql': {'q': 1}}, {'lam': 'mu'}, 'VXt')) if K['X'] else 'empty', flush=True)
    K3all = {'3': K['3'] + K['X'], '2': K['2'], '4': K['4']}
    print('tree-level d_e of the 2-point pole vertex on the external legs:', tree_legs(K['2']), flush=True)
    accK = phys1(K3all, 'PoleP')
    rK = R_of(accK)
    print('R[phys1(Pole_P)] (eps^0 series in eps; Q2^0 check):', rK, flush=True)
    accO = phys1({'tree': lambda ql, lam: oed(lam, ql, 1)}, 'OeD')
    rO = R_of(accO)
    print('R[phys1(O_eD)]:', rO, flush=True)
    zv = -4
    kt = sp.simplify(sp.expand(rK[0] - zv * rO[0]))
    print('Kterm = R[Pole_P] - z_v R[O_eD] =', kt, flush=True)
    print('time %.1f' % (time.time() - t0))
