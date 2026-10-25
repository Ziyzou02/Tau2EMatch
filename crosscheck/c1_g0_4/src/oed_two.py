"""
Two-loop MS0 renormalisation of O_eD = -(i/2)(ebar sigmabar^{mu nu} g5 e) Fbar_{mu nu} (Q_e = -1, n_f = 3, Feynman gauge,
BMHV) from the 1PI Green function <e(pp) ebar(p) A(q = pp - p, mu)>, IRR (auxiliary mass 1 in fermion denominators,
numerators massless except a first-order physical mass insertion 'm', photons massless).
O_eD vertex (photon of incoming momentum K, index b):  -(gammabar^b Kbar-slash - Kbar^b) g5   (coefficient factored out).
Class X (operator photon = external photon) and class W (operator photon internal, external photon on the line), with
QED corrections / VP insertions (n_f = 3, sign -1 per closed loop).
On-shell projection of the degree-1 counterterm polynomial X^mu(p, pp, m) (mu, p, pp barred):
   T_j = tr[(pp-slash + m) X^mu (p-slash + m) Y_{j mu}],  Y_1 = gamma g5, Y_2 = (p+pp) g5, Y_3 = (pp-p) g5,
solved with the Gram matrix of S_1 = m gamma^mu g5, S_2 = (p+pp)^mu g5, S_3 = (pp-p)^mu g5 (EOM structures vanish);
d_e is carried by the S_2 component (u-bar sigma^{mu nu} q_nu g5 u = i (p+pp)^mu u-bar g5 u).
"""

# Shared algebra modules with an entry-specific cache directory.
import os as _cc_os
import sys as _cc_sys
from pathlib import Path as _CCPath
_cc_sys.path.append(str(_CCPath(__file__).resolve().parents[2] / "src"))
_cc_os.environ.setdefault("CROSSCHECK_CACHE_ROOT", str(_CCPath(__file__).resolve().parents[1] / "cache"))

import sys, os, itertools, time
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
import sympy as sp
import fl2, dirac as dr
import ct2
from qed_blocks import qed, qed_ext, prop, ph

dr.set_barred({'mu'})
fl2.set_ext({'p', 'pp'})
NF = 3
G5 = fl2.G5
Q = {'pp': 1, 'p': -1}
MAXDEG = {'p': 1, 'pp': 1, 'm': 1, 'tot': 1}
PATS = [{'p': 1}, {'pp': 1}, {'m': 1}]
EXTV = {('B', 'p', 'p'): sp.Symbol('mm') ** 2, ('B', 'pp', 'pp'): sp.Symbol('mm') ** 2,
        ('B', 'p', 'pp'): sp.Symbol('mm') ** 2 - sp.Symbol('Q2') / 2}

def oed(b, K, bflag=1):
    return fl2.Vtx([((Fr(-1), Fr(0)), [('i', b, bflag), ('vm', K, 1), G5], []),
                    ((Fr(1), Fr(0)), [G5], [('Vm', K, b, 1)])], name='OeD')

def eprop(mom):
    return prop(mom, 'm')

def proj(strings, scal, od):
    X = strings[0]
    mfac = [('MARK', 'mm')] if od.get('m', 0) else []
    out = []
    Ys = {'T1': [([('i', 'mu', 1), G5], [])],
          'T2': [([G5], [('V', 'p', 'mu', 1)]), ([G5], [('V', 'pp', 'mu', 1)])],
          'T3': [([G5], [('V', 'pp', 'mu', 1)]), ((Fr(-1), [G5]), [('V', 'p', 'mu', 1)])]}
    for lab, ylist in Ys.items():
        for (ysl, yfac) in ylist:
            c = Fr(1)
            if isinstance(ysl, tuple):
                c, ysl = ysl
            for (lsl, lf) in (([('v', 'pp', 1)], []), ([], [('MARK', 'mm')])):
                for (rsl, rf) in (([('v', 'p', 1)], []), ([], [('MARK', 'mm')])):
                    sl = lsl + list(X) + rsl + ysl
                    for (pref, T) in fl2.trace_closed(sl):
                        out.append((lab, fl2.cscale(pref, c), fl2.poly_with_scal(T, list(scal) + yfac + lf + rf + mfac)))
    return out

def make_string(labels, verts, kicks):
    cur = {'p': 1}; moms = []
    for lb in labels:
        cur = fl2.madd(cur, kicks.get(lb, {}))
        moms.append(dict(cur))
    elems = []
    for k in range(len(labels) - 1, -1, -1):
        elems.append(verts[labels[k]])
        if k > 0:
            elems.append(eprop(moms[k - 1]))
    return elems

def classX(two_loop=True):
    """operator photon = external photon"""
    out = []
    OX = lambda: oed('mu', Q, 1)
    if not two_loop:
        labels = ['wa', 'O', 'wb']
        verts = {'O': OX(), 'wa': qed('xa'), 'wb': qed('ya')}
        kicks = {'wa': {'k1': -1}, 'O': Q, 'wb': {'k1': 1}}
        return [fl2.Diagram([dict(closed=False, elems=make_string(labels, verts, kicks))], [ph('xa', 'ya', {'k1': 1})], name='X1')]
    for j in (1, 2, 3):
        rest = [k for k in range(5) if k != j]
        for pr in [((rest[0], rest[1]), (rest[2], rest[3])), ((rest[0], rest[2]), (rest[1], rest[3])),
                   ((rest[0], rest[3]), (rest[1], rest[2]))]:
            if not all(any(a <= k < b for (a, b) in pr) for k in range(4)):
                continue
            labels = [None] * 5; verts = {'O': OX()}; kicks = {'O': Q}; labels[j] = 'O'; phs = []
            for (a, b), kn in zip(pr, ('k1', 'k2')):
                labels[a] = 'a' + kn; labels[b] = 'b' + kn
                verts['a' + kn] = qed('x' + kn); verts['b' + kn] = qed('y' + kn)
                kicks['a' + kn] = {kn: -1}; kicks['b' + kn] = {kn: 1}
                phs.append(ph('x' + kn, 'y' + kn, {kn: 1}))
            out.append(fl2.Diagram([dict(closed=False, elems=make_string(labels, verts, kicks))], phs,
                                   name='X_j%d_%s' % (j, '_'.join('%d%d' % p for p in pr))))
    labels = ['wa', 'O', 'wb']
    verts = {'O': OX(), 'wa': qed('xa'), 'wb': qed('yb')}
    kicks = {'wa': {'k1': -1}, 'O': Q, 'wb': {'k1': 1}}
    loop = dict(closed=True, elems=[qed('l1'), prop({'k1': 1, 'k2': 1}), qed('l2'), prop({'k2': 1})])
    out.append(fl2.Diagram([dict(closed=False, elems=make_string(labels, verts, kicks)), loop],
                           [ph('xa', 'l1', {'k1': 1}), ph('l2', 'yb', {'k1': 1})], const=(Fr(-NF), Fr(0)), name='X_vp'))
    return out

def classW(two_loop=True):
    """operator photon internal (O emits k1, absorbed at y); external photon at x on the line"""
    out = []
    OW = lambda: oed('bO', {'k1': -1}, 1)     # momentum into O = -k1
    if not two_loop:
        for order in (('O', 'x', 'y'), ('y', 'x', 'O')):
            verts = {'O': OW(), 'y': qed('sy'), 'x': qed_ext('mu', 1)}
            kicks = {'O': {'k1': -1}, 'y': {'k1': 1}, 'x': Q}
            out.append(fl2.Diagram([dict(closed=False, elems=make_string(list(order), verts, kicks))],
                                   [ph('bO', 'sy', {'k1': 1})], name='W1_' + ''.join(order)))
        return out
    for perm in itertools.permutations(['O', 'y', 'x', 'w1', 'w2']):
        pos = {lb: k for k, lb in enumerate(perm)}
        if pos['w1'] > pos['w2']:
            continue
        spans = [tuple(sorted((pos['O'], pos['y']))), (pos['w1'], pos['w2'])]
        if not all(any(a <= k < b for (a, b) in spans) for k in range(4)):
            continue
        verts = {'O': OW(), 'y': qed('sy'), 'x': qed_ext('mu', 1), 'w1': qed('xw'), 'w2': qed('yw')}
        kicks = {'O': {'k1': -1}, 'y': {'k1': 1}, 'x': Q, 'w1': {'k2': -1}, 'w2': {'k2': 1}}
        out.append(fl2.Diagram([dict(closed=False, elems=make_string(list(perm), verts, kicks))],
                               [ph('bO', 'sy', {'k1': 1}), ph('xw', 'yw', {'k2': 1})],
                               name='W_' + ''.join(lb[0] if lb[0] != 'w' else lb[1] for lb in perm)))
    for order in (('O', 'x', 'y'), ('y', 'x', 'O')):
        verts = {'O': OW(), 'y': qed('sy'), 'x': qed_ext('mu', 1)}
        kicks = {'O': {'k1': -1}, 'y': {'k1': 1}, 'x': Q}
        loop = dict(closed=True, elems=[qed('l1'), prop({'k1': 1, 'k2': 1}), qed('l2'), prop({'k2': 1})])
        out.append(fl2.Diagram([dict(closed=False, elems=make_string(list(order), verts, kicks)), loop],
                               [ph('bO', 'l1', {'k1': 1}), ph('l2', 'sy', {'k1': 1})],
                               const=(Fr(-NF), Fr(0)), name='W_vp_' + ''.join(order)))
    return out

def gram():
    """G_ij = projection T_j of the structure S_i ; returns sympy matrix (rows i = S, cols j = T)"""
    S = {'S1': fl2.Vtx([((Fr(1), Fr(0)), [('i', 'mu', 1), G5], [('MARKS', 'mm')])], name='S1'),
         'S2': fl2.Vtx([((Fr(1), Fr(0)), [G5], [('Vm', {'p': 1, 'pp': 1}, 'mu', 1)])], name='S2'),
         'S3': fl2.Vtx([((Fr(1), Fr(0)), [G5], [('Vm', {'pp': 1, 'p': -1}, 'mu', 1)])], name='S3')}
    M = sp.zeros(3, 3)
    for i, nm in enumerate(('S1', 'S2', 'S3')):
        d = fl2.Diagram([dict(closed=False, elems=[S[nm]])], [], name=nm)
        tot = {'T1': 0, 'T2': 0, 'T3': 0}
        for (c, strings, scal, dens, od) in fl2.diagram_terms(d, {}, (), {'*': 5, 'tot': 5}, [od_ for od_ in [{}, {'p': 1}, {'pp': 1}]]):
            scal2 = [(('MARK', 'mm') if f == ('MARKS', 'mm') else f) for f in scal]
            for (lb, pref, poly) in proj(strings, scal2, {}):
                cc = fl2.cmul(c, pref)
                for m, v in poly.items():
                    tot[lb] += (sp.Rational(cc[0].numerator, cc[0].denominator) + sp.I * sp.Rational(cc[1].numerator, cc[1].denominator)) \
                        * v * fl2.mono_to_sympy(m, EXTV)
        for j, lb in enumerate(('T1', 'T2', 'T3')):
            M[i, j] = sp.factor(sp.expand(tot[lb]))
    return M

def tree_proj():
    """projections of the tree vertex O_eD with the external photon"""
    d = fl2.Diagram([dict(closed=False, elems=[oed('mu', Q, 1)])], [], name='tree')
    tot = {'T1': 0, 'T2': 0, 'T3': 0}
    for (c, strings, scal, dens, od) in fl2.diagram_terms(d, {}, (), MAXDEG, PATS):
        for (lb, pref, poly) in proj(strings, scal, od):
            cc = fl2.cmul(c, pref)
            for m, v in poly.items():
                tot[lb] += (sp.Rational(cc[0].numerator, cc[0].denominator) + sp.I * sp.Rational(cc[1].numerator, cc[1].denominator)) \
                    * v * fl2.mono_to_sympy(m, EXTV)
    return {k: sp.factor(sp.expand(v)) for k, v in tot.items()}

if __name__ == '__main__':
    which = sys.argv[1]
    out = 'results/oed_two'
    if which == 'gram':
        G = gram(); print('Gram (rows S1,S2,S3; cols T1,T2,T3):', G)
        tp = tree_proj(); print('tree projections:', tp)
        x = sp.Matrix([[tp['T1'], tp['T2'], tp['T3']]]) * G.inv()
        print('tree components x (S1,S2,S3):', sp.simplify(x))
        open(out + '_gram.txt', 'w').write(str((G, tp)))
    elif which == 'one':
        r = fl2.Result()
        for d in classX(False) + classW(False):
            fl2.evaluate_1loop(d, proj, MAXDEG, PATS, EXTV, r)
        fl2.export_wl(r.to_sympy(), out + '_1loop.m')
        print('one-loop exported')
    else:
        ds = classX(True) if which == 'X' else classW(True)
        tag = which
        if len(sys.argv) > 3 and sys.argv[2] == 'part':
            k, nparts = [int(x) for x in sys.argv[3].split('/')]
            ds = [d for i, d in enumerate(ds) if i % nparts == k]
            tag = '%s_part%d' % (which, k)
        print(len(ds), 'diagrams', [d.name for d in ds], flush=True)
        r = fl2.Result()
        for d in ds:
            t0 = time.time()
            fl2.evaluate(d, proj, MAXDEG, PATS, EXTV, r, verbose=('-v' in sys.argv))
            print(' ', d.name, '%.1fs' % (time.time() - t0), flush=True)
        fl2.export_wl(r.to_sympy(), out + '_2loop_%s.m' % tag)
        print('exported', flush=True)
