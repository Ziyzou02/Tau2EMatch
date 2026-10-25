"""
Two-loop MS0 self-renormalisation of Etilde1 = (taubar ghat^nu i g5 tau) d^rho F_{rho nu}  (d F form, Q_tau = -1,
n_f = 3 leptons, Feynman gauge, BMHV) from the 1PI Green function <tau(pp) taubar(p) A(q=pp-p, mu)>.
Feynman rule (photon momentum K into the vertex, index lambda):  ghat^nu g5 (K^2 g_nu^lambda - K_nu K^lambda);
internal 'dF' photon = contact  -i (g_{nu sigma} - K_nu K_sigma/K^2)  attached to a QED vertex.
Class A: the dF photon is the external photon (vertex q^2 ghat^mu g5, q barred).  Class B: the dF photon is internal
(open penguins), the external photon sits on the tau line.  Closed loops with three photons vanish (Furry).
IRR: tau numerators massless, auxiliary mass 1 in tau denominators, photons massless.
Projection (on-shell massless tau, external momenta barred, photon index mu D-dimensional):
     P[X] = tr[ pp-slash X^mu p-slash ghat_mu g5 ],   p^2 = pp^2 = 0, p.pp = PQ  (q^2 = -2 PQ),
which kills EOM-vanishing structures; Etilde1's tree gives P = N(D) (printed).  Couplings: e^2 per internal QED
photon factored out (a = e^2/16pi^2 per loop).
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
import ct2      # import before setting BARRED (ct2 sets its own at import)
from qed_blocks import qed, qed_ext, prop, ph

dr.set_barred(set())
fl2.set_ext({'p', 'pp'})
NF = 3
G5 = fl2.G5
Q = {'pp': 1, 'p': -1}

def OA():
    """Class A operator vertex with the external photon: q^2 ghat^mu g5"""
    return fl2.Vtx([((Fr(1), Fr(0)), [('i', 'mu', 0), G5], [('Sm', Q, Q, True)]),
                    ((Fr(-1), Fr(0)), [('i', 'mu', 1), G5], [('Sm', Q, Q, True)])], name='OA')

def OB(nu):
    """Class B operator vertex: ghat^nu g5 (the dF tensor and propagator are in the contact photon)"""
    return fl2.Vtx([((Fr(1), Fr(0)), [('i', nu, 0), G5], []), ((Fr(-1), Fr(0)), [('i', nu, 1), G5], [])], name='OB')

def proj(strings, scal, od):
    X = strings[0]
    out = []
    for (c, hat) in ((Fr(1), 0), (Fr(-1), 1)):
        sl = [('v', 'pp', 1)] + list(X) + [('v', 'p', 1), ('i', 'mu', hat), G5]
        for (pref, T) in fl2.trace_closed(sl):
            out.append(('E1', fl2.cscale(pref, c), fl2.poly_with_scal(T, scal)))
    return out

EXTV = {('B', 'p', 'p'): sp.Integer(0), ('B', 'pp', 'pp'): sp.Integer(0), ('B', 'p', 'pp'): sp.Symbol('PQ')}
MAXDEG = {'p': 2, 'pp': 2, 'tot': 2}
PATS = [{'p': 2}, {'p': 1, 'pp': 1}, {'pp': 2}]

def line_moms(labels, kicks):
    """labels: list of vertex labels from position 0 (incoming) to n-1; kicks: label -> momentum added to the line
    returns the momentum after each position (list)"""
    cur = {'p': 1}
    out = []
    for lb in labels:
        cur = fl2.madd(cur, kicks.get(lb, {}))
        out.append(dict(cur))
    return out

def build(labels, verts, photons, name, const=(Fr(1), Fr(0)), extra_strings=()):
    moms = line_moms(labels, KICKS[name] if name in KICKS else {})
    raise NotImplementedError

def make_string(labels, verts, kicks):
    moms = line_moms(labels, kicks)
    elems = []
    n = len(labels)
    for k in range(n - 1, -1, -1):
        elems.append(verts[labels[k]])
        if k > 0:
            elems.append(prop(moms[k - 1]))
    return elems

def classA(two_loop=True):
    out = []
    if not two_loop:
        labels = ['wa', 'O', 'wb']
        verts = {'O': OA(), 'wa': qed('xa'), 'wb': qed('ya')}
        kicks = {'wa': {'k1': -1}, 'O': Q, 'wb': {'k1': 1}}
        out.append(fl2.Diagram([dict(closed=False, elems=make_string(labels, verts, kicks))],
                               [ph('xa', 'ya', {'k1': 1})], name='A1'))
        return out
    for j in (1, 2, 3):
        rest = [k for k in range(5) if k != j]
        pairings = [((rest[0], rest[1]), (rest[2], rest[3])), ((rest[0], rest[2]), (rest[1], rest[3])),
                    ((rest[0], rest[3]), (rest[1], rest[2]))]
        for pr in pairings:
            if not all(any(a <= k < b for (a, b) in pr) for k in range(4)):
                continue
            labels = [None] * 5; verts = {}; kicks = {}
            labels[j] = 'O'; verts['O'] = OA(); kicks['O'] = Q
            phs = []
            for (a, b), kn in zip(pr, ('k1', 'k2')):
                labels[a] = 'a' + kn; labels[b] = 'b' + kn
                verts['a' + kn] = qed('x' + kn); verts['b' + kn] = qed('y' + kn)
                kicks['a' + kn] = {kn: -1}; kicks['b' + kn] = {kn: 1}
                phs.append(ph('x' + kn, 'y' + kn, {kn: 1}))
            out.append(fl2.Diagram([dict(closed=False, elems=make_string(labels, verts, kicks))], phs,
                                   name='A_j%d_%s' % (j, '_'.join('%d%d' % p for p in pr))))
    # VP on the photon spanning O
    labels = ['wa', 'O', 'wb']
    verts = {'O': OA(), 'wa': qed('xa'), 'wb': qed('yb')}
    kicks = {'wa': {'k1': -1}, 'O': Q, 'wb': {'k1': 1}}
    loop = dict(closed=True, elems=[qed('l1'), prop({'k1': 1, 'k2': 1}), qed('l2'), prop({'k2': 1})])
    out.append(fl2.Diagram([dict(closed=False, elems=make_string(labels, verts, kicks)), loop],
                           [ph('xa', 'l1', {'k1': 1}), ph('l2', 'yb', {'k1': 1})], const=(Fr(-NF), Fr(0)), name='A_vp'))
    return out

def classB(two_loop=True):
    out = []
    if not two_loop:
        for order in (('O', 'x', 'y'), ('y', 'x', 'O')):
            labels = list(order)
            verts = {'O': OB('nuO'), 'y': qed('sy'), 'x': qed_ext('mu', 0)}
            kicks = {'O': {'k1': -1}, 'y': {'k1': 1}, 'x': Q}
            out.append(fl2.Diagram([dict(closed=False, elems=make_string(labels, verts, kicks))],
                                   [ph('nuO', 'sy', {'k1': 1}, 'contact')], name='B1_' + ''.join(order)))
        return out
    seen = set()
    for perm in itertools.permutations(['O', 'y', 'x', 'w1', 'w2']):
        pos = {lb: k for k, lb in enumerate(perm)}
        if pos['w1'] > pos['w2']:
            continue
        spans = [tuple(sorted((pos['O'], pos['y']))), (pos['w1'], pos['w2'])]
        if not all(any(a <= k < b for (a, b) in spans) for k in range(4)):
            continue
        labels = list(perm)
        verts = {'O': OB('nuO'), 'y': qed('sy'), 'x': qed_ext('mu', 0), 'w1': qed('xw'), 'w2': qed('yw')}
        kicks = {'O': {'k1': -1}, 'y': {'k1': 1}, 'x': Q, 'w1': {'k2': -1}, 'w2': {'k2': 1}}
        out.append(fl2.Diagram([dict(closed=False, elems=make_string(labels, verts, kicks))],
                               [ph('nuO', 'sy', {'k1': 1}, 'contact'), ph('xw', 'yw', {'k2': 1})],
                               name='B_' + ''.join(lb[0] if lb[0] != 'w' else lb[1] for lb in labels)))
    # VP on the contact photon: O ->(contact)-> X1 [bubble] X2 ->(qed)-> y
    for order in (('O', 'x', 'y'), ('y', 'x', 'O')):
        labels = list(order)
        verts = {'O': OB('nuO'), 'y': qed('sy'), 'x': qed_ext('mu', 0)}
        kicks = {'O': {'k1': -1}, 'y': {'k1': 1}, 'x': Q}
        loop = dict(closed=True, elems=[qed('l1'), prop({'k1': 1, 'k2': 1}), qed('l2'), prop({'k2': 1})])
        out.append(fl2.Diagram([dict(closed=False, elems=make_string(labels, verts, kicks)), loop],
                               [ph('nuO', 'l1', {'k1': 1}, 'contact'), ph('l2', 'sy', {'k1': 1})],
                               const=(Fr(-NF), Fr(0)), name='B_vp_' + ''.join(order)))
    return out

def tree_norm():
    d = fl2.Diagram([dict(closed=False, elems=[OA()])], [], name='tree')
    tot = 0
    for (c, strings, scal, dens, od) in fl2.diagram_terms(d, {}, (), MAXDEG, PATS):
        for (lb, pref, poly) in proj(strings, scal, od):
            cc = fl2.cmul(c, pref)
            for m, v in poly.items():
                tot += (sp.Rational(cc[0].numerator, cc[0].denominator) + sp.I * sp.Rational(cc[1].numerator, cc[1].denominator)) \
                    * v * fl2.mono_to_sympy(m, EXTV)
    return sp.factor(tot)

if __name__ == '__main__':
    which = sys.argv[1]          # 'norm', 'one', 'A', 'B'
    out = 'results/e1_tta'
    if which == 'norm':
        n = tree_norm(); print('tree norm', n); open(out + '_norm.txt', 'w').write(str(n))
    elif which == 'one':
        r = fl2.Result()
        for d in classA(False) + classB(False):
            fl2.evaluate_1loop(d, proj, MAXDEG, PATS, EXTV, r)
        fl2.export_wl(r.to_sympy(), out + '_1loop.m')
        print('one-loop exported')
    else:
        ds = classA(True) if which == 'A' else classB(True)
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
