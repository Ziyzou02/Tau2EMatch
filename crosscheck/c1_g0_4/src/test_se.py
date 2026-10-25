"""Validation of fl2: two-loop QED fermion self-energy in MSbar (Feynman gauge, n_f = 3 leptons of charge -1).
Expected (QED limit of the QCD results, a = e^2/16pi^2):  Z_2 = 1 - a/eps + ... ,  Z_m = 1 - 3a/eps +
a^2 [(9/2 - 2 n_f)/eps^2 + (-3/4 + 5 n_f/3)/eps]   (gamma_m = 6a + (3 - 20 n_f/3) a^2).
Projections: 'p' = tr[X pslash]/(4 p^2) (coefficient of pslash), 'm' = tr[X]/4 (coefficient of m)."""

# Shared algebra modules with an entry-specific cache directory.
import os as _cc_os
import sys as _cc_sys
from pathlib import Path as _CCPath
_cc_sys.path.append(str(_CCPath(__file__).resolve().parents[2] / "src"))
_cc_os.environ.setdefault("CROSSCHECK_CACHE_ROOT", str(_CCPath(__file__).resolve().parents[1] / "cache"))

import sys, os, json, time
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
import sympy as sp
import fl2, dirac as dr
from qed_blocks import qed, prop, ph, mom

dr.set_barred(set())
fl2.set_ext({'p'})
NF = 3

def proj(strings, scal, od):
    X = strings[0]
    out = []
    if od.get('p', 0) == 1:
        for (pref, T) in fl2.trace_closed(X + [('v', 'p', 1)]):
            out.append(('p', pref, fl2.poly_with_scal(T, scal)))
    elif od.get('m', 0) == 1:
        for (pref, T) in fl2.trace_closed(X):
            out.append(('m', pref, fl2.poly_with_scal(T, scal)))
    return out

def diagrams():
    p = {'p': 1}
    D = []
    # one loop
    d1 = fl2.Diagram([dict(closed=False, elems=[qed('b1'), prop(fl2.madd(p, {'k1': -1}), 'm'), qed('a1')])],
                     [ph('a1', 'b1', {'k1': 1})], name='se1')
    # rainbow: photons (V1,V4) k1, (V2,V3) k2
    rb = fl2.Diagram([dict(closed=False, elems=[
        qed('b1'), prop(fl2.madd(p, {'k1': -1}), 'm'), qed('b2'), prop(fl2.madd(p, {'k1': -1, 'k2': -1}), 'm'),
        qed('a2'), prop(fl2.madd(p, {'k1': -1}), 'm'), qed('a1')])],
        [ph('a1', 'b1', {'k1': 1}), ph('a2', 'b2', {'k2': 1})], name='rainbow')
    # crossed: photons (V1,V3) k1, (V2,V4) k2
    cr = fl2.Diagram([dict(closed=False, elems=[
        qed('b2'), prop(fl2.madd(p, {'k2': -1}), 'm'), qed('b1'), prop(fl2.madd(p, {'k1': -1, 'k2': -1}), 'm'),
        qed('a2'), prop(fl2.madd(p, {'k1': -1}), 'm'), qed('a1')])],
        [ph('a1', 'b1', {'k1': 1}), ph('a2', 'b2', {'k2': 1})], name='crossed')
    # VP insertion: open line V2 S(p-k1) V1 ; loop tr[X1 S(k1+k2) X2 S(k2)]
    vp = fl2.Diagram([dict(closed=False, elems=[qed('b1'), prop(fl2.madd(p, {'k1': -1}), 'm'), qed('a1')]),
                      dict(closed=True, elems=[qed('x1'), prop({'k1': 1, 'k2': 1}), qed('x2'), prop({'k2': 1})])],
                     [ph('a1', 'x1', {'k1': 1}), ph('x2', 'b1', {'k1': 1})],
                     const=(Fr(-NF), Fr(0)), name='vp')
    return d1, [rb, cr, vp]

if __name__ == '__main__':
    out = sys.argv[1] if len(sys.argv) > 1 else 'results/test_se'
    os.makedirs(os.path.dirname(out), exist_ok=True)
    maxdeg = {'p': 1, 'm': 1, 'tot': 1}
    pats = [{'p': 1}, {'m': 1}]
    ext = {('B', 'p', 'p'): sp.Symbol('P2')}
    d1, d2 = diagrams()
    r1 = fl2.Result()
    fl2.evaluate_1loop(d1, proj, maxdeg, pats, ext, r1)
    fl2.export_wl(r1.to_sympy(), out + '_1loop.m')
    r2 = fl2.Result()
    for d in d2:
        t0 = time.time()
        fl2.evaluate(d, proj, maxdeg, pats, ext, r2, verbose=True)
        print(d.name, 'done %.1fs' % (time.time() - t0), flush=True)
    fl2.export_wl(r2.to_sympy(), out + '_2loop.m')
    print('exported', flush=True)
