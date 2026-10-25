"""Validation of fl2 + Class-A building block of Z_{E1,E1}: two-loop MSbar renormalisation of fermion bilinear currents
J = psibar Gamma psi at zero momentum transfer (QED, Feynman gauge, n_f = 3, Q = -1, BMHV).
Currents:  V  = gamma^mu (D-dim)            -> Z_J = 1 (Ward identity)
           S  = 1                            -> Z_J = 1/Z_m
           T  = sigma^{mu nu} (D-dim)        -> tensor current
           E5 = ghat^nu gamma5 (BMHV)        -> evanescent axial current of E1 (= rank-5 antisymmetric product)
Output: results/test_current_<J>_{1loop,2loop}.m  (projection label 'J': coefficient of the tree structure in
the sum of 1PI diagrams, normalised by the projection of the tree).  Z_J from  delta_J = -K Rbar,  Z_J = Z_2/(1+delta_J)."""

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
from qed_blocks import qed, prop, ph

dr.set_barred(set())
fl2.set_ext(set())
NF = 3

def current(J):
    if J == 'V':
        return fl2.Vtx([((Fr(1), Fr(0)), [('i', 'mu', 0)], [])], name='J'), [('i', 'mu', 0)]
    if J == 'S':
        return fl2.Vtx([((Fr(1), Fr(0)), [], [])], name='J'), []
    if J == 'T':     # gamma^mu gamma^nu - g^{mu nu}  (antisymmetric part; i/2 [ , ] up to a constant)
        return fl2.Vtx([((Fr(1), Fr(0)), [('i', 'mu', 0), ('i', 'nu', 0)], []),
                        ((Fr(-1), Fr(0)), [], [('G', 'mu', 'nu', 0)])], name='J'), None
    if J == 'E5':    # ghat^h gamma5 = (gamma^h - gammabar^h) gamma5
        return fl2.Vtx([((Fr(1), Fr(0)), [('i', 'h', 0), fl2.G5], []),
                        ((Fr(-1), Fr(0)), [('i', 'h', 1), fl2.G5], [])], name='J'), None
    raise ValueError(J)

def dual(J):
    """list of (coef, slots, scal) such that tr[X * dual] projects on the tree structure"""
    if J == 'V':
        return [(Fr(1), [('i', 'mu', 0)], [])]
    if J == 'S':
        return [(Fr(1), [], [])]
    if J == 'T':     # (gamma_nu gamma_mu - g_{nu mu})
        return [(Fr(1), [('i', 'nu', 0), ('i', 'mu', 0)], []), (Fr(-1), [], [('G', 'mu', 'nu', 0)])]
    if J == 'E5':    # gamma5 ghat_h
        return [(Fr(1), [fl2.G5, ('i', 'h', 0)], []), (Fr(-1), [fl2.G5, ('i', 'h', 1)], [])]

def make_proj(J):
    du = dual(J)
    def proj(strings, scal, od):
        X = strings[0]
        out = []
        for (c, sl, sc) in du:
            for (pref, T) in fl2.trace_closed(X + sl):
                out.append(('J', fl2.cscale(pref, c), fl2.poly_with_scal(T, list(scal) + sc)))
        return out
    return proj

def string_for(order, J, photons_pairs):
    """order: list of vertex labels along the string from incoming (index 0) to outgoing; 'J' or photon end names.
    Momenta: zero external momentum; photon i carries k_i from its first end (lower position) to its second end."""
    pass

def two_loop_diagrams(J):
    Jv, _ = current(J)
    out = []
    # positions 0..4 (0 = incoming end); J at j in {1,2,3}; remaining 4 positions paired into 2 photons
    for j in (1, 2, 3):
        rest = [k for k in range(5) if k != j]
        pairings = [((rest[0], rest[1]), (rest[2], rest[3])), ((rest[0], rest[2]), (rest[1], rest[3])),
                    ((rest[0], rest[3]), (rest[1], rest[2]))]
        for pr in pairings:
            # 1PI: every propagator (between k and k+1) spanned by a photon
            ok = all(any(a <= k < b for (a, b) in pr) for k in range(4))
            if not ok:
                continue
            kname = {pr[0]: 'k1', pr[1]: 'k2'}
            # momentum along the string: incoming 0; photon (a,b): emitted at a (leaves the line), absorbed at b
            mom_after = []
            cur = {}
            for k in range(5):
                for (a, b), kn in kname.items():
                    if k == a:
                        cur = fl2.madd(cur, {kn: -1})
                    if k == b:
                        cur = fl2.madd(cur, {kn: 1})
                mom_after.append(dict(cur))
            # elements in matrix order: position 4 (outgoing) ... position 0
            idx = {}
            for (a, b), kn in kname.items():
                idx[a] = 'x' + kn; idx[b] = 'y' + kn
            elems = []
            for k in range(4, -1, -1):
                elems.append(Jv if k == j else qed(idx[k]))
                if k > 0:
                    elems.append(prop(mom_after[k - 1]))
            phs = [ph('x' + kn, 'y' + kn, {kn: 1}) for (a, b), kn in kname.items()]
            out.append(fl2.Diagram([dict(closed=False, elems=elems)], phs, name='J%d_%s' % (j, pr)))
    # VP insertion: positions 0,1,2 with J at 1, photon (0,2) with a closed loop (n_f flavours, sign -1)
    elems = [qed('yb'), prop({'k1': -1}), Jv, prop({'k1': -1}), qed('xa')]
    loop = dict(closed=True, elems=[qed('l1'), prop({'k1': 1, 'k2': 1}), qed('l2'), prop({'k2': 1})])
    out.append(fl2.Diagram([dict(closed=False, elems=elems), loop],
                           [ph('xa', 'l1', {'k1': 1}), ph('l2', 'yb', {'k1': 1})], const=(Fr(-NF), Fr(0)), name='Jvp'))
    return out

def one_loop_diagram(J):
    Jv, _ = current(J)
    elems = [qed('yb'), prop({'k1': -1}), Jv, prop({'k1': -1}), qed('xa')]
    return fl2.Diagram([dict(closed=False, elems=elems)], [ph('xa', 'yb', {'k1': 1})], name='J1loop')

def tree_norm(J):
    Jv, _ = current(J)
    d = fl2.Diagram([dict(closed=False, elems=[Jv])], [], name='tree')
    tot = 0
    for (c, strings, scal, dens, od) in fl2.diagram_terms(d, {}, (), {}, [{}]):
        for (lb, pref, poly) in make_proj(J)(strings, scal, od):
            cc = fl2.cmul(c, pref)
            for m, v in poly.items():
                tot += (sp.Rational(cc[0].numerator, cc[0].denominator) + sp.I * sp.Rational(cc[1].numerator, cc[1].denominator)) \
                    * v * fl2.mono_to_sympy(m, {})
    return sp.factor(tot)

if __name__ == '__main__':
    J = sys.argv[1]
    out = 'results/test_current_%s' % J
    if J == 'E5':
        dr.set_barred(set())
    proj = make_proj(J)
    print('tree projection norm:', tree_norm(J), flush=True)
    r1 = fl2.Result()
    fl2.evaluate_1loop(one_loop_diagram(J), proj, {}, [{}], {}, r1)
    fl2.export_wl(r1.to_sympy(), out + '_1loop.m')
    r2 = fl2.Result()
    ds = two_loop_diagrams(J)
    print(len(ds), 'two-loop diagrams', flush=True)
    for d in ds:
        t0 = time.time()
        fl2.evaluate(d, proj, {}, [{}], {}, r2, verbose=False)
        print(' ', d.name, '%.1fs' % (time.time() - t0), flush=True)
    fl2.export_wl(r2.to_sympy(), out + '_2loop.m')
    open(out + '_norm.txt', 'w').write(str(tree_norm(J)))
    print('exported', flush=True)
