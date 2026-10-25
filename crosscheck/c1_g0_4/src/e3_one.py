"""
One-loop MS0 self-mixing of the tau-e four-fermion operators Btilde_{n,h} = sum (taubar g5 Gamma_A tau)(ebar Gamma^A e)
(ct2 basis: Gamma_A antisymmetrised, n indices of which h hatted), Feynman gauge, BMHV, zero external momenta, IRR
(auxiliary mass 1 in the fermion denominators, massless numerators).  Six diagrams: photon tau-tau, e-e, and four
tau-e exchanges.  Output: pairings <amplitude, Btilde_{n'h'}> (labels B<n'><h'>) for the operator Btilde_{n,h} given
on the command line; the coefficient is pairing / basis_norm(n', h').  Wave-function factor Z_2^2 is added by the
caller: Ztilde_{op,op'}^(1) = 2 z_2 delta_{op op'} + K[c_{op->op'}],  z_2 = -1.
usage: python3 -B src/e3_one.py <n> <h>
"""

# Shared algebra modules with an entry-specific cache directory.
import os as _cc_os
import sys as _cc_sys
from pathlib import Path as _CCPath
_cc_sys.path.append(str(_CCPath(__file__).resolve().parents[2] / "src"))
_cc_os.environ.setdefault("CROSSCHECK_CACHE_ROOT", str(_CCPath(__file__).resolve().parents[1] / "cache"))

import sys, os
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
import sympy as sp
import fl2, dirac as dr
import ct2
import e1_ttee as T
from qed_blocks import qed, prop, ph

dr.set_barred(set())
fl2.set_ext(set())
G5 = fl2.G5

def op_vertices(n, h):
    hat = ['Z%d' % i for i in range(1, h + 1)]; bar = ['Y%d' % i for i in range(1, n - h + 1)]
    vt = fl2.Vtx([((Fr(c.numerator, c.denominator), Fr(0)), [G5] + list(sl), []) for (c, sl) in ct2.basis_tau(n, h, hat, bar)],
                 name='OPt')
    ve = fl2.Vtx([((Fr(1), Fr(0)), list(ct2.basis_e(hat, bar)), [])], name='OPe')
    return vt, ve

def diagrams(n, h):
    def D(tau, e, phs, name):
        return fl2.Diagram([dict(closed=False, elems=tau), dict(closed=False, elems=e)], phs, name=name)
    m = lambda s: {'k1': s}
    out = []
    vt, ve = op_vertices(n, h)
    out.append(D([qed('a'), prop(m(-1)), vt, prop(m(-1)), qed('b')], [ve], [ph('b', 'a', m(1))], 'tt'))
    vt, ve = op_vertices(n, h)
    out.append(D([vt], [qed('c'), prop(m(-1)), ve, prop(m(-1)), qed('d')], [ph('d', 'c', m(1))], 'ee'))
    vt, ve = op_vertices(n, h)
    out.append(D([vt, prop(m(-1)), qed('b')], [ve, prop(m(1)), qed('d')], [ph('b', 'd', m(1))], 'tin_ein'))
    vt, ve = op_vertices(n, h)
    out.append(D([qed('a'), prop(m(1)), vt], [qed('c'), prop(m(-1)), ve], [ph('a', 'c', m(1))], 'tout_eout'))
    vt, ve = op_vertices(n, h)
    out.append(D([vt, prop(m(-1)), qed('b')], [qed('c'), prop(m(-1)), ve], [ph('b', 'c', m(1))], 'tin_eout'))
    vt, ve = op_vertices(n, h)
    out.append(D([qed('a'), prop(m(1)), vt], [ve, prop(m(1)), qed('d')], [ph('a', 'd', m(1))], 'tout_ein'))
    return out

def tree_pairings(n, h):
    vt, ve = op_vertices(n, h)
    d = fl2.Diagram([dict(closed=False, elems=[vt]), dict(closed=False, elems=[ve])], [], name='tree')
    tot = {}
    for (c, strings, scal, dens, od) in fl2.diagram_terms(d, {}, (), {}, [{}]):
        for (lb, pref, poly) in T.proj(strings, scal, od):
            cc = fl2.cmul(c, pref)
            for mono, v in poly.items():
                val = (sp.Rational(cc[0].numerator, cc[0].denominator) + sp.I * sp.Rational(cc[1].numerator, cc[1].denominator)) \
                    * v * fl2.mono_to_sympy(mono, {})
                tot[lb] = tot.get(lb, 0) + val
    return {k: sp.factor(sp.expand(v)) for k, v in tot.items() if sp.expand(v) != 0}

if __name__ == '__main__':
    n, h = int(sys.argv[1]), int(sys.argv[2])
    tp = tree_pairings(n, h)
    print('tree pairings of Btilde_%d%d:' % (n, h), tp, ' basis_norm:', {('B%d%d' % k): sp.factor(ct2.basis_norm(*k)) for k in T.BASIS})
    r = fl2.Result()
    for d in diagrams(n, h):
        fl2.evaluate_1loop(d, T.proj, {}, [{}], {}, r)
        print('  done', d.name, flush=True)
    out = 'results/e3_one_B%d%d.m' % (n, h)
    fl2.export_wl(r.to_sympy(), out)
    print('exported', out)
