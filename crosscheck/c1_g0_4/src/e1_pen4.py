"""
RG cross-check of the E1 self-renormalisation (c1_g0_4): one-loop open penguin of the four-tau structure
Btilde_{n,h} (tau line passing twice through the four-fermion vertex: g5 Gamma_A on one passage, Gamma^A on the other,
both orders along the line), with the external photon on the internal segment, projected like Etilde1's tau-tau-photon
Green function (src/e1_tta.py: massless on-shell tau, P[X] = tr[pp-slash X^mu p-slash ghat_mu g5]).
These are the reduced diagrams of the T2 (two-run) subgraphs of the two-loop class-B diagrams.
usage: python3 -B src/e1_pen4.py  -> results/e1_pen4_B<n><h>.m  (label 'E1'; divide by the tree norm 16 eps PQ^2)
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
import fl2, dirac as dr
import ct2
import e1_tta as E
from qed_blocks import qed_ext, prop

G5 = fl2.G5

def halves(n, h):
    hat = ['Z%d' % i for i in range(1, h + 1)]; bar = ['Y%d' % i for i in range(1, n - h + 1)]
    g5half = fl2.Vtx([((Fr(c.numerator, c.denominator), Fr(0)), [G5] + list(sl), []) for (c, sl) in ct2.basis_tau(n, h, hat, bar)],
                     name='half_g5Gamma')
    plain = fl2.Vtx([((Fr(1), Fr(0)), list(ct2.basis_e(hat, bar)), [])], name='half_Gamma')
    return g5half, plain

def diagrams(n, h):
    out = []
    for order in ('g5_in', 'g5_out'):
        g5half, plain = halves(n, h)
        vin, vout = (g5half, plain) if order == 'g5_in' else (plain, g5half)
        # incoming p -> V_in (receives k1 from the other passage) -> x (absorbs q) -> V_out (gives back k1) -> pp
        line = [vout, prop({'pp': 1, 'k1': 1}), qed_ext('mu', 0), prop({'p': 1, 'k1': 1}), vin]
        out.append(fl2.Diagram([dict(closed=False, elems=line)], [], name='pen4_%d%d_%s' % (n, h, order)))
    return out

if __name__ == '__main__':
    dr.set_barred(set())
    fl2.set_ext({'p', 'pp'})
    for nh in [(1, 1), (3, 1), (3, 2), (3, 3)]:
        r = fl2.Result()
        for d in diagrams(*nh):
            fl2.evaluate_1loop(d, E.proj, E.MAXDEG, E.PATS, E.EXTV, r)
        fl2.export_wl(r.to_sympy(), 'results/e1_pen4_B%d%d.m' % nh)
        print('exported B%d%d' % nh, flush=True)
