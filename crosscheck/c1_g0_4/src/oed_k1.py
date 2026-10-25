"""One-loop MSbar counterterms of O_eD = -(i/2)(ebar sigmabar g5 e) Fbar in canonical BMHV form (fl2 subgraph machinery),
with fully D-dimensional external momenta/indices (as needed when the subgraph sits inside a two-loop diagram).
Subgraphs: (W) operator photon internal, external photon (index lam, D-dim) on the electron line (two orderings);
(X) photon across the operator with the external photon at the operator (momentum ql, barred by construction);
(S) operator photon internal, no other vertex (two-point, degree 2).
Vertex of O_eD for a photon of incoming momentum K and index b:  -(gammabar^b Kbar-slash - Kbar^b) g5  (d factored out)."""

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
from qed_blocks import qed, prop, ph

dr.set_barred(set())
fl2.set_ext(set())
G5 = fl2.G5

def oed(b, K):
    """-(gammabar^b Kbar-slash - Kbar^b) g5 ; K momentum dict (incoming photon momentum)"""
    return fl2.Vtx([((Fr(-1), Fr(0)), [('i', b, 1), ('vm', K, 1), G5], []),
                    ((Fr(1), Fr(0)), [G5], [('Vm', K, b, 1)])], name='OeD')

def show(opts, title):
    print('==', title, len(opts), 'terms')
    for (c, sl, fs) in opts:
        print('   ', c, sl, [f for f in fs if f != ('XE',)])

if __name__ == '__main__':
    # (W1): electron line (matrix order)  O(b; K=-l) S(P2 - l)? -- build as fl2 strings with loop momentum l
    # incoming electron momentum Pin = kz (generic D-dim 'soft'), external photon momentum ql (D-dim soft) at x
    hard = ('l',)
    md = {'*': 1, 'tot': 1}
    # W1: line from incoming: w (photon end, emits l) -> x (absorbs ql) -> O (absorbs l)
    #  momenta: after w: kz - l ; after x: kz + ql - l ; O absorbs photon l -> kz + ql
    elW1 = [oed('bO', {'l': 1}), prop({'kz': 1, 'ql': 1, 'l': -1}, 'm'), qed('lam'), prop({'kz': 1, 'l': -1}, 'm'), qed('bw')]
    phW = [ph('bO', 'bw', {'l': 1})]
    ctW1 = fl2._k_single(elW1, phW, {}, hard, md, True)
    show(ctW1.opts, 'W1 (O last)')
    # W2: from incoming: O (emits photon: incoming photon momentum at O is -l) -> x -> w (absorbs l)
    elW2 = [qed('bw'), prop({'kz': 1, 'ql': 1, 'l': -1}, 'm'), qed('lam'), prop({'kz': 1, 'l': -1}, 'm'), oed('bO', {'l': -1})]
    ctW2 = fl2._k_single(elW2, phW, {}, hard, md, True)
    show(ctW2.opts, 'W2 (O first)')
    # S: two-point, O and w adjacent: from incoming w (emits l) -> O (absorbs l)
    elS = [oed('bO', {'l': 1}), prop({'kz': 1, 'l': -1}, 'm'), qed('bw')]
    ctS = fl2._k_single(elS, phW, {}, hard, {'*': 2, 'tot': 2}, True)
    show(ctS.opts, 'S1 (two-point, O last)')
    elS2 = [qed('bw'), prop({'kz': 1, 'l': -1}, 'm'), oed('bO', {'l': -1})]
    ctS2 = fl2._k_single(elS2, phW, {}, hard, {'*': 2, 'tot': 2}, True)
    show(ctS2.opts, 'S2 (two-point, O first)')
