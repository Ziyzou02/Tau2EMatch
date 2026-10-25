"""Check (c1_g0_4): one-loop on-shell d_e of a pure pseudoscalar mass insertion  V2 = gamma5  (internal insertions,
external-leg insertions with the one-loop QED vertex, and inside the external-leg self-energy), relative to the O_eD
tree.  Expected 0 (chiral rotation in 4D; all pieces UV finite at this order)."""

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
import fl2
import oed_kterm as KT
t0 = time.time()
for lab, opts in (('gamma5', [((Fr(1), Fr(0)), [fl2.G5], [])]), ('i gamma5', [((Fr(0), Fr(1)), [fl2.G5], [])])):
    acc = KT.phys1({'3': [], '2': opts, '4': []}, lab)
    print('R[phys1(%s)] =' % lab, KT.R_of(acc), flush=True)
print('time %.1f' % (time.time() - t0))
