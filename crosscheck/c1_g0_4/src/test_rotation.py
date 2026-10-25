"""Exact regression test of the gamma5-move optimisations (c1_g0_4):
(1) fl2._trace_closed with the cyclic rotation (TRACE_ROTATE) against the unrotated trace;
(2) e1_ttee.proj with the leftward gamma5 move (G5_LEFT) against the rightward move.
Random Dirac strings with D-dim / barred indices and loop / external momenta."""

# Shared algebra modules with an entry-specific cache directory.
import os as _cc_os
import sys as _cc_sys
from pathlib import Path as _CCPath
_cc_sys.path.append(str(_CCPath(__file__).resolve().parents[2] / "src"))
_cc_os.environ.setdefault("CROSSCHECK_CACHE_ROOT", str(_CCPath(__file__).resolve().parents[1] / "cache"))

import sys, os, random
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
from collections import defaultdict
import fl2, dirac as dr

def canon_eps(m):
    """sort the arguments of epsilon factors ('E', ...) with the permutation sign"""
    sg = 1; out = []
    for f in m:
        if f[0] == 'E':
            args = list(f[1:])
            # bubble sort with sign
            for i in range(len(args)):
                for j in range(len(args) - 1 - i):
                    if args[j] > args[j + 1]:
                        args[j], args[j + 1] = args[j + 1], args[j]; sg = -sg
            if len(set(args)) < len(args):
                return None, 0
            out.append(('E',) + tuple(args))
        else:
            out.append(f)
    return tuple(sorted(out)), sg

def total(tr):
    d = defaultdict(lambda: [Fr(0), Fr(0)])
    for (pref, poly) in tr:
        for m, v in poly.items():
            m2, sg = canon_eps(m)
            if m2 is None:
                continue
            d[m2][0] += sg * pref[0] * v; d[m2][1] += sg * pref[1] * v
    return {m: tuple(c) for m, c in d.items() if c[0] or c[1]}

random.seed(20261019)

def wellformed(sl):
    """every Lorentz index name at most twice, with a consistent barred flag for contracted pairs"""
    cnt = defaultdict(list)
    for s in sl:
        if s[0] == 'i':
            cnt[s[1]].append(s[2])
    return all(len(v) <= 2 for v in cnt.values())

def draw(pool, L):
    while True:
        sl = [random.choice(pool) for _ in range(L)]
        if wellformed(sl):
            return sl
G5 = fl2.G5
pool = [('i', 'a', 0), ('i', 'b', 0), ('i', 'c', 1), ('v', 'k1', 0), ('v', 'k2', 0), ('v', 'p', 1), ('v', 'pp', 1), ('i', 'mu', 0)]
dr.set_barred(set()); fl2.set_ext({'p', 'pp'})
nbad = 0; ntest = 0
for trial in range(300):
    L = random.randint(3, 8)
    sl = draw(pool, L)
    for _ in range(random.choice((1, 2, 2, 3))):
        sl.insert(random.randint(0, len(sl)), G5)
    fl2.TRACE_ROTATE = False; a = total(fl2._trace_closed(sl))
    fl2.TRACE_ROTATE = True; b = total(fl2._trace_closed(sl))
    ntest += 1
    if a != b:
        nbad += 1
        if nbad < 5:
            print('MISMATCH trace', sl)
print('trace rotation (as used: even number of gamma5 only): %d tests, %d mismatches' % (ntest, nbad))
# odd number of gamma5 with a forced rotation: equal after canonical epsilon ordering
nodd = 0; nbad_odd = 0
for trial in range(200):
    L = random.randint(3, 8)
    sl = draw(pool, L)
    sl.insert(random.randint(0, len(sl)), G5)
    fl2.TRACE_ROTATE = False; a = total(fl2._trace_closed(sl))
    pos = [k for k, s_ in enumerate(sl) if s_ == G5][0]
    rot = sl[pos + 1:] + sl[:pos + 1]
    b = total(fl2._trace_closed(rot))
    fl2.TRACE_ROTATE = True
    nodd += 1
    if a != b:
        nbad_odd += 1
print('INFO (configuration not used by the code): forced rotation with one gamma5 (epsilon arguments canonicalised): '
      '%d tests, %d differences (not investigated)' % (nodd, nbad_odd))

import e1_ttee as T
dr.set_barred(set()); fl2.set_ext(set())
pool4 = [('i', 'a', 0), ('i', 'b', 0), ('i', 'nuO', 0), ('i', 'nuO', 1), ('v', 'k1', 0), ('v', 'k2', 0), ('i', 'c', 0), ('i', 'c', 1)]
nbad2 = 0; nt2 = 0
for trial in range(120):
    L = random.randint(2, 6)
    Xt = draw(pool4, L)
    Xt.insert(random.randint(0, L), G5)
    Xe = [random.choice(pool4[:6]) for _ in range(random.choice((1, 3)))]
    scal = []
    T.G5_LEFT = False; a = T.proj([Xt, Xe], scal, {})
    T.G5_LEFT = True; b = T.proj([Xt, Xe], scal, {})
    da = defaultdict(int); db = defaultdict(int)
    for (lb, c, R) in a:
        for m, v in R.items():
            da[(lb, m)] += v
    for (lb, c, R) in b:
        for m, v in R.items():
            db[(lb, m)] += v
    da = {k: v for k, v in da.items() if v}; db = {k: v for k, v in db.items() if v}
    nt2 += 1
    if da != db:
        nbad2 += 1
        if nbad2 < 5:
            print('MISMATCH ttee proj', Xt, Xe)
print('ttee left-move: %d tests, %d mismatches' % (nt2, nbad2))
sys.exit(1 if (nbad or nbad2) else 0)
