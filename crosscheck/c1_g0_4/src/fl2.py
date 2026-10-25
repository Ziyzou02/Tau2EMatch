"""
fl2: two-loop MSbar renormalisation engine (forest formula with infrared rearrangement), c1_g0_4 check.

Method
------
* Infrared rearrangement (IRR): every fermion propagator has the auxiliary mass M = 1 in its denominator only,
  numerators are massless except for an optional physical-mass insertion (first order); photons are massless and
  carry loop momenta only (external momenta are routed through fermion lines).  UV counterterms are polynomial
  in external momenta / masses, so the requested Taylor coefficients of the UV poles are IR-regulator independent;
  M-dependent subdivergences are subtracted consistently because the subgraph counterterms are computed with the
  same propagators (forest formula).
* Two-loop diagrams are 'theta' graphs: every line carries +-k1, +-k2 or +-(k1+k2) (+ external momenta).  The three
  one-loop subgraphs are the cycles A u C, B u C, A u B of the chains A(k1), B(k2), C(k1+k2).
* Subgraph counterterm -K(gamma): Taylor expansion of gamma in its external momenta to its degree of divergence,
  one-loop tensor reduction, elimination of all contracted index pairs on the open Dirac strings (BMHV rules, gamma5
  moved to the right), MSbar pole part of the coefficient of every uncontracted string.  Two-string subgraphs
  (four-fermion type) are projected on the antisymmetrised BMHV basis Btilde_{n,h} (ct2.py) before K.
* Dirac traces / contractions: dirac.py (validated engine of the parent check); O(D) tensor reduction: weingarten.py.
* Loop measure: each loop d^Dk/(2pi)^D -> (i/16pi^2) e^{gamma eps} J,  J = int d^Dk/(i pi^{D/2}) (Minkowski);
  the factor 1/(16 pi^2) per loop and the couplings are factored out by the caller, the factor i per loop is kept.
Conventions: ../../conventions.md (vertex -i e Q gamma, fermion i(k+m)/(k^2-m^2), photon -i g/k^2, Feynman gauge).
"""

# Shared algebra modules with an entry-specific cache directory.
import os as _cc_os
import sys as _cc_sys
from pathlib import Path as _CCPath
_cc_sys.path.append(str(_CCPath(__file__).resolve().parents[2] / "src"))
_cc_os.environ.setdefault("CROSSCHECK_CACHE_ROOT", str(_CCPath(__file__).resolve().parents[1] / "cache"))

import sys, os, itertools, functools, time
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
from collections import defaultdict
import sympy as sp
import dirac as dr
import weingarten as wg
import gser

Dsym = sp.Symbol('D')
eps = sp.Symbol('eps')
G5 = ('g5',)
HARD_ALL = ('k1', 'k2', 'l', 'kz')

# ============================================================================ complex Fractions
def cmul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])

def cadd(a, b):
    return (a[0] + b[0], a[1] + b[1])

def cscale(a, s):
    return (a[0] * s, a[1] * s)

ONE = (Fr(1), Fr(0)); IU = (Fr(0), Fr(1))

# ============================================================================ momenta
def madd(*ds):
    out = defaultdict(int)
    for d in ds:
        for k, v in d.items():
            out[k] += v
    return {k: v for k, v in out.items() if v}

def mscale(d, c):
    return {k: v * c for k, v in d.items() if v * c}

def msub(d, sub):
    out = defaultdict(int)
    for b, c in d.items():
        if b in sub:
            for b2, c2 in sub[b].items():
                out[b2] += c * c2
        else:
            out[b] += c
    return {k: v for k, v in out.items() if v}

def mkey(d):
    it = sorted(d.items())
    if it and it[0][1] < 0:
        it = [(k, -v) for k, v in it]
    return tuple(it)

def mhard(d, hard):
    return {k: v for k, v in d.items() if k in hard}

def msoft(d, hard):
    return {k: v for k, v in d.items() if k not in hard}

# ============================================================================ element building blocks
# A term is a dict:  c (complex Fr), sl (tuple of slot tuples, one per string position), sc (tuple of factors),
# dn (tuple of denominators ('T'|'Q', mkey)), od (tuple sorted (var, degree))
# Elements are objects with .materialize(sub, hard, maxdeg) -> list of (c, slots(list), scal(list), dens(list), orders(dict))

def slash(mom, flag=0):
    """list of (coef, slot)"""
    return [(Fr(c), ('v', b, flag)) for b, c in sorted(mom.items())]

def comp(mom, idx, flag=0):
    """list of (coef, factor V)"""
    return [(Fr(c), ('V', b, idx, flag)) for b, c in sorted(mom.items())]

def sprod(m1, m2, barred=False):
    """list of (coef, factor) for m1.m2"""
    out = []
    for a, ca in sorted(m1.items()):
        for b, cb in sorted(m2.items()):
            x, y = sorted((a, b))
            out.append((Fr(ca * cb), ('B' if barred else 'S', x, y)))
    return out

def deg_of(mom, hard):
    """orders dict contributed by one power of the soft part of mom (linear form): returns list of (coef, var)"""
    return [(Fr(c), b) for b, c in sorted(mom.items()) if b not in hard]

def prune(orders, maxdeg):
    for v, n in orders.items():
        if v in ('omega', 'tot', '*'):
            continue
        if n > maxdeg.get(v, maxdeg.get('*', 0)):
            return False
    if sum(orders.values()) > maxdeg.get('tot', 99):
        return False
    return True

class Prop:
    """fermion propagator  i (K-slash [+ m]) / (K^2 - M^2),  M = aux (1 or 0)"""
    kind = 'S'
    def __init__(self, mom, aux=1, mphys=None, name=None):
        self.mom = dict(mom); self.aux = aux; self.mphys = mphys; self.name = name
    def materialize(self, sub, hard, maxdeg):
        K = msub(self.mom, sub)
        L = mhard(K, hard); E = msoft(K, hard)
        out = []
        # numerator options
        nums = []
        for c, s in slash(L):
            nums.append((c, [s], [], {}))
        for c, s in slash(E):
            nums.append((c, [s], [], {s[1]: 1}))
        if self.mphys is not None:
            nums.append((Fr(1), [], [], {self.mphys: 1}))
        # denominator expansion: 1/((L+E)^2 - M^2) = sum_n (-1)^n X^n / (L^2-M^2)^{n+1},  X = 2 L.E + E^2
        Xt = []   # list of (coef, factor, orders)
        for c, f in sprod(L, E):
            Xt.append((2 * c, f, {(f[2] if f[1] in hard else f[1]): 1}))
        for c, f in sprod(E, E):
            od = defaultdict(int); od[f[1]] += 1; od[f[2]] += 1
            Xt.append((c, f, dict(od)))
        dk = ('T' if self.aux else 'Q', mkey(L))
        dens_opts = [(Fr(1), [], [dk], {})]
        if E:
            cur = [(Fr(1), [], {})]
            for n in range(1, 8):
                new = []
                for (c0, fs, od) in cur:
                    for (c1, f, od1) in Xt:
                        o2 = dict(od)
                        for v, k in od1.items():
                            o2[v] = o2.get(v, 0) + k
                        if prune(o2, maxdeg):
                            new.append((c0 * c1, fs + [f], o2))
                if not new:
                    break
                for (c0, fs, od) in new:
                    dens_opts.append(((-1) ** n * c0, fs, [dk] * (n + 1), od))
                cur = new
        for (cn, sn, fn, on) in nums:
            for (cd, fd, dd, od) in dens_opts:
                o2 = dict(on)
                for v, k in od.items():
                    o2[v] = o2.get(v, 0) + k
                if prune(o2, maxdeg):
                    out.append(((Fr(0), cn * cd), list(sn), list(fn) + list(fd), list(dd), o2))   # const i
        return out

class Vtx:
    """matrix vertex: terms list of (complex coef, slot-templates, factor-templates)
    templates: ('i', idx, flag) | ('g5',) | ('vm', momdict, flag) ; factors: ('Vm', momdict, idx, flag) | plain factors"""
    kind = 'V'
    def __init__(self, terms, name=None):
        self.terms = terms; self.name = name
    def materialize(self, sub, hard, maxdeg):
        out = []
        for (c, sls, fcs) in self.terms:
            branches = [(c, [], [], {})]
            for s in sls:
                if s[0] == 'vm':
                    K = msub(s[1], sub)
                    nb = []
                    for (cc, sl, fs, od) in branches:
                        for (c1, s1) in slash(K, s[2]):
                            o2 = dict(od)
                            if s1[1] not in hard:
                                o2[s1[1]] = o2.get(s1[1], 0) + 1
                            nb.append((cscale(cc, c1), sl + [s1], fs, o2))
                    branches = nb
                else:
                    branches = [(cc, sl + [s], fs, od) for (cc, sl, fs, od) in branches]
            for f in fcs:
                if f[0] == 'Vm':
                    K = msub(f[1], sub)
                    nb = []
                    for (cc, sl, fs, od) in branches:
                        for (c1, f1) in comp(K, f[2], f[3]):
                            o2 = dict(od)
                            if f1[1] not in hard:
                                o2[f1[1]] = o2.get(f1[1], 0) + 1
                            nb.append((cscale(cc, c1), sl, fs + [f1], o2))
                    branches = nb
                elif f[0] == 'Sm':     # ('Sm', mom1, mom2, barred)
                    K1 = msub(f[1], sub); K2 = msub(f[2], sub)
                    nb = []
                    for (cc, sl, fs, od) in branches:
                        for (c1, f1) in sprod(K1, K2, f[3]):
                            o2 = dict(od)
                            for v in (f1[1], f1[2]):
                                if v not in hard:
                                    o2[v] = o2.get(v, 0) + 1
                            nb.append((cscale(cc, c1), sl, fs + [f1], o2))
                    branches = nb
                else:
                    branches = [(cc, sl, fs + [f], od) for (cc, sl, fs, od) in branches]
            for (cc, sl, fs, od) in branches:
                if prune(od, maxdeg):
                    out.append((cc, sl, fs, [], od))
        return out

_KMODE = {}
# covariant gauge parameter of the QED photon propagator  -i [g - (1 - xi) k k / k^2] / k^2  (env FL2_XI; default 1)
XI = Fr(os.environ.get('FL2_XI', '1'))

class Photon:
    """photon line between index a (one end) and b (other end); momentum mom (loop momenta only).
    kind 'qed': -i g_ab / k^2 ;  kind 'contact' (d^mu F_{mu nu} of an operator at end a): -i (g_ab - k_a k_b/k^2)"""
    kind = 'P'
    def __init__(self, a, b, mom, kind='qed', name=None):
        self.a = a; self.b = b; self.mom = dict(mom); self.pk = kind; self.name = name
    def materialize(self, sub, hard, maxdeg):
        K = msub(self.mom, sub)
        if _KMODE.get('zero_soft'):
            K = mhard(K, hard)
        else:
            assert not msoft(K, hard), 'photon carries soft momentum %s' % K
        dt = 'T' if _KMODE.get('massive_photons') else 'Q'
        g = ('G',) + tuple(sorted((self.a, self.b))) + (0,)
        out = []
        if self.pk == 'qed':
            out.append(((Fr(0), Fr(-1)), [], [g], [(dt, mkey(K))], {}))
            if XI != 1:
                # + i (1 - xi) k_a k_b / (k^2)^2   (IR safe: the numerator supplies k^2)
                for (c1, f1) in comp(K, self.a, 0):
                    for (c2, f2) in comp(K, self.b, 0):
                        out.append(((Fr(0), (1 - XI) * c1 * c2), [], [f1, f2], [(dt, mkey(K)), (dt, mkey(K))], {}))
        else:
            out.append(((Fr(0), Fr(-1)), [], [g], [], {}))
            for (c1, f1) in comp(K, self.a, 0):
                for (c2, f2) in comp(K, self.b, 0):
                    out.append(((Fr(0), c1 * c2), [], [f1, f2], [(dt, mkey(K))], {}))
        return out

class CTElem:
    """counterterm element produced by K(gamma): fixed list of (complex coef, slots, factors) in terms of basic vectors
    (subgraph external momenta already expressed), with soft-degree bookkeeping"""
    kind = 'V'
    def __init__(self, opts, name=None):
        self.opts = opts; self.name = name
    def materialize(self, sub, hard, maxdeg):
        out = []
        for (c, sl, fs) in self.opts:
            od = {}
            for s in sl:
                if s[0] == 'v' and s[1] not in hard:
                    od[s[1]] = od.get(s[1], 0) + 1
            for f in fs:
                if f[0] == 'V' and f[1] not in hard:
                    od[f[1]] = od.get(f[1], 0) + 1
                if f[0] in ('S', 'B'):
                    for v in (f[1], f[2]):
                        if v not in hard:
                            od[v] = od.get(v, 0) + 1
                if f[0] == 'M':
                    od[f[1]] = od.get(f[1], 0) + 1
            if prune(od, maxdeg):
                fs2 = [f for f in fs if f[0] != 'M']
                out.append((c, list(sl), fs2, [], od))
        return out

# ============================================================================ products of element options
def product(elem_opts, maxdeg):
    """elem_opts: list (per element) of option lists; returns list of (c, slots, scal, dens, orders)"""
    cur = [(ONE, [], [], [], {})]
    for opts in elem_opts:
        new = []
        for (c0, s0, f0, d0, o0) in cur:
            for (c1, s1, f1, d1, o1) in opts:
                o2 = dict(o0)
                for v, k in o1.items():
                    o2[v] = o2.get(v, 0) + k
                if not prune(o2, maxdeg):
                    continue
                c = cmul(c0, c1)
                if c[0] == 0 and c[1] == 0:
                    continue
                new.append((c, s0 + s1, f0 + f1, d0 + d1, o2))
        cur = new
    return cur

# ============================================================================ gamma5 normalisation & contraction elimination
def is_barred_slot(s):
    if s[0] == 'i':
        return s[2] == 1 or s[1] in dr.BARRED
    if s[0] == 'v':
        return s[2] == 1
    return False

def with_flag(s, f):
    if f and s[0] in ('i', 'v'):
        return (s[0], s[1], 1)
    return s

def g5_right(slots):
    """move all gamma5 to the right end; returns list of (int coef, slots_without_g5, n_g5 mod 2)"""
    terms = [(1, list(slots))]
    out = []
    while terms:
        c, sl = terms.pop()
        if G5 not in sl:
            out.append((c, sl, 0)); continue
        # rightmost g5 that has a non-g5 slot to its right
        pos = [k for k, s in enumerate(sl) if s == G5]
        k = pos[-1]
        if k == len(sl) - 1:
            # all g5 at the end? check others
            rest = sl[:k]
            if G5 in rest:
                # move the next one
                k2 = [j for j, s in enumerate(rest) if s == G5][-1]
                if k2 == k - 1:
                    # g5 g5 = 1
                    terms.append((c, sl[:k2] + sl[k + 1:]))
                    continue
                k = k2
            else:
                out.append((c, sl[:k], 1)); continue
        a = sl[k + 1]
        if a == G5:
            terms.append((c, sl[:k] + sl[k + 2:])); continue
        if is_barred_slot(a):
            terms.append((-c, sl[:k] + [a, G5] + sl[k + 2:]))
        else:
            # g5 a = a g5 - 2 abar g5
            terms.append((c, sl[:k] + [a, G5] + sl[k + 2:]))
            terms.append((-2 * c, sl[:k] + [with_flag(a, 1), G5] + sl[k + 2:]))
    return out

def _contract_pair_in_string(sl, i, j, f):
    """gamma^rho X gamma_rho with rho of flag f at positions i<j; returns list of (coef, slots, Dpow)"""
    X = sl[i + 1:j]
    pre = sl[:i]; post = sl[j + 1:]
    def rec(X):
        if not X:
            return [(4, [], 0)] if f else [(1, [], 1)]
        a1 = X[0]; Xr = X[1:]
        res = [(2, Xr + [with_flag(a1, f)], 0)]
        for (c, s, dp) in rec(Xr):
            res.append((-c, [a1] + s, dp))
        return res
    return [(c, pre + s + post, dp) for (c, s, dp) in rec(X)]

def canon_strings(c, strings, scal):
    """eliminate contracted indices on strings (list of slot lists) and in factors.
    returns list of (c (complex), strings (list), scal (tuple)) with D powers as ('D',) factors in scal.
    gamma5 moved to the right end of every string (marker G5 appended)."""
    # gamma5 normalisation per string
    items = [(c, [], list(scal))]
    for st in strings:
        new = []
        for (cc, sts, sc) in items:
            for (k, s2, n5) in g5_right(st):
                new.append((cscale(cc, k), sts + [s2 + ([G5] if n5 else [])], sc))
        items = new
    out = []
    stack = items
    while stack:
        cc, sts, sc = stack.pop()
        if cc[0] == 0 and cc[1] == 0:
            continue
        # 1) substitute G / V factors whose index sits in a string slot
        idx_pos = {}
        for si, st in enumerate(sts):
            for k, s in enumerate(st):
                if s[0] == 'i':
                    idx_pos.setdefault(s[1], []).append((si, k))
        done = False
        for fi, f in enumerate(sc):
            if f[0] == 'G':
                for (x, y) in ((f[1], f[2]), (f[2], f[1])):
                    if x in idx_pos and x != y:
                        si, k = idx_pos[x][0]
                        s = sts[si][k]
                        st2 = list(sts[si]); st2[k] = ('i', y, 1 if (s[2] or f[3]) else 0)
                        sts2 = list(sts); sts2[si] = st2
                        stack.append((cc, sts2, sc[:fi] + sc[fi + 1:])); done = True; break
                    if x in idx_pos and x == y:
                        raise RuntimeError('self metric with string index')
                if done:
                    break
            elif f[0] == 'V' and f[2] in idx_pos:
                si, k = idx_pos[f[2]][0]
                s = sts[si][k]
                st2 = list(sts[si]); st2[k] = ('v', f[1], 1 if (s[2] or f[3]) else 0)
                sts2 = list(sts); sts2[si] = st2
                stack.append((cc, sts2, sc[:fi] + sc[fi + 1:])); done = True; break
        if done:
            continue
        # 2) contracted pair inside one string
        for x, pl in idx_pos.items():
            if len(pl) == 2 and pl[0][0] == pl[1][0]:
                si = pl[0][0]; i, j = sorted((pl[0][1], pl[1][1]))
                st = sts[si]
                f = 1 if (st[i][2] or st[j][2] or x in dr.BARRED) else 0
                # strip a trailing G5 marker (it is at the end, outside the pair)
                for (k, s2, dp) in _contract_pair_in_string(st, i, j, f):
                    sts2 = list(sts); sts2[si] = s2
                    stack.append((cscale(cc, Fr(k)), sts2, sc + [('D',)] * dp))
                done = True; break
            if len(pl) > 2:
                raise RuntimeError('index %s appears %d times' % (x, len(pl)))
        if done:
            continue
        # 3) contract remaining scalar factors
        for m, v in dr.contract(list(sc), 1).items():
            out.append((cscale(cc, Fr(v)), sts, m))
    return out

# ============================================================================ Laurent helpers
@functools.lru_cache(maxsize=None)
def T1ser(a, top):
    """MSbar-normalised one-loop massive tadpole  e^{gamma eps} int d^Dk/(i pi^{D/2}) 1/(k^2-1)^a  as gser.Ser"""
    if a <= 0:
        return gser.Ser({}, top)
    # (-1)^a Gamma(a - D/2)/Gamma(a),  a - D/2 = a - 2 + eps
    s = gser.gamma_prod([(a - 2, 1, 1)], 1, top) * (sp.Integer(-1) ** a / sp.factorial(a - 1))
    return s

@functools.lru_cache(maxsize=None)
def rat_ser(expr_str, top):
    """Laurent expansion of a rational function of D (and possibly I) at D = 4 - 2 eps, exact, up to eps^top"""
    expr = sp.together(sp.sympify(expr_str))
    num, den = sp.fraction(expr)
    pn = sp.Poly(sp.expand(num.subs(Dsym, 4 - 2 * eps)), eps)
    pd = sp.Poly(sp.expand(den.subs(Dsym, 4 - 2 * eps)), eps)
    # lowest powers
    def lowest(p):
        cs = p.all_coeffs()[::-1]
        for k, c in enumerate(cs):
            if c != 0:
                return k
        return None
    ln = lowest(pn); ld = lowest(pd)
    if ln is None:
        return gser.Ser({}, top)
    # num = eps^ln * a(eps), den = eps^ld * b(eps), b(0) != 0
    a = [c for c in pn.all_coeffs()[::-1]][ln:]
    b = [c for c in pd.all_coeffs()[::-1]][ld:]
    shift = ln - ld
    n = top - shift + 1
    if n <= 0:
        return gser.Ser({}, top)
    # power series a/b to n terms
    q = []
    for k in range(n):
        s = a[k] if k < len(a) else 0
        for j in range(1, min(k, len(b) - 1) + 1):
            s -= b[j] * q[k - j]
        q.append(sp.expand(s / b[0]))
    return gser.Ser({k + shift: q[k] for k in range(n) if q[k] != 0}, top)

# ============================================================================ one-loop vacuum tensor reduction
def reduce_one_loop(c, strings, scal, dens, lname):
    """integrate over the single loop momentum lname: returns list of (complex c, strings, scal, intkey, ratD)
    where intkey = ('T1', a) massive tadpole power (massless pieces dropped), ratD = sympy rational in D"""
    # collect occurrences of lname
    occ = []; newstr = []; newsc = []
    cnt = [0]
    def fresh():
        cnt[0] += 1
        return '_t%d' % cnt[0]
    for st in strings:
        s2 = []
        for s in st:
            if s[0] == 'v' and s[1] == lname:
                nm = fresh(); occ.append((lname, nm)); s2.append(('i', nm, s[2]))
            else:
                s2.append(s)
        newstr.append(s2)
    l2pow = 0
    for f in scal:
        if f[0] == 'V' and f[1] == lname:
            nm = fresh(); occ.append((lname, nm)); newsc.append(('G',) + tuple(sorted((nm, f[2]))) + (f[3],))
        elif f[0] in ('S', 'B') and lname in (f[1], f[2]):
            if f[1] == lname and f[2] == lname:
                if f[0] == 'S':
                    l2pow += 1
                else:
                    a = fresh(); b = fresh(); occ += [(lname, a), (lname, b)]
                    newsc.append(('G',) + tuple(sorted((a, b))) + (1,))
            else:
                other = f[2] if f[1] == lname else f[1]
                nm = fresh(); occ.append((lname, nm)); newsc.append(('V', other, nm, 1 if f[0] == 'B' else 0))
        else:
            newsc.append(f)
    # denominators
    nT = sum(1 for d in dens if d[0] == 'T' and d[1] == mkey({lname: 1}))
    nQ = sum(1 for d in dens if d[0] == 'Q' and d[1] == mkey({lname: 1}))
    other_d = [d for d in dens if d[1] != mkey({lname: 1})]
    assert not other_d, other_d
    out = []
    for idxp, coefs in wg.tensor_reduce(occ):
        gs = [('G',) + tuple(sorted(p)) + (0,) for p in idxp]
        for vp, w in coefs.items():
            n2 = l2pow + len(vp)
            # (l^2)^n2 / ((l^2-1)^nT (l^2)^nQ): partial fractions -> massive tadpoles only (massless scaleless)
            net = n2 - nQ
            if net >= 0:
                # (l^2)^net / (l^2-1)^nT = sum_j binom(net,j) (l^2-1)^{j-nT}
                for j in range(0, net + 1):
                    pw = nT - j
                    if pw <= 0:
                        continue
                    out.append((c, newstr, newsc + gs, ('T1', pw), w * sp.binomial(net, j)))
            else:
                # 1/((x-1)^a x^b), b = -net > 0
                for (cf, aa, bb) in pfrac(nT, -net):
                    if bb == 0 and aa > 0:
                        out.append((c, newstr, newsc + gs, ('T1', aa), w * cf))
    return out

@functools.lru_cache(maxsize=None)
def pfrac(a, b):
    """1/((x-1)^a x^b) = sum cf/((x-1)^aa x^bb) with aa*bb = 0 (aa, bb >= 0); tuple of (sympy coef, aa, bb)"""
    if a <= 0 and b <= 0:
        raise ValueError
    if a == 0:
        return ((sp.Integer(1), 0, b),)
    if b == 0:
        return ((sp.Integer(1), a, 0),)
    # 1/((x-1)^a x^b) = 1/((x-1)^a x^(b-1)) * [1/(x-1) - 1/x] ... = pf(a+1, b-1) - pf(a, b-1)... use
    # 1/((x-1) x) = 1/(x-1) - 1/x  =>  1/((x-1)^a x^b) = 1/((x-1)^a x^(b-1)) * 1/x
    #   with 1/((x-1)^a x) = 1/((x-1)^(a-1)) * [1/(x-1) - 1/x] / 1 ... recursive on a+b
    out = defaultdict(lambda: sp.Integer(0))
    # 1/((x-1)^a x^b) = [1/((x-1)^a x^(b-1)) - 1/((x-1)^(a-1) x^b)]   since 1/(x-1) - 1/x = 1/((x-1)x)
    for (c, aa, bb) in pfrac(a, b - 1):
        out[(aa, bb)] += c
    for (c, aa, bb) in pfrac(a - 1, b):
        out[(aa, bb)] -= c
    return tuple((sp.nsimplify(v), k[0], k[1]) for k, v in out.items() if v != 0)

# ============================================================================ external vectors (4-dimensional)
EXT = set()          # names of external (barred) basic vectors, set by the caller

def set_ext(names):
    EXT.clear(); EXT.update(names)

def _is_ext(v):
    return v in EXT

# patch helpers so that every product / component involving an external vector is barred
def slash(mom, flag=0):
    return [(Fr(c), ('v', b, 1 if (flag or b in EXT) else 0)) for b, c in sorted(mom.items())]

def comp(mom, idx, flag=0):
    return [(Fr(c), ('V', b, idx, 1 if (flag or b in EXT) else 0)) for b, c in sorted(mom.items())]

def sprod(m1, m2, barred=False):
    out = []
    for a, ca in sorted(m1.items()):
        for b, cb in sorted(m2.items()):
            x, y = sorted((a, b))
            out.append((Fr(ca * cb), ('B' if (barred or a in EXT or b in EXT) else 'S', x, y)))
    return out

# ============================================================================ diagrams
class Diagram:
    """strings: list of dict(closed=bool, elems=[...]) (matrix order); photons: list of Photon; const complex;
    extra: list of element-like objects contributing scalar factors (e.g. CT photon-line insertions)"""
    def __init__(self, strings, photons, const=ONE, extra=(), name=''):
        self.strings = strings; self.photons = photons; self.const = const; self.extra = list(extra); self.name = name

def string_terms(elems, sub, hard, maxdeg):
    return product([e.materialize(sub, hard, maxdeg) for e in elems], maxdeg)

def diagram_terms(diag, sub, hard, maxdeg, patterns):
    """list of (c, [slots per string], scal, dens, orders) with orders in patterns (list of dicts)"""
    parts = []
    for st in diag.strings:
        parts.append(string_terms(st['elems'], sub, hard, maxdeg))
    ph = product([p.materialize(sub, hard, maxdeg) for p in diag.photons + diag.extra], maxdeg)
    cur = [(diag.const, [], list(), list(), {})]
    for P in parts + [ph]:
        new = []
        is_string = P is not ph
        for (c0, s0, f0, d0, o0) in cur:
            for (c1, s1, f1, d1, o1) in P:
                o2 = dict(o0)
                for v, k in o1.items():
                    o2[v] = o2.get(v, 0) + k
                if not prune(o2, maxdeg):
                    continue
                new.append((cmul(c0, c1), s0 + ([s1] if is_string else []), f0 + f1, d0 + d1, o2))
        cur = new
    pats = [tuple(sorted((k, v) for k, v in p.items() if v)) for p in patterns]
    return [t for t in cur if tuple(sorted((k, v) for k, v in t[4].items() if v)) in pats]

# ============================================================================ traces
_TRC = {}
def trace_closed(slots):
    """tr[slots] (slots may contain several gamma5).  returns list of (complex prefactor, poly dict) (cached)"""
    key = tuple(slots)
    if key in _TRC:
        return _TRC[key]
    r = _trace_closed(slots)
    if len(_TRC) < 200000:
        _TRC[key] = r
    return r

TRACE_ROTATE = True

def _g5_cost(sl):
    """number of unbarred slots the gamma5's of sl cross in g5_right (each crossing doubles the terms)"""
    cost = 0; cnt = 0
    for s in reversed(sl):
        if s == G5:
            cost += cnt
        elif not is_barred_slot(s):
            cnt += 1
    return cost

def _trace_rotate(slots):
    """cyclic rotation of a trace (BMHV traces are cyclic) ending at the gamma5 that minimises the g5_right moves"""
    pos = [k for k, s in enumerate(slots) if s == G5]
    if not pos or len(pos) % 2:
        return list(slots)            # odd number of gamma5: keep the original (epsilon-tensor argument order)
    best = None
    for k in pos:
        rot = list(slots[k + 1:]) + list(slots[:k + 1])
        c = _g5_cost(rot)
        if best is None or c < best[0]:
            best = (c, rot)
    return best[1]

def _trace_closed(slots):
    out = []
    for (k, sl, n5) in g5_right(_trace_rotate(slots) if TRACE_ROTATE else list(slots)):
        if n5:
            T = dr.trace_g5(sl)                       # tr[g5 sl] / (-(i/6)) ;  tr[sl g5] = tr[g5 sl]
            if T:
                out.append(((Fr(0), Fr(-k, 6)), T))
        else:
            T = dr.trace_nog5(sl)
            if T:
                out.append(((Fr(k), Fr(0)), T))
    return out

def poly_mul_contract(p1, p2):
    out = defaultdict(int)
    for m1, c1 in p1.items():
        for m2, c2 in p2.items():
            for k, v in dr.contract(list(m1) + list(m2), c1 * c2).items():
                out[k] += v
    return {k: v for k, v in out.items() if v}

# ============================================================================ vacuum tensor reduction (generic)
_VR = {}
def vac_reduce(mono, loops):
    """mono: tuple of scalar factors.  Integrate the loop momenta `loops` isotropically (common O(D)).
    returns list of (sympy coef, inv(dict pair->power), rest(tuple factors: D, external invariants, dens, markers))"""
    inv = defaultdict(int); occ = []; extra = []; rest = []
    n = [0]
    def fresh():
        n[0] += 1
        return '_v%d' % n[0]
    for f in mono:
        t = f[0]
        if t in ('S', 'B') and (f[1] in loops or f[2] in loops):
            a, b = f[1], f[2]
            if a in loops and b in loops:
                if t == 'S':
                    inv[tuple(sorted((a, b)))] += 1
                else:
                    i1, i2 = fresh(), fresh()
                    occ += [(a, i1), (b, i2)]
                    extra.append(('G',) + tuple(sorted((i1, i2))) + (1,))
            else:
                L, X = (a, b) if a in loops else (b, a)
                i1 = fresh(); occ.append((L, i1))
                extra.append(('V', X, i1, 1 if (t == 'B' or X in EXT) else 0))
        elif t == 'V' and f[1] in loops:
            i1 = fresh(); occ.append((f[1], i1))
            extra.append(('G',) + tuple(sorted((i1, f[2]))) + (f[3],))
        elif t == 'E' and any(s[0] == 'v' and s[1] in loops for s in f[1:]):
            sl = []
            for s in f[1:]:
                if s[0] == 'v' and s[1] in loops:
                    i1 = fresh(); occ.append((s[1], i1)); sl.append(('i', i1))
                else:
                    sl.append(s)
            extra.append(('E',) + tuple(sl))
        else:
            rest.append(f)
    key = (tuple(occ), tuple(extra))
    if key not in _VR:
        res = []
        for idxp, coefs in wg.tensor_reduce(list(occ)):
            gs = [('G',) + tuple(sorted(p)) + (0,) for p in idxp]
            C = dr.contract(list(extra) + gs, 1)
            if not C:
                continue
            for m, v in C.items():
                for vp, w in coefs.items():
                    res.append((w * v, vp, m))
        _VR[key] = res
    out = []
    for (w, vp, m) in _VR[key]:
        inv2 = dict(inv)
        for pr in vp:
            pr = tuple(sorted(pr))
            inv2[pr] = inv2.get(pr, 0) + 1
        out.append((w, inv2, tuple(rest) + tuple(m)))
    return out

# ============================================================================ integral keys
def chain_info(dens_keys):
    """dens_keys: set of mkeys (momenta of denominators, loop momenta k1,k2 only).  returns s with
    third chain k1 + s k2 (or None if absent)"""
    s = None
    for k in dens_keys:
        d = dict(k)
        if 'k1' in d and 'k2' in d:
            s2 = d['k1'] * d['k2']
            if s is not None and s2 != s:
                raise RuntimeError('inconsistent third chain')
            s = s2
    return s

def chain_terms(n, a, b, mass_ok=True):
    """x^n / ((x-1)^a x^b) -> list of (sympy coef, mass, power) ; power<=0 means numerator (x - mass)^(-power)"""
    out = []
    net = n - b
    if net >= 0:
        if a == 0:
            out.append((sp.Integer(1), 0, -net))
        else:
            for j in range(0, net + 1):
                out.append((sp.binomial(net, j), 1, a - j))
    else:
        if a == 0:
            out.append((sp.Integer(1), 0, -net))
        else:
            for (cf, aa, bb) in pfrac(a, -net):
                if aa > 0:
                    out.append((cf, 1, aa))
                else:
                    out.append((cf, 0, bb))
    return out

def keys_two_loop(inv, dens):
    """inv: dict (pair)->power for pairs of k1,k2 ; dens: list of ('T'|'Q', mkey). returns list of (coef, key)
    key = ('J2', s, (m1,a1),(m2,a2),(m3,a3)) ; chain3 = k1 + s k2"""
    dk = set(d[1] for d in dens)
    s = chain_info(dk)
    if s is None:
        s = 1
    ks = {mkey({'k1': 1}): 0, mkey({'k2': 1}): 1, mkey({'k1': 1, 'k2': s}): 2}
    A = [0, 0, 0]; B = [0, 0, 0]
    for (t, k) in dens:
        if k not in ks:
            raise RuntimeError('denominator %s not on a chain (s=%s)' % (k, s))
        if t == 'T':
            A[ks[k]] += 1
        else:
            B[ks[k]] += 1
    # numerator invariants: x1 = k1^2, x2 = k2^2, k1.k2 = s (x3 - x1 - x2)/2
    n11 = inv.get(('k1', 'k1'), 0); n22 = inv.get(('k2', 'k2'), 0); n12 = inv.get(('k1', 'k2'), 0)
    out = []
    # expand (k1.k2)^n12 = (s/2)^n12 (x3 - x1 - x2)^n12
    for j3 in range(n12 + 1):
        for j1 in range(n12 - j3 + 1):
            j2 = n12 - j3 - j1
            cf = sp.Rational(s, 2) ** n12 * sp.factorial(n12) / (sp.factorial(j1) * sp.factorial(j2) * sp.factorial(j3)) \
                * (-1) ** (j1 + j2)
            N = [n11 + j1, n22 + j2, j3]
            lists = [chain_terms(N[i], A[i], B[i]) for i in range(3)]
            for c1, m1, a1 in lists[0]:
                for c2, m2, a2 in lists[1]:
                    for c3, m3, a3 in lists[2]:
                        out.append((cf * c1 * c2 * c3, ('J2', s, (m1, a1), (m2, a2), (m3, a3))))
    return out

def keys_one_loop(inv, dens, l):
    nT = sum(1 for d in dens if d[0] == 'T'); nQ = sum(1 for d in dens if d[0] == 'Q')
    for d in dens:
        assert d[1] == mkey({l: 1}), (d, l)
    n = inv.get((l, l), 0)
    out = []
    for cf, m, a in chain_terms(n, nT, nQ):
        if m == 1 and a > 0:
            out.append((cf, ('T1', a)))
    return out

# ============================================================================ accumulation
class Acc:
    """accumulates  sum coef(D) * key  per projection label; coef stored as dict D-power -> complex Fraction over
    a sympy rational prefactor (grouped)"""
    def __init__(self):
        self.d = defaultdict(lambda: defaultdict(lambda: sp.Integer(0)))
    def add(self, label, key, coef):
        self.d[label][key] += coef
    def merge(self, other, scale=1):
        for lb, dd in other.d.items():
            for k, v in dd.items():
                self.d[lb][k] += v * scale
    def simplify(self):
        for lb in self.d:
            for k in list(self.d[lb]):
                self.d[lb][k] = sp.factor(sp.together(self.d[lb][k]))
                if self.d[lb][k] == 0:
                    del self.d[lb][k]

def mono_to_sympy(m, extvals):
    """scalar factors of a monomial (after integration) -> sympy factor; extvals maps ('B',a,b) etc. to sympy"""
    r = sp.Integer(1)
    for f in m:
        if f == ('D',):
            r *= Dsym
        elif f == ('XE',):
            r *= 2 / (4 - Dsym)
        elif f[0] in ('S', 'B'):
            key = (f[0], f[1], f[2])
            if key in extvals:
                r *= extvals[key]
            else:
                r *= sp.Symbol('%s_%s_%s' % f)
        elif f[0] == 'MARK':
            r *= sp.Symbol(f[1])
        else:
            raise RuntimeError('unexpected factor after integration %s' % (f,))
    return r

# ============================================================================ forest formula
def _loopc(mom):
    return (mom.get('k1', 0), mom.get('k2', 0))

def chain_of(mom):
    c1, c2 = _loopc(mom)
    if c1 and not c2:
        return 'A'
    if c2 and not c1:
        return 'B'
    if c1 and c2:
        return 'C'
    return None

def diag_lines(diag):
    """list of dict(kind 'f'|'p', si, ei, elem, chain)"""
    out = []
    for si, st in enumerate(diag.strings):
        for ei, e in enumerate(st['elems']):
            if isinstance(e, Prop):
                out.append(dict(kind='f', si=si, ei=ei, elem=e, chain=chain_of(e.mom)))
    for pi, p in enumerate(diag.photons):
        out.append(dict(kind='p', si=None, ei=pi, elem=p, chain=chain_of(p.mom)))
    return out

def third_sign(diag):
    s = None
    for ln in diag_lines(diag):
        c1, c2 = _loopc(ln['elem'].mom)
        if c1 and c2:
            s2 = c1 * c2
            assert s is None or s == s2
            s = s2
    return s if s is not None else 1

def cycle_subs(cyc, s):
    """substitution options for cycle (pair of chains): list of (sub dict k1,k2 -> momenta in l,kz ; through-chain)"""
    X, Y = cyc
    if set(cyc) == {'A', 'C'}:
        return [({'k1': {'l': 1}, 'k2': {'kz': 1}}, 'C'),
                ({'k1': {'l': 1, 'kz': -s}, 'k2': {'kz': 1}}, 'A')]
    if set(cyc) == {'B', 'C'}:
        return [({'k1': {'kz': 1}, 'k2': {'l': 1}}, 'C'),
                ({'k1': {'kz': 1}, 'k2': {'l': s, 'kz': -s}}, 'B')]
    if set(cyc) == {'A', 'B'}:
        return [({'k1': {'l': 1}, 'k2': {'kz': s, 'l': -s}}, 'B'),
                ({'k1': {'kz': 1, 'l': -s}, 'k2': {'l': 1}}, 'A')]
    raise ValueError(cyc)

def vertex_degree(e, sub, loopname):
    """degree in the subgraph loop momentum of a vertex (momentum-dependent operator vertices)"""
    d = 0
    for (c, sls, fcs) in e.terms:
        dd = 0
        for s in sls:
            if s[0] == 'vm' and msub(s[1], sub).get(loopname, 0):
                dd += 1
        for f in fcs:
            if f[0] == 'Vm' and msub(f[1], sub).get(loopname, 0):
                dd += 1
            if f[0] == 'Sm':
                dd += (1 if msub(f[1], sub).get(loopname, 0) else 0) + (1 if msub(f[2], sub).get(loopname, 0) else 0)
        d = max(d, dd)
    return d


def vertex_soft_degree(e, sub, hard):
    """maximal degree in soft (non-hard) momenta of explicit momentum templates of a vertex"""
    d = 0
    for (c, sls, fcs) in e.terms:
        dd = 0
        for s in sls:
            if s[0] == 'vm' and msoft(msub(s[1], sub), hard):
                dd += 1
        for f in fcs:
            if f[0] == 'Vm' and msoft(msub(f[1], sub), hard):
                dd += 1
            if f[0] == 'Sm':
                dd += (1 if msoft(msub(f[1], sub), hard) else 0) + (1 if msoft(msub(f[2], sub), hard) else 0)
        d = max(d, dd)
    return d

class SubgraphError(Exception):
    pass

def subgraph_ct(diag, cyc, verbose=False):
    """returns (reduced Diagram, sub) or None if the cycle is UV convergent"""
    s = third_sign(diag)
    lines = diag_lines(diag)
    inl = [ln for ln in lines if ln['chain'] in cyc]
    # choose routing: through-chain must not contain photons
    choice = None
    for sub, thr in cycle_subs(cyc, s):
        if not any(ln['kind'] == 'p' and ln['chain'] == thr for ln in inl):
            choice = (sub, thr); break
    # degree of divergence
    nf = sum(1 for ln in inl if ln['kind'] == 'f')
    nq = sum(1 for ln in inl if ln['kind'] == 'p' and ln['elem'].pk == 'qed')
    sub_any = choice[0] if choice else cycle_subs(cyc, s)[0][0]
    # vertices of the subgraph: fermion-line spans
    spans = {}
    for ln in inl:
        if ln['kind'] == 'f':
            spans.setdefault(ln['si'], []).append(ln['ei'])
    runs = []
    for si, eis in spans.items():
        eis = sorted(eis)
        st = diag.strings[si]
        # split into contiguous runs (props at ei, ei+2, ...)
        cur = [eis[0]]
        for e in eis[1:]:
            if e == cur[-1] + 2:
                cur.append(e)
            else:
                runs.append((si, cur)); cur = [e]
        runs.append((si, cur))
    # closed strings fully covered
    closed_full = []
    for si, st in enumerate(diag.strings):
        if st['closed']:
            props = [ei for ei, e in enumerate(st['elems']) if isinstance(e, Prop)]
            if si in spans and sorted(spans[si]) == sorted(props):
                closed_full.append(si)
    vdeg = 0
    vsoft = 0
    vset = set()
    for (si, eis) in runs:
        st = diag.strings[si]
        if st['closed'] and si in closed_full:
            rng = range(len(st['elems']))
        else:
            rng = range(eis[0] - 1, eis[-1] + 2)
        for ei in rng:
            e = st['elems'][ei % len(st['elems'])]
            if isinstance(e, (Vtx,)):
                vset.add((si, ei % len(st['elems'])))
                vdeg += vertex_degree(e, sub_any, 'l')
                vsoft += vertex_soft_degree(e, sub_any, ('l',))
    omega = 4 - nf - 2 * nq + vdeg
    if omega < 0:
        return None
    special = False
    if choice is None:
        if omega != 0 or vsoft != 0:
            raise SubgraphError('divergent cycle %s with photons on both chains (omega=%d) in %s' % (cyc, omega, diag.name))
        # log-divergent: pole independent of the IR regulator -> zero subgraph momenta, massive photons
        special = True
        choice = cycle_subs(cyc, s)[0]
    sub, thr = choice
    # classify
    open_runs = [(si, eis) for (si, eis) in runs if si not in closed_full]
    phs = [ln['elem'] for ln in inl if ln['kind'] == 'p']
    if closed_full and not open_runs:
        typ = 'T3'
    elif len(open_runs) == 1 and not closed_full:
        typ = 'T1'
    elif len(open_runs) == 2 and not closed_full:
        typ = 'T2'
    else:
        raise SubgraphError('unsupported subgraph %s runs=%s closed=%s in %s' % (cyc, runs, closed_full, diag.name))
    maxdeg = {'*': omega + vsoft, 'tot': omega + vsoft, 'omega': omega}
    hard = ('l',)
    if special:
        _KMODE['zero_soft'] = True; _KMODE['massive_photons'] = True
    try:
        return _subgraph_ct_body(diag, cyc, typ, open_runs, closed_full, phs, sub, hard, maxdeg, verbose)
    finally:
        _KMODE.clear()

def _subgraph_ct_body(diag, cyc, typ, open_runs, closed_full, phs, sub, hard, maxdeg, verbose):
    if typ == 'T1':
        (si, eis) = open_runs[0]
        st = diag.strings[si]
        lo, hi = eis[0] - 1, eis[-1] + 1
        elems = st['elems'][lo:hi + 1]
        ct = _k_single(elems, phs, sub, hard, maxdeg, verbose)
        new_strings = []
        for k, st2 in enumerate(diag.strings):
            if k == si:
                new_strings.append(dict(closed=st2['closed'], elems=st2['elems'][:lo] + [ct] + st2['elems'][hi + 1:]))
            else:
                new_strings.append(st2)
        new_ph = [p for p in diag.photons if p not in phs]
        red = [Diagram(new_strings, new_ph, diag.const, diag.extra, name=diag.name + '/K' + ''.join(cyc))]
    elif typ == 'T3':
        si = closed_full[0]
        st = diag.strings[si]
        ct = _k_closed(st['elems'], phs, sub, hard, maxdeg, verbose)
        new_strings = [st2 for k, st2 in enumerate(diag.strings) if k != si]
        new_ph = [p for p in diag.photons if p not in phs]
        red = [Diagram(new_strings, new_ph, diag.const, diag.extra + [ct],          # closed-loop sign stays in const
                       name=diag.name + '/K' + ''.join(cyc))]
    else:
        red = _k_two_runs(diag, open_runs, phs, sub, hard, maxdeg, verbose, cyc)
    return red, sub

def _group_k(items, verbose=False, tag=''):
    """items: list of (complex c, strings, mono(tuple factors), intkey, w(sympy), orders) -> CT option list (-K)"""
    groups = defaultdict(lambda: defaultdict(lambda: sp.Integer(0)))
    for (c, strings, mono, ik, w, od) in items:
        dpow = sum(1 for f in mono if f == ('D',))
        rest = tuple(f for f in mono if f != ('D',))
        key = (tuple(tuple(s) for s in strings), rest, tuple(sorted(od.items())))
        cs = sp.Rational(c[0].numerator, c[0].denominator) + sp.I * sp.Rational(c[1].numerator, c[1].denominator)
        groups[key][ik] += cs * w * Dsym ** dpow
    opts = []
    for key, byint in groups.items():
        tot = None
        for ik, cf in byint.items():
            cf = sp.together(cf)
            if cf == 0:
                continue
            term = rat_ser(str(cf), 3) * T1ser(ik[1], 3)
            tot = term if tot is None else tot + term
        if tot is None:
            continue
        lo = min(tot.d) if tot.d else 0
        if lo < -1:
            raise SubgraphError('higher pole in one-loop subgraph %s: %s' % (tag, tot.d))
        pole = sp.nsimplify(sp.expand(tot.coeff(-1)))
        if pole == 0:
            continue
        re_, im_ = sp.re(pole), sp.im(pole)
        cfr = (Fr(int(sp.fraction(re_)[0]), int(sp.fraction(re_)[1])), Fr(int(sp.fraction(im_)[0]), int(sp.fraction(im_)[1])))
        strings, rest, od = key
        mk = [('M', v) for v, n in od for _ in range(n) if v in ('m', 'mt')]
        opts.append((cscale(cfr, Fr(-1)), strings, list(rest) + [('XE',)] + mk))
    if verbose:
        print('   K', tag, len(opts), 'CT terms', flush=True)
    return opts

def _k_single(elems, phs, sub, hard, maxdeg, verbose):
    sterms = string_terms(elems, sub, hard, maxdeg)
    pterms = product([p.materialize(sub, hard, maxdeg) for p in phs], maxdeg)
    items = []
    for (c1, s1, f1, d1, o1) in sterms:
        for (c2, s2, f2, d2, o2) in pterms:
            od = dict(o1)
            for v, k in o2.items():
                od[v] = od.get(v, 0) + k
            if not prune(od, maxdeg):
                continue
            c = cmul(cmul(c1, c2), IU)              # i: loop measure
            for (cc, strs, sc, ik, w) in reduce_one_loop(c, [s1], f1 + f2, d1 + d2, 'l'):
                for (c3, strs2, mono) in canon_strings(cc, strs, sc):
                    items.append((c3, strs2, mono, ik, w, od))
    opts = _group_k(items, verbose, 'T1')
    return CTElem([(c, list(strs[0]), fs) for (c, strs, fs) in opts], name='CT1')

def _k_closed(elems, phs, sub, hard, maxdeg, verbose):
    sterms = string_terms(elems, sub, hard, maxdeg)
    pterms = product([p.materialize(sub, hard, maxdeg) for p in phs], maxdeg)
    items = []
    for (c1, s1, f1, d1, o1) in sterms:
        for (pref, T) in trace_closed(s1):
            for (c2, s2, f2, d2, o2) in pterms:
                od = dict(o1)
                for v, k in o2.items():
                    od[v] = od.get(v, 0) + k
                if not prune(od, maxdeg):
                    continue
                c = cmul(cmul(cmul(c1, c2), pref), IU)
                for m, v in T.items():
                    cc = cscale(c, Fr(v))
                    for (c3, strs, sc, ik, w) in reduce_one_loop(cc, [], list(m) + f1 + f2, d1 + d2, 'l'):
                        for (c4, strs2, mono) in canon_strings(c3, [], sc):
                            items.append((c4, [], mono, ik, w, od))
    opts = _group_k(items, verbose, 'T3')
    return CTElem([(c, [], fs) for (c, strs, fs) in opts], name='CT3')

T2_BASIS = [(n, h) for n in (0, 1, 2, 3) for h in range(0, n + 1)]

def _span(diag, si, eis):
    return (si, eis[0] - 1, eis[-1] + 1)

def _has_g5(elems):
    for e in elems:
        if isinstance(e, Vtx):
            for (c, sls, fcs) in e.terms:
                if G5 in sls:
                    return True
    return False

def _k_two_runs(diag, runs, phs, sub, hard, maxdeg, verbose, cyc):
    """four-fermion-type subgraph (two runs, log divergent): K projected on Btilde_{n,h} (ct2 basis).
    returns a list of reduced diagrams, one per basis element with non-zero pole."""
    import ct2
    if maxdeg.get('omega', maxdeg.get('tot', 0)) != 0:
        raise SubgraphError('two-run subgraph with omega > 0 not supported (%s in %s)' % (cyc, diag.name))
    spans = [_span(diag, si, eis) for (si, eis) in runs]
    els = [diag.strings[si]['elems'][lo:hi + 1] for (si, lo, hi) in spans]
    g5 = [_has_g5(e) for e in els]
    if g5 == [False, True]:
        spans = spans[::-1]; els = els[::-1]
    elif g5 != [True, False]:
        raise SubgraphError('two-run subgraph without unique gamma5 run (%s in %s)' % (cyc, diag.name))
    tt = string_terms(els[0], sub, hard, maxdeg)
    et = string_terms(els[1], sub, hard, maxdeg)
    pt = product([p.materialize(sub, hard, maxdeg) for p in phs], maxdeg)
    acc = defaultdict(lambda: defaultdict(lambda: sp.Integer(0)))    # nh -> intkey -> coef
    for (c1, s1, f1, d1, o1) in tt:
        for (c2, s2, f2, d2, o2) in et:
            for (c3, s3, f3, d3, o3) in pt:
                c = cmul(cmul(cmul(c1, c2), c3), IU)
                for (cc, strs, sc, ik, w) in reduce_one_loop(c, [s1, s2], f1 + f2 + f3, d1 + d2 + d3, 'l'):
                    S1, S2 = strs
                    gf = [f for f in sc if f[0] == 'G']
                    oth = [f for f in sc if f[0] != 'G']
                    dp = sum(1 for f in oth if f == ('D',))
                    if any(f != ('D',) for f in oth):
                        raise SubgraphError('unexpected factors in two-run K: %s' % oth)
                    for (k5, sl, n5) in g5_right(S1):
                        if n5 != 1:
                            raise SubgraphError('tau run without gamma5 after normalisation')
                        csym = (sp.Rational(cc[0].numerator, cc[0].denominator) + sp.I * sp.Rational(cc[1].numerator, cc[1].denominator)) * k5 * w * Dsym ** dp
                        for nh in T2_BASIS:
                            n, h = nh
                            hat = ['z%d' % i for i in range(1, h + 1)]; bar = ['y%d' % i for i in range(1, n - h + 1)]
                            R = ct2.pair_struct_ab([(1, list(sl))], [(1, list(S2))], nh, hat, bar, gf)
                            val = 0
                            for m, v in R.items():
                                if not all(f[0] == 'D' for f in m):
                                    raise SubgraphError('non-scalar pairing %s' % (m,))
                                val += v * Dsym ** len(m)
                            if val != 0:
                                acc[nh][ik] += csym * val
    reds = []
    for nh, byint in acc.items():
        nrm = ct2.basis_norm(*nh)
        tot = None
        for ik, cf in byint.items():
            cf = sp.together(cf / nrm)
            if cf == 0:
                continue
            term = rat_ser(str(cf), 3) * T1ser(ik[1], 3)
            tot = term if tot is None else tot + term
        if tot is None:
            continue
        if tot.d and min(tot.d) < -1:
            raise SubgraphError('higher pole in two-run K')
        pole = sp.nsimplify(sp.expand(tot.coeff(-1)))
        if pole == 0:
            continue
        if nh[0] in (0, 2):
            raise SubgraphError('even-rank Btilde component %s in %s' % (nh, diag.name))
        re_, im_ = sp.re(pole), sp.im(pole)
        cfr = (Fr(int(sp.fraction(re_)[0]), int(sp.fraction(re_)[1])), Fr(int(sp.fraction(im_)[0]), int(sp.fraction(im_)[1])))
        n, h = nh
        tag = '%d%d' % nh
        hat = ['zz%s_%d' % (tag, i) for i in range(1, h + 1)]; bar = ['yy%s_%d' % (tag, i) for i in range(1, n - h + 1)]
        dr.BARRED.update(bar)
        opts_t = [(cscale(cfr, Fr(-1) * Fr(cb)), [G5] + sl, [('XE',)]) for (cb, sl) in ct2.basis_tau(n, h, hat, bar)]
        opts_e = [(ONE, ct2.basis_e(hat, bar), [])]
        cts = [CTElem(opts_t, name='CT2t' + tag), CTElem(opts_e, name='CT2e' + tag)]
        new_strings = [dict(closed=st['closed'], elems=list(st['elems'])) for st in diag.strings]
        for (si, lo, hi), ct in sorted(zip(spans, cts), key=lambda x: -x[0][1]):
            el = new_strings[si]['elems']
            new_strings[si]['elems'] = el[:lo] + [ct] + el[hi + 1:]
        new_ph = [p for p in diag.photons if p not in phs]
        reds.append(Diagram(new_strings, new_ph, diag.const, diag.extra, name=diag.name + '/K' + ''.join(cyc) + 'B' + tag))
        if verbose:
            print('   K T2 Btilde%s pole %s' % (nh, pole), flush=True)
    return reds

# ============================================================================ evaluation driver
class Result:
    def __init__(self):
        self.d = defaultdict(lambda: defaultdict(lambda: defaultdict(Fr)))   # label -> key -> sympyfactor -> complex parts
    def add(self, label, key, symf, c):
        slot = self.d[label][key]
        slot[(symf, 0)] += c[0]
        slot[(symf, 1)] += c[1]
    def to_sympy(self):
        out = {}
        for lb, dd in self.d.items():
            o = {}
            for key, parts in dd.items():
                tot = sp.Integer(0)
                for (symf, ri), v in parts.items():
                    if v:
                        tot += (sp.I if ri else 1) * sp.Rational(v.numerator, v.denominator) * symf
                tot = sp.factor(sp.together(tot))
                if tot != 0:
                    o[key] = tot
            out[lb] = o
        return out


def split_closed(strings, flags, scal):
    """trace the closed strings; returns list of (complex pref, open strings, scal2)"""
    opens = [s for s, f in zip(strings, flags) if not f]
    closed = [s for s, f in zip(strings, flags) if f]
    cur = [(ONE, list(scal))]
    for cs in closed:
        new = []
        for (p0, sc0) in cur:
            for (pref, T) in trace_closed(cs):
                for m, v in T.items():
                    new.append((cscale(cmul(p0, pref), Fr(v)), sc0 + list(m)))
        cur = new
    return [(p, opens, sc) for (p, sc) in cur]

_SYMF = {}
def _symf(w, cf, rest, extvals):
    k = (w, cf, rest)
    if k not in _SYMF:
        _SYMF[k] = sp.factor(sp.together(w * cf * mono_to_sympy(rest, extvals)))
    return _SYMF[k]

def evaluate(diag, proj, maxdeg, patterns, extvals, res, do_ct=True, verbose=False):
    """adds G (two-loop) and all -K(gamma)*G/gamma terms (one-loop) of diag into res"""
    t0 = time.time()
    terms = diagram_terms(diag, {}, ('k1', 'k2'), maxdeg, patterns)
    n = 0
    flags = [st['closed'] for st in diag.strings]
    for (c, strings, scal, dens, od) in terms:
        c = cmul(c, (Fr(-1), Fr(0)))          # i^2 (two loop measures)
        for (pc, opens, scal2) in split_closed(strings, flags, scal):
          for (label, pref, poly) in proj(opens, scal2, od):
            cc = cmul(cmul(c, pref), pc)
            for mono, v in poly.items():
                for (w, inv, rest) in vac_reduce(mono, ('k1', 'k2')):
                    for (cf, key) in keys_two_loop(inv, dens):
                        res.add(label, key, _symf(w, cf, rest, extvals), cscale(cc, Fr(v)))
                        n += 1
    if verbose:
        print('  G %s: %d terms -> %d contributions (%.1fs)' % (diag.name, len(terms), n, time.time() - t0), flush=True)
    if not do_ct:
        return
    for cyc in (('A', 'C'), ('B', 'C'), ('A', 'B')):
        r = subgraph_ct(diag, cyc, verbose)
        if r is None:
            continue
        reds, sub = r
        for red in reds:
          t1 = time.time()
          terms = diagram_terms(red, sub, ('kz',), maxdeg, patterns)
          n = 0
          flags = [st['closed'] for st in red.strings]
          for (c, strings, scal, dens, od) in terms:
              c = cmul(c, IU)                    # i (reduced loop)
              for (pc, opens, scal2) in split_closed(strings, flags, scal):
                for (label, pref, poly) in proj(opens, scal2, od):
                  cc = cmul(cmul(c, pref), pc)
                  for mono, v in poly.items():
                      for (w, inv, rest) in vac_reduce(mono, ('kz',)):
                          for (cf, key) in keys_one_loop(inv, dens, 'kz'):
                              res.add(label, ('CT',) + key, _symf(w, cf, rest, extvals), cscale(cc, Fr(v)))
                              n += 1
          if verbose:
              print('  CT %s %s: %d terms -> %d contributions (%.1fs)' % (diag.name, cyc, len(terms), n, time.time() - t1), flush=True)

def export_wl(resd, path):
    """resd: label -> key -> sympy coef ; writes Mathematica list {label, key, coef}"""
    rows = []
    for lb, dd in resd.items():
        for key, v in dd.items():
            if key[0] == 'CT':
                ks = 'kCT[%d]' % key[2]
            else:
                _, s, a, b, c = key
                ks = 'kJ2[%d,{%d,%d},{%d,%d},{%d,%d}]' % (s, a[0], a[1], b[0], b[1], c[0], c[1])
            cs = sp.sstr(v).replace('**', '^').replace('I', 'I')
            cs = cs.replace('D', 'd')
            rows.append('{"%s",%s,%s}' % (lb, ks, cs))
    open(path, 'w').write('{' + ',\n'.join(rows) + '}\n')

def evaluate_1loop(diag, proj, maxdeg, patterns, extvals, res, loop='k1'):
    """one-loop diagram (loop momentum k1): adds keys ('L1','T1',a)"""
    terms = diagram_terms(diag, {}, (loop,), maxdeg, patterns)
    flags = [st['closed'] for st in diag.strings]
    for (c, strings, scal, dens, od) in terms:
        c = cmul(c, IU)
        for (pc, opens, scal2) in split_closed(strings, flags, scal):
          for (label, pref, poly) in proj(opens, scal2, od):
            cc = cmul(cmul(c, pref), pc)
            for mono, v in poly.items():
                for (w, inv, rest) in vac_reduce(mono, (loop,)):
                    for (cf, key) in keys_one_loop(inv, dens, loop):
                        res.add(label, ('L1',) + key, _symf(w, cf, rest, extvals), cscale(cc, Fr(v)))

def export_wl(resd, path):
    rows = []
    for lb, dd in resd.items():
        for key, v in dd.items():
            if key[0] == 'CT':
                ks = 'kCT[%d]' % key[2]
            elif key[0] == 'L1':
                ks = 'kL1[%d]' % key[2]
            else:
                _, s, a, b, c = key
                ks = 'kJ2[%d,{%d,%d},{%d,%d},{%d,%d}]' % (s, a[0], a[1], b[0], b[1], c[0], c[1])
            cs = sp.sstr(v).replace('**', '^')
            cs = cs.replace('D', 'd')
            rows.append('{"%s",%s,%s}' % (lb, ks, cs))
    if XI != 1 and path.endswith('.m'):
        path = path[:-2] + '_xi%s.m' % str(XI).replace('/', 'o')
    open(path, 'w').write('{' + ',\n'.join(rows) + '}\n')
    print('fl2.export_wl ->', path, flush=True)

def poly_with_scal(T, scal):
    out = defaultdict(int)
    for m, v in T.items():
        for k, w in dr.contract(list(m) + list(scal), v).items():
            out[k] += w
    return {k: v for k, v in out.items() if v}
