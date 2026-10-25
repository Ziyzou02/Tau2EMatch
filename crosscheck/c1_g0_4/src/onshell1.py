"""
One-loop ON-SHELL electron-dipole evaluator (c1_g0_4): physical d_e of operator insertions at one loop, exact massive
electron (m = 1, p^2 = pp^2 = 1, pp = p + q), massless photons, Feynman gauge, BMHV (fl2/dirac machinery).
Projection: T2 = tr[(pp-slash + 1) X^mu (p-slash + 1) (p+pp)_mu g5]; only S_2 = (p+pp)^mu g5 contributes
(Gram column T2 = (0, -2 Q2 (Q2-4), 0)), x_2 = T2/(-2 Q2 (Q2 - 4)) -> T2[Q2^1]/8 at Q2 -> 0 (T2 expanded to O(q^2)).
d_e relative to the O_eD tree vertex (x_2 = -1):  R = -x_2.
Loop integration: k = x p + t, x = k.p, t transverse (D-1 dims), barred part tb (3 dims): B(k,k) = x^2 + tb^2,
B(k,q) = x (p.q) + t.q ; isotropic O(D-1) averages in closed form; scalar on-shell integrals
I(a,b) = int d^Dk/(i pi^{D/2}) 1/((k^2)^a ((k+p)^2-1)^b) = (-1)^{a+b} Gamma(a+b-D/2) Gamma(D-2a-b)/(Gamma(b) Gamma(D-a-b)).
"""

# Shared algebra modules with an entry-specific cache directory.
import os as _cc_os
import sys as _cc_sys
from pathlib import Path as _CCPath
_cc_sys.path.append(str(_CCPath(__file__).resolve().parents[2] / "src"))
_cc_os.environ.setdefault("CROSSCHECK_CACHE_ROOT", str(_CCPath(__file__).resolve().parents[1] / "cache"))

import sys, os, itertools, functools
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
from collections import defaultdict
import sympy as sp
import fl2, dirac as dr

Dsym = sp.Symbol('D')
Q2 = sp.Symbol('Q2')
G5 = fl2.G5

class PropX(fl2.Prop):
    """exact massive fermion propagator i(K + 1)/(K^2 - 1) (numerator mass not order-tracked)"""
    def materialize(self, sub, hard, maxdeg):
        out = fl2.Prop.materialize(self, sub, hard, maxdeg)
        # add the exact mass term: same denominators as the K-slash terms of order 0 in the numerator
        K = fl2.msub(self.mom, sub)
        L = fl2.mhard(K, hard); E = fl2.msoft(K, hard)
        tmp = fl2.Prop(self.mom, self.aux, mphys='__m')
        extra = [t for t in tmp.materialize(sub, hard, dict(maxdeg, __m=1)) if t[4].get('__m', 0) == 1]
        for (c, sl, fs, dn, od) in extra:
            od2 = {k: v for k, v in od.items() if k != '__m'}
            if fl2.prune(od2, maxdeg):
                out.append((c, sl, fs, dn, od2))
        return out

# ------------------------------------------------------------------------------------------- substitution
def subst_vec_terms(opts, vmap):
    """opts: list of (c, slots, factors); vmap: name -> momentum dict (over basic vectors).  returns new opts"""
    out = []
    for (c, sl, fs) in opts:
        branches = [(c, [], [])]
        for s in sl:
            if s[0] == 'v' and s[1] in vmap:
                nb = []
                for (cc, s0, f0) in branches:
                    for b, cb in vmap[s[1]].items():
                        nb.append((fl2.cscale(cc, Fr(cb)), s0 + [('v', b, 1 if (s[2] or b in fl2.EXT) else 0)], f0))
                branches = nb
            else:
                branches = [(cc, s0 + [s], f0) for (cc, s0, f0) in branches]
        for f in fs:
            if f[0] == 'V' and f[1] in vmap:
                nb = []
                for (cc, s0, f0) in branches:
                    for b, cb in vmap[f[1]].items():
                        nb.append((fl2.cscale(cc, Fr(cb)), s0, f0 + [('V', b, f[2], 1 if (f[3] or b in fl2.EXT) else 0)]))
                branches = nb
            elif f[0] in ('S', 'B') and (f[1] in vmap or f[2] in vmap):
                m1 = vmap.get(f[1], {f[1]: 1}); m2 = vmap.get(f[2], {f[2]: 1})
                nb = []
                for (cc, s0, f0) in branches:
                    for (cf, ff) in fl2.sprod(m1, m2, f[0] == 'B'):
                        nb.append((fl2.cscale(cc, cf), s0, f0 + [ff]))
                branches = nb
            else:
                branches = [(cc, s0, f0 + [f]) for (cc, s0, f0) in branches]
        out += branches
    return out

class FixedVtx(fl2.Vtx):
    """vertex given by explicit opts (complex coef, slots, factors) in basic vectors (k, p, q); q-order tracked"""
    def __init__(self, opts, name=''):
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
            if fl2.prune(od, maxdeg):
                out.append((c, list(sl), [f for f in fs if f != ('XE',)], [], od))
        return out

# ------------------------------------------------------------------------------------------- averaging
@functools.lru_cache(maxsize=None)
def tavg(beta, gam):
    """<(tb^2)^beta (t.u)^gam> over t uniform in D-1 dims with |t|^2 = T, u in the barred-transverse 3-space:
    returns sympy coefficient c with result c * T^(beta+gam/2) * |u|^gam"""
    if gam % 2:
        return sp.Integer(0)
    N = Dsym - 1
    s = beta + gam // 2
    num = 0
    for i in range(beta + 1):
        num += sp.binomial(beta, i) * sp.factorial2(2 * i + gam - 1) * 2 ** (beta - i) * sp.factorial(beta - i)
    den = 1
    for j in range(s):
        den *= (N + 2 * j)
    return sp.together(num / den)

@functools.lru_cache(maxsize=None)
def Ival(a, b):
    """on-shell one-loop integral as sympy function of D (Gamma functions)"""
    D = Dsym
    if b <= 0:
        return sp.Integer(0)   # massless tadpole-type (scaleless) when b <= 0
    return (-1) ** (a + b) * sp.gamma(a + b - D / 2) * sp.gamma(D - 2 * a - b) / (sp.gamma(b) * sp.gamma(D - a - b))

# ------------------------------------------------------------------------------------------- evaluator
class Acc1:
    """raw[(a, b, B_kk, Bkq, Bkp, S_kk, Dp, n_pq, n_qq)] -> complex Fraction (re, im); expanded lazily by .d"""
    def __init__(self):
        self.raw = defaultdict(lambda: [Fr(0), Fr(0)])
        self._d = None
    @property
    def d(self):
        if self._d is None:
            self._d = expand_raw(self.raw)
        return self._d

@functools.lru_cache(maxsize=None)
def sig_poly(B_kk, Bkq, Bkp, S_kk):
    """reduction of x^Bkp (B(k,k))^B_kk (B(k,q))^Bkq (K2)^S_kk to {(eK, eB): coef(D, Q2)} (shifts of (a, b))"""
    x, T, K2 = sp.symbols('x T K2')
    pq = -Q2 / 2
    res = sp.Integer(0)
    for i in range(B_kk + 1):
        for j in range(Bkq + 1):
            if j % 2:
                continue
            c1 = sp.binomial(B_kk, i) * sp.binomial(Bkq, j) * x ** (2 * (B_kk - i)) * (x * pq) ** (Bkq - j)
            av = tavg(i, j) * T ** (i + j // 2) * (Q2 - pq ** 2) ** (j // 2)
            res += c1 * av
    res = sp.expand(res * x ** Bkp * K2 ** S_kk)
    Db = sp.Symbol('Db')
    res = sp.expand(res.subs(T, K2 - x ** 2).subs(x, (Db - K2) / 2))
    out = {}
    for (eK, eB), cf in sp.Poly(res, K2, Db).terms():
        out[(eK, eB)] = sp.together(cf)
    return out

def expand_raw(raw):
    d = defaultdict(list)
    for (a, b, B_kk, Bkq, Bkp, S_kk, Dp, n_pq, n_qq), (re, im) in raw.items():
        if re == 0 and im == 0:
            continue
        c = (sp.Rational(re.numerator, re.denominator) + sp.I * sp.Rational(im.numerator, im.denominator)) \
            * Dsym ** Dp * (-Q2 / 2) ** n_pq * Q2 ** n_qq
        for (eK, eB), cf in sig_poly(B_kk, Bkq, Bkp, S_kk).items():
            d[(a - eK, b - eB)].append(c * cf)
    return {k: sp.Add(*v) for k, v in d.items()}

def evaluate(line, photons, const, acc, maxq=2, extra_left=None, extra_right=None):
    """line: list of fl2 element objects in matrix order (vertices and fermion propagators), photons: list of fl2.Photon,
    const: complex constant.  Projection T2 with pp = p + q.  Loop momentum 'k' (hard), p hard (not expanded), q soft."""
    hard = ('k', 'p')
    maxdeg = {'q': maxq, 'tot': maxq}
    opts = [e.materialize({}, hard, maxdeg) for e in line] + [ph.materialize({}, ('k',), maxdeg) for ph in photons]
    # projector pieces: left (pp-slash + 1) = p-slash + q-slash + 1 ; right (p-slash + 1) ; Y = (2p+q)^mu g5
    left = [(fl2.ONE, [('v', 'p', 1)], [], [], {}), (fl2.ONE, [('v', 'q', 1)], [], [], {'q': 1}), (fl2.ONE, [], [], [], {})]
    right = [(fl2.ONE, [('v', 'p', 1)], [], [], {}), (fl2.ONE, [], [], [], {})]
    Y = [((Fr(2), Fr(0)), [G5], [('V', 'p', 'mu', 1)], [], {}), (fl2.ONE, [G5], [('V', 'q', 'mu', 1)], [], {'q': 1})]
    nl = len(line)
    terms = fl2.product(opts, maxdeg)
    for (c, sl, fs, dn, od) in terms:
        for (cl, sll, _, _, odl) in left:
            for (cr, slr, _, _, odr) in right:
                for (cy, sly, fy, _, ody) in Y:
                    o2 = dict(od)
                    for d in (odl, odr, ody):
                        for v, n in d.items():
                            o2[v] = o2.get(v, 0) + n
                    if o2.get('q', 0) > maxq:
                        continue
                    cc = fl2.cmul(fl2.cmul(fl2.cmul(fl2.cmul(c, cl), cr), cy), const)
                    cc = fl2.cmul(cc, fl2.IU)             # loop measure i
                    slots = sll + list(sl) + slr + sly
                    for (pref, T) in fl2.trace_closed(slots):
                        c2 = fl2.cmul(cc, pref)
                        poly = fl2.poly_with_scal(T, list(fs) + fy)
                        for m, v in poly.items():
                            _accumulate(m, dn, fl2.cscale(c2, Fr(v)), acc)

def _accumulate(mono, dens, c, acc):
    # denominators: ('Q', k) photon, ('T', k+p) electron on-shell family ; check family
    a = 0; b = 0; sgn = set()
    for (t, key) in dens:
        mom = dict(key)
        if t == 'Q' and mom in ({'k': 1}, {'k': -1}):
            a += 1
        elif t == 'T' and mom in ({'k': 1, 'p': 1}, {'k': -1, 'p': -1}):
            b += 1; sgn.add(1)
        elif t == 'T' and mom in ({'k': 1, 'p': -1}, {'k': -1, 'p': 1}):
            b += 1; sgn.add(-1)          # (k - p)^2 - 1 : mapped to the (k + p) family by k -> -k
        else:
            raise RuntimeError('denominator outside the on-shell family: %s %s' % (t, key))
    if len(sgn) > 1:
        raise RuntimeError('mixed (k+p)/(k-p) denominators: %s' % (dens,))
    flip = (sgn == {-1})
    S_kk = 0; B_kk = 0; Bkp = 0; Bkq = 0; Dp = 0; n_pq = 0; n_qq = 0
    for f in mono:
        if f == ('D',):
            Dp += 1
        elif f[0] in ('S', 'B'):
            pr = (f[1], f[2])
            if pr == ('k', 'k'):
                if f[0] == 'S':
                    S_kk += 1
                else:
                    B_kk += 1
            elif set(pr) == {'k', 'p'}:
                Bkp += 1
            elif set(pr) == {'k', 'q'}:
                Bkq += 1
            elif pr == ('p', 'p'):
                pass
            elif set(pr) == {'p', 'q'}:
                n_pq += 1
            elif pr == ('q', 'q'):
                n_qq += 1
            else:
                raise RuntimeError('factor %s' % (f,))
        else:
            raise RuntimeError('unexpected factor %s' % (f,))
    sg = -1 if (flip and (Bkp + Bkq) % 2) else 1
    r = acc.raw[(a, b, B_kk, Bkq, Bkp, S_kk, Dp, n_pq, n_qq)]
    r[0] += sg * c[0]; r[1] += sg * c[1]
    acc._d = None

@functools.lru_cache(maxsize=None)
def Iratio(a, b):
    """I(a,b)/I(0,1) as a rational function of D  (I(0,1) = -Gamma(1 - D/2))"""
    if b <= 0:
        return sp.Integer(0)
    return sp.factor(sp.gammasimp(Ival(a, b) / Ival(0, 1)))

def laurent(acc, top=0, L=1):
    """sum coef(D,Q2) * I(a,b) * e^{L gamma eps} = [sum coef * I(a,b)/I(0,1)] * (-Gamma(-1+eps)) e^{gamma eps}, Laurent in eps
    up to eps^top (L = 1 only); returns sympy expr in eps, Q2"""
    assert L == 1
    eps = sp.Symbol('eps')
    rat = sp.Integer(0)
    for (a, b), cf in acc.d.items():
        if b <= 0:
            continue
        rat += cf * Iratio(a, b)
    rat = sp.together(sp.expand(rat).subs(Dsym, 4 - 2 * eps))
    if rat == 0:
        return 0
    num, den = sp.fraction(sp.cancel(rat))
    pref = sp.series(-sp.gamma(-1 + eps) * sp.exp(sp.EulerGamma * eps), eps, 0, top + 3).removeO()
    rs = sp.series(num / den, eps, 0, top + 3).removeO()
    s = sp.series(sp.expand(pref * rs), eps, 0, top + 1).removeO()
    return sp.expand(s)
