"""
Fast post-processing of contracted monomials into scalar integrals of a fixed family.
Generic in the number of loops.  Coefficients are kept as polynomials in D (dict power->Fraction)
per barred-averaging order n with the common denominator Q_n(D) of weingarten.kbar(n).

Family spec:
  basis   : list of basic loop momenta, e.g. ['l','k1','k2']
  props   : list of (momentum dict, massive bool)   (M = 1)
  isps    : list of momentum-pair dicts used as irreducible numerators (may be empty)
The scalar products S(a,b) of basic momenta are linear in z_i = props_i (and isps), solved once.
"""
import itertools, functools
from fractions import Fraction
from collections import defaultdict
import sympy as sp
import weingarten as wg

Dsym = sp.Symbol('D')

def poly_from_sympy(expr):
    p = sp.Poly(sp.expand(expr), Dsym)
    return {m[0]: Fraction(int(c.p), int(c.q)) for m, c in zip(p.monoms(), p.coeffs())}

@functools.lru_cache(maxsize=None)
def kbar_poly(n):
    """returns (Q_n as sympy, {type: numerator poly dict})"""
    K = wg.kbar(n)
    dens = [sp.denom(sp.together(v)) for v in K.values()]
    Q = sp.factor(sp.lcm_list(dens)) if dens else sp.Integer(1)
    out = {}
    for t, v in K.items():
        out[t] = poly_from_sympy(sp.cancel(v * Q))
    return Q, out

def pmulD(a, b):
    out = defaultdict(Fraction)
    for i, x in a.items():
        for j, y in b.items():
            out[i + j] += x * y
    return out

class Family:
    def __init__(self, name, basis, props, isps=()):
        self.name = name
        self.basis = list(basis)
        self.props = list(props)          # (dict, massive)
        self.isps = list(isps)            # dicts (numerator-only "propagators", massless form p^2)
        nb = len(basis)
        self.pairs = [(self.basis[i], self.basis[j]) for i in range(nb) for j in range(i, nb)]
        allm = [p for p, _ in self.props] + list(self.isps)
        assert len(allm) == len(self.pairs), 'need %d props+isps' % len(self.pairs)
        # matrix: z_k = sum_pairs A[k][pair]*S(pair) - mass_k
        A = sp.zeros(len(allm), len(self.pairs))
        for k, d in enumerate(allm):
            for (a, b), c in self._sq(d).items():
                A[k, self.pairs.index((a, b))] += c
        self.A = A
        Ainv = A.inv()
        z = sp.symbols('z1:%d' % (len(allm) + 1))
        masses = [1 if m else 0 for _, m in self.props] + [0] * len(self.isps)
        # S = Ainv (z + mass)
        self.sprule = {}
        for r, pr in enumerate(self.pairs):
            expr = sum(Ainv[r, k] * (z[k] + masses[k]) for k in range(len(allm)))
            lin = {}
            for k in range(len(allm)):
                c = sp.Rational(Ainv[r, k])
                if c != 0:
                    lin[k] = Fraction(int(c.p), int(c.q))
            const = sum(sp.Rational(Ainv[r, k]) * masses[k] for k in range(len(allm)))
            if const != 0:
                lin[-1] = Fraction(int(const.p), int(const.q))
            self.sprule[pr] = lin
        self.nz = len(allm)

    def _sq(self, d):
        out = defaultdict(int)
        items = list(d.items())
        for (a, ca) in items:
            for (b, cb) in items:
                key = tuple(sorted((a, b), key=self.basis.index))
                out[key] += ca * cb
        return out

    @functools.lru_cache(maxsize=None)
    def zprod(self, pairs):
        """product of S(pair) for sorted tuple of pairs -> dict exponent-tuple -> Fraction"""
        res = {tuple([0] * self.nz): Fraction(1)}
        for pr in pairs:
            lin = self.sprule[pr]
            new = defaultdict(Fraction)
            for e, c in res.items():
                for k, v in lin.items():
                    if k == -1:
                        new[e] += c * v
                    else:
                        e2 = list(e); e2[k] += 1
                        new[tuple(e2)] += c * v
            res = {k: v for k, v in new.items() if v}
        return res

    def prop_index(self, d, massive):
        for k, (p, m) in enumerate(self.props):
            if m == massive and (p == d or p == {a: -b for a, b in d.items()}):
                return k
        return None

def lin(d, sub):
    out = defaultdict(int)
    for b, c in d.items():
        for bb, cc in sub[b].items():
            out[bb] += c * cc
    return {k: v for k, v in out.items() if v}

def expand_pair(fam, da, db):
    out = defaultdict(int)
    for a, ca in da.items():
        for b, cb in db.items():
            out[tuple(sorted((a, b), key=fam.basis.index))] += ca * cb
    return out

def process(fam, mono, coef, sub, comp, acc):
    """mono: tuple of factors (S,B,D,T,Q); coef: complex pair (Fraction re, Fraction im);
    sub: substitution basic->dict in family basis; comp: composite name -> dict.
    acc: dict (integral index tuple) -> dict n -> dict ('re'|'im') -> poly dict"""
    nden = [0] * len(fam.props)
    for f in mono:
        if f[0] in ('T', 'Q'):
            d = lin(comp[f[1]], sub)
            k = fam.prop_index(d, f[0] == 'T')
            if k is None:
                raise RuntimeError('denominator %s not in family %s' % (d, fam.name))
            nden[k] += 1
    dpow = sum(1 for f in mono if f[0] == 'D')
    num = {((), ()): 1}
    for f in mono:
        if f[0] in ('S', 'B'):
            e = expand_pair(fam, lin(comp[f[1]], sub), lin(comp[f[2]], sub))
            new = defaultdict(int)
            for (sk, bk), v in num.items():
                for pr, cc in e.items():
                    if cc == 0:
                        continue
                    if f[0] == 'S':
                        new[(tuple(sorted(sk + (pr,))), bk)] += v * cc
                    else:
                        new[(sk, tuple(sorted(bk + (pr,))))] += v * cc
            num = {k: v for k, v in new.items() if v}
        elif f[0] not in ('D', 'T', 'Q'):
            raise RuntimeError('unexpected factor %s' % (f,))
    nisp = fam.nz - len(fam.props)
    for (sk, bk), v in num.items():
        n = len(bk)
        if n == 0:
            terms = [((), {0: Fraction(1)})]
        else:
            Q, kp = kbar_poly(n)
            pi0 = tuple(k ^ 1 for k in range(2 * n))
            slots = [x for pr in bk for x in pr]
            tl = defaultdict(lambda: None)
            terms = []
            for t in wg.pairing_list(2 * n):
                ty = wg.ptype(pi0, t)
                pk = kp[ty]
                if not pk:
                    continue
                prs = tuple(sorted(tuple(sorted((slots[a], slots[t[a]]), key=fam.basis.index))
                                   for a in range(2 * n) if a < t[a]))
                terms.append((prs, pk))
        for prs, pk in terms:
            zp = fam.zprod(tuple(sorted(sk + prs)))
            for e, cz in zp.items():
                idx = tuple(nden[k] - e[k] for k in range(len(fam.props))) + tuple(-e[len(fam.props) + k] for k in range(nisp))
                slot = acc.setdefault(idx, {}).setdefault(n, {'re': defaultdict(Fraction), 'im': defaultdict(Fraction)})
                base = cz * v
                for dp, pc in pk.items():
                    w = base * pc
                    if coef[0]:
                        slot['re'][dp + dpow] += w * coef[0]
                    if coef[1]:
                        slot['im'][dp + dpow] += w * coef[1]

def finalize(acc):
    """-> dict index-string -> sympy expression (complex, rational in D)"""
    out = {}
    for idx, byn in acc.items():
        tot = 0
        for n, parts in byn.items():
            Q = kbar_poly(n)[0] if n else sp.Integer(1)
            re_ = sum(sp.Rational(c.numerator, c.denominator) * Dsym ** p for p, c in parts['re'].items() if c)
            im_ = sum(sp.Rational(c.numerator, c.denominator) * Dsym ** p for p, c in parts['im'].items() if c)
            tot += (re_ + sp.I * im_) / Q
        tot = sp.factor(sp.together(tot))
        if tot != 0:
            out[','.join(map(str, idx))] = tot
    return out
