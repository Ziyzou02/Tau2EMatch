"""
Canonical families, momentum mapping and accumulation into scalar integrals (generic L loops).
Accumulator key per integral: (n, e1, eE) with n = barred-average order (common denominator Q_n),
e1 = power of 1/(D-1), eE = power of 1/eps (eps=(4-D)/2).  Weight factors ('W','B0'|'A0', kname)
are the closed-form one-loop X subloop functions and add the X-bubble propagators of the family.
"""
import itertools, functools
from fractions import Fraction
import gmpy2
mpq = gmpy2.mpq   # fast exact rationals in the accumulation (validated against Fraction, logs/test_mpq.log)
from collections import defaultdict
import sympy as sp
import postproc as pp
import weingarten as wg

Dsym = sp.Symbol('D')

def neg(d):
    return {k: -v for k, v in d.items()}

def addd(*ds):
    out = defaultdict(int)
    for d in ds:
        for k, v in d.items():
            out[k] += v
    return {k: v for k, v in out.items() if v}

def lin(d, sub):
    out = defaultdict(int)
    for b, c in d.items():
        for bb, cc in sub[b].items():
            out[bb] += c * cc
    return {k: v for k, v in out.items() if v}

_k3 = {'k1': -1, 'k2': -1}
KMAPS = []
for x, y in itertools.permutations([{'k1': 1}, {'k2': 1}, _k3], 2):
    for s in (1, -1):
        KMAPS.append({'k1': {k: s * v for k, v in x.items()}, 'k2': {k: s * v for k, v in y.items()}})

class CFam(pp.Family):
    """family with designated tau loop momenta and optional X-bubble (xloop, xmom)"""
    def __init__(self, name, basis, props, isps, tloops, xloop=None, xmom=None, nloops=None):
        super().__init__(name, basis, props, isps)
        self.tloops = tloops            # tau loop momenta that appear in massive lines (not the X loop)
        self.xloop = xloop; self.xmom = xmom
        self.nloops = nloops if nloops else len([b for b in basis if b not in ('k1', 'k2')]) + 2
        self.tl = {lam: [p for p, m in props if m and p.get(lam, 0)] for lam in tloops}

def same_sign(a, b):
    return a == b or a == neg(b)

def find_map(fam, tlines, qlines, wmoms, diag_tloops):
    """tlines: massive line momenta (dicts over diagram basis); qlines massless; wmoms: X-photon momenta;
    diag_tloops: diagram tau loop momenta names. returns substitution diagram-basis -> family dicts"""
    flams = fam.tloops
    if len(diag_tloops) != len(flams):
        return None
    kmaps = KMAPS if 'k1' in fam.basis else [{'k': {'k': 1}}, {'k': {'k': -1}}]
    for km in kmaps:
        for perm in itertools.permutations(flams):
            for signs in itertools.product((1, -1), repeat=len(perm)):
                # candidate shifts per loop momentum from first line of that loop
                cand_lists = []
                ok = True
                for dl, fl, s in zip(diag_tloops, perm, signs):
                    lines = [t for t in tlines if t.get(dl, 0)]
                    if not lines:
                        cand_lists.append([{}]); continue
                    t = lines[0]
                    tk = {k: v for k, v in t.items() if k != dl}
                    timg = lin(tk, km)
                    cands = []
                    for fline in fam.tl[fl]:
                        for sg in (1, -1):
                            # s*t_dl*fl + c + timg = sg*fline
                            tdl = t[dl]
                            target = {k: sg * v for k, v in fline.items()}
                            if target.get(fl, 0) != s * tdl:
                                continue
                            c = addd(target, neg(timg), {fl: -s * tdl})
                            cands.append(c)
                    cand_lists.append(cands)
                for combo in itertools.product(*cand_lists):
                    sub = dict(km)
                    for dl, fl, s, c in zip(diag_tloops, perm, signs, combo):
                        sub[dl] = addd({fl: s}, c)
                    good = True
                    for t in tlines:
                        im = lin(t, sub)
                        if not any(same_sign(im, p) for p, m in fam.props if m):
                            good = False; break
                    if not good:
                        continue
                    for qq in qlines:
                        im = lin(qq, sub)
                        if not any(same_sign(im, p) for p, m in fam.props if not m):
                            good = False; break
                    if not good:
                        continue
                    for w in wmoms:
                        if fam.xmom is None or not same_sign(lin(w, sub), fam.xmom):
                            good = False; break
                    if good:
                        return sub
    return None

def prop_index(fam, d, massive):
    for k, (p, m) in enumerate(fam.props):
        if m == massive and same_sign(d, p):
            return k
    return None

class Accum:
    def __init__(self):
        self.d = {}      # (famname, idx) -> key -> {'re': poly, 'im': poly}
    def add(self, fam, idx, key, dpoly, coef):
        slot = self.d.setdefault((fam.name, idx), {}).setdefault(key, {'re': defaultdict(mpq), 'im': defaultdict(mpq)})
        for p, c in dpoly.items():
            if coef[0]:
                slot['re'][p] += c * coef[0]
            if coef[1]:
                slot['im'][p] += c * coef[1]

def process_mono(fams, mono, coef, comp, diag_tloops, acc, cache):
    coef = (mpq(coef[0].numerator, coef[0].denominator) if coef[0] else mpq(0),
            mpq(coef[1].numerator, coef[1].denominator) if coef[1] else mpq(0))
    tl = tuple(sorted(f[1] for f in mono if f[0] == 'T'))
    ql = tuple(sorted(f[1] for f in mono if f[0] == 'Q'))
    wl = tuple(sorted((f[1], f[2]) for f in mono if f[0] == 'W'))
    sig = (tuple(sorted(set(tl))), tuple(sorted(set(ql))), tuple(sorted(set(w[1] for w in wl))))
    if sig not in cache:
        res = None
        for fam in fams:
            if wl and fam.xloop is None:
                continue
            if not wl and fam.xloop is not None:
                continue
            sub = find_map(fam, [comp[t] for t in sig[0]], [comp[q] for q in sig[1]],
                           [comp[w] for w in sig[2]], diag_tloops)
            if sub is not None:
                res = (fam, sub); break
        if res is None:
            raise RuntimeError('no family for %s' % (sig,))
        cache[sig] = res
    fam, sub = cache[sig]
    nden = [0] * len(fam.props)
    for f in mono:
        if f[0] in ('T', 'Q'):
            k = prop_index(fam, lin(comp[f[1]], sub), f[0] == 'T')
            nden[k] += 1
        elif f[0] == 'W':
            # X bubble lines: xloop alone, and xloop + xmom
            kx = prop_index(fam, {fam.xloop: 1}, True)
            kx2 = prop_index(fam, addd({fam.xloop: 1}, fam.xmom), True)
            nden[kx] += 1
            if f[1] == 'B0':
                nden[kx2] += 1
    dpow = sum(1 for f in mono if f[0] == 'D')
    e1 = sum(1 for f in mono if f[0] == 'X1')
    eE = sum(1 for f in mono if f[0] == 'XE')
    num = {((), ()): 1}
    for f in mono:
        if f[0] in ('S', 'B'):
            e = pp.expand_pair(fam, lin(comp[f[1]], sub), lin(comp[f[2]], sub))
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
        elif f[0] not in ('D', 'T', 'Q', 'W', 'X1', 'XE'):
            raise RuntimeError('unexpected factor %s' % (f,))
    nisp = fam.nz - len(fam.props)
    nprop = len(fam.props)
    for (sk, bk), v in num.items():
        n = len(bk)
        zz = _avg_z(fam, sk, bk)
        for ex, pk in zz.items():
            idx = tuple(nden[k] - ex[k] for k in range(nprop)) + tuple(-ex[nprop + k] for k in range(nisp))
            dpoly = {p + dpow: c * v for p, c in pk.items()}
            acc.add(fam, idx, (n, e1, eE), dpoly, coef)

_AVGZ = {}
def _avg_z(fam, sk, bk):
    """cached: average of B-pairs bk times S-pairs sk -> dict exponent tuple -> D-poly (numerator over Q_n)"""
    key = (fam.name, sk, bk)
    if key in _AVGZ:
        return _AVGZ[key]
    n = len(bk)
    out = defaultdict(lambda: defaultdict(Fraction))
    if n == 0:
        terms = [((), {0: Fraction(1)})]
    else:
        Q, kp = pp.kbar_poly(n)
        pi0 = tuple(k ^ 1 for k in range(2 * n))
        slots = [x for pr in bk for x in pr]
        tl = defaultdict(lambda: defaultdict(Fraction))
        for t in wg.pairing_list(2 * n):
            pk = kp[wg.ptype(pi0, t)]
            if not pk:
                continue
            prs = tuple(sorted(tuple(sorted((slots[a], slots[t[a]]), key=fam.basis.index))
                               for a in range(2 * n) if a < t[a]))
            for p, c in pk.items():
                tl[prs][p] += c
        terms = [(prs, dict(pk)) for prs, pk in tl.items()]
    for prs, pk in terms:
        zp = fam.zprod(tuple(sorted(sk + prs)))
        for ex, cz in zp.items():
            o = out[ex]
            for p, c in pk.items():
                o[p] += c * cz
    res = {ex: {p: mpq(c.numerator, c.denominator) for p, c in d.items() if c} for ex, d in out.items()}
    res = {ex: d for ex, d in res.items() if d}
    _AVGZ[key] = res
    return res

def finalize(acc):
    eps = sp.Symbol('eps')
    out = {}
    for (fname, idx), byk in acc.d.items():
        tot = 0
        for (n, e1, eE), parts in byk.items():
            Q = pp.kbar_poly(n)[0] if n else sp.Integer(1)
            re_ = sum(sp.Rational(int(c.numerator), int(c.denominator)) * Dsym ** p for p, c in parts['re'].items() if c)
            im_ = sum(sp.Rational(int(c.numerator), int(c.denominator)) * Dsym ** p for p, c in parts['im'].items() if c)
            tot += (re_ + sp.I * im_) / Q / (Dsym - 1) ** e1 * (2 / (4 - Dsym)) ** eE
        tot = sp.factor(sp.together(tot))
        if tot != 0:
            out[(fname, idx)] = tot
    return out

def _poly_wl(parts):
    def one(poly):
        terms = []
        for p, c in sorted(poly.items()):
            if c:
                terms.append('(%d/%d)*d^%d' % (int(c.numerator), int(c.denominator), p))
        return '(' + ('+'.join(terms) if terms else '0') + ')'
    return one(parts['re']) + '+I*' + one(parts['im'])

def finalize_wl(acc):
    """-> dict (famname, idx) -> Mathematica expression string (rational in d), no sympy"""
    out = {}
    for (fname, idx), byk in acc.d.items():
        pieces = []
        for (n, e1, eE), parts in byk.items():
            if not any(parts['re'].values()) and not any(parts['im'].values()):
                continue
            Q = str(pp.kbar_poly(n)[0]).replace('**', '^').replace('D', 'd') if n else '1'
            pieces.append('(%s)/(%s)/(d-1)^%d*(2/(4-d))^%d' % (_poly_wl(parts), Q, e1, eE))
        if pieces:
            out[(fname, idx)] = '+'.join(pieces)
    return out

# ---------------------------------------------------------------------------------------------------------
# Deferred averaging (same result as process_mono, reordered sum): the coefficient of every distinct
# (family, denominator powers, D power, e1, eE, S-pairs, B-pairs) key is summed over all monomials first; the
# barred average _avg_z and the accumulation into Accum are then done once per key.  Validated against
# process_mono on stored four13/four22 results (logs/test_deferred.log).
class Deferred:
    def __init__(self):
        self.w = {}          # key -> [re, im] (mpq)
        self.fams = {}
    def add_mono(self, fams, mono, coef, comp, diag_tloops, cache):
        cre = mpq(coef[0].numerator, coef[0].denominator) if coef[0] else mpq(0)
        cim = mpq(coef[1].numerator, coef[1].denominator) if coef[1] else mpq(0)
        tl = tuple(sorted(f[1] for f in mono if f[0] == 'T'))
        ql = tuple(sorted(f[1] for f in mono if f[0] == 'Q'))
        wl = tuple(sorted((f[1], f[2]) for f in mono if f[0] == 'W'))
        sig = (tuple(sorted(set(tl))), tuple(sorted(set(ql))), tuple(sorted(set(w[1] for w in wl))))
        if sig not in cache:
            res = None
            for fam in fams:
                if wl and fam.xloop is None:
                    continue
                if not wl and fam.xloop is not None:
                    continue
                sub = find_map(fam, [comp[t] for t in sig[0]], [comp[q] for q in sig[1]],
                               [comp[w] for w in sig[2]], diag_tloops)
                if sub is not None:
                    res = (fam, sub); break
            if res is None:
                raise RuntimeError('no family for %s' % (sig,))
            cache[sig] = res
        fam, sub = cache[sig]
        self.fams[fam.name] = fam
        nden = [0] * len(fam.props)
        for f in mono:
            if f[0] in ('T', 'Q'):
                k = prop_index(fam, lin(comp[f[1]], sub), f[0] == 'T')
                nden[k] += 1
            elif f[0] == 'W':
                kx = prop_index(fam, {fam.xloop: 1}, True)
                kx2 = prop_index(fam, addd({fam.xloop: 1}, fam.xmom), True)
                nden[kx] += 1
                if f[1] == 'B0':
                    nden[kx2] += 1
        dpow = sum(1 for f in mono if f[0] == 'D')
        e1 = sum(1 for f in mono if f[0] == 'X1')
        eE = sum(1 for f in mono if f[0] == 'XE')
        num = {((), ()): 1}
        for f in mono:
            if f[0] in ('S', 'B'):
                e = pp.expand_pair(fam, lin(comp[f[1]], sub), lin(comp[f[2]], sub))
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
            elif f[0] not in ('D', 'T', 'Q', 'W', 'X1', 'XE'):
                raise RuntimeError('unexpected factor %s' % (f,))
        base = (fam.name, tuple(nden), dpow, e1, eE)
        for (sk, bk), v in num.items():
            key = base + (sk, bk)
            slot = self.w.get(key)
            if slot is None:
                self.w[key] = [cre * v, cim * v]
            else:
                slot[0] += cre * v; slot[1] += cim * v
    def flush(self, acc):
        for (fname, nden, dpow, e1, eE, sk, bk), (cr, ci) in self.w.items():
            if not cr and not ci:
                continue
            fam = self.fams[fname]
            nisp = fam.nz - len(fam.props)
            nprop = len(fam.props)
            n = len(bk)
            zz = _avg_z(fam, sk, bk)
            for ex, pk in zz.items():
                idx = tuple(nden[k] - ex[k] for k in range(nprop)) + tuple(-ex[nprop + k] for k in range(nisp))
                dpoly = {p + dpow: c for p, c in pk.items()}
                acc.add(fam, idx, (n, e1, eE), dpoly, (cr, ci))
        self.w = {}
