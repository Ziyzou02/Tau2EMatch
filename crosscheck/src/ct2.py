"""
Two-loop four-fermion counterterms (CT2) of the four-loop C_SP amplitude, scheme MS0:
pure MSbar poles in the canonical antisymmetrised BMHV basis
   B_{n,h} = sum_A (taubar i g5 Ghat^{(h)}_{a} Gbar^{(n-h)}_{b} tau)(ebar Ghat^{(h)a} Gbar^{(n-h)b} e)
(antisymmetrised within the hatted and within the barred group; hats realised as D-dim minus barred).
KRbar(gamma2) is computed with infrared rearrangement: external momenta zero, X-subloop tau lines
massless, the tau segment massive (M=1), photon/electron lines massless (IR finite for the UV part).
Closed-form Gamma-function integrals.  See conventions.md.
"""
import sys, os, itertools, functools, json
from fractions import Fraction
from collections import defaultdict
sys.path.insert(0, os.path.dirname(__file__))
import dirac as dr
import amp, gen
import weingarten as wg
import sympy as sp

D = sp.Symbol('D'); eps = sp.Symbol('eps')
dr.set_barred(amp.BARRED_IDX | {'y1', 'y2', 'y3', 'y4', 'y5', 'Y1', 'Y2', 'Y3', 'Y4', 'Y5'})
G5 = amp.G5

def massless_prop(M, mom):
    n = M.name(mom)
    return {'const': (Fraction(0), Fraction(1)), 'opts': {'0': [(Fraction(1), [('v', n, 0)], [], [('Q', n)])]}, 'kind': 'tprop0'}

def photon0(M, mom):
    n = M.name(mom)
    return {'const': (Fraction(0), Fraction(-1)), 'opts': {'0': [(Fraction(1), [], [], [('Q', n)])]}, 'kind': 'phot'}

def x_ct_massless(M, k, idx):
    """minus pole part of massless X: -(1/(3 eps)) (k^2 g^a - k^a kslash) ; element const i"""
    n = M.name(k)
    o = [(Fraction(-1, 3), [('i', idx, 0)], [('S', n, n), ('XE',)], []),
         (Fraction(1, 3), [('v', n, 0)], [('V', n, idx, 0), ('XE',)], [])]
    return {'const': (Fraction(0), Fraction(1)), 'opts': {'0': o}, 'kind': 'X'}

# ------------------------------------------------------------------ closed-form integrals
def G(a1, a2):
    return sp.gamma(a1 + a2 - D / 2) * sp.gamma(D / 2 - a1) * sp.gamma(D / 2 - a2) / (
        sp.gamma(a1) * sp.gamma(a2) * sp.gamma(D - a1 - a2))

def I2(a1, a2, a3, a4):
    """int int 1/((l^2)^a1 ((l+k)^2)^a2 (k^2)^a3 (k^2-1)^a4), Minkowski, measure d^Dl/(i pi^{D/2}) per loop"""
    if a4 <= 0 or a1 <= 0 or a2 <= 0:
        # a4<=0: scaleless k; a1 or a2 <= 0: massless tadpole in l -> 0
        return sp.Integer(0)
    c = a1 + a2 + a3 - D / 2
    return (-1) ** (a1 + a2 + a3 + a4) * G(a1, a2) * sp.gamma(D / 2 - c) * sp.gamma(a4 + c - D / 2) / (
        sp.gamma(D / 2) * sp.gamma(a4))

def I1(a3, a4):
    if a4 <= 0:
        return sp.Integer(0)
    return (-1) ** (a3 + a4) * sp.gamma(D / 2 - a3) * sp.gamma(a3 + a4 - D / 2) / (sp.gamma(D / 2) * sp.gamma(a4))

# ------------------------------------------------------------------ gamma5 conjugation of slot lists
def g5conj(slots):
    """g5 X g5 for X = product of slots (no g5 inside): list of (sign, slots)"""
    out = [(1, [])]
    for s in slots:
        new = []
        for c, sl in out:
            if s[2] == 1 or (s[0] == 'i' and s[1] in dr.BARRED):
                new.append((-c, sl + [s]))
            else:
                new.append((c, sl + [s]))
                new.append((-2 * c, sl + [(s[0], s[1], 1)]))
        out = new
    return out

# ------------------------------------------------------------------ basis
def antisym(idxs):
    out = []
    for p in itertools.permutations(range(len(idxs))):
        out.append((wg_sign(p), [idxs[i] for i in p]))
    return out

def wg_sign(p):
    return dr.perm_sign(p)

def basis_tau(n, h, names_hat, names_bar):
    """tau side of B_{n,h}: list of (coef Fraction, slots without the leading g5), antisymmetrised,
    hats realised as D-dim minus barred (only on this side)"""
    fac = Fraction(1, sp.factorial(h) * sp.factorial(n - h))
    out = []
    for sh, ph in antisym(names_hat):
        for sb, pb in antisym(names_bar):
            # hatted part: each slot (i,z,0) - (i,z,1)
            for choice in itertools.product((0, 1), repeat=h):
                c = fac * sh * sb * (-1) ** sum(choice)
                sl = [('i', z, ch) for z, ch in zip(ph, choice)] + [('i', y, 1) for y in pb]
                out.append((c, sl))
    return out

def basis_e(names_hat, names_bar):
    return [('i', z, 0) for z in names_hat] + [('i', y, 1) for y in names_bar]

# electron side carries 3 gammas (vertex, propagator, vertex): only odd n <= 3 can appear
BASIS_NH = [(n, h) for n in (1, 3) for h in range(0, n + 1)]

def pair_struct(tau_terms, e_terms, nh, hat_names, bar_names, gfac=()):
    """<S, B_{n,h}> : sum over S terms of tr[S_tau B_tau] tr[S_e B_e] ; S_tau = g5 X (g5 first).
    tau_terms: list of (coef, slots_after_g5) ; e_terms: list of (coef, slots); gfac: extra index factors"""
    n, h = nh
    Bt = basis_tau(n, h, hat_names, bar_names)
    Be = basis_e(hat_names, bar_names)
    tot = defaultdict(int)
    # tr[g5 X i g5 Bt] = i tr[g5 X g5 Bt] = i * sum conj(X) Bt
    Ttr = defaultdict(int)
    for c, X in tau_terms:
        for sg, Xc in g5conj(X):
            for cb, sb in Bt:
                for m, v in dr.trace_nog5(Xc + sb).items():
                    Ttr[m] += c * sg * cb * v
    Etr = defaultdict(int)
    for c, Y in e_terms:
        for m, v in dr.trace_nog5(Y + Be).items():
            Etr[m] += c * v
    R = amp.pmul_split({k: v for k, v in Ttr.items() if v}, {k: v for k, v in Etr.items() if v})
    if gfac:
        R = amp.contract_with(R, gfac)
    return R   # <S, Btilde> with Btilde = sum (g5 Gamma_A) x Gamma^A  (no factors of i)

@functools.lru_cache(maxsize=None)
def basis_norm(n, h):
    hat = ['z%d' % i for i in range(1, h + 1)]; bar = ['y%d' % i for i in range(1, n - h + 1)]
    hat2 = ['Z%d' % i for i in range(1, h + 1)]; bar2 = ['Y%d' % i for i in range(1, n - h + 1)]
    tau = [(c, sl) for c, sl in basis_tau(n, h, hat2, bar2)]
    e = [(1, basis_e(hat2, bar2))]
    R = pair_struct(tau, e, (n, h), hat, bar)
    val = 0
    for m, v in R.items():
        dp = sum(1 for f in m if f[0] == 'D')
        assert all(f[0] == 'D' for f in m), m
        val += v * D ** dp
    return sp.factor(val)

# ------------------------------------------------------------------ gamma2 for the 1+3 sector
MOM = amp.Mom(['lA', 'k'])

def _neg(d): return {k: -v for k, v in d.items()}

def gamma2_13_elems(j, b, side, place, piece):
    """open strings of gamma2 (X on photon j, B-vertex photon b adjacent to O on 'side'),
    placement 'XG'/'GX', piece 'bare' (massless X chain) or 'ct' (-K[X]).  Returns
    (tau_elems in matrix order incl. g5 vertex, e_elems, photon elems, lA-sign)"""
    k = {'k': 1}
    Pj, Pb = (k, _neg(k)) if j < b else (_neg(k), k)
    kX = _neg(Pj)
    if piece == 'bare':
        X = [massless_prop(MOM, {'lA': 1, **kX}), amp.qed_vertex('a%d' % j, 0), massless_prop(MOM, {'lA': 1})]
    else:
        X = [x_ct_massless(MOM, kX, 'a%d' % j)]
    g = [gen.g5_vertex()]
    Xg = X + g if place == 'XG' else g + X
    Vb = amp.qed_vertex('a%d' % b, 0)
    if side == 'V1':
        p0 = _neg(Pb)
        tau = Xg + [amp.tau_prop(MOM, p0), Vb]
    else:
        p3 = Pb
        tau = [Vb, amp.tau_prop(MOM, p3)] + Xg
    Ve_j = amp.qed_vertex('a%d' % j, 0); Ve_b = amp.qed_vertex('a%d' % b, 0)
    Se = massless_prop(MOM, k)   # electron: i kslash/k^2 (const i)
    e = [Ve_b, Se, Ve_j] if j < b else [Ve_j, Se, Ve_b]
    ph = [photon0(MOM, Pj), photon0(MOM, Pb)]
    lsign = -1 if kX.get('k', 0) < 0 else 1
    return tau, e, ph, lsign

def _expand_vec(name, lsign):
    d = dict(MOM.comp[name])
    if 'lA' in d:
        d['lA'] *= lsign
    return d

_cnt = [0]
def fresh():
    _cnt[0] += 1
    return 'c%d' % _cnt[0]

def reduce_term(coef, tau_slots, e_slots, scal, den, lsign, piece):
    """tensor-reduce one expanded term.  returns list of (sympy coef incl. integral, tau_slots, e_slots, idx-pairs)"""
    occ = []
    def conv(slots):
        outs = [(1, [])]
        for s in slots:
            if s == G5 or s[0] == 'i':
                outs = [(c, sl + [s]) for c, sl in outs]
                continue
            d = _expand_vec(s[1], lsign)
            new = []
            for c, sl in outs:
                for bvec, cc in d.items():
                    nm = fresh()
                    new.append((c * cc, sl + [('i', nm, s[2])], [(bvec, nm)]))
            # flatten occurrences into slots list markers
            outs = [(c, sl) for c, sl, _ in new]
            occ_lists.append([o for _, _, o in new])
        return outs
    # we must track occurrences per branch: do it explicitly
    results = []
    branches = [(Fraction(coef), [], [], [], [])]   # coef, tau, e, occ, sfac
    def extend_slots(branches, slots, which):
        out = []
        for (c, ts, es, oc, sf) in branches:
            partial = [(c, [], list(oc))]
            for s in slots:
                if s == G5 or s[0] == 'i':
                    partial = [(cc, sl + [s], o) for cc, sl, o in partial]
                    continue
                d = _expand_vec(s[1], lsign)
                newp = []
                for cc, sl, o in partial:
                    for bvec, cv in d.items():
                        nm = fresh()
                        newp.append((cc * cv, sl + [('i', nm, s[2])], o + [(bvec, nm)]))
                partial = newp
            for cc, sl, o in partial:
                if which == 't':
                    out.append((cc, sl, es, o, sf))
                else:
                    out.append((cc, ts, sl, o, sf))
        return out
    branches = extend_slots(branches, tau_slots, 't')
    branches = extend_slots(branches, e_slots, 'e')
    # scalar factors
    newb = []
    for (c, ts, es, oc, sf) in branches:
        part = [(c, list(oc), list(sf))]
        for f in scal:
            if f[0] == 'V':
                d = _expand_vec(f[1], lsign)
                part = [(cc * cv, o + [(bv, f[2])], s_) for cc, o, s_ in part for bv, cv in d.items()]
            elif f[0] == 'S':
                da = _expand_vec(f[1], lsign); db = _expand_vec(f[2], lsign)
                part = [(cc * ca * cb, o, s_ + [tuple(sorted((a, b_)))]) for cc, o, s_ in part
                        for a, ca in da.items() for b_, cb in db.items()]
            else:
                part = [(cc, o, s_ + [f]) for cc, o, s_ in part]
        for cc, o, s_ in part:
            newb.append((cc, ts, es, o, s_))
    branches = newb
    out = []
    for (c, ts, es, oc, sf) in branches:
        if c == 0:
            continue
        # denominators -> line indices: 1 lA^2, 2 (lA+k)^2, 3 k^2, 4 k^2-1
        a = [0, 0, 0, 0]
        for f in den:
            d = _expand_vec(f[1], lsign)
            if f[0] == 'T':
                assert d in ({'k': 1}, {'k': -1}), d; a[3] += 1
            else:
                if d in ({'k': 1}, {'k': -1}):
                    a[2] += 1
                elif d in ({'lA': 1}, {'lA': -1}):
                    a[0] += 1
                elif d in ({'lA': 1, 'k': 1}, {'lA': -1, 'k': -1}):
                    a[1] += 1
                else:
                    raise RuntimeError('den %s' % d)
        dpow = sum(1 for f in sf if f == ('D',)); ne = sum(1 for f in sf if f == ('XE',))
        sps = [f for f in sf if isinstance(f, tuple) and len(f) == 2 and f[0] in ('lA', 'k')]
        for idxp, coefs in wg.tensor_reduce(oc):
            for vp, wv in coefs.items():
                # scalar products (from reduction and explicit S) -> propagator powers
                allsp = list(vp) + sps
                terms = {tuple(a): sp.Integer(1)}
                for (x, y) in allsp:
                    new = defaultdict(lambda: sp.Integer(0))
                    for aa, cv in terms.items():
                        aa = list(aa)
                        if (x, y) == ('lA', 'lA'):
                            t = aa[:]; t[0] -= 1; new[tuple(t)] += cv
                        elif (x, y) == ('k', 'k'):
                            t = aa[:]; t[2] -= 1; new[tuple(t)] += cv
                        else:   # lA.k = ((lA+k)^2 - lA^2 - k^2)/2
                            t = aa[:]; t[1] -= 1; new[tuple(t)] += cv / 2
                            t = aa[:]; t[0] -= 1; new[tuple(t)] -= cv / 2
                            t = aa[:]; t[2] -= 1; new[tuple(t)] -= cv / 2
                    terms = new
                for aa, cv in terms.items():
                    if piece == 'bare':
                        if aa[0] <= 0 or aa[1] <= 0 or aa[3] <= 0:
                            continue
                        key = ('I2',) + tuple(aa)
                    else:
                        assert aa[0] == 0 and aa[1] == 0
                        if aa[3] <= 0:
                            continue
                        key = ('I1', aa[2], aa[3])
                    tot = sp.Rational(c.numerator, c.denominator) * wv * cv * D ** dpow * (2 / (4 - D)) ** ne
                    if tot != 0:
                        out.append((tot, ts, es, idxp, key))
    return out

# ------------------------------------------------------------------ KRbar driver
def gmulc(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])

def const_complex(elems):
    c = (Fraction(1), Fraction(0))
    for e in elems:
        c = gmulc(c, e['const'])
    return sp.Rational(c[0].numerator, c[0].denominator) + sp.I * sp.Rational(c[1].numerator, c[1].denominator)

def collect_gamma2(builders):
    """builders: list of (tau, e, ph, lsign, piece). returns dict (ts, es, idxp) -> sympy coef (exact in D),
    including element constants and MSbar e^{L gamma eps} factors."""
    acc = defaultdict(lambda: sp.Integer(0))
    for tau, e, ph, ls, piece in builders:
        cst = const_complex(tau + e + ph)
        ext = gen.expand_list(tau, ['0'] * len(tau))
        exe = gen.expand_list(e, ['0'] * len(e))
        exp_ = gen.expand_list(ph, ['0'] * len(ph))
        for (ct_, st, sct, dt) in ext:
            for (ce, se, sce, de) in exe:
                for (cp, sp_, scp, dp) in exp_:
                    terms = reduce_term(ct_ * ce * cp, st, se, sct + sce + scp, dt + de + dp, ls, piece)
                    for tot, ts, es, idxp, ikey in terms:
                        key = (tuple(ts), tuple(es), tuple(sorted(tuple(sorted(p)) for p in idxp)), ikey)
                        acc[key] += tot * cst
    return acc

def project(acc, nhs=None):
    """s_{n,h} = <S, Btilde_{n,h}> / <Btilde, Btilde> as exact sympy functions of D"""
    if nhs is None:
        nhs = BASIS_NH
    res = {}
    for nh in nhs:
        n, h = nh
        hat = ['z%d' % i for i in range(1, h + 1)]; bar = ['y%d' % i for i in range(1, n - h + 1)]
        tot = defaultdict(lambda: sp.Integer(0))
        for (ts, es, idxp, ikey), cf in acc.items():
            ts = list(ts); k = ts.index(G5)
            A, B = ts[:k], ts[k + 1:]
            # tr[A g5 B g5 Gamma] = tr[A conj(B) Gamma]
            tau_terms = [(sg, A + Bc) for sg, Bc in g5conj(B)]
            gf = [('G',) + tuple(sorted(p)) + (0,) for p in idxp]
            R = pair_struct_ab(tau_terms, [(1, list(es))], nh, hat, bar, gf)
            val = 0
            for m, v in R.items():
                assert all(f[0] == 'D' for f in m), m
                val += v * D ** len(m)
            if val != 0:
                tot[ikey] += cf * val
        nrm = basis_norm(n, h)
        res[nh] = {ik: sp.factor(sp.together(v / nrm)) for ik, v in tot.items() if sp.simplify(v) != 0}
    return res

def pair_struct_ab(tau_terms, e_terms, nh, hat_names, bar_names, gfac):
    """like pair_struct but tau terms are plain slot lists (g5 already removed by conjugation)"""
    n, h = nh
    Bt = basis_tau(n, h, hat_names, bar_names)
    Be = basis_e(hat_names, bar_names)
    Ttr = defaultdict(int)
    for c, X in tau_terms:
        for cb, sb in Bt:
            for m, v in dr.trace_nog5(X + sb).items():
                Ttr[m] += c * cb * v
    Etr = defaultdict(int)
    for c, Y in e_terms:
        for m, v in dr.trace_nog5(Y + Be).items():
            Etr[m] += c * v
    R = amp.pmul_split({k: v for k, v in Ttr.items() if v}, {k: v for k, v in Etr.items() if v})
    if gfac:
        R = amp.contract_with(R, gfac)
    return R

import gser

@functools.lru_cache(maxsize=None)
def int_series(ikey, top=2):
    """MSbar-normalised (e^{L gamma eps}) closed-form integral as gser.Ser up to eps^top"""
    if ikey[0] == 'I2':
        a1, a2, a3, a4 = ikey[1:]
        f = [(a1 + a2 - 2, 1, 1), (2 - a1, -1, 1), (2 - a2, -1, 1), (a1, 0, -1), (a2, 0, -1),
             (4 - a1 - a2, -2, -1), (4 - a1 - a2 - a3, -2, 1), (a1 + a2 + a3 + a4 - 4, 2, 1),
             (2, -1, -1), (a4, 0, -1)]
        sg = sp.Integer(-1) ** (a1 + a2 + a3 + a4); L = 2
    else:
        a3, a4 = ikey[1:]
        f = [(2 - a3, -1, 1), (a3 + a4 - 2, 1, 1), (2, -1, -1), (a4, 0, -1)]
        sg = sp.Integer(-1) ** (a3 + a4); L = 1
    return gser.gamma_prod(f, L, top) * sg

def ser_rational(r, top):
    rs = sp.expand(sp.series(sp.together(r.subs(D, 4 - 2 * eps)), eps, 0, top + 1).removeO())
    d = {}
    for term in sp.Add.make_args(rs):
        c, pw = term.as_coeff_exponent(eps)
        d[int(pw)] = d.get(int(pw), 0) + c
    return gser.Ser(d, top)

def laurent(coefs, top=0):
    """coefs: dict ikey -> rational function of D.  returns dict power -> coefficient (powers <= top)"""
    tot = None
    for ik, r in coefs.items():
        # need enough orders: rational part may have poles
        term = ser_rational(r, top + 4) * int_series(ik, top + 6)
        tot = term if tot is None else tot + term
    if tot is None:
        return {}
    return {p: sp.nsimplify(sp.simplify(tot.coeff(p))) for p in range(-4, top + 1)}

def ct2_13(j, b, side):
    builders = []
    for place in ('XG', 'GX'):
        for piece in ('bare', 'ct'):
            tau, e, ph, ls = gamma2_13_elems(j, b, side, place, piece)
            builders.append((tau, e, ph, ls, piece))
    acc = collect_gamma2(builders)
    proj = project(acc)
    return {nh: laurent(v, 0) for nh, v in proj.items() if v}

# ------------------------------------------------------------------ gamma2 for the 2+2 ST sector
def gamma2_22_elems(a, b, chain_order, place):
    """X_A chain with internal photons a,b (adjacent electron vertices), chain order (v1,v2),
    placement 'XG' (X_A g5) or 'GX' (g5 X_A).  IRR: tau lines in X_A massless, electron denominator
    massive (k^2-1), photons massless."""
    k = {'k': 1}
    first, second = (a, b) if a < b else (b, a)
    P = {first: k, second: _neg(k)}
    v1, v2 = chain_order
    K1 = _neg(P[v1]); K2 = _neg(P[v2])
    p2 = {'lA': 1}
    p1 = {**p2}; 
    for kk, vv in K2.items(): p1[kk] = p1.get(kk, 0) + vv
    p1 = {kk: vv for kk, vv in p1.items() if vv}
    p0 = {**p1}
    for kk, vv in K1.items(): p0[kk] = p0.get(kk, 0) + vv
    p0 = {kk: vv for kk, vv in p0.items() if vv}
    XA = [massless_prop(MOM, p0), amp.qed_vertex('a%d' % v1, 0), massless_prop(MOM, p1),
          amp.qed_vertex('a%d' % v2, 0), massless_prop(MOM, p2)]
    g = [gen.g5_vertex()]
    tau = XA + g if place == 'XG' else g + XA
    n = MOM.name(k)
    Se = {'const': (Fraction(0), Fraction(1)), 'opts': {'0': [(Fraction(1), [('v', n, 0)], [], [('T', n)])]}, 'kind': 'eprop'}
    e = [amp.qed_vertex('a%d' % second, 0), Se, amp.qed_vertex('a%d' % first, 0)]
    ph = [photon0(MOM, P[first]), photon0(MOM, P[second])]
    # lA lines: lA^2 and (lA + K2)^2 = (lA -/+ k)^2 ; orient so that (lA+k)^2 appears
    lsign = 1 if K2.get('k', 0) > 0 else -1
    return tau, e, ph, lsign

def ct2_22(a, b):
    builders = []
    for co in ((a, b), (b, a)):
        for place in ('XG', 'GX'):
            tau, e, ph, ls = gamma2_22_elems(a, b, co, place)
            builders.append((tau, e, ph, ls, 'bare'))
    acc = collect_gamma2(builders)
    proj = project(acc)
    return {nh: laurent(v, 0) for nh, v in proj.items() if v}
