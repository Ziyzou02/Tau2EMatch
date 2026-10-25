"""
Generic amplitude assembly: elements with expansion options -> pieces -> traces -> contraction
-> canonical integral family -> scalar integrals J(n1..nk) with coefficients in Q(D).
Used for the three-loop transfer (transfer3.py) and the four-loop source.
Conventions: ../conventions.md.  All Feynman-rule constants are tracked exactly; coupling
constants common to all diagrams of a class are factored out by the caller.
"""
import sys, os, itertools
from fractions import Fraction
from collections import defaultdict
import sympy as sp
sys.path.insert(0, os.path.dirname(__file__))
import dirac as dr
import weingarten as wg

G5 = ('g5',)
Dsym = sp.Symbol('D')

# ------------------------------------------------------------------ momenta
class Mom:
    """momenta as dicts basis->int ; registry of composite names"""
    def __init__(self, basis):
        self.basis = list(basis)
        self.comp = {}
    def name(self, d):
        items = [(b, d.get(b, 0)) for b in self.basis if d.get(b, 0)]
        if not items:
            return None
        # canonical sign: first nonzero coefficient positive is NOT imposed (slashes need the sign)
        nm = ''.join(('+' if c > 0 else '-') + (str(abs(c)) if abs(c) != 1 else '') + b for b, c in items)
        self.comp[nm] = dict(items)
        return nm
    def split_q(self, d, qname='q'):
        d0 = {b: c for b, c in d.items() if b != qname and c}
        return d0, d.get(qname, 0)

def gmul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])

# ------------------------------------------------------------------ elements
# element: {'const': (re,im) Fractions, 'opts': {order: [ (coef, slots, scal, den), ...]}}
def tau_prop(M, P, qname='q', mass=True):
    d0, c = M.split_q(P, qname)
    n0 = M.name(d0)
    opts = {'0': [(Fraction(1), [('v', n0, 0)], [], [('T', n0)])]}
    if mass:
        opts['0'].append((Fraction(1), [], [], [('T', n0)]))
    if c:
        q = [(Fraction(c), [('i', 'nu', 1)], [], [('T', n0)]),
             (Fraction(-2 * c), [('v', n0, 0)], [('V', n0, 'nu', 1)], [('T', n0), ('T', n0)])]
        if mass:
            q.append((Fraction(-2 * c), [], [('V', n0, 'nu', 1)], [('T', n0), ('T', n0)]))
        opts['q'] = q
    return {'const': (Fraction(0), Fraction(1)), 'opts': opts, 'kind': 'tprop'}

def qed_vertex(idx, bar=0):
    return {'const': (Fraction(0), Fraction(-1)), 'opts': {'0': [(Fraction(1), [('i', idx, bar)], [], [])]},
            'kind': 'qed'}

def gsort(i, j, f=1):
    a, b = sorted((i, j)); return ('G', a, b, f)

def dipole_vertex(M, idx, Kin, qname='q', idx_is_ext=False):
    """+ i d sigmabar^{idx nu} Kbar_nu gamma5  (Kin incoming photon momentum dict); constant d factored out.
    sigmabar^{b n} K_n = i (gammabar^b Kslashbar - Kbar^b)  =>  vertex = -(gammabar^b Kbar-slash - Kbar^b) gamma5"""
    d0, c = M.split_q(Kin, qname)
    opts = {}
    if d0:
        n0 = M.name(d0)
        opts['0'] = [(Fraction(-1), [('i', idx, 1), ('v', n0, 1), G5], [], []),
                     (Fraction(1), [G5], [('V', n0, idx, 1)], [])]
    if c:
        opts['q'] = [(Fraction(-c), [('i', idx, 1), ('i', 'nu', 1), G5], [], []),
                     (Fraction(c), [G5], [gsort(idx, 'nu')], [])]
    return {'const': (Fraction(1), Fraction(0)), 'opts': opts, 'kind': 'dip'}

def photon_prop(M, K, qname='q'):
    d0, c = M.split_q(K, qname)
    n0 = M.name(d0)
    opts = {'0': [(Fraction(1), [], [], [('Q', n0)])]}
    if c:
        # 1/(K0 + c q)^2 -> -2 c K0.q / K0^4
        opts['q'] = [(Fraction(-2 * c), [], [('V', n0, 'nu', 1)], [('Q', n0), ('Q', n0)])]
    return {'const': (Fraction(0), Fraction(-1)), 'opts': opts, 'kind': 'phot'}

def e_prop(M, K):
    """electron propagator i(Kslash + pslash + m)/((K+p)^2 - m^2), on shell p^2=m^2, K q-free"""
    n0 = M.name(K)
    opts = {'0': [(Fraction(1), [('v', n0, 0)], [], [('Q', n0)])],
            'm': [(Fraction(1), [], [], [('Q', n0)])],
            'p': [(Fraction(1), [('i', 'rho', 1)], [], [('Q', n0)]),
                  (Fraction(-2), [('v', n0, 0)], [('V', n0, 'rho', 1)], [('Q', n0), ('Q', n0)])]}
    return {'const': (Fraction(0), Fraction(1)), 'opts': opts, 'kind': 'eprop'}

# ------------------------------------------------------------------ duals
DUALS = {
    'a1': ((Fraction(-1, 96), Fraction(0)), [('i', 'r1', 1), ('i', 's1', 1)],
           [('E', ('i', 'mu'), ('i', 'nu'), ('i', 'r1'), ('i', 's1'))]),
    'a2': ((Fraction(0), Fraction(-1, 384)), [('i', 'da', 1), ('i', 'db', 1), ('i', 'dc', 1), ('i', 'dd', 1)],
           [('E', ('i', 'da'), ('i', 'db'), ('i', 'dc'), ('i', 'dd')), gsort('mu', 'nu')]),
    't1': ((Fraction(0), Fraction(1, 6)), [('i', 'da', 1), ('i', 'db', 1), ('i', 'dc', 1)],
           [('E', ('i', 'da'), ('i', 'db'), ('i', 'dc'), ('i', 'mu')), gsort('nu', 'rho')]),
    't2': ((Fraction(0), Fraction(1, 6)), [('i', 'da', 1), ('i', 'db', 1), ('i', 'dc', 1)],
           [('E', ('i', 'da'), ('i', 'db'), ('i', 'dc'), ('i', 'nu')), gsort('mu', 'rho')]),
    't3': ((Fraction(0), Fraction(1, 6)), [('i', 'da', 1), ('i', 'db', 1), ('i', 'dc', 1)],
           [('E', ('i', 'da'), ('i', 'db'), ('i', 'dc'), ('i', 'rho')), gsort('mu', 'nu')]),
    't4': ((Fraction(1), Fraction(0)), [('i', 'dt', 1)],
           [('E', ('i', 'mu'), ('i', 'nu'), ('i', 'rho'), ('i', 'dt'))]),
}
MDUALS = ['a1', 'a2']
PDUALS = ['t1', 't2', 't3', 't4']
BARRED_IDX = {'mu', 'nu', 'rho', 'r1', 's1', 'da', 'db', 'dc', 'dd', 'dt'}

# ------------------------------------------------------------------ expansion
def expand_chain(elems, order_choice):
    """elems: list; order_choice: list of orders (same length).  returns list of
    (coef Fraction, slots, scal, den) for the product (cartesian over options)."""
    lists = []
    for e, o in zip(elems, order_choice):
        if o not in e['opts']:
            return []
        lists.append(e['opts'][o])
    out = []
    for combo in itertools.product(*lists):
        c = Fraction(1); sl = []; sc = []; dn = []
        for (cc, s, x, d) in combo:
            c *= cc; sl += s; sc += x; dn += d
        if c:
            out.append((c, sl, sc, dn))
    return out

def const_of(elems):
    c = (Fraction(1), Fraction(0))
    for e in elems:
        c = gmul(c, e['const'])
    return c

def tau_trace_poly(slots, scal, den, coef):
    """tr[... g5 ...] (one g5) -> poly; includes -(i/6) as imaginary marker returned separately"""
    k = slots.index(G5)
    rot = slots[k + 1:] + slots[:k]
    assert G5 not in rot
    T = dr.trace_g5(rot)
    extra = list(scal) + list(den)
    out = defaultdict(int)
    for m, v in T.items():
        for mm, vv in dr.contract(list(m) + extra, v).items():
            out[mm] += vv
    # multiply coefficient
    return {k_: v * coef for k_, v in out.items() if v}

def poly_trace_nog5(slots, scal, den, coef):
    T = dr.trace_nog5(slots)
    extra = list(scal) + list(den)
    out = defaultdict(int)
    for m, v in T.items():
        for mm, vv in dr.contract(list(m) + extra, v).items():
            out[mm] += vv
    return {k_: v * coef for k_, v in out.items() if v}

def add_into(acc, p, c=1):
    for k, v in p.items():
        acc[k] += c * v

def contract_with(p, extra):
    out = defaultdict(int)
    for m, v in p.items():
        for mm, vv in dr.contract(list(m) + list(extra), v).items():
            out[mm] += vv
    return {k: v for k, v in out.items() if v}

def pmul_split(p1, p2):
    """product with contraction, assuming no eps*eps remains (or handled by contract)."""
    out = defaultdict(int)
    for m1, c1 in p1.items():
        l1 = list(m1)
        for m2, c2 in p2.items():
            for k, v in dr.contract(l1 + list(m2), c1 * c2).items():
                out[k] += v
    return {k: v for k, v in out.items() if v}

# ------------------------------------------------------------------ skeleton-grouped products
_IDX = ('V', 'G', 'E')

def split_skel(p):
    """dict mono->coef  ->  dict skeleton -> dict scalar-tuple -> coef"""
    out = {}
    for m, c in p.items():
        sk = []; sc = []
        for f in m:
            (sk if f[0] in _IDX else sc).append(f)
        d = out.setdefault(tuple(sk), {})
        key = tuple(sc)
        d[key] = d.get(key, 0) + c
    return out

def pmul_skel(p1, p2, extra=()):
    """product with full contraction of index skeletons; scalar parts multiplied as polynomials"""
    s1 = split_skel(p1); s2 = split_skel(p2) if p2 is not None else {(): {(): 1}}
    out = defaultdict(int)
    ex = list(extra)
    for k1, d1 in s1.items():
        l1 = list(k1)
        for k2, d2 in s2.items():
            C = dr.contract(l1 + list(k2) + ex, 1)
            if not C:
                continue
            for cm, cc in C.items():
                cml = list(cm)
                for a, ca in d1.items():
                    for b, cb in d2.items():
                        mono = tuple(sorted(cml + list(a) + list(b)))
                        out[mono] += cc * ca * cb
    return {k: v for k, v in out.items() if v}

def contract_with_skel(p, extra):
    return pmul_skel(p, None, extra)
