"""
BMHV Dirac-trace and Lorentz-contraction engine.

Conventions: see ../conventions.md.  Metric (+,-,-,-), tr 1 = 4,
tr[g5 a b c d] = -4 i eps(a,b,c,d) (FeynCalc default, $LeviCivitaSign=-1).

BMHV traces with one gamma5 use the exact identity
    gamma5 = -(i/24) eps_{abcd} gamma^a gamma^b gamma^c gamma^d   (eps 4-dimensional)
so that tr[g5 s1..sn] = -(i/6) * sum_{S,P} m(S,P) eps(s_S) prod_P g_D(.,.)
with D-dimensional pairings g_D for the remaining slots.  The integer m(S,P) is
computed by brute force from the D-dim trace of n+4 gammas.  The prefactor -(i/6)
is NOT included in trace_g5(); callers multiply it in.

Objects
-------
slot   : ('v', vec, flag) slashed vector, ('i', idx, flag) gamma with index.
         flag = 1 means the barred (4-dim) projection of a D-dim object.
factor : ('S', a, b)        D-dim scalar product a.b (a<=b)
         ('B', a, b)        barred scalar product
         ('V', v, i, f)     v^i (f=1: barred projection)
         ('G', i, j, f)     g^{ij} (f=1: barred metric)
         ('E', s1,..,s4)    eps with slots ('v',v) / ('i',i)  (always barred)
         ('D',)             one power of D
A monomial is a sorted tuple of factors; a polynomial is a dict mono -> int/Fraction.
Indices whose names are in BARRED are 4-dimensional (external) indices.
"""
from fractions import Fraction
from itertools import combinations, permutations
from collections import defaultdict
import functools, pickle, os

BARRED = set()          # names of 4-dimensional (barred) Lorentz indices

def set_barred(names):
    BARRED.clear(); BARRED.update(names)

# ----------------------------------------------------------------- pairings
@functools.lru_cache(maxsize=None)
def pairings(n):
    """all perfect matchings of 0..n-1 with trace sign (-1)^{crossings}"""
    if n == 0:
        return (((), 1),)
    if n % 2:
        return ()
    out = []
    def rec(rest, acc, sgn):
        if not rest:
            out.append((tuple(acc), sgn)); return
        a = rest[0]
        for j in range(1, len(rest)):
            b = rest[j]
            rec(rest[1:j] + rest[j+1:], acc + [(a, b)], sgn * (-1) ** (j - 1))
    rec(tuple(range(n)), [], 1)
    return tuple(out)

def crossing_sign(pairs):
    s = 1
    pl = [tuple(sorted(p)) for p in pairs]
    for x in range(len(pl)):
        a, b = pl[x]
        for y in range(x + 1, len(pl)):
            c, d = pl[y]
            if (a < c < b < d) or (c < a < d < b):
                s = -s
    return s

def perm_sign(p):
    p = list(p); s = 1
    for i in range(len(p)):
        while p[i] != i:
            j = p[i]; p[i], p[j] = p[j], p[i]; s = -s
    return s

_TPL_CACHE = {}
_TPL_FILE = os.path.join(os.environ.get("CROSSCHECK_CACHE_ROOT", os.path.join(os.path.dirname(__file__), "..", "cache")), "g5templates.pkl")

def g5_template(n):
    """list of (S (4 sorted positions), P (pairs of remaining positions), m)"""
    if n in _TPL_CACHE:
        return _TPL_CACHE[n]
    if os.path.exists(_TPL_FILE):
        with open(_TPL_FILE, 'rb') as fh:
            _TPL_CACHE.update(pickle.load(fh))
        if n in _TPL_CACHE:
            return _TPL_CACHE[n]
    res = []
    if n >= 4 and n % 2 == 0:
        perms = list(permutations(range(4)))
        for S in combinations(range(n), 4):
            rest = [k for k in range(n) if k not in S]
            for (P, _) in pairings(len(rest)):
                Pr = [(rest[a], rest[b]) for (a, b) in P]
                m = 0
                for pi in perms:
                    # gamma^a..gamma^d at positions 0..3, slots at 4..
                    full = [(k, 4 + S[pi[k]]) for k in range(4)] + [(4 + a, 4 + b) for (a, b) in Pr]
                    m += crossing_sign(full) * perm_sign(pi)
                # ε_{abcd} g^{a s_S[pi0]}.. = sgn(pi) eps(s_S)  ;  trace prefactor 4
                m *= 4
                if m:
                    # tr[g5 ..] = kappa (i/24) * m * eps * prod ; kappa=-1  -> -(i/24) m ; we return m/4 and
                    # prefactor -(i/6):  -(i/24)*m = -(i/6)*(m/4)
                    assert m % 4 == 0
                    res.append((S, tuple(Pr), m // 4))
    _TPL_CACHE[n] = res
    os.makedirs(os.path.dirname(_TPL_FILE), exist_ok=True)
    with open(_TPL_FILE, 'wb') as fh:
        pickle.dump(_TPL_CACHE, fh)
    return res

# ----------------------------------------------------------------- contraction
def _bar(i):
    return i in BARRED

def pair_slots(x, y):
    """contraction factor of two trace slots (D-dim pairing). returns (coef_factor, factor) ;
    factor None means pure number in coef_factor (int) or 'D'"""
    tx, ty = x[0], y[0]
    if tx == 'v' and ty == 'v':
        a, b = sorted((x[1], y[1]))
        return ('B' if (x[2] or y[2]) else 'S', a, b)
    if tx == 'v' and ty == 'i':
        return ('V', x[1], y[1], 1 if (x[2] or y[2] or _bar(y[1])) else 0)
    if tx == 'i' and ty == 'v':
        return ('V', y[1], x[1], 1 if (x[2] or y[2] or _bar(x[1])) else 0)
    # index-index
    i, j = x[1], y[1]
    f = 1 if (x[2] or y[2] or _bar(i) or _bar(j)) else 0
    if i == j:
        return ('N', 4 if f else 'D')
    a, b = sorted((i, j))
    return ('G', a, b, f)

def _eps_slot(s):
    return (s[0], s[1])

def _idx_list(f):
    t = f[0]
    if t == 'V':
        return [f[2]]
    if t == 'G':
        return [f[1], f[2]]
    if t == 'E':
        return [s[1] for s in f[1:] if s[0] == 'i']
    return []

def _gbar(s, t):
    """barred contraction of two eps slots"""
    if s[0] == 'v' and t[0] == 'v':
        a, b = sorted((s[1], t[1])); return ('B', a, b)
    if s[0] == 'v':
        return ('V', s[1], t[1], 1)
    if t[0] == 'v':
        return ('V', t[1], s[1], 1)
    if s[1] == t[1]:
        return ('N', 4)
    a, b = sorted((s[1], t[1])); return ('G', a, b, 1)

_PERM4 = [(p, perm_sign(p)) for p in permutations(range(4))]

def contract(factors, coef=1):
    """fully contract repeated indices; returns dict mono->coef"""
    out = defaultdict(int)
    stack = [(coef, list(factors))]
    while stack:
        c, fs = stack.pop()
        # expand 'N' factors (numbers / D)
        nf = []
        for f in fs:
            if f[0] == 'N':
                if f[1] == 'D':
                    nf.append(('D',))
                else:
                    c *= f[1]
            else:
                nf.append(f)
        fs = nf
        if c == 0:
            continue
        # find a repeated index
        pos = {}
        hit = None
        for k, f in enumerate(fs):
            il = _idx_list(f)
            if f[0] == 'E':
                if len(set(il)) < len(il):
                    hit = ('zero',); break
                # repeated vector slot -> zero
                vs = [s[1] for s in f[1:] if s[0] == 'v']
                if len(set(vs)) < len(vs):
                    hit = ('zero',); break
            if f[0] == 'G' and f[1] == f[2]:
                hit = ('self', k); break
            for i in il:
                if i in pos:
                    hit = ('pair', pos[i], k, i); break
                pos[i] = k
            if hit:
                break
        if hit is None:
            # no index contractions left; handle two eps
            eps = [k for k, f in enumerate(fs) if f[0] == 'E']
            if len(eps) >= 2:
                k1, k2 = eps[0], eps[1]
                e1, e2 = fs[k1], fs[k2]
                rest = [f for k, f in enumerate(fs) if k not in (k1, k2)]
                for (p, sg) in _PERM4:
                    new = rest + [_gbar(e1[1 + a], e2[1 + p[a]]) for a in range(4)]
                    stack.append((-sg * c, new))
                continue
            out[tuple(sorted(fs))] += c
            continue
        if hit[0] == 'zero':
            continue
        if hit[0] == 'self':
            k = hit[1]; f = fs[k]
            rest = fs[:k] + fs[k+1:]
            fl = f[3] or _bar(f[1])
            if fl:
                stack.append((4 * c, rest))
            else:
                stack.append((c, rest + [('D',)]))
            continue
        _, k1, k2, i = hit
        f1, f2 = fs[k1], fs[k2]
        rest = [f for k, f in enumerate(fs) if k not in (k1, k2)]
        b = _bar(i)
        # order so that eps (if any) is f1
        if f2[0] == 'E' and f1[0] != 'E':
            f1, f2 = f2, f1
        if f1[0] == 'E' and f2[0] == 'E':
            # two eps sharing an index: expand determinant directly
            for (p, sg) in _PERM4:
                new = rest + [_gbar(f1[1 + a], f2[1 + p[a]]) for a in range(4)]
                stack.append((-sg * c, new))
            continue
        if f1[0] == 'E':
            sl = list(f1[1:])
            j = [q for q in range(4) if sl[q] == ('i', i)][0]
            if f2[0] == 'V':
                sl[j] = ('v', f2[1])
            else:  # G
                other = f2[2] if f2[1] == i else f2[1]
                sl[j] = ('i', other)
            stack.append((c, rest + [('E',) + tuple(sl)]))
            continue
        # both non-eps: V/G combinations
        if f1[0] == 'V' and f2[0] == 'V':
            a, bb = sorted((f1[1], f2[1]))
            fl = f1[3] or f2[3] or b
            stack.append((c, rest + [('B' if fl else 'S', a, bb)]))
            continue
        if f1[0] == 'G' and f2[0] == 'V':
            f1, f2 = f2, f1
        if f1[0] == 'V' and f2[0] == 'G':
            other = f2[2] if f2[1] == i else f2[1]
            fl = 1 if (f1[3] or f2[3] or b) else 0
            stack.append((c, rest + [('V', f1[1], other, fl)]))
            continue
        # G-G
        o1 = f1[2] if f1[1] == i else f1[1]
        o2 = f2[2] if f2[1] == i else f2[1]
        fl = 1 if (f1[3] or f2[3] or b) else 0
        if o1 == o2:
            if fl or _bar(o1):
                stack.append((4 * c, rest))
            else:
                stack.append((c, rest + [('D',)]))
        else:
            a, bb = sorted((o1, o2))
            stack.append((c, rest + [('G', a, bb, fl)]))
    return {k: v for k, v in out.items() if v != 0}

# ----------------------------------------------------------------- traces
def trace_nog5(slots):
    """tr[s1...sn] with tr1=4; returns dict mono->int (uncontracted pair factors are contracted)"""
    n = len(slots)
    out = defaultdict(int)
    if n % 2:
        return {}
    for (P, sg) in pairings(n):
        fs = [pair_slots(slots[a], slots[b]) for (a, b) in P]
        for k, v in contract(fs, 4 * sg).items():
            out[k] += v
    return {k: v for k, v in out.items() if v}

def trace_g5(slots):
    """tr[g5 s1...sn] / (-(i/6)) ; returns dict mono->int"""
    n = len(slots)
    out = defaultdict(int)
    if n % 2 or n < 4:
        return {}
    for (S, P, m) in g5_template(n):
        eps = ('E',) + tuple(_eps_slot(slots[k]) for k in S)
        fs = [eps] + [pair_slots(slots[a], slots[b]) for (a, b) in P]
        for k, v in contract(fs, m).items():
            out[k] += v
    return {k: v for k, v in out.items() if v}

# ----------------------------------------------------------------- polynomial ops
def pmul(p1, p2, extra=()):
    """product of polynomials with full contraction"""
    out = defaultdict(int)
    for m1, c1 in p1.items():
        for m2, c2 in p2.items():
            for k, v in contract(list(m1) + list(m2) + list(extra), c1 * c2).items():
                out[k] += v
    return {k: v for k, v in out.items() if v}

def padd(*ps, coefs=None):
    out = defaultdict(int)
    for n, p in enumerate(ps):
        c = 1 if coefs is None else coefs[n]
        for k, v in p.items():
            out[k] += c * v
    return {k: v for k, v in out.items() if v}

def pscale(p, c):
    return {k: v * c for k, v in p.items() if v * c}

def poly_from_factors(fs, coef=1):
    return contract(list(fs), coef)
