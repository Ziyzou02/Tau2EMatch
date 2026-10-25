"""
Isotropic (O(D)) averaging of products of barred scalar products for vacuum integrals.

<prod_{k} Bbar(u_{2k-1}, u_{2k})> = sum_{tau} Kbar_n(type(pi0, tau); D) prod_{(x,y) in tau} S(u_x, u_y)

pi0 = {(0,1),(2,3),...}; Kbar = A4 * Wg_D in the commutative algebra of pairing-pair functions
that depend only on the coset type (cycle type of pi0 U tau).  A4 = sum 4^{l(lambda)} delta_lambda,
Wg_D = inverse of M = sum D^{l(lambda)} delta_lambda.  Exact rational functions of D (sympy).
"""
import itertools, functools, pickle, os
import sympy as sp

Dsym = sp.Symbol('D')

def all_pairings(n2):
    pts = tuple(range(n2))
    out = []
    def rec(rest, acc):
        if not rest:
            p = [None] * n2
            for a, b in acc:
                p[a] = b; p[b] = a
            out.append(tuple(p)); return
        a = rest[0]
        for j in range(1, len(rest)):
            rec(rest[1:j] + rest[j+1:], acc + [(a, rest[j])])
    rec(pts, [])
    return out

def ptype(p, q):
    """cycle type (sorted tuple of half-lengths) of union of pairings p, q"""
    n2 = len(p); seen = [False] * n2; lam = []
    for s in range(n2):
        if seen[s]:
            continue
        x = s; length = 0
        while True:
            seen[x] = True; y = p[x]; seen[y] = True; length += 1
            x = q[y]
            if x == s:
                break
        lam.append(length)
    return tuple(sorted(lam, reverse=True))

_CACHE_FILE = os.path.join(os.environ.get("CROSSCHECK_CACHE_ROOT", os.path.join(os.path.dirname(__file__), "..", "cache")), "kbar.pkl")
_KB = {}

def kbar(n, gdim=4):
    """dict type -> sympy rational function of D, for averaging products of n barred products
    (gdim=4) or hatted products (gdim = D-4, pass gdim='hat')."""
    key = (n, gdim)
    if key in _KB:
        return _KB[key]
    if os.path.exists(_CACHE_FILE):
        with open(_CACHE_FILE, 'rb') as fh:
            _KB.update(pickle.load(fh))
        if key in _KB:
            return _KB[key]
    P = all_pairings(2 * n)
    pi0 = tuple(k ^ 1 for k in range(2 * n))
    types = sorted(set(ptype(pi0, t) for t in P))
    reps = {}
    for t in P:
        ty = ptype(pi0, t)
        reps.setdefault(ty, t)
    # structure constants c[nu][(lam,mu)]
    c = {}
    for nu in types:
        tau = reps[nu]
        cnt = {}
        for s in P:
            k = (ptype(pi0, s), ptype(s, tau))
            cnt[k] = cnt.get(k, 0) + 1
        c[nu] = cnt
    w = {nu: sp.Symbol('w%d' % i) for i, nu in enumerate(types)}
    ident = tuple([1] * n)
    eqs = []
    for kappa in types:
        expr = 0
        for (lam, nu), cc in c[kappa].items():
            expr += Dsym ** len(lam) * w[nu] * cc
        eqs.append(sp.Eq(expr, 1 if kappa == ident else 0))
    sol = sp.solve(eqs, list(w.values()), dict=True)[0]
    g = 4 if gdim == 4 else (Dsym - 4)
    res = {}
    for kappa in types:
        expr = 0
        for (lam, nu), cc in c[kappa].items():
            expr += g ** len(lam) * sol[w[nu]] * cc
        res[kappa] = sp.factor(sp.simplify(expr))
    _KB[key] = res
    os.makedirs(os.path.dirname(_CACHE_FILE), exist_ok=True)
    with open(_CACHE_FILE, 'wb') as fh:
        pickle.dump(_KB, fh)
    return res

@functools.lru_cache(maxsize=None)
def pairing_list(n2):
    return all_pairings(n2)

def average_bars(blist, gdim=4):
    """blist: list of (u,v) vector-label pairs of barred products.
    returns list of (coef_sympy, list_of_S_pairs)"""
    n = len(blist)
    if n == 0:
        return [(sp.Integer(1), [])]
    K = kbar(n, gdim)
    slots = [x for pr in blist for x in pr]
    pi0 = tuple(k ^ 1 for k in range(2 * n))
    out = {}
    for t in pairing_list(2 * n):
        ty = ptype(pi0, t)
        coef = K[ty]
        if coef == 0:
            continue
        prs = []
        for a in range(2 * n):
            b = t[a]
            if a < b:
                prs.append(tuple(sorted((slots[a], slots[b]))))
        key = tuple(sorted(prs))
        out[key] = out.get(key, 0) + coef
    return [(sp.factor(v), list(k)) for k, v in out.items() if v != 0]

if __name__ == '__main__':
    for n in range(1, 5):
        print(n, kbar(n))
    # check: single vector, <(lbar^2)^2> = 4*6/(D(D+2)) (l^2)^2
    r = average_bars([('l', 'l'), ('l', 'l')])
    print(r, sp.factor(sum(c for c, _ in r) - sp.Integer(24) / (Dsym * (Dsym + 2))))

# ---------------------------------------------------------------- open-index tensor reduction
_WG = {}
def wg_types(n):
    """O(D) Weingarten function on pairings of 2n points: dict coset-type -> sympy rational in D"""
    if n in _WG:
        return _WG[n]
    P = all_pairings(2 * n)
    pi0 = tuple(k ^ 1 for k in range(2 * n))
    types = sorted(set(ptype(pi0, t) for t in P))
    reps = {}
    for t in P:
        reps.setdefault(ptype(pi0, t), t)
    c = {}
    for nu in types:
        tau = reps[nu]; cnt = {}
        for s in P:
            k = (ptype(pi0, s), ptype(s, tau)); cnt[k] = cnt.get(k, 0) + 1
        c[nu] = cnt
    w = {nu: sp.Symbol('w%d' % i) for i, nu in enumerate(types)}
    ident = tuple([1] * n)
    eqs = []
    for kappa in types:
        expr = 0
        for (lam, nu), cc in c[kappa].items():
            expr += Dsym ** len(lam) * w[nu] * cc
        eqs.append(sp.Eq(expr, 1 if kappa == ident else 0))
    sol = sp.solve(eqs, list(w.values()), dict=True)[0]
    _WG[n] = {nu: sp.factor(sol[w[nu]]) for nu in types}
    return _WG[n]

def tensor_reduce(occ):
    """occ: list of (vector label, index name), vacuum integral over the vectors' common O(D).
    returns list of (index pairs list, dict {tuple of sorted vector pairs: sympy coef})"""
    m = len(occ)
    if m % 2:
        return []
    if m == 0:
        return [([], {(): sp.Integer(1)})]
    n = m // 2
    W = wg_types(n)
    P = pairing_list(m)
    out = []
    for s in P:
        idxp = [(occ[a][1], occ[s[a]][1]) for a in range(m) if a < s[a]]
        coefs = {}
        for t in P:
            wv = W[ptype(s, t)]
            if wv == 0:
                continue
            vp = tuple(sorted(tuple(sorted((occ[a][0], occ[t[a]][0]))) for a in range(m) if a < t[a]))
            coefs[vp] = coefs.get(vp, 0) + wv
        coefs = {k: sp.factor(v) for k, v in coefs.items() if v != 0}
        if coefs:
            out.append((idxp, coefs))
    return out
