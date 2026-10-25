"""
Fast product-with-contraction for epsilon-free index skeletons (path following).
Equivalent to amp.pmul_skel(p1, p2) when neither polynomial contains an 'E' factor and the product is
fully contracted; falls back to amp.pmul_skel otherwise.

Each free index occurs once in a p1 skeleton and once in a p2 skeleton.  A contraction graph of V/G
factors decomposes into open paths (vector ... vector -> S or B scalar product) and closed cycles
(-> D, or 4 if any segment is 4-dimensional).  The 4-dim (bar) flag of a path is the OR of the factor
flags and of the bar status of every index traversed, exactly as in dirac.contract.
"""
import os, sys
from fractions import Fraction
from math import gcd
from collections import defaultdict
sys.path.insert(0, os.path.dirname(__file__))
import dirac as dr
import amp

def _lcm(a, b):
    return a // gcd(a, b) * b

def _int_coefs(d):
    L = 1
    for v in d.values():
        if isinstance(v, Fraction):
            L = _lcm(L, v.denominator)
    return {k: int(v * L) for k, v in d.items()}, L

def _skel_map(sk):
    """idx -> ('v', vec, flag) | ('g', other, flag); returns (map, list of V entries, list of G factor ids)"""
    m = {}
    vs = []
    for n, f in enumerate(sk):
        if f[0] == 'V':
            m[f[2]] = ('v', f[1], f[3], n)
            vs.append((f[1], f[2], f[3], n))
        elif f[0] == 'G':
            if f[1] == f[2]:
                return None
            m[f[1]] = ('g', f[2], f[3], n)
            m[f[2]] = ('g', f[1], f[3], n)
        else:
            return None
    return m, vs

def _contract_pair(tm, tvs, em, evs, ntf, nef):
    """returns (power of 4, D-count, tuple of new scalar factors) or None if not fully contracted"""
    bar = dr._bar
    used_t = set(); used_e = set()
    new = []
    p4 = 0; nD = 0
    # open paths starting at V factors of t
    for (v, i, fl, n) in tvs:
        if n in used_t:
            continue
        used_t.add(n)
        cur = i; side = 'e'; f = fl
        while True:
            f = f or bar(cur)
            ent = (em if side == 'e' else tm).get(cur)
            if ent is None:
                return None
            kind, oth, fl2, nn = ent
            f = f or fl2
            (used_e if side == 'e' else used_t).add(nn)
            if kind == 'v':
                a, b = (v, oth) if v <= oth else (oth, v)
                new.append(('B' if f else 'S', a, b))
                break
            cur = oth
            side = 't' if side == 'e' else 'e'
    # open paths with both ends in e
    for (v, i, fl, n) in evs:
        if n in used_e:
            continue
        used_e.add(n)
        cur = i; side = 't'; f = fl
        while True:
            f = f or bar(cur)
            ent = (em if side == 'e' else tm).get(cur)
            if ent is None:
                return None
            kind, oth, fl2, nn = ent
            f = f or fl2
            (used_e if side == 'e' else used_t).add(nn)
            if kind == 'v':
                a, b = (v, oth) if v <= oth else (oth, v)
                new.append(('B' if f else 'S', a, b))
                break
            cur = oth
            side = 't' if side == 'e' else 'e'
    # cycles: remaining G factors
    if len(used_t) < ntf or len(used_e) < nef:
        # collect starting indices of unused G factors in t
        for idx, ent in tm.items():
            if ent[0] != 'g' or ent[3] in used_t:
                continue
            # walk the cycle starting from t-factor ent, index idx
            start_n = ent[3]
            used_t.add(start_n)
            f = ent[2]
            cur = ent[1]       # leave through the other index of this t factor
            side = 'e'
            f = f or bar(idx)
            while True:
                f = f or bar(cur)
                e2 = (em if side == 'e' else tm).get(cur)
                if e2 is None or e2[0] != 'g':
                    return None
                f = f or e2[2]
                if side == 't' and e2[3] == start_n:
                    break
                (used_e if side == 'e' else used_t).add(e2[3])
                cur = e2[1]
                side = 't' if side == 'e' else 'e'
            if f:
                p4 += 1
            else:
                nD += 1
        if len(used_t) < ntf or len(used_e) < nef:
            return None
    return p4, nD, tuple(new)

def pmul_skel_fast(p1, p2):
    s1 = amp.split_skel(p1); s2 = amp.split_skel(p2)
    for s in (s1, s2):
        for k in s:
            for f in k:
                if f[0] == 'E':
                    return amp.pmul_skel(p1, p2)
    # integer coefficients
    L1 = 1; L2 = 1
    for d in s1.values():
        for v in d.values():
            if isinstance(v, Fraction):
                L1 = _lcm(L1, v.denominator)
    for d in s2.values():
        for v in d.values():
            if isinstance(v, Fraction):
                L2 = _lcm(L2, v.denominator)
    A = {}; B = {}
    T = []
    for k, d in s1.items():
        mm = _skel_map(k)
        if mm is None:
            return amp.pmul_skel(p1, p2)
        items = []
        for a, ca in d.items():
            aid = A.setdefault(a, len(A))
            items.append((aid, int(ca * L1)))
        T.append((mm[0], mm[1], len(k), items))
    E = []
    for k, d in s2.items():
        mm = _skel_map(k)
        if mm is None:
            return amp.pmul_skel(p1, p2)
        items = []
        for b, cb in d.items():
            bid = B.setdefault(b, len(B))
            items.append((bid, int(cb * L2)))
        E.append((mm[0], mm[1], len(k), items))
    acc = defaultdict(int)
    for (tm, tvs, ntf, ti) in T:
        for (em, evs, nef, ei) in E:
            r = _contract_pair(tm, tvs, em, evs, ntf, nef)
            if r is None:
                # not fully contracted: generic fallback for this pair
                return amp.pmul_skel(p1, p2)
            p4, nD, new = r
            m4 = 4 ** p4
            for (aid, ca) in ti:
                cc = m4 * ca
                for (bid, cb) in ei:
                    acc[(aid, bid, nD, new)] += cc * cb
    Ainv = {v: k for k, v in A.items()}; Binv = {v: k for k, v in B.items()}
    out = defaultdict(int)
    den = L1 * L2
    for (aid, bid, nD, new), v in acc.items():
        if not v:
            continue
        mono = tuple(sorted(list(new) + [('D',)] * nD + list(Ainv[aid]) + list(Binv[bid])))
        out[mono] += v
    res = {}
    for k, v in out.items():
        if v:
            res[k] = Fraction(v, den) if den != 1 else v
    return res
