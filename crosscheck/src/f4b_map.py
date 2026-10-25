"""F4b -> F4a mapping including F4b ISP numerators (numerically verified, the numerical check in the session log (random Minkowski vectors, agreement 1e-15)).
Momentum relabelling lA' = lB, lB' = -(lA+k1), k1' = k1+k2, k2' = -k2 maps the F4b propagators onto F4a lines
(1..8) = F4b lines (4,5,2,3,1,8,7,6) and the F4b ISPs onto F4a denominators D_j (D9, D10 = F4a ISPs):
   (lB+k1)^2  [F4b ISP10] = D2 + D8 + D10 - D1 - D6 - D7
   (lA+lB)^2  [F4b ISP9 ] = 4 D1 - D2 + D3 + D5 + D6 + D7 - D9 - D10 + 5
An F4b integral with ISP powers (b9, b10) <= 0 becomes a finite integer combination of F4a integrals."""
from collections import defaultdict
PERM = [3, 4, 1, 2, 0, 7, 6, 5]                 # F4a line i (0-based) = F4b line PERM[i]
ISP10 = {2: 1, 8: 1, 10: 1, 1: -1, 6: -1, 7: -1}
ISP9 = {1: 4, 2: -1, 3: 1, 5: 1, 6: 1, 7: 1, 9: -1, 10: -1, 0: 5}   # key 0 = constant

def poly_pow(lin, n):
    """(sum_j c_j D_j)^n as dict exponent-tuple(10) -> int"""
    res = {(0,) * 10: 1}
    for _ in range(n):
        new = defaultdict(int)
        for ex, c in res.items():
            for j, cj in lin.items():
                e = list(ex)
                if j:
                    e[j - 1] += 1
                new[tuple(e)] += c * cj
        res = {k: v for k, v in new.items() if v}
    return res

def map_b(t):
    """F4b index tuple (10) -> list of (int coef, F4a index tuple (10))"""
    b9, b10 = t[8], t[9]
    if b9 > 0 or b10 > 0:
        raise ValueError('F4b integral with an ISP in the denominator: %s' % (t,))
    base = [t[PERM[i]] for i in range(8)] + [0, 0]
    p9 = poly_pow(ISP9, -b9); p10 = poly_pow(ISP10, -b10)
    out = defaultdict(int)
    for e9, c9 in p9.items():
        for e10, c10 in p10.items():
            idx = tuple(base[k] - e9[k] - e10[k] for k in range(10))
            out[idx] += c9 * c10
    return [(c, idx) for idx, c in out.items() if c]
