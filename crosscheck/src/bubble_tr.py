"""
Exact one-loop tensor reduction of the tau bubble (lines 4: lB, 5: lB+P, P = k1+k2) in the F4b family, removing the
F4b ISP numerators ISP9 = (lA+lB)^2, ISP10 = (lB+k1)^2.

lB enters no other propagator, so with lB = (x/P^2) P + lB_perp, x = lB.P, the lB_perp dependence of the integrand is
only through lB_perp^2 = lB^2 - x^2/P^2, and the transverse (D-1 dimensional) average is
  < prod_{i=1}^{2m} (u_i.lB_perp) > = (lB_perp^2)^m / prod_{t=0}^{m-1} (D-1+2t) * sum_{pairings} prod (u_a.u_b)_perp,
  (u.v)_perp = u.v - (u.P)(v.P)/P^2.
All scalar products are then written with F4b denominators (M = 1):
  lB^2 = D4+1, x = (D5-D4-D8)/2, P^2 = D8, lA^2 = D1+1, lA.P = (D3-D1-D8)/2, k1.P = (D6+D8-D7)/2,
  lA.k1 = (D2-D1-D6)/2, k1^2 = D6.
Result: J(n1..n8, -r9, -r10) = sum_e c_e(D) J(n1-e1, ..., n8-e8, 0, 0) (e8 may be negative: 1/P^2 powers).
The template for (r9, r10) does not depend on n1..n8.  Usage: imported by src/collect4.py / tests.
"""
import sympy as sp
from functools import lru_cache
from itertools import product
from math import comb, factorial

Dd = sp.Symbol('D')
DS = sp.symbols('D1:9')          # D1..D8
D1, D2, D3, D4, D5, D6, D7, D8 = DS
yA, yK = sp.symbols('yA yK')     # lA_perp.lB_perp, k1_perp.lB_perp

def dfact(n):
    return 1 if n <= 0 else n * dfact(n - 2)

@lru_cache(maxsize=None)
def template(r9, r10):
    x = (D5 - D4 - D8) / 2
    lB2 = D4 + 1
    P2 = D8
    lA2 = D1 + 1
    lAP = (D3 - D1 - D8) / 2
    k1P = (D6 + D8 - D7) / 2
    lAk1 = (D2 - D1 - D6) / 2
    k12 = D6
    isp9 = lA2 + 2 * (x * lAP / P2 + yA) + lB2
    isp10 = lB2 + 2 * (x * k1P / P2 + yK) + k12
    N = sp.expand(isp9 ** r9 * isp10 ** r10)
    poly = sp.Poly(N, yA, yK)
    lperp2 = lB2 - x ** 2 / P2
    AA = lA2 - lAP ** 2 / P2
    KK = k12 - k1P ** 2 / P2
    AK = lAk1 - lAP * k1P / P2
    out = 0
    for (a, b), c in poly.terms():
        if (a + b) % 2:
            continue
        m = (a + b) // 2
        pair = 0
        for w in range(0, min(a, b) + 1):
            if (a - w) % 2 or (b - w) % 2:
                continue
            u = (a - w) // 2; v = (b - w) // 2
            cnt = comb(a, w) * comb(b, w) * factorial(w) * dfact(a - w - 1) * dfact(b - w - 1)
            pair += cnt * AA ** u * KK ** v * AK ** w
        den = sp.Integer(1)
        for t in range(m):
            den *= (Dd - 1 + 2 * t)
        out += c * pair * lperp2 ** m / den
    # exact monomial extraction: multiply by D8^K to clear 1/P^2, then Poly in D1..D8 over QQ(D)
    K = 2 * (r9 + r10) + 2
    num = sp.together(sp.expand(out * D8 ** K))
    nm, dn = sp.fraction(num)
    if dn.free_symbols & set(DS):
        raise RuntimeError('D_j left in the denominator')
    poly = sp.Poly(sp.expand(nm), *DS)
    res = {}
    for mon, c in poly.terms():
        ex = list(mon); ex[7] -= K
        res[tuple(ex)] = sp.factor(c / dn)
    return {k: v for k, v in res.items() if v != 0}

def reduce_integral(t):
    """F4b index tuple (10, t[8], t[9] <= 0) -> list of (sympy coef(D), ISP-free F4b index tuple)"""
    r9, r10 = -t[8], -t[9]
    if r9 < 0 or r10 < 0:
        raise ValueError('ISP in denominator: %s' % (t,))
    if r9 == 0 and r10 == 0:
        return [(sp.Integer(1), tuple(t))]
    out = []
    for ex, c in template(r9, r10).items():
        idx = tuple(t[k] - ex[k] for k in range(8)) + (0, 0)
        out.append((c, idx))
    return out

if __name__ == '__main__':
    import sys, time
    t0 = time.time()
    for r9 in range(5):
        for r10 in range(5 - r9):
            T = template(r9, r10)
            print('template', r9, r10, 'terms', len(T), '%.1fs' % (time.time() - t0), flush=True)
