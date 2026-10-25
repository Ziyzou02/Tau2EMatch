"""
Laurent expansions of the F4a/F3 master integrals that are products, bananas or rings (M = 1,
measure d^Dk/(i pi^{D/2}) per loop, Minkowski propagators, NO e^{gamma eps} factors).
FIRE masters of F4a (results/fire F4a r1) are identified as (see ../conventions.md):
  A0^4               : j[0,1,1,1,1,0,0,0], j[1,0,1,1,1,0,0,0], j[1,1,1,0,1,0,0,0], j[1,1,1,1,0,0,0,0]
  A0 * Ta            : j[0,1,0,1,1,0,1,1], j[0,1,1,0,1,1,1,0], j[0,1,1,1,0,1,0,1], j[1,0,0,1,1,0,1,1], j[1,0,1,0,1,1,1,0],
                       j[1,0,1,1,0,1,0,1], j[1,1,0,0,1,0,1,1], j[1,1,0,1,0,0,1,1], j[1,1,1,0,0,0,1,1]
                       Ta = banana(M,M,0,0) = (+1) G(1,1) V_E(1,1,eps)
  RING  B^2 Bm       : j[1,1,0,1,1,0,1,1]
  BAN5  (M,M,M,M,0)  : j[1,1,1,0,1,0,1,0], j[1,1,1,1,0,0,0,1]
  BAN5d (M^2,M,M,M,0): j[1,1,1,0,2,0,1,0], j[1,1,1,2,0,0,0,1], j[1,1,2,0,1,0,1,0], j[1,1,2,1,0,0,0,1],
                       j[1,2,1,0,1,0,1,0], j[1,2,1,1,0,0,0,1]
  A0 * BAN4 (M^4)    : j[1,1,1,1,1,0,0,0]
  KITE (bubble x kite): j[1,1,1,1,1,0,1,1]   -> pySecDec (secdec/J19)
"""
import sys, os, json, time
sys.path.insert(0, os.path.dirname(__file__))
import mpmath as mp
from banana import Banana, laurent

mp.mp.dps = 32

def A0(eps):
    return -mp.gamma(-1 + eps)

def VE(a, b, c, D):
    return (mp.gamma(a + b + c - D) * mp.gamma(a + c - D / 2) * mp.gamma(b + c - D / 2) * mp.gamma(D / 2 - c)
            / (mp.gamma(a) * mp.gamma(b) * mp.gamma(D / 2) * mp.gamma(a + b + 2 * c - D)))

def G11(eps):
    return mp.gamma(eps) * mp.gamma(1 - eps) ** 2 / mp.gamma(2 - 2 * eps)

def Ta(eps):
    D = 4 - 2 * eps
    return G11(eps) * VE(1, 1, eps, D)

def BE(K, eps):
    return mp.gamma(eps) * mp.hyp2f1(eps, 1, mp.mpf(3) / 2, -K / 4)

def BE_series(eps, nmax):
    """B_E(K) = sum_n alpha_n K^{-eps-n} + beta_n K^{-1-n}, K > 4"""
    C1 = mp.gamma(mp.mpf(3) / 2) * mp.gamma(1 - eps) / mp.gamma(mp.mpf(3) / 2 - eps)
    C2 = 1 / (2 * (eps - 1))
    out = []
    for n in range(nmax + 1):
        al = mp.gamma(eps) * C1 * mp.power(4, eps) * mp.binomial(mp.mpf(1) / 2 - eps, n) * mp.power(4, n)
        be = (mp.gamma(eps) * C2 * 4 * mp.rf(1, n) * mp.rf(mp.mpf(1) / 2, n) / (mp.rf(2 - eps, n) * mp.factorial(n))
              * mp.power(-4, n))
        out.append((al, -eps - n))
        out.append((be, -1 - n))
    return out

def ring(eps, K0=mp.mpf(16), nmax=45):
    """j[1,1,0,1,1,0,1,1] = (+1) G11/Gamma(D/2) int_0^inf dK K^{D/2-1-eps} B_E(K)^2"""
    eps = mp.mpc(eps)
    D = 4 - 2 * eps
    f = lambda K: mp.power(K, D / 2 - 1 - eps) * BE(K, eps) ** 2
    num = mp.quad(f, [0, 1, 4, 8, K0])
    ser = BE_series(eps, nmax)
    tail = 0
    for (c1, p1) in ser:
        for (c2, p2) in ser:
            if mp.re(p1 + p2) < -2 * nmax - 1:
                continue
            p = D / 2 - 1 - eps + p1 + p2
            tail += -c1 * c2 * mp.power(K0, p + 1) / (p + 1)
    return G11(eps) / mp.gamma(D / 2) * (num + tail)

MASTERS = {
    'A0^4': lambda e: A0(e) ** 4,
    'A0*Ta': lambda e: A0(e) * Ta(e),
    'RING': ring,
    'BAN5': lambda e: Banana([(1, 1)] * 4 + [(0, 1)]).value(e),
    'BAN5d': lambda e: Banana([(1, 2)] + [(1, 1)] * 3 + [(0, 1)]).value(e),
    'A0*BAN4': lambda e: A0(e) * Banana([(1, 1)] * 4).value(e),
}

if __name__ == '__main__':
    which = sys.argv[1].split(',') if len(sys.argv) > 1 else list(MASTERS)
    os.makedirs('results/masters', exist_ok=True)
    for name in which:
        t0 = time.time()
        L = laurent(MASTERS[name], -5, 4, rho=mp.mpf('0.1'), npts=40)
        rec = {'name': name, 'rho': '0.1', 'npts': 40, 'dps': mp.mp.dps,
               'laurent': {str(n): [mp.nstr(mp.re(v), 28), mp.nstr(mp.im(v), 5)] for n, v in L.items()},
               'sec': time.time() - t0}
        json.dump(rec, open('results/masters/%s.json' % name.replace('*', '_').replace('^', ''), 'w'), indent=1)
        print(name, '%.0fs' % (time.time() - t0), {n: mp.nstr(mp.re(v), 18) for n, v in L.items()}, flush=True)
