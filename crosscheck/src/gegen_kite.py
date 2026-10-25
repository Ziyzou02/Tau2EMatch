"""
Independent D = 4 evaluation of the finite KITE-sector integral F1 = j[F4a, 2,2,1,1,1,0,1,1] by the Gegenbauer
(hyperspherical) method in position space -- no sector decomposition, no IBP.

Graph (from the F4a momentum routing): vertices P (bubble end with triangle lines 4,5), Q (bubble end with the
massless lines 7,8), W (lines 3,4,7), Y (lines 3,5,8).  Bubble lines 1,2 (squared): P-Q; triangle P-W, P-Y, W-Y;
massless Q-W, Q-Y.  Euclidean, M = 1, Q at the origin:
  F1_E = (16 pi^2)^4 int d^4x d^4w d^4y G2(x)^2 G1(x-w) G1(x-y) G1(w-y) G0(w) G0(y),
  G1(r) = K1(r)/(4 pi^2 r), G2(r) = K0(r)/(8 pi^2), G0(r) = 1/(4 pi^2 r^2),
  G1(x-w) = (1/(2 pi^2 r_x r_w)) sum_n (n+1) I_{n+1}(r<) K_{n+1}(r>) C^1_n(xhat.what).
Angular integrals give (2 pi^2)^3/(n+1) for n = m = l, hence
  F1_E = 64 sum_n (n+1)^2 int dr_x dr_w dr_y  r_x K0(r_x)^2 /(r_w r_y) IK_n(x,w) IK_n(x,y) IK_n(w,y),
  IK_n(a,b) = I_{n+1}(min) K_{n+1}(max);   Minkowski F1 = (-1)^9 F1_E.
Each ordering of the three radii is mapped to r_c (largest) and u, v in [0,1] (smooth integrand per region);
tanh-sinh quadrature in u, v and in t = log r_c.  Usage: python3 src/gegen_kite.py nmax npts
"""
import sys, itertools, time
import numpy as np
from scipy.special import ive, kve, k0e

def ts_nodes(n, a=0.0, b=1.0, h=None):
    """tanh-sinh nodes/weights on [a, b]"""
    if h is None:
        h = 6.0 / n
    k = np.arange(-n, n + 1) * h
    s = 0.5 * np.pi * np.sinh(k)
    x = np.tanh(s)
    w = 0.5 * np.pi * np.cosh(k) / np.cosh(s) ** 2 * h
    xm = 0.5 * (b - a) * x + 0.5 * (a + b)
    wm = 0.5 * (b - a) * w
    keep = (xm > a) & (xm < b)
    return xm[keep], wm[keep]

def ik(nu, a, b):
    """I_nu(min(a,b)) K_nu(max(a,b)), overflow-safe: exact scaled Bessels where finite, otherwise the
    small-argument expansions (a/b)^nu/(2 nu) [sum_j (a^2/4)^j/(j!(nu+1)_j)] [sum_k (nu-k-1)!/((nu-1)! k!) (-b^2/4)^k]
    (used only where K_nu(b) overflows, i.e. b^2 << nu; truncation after 5 terms)"""
    lo = np.minimum(a, b); hi = np.maximum(a, b)
    with np.errstate(over='ignore', invalid='ignore', under='ignore'):
        kv = kve(nu, hi)
        val = ive(nu, lo) * kv * np.exp(lo - hi)
    bad = ~np.isfinite(val) | (kv > 1e290)
    if np.any(bad):
        l = lo[bad]; h = hi[bad]
        si = np.ones_like(l); t = np.ones_like(l)
        for j in range(1, 6):
            t = t * (l * l / 4.0) / (j * (nu + j)); si += t
        sk = np.ones_like(h); t = np.ones_like(h)
        for k in range(1, min(6, nu)):
            t = t * (-h * h / 4.0) / (k * (nu - k)); sk += t
        val[bad] = np.exp(nu * np.log(l / h)) / (2.0 * nu) * si * sk
    return val


def ik2(nu, a, b):
    """coefficient for G2 (squared massive propagator) relative to the G1 normalisation (n+1)/(2 pi^2 r r'):
    G2 = -(1/2) d/dm G1 |_{m=1}  ->  -(1/2) [r< I_{nu-1}(r<) K_nu(r>) - r> I_nu(r<) K_{nu-1}(r>) - 2 nu I_nu K_nu]
    (returned without the common (n+1)/(2 pi^2 r r') factor)"""
    lo = np.minimum(a, b); hi = np.maximum(a, b)
    return -0.5 * (lo * ik_split(nu - 1, nu, lo, hi) - hi * ik_split(nu, nu - 1, lo, hi) - 2.0 * nu * ik(nu, lo, hi))

def ik_split(mi, mk, lo, hi):
    """I_mi(lo) K_mk(hi), lo <= hi (scaled; fallback via ratio to ik for tiny arguments)"""
    with np.errstate(over='ignore', invalid='ignore', under='ignore'):
        kv = kve(mk, hi)
        val = ive(mi, lo) * kv * np.exp(lo - hi)
    bad = ~np.isfinite(val) | (kv > 1e290)
    if np.any(bad):
        l = lo[bad]; h = hi[bad]
        # leading small-argument forms: I_mi(l) ~ (l/2)^mi/mi!, K_mk(h) ~ (mk-1)!/2 (2/h)^mk (mk >= 1)
        from scipy.special import gammaln
        lv = mi * np.log(l / 2.0) - gammaln(mi + 1) + gammaln(mk) - np.log(2.0) + mk * np.log(2.0 / h)
        val[bad] = np.exp(lv)
    return val

LINES = {'xw': 1, 'xy': 1, 'wy': 1, 'bub': (2, 2)}

def term(n, U, V, T, WU, WV, WT):
    nu = n + 1
    tot = 0.0
    rc = np.exp(T)                      # largest radius, dr = rc dt
    for perm in itertools.permutations(range(3)):   # perm[0] < perm[1] < perm[2] in size; index 0=x, 1=w, 2=y
        r = [None, None, None]
        r[perm[2]] = rc
        r[perm[1]] = rc * U
        r[perm[0]] = rc * U * V
        jac = rc * (rc * U) * rc          # dr_big = rc dt ; dr_mid = rc du ; dr_small = rc u dv
        rx, rw, ry = r
        fx = {(2, 2): rx * (k0e(rx) * np.exp(-rx)) ** 2}[LINES['bub']]
        g = lambda t, a, b: ik(nu, a, b) if t == 1 else ik2(nu, a, b)
        f = fx / (rw * ry) * g(LINES['xw'], rx, rw) * g(LINES['xy'], rx, ry) * g(LINES['wy'], rw, ry)
        tot += np.sum(f * jac * WU * WV * WT)
    return 64.0 * (n + 1) ** 2 * tot

if __name__ == '__main__':
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 60
    if len(sys.argv) > 3:      # line types for x-w, x-y, w-y: e.g. 1,2,1  (2 = squared propagator)
        LINES['xw'], LINES['xy'], LINES['wy'] = [int(c) for c in sys.argv[3].split(',')]
    print('lines', LINES, flush=True)
    npts = int(sys.argv[2]) if len(sys.argv) > 2 else 40
    # u, v: Gauss-Legendre after u = (1 - cos(pi s))/2 (softens endpoint logs and kinks); t = log r_c: Gauss-Legendre
    # on [-14, 4.5] with 2 npts nodes (tanh-sinh in t was found unconverged; see logs/gegen_qconv.log)
    from numpy.polynomial.legendre import leggauss
    xs, ws = leggauss(npts); sg = 0.5 * xs + 0.5; wsg = 0.5 * ws
    u = (1 - np.cos(np.pi * sg)) / 2; wu = wsg * np.pi * np.sin(np.pi * sg) / 2; v, wv = u.copy(), wu.copy()
    xt, wtt = leggauss(2 * npts); t = 0.5 * (4.5 + 14.0) * xt + 0.5 * (4.5 - 14.0); wt = 0.5 * (4.5 + 14.0) * wtt
    U, V, T = np.meshgrid(u, v, t, indexing='ij')
    WU, WV, WT = np.meshgrid(wu, wv, wt, indexing='ij')
    t0 = time.time(); s = 0.0; terms = []
    for n in range(nmax + 1):
        tn = term(n, U, V, T, WU, WV, WT)
        terms.append(tn); s += tn
        if n % 10 == 0 or n == nmax:
            print('n=%3d term=% .12e partial=% .14e  (%.1fs)' % (n, tn, s, time.time() - t0), flush=True)
    terms = np.array(terms)
    import json
    tag = '%s_%d_%d' % (''.join(map(str, (LINES['xw'], LINES['xy'], LINES['wy']))), nmax, npts)
    json.dump({'lines': [LINES['xw'], LINES['xy'], LINES['wy']], 'bubble': list(LINES['bub']), 'npts': npts,
               'terms': [float(x) for x in terms]}, open('results/gegen_terms_%s.json' % tag, 'w'))
    # tail: least-squares fit term_n = sum_k a_k/(n+1)^(p0+k), k = 0..2, p0 = rounded leading power; tail summed with
    # Hurwitz zeta; the spread between fit windows is quoted as the tail uncertainty
    from scipy.special import zeta
    nn = np.arange(nmax + 1) + 1.0
    sel = slice(nmax // 2, nmax + 1)
    p, la = np.polyfit(np.log(nn[sel]), np.log(np.abs(terms[sel])), 1); p0 = int(round(-p))
    tails = []
    for start in (nmax // 3, nmax // 2, 2 * nmax // 3):
        A = np.array([nn[start:] ** (-(p0 + k)) for k in range(3)]).T
        coef, *_ = np.linalg.lstsq(A, terms[start:], rcond=None)
        tails.append(sum(coef[k] * zeta(p0 + k, nmax + 2) for k in range(3)))
    tail = tails[1]; terr = max(abs(t - tail) for t in tails)
    sa = 4 + 2 + LINES['xw'] + LINES['xy'] + LINES['wy']
    print('leading power p0=%d, tail=%.10e +- %.1e (fit-window spread)' % (p0, tail, terr))
    print('E(sum to nmax) = %.14e ; with tail %.14e +- %.1e ; sum of powers %d ; Minkowski = %.14e'
          % (s, s + tail, terr, sa, (-1) ** sa * (s + tail)))

    # Export the calculated value consumed by kite_fit.wl.
    # The 1e-9 allowance is an empirical quadrature error assignment, not a rigorous bound.
    if [LINES['xw'], LINES['xy'], LINES['wy']] == [1, 1, 1]:
        json.dump({'minkowski': float((-1) ** sa * (s + tail)),
                   'tail_fit_spread': float(terr), 'quadrature_allowance': 1e-9,
                   'absolute_error': float(terr + 1e-9), 'nmax': nmax, 'npts': npts,
                   'terms_file': 'gegen_terms_%s.json' % tag},
                  open('results/gegen_F1.json', 'w'), indent=2)
