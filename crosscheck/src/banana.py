"""
Banana (melon) vacuum integrals in D = 4 - 2 eps dimensions by the position-space method.

Conventions (match the FIRE/IBP families, M = 1):
    J = int prod_loops d^Dk/(i pi^{D/2})  prod_lines 1/(k_i^2 - m_i^2)^{a_i}      (Minkowski)
      = (-1)^{sum a} J_E,   J_E = int prod_loops d^Dk_E/pi^{D/2} prod 1/(k_E^2 + m^2)^a.
For N lines between two points (N-1 loops):
    J_E = (4 pi)^{D(N-1)/2} Omega_D int_0^infty dr r^{D-1} prod_i G_i(r),   Omega_D = 2 pi^{D/2}/Gamma(D/2),
    G(r) = int d^Dk/(2pi)^D e^{ikx} (k^2+m^2)^{-a} = 2^{1-a} m^{D/2-a} r^{a-D/2} K_{D/2-a}(m r)/((2pi)^{D/2} Gamma(a)),
    massless: Gamma(D/2-a)/(4^a pi^{D/2} Gamma(a)) r^{2a-D}.
Analytic continuation in D: on [0, R] the small-r power expansion of the integrand (exact in D) is subtracted
and integrated analytically; the remainder and [R, inf) are integrated numerically.  The Laurent expansion
in eps is obtained from values on a circle |eps| = rho (trapezoidal rule / discrete Cauchy formula).
"""
import mpmath as mp

def line_series(a, D, kmax):
    """small-r expansion of r^{a-D/2} K_{D/2-a}(r) (m = 1) as list of (coef, power): r^power"""
    nu = D / 2 - a
    pref = mp.pi / (2 * mp.sin(nu * mp.pi))
    out = []
    for k in range(kmax + 1):
        # (pi/(2 sin nu pi)) [ I_{-nu} - I_nu ] r^{-nu}
        c1 = pref * mp.power(2, nu - 2 * k) / (mp.factorial(k) * mp.gamma(k - nu + 1))
        out.append((c1, 2 * k - 2 * nu))
        c2 = -pref * mp.power(2, -2 * k - nu) / (mp.factorial(k) * mp.gamma(k + nu + 1))
        out.append((c2, 2 * k))
    return out

def mult_series(s1, s2, cut):
    out = {}
    for c1, p1 in s1:
        for c2, p2 in s2:
            p = p1 + p2
            if mp.re(p) > cut:
                continue
            key = mp.nstr(p, 25)
            if key in out:
                out[key] = (out[key][0] + c1 * c2, p)
            else:
                out[key] = (c1 * c2, p)
    return list(out.values())

class Banana:
    """lines: list of (m, a) with m in {0, 1}"""
    def __init__(self, lines, R=mp.mpf('0.5'), kmax=14, extra=0):
        self.lines = lines
        self.R = mp.mpf(R)
        self.kmax = kmax
        self.extra = extra

    def norm_and_G(self, D):
        cs = mp.mpf(1)
        for (m, a) in self.lines:
            if m == 1:
                cs *= mp.power(2, 1 - a) / (mp.power(2 * mp.pi, D / 2) * mp.gamma(a))
            else:
                cs *= mp.gamma(D / 2 - a) / (mp.power(4, a) * mp.power(mp.pi, D / 2) * mp.gamma(a))
        return cs

    def integrand(self, r, D):
        v = mp.power(r, D - 1)
        for (m, a) in self.lines:
            if m == 1:
                nu = D / 2 - a
                v *= mp.power(r, a - D / 2) * mp.besselk(nu, r)
            else:
                v *= mp.power(r, 2 * a - D)
        return v

    def series(self, D):
        """small-r expansion of the integrand: list of (coef, power), complete up to Re(power) <= pmin + 2 kmax"""
        s = [(mp.mpf(1), D - 1)]
        for (m, a) in self.lines:
            if m == 1:
                s = mult_series(s, line_series(a, D, self.kmax), cut=mp.mpf(10) ** 6)
            else:
                s = [(c, p + 2 * a - D) for (c, p) in s]
        pmin = min(mp.re(p) for c, p in s)
        return [(c, p) for (c, p) in s if mp.re(p) <= pmin + 2 * self.kmax]

    def value_E(self, eps):
        """J_E(D) at (complex) eps: series integrated analytically on [0, R], integrand numerically on [R, inf)"""
        D = 4 - 2 * mp.mpc(eps)
        R = self.R
        ser = self.series(D)
        inner = sum(c * mp.power(R, p + 1) / (p + 1) for (c, p) in ser)
        outer = mp.quad(lambda r: self.integrand(r, D), [R, 1, 2, 4, 8, 16, 32, mp.inf])
        N = len(self.lines)
        pref = mp.power(4 * mp.pi, D * (N - 1) / 2) * 2 * mp.power(mp.pi, D / 2) / mp.gamma(D / 2)
        return pref * self.norm_and_G(D) * (inner + outer)

    def value(self, eps):
        sgn = (-1) ** sum(a for (m, a) in self.lines)
        return sgn * self.value_E(eps)

def laurent(f, nmin, nmax, rho=mp.mpf('0.1'), npts=32):
    """Laurent coefficients c_n, n = nmin..nmax of f(eps) from values on |eps| = rho"""
    vals = []
    for j in range(npts):
        z = rho * mp.exp(2j * mp.pi * (j + mp.mpf(1) / 2) / npts)
        vals.append((z, f(z)))
    out = {}
    for n in range(nmin, nmax + 1):
        out[n] = sum(v * mp.power(z, -n) for (z, v) in vals) / npts
    return out
