"""Exact eps-expansions of products of Gamma functions Gamma(n + a eps) times exp(L gammaE eps).
log Gamma(1+x) = -gammaE x + sum_{k>=2} (-1)^k zeta(k) x^k / k.  Coefficients are sympy expressions in
zeta(k) (k>=2, with zeta(2)=pi^2/6, zeta(4)=pi^4/90 kept as pi powers) and EulerGamma."""
import sympy as sp
from fractions import Fraction

eps = sp.Symbol('eps')

def zeta(k):
    return sp.zeta(k)

class Ser:
    """truncated Laurent series: dict power -> sympy coef, valid up to power `top` (inclusive)"""
    def __init__(self, d, top):
        self.d = {p: c for p, c in d.items() if c != 0 and p <= top}
        self.top = top
    def __mul__(self, o):
        if not isinstance(o, Ser):
            return Ser({p: c * o for p, c in self.d.items()}, self.top)
        lo1 = min(self.d) if self.d else 0; lo2 = min(o.d) if o.d else 0
        top = min(self.top + lo2, o.top + lo1)
        out = {}
        for p, c in self.d.items():
            for q, e in o.d.items():
                if p + q <= top:
                    out[p + q] = out.get(p + q, 0) + c * e
        return Ser(out, top)
    __rmul__ = __mul__
    def __add__(self, o):
        top = min(self.top, o.top)
        out = dict(self.d)
        for p, c in o.d.items():
            out[p] = out.get(p, 0) + c
        return Ser(out, top)
    def coeff(self, p):
        return sp.expand(self.d.get(p, 0))

def exp_ser(lin, top):
    """exp of a power series with zero constant term, lin: dict power->coef (powers>=1)"""
    out = Ser({0: sp.Integer(1)}, top)
    term = Ser({0: sp.Integer(1)}, top)
    L = Ser(lin, top)
    for n in range(1, top + 1):
        term = term * L * sp.Rational(1, n)
        out = out + term
    return out

def gamma_prod(factors, L, top):
    """prod Gamma(n_i + a_i eps)^{s_i} * exp(L gammaE eps) as Ser up to eps^top.
    factors: list of (n, a, s) with integer n, rational a, s = +1/-1"""
    # Gamma(n + x) = Gamma(1+x) * P_n(x),  P_n(x) = prod_{j=1}^{n-1}(j+x) for n>=1, 1/prod_{j=n}^{0}(j+x) for n<=0
    lin = {}
    rat = sp.Integer(1)
    x = eps
    for (n, a, s) in factors:
        a = sp.Rational(a)
        # log Gamma(1 + a eps) contributions
        lin[1] = lin.get(1, 0) - s * sp.EulerGamma * a
        for k in range(2, top + 8):
            lin[k] = lin.get(k, 0) + s * (-1) ** k * zeta(k) * a ** k / k
        if n >= 1:
            P = sp.Integer(1)
            for j in range(1, n):
                P *= (j + a * x)
        else:
            P = sp.Integer(1)
            for j in range(n, 1):
                P *= (j + a * x)
            P = 1 / P
        rat *= P ** s
    lin[1] = lin.get(1, 0) + L * sp.EulerGamma
    # series of the rational part
    rs = sp.series(sp.together(rat), eps, 0, top + 1).removeO()
    rs = sp.expand(rs)
    rd = {}
    lo = 0
    for term in sp.Add.make_args(rs):
        c, pw = term.as_coeff_exponent(eps)
        rd[int(pw)] = rd.get(int(pw), 0) + c
    lo = min(rd) if rd else 0
    E = exp_ser({k: v for k, v in lin.items() if k <= top - lo + 1}, top - lo + 1)
    return Ser(rd, top) * E

if __name__ == '__main__':
    # test: Gamma(eps) e^{gamma eps} = 1/eps + pi^2/12 eps + ...
    s = gamma_prod([(0, 1, 1)], 1, 2)
    print({p: sp.simplify(c) for p, c in s.d.items()})
