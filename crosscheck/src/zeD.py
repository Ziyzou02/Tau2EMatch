"""One-loop UV renormalisation constant of the electron dipole operator O_eD = -(i/2)(ebar sigmabar g5 e) Fbar.
1PI diagrams with one dipole insertion (BMHV, Feynman gauge, charge Q):
 (A) photon across the dipole vertex, (B) dipole->internal photon, external photon on the line, (C) reverse.
Extract the coefficient of the tree structure i sigmabar^{mu nu} q_nu g5 (q-linear) at zero electron momenta,
IRR: photon massive (k^2-1), electron massless.  Z_O = 1 + [z2 + z3/2 + zV] g^2/(16pi^2 eps)."""
import sys, os
from fractions import Fraction
from collections import defaultdict
sys.path.insert(0, os.path.dirname(__file__))
import dirac as dr, amp, gen, ct2, weingarten as wg
import sympy as sp
M = amp.Mom(['k', 'q'])
G5 = amp.G5
dr.set_barred(dr.BARRED | amp.BARRED_IDX)

def eprop(mom):   # massless electron i(p)/(p^2) with q dependence, first order in q
    d0, c = M.split_q(mom, 'q')
    n0 = M.name(d0)
    o = {'0': [(Fraction(1), [('v', n0, 0)], [], [('Q', n0)])]}
    if c:
        o['q'] = [(Fraction(c), [('i', 'nu', 1)], [], [('Q', n0)]),
                  (Fraction(-2 * c), [('v', n0, 0)], [('V', n0, 'nu', 1)], [('Q', n0)] * 2)]
    return {'const': (Fraction(0), Fraction(1)), 'opts': o, 'kind': 'eprop'}

def photonM(mom):
    n = M.name(mom)
    return {'const': (Fraction(0), Fraction(-1)), 'opts': {'0': [(Fraction(1), [], [], [('T', n)])]}, 'kind': 'phot'}

k = {'k': 1}; q = {'q': 1}
def add(a, b):
    o = defaultdict(int)
    for x in (a, b):
        for kk, vv in x.items(): o[kk] += vv
    return {kk: vv for kk, vv in o.items() if vv}
neg = lambda d: {kk: -vv for kk, vv in d.items()}
diags = {
 # (A): gamma^b S(q-k) [dip(mu,q)] S(-k) gamma_b ; photon k ; electron in p=0, out q
 'A': [amp.qed_vertex('b', 0), eprop(add(q, neg(k))), amp.dipole_vertex(M, 'mu', q), eprop(neg(k)), amp.qed_vertex('b', 0)],
 # (B): gamma_b S(q-k) gamma^mu S(-k) dip(b, -k)   [dipole emits photon k]
 'B': [amp.qed_vertex('b', 0), eprop(add(q, neg(k))), amp.qed_vertex('mu', 1), eprop(neg(k)), amp.dipole_vertex(M, 'b', neg(k))],
 # (C): dip(b, k) S(q+k) gamma^mu S(k) gamma_b   [photon k absorbed at the dipole]
 'C': [amp.dipole_vertex(M, 'b', neg(k)), eprop(add(q, k)), amp.qed_vertex('mu', 1), eprop(k), amp.qed_vertex('b', 0)],  # photon -k from gamma_b to dipole
}
pref, dslots, dextra = amp.DUALS['a1']    # projects the q_nu-coefficient on sigmabar^{mu nu} g5 (coefficient a1)
tot = 0
for name, el in diags.items():
    cst = ct2.const_complex(el + [photonM(k)])
    # choose the element carrying q
    res = 0
    for iq, e in enumerate(el):
        if 'q' not in e['opts']:
            continue
        orders = ['0'] * len(el); orders[iq] = 'q'
        for (c, sl, sc, dn) in gen.expand_list(el, orders):
            j = sl.index(G5); rot = sl[j + 1:] + sl[:j]
            # trace of (string x dual-slots) with g5: tr[string . r1 s1] ; string has one g5
            # place dual slots after the string: tr[A g5 B D] = tr[g5 B D A]
            T = dr.trace_g5(sl[j + 1:] + dslots + sl[:j])
            P = amp.pmul_skel(T, {tuple(sorted(list(sc) + list(dn) + [('T', M.name(k))])): 1}, dextra)
            for mono, v in P.items():
                # monomial: S(k,k)^a, D^b, Q(k)^n, T(k)^1 ; vectors '+k','-k','+q'... only k
                a = sum(1 for f in mono if f[0] == 'S'); bD = sum(1 for f in mono if f[0] == 'D')
            sgn = 1
            for f in mono:
                if f[0] in ('S', 'B'):
                    sgn *= M.comp[f[1]]['k'] * M.comp[f[2]]['k']
                sgn = 1
                for f in mono:
                    if f[0] in ('S', 'B'):
                        sgn *= M.comp[f[1]]['k'] * M.comp[f[2]]['k']
                nB = sum(1 for f in mono if f[0] == 'B')
                avgB = sp.Integer(1)
                for jj in range(nB):
                    avgB *= sp.Integer(4 + 2 * jj) / (ct2.D + 2 * jj)
                a += nB
                nQ = sum(1 for f in mono if f[0] == 'Q'); nT = sum(1 for f in mono if f[0] == 'T')
                assert all(f[0] in ('S', 'B', 'D', 'Q', 'T') for f in mono), mono
                # S(k,k) = k^2 : reduces Q power
                key = ('I1', nQ - a, nT)
                ser = ct2.int_series(key, 2)
                coef = sgn * sp.Rational(c.numerator, c.denominator) * v * ct2.D ** bD * avgB
                res += sp.expand(coef.subs(ct2.D, 4 - 2 * ct2.eps)) * (ser.coeff(-1) / ct2.eps + ser.coeff(0))
    val = sp.expand(res * cst * (sp.Rational(pref[0].numerator, pref[0].denominator) + sp.I * sp.Rational(pref[1].numerator, pref[1].denominator)) * sp.Rational(-1, 6) * sp.I)   # g5-trace prefactor -(i/6)
    print(name, 'val =', sp.simplify(val))
    pole = sp.limit(val * ct2.eps, ct2.eps, 0)
    print(name, 'pole coefficient (of a1 structure, per 1/eps) =', pole)
    tot += pole
# loop factor i/(16 pi^2); tree a1 for the dipole vertex i d sigmabar q g5 is  i*d ; ratio:
print('sum of 1PI poles (units e^2Q^2/(16pi^2 eps), relative to tree):', sp.simplify(sp.I * tot / sp.I))
