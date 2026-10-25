"""One-loop MSbar mixing of the four-fermion structures Btilde_{n,h} = sum (taubar g5 Gamma_A tau)(ebar Gamma^A e)
under photon exchange (tau-tau, e-e, tau-e x4) plus wave-function renormalisation, in BMHV, projected on the
canonical basis.  IRR: zero external momenta, massless fermions, photon mass 1 (UV pole independent).
Output Z1[(n,h)->(n',h')] = coefficient of 1/eps in (Z-1) for O_0 = Z [O]  (units g0^2/(16 pi^2), charges symbolic)."""
import sys, os, itertools, json
from fractions import Fraction
from collections import defaultdict
sys.path.insert(0, os.path.dirname(__file__))
import dirac as dr, amp, gen, ct2, weingarten as wg
import sympy as sp
D = sp.Symbol('D'); eps = sp.Symbol('eps')
Qt, Qe = sp.symbols('Qt Qe')
MOM = ct2.MOM   # basis lA, k

def S0(mom):    # massless fermion propagator i pslash/p^2
    return ct2.massless_prop(MOM, mom)

def photonM(mom):  # photon with IRR mass: -i/(k^2-1)  (marked massive 'T')
    n = MOM.name(mom)
    return {'const': (Fraction(0), Fraction(-1)), 'opts': {'0': [(Fraction(1), [], [], [('T', n)])]}, 'kind': 'phot'}

def vertex_elems(nh, which):
    """basis element tau/e parts as elements with given index names"""
    n, h = nh
    hat = ['u%d' % i for i in range(1, h + 1)]; bar = ['v%d' % i for i in range(1, n - h + 1)]
    tau_opts = [(c, [amp.G5] + sl, [], []) for c, sl in ct2.basis_tau(n, h, hat, bar)]
    tau = {'const': (Fraction(1), Fraction(0)), 'opts': {'0': tau_opts}, 'kind': 'V4'}
    e = {'const': (Fraction(1), Fraction(0)), 'opts': {'0': [(Fraction(1), ct2.basis_e(hat, bar), [], [])]}, 'kind': 'V4e'}
    return tau, e

def diagrams(nh):
    """list of (tau elems, e elems, photon elems, charge factor)"""
    k = {'k': 1}; mk = {'k': -1}
    out = []
    Vt, Ve = vertex_elems(nh, None)
    q = lambda idx: amp.qed_vertex(idx, 0)
    # tau-tau: tau string  gamma^a S(k) [V] S(k) gamma_a   (photon k emitted and reabsorbed)
    out.append(([q('w'), S0(k), Vt, S0(k), q('w')], [Ve], [photonM(k)], Qt ** 2))
    out.append(([Vt], [q('w'), S0(k), Ve, S0(k), q('w')], [photonM(k)], Qe ** 2))
    # tau-e exchanges: photon connects an outgoing/incoming tau leg with an outgoing/incoming e leg
    # outgoing tau (left of V): gamma^w S(p_out - ...); at zero ext momenta momenta are +-k
    for tl in ('L', 'R'):
        for el in ('L', 'R'):
            # photon momentum k flows from the e line into the tau line
            ktau = k if tl == 'L' else mk
            ke = mk if el == 'L' else k
            tau = [q('w'), S0(ktau), Vt] if tl == 'L' else [Vt, S0(ktau), q('w')]
            e = [q('w'), S0(ke), Ve] if el == 'L' else [Ve, S0(ke), q('w')]
            out.append((tau, e, [photonM(k)], Qt * Qe))
    return out

def one_loop_Z(nh):
    acc = defaultdict(lambda: sp.Integer(0))
    builders = []
    for tau, e, ph, ch in diagrams(nh):
        cst = ct2.const_complex(tau + e + ph)
        ext = gen.expand_list(tau, ['0'] * len(tau)); exe = gen.expand_list(e, ['0'] * len(e))
        exp_ = gen.expand_list(ph, ['0'] * len(ph))
        for (c1, s1, sc1, d1) in ext:
            for (c2, s2, sc2, d2) in exe:
                for (c3, s3, sc3, d3) in exp_:
                    terms = ct2.reduce_term(c1 * c2 * c3, s1, s2, sc1 + sc2 + sc3, d1 + d2 + d3, 1, 'ct')
                    for tot, ts, es, idxp, ikey in terms:
                        key = (tuple(ts), tuple(es), tuple(sorted(tuple(sorted(p)) for p in idxp)), ikey)
                        acc[key] += tot * cst * ch
    proj = ct2.project(acc)
    res = {}
    for nh2, coefs in proj.items():
        L = ct2.laurent(coefs, 0)
        res[nh2] = sp.simplify(L.get(-1, 0))
    return res

if __name__ == '__main__':
    out = {}
    for nh in [(1, 0), (1, 1), (3, 0), (3, 1), (3, 2), (3, 3)]:
        r = one_loop_Z(nh)
        # loop amplitude = i * (vertex) ...; the 1PI pole A = sum_B a_B Btilde_B / eps ; counterterm -a
        out[str(nh)] = {str(k): str(v) for k, v in r.items()}
        print(nh, {k: v for k, v in r.items() if v != 0}, flush=True)
    json.dump(out, open('results/me1loop_poles.json', 'w'), indent=1)
