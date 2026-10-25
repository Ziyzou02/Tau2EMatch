"""
Pieces of the one-loop subdivergence (CT1) of the three-loop <Etilde1> (f = e part, scheme MS0), c1_g0_4 check.

(1) poles: one-loop tau-e photon-exchange subgraphs (the only divergent one-loop subgraphs of the 18 three-loop
    diagrams: photon adjacent to O on the tau loop and on the electron line), input structure Btilde_{1,1}
    = (taubar g5 ghat^h tau)(ebar ghat_h e), projected on the antisymmetrised BMHV basis Btilde_{n,h} (ct2.py).
    IRR: zero external momenta, massless fermions, photon mass 1 (UV pole independent of the IR regulator).
    Output s_{nh}: one-loop pole = (a/eps) sum s_{nh} Btilde_{nh} relative to the tree vertex (a = e^2/16pi^2,
    charge factor Q_e Q_tau = 1 included).  MS0 counterterm: -(a/eps) sum s_{nh}(D=4) Btilde_{nh}.
(2) me2: two-loop hard d_e matrix elements of Btilde_{n,h} (unit coefficient in L), reduced topology
    tau loop {O', ext, c} x electron line {O', c}; family F2 = {l^2-1,(l+k)^2-1,k^2} (closed form).
    d_e = -m (a1 - i b2) e^3 Q_tau^2 Q_e (i/16pi^2)^2.
"""

# Shared algebra modules with an entry-specific cache directory.
import os as _cc_os
import sys as _cc_sys
from pathlib import Path as _CCPath
_cc_sys.path.append(str(_CCPath(__file__).resolve().parents[2] / "src"))
_cc_os.environ.setdefault("CROSSCHECK_CACHE_ROOT", str(_CCPath(__file__).resolve().parents[1] / "cache"))

import sys, os, json, itertools, time
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction
from collections import defaultdict
import dirac as dr
import amp, gen, fam, ct2
import sympy as sp

Fr = Fraction
EXTRA_BAR = {'yy1', 'yy2', 'yy3'}
dr.set_barred(dr.BARRED | amp.BARRED_IDX | EXTRA_BAR)
D = sp.Symbol('D')

# ----------------------------------------------------------------------------------------------- (1) poles
MOM = ct2.MOM   # basis lA, k


def S0(mom):
    return ct2.massless_prop(MOM, mom)


def photonM(mom):
    n = MOM.name(mom)
    return {'const': (Fr(0), Fr(-1)), 'opts': {'0': [(Fr(1), [], [], [('T', n)])]}, 'kind': 'phot'}


def vertex_elems(nh):
    n, h = nh
    hat = ['u%d' % i for i in range(1, h + 1)]; bar = ['v%d' % i for i in range(1, n - h + 1)]
    tau_opts = [(c, [amp.G5] + sl, [], []) for c, sl in ct2.basis_tau(n, h, hat, bar)]
    tau = {'const': (Fr(1), Fr(0)), 'opts': {'0': tau_opts}, 'kind': 'V4'}
    e = {'const': (Fr(1), Fr(0)), 'opts': {'0': [(Fr(1), ct2.basis_e(hat, bar), [], [])]}, 'kind': 'V4e'}
    return tau, e


def te_diagrams(nh):
    """photon (momentum k, flowing from the tau line into the e line) between a tau leg and an e leg;
    'L' = outgoing side (left in matrix order), 'R' = incoming side."""
    k = {'k': 1}; mk = {'k': -1}
    Vt, Ve = vertex_elems(nh)
    q = lambda idx: amp.qed_vertex(idx, 0)
    out = []
    for tl in ('L', 'R'):
        for el in ('L', 'R'):
            ktau = k if tl == 'L' else mk
            ke = mk if el == 'L' else k
            tau = [q('w'), S0(ktau), Vt] if tl == 'L' else [Vt, S0(ktau), q('w')]
            e = [q('w'), S0(ke), Ve] if el == 'L' else [Ve, S0(ke), q('w')]
            out.append(((tl, el), tau, e, [photonM(k)]))
    return out


def poles(nh_in=(1, 1)):
    res = {}
    tot = defaultdict(lambda: defaultdict(lambda: sp.Integer(0)))
    for typ, tau, e, ph in te_diagrams(nh_in):
        acc = defaultdict(lambda: sp.Integer(0))
        cst = ct2.const_complex(tau + e + ph)
        ext = gen.expand_list(tau, ['0'] * len(tau)); exe = gen.expand_list(e, ['0'] * len(e))
        exp_ = gen.expand_list(ph, ['0'] * len(ph))
        for (c1, s1, sc1, d1) in ext:
            for (c2, s2, sc2, d2) in exe:
                for (c3, s3, sc3, d3) in exp_:
                    for tt, ts, es, idxp, ikey in ct2.reduce_term(c1 * c2 * c3, s1, s2, sc1 + sc2 + sc3,
                                                                  d1 + d2 + d3, 1, 'ct'):
                        key = (tuple(ts), tuple(es), tuple(sorted(tuple(sorted(p)) for p in idxp)), ikey)
                        acc[key] += tt * cst
        proj = ct2.project(acc)
        r = {}
        for nh2, coefs in proj.items():
            L = ct2.laurent(coefs, 1)
            # s = i * (Laurent coefficients): loop measure i/(16 pi^2) per loop, couplings e^2 Qt Qe factored out
            r[str(nh2)] = {str(p): str(sp.nsimplify(sp.I * v)) for p, v in L.items() if v != 0}
            for p, v in L.items():
                tot[str(nh2)][p] += sp.I * v
            r[str(nh2) + '_D'] = {str(ik): str(sp.factor(sp.I * v)) for ik, v in coefs.items()}
        res[str(typ)] = r
    res['total'] = {nh: {str(p): str(sp.nsimplify(v)) for p, v in d.items() if v != 0} for nh, d in tot.items()}
    return res


# ----------------------------------------------------------------------------------------------- (2) me2
M2 = amp.Mom(['l', 'k', 'q'])
T_, F_ = True, False
F2 = fam.CFam('F2', ['l', 'k'], [({'l': 1}, T_), ({'l': 1, 'k': 1}, T_), ({'k': 1}, F_)], [], ['l'])


def addm(*ds):
    out = defaultdict(int)
    for d in ds:
        for k, v in d.items():
            out[k] += v
    return {k: v for k, v in out.items() if v}


def neg(d):
    return {k: -v for k, v in d.items()}


def bt_vertex(nh):
    n, h = nh
    hat = ['zz%d' % i for i in range(1, h + 1)]; bar = ['yy%d' % i for i in range(1, n - h + 1)]
    opts = [(Fr(c), [amp.G5] + sl, [], []) for c, sl in ct2.basis_tau(n, h, hat, bar)]
    tau = {'const': (Fr(0), Fr(1)), 'opts': {'0': opts}, 'kind': 'op'}          # i (Feynman rule, unit coefficient)
    e = {'const': (Fr(1), Fr(0)), 'opts': {'0': [(Fr(1), ct2.basis_e(hat, bar), [], [])]}, 'kind': 'ope'}
    return tau, e


def ep2(K):
    d0 = {a: b for a, b in K.items() if a != 'q'}
    return gen.e_prop_q(M2, d0, K.get('q', 0))


def me2_diag(nh, torder, opos):
    Vt, Ve = bt_vertex(nh)
    Kt = {'ext': {'q': 1}, 'c': {'k': -1}}
    Kx, Ky = Kt[torder[0]], Kt[torder[1]]
    p2 = {'l': 1}; p1 = addm(p2, Ky); p0 = addm(p1, Kx)
    tr = [Vt, amp.tau_prop(M2, p0)]
    tr.append(amp.qed_vertex('mu', 1) if torder[0] == 'ext' else amp.qed_vertex('ac', 0))
    tr.append(amp.tau_prop(M2, p1))
    tr.append(amp.qed_vertex('mu', 1) if torder[1] == 'ext' else amp.qed_vertex('ac', 0))
    tr.append(amp.tau_prop(M2, p2))
    if opos == 1:
        el = [amp.qed_vertex('ac'), ep2({'q': 1, 'k': -1}), Ve]
    else:
        el = [Ve, ep2({'k': 1}), amp.qed_vertex('ac')]
    ph = [amp.photon_prop(M2, {'k': 1})]
    return {'traces': [tr], 'photons': ph, 'eline': el, 'const': (Fr(0), Fr(-1))}   # (-1 loop)(i Gamma)


def me2(nh):
    res = defaultdict(lambda: defaultdict(lambda: sp.Integer(0)))
    for torder in (('ext', 'c'), ('c', 'ext')):
        for opos in (1, 2):
            raw = gen.run(me2_diag(nh, torder, opos))
            for pj, d in raw.items():
                acc = fam.Accum(); cache = {}
                dfr = fam.Deferred()
                for mono, c in d.items():
                    dfr.add_mono([F2], mono, c, M2.comp, ['l'], cache)
                dfr.flush(acc)
                for k_, v in fam.finalize(acc).items():
                    res[pj][','.join(map(str, k_[1]))] += v
    return {pj: {k: str(sp.factor(sp.together(v))) for k, v in d.items() if sp.simplify(v) != 0}
            for pj, d in res.items()}


if __name__ == '__main__':
    os.makedirs('results', exist_ok=True)
    t0 = time.time()
    P = poles((1, 1))
    json.dump(P, open('results/ct1_poles.json', 'w'), indent=1)
    print('one-loop tau-e poles of Btilde_{1,1} (total, Laurent coefficients, units a):', P['total'], flush=True)
    for typ in [str((a, b)) for a in 'LR' for b in 'LR']:
        print('  type', typ, {nh: v for nh, v in P[typ].items() if not nh.endswith('_D')}, flush=True)
    print('time %.1f' % (time.time() - t0), flush=True)
    out = {}
    for nh in ct2.BASIS_NH:
        t1 = time.time()
        out[str(nh)] = me2(nh)
        print('me2', nh, 'time %.1f' % (time.time() - t1), {pj: len(v) for pj, v in out[str(nh)].items()}, flush=True)
    json.dump(out, open('results/me2_Btilde.json', 'w'), indent=1)
