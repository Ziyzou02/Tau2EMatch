"""
Three-loop hard electron-dipole projection of the evanescent operator Etilde1 (bare diagrams), c1_g0_4 check.

Etilde1 = (taubar ghat^nu i g5 tau) d^mu F_{mu nu}
        = i e Q_e (taubar ghat^nu g5 tau)(ebar ghat_nu e) + i e Q_mu (...)(mubar ghat mu) + i e Q_tau (...)(taubar ghat tau)
          + EOM-vanishing                                  (photon EOM d^mu F_{mu nu} = e sum_f Q_f fbar gamma_nu f)
At O(e^6) only the f = e part has a non-zero d_e projection (f = mu, tau: the closed-loop blob is a two-point function
of the two photons, eps^{ab k k} = 0).  The tau loop of the f = e part carries an odd number of
photons (ghat g5 is C-odd in BMHV), so the only three-loop topology is
    tau loop {O_tau, ext, ph1, ph2}  x  electron line {O_e, ph1, ph2}   (18 diagrams).
Photons are labelled by their position on the electron line (ph1 before ph2 along the fermion flow).

Conventions: ../../conventions.md.  Vertex i C (O structure) with C = i e Q_e -> element constant -1 after factoring
e Q_e.  Couplings factored out: e^6 Q_e^3 Q_tau^3 (= +1 for Q = -1).  Loop factor (i/16pi^2)^3.
d_e = -m (a1 - i b2) e^6 (i/16pi^2)^3 = i m (a1 - i b2) a^3,   a = e^2/(16 pi^2)   (projector normalisation validated
by the three-loop transfer benchmark of the parent check: T = (i/64)(a1 - i b2)).
Family F3 = {l^2-M^2, (l+k1)^2-M^2, (l+k1+k2)^2-M^2, k1^2, k2^2, (k1+k2)^2}, M = 1, integrals e^{3 gamma eps} J3.
Output: results/e1_three/dNN.json  {proj: {"F3|n1,..,n6": "coef(d)"}}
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
from multiprocessing import Pool
import dirac as dr
import amp, gen, fam

Fr = Fraction
dr.set_barred(amp.BARRED_IDX)
M = amp.Mom(['l', 'k1', 'k2', 'q'])
T_, F_ = True, False
F3 = fam.CFam('F3', ['l', 'k1', 'k2'],
              [({'l': 1}, T_), ({'l': 1, 'k1': 1}, T_), ({'l': 1, 'k1': 1, 'k2': 1}, T_),
               ({'k1': 1}, F_), ({'k2': 1}, F_), ({'k1': 1, 'k2': 1}, F_)], [], ['l'])


def addm(*ds):
    out = defaultdict(int)
    for d in ds:
        for k, v in d.items():
            out[k] += v
    return {k: v for k, v in out.items() if v}


def neg(d):
    return {k: -v for k, v in d.items()}


def op_tau(hidx='h1'):
    """tau side of i*C*O: i * (i e Q_e) = -e Q_e ; ghat^h g5 = (g^h - gbar^h) g5"""
    return {'const': (Fr(-1), Fr(0)),
            'opts': {'0': [(Fr(1), [('i', hidx, 0), amp.G5], [], []),
                           (Fr(-1), [('i', hidx, 1), amp.G5], [], [])]}, 'kind': 'op'}


def op_e(hidx='h1'):
    """electron side gamma_h (D-dim; contraction with the hatted tau side projects on ghat_h)"""
    return {'const': (Fr(1), Fr(0)), 'opts': {'0': [(Fr(1), [('i', hidx, 0)], [], [])]}, 'kind': 'ope'}


def ep(K):
    d0 = {a: b for a, b in K.items() if a != 'q'}
    return gen.e_prop_q(M, d0, K.get('q', 0))


def build(opos, torder):
    """opos in {1,2,3}: position of O_e on the electron line (1 = next to incoming u(p)).
    torder: permutation of ('ext', 1, 2): tau-loop vertices after O_tau in matrix order."""
    # momenta flowing INTO the electron line at each position
    phpos = [p for p in (1, 2, 3) if p != opos]          # ph1 at phpos[0], ph2 at phpos[1]
    kph = {1: {'k1': 1}, 2: {'k2': 1}}
    PO = {'q': 1, 'k1': -1, 'k2': -1}                     # from tau loop into electron line at O
    Kin = {}
    for p in (1, 2, 3):
        if p == opos:
            Kin[p] = PO
        else:
            Kin[p] = kph[phpos.index(p) + 1]
    vel = {}
    for p in (1, 2, 3):
        vel[p] = op_e() if p == opos else amp.qed_vertex('a%d' % (phpos.index(p) + 1), 0)
    el = [vel[3], ep(addm(Kin[1], Kin[2])), vel[2], ep(Kin[1]), vel[1]]
    # tau loop: momenta INTO the tau loop at each vertex
    Ktau = {'ext': {'q': 1}, 1: neg(kph[1]), 2: neg(kph[2])}
    Kx, Ky, Kz = [Ktau[v] for v in torder]
    l4 = {'l': 1}
    l3 = addm(l4, Kz); l2 = addm(l3, Ky); l1 = addm(l2, Kx)
    tr = [op_tau()]
    for mom, v in zip([l1, l2, l3], torder):
        tr.append(amp.tau_prop(M, mom))
        tr.append(amp.qed_vertex('mu', 1) if v == 'ext' else amp.qed_vertex('a%d' % v, 0))
    tr.append(amp.tau_prop(M, l4))
    ph = [amp.photon_prop(M, kph[1]), amp.photon_prop(M, kph[2])]
    const = (Fr(0), Fr(-1))     # (-1 closed tau loop) * (i: Gamma = i * product)
    return {'traces': [tr], 'photons': ph, 'eline': el, 'const': const}


def configs():
    return [(o, t) for o in (1, 2, 3) for t in itertools.permutations(('ext', 1, 2))]


def work(args):
    n, (opos, torder) = args
    t0 = time.time()
    diag = build(opos, torder)
    raw = gen.run(diag)
    acc = {pj: fam.Accum() for pj in raw}
    cache = {}
    for pj, d in raw.items():
        dfr = fam.Deferred()
        for mono, c in d.items():
            dfr.add_mono([F3], mono, c, M.comp, ['l'], cache)
        dfr.flush(acc[pj])
    res = {pj: {'%s|%s' % (k[0], ','.join(map(str, k[1]))): v for k, v in fam.finalize_wl(a).items()}
           for pj, a in acc.items()}
    return n, (opos, torder), res, time.time() - t0


if __name__ == '__main__':
    out = sys.argv[1] if len(sys.argv) > 1 else 'results/e1_three'
    nproc = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    cf = configs()
    os.makedirs(out, exist_ok=True)
    tasks = [(n, cf[n]) for n in range(len(cf)) if not os.path.exists('%s/d%02d.json' % (out, n))]
    it = Pool(nproc).imap_unordered(work, tasks) if nproc > 1 else map(work, tasks)
    for n, c, res, dt in it:
        json.dump({'config': [c[0], [str(x) for x in c[1]]], 'proj': res, 'sec': dt},
                  open('%s/d%02d.json' % (out, n), 'w'))
        print('diag', n, c, 'time %.1f' % dt, {pj: len(v) for pj, v in res.items()}, flush=True)
