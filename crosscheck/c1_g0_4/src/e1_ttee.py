"""
E1 -> E31 mixing at two loops (MS0, BMHV, Feynman gauge, n_f = 3, Q = -1) from the 1PI four-fermion Green function
<tau taubar e ebar> of Etilde1 = (taubar ghat^nu i g5 tau) d^rho F_{rho nu} in the dF form: the dF photon (contact
-i(g - KK/K^2)) leaves the operator vertex O = ghat^nu g5 on the tau line and attaches to the electron line (at two
loops a dF photon on the tau line itself needs two more tau-e photons -> three loops).  Zero external momenta,
IRR: auxiliary mass 1 in all fermion denominators, massless numerators, massless photons.
Projection on the antisymmetrised BMHV basis Btilde_{n,h} = sum (taubar g5 Gamma_A tau)(ebar Gamma^A e) (ct2.py):
c_nh = <A, Btilde_nh>/<Btilde,Btilde>  (amplitude = sum c_nh Btilde_nh as a vertex factor; couplings: one factor e per
QED vertex factored out; the operator coefficient is 1).
Diagrams are generated from vertex orderings on both lines and photon pairings, keeping 1PI ones (no internal line
whose removal disconnects the graph); duplicates are removed by a canonical key.
"""

# Shared algebra modules with an entry-specific cache directory.
import os as _cc_os
import sys as _cc_sys
from pathlib import Path as _CCPath
_cc_sys.path.append(str(_CCPath(__file__).resolve().parents[2] / "src"))
_cc_os.environ.setdefault("CROSSCHECK_CACHE_ROOT", str(_CCPath(__file__).resolve().parents[1] / "cache"))

import sys, os, itertools, time
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
import sympy as sp
import fl2, dirac as dr
import ct2
from qed_blocks import qed, prop, ph

dr.set_barred(set())
fl2.set_ext(set())
NF = 3
G5 = fl2.G5
BASIS = [(n, h) for n in (1, 3) for h in range(0, n + 1)]

def OB(nu):
    return fl2.Vtx([((Fr(1), Fr(0)), [('i', nu, 0), G5], []), ((Fr(-1), Fr(0)), [('i', nu, 1), G5], [])], name='OB')

def g5_left(slots):
    """move all gamma5 to the left end; returns list of (int coef, slots_without_g5, n_g5 mod 2)
    (a g5 = -g5 a for barred a;  a g5 = g5 a - 2 g5 abar otherwise)"""
    rev = [(c, list(reversed(sl)), n5) for (c, sl, n5) in fl2.g5_right(list(reversed(slots)))]
    return rev

G5_LEFT = True

def proj(strings, scal, od):
    """strings: [tau string, e string].  The tau string X_t = sl g5 (g5 moved right) pairs as tr[sl Gamma_A];
    if the gamma5 is cheaper to move left, X_t = g5 sl' and tr[g5 sl' g5 Gamma_A] = (-1)^(n-h) tr[sl' Gamma_A]."""
    Xt, Xe = strings
    gf = [f for f in scal if f[0] == 'G']
    oth = [f for f in scal if f[0] != 'G']
    out = []
    pos = [k for k, s in enumerate(Xt) if s == G5]
    nunb = lambda sl: sum(1 for s in sl if s != G5 and not fl2.is_barred_slot(s))
    left = G5_LEFT and len(pos) == 1 and nunb(Xt[:pos[0]]) < nunb(Xt[pos[0] + 1:])
    moved = g5_left(Xt) if left else fl2.g5_right(Xt)
    for (k5, sl, n5) in moved:
        if n5 != 1:
            continue
        for nh in BASIS:
            n, h = nh
            hat = ['z%d' % i for i in range(1, h + 1)]; bar = ['y%d' % i for i in range(1, n - h + 1)]
            R = ct2.pair_struct_ab([(k5, list(sl))], [(1, list(Xe))], nh, hat, bar, gf + oth)
            if R:
                sg = (-1) ** (n - h) if left else 1
                if sg == -1:
                    R = {m: -v for m, v in R.items()}
                out.append(('B%d%d' % nh, (Fr(1), Fr(0)), R))
    return out

# ----------------------------------------------------------------------------------------- diagram generation
def route(nodes, lines):
    """lines: list of (id, tail, head); zero external momenta.  chords -> k1,k2 ; returns dict id -> momentum (tail->head)"""
    adj = {n: [] for n in nodes}
    for (lid, t, h) in lines:
        adj[t].append((lid, h, 1)); adj[h].append((lid, t, -1))
    # spanning tree by BFS
    root = nodes[0]; seen = {root}; tree = set(); order = [root]
    parent = {}
    while order:
        x = order.pop(0)
        for (lid, y, s) in adj[x]:
            if y not in seen:
                seen.add(y); tree.add(lid); parent[y] = (lid, x); order.append(y)
    chords = [lid for (lid, t, h) in lines if lid not in tree]
    assert len(chords) in (1, 2), (chords, lines)
    mom = {c: {'k%d' % (i + 1): 1} for i, c in enumerate(chords)}
    # solve tree momenta by leaf elimination: net flow at each node = 0
    lin = {lid: (t, h) for (lid, t, h) in lines}
    unknown = set(tree)
    changed = True
    while unknown:
        changed = False
        for n in nodes:
            inc = [lid for lid in lin if n in lin[lid]]
            unk = [lid for lid in inc if lid in unknown]
            if len(unk) == 1:
                u = unk[0]
                net = {}
                for lid in inc:
                    if lid == u:
                        continue
                    t, h = lin[lid]
                    sgn = 1 if h == n else -1          # into n
                    net = fl2.madd(net, fl2.mscale(mom[lid], sgn))
                t, h = lin[u]
                # flow into n from u must cancel net: sgn_u * mom_u + net = 0
                sgn = 1 if h == n else -1
                mom[u] = fl2.mscale(net, -sgn)
                unknown.discard(u); changed = True
        if not changed:
            raise RuntimeError('routing failed')
    return mom

def connected_without(nodes, lines, skip):
    adj = {n: set() for n in nodes}
    for (lid, t, h) in lines:
        if lid == skip:
            continue
        adj[t].add(h); adj[h].add(t)
    seen = {nodes[0]}; st = [nodes[0]]
    while st:
        x = st.pop()
        for y in adj[x]:
            if y not in seen:
                seen.add(y); st.append(y)
    return len(seen) == len(nodes)

def build(tau_seq, e_seq, photons, vp_on=None, name=''):
    """tau_seq/e_seq: vertex labels from incoming (0) to outgoing; photons: list of (a, b, kind) between vertex labels
    ('contact' photons have a = 'O').  vp_on: index of the photon carrying a VP bubble (None)."""
    nodes = list(tau_seq) + list(e_seq)
    lines = []
    for s, seq in (('t', tau_seq), ('e', e_seq)):
        for k in range(len(seq) - 1):
            lines.append(('%s%d' % (s, k), seq[k], seq[k + 1]))
    for i, (a, b, kind) in enumerate(photons):
        if vp_on == i:
            nodes += ['L1', 'L2']
            lines += [('ph%da' % i, a, 'L1'), ('vpA', 'L1', 'L2'), ('vpB', 'L2', 'L1'), ('ph%db' % i, 'L2', b)]
        else:
            lines.append(('ph%d' % i, a, b))
    # 1PI check (all internal lines)
    for (lid, t, h) in lines:
        if not connected_without(nodes, lines, lid):
            return None
    mom = route(nodes, lines)
    # elements
    def vtx(lb):
        if lb == 'O':
            return OB('nuO')
        return qed('i_' + lb)
    strings = []
    for s, seq in (('t', tau_seq), ('e', e_seq)):
        el = []
        for k in range(len(seq) - 1, -1, -1):
            el.append(vtx(seq[k]))
            if k > 0:
                el.append(prop(mom['%s%d' % (s, k - 1)]))
        strings.append(dict(closed=False, elems=el))
    phs = []
    const = (Fr(1), Fr(0))
    for i, (a, b, kind) in enumerate(photons):
        ia = 'nuO' if a == 'O' else 'i_' + a
        ib = 'i_' + b
        if vp_on == i:
            phs.append(ph(ia, 'i_L1', mom['ph%da' % i], kind))
            phs.append(ph('i_L2', ib, mom['ph%db' % i], 'qed'))
            # closed loop tr[V_L1 S(vpB) V_L2 S(vpA)] : vpA runs L1->L2, vpB L2->L1 ; matrix order against flow
            strings.append(dict(closed=True, elems=[qed('i_L1'), prop(mom['vpB']), qed('i_L2'), prop(mom['vpA'])]))
            const = (Fr(-NF), Fr(0))
        else:
            phs.append(ph(ia, ib, mom['ph%d' % i], kind))
    return fl2.Diagram(strings, phs, const=const, name=name)

def canon_key(tau_seq, e_seq, photons, vp_on):
    # relabel QED vertices by (string, position); photon set as frozenset of endpoint positions
    pos = {}
    for k, lb in enumerate(tau_seq):
        pos[lb] = ('t', k)
    for k, lb in enumerate(e_seq):
        pos[lb] = ('e', k)
    ps = []
    for i, (a, b, kind) in enumerate(photons):
        # the dF ('contact') photon is directed (operator end first); QED photons are not
        ends = (pos[a], pos[b]) if kind == 'contact' else tuple(sorted((pos[a], pos[b])))
        ps.append((kind, ends, vp_on == i))
    return (tuple(pos[lb][0] for lb in tau_seq), len(e_seq), tuple(sorted(ps)))

def diagrams(two_loop=True, classes=('std', 'pen')):
    """classes: 'std' = dF photon ends on the electron line; 'pen' = dF photon ends on the tau line itself (open
    penguin) while the tau and e lines are joined by two QED photons (1PI; its one-loop subgraph is the open penguin,
    whose pole is part of the E1 self-renormalisation)."""
    out = []; keys = set()
    if not two_loop:
        for t in itertools.permutations(['O', 'a']):
            for e in itertools.permutations(['c', 'd']):
                d = build(list(t), list(e), [('O', 'c', 'contact'), ('a', 'd', 'qed')], name='1L_%s_%s' % (''.join(t), ''.join(e)))
                if d is not None:
                    out.append(d)
        return out
    configs = []
    # two regular photons; (m, n) = numbers of tau-/e-QED vertices
    for (m, n) in ((2, 2), (1, 3), (3, 1)):
        tq = ['a%d' % i for i in range(m)]; eq = ['d%d' % i for i in range(n)]
        allq = tq + eq
        for pr in [((allq[0], allq[1]), (allq[2], allq[3])), ((allq[0], allq[2]), (allq[1], allq[3])),
                   ((allq[0], allq[3]), (allq[1], allq[2]))]:
            configs.append((['O'] + tq, ['c'] + eq, [('O', 'c', 'contact')] + [(a, b, 'qed') for (a, b) in pr], None))
    # one regular photon + VP on the contact or on the regular photon
    for vp in (0, 1):
        configs.append((['O', 'a0'], ['c', 'd0'], [('O', 'c', 'contact'), ('a0', 'd0', 'qed')], vp))
    configs = [cf for cf in configs if 'std' in classes]
    if 'pen' in classes:
        # dF photon back on the tau line (open penguin) + two tau-e QED photons
        configs.append((['O', 'y', 'a0', 'a1'], ['d0', 'd1'], [('O', 'y', 'contact'), ('a0', 'd0', 'qed'), ('a1', 'd1', 'qed')], None))
    for (tl, el, phs, vp) in configs:
        for t in itertools.permutations(tl):
            for e in itertools.permutations(el):
                key = canon_key(t, e, phs, vp)
                if key in keys:
                    continue
                keys.add(key)
                d = build(list(t), list(e), phs, vp, name='%s|%s|%s|vp%s' % (''.join(t), ''.join(e),
                          ','.join('%s%s' % (a, b) for (a, b, k) in phs), vp))
                if d is not None:
                    out.append(d)
    return out

if __name__ == '__main__':
    which = sys.argv[1]
    out = 'results/e1_ttee'
    if which == 'one':
        r = fl2.Result()
        for d in diagrams(False):
            fl2.evaluate_1loop(d, proj, {}, [{}], {}, r)
        fl2.export_wl(r.to_sympy(), out + '_1loop.m')
        print('one-loop exported')
    else:
        cls = ('std', 'pen')
        if len(sys.argv) > 2 and sys.argv[2] in ('std', 'pen'):
            cls = (sys.argv[2],); del sys.argv[2]
        ds = diagrams(True, cls)
        tag = 'all' if len(cls) == 2 else cls[0]
        if len(sys.argv) > 3 and sys.argv[2] == 'part':
            k, nparts = [int(x) for x in sys.argv[3].split('/')]
            ds = [d for i, d in enumerate(ds) if i % nparts == k]
            tag = '%s_part%d' % (cls[0], k) if len(cls) == 1 and cls[0] == 'pen' else 'part%d' % k
        print(len(ds), 'diagrams', flush=True)
        r = fl2.Result()
        for d in ds:
            t0 = time.time()
            fl2.evaluate(d, proj, {}, [{}], {}, r, verbose=('-v' in sys.argv))
            print(' ', d.name, '%.1fs' % (time.time() - t0), flush=True)
        fl2.export_wl(r.to_sympy(), out + '_2loop_%s.m' % tag)
        print('exported', flush=True)
