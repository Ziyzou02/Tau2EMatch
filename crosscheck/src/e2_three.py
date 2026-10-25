"""<E2> at three loops: case-(ii) transfer diagrams with the hatted dipole vertex
E2 = -(i/2)(taubar sigmahat g5 tau) Fhat  ->  vertex i sigmahat^{b n} Khat_n g5 = -(ghat^b Khat-slash - Khat^b) g5.
(external photon is barred: case (i) vanishes identically).  Output results/E2/diagNN.json (same format as transfer3)."""
import sys, os, json, time
from fractions import Fraction
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(__file__))
import transfer3 as t3, amp, gen, fam
F = Fraction
def hat_dipole(M, idx, Kin):
    d0, c = M.split_q(Kin, 'q')
    assert d0
    n0 = M.name(d0)
    G5 = amp.G5
    o0 = []
    # -(ghat^b Khat - Khat^b) g5 with ghat = g - gbar, Khat = K - Kbar
    for (fb, cb) in ((0, 1), (1, -1)):
        for (fk, ck) in ((0, 1), (1, -1)):
            o0.append((F(-cb * ck), [('i', idx, fb), ('v', n0, fk), G5], [], []))
    o0.append((F(1), [G5], [('V', n0, idx, 0)], []))
    o0.append((F(-1), [G5], [('V', n0, idx, 1)], []))
    opts = {'0': o0}
    if c:
        # K = d0 + c q, q barred: Khat has no q part
        pass
    return {'const': (F(1), F(0)), 'opts': opts, 'kind': 'dip'}

F3 = fam.CFam('F3', ['l','k1','k2'],
    [({'l':1},True),({'l':1,'k1':1},True),({'l':1,'k1':1,'k2':1},True),({'k1':1},False),({'k2':1},False),({'k1':1,'k2':1},False)],
    [], ['l'])

def work(n):
    case, lab, verts = t3.diagrams()[n]
    t0 = time.time()
    els = t3.tau_loop(verts)
    # replace the dipole element (position 0) by the hatted version
    j = verts[0][1]
    Kin = t3.neg(t3.KV[j])
    els[0] = hat_dipole(t3.M, 'a%d' % j, Kin)
    diag = {'traces': [els], 'photons': t3.photons(), 'eline': t3.electron_line(),
            'const': amp.gmul((F(-1), F(0)), (F(0), F(1)))}
    raw = gen.run(diag)
    acc = {pj: fam.Accum() for pj in raw}; cache = {}
    for pj, d in raw.items():
        for mono, c in d.items():
            fam.process_mono([F3], mono, c, t3.M.comp, ['l'], acc[pj], cache)
    res = {pj: {','.join(map(str, k[1])): v for k, v in fam.finalize_wl(a).items()} for pj, a in acc.items()}
    return n, lab, res, time.time() - t0

if __name__ == '__main__':
    os.makedirs('results/E2', exist_ok=True)
    idx = [n for n, d in enumerate(t3.diagrams()) if d[0] == 'ii' and not os.path.exists('results/E2/diag%02d.json' % n)]
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    it = Pool(nproc).imap_unordered(work, idx) if nproc > 1 else map(work, idx)
    for n, lab, res, dt in it:
        json.dump({'label': list(map(str, lab)), 'proj': res, 'sec': dt}, open('results/E2/diag%02d.json' % n, 'w'))
        print('E2 diag', n, 'time %.1f' % dt, flush=True)
