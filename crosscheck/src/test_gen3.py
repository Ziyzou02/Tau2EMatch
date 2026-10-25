"""cross-check gen.py+fam.py against transfer3.py on selected diagrams"""
import sys, json, time
sys.path.insert(0, 'src')
from fractions import Fraction
import transfer3 as t3, gen, fam, amp
import sympy as sp
F3 = fam.CFam('F3', ['l','k1','k2'],
    [({'l':1},True),({'l':1,'k1':1},True),({'l':1,'k1':1,'k2':1},True),({'k1':1},False),({'k2':1},False),({'k1':1,'k2':1},False)],
    [], ['l'])
dg = t3.diagrams()
for n in [int(x) for x in sys.argv[1].split(',')]:
    case, lab, verts = dg[n]
    diag = {'traces': [t3.tau_loop(verts)], 'photons': t3.photons(), 'eline': t3.electron_line(),
            'const': amp.gmul((Fraction(-1),Fraction(0)), (Fraction(0),Fraction(1)))}
    t0=time.time()
    raw = gen.run(diag)
    acc = {pj: fam.Accum() for pj in raw}
    cache = {}
    for pj, d in raw.items():
        for mono, c in d.items():
            fam.process_mono([F3], mono, c, t3.M.comp, ['l'], acc[pj], cache)
    res = {pj: fam.finalize(a) for pj, a in acc.items()}
    ref = json.load(open('results/transfer3/diag%02d.json' % n))['proj']
    bad = 0
    for pj in res:
        mine = {','.join(map(str, k[1])): v for k, v in res[pj].items()}
        keys = set(mine) | set(ref[pj])
        for k in keys:
            a = mine.get(k, 0); b = sp.sympify(ref[pj].get(k, '0'), locals={'D': sp.Symbol('D')})
            if sp.simplify(a - b) != 0:
                bad += 1
    print('diag', n, 'mismatches', bad, 'time %.1f' % (time.time()-t0), flush=True)
