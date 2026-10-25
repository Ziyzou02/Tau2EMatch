"""Write results/masters_values.m: numeric Laurent coefficients m[class, n] of the F4a master classes.
Sources: results/masters/<class>.json (src/masters_f4a.py, position/momentum-space, ~1e-16 or better) and the
pySecDec result for KITE (secdec/<name>_result.json, QMC error estimates).  Usage:
    python3 src/masters_values.py [KITE result json, default secdec/J19_result.json]"""
import json, glob, sys, os
names = {'A0^4': 'A04', 'A0*Ta': 'A0_Ta', 'RING': 'RING', 'BAN5': 'BAN5', 'BAN5d': 'BAN5d', 'A0*BAN4': 'A0_BAN4'}
rules = []; errs = []
for cls, fn in names.items():
    p = 'results/masters/%s.json' % fn
    if not os.path.exists(p):
        raise FileNotFoundError(p)
    rec = json.load(open(p))
    for n, (re_, im_) in rec['laurent'].items():
        if abs(float(im_)) > 1e-12:
            print('WARNING imaginary part', cls, n, im_)
        if int(n) <= -5:
            assert abs(float(re_)) < 1e-12, (cls, n, re_)   # four-loop masters start at eps^-4
            continue
        rules.append('m["%s",%s] -> %s' % (cls, n, re_.replace('e', '*^')))
    for n in (-6, -5):
        rules.append('m["%s",%d] -> 0' % (cls, n))
kite = sys.argv[1] if len(sys.argv) > 1 else 'secdec/J19_result.json'
if kite.endswith('kite_fit.json'):
    # joint fit of the KITE Laurent coefficients from several independent integrands (src/kite_fit.wl)
    f = json.load(open(kite))
    for n in range(-4, 1):
        v, e = f['K%d' % n]
        rules.append('m["KITE",%d] -> %s' % (n, ('%.17g' % v).replace('e', '*^')))
        errs.append('m["KITE",%d] -> %s' % (n, ('%.3g' % e).replace('e', '*^')))
    rules.append('m["KITE",-5] -> 0'); rules.append('m["KITE",-6] -> 0')
elif os.path.exists(kite):
    r = json.load(open(kite))
    s = list(r['sums'].values())[0]
    for k, (val, err) in s.items():
        n = int(k.strip('(),'))
        rules.append('m["KITE",%d] -> %s' % (n, ('%.17g' % val[0]).replace('e', '*^')))
        errs.append('m["KITE",%d] -> %s' % (n, ('%.3g' % (abs(err[0]) + abs(err[1]))).replace('e', '*^')))
        if abs(val[1]) > 10 * (abs(err[1]) + 1e-15):
            print('WARNING KITE imaginary part', n, val[1])
    rules.append('m["KITE",-5] -> 0'); rules.append('m["KITE",-6] -> 0')
else:
    raise FileNotFoundError(kite)
open('results/masters_values.m', 'w').write('mnum = {' + ',\n'.join(rules) + '};\nmerr = {' + ',\n'.join(errs) + '};\n')
print(len(rules), 'values', len(errs), 'errors')
