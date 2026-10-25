"""collect results/transfer3/diag*.json -> results/transfer3_all.m (Mathematica list {proj, {idx}, coef})
and the list of distinct integrals -> results/transfer3_integrals.txt"""
import json, glob, re, sys
rows = []; ints = set()
files = sorted(glob.glob('results/transfer3/diag*.json'))
for f in files:
    d = json.load(open(f))
    for pj, dd in d['proj'].items():
        for k, v in dd.items():
            idx = tuple(int(x) for x in k.split(','))
            ints.add(idx)
            c = v.replace('**', '^')
            c = re.sub(r'\bD\b', 'd', c)
            rows.append('{"%s",{%s},%s}' % (pj, k, c))
open('results/transfer3_all.m', 'w').write('{' + ',\n'.join(rows) + '}\n')
open('results/transfer3_integrals.txt', 'w').write('\n'.join(','.join(map(str, t)) for t in sorted(ints)))
print('files', len(files), 'rows', len(rows), 'distinct integrals', len(ints))
