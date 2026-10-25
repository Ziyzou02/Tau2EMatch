"""collect JSON results of a sector into a Mathematica list file {proj, family, {idx}, coef}"""
import json, glob, re, sys
def run(pattern, out, idxsep='|'):
    rows = []; fams = {}
    files = sorted(glob.glob(pattern))
    for f in files:
        d = json.load(open(f))
        for pj, dd in d['proj'].items():
            for k, v in dd.items():
                fname, idx = k.split('|') if '|' in k else ('F3', k)
                fams.setdefault(fname, set()).add(idx)
                c = v.replace('**', '^')
                c = re.sub(r'\bD\b', 'd', c)
                rows.append('{"%s",%s,{%s},%s}' % (pj, fname, idx, c))
    open(out, 'w').write('{' + ',\n'.join(rows) + '}\n')
    for fn, s in fams.items():
        open(out.replace('.m', '_%s_integrals.txt' % fn), 'w').write('\n'.join(sorted(s)))
    print(pattern, 'files', len(files), 'rows', len(rows), {k: len(v) for k, v in fams.items()})
if __name__ == '__main__':
    run(sys.argv[1], sys.argv[2])
