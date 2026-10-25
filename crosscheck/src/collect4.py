"""
Collect the four-loop sector results into one Mathematica list file.
Rows: {sector, cfg, kind, proj, fam, {idx}, coef}
  sector "13"  : results/four13/cNNN.json   kind "bare" | "ct"
  sector "22"  : results/four22/cNNN.json   kind "ST" | "DT"   (F4b family; reduced in F4b, masters mapped to F4a)
  sector "CT2" : results/ct2red/*.json      kind "13" | "22"
F4b -> F4a (momentum relabelling lA' = lB, lB' = -(lA+k1), k1' = k1+k2, k2' = -k2):
  F4a lines (1..8) = F4b lines (4,5,2,3,1,8,7,6); requires zero F4b ISP powers (checked).
Usage: python3 src/collect4.py results/four_all.m
"""
import json, glob, re, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import f4b_map
F4B_TO_F4A = [3, 4, 1, 2, 0, 7, 6, 5]

def map_b(t):
    if t[8] != 0 or t[9] != 0:
        raise ValueError('F4b integral with ISP power: %s' % (t,))
    return tuple(t[i] for i in F4B_TO_F4A) + (0, 0)

def rows_of(sector, pattern, kind_of):
    rows = []
    files = sorted(glob.glob(pattern))
    for f in files:
        d = json.load(open(f))
        cfg = os.path.basename(f).replace('.json', '')
        kind = kind_of(d['config'])
        for pj, dd in d['proj'].items():
            for k, v in dd.items():
                fam, idx = k.split('|') if '|' in k else ('F3', k)
                t = tuple(int(x) for x in idx.split(','))
                c = v.replace('**', '^')
                c = re.sub(r'\bD\b', 'd', c)
                # F4b rows are kept in F4b and reduced with the F4b tables (ibp/F4b); their masters are mapped onto
                # F4a in src/combine4.wl
                rows.append('{"%s","%s","%s","%s",%s,{%s},%s}' % (sector, cfg, kind, pj, fam, ','.join(map(str, t)), c))
    return rows, len(files)

if __name__ == '__main__':
    out = sys.argv[1]
    allrows = []
    stats = {}
    for sector, pat, kf in (('13', 'results/four13/c*.json', lambda c: c[3]),
                            ('22', 'results/four22/c*.json', lambda c: c[0]),
                            ('CT2', 'results/ct2red/*.json', lambda c: c[0])):
        r, nf = rows_of(sector, pat, kf)
        allrows += r
        stats[sector] = (nf, len(r))
    open(out, 'w').write('{' + ',\n'.join(allrows) + '}\n')
    # per-projection files (each combination kernel loads only its projection)
    for pj in ('a1', 'a2', 't1', 't2', 't3', 't4'):
        sub = [r for r in allrows if r.split(',')[3] == '"%s"' % pj]
        open(out.replace('.m', '_%s.m' % pj), 'w').write('{' + ',\n'.join(sub) + '}\n')
    print('files/rows per sector', stats)
