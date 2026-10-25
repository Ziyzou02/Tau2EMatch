"""collect JSON results (proj -> {"FAM|i1,..,in": coef}) into a Mathematica list {{proj, FAM, {idx}, coef}, ...}
and write the distinct integrals per family to <out>_<FAM>_integrals.txt.
usage: python3 -B src/collect.py 'results/e1_three/d*.json' results/e1_three_all.m"""

# Shared algebra modules with an entry-specific cache directory.
import os as _cc_os
import sys as _cc_sys
from pathlib import Path as _CCPath
_cc_sys.path.append(str(_CCPath(__file__).resolve().parents[2] / "src"))
_cc_os.environ.setdefault("CROSSCHECK_CACHE_ROOT", str(_CCPath(__file__).resolve().parents[1] / "cache"))

import json, glob, re, sys


def run(pattern, out):
    rows = []; fams = {}
    files = sorted(glob.glob(pattern))
    for f in files:
        d = json.load(open(f))
        for pj, dd in d['proj'].items():
            for k, v in dd.items():
                fname, idx = k.split('|')
                fams.setdefault(fname, set()).add(idx)
                c = v.replace('**', '^')
                c = re.sub(r'\bD\b', 'd', c)
                rows.append('{"%s",%s,{%s},%s}' % (pj, fname, idx, c))
    open(out, 'w').write('{' + ',\n'.join(rows) + '}\n')
    for fn, s in fams.items():
        open(out.replace('.m', '_%s_integrals.txt' % fn), 'w').write('\n'.join(sorted(s)) + '\n')
    print(pattern, 'files', len(files), 'rows', len(rows), {k: len(v) for k, v in fams.items()})


if __name__ == '__main__':
    run(sys.argv[1], sys.argv[2])
