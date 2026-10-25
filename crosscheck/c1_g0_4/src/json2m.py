"""convert results/me2_Btilde.json -> results/me2_Btilde.m  {{n,h,proj,{a,b,c},coef(d)},...}"""

# Shared algebra modules with an entry-specific cache directory.
import os as _cc_os
import sys as _cc_sys
from pathlib import Path as _CCPath
_cc_sys.path.append(str(_CCPath(__file__).resolve().parents[2] / "src"))
_cc_os.environ.setdefault("CROSSCHECK_CACHE_ROOT", str(_CCPath(__file__).resolve().parents[1] / "cache"))

import json, re, sys
d = json.load(open(sys.argv[1]))
rows = []
for nh, pr in d.items():
    n, h = [int(x) for x in nh.strip('()').split(',')]
    for pj, dd in pr.items():
        for idx, c in dd.items():
            c = c.replace('**', '^'); c = re.sub(r'\bD\b', 'd', c)
            rows.append('{%d,%d,"%s",{%s},%s}' % (n, h, pj, idx, c))
open(sys.argv[2], 'w').write('{' + ',\n'.join(rows) + '}\n')
print('rows', len(rows))
