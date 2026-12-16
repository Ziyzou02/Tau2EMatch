"""convert results/me2_Btilde.json -> results/me2_Btilde.m  {{n,h,proj,{a,b,c},coef(d)},...}"""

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
