"""Collect all integral index tuples from results/four13, results/four22 (F4b mapped to F4a), results/ct2red.
F4b -> F4a map (momentum relabelling lA'=lB, lB'=-(lA+k1), k1'=k1+k2, k2'=-k2):
  F4a lines (1..8) = F4b lines (4,5,2,3,1,8,7,6); requires zero F4b ISP powers."""
import json, glob, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import f4b_map
from collections import defaultdict
F4B_TO_F4A = [3, 4, 1, 2, 0, 7, 6, 5]
def map_b(t):
    assert t[8] == 0 and t[9] == 0, t
    return tuple(t[i] for i in F4B_TO_F4A) + (0, 0)
def collect(dirs=('results/four13', 'results/four22')):
    ints = defaultdict(set)
    for d in dirs:
        for f in sorted(glob.glob(d + '/*.json')):
            J = json.load(open(f))
            for pj, dd in J.get('proj', {}).items():
                for ik in dd:
                    fam, idx = ik.split('|')
                    t = tuple(map(int, idx.split(',')))
                    if fam == 'F4b':
                        for c, tt in f4b_map.map_b(t):
                            ints['F4a'].add(tt)
                    else:
                        ints[fam].add(t)
    return ints
if __name__ == '__main__':
    ints = collect()
    for k, v in ints.items():
        print(k, len(v))
    json.dump({k: sorted(v) for k, v in ints.items()}, open(sys.argv[1], 'w'))
