"""Tests of src/banana.py against closed forms (Euclidean measure d^Dk/pi^{D/2})."""
import sys, os, time
sys.path.insert(0, os.path.dirname(__file__))
import mpmath as mp
from banana import Banana, laurent
mp.mp.dps = 30
def VE(a, b, c, D):
    return (mp.gamma(a + b + c - D) * mp.gamma(a + c - D / 2) * mp.gamma(b + c - D / 2) * mp.gamma(D / 2 - c)
            / (mp.gamma(a) * mp.gamma(b) * mp.gamma(D / 2) * mp.gamma(a + b + 2 * c - D)))
def G11(D):
    e = (4 - D) / 2
    return mp.gamma(e) * mp.gamma(1 - e) ** 2 / mp.gamma(2 - 2 * e)
tests = [
  ('bubble0 (2 massive)', [(1, 1), (1, 1)], lambda D: mp.gamma(2 - D / 2)),
  ('bubble dotted (2,1)', [(1, 2), (1, 1)], lambda D: -mp.gamma(3 - D / 2) / mp.gamma(3)),
  ('MM00 banana', [(1, 1), (1, 1), (0, 1), (0, 1)], lambda D: G11(D) * VE(1, 1, (4 - D) / 2, D)),
  ('MM0 sunset', [(1, 1), (1, 1), (0, 1)], lambda D: -VE(1, 1, 1, D)),
]
for name, lines, exact in tests:
    t0 = time.time()
    B = Banana(lines)
    for eps in (mp.mpf('0.13'), mp.mpc('0.07', '0.05')):
        v = B.value(eps); x = exact(4 - 2 * mp.mpc(eps))
        print(name, mp.nstr(eps, 3), mp.nstr(v, 20), mp.nstr(x, 20), 'rel', mp.nstr(abs(v / x - 1), 3), '%.1fs' % (time.time() - t0), flush=True)
