"""Run a pySecDec disteval library: python3 run_int.py NAME epsrel [points]; prints the eps expansion."""
import sys, time, json
from pySecDec.integral_interface import DistevalLibrary
name = sys.argv[1]; epsrel = float(sys.argv[2]); points = float(sys.argv[3]) if len(sys.argv) > 3 else 1e5
t0 = time.time()
nw = int(sys.argv[4]) if len(sys.argv) > 4 else None
workers = None
if nw:
    workers = [[sys.executable, "-m", "pySecDecContrib", "pysecdec_cpuworker"]] * nw
lib = DistevalLibrary('%s/disteval/%s.json' % (name, name), workers=workers)
res = lib(parameters={'msq': 1.0}, epsrel=epsrel, epsabs=1e-30, points=points, format='json', verbose=True, timeout=None)
print('time %.1f' % (time.time() - t0))
def conv(o):
    if isinstance(o, dict):
        return {str(k): conv(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [conv(v) for v in o]
    if isinstance(o, complex):
        return [o.real, o.imag]
    return o
out = conv(res)
print(json.dumps(out, indent=1, default=str))
json.dump(out, open('%s_result.json' % name, 'w'), indent=1, default=str)
