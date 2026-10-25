import sys, os
sys.path.insert(0, 'src')
import ibp_driver as ib
ints = [tuple(int(x) for x in l.split(',')) for l in open('results/transfer3_integrals.txt').read().split('\n') if l.strip()]
fd = os.path.abspath('ibp/F3')
rc = ib.reduce(fd, 'F3', ints, 4, os.path.abspath('logs/ibp_F3_reduce.log'), tag='red', use_lbases=False)
print('exit codes', rc, 'n integrals', len(ints))
