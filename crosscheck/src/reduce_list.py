"""reduce a list of integrals of a family with FIRE (no LiteRed). usage: reduce_list.py famdir name intfile tag threads"""
import sys, os
sys.path.insert(0, 'src')
import ibp_driver as ib
famdir, name, intfile, tag = sys.argv[1:5]
threads = int(sys.argv[5]) if len(sys.argv) > 5 else 4
ints = [tuple(int(x) for x in l.split(',')) for l in open(intfile).read().split('\n') if l.strip()]
rc = ib.reduce(os.path.abspath(famdir), name, ints, threads, os.path.abspath('logs/ibp_%s_%s.log' % (name, tag)), tag=tag)
print('exit codes', rc, 'n', len(ints))
