import sys, os
sys.path.insert(0, 'src')
import ibp_driver as ib
log = os.path.abspath('logs/ibp_F4_setup.log')
rc1 = ib.setup_family_nolr(os.path.abspath('ibp/F4a'), 'F4a', ['lA','lB','k1','k2'],
    ['lA^2-1','(lA+k1)^2-1','lB^2-1','(lB+k2)^2-1','(lB+k1+k2)^2-1','k1^2','k2^2','(k1+k2)^2','(lA+lB)^2','(lA+k2)^2'], log)
rc2 = ib.setup_family_nolr(os.path.abspath('ibp/F4b'), 'F4b', ['lA','lB','k1','k2'],
    ['lA^2-1','(lA+k1)^2-1','(lA+k1+k2)^2-1','lB^2-1','(lB+k1+k2)^2-1','k1^2','k2^2','(k1+k2)^2','(lA+lB)^2','(lB+k1)^2'], log)
rc3 = ib.setup_family_nolr(os.path.abspath('ibp/F2'), 'F2', ['lB','k'], ['lB^2-1','(lB+k)^2-1','k^2'], log)
print('exit codes', rc1, rc2, rc3)
