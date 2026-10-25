import sys, os
sys.path.insert(0, 'src')
import ibp_driver as ib
fd = os.path.abspath('ibp/F3')
rc = ib.setup_family_nolr(fd, 'F3', ['l','k1','k2'],
    ['l^2-1','(l+k1)^2-1','(l+k1+k2)^2-1','k1^2','k2^2','(k1+k2)^2'], os.path.abspath('logs/ibp_F3_setup.log'))
print('exit codes', rc)
