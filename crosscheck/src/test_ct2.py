import sys, time; sys.path.insert(0,'src')
import ct2
t0=time.time()
r = ct2.ct2_13(1, 2, 'V1')
for k,v in r.items(): print(k, v)
print('time', time.time()-t0)
