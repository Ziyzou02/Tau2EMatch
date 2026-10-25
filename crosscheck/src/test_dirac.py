import sys, random, re
from fractions import Fraction
sys.path.insert(0, 'src')
import dirac as dr
dr.set_barred({'mu','nu'})
V=lambda x,f=0:('v',x,f); I=lambda x,f=0:('i',x,f)
mi = Fraction(0)  # placeholder
# each test: list of (prefactor as complex(Fraction re, im), poly)
def g5(slots):  # returns (pref, poly) with pref=-(i/6)
    return ((Fraction(0),Fraction(-1,6)), dr.trace_g5(slots))
def ng(slots):
    return ((Fraction(1),Fraction(0)), dr.trace_nog5(slots))
def cm(a,b): return (a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0])
def prod(t1,t2):
    return (cm(t1[0],t2[0]), dr.pmul(t1[1],t2[1]))
tests = [
 prod(g5([V('a'),V('b'),V('c'),V('d')]), g5([V('a'),V('b'),V('c'),V('e')])),
 prod(g5([V('a'),I('i'),V('b'),I('j'),V('c'),V('d')]), g5([V('e'),I('i'),V('f'),I('j')])),
 prod(g5([V('a',1),I('i'),V('b'),I('mu'),V('c'),V('d')]), ng([V('e'),I('i'),V('f'),I('mu')])),
 prod(ng([V('a'),I('i'),V('b'),I('j'),V('c'),V('d')]), ng([V('e'),I('i'),V('f'),I('j')])),
 prod(g5([I('i'),V('a'),V('b'),V('c'),V('d'),I('i')]), g5([V('a'),V('b'),V('c'),V('d')])),
 prod(g5([V('a'),I('i'),V('b'),I('j'),V('c'),V('d'),I('k'),V('e')]), g5([V('f'),I('i'),I('j'),I('k')])),
 prod(g5([V('a'),V('b'),I('mu'),I('nu')]), ng([V('c'),V('d'),I('mu'),I('nu')])),
 prod(g5([V('a'),I('i'),V('b',1),I('j'),V('c'),V('d')]), g5([V('e'),I('j'),V('f'),I('i')])),
]
random.seed(7)
vecs='abcdef'
vals={}
for x in vecs:
    for y in vecs:
        if x<=y:
            vals[('S',x,y)]=Fraction(random.randint(-50,50),random.randint(1,9))
            vals[('B',x,y)]=Fraction(random.randint(-50,50),random.randint(1,9))
Dv=Fraction(37,7)
epsbase={}
import itertools
for comb in itertools.combinations(vecs,4):
    epsbase[comb]=random.randint(-40,40)
def psign(seq):
    seq=list(seq);sg=1
    for i in range(len(seq)):
        for j in range(len(seq)-1-i):
            if seq[j]>seq[j+1]: seq[j],seq[j+1]=seq[j+1],seq[j]; sg=-sg
    return sg
def epsv(a,b,c,d):
    t=(a,b,c,d)
    if len(set(t))<4: return 0
    return psign(t)*epsbase[tuple(sorted(t))]
def evalpoly(pref,poly):
    re_,im_=Fraction(0),Fraction(0)
    for mono,c in poly.items():
        v=Fraction(c)
        for f in mono:
            if f[0]=='D': v*=Dv
            elif f[0] in('S','B'): v*=vals[f]
            elif f[0]=='E' and all(q[0]=='v' for q in f[1:]): v*=Fraction(epsv(*[q[1] for q in f[1:]]))
            else: raise ValueError(f)
        re_+=v
    return (pref[0]*re_, pref[1]*re_)
# parse mathematica results
txt=open('results/test_dirac_fc.m').read()
def mathval(expr):
    e=expr.replace('^','**').replace('I','1j')
    e=re.sub(r'LC\[\]\[(\w),\s*(\w),\s*(\w),\s*(\w)\]',lambda m:'epsv("%s","%s","%s","%s")'%m.groups(),e)
    e=re.sub(r'sS\[(\w),\s*(\w)\]',lambda m:'S("%s","%s")'%(m.group(1),m.group(2)),e)
    e=re.sub(r'sB\[(\w),\s*(\w)\]',lambda m:'B("%s","%s")'%(m.group(1),m.group(2)),e)
    return e
def S(x,y): x,y=sorted((x,y)); return complex(float(vals[('S',x,y)]))
def B(x,y): x,y=sorted((x,y)); return complex(float(vals[('B',x,y)]))
D=complex(float(Dv))
body=txt.strip()[1:-1]
# split top-level commas
parts=[];depth=0;cur=''
for ch in body:
    if ch in '[(': depth+=1
    if ch in '])': depth-=1
    if ch==',' and depth==0: parts.append(cur);cur=''
    else: cur+=ch
parts.append(cur)
ok=True
for n,(t,p) in enumerate(zip(tests,parts)):
    mine=evalpoly(*t); mine=complex(float(mine[0]),float(mine[1]))
    ref=eval(mathval(p.replace('\n','')))
    print(n, mine, ref, abs(mine-ref)/(abs(ref)+1e-30))
    if abs(mine-ref)>1e-9*(abs(ref)+1): ok=False
print('ALL_OK' if ok else 'MISMATCH')

sys.exit(0 if ok else 1)
