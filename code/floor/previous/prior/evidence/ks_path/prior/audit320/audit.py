from fractions import Fraction as Q
from functools import cache
from bisect import bisect_right
from subprocess import check_output
from pathlib import Path
from io import StringIO
S=10**10
def ceil(x):return -((-x.numerator)//x.denominator)
def scale(x):return int(x*S)
def upper(x):return ceil(x*S)
def root25(n):
    y=1<<((n.bit_length()+24)//25)
    while True:
        v=(24*y+n//(y**24))//25
        if v>=y: break
        y=v
    assert y**25<=n<(y+1)**25
    return y
amp=[Q(99,100)**25, Q(101,100)**25*Q(16,15)**16]
def yield25(x,j):
    k=amp[j]*x**9
    return root25(k.numerator*S**25//k.denominator)
@cache
def bound(x,j,hi=False):
    x=Q(x)
    Y=Q(yield25(x,j)+int(hi),S)
    R=Q(39,40)+Q(9,25)*Y/x
    W=Q(16,25)*Y
    y=W/(Q(96,100) if j else Q(9,10))
    f=Q(39,40)*x+Y
    return f,R,W,y

from itertools import product
import sys
src=Path(sys.argv[1])
L={'low':(Q(230),Q(232)),'middle':(Q('231.5'),Q('233.3')),'high':(Q('232.8'),Q('234.6'))}
top=dict.fromkeys(L,Q('43.65'))
floors={'low':Q('36.23'),'middle':Q('36.58'),'high':Q('36.95')}
def file(mode,cap,name='t'):return (src/(name+str(cap))).read_text()
def levels(mode,cap):
    d=16 if mode=='low' else 20
    return [[Q((d-i)*a+cap*i,d) for i in range(d+1)] for a in L[mode]]
def make(mode,cap):
    target={320:{'low':5382,'high':863},328:{'low':670,'middle':7394,'high':4530}}[cap][mode]*10
    v=file(mode,cap)
    n,d,g=map(int,v.splitlines()[0].split())
    assert (n,d,g)==((540,16,7) if mode=='low' else (460,20,5))
    h=levels(mode,cap)

    assert all(t*S==scale(t) for row in h for t in row)
    step=(top[mode]-floors[mode])/g
    k=[floors[mode]+step*i for i in range(g+1)]
    data=[scale(t) for r in h for t in r]
    for q in k:data+=[upper(bound(q,j,1)[1]) for j in (0,1)]+[scale(bound(q,j)[3]) for j in (0,1)]
    for z in (0,1):
        for q,b,g in product(k,*h):
            val=Q('0.012')*step**2/8
            for j,y in enumerate((b,g)):
                val+=Q(7 if j==z else 1,8)*(y+bound(q,j,1)[2])/bound(q,j)[1]
            keep=True
            if mode=='low' and cap==328:
                # A contributing vertex must admit q >= k - step.
                x=max(0,q-step-floors[mode])
                keep=all(t+hh[1]-hh[0]>=hh[0]+Q('3.24')*x for hh,t in zip(h,(b,g)))
            data.append(upper(val) if keep else 0)
    return (str(target)+' '+v+'\n'+' '.join(map(str,data))).encode()

mode=sys.argv[2]
cap=int(sys.argv[3])
print('Policy slacks at',cap,'for',mode,'(scaled by 1e13)',check_output(['./slopes'],input=make(mode,cap)).decode().strip())
