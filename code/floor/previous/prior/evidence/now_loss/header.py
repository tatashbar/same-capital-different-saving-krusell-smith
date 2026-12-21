"""Stationary aggregate relaxation. Integer enclosure primitives from ks_path/history/certify.py."""
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial

def check(t):
    if not t: raise ArithmeticError("Failed inequality")
S=10**14
def cv(x):
    if isinstance(x,B):return x
    return B(x)
class B:
    def __init__(self,x,y=None):
        if y is None:y=x
        self.l=Q(x)*S//1
        self.u=-(-Q(y)*S//1)
        check(self.l<=self.u)
    @staticmethod
    def raw(l,u):
        v=object.__new__(B)
        v.l,v.u=l,u
        return v
    def __neg__(self):return B.raw(-self.u,-self.l)
    def __add__(self,o):
        o=cv(o)
        return B.raw(self.l+o.l,self.u+o.u)
    __radd__=__add__
    def __sub__(self,o):return self+(-cv(o))
    def __rsub__(self,o):return cv(o)+(-self)
    def __mul__(self,o):
        o=cv(o)
        v=(self.l*o.l,self.l*o.u,self.u*o.l,self.u*o.u)
        return B.raw(min(v)//S,-(-max(v)//S))
    __rmul__=__mul__
    def __truediv__(self,o):
        o=cv(o);check(o.l>0)
        return self*B.raw(S*S//o.u,-(-S*S//o.l))
    def subset(self,v):return v.l<=self.l<=self.u<=v.u
@lru_cache(None)
def ep(t):
    check(abs(t)<=5*S)
    v=B(1)
    for i in range(40,0,-1):v=1+B.raw(t,t)*v/i
    return B.raw(v.l-1,v.u+1)
def E(b):
    return B.raw(ep(b.l).l,ep(b.u).u)
check(Q(5**41,factorial(41))*Q(42,37)<Q(1,S))
check(Q('1.052591253397')**25 < Q('1.01')**25*Q(16,15)**16<Q('1.052591253399')**25)
D=B('.975');lam=B('.64');alpha=B('.36');beta=B('.99')
a=[B('.99'),B('1.052591253397','1.052591253399')]
w=[B('.125'),B('.875')]
from pathlib import Path
csv=Path(__file__).resolve().parent.parent/'ks_path/forecast/forecast.csv'
U={int(l):[B(Q(int(t),10**6)) for t in [b,g]] for l,r,b,g in (s.split(",") for s in csv.read_text().splitlines()[1:])}
V=[[30441808,4324611,-148811,16176,-2257,362,-53],[30660267,4333340,-149583,16281,-2272,368,-56]]
P=[[3087054644066,386563951979,-11670428918,1115816699,-136264736,19481080,-3110739],
   [3108986626376,387335945763,-11730416891,1123144523,-137307685,19648871,-3140133]]
from bisect import bisect_right
T=[[3086039386405,386476108944,-11665537651,1115200847,-136638177,19624045,-2806123],[3108067579326,387250267245,-11725861499,1122473200,-137471681,19862327,-2990069]]
d=[B('.035'),B('.037')]
L=[[B(Q(t,10**9)) for t in row] for row in [[61643,20461],[71877,21275]]]
z=[]
for v in [3661,4246]:
    lo,hi=3*S,4*S
    while hi-lo>1:
        t=(lo+hi)//2
        if ep(t).u<v*S//100:lo=t
        else:hi=t
    check(ep(hi+1000).l>v*S//100)
    z.append(B.raw(lo,hi+1000))
