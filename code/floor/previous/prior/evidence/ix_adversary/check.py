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
check(Q('1.052591')**25 < Q('1.01')**25*Q(16,15)**16<Q('1.052592')**25)
D=B('.975');lam=B('.64');alpha=B('.36');beta=B('.99')
a=[B('.99'),B('1.052591','1.052592')]
w=[B('.125'),B('.875')]
from pathlib import Path
csv=Path(__file__).resolve().parent/'forecast.csv'
U={int(l):[B(Q(int(t),10**6)) for t in [b,g]] for l,r,b,g in (s.split(",") for s in csv.read_text().splitlines()[1:])}
V=[[30441808,4324611,-148811,16176,-2257,362,-53],[30660267,4333340,-149583,16281,-2272,368,-56]]
P=[[3087054644066,386563951979,-11670428918,1115816699,-136264736,19481080,-3110739],
   [3108986626376,387335945763,-11730416891,1123144523,-137307685,19648871,-3140133]]
z=B('3.762')
d=[B('.035'),B('.038')]
p=[B('.005080'),B(0)]
r=B('-.000047','.000047')
L=B('.000100')
def growth(i,x,e):return d[i]*(z-x)-p[i]+e
def H(i,x,e):
    u=growth(i,x,e)
    y=x+u
    s=a[i]*E(-lam*x)
    h=1-(D+s)*E(-u)
    hx=(lam*s-d[i]*(D+s))*E(-u)
    he=1-h
    v=vx=ve=B(0)
    for j in range(2):
        t=a[j]*E(-lam*y)
        f=E(growth(j,y,e)+B('.00000074'))
        loss=L*E(-y)
        c=D+t-f-loss
        R=beta*(D+alpha*t)
        cy=-lam*t+d[j]*f+loss
        Ry=-beta*alpha*lam*t
        dR=(Ry-R*cy/c)/c
        prob=w[i==j]
        v+=prob*(R/c)
        vx+=prob*(1-d[i])*dR
        ve+=prob*(dR+R*f/(c*c))
    return h+B(1)/v,hx-vx/(v*v),he-ve/(v*v)
def poly(coeff,x):
    s=B(0)
    for c in reversed(coeff):s=s*x+c
    return s
m={}
def test(k,v):
    m[k]=min(m.get(k,v.l),v.l)
lo,hi=36154,37633
# Enclose both extremal fixed points
check((z-(p[0]-r)/d[0]).subset(B(Q(lo,10**4),Q(lo+30,10**4))))
check((z+r/d[1]).subset(B(Q(hi-30,10**4),Q(hi,10**4))))
for l in range(lo,hi,4):
    x=B(Q(l,10**4),Q(l+4,10**4))
    center=B(Q(l+2,10**4))
    k=E(x)
    check(k.subset(B('37.1','43.2')))
    for i in range(2):
        h,hx,he=H(i,x,r)
        h0,_,_=H(i,center,B(0))
        test(('harmonic',i),h0+hx*(x-center)+he*r)
        move=(E(growth(i,x,r))-1)*k
        C=k*(D-1+a[i]*E(-lam*x))-move
        check(C.subset(B('2','4')))
        test(('V',i),poly(V[i],(k-44)/10)/10**7-C)
        test(('P',i),poly(P[i],(k-45)/9)/10**12-C-B(['.000660','.000590'][i]))
        for n in range((k.l*50-1)//S,k.u*50//S+1):test(('U',i),U[n][i]-move)
print('Lower margins at scale',S,m)
check(min(m.values())>0)
a0=Q(7,8)
h=400
bad=2*a0**(h-1)*(h/(1-a0)+a0/(1-a0)**2)
check(bad<Q(1,10**18))
check(Q(94,128)<Q('.74'))
check(Q(7,128)<Q(234,1000)**2)
check(47*(Q(234,1000)+Q(2,10**9))<11)
for sg in [-1,1]:
    check((z-(p[0]-B(sg*Q(47,10**6)))/d[0]).u < Q('3.62')*S)
    check((z+B(sg*Q(47,10**6))/d[1]).l > Q('3.76')*S)
print('Passed.')
