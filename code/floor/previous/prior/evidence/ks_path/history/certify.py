"""Stationary forecast moments. Arithmetic uses only integers and rationals."""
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
X=B('3.58','4.80');Z=B('3.58','3.8')
G=B('.037','.039');L=B('.034','.036');P=B(0,'.005')
check(ep(X.l).u<36*S and ep(X.u).l>120*S)
eta=(Q(10,9)/Q('.3271'))
check(ep(B('1.222').u).u<eta*S<ep(B('1.223').l).l)
def test(x,z,p,g,b,coarse=False):
    u=g*(z-x)
    Y=x+u
    h=1-(D+a[1]*E(-lam*x))*E(-u)
    A=1-h
    hx=-(D+alpha*a[1]*E(-lam*x))*E(-u)
    d=[b,g];tau=[p,B(0)]
    for j in (0,1):
        sy=a[j]*E(-lam*Y)
        r=beta*(D+alpha*sy)
        f=E(d[j]*(z-Y)-tau[j])
        if coarse:check((f/r).subset(B(".94","1.02")))
        t=(D+sy-f)/r
        h=h+w[j]*t
        A=A+w[j]*((-lam*sy+d[j]*f)+t*beta*alpha*lam*sy)/r
    if coarse:
        check(A.subset(B('1.02','1.10')))
        return
    return h,hx+(1-g)*A
def concavity():
    sec=-(D+a[1]*E(-lam*X))*E(X-X)
    for j,d,tau in [(0,L,P),(1,G,B(0))]:
        sy=a[j]*E(-lam*X)
        r=beta*(D+alpha*sy)
        f=E(d*(Z-X)-tau)
        check((f/r).subset(B('.94','1.04')))
        t=(D+sy-f)/r
        sp=-lam*sy;rp=beta*alpha*sp
        tp=(sp+d*f-t*rp)/r
        spp=-lam*sp
        sec=sec+w[j]*(spp-d*d*f-2*tp*rp-t*beta*alpha*spp)/r
    check(sec.u<0)
    print("concavity upper, millionths", -(-sec.u//10**8))
concavity()
for i in range(358,480):
    x=B(Q(i,100),Q(i+1,100))
    for j in (358,365,372,379):test(x,B(Q(j,100),Q(j+7,100)),P,G,L,True)
check(Q('1.02')>Q('1.02')*(Q(7,8)+Q(1,8)*Q(36,37)))
check(Q('1.02')>Q(7,8)*Q('1.04'))
check((Q(7,16)*Q('.16')**2+Q(1,16)*(Q('1.1')**2+Q('1.04')**2))<Q('.394')**2)
print('MAE denominator 2.20, RMS denominator .788')
def verify(z,p,minimum,wide=True):
    maxh=-S
    for g,b in ([('.037','.036'),('.039','.034')] if wide else [('.038','.035')]):
        for k in range(3_580,4_800,2):
            x=B(Q(k,1000),Q(k+2,1000));y=B(Q(k+1,1000))
            inputs=[B(q) for q in [z,p,g,b]]
            t=test(y,*inputs)[0]+B('-.001','.001')*test(x,*inputs)[1]
            maxh=max(maxh,t.u)
    print(z,p,'wide' if wide else 'printed','negative residual in billionths',-maxh//10**5,'MAE and RMS ppm',minimum*10//22,minimum*1000//788,flush=True)
    check(maxh<=-minimum*10**8)
for args in [("3.725",".0025",369,False),("3.8",".0025",213,False),("3.725",".0025",330),("3.725",".004",143),("3.725",".0045",80),("3.74",".0045",44),("3.76",".004",60),("3.8",".0035",32)]:
    verify(*args)
