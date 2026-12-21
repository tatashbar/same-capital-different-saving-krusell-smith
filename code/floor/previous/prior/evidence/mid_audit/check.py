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
off=[list(map(int,l.split())) for l in Path(__file__).with_name('offsets.txt').read_text().splitlines()]
low=3598*S//1000;hi=3752*S//1000; step=S//500
r=B('0','.000086');extra=B('.00000009')
def adjust(i,x):
    check(low<=x.l<=x.u<=hi)
    l=(x.l-low)//step
    h=min(76,(x.u-low)//step)
    l=min(76,l)
    vals=[]
    for j in range(l,h+1):
         q=low+j*step
         slope=(off[i][j+1]-off[i][j])*S//2000000
         f=B.raw(slope,slope)
         y=B.raw(max(x.l,q)-q,min(x.u,q+step)-q)
         vals.append((B(Q(off[i][j],10**9))+f*y,slope))
    return B.raw(min(t.l for t,_ in vals),max(t.u for t,_ in vals)),B.raw(min(t for _,t in vals),max(t for _,t in vals))
def growth(i,x,b):
    u,w=adjust(i,x)
    return d[i]*(z[i]-x)+u+b,w-d[i]
def H(i,x,b):
    u,ux=growth(i,x,b)
    yl=x.l+growth(i,B.raw(x.l,x.l),b)[0].l
    yh=x.u+growth(i,B.raw(x.u,x.u),b)[0].u
    y=B.raw(yl,yh)
    s=a[i]*E(-lam*x)
    h=1-(D+s)*E(-u)
    hx=(lam*s+ux*(D+s))*E(-u)
    he=1-h
    v=vx=ve=B(0)
    for j in range(2):
        t=a[j]*E(-lam*y)
        u2,u2y=growth(j,y,b+extra)
        f=E(u2)
        loss=L[i][j]*E(-y)
        c=D+t-f-loss
        R=beta*(D+alpha*t)
        cy=-lam*t-u2y*f+loss
        Ry=-beta*alpha*lam*t
        dR=(Ry-R*cy/c)/c
        prob=w[i==j]
        v+=prob*(R/c)
        vx+=prob*(1+ux)*dR
        ve+=prob*(dR+R*f/(c*c))
    return h+B(1)/v,hx-vx/(v*v),he-ve/(v*v)
def poly(coeff,x):
    s=B(0)
    for c in reversed(coeff):s=s*x+c
    return s
m={}
def test(k,v):
    m[k]=min(m.get(k,v.l),v.l)
for i in (0,1):
    check(max(map(abs,off[i]))<=46138 and len(off[i])==78)
    check(max(abs(k-l) for k,l in zip(off[i],off[i][1:]))<7000)
    check(growth(i,B.raw(low,low),r)[0].l>0 and growth(i,B.raw(hi,hi),r)[0].u<0)
for t in range(35980,37520,2):
    x=B(Q(t,10000),Q(t+2,10000))
    m0=B(Q(t+1,10000))
    k=E(x)
    for i in range(2):
        hf,dx,db=H(i,x,r)
        hm=H(i,m0,B(0))[0]
        test(('harmonic',i),hm+dx*(x-m0))
        test(('db',i),db)
        move=(E(growth(i,x,r)[0])-1)*k
        C=k*(D-1+a[i]*E(-lam*x))-move
        F=k*(D+a[i]*E(-lam*x));M=B([".9",".96"][i])
        Y=B(".64")*a[i]*E(alpha*x)/M
        R=D+alpha*a[i]*E(-lam*x)
        check(R.subset(B("1","1.014")) and Y.subset(B("2.55","2.76")))
        check((B(".04")+(C-B(".04")*F)/(Y*B.raw(M.l,S))).subset(B(".46",[".54",".513"][i])))
        test(('transfer',i),poly(T[i],(k-45)/9)/10**12-C)
        test(('V',i),poly(V[i],(k-44)/10)/10**7-C)
        for n in range((k.l*50-1)//S,k.u*50//S+1):test(('U',i),U[n][i]-move)
print('Margins at scale',S,m)
check(min(m.values())>0)
check(Q('.96')*(Q('1.014')*110+Q('2.76'))<110)
check(Q('.487')/Q('.513')-Q('.99')*(Q(3,32)+Q(7,24))/Q('.46')-Q('1.004')*Q('.01')>Q('.10'))
x0=B('3.64');x1=B('3.71')
check(growth(0,x0,r)[0].u<0 and growth(1,x1,r)[0].l>0)
check((x1+growth(0,x1,r)[0]).l>(x0+growth(1,x0,r)[0]).u)
check(400*Q(growth(1,x1,r)[0].l,S)>Q('.07'))
check(Q(86,1024)<Q('.09'))
check(2*Q(7,8)**399*(8*400+56)<Q(1,10**18))
check(46138+86000*Q(1,10**9)<47000)
print('Siblings and asset test passed')
