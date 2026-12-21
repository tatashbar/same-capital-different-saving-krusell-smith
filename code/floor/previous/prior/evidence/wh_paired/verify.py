if not __debug__: raise RuntimeError("Run with assertions enabled")
from fractions import Fraction as Q
from functools import lru_cache
S=10**14

class I:
    def __init__(self,a,b=None):
        self.l=a
        self.h=b if b is not None else a
        assert self.l<=self.h
    def __add__(self,x):x=cv(x);return I(self.l+x.l,self.h+x.h)
    __radd__=__add__
    def __neg__(self):return I(-self.h,-self.l)
    def __sub__(self,x):return self+(-cv(x))
    def __rsub__(self,x):return cv(x)+(-self)
    def __mul__(self,x):
        x=cv(x);u=(self.l*x.l,self.h*x.l,self.l*x.h,self.h*x.h)
        return I(min(u)//S,-(-max(u)//S))
    __rmul__=__mul__
    def __truediv__(self,x):
        x=cv(x);assert x.l>0
        return self*I(S*S//x.h,-(-S*S//x.l))
    def __rtruediv__(self,x):return cv(x)/self

@lru_cache(None)
def scalar(x):
    if isinstance(x,int):return I(x*S)
    v=Q(x)*S
    return I(v//1,-(-v//1))
def cv(x):
    if isinstance(x,I):return x
    return scalar(x)

@lru_cache(60000)
def output(i,k):
    z=(99,101)[i]
    n=k**9*S**16*z**25*(1,16**16)[i]
    d=100**25*(1,15**16)[i]
    a,b=0,10*S
    while a+1<b:
        m=(a+b)//2
        if m**25*d<=n:a=m
        else:b=m
    assert a**25*d<=n<(a+1)**25*d
    return a
def y(i,k):return I(output(i,k.l),output(i,k.h)+1)
def c(i,k):
    X=(k-45)/9
    v,w=I(0),I(0)
    for a in p[i][::-1]:
        w=w*X+v
        v=v*X+I(100*a)
    return v,w/9
d,alpha,beta=map(cv,['.975','.36','.99'])
P=[[cv(Q(7 if i==j else 1,8)) for j in range(2)] for i in range(2)]
def check(i,k,u,lost):
    C,g=c(i,k)
    assert g.l>=39*S//1000
    C=C-u[i]
    Y=y(i,k)
    v=d*k+Y-C
    dv=d+alpha*Y/k-g
    assert 36*S<=v.l and v.h<=53*S
    A=B=I(0)
    pool=[]
    for j in range(2):
        y1=y(j,v)
        f,w=c(j,v)
        f=f-u[j]-(L[i][j] if lost else 0)
        r=beta*(d+alpha*y1/v)
        assert r.l>=992*S//1000
        pool.append(f)
        dr=beta*alpha*(alpha-1)*y1/v/v
        A=A+P[i][j]*r/f
        B=B+P[i][j]*(dr-r*w/f)/f
    assert max(x.h for x in pool)*100<=min(x.l for x in pool)*102
    return C-1/A,g+B*dv/A/A

import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import ix_paired.chain as ch

p=[[3086111466447,386482329695,-11665871918,1115235983,-136642784,19624629,-2806137],
   [3108132556931,387256330314,-11726176096,1122505463,-137475873,19862880,-2990077]]
from spread import validate
losses=validate()
L=[[I(x*10**5) for x in row] for row in losses]
def certify():
 N=200
 D=S//N
 for i in range(2):
    margin=S
    for a in range(36*S,53*S,D):
        val=check(i,I(a+D//2),[0,0],1)[0]
        deriv=check(i,I(a,a+D),[0,0],1)[1]
        margin=min(margin,(val+I(-D//2,D//2)*deriv).l)
    print('Regime',i,'Euler margin, billionths',margin//10**5,flush=True)
    assert margin>0
    row=p[i]
    a0,a1=[Q(t,ch.D) for t in row[:2]]
    c0=sum(abs(t) for t in row[1:])/Q(ch.D)
    c1=sum(j*abs(t) for j,t in enumerate(row) if j>=2)/Q(9*ch.D)
    c2=sum(j*(j-1)*abs(t) for j,t in enumerate(row))/Q(81*ch.D)
    assert 2<a0-c0 and a0+c0<4 and Q('.039')<a1/9-c1 and a1/9+c1<Q('.048') and c2<Q('.0005')
 assert Q(10004,10000)/Q('.992')<Q('1.009')
 assert Q('1.009')*Q('.961')<1
def setup(T=300):
 ch.GRID=500000
 ch.C=ch.GRID//1000
 ch.V=ch.D//ch.GRID
 ch.offset=ch.L*ch.C
 ch.count=(ch.H-ch.L)*ch.C+1
 assert ch.C*1000==ch.GRID and ch.V*ch.GRID==ch.D and ch.V%1000==0
 ch.P=p
 ch.U=[0,0]
 ch.F=[ch.floor_table(i) for i in range(2)]
 ch.M=ch.histogram(T,ch.F)
 ch.DEN=2*8**T
 x=sum((ch.offset+j)*a for h in ch.M for j,a in enumerate(h))
 mu=Q(x,ch.GRID*ch.DEN)
 print('Mean log stock floor, units of 1e-9',mu*10**9//1)
 assert mu>Q('3.670853176')
if __name__=='__main__':
 certify()
 setup()
 for i,dl,dh,z,min1,min2 in [
    (1,37,39,374047,22,2512),
    (1,37,38,374150,27,2508),
    (1,37,37,374284,33,2519),
    (0,34,36,358924,33,2508),
    (0,35,36,359172,27,2506),
    (0,36,36,359438,22,2506)]:
    mae,mse=ch.score(i,dl,dh,z*10**7)
    print(i,dl,dh,z,mae,mse)
    assert mae>=min1 and mse>=min2
