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
p=[[3087054644066,386563951979,-11670428918,1115816699,-136264736,19481080,-3110739],
   [3108986626376,387335945763,-11730416891,1123144523,-137307685,19648871,-3140133]]
def c(i,k):
    X=(k-45)/9
    v,w=I(0),I(0)
    for a in p[i][::-1]:
        w=w*X+v
        v=v*X+I(100*a)
    return v,w/9
d,alpha,beta=map(cv,['.975','.36','.99'])
L=[[I(x*10**5) for x in row] for row in [[47390,13623],[61420,16912]]]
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

N=200
D=S//N
for z,h,sign in [(1,['.00066','.00059'],1),(0,['-.000005']*2,1),(0,['.000005']*2,-1)]:
 u=list(map(cv,h))
 for i in range(2):
    margin=S
    for a in range(36*S,53*S,D):
        val=check(i,I(a+D//2),u,z)[0]
        deriv=check(i,I(a,a+D),u,z)[1]
        margin=min(margin,(sign*(val+I(-D//2,D//2)*deriv)).l)
    print(z,i,'shift',h[i],'Euler margin, billionths',margin//10**5,flush=True)
    assert margin>0
for b,g,ppm in [(660,590,Q('11.81')),(655,585,Q('11.71'))]:
    assert Q(b*b+g*g,2)>(53*ppm)**2
    print('RMS log bound exceeds',ppm,'ppm')
assert Q(10004,10000)/Q('.992')<Q('1.009')
assert Q('1.009')*Q('.961')<1
