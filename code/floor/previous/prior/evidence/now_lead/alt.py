"""Second check: interval Taylor coefficients, integer-scaled row sums."""
from fractions import Fraction as F
from math import factorial
from functools import lru_cache
from pathlib import Path
S=10**19
def test(b):
    if not b:raise ArithmeticError
class I:
    def __init__(self,l,h=None):
        self.a=l;self.b=l if h is None else h
        test(self.a<=self.b)
    def __add__(x,y):return I(x.a+y.a,x.b+y.b)
    def __neg__(x):return I(-x.b,-x.a)
    def __sub__(x,y):return x+(-y)
    def __mul__(x,y):
        t=[u*v for u in (x.a,x.b) for v in (y.a,y.b)]
        return I(min(t)//S,-(-max(t)//S))
    def inv(x):
        test(x.a>0)
        return I(S*S//x.b,-(-S*S//x.a))
    def mag(x):return max(abs(x.a),abs(x.b))
def rat(x):
    y=F(x)*S
    return I(y//1,-(-y//1))
test(F(2,factorial(27))<F(1,S))
@lru_cache(None)
def es(p):
    test(abs(p)<6*S)
    x=I(p)*rat('.125')
    t=a=I(S)
    for n in range(1,27):
        a=a*x*rat(F(1,n))
        t=t+a
    t=t+I(-1,1)
    for _ in range(3):t=t*t
    return t
def logstock(n):
    l,h=3*S,4*S
    while h-l>1:
        k=(h+l)//2
        if es(k).b<n*S//100:l=k
        else:h=k
    test(es(l).b<n*S//100<es(h+10000).a)
    return I(l,h+10000)
Z=[logstock(3661),logstock(4246)]
gap=Z[1]-Z[0]
test(gap.b<149*S//1000)
one=I(S);zero=I(0);half=rat('.5')
class J:
    def __init__(self,x,y=zero,z=zero):self.x=x;self.y=y;self.z=z
    def __add__(u,v):return J(u.x+v.x,u.y+v.y,u.z+v.z)
    def __neg__(u):return J(-u.x,-u.y,-u.z)
    def __sub__(u,v):return u+(-v)
    def __mul__(u,v):return J(u.x*v.x,u.x*v.y+u.y*v.x,u.x*v.z+u.y*v.y+u.z*v.x)
    def inv(u):
        a=u.x.inv();b=-a*u.y*a
        return J(a,b,-a*(u.z*a+u.y*b))
    def exp(u):
        a=I(es(u.x.a).a,es(u.x.b).b)
        return J(a,a*u.y,a*(u.z+half*u.y*u.y))
prod=F('1.01')**25*F(16,15)**16
test(F('1.052591253397')**25<prod<F('1.052591253398')**25)
A=[J(rat('.99')),J(I(1052591253397*10**7,1052591253398*10**7))]
D=J(rat('.975'));beta=J(rat('.99'))
d=[J(rat(s)) for s in ['.035','.037']]
def shock(i,j):
    return (one+rat(['.0055','.0075'][i])*rat(F(1+6*i-8*j,8)))
L=[[59872212,20053678],[69807530,20850753]]
low=[[57469572,19129719],[67000266,19889494]]
cuts=[[79,18],[157,27]]
def q(i,x):return A[i]*(x*J(rat('-.64'))).exp()
def disc(i,x):return (beta*(D+J(rat('.36'))*q(i,x))).inv()
def step(i,x):return d[i]*(J(Z[i])-x)
def child(i,y):
    ans=J(zero)
    for j in range(2):
        f=shock(i,j)
        ans=ans+J(rat(F(7 if i==j else 1,8))*f*f)*disc(j,y)*(D+q(j,y)-step(j,y).exp()-J(rat(F(L[i][j],10**12)))*(-y).exp())
    return ans
def info(i,xi):
    x=J(xi,one);u=step(i,x)
    front=(D+q(i,x))*(-u).exp()
    y=x+u
    a=child(i,J(y.x,one))
    c=front-J(one)-child(i,y)
    w=step(i,x).exp()*disc(i,x)
    da=front.y+(one+one)*a.z*y.y
    test(c.z.a>0 and da.mag()<=S//50 and w.y.mag()<=3*S//100)
    return c.x,c.y,front.x+a.y,w.x
for i in (0,1):
    for n in range(7160,7880):
        x=I(n*S//2000,(n+1)*S//2000)
        info(i,x)
        test(child(i,J(x,one)).z.b*2<es(-36*S//100).a*975//1000)
print('curvature and derivative checks passed')
R=[info(i,Z[0]+gap*rat(F(k,360))) for i in range(2) for k in range(361)]
data=[tuple(map(int,w.split())) for w in Path('dynamic.txt').read_text().splitlines()]
test(len(data)==722*241)
def edges(n):
    j,t=divmod(n,361)
    y=(t*965 if j==0 else 360000-(360-t)*963)
    a=y//1000
    for k in [j,1-j]:
        for h in {a,(y+999)//1000}:
            yield 361*k+h,(1000-abs(1000*h-y))*(7 if k==j else 1),1000*h-y
N=len(data)
trans=[list(edges(n)) for n in range(722)]
P=[]
for t,(h,e,v) in enumerate(data):
    test(0<=h<=240)
    P.append(sum(q*data[241*r+h][1] for r,q,u in trans[t//241])*125000)
minimum=10**35;error=0
for t,(h,e,v) in enumerate(data):
    n=t//241;i=n//361
    b,g=R[n][:2]
    error=max(error,(I(e*10**9)-rat(F(965-2*i,1000))*I(P[t])-g*rat(F(h,2))).mag())
    val=b.a*500000*h*8000
    for r,p,dk in trans[n]:
        j=r//361;idx=r*241+h
        c,l,u=data[idx]
        a,w=R[r][2:]
        amp=shock(i,j)
        test((amp*amp).b<=1016*S//1000)
        B=(a*I(c*S//2)-amp*amp*w*I(h*S//2)-I(P[idx])).mag()
        z=cuts[i][j]
        fine=29*(L[i][j]-low[i][j])*max(0,z*h-1000*c)*10**10
        noise=dk*l*(gap.b if dk*l>=0 else gap.a)
        val+=p*((u-v)*10**13+(-fine)//(2*z)+(-noise)//3600000000+(-B*B)//(2*S))
    minimum=min(minimum,val)
G=F(minimum,8000*S);eps=F(error,S)
test(360*2*26*8>149000 and 965**2+260**2<10**6)
test(F('1.016')<F('.029')*F('36.23')*F('.992'))
r=F('3.48')
slack=G-r*r/2-r*F('.0009')*120*F('.05048')-900*eps
print('scaled 10^12', G*10**12//1, -(-eps*10**12//1),slack*10**12//1)
test(slack>F('.004'))

