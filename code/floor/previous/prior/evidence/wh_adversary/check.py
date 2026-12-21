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
z=B('3.768')
d=[B('.034'),B('.037')]
p=[B('.005058'),B(0)]
r=B('-.000047','.000047')
L=B('.000100')
def growth(i,x,e):return d[i]*(z-x)-p[i]+e
def H(i,x,e,ar=False):
    u=growth(i,x,e)
    y=x+u
    s=a[i]*E(-lam*x)
    h=1-(D+s)*E(-u)
    hx=(lam*s-d[i]*(D+s))*E(-u)
    he=1-h
    v=vx=ve=B(0)
    for j in range(2):
        t=a[j]*E(-lam*y)
        f=E(growth(j,y,e)+B('-.00000074' if ar else '.00000074'))
        loss=(B(0) if ar else L)*E(-y)
        c=D+t-f-loss
        R=beta*(D+alpha*t)
        cy=-lam*t+d[j]*f+loss
        Ry=-beta*alpha*lam*t
        dR=(Ry-R*cy/c)/c
        prob=w[i==j]
        if ar:
            v+=prob*(c/R)
            dx=(cy-c*Ry/R)/R
            vx+=prob*dx*(1-d[i])
            ve+=prob*(dx-f/R)
            continue
        v+=prob*(R/c)
        vx+=prob*(1-d[i])*dR
        ve+=prob*(dR+R*f/(c*c))
    if ar:return h+v,hx+vx,he+ve
    return h+B(1)/v,hx-vx/(v*v),he-ve/(v*v)
def poly(coeff,x):
    s=B(0)
    for c in reversed(coeff):s=s*x+c
    return s
m={}
def test(k,v):
    m[k]=min(m.get(k,v.l),v.l)
lo,hi=36177,37694
# Enclose both extremal fixed points
check((z-(p[0]-r)/d[0]).subset(B(Q(lo,10**4),Q(lo+30,10**4))))
check((z+r/d[1]).subset(B(Q(hi-30,10**4),Q(hi,10**4))))
for l in range(lo,hi,4):
    x=B(Q(l,10**4),Q(l+4,10**4))
    center=B(Q(l+2,10**4))
    k=E(x)
    check(k.subset(B('37.2','43.4')))
    T=[]; W=[]
    for i in range(2):
        h,hx,he=H(i,x,r)
        h0,_,_=H(i,center,B(0))
        test(('harmonic',i),h0+hx*(x-center)+he*r)
        h,hx,he=H(i,x,r,True)
        h0,_,_=H(i,center,B(0),True)
        test(('arithmetic',i),B('.0039')-E(x+growth(i,x,r))*(h0+hx*(x-center)+he*r))
        move=(E(growth(i,x,r))-1)*k
        C=k*(D-1+a[i]*E(-lam*x))-move
        R=D+alpha*a[i]*E(-lam*x)
        F=k*(D+a[i]*E(-lam*x))
        y=B('.64')*a[i]*E(alpha*x)/B(['.90','.96'][i])
        A=C-B('.04')*F
        check(R.subset(B('1.00625','1.013')))
        check(y.subset(B('2.58','2.74')))
        A=A/B('.9998','1')
        check(A.subset(B('1.10','1.16')))
        T.append(A/(beta*R))
        W.append(B('.04')*y/(beta*R))
        check(T[i].l>=B('1.10').l)
        check(W[i].u<=B('.111').u)
        check((T[i]+W[i]+B('.04')*B('2.75')/beta).u<=B('1.40').u)
        check(C.subset(B('2','4')))
        test(('V',i),poly(V[i],(k-44)/10)/10**7-C)
        test(('P',i),poly(P[i],(k-45)/9)/10**12-C-B(['.000660','.000590'][i]))
        for n in range((k.l*50-1)//S,k.u*50//S+1):test(('U',i),U[n][i]-move)
    check((T[1]-T[0]).subset(B('-.022','.022')))
    check((W[1]-W[0]).subset(B('-.001','.001')))
print('Lower margins at scale',S,m)
check(min(m.values())>0)

check(Q(372,10)*m[('harmonic',0)]/S>Q('.00079'))
check(Q(372,10)*m[('harmonic',1)]/S>Q('.00061'))
import numpy as n
from fractions import Fraction as F
S=10**13
grid=n.arange(1,701)
# lower saving = .966 a + 2.42 e -1.16, grid .05
idx=[n.maximum((1000*grid-48400*e+23200+965)//966-1,-1) for e in (0,1)]
idx=[n.where(a>=len(grid),len(grid),a) for a in idx]
p=[[(3,5,2,45),(5,8,5,64)],[(3,10,1,90),(1,3,1,36)]]
def iterate(v):
 T=n.zeros_like(v)
 for i in range(2):
   U,V=[n.r_[v[i,e],S,0][idx[e]] for e in range(2)]
   for j in range(2):
     a,b,c,d=p[i][j]
     T[j,0]=n.maximum(T[j,0],(a*U+(b-a)*V+b-1)//b)
     T[j,1]=n.maximum(T[j,1],(c*U+(d-c)*V+d-1)//d)
 return T
v=n.zeros((2,2,len(grid)),dtype='int64')
for step in range(1200):
 w=iterate(v)
 if n.array_equal(w,v):break
 v=w
u=F('0.111');d=F('0.023')
for i in (0,1):
  total=0
  for e in (0,1):
    wt=[F('.1'),F('.04')][i]; wt=wt if e==0 else 1-wt
    x=[[F(3,5),F(2,45)],[F(3,4),F(7,96)]][i][e]
    y=[[F(1,4),F(1,60)],[F(1,3),F(1,36)]][i][e]
    t=F(7 if i==0 else 1,8)
    v1=(t*x*(1-x)+(1-t)*y*(1-y))*u**2+t*(1-t)*((x-y)*u+d)**2
    C=n.r_[v[i,e],S,0][idx[e]]
    z=F(0)
    for k,m in enumerate(n.diff(n.r_[0,C,S])):
       z+=F(int(m),S)*(F('1.4') if k<55 else v1/(F('1.10')+F(k,500)))
    total+=wt*z
    print('tail units',step,i,e,int(v[i,e,54]),int(C[54]))
  print('loss bound in billionths, rounded up',-(-total*10**9//1))
  check(total<F(['.00075','.00055'][i]))
  check(wt>0)
check(n.all(v>=0) and n.all(v<=S) and n.all(n.diff(v,axis=2)>=0))
check(n.all(iterate(v)<=v))
check(int(v[0,0,54])<=S//500 and int(v[1,0,54])<=S//500)
print('CDF and integrated harmonic bounds passed')
check(F('.96')*F('1.00625')>=F('.966'))
check(F('.96')*F('2.58')-F('.055')>=F('2.42'))
check(F('.96')*(110*F('1.013')+F('2.74'))<110)
check((F('.55')+F('.04')*F('2.58'))/(F('.99')*F('1.013'))>F('.65'))
check((F('1.16')+F('.055')+F('.04')*F('2.74'))/(F('.99')*F('1.00625'))<F('1.34'))
for i,row in enumerate(p):
  for j,(a,b,c,d) in enumerate(row):
    mu=[F('.10'),F('.04')]
    x=mu[j]*F(a,b)/mu[i]; y=(mu[j]-mu[i]*x)/(1-mu[i])
    check((1-x)*mu[i]/(1-mu[j])==F(c,d))
    check(mu[i]*x*(1-x)+(1-mu[i])*y*(1-y)>F('.033'))
    check(x*(1-x)>y*(1-y))
check(F('.033')*F('.65')**2/(F('1.34')+F('.041')*F('43.4'))>F('.0039'))
print('Equality endpoint passed')
from fractions import Fraction as Q
def need(x):
    if not x:raise ArithmeticError
r=Q(47,10**6)
z=Q('3.768')
p=Q('.005058')
b,g=Q('.034'),Q('.037')
lo,hi=z-(p+r)/b,z+r/g
need(Q('3.6177')<lo<hi<Q('3.7694') and hi-lo<Q('.153'))
a=Q(7,8)
need(2*a**399*(8*400+56)+a**399<Q(1,10**18))
need(2*r/128<Q('.00000074'))
need(400+3*1400+2<5000 and 127+1000<1400)
u=Q('.153')*Q('.966')**1000
need(u<Q(1,10**15))
need(Q('.034')*r/g-2*u>Q('.000042'))
l,h=Q('3.64'),Q('3.74')
for sg in [-1,1]:
    B=z-(p-sg*r)/b
    G=z+sg*r/g
    need(B<l<h<G)
    need(h+b*(B-h)>l+g*(G-l))
    need(G-Q('.153')*(1-g)**400>h)
k=(1+3*b)/(1+3*g)
need(Q('3.670623')<z-(p+2*r)/(b+k*g) and z-(p-2*r)/(b+k*g)<Q('3.71741'))
print('Rare perturbation, time windows, collision interval and mean passed')
