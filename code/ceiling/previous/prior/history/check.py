"""Rational certificates for the three history estimates. Python 3.9+."""
from fractions import Fraction as F
from math import isqrt

def require(ok):
    if not ok:
        raise ArithmeticError("certificate check failed")

def root(x):
    """Lower and upper brackets for x^(1/25)."""
    s=10**13
    a,b=0,100*s
    u,v=x.numerator*s**25,x.denominator
    while a+1<b:
        m=(a+b)//2
        if v*m**25<=u: a=m
        else: b=m
    require(v*a**25<=u<v*b**25)
    return F(a,s),F(b,s)

def sqlo(x):
    a=isqrt(x.numerator*10**24//x.denominator)
    require(F(a,10**12)**2<=x<F(a+1,10**12)**2)
    return F(a,10**12)

def ceil(x):
    return -((-x)//1)

def ceilroot(x):
    a=isqrt(x.numerator//x.denominator)
    return a+(a*a<x)

def powup(x,n):
    """Repeated squaring rounded up to multiples of 10^-22."""
    S=10**22
    b=ceil(x*S)
    p=S
    while n:
        if n%2: p=(p*b+S-1)//S
        b=(b*b+S-1)//S
        n//=2
    return F(p,S)

B,G=0,1
beta=F('.99')
p=[[(F(3,5),F(2,45)),(F(1,4),F(1,60))],
   [(F(3,4),F(7,96)),(F(1,3),F(1,36))]]
m=[F('.10'),F('.04')]
def Q(i,j): return F(7 if i==j else 1,8)
gap=[F('.04940'),F('.03902')]
W=[F('2.557'),F('2.549')]
h=[1,F('1.000028')]
nu=F('.99999')
rmax=F('1.004')
Rmax=F('1.014')
Rmin=F('1.0038')
ymax=F('2.9')
Kmax=F('50.9')
Cmax=F('3.36')
vpoly=[[30441808,4324611,-148811,16176,-2257,362,-53],
       [30660267,4333340,-149583,16281,-2272,368,-56]]
def V(i,k): return sum(c*((k-44)/10)**n for n,c in enumerate(vpoly[i]))/10**7

def price(i,k):
    L=[1,F(16,15)][i]
    y0,y1=root([F('.99'),F('1.01')][i]**25*L**16*k**9)
    return (F('.975')+F('.36')*y0/k,F('.975')+F('.36')*y1/k,
            F(32,45)*y0/L,F(32,45)*y1/L,F('.975')*k+y0)

rows=range(2)
shape={}
for i in rows:
    S=0
    for j in rows:
        p0,p1=p[i][j]
        require(m[i]*p0+(1-m[i])*p1==m[j])
        kap=m[i]*(1-m[i])*(p0-p1)
        th=kap/(m[j]*(1-m[j]))
        require(0<th<=F(5,9))
        print('transition',i,j,'kappa',kap,'reversed difference',th)
        v0,v1=p0*(1-p0),p1*(1-p1)
        require(v0>=v1 and p0>p1)
        shape[i,j]=(m[i]*sqlo(v0)+(1-m[i])*sqlo(v1))**2
        d=gap[j]*F('.9968')
        x=(W[i]-gap[i])/99
        require(x>p1*(p0-p1)*d/(1-p0))
        S+=Q(i,j)/(x+(p0-p1)*d)
    require(1/S>gap[i])
    print('spread margin in 1e-9 units (down)',i,(1/S-gap[i])*10**9//1)
    r0,_,_,w1,_=price(i,Kmax)
    _,r1,w0,_,_=price(i,F(36))
    require(Rmin<r0<r1<Rmax and beta*r1<rmax)
    require(F('.64')*(r1-F('.975'))/r1<F('.025'))
    require(W[i]<w0<w1<ymax)
    print('R min slack, y max slack in 1e-9 units (down)',i,(r0-Rmin)*10**9//1,(ymax-w1)*10**9//1)

# Pathwise transmission of employment labels
kap=F('.01')/(1-beta**280)
I=kap*ymax*sum(Rmin**(-s) for s in range(280))
J=(kap-F('.01'))*Rmax
require(I<F('5.332') and J<F('.000647'))
require(I-min(W)<ymax)
r=F(5,9)*rmax
b0=F(5,9)*(ymax+J*Kmax)/(1-r)
require(b0<F('3.7'))
print('uniform W1 bound, millionths (up)',ceil(b0*10**6))
for n in (5,10,12,15,16,20,25):
    x=F('.09')*rmax*F('3.7')*r**n/F('36.23')
    print('job truncation',n,'quarters, log error in 1e-9 units (up)',ceil(x/(1-x)*10**9))

# Strict aggregate harmonic Euler
slack=[1,1]
rel=[[1,1],[1,1]]
A=0
c0=Cmax
c1=0
b0=0
s0=1
z0=0
for a in range(3600,5090):
    l,u=F(a,100),F(a+1,100)
    w=root((l/36)**9)[0]
    low=[]
    up=[]
    for j in rows:
        _,R,_,_,f=price(j,l)
        v=V(j,u)
        lower=f-[(F('1.32703')+F('.967818')*u)/(1-F('.004431')),
                 (F('1.46314')+F('.969074')*u)/(1-F('.003716'))][j]
        require(F('2.35')<lower<v<Cmax)
        c0=min(c0,lower)
        c1=max(c1,v)
        A=max(A,h[j]*beta*R*u/lower)
        b0=max(b0,v/(f-v))
        low.append(lower)
        up.append(v)
        if a>=3623:
            q=f-v
            require(q>36)
            rho=beta*price(G,q)[1]
            test=(q/u)**9-(F('.9968')*rho)**25
            require(test>0)
            s0=min(s0,test)
        for i in rows:
            d=gap[j]*w
            require(0<d<lower)
            ell=shape[i,j]*d**2/(v*(v+(2*m[j]-1)*d))
            rel[i][j]=min(rel[i][j],ell)
    z=price(G,l)[1]*up[B]/(price(B,u)[0]*low[G])
    z0=max(z,z0)
    require(z<F('1.13'))
require(A<18 and b0<F('.075'))
print('wage scaling ratio power test slack, 1e-9 (down)',s0*10**9//1)
print('C min, C max, normalized wealth max, C/q max, odds correction max in millionths (outward)',c0*10**6//1,*[ceil(x*10**6) for x in (c1,A,b0,z0)])
for i in rows:
    for j in rows:
        require(0<rel[i][j]<1)
        print('relative harmonic loss',i,j,'1e-12 (down)',rel[i][j]*10**12//1)
    for z in (0,F('1.13')*Q(i,G)/Q(i,B)):
        rat=(h[B]+h[G]*z)/(1/(1-rel[i][B])+z/(1-rel[i][G]))/h[i]
        slack[i]=min(slack[i],nu-rat)
    require(slack[i]>0)
    print('contraction slack',i,'1e-12 (down)',slack[i]*10**12//1)

# Wealth reset and finite policy approximation
require(sum(F(5**i, [1,1,2,6,24,120,720][i]) for i in range(7))>100)
for n in (100,1000,10000,100000,300000,500000,700000,1000000):
    pow1=powup(nu,n)
    e2=F('.075')**2*18*(1-nu)*pow1/(1-nu*pow1)
    print('wealth reset',n,'quarters, log RMS in 1e-9 units (up)',ceilroot(e2*10**18))
for M in (1500,1800,2000,2200):
    eps=5*powup(beta,M)*Cmax*(1+Rmax*beta/(1-rmax*beta))
    require(eps<F('36.23'))
    print('policy depth',M,'additional log error in 1e-9 units (up)',ceil(eps/(F('36.23')-eps)*10**9))
