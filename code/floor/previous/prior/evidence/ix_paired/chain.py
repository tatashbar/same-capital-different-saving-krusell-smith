"""Exact stochastic lower bounds for the stationary forecasting error.
Uses the support and q floor of ks_path/poly/polynomial.md unchanged."""
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial
def check(t):
    if not t: raise ArithmeticError()
S=10**14
N=38
check(Q(5**(N+1),factorial(N+1))/(1-Q(5,N+2))<Q(1,S))
fac=[factorial(N)//factorial(n) for n in range(N+1)]
@lru_cache(None)
def exp_lo(x):
    check(abs(x)<=5)
    a,b=x.numerator,x.denominator
    num=1
    bpow=1
    for n in range(N-1,-1,-1):
        bpow*=b
        num=num*a+fac[n]*bpow
    return Q(num*S//(bpow*factorial(N))-1,S)
def exp_hi(x):return exp_lo(x)+Q(3,S)

A=Q('.99'),Q('1.052591253397')
check(A[1]**25<Q('1.01')**25*Q(16,15)**16)
P=[[3087054644066,386563951979,-11670428918,1115816699,-136264736,19481080,-3110739],
   [3108986626376,387335945763,-11730416891,1123144523,-137307685,19648871,-3140133]]
U=[Q('.000660'),Q('.000590')]
D=10**12
def knot(i,x):
    k=exp_lo(x)
    poly=sum(c*((k-45)/9)**j for j,c in enumerate(P[i]))/D
    q=Q('.975')*k+A[i]*exp_lo(Q('.36')*x)-poly+U[i]
    l=3*D
    r=5*D
    while r-l>1:
        m=(l+r)//2
        if exp_hi(Q(m,D))<=q:l=m
        else:r=m
    check(exp_hi(Q(l,D))<=q)
    return l

L,H=3589,3971
check(36<exp_lo(Q(L,1000))<exp_hi(Q(L,1000))<Q('36.23'))
check(53<exp_lo(Q(H,1000))<exp_hi(Q(H,1000))<54)
for row in P:
    a0,a1=[Q(t,D) for t in row[:2]]
    c0=sum(abs(t) for t in row[1:])/Q(D)
    c1=sum(j*abs(t) for j,t in enumerate(row) if j>=2)/Q(9*D)
    c2=sum(j*(j-1)*abs(t) for j,t in enumerate(row))/Q(81*D)
    check(2<a0-c0 and a0+c0<4)
    check(Q('.039')<a1/9-c1 and a1/9+c1<Q('.048'))
    check(c2<Q('.0005'))
check(A[1]*exp_hi(-Q('.64')*Q(L,1000))<Q('.11'))
check(Q('.975')-Q(4,36)>Q('.86') and Q('.975')+Q('.11')<Q('1.09'))
check(Q('.975')-Q('.048')>Q('.92') and Q('.975')+Q('.36')*Q('.11')-Q('.039')<1)
check(Q('.92')/Q('1.09')>Q('.84') and 1/Q('.86')<Q('1.17'))
check(Q('1.17')*Q('.17')+(Q('.36')*Q('.64')*Q('.11')+54*Q('.0005'))/Q('.86')<Q('.27'))

GRID=200000
C=GRID//1000
V=D//GRID
check(C*1000==GRID and V*GRID==D and V%1000==0)
offset=L*C
count=(H-L)*C+1
def floor_table(i):
    knots=[knot(i,Q(n,1000)) for n in range(L,H+1)]
    check(all(a<b for a,b in zip(knots,knots[1:])))
    loss=D*27//(100*8*1000**2)
    check(loss*100*8*1000**2==27*D)
    return [(a*(C-j)+b*j)//C-loss for a,b in zip(knots,knots[1:]) for j in range(C)]+[knots[-1]-loss]

def histogram(T,F):
    nxt=[[max(0,a//V-offset) for a in f] for f in F]
    check(max(max(row) for row in nxt)<count)
    masses=[[1],[1]]
    for n in range(T):
        R=1+max(nxt[i][len(masses[i])-1] for i in (0,1))
        b=[0]*R
        g=[0]*R
        for m,h,target in zip(masses,nxt,[b,g]):
            for a,t in zip(m,h):
                target[t]+=a
        masses=[[7*a+c for a,c in zip(b,g)],[a+7*c for a,c in zip(b,g)]]
    check(all(sum(row)==8**T for row in masses))
    return masses

def score(i,dl,dh,z):
    # z in units of D, dl,dh in thousandths
    check(z%1000==0 and dl<=dh)
    rmin=D
    n1=n2=0
    mass=M[i]
    for n in range(count-1,-1,-1):
        x=(offset+n)*V
        r=F[i][n]-x-(dh if z>=x else dl)*((z-x)//1000)
        rmin=min(rmin,r)
        if n<len(mass) and rmin>0:
            n1+=mass[n]*rmin
            n2+=mass[n]*rmin**2
    return n1//(DEN*(D//10**6)),n2//(DEN*(D//10**6)**2)

if __name__=='__main__':
    T=225
    F=[floor_table(i) for i in range(2)]
    M=histogram(T,F)
    DEN=2*8**T
    print('Regime, gap slopes in thousandths, fixed log stock, lower MAE (ppm), lower MSE (ppm squared)')

    for i,dl,dh,s in [
            (1,37,39,'3.725'),(1,37,39,'3.740'),(1,37,39,'3.74031'),
            (1,37,38,'3.74134'),(1,37,37,'3.74269'),
            (0,34,36,'3.58906'),(0,35,36,'3.59154'),(0,36,36,'3.59419')]:
        z=Q(s)*D
        check(z.denominator==1)
        m,r=score(i,dl,dh,int(z))
        check(m>=20 and r>=2500)
        print('BG'[i],dl,dh,s,m,r)
