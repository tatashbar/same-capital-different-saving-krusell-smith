"""Alternate rational verification of good-state residual upper bounds."""
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial
def check(t):
    if not t:raise ArithmeticError()
S=10**13
N=29
check(Q(4**(N+1),factorial(N+1))/(1-Q(4,N+2))<Q(1,S))
fac=[factorial(N)//factorial(n) for n in range(N+1)]
@lru_cache(None)
def exp_lo(x):
    check(abs(x)<=4)
    a,b=x.numerator,x.denominator
    num=1
    bpow=1
    for n in range(N-1,-1,-1):
        bpow*=b
        num=num*a+fac[n]*bpow
    return Q(num*S//(bpow*factorial(N))-1,S)
def exp_hi(x):return exp_lo(x)+Q(3,S)
lo=Q('1.052591')
hi=Q('1.052592')
check(lo**25<Q('1.01')**25*Q(16,15)**16<hi**25)
d=Q('.975');lam=Q('.64');a=Q('.36');beta=Q('.99')
def upper(x,z,p,g,b):
    u=g*(z-x)
    y=x+u
    h=1-d*exp_lo(-u)-lo*exp_lo(-u-lam*x)
    for w,A,r,t in [(Q(1,8),beta,b,p),(Q(7,8),hi,g,0)]:
        s=A*exp_hi(-lam*y)
        f=exp_lo(r*(z-y)-t)
        h+=w*(d+s-f)/(beta*(d+a*s))
    return h
check(exp_hi(Q('.05'))<Q('1.052'))
check(hi*exp_hi(-lam*Q('3.58'))<Q('.107'))
check(exp_hi(Q('-.055'))>Q('.94'))
check(exp_lo(Q('-.055'))>Q('.94'))
check(exp_hi(Q('.01'))<Q('1.02'))
check(beta*d>Q('.965'))
check((d+Q('.107')-Q('.94'))/Q('.965')<Q('.15'))
check((lam*Q('.107')+Q('.04')*Q('1.02')+Q('.15')*a*lam*Q('.107'))/Q('.965')<Q('.13'))
h2=(Q('.04')**2*Q('1.02')+Q('.15')*a*lam**2*Q('.107')+2*Q('.13')*a*lam*Q('.107'))/Q('.965')+Q('1.052')*(d*Q('.04')**2+Q('.107')*lam**2)
check(h2<Q('.07'))
def run(z,p,n,printed=False):
    mx=max(upper(Q(i,200),Q(z),Q(p),Q(g),Q(b)) for i in range(716,961) for g,b in ([('.038','.035')] if printed else [('.037','.036'),('.039','.034')]))
    v=-mx-Q('.07')/(8*200**2)
    print(z,p,'printed' if printed else 'wide','negative residual billionths',v*10**9//1,flush=True)
    check(v>Q(n,10**6))
for args in [('3.725','.0025',369,True),('3.8','.0025',213,True),('3.725','.0025',330),('3.725','.004',143),('3.725','.0045',80),('3.74','.0045',44),('3.76','.004',60),('3.8','.0035',32)]:
    run(*args)
