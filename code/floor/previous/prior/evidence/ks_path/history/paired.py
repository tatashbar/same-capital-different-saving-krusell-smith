"""Two-regime residuals under a common upper bound on the good fixed log stock."""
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
lo=Q('1.052591')
hi=Q('1.052592')
check(lo**25<Q('1.01')**25*Q(16,15)**16<hi**25)
d=Q('.975');lam=Q('.64');a=Q('.36');beta=Q('.99')
Z=Q('3.725')
def upper(x,p,g,b,i):
    u=[b*(Z-x)-p,g*(Z-x)][i]
    y=x+u
    h=1-d*exp_lo(-u)-[beta,lo][i]*exp_lo(-u-lam*x)
    for j,(A,r,t) in enumerate([(beta,b,p),(hi,g,0)]):
        w=Q(7 if i==j else 1,8)
        s=A*exp_hi(-lam*y)
        f=exp_lo(r*(Z-y)-t)
        h+=w*(d+s-f)/(beta*(d+a*s))
    return h
def check_derivative():
    check(exp_hi(Q('3.58'))<36 and exp_lo(Q('4.8'))>120)
    check(hi*exp_hi(-lam*Q('3.57'))<Q('.108'))
    check(exp_hi(Q('.007'))<Q('1.01') and exp_lo(Q('-.05'))>Q('.95'))
    check(exp_hi(Q('.05'))<Q('1.052'))
    check(beta*d>Q('.965'))
    s=Q('.108'); w=Q('1.05')
    check(Q('1.01')/Q('.965')<w)
    check((d+s-Q('.95'))/Q('.965')<Q('.15'))
    rp=lam*beta*a*s
    check(rp<Q('.025'))
    check((lam*s+Q('.04')*Q('1.01')+Q('.15')*rp)/Q('.965')<Q('.125'))
    check((lam**2*s+Q('.04')**2*Q('1.01')+Q('.15')*lam*rp+2*Q('.125')*rp)/Q('.965')<Q('.057'))
    check((d+s)*Q('1.052')+Q('.057')<Q('1.2'))
    check((d*Q('.04')**2+s*lam**2)*Q('1.052')+Q('.057')<Q('.11'))
    check(w*(Q('.04')+rp/Q('.965'))<Q('.07'))
    check(Q('1.2')*Q('1.1')**2+2*(w+Q('1.1')*Q('.07'))*Q('1.1')+w*Q('1.1')**2<Q('5.3'))
    check(w*Q('1.1')**2<Q('1.3'))
    check(Q('1.2')+Q('.14')+w<Q('2.4'))
    extremes=[Q(5),-Q(5),Q(5),-Q(5)]
    for n in range(358,480):
        l,t=Q(n,100),Q(n+1,100)
        for i in (0,1):
            vals=[r*(Z-x)-p for r in ([Q('.034'),Q('.036')] if i==0 else [Q('.037'),Q('.039')]) for x in [l,t] for p in ([Q('.0045'),Q('.0065')] if i==0 else [0])]
            L,H=l+min(vals),t+max(vals)
            Al=(d+[beta,lo][i]*exp_lo(-lam*t))*exp_lo(-max(vals))
            Ah=(d+[beta,hi][i]*exp_hi(-lam*l))*exp_hi(-min(vals))
            for j in (0,1):
                def tr(K,T):
                    sl=[beta,lo][j]*exp_lo(-lam*T)
                    sh=[beta,hi][j]*exp_hi(-lam*K)
                    rl=beta*(d+a*sl);rh=beta*(d+a*sh)
                    dl,dh=([Q('.034'),Q('.036')] if j==0 else [Q('.037'),Q('.039')])
                    logs=[r*(Z-y)-p for r in [dl,dh] for y in [K,T] for p in ([Q('.0045'),Q('.0065')] if j==0 else [0])]
                    fl=exp_lo(min(logs));fh=exp_hi(max(logs))
                    tl=min((d+sl-fh)/r for r in (rl,rh))
                    th=max((d+sh-fl)/r for r in (rl,rh))
                    tpl=-lam*sh+dl*fl+beta*a*lam*min(tl*sl,tl*sh)
                    tph=-lam*sl+dh*fh+beta*a*lam*max(th*sl,th*sh)
                    return min(tpl/r for r in [rl,rh]),max(tph/r for r in [rl,rh]),fl/rh,fh/rl
                weight=Q(7 if i==j else 1,8)
                tl,th,_,_=tr(L,H)
                Al+=weight*tl
                Ah+=weight*th
                _,_,wl,wh=tr(l,t)
                extremes=[min(extremes[0],Al) if j==1 else extremes[0],max(extremes[1],Ah) if j==1 else extremes[1],min(extremes[2],wl),max(extremes[3],wh)]
    print('a and w endpoints (millionths, outward)',*[(-1)**i*((-1)**i*x*10**6//1) for i,x in enumerate(extremes)])
    check(extremes[0]>=Q('1.04') and extremes[1]<=Q('1.08') and extremes[2]>=Q('.96') and extremes[3]<=Q('1.02'))
if __name__=='__main__':
    check_derivative()
    l=Q('.72');worst=[-3]*3
    for p in [Q('.0045'),Q('.0055'),Q('.0065')]:
        for g in [Q('.037'),Q('.038'),Q('.039')]:
            for b in [Q('.034'),Q('.035'),Q('.036')]:
                m=[max(upper(Q(k,400),p,g,b,i) for k in range(1432,1921)) for i in (0,1)]
                worst[0]=max(worst[0],l*m[0]+m[1])
                if p==Q('.0045'):worst[1]=max(worst[1],m[1])
                if p==Q('.0065'):worst[2]=max(worst[2],m[0])
    err=Q('.11')/8/400**2+Q(9)/8/1000**2
    print('worst with interpolation (billionths, up)',*[-(-(x+w*err)*10**9//1) for x,w in zip(worst,[1+l,1,1])])
    for x,w,m in zip(worst,[1+l,1,1],[16,80,195]):check(x+w*err<-Q(m,10**6))
    check(Q('1.04')*34>Q('1.02')*(7*34+39)/8)
    check(7*(1+l*l)*Q('.12')**2+Q('.389')**2+Q('.272')**2<16*Q('.16')**2)
    check(7*Q('.12')**2+Q('1.08')**2+Q('1.02')**2<16*Q('.39')**2)
    print('all checks passed')
