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
def upper(x,p,g,b,i,Z):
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
    check(exp_hi(Q('3.58'))<36 and exp_lo(Q('3.94'))>Q('50.9'))
    check(hi*exp_hi(-lam*Q('3.57'))<Q('.108'))
    check(exp_hi(Q('.0099'))<Q('1.01') and exp_lo(Q('-.05'))>Q('.95'))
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
    for n in range(358,394):
        l,t=Q(n,100),Q(n+1,100)
        for i in (0,1):
            vals=[r*(Z-x)-p for r in ([Q('.034'),Q('.036')] if i==0 else [Q('.037'),Q('.039')]) for Z in [Q("3.74"),Q("3.83")] for x in [l,t] for p in ([Q('.003'),Q('.0065')] if i==0 else [0])]
            L,H=l+min(vals),t+max(vals)
            Al=(d+[beta,lo][i]*exp_lo(-lam*t))*exp_lo(-max(vals))
            Ah=(d+[beta,hi][i]*exp_hi(-lam*l))*exp_hi(-min(vals))
            for j in (0,1):
                def tr(K,T):
                    sl=[beta,lo][j]*exp_lo(-lam*T)
                    sh=[beta,hi][j]*exp_hi(-lam*K)
                    rl=beta*(d+a*sl);rh=beta*(d+a*sh)
                    dl,dh=([Q('.034'),Q('.036')] if j==0 else [Q('.037'),Q('.039')])
                    logs=[r*(Z-y)-p for r in [dl,dh] for Z in [Q("3.74"),Q("3.83")] for y in [K,T] for p in ([Q('.003'),Q('.0065')] if j==0 else [0])]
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
    check(extremes[0]>=Q('1.039') and extremes[1]<=Q('1.056') and extremes[2]>=Q('.992') and extremes[3]<=Q('1.007'))
def score(T,p,i):
    Z=Q(T,1000)
    p=Q(p,10**6)
    v=Q(-1)
    for j in range(34,37):
        b=Q(j,1000)
        for h in range(37,40):
            g=Q(h,1000)
            q=-Q(650,10**6)+Q(".2")*(Q(".039")-g if i else Q(".036")-b)+Q(".12")*(b-Q(".034") if i else g-Q(".037"))
            m=Z-p*(1 if i else 1+6*g)/(b+g+6*b*g)
            f=max(upper(Q(n,400),p,g,b,i,Z)-q*(Q(n,400)-m) for n in range(1432,1577))
            v=max(v,f)
    err=Q('.11')/(8*400**2)+Q('8.6')/(8*1000**2)
    print(T,p*10**6,'BG'[i],'margin in billionths, rounded down',(-v-err)*10**9//1)
    check(v+err<-Q(44,10**6))

if __name__=='__main__':
    check_derivative()
    check(Q('.0065')*(6/Q('.078')+Q('1.24')**2/Q('.078')**2)<Q('2.2'))
    check(2*Q('1.24')/Q('.078')*Q('2.2')<70)
    check(2*Q('.20')*Q('2.2')+Q('.00065')*70<1)
    check(Q('.00065')*Q('1.24')/Q('.078')<Q('.011'))
    for b in [Q('.034'),Q('.036')]:
        for g in [Q('.037'),Q('.039')]:
            for i in [0,1]:
                r,s=(b,g) if i==0 else (g,b)
                q=-Q('.00065')+Q('.2')*((Q('.036') if i==0 else Q('.039'))-r)+Q('.12')*(s-(Q('.037') if i==0 else Q('.034')))
                check(Q('1.039')*r-Q('1.007')*(7*r+s)/8+q>0)
    check(7*Q('.064')**2+Q('1.056')**2+Q('1.018')**2+7*Q('.011')**2<16*Q('.38')**2)
    for T,L,U in [(3740,4620,5610),(3750,4480,5670),(3760,4340,5740),(3770,4200,5800),
                  (3780,4050,5860),(3800,3780,5980),(3818,3500,6080)]:
        score(T,L,1)
        score(T,U,0)
    rows=[(3740,4620,5610),(3750,4480,5670),(3760,4340,5740),(3770,4200,5800),
          (3780,4050,5860),(3800,3780,5980),(3818,3500,6080)]
    for T,L,U in rows:
        check(4620-Q('14.4')*(T-3740)<=L and U<=5610+Q('6.5')*(T-3740))
    for (T,L,U),(t,l,u) in zip(rows,rows[1:]):
        check(0<t-T<=20 and max(abs(l-L),abs(u-U))<=16*(t-T))
    loss=Q('.055')**2*(Q('1.2')+2*Q('.07')+Q('1.05'))*Q('.020')**2/8
    check(loss<Q(391,10**9))
    print('Maximum interpolation loss across Z (billionths, up)',-(-loss*10**9//1))
