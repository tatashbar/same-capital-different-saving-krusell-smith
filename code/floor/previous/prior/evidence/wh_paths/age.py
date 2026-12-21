from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'ix_paths'))
from verify import Q,check,check_derivative,upper
r=Q('.875')
def params(i):
    c,u=[(Q('.2'),Q('.6')),(Q('.7'),Q('.85'))][i]
    M=(1-r)/(1-r*u)
    return c,u,M
def norms():
    for i in (0,1):
        c,u,M=params(i)
        a=Q('1.056');w=Q('.992')
        K=1+c; H=c/M
        check(K-H>=Q('.265'))
        check((1-u)*c>Q('.08')-Q('.0001'))
        check(r*c/(M*(1-r*u))<5)
        check(Q('.0006')*(Q('1.24')/Q('.078')+5)<Q('.013'))
        check(Q('.00013')*(Q('1.24')/Q('.078')+5)<Q('.003'))
        check(Q('.0006')/Q('.078')<Q('.008'))
        def sq(x,y):return x*x+2*x*y*M+y*y*(1-r)/(1-r*u*u)
        N=((1-r)*(a*(K-H)+Q('.003'))**2+r*sq(Q('.003')+(a-w)*K,-H*(a*u-w))
           +(1-r)*sq(Q('1.007')*K+Q('.008'),-Q('1.007')*H)+r*Q('.008')**2)/2
        print('Second moment, up by regime (millionths)','BG'[i],-(-N*10**6//1),flush=True)
        check(N<Q('.313')**2)
        if i==0:
            check(N+Q('.191')*(Q('1.007')/8+Q('.008'))<Q('.35')**2)
    check(Q('1.039')-r*Q('1.007')-Q('.013')>Q('.144'))
    check(a-r*w+Q('.003')<=Q('.191'))
def constants():
    # For either slope, first and second derivatives of F.
    check(1+6*Q(".039")+Q(".56")*Q(".039")/Q(".475")<Q("1.35"))
    check(6+Q(".56")/Q(".475")<9)
    check(Q(".735")/Q(".256")<9)
    check(2*Q(".735")*Q(".744")/Q(".256")**2<21)
    check(2*Q(".56")*Q(".039")*Q(".525")**2/Q(".475")**3<21)
    D=Q(".078")
    check((Q(".09")*Q("1.35")+Q(".0065")*9)/D+Q(".0065")*Q("1.35")*Q("1.24")/D**2<Q("4.2"))
    check((2*Q(".09")*9+Q(".0065")*21+2*Q("4.2")*Q("1.24"))/D<157)
    check(Q(".4")*Q("4.2")+Q(".0006")*157<Q("1.8"))
    q=Q(".34")
    check((Q("1.2")+Q("1.05"))*q*q+2*q*(Q("1.05")+Q(".07")*q)<Q("1.1"))
    check((Q("1.2")+Q("1.05")+Q(".14"))*Q(".055")**2<Q(".008"))
    check(Q(".064")*Q(".039")+Q(".992")*Q(".005")/8+Q(".00013")<Q(".144")*Q(".034"))
def row(Z,i,b,g):
    t=Z-Q('3.74')
    if i==0:return Q('.005525')+Q('.0065')*t+Q('.074')*(b-Q('.036'))-Q('.062')*(g-Q('.037'))
    if i==1:return Q('.004805')-Q('.0152')*t+Q('.040')*(b-Q('.034'))-Q('.062')*(g-Q('.039'))
    return Q('.005400')+Q('.0063')*t+Q('.080')*(b-Q('.034'))
def mean(Z):
    return Q('3.66360')+Q('.91')*(Z-Q('3.74'))
def score(j):
    i=int(j==1)
    c,u,M=params(i)
    v=Q(-1)
    for t in range(374,381):
        Z=Q(t,100)
        for k in range(34,37):
            b=Q(k,1000)
            for h in range(37,40):
                g=Q(h,1000)
                p=row(Z,j,b,g)
                check(Q('.003')<p<Q('.0065'))
                D=b+g+6*b*g
                if j==2:check(p*(1+3*g)<(Z-mean(Z))*D)
                d=[b,g][i]
                q=[-Q('.00060')+Q('.20')*(Q('.036')-b)+Q('.12')*(g-Q('.037')),
                   -Q('.00051')+Q('.20')*(Q('.039')-g)+Q('.12')*(b-Q('.034'))][i]
                H=7*c*(1-u)*g/(1-r*(1-d)*u)
                F=1-H if i else 1+6*g+H
                m=Z-p*F/D
                f=max(upper(Q(n,400),p,g,b,i,Z)-q*(Q(n,400)-m) for n in range(1432,1577))
                if f>v:v=f;worst=[t,k,h]
    err=(Q('.11')/400**2+Q('5.8')/1000**2+Q('.008')/100**2)/8
    print(j,worst,'margin, billionths down',(-v-err)*10**9//1,flush=True)
    check(v+err<-(Q('.0000313') if j<=1 else Q('.000035')))
if __name__=='__main__':
    check_derivative()
    norms()
    constants()
    for j in (0,1,2):score(j)
