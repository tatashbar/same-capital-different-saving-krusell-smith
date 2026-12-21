from fractions import Fraction as Q
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
from wh_paired.spread import pairs,mass,gap,wage,c
def need(t):
    if not t:raise ArithmeticError()
ratio=Q('.9968')
D=gap[:]
for t in range(4):
 n=[]
 for i in range(2):
    s=sum(Q(7 if i==j else 1,8)*(p-q)*D[j]*ratio for j,(p,q) in enumerate(pairs[i]))
    m=Q((wage[i]+99*s)*10**6//100,10**6)
    need(m>D[i] and m<(wage[i]-m)/99+s)
    for j,(p,q) in enumerate(pairs[i]):
        need((wage[i]-m)/99>q*(p-q)*D[j]*ratio/(1-p))
        need((p-q)/(p*Q('.992'))<Q('.95'))
        need(p<=Q('.75') and q<=p)
    n.append(m)
 D=n
 print('spreads',t+1,*[int(z*10**6) for z in D])
def pow36(x):
    lo,hi=0,10**11
    while hi-lo>1:
        a=(lo+hi)//2
        if a**25*x.denominator**9<=x.numerator**9*10**250:lo=a
        else:hi=a
    need(Q(lo,10**10)**25<=x**9<Q(hi,10**10)**25)
    return Q(lo,10**10)
A=Q('1.052592')
need(A**25>Q('1.01')**25*Q(16,15)**16)
ans=[[Q(1),Q(1)],[Q(1),Q(1)]]
for n in range(3623,5090):
    l=Q(n,100);u=l+Q('.01')
    h=pow36(l)
    need(Q('.975')+Q('.36')*c.A[0]*h/u>1)
    # next stock floor and lower bound for (q/k)^.36 / (.99 R_j(q))
    k=min(Q('.95475')*(Q('.975')*l+c.A[i]*h)-[Q('.9375'),Q('.9485')][i] for i in (0,1))
    rho=Q('.99')*(Q('.975')+Q('.36')*A*(pow36(k)+Q(1,10**10))/k)
    need(k>36 and (k/u)**9>(rho*ratio)**25)
    w=pow36(l/36)
    for j in range(2):
        C=sum(t*((u-45)/9)**a for a,t in enumerate(c.P[j]))/c.D-c.U[j]
        d=D[j]*w
        for i in range(2):
            f=mass[i]
            p,q=pairs[i][j]
            a,b=p*(1-p),q*(1-q)
            v=f*a+(1-f)*b
            neg=f*a*(2*p-1)+(1-f)*b*(2*q-1)
            need(neg<0 and a>b)
            den=v*C+neg*d-f*(1-f)*(a-b)*(Q('.0017')+(p-q)*gap[j]*w)
            need(den>0)
            slope=v*d/den;need(2*slope+slope**2<Q(".05"))
            ans[i][j]=min(ans[i][j],v*v*d*d/den)
out=[[v*10**9//1 for v in r] for r in ans]
print('effective losses, billionths',out)

need(out==[[61643,20461],[71877,21275]])
weights=[Q('.05')*Q('1.25')**(4-r) for r in range(1,5)]
need(Q('1.06')*3*sum(weights)<1)
need(Q('1.06')*Q('1.03')/Q('1.25')<Q('.90'))
need(max(D)<Q('.052') and Q('1.14')**25>(Q('50.9')/36)**9)
need(sum(weights)*Q('.1')*Q('.052')*Q('1.14')<Q('.002'))
rlo=Q('.992');rhi=Q('1.004')
need(Q('.99')*(Q('.975')+Q('.36')*c.A[0]*pow36(Q(53))/53)>rlo)
Y=Q('1.052592')*(pow36(Q(36))+Q(1,10**10))
need(Q('.99')*(Q('.975')+Q('.36')*Y/36)<rhi)
need(Q('.99')*Q('.36')*Q('.64')*Y/36**2<Q('.0007'))
need(Q('.039')/rhi>Q('.038'))
need(1+(Q('.03')+Q('.0021'))/Q('1.997')<Q('1.02'))
need(Q('1.02')*rhi/rlo<Q('1.04'))
need(Q('1.04')**2*(Q('.048')/rlo+4*Q('.0007')/rlo**2)<Q('.06'))
need(1/(Q('1.04')**2*rhi)>Q('.90'))
need((1+Q('.04')**2)/rlo<Q('1.011')<Q('1.038'))
print('All transfer inequalities passed')
need(Q('.95')*Q('1.04')**2<Q('1.03'))
need(Q('.99')*Q('.36')*(A-c.A[0])*(pow36(Q(36))+Q(1,10**10))<Q('.003')*36)
need(Q('.015')-Q('.0001')>4*Q('.003')/Q('.992'))
for row in pairs:
    need((row[0][0]-row[0][1])*Q('.0494')>(row[1][0]-row[1][1])*Q('.041'))
need(D[1]<Q('.041'))
print('All tangent checks passed')
