from fractions import Fraction as Q
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from ix_paired import chain as c
pairs=[[(Q(3,5),Q(2,45)),(Q(1,4),Q(1,60))],[(Q(3,4),Q(7,96)),(Q(1,3),Q(1,36))]]
mass=[Q('.1'),Q('.04')]
gap=[Q('.04940'),Q('.03902')]
wage=[Q('2.557'),Q('2.549')]
def validate():
    ratio=Q('.9968')
    for i in range(2):
        acc=0
        x=(wage[i]-gap[i])/99
        assert (wage[i]*Q(45,32)*[1,Q(16,15)][i])**25 < c.A[i]**25*36**9
        for j in range(2):
            p,q=pairs[i][j]
            d=gap[j]*ratio
            assert x>q*(p-q)*d/(1-p)
            acc+=Q(7 if i==j else 1,8)/(x+(p-q)*d)
        assert 1/acc>gap[i]
        print('job spread margin in billionths',i, (1/acc-gap[i])*10**9//1)
    def pow36(x):
        lo,hi=0,10**11
        while hi-lo>1:
            a=(lo+hi)//2
            if a**25*x.denominator**9<=x.numerator**9*10**250:lo=a
            else:hi=a
        assert Q(lo,10**10)**25<=x**9<Q(hi,10**10)**25
        return Q(lo,10**10)
    A=Q('1.052592')
    assert A**25>Q('1.01')**25*Q(16,15)**16
    ans=[[Q(1),Q(1)],[Q(1),Q(1)]]
    for n in range(3623,5090):
        l=Q(n,100);u=l+Q('.01')
        h=pow36(l)
        assert Q('.975')+Q('.36')*c.A[0]*h/u>1
        # next stock floor and lower bound for (q/k)^.36 / (.99 R_j(q))
        k=min(Q('.95475')*(Q('.975')*l+c.A[i]*h)-[Q('.9375'),Q('.9485')][i] for i in (0,1))
        rho=Q('.99')*(Q('.975')+Q('.36')*A*(pow36(k)+Q(1,10**10))/k)
        assert k>36 and (k/u)**9>(rho*ratio)**25
        w=pow36(l/36)
        for j in range(2):
            C=sum(t*((u-45)/9)**a for a,t in enumerate(c.P[j]))/c.D-c.U[j]
            d=gap[j]*w
            for i in range(2):
                f=mass[i]
                p,q=pairs[i][j]
                a,b=p*(1-p),q*(1-q)
                v=f*a+(1-f)*b
                neg=f*a*(2*p-1)+(1-f)*b*(2*q-1)
                assert neg<0 and a>b
                den=v*C+neg*d-f*(1-f)*(a-b)*(Q('.0017')+(p-q)*d)
                assert den>0
                ans[i][j]=min(ans[i][j],v*v*d*d/den)
    out=[[v*10**9//1 for v in r] for r in ans]
    print('conditional losses, billionths',out)
    return out
if __name__=='__main__':validate()
