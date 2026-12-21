from fractions import Fraction as Q
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from wh_paired.spread import pairs,mass,gap,c
from functools import lru_cache
def require(b):
    if not b:raise ArithmeticError
@lru_cache(None)
def pw(x):
    l,h=0,6*10**10
    while h-l>1:
        t=(l+h)//2
        if t**25*x.denominator**9<=10**250*x.numerator**9:l=t
        else:h=t
    require(Q(l,10**10)**25<=x**9<Q(h,10**10)**25)
    return Q(l,10**10)
def tilt(i,j):
    return Q(4000+3*((7 if i else 1)-8*j),4000)
def prob(i,j):
    return Q(7 if i==j else 1,8)
def ratios():
    A=(Q('.99'),Q('1.052592'))
    out=[[Q(2),Q(2)],[Q(2),Q(2)]]
    for n in range(3623,5090):
        l=Q(n,100);u=l+Q('.01')
        for i in range(2):
            f=Q('.95475');z=[Q('.9375'),Q('.9485')][i]
            k=f*(Q('.975')*l+c.A[i]*pw(l))-z
            # q/K >= .95475(.975 + A u^(-.64)) -z/l
            s=f*(Q('.975')+c.A[i]*pw(u)/u)-z/l
            require(k>36)
            for j in range(2):
                R=Q('.99')*(Q('.975')+Q('.36')*A[j]*(pw(k)+Q(1,10**10))/k)
                out[i][j]=min(out[i][j],pw(s)/R)
    return [[Q(v*10**6//1,10**6) for v in row] for row in out]
def levels():
    R=ratios()
    print('ratio',R)
    wage=[Q('2.557'),Q('2.549')]
    def update(g,tilted=None):
        result=[]
        for i in range(2):
            m=[(p-q)*g[j]*R[i][j] for j,(p,q) in enumerate(pairs[i])]
            def valid(d):
                x=(wage[i]-d)/99
                for j,(p,q) in enumerate(pairs[i]):
                    require(x>=q*m[j]/(1-p))
                if tilted is not None:
                    require(m[0]>m[1])
                    return sum(prob(i,j)*(1+tilted*(prob(i,1)-j))**2*(x+m[j]) for j in (0,1))>d
                return sum(prob(i,j)/(x+m[j]) for j in (0,1))*d<1
            l,h=0,600000
            while h-l>1:
                t=(l+h)//2
                if valid(Q(t,10**7)):l=t
                else:h=t
            result.append(Q(l,10**7))
        return result
    g=gap
    for _ in range(24):g=update(g)
    require(all(x>=y for x,y in zip(update(g),g)))
    return g,update
def loss(i,j,g,h,l,u):
    f=mass[i]
    p,r=pairs[i][j]
    b,a=p*(1-p),r*(1-r)
    require(b>a)
    C=sum(t*((u-45)/9)**n for n,t in enumerate(c.P[j]))/c.D-c.U[j]
    d=h[j]*pw(l/36)
    require(d<1 and C<4)
    spread=Q('.0017')+(p-r)*g[j]*pw(l/36)
    x=C-(1-f)*spread+(2*p-1)*d
    y=C+f*spread+(2*r-1)*d
    require(x>0 and y>0 and b*y*y>a*x*x)
    # Supporting planes at d/x,d/y
    sx=d/x;sy=d/y
    require(max(2*sx+sx**2,2*sy+sy**2)<Q('.05'))
    v=f*b/x+(1-f)*a/y
    return v*d*d
def validate():
    g,update=levels()
    for t,N in [(Q('.0055'),6),(Q('.006'),1)]:
        h=g
        for n in range(N+1):
            if n:
                h=update(h,t)
            out=[]
            for i in range(2):
                row=[]
                for j in range(2):
                    z=min(loss(i,j,g,h,Q(k,100),Q(k+1,100)) for k in range(3623,5090))
                    row.append(z*10**12//1)
                out.append(row)
            cap=[-(-mass[i]*Q('1.14')*(h[i]-g[i])*10**12//Q('36.23')) for i in range(2)]
            print(t,n,[int(x*10**7) for x in h],out,cap)
if __name__=='__main__':validate()
