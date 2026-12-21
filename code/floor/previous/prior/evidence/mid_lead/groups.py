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
    l,h=0,2*10**10
    while h-l>1:
        t=(l+h)//2
        if t**25*x.denominator**9<=10**250*x.numerator**9:l=t
        else:h=t
    require(Q(l,10**10)**25<=x**9<Q(h,10**10)**25)
    return Q(l,10**10)
def pi(i,e,k):
    p=pairs[k][i][0]
    return mass[k]*(1-p if e else p)/(1-mass[i] if e else mass[i])
def slope(i,e):
    prob=sum(Q(7 if i==j else 1,8)*pairs[i][j][e] for j in range(2))
    return 1-1/(1+Q('.99')*prob)
def credit(i,e):
    def var(k,t):
        f=pi(i,e,k)
        require(0<f<1)
        v=f*(1-f)
        for h in range(2):
            a=pi(k,h,t)
            require(0<a<1)
            v+=(f if not h else 1-f)*(slope(k,h)*min(a,1-a))**2
        return (Q('.0017')*slope(i,e))**2*v
    return min(var(k,t) for k in range(2) for t in range(2))
@lru_cache(None)
def bonus(i,e):
    f=min(min(pi(i,e,k),1-pi(i,e,k)) for k in range(2))
    Z=1+8/(f*(1-mass[i] if e else mass[i]))
    return credit(i,e)/Z**3
def loss(i,j,l,u):
    f=mass[i]
    p,r=pairs[i][j]
    b,a=p*(1-p),r*(1-r)
    require(b>a)
    C=sum(t*((u-45)/9)**n for n,t in enumerate(c.P[j]))/c.D-c.U[j]
    d=gap[j]*pw(l/36)
    require(d<1 and C<4)
    g=Q('.0017')+(p-r)*d
    x=C-(1-f)*g+(2*p-1)*d
    y=C+f*g+(2*r-1)*d
    require(x>0 and y>0 and b*y*y>a*x*x)
    v=f*b/x+(1-f)*a/y
    v+=f*b*bonus(i,0)+(1-f)*a*bonus(i,1)
    return v*d*d
def validate():
    for i in range(2):
        for j in range(2):
            t=min(loss(i,j,Q(k,100),Q(k+1,100)) for k in range(3623,5090))
            print(i,j,'in trillionths',t*10**12//1)
            require(t>=Q(L[i][j],10**12))
    print('history and rank bonus x10^30',*[bonus(i,e)*10**30//1 for i in range(2) for e in range(2)])
L=[[57225986,19073033],[66715979,19830539]]
if __name__=='__main__':validate()
