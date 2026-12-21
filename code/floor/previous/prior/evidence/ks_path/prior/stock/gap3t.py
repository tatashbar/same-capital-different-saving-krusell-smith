from fractions import Fraction as Q
from functools import lru_cache
P=[[Q(3,5),Q(1,4)],[Q(3,4),Q(1,3)]]
Pi=[[Q(2,45),Q(1,60)],[Q(7,96),Q(1,36)]]
beta=Q('.99')
r=Q('.99')
s=10**8
def fl(x):return Q(x*s//1,s)
def up(x):return -fl(-x)
def kappa(t):return Q('.01')/(1-beta**t)
@lru_cache(None)
def bounds(t):
    k=min(Q('37.4')+Q('3')*t,120)
    w=Q('.704')
    v=(Q('.3564')**25/k**16,w**25*k**9)
    def lower(x):
        l,h=0,10*s
        while l+1<h:
            m=(l+h)//2
            if m**25*x.denominator<=x.numerator*s**25:l=m
            else:h=m
        assert Q(l,s)**25<=x<Q(l+1,s)**25
        return Q(l,s)
    return Q('.975')+lower(v[0]),lower(v[1])+Q(1,s)
@lru_cache(None)
def pay(t,n):
    if n==1:return Q(0)
    r1,w1=bounds(t+1)
    return up((w1+pay(t+1,n-1))/r1)
def f(a,t):
    return max(fl((1-kappa(n))*bounds(t)[0]*a-kappa(n)*pay(t,n)) for n in range(20,100,5))
def test(a,T=13):
    path=[Q(a)]
    for i in range(T):path.append(f(path[-1],i))
    if path[-1]<=0:return Q(1),path[-1]
    d=[Q(1100)/path[-1]]*2
    for t in reversed(range(T)):
        x=path[t]
        rr,w=bounds(t)
        d=[up((1+w/(x*rr))*max((1+d[j]*P[i][j])/(1+d[j]*Pi[i][j]) for j in range(2))-1) for i in range(2)]
    return d[0],path[-1]
assert (Q('1.01')*Q(32,45))**25 *Q(15,16)**9<Q('.704')**25
for a in range(80,200,10):
    d,u=test(a,13)
    m=Q('.36')-d*(Q('.011')*(a+10)+Q('2.2'))
    print(a,'terminal asset floor and gap margin, millionths',fl(u)*10**6//1,m*10**6//1)
    assert m>0 and u>0
