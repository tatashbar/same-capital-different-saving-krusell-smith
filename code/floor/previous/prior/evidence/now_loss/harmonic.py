"""Check the aggregate harmonic constraint separately, by one-sided point bounds."""
from fractions import Fraction as F
from math import factorial
from pathlib import Path
from functools import lru_cache
D=10**21
@lru_cache(None)
def lo(x):
    # exact tenth-order sum for exp(|x|/256), power by squaring, reciprocate at the end
    assert abs(x)<4
    a=abs(x)/256
    t=F(1)
    for j in range(10,0,-1):t=1+t*a/j
    l=t*D//1
    h=l+2
    for _ in range(8):
        l=l*l//D;h=(h*h+D-1)//D
    return F(l,D) if x>=0 else F(D,h)
def hi(x):return 1/lo(-x)
assert F(2*D,64**11*factorial(11))<1
centers=[F('3.60032142714'),F('3.74856245628')]
eps=F(1,10**11)
for t,z in zip(['36.61','42.46'],centers):
    assert hi(z-eps)<F(t)<lo(z+eps)
base=[F('.99'),F('1.052591253397')]
top=[base[0],base[1]+F(1,10**12)]
assert base[1]**25<F('1.01')**25*F(16,15)**16<top[1]**25
table=[[F(int(q),10**9) for q in row.split()] for row in Path('witness.txt').read_text().splitlines()]
a=F('3.598');zmax=F('3.752')
d=[F('.035'),F('.037')]
depr=F('.975');lam=F('.64')
loss=[[61643,20461],[71877,21275]]
def step(n,x):
    p=(x-a)*500
    k=min(76,p//1)
    assert 0<=p<=77
    q=table[n]
    return d[n%2]*(centers[n%2]-x)+q[k]+(p-k)*(q[k+1]-q[k])
def value(n,x):
    i=n%2
    l=x-eps
    u=step(n,x)
    # |true x - x| < eps, |true g - u| < .1 eps, |true y - (x+u)| < 2 eps
    y=x+u;yl=y-2*eps;yr=y+2*eps
    front=1-(depr+top[i]*hi(-lam*l))*hi(-u+eps)
    v=[]
    for j in [0,1]:
        s=min(n+2,10+i) if j==i else j
        up=step(s,y)+F(7,10**10)+eps
        c=depr+base[j]*lo(-lam*yr)-hi(up)-F(loss[i][j],10**9)*hi(-yl)
        r=F('.99')*(depr+F('.36')*top[j]*hi(-lam*yl))
        assert c>0
        v.append(c/r)
    return front+8*v[0]*v[1]/(7*v[1-i]+v[i])
best=F(1);count=0
for n in range(12):
    assert all(abs(q-r)<=F(8,10**6) for q,r in zip(table[n],table[n][1:]))
    ys=[x+step(n,x) for x in [a,zmax]]
    assert a<ys[0]<ys[1]<zmax
    # Invert the piecewise affine interpolant by searching the ordered image list.
    from bisect import bisect_left
    mesh=[a+F(t,500) for t in range(78)]
    yy=[x+step(n,x) for x in mesh]
    assert all(v-u>=F('.959')/500 for u,v in zip(yy,yy[1:]))
    points={a+F(t,2500) for t in range(386)}
    for target in mesh:
        j=bisect_left(yy,target)
        if 0<j<len(yy):
            points.add(mesh[j-1]+(target-yy[j-1])/((yy[j]-yy[j-1])*500))
    for x in points:
        best=min(best,value(n,x))
        count+=1
gap=best-F('.06')/(8*2500**2)
assert gap>0
print('nodes, min and interpolated slack in 1e-14',count,best*10**14//1,gap*10**14//1)
