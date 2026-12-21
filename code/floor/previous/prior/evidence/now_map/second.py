"""Alternative input generation, policy driver and terminal recursion."""
from pathlib import Path
from tempfile import TemporaryDirectory
from bisect import bisect_right
import subprocess
import numpy as np
D=10**8
def verify(ok):
    if not ok:raise ArithmeticError
def price(k,j):
    # k is stock in cents. Independent root bound at 1e-12.
    u=15+j
    h=(10**10*(99+2*j))**25*k**9*u**16//(100**9*15**16)
    lo,hi=0,10**13
    while hi-lo>1:
        mid=(lo+hi)//2
        if mid**25<=h:lo=mid
        else:hi=mid
    verify(lo**25<=h<hi**25)
    return 97500000-(-36*hi//(10000*k)),(32*15*lo)//(45*u*10000),-(-32*15*hi//(45*u*10000))
def data(exe,B,G,b,g,depth):
    knots=[100000*i for i in range(1,30)]
    for j in range(505):
        t=1000**j
        knots.append((3000000*1027**j+t//2)//t)
    levels=[3600]+list(range(B,G+1))
    pkt=[len(levels),len(knots),depth,900,*knots]
    for k in levels:
        for v,a in [(B,b),(G,g)]:
            if k==3600:
                pkt.append(0)
                continue
            h=k**(1000-a)*v**a
            r=k
            while r**1000>h:r-=1
            while (r+1)**1000<=h:r+=1
            verify(B<=r<=G)
            pkt.append(1+r-B)
        p,q=price(k,0),price(k,1)
        pkt.extend([p[0],q[0],p[1],q[1]])
    lines=subprocess.check_output([exe],input=' '.join(map(str,pkt))+'\n',text=True).splitlines()
    verify(len(lines)==4)
    return lines[-2:]
def saving(row,i,r,w):
    v=list(map(int,row.split()))
    X=v[::2];C=v[1::2]
    verify(X[0]==C[0]==0 and all(x>0 and 0<=y<=x for x,y in zip(np.diff(X),np.diff(C))))
    for k in range(1601):
        x=(k*r+3)//4+i*w
        l=bisect_right(X,x)-1
        if l==len(X)-1:c=C[l]+(x-X[l])//100
        else:c=(C[l+1]*(x-X[l])+C[l]*(X[l+1]-x))//(X[l+1]-X[l])
        verify(0<=x-c<410*D)
        yield x-c
def test(exe,B,G,C,b,g,depth,n):
    curves=data(exe,B,G,b,g,depth)
    r=price(G,1)[0];w=price(C,1)[2]
    V=np.tile(np.arange(1601,dtype=np.int64)*D//4,(2,1))
    H=D
    indices=[]
    for i,row in enumerate(curves):
        y=np.array(list(saving(row,i,r,w)),dtype=np.int64)
        j=np.minimum(1599,4*y//D)
        indices.append((j,np.minimum(400*D,y)-j*(D//4),np.maximum(0,y-400*D)))
    for _ in range(n):
        verify(0<=V.min() and V.max()<=1000*D and 0<H<=D)
        W=[]
        for (j,a,t),v in zip(indices,[3,36]):
            # Interpolate each child before mixing, then add common tail.
            A=V[:,j]
            I=A-((A-V[:,j+1])*a//(D//4))
            W.append(I[1]-((I[1]-I[0])//v)-(-t*H//D))
        V=np.array(W)
        H=-(-99*r*H//(100*D))
    v=int(V[:,0].max())*100+H*C
    verify(v<D*G)
    print('stock cents',B,G,C,'zero values and slopes in 1e-8',V[:,0],H,'mean upper, margin in 1e-10',v,D*G-v,flush=True)
if __name__=='__main__':
    root=Path(__file__).resolve().parent
    with TemporaryDirectory(dir=root) as tmp:
        exe=Path(tmp)/'cash'
        subprocess.run(['g++','-std=c++17','-O3','-fopenmp','-fsanitize=undefined','-fno-sanitize-recover=all',root.parent/'now_review/cash.cpp','-o',exe],check=True)
        test(exe,3693,4273,4295,35,38,300,2640)
        test(exe,3710,4254,4332,36,37,800,5500)
