from fractions import Fraction as Q
from pathlib import Path
import numpy as np
def test(p):
    if not p:raise ArithmeticError()
def upper(plan,z,splits=50,N=350):
    e=np.array(plan,dtype=np.int64)
    n=e.shape[0]; H=77*splits
    test(n%2==0 and e.shape==(n,78) and np.abs(e).max()<=80000)
    test(1000%splits==0)
    U=10**5;grid=500*splits
    # offsets in millionths of a ppm. Remain within int64.
    t=np.arange(H+1,dtype=np.int64);j=np.minimum(76,t//splits);b=t-j*splits
    q=(e[:,j]*(splits-b)+e[:,j+1]*b)*(1000//splits)
    R=(q*q+99999999)//100000000
    nxt=np.array([[min(n-2,(i//2)*2+2)+l if i%2==l else l for l in range(2)] for i in range(n)])
    r=np.arange(n)[:,None]
    index=[]
    for i in range(n):
        d=Q([35,37][i%2],1000)
        L,T=z[i%2]
        Z=(Q(L+T,2*10**14)-Q('3.598'))*grid
        test(d*Q(T-L,10**14)*grid*U<1)
        coeff=(1-d)*U
        test(coeff.denominator==1)
        p=Q(grid*U,10**12)
        index.append([int(d*Z*U+p*int(ee))+int(coeff)*k for k,ee in enumerate(q[i])])
    y=np.array(index,dtype=np.int64)
    test(y.min()>=2 and y.max()<H*U-2)
    dy=np.diff(y,axis=1)
    test(dy.min()>0 and dy.max()<U)
    a=y//U;f=y-a*U
    k=a[:,:-1]+1
    v=np.zeros_like(y)
    def apply(v):
        test(np.abs(v).max()<=10**11)
        w=7*v[nxt[np.arange(n),np.arange(n)%2]]+v[nxt[np.arange(n),1-np.arange(n)%2]]
        g=w[r,a];h=w[r,a+1]
        p=(g*(U-f)+h*f+8*U-1)//(8*U)
        D=2*w[r,k]-w[r,k-1]-w[r,np.minimum(H,k+1)]
        cost=np.maximum(0,(D+31)//32)*(a[:,:-1]!=a[:,1:])
        gap=np.zeros_like(v)
        gap[:,:-1]=cost
        gap[:,1:]=np.maximum(gap[:,1:],cost)
        return R+p+gap
    for _ in range(N):
        val=apply(v)
        v=val-val[0,0]
    step=np.max(np.abs(np.diff(v,axis=1))).item()
    test(step<=625000)
    z=int(np.max(apply(v)-v))+int(-((-2*step)//U))
    print(n,splits,N,z,step)
    return z
