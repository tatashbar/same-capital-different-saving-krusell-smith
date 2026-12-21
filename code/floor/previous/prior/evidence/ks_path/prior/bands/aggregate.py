from common import *
from os import getenv
N=int(getenv("N","1"));need(N in (1,2))
import common,numpy as np
common.b=Q('.04525');common.u=Q('.9375'),Q('.9485')
def agg(cut):
    for j in range(2):
        poly(j)
        need((1-common.b)*F(Q(36),j,False)-common.u[j]>36)
    need(Q('1.052591')**25<A[1]**25*L[1]**16<Q('1.052592')**25)
    need(F(Q(400),1,1)<400 and beta*d>1-common.b)
    # For forecasts at K <= 45 it suffices to test q in [36,45].
    k=[Q(36000*N+j,1000*N) for j in range(9000*N+1)]
    R=np.array([[price(x,j)[0] for x in k] for j in range(2)],dtype=np.int64)
    Y=np.array([[rnd(S*F(x,j,1),True) for x in k] for j in range(2)],dtype=np.int64)
    g=np.array([int(x*S) for x in k],dtype=np.int64)
    U=(181*Y+3999)//4000+np.array([93750000,94850000])[:,None]
    need(U.max()<=320000000 and Y.max()<50*S and U.max()<4*S and R.min()>S)
    def advance(U):
        # U / (.99 R), overflow-free in two stages.
        f=(U*S+R-1)//R
        h=(7*f+f[::-1]+7)//8
        h=(100*h+98)//99-np.array(cut,dtype=np.int64)[:,None]
        need((np.diff(h,axis=1)>=0).all())
        out=U.copy()
        for i in range(2):
            a=np.searchsorted(h[i]+g,Y[i])
            for b in [a-1,a]:
                b=np.clip(b,0,len(k)-1)
                out[i]=np.minimum(out[i],np.maximum(Y[i]-g[b],h[i,b]))
        need((np.diff(out,axis=1)>=0).all())
        return out
    for t in range(4000):
        v=advance(U)
        if (v==U).all():break
        U=v
    else:raise ArithmeticError
    print('Jensen fixed round',t+1,'upper consumption at 36,39,42,45',U[:,::3000*N].tolist())
    np.savetxt('aggregate.dat',U.T,fmt='%d')
    return U
def make(cut,step=10):
    U=agg(cut)
    # step in .001/N units
    levels=[Q(36000*N+i,1000*N) for i in range(0,9000*N+1,step)]
    grid=[S*i//1000 for i in range(1,30)]
    while grid[-1]<180*S:grid.append(round(grid[-1]*Q('1.035')))
    if N==2:grid=sorted(grid+[(x+y)//2 for x,y in zip(grid,grid[1:])])
    need(all(x<y for x,y in zip(grid,grid[1:])))
    with open('floors.in','w') as f:
        print(len(levels),len(grid),5000,file=f)
        print(*grid,file=f)
        for m,k in enumerate(levels):
            js=[bisect_right(levels,F(k,j,0)-Q(int(U[j,m*step]),S))-1 for j in range(2)]
            need(min(js)>=0)
            print(*js,*[price(k,j,True)[0] for j in range(2)],*[price(k,j)[1] for j in range(2)],file=f)
if __name__=='__main__':make([0,0])
