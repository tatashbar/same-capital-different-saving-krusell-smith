from build import *
import numpy as np
m=Q('36.23')
def makeU(H,bounds):
    h=Q(H)
    lev=[h]
    while h>m:
        step=Q(1,20) if h<=45 else Q(1,10) if h<=65 else Q(1,2)
        if h-step<=m: break
        h=h-step
        lev.append(h)
    grid=[i*S//500 for i in range(3001)]+[i*S//100 for i in range(601,2001)]+[i*S//10 for i in range(201,1001)]+[i*S//5 for i in range(501,1201)]
    inp=[len(grid),len(lev),*grid]
    for r,h in enumerate(lev):
        for j in range(2):
            q=max(min(h,b)+Q((d,e)[j],10**6) for a,b,d,e in bounds if a<h)
            target=max(0,min(r-1,bisect_right([-t for t in lev],-q)-1))
            k=lev[target]
            need(k>=q or k==H)
            inp.extend([target,*[price(k,i)[0] for i in range(2)],*[price(k,i,True)[1] for i in range(2)]])
    rows=run(['./multi'],input=' '.join(map(str,inp))+'\n',text=True,stdout=-1,check=True).stdout
    tab=np.fromstring(rows,dtype=np.int64,sep=' ').reshape(len(lev),-1,5)
    need(h>m and np.all(np.diff(tab,axis=1)>=0))
    return lev,tab
mass=list(map(Q,['.1','.9','.04','.96']))
rev=[[mass[i]*P[i][j]/mass[j]*8/(7 if i//2==j//2 else 1) for i in range(4)] for j in range(4)]
need(all(row[k]+row[k+1]==1 for row in rev for k in (0,2)))
Z=10**12
def transfer(H,bounds,n=2000):
    lev,tab=makeU(H,bounds)
    s=tab[0,:,0]
    kgrid=np.arange(n+1,dtype=np.int64)
    moves=[]
    for i in range(4):
        L=[]
        for h,q,u in zip(lev,lev[1:]+[m],tab):
            need(h>=q)
            x=kgrid*price(q if i%2 else h,i//2)[0]//100+(i%2)*price(q,i//2)[1]
            idx=np.searchsorted(s+u[:,1+i],x,side='right')-1
            need(np.min(idx)>=0 and np.max(idx)+1<len(s))
            a=np.maximum(s[idx],np.where(idx+1<len(s),x-u[np.minimum(idx+1,len(s)-1),i+1],0))
            L.append(np.minimum(n,a//(S//100)))
        moves.append(np.min(L,axis=0))
        
    need(n<=2000 and np.min(moves)>=0 and np.min(np.diff(moves,axis=1))>=0)
    return np.array(moves)
def cdf(moves,T=500):
    n=moves.shape[1]-1
    look=[np.searchsorted(arr,np.arange(n+1),side='right') for arr in moves]
    D=np.full((4,n+2),Z,dtype=np.int64)
    D[:,0]=0
    for t in range(T):
        Y=[D[i,l] for i,l in enumerate(look)]
        def mix(j,v):
            h=rev[j][v]
            u,w=h.numerator,h.denominator
            need(w<=1000000 and 0<=u<=w)
            return (u*Y[v]+(w-u)*Y[v+1]+w-1)//w
        D[:,1:]=np.stack([np.maximum(mix(j,0),mix(j,2)) for j in range(4)])
    return D[:,1:]
