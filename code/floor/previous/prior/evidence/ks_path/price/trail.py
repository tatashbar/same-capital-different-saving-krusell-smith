from build import *
import numpy as np
m=Q('36.23')
def makeU(H=120,step=Q('.89')):
    h=Q(H)
    lev=[h]
    while h>m:
        lev.append(max(m,h-step))
        h=lev[-1]
    grid=[i*S//500 for i in range(3001)]+[i*S//100 for i in range(601,2001)]+[i*S//10 for i in range(201,1001)]+[i*S//5 for i in range(501,1201)]
    inp=[len(grid),len(lev),*grid]
    for k in [lev[0]]+lev[:-1]:
        inp.extend([*[price(k,i)[0] for i in range(2)],*[price(k,i,True)[1] for i in range(2)]])
    rows=run(['./trail'],input=' '.join(map(str,inp))+'\n',text=True,stdout=-1,check=True).stdout
    return lev,np.fromstring(rows,dtype=np.int64,sep=' ').reshape(len(lev),-1,5)
mass=list(map(Q,['.1','.9','.04','.96']))
rev=[[mass[i]*P[i][j]/mass[j]*8/(7 if i//2==j//2 else 1) for i in range(4)] for j in range(4)]
need(all(row[k]+row[k+1]==1 for row in rev for k in (0,2)))
Z=10**12
need(all(0<=p<=1 and p.denominator*(Z+1)<2**62 for row in rev for p in row))
def transfer(H,n=3000):
    lev,tab=makeU(H)
    s=tab[0,:,0]
    kgrid=np.arange(n+1,dtype=np.int64)
    moves=[]
    for i in range(4):
        L=[]
        for h,q,u in zip(lev,lev[1:]+[m],tab):
            x=kgrid*price(h,i//2)[0]//100+(i%2)*price(q,i//2)[1]
            idx=np.searchsorted(s+u[:,1+i],x,side='right')-1
            a=np.maximum(s[idx],np.where(idx+1<len(s),x-u[np.minimum(idx+1,len(s)-1),i+1],0))
            L.append(np.minimum(n,a//(S//100)))
        moves.append(np.min(L,axis=0))
        print('transfer',i, moves[-1][::500])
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
            return (u*Y[v]+(w-u)*Y[v+1]+w-1)//w
        D[:,1:]=np.stack([np.maximum(mix(j,0),mix(j,2)) for j in range(4)])
    return D[:,1:]
