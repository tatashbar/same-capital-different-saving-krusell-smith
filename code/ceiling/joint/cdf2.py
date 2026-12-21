from conditioned import *
import sys
N=int(sys.argv[1]); assert 200%N==0
lev,moves,_=determine(filename='improved.csv',H=Q('50.3'),steps=160)
A=conditional(lev,moves,T=140)
T=np.minimum.accumulate(moves[:,::-1,:],axis=1)[:,::-1,:]
p=[[F(k,i,False)-V(k,i)for k in lev]for i in range(2)]
for h in range(1811,2515):
    hi=Q(h+1,50)
    arr=[]
    for v in range(4):
        j=max([0]+[t for t,x in enumerate(p[v//2])if x>=hi])
        q=T[v,j]
        need(np.all(np.diff(q)>=0))
        seq=[]
        for n in range(1,20*N+1):
            z=np.searchsorted(q,(200//N)*n,side='left')
            b=(int(A[j,v,z-1])+9999)//10000 if z else 0
            need(0<=b<=S)
            seq.append(b)
        need(seq==sorted(seq))
        arr.extend(seq)
    print(*arr)
