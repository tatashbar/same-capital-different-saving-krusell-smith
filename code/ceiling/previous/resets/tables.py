"""Emit upper planes, lower curves, child-saving CDFs and exact slope bounds."""
from conditioned import *
from pathlib import Path
from sys import argv
cash=Path(argv[1]).read_text().splitlines()
need(len(cash)==4*151)
slopes=[list(map(int,r.split()))for r in Path(argv[2]).read_text().splitlines()[1:]]
print(len(slopes))
for r in slopes:print(r[0],*r[-2:])
bounds=[(Q(int(a),50),Q(int(b),50),int(c),int(d)) for a,b,c,d in list(csv.reader(open('forecast.csv')))[1:]]
lev,moves,_=determine()
tab=policies(lev,bounds,100)
A=conditional(lev,moves,T=140)
T=np.minimum.accumulate(moves[:,::-1,:],axis=1)[:,::-1,:]
p=[[F(k,i,False)-V(k,i)for k in lev]for i in range(2)]
for h in range(36,51):
    lo=Q(h);hi=min(Q('50.3'),lo+1)
    out=lev.index(hi)
    print(h,rnd(hi*S))
    for v in range(4):
        j=max([0]+[t for t,x in enumerate(p[v//2])if x>=hi])
        q=T[v,j]
        need(np.all(np.diff(q)>=0))
        idx=np.searchsorted(q,np.arange(1,4001),side='left')
        seq=np.r_[0,A[j,v]][idx]
        need(np.all(np.diff(seq)>=0) and seq[-1]<=Z)
        print(*( (seq+9999)//10000 ))
        print(price(lo,v//2,True)[0],price(lo,v//2)[1]*(v%2),price(hi,v//2)[0],price(hi,v//2,True)[1]*(v%2))
        L=cash[(h-36)*10*4+v].split()
        U=tab[out][v]
        need(len(L)%2==0)
        print(len(L)//2,*L)
        print(len(U),*U.ravel())
