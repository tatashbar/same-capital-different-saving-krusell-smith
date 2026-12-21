from floor import *
import csv
from functools import lru_cache
D=10**12
G=list(range(1811,2546))
@lru_cache(None)
def ln(k):
    def cut(t):
        z=(t-1)/(t+1)
        need(0<=z<=Q(1,3))
        return 2*sum(z**(2*i+1)/(2*i+1) for i in range(12))
    return (5*cut(Q(2))+cut(k/32))*D//1
def cells():
    tab=list(csv.reader(open('../ks_path/forecast/forecast.csv')))[1:]
    for n in G[:-1]:
        l,h,d,e=map(int,tab[n-1800])
        need([l,h]==[n,n+1])
        for i,u in enumerate((d,e)):
            low=[50*floor(Q(t,50),i)-Q(5,10**6) for t in (l,h)]
            low=[Q(v*D//1,D) for v in low]
            high=[Q(t)+Q(50*u,10**6) for t in (l,h)]
            need(low[0]<low[1] and high[0]<high[1])
            need(min(high[t]-low[t] for t in (0,1))>0)
            yield i,n,low,high
def vertices(n,low,high):
    for t in (0,1):
        for q in (low[t],high[t]):
            if G[0]<=q<=G[-1]:yield Q(n+t),q
    for a in range(max(G[0],rnd(low[0],True)),min(G[-1],rnd(high[1]))+1):
        lo=max(0,(a-high[0])/(high[1]-high[0]))
        hi=min(1,(a-low[0])/(low[1]-low[0]))
        if lo<=hi:
            for t in (lo,hi):yield Q(n+t),Q(a)
@lru_cache(None)
def rewards(i,n,obj):
    k=Q(n,50)
    if obj=='K':return k
    f=(floor if obj=='N' else pp)(k,i)
    need(36<=f<=53)
    return Q(ln(k)+2-ln(Q(f*D//1,D)),D)+Q(8,10**8)
def cert(path):
    lines=Path(path).read_text().splitlines()
    obj,L=lines[0].split()
    L=Q(int(L),D)
    need(L>=0 and obj in ('K','N','O'))
    V=[list(map(int,l.split())) for l in lines[1:]]
    need(len(V)==2 and all(len(row)==len(G) for row in V))
    def val(i,y):
        j=min(rnd(y),G[-1]-1)
        t=y-j
        return ((1-t)*V[i][j-G[0]]+t*V[i][j+1-G[0]])/D
    best=[-Q(10**6),-Q(10**6)]
    N=0
    for i,n,low,high in cells():
        a,b=[rewards(i,j,obj)-L*Q(ln(Q(j,50)),D) for j in (n,n+1)]
        for k,q in vertices(n,low,high):
            t=k-n
            tot=(1-t)*a+t*b+(7*val(i,q)+val(1-i,q))/8-val(i,k)
            best[i]=max(best[i],tot)
            N+=1
    A=Q(rnd(sum(best)/2*D,True),D)
    return obj,L,A,N
if __name__=='__main__':
    for filename in sys.argv[1:]:
        obj,L,A,N=cert(filename)
        print(filename,N,rnd(L*D),rnd(A*D))
        print([rnd((A+L*Q(x))*10**6,True) for x in ('3.69962','3.710060','3.715','3.72','3.73056')])
