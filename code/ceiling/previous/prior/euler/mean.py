"""Check the mean log bound directly from the delayed drift. All arithmetic rational."""
from conditioned import Q, need, F
from functools import lru_cache
from pathlib import Path
from sys import argv
co=[[3086039386405,386476108944,-11665537651,1115200847,-136638177,19624045,-2806123],
    [3108067579326,387250267245,-11725861499,1122473200,-137471681,19862327,-2990069]]
def p(x,i):
    return F(x,i,False)-sum(t*((x-45)/9)**j for j,t in enumerate(co[i]))/10**12-Q(1,10**7)
def logup(x):
    z=(x-1)/(x+1)
    need(0<=z<1)
    return 2*sum(z**(2*i+1)/(2*i+1) for i in range(12))+2*z**25/(25*(1-z*z))
def ceil(x):return -((-x)//1)
L=10**12
data=Path('stock.txt').read_text().splitlines()
f=Q(int(data[0]),L)
table=[tuple(map(int,s.split()))for s in data[1:]]
need(f>0 and all(min(r)>=0 for r in table))
def phi(x,i):
    return sum(t[i+1]*max(Q(0),Q(t[0],8)-x)**2 for t in table)/L
@lru_cache(None)
def terms(n):
    k=Q(n,50)
    obj=5*logup(Q(2))+logup(k/32)+Q(4,10**8)
    upper=[phi(p(k,i),i) for i in range(2)]
    v=[]
    for i in range(2):
        cur=phi(k,i)-Q(sum(t[i+1]for t in table),10**4*L)
        v.append(Q(ceil(L*(obj-cur+(7*upper[i]+upper[1-i])/8)),L))
    return v
best=[(Q(-10),0)]*2
lines=Path(argv[1]).read_text().splitlines()
need(len(lines)==1468)
for n,s in enumerate(lines):
    h,i,d=map(int,s.split())
    need(h==1811+n//2 and i==n%2)
    best[i]=max(best[i],(max(terms(h)[i],terms(h+1)[i])+f*Q(d,10**10),h))
print('Cells',len(lines),'Scaled regime bounds and left stock indices',[(ceil(L*v),h) for v,h in best])
x=sum(t[0]for t in best)/2
print('Mean log K upper in trillionths',ceil(L*x))
need(x<Q('3.689472'))
