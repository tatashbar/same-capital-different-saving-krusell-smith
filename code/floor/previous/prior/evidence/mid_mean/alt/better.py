"""Exact verifier of conditional stationary mean bound."""
import sys
sys.path.insert(0,'../../ks_path/forecast')
from build import *
import numpy as np
from pathlib import Path
def logup(t):
    z=(t-1)/(t+1)
    need(0<=z<1)
    return 2*sum(z**(2*i+1)/(2*i+1) for i in range(12))+2*z**25/(25*(1-z*z))
def ln(k):
    return 5*logup(Q(2))+logup(k/32)
grid=[0]
def verify(curves,filename):
    rows=Path(filename).read_text().splitlines()
    step,factor=map(int,rows[0].split())
    need(0<factor<10**7 and 0<step<=2*S and S%100==0)
    factor=Q(factor,10**6)
    cols=list(zip(*(list(map(int,s.split())) for s in rows[1:])))
    n=len(rows)-2
    need(len(cols)==4 and n*step<=300*S and len(curves)>=4*745)
    for v in cols:
        need(len(v)==n+1)
        diff=[x-y for x,y in zip(v[1:],v)]
        need(0<=min(diff) and max(diff)<=step and diff==sorted(diff))
    need(D==11520)
    pv=[[sum(w*x for w,x in zip(row,u)) for u in zip(*cols)] for row in W]
    def val(row,a):
        t,u=divmod(a,step)
        if t>=n:v=row[-1]+D*(a-step*n)
        else:v=row[t]-((row[t]-row[t+1])*u//step)
        return -(-v//D)
    need(step%10**6==0)
    asset=np.arange(n+1,dtype=np.int64)*(step//10**6)
    out=[]
    for h in range(1811,2545):
        k=Q(h,50);j=k+Q(1,50)
        row=[]
        for i,m in enumerate([10,4]):
            r=price(k,i,True)[0]
            y=price(j,i,True)[1]
            cap=(100*S-99*r)//10000
            need(-100000<cap<100000)
            gaps=[]
            for e in (0,1):
                c=2*i+e
                zz=iter(map(int,curves[4*(h-1800)+c].split()))
                low=Line(list(zip(zz,zz)))
                low.lowercheck()
                v=cols[c]
                a=pv[c]
                cash=[(r*t*step+S-1)//S+e*y for t in range(n+1)]
                data=[(x,low.down(x),u) for x,u in zip(cash,v)]
                mat=[[val(a,x-(1000-alpha)*q//1000)-u for x,q,u in data] for alpha in grid]
                need(all(max(map(abs,w))<10**12 for w in mat))
                gaps.append(np.array(mat,dtype=np.int64))
            lo=np.full(len(grid),-100000,dtype=np.int64)
            hi=np.full(len(grid),cap,dtype=np.int64)
            for it in range(20):
                mid=(lo+hi+1)//2
                M,N=[gap+mid[:,None]*asset for gap in gaps]
                mask=m*asset[M.argmax(axis=1)]+(100-m)*asset[N.argmax(axis=1)]>200*(h+(mid<0))
                hi=np.where(mask,mid,hi);lo=np.where(mask,lo,mid)
            need(min(mid)>=-100000 and max(mid)<=cap)
            vals=m*M.max(axis=1)+(100-m)*N.max(axis=1)-200*(h+(mid<0))*mid
            row.append([factor*Q(int(v),100*S) for v in vals])
        out.append([ln(j),j,*[x[0] for x in row]])
    return out
def run(path,file,mode):
    rows=verify(Path(path).read_text().splitlines(),file)
    C=[max(row[mode]+(40 if mode else 1)*row[i] for row in rows) for i in (2,3)]
    print(path,file,*[rnd(c*10**6,True) for c in C],rnd(sum(C)*500000,True))
if __name__=='__main__':
    for i,name in enumerate(['betterX.txt','betterK.txt']):
        run('../../mid_bridge/cash.dat',name,i)
