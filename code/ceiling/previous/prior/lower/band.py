"""Conditional CDF plus projected lower policies, including own-step feedback."""
from cash import *
import numpy as np,csv
from functools import lru_cache
S0=10**8
mass=list(map(Q,['.1','.9','.04','.96']))
def tables():
    curves=[np.fromstring(x,dtype=np.int64,sep=' ').reshape(-1,2) for x in open('cash.dat').readlines()]
    need(len(curves)==151*4)
    for c in curves:
        need(np.all(c>=0) and np.max(c)<1000*S and np.all(c[0]==0) and np.all(np.diff(c,axis=0)>0))
    return curves
def h_interp(w,cash):
    x,y=w.T; z=np.searchsorted(x,cash,side='right')-1
    need(np.min(z)>=0 and np.max(z)+1<len(x))
    need(int((cash-x[z]).max())*int((y[z+1]-y[z]).max())<2**62)
    return y[z]+(cash-x[z])*(y[z+1]-y[z])//(x[z+1]-x[z])
@lru_cache(None)
def ceil_p(b,i):
    k=Q(b,1000)
    return p(k,i)+Q(1,S)
def compute(lev,dist,fname='new.csv',D=200):
    c=tables()
    J=(dist+10**4-1)//10**4
    M=np.diff(J,axis=2,prepend=0)
    need(np.min(M)>=0 and np.all(M.sum(axis=2)==S0) and M.shape==(len(lev),4,D*20+1))
    neg=[-l for l in lev]
    X=np.arange(D*20+1)
    cells=[]
    for t in range(1800,rnd(lev[0]*50,True)):
        l,h=Q(t,50),Q(t+1,50)
        row=[t,t+1]
        idx=max(0,bisect_right(neg,-h)-1)
        for i in range(2):
            r=price(h,i)[0]
            y=price(l,i)[1]
            u=Q('.9964')*output_bounds(l,i)[1]-Q('.03475')*l
            slope=Q('.9964')*alpha*output_bounds(l,i)[1]/l-Q('.03475')
            u+=max(0,slope*(h-l))
            def test(b):
                q=Q(b,1000)
                j=min(149,b//100-360)
                s=Q(360+j,10);e=s+Q(1,10)
                need(s<=q<=e)
                w=rnd((q**8-s**8)/(e**8-s**8)*S)
                g=[]
                out=u
                for a in (0,1):
                    v=2*i+a
                    cash=r*X//D+a*y
                    ca=h_interp(c[4*j+v],cash);cb=h_interp(c[4*j+4+v],cash)
                    val=((S-w)*ca+w*cb)//S-(r*X+100*D-1)//(100*D)
                    need(np.max(ca)<5*S and np.max(cb)<5*S)
                    val=np.maximum.accumulate(val)
                    need(np.min(val)>=-1 and np.max(val)<5*S)
                    g.append(val)
                    out-=mass[v]*Q(int(M[idx,v]@val),S0*S)
                if l>43:
                    # Enforce E[min(a,18)] >= l - 37.1 via concave chords.
                    for lam in range(5,41,2):
                        weight=lam*(S//1000)
                        need(weight%D==0)
                        alt=u-Q(weight,S)*(l-Q('37.1'))
                        for a in (0,1):
                            z=g[a]-np.minimum(X,18*D)*(weight//D)
                            z[:18*D]=np.minimum(z[:18*D],z[18*D])
                            z=np.maximum.accumulate(z)
                            need(np.max(np.abs(z))<6*S)
                            alt-=mass[2*i+a]*Q(int(M[idx,2*i+a]@z),S0*S)
                        out=min(out,alt)
                return max(ceil_p(b,i)-l,out)
            b=t*20
            # At maximal increment look one step forward using q>=p_i(b).
            d0=test(b)
            # A candidate b always gives a valid bound. Round down its threshold.
            x=min(51000,b+max(0,rnd((l+d0-ceil_p(b,i))*990)))
            d1=test(x)
            row.append(rnd(min(d0,d1)*10**6,True))
        cells.append(row)
    with open(fname,'w') as f:
        print('l50,r50,B_micro,G_micro',file=f)
        for z in cells: print(*z,sep=',',file=f)
    top=max(Q(h,50)+Q(max(d,e),10**6) for l,h,d,e in cells if max(d,e)>=0)
    print('max landing',top,'ceiling',Q(rnd(top*10,True),10),flush=True)
    for t in [1812,1850,1900,2000,2100,2200,2300,2400,2500]:
        if t-1800>=len(cells):continue
        k=Q(t,50);z=cells[t-1800]
        print(t,*z[2:],*[rnd((k+Q(z[i+2],10**6)-p(k,i))/k*10**6,True) for i in (0,1)])
    return min(lev[0],Q(rnd(top*10,True),10))
def read(path):
    with open(path) as f: return [list(map(int,row)) for row in list(csv.reader(f))[1:]]
if __name__=='__main__':
    import conditioned as tail
    height=Q('50.9')
    for n in range(3):
        path='forecast.csv' if n==0 else 'improved.csv'
        lev,moves,_=tail.determine(path,H=height,steps=160,D=200)
        cdf=tail.conditional(lev,moves,T=140)
        new=compute(lev,cdf,'step.csv')
        old=read(path)
        with open('improved.csv','w') as f:
            print('l50,r50,B_micro,G_micro',file=f)
            fresh=read('step.csv')
            for prev,row in zip(old,fresh+old[len(fresh):]):
                need(prev[:2]==row[:2])
                print(*[min(a,b) for a,b in zip(prev,row)],sep=',',file=f)
        height=new
    print('Final stock height',height)
    print('Improved increments in millionths')
    for l,h,d,e in read('improved.csv'):
        if l in [1811,1850,1900,2000,2100,2200,2300,2400,2500]:
            print(l,h,d,e)
