"""Rational lower tests using an auxiliary forecast initialized in the past."""
from pathlib import Path
from fractions import Fraction as Q
from math import isqrt
from functools import lru_cache
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'ix_paths'))
import verify as e
from verify import check,exp_lo,exp_hi,beta,lam,a,d
e.lo=Q('1.052591253397');e.hi=Q('1.052591253398')
check(e.lo**25<Q('1.01')**25*Q(16,15)**16<e.hi**25)
PP=10**9
P=10**16
T=290;N=140
def sqrtup(q):
    check(q>=0)
    return Q(isqrt(q.numerator*10**20//q.denominator)+1,10**10)
def lower(x,p,g,b,i,Z):
    u=[b*(Z-x)-p,g*(Z-x)][i]
    y=x+u
    h=1-d*exp_hi(-u)-[beta,e.hi][i]*exp_hi(-u-lam*x)
    for j,(A,r,t) in enumerate([(beta,b,p),(e.lo,g,0)]):
        w=Q(7 if i==j else 1,8)
        s=A*exp_lo(-lam*y)
        f=exp_hi(r*(Z-y)-t)
        h+=w*(d+s-f)/(beta*(d+a*s))
    return h
@lru_cache(maxsize=2)
def occupancy(b,g,m):
    y=range(m+1)
    nxt=[[round((1-d)*k+(m*b if i==0 else 0)) for k in y] for i,d in enumerate((b,g))]
    check(all(0<=t<=m for row in nxt for t in row))
    mass=[[0]*(m+1) for _ in range(2)]
    mass[0][m//2]=mass[1][m//2]=P//2
    hist=[[0]*(m+1) for _ in range(2)]
    for n in range(T+N):
        if n==T:start=mass
        if n==T+N-1:break
        if n>=T:hist=[[x+y for x,y in zip(v,w)] for v,w in zip(hist,mass)]
        a,c=[[0]*(m+1) for _ in range(2)]
        for w,h,t in zip(mass,nxt,(a,c)):
            for j,u in zip(h,w):t[j]+=u
        mass=[[(7*x+y)//8 for x,y in zip(a,c)],[(x+7*y)//8 for x,y in zip(a,c)]]
    return nxt,start,hist,mass
def residual(i,b,g,z,p,m):
    loss=[(7*57224+19072),(66715+7*19830)][i]
    off=Q(loss,8)/Q('50.9')/Q('1.004')
    vals=[];grad=Q(0)
    for k in range(3580,3941):
        x=Q(k,1000)
        hi=e.upper(x,p,g,b,i,z)
        lo=lower(x,p,g,b,i,z)
        check(lo<=hi)
        if vals:
            grad=max(grad,1000*(hi-prevlo),1000*(prevhi-lo))
        vals.append((off-hi*PP-Q(55,4))//1)
        prevlo,prevhi=lo,hi
    grad+=Q('.00011')
    r=[]
    q=1000*z;step=1000*p/(b*m)
    A=q.numerator*step.denominator
    B=step.numerator*q.denominator
    C=q.denominator*step.denominator
    for n in range(m+1):
        k,u=divmod(A-B*n,C);j=k-3580
        check(0<=j<len(vals)-1)
        r.append(((C-u)*vals[j]+u*vals[j+1])//C)
    return r,grad
def score(b,g,z,p,m=5000):
    check(Q('.034')<=b<=Q('.036') and Q('.037')<=g<=Q('.039'))
    check(Q('3.74')<=z<=Q('3.8') and Q('.003')<=p<=Q('.0065') and z-p/b>=Q('3.58'))
    nxt,start,hist,end=occupancy(b,g,m)
    (r0,L0),(r1,L1)=[residual(i,b,g,z,p,m) for i in (0,1)]
    L=max(L0,L1)
    l=[[max(0,x) for x in row] for row in (r0,r1)]
    ell=max(max(row) for row in l)
    if not ell:return 0
    gain=cost=0
    for i in (0,1):
        for n,x in enumerate(l[i]):
            gain+=(hist[i][n]+end[i][n])*x*x
            cost+=8*(start[i][n]*(1056*x)**2+end[i][n]*(1007*x)**2)
            for j in (0,1):
                y=l[j][nxt[i][n]]
                cost+=(7 if i==j else 1)*hist[i][n]*max((1056*y-992*x)**2,(1039*y-1007*x)**2)
    missing=lambda t,r:t*P-sum(sum(x) for x in r)
    miss=missing(N-1,hist)+missing(1,end)
    cost+=8*(miss+missing(1,start))*(1056*ell)**2
    check(miss>=0 and cost>0)
    G=Q(gain,P*N)
    B=sqrtup(Q((N+1)*cost,P*N*N*8*10**6))
    A=L*sqrtup(Q(gain+miss*ell*ell,P*N))
    drop=Q('.36')*(1-b)**T+p/(2*b*b*m)
    v=(G/PP-drop*A)/(B+A/b)
    return max(0,v*PP//1)
def switches(b,g,z,p,m=5000):
    check(Q('.034')<=b<=Q('.036') and Q('.037')<=g<=Q('.039'))
    check(Q('3.74')<=z<=Q('3.8') and Q('.003')<=p<=Q('.0065') and z-p/b>=Q('3.58'))
    nxt,start,hist,end=occupancy(b,g,m)
    (r0,L0),(r1,L1)=[residual(i,b,g,z,p,m) for i in (0,1)]
    L=max(L0,L1)
    l=[[max(0,x) for x in row] for row in (r0,r1)]
    ell=10*max(max(row) for row in l)
    if not ell:return 0
    gain=[0]*2;cost=[0]*11
    for h in (0,1):
        for n,t in enumerate(nxt[h]):
            for i in (0,1):
                w=7 if i==h else 1
                x=l[i][t]
                hit=i!=h
                gain[hit]+=w*(hist[h][n]+end[h][n])*x*x
                v=8*w*(start[h][n]*(1056*x)**2+end[h][n]*(1007*x)**2)
                for k in range(11):
                    cost[k]+=v*(k if hit else 10)**2
                for j in (0,1):
                    y=l[j][nxt[i][t]]
                    w1=w*(7 if i==j else 1)*hist[h][n]
                    for k in range(11):
                        u=x*(k if hit else 10)
                        r=y*(10 if j==i else k)
                        cost[k]+=w1*max((1056*r-992*u)**2,(1039*r-1007*u)**2)
    missing=lambda t,r:t*P-sum(sum(x) for x in r)
    miss=missing(N-1,hist)+missing(1,end)
    check(miss>=0)
    drop=Q('.36')*(1-b)**T+p/(2*b*b*m)
    out=[]
    for k in range(11):
        num=cost[k]+64*(miss+missing(1,start))*(1056*ell)**2
        G=Q(10*gain[0]+k*gain[1],8*P*N)
        B=sqrtup(Q((N+1)*num,P*N*N*64*10**6))
        A=L*sqrtup(Q(100*gain[0]+k*k*gain[1]+8*miss*ell*ell,8*P*N))
        v=(G/PP-drop*A)/(B+A/b)
        out.append(max(0,v*PP//1))
    return out
def fitted():
    z=Q('3.748562456275')
    p=Q('.005188436020')
    b=Q('.035');g=Q('.037')
    u=Q(1,10**12)
    check(exp_hi(z-u)<Q('42.46')<exp_lo(z+u))
    x=z-p/b
    check(exp_hi(x-u/b)<Q('36.61')<exp_lo(x+u/b))
    for t in (p,Q('.005190')):
        v=switches(b,g,z,t,m=20000)
        print('Fitted coefficients, rational spread',t,'floors in ppb before rounding correction',v,flush=True)
        print('Floor after rounding correction',max(v)-1,'ppb',flush=True)
if __name__=='__main__':
    fitted()
