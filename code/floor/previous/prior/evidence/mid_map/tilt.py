"""Constant harmonic tangent in addition to historical-stock conditioning."""
import history as h
from history import Q,check,exp_hi,exp_lo,beta,a,lam,d,e
t=Q('.006')
def w(i,j):
    q=Q(7 if i==j else 1,8)
    return q*(1+(1 if j==0 else -1)*(1-q)*t)**2
for i in (0,1):
    change=0
    for j in (0,1):
        q=Q(7 if i==j else 1,8)
        z=w(i,j)/q
        check(Q('.981')<=z*Q('.992') and z*Q('1.007')<=Q('1.018'))
        change+=abs(w(i,j)-q)
    check(change*Q('.125')<Q('.000349'))
check(Q('1.055463')+Q('.000349')+Q('.000003')<Q('1.056'))
check(Q('.000067')*Q('1.001')/35<Q('.000003'))
check((d*Q('.04')**2+Q('.108')*lam**2)*Q('1.052')+Q('.057')*Q('1.001')+Q('.000003')<Q('.11'))
def bound(x,p,g,b,i,Z,up):
    low,high=(exp_lo,exp_hi) if up else (exp_hi,exp_lo)
    coeff=(e.lo,e.hi) if up else (e.hi,e.lo)
    u=[b*(Z-x)-p,g*(Z-x)][i]
    y=x+u
    H=1-d*low(-u)-[beta,coeff[0]][i]*low(-u-lam*x)
    for j,(A,r,l) in enumerate([(beta,b,p),(coeff[1],g,0)]):
        s=A*high(-lam*y)
        f=low(r*(Z-y)-l)
        loss=Q([[57224,19072],[66715,19830]][i][j],10**9)
        H+=w(i,j)*((d+s-f)/(beta*(d+a*s))-loss*low(-y)/Q('1.004'))
    return H
from history import PP,P,T,N,sqrtup,occupancy
def residual(i,b,g,z,p,m):
    loss=[(7*57224+19072),(66715+7*19830)][i]
    off=Q(loss,8)/Q('50.9')/Q('1.004')
    vals=[];grad=Q(0)
    for k in range(3580,3941):
        x=Q(k,1000)
        hi=bound(x,p,g,b,i,z,True)
        lo=bound(x,p,g,b,i,z,False)
        check(lo<=hi)
        if vals:
            grad=max(grad,1000*(hi-prevlo),1000*(prevhi-lo))
        vals.append((-hi*PP-Q(55,4))//1)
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
                v=8*w*(start[h][n]*(1056*x)**2+end[h][n]*(1018*x)**2)
                for k in range(11):
                    cost[k]+=v*(k if hit else 10)**2
                for j in (0,1):
                    y=l[j][nxt[i][t]]
                    w1=w*(7 if i==j else 1)*hist[h][n]
                    for k in range(11):
                        u=x*(k if hit else 10)
                        r=y*(10 if j==i else k)
                        cost[k]+=w1*max((1056*r-981*u)**2,(1039*r-1018*u)**2)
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
        v=switches(b,g,z,t,m=30000)
        print('Fitted coefficients, rational spread',t,'floors in ppb before rounding correction',v,flush=True)
        print('Floor after rounding correction',max(v)-1,'ppb',flush=True)
if __name__=='__main__':
    fitted()
