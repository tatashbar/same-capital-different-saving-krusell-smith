from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'mid_lead'))
from interval import *

from pathlib import Path
check(Q('1.052591253397')**25<Q('1.01')**25*Q(16,15)**16<Q('1.052591253398')**25)
A=[B('.99'),B('1.052591253397','1.052591253398')]
d=[B('.035'),B('.037')]
def logpoint(r):
    l,h=3*S,4*S
    while h-l>1:
        t=(l+h)//2
        if ep(t).u<r*S:l=t
        else:h=t
    check(ep(l).u<r*S<ep(h+100).l)
    return B.raw(l,h+100)
z=logpoint(Q('42.46'))
delta=d[0]*(z-logpoint(Q('36.61')))

gap=z-logpoint(Q('36.61'))
L=[[59872212,20053678],[69807530,20850753]]
L0=[[57469572,19129719],[67000266,19889494]]
cap=[[79,18],[157,27]]
M=360;H=240
def tilt(i,j):return 16000+(11+4*i)*((7 if i else 1)-8*j)
def T(i,j,y,p,deriv):
    s=A[j]*E(-lam*y)
    r=beta*(D+alpha*s)
    f=E(d[j]*(z-y)-(1-j)*p)
    l=B(Q(L[i][j],10**12))*E(-y)
    t=(D+s-f-l)/r
    if not deriv:return t
    rp=-lam*beta*alpha*s
    dy=(-lam*s+d[j]*f+l-t*rp)/r
    yy=(lam*lam*s-d[j]*d[j]*f-l+lam*t*rp-2*rp*dy)/r
    if y.u-y.l<S//100:check((f/r*(-d[j]-rp/r)).subset(B('-.03','.03')))
    return dy,yy,f/r
def front(i,x,p):
    u=d[i]*(z-x)-(1-i)*p
    a=D*E(-u)
    b=A[i]*E(-u-lam*x)
    return x+u,a,b
wt=[[B(Q((7 if i==j else 1)*tilt(i,j)**2,8*16000**2)) for j in range(2)] for i in range(2)]
def reward(i,x,p):
    y,a,b=front(i,x,p)
    v=(a+b-1-sum(wt[i][j]*T(i,j,y,p,False) for j in range(2))).l
    g=d[i]*a+(d[i]-lam)*b-(1-d[i])*sum(wt[i][j]*T(i,j,y,p,True)[0] for j in range(2))
    a=a+b+sum(wt[i][j]*T(i,j,y,p,True)[0] for j in range(2))
    return v,g,a,T(i,i,x,p,True)[2]
def derivatives():
    p=B.raw(delta.l,B('.00519').u)
    check(ep(358*S//100).u<Q('36.23')*S and ep(394*S//100).l>Q('50.9')*S)
    spans=[[10*S,-10*S] for j in range(4)]
    for n in range(3580,3940):
        x=B(Q(n,1000),Q(n+1,1000))
        for i in (0,1):
            y,a,b=front(i,x,p)
            check(y.subset(B('3.58','3.94')))
            da=a+b
            hx=-d[i]*a+(lam-d[i])*b
            ap=-hx
            hxx=-d[i]*d[i]*a-(lam-d[i])*(lam-d[i])*b
            yy=-D*E(B('-.36'))
            for j in (0,1):
                dy,dyy,_=T(i,j,y,p,True)
                hxx+=wt[i][j]*dyy*(1-d[i])*(1-d[i])
                ap+=wt[i][j]*dyy*(1-d[i])
                da+=wt[i][j]*dy
                hx+=wt[i][j]*dy*(1-d[i])
                _,dd,w=T(i,j,x,p,True)
                yy+=wt[i][j]*dd
                check(w.subset(B('.994','1.004')))
            check(hxx.u<0 and ap.subset(B('-.02','.02')))
            if 3599<=n<=3749:check(hx.subset(B('-.00066','.00066')))
            for row,t in zip(spans,[da,hx,w,yy]):
                row[0]=min(row[0],t.l);row[1]=max(row[1],t.u)
    for i in (0,1):
        for j in (0,1):
            check(T(i,j,B('3.58','3.94'),p,True)[1].u<S//5)
    print('derivatives at scale',S,spans,flush=True)
    for row,box in zip(spans,[B('1.046','1.052'),B('-.00102','.00102'),B('.992','1.007'),B('-3','-.1')]):
        check(B.raw(*row).subset(box))


