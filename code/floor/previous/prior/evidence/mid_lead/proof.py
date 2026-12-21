from interval import *
from groups import L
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
M=4000;DUR=9
def tilt(i,j):return 4000+3*((7 if i else 1)-8*j)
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
    return dy,yy,f/r
def front(i,x,p):
    u=d[i]*(z-x)-(1-i)*p
    a=D*E(-u)
    b=A[i]*E(-u-lam*x)
    return x+u,a,b
wt=[[B(Q((7 if i==j else 1)*tilt(i,j)**2,8*4000**2)) for j in range(2)] for i in range(2)]
def reward(i,x,p):
    y,a,b=front(i,x,p)
    v=(a+b-1-sum(wt[i][j]*T(i,j,y,p,False) for j in range(2))).l
    g=d[i]*a+(d[i]-lam)*b-(1-d[i])*sum(wt[i][j]*T(i,j,y,p,True)[0] for j in range(2))
    return v,g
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
            hxx=-d[i]*d[i]*a-(lam-d[i])*(lam-d[i])*b
            yy=-D*E(B('-.36'))
            for j in (0,1):
                dy,dyy,_=T(i,j,y,p,True)
                hxx+=wt[i][j]*dyy*(1-d[i])*(1-d[i])
                da+=wt[i][j]*dy
                hx+=wt[i][j]*dy*(1-d[i])
                _,dd,w=T(i,j,x,p,True)
                yy+=wt[i][j]*dd
                check(w.subset(B('.994','1.004')))
            check(hxx.u<0)
            if 3599<=n<=3749:check(hx.subset(B('-.00066','.00066')))
            for row,t in zip(spans,[da,hx,w,yy]):
                row[0]=min(row[0],t.l);row[1]=max(row[1],t.u)
    for i in (0,1):
        for j in (0,1):
            check(T(i,j,B('3.58','3.94'),p,True)[1].u<S//5)
    print('derivatives at scale',S,spans,flush=True)
    for row,box in zip(spans,[B('1.046','1.052'),B('-.00102','.00102'),B('.992','1.007'),B('-3','-.1')]):
        check(B.raw(*row).subset(box))

def edges(n):
    u,k=divmod(n,M+1)
    age,i=divmod(u,2)
    t=k*(965-2*i)+(1-i)*35*M
    lo,rem=divmod(t,1000)
    for j in (0,1):
        a=min(age+1,DUR-1) if i==j else 0
        for l,w in [(lo,1000-rem),(lo+1,rem)]:
            if w==0:continue
            check(0<=l<=M)
            yield (2*a+j)*(M+1)+l,w*(7 if i==j else 1),tilt(i,j)**2,t-1000*l
def scan(name,p):
    data=[tuple(map(int,l.split())) for l in Path(name+'.txt').read_text().splitlines()]
    check(len(data)==2*DUR*(M+1))
    check(p.u<=519*S//100000 and p.l>0 and z.u<375*S//100 and (z-p/d[0]).l>3599*S//1000)
    R=[[reward(i,z-p*B(Q(k,M))/d[0],p) for k in range(M+1)] for i in range(2)]
    P=[sum(w*data[m][3] for m,w,r,t in edges(n)) for n in range(len(data))]
    G=10**40;C=F=Emax=0
    for n,(h,b,c,v) in enumerate(data):
        check(h>=0)
        u,k=divmod(n,M+1);i=u%2
        val,grad=R[i][k]
        err=B(Q(v,10**12))-B(Q((965-2*i)*P[n],8000*10**15))-B(Q(h,1000))*grad
        Emax=max(Emax,err.u,-err.l)
        gb=gc=noise=cost=0
        for m,w,r,t in edges(n):
            j,x,y,eta=data[m]
            gb+=w*(x-b);gc+=w*(y-c)
            noise+=w*t*eta
            f=max(abs(500*(1052*j*16000000-994*h*r)-P[m]),abs(500*(1046*j*16000000-1004*h*r)-P[m]))
            cost+=w*f*f;F=max(F,f)
        G=min(G,gb+8000*h*val*10**9//S+(-noise*(p.u if noise>=0 else p.l))//(140000*S))
        C=max(C,gc-((-cost)//(8*10**12)**2))
    G=Q(G,8*10**9)-Q(360000*Emax,S)
    C=Q(C,8*10**9)
    print(name,G,C,Q(F,8*10**15),Emax,flush=True)
    return G,C,Q(F,8*10**15)
if __name__=='__main__':
    derivatives()
    for name,p in [('a',delta),('b',B('.00519'))]:
        G,C,F=scan(name,p)
        from math import isqrt
        check(G>0 and C>0 and F>0)
        pair=(isqrt(G*G*10**12//C),G*10**6//F)
        check(pair==((3366388,128410) if name=="a" else (3254796,124742)))
        print("RMS and MAE, millionths of ppm",*pair)

