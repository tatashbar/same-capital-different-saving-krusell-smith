from header import *
from bound import upper
off=[list(map(int,l.split())) for l in Path(__file__).with_name('witness.txt').read_text().splitlines()]
h=len(off)
check(h==12)
low=3598*S//1000;hi=3752*S//1000;step=S//500
r=B('0','.000086'); extra=B('.0000000007')
def row(j,k):return min(h-2,(j//2+1)*2)+k if k==j%2 else k
def knot(k):return B.raw(low+k*step,low+k*step)
def adjust(j,x):
    check(low<=x.l<=x.u<=hi)
    a=min(76,(x.l-low)//step);b=min(76,(x.u-low)//step)
    vals=[]
    for t in range(a,b+1):
        k=low+t*step
        sl=(off[j][t+1]-off[j][t])*S//2000000
        vals.append(B.raw(off[j][t]*100000,off[j][t]*100000)+B.raw(sl,sl)*B.raw(max(x.l,k)-k,min(x.u,k+step)-k))
    return B.raw(min(u.l for u in vals),max(u.u for u in vals))
def growth(j,x,b):
    return d[j%2]*(z[j%2]-x)+adjust(j,x)+b
def nextlog(j,x):
    return x+growth(j,x,B(0))
def harmonic(j,x):
    i=j%2; g=growth(j,x,B(0));y=x+g
    s=E(-lam*x);t=E(-lam*y)
    h=1-(D+a[i]*s)*E(-g)
    v=B(0)
    for k in (0,1):
        u=growth(row(j,k),y,extra)
        c=D+a[k]*t-E(u)-L[i][k]*E(-y)
        v+=w[i==k]*(beta*(D+alpha*a[k]*t)/c)
    return h+B(1)/v
m={}
def test(key,v):m[key]=min(m.get(key,v.l),v.l)
for j in range(h):
    check(len(off[j])==78 and min(off[j])>=-40000 and max(off[j])<=60000)
    check(max(abs(b-a) for a,b in zip(off[j],off[j][1:]))<=8000)
    check(growth(j,knot(0),r).l>0 and growth(j,knot(77),r).u<0)
    for k in range(77):
        x=knot(k); y=nextlog(j,x)
        slope=1-d[j%2]+B(Q(off[j][k+1]-off[j][k],2000000))
        for t in range(4):
            l=x.l+t*step//4
            test('H',harmonic(j,B.raw(l,l)))
        for n in range(max(1,(y.l-low)//step),min(77,(y.u-low)//step+3)):
            dx=(knot(n)-y)/slope
            if dx.u<0 or dx.l>step:continue
            pt=x+B.raw(max(dx.l,0),min(dx.u,step))
            test('H',harmonic(j,pt))
    test('H',harmonic(j,knot(77)))
print('minimum harmonic knot enclosure',m,flush=True)
check(m['H']>S*6//(100*8*2000**2))
rmse=upper(off,[(v.l,v.u) for v in z])
def run_aggregate():
    def poly(coeff,x):
        s=B(0)
        for c in reversed(coeff):s=s*x+c
        return s
    for t in range(35980,37520):
        x=B(Q(t,10000),Q(t+1,10000))
        k=E(x)
        for i in (0,1):
            g=[growth(j,x,r) for j in range(i,h,2)]
            f=B.raw(min(u.l for u in g),max(u.u for u in g))
            move=(E(f)-1)*k
            C=k*(D-1+a[i]*E(-lam*x))-move
            F=k*(D+a[i]*E(-lam*x));M=B([".9",".96"][i])
            Y=B(".64")*a[i]*E(alpha*x)/M
            R=D+alpha*a[i]*E(-lam*x)
            check(R.subset(B("1","1.014")) and Y.subset(B("2.55","2.76")))
            check((B(".04")+(C-B(".04")*F)/(Y*B.raw(M.l,S))).subset(B(".46",[".54",".513"][i])))
            test(('transfer',i),poly(T[i],(k-45)/9)/10**12-C)
            test(('V',i),poly(V[i],(k-44)/10)/10**7-C)
            for n in range((k.l*50-1)//S,k.u*50//S+1):test(('U',i),U[n][i]-move)
    print('aggregate and harmonic minima',m,flush=True)
    check(min(m.values())>0)
run_aggregate()
def constants():
    lo=knot(0);hi=knot(77);box=B.raw(lo.l,hi.u)
    dd=B('-.00004','.000146001')
    S0,S1=Q('0.0895'),Q('.106')
    for j in (0,1):
        check((a[j]*E(-lam*box)).subset(B(S0,S1)))
        check((d[j]*(z[j]-box)+dd).subset(B('-.0054','.0058')))
    check(E(B('-.0054','.0058')).subset(B('.994','1.006')))
    R0,R1=Q('.997'),Q('1.004')
    check(Q('.99')*(Q('.975')+Q('.36')*S0)>R0)
    check(Q('.99')*(Q('.975')+Q('.36')*S1)<R1)
    check(Q('.000072')/36<Q('.000003'))
    check(Q('.975')+S0-Q('1.006')-Q('.000003')>Q('.057'))
    check(Q('.975')+S1-Q('.994')<=Q('.087'))
    check(Q('.087')/R0<Q('.088'))
    fac=(a[1]-a[0])*E(-lam*box)
    gu=d[1]*z[1]-d[0]*z[0]-(d[1]-d[0])*box+B('-.0001','.0001')
    check(fac.subset(B('.0055','.0064')))
    check(gu.subset(B('.0050','.0057')))
    check(Q('.0064')-Q('.994')*Q('.0050')+Q('.000003')<Q('.0015'))
    check(Q('1.006')*Q('.0057')+Q('.000003')-Q('.0055')<Q('.0015'))
    check((1+Q('.0015')/Q('.057'))*R1/R0<Q('1.04'))
    check(Q('.64')*Q('.99')*Q('.36')*S1<Q('.025'))
    check(-Q('.64')*S0+Q('.041')*Q('1.006')+Q('.000003')+Q('.025')*Q('.088')<0)
    check((-Q('.64')*S1+Q('.031')*Q('.994'))/R0>-Q('.039'))
    check((Q('.64')**2*S1+2*Q('.025')*Q('.039'))/R0<Q('.046'))
    check((1+Q('.04')**2/4)*Q('.046')<Q('.06'))
    check((Q('.975')+S0)/Q('1.006')-(1+Q('.04')**2/4)*(Q('.039')+Q('1.006')/R0)>Q('.008'))
constants()
def extension():
    # For a fixed perturbation determine subintervals reached after
    # a run of r equal decisions, starting after the opposite decision.
    I=[(Q('3.64'),Q('3.70')),(Q('3.65'),Q('3.71'))]
    for c in [B(0),B('.000086')]:
        for i in range(2):
            x,y=map(B,I[1-i]); regions=[]
            for n in range(1,61):
                j=2*min(n-1,h//2-1)+i
                x=x+growth(j,x,c)
                y=y+growth(j,y,c)
                regions.append((x.u,y.l))
                check(x.u<y.l)
            left,right=map(lambda x:x*S,I[i])
            for u,v in sorted(regions):
                if u<=left:left=max(left,v)
            check(left>=right)
    check(Q(86,131072)<Q('.0007'))
    check(2*Q(7,8)**399*(8*400+56)<Q(1,10**18))
    check(Q('.96')*(Q('1.014')*110+Q('2.76'))<110)
    check(Q('.487')/Q('.513')-Q('.99')*(Q(3,32)+Q(7,24))/Q('.46')-Q('1.004')*Q('.01')>Q('.10'))
    print('run coverings and allocation checks passed')
extension()
check(rmse<=150413)
check(Q(150413,10000)+Q(1,10**7)<Q('3.879')**2)
check(Q(2*60*86+86**2,10**18)+Q(86*25000*625000,10**28)<Q(1,10**7))
