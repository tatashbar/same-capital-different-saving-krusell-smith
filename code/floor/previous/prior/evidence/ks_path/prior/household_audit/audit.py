from fractions import Fraction as Q
from functools import cache
from bisect import bisect_right
from subprocess import check_output
from pathlib import Path
from io import StringIO
S=10**10
def ceil(x):return -((-x.numerator)//x.denominator)
def scale(x):return int(x*S)
def upper(x):return ceil(x*S)
def root25(n):
    y=1<<((n.bit_length()+24)//25)
    while True:
        v=(24*y+n//(y**24))//25
        if v>=y: break
        y=v
    assert y**25<=n<(y+1)**25
    return y
amp=[Q(99,100)**25, Q(101,100)**25*Q(16,15)**16]
def yield25(x,j):
    k=amp[j]*x**9
    return root25(k.numerator*S**25//k.denominator)
@cache
def bound(x,j,hi=False):
    x=Q(x)
    Y=Q(yield25(x,j)+int(hi),S)
    R=Q(39,40)+Q(9,25)*Y/x
    W=Q(16,25)*Y
    y=W/(Q(96,100) if j else Q(9,10))
    f=Q(39,40)*x+Y
    return f,R,W,y

from itertools import product
import sys
src=Path(sys.argv[1])
L={'R':(230,232)}
top={'R':Q('43.65')}
caps={'R':[330,310,300,290]}
def file(mode,cap,name='t'):return (src/(name+str(cap))).read_text()
def levels(mode,cap):
    d=10
    return [[Q((d-i)*a+cap*i,d) for i in range(d+1)] for a in L[mode]]
def make(mode,cap):
    target=[1904,1331,4631,2223][caps[mode].index(cap)]*10
    v=file(mode,cap)
    n,d,g=map(int,v.splitlines()[0].split())
    assert (n,d,g)==(520,10,7)
    h=levels(mode,cap)

    assert all(t*S==scale(t) for row in h for t in row)
    step=(top[mode]-Q('36.23'))/g
    k=[Q('36.23')+step*i for i in range(g+1)]
    data=[scale(t) for r in h for t in r]
    for q in k:data+=[upper(bound(q,j,1)[1]) for j in (0,1)]+[scale(bound(q,j)[3]) for j in (0,1)]
    for z in (0,1):
        for q,b,g in product(k,*h):
            val=Q('0.012')*step**2/8
            for j,y in enumerate((b,g)):
                val+=Q(7 if j==z else 1,8)*(y+bound(q,j,1)[2])/bound(q,j)[1]
            data.append(upper(val))
    return (str(target)+' '+v+'\n'+' '.join(map(str,data))).encode()

cuts={'R':[295,285,280,275]}
coeff={'R':[(1964367,2094790,17061365,26600484),(2166494,859645,17372808,24169010),(2334059,0,17795560,22702848),(2593592,0,19797205,25098220)]}
def raw(mode,name):
    return [list(map(int,v.split())) for v in file(mode,'',name).splitlines()]
def D(v,n=9,up=False):
    unit=10**n
    val=ceil(v*unit) if up else int(v*unit//1)
    return ('-' if val<0 else '')+str(abs(val)//unit)+'.'+str(abs(val)%unit).zfill(n)
def drift(label,reg,tab,stop,step,w,threshold):
    # w describes the knots of each potential followed by its terminal
    # derivative and the shared quadratic coefficient of the terminal ray.
    rows,der,B=w
    assert B>0 and min(der)>=0
    N=int(stop/step)
    assert len(tab)==len(der)==len(rows)==2
    for e,r in enumerate(rows):
        assert min(r)>=0 and len(r) in (1,N+1)
        v=[(y-x)/step for x,y in zip(r,r[1:])]+[der[e]]
        assert 0<=min(v) and v==sorted(v)
    if N==1600:
        extra=[tab[e][-1]-stop for e in (0,1)]
        assert all(len(r)==1601 for r in tab)
        # Interpolation with nonnegative increasing exact slopes was
        # established separately for comparison bounds of the preliminary tests.
        if len(rows[0])>1:
            assert min(extra)>-Q('2.5')
            if label.startswith('R'):
                assert extra[0]>-Q('2.4') and extra[1]>Q('.2')
    else:
        extra=[Q('-2.2'),Q('.179')] if label.endswith('300') else [Q(-2),Q('.177')]
        assert all(t[-1]-stop<=v for t,v in zip(tab,extra))
    def V(e,x):
        assert x>=0
        if x>=stop or len(rows[e])==1:
            return rows[e][-1]+(x-stop)*(der[e]+B*(x-stop))
        u=x/step;i=int(u);return (1+i-u)*rows[e][i]+(u-i)*rows[e][i+1]
    least_slope=100000
    max_drift=0
    for e,sv in enumerate(tab):
        u=((Q(3,5),Q(2,45)),(Q(1,3),Q(1,36)))[reg][e]
        # Past the final mesh all arguments are in the common quadratic rays.
        slope=1+u*der[0]+(1-u)*der[1]-der[e]+2*B*extra[e]
        least_slope=min(least_slope,-slope)
        assert slope<0
        if label.startswith('R critical'):assert slope<-Q('.15')
        def eval_at(a,f):
            return a+u*V(0,f)+(1-u)*V(1,f)-V(e,a)
        bonus=B*step**2/4 if len(rows[0])==1 else 0
        max_drift=max(max_drift,max(eval_at(step*i,v) for i,v in enumerate(sv))+bonus)
        if len(rows[0])>1:
            n=18
            assert Q(n,8)+extra[e]>=0
            for i in range(n+1):
                a=stop+Q(i,8)
                max_drift=max(max_drift,eval_at(a,a+extra[e])+B/256)
    print('|',label,'|',D(max_drift,8,True),'|',D(threshold,3),'|',D(threshold-max_drift,8),'|',D(least_slope,8),'|',flush=True)
    assert max_drift<Q(threshold)
def quad(C):
    a,l0,l1,t=[Q(x,10**6) for x in C]
    return [[40000*a+200*l0],[40000*a+200*l1+t]],(400*a+l0,400*a+l1),a
def envelope(mode,pos,reg):
    cap=caps[mode][pos];cut=cuts[mode][pos]
    H=levels(mode,cap)[reg]
    n,d,g=map(int,file(mode,cap).splitlines()[0].split())
    _,x,*values=raw(mode,'t'+str(cap))
    x=[r*100 for r in x]
    v=[]
    for e in (0,1):
        j=bisect_right(H,cut)-1
        lo=(2*reg+e)*(d+1)+j
        idx=(cut-H[j])/(H[j+1]-H[j])
        L=[]
        for arr in zip(*values[lo:(2*reg+e+1)*(d+1)]):
            L.append(int(min(arr[0]+idx*(arr[1]-arr[0]),*arr[1:])*100))
        def floor(u):
            t=bisect_right(x,u)-1
            if t+1==n:return L[-1]+(u-x[-1])//100
            return ((x[t+1]-u)*L[t]+(u-x[t])*L[t+1])//(x[t+1]-x[t])
        if not (e or reg):
            def gap(k):
                j=bisect_right(H,k)-1
                idx=(k-H[j])/(H[j+1]-H[j])
                pos=bisect_right(x,80*S)-1
                def knot(q):
                    v=[r[q] for r in values[j:d+1]]
                    return min((1-idx)*v[0]+idx*v[1],*v[1:])/10**8
                t=Q(80*S-x[pos],x[pos+1]-x[pos])
                return Q(99,100)*bound(Q('36.23'),0)[3]+(1-t)*knot(pos)+t*knot(pos+1)-Q('.8')-Q(k+1,100)-Q('.003')
            minval=min(gap(k) for k in range(256,cap))
            print('Gap lower at',cap,D(minval,8))
            assert minval>(Q('2.2') if cap==300 else Q(2))
        den,m=(8,1600) if reg else (1,80)
        floors=[0]*(m+1)
        for i in (range(4220,4350) if reg else range(3623,3740)):
            r=upper(bound(Q(i,100),reg,True)[1]);w=upper(bound(Q(i+1,100),reg,True)[3])*e
            if reg:assert r*99<=100*S
            for j in range(m+1):
                cash=w+(r*j+den-1)//den
                floors[j]=max(floors[j],cash-floor(cash))
        v.append([Q(t,S) for t in floors])
    return v

for cap in caps['R']:
    print('Policy slacks at',cap,'(scaled by 1e13)',check_output(['./slopes'],input=make('R',cap)).decode().strip())
print('Lower bound H in recession',D(min(99*bound(Q(k,1000),0)[3]-Q('.3')+100*max(0,Q('.99')*bound(Q(k+1,1000),0)[1]-1)*Q(k,1000) for k in range(36230,37398)),8))
for i,C in enumerate(coeff['R']):
    drift('good '+str(caps['R'][i]),1,envelope('R',i,1),200,Q(1,8),quad(C),Q('42.2'))
for cap,name in ((290,'Vbad'),(300,'V300')):
    p=[Q(x,10**7) for rr in raw('R',name) for x in rr]
    assert len(p)==166
    idx=caps['R'].index(cap)
    cuts['R'][idx]=Q(256)
    drift('bad '+str(cap),0,envelope('R',idx,0),80,Q(1),([p[:81],p[81:162]],p[162:164],p[164]),Q('36.23'))
