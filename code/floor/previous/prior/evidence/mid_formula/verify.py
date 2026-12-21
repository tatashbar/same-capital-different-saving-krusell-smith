"""Stationary pointwise drift certificates. Only integers or exact fractions."""
from pathlib import Path
from fractions import Fraction as Q
import ast, csv, sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'ks_path'/'forecast'))
from common import need, price, F, rnd, S, output_bounds
from polynomial import V
def rows():
    a=ast.parse((here.parent/'wh_paired'/'transfer_poly.py').read_text())
    [p]=[ast.literal_eval(line.value) for line in a.body if isinstance(line,ast.Assign) and ast.unparse(line.targets[0])=='v.p']
    return p
P=rows()
def H(i,k):
    v=0;t=(k-45)/9
    for c in reversed(P[i]):v=v*t+c
    return v/10**12
def floor(i,k):return F(k,i,False)-H(i,k)
def L(z):return sum(z**m/m for m in range(1,6))
def logs(k,q):
    z=1-q/k
    need(abs(z)<Q('.02'))
    a=L(z);e=Q('.02')**6/(6*(1-Q('.02')))
    return a-e,a+e
def setup():
    d=Q(1,500)
    tables=[]
    for i in range(2):
        cells=[]
        m=Q(1000);M=-m
        C=[Q(x,10**12) for x in P[i]]
        need(Q('.039')<C[1]/9-sum(n*abs(x)/9 for n,x in enumerate(C) if n>=2))
        need(C[1]/9+sum(n*abs(x)/9 for n,x in enumerate(C) if n>=2)<Q('.048'))
        need(sum(n*(n-1)*abs(x)/81 for n,x in enumerate(C))<Q('.0005'))
        need(output_bounds(Q(36),i)[1]/36<Q('.11'))
        need(Q('.975')+Q('.36')*Q('.11')-Q('.039')<Q('.976'))
        need(Q('.36')*Q('.64')*Q('.11')/36+Q('.0005')<Q('.0013'))
        need(2*Q(1,36**2)+Q('.0013')/36<Q('.0016'))
        for t in range(18115,25451):
            k=Q(t,500)
            v=F(k,i,False)
            q=v-H(i,k)
            lo=rnd(q*S)
            hi=lo+2
            need(lo>=3623*S//100 and hi<=509*S//10)
            logp=logs(k,Q(lo,S))[1]; logm=logs(k,Q(hi,S))[0]
            # gap g_old-g_new
            g1,g2=logs(k,v-V(k,i))
            g0=logs(k,v+Q(1,S)-V(k,i))[0]
            m=min(m,(g0-logp)*10**6)
            M=max(M,(g2-logm)*10**6)
            cells.append((rnd(k*S),lo,rnd(logp*10**12,True),rnd(-logm*10**12,True)))
        loss=Q(3200)*d*d/8
        need(m-loss>=Q([25921,23882][i],1000) and M+loss<=Q([31291,28551][i],1000))
        print('old gap, ppm x1000, down/up',i,rnd((m-loss)*1000),rnd((M+loss)*1000,True))
        tables.append(cells)
    return tables
# Horner evaluation with all polynomial coefficients in millionths of ppm.
W=8*S
def eval_poly(row,x):
    t=x-43*S
    u=0;b=1
    for c in reversed(row):
        u=u*t+c*b
        b*=W
    return u,b//W
def check_row(row,tab):
    sign,m,*values=row;B=values[-1];need(sign in [-1,1] and len(values)==18)
    V=[values[:8],values[8:16]]
    norm=lambda n:max(sum(abs(x)*factor(r,n) for r,x in enumerate(v)) for v in V)/Q(8**n)
    def factor(r,n):
        z=1
        for j in range(n):z*=r-j
        return z
    d=Q(1,500)
    loss=d*d/8*(1600*10**6+2*norm(2)+Q('.0013')*norm(1))
    c=-10**40
    for i in range(2):
        A=[7*a+b for a,b in zip(V[i],V[1-i])]
        der=[j*x for j,x in enumerate(A)][1:]
        worst=-10**150
        for k,p,g1,g2 in tab[i]:
            t0,n=eval_poly(der,k)
            worst=max(worst,t0)
            z,den=eval_poly(A,p)
            y,den2=eval_poly(V[i],k)
            need(den==den2)
            s=(g1 if sign==1 else g2)
            c=max(c,s-((8*y-z)//(8*den))-B*(k-m*(S//1000))//S)
        need(Q(worst,64*n)+d*d/8*norm(3)<0)
    return sign,m,rnd((c+loss)/1000,True),B
if __name__=='__main__':
    tab=setup()
    got=[]
    for row in (here/'table.txt').read_text().splitlines():
        x=check_row(list(map(int,row.split())),tab)
        got.append(x)
        print("bound",*x)
    need(got==[(1,39302,244,950129460),(1,39350,44779,915102576),
               (1,39410,99323,904008722),(1,39600,269599,889840227),
               (1,40000,620421,866648153),(1,41100,1546017,818708244),
               (1,41500,1870720,805025649),(1,43000,3041665,757090682),
               (1,45000,4497424,699871210),(-1,39600,-210708,-706553813)])
    need(Q('39.302')-Q('.244')/Q('950.129460')>Q('39.301743'))
    need(Q('99.323')+Q('904.008722')*Q('.00074')<100)
    need(Q('210.708')*Q('.995')>Q('209.65'))
