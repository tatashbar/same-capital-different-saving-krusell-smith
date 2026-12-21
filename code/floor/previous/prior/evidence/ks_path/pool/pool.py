"""Rational tests of forecast bias in the pooled-income benchmark."""
from common import *
for i in range(2):poly(i)
H=Q('.055')
L=Q('.002')
a=Q('.67')
g=Q('.0014')
Rhi=Q('1.004')
Rlo=Q('.981')
rmin=Q('.987')
M=Q('.362')
sh=Q('.05')
X=Q('.04525')
need(X==b and min(u)==Q('.9375') and max(u)==Q('.9485'))
need(F(400,1,1)<400)
need((1-b)*F(36,0,0)-u[0]>36 and (1-b)*F(36,1,0)-u[1]>36)
def report(label,x):
    need(x>0)
    print(label,'margin (billionths, down)',rnd(x*10**9))
w=[Q('2.557'),Q('2.549')]
m=[(Q(1,10),Q(9,10)),(Q(1,25),Q(24,25))]
for i in range(2):
    need(Q(price(36,i)[1],S)>w[i])
    need(beta*Q(price(36,i,1)[0],S)<Rhi)
    need(beta*Q(price(120,i)[0],S)>Rlo)
    for k in (36,120):need(((1-b)*F(k,i,0)-u[i])**9>k**9*rmin**25)
    need(F(400,i,1)*b+u[i]<F(400,i,0))
def maximum_curves():
    # Cell [k,t]. F, U and p increase. Y/k decreases.
    delta=[Q(10)]*5
    for n in range(360,4000):
        k=Q(n,10)
        t=k+Q(1,10)
        YB=output_bounds(t,0)[0]
        YG=output_bounds(k,1)[1]
        y=output_bounds(t,1)[1]
        f=d*t+y
        U=b*f+u[1]
        Fl=d*k+output_bounds(k,0)[0]
        pl=min((1-b)*F(k,j,0)-u[j] for j in [0,1])
        need(pl>=36)
        amp=max(YG/k,output_bounds(pl,1)[1]/pl)
        lam=(1-alpha)*alpha*amp/(d+alpha*amp)
        E=1-(1-alpha)*YB/(d*t+YB)
        r=a+g*beta*f+lam
        B=1+min(0,r-1)*U/Fl
        need(B>0)
        vals=[a+g*k-E*b*f/(b*f+min(u)),a+g*k-E*r/B]
        if t<=120:
            wt=output_bounds(k/36,0)[0]/A[0]
            vals.extend([H-(a+g*t)*U/k,L-lam*U/k,wt**2/(U+sh*wt/2)-M])
        for h,v in enumerate(vals):
            delta[h]=min(delta[h],v)
    return delta
for lab,x in zip(['initial elasticity','elasticity step','marginal pooled consumption','return term','conditional loss scale'],maximum_curves()):report(lab,x)
Qij=[[Q(7,8),Q(1,8)],[Q(1,8),Q(7,8)]]
D=[Q('.0488'),Q('.0387')]
need(max(D)<=sh)
h=[Q('.000525'),Q('.00046')]
for i in range(2):
    A1=A2=0
    for j in range(2):
        p=[P[2*i+e][2*j]/Qij[i][j] for e in range(2)]
        need(p[0]>p[1] and p[0]*(1-p[0])>=p[1]*(1-p[1]))
        v=(w[i]-D[i])/99
        need(v>p[1]*(p[0]-p[1])*D[j]/((1-p[0])*Rlo))
        A1+=Qij[i][j]/(v+(p[0]-p[1])*D[j]*rmin/Rhi)
        mass=0
        from math import isqrt
        for e in range(2):
            z=p[e]*(1-p[e])
            root=Q(isqrt(rnd(10**16*z)),10**8)
            need(root**2<=z)
            mass+=m[i][e]*root
        need(2*p[0]-1<=Q(1,2))
        loss=M*(mass*D[j])**2
        print('conditional loss',i,j,'billionths (down)',rnd(loss*10**9))
        t=h[j]+loss-(H+L)*h[i]
        need(t>0)
        A2+=Qij[i][j]*Rhi/t
    report('job spread '+str(i),1/A1-D[i])
    report('bias '+str(i),1/A2-h[i])
