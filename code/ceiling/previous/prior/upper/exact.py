"""Quarterly model, upper bound for consumption. Assertions required."""
from fractions import Fraction as F
from functools import lru_cache
if not __debug__: raise RuntimeError('Do not disable assertions.')
Q=[[F(7 if i==j else 1,8) for j in range(2)] for i in range(2)]
m=[F('.1'),F('.04')]
p=[[F(3,5),F(1,4)],[F(3,4),F(1,3)]]
q=[[F(2,45),F(1,60)],[F(7,96),F(1,36)]]
r=[[F('.999'),F('.9968')],[F('1.001'),F('.999')]]
eta=[[F(77,10**6),F(43,10**6)],[F(38,10**6),F(49,10**6)]]
D0=[F('.04940'),F('.03902')]
W=[F('2.55765'),F('2.54939')]
h=list(map(F,('577.972','580.952','576.433','578.154')))
b=F('.00000035')
R0=F('.975')
beta=F('.99')
alpha=F('.36')
L=[F(1),F(16,15)]
Z=[F('.99'),F('1.01')]
old=[[3086039386405,386476108944,-11665537651,1115200847,-136638177,19624045,-2806123],
     [3108067579326,387250267245,-11725861499,1122473200,-137471681,19862327,-2990069]]
new=[[3086013111157,386462955034,-11666000028,1115238079,-136642453,19624663,-2806286],
     [3108043644709,387238776252,-11726297006,1122507176,-137475591,19862921,-2990139]]
A=[[62440,20630],[72810,21450]]
B=[[136,46],[157,48]]
S=10**15
@lru_cache(None)
def root(x):
    a,c=0,10*S
    n,d=x.numerator*S**25,x.denominator
    while c-a>1:
        v=(a+c)//2
        if v**25*d<=n:a=v
        else:c=v
    assert a**25*d<=n<c**25*d
    return F(a,S)
def Y(i,k):
    return Z[i]*root(k**9*L[i]**16)
def U(i,k):
    return Y(i,k)+F(2,S)
def rho(i,k):
    return beta*(R0+alpha*Y(i,k)/k)
def rhoup(i,k):
    return beta*(R0+alpha*U(i,k)/k)
def H(T,i,k):
    t=(k-45)/9
    a=0
    for d in T[i][::-1]:a=a*t+d
    return a/10**12
def check_analytic():
    lo,hi=F(36),F('50.9')
    for i in range(2):
        assert W[i]<F(32,45)*Y(i,lo)/L[i]
        assert F('1.0038')<rho(i,hi)/beta and rhoup(i,lo)<F('1.004')
        assert F(32,45)*U(i,hi)/L[i]<F('2.9')
        for e in range(2):
            v=0
            for j in range(2):
                a=(p,q)[e][i][j]
                y=F(32,45)*U(j,hi)/L[j]
                v+=Q[i][j]*(a*h[2*j]+(1-a)*(y+h[2*j+1]))*beta/rho(j,hi)
            assert v<h[2*i+e]
            print('Human wealth slack (millionths, down)',i,e,(h[2*i+e]-v)*10**6//1)
    assert F('1.14')**25>(hi/36)**9
    assert F(578,99)+F('.75')*F('.053')*F('1.14')<6
    assert F('1.004')/99 < F(6,550)
    assert F('1.06')*F('.04')*7*3 < 1
    D=D0[:]
    for n in range(1,8):
        E=[]
        for i in range(2):
            t=[]
            for j in range(2):
                P,a=p[i][j],q[i][j]
                assert F('1.06')*(P-a)<P and P<=F('.75')
                assert r[i][j]*D[j]<F('.053')
                assert F('1.004')*b*(P-a)*r[i][j]+eta[i][j]/550 < b
                x=(W[i]-F('.053'))/99
                f=P*(1-P)-a*(1-a)*max(1,P*F('.053')/(x+a*F('.053')))
                assert f*(r[i][j]*D0[j])**2>6*eta[i][j]
                t.append((P-a)*r[i][j]*D[j]+eta[i][j])
            d=(W[i]+99*sum(Q[i][j]*t[j] for j in range(2)))/100
            d=F(d*10**9//1-1,10**9)
            assert D0[i]<d<F('.053')
            assert t[0]>t[1] and (W[i]-d)/99+t[1]>d-D0[i]
            assert d<(W[i]-d)/99+sum(Q[i][j]*t[j] for j in range(2))
            E.append(d)
        D=E
        print('Transfer targets (billionths)',n,*(int(dd*10**9) for dd in D))
    return D
def check_losses(D):
    sl=[[F(1),F(1)],[F(1),F(1)]]
    sp=[[F(1),F(1)],[F(1),F(1)]]
    mx=0
    for n in range(3623,5090):
        l=F(n,100)
        u=l+F('.01')
        w=root((l/36)**9)
        for i in range(2):
            v=R0*l+Y(i,l)-H(old,i,l)
            assert v>=36
            for j in range(2):
                ratio=root((v/u)**9)/rhoup(j,v)
                sp[i][j]=min(sp[i][j],ratio-r[i][j])
                P,a=p[i][j],q[i][j]
                v0,v1=P*(1-P),a*(1-a)
                f=m[i]
                vbar=f*v0+(1-f)*v1
                t=f*v0*(2*P-1)+(1-f)*v1*(2*a-1)
                assert t<0 and v0>v1
                g=F('.0017')+(P-a)*D0[j]*w
                N=vbar*H(old,j,u)+t*D[j]*w-f*(1-f)*(v0-v1)*g+vbar*b*u*w
                num=vbar*(D[j]-b*u)*w
                assert N>num>0
                lam=num/N
                mx=max(mx,2*lam+lam**2)
                bound=(A[i][j]+B[i][j]*(u-36))/10**9
                sl[i][j]=min(sl[i][j],num*lam-bound)
    print('Ratio margins (parts per billion, down)',[[t*10**9//1 for t in row] for row in sp])
    print('Loss margins (trillionths, down)',[[t*10**12//1 for t in row] for row in sl])
    print('Penalty coefficient (millionths, up)',-(-mx*10**6//1))
    assert min(map(min,sp))>0 and min(map(min,sl))>0 and mx<F('.04')
if __name__=='__main__':
    D=check_analytic()
    check_losses(D)

def loss(i,j,k):
    return (A[i][j]+B[i][j]*(k-36))/10**9
def check_poly():
    for i in (0,1):
        row=new[i]
        for d in range(3):
            x=F(row[d]*(2 if d==2 else 1),9**d*10**12)
            s=sum(F(abs(row[n])*[1,n,n*(n-1)][d],9**d*10**12) for n in range(d+1,len(row)))
            assert [2,F('.039'),F('-.0005')][d]<x-s<=x+s<[4,F('.048'),F('.0005')][d]
        assert F('.992')<rho(i,F(53)) and rhoup(i,F(36))<F('1.004')
        assert (1-alpha)*alpha*U(i,F(36))/36**2<F('.0007')
        assert F('1.64')*F('.0007')/36<F('.00004')
        assert (old[i][0]-row[0])-sum(abs(y-z) for y,z in zip(old[i][1:],row[1:]))>10**7
        for j in (0,1):
            assert 0<loss(i,j,F(36))<loss(i,j,F(53))<F('.0001')
            assert F(B[i][j],10**9)<F('.0000002')
    dif=[a-d for a,d in zip(new[1],new[0])]
    s=sum(abs(x) for x in dif[1:])
    assert 15*10**9<dif[0]-s<dif[0]+s<30*10**9
    assert rhoup(1,F(36))-rho(0,F(36))<F('.003')
    assert F('.0149')>4*F('.003')/F('.992')
    assert (1+F('.0301')/F('1.999'))*F('1.004')/F('.992')<F('1.04')
    assert F('1.0016')/F('.992')<F('1.011')
    assert F('1.999')/F('1.004')>F('1.99') and 4/F('.992')<F('4.04')
    assert F('.0389998')/F('1.004')>F('.038')
    assert F('.048')/F('.992')+4*F('.0007')/F('.992')**2<F('.052')
    assert F('.0005')/F('.992')+(2*F('.048')*F('.0007')+4*F('.00004'))/F('.992')**2+8*F('.0007')**2/F('.992')**3<F('.0008')
    assert F('1.0016')*F('.052')<F('.06')
    assert F('.0005')+F('1.0016')*F('.0008')+2*F('4.04')*(F('.052')/F('1.99'))**2/4+F('.06')*F('.0013')<F('.004')
    for i in (0,1):
        margins=[]
        for n in range(7246,10181):
            k=F(n,200)
            c=H(new,i,k)
            v=R0*k+U(i,k)-c
            assert 36<v-F(2,S) and v<53
            denom=sum(Q[i][j]*rho(j,v)/(H(new,j,v)-loss(i,j,v)) for j in (0,1))
            margins.append(c-1/denom)
        margin=min(margins)-F('.004')/(8*200**2)
        assert margin>0
        print('Interpolated Euler slack (trillionths, down)',i,margin*10**12//1)
        value=H(old,i,F(40))-H(new,i,F(40))
        print('Increase in stock floor at K=40 (billionths, down)',i,value*10**9//1)
if __name__=='__main__':
    check_poly()
    print('All inequalities passed.')
