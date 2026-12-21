"""Independent NOW_FREE verification by direct summation and a geometric tail."""
import numpy as np
from fractions import Fraction as F
def verify(b):
    if not b:raise ArithmeticError
def ceildiv(a,b):return -((-a)//b)
def irt(n):
    a=1<<ceildiv(n.bit_length(),25)
    while True:
        b=(24*a+n//a**24)//25
        if b>=a:break
        a=b
    verify(a**25<=n<(a+1)**25)
    return a
D=10**8
M=10**7
def prices(k,i):
    # k in thousandths, output in units of 10^-12
    u,v=([1,1],[16,15])[i]
    m=99+2*i
    n=(m*10**10)**25*k**9*u**16//(1000**9*v**16)
    a=irt(n)
    R0=97500000+36*a//(1000*k)
    R1=97500000+ceildiv(36*(a+1),1000*k)
    Y0=(32*a*v)//(45*u*10**5)
    Y1=ceildiv(32*(a+1)*v,45*u*10**5)
    return R0,R1,Y0,Y1,a
W=np.array([[6048,4032,360,1080],[448,9632,24,1416],
            [1080,360,3360,6720],[105,1335,280,9800]],dtype=np.int64)
verify(np.all(W.sum(axis=1)==11520))
p=prices
def N(k,j,up):
    return (F(p(k,j)[4]+up,10**12)-F(25*k,1000000))
def rho(k,j,up=0):
    return F(99*p(k,j)[up],100*D)
top,low=37385,36230
for j in [0,1]:
    verify(F(1000,1000)<rho(top,j)<rho(low,j,1)<F(1001+2*j,1000))
verify(p(50900,0)[0]>D)
verify(p(low,0)[1]<101100000 and p(top,1)[0]>101200000)
verify(N(low,0,0)>F('2.6') and N(top,0,1)<3)
verify(F('.99')*F('.36')*F('.64')*p(top,0)[4]*10**6>F('.00058')*10**12*top**2)
verify(F('.95475')*(N(top,1,0)+F(top,1000))-F('.9485')>F(top,1000))
verify(F('.95475')*p(low,1)[1]<D)
b,g=rho(top,0),rho(top,1)
A=(7/(8*b)-1)*N(top,0,0)+(F('.04525')*(N(top,1,1)+F(top,1000))+F('.9485'))/(8*g)
B=N(top,1,1)-g*(8-7/b)*N(top,0,0)
verify(A*8*F('1.001')/7<F('.008') and B<F('.2244'))
print('A factor and B upper billionths',ceildiv(A*8*F('1.001')*10**9,7),ceildiv(B*10**9,1),flush=True)
verify(rho(37397,0)>F('1.0000001'))
verify(2*M<p(low,0)[2] and p(top,0)[3]<3*M)
L=7901
r=np.empty((L,4),dtype=np.int64)
y=np.zeros_like(r)
q=np.empty((2,L),dtype=np.int64)
for h in range(L):
    u=h+12
    q[0,h]=max(0,ceildiv(966*u+400,1000)-12)
    q[1,h]=ceildiv(224800000+971800*u-340*u*u//1000,10**6)-12
    for j in [0,1]:
        r[h,j*2:j*2+2]=p(top+u,j)[0]
        y[h,j*2+1]=ceildiv(M*p(low+u,j)[3],p(low,0)[2])
verify(r.min()>100500000 and y.max()<2*M and q.min()>=0 and q.max()<L)
V=np.zeros_like(r)
for _ in range(3000):
    verify(0<=V.min() and V.max()<200*M)
    u=ceildiv((y+V)*D,r)
    for i in range(2):
        V[:,2*i:2*i+2]=ceildiv((u@W[2*i:2*i+2].T)[q[i]],11520)
# At every depth, all future normalized earnings after truncation
# sum to at most (2/.005) / 1.005**3000 < .001.
verify(400000*200**3000<201**3000)
print('Employed, maximum 3000-step upper x 1e7 plus .001',V[0,1]+10000,V.max()+10000)
verify(V[0,1]+10000<989500000 and V.max()+10000<130*M)
verify(7*11*1000*1003-8*1001*11*1003+45250*1001>0)
verify(F('.012')-F('1.003')*(8-7/F('1.001'))*F('.011')+7*F('.00058')*F('2.6')/F('1.001')**2>F('.010'))
verify(10*low>224400 and 9660*(top+F('224.4'))<9718*top and 966*(low+8)<1000*low)
verify(F('.966')*F('.034')*1000/top>F('.00068')*(1+F(8000,low))*(1+F(272,low)))
verify(97180-34*8>96600 and 966*12+400<12000 and 78*51<4000)
