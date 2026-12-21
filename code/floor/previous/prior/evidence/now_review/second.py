"""Independent scalar verification and direct 2,000-step payroll bounds."""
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
def payroll(lo):
    end=43640
    rows=[[prices(k,i) for i in [0,1]] for k in range(lo,end+1)]
    R=np.array([[p[0] for p in row] for row in rows],dtype=np.int64).repeat(2,axis=1)
    Y=np.array([[0,row[0][3],0,row[1][3]] for row in rows],dtype=np.int64)
    verify(np.all(R>100600000) and np.all((Y>=0)&(Y<4*M)))
    k=np.arange(lo,end+1,dtype=np.int64)
    B=ceildiv(96608*k+3392*lo,100000)-lo
    G=ceildiv(961*k+39*end,1000)-lo
    verify(min(B)>=0 and min(G)>=0 and max(B)<=end-lo and max(G)<=end-lo)
    V=np.zeros_like(Y)
    for _ in range(2000):
        verify(np.max(V)<400*M)
        aux=ceildiv((V+Y)*D,R)
        mix=ceildiv(aux@W.T,11520)
        V[:,:2]=mix[B,:2]
        V[:,2:]=mix[G,2:]
    print('grid from',lo,'employed, maximum in ten-millionths',V[0,1],V.max())
    verify(V.max()<=2782420000)
    verify(V[0,1]<=(2488500140 if lo==36850 else 2545305070))
for lo in [36850,37400]:payroll(lo)
# Independent tests for the remaining numerical bridges.
verify(37306*25000>37304*25001)
verify(37306*25001<373075*2500)
verify(37260*25000>37250*25001 and 37260*25001<37262*25000)
verify(36800*25000>36750*25001 and 36800*25001<36850*25000)
verify(prices(50900,0)[0]>100200000 and max(prices(50900,i)[3] for i in range(2))<4*M)
verify(100000*500**2000<503**2000)
verify(99*prices(36850,0)[0]*12500>100*D*12501)
verify(99*prices(37262,0)[0]*12500>100*D*12501)
# At 37.3075, use output at 37.307 rounded down in the return formula.
verify(99*18750*(97500000+72*prices(37307,0)[4]//(100*74615*10))>100*D*18751)
for k,J,d,g in [(36230,2488500140,12500,50000),(36750,2545305070,12500,50000),
                (37250,2545305070,18750,175000)]:
    verify(99*prices(k,0)[2]-J-M//50>100*g)
    # Iterate for 54,000 dates. Floor to .0000001 after each saving.
    wealth=0
    for _ in range(54000):wealth+=wealth//d+g
    verify(wealth>(28*d//100+200)*M)
verify(2*43**15>45**15 and 54000//15==3600)
verify(18751**13000>2*18750**13000)
verify(110000+1000+54000+3600*13000+2000+2<47000000)
# Compare logarithms directly via rational integer powers.
verify(8**9691<10**562*7**9691 and 8**31<10**28 and 47000000**61<10**468)
verify(6+(47000000*F(562,9691)+2002*F(28,31)+F(468,61))/2<1363725)
print('Independent 47-million-quarter test passed')
