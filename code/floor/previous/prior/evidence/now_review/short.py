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
def payroll(lo,low):
    end=43310
    rows=[[prices(k,i) for i in [0,1]] for k in range(lo,end+1)]
    R=np.array([[p[0] for p in row] for row in rows],dtype=np.int64).repeat(2,axis=1)
    Y=np.array([[0,row[0][3],0,row[1][3]] for row in rows],dtype=np.int64)
    verify(np.all(R>100600000) and np.all((Y>=0)&(Y<4*M)))
    k=np.arange(lo,end+1,dtype=np.int64)
    B=ceildiv(96600*k+3400*lo,100000)-lo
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
    verify(V.max()<299*M)
    gap=99*prices(low,0)[2]-V[0,1]
    print('gap',gap,flush=True)
    verify(gap>602*M//100)

for low,lo in [(36230,36610),(36590,36910),(36890,37110)]:
    payroll(lo,low)
eta=F(17,100000)
verify(99*prices(37110,0)[0]>100*D*(1+eta))
n=9600
wealth=0
for i in range(n):wealth+=17*wealth//100000+600000
print('wealth',wealth, 'required',F(246,1000)/eta+4)
verify(F(wealth,M)>F(246,1000)/eta+4)
verify(100017**4080>2*100000**4080)
verify(400+9600+644*4080+2000==2639520)
verify(2*43**15>45**15 and n==15*640 and 9*4*2**4>509)
verify(100000*500**2000<503**2000)
verify(prices(50900,0)[0]>100200000 and max(prices(50900,i)[3] for i in range(2))<4*M)
verify(10**58*7**1000>8**1000)
verify(10**1808>8**2002 and 2640*58+1808+7+16<2*77476)
print('Growth, probability and horizon checks passed')
