"""Exact lower check for the auxiliary arithmetic mean at the stock floor."""
from fractions import Fraction as F
S=10**13
coef=((3086039386405,386476108944,-11665537651,1115200847,-136638177,19624045,-2806123),(3108067579326,387250267245,-11725861499,1122473200,-137471681,19862327,-2990069))
def H(j,k):return sum(v*((k-45)/9)**n for n,v in enumerate(coef[j]))/10**12
def Y(j,k):
    v=(F(99+2*j,100)*S)**25*k**9*F(16,15)**(16*j)
    a,b=0,10*S
    while b-a>1:
        m=(a+b)//2
        if m**25<=v:a=m
        else:b=m
    assert a**25<=v<b**25
    return F(a,S)
def rho(j,k):return F('.99')*(F('.975')+F('.36')*(Y(j,k)+F(1,S))/k)
for i in range(2):
    m=F(1)
    for n in range(1811,2516):
        k=F(n,50)
        p=F('.975')*k+Y(i,k)-H(i,k)
        p=F(p*S//1,S)
        assert 36<p<51
        g=sum(F(7 if i==j else 1,8)*H(j,p)/rho(j,p) for j in range(2))-H(i,k)
        m=min(m,g)
    margin=m-F('.002')*F('.02')**2/8
    assert margin>0
    print('Regime',i,'arithmetic floor margin, billionths down',margin*10**9//1)
assert F('.039')/F('1.004')>F('.038')
assert F('.99')*(F('1.038')*F('.1688')-F('.038911'))>F('.1349')
