import sys
from fractions import Fraction as F
def rootceiling(q):
    b=2
    while b**25*q.denominator<q.numerator:b*=2
    a=0
    while b-a>1:
        h=(a+b)//2
        if h**25*q.denominator>=q.numerator:b=h
        else:a=h
    assert a**25<q<=b**25
    return b
def make(k,i,wage):
    z=F(99+2*i,100)
    L=F(15+i,15)
    c=F(32,45)/L if wage else F(9,25)/k
    return rootceiling((10**8*z*c)**25*k**9*L**16)+(0 if wage else 97500000)
if sys.argv[1]=='main':
    levels=list(range(37304,43550,4))
    ceiling=43550
    good=42076
else:
    levels=list(range(37385,38185))+list(range(38185,39385,2))+list(range(39385,42186,4))
    ceiling=43800
    good=42185
    if sys.argv[1]=='wide':
        levels+=list(range(42200,46001,15))+list(range(46050,55001,50))+list(range(55200,120001,200))
        ceiling=120000
for l,r in zip(levels,levels[1:]+[ceiling]):
    print(l,int(l>=good),*(x for j in range(2) for x in (make(F(l,1000),j,False),make(F(r,1000),j,True))))
