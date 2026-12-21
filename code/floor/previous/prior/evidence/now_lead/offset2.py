"""Independently cancel the unknown log mean by mixing certificates."""
from fractions import Fraction as F
from math import factorial
def verify(q):
    if not q: raise ArithmeticError()
def ex(x):return sum(x**i/factorial(i) for i in range(50))
def bracket(q,z):
    y=z+F(1,10**10)
    verify(0<z<y<4 and ex(z)+2*F(4**50,factorial(50))<q<ex(y))
    return (z,y)
B=F(850);G=F(850*1105,1111)
coef=35000*B+37000*G
p=coef/284501078
verify(0<p<1 and 1105*B==1111*G)
def bounds(b,g):
    const=35000*B*b+37000*G*g
    W=(G*G+B*B)/2
    u=p*(11560000-284501078*F('3.71006'))+(1-p)*7800000+W+const
    v=W-(coef*F('3.698149057834')-const)/2
    verify(v>0 and v*v>3721*W and u<7268416)
    print('lower squared, upper squared (thousandths, outward)',v*v*1000//W,-(-u*1000//1))
for b in bracket(F(3661,100),F('3.6003214271')):
    for g in bracket(F(4246,100),F('3.7485624562')):
        bounds(b,g)
