"""Independent switch and displacement tests. Work at positive arguments by reciprocation."""
from fractions import Fraction as R
from math import factorial
def test(b):
    if not b: raise ArithmeticError()
D=10**18
def lo(x):
    if x<0:return 1/hi(-x)
    test(x<=4)
    a=R(1)
    for i in range(44,0,-1):a=1+a*x/i
    return R(a*D//1,D)
def hi(x):
    if x<0:return 1/lo(-x)
    return lo(x)+R(2,D)
test(2*R(4**45,factorial(45))<R(1,D))
A=R('1.052591253397')
test(A**25<R('1.01')**25*R(16,15)**16<(A+R(1,10**12))**25)
def upper(x):
    g=R('.039')
    u=g*(R('3.7507')-x)
    k=x+u
    d=R('.975')
    h=1-(d+A*lo(-R('.64')*x))*lo(-u)
    for p,T,f in [(1,R('.99'),-R('.036')*u),(7,A+R(1,10**12),(1-g)*u)]:
        s=T*hi(-R('.64')*k)
        h+=p*(d+s-lo(f))/(8*R('.99')*(d+R('.36')*s))
    return h
# chord spacing 1/5000 and the curvature bound in proof.md
v=R('.0000007')
s=-max(upper(R(i,10000)) for i in range(36137,37508,2))-R('.2')/(8*5000**2)-R('.4')*v-R('2.1e-8')
print('switch margin in trillionths',s*10**12//1)
test(s>R('.0000024'))
test(hi(R('3.6137'))<R('37.104') and lo(R('3.7507')-v)>R('42.54'))
test(hi(R('3.76789')+v)<R('43.31') and lo(-v)*R('37.104')>R('37.1'))
for n,eps,v in [(400,R('1e-8'),v),(350,R('1e-6'),R('.000032'))]:
    test(R('.36')*R('.966')**n+eps/R('.034')<v)
test(lo(R('3.755')-v)>R('42.73') and hi(R('3.760')+v)<R('42.95'))
test(lo(R('3.755')-v-R(51,350))>R('36.93'))
for n,a,H,e,k in [(2640000,2002,2640000,8,77476),(2990,301,3290,6,231)]:
    test(7**n*10**(2*(k-e))>H*8**(n+a))
print('center and probability checks passed')
