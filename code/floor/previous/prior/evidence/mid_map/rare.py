"""Opposite-regime runs. Return a lower bound in log parts per million."""
from tilt import bound,residual,check,Q
from math import isqrt
def rare(b,g,z,p):
    check(Q('.034')<=b<=Q('.036') and Q('.037')<=g<=Q('.039'))
    check(Q('3.74')<=z<=Q('3.8') and Q('.003')<=p<=Q('.0065') and z-p/b>=Q('3.58'))
    best=Q(0)
    for i in range(2):
        x=z-i*p/b
        r=-bound(x,p,g,b,i,z,True)
        if r<=0:continue
        L=residual(i,b,g,z,p,10)[1]
        L=Q(-(-L*10**7//1),10**7)
        a=[g,b][i]
        for n in range(5,251,5):
            chance=Q(1,16)*Q(7,8)**(n-1)
            prob=Q(isqrt((chance*10**40)//1),10**20)
            cert=prob*(r-L*Q('.36')*(1-a)**n)/(Q('2.074')+L/a)
            best=max(best,cert)
    return best*10**6
