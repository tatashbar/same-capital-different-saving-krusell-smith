"""Rational arithmetic and price enclosures shared by the two checks."""
from fractions import Fraction as Q
from math import comb, lcm
from bisect import bisect_right
from itertools import product

def need(t):
    if not t:
        raise ArithmeticError('check failed')
beta = Q(99, 100)
alpha = Q(9, 25)
d = Q(39, 40)
A = (beta, Q(101, 100))
L = (Q(1), Q(16, 15))
amp = (A[0], Q('1.052592'))
b = Q('.045')
u = (Q('.96'), Q('.973'))

def poly(i):
    """Check the aggregate Euler supersolution for every positive capital stock. Coefficients are in ascending order."""
    p = [Q(0)] * 58

    def add(c, *f):
        """Accumulate a scaled product of sparse polynomials."""
        for terms in product(*[x.items() for x in f]):
            n = 0
            v = c
            for j, q in terms:
                n += j
                v *= q
            p[n] += v
    r = [{16: d, 0: alpha * x} for x in (beta, Q('1.052591'))]
    add(beta / (1 - b), {0: u[i], 25: b}, r[0], r[1])
    for j in range(2):
        add(-Q(7 if i == j else 1, 8), {0: u[j], 25: b * d, 9: b * amp[j]}, {16: 1}, r[1 - j])
    for a in [Q(0), Q('1.14'), Q('1.15'), Q('1.16'), Q('1.17')]:
        v = [sum((p[j] * comb(j, h) * a ** (j - h) for j in range(h, 58))) for h in range(58)]
        if a < Q('1.17'):
            length = Q('1.14') if a == 0 else Q('.01')
            v = [sum((v[j] * length ** j * comb(57 - j, h - j) for j in range(h + 1))) for h in range(58)]
        need(min(v) > 0)
        for k,y in enumerate(v):print(i,a,k,y,sep=',')

b=Q('.04525')
u=Q('.9375'),Q('.9485')
print('regime,left_endpoint,degree,coefficient')
for j in (0,1):poly(j)
