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
b = Q('.04525')
u = (Q('.9375'), Q('.9485'))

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
S = 10 ** 8

def rnd(x, up=False):
    """Directed rounding of a rational to an integer."""
    return -(-x.numerator // x.denominator) if up else x.numerator // x.denominator

def floor_root(v):
    """Integer-only enclosure of S times the positive 25th root of v."""
    n = rnd(v * S ** 25)
    lo, hi = (0, 1 << (n.bit_length() + 24) // 25)
    while hi - lo > 1:
        mid = (hi + lo) // 2
        if mid ** 25 <= n:
            lo = mid
        else:
            hi = mid
    r = lo
    need(Q(r, S) ** 25 <= v < Q(r + 1, S) ** 25)
    return r

def price(k, j, up=False):
    """Gross capital return and employed income, directed and scaled by S."""
    k = Q(k)
    v = A[j] ** 25 * k ** 9 * L[j] ** 16
    r = floor_root(v)
    Y = Q(r + int(up), S)
    return tuple((rnd(x * S, up) for x in (d + alpha * Y / k, Q(32, 45) * Y / L[j])))
P = [[Q(21, 40), Q(7, 20), Q(1, 32), Q(3, 32)], [Q(7, 180), Q(7, 8) - Q(7, 180), Q(1, 480), Q(1, 8) - Q(1, 480)], [Q(3, 32), Q(1, 32), Q(7, 24), Q(7, 12)], [Q(7, 768), Q(1, 8) - Q(7, 768), Q(7, 288), Q(7, 8) - Q(7, 288)]]
D = lcm(*(p.denominator for row in P for p in row))
W = [[int(D * p) for p in row] for row in P]

def output_bounds(k, j):
    """Lower and upper output at rational k."""
    m = floor_root(A[j] ** 25 * k ** 9 * L[j] ** 16)
    return (Q(m, S), Q(m + 1, S))

def F(k, j, up):
    """Total resources including undepreciated capital."""
    return d * k + output_bounds(k, j)[up]
