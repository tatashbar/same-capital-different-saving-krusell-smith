"""Upper affine policies for the delayed-potential certificate.

Price and probability routines adapted from the supplied ks_path/forecast.
The tangent.cpp kernel uses signed integer arithmetic.
"""
from fractions import Fraction as Q
from math import lcm
from bisect import bisect_right
from subprocess import run
import numpy as np
import csv
m=Q('36.23')

def need(t):
    if not t:
        raise ArithmeticError('check failed')
beta = Q(99, 100)
alpha = Q(9, 25)
d = Q(39, 40)
A = (beta, Q(101, 100))
L = (Q(1), Q(16, 15))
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

need(W==[[6048,4032,360,1080],[448,9632,24,1416],[1080,360,3360,6720],[105,1335,280,9800]] and D==11520)
def policies(lev,bounds,steps=120):
    grid=[1000]
    while grid[-1]<220*S:grid.append(round(grid[-1]*Q('1.055')))
    inp=[len(grid),len(lev),750,steps,*grid]
    neg=[-l for l in lev]
    for r,h in enumerate(lev):
        for j in range(2):
            q=max(min(h,b)+Q((d,e)[j],10**6) for a,b,d,e in bounds if a<h)
            target=max(0,bisect_right(neg,-q)-1)
            if r==0:target=0
            k=lev[target]
            need(k>=q or k==lev[0])
            inp.extend([target,*[price(k,i)[0] for i in range(2)],*[price(k,i,True)[1] for i in range(2)]])
    rows=run(['./tangent'],input=' '.join(map(str,inp))+'\n',text=True,stdout=-1,check=True).stdout.splitlines()
    need(len(rows)==4*len(lev))
    return [[np.fromstring(x,dtype=np.int64,sep=' ').reshape((-1,2)) for x in rows[r:r+4]] for r in range(0,len(rows),4)]
def cash_upper(filename='forecast.csv', H=Q('50.9'), steps=100):
    """Construct an evaluator U(stock_ceiling, v, cash) and affine-line selector.
    Upper consumption, cash, affine slope and intercept are all scaled by S=100000000.
    Stock ceiling must be an exact rational in [36.23,H] with H globally valid.
    """
    need(isinstance(H,(int,Q)) and m<H<=Q('50.9'))
    bounds=[(Q(int(a),50),Q(int(b),50),int(c),int(d)) for a,b,c,d in list(csv.reader(open(filename)))[1:]]
    need(bounds[0][0]<=m and bounds[-1][1]>=H)
    need(all(a<b for a,b,_,_ in bounds) and all(x[1]==y[0] for x,y in zip(bounds,bounds[1:])))
    lev=[H-Q(t,20) for t in range(rnd(20*(H-m),True))]
    tab=policies(lev,bounds,steps)
    def prepare(t):
        f=[(int(p),int(b)) for p,b in t]
        cross=[-(-(d-b)*S//(p-q)) for (p,b),(q,d) in zip(f,f[1:])]
        need(cross==sorted(cross))
        return cross,f
    compiled=[[prepare(t) for t in row] for row in tab]
    def line(h,v,x):
        need(isinstance(h,(Q,int)) and m<=h<=H and 0<=v<4 and isinstance(x,int) and x>=0)
        k=min((H-h)*20//1,len(lev)-1)
        need(lev[k]>=h)
        cross,f=compiled[k][v]
        return f[bisect_right(cross,x)]
    def upper(h,v,x):
        p,b=line(h,v,x)
        return (p*x+S-1)//S+b
    return upper,line
