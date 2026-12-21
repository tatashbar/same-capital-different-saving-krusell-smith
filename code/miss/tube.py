"""Independent exact test of the uniform stock-envelope obstruction.
Requires Python 3.10+ and NumPy. All arithmetic is integer or rational.
"""
from fractions import Fraction as F
from functools import lru_cache
import numpy as np


def require(x):
    if not x:
        raise AssertionError('certificate condition failed')


def floor(x, n=10**12):
    return (n*x.numerator)//x.denominator


def ceil(x, n=10**12):
    return -floor(-x,n)


def root(x, n):
    """Integer floor of x**(1/n) by integer Newton and final power checks."""
    require(x > 0)
    a=1 << ((x.bit_length()+n-1)//n)
    while True:
        b=((n-1)*a+x//a**(n-1))//n
        if b>=a:
            require(a**n<=x<(a+1)**n)
            return a
        a=b


S=10**12
Hco=[[3086039386405,386476108944,-11665537651,1115200847,-136638177,19624045,-2806123],
     [3108067579326,387250267245,-11725861499,1122473200,-137471681,19862327,-2990069]]
z=[F(99,100),F(101,100)]
L=[F(1),F(16,15)]
@lru_cache(None)
def production(k,i):
    b=(S*z[i])**25*k**9*L[i]**16
    y=root(b.numerator//b.denominator,25)
    return F(y,S),F(y+1,S)


def H(k,i):
    a=(k-45)/9
    h=0
    for v in reversed(Hco[i]):
        h=h*a+v
    return h/S


def p(k,i):
    b=F(975,1000)*k-H(k,i)
    return tuple(y+b for y in production(k,i))


def fitted(k,i):
    n=[200,1000][i]
    a=[7,37][i]
    b=S**n*k**(n-a)*[F('36.61'),F('42.46')][i]**a
    y=root(b.numerator//b.denominator,n)
    return F(y,S),F(y+1,S)


K0=F('36.23')
A=F('37.40')
B=F('43.78')
K1=F('50.30')
m1=F('1.001047')
m2=F('1.000746')
add=F('.0391')


def exp_up(x):
    # Nonnegative x < 1. Bound the sum through order 3 plus a geometric tail.
    require(0<x<1)
    return 1+x+x*x/2+x**3/6+x**4/(24*(1-x))


def thresholds():
    b=(F('.36')*z[0]/(F(100,99)-F('.975')))**25*S**16
    t=root(b.numerator//b.denominator,16)
    l,h=F(t,S),F(t+1,S)
    require(K0<l<h<A)
    print('beta R_B=1, lower and upper stock times 10^12',t,t+1)
    for fn,m,threshold in [(p,m1,F('.0010455')),(fitted,m2,F('.0007447'))]:
        lower=l/fn(h,0)[1]
        upper=h/fn(l,0)[0]
        require(exp_up(threshold)<lower<upper<m)
        print(fn.__name__,'critical ratio times 10^12 in',floor(lower),ceil(upper),
              'slack over exp threshold, down times 10^12',floor(lower-exp_up(threshold)))
    a=l-p(h,0)[1]
    b=h-p(l,0)[0]
    require(F('.0390797')<a<b<add)
    print('critical additive excess times 10^12 in',floor(a),ceil(b))


def u(k,i):
    return [A+F('.966')*(k-A),B+F('.965')*(k-B)][i]


def dynamics():
    # Derivative bounds by exact triangle inequalities on [36,51].
    for i,row in enumerate(Hco):
        r0=sum(abs(row[t]) for t in range(1,7))
        r1=sum(t*abs(row[t]) for t in range(2,7))
        r2=sum(t*(t-1)*abs(row[t]) for t in range(2,7))
        require(F(row[0]-r0,S)>2 and F(row[0]+r0,S)<4)
        require(F(row[1]-r1,9*S)>F('.039') and F(row[1]+r1,9*S)<F('.048'))
        require(F(r2,81*S)<F('.0005'))
        r=F('.975')+F('.36')*production(F(36),i)[1]/36
        require(r<F('1.014') and F('.975')+F('.36')*production(F(51),i)[0]/51>1)
        require(F('.64')*(r-F('.975'))/36<F('.0008'))
        require(m1*(r-F('.039'))<1)
        # The shifted fitted rule has derivative at most .965*1.01*m2.
        require(fitted(K0,i)[1]/K0<F('1.01'))
        for k in [A,B]:
            require(m2*fitted(k,i)[1]<u(k,i))
        # A tangent to m2*f_fit at A has slope below .966 in B.
        # For G use AM-GM with a rounded center.
        if i==0:
            require(A-m2*fitted(A,0)[1]>F('.0000562'))
            require(m2*F('.965')*fitted(A,0)[1]/A<F('.965'))
        else:
            cg=F('43.34')
            require(F('42.46')**37*m2**1000<cg**37)
            require(max(F('.963')*k+F('.037')*cg-u(k,1) for k in [A,B])<F('-.003'))
        price_margin=[]
        shift_margin=[]
        for j in range(639):
            k=A+F(j,100)
            y=p(k,i)[1]
            price_margin.append(u(k,i)-m1*y)
            shift_margin.append(u(k,i)-y-add)
        charge=m1*F('.0013')/80000
        require(min(price_margin)>charge and min(shift_margin)>charge)
        print('regime',i,'minimum multiplicative, additive cap slack after chord, down times 10^12',
              floor(min(price_margin)-charge),floor(min(shift_margin)-charge))
    require(m2*F('.965')*F('1.01')<1)


def payroll():
    # Capital grid of 6,381 nodes. Each row is a ceiling, rounded up.
    n=6381
    require(A+F(n-1,1000)==B)
    price_scale=10**8
    unit=10**6
    rates=[]
    pay=[]
    for a in range(n):
        k=A+F(a,1000)
        rrow=[]
        prow=[]
        for i in range(2):
            low,high=production(k,i)
            r=F('.975')+F('.36')*low/k
            w=F(32,45)*high/L[i]
            rrow.extend([floor(r,price_scale)]*2)
            prow.extend([0,ceil(w,unit)])
        rates.append(rrow)
        pay.append(prow)
    rates=np.asarray(rates,dtype=np.int64)
    pay=np.asarray(pay,dtype=np.int64)
    require(rates.min()>price_scale and rates.max()<2*price_scale)
    require(pay.min()>=0 and pay.max()<3*unit)
    den=11520
    q=[[F(7,8),F(1,8)],[F(1,8),F(7,8)]]
    un=[[F(3,5),F(1,4)],[F(2,45),F(1,60)],[F(3,4),F(1,3)],[F(7,96),F(1,36)]]
    mat=[]
    for v in range(4):
        row=[]
        for j in range(2):
            for prob in (un[v][j],1-un[v][j]):
                num=den*q[v//2][j]*prob
                require(num.denominator==1)
                row.append(int(num))
        require(min(row)>0 and sum(row)==den)
        mat.append(row)
    mat=np.array(mat,dtype=np.int64).T
    ids=np.arange(n,dtype=np.int64)
    first=(966*ids+999)//1000
    second=n-1-(965*(n-1-ids))//1000
    require(first.max()<n and first.min()>=0 and second.max()<n and second.min()>=0)
    def step(V):
        require(V.max()<=300*unit and V.min()>=0)
        aux=((V+pay)*price_scale+rates-1)//rates
        b=(aux@mat+den-1)//den
        return np.column_stack([b[first,:2],b[second,2:]])
    V=np.zeros_like(rates)
    for _ in range(1800):
        V=step(V)
    V=V+10000
    slack=(V-step(V)).min()
    require(slack>=0 and V.max()<300*unit)
    y=F(32,45)*production(K0,0)[0]
    gap=99*y-F(int(V[0,1]),unit)
    require(gap>F('.1'))
    print('wage supersolution, scale 10^6, first row',*V[0])
    print('largest ordinate, minimum slack, gap lower, scale 10^6',V.max(),slack,floor(gap,unit))


if __name__=='__main__':
    dynamics()
    thresholds()
    payroll()
