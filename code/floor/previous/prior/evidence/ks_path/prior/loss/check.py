"""Exact supplementary constants for the loss-increment obstruction.
Run from any directory using Python 3.10+. Standard library only.
"""
from fractions import Fraction as Q

def check(name,v):
    if v<=0: raise ArithmeticError((name,v))
    print(name, 'positive margin x 10^12, rounded down', int(v*10**12))

beta=Q('.99')
d=Q('.975')
eta=Q('.0005')
def output(k,i,h=0):
    t=Q(k)**9*(beta+Q(i,50))**25*(1+Q(i,15))**16
    u,v=0,10**16
    while v>u+1:
        m=(v+u)//2
        if Q(m,10**15)**25<=t:u=m
        else:v=m
    if not (Q(u,10**15)**25<=t<Q(v,10**15)**25):raise ArithmeticError
    return Q(u+h,10**15)
def F(k,i,h=0):return d*Q(k)+output(k,i,h)
def R(k,i,h=0):return d+Q('.36')*output(k,i,h)/Q(k)
x=Q('36.23')
b=Q('37.398')
w=Q('.95475')
check('maximum return below 1.0131',Q('1.0131')-R(x,1,1))
check('gross return above .99',R(120,0)-Q('.99'))
check('bad displacement at m below .0104',Q('.0104')-Q('.009')*8*beta*R(x,0,1)/7)
for j in (0,1):
    u=(Q('.9375'),Q('.9485'))[j]
    v=(Q('.0104'),Q('.226'))[j]
    T=max(t+v+u-w*F(t,j) for t in (x,b))
    check('loss anchor '+str(j),Q('.061')-T/w)
    check('consumption anchor '+str(j), F(x,j)-x-v-Q('2.68'))
    check('net output increases '+str(j),R(b,j)-1)
check('initial affine floor',Q('1.75034834')-Q('1.39')-Q('.00975')*36)
check('inverse return curvature',Q('1.64')-Q('1.28')*(R(x,1,1)-d)/R(120,0)-Q('1.5'))
rows=[('120','.9793','.20'),('80','.9753','.043'),('43.65','.96','.0134')]
for stock,rz,bz in rows:
    top,r,z=map(Q,(stock,rz,bz))
    lo,hi=R(top,0),R(top,0,1)
    v,t=(Q('1.39'),Q('.00975')) if top>=80 else (Q('1.88'),Q('.02'))
    check(stock+' floor increment', Q('.75')*(v+t*x)/top-t)
    a=(1-r)/beta+(v+t*top)*Q('.64')*(lo-d)/(top*beta*hi**2)
    check(stock+' secant', (1+a)*r-1)
    check(stock+' contraction', (1+a-1/(beta*lo))*z-eta)
    if top==120:
        check('first ceiling',80-b-Q('.226')-r*(F(80,1,1)-F(b,1))-z)
    else:
        check(stock+' reverse',Q('.11')-Q('.061')-eta-z/(beta*lo))
        check(stock+' ascent',(Q(4) if top==80 else Q('.5'))*(1-r*Q('1.0131'))-z)
check('bad cannot reach M',Q('42.2')-b-4)
check('new top below 43.65',Q('43.65')-Q('43.5')-Q('.11'))
check('improved consumption anchor',Q('2.68')-Q('.043')-Q('1.88')-Q('.02')*b)
check('improved consumption slope',(1-Q('.9753'))*Q('.99')-Q('.02'))
for cut,goal in [(295,310),(285,300)]:
    k=Q('42.2')
    c=R(k,1,1)
    h=R(k,0,1)*(8*cut-7*(cut+Q('.64')*output(k,1))/c)-Q('.64')*output(k,0)
    check('wage transfer above '+str(cut),goal-max(cut,h)-Q(26,2))
