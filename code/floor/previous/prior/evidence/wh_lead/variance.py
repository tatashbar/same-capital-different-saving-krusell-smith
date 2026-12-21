"""Rational comparison constants for the conditional variance argument."""
from fractions import Fraction as Q
def need(v):
    if not v:raise ArithmeticError
b0,g0,r=Q('.034'),Q('.037'),Q(7,8)
s=Q('.00005')
def D(b,g):return b+g+6*b*g
def U(z,b,g):return Q('.005525')+Q('.0065')*(z-Q('3.740'))+Q('.074')*(b-Q('.036'))-Q('.062')*(g-Q('.037'))
def kappa(b,g):return D(b,g)/(1+3*g)
need(kappa(Q('.036'),Q('.039'))<Q('.075'))
need(Q('3.8')-(Q('.00378')-2*s)/Q('.075')<Q('3.755'))
t=Q('.91')
for b in (b0,Q('.036')):
    for g in (g0,Q('.039')):
        need(t*t*D(b,g)**2>=2*(b*b+g*g))
u,v=(1-b0)**2,(1-g0)**2
det=(1-r*u)*(1-r*v)-(1-r)**2*u*v
need(det>0)
l0=(1-r*v+(1-r)*u)/(2*det)
l1=(1-r*u+(1-r)*v)/(2*det)
need(l0>l1>0)
c=7*(l0+l1)+9
w=r*l0+(1-r)*l1
need(c<Q('109.407') and w<Q('7.224'))
def check(z,m,V):
    z,m,V=Q(z),Q(m),Q(V)
    # mD-gU is affine in b, convex quadratic in g
    for b in (b0,Q('.036')):
        gstar=(U(z,b,0)-m*(1+6*b))/(2*Q('.062'))
        g=max(g0,min(Q('.039'),gstar))
        need(m*D(b,g)>g*U(z,b,g))
    A=c*m*m+(c*t*t+2*w)*s*s
    B=2*c*m*t
    C=4*w*(1-b0)
    need(V>A and (V-A)**2>s*s*(B*B+C*C*V))
    print(z,m,V)
rows=[('3.800','.002719','.000859'),('3.780','.002657','.000821'),('3.775','.002641','.000812'),('3.770','.002626','.000803'),('3.765','.002611','.000794')]
if __name__=='__main__':
    for row in rows:check(*row)
