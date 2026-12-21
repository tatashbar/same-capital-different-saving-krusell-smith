from fractions import Fraction as Q
def need(x):
    if not x:raise ArithmeticError
r=Q(47,10**6)
z=Q('3.762')
p=Q('.00508')
b,g=Q('.035'),Q('.038')
lo,hi=z-(p+r)/b,z+r/g
need(Q('3.6154')<lo<hi<Q('3.7633') and hi-lo<Q('.15'))
a=Q(7,8)
need(2*a**399*(8*400+56)+a**399<Q(1,10**18))
need(2*r/128<Q('.00000074'))
need(400+3*1400+2<5000 and 127+1000<1400)
u=Q('.15')*Q('.965')**1000
need(u<Q(1,10**15))
need(Q('.034')*r/g-2*u>Q('.000042'))
l,h=Q('3.64'),Q('3.74')
for sg in [-1,1]:
    B=z-(p-sg*r)/b
    G=z+sg*r/g
    need(B<l<h<G)
    need(h+b*(B-h)>l+g*(G-l))
    need(G-Q('.15')*(1-g)**400>h)
k=(1+3*b)/(1+3*g)
need(Q('3.670623')<z-(p+2*r)/(b+k*g) and z-(p-2*r)/(b+k*g)<Q('3.73055'))
print('Rare perturbation, time windows, collision interval and mean passed')
