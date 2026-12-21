"""Matched bounds on the adjusted rule in ppm, by crossing two affine lines."""
from fractions import Fraction as Q
from pathlib import Path
def logbracket(t):
    def l(x):
        a=(x-1)/(x+1);assert 0<a<=Q(1,3)
        return 2*sum(a**j/j for j in range(1,37,2))
    p=l(t/32)+5*l(Q(2))
    return p,p+12*Q(1,3)**37/(37*(1-Q(1,9)))
loB,hiB=logbracket(Q('36.61'));loG,hiG=logbracket(Q('42.46'))
b,g=Q('.035'),Q('.037'); k=(1+3*b)/(1+3*g)
w=Q(int(Path('../mid_ratio/fits.txt').read_text().splitlines()[0]),10**6)
assert w==Q('284.501078')
cross=Q('3.710060')-Q('3.76')/w
s=850
V=s*s*(1+k*k)/2
L=b+g*k
assert w>s*L>0
def term(x,xB,xG):return 10**6*s*(L*x-b*xB-k*g*xG)
cap=7800000+V-term(cross,hiB,hiG)
bias=V-term(Q('3.698149057834'),loB,loG)/2
assert bias>0 and bias*bias>61**2*V and cap<2696**2
print('adjusted lower and upper squared margins, rounded down', (bias*bias/V-61**2)*1000//1,(2696**2-cap)*1000//1,'thousandths')
assert Q(2696,61)<Q('44.2') and Q(2793)/Q('3.48')<803
assert Q('3.486')**2<2*Q('6.078259')<Q('3.487')**2
assert 30/Q('.035')+Q(149000,720)/Q('.26')<1660
assert Q('6.078259')+Q('444.23')>450+Q('6.0576e-6')*1660*30+Q('1e-10')*1660
print('ratios and sensitivity passed')
