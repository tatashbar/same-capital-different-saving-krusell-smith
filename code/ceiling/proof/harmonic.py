"""Rational verification for the outer harmonic gap. Run beside check.cpp."""
from fractions import Fraction as F
from pathlib import Path
A = 10**12
N = 500
P = (9*N)**6
S = 10**10
coeff = [
    [3086039386405,386476108944,-11665537651,1115200847,-136638177,19624045,-2806123],
    [3108067579326,387250267245,-11725861499,1122473200,-137471681,19862327,-2990069]]
loss = [[54826,18563],[63790,19292]]
source = Path('check.cpp').read_text()
for row in coeff + loss:
    assert ','.join(map(str,row)) in source
def endpoint(n,j):
    # T = (H - ell)/rho, in increasing order over the stock interval.
    h = sum(a*(n-45*N)**r*(9*N)**(6-r) for r,a in enumerate(coeff[j]))
    z = 99+2*j
    L = 15+j
    num = (S*z)**25 * n**9 * L**16
    den = 100**25 * N**9 * 15**16
    y,upper = 0,10*S
    while upper-y>1:
        m = (y+upper)//2
        if m**25 * den <= num: y=m
        else: upper=m
    assert y**25 * den <= num < (y+1)**25 * den
    # rho = 99/100 * (975/1000 + 360/1000 * Y / k).
    r = 99*(975*S*n + 360*N*y)
    r1 = r + 99*360*N
    R = 100000*S*n
    out = []
    for i in range(2):
        top = (h-loss[i][j]*1000*P)*R*S
        assert top>0
        out.append((top//(r1*A*P), -((-top)//(r*A*P))))
    return out
lo,hi,ceiling=S,0,0
for n in range(1811*N//50,2515*N//50+1):
    current = [endpoint(n,j) for j in (0,1)]
    if n>1811*N//50:
        for i in (0,1):
            lo=min(lo,previous[1][i][0]-current[0][i][1])
            hi=max(hi,current[1][i][1]-previous[0][i][0])
            ceiling=max(ceiling,current[0][i][1],current[1][i][1])
    previous=current
assert 15*S//1000<lo and hi<17*S//1000 and ceiling<34*S//10
assert F('.032') < F(7,64)/F('3.4')
assert F('.982') < 1-16*F('.032')*F('.035')
assert F('.996')<1/F('1.004')
assert (1+F('.160')+6*F('.006'))/F('.99')<F('1.21')
print('Outer harmonic comparison in 1e-10 units, minimum spread, maximum spread, maximum level',lo,hi,ceiling)
