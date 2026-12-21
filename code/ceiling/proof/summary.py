"""Rational reconstruction of the reported certificate and rule."""
from fractions import Fraction as F
from pathlib import Path
from math import ceil, isqrt
import re
src = Path('../KS_Population.tex').read_text()
table = Path('adjusted.txt').read_text().splitlines()
w = [list(map(int,line.split())) for line in table[1:]]
density,cost = map(int,table[0].split())
assert len(w)==14 and all(len(row)==33 for row in w)
assert density==2 and 0<cost<=500*10**7
for j,row in enumerate(w):
    v,s,r=[(6001,391,241),(4001,901,1201),(2100,901,1201),(33,16,16),
           (401,161,221),(1300,801,1201),(7,4,6)][j//2]
    assert max(map(abs,row))<=v*10**7
    if j//2 in (1,2,4,5): assert min(row)>=0
    delta=[y-x for x,y in zip(row,row[1:])]
    assert density*max(map(abs,delta))<=s*10**7
    assert density**2*max(abs(y-x) for x,y in zip(delta,delta[1:]))<=r*10**7
for row in table[-2:]: assert row in ' '.join(src.split())
from forecast import HCOEF
for row in HCOEF: assert ' '.join(map(str,row)) in src
rows=Path('adjusted.out').read_text().splitlines()
S=10**13
nk,ns=12,1400
assert rows[0]==f'witness adjusted.txt scale {S} cells 704 subdivisions {nk} {ns}'
a,b=[int(x.split()[4]) for x in rows[1:3]]
delta=F(1,50*nk)
sk=ceil(S*5600*delta**2/8)+ceil(S*F('.001')*401*delta/2)+ceil(S*F('.031')*F(cost,10**7)*delta/4)
ss=ceil(S*F(52000,8*ns**2))+S//5000
upper=ceil(F(a+b,2))+sk+ss
assert all(str(x) in src for x in (a,b,sk,ss,upper))
assert [int(x) for x in re.findall(r'\d+',rows[3])]==[sk,ss,upper]
units=S//10**6
ppm=1+isqrt((upper-1)//units)
assert ppm==995 and (ppm-1)**2*units<upper<ppm**2*units<S
assert [int(x) for x in re.findall(r'\d+',rows[4])]==[ppm,(ppm**2*units-upper)*10**6]
assert '995 ppm (0.0995' in src
assert F('418.815')<1424/F('3.4')<F('418.825')
print('Upper MSE in squared ppm',F(upper,units))
print('Slack to 1000 ppm in squared ppm',F(S-upper,units))
print('Slack to 995 ppm in squared ppm',F(ppm**2*units-upper,units))
print('Stationary and almost sure upper time RMS ceiling in ppm',ppm)
