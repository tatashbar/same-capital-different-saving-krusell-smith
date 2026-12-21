from fractions import Fraction as F
from math import isqrt
from pathlib import Path
# Acceptance of printed ceilings, after run.sh has matched the integer verifier.
rows=Path('checked.txt').read_text().splitlines()
def show(x):
    return x.numerator//x.denominator
for offset,goal in [(1,2043),(6,1557)]:
    a,b=[int(rows[offset+j].split()[5]) for j in [1,2]]
    v=rows[offset+3].split()
    k,q,upper=[int(v[i]) for i in [2,6,-1]]
    assert k==39062500000 and q==16784667969 and upper==(a+b+1)//2+k+q
    m=F(upper,10**7)
    assert (goal-1)**2 < m < goal**2
    print(rows[offset], 'MSE upper in 1e-7 squared ppm', upper, 'slack in same units', goal**2*10**7-upper)
assert F(2043,1)/F('3.4')<F('600.883')
assert F(2043,1)/F('3.366388')<F('606.882')
v=F('.99')*(F('.36')+F('.025')/F('.01'))/(1-F('.99')*F('.965'))
assert F('63.41')<v<F('63.42') and F('.075')*v>F('4.75')
assert 1158685-90-1076**2==819 and 1967775-90-1402**2==2081
assert F(1606572,10**10)-F(2,10**7)-F(3,10**9)>F('.00016')
print('Ceiling ratios, price sensitivity test and obstruction margins verified.')
