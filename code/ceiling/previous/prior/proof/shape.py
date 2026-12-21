"""Rational bounds used to extend the finite check to closed cells."""
from fractions import Fraction as F
from forecast import HCOEF
from pathlib import Path
from csv import reader
D=F
code=Path('certify.cpp').read_text()
for j,row in enumerate(HCOEF):
    assert ','.join(map(str,row)) in code
    for r,lo,hi in [(0,2,4),(1,D('.039'),D('.048')),(2,D('-.0005'),0)]:
        cs=[D(w*(1,n,n*(n-1))[r],10**12*9**r) for n,w in enumerate(row) if n>=r]
        assert lo<cs[0]-sum(map(abs,cs[1:]))<=cs[0]+sum(map(abs,cs[1:]))<hi
    for k in [36,51]:
        v=D(99+2*j,100)**25*k**9*D(16,15)**(16*j)
        def y(r):return (r-D('.975'))*k/D('.36')
        assert y(D('1.003'))**25 < v < y(D('1.014'))**25
        H=sum(c*D(k-45,9)**i for i,c in enumerate(row))/10**12
        assert (H+D('.025')*k-D('.60'))**25<v<(H+D('.025')*k+D('.60'))**25
for u,v,b,a in list(reader(open('../lower/improved.csv')))[12:716]:
    assert max(int(b),int(a))<400000
assert D('.99')*D('1.003')>D('.99') and D('.99')*D('1.014')<D('1.004')
assert D('.64')*D('.039')/36<D('.0008')
assert D('1.64')*D('.0008')/36<D('.000037')
z=D('.99')
a=D('.0008')
b=D('.000037')
assert D('.048')/z+4*a/z**2<D('.054')
assert D('.0005')/z+(2*D('.048')*a+4*b)/z**2+8*a*a/z**3<D('.001')
assert D('.001')+D('.102')/400<D('.005')
assert D('.005')+D('1.054')*D('.4')<D('.5')
assert D('.4')/z<D('.405')
assert D('.05')/z+D('.4')*a/z**2<D('.052')
assert D('.0013')/z+(D('.1')*a+D('.4')*b)/z**2+D('.8')*a*a/z**3<D('.0016')
assert D('.001')+D('.054')*D('.0013')+D('.0021')<D('.004')
assert D('1.02')*D('.065')<D('.067')
assert D('1.02')*D('.004')+D(10,3)*D('.065')**2<D('.019')
assert D('1.02')*D('1.054')<D('1.08')
assert 1000*(2*D('.0013')/36+D(2,36**2))+4<6
qcost=151+2*(D(1101,2)+2*871*D('1.08')+4000*D('.0011'))+4000*D(10,3)*D('1.054')**2
prod=(1101+871*D('.0013'))/2+2*871*D('.067')+4000*D('.019')
kcost=2*151+381*D('.0013')+4*prod+540+2000*D('.15')*D('.0021')
assert qcost<22000 and prod<750 and kcost<5000
assert D(1,35)**10/(1-D(1,35))<D(1,10**13)
assert 2*D(1,5)**23/(23*(1-D(1,25)))<D(1,10**13)
print('Upper bounds on curvature costs in thousandths (rounded up), q and K:', *[-(-v*1000//1) for v in (qcost,kcost)])
