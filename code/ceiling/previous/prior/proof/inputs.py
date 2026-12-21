from fractions import Fraction as F
from pathlib import Path
import csv
S=10**13
for j in range(2):
    for k in range(36,52):
        x=F(99+2*j,100)**25*k**9*F(16,15)**(16*j)*S**25
        l,h=0,10*S
        while h-l>1:
            m=(l+h)//2
            if m**25<=x:l=m
            else:h=m
        assert l**25<=x<(l+1)**25
        print(l)
g=list(csv.reader(open('../lower/improved.csv')))[1:]
rows=iter(Path('../extension/inherited.txt').read_text().splitlines())
for h in range(1811,2515):
    u,v,b,a=map(int,g[h-1800])
    assert u==h and v==h+1
    print(h,b,a)
    for t in (-150,-100,-50,-25,-10,-5,0,5,10,25,50,100,150):
        d=[]
        for i in range(2):
            n,j,w,p=map(int,next(rows).split())
            assert (n,j,w)==(h,i,t)
            d.append(p)
        print(t,*d)
