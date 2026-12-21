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
import sys
grid=list(csv.reader(open('../prior/lower/improved.csv')))[1:]
dr=iter(open(sys.argv[1]))
credits=iter(list(csv.reader(open('../credit/tilt.csv')))[1:])
loss=iter(open('../losses/gain_loss.txt'))
a=b=0
cap=[(0,0)]
for _ in range(13):
    a,b=F('.8')*F('1.02762')*(1+a),F('.8')*(F('.03853')*(1+a)+b)
    cap.append((a*S//1,-(-b*S//1)))
for x,y in cap: print(x,y)
for h in range(1811,2515):
    a,b,c,d=map(int,grid[h-1800])
    assert (a,b)==(h,h+1)
    print(h,c,d)
    for j in (0,1):
        hh,jj,B,g=map(int,next(credits))
        assert (h,j)==(hh,jj) and g>=1300000
        print(B,g,0)
    for i in [0,1]:
        for j in [0,1]:
            for t in [1,2,5,10,15,25,40,65,100,160]:
                r,z,w,p,v,l=map(int,next(loss).split())
                assert (r,z,w,p)==(h,i,j,t) and 0<=l<=60000000
                print(t,v,l)
    for t in (-150,-100,-50,-25,-10,-5,0,5,10,25,50,100,150):
        print(t)
        for i in (0,1):
            n,j,v,*x=map(int,next(dr).split())
            assert (n,j,v)==(h,i,t) and len(x)==4 and max(x)-min(x)<=450000000
            print(*x)
for z in (credits,loss,dr): assert next(z,None) is None
