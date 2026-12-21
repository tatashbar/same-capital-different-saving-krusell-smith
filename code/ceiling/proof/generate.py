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
grid=list(csv.reader(open('../previous/prior/lower/improved.csv')))[1:]
dr=iter(open(sys.argv[1]))
joint=iter(open(sys.argv[2]))
credits=iter(list(csv.reader(open('../previous/credit/tilt.csv')))[1:])
loss=iter(open('../previous/losses/gain_loss.txt'))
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
                assert (r,z,w,p)==(h,i,j,t) and v<=0 and 0<=l<=60000000
                print(t,v,l)
    for t in (-150,-100,-50,-25,-10,-5,0,5,10,25,50,100,150):
        print(t)
        for i in (0,1):
            n,j,v,*x=map(int,next(dr).split())
            assert (n,j,v)==(h,i,t) and len(x)==25
            for d0 in (1,5):
                for q in range(25):
                    p0=q//d0%5
                    if p0:
                        assert abs(x[q]-x[q-d0])*4<=750000000
                    if 0<p0<4: assert x[q+d0]+x[q-d0]>=2*x[q]
                    if q%5 and q//5: assert 16*abs(x[q]-x[q-5]-x[q-1]+x[q-6])<=6000000000
            # Stock derivative for the plain plane, scaled by 10^13
            for b0 in range(4):
                for g0 in range(4):
                    for b1 in (b0,b0+1):
                        for g1 in (g0,g0+1):
                            db=b1*(x[5*b0+5+g1]-x[5*b0+g1])
                            dg=g1*(x[5*b1+g0+1]-x[5*b1+g0])
                            lower=-320*(max(db,0)+max(dg,0))-t*(48 if t>=0 else 39)*10**7
                            upper=-320*(min(db,0)+min(dg,0))-t*(39 if t>=0 else 48)*10**7
                            assert -9*10**10<=lower<=upper<=20*10**10
            print(*x)
    if h<2100:
        for t in (-10,-5,0,5,10,25):
            print(t)
            for lam in range(1,9):
                for i in (0,1):
                    n,j,v,z,*x=map(int,next(joint).split())
                    assert (n,j,v,z)==(h,i,t,lam) and len(x)==4 and max(x)-min(x)<=100000000
                    print(*x)
for z in (credits,loss,dr,joint): assert next(z,None) is None
