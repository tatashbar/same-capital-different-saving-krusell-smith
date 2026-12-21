from fractions import Fraction as F
import csv
def test(x):
    if not x: raise ArithmeticError("barrier check failed")
S=10**10
E=10**14
def root(x):
    a,b=0,100*E
    n,d=x.numerator*E**25,x.denominator
    while b-a>1:
        m=(a+b)//2
        if m**25*d<=n:a=m
        else:b=m
    test(a**25*d<=n<b**25*d)
    return F(a,E)
A=[F('.99')**25,F('1.01')**25*F(16,15)**16]
co=[[3086039386405,386476108944,-11665537651,1115200847,-136638177,19624045,-2806123],[3108067579326,387250267245,-11725861499,1122473200,-137471681,19862327,-2990069]]
def H(k,j,r=0):
    return sum(F(co[j][a]*(a if r else 1),10**12*9**r)*((k-45)/9)**(a-r) for a in range(r,7))
def Y(k,j):
    return root(A[j]*k**9)
def rho(k,j,u=0):
    return F('.99')*(F('.975')+F('.36')*(Y(k,j)+F(u,E))/k)
def loglo(k):
    def part(x):
        z=(x-1)/(x+1)
        test(0<=z<=F(1,3))
        return 2*sum(z**n/n for n in range(1,30,2))
    return (5*part(F(2))+part(k/32))*10**10//1
L=[[54826,18563],[63790,19292]]
# Global polynomial and production shape checks for 36 through 51
for j in [0,1]:
    v=co[j]
    for n,low,up in [(0,2,4),(1,F('.039'),F('.048')),(2,F('-.0005'),0)]:
        b=[F(v[t]*[1,t,t*(t-1)][n],10**12*9**n) for t in range(n,7)]
        test(low<b[0]-sum(map(abs,b[1:])) and b[0]+sum(map(abs,b[1:]))<up)
    test(F('.99')<rho(F(51),j)<rho(F(36),j,1)<F('1.004'))
    test(F('.64')*F('.36')*(Y(F(36),j)+F(1,E))/36**2<F('.0008'))
test(sum(abs(x-y)for x,y in zip(*co))<3*10**10)
from pathlib import Path
import sys
base=Path(sys.argv[1])
out=open('input.dat','w')
def wr(*args):print(*args,file=out)
def load(name,header,delim=','):
    with open(base/name) as stream:
        if header:next(stream)
        return [list(map(int,row)) for row in csv.reader(stream,delimiter=delim)]
band={r[0]:r[2:] for r in load('prior/lower/improved.csv',True)}
band2={r[0]:r[2:] for r in load('prior/barrier/forecast.csv',True)}
credit=[{(a,i):(b,g) for a,i,b,g in load('credit/'+name+'.csv',True)} for name in ['tilt','credit']]
ls=load('losses/loss.txt',False,' ')
g=load('losses/gain_loss.txt',False,' ')
losses={}
for r,v in zip(ls,g,strict=True):
    test(r[:4]==v[:4])
    losses.setdefault(tuple(r[:3]),[]).append((r[3],r[4],v[4],v[5]))
AM=load('weighted/upper.txt',False,' ');Z=load('weighted/zupper.txt',False,' ')
D=load('prior/extension/inherited.txt',False,' ')
dr={}
for r,v,w in zip(AM,Z,D):
    test(r[:3]==v[:3]==w[:3])
    dr.setdefault(tuple(r[:2]),[]).append([r[2]]+r[3:]+v[3:]+w[3:])
with open(base/'resets/checked.txt') as stream:
    next(stream)
    for n in range(36,51):
        r=list(map(int,next(stream).split()))
        test(r[0]==n and r[1]==min(503,10*(n+1)))
        wr(*r[2:4])
for a in range(1812,2516):
    k=F(a,50)
    wr(loglo(k))
    for j in (0,1):
        h=H(k,j); y=Y(k,j); p=F('.975')*k+y-h
        # True p and rho are between the integer below and its successor plus one unit.
        r=rho(k,j)
        pp=p*S//1
        test(F('.90')<F('.975')+F('.36')*y/k-H(k,j,1)<F('.9689'))
        yfit=k**(1000-[35,37][j])*[F('36.61'),F('42.46')][j]**[35,37][j]
        b=int(float(k)*(float([F('36.61'),F('42.46')][j]/k)**([35,37][j]/1000))*S)
        while F(b,S)**1000<yfit:b+=1
        test(F(b,S)**1000>=yfit)
        wr(pp,h*S//1,r*S//1,b-pp)
        if a==2515:continue
        wr(band[a][j],band2[a][j],*(x for dd in credit for x in dd[a,j]))
        for v in (0,1):
            test(len(losses[a,j,v])==10)
            for r in losses[a,j,v]:wr(*r)
        test(len(dr[a,j])==13)
        for r in dr[a,j]:
            test(abs(r[0])<=150 and max(map(abs,r[1:]))<S)
            wr(*r)
out.close()
