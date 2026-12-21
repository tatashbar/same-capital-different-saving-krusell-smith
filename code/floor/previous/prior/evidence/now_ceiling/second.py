"""Independent check of the fitted-rule squared-error certificate."""
from fractions import Fraction as F
from math import factorial, comb, floor, ceil
from subprocess import run
from tempfile import TemporaryDirectory
from pathlib import Path
import csv
def require(b):
    if not b: raise ArithmeticError
def read(file):
    return [list(map(int,t.split())) for t in Path(file).read_text().splitlines()]
[w],vb,vg,L,K=read('kink.txt')
require(0<w<500*10**6)
for r in (vb,vg,L,K):
    require(len(r)==9 and sum(map(abs,r))<10**13)
for r in (L,K):
    n=10000
    q=[t*n**(8-i) for i,t in enumerate(r)]
    def poly(z):
        v=0
        for a in q[::-1]:v=v*z+a
        return v
    z=min(map(poly,range(-n,n+1)))
    M=sum(i*(i-1)*abs(a) for i,a in enumerate(r))
    margin=F(z,n**8)-F(M,8*n*n)
    print('positive margin x 1e6',floor(margin),flush=True)
    require(margin>10**6)
def add(*terms):
    f={}
    for t in terms:
        if type(t)!=dict:t={(0,0):F(t)}
        for a,c in t.items():f[a]=f.get(a,0)+c
    return f
def mul(*terms):
    f={(0,0):F(1)}
    for t in terms:
        if type(t)!=dict:t={(0,0):F(t)}
        z={}
        for (i,j),a in f.items():
            for (k,l),b in t.items():
                p=(i+k,j+l);z[p]=z.get(p,0)+a*b
        f=z
    return f
def shift(r):
    return {(i-j,j):F(a*comb(i,j),10**6*9**j) for i,a in enumerate(r) for j in range(i+1)}
def direct(r):
    return {(i,0):F(a,10**6) for i,a in enumerate(r)}
def ln(z):
    def part(x):
        t=(x-1)/(x+1)
        require(abs(t)<=F(1,3))
        v=0
        for i in range(49,0,-2):v=F(2,i)+t*t*v
        return v*t
    return 5*ln2+part(z/32) if z>=32 else part(z)
ln2=ln(F(2))
A=[F('0.99')**25,F('1.01')**25*F(16,15)**16]
D=10**21
def root(z):
    x=z.numerator*D**25//z.denominator
    r=0
    for j in range(72,-1,-1):
        p=r+2**j
        if p**25<=x:r=p
    require(r**25<=x<(r+1)**25)
    return F(r,D)
require(12*F(1,3)**51/51*F(9,8)<F(1,D))
S=10**16;H=10**12
buf=[]
def emit(*args):buf.append(' '.join(str(z) for z in args))
def emitpoly(f):
    m,n=max(i for i,j in f),max(j for i,j in f)
    emit(m,n)
    for i in range(m+1):emit(*(floor(S*f.get((i,j),0)) for j in range(n+1)))
for z,n in [(F('2.41'),44),(F('.1152'),11),(F('.02'),9)]:
    require(z**(n+1)/factorial(n+1)/(1-z/(n+2))<F(1,10**19))
rho=[]
for i in [0,1]:
    a=root(A[i])
    c=floor(D*a*sum(F('-2.4064')**k/factorial(k) for k in range(45)))
    s={(k,0):F(c,D)*F('-.1152')**k/factorial(k) for k in range(12)}
    R=add(F('.96525'),mul(F('.3564'),s));rho.append(R)
    N=add(F('.975'),s)
    pos={(0,k):F(1,(50**k)*factorial(k)) for k in range(10)}
    neg={(0,k):(-1)**k*t for (j,k),t in pos.items()}
    t=add(-1,mul(N,neg))
    v,p=(vb,vg) if i==0 else (vg,vb)
    m=[F(7*x+y,8) for x,y in zip(v,p)]
    d=[F('.035'),F('.037')][i]
    lk=F(floor(D*ln([F('36.61'),F('42.46')][i])),D)
    err={(0,0):d*(F('3.76')-lk),(1,0):F('.18')*d,(0,1):F('.02')}
    drift=add(mul(10**6,err,err),F('-7.8'),shift(m),mul(-1,direct(v)))
    C=add(N,mul(-1,pos))
    h=direct([65000,-4500]);h2=shift([65000,-4500])
    for a in (0,1):
        for b in (0,1):
            emitpoly(add(mul(R,drift),mul(C,direct(L)),mul(-1,R,t,shift(L)),
                         mul(a,direct(K),add(C,mul(-1,R,h))),
                         mul(-b,R,shift(K),add(t,mul(-1,h2)))))
coeffs=[[3086039386405,386476108944,-11665537651,1115200847,-136638177,19624045,-2806123],
        [3108067579326,387250267245,-11725861499,1122473200,-137471681,19862327,-2990069]]
with open('../ks_path/forecast/forecast.csv') as f:
    rows=csv.reader(f);next(rows)
    increments={int(r[0]):list(map(int,r[1:])) for r in rows}
cells=read('../mid_mean/alt/out')
require(len(cells)==1468)
for k,(j,i,r) in enumerate(cells):
    require(j==1811+k//2 and i==k%2 and abs(r)<10**10)
    l,h=F(j,50),F(j+1,50)
    require(increments[j][0]==j+1)
    d=F(increments[j][i+1],10**6)
    P=sum(F(a,10**12)*((h-45)/9)**z for z,a in enumerate(coeffs[i]))
    f=root(A[i]/h**16)
    require(F('-.64')*f-F('.039')+P/l<0)
    lower=F('.975')+f-P/h
    upper=1+d/(l if d>=0 else h)
    X=lambda k:(ln(k)-F('3.76'))/F('.18')
    emit(i,floor(H*X(l))-1,ceil(H*X(h))+1,
         floor(H*50*ln(lower))-1,ceil(H*50*ln(upper))+1)
    emit(11,*(floor(S*F(w*r,10**16)*rho[i][t,0]) for t in range(12)))
with TemporaryDirectory(dir='.') as tmp:
    run(['g++','-std=c++17','-O3','-fsanitize=undefined','-fno-sanitize-recover=all','second.cpp','-o',tmp+'/second'],check=True)
    run([tmp+'/second'],input='\n'.join(buf)+'\n',text=True,check=True)
require(2793**2>7800000)
