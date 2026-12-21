"""Independent exact checks of all candidate rows and payment constants."""
import sys,csv,re
from pathlib import Path
from fractions import Fraction as Q
here=Path(__file__).resolve().parent
ks=here.parent/'ks_path'
sys.path.insert(0,str(ks/'forecast'))
from common import need, floor_root, P, A, L, price, S
from ast import literal_eval
rows=[]
for line in (here/'checked.txt').read_text().splitlines()[1:]:
    a,n,rest=line.split(' ',2)
    D,M,R=map(literal_eval,re.findall(r'(?:\[\[.+?\]\]|\[\d+, \d+\])',rest))
    rows.append((Q(a),int(n),[Q(t,10**7) for t in D],M,R))
need(len(rows)==9)
d0=rows[0][2]
r=[[Q('.999283'),Q('.997049')],[Q('1.001459'),Q('.999229')]]
coef=([3087054644066,386563951979,-11670428918,1115816699,-136264736,19481080,-3110739],
   [3108986626376,387335945763,-11730416891,1123144523,-137307685,19648871,-3140133])
mass=[Q(1,10),Q(1,25)]
def Qij(i,j):return Q(7 if i==j else 1,8)
def prob(i,e,j):return P[2*i+e][2*j]/Qij(i,j)
def root25(x,upper=0):return Q(floor_root(x*10**150)+upper,10**14)
def Y(i,x):return root25(A[i]**25*x**9*L[i]**16)
def C(i,k):
    t=0
    for a in coef[i][::-1]:t=t*(k-45)/9+a
    return t/10**12-Q((660,590)[i],10**6)
need(Q('1.14')**25>(Q('50.9')/36)**9)
for k in range(3623,5090):
    lo,hi=Q(k,100),Q(k+1,100)
    w=root25((lo/36)**9)
    for i in (0,1):
        h=mass[i]; u=Q((9375,9485)[i],10000)
        capital=Q('.95475')*(Q('.975')*lo+Y(i,lo))-u
        growth=Q('.95475')*(Q('.975')+Y(i,hi)/hi)-u/lo
        for j in (0,1):
            rho=Q('.99')*(Q('.975')+Q('.36')*(Y(j,capital)+Q(1,10**14))/capital)
            need(capital>36 and growth**9>(rho*r[i][j])**25)
            p,q=prob(i,0,j),prob(i,1,j)
            z=C(j,hi)
            G=Q('.0017')+(p-q)*w*d0[j]
            for tilt,n,d,B,cap in rows:
                target=d[j]*w
                x=z-(1-h)*G+(2*p-1)*target
                y=z+h*G+(2*q-1)*target
                need(min(x,y)>0)
                need((1+target/min(x,y))**2<Q('1.05'))
                a=p*(1-p);b=q*(1-q)
                need(a*y*y>b*x*x)
                need((h*a*y+(1-h)*b*x)*target**2*10**12>B[i][j]*x*y)
print('All cell and loss checks passed')
for t,n,d,B,cap in rows:
    prev=d0 if not n else last
    for i in (0,1):
        if n:
            need(d[i]>prev[i])
        else:need(d==d0)
        need(mass[i]*Q('1.14')*(d[i]-d0[i])*10**12<=cap[i]*Q('36.23'))
        W=Q((2557,2549)[i],1000)
        need(price(36,i)[1]>W*S)
        x=(W-d[i])/99; b=[]
        for j in (0,1):
            p,q=prob(i,0,j),prob(i,1,j)
            v=(p-q)*r[i][j]*prev[j]
            need(x*(1-p)>q*v)
            b.append(x+v)
        need(b[0]>b[1])
        f=Qij(i,1)
        if n==0:need(b[0]*b[1]>d[i]*((1-f)*b[1]+f*b[0]))
        else:
            need((1-f)*(1+t*f)**2*b[0]+f*(1-t*(1-f))**2*b[1]>d[i])
    last=d
print('All spread and cap checks passed')
table=list(csv.reader((ks/'forecast'/'forecast.csv').open()))[1:]
need(len(table)==745)
for a,z in enumerate(table):
    l,u,b,g=map(int,z)
    need(l==1800+a and u==l+1)
    need(max(b,g)*50<Q('.02')*l*10**6)
need(min(price(Q('50.9'),i)[0] for i in (0,1))*Q('.99')>S*Q('.992'))
need(max(price(36,i,True)[0] for i in (0,1))*Q('.99')<S*Q('1.004'))
need(Q('1.0075')**2*Q('1.02')/Q('.992')<Q('1.044'))
for i in (0,1):
    for j in (0,1):
        p=prob(i,0,j)
        need(Q('.0522')*p/(1-p)<Q([[79,18],[157,27]][i][j],1000))
print('All payment and weight checks passed')
