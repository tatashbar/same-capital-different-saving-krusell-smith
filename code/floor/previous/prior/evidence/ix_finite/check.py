from pathlib import Path
import sys
base=Path(__file__).resolve().parent.parent/'ks_path'
sys.path.insert(0,str(base/'endpoint'))
from common import Q,price,S,F,beta,need
w=Q('1.00004')
g=Q(1,10**6)
D=Q('.034')
need(200*Q('.966')**1000+g/D < (w-1)/w)
need(D*(w-1)/w>g)
for row in ['36.23 36.228 36.10','42.2 42.19 42.08','37.312 37.31 37.304 37.22','43.55 43.26 43.15','36.85 36.80 36.75']:
    v=list(map(Q,row.split()))
    for a,h in zip(v,v[1:]):need(a>h*w)
need(Q('43.26')>Q('43.15')*Q('1.001') and Q('42.10')>42*Q('1.001'))
need(w<Q('1.001') and Q('1.001')*w<Q('1.0024'))
for k in [Q('36.23'),Q('42.2')]:
    need(Q('.95475')*F(k,1,False)-Q('.9485')-k>Q('.00068'))
need(10000*Q('.00068')>Q('42.2')-Q('36.23'))
def rho(k,j,up=True):return beta*price(k,j,up)[0]/S
need(rho('42.2',1)<Q('.9995') and rho('36.23',0)<Q('1.001'))
for j in [0,1]:
    need(price('50.9',j,True)[1]<4*S and price('50.9',j)[0]>Q('1.002')*S)
    need(price('43.64',j)[0]>Q('1.006')*S)
print('Prices and stock bounds passed')
need(Q('.9995')**1000<Q('.61') and Q('1.001')**1000<3)
need(51*Q('.61')**100*3<Q('.001'))
need(3*(8000+4000)<40000)
for f,skip in [('order/freecoef',0),('endpoint/coefs.txt',1)]:
    for row in (base/f).read_text().splitlines():
        B,l,r,W=[Q(int(t),10**6) for t in row.split()[skip:]]
        need(0<=B<4 and 0<=min(l,r,W) and max(l,r,W)<70)
need((4*40000+70)*51+70 < 10**7)
need(36+1+Q('.001')<42)
print('Burn-in and clipping passed')
need(Q(2000)/Q('1.006')**2000<Q('.02'))
need(Q('278.242')+Q('.02')<300)
for k,v in [('36.23','248.850014'),('36.75','254.530507')]:
    need(99*Q(price(k,0)[1],S)-Q(v)-Q('.02')>Q('.1'))
eta=Q(1,20000)
need(rho('37.312',0,False)>1+eta)
need((1+eta)**14000>2)
n=18*14000
need(Q('.001')*(2**18-1)/eta>2000000)
need(1+eta-Q(3,2000000)>1+Q(1,21000))
need(Q(43,45)**15>Q(1,2) and n==16800*15)
need((1+Q(1,21000))**15000>2)
need(Q('.9')*2000000>51)
H=260000000
need(110000+1000+max(10**7,n+16800*15000,9501)+2000+2<H)
print('PV tail, recession growth and time budget passed')
