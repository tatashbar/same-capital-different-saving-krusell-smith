from fractions import Fraction as F
import csv
def test(x):
    if not x: raise ArithmeticError("barrier check failed")
S=10**8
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
co_new=[[3086013111157,386462955034,-11666000028,1115238079,-136642453,19624663,-2806286],[3108043644709,387238776252,-11726297006,1122507176,-137475591,19862921,-2990139]]
for i in range(2):test(sum(abs(x-y)for x,y in zip(co[i],co_new[i]))<5*10**7)
P={}
fit={}
logs={}
margins={}
def at(name,x):
    test(x>0)
    margins[name]=min(x,margins.get(name,x))
def tick(k):
    return F('.169')+F('.014')*(k-F('36.25'))
bds=[]
for name in ['improved.csv','forecast.csv']:
    with open(name) as stream:
        rows=csv.reader(stream);next(rows)
        bds.append({(int(a),j):F(int([s,t][j]),10**6) for a,b,s,t in rows for j in [0,1]})
for a in range(1812,2516):
    k=F(a,50)
    logs[a]=loglo(k)
    for j in [0,1]:
        p=F('.975')*k+Y(k,j)-H(k,j)
        P[a,j]=p*S//1
        pp=F(P[a,j],S)
        n=[35,37][j]
        f0=[F('36.61'),F('42.46')][j]
        # Float picks a candidate only. Exact 1000th powers decide.
        b=int((float(k)*float(f0/k)**(n/1000)-float(pp))*S)+2
        test(-10000000 < b < 1200000)
        y=k**(1000-n)*f0**n
        if a in (1812,2515):test((k-F(".6"))**1000<y)
        while (pp+F(b-2,S))**1000>y: b-=1
        while (pp+F(b-1,S))**1000<=y: b+=1
        test((pp+F(b-2,S))**1000<=y<(pp+F(b-1,S))**1000)
        fit[a,j]=b
        test(pp>36 and pp<51)
        J=1/sum(F(7 if j==v else 1,8)*rho(pp,v,1)/(H(pp,v)-F(L[j][v],10**9)) for v in range(2))
        at('harmonic Euler base minus 0.000002',J-H(k,j)-F('.000002'))
for a in range(1812,2515):
    k=F(a,50);u=k+F('.02')
    for j in [0,1]:
        step=P[a+1,j]-P[a,j]
        at('grid slope above zero',F(step,2000000))
        at('grid slope below .969',F('.969')-F(step,2000000))
        p=F(P[a,j],S)
        at('band including endpoints',min(b[a,j] for b in bds)-p+k-min(tick(u),F('.264'))-F('.00004'))
        at('jump bound .390',F('.39')-p+k-min(tick(u),F('.264'))-F('.00004'))
        at('jump floor -.60',F(P[a+1,j],S)-u+F('.6'))
        # Lower derivative for (H_j(q)-loss-1.036*s)/rho_j(q) on q in [k,u], s in [0,.265].
        rr=rho(u,j)
        hh=H(k,j)-F('.28')
        rp=F('.64')*(rr-F('.99')*F('.975'))/u
        der=(H(u,j,1)-F('1.036'))/rr+hh*rp/rho(k,j,1)**2
        at('derivative over -.9998',der+F('.9998'))
        test(hh>F('2.3'))
        test(F('.99')<rr<rho(k,j,1)<F('1.004'))
    test(rho(k,1,1)-rho(u,0)<F('.003'))
test((F('.0301')/F('2.3')+F('.003')/F('.99')+F('.0301')/F('2.3')*F('.003')/F('.99'))**2/4<F('.00008'))
test(F('1.00008')*F('.9998')<1)
test(F(P[1812,0],S)>F('36.24'))
for j in [0,1]:
    test(F(P[1812,j],S)>F('36.241'))
    test(F(P[2515,j],S)+F('.264')<F('50.299'))
test(F('1.036')*F('.0025')-F('.000082')>=F('.0025'))
test(F('.0000401')*F('2.036')<F('.000082'))
test(F('.036')*tick(F('36.24'))>F('.014')*F('.39')+F('.000082'))
# subprobability comparison via two complete cycles
T=480
n=11
schedule=[250000]
while schedule[-1]<26400000:
    schedule.append(min(26400000,schedule[-1]*1036//1000-8200))
test(len(schedule)+n<T)
schedule=[250000]*(T-len(schedule)-n)+schedule+[26400000]*n
fast=sum(v<=tick(F('36.24'))*S for v in schedule)
eta=15*25000*(F('.969')**fast*F('.983')**(T-fast))**2
test(eta<F(1,10**7))
test(6*F(2,31*3**31)*F(9,8)<F(1,10**10))
print('cycle length',T,'cap inactive steps (at least)',fast,'peak steps',n+1)
for name,x in margins.items():
    print(name,'slack in 1e-12 units (down)',x*10**12//1)
print('coupling TV ceiling in 1e-12 units (up)',-((-eta)*10**12//1))
D={}
for row in open('drift.txt'):
    a,j,v=map(int,row.split()); D[a,j]=v
    test(abs(v)<10**10)
cdf={}
pairs=zip(open('inherited.txt'),open('weighted.txt'),strict=True)
for line,earlier in pairs:
    r,q = line.split(),earlier.split()
    test(r[:3]==q[:3] and int(r[3])<=int(q[3]))
    a,i,m,v=map(int,line.split())
    test(abs(v)<10**10)
    cdf[a,i,m]=v
ms=sorted(set(m for a,i,m in cdf))
test(ms==[-150,-100,-50,-25,-10,-5,0,5,10,25,50,100,150])
with open('grid.dat','w') as out:
    print(T,*schedule,file=out)
    for a in range(1812,2516):
        k=F(a,50)
        print(P[a,0],P[a,1],logs[a],fit[a,0],fit[a,1],int(S*tick(k)),file=out)
        for i in [0,1]:
            test(cdf[a,i,0]<=D[a,i])
            h=(7*H(k,i)+H(k,1-i))/8
            print(h*S//1,*[cdf[a,i,m] for m in ms],file=out)
