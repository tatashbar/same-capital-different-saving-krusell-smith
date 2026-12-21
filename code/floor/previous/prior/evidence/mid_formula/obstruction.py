"""Aggregate consistency of mean 39.60. This is not a household economy."""
from verify import *
loss=[[61643,20461],[71877,21275]]
lo=Q('36.23');hi=Q('50.9')
d0=Q('.007');d1=Q('.015')
table=list(csv.reader((here.parent/'ks_path/forecast/forecast.csv').open()))[1:]
need(len(table)==745)
for index,row in enumerate(table):
    a,b,B,G=map(int,row)
    need(a==1800+index and b==a+1)
    l=Q(a,50);r=Q(b,50)
    for i,v in enumerate([B,G]):
        d=Q(v,10**6)
        need(l+d>floor(i,r)+Q(1,S)+d1)
        need(r+d<Q('1.01')*floor(i,l))
        need(r+d<Q('1.01')*(F(l,i,False)-V(l,i)))
for i in (0,1):
    need(floor(i,lo)>lo)
    need(floor(i,hi)+Q(1,S)+d1<hi)
    need(output_bounds(Q('36'),i)[1]/36<Q('.11'))
    need(Q(99,100)*price(36,i,True)[0]/S<Q('1.004'))
    need(Q(99,100)*price(53,i)[0]/S>Q('.992'))
need((1+Q('.0301')/Q('1.98'))*Q('1.004')/Q('.992')<Q('1.04'))
need((1+Q('.04')**2)*Q('.961')/Q('.992')<1)
need(Q('1.04')**2*(Q('.048')/Q('.992')+4*Q('.0007')/Q('.992')**2)<Q('.06'))
need(Q('.976')<1 and Q('.975')+Q('.36')*Q('.11')-Q('.039')<Q('.976'))
for i in (0,1):
    m=Q(10)
    for t in range(18115,25451):
        k=Q(t,500)
        q=Q(rnd(S*(floor(i,k)+d0)),S)
        need(lo<=q<=hi)
        a=0
        for j in (0,1):
            v=H(j,q)-d0-Q(loss[i][j],10**9)
            rho=Q(99*price(q,j,True)[0],100*S)
            need(v>Q('1.98'))
            a+=Q(7 if i==j else 1,8)*rho/v
        m=min(m,1/a-H(i,k)+d0)
    m-=Q('.06')/1000
    print('aggregate Euler residual after mesh, billionths down',i,rnd(m*10**9))
    need(m>0)
need(d0/lo<Q('210.708')/10**6)
need(d1/hi>Q('269.599')/10**6)
print('All aggregate consistency and relative error checks passed')
