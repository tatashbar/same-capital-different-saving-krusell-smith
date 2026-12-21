from common import *
from restrict import Eulergrid
import subprocess,os
g=[Q(x) for x in '43.5 43.7 44 44.5 45.5 47.5 51.5 59.5 74.5 99.5 139.5 239.5 400'.split()]
def levels(z):
    if z==0:
        return [Q('37.385')+i*Q('.001') for i in range(801)]+[Q('38.185')+i*Q('.002') for i in range(1,601)]+[Q('39.385')+i*Q('.004') for i in range(1,701)]+[Q("42.185")+Q(".015")*i for i in range(1,255)]+[Q(46)+Q(".05")*i for i in range(1,181)]+[Q("55")+Q(".2")*i for i in range(1,326)]
    cuts = [Q('36.23'),Q(45),Q(50),Q(60),Q(100),Q('239.5')]
    steps=[Q('.01'),Q('.05'),Q('.1'),Q('.4'),Q('1')]
    grid=g[:-1].copy()
    for a,b,s in zip(cuts,cuts[1:],steps):grid.extend(a+s*i for i in range(1+int((b-a)//s)))
    return sorted(set(grid))
def make(z):
    lev=levels(z)
    it=[1200,1150][z]
    grid=[S*i//1000 for i in range(1,30)]+[round(S*Q('.030')*Q('1.032')**i) for i in range(440)]
    if z==0: aa,elo=Eulergrid()
    with open(f'in{z}','w') as f:
        print(len(lev),len(grid),it,file=f)
        print(*grid,file=f)
        for k in lev:
            targets=[Q('.95475')*F(k,i,0)-Q(['.9375','.9485'][i]) for i in (0,1)]
            targets[0]=max(targets[0],lev[0])
            targets[1]=max(targets[1],k)
            if k>Q('43.8'):targets=[Q('.95475')*F(k,i,0)-Q(['.9375','.9485'][i]) for i in (0,1)]
            elif z==0:targets=[Q(int(val),S) for val in elo[(k-lev[0])//Q('.000025')]]
            js=[bisect_right(lev,x)-1 for x in targets]
            need(min(js)>=0)
            print(*js,*[price(k,j,True)[0] for j in range(2)],*[price(k,j)[1] for j in range(2)],file=f)
    with open(f'in{z}') as a,open(f'out{z}','w') as b:
        subprocess.run(['./lower'],stdin=a,stdout=b,check=True)
    os.remove(f'in{z}')
if __name__=='__main__':
    for z in range(2):make(z)
