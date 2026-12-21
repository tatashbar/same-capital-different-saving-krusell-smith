from common import *
import subprocess,os
g=[Q(x) for x in '43.15 43.20 43.25 43.30 43.35 43.40 43.45 43.50 43.60 43.7 44 44.5 45.5 47.5 51.5 59.5 74.5 99.5 120'.split()]
def levels(z):
    return sorted(set([Q('36.23')+i*Q('.008') for i in range(1097)]+g[:-1]+[Q(45)+Q(i,10) for i in range(75)]+[Q(53)+Q(i,2) for i in range(135)]))
def make(z):
    need(z==1);lev=levels(z)
    it=1140
    grid=[S*i//1000 for i in range(1,30)]+[round(S*Q('.030')*Q('1.034')**i) for i in range(412)]
    factor=1000
    powers=[int(a*factor)**1000 for a in lev]
    with open(f'in{z}','w') as f:
        print(len(lev)+len(g)-1,len(grid),it,file=f)
        print(*grid,file=f)
        for n,k in enumerate(lev+g[:-1]):
            targets=[Q('.95475')*F(k,i,0)-Q(['.9375','.9485'][i]) for i in (0,1)]
            targets[0]=max(targets[0],lev[0])
            js=[bisect_right(lev,x)-1 for x in targets]
            need(int(k*factor)==k*factor)
            js[0]=max(js[0],bisect_right(powers,36100**39*int(k*factor)**961)-1)
            js[1]=max(js[1],bisect_right(powers,43150**34*int(min(k,g[0])*factor)**966)-1)
            if n>=len(lev):js[1]=n
            need(min(js)>=0)
            print(*js,*[price(k,j,True)[0] for j in range(2)],*[price(k,j)[1] for j in range(2)],file=f)
    with open(f'in{z}') as a,open(f'out{z}','w') as b:
        subprocess.run(['./lower'],stdin=a,stdout=b,check=True)
    os.remove(f'in{z}')
if __name__=='__main__':
    make(1)
