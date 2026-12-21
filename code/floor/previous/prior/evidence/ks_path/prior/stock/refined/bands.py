from common import *
import subprocess,os
g=[Q(4315+i,100) for i in range(36)]
def levels(z):return [Q(3623,100)+Q(i,250) for i in range(1820)]
def make(z):
    need(z==1);lev=levels(z)
    it=[1200,1100][z]
    grid=[S*i//1000 for i in range(1,30)]+[round(S*Q('.030')*Q('1.028')**i) for i in range(480)]
    with open(f'in{z}','w') as f:
        print(len(lev)+len(g)-1,len(grid),it,file=f)
        print(*grid,file=f)
        for n,k in enumerate(lev+g[:-1]):
            targets=[Q('.95475')*F(k,i,0)-Q(['.9375','.9485'][i]) for i in (0,1)]
            targets[0]=max(targets[0],lev[0])
            js=[bisect_right(lev,x)-1 for x in targets]
            if n>=len(lev):js[1]=n
            need(min(js)>=0)
            print(*js,*[price(k,j,True)[0] for j in range(2)],*[price(k,j)[1] for j in range(2)],file=f)
    with open(f'in{z}') as a,open(f'out{z}','w') as b:
        subprocess.run(['./lower'],stdin=a,stdout=b,check=True)
    os.remove(f'in{z}')
if __name__=='__main__':
    make(1)
