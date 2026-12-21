from common import *
import subprocess,os
kl=Q('37.304');kh=Q('42.08');cap=Q('43.55');step=Q('.004');it=1400
def data(n):return kl,kh,cap,step,it
def make(n):
    kl,kh,cap,step,it=data(n)
    levels=[kl+i*step for i in range(1+int((cap-kl)//step))]
    grid=[S*i//1000 for i in range(1,30)]+[round(S*Q('.030')*Q('1.027')**i) for i in range(505)]
    factor=lcm(kl.denominator,kh.denominator,step.denominator)
    units=[int(k*factor) for k in levels]
    powers=[u**1000 for u in units]
    with open(f'in{n}','w') as f:
        print(len(levels),len(grid),it,file=f)
        print(*grid,file=f)
        for k,u in zip(levels,units):
            targets=[int(Q('37.22')*factor)**39*u**961,int(kh*factor)**34*min(u,int(kh*factor))**966]
            js=[max(0,bisect_right(powers,x)-1) for x in targets]
            need(min(js)>=0)
            print(*js,*[price(k,j,True)[0] for j in range(2)],*[price(k,j)[1] for j in range(2)],file=f)
    with open(f'in{n}') as a,open(f'out{n}','w') as b:
        subprocess.run(['./lower'],stdin=a,stdout=b,check=True)
    os.remove(f'in{n}')
if __name__=='__main__':
    for n in [0]:
        print('Band',n,flush=True)
        make(n)
