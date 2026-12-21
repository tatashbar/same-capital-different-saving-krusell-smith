from common import *
import subprocess,os
# Lower endpoint, upper endpoint floor, upper endpoint cap, mesh, updates
cases="""37.397 42.20 43 .004 1150
37.397 43 43.18 .009 1000
37.13 43.18 43.45 .009 1000
36.83 43.45 43.70 .009 1000
36.53 43.70 44 .009 1000
36.23 44 44.5 .009 1000
36.23 44.5 45.5 .030 850
36.23 45.5 47.5 .050 720
36.23 47.5 51.5 .075 625
36.23 51.5 59.5 .12 520
36.23 59.5 74.5 .25 425
36.23 74.5 99.5 .4 350
36.23 99.5 139.5 .75 350
36.23 139.5 239.5 1 300
36.23 239.5 400 1 300""".splitlines()
def data(n):
    a=cases[n].split()
    return (*map(Q,a[:4]),int(a[4]))
def make(n):
    kl,kh,cap,step,it=data(n)
    levels=[kl+i*step for i in range(1+int((kh-kl)//step))]
    grid=[S*i//1000 for i in range(1,30)]+[round(S*Q('.030')*Q('1.055')**i) for i in range(260)]
    factor=lcm(kl.denominator,kh.denominator,step.denominator)
    units=[int(k*factor) for k in levels]
    powers=[u**1000 for u in units]
    with open(f'in{n}','w') as f:
        print(len(levels),len(grid),it,file=f)
        print(*grid,file=f)
        for k,u in zip(levels,units):
            targets=[units[0]**43*u**957,int(kh*factor)**30*u**970]
            js=[bisect_right(powers,x)-1 for x in targets]
            need(min(js)>=0)
            print(*js,*[price(k,j,True)[0] for j in range(2)],*[price(k,j)[1] for j in range(2)],file=f)
    with open(f'in{n}') as a,open(f'out{n}','w') as b:
        subprocess.run(['./lower'],stdin=a,stdout=b,check=True)
    os.remove(f'in{n}')
if __name__=='__main__':
    for n in range(len(cases)):
        print('Band',n,flush=True)
        make(n)
