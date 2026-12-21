from exact_limit import *
from report import variants
from math import prod
raw=open('limit.in');raw.readline();assets=list(map(int,raw.readline().split()))
r,y=price(36,0,True)
def proxies(upper=True):
 d={}
 for line in open('limit.out'):
    t,j,y0,*v=map(int,line.split())
    d[t,j]=(y0,tuple(s+w for s,w in zip(assets,v)),v)
 return d
def curve(xj,x):
    y0,u,v=xj
    a=bisect_right(u,x)-1
    return min((x+y0+99)//100,x-assets[a],v[min(a+1,len(v)-1)] if a+1<len(v) else 10**15)
def costs(v,cap,C):
    # Try a single feasible normalized population. At infinity, take the limiting
    # result of concentrating all missing capital at the top. Top share=.30 when capped.
    t=300
    rem=7000-sum(m*z for m,z in v) if cap else 0
    m0=Q(10,100)
    atoms=[(m0,(t if cap else v[-1][1]))]
    for m,z in reversed(v):
        a=min(rem,m*(t-z))
        rem-=a
        w=Q(a,100*(t-z))
        atoms.extend([(w,t),(Q(m,100)-w,z)])
    need(not rem)
    need(sum(p for p,z in atoms)==1)
    start=1-sum(p*z/100 for p,z in atoms)
    need(0<=start<=1)
    u=Q('0.1');val=start*Q(r*36,100)
    for p,z in sorted(atoms,key=lambda p:C[p[1]][0]-C[p[1]][1]):
        t=min(p,u);u-=t
        val+=t*C[z][0]+(p-t)*C[z][1]
    need(u==0)
    return val
def run():
 d=proxies()
 for t in sorted({x for x,j in d}):
    C={}
    for z in sorted({z for row in variants for m,z in row}|{300}):
        x=(r*36*z+99)//100
        C[z]=[curve(d[t,j],x+j*y) for j in range(2)]
    vals=[costs(row,cap,C) for row in variants for cap in (False,True)]
    print(t,*[rnd((V(36,0,-1)-v/S)*10**8/72) for v in vals])
    if t==max(x for x,j in d):
       print('upper cash bounds',C)
       print('upper bounds on ideal lower endpoint x1e8',*[rnd(a,True) for a in vals])
if __name__=='__main__':run()
