from common import *
from subprocess import run
from functools import lru_cache
@lru_cache(None)
def prices(k,z):return price(k,z)
@lru_cache(None)
def lim(k,z):return output_bounds(k,z)[1]
def parse(line):
    it=iter(map(int,line.split()))
    pts=list(zip(it,it))
    X,Y=zip(*pts)
    need(X[0]==Y[0]==0)
    return X,Y
def evalL(g,x):
    X,Y=g;i=bisect_right(X,x)-1
    if i+1==len(X):return Y[i]+(x-X[i])//100
    return Y[i]+(x-X[i])*(Y[i+1]-Y[i])//(X[i+1]-X[i])
def upper(H):
    grid=[i*S//500 for i in range(3001)]+[i*S//100 for i in range(601,2001)]+[i*S//10 for i in range(201,1001)]+[i*S for i in range(101,301)]
    inp=[len(grid),*[price(H,z)[0] for z in range(2)],*[price(H,z,True)[1] for z in range(2)],*grid]
    res=run(['./upper'],input=' '.join(map(str,inp))+'\n',capture_output=True,text=True,check=True).stdout.splitlines()
    w=list(zip(*[list(map(int,x.split())) for x in res[1:]]))
    return int(res[0]),[(tuple(a+b for a,b in zip(w[0],row)),row) for row in w[1:]]
def U(g,x):
    X,Y=g;i=bisect_right(X,x)-1
    u=x-X[i]+Y[i]
    return u if i==len(X)-1 else min(u,Y[i+1])
shares=((Q(1,10),Q(9,10)),(Q(1,25),Q(24,25)))
p=[min(shares[i][1]*P[2*i+1][2*j+e]/(shares[j][e]*Q(7 if i==j else 1,8)) for i in range(2) for j in range(2)) for e in range(2)]
gain=Q('1.25')
def excess(k,z):
    return (beta*d-1)*k+(1-Q('.01')*alpha)*lim(k,z)
def bound(H,L,upp,depth=40):
    # barrier H, check outgoing paths at k in [H-gain,H].
    f=H-gain
    t=min(depth,int((H-45)//gain)-1)
    need(t>=0 and f>=45)
    r=[prices(H,z)[0] for z in range(2)]
    a=[0]*(t+1)
    if upp:
        for j in range(t,0,-1):
            def save(v,z):
                x=r[z]*v//S+prices(f-j*gain,z)[1]
                return x-U(upp[2*z+1],x)
            a=[0]+[min(save(v,0),save(v,1)) for v in a[:t]]
        need(a==sorted(a))
    out=[]
    for z in range(2):
        b=Q(0)
        for e in range(2):
            y=e*prices(f,z)[1]
            # c(x)-.01 R a is increasing in a
            vals=[Q(evalL(L[2*z+e],y+r[z]*v//S)-1,S)-Q(r[z]*v,100*S*S) for v in a]
            mass=[1-p[e]]+[p[e]*p[1]**(j-1)*(1-p[1]) for j in range(1,t)]+[p[e]*p[1]**(t-1)] if t else [Q(1)]
            need(sum(mass)==1)
            b+=shares[z][e]*sum(q*w for q,w in zip(mass,vals))
        out.append(excess(f,z)-b)
    return max(out)
def run_cap():
    with open('floors.out') as f:rows=f.readlines()
    need(len(rows)==3604)
    base,high=([parse(x) for x in l] for l in (rows[:4],rows[-4:]))
    # global net growth by tangent
    tangent=(beta*d-1)+(1-Q('.01')*alpha)*alpha*lim(Q(42),1)/42
    need(tangent<0 and excess(Q(42),1)-6*tangent<Q('2.58'))
    for z in range(2):
        need(shares[z][1]*evalL(base[2*z+1],price(36,z)[1])/S>Q('1.33'))
    print('Backward employment floors',*p)
    H=Q(400);upp=None
    for i in range(100):
        # coarsen cap to quarters, start at 47.5
        lo=Q('47.50');hi=H
        if bound(H,high,upp)>0:raise ArithmeticError
        while lo<hi:
            m=Q((4*(hi+lo))//2,4)
            if bound(m,high,upp)<=0:hi=m
            else:lo=m+Q(1,4)
        if hi==H:break
        H=hi
        rounds,upp=upper(H)
        print('Barrier',H,'upper fixed round',rounds,'E ceiling at 2.56',[U(upp[j],256000000) for j in (1,3)],flush=True)
    else:raise ArithmeticError
    need(H<100 and bound(H,high,upp)<=0)
    print('Fixed barrier',H)
    with open('upper.dat','w') as f:
        print(H,file=f)
        for X,Y in upp:print(*[v for pt in zip(X,Y) for v in pt],file=f)
if __name__=='__main__':run_cap()
