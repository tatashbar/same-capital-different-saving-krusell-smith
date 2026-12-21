from bridge import *
RHS={(h,j):Q(r,10**10) for h,j,r in (list(map(int,row.split())) for row in Path('../mid_mean/alt/out').read_text().splitlines())}
need(len(RHS)==1468)
def cert_joint(path):
    lines=Path(path).read_text().splitlines()
    obj,L=lines[0].split()
    L=Q(int(L),D)
    need(L>=0 and obj in ('K','N','O','X'))
    V=[list(map(int,l.split())) for l in lines[1:]]
    need(len(V)==2 and all(len(row)==len(G) for row in V))
    def val(i,y):
        j=min(rnd(y),G[-1]-1)
        t=y-j
        return ((1-t)*V[i][j-G[0]]+t*V[i][j+1-G[0]])/D
    best=[-Q(10**6),-Q(10**6)]
    N=0
    for i,n,low,high in cells():
        a,b=[(Q(ln(Q(j,50))+2,D)+Q(4,10**8) if obj=='X' else rewards(i,j,obj))+L*RHS[n,i] for j in (n,n+1)]
        for k,q in vertices(n,low,high):
            t=k-n
            tot=(1-t)*a+t*b+(7*val(i,q)+val(1-i,q))/8-val(i,k)
            best[i]=max(best[i],tot)
            N+=1
    A=Q(rnd(sum(best)/2*D,True),D)
    print(obj,N,rnd(L*D),rnd(A*D),rnd(A*10**6,True),flush=True)
    if obj in ('O','N'):
        need(A>0)
        print('log, relative in thousandths of ppm',rnd(A*10**9,True),rnd((A-A**2/2+A**3/6)*10**9,True),flush=True)
for o in 'NOKX':
    cert_joint('alt'+o+'.txt')
