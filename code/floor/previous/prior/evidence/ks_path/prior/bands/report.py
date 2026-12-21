from ceiling import *
from aggregate import N
from csv import writer
# pair (mass in hundredths, wealth floor as percent of current mean)
variants=[
 [(90,0)],
 [(5,0),(5,5),(15,10),(25,25),(25,50),(15,75)],
 [(1,0),(4,5),(5,15),(15,25),(25,40),(25,65),(15,85)]
]
variants=[[(p,z*N) for p,z in row] for row in variants]
def tail(v,t):
    # Bottom 90 percent, normalized minimum mean .70, upper limit t / 100
    need(sum(p for p,z in v)==90)
    left=7000*N-sum(p*z for p,z in v)
    weights=[]
    for p,z in v[::-1]:
        a=min(left,p*(t-z))
        if a:
            wt=Q(a,100*(t-z))
            weights.append((wt,t))
            left-=a
        else:wt=Q(0)
        if wt<Q(p,100):weights.append((Q(p,100)-wt,z))
    need(left==0)
    weights.append((Q(1,10),max(v[-1][1],t-5)))
    return weights
def unpack(w):
    den=lcm(*[p.denominator for p,z in w])
    return den,[(int(p*den),z) for p,z in w]
WT=[[unpack(tail(v,t)) for t in range(max(v[-1][1]+5,80*N),300*N+1,5)] for v in variants]
def integral(h,dist):
    den,pts=dist
    return sum(a*h[z] for a,z in pts)//den
def bounds(k,q,i,L):
    # Entire interval k<=K<=q
    r=prices(q,i)[0];y=prices(k,i)[1]
    u=(10,4)[i]
    a0=rnd(r*k)//100
    # D is an employment adjustment; min over employment states gives a common shape
    def values(z):
        cash=rnd(r*k*z/(100*N))
        return [evalL(L[e],cash+y*e)-((cash+99)//100)-2 for e in range(2)]
    v={z:values(z) for z in range(0,300*N+1,5)}
    out=[]
    for j,w in enumerate(variants):
        # A baseline conditional only on the indicated lower-tail limits
        wc=w+[(10,w[-1][1])]
        def lower(shift):
            h={z:min(x+shift,t) for z,(x,t) in v.items()}
            base=a0-(u*shift+99)//100
            pure=sum(m*h[z] for m,z in wc)//100
            joint=min(integral(h,ds) for ds in WT[j])
            return base+pure,base+max(pure,joint)
        candidates=[v[z*N][1]-v[z*N][0] for z in (0,50,75,85,100,125,150,200,250,300)]
        out.extend(max(xs) for xs in zip(*(lower(d) for d in candidates)))
    return out
def report():
    with open('floors.out') as f:curves=[parse(l) for l in f]
    with open('aggregate.dat') as f:up=[list(map(int,l.split())) for l in f]
    need(len(curves)==4*(900*N+1) and len(up)==9000*N+1)
    stats=[[] for _ in range(6)]
    with open('bands.csv','w') as f:
        out=writer(f);out.writerow(['K from (units of 1/'+str(100*N)+')','K through (units of 1/'+str(100*N)+')','state','C upper','C lower all','C lower top cap','C lower broad','C lower broad+cap','C lower stronger','C lower stronger+cap'])
        for m in range(900*N+1):
            k=Q(3600*N+m,100*N);q=min(Q(45),k+Q(1,100*N))
            for i in range(2):
                g=curves[4*m+2*i:4*m+2*i+2]
                lo=bounds(k,q,i,g);hi=up[min(9000*N,10*(m+1))][i]
                out.writerow([int(100*N*k),int(100*N*q),'BG'[i],hi,*lo])
                for j,b in enumerate(lo):
                    need(0<b<=hi)
                    stats[j].append((Q(hi-b,2*S*k),k,i,hi-b))
                if m%(300*N)==0:
                    print(k,i,'exact at point',up[m*10][i],bounds(k,k,i,g),flush=True)
    for j,arr in enumerate(stats):
        r,k,z,gap=max(arr)
        print(j,'worst per 1M rounded up',rnd(r*10**6,True),'at',k,z,'width there',gap,'max width',max(v[-1] for v in arr))
if __name__=='__main__':report()
