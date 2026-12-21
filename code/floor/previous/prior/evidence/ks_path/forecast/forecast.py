from work import *
Z0=10**8
def compute(H,J):
    A=(J+Z//Z0-1)//(Z//Z0)
    C=np.diff(np.hstack((np.zeros((4,1),dtype=np.int64),A)),axis=1)
    need(np.min(C)>=0 and np.all(C.sum(axis=1)==Z0))
    N=2000
    X=np.arange(N+1)
    result=[]; cells=[]
    for k,(l,h) in enumerate(zip(lev,lev[1:])):
        if l>=H:break
        row=[l,h]
        for i in range(2):
            r=price(h,i)[0]
            y=price(l,i)[1]
            ca=[]
            for e in range(2):
                v=i*2+e
                cash=r*X//100+e*y
                xl,yl=np.array(low[k][v].x),np.array(low[k][v].y)
                z=np.searchsorted(xl,cash,side='right')-1
                need(int((cash-xl[z]).max())*int((yl[z+1]-yl[z]).max())<2**62)
                c0=yl[z]+(cash-xl[z])*(yl[z+1]-yl[z])//(xl[z+1]-xl[z])-(r*X+10000-1)//10000
                need(np.min(c0)>=-1 and np.max(c0)<5*S)
                ca.append(np.maximum.accumulate(c0))
            opt=[]
            for lam in [0,1000000,1500000,1750000,2000000,2250000,2500000,2750000,3000000,3500000]:
                v0=lam*(l-Q('37.1'))
                for e in range(2):
                    v=i*2+e
                    z=ca[e]-np.minimum(1800,X)*(lam//100)
                    z[:1800]=np.minimum(z[:1800],z[1800])
                    g=np.maximum.accumulate(z)
                    v0+=mass[v]*Q(int(C[v]@g),Z0)
                opt.append((v0/S,lam))
            val,lam=max(opt)
            d0=Q('.9964')*output_bounds(l,i)[1]-Q('.03475')*l
            slope=Q('.9964')*alpha*output_bounds(l,i)[1]/l-Q('.03475')
            jump=d0+max(0,slope*(h-l))-val
            row.append(rnd(jump*10**6,True))
            for p in (l,h):
                L=pp(p,i)-Q("0.0000001");U=p+Q(row[-1],10**6)
                need(U>L>0)
                result.append(((U-L)/(U+L),p,i,lam,jump))
        cells.append(tuple(row))
    for hi in [38,40,42,44,46,48,50,H]:
        e,k,i,lam,d=max(u for u in result if u[1]<=hi)
        print('max ppm',hi,rnd(e*10**6,True),k,i,lam,rnd(d*10**6,True))
    print('max ceilings', [max(k for e,k,z,lam,d in result if z==i and d>=0) for i in (0,1)])
    return cells
def main(lev,low):
    H=Q(53)
    bounds=[(Q(36),H,890000,890000)]
    for t in range(3):
        print('ceiling',H,flush=True)
        A=cdf(transfer(H,bounds))
        bounds=compute(H,A)
        s=max(h+Q(max(d,e),10**6) for l,h,d,e in bounds if max(d,e)>=0)
        H=min(H,Q(rnd(s*10,True),10))
    print('new ceiling',H)
    with open('forecast.csv','w') as f:
        print('l50,r50,B_micro,G_micro',file=f)
        for l,h,d,e in bounds:
            print(l*50,h*50,d,e,sep=',',file=f)
lev,low=build()
main(lev,low)
