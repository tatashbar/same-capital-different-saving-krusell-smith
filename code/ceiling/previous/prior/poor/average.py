"""Forward multiplication on the exogenous state and comparison labels."""
from conditioned import *
def successors(lev,filename):
    bounds=[(Q(int(a),50),Q(int(b),50),int(u),int(v)) for a,b,u,v in list(csv.reader(open(filename)))[1:]]
    neg=[-x for x in lev]
    return np.array([[max(0,bisect_right(neg,-max(min(h,b)+Q((d,e)[i],10**6) for a,b,d,e in bounds if a<h))-1) for h in lev] for i in range(2)])

def average(lev,moves,c,filename='forecast.csv'):
    L=len(lev)
    n=moves.shape[-1]
    D=(n-1)//20
    s=successors(lev,filename)
    ucdf=(c+Z//S-1)//(Z//S)
    pr=np.diff(ucdf,axis=-1,prepend=0)
    need(np.min(pr)>=0 and np.all(pr.sum(axis=-1)==S))
    M=np.minimum.accumulate(moves[:,::-1],axis=1)[:,::-1,:]
    msg=np.array(s,dtype='=i8').tobytes()+M.astype('=i4').tobytes()
    print('Cutoff, horizon, no mean premise ppm, with mean premise ppm, slope in ppm per stock unit, B and G intercepts in ppm')
    for b,T,g in [(1,14,100),(3,25,550),(5,32,1250),(7,40,3100),(10,55,5400),(12,55,4600)]:
        inp=np.array([n,L,T,D*b],dtype='=i8').tobytes()+msg
        out=run(['./forward'],input=inp,stdout=-1,check=True).stdout
        data=np.frombuffer(out,dtype='=i4').reshape(4,L,n).astype(np.int64)
        need(np.max(data)<=S and np.min(data)>=0 and np.max(np.diff(data,axis=-1))<=0)
        ex=np.sum(pr*data.transpose(1,0,2),axis=-1)
        score=[[sum(mass[v]*Q(int(ex[l,v]),S*S) for v in (2*i,2*i+1)) for l in range(L)] for i in (0,1)]
        raw=sum(max(row) for row in score)/2
        def bound(g):
            return [max(y-Q(g,10**6)*(x-Q('40.456721')) for y,x in zip(row,lev[1:]+[m])) for row in score]
        slopes=[0,g//2,g,3*g//2,2*g]
        gbest=min(slopes,key=lambda j:sum(bound(j)))
        lines=bound(gbest)
        print(b,T,rnd(raw*10**6,True),rnd(sum(lines)*500000,True),gbest,*[rnd(y*10**6,True) for y in lines])
